"""Host-side construction of static per-rank CSR, using physical i-fast IDs."""
import ctypes as ct
from pathlib import Path
import numpy as np


JACOBI_SWEEPS = 64


def require(test, message):
    if not test:
        raise ValueError(message)


def load(path):
    with np.load(Path(path), allow_pickle=False) as f:
        data = {k: f[k] for k in ('mask', 'dims', 'receptor', 'level', 'donor', 'offsets', 'weight')}
    mask, dims, receptor, level, donor, offsets, weight = data.values()
    require(all(a.dtype.kind in 'iu' and a.ndim == 1 for a in
                (mask, receptor, level, donor, offsets)), 'invalid CSR index arrays')
    require(dims.ndim == 2 and dims.shape[1] == 3 and np.all(dims > 0) and
            np.prod(dims, axis=1).sum() == len(mask), 'invalid structure')
    require(np.isin(mask, (-1, 0, 1)).all() and
            np.array_equal(np.sort(receptor), np.flatnonzero(mask == -1)), 'receptor coverage')
    require(weight.dtype == np.float64 and weight.ndim == 1 and np.isfinite(weight).all(),
            'weights must be finite FP64')
    require(len(level) == len(receptor) and level.min() >= -1, 'dependency level')
    require(len(offsets) == len(receptor)+1 and offsets[0] == 0 and
            offsets[-1] == len(donor) == len(weight), 'CSR endpoints')
    counts = np.diff(offsets)
    require(counts.min() >= 1 and counts.max() <= 32, 'invalid row sizes')
    require(donor.min() >= 0 and donor.max() < len(mask) and (mask[donor] != 0).all(),
            'invalid or blanked donor')
    require(np.max(np.abs(np.add.reduceat(weight, offsets[:-1])-1.)) < 1.e-11, 'partition of unity')
    # Reject a same-pass read/write race before making any device allocation.
    schedule = np.full(len(mask), -1, np.int32)
    schedule[receptor] = level
    last = int(level.max()) + 1
    schedule[receptor[level == -1]] = last
    row = np.repeat(schedule[receptor], counts)
    require(((schedule[donor] < row) | (row == last)).all(), 'unordered fringe dependency')
    if (level == -1).any():
        # Jacobi with a separate output buffer. Bound the remaining relative
        # error by q**64 for arbitrary initial values in the unresolved group.
        bound = np.add.reduceat(np.abs(weight)*(schedule[donor] == last), offsets[:-1]).max()
        require(bound**JACOBI_SWEEPS < 1.e-16, 'cyclic stencil is not sufficiently contractive')
    return data


def register(comm, lib, data, owner, address):
    require(comm.size in (1, 2), 'one or two ranks required')
    receptor, level, donor, offsets, weight = (data[k] for k in
                                              ('receptor', 'level', 'donor', 'offsets', 'weight'))
    fn = lib.p1_operator
    fn.restype = None
    fn.argtypes = [ct.c_int]*4 + [ct.c_void_p]*5
    counts = np.diff(offsets)
    local = owner[receptor] == comm.rank
    for layer in sorted(np.unique(level), key=lambda k: (k < 0, k)):
        selected = (level == layer)
        rows = selected & local
        use = np.repeat(rows, counts)
        columns = donor[use]
        peer = owner[columns] != comm.rank
        recv, slot = np.unique(columns[peer], return_inverse=True)
        other = donor[np.repeat(selected & ~local, counts)]
        send = np.unique(other[owner[other] == comm.rank])
        if comm.size == 2:
            from hashlib import sha256
            digest = lambda a: sha256(a.tobytes()).digest()
            require(comm.sendrecv(digest(send), dest=1-comm.rank, source=1-comm.rank) ==
                    digest(recv), 'remote donor order')
        src = address[send]
        dst = address[receptor[rows]]
        col = address[columns]
        col[peer, 0] = -1
        col[peer, 1] = slot
        ptr = np.r_[0, np.cumsum(counts[rows], dtype=np.int64)]
        require(ptr[-1] < 2**31, 'CSR exceeds 32-bit row offsets')
        arrays = [np.ascontiguousarray(a, dtype=np.int32) for a in (src, dst, ptr, col)]
        arrays.append(np.ascontiguousarray(weight[use], dtype=np.float64))
        fn(len(dst), len(send), len(recv), JACOBI_SWEEPS if layer == -1 else 1, *(a.ctypes.data for a in arrays))


def install(solver, path):
    data = load(path)
    comm, source = solver.comm, solver.externalDCI
    for field in ('dims', 'mask'):
        require(np.array_equal(data[field], source[field]), 'DCI differs from mesh at '+field)
    local = source['owned']
    owner = np.full(len(data['mask']), -1, np.int8)
    for rank, ids in enumerate(comm.allgather(local)):
        owner[ids] = rank
    require(np.all(owner >= 0) and (owner[local] == comm.rank).all(), 'inconsistent partition')
    address = np.full((len(owner), 2), -1, np.int32)
    layout = solver.adflow.preprocessingapi.dcilayout(solver.adflow.block.ndom).T
    start = 0
    for b, (_, _, _, _, nx, ny, nz) in enumerate(layout):
        q = np.arange(nx*ny*nz, dtype=np.int32)
        ids = local[start:start+len(q)]
        address[ids, 0] = b
        address[ids, 1] = 2+q%nx+(nx+4)*(2+q//nx%ny+(ny+4)*(2+q//(nx*ny)))
        start += len(q)
    require(start == len(local), 'inconsistent block count')
    register(comm, solver.cuda, data, owner, address)
