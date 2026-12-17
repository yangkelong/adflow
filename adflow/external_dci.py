"""Static, real-valued, single-grid external two-stage connectivity."""
from hashlib import sha256
from pathlib import Path

import numpy as np


def require(ok, what):
    if not ok:
        raise ValueError("External DCI: " + what)


def _load_two_stage(filename, grid_file):
    """Validate partition-independent cell indices before constructing MPI routes."""
    import h5py
    import re

    with h5py.File(filename, "r") as f:
        # Legacy v1 producers included a mesh label in the schema identifier.
        schema = f.attrs.get("schema", "")
        require(isinstance(schema, str) and re.fullmatch(r"adflow_two_stage(?:_[A-Za-z0-9]+)?_v1", schema)
                and f.attrs.get("mode") == "two_stage", "expected two-stage connectivity v1")
        require(f.attrs.get("slot_order") == "host,i-,i+,j-,j+,00,10,01,11", "slot order")
        require(f.attrs.get("index_base") == 1 and f.attrs.get("pointer_base") == 0, "index convention")
        require(sha256(Path(grid_file).read_bytes()).hexdigest() == f.attrs.get("mesh_sha256"), "grid mismatch")
        keys = ("dims", "block_ptr", "iblank", "receptor", "host", "slot_id0", "param")
        require(all(k in f for k in keys), "missing connectivity dataset")
        dims, offsets, mask, rec, donor, slots, param = (f[k][...] for k in keys)
    require(all(x.dtype.kind in "iu" for x in (dims, offsets, mask, rec, donor, slots)), "integer indices")
    require(dims.ndim == 2 and dims.shape[1] == 3 and len(dims) > 0 and np.all(dims > 0)
            and np.all(dims[:, 2] == 1), "expected one cell in the spanwise direction")
    require(mask.ndim == 1 and mask.size <= np.iinfo(np.int32).max and np.isin(mask, [-1, 0, 1]).all(),
            "classification or cell index range")
    require(np.all(dims <= len(mask)), "block extent")
    dims = dims.astype(np.int64)
    expected = np.r_[0, np.cumsum(np.prod(dims, axis=1))]
    require(np.array_equal(offsets, expected) and expected[-1] == len(mask), "block offsets")
    offsets = expected
    n = np.count_nonzero(mask == -1)
    require(n > 0 and rec.shape == donor.shape == (n, 4), "one receptor and host per fringe cell")
    require(slots.shape == (n, 9) and (slots >= -1).all() and (slots < len(mask)).all(), "slot indices")
    valid = slots >= 0
    require(valid[:, :5].all() and np.all(mask[slots[valid]] == 1), "host and face slots required, donors must be SOLVE")
    require(param.shape == (n, 3) and param.dtype.kind == "f" and np.isfinite(param).all()
            and np.all((param >= 0) & (param <= 1)) and np.all(abs(param[:, 2] - 0.5) < 1e-14),
            "parameter range")
    for points in (rec, donor):
        require(np.all(points >= 1) and np.all(points[:, 0] <= len(dims))
                and np.all(points[:, 1:] <= dims[points[:, 0] - 1]), "IJK range")
    # A diagonal can be absent only at a block corner. Its value is reconstructed
    # from the two face neighbors. Missing interior links would silently change the stencil.
    zone, i, j, _ = donor.astype(np.int64).T
    ni, nj = dims[zone - 1, :2].T
    for v in range(4):
        corner = (i == (ni if v % 2 else 1)) & (j == (nj if v // 2 else 1))
        require(np.all(valid[:, 5 + v] | corner), "missing diagonal away from block corner")
    return dims, offsets, mask, rec, donor, slots, param


def install(solver, filename):
    comm = solver.comm
    lib = solver.adflow
    api = lib.preprocessingapi
    dims, offsets, mask, rec, donor, slots, param = _load_two_stage(filename, solver.getOption("gridFile"))
    valid = slots >= 0
    # Store 8 shape functions per receptor, not 8 donor weights.
    bits=np.array([[v%2,(v//2)%2,v//4] for v in range(8)])
    basis=np.where(bits[None,:,:],param[:,None,:],1-param[:,None,:]).prod(2)
    # Chain rule for the implicit PC. Runtime interpolation still uses both stages.
    pc=np.zeros(slots.shape)
    for v in range(4):
        part=0.25*(basis[:,v]+basis[:,v+4])
        corner=~valid[:,5+v]
        pc[:,0]+=part
        pc[:,1+v%2]+=part*(1+0.5*corner)
        pc[:,3+v//2]+=part*(1+0.5*corner)
        pc[:,5+v]=part*(~corner)
    require(np.all(pc>=0) and np.max(abs(pc.sum(1)-1))<1e-14, "constant state")
    names = {int(z): int(name.lower().removeprefix("zone")) for name,z in solver.CGNSZoneNameIDs.items()}
    require(sorted(names.values())==list(range(1,len(dims)+1)), "zone identities")
    local = api.dcilayout(lib.block.ndom).T.copy()
    local[:,0] = [names[z] for z in local[:,0]]
    # Only the partition boxes are gathered, never local cell arrays or solutions.
    layouts = comm.allgather(local)
    layers = max(int(t[3]+t[6]-1) for layout in layouts for t in layout)
    require(np.all(dims[:,2]==1) and layers==1,"expected a single spanwise layer")
    def indices(t):
        b,i,j,k=t.astype(np.int64).T-1
        require(np.all((b>=0)&(b<len(dims))) and np.all(t[:,1:]>=1) and np.all(t[:,1:]<=dims[b]),"IJK range")
        return offsets[b]+i+dims[b,0]*(j+dims[b,1]*k)

    rid,did=indices(rec),indices(donor)
    require(np.array_equal(np.sort(rid),np.flatnonzero(mask==-1)) and np.all(mask[did]==1),
            "fringes must be covered exactly once, hosts must be SOLVE")
    # Physical indices refer to unpartitioned CGNS zones.
    loc=np.full((len(mask),5),-1,np.int32)
    owned=[]
    for rank,layout in enumerate(layouts):
        for d,(b,i,j,k,ni,nj,nk) in enumerate(layout,1):
            xyz=np.indices((ni,nj,nk),dtype=np.int32).reshape(3,-1,order="F").T
            ids=indices(np.column_stack((np.full(len(xyz),b),xyz+[i,j,k])))
            require(np.all(loc[ids,0]==-1),"overlapping ownership")
            loc[ids,:2]=rank,d
            loc[ids,2:]=xyz+2
            if rank==comm.rank:
                owned.append(ids)
    require((loc[:,0]>=0).all(),"unowned cell")
    owned=np.concatenate(owned)
    require(len(owned)==lib.adjointvars.ncellslocal[0],"local cell count")
    rrank,drank=loc[rid,0],loc[did,0]
    require(np.array_equal(did,slots[:,0]),"slot 0 must be host")
    # Deduplicate (destination rank, physical source cell) for this partition.
    codes=np.broadcast_to(rrank[:,None].astype(np.int64),slots.shape)[valid]*len(mask)+slots[valid]
    requests,inv=np.unique(codes,return_inverse=True)
    to,cid=np.divmod(requests,len(mask))
    sender=loc[cid,0]
    same=np.flatnonzero((to==comm.rank)&(sender==comm.rank))
    def ordered(peers,selected):
        rows=np.flatnonzero(selected&(peers!=comm.rank))
        rows=rows[np.argsort(peers[rows],kind="stable")]
        return np.r_[rows,same],np.bincount(peers[rows],minlength=comm.size).astype(np.int32)
    sends,sc=ordered(to,sender==comm.rank)
    recvs,rc=ordered(sender,to==comm.rank)
    require(np.array_equal(comm.alltoall(sc.tolist()),rc),"MPI count mismatch")
    position=np.zeros(len(requests),np.int32)
    position[recvs]=np.arange(1,len(recvs)+1)
    slots_rx=np.zeros_like(slots,np.int32)
    slots_rx[valid]=position[inv.ravel()]
    local_rows=(rrank==comm.rank)
    require(np.array_equal(slots_rx[local_rows]>0,valid[local_rows]),"receive slot mismatch")
    # PETSc row indices follow rank then local block and Fortran physical order.
    global_id=np.empty(len(mask),np.int32)
    global_id[np.concatenate(comm.allgather(owned))]=np.arange(len(mask))
    columns=np.full((len(mask),9),-1,np.int32)
    columns[global_id[rid]]=np.where(valid,global_id[slots],-1)
    weights=np.zeros((len(mask),9))
    weights[global_id[rid]]=pc
    api.dciinit(mask[owned].astype(np.int32),loc[cid[sends],1:].T,loc[rid[local_rows],1:].T,
                sc,rc,columns.T,weights.T,slots_rx[local_rows].T,basis[local_rows].T)
    loaded,counts,_=api.dcireadback(len(owned))
    require(comm.allreduce(int(np.count_nonzero(loaded!=mask[owned])))==0,"iblank readback")
    solver.externalDCI=dict(owned=owned, mask=mask, rid=rid, did=did, dims=dims, offsets=offsets,
                            rrank=rrank,drank=drank, layers=layers,slots=slots,pc=pc,basis=basis,
                            remote_links=int(np.sum((loc[slots,0]!=rrank[:,None])&valid)),
                            remote_values=int(np.sum(sender!=to)),
                            digest=sha256(Path(filename).read_bytes()).hexdigest())
