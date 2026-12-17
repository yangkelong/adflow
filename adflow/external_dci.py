"""Initialize static single-grid partition maps from HDF5 hosts or P1 CSR."""
from hashlib import sha256
from pathlib import Path

import numpy as np


def require(ok, what):
    if not ok:
        raise ValueError("External DCI: " + what)


def install(solver, filename):
    import h5py

    comm = solver.comm
    lib = solver.adflow
    api = lib.preprocessingapi
    csr = Path(filename).suffix == ".npz"
    if csr:
        from .weighted import load
        require(solver.getOption("computeBackend").lower()=="p1", "NPZ requires P1")
        data = load(filename)
        dims, mask = data["dims"], data["mask"]
        offsets = np.r_[0,np.cumsum(np.prod(dims,axis=1))]
        rid = data["receptor"]
        # The inherited CPU initialization and PETSc sparsity builder require
        # one SOLVE anchor. Resolve this only for setup. The GPU process uses
        # every original donor, including fringe dependencies, every exchange.
        did = data["donor"][data["offsets"][:-1]].copy()
        for _ in range(len(rid)):
            pending = np.flatnonzero(mask[did] == -1)
            if not len(pending):
                break
            owner = np.full(len(mask),-1,np.int32)
            owner[rid] = np.arange(len(rid))
            next_id = did[owner[did[pending]]]
            require(np.any(next_id!=did[pending]),"cyclic setup anchors")
            did[pending] = next_id
        require(np.all(mask[did]==1),"unresolved setup anchor")
        solver._p1_weights = filename
        del data
    else:
        with h5py.File(filename, "r") as f:
            require(f.attrs["mode"] == "host_only", "only host_only is supported")
            require(f.attrs["index_base"] == 1 and f.attrs["pointer_base"] == 0, "index convention")
            dims, offsets, mask, rec, host, donor, ptr, weights = (
                f[key][:] for key in ("dims", "block_ptr", "iblank", "receptor", "host", "donor", "row_ptr", "weight")
            )
    require(np.array_equal(offsets, np.r_[0, np.cumsum(np.prod(dims, axis=1))]), "block offsets")
    if not csr: require(np.array_equal(ptr, np.arange(len(rec)+1)) and len(weights)==len(rec)
            and np.all(weights==1) and np.array_equal(host, donor), "one unit-weight host per row required")
    require(len(mask)==offsets[-1] and np.isin(mask, [-1,0,1]).all(), "classification")
    names = {int(z): int(name.lower().removeprefix("zone")) for name,z in solver.CGNSZoneNameIDs.items()}
    require(sorted(names.values())==list(range(1,len(dims)+1)), "zone identities")
    local = api.dcilayout(lib.block.ndom).T.copy()
    local[:,0] = [names[z] for z in local[:,0]]
    # Only the partition boxes are gathered, never local cell arrays or solutions.
    layouts = comm.allgather(local)
    layers = max(int(t[3]+t[6]-1) for layout in layouts for t in layout)
    if csr:
        require(layers==dims[:,2].max(), "spanwise extent")
        layers = 1
    else:
        require(np.all(dims[:,2]==1) and layers >= 1, "expected a single-plane source")
    if layers > 1:
        # A unit-span extrusion preserves physical i,j and links within each plane.
        mask = np.concatenate([np.tile(mask[a:b],layers) for a,b in zip(offsets[:-1],offsets[1:])])
        rec, donor = (np.tile(t,(layers,1)) for t in (rec,donor))
        rec[:,3] = donor[:,3] = np.repeat(np.arange(1,layers+1),len(weights))
        dims[:,2]=layers
        offsets=offsets*layers

    def indices(t):
        b,i,j,k=t.astype(np.int64).T-1
        require(np.all((b>=0)&(b<len(dims))) and np.all(t[:,1:]>=1) and np.all(t[:,1:]<=dims[b]),"IJK range")
        return offsets[b]+i+dims[b,0]*(j+dims[b,1]*k)

    if not csr: rid,did=indices(rec),indices(donor)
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
    same=np.flatnonzero((rrank==comm.rank)&(drank==comm.rank))

    def ordered(peers,selected):
        rows=np.flatnonzero(selected&(peers!=comm.rank))
        rows=rows[np.argsort(peers[rows],kind="stable")]
        return np.r_[rows,same],np.bincount(peers[rows],minlength=comm.size).astype(np.int32)

    sends,sc=ordered(rrank,drank==comm.rank)
    recvs,rc=ordered(drank,rrank==comm.rank)
    require(np.array_equal(comm.alltoall(sc.tolist()),rc),"MPI count mismatch")
    # PETSc row indices follow rank then local block and Fortran physical order.
    global_id=np.empty(len(mask),np.int32)
    global_id[np.concatenate(comm.allgather(owned))]=np.arange(len(mask))
    columns=np.full(len(mask),-1,np.int32)
    columns[global_id[rid]]=global_id[did]
    api.dciinit(mask[owned].astype(np.int32),loc[did[sends],1:].T,loc[rid[recvs],1:].T,sc,rc,columns)
    loaded,counts,_=api.dcireadback(len(owned))
    require(comm.allreduce(int(np.count_nonzero(loaded!=mask[owned])))==0,"iblank readback")
    solver.externalDCI=dict(owned=owned, mask=mask, rid=rid, did=did, dims=dims, offsets=offsets,
                            rrank=rrank,drank=drank, layers=layers,
                            digest=sha256(Path(filename).read_bytes()).hexdigest())
