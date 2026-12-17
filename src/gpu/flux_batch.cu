#include "flux_batch.cuh"
#include <algorithm>
#include <vector>

namespace flux_batch {
Plan plan{};
namespace {
std::vector<Storage> blocks;
std::vector<Tile> faces, padded, halo, nodes;
std::vector<double *> wallDest;
std::vector<double> wallData;

void append(std::vector<Tile> &v, int b, int n) {
    for (int i=0;i<n;i+=threads) v.push_back({b,i});
}
Schedule upload(const std::vector<Tile> &v) {
    return {int(v.size()),residentAlloc<Tile>(v.size(),v.data())};
}
} // namespace
} // namespace flux_batch

extern "C" void adf_register_flux(int nn, const int8_t *pi, const int8_t *pj, const int8_t *pk,
    int boundaryCount, const int *wallMap, double *const *targets,
    int viscous, int eddy, int scale, double c2, double c4, double sslim, double plim,
    double clim2, double acoustic, double adis, double eps, double pr, double prt) {
    using namespace flux_batch;
    const int idx=nn-1;
    if (idx==0) {
        plan={};
        blocks.clear();
        faces.clear(); padded.clear(); halo.clear(); nodes.clear();
        wallDest.clear();
        plan.param={viscous,eddy,scale,c2,c4,sslim,plim,clim2,acoustic,adis,eps,pr,prt};
    }
    const RBlock &r=hostBlock(idx);
    const int x=r.nx, y=r.ny, z=r.nz;
    const int fi=(x+1)*y*z, fj=x*(y+1)*z, fk=x*y*(z+1);
    const int nf=fi+fj+fk, nnodes=(x+1)*(y+1)*(z+1);
    Storage s{};
    s.por[0]=residentAlloc<int8_t>(fi,pi);
    s.por[1]=residentAlloc<int8_t>(fj,pj);
    s.por[2]=residentAlloc<int8_t>(fk,pk);
    // The three face evaluations are sequential. Reuse a single flux buffer,
    // and reuse the entropy field for nodal gradients after the JST gather.
    s.face=residentAlloc<double>(5*nf);
    if (viscous) s.scratch=residentAlloc<double>(std::max(r.pad,12*nnodes));
    if (boundaryCount>0) {
        std::vector<int> map(wallMap,wallMap+boundaryCount);
        for (int &id:map) {
            if (id<0) continue;
            double *const *dst=targets+9*id;
            id=int(wallDest.size()/9);
            wallDest.insert(wallDest.end(),dst,dst+9);
        }
        s.wallIndex=residentAlloc<int>(map.size(),map.data());
    }
    blocks.push_back(s);
    append(faces,idx,nf);
    append(padded,idx,r.pad);
    append(halo,idx,r.one);
    append(nodes,idx,nnodes);
    if (nn==blockCount()) {
        plan.faces=upload(faces);
        plan.padded=upload(padded);
        plan.halo=upload(halo);
        plan.nodes=upload(nodes);
        plan.storage=residentAlloc<Storage>(blocks.size(),blocks.data());
        wallData.resize(wallDest.size());
        if (!wallDest.empty()) plan.walls=residentAlloc<double>(wallDest.size());
        std::fprintf(stderr,"ADFLOW_FLUX_BATCH blocks=%d walls=%zu wall_d2h_B=%zu\n",
                     nn,wallDest.size()/9,wallDest.size()*sizeof(double));
    }
}

size_t wallTensorBytes() {
    return flux_batch::wallDest.size()*sizeof(double);
}

void downloadWalls() {
    using namespace flux_batch;
    if (wallDest.empty()) return;
    GPU_CHECK(cudaMemcpy(wallData.data(),plan.walls,wallData.size()*sizeof(double),cudaMemcpyDeviceToHost));
    for (size_t i=0;i<wallData.size();++i) *wallDest[i]=wallData[i];
}

#include "p1_partition.inc"
