#include "p1_sst_private.cuh"
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>

void exchangeBlending();
namespace {
using p1_sst::BlockWork;
using p1_sst::Boundary;
using p1_sst::Face;
using p1_sst::Params;
using p1_sst::Row;
using p1_sst::Tile;
using p1_sst::Work;

struct State {
    Params params{};
    std::vector<BlockWork> blocks;
    std::vector<unsigned char> registered;
    std::vector<Tile> owned, one, lines[3];
    Tile *directions[3]{};
    BlockWork *deviceWork = nullptr;
    Tile *deviceOwned = nullptr, *deviceOne = nullptr;
    bool ready = false;
} state;

void require(bool ok, const char *message) {
    if (!ok) {
        std::fprintf(stderr,"p1_sst setup: %s\n",message);
        std::abort();
    }
}

Params makeParams(const double *values) {
    require(values!=nullptr,"missing parameter array");
    require(values[2]>0. && std::isfinite(values[2]),"production limiter must be positive and finite");
    require(std::isfinite(values[0]) && std::isfinite(values[1]),"freestream k/omega must be finite");
    Params p{};
    p.kInf = values[0];
    p.omegaInf = values[1];
    p.productionLimit = values[2];
    p.secondOrder = values[7]!=0.;
    p.relaxDiag = values[8];
    p.relaxUpdate = values[9];
    for(int i=0;i<3;i++) p.velocity[i]=values[3+i];
    p.vorticity=values[6]!=0.;
    const double rootBeta = std::sqrt(p1_sst::betaStar);
    p.gamma1 = p1_sst::beta1/p1_sst::betaStar
              -p1_sst::sigmaW1*p1_sst::kappa*p1_sst::kappa/rootBeta;
    p.gamma2 = p1_sst::beta2/p1_sst::betaStar
              -p1_sst::sigmaW2*p1_sst::kappa*p1_sst::kappa/rootBeta;
    p.omegaFloor = std::fmax(1.e-5*p.omegaInf,p1_sst::tiny);
    return p;
}

void initializeBlocks() {
    const int n = blockCount();
    state.blocks.clear();
    state.blocks.resize(n);
    state.registered.assign(n,0);
    for(auto &group:state.lines) group.clear();
    state.owned.clear();
    state.one.clear();
    state.deviceWork = nullptr;
    state.deviceOwned = state.deviceOne = nullptr;
    state.ready = false;
}

void ready() {
    if (state.ready) return;
    const int n = blockCount();
    require(int(state.blocks.size())==n && n>0,"block registration is incomplete");
    for (int b=0; b<n; ++b) require(state.registered[b]!=0,"a block was not registered");
    state.deviceWork = residentAlloc<BlockWork>(state.blocks.size(),state.blocks.data());
    state.deviceOwned = residentAlloc<Tile>(state.owned.size(),state.owned.data());
    state.deviceOne = residentAlloc<Tile>(state.one.size(),state.one.data());
    for(int d=0;d<3;d++)
        state.directions[d]=residentAlloc<Tile>(state.lines[d].size(),state.lines[d].data());
    state.ready = true;
}

} // namespace

extern "C" void p1_sst_setup(int nn, int count, const int *meta, const double *params) {
    if (nn==1 || state.blocks.empty()) initializeBlocks();
    state.params = makeParams(params);
    const int id = nn-1;
    require(id>=0 && id<blockCount(),"invalid block number");
    require(!state.registered[id],"duplicate block registration");
    require(count>=0 && (count==0 || meta!=nullptr),"invalid boundary metadata");
    const RBlock &b = hostBlock(id);
    require(b.n>0 && b.one>0 && b.pad>0,"invalid resident block extents");
    require(b.w && b.dw && b.rlv && b.rev && b.d2wall && b.dtl && b.vol && b.volRef,
            "missing resident state, viscosity, distance, time step, or volume");
    require(b.si && b.sj && b.sk && b.iblank,"missing resident metrics or iblank");

    double *memory = residentAlloc<double>(b.one+19ull*b.n);
    Work work{};
    work.cross = memory;
    work.production = work.cross+b.one;
    work.rhs = work.production+b.n;
    work.diag = work.rhs+2*b.n;
    work.lo = work.diag+2*b.n;
    work.hi = work.lo+6*b.n;
    work.pivot = work.hi+6*b.n;
    std::vector<unsigned char> wall(b.pad,0);
    for (int q=0; q<b.n; q+=p1_sst::threads) state.owned.push_back({id,q});
    for (int q=0; q<b.one; q+=p1_sst::threads) state.one.push_back({id,q});

    std::vector<Face> faces;
    std::vector<Row> rows;
    const int extent[3] = {b.nx,b.ny,b.nz};
    for(int d=0;d<3;++d)
        for(int q=0;q<b.n/extent[d];q+=p1_sst::threads) state.lines[d].push_back({id,q});
    const int stride[3] = {1,b.nx+4,(b.nx+4)*(b.ny+4)};
    for (int m=0; m<count; ++m) {
        const int *t = meta+6*m;
        const int kind = t[5];
        if (kind<1 || kind>4) continue;
        const int side = t[0]-1;
        require(side>=0 && side<6,"invalid BCFaceID");
        const int d = side/2, plus = side%2;
        const int a = d==0 ? 1 : 0, z = d==2 ? 1 : 2;
        const int i0 = t[1], i1 = t[2], j0 = t[3], j1 = t[4];
        require(i1>=i0 && j1>=j0,"empty or reversed boundary subface");
        const int normal = plus ? extent[d]+2 : 1;
        const int inward = plus ? -stride[d] : stride[d];
        const int base = normal*stride[d]+i0*stride[a]+j0*stride[z];
        const int first = int(rows.size());
        for (int j=j0; j<=j1; ++j) {
            for (int i=i0; i<=i1; ++i) {
                const int ghost = base+(i-i0)*stride[a]+(j-j0)*stride[z];
                require(ghost>=0 && ghost<b.pad,"boundary address is outside the block");
                const int gi = ghost%(b.nx+4);
                const int gj = ghost/(b.nx+4)%(b.ny+4);
                const int gk = ghost/((b.nx+4)*(b.ny+4));
                const int step = plus ? -1 : 1;
                const int ci = gi+(d==0 ? step : 0)-2;
                const int cj = gj+(d==1 ? step : 0)-2;
                const int ck = gk+(d==2 ? step : 0)-2;
                const int distance = (ci<0 ? 0 : (ci>=b.nx ? b.nx-1 : ci))
                    +b.nx*((cj<0 ? 0 : (cj>=b.ny ? b.ny-1 : cj))
                    +b.ny*(ck<0 ? 0 : (ck>=b.nz ? b.nz-1 : ck)));
                if(kind==2) wall[ghost]=1;
                rows.push_back({ghost,inward,side,distance});
            }
        }
        faces.push_back({first,int(rows.size())-first,kind});
    }
    work.wall=residentAlloc<unsigned char>(b.pad,wall.data());
    Boundary boundary{};
    boundary.nface = int(faces.size());
    boundary.faces = residentAlloc<Face>(faces.size(),faces.data());
    boundary.rows = residentAlloc<Row>(rows.size(),rows.data());
    state.blocks[id] = {work,boundary};
    state.registered[id] = 1;
    bool complete = true;
    for (unsigned char present : state.registered) complete = complete && present!=0;
    if (complete) ready();
}

void sstEddy() {
    ready();
    if (state.owned.empty()) return;
    p1_sst::eddyBatch<<<int(state.owned.size()),p1_sst::threads>>>(
        deviceBlocks(),state.deviceOwned,state.params);
    GPU_CHECK(cudaGetLastError());
}

void sstBC() {
    ready();
    p1_sst::boundaryBatch<<<blockCount(),256>>>(deviceBlocks(),state.deviceWork,state.params);
    GPU_CHECK(cudaGetLastError());
}

void sstSolve() {
    ready();
    if (state.owned.empty()) return;
    p1_sst::blendBatch<<<int(state.one.size()),p1_sst::threads>>>(
        deviceBlocks(),state.deviceWork,state.deviceOne,state.params);
    GPU_CHECK(cudaGetLastError());
    p1_sst::blendBoundary<<<blockCount(),256>>>(deviceBlocks(),state.deviceWork);
    GPU_CHECK(cudaGetLastError());
    exchangeBlending();
    p1_sst::assembleBatch<<<int(state.owned.size()),p1_sst::threads>>>(
        deviceBlocks(),state.deviceWork,state.deviceOwned,state.params);
    GPU_CHECK(cudaGetLastError());
    p1_sst::sweep<1><<<state.lines[1].size(),p1_sst::threads>>>(deviceBlocks(),state.deviceWork,state.directions[1]);
    p1_sst::sweep<0><<<state.lines[0].size(),p1_sst::threads>>>(deviceBlocks(),state.deviceWork,state.directions[0]);
    p1_sst::sweep<2><<<state.lines[2].size(),p1_sst::threads>>>(deviceBlocks(),state.deviceWork,state.directions[2]);
    GPU_CHECK(cudaGetLastError());
    p1_sst::updateBatch<<<int(state.owned.size()),p1_sst::threads>>>(
        deviceBlocks(),state.deviceWork,state.deviceOwned,state.params);
    GPU_CHECK(cudaGetLastError());
}
