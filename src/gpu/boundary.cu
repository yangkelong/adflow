#include "resident.cuh"
#include <vector>

// Full-block static SA path. Only the five flow components are updated here;
// the SA equation has its own boundary routine, just as in BCRoutines.F90.
bool usesSST();
namespace {
enum Kind { Symmetry = 1, Wall, Farfield, Extrap, Slip };
constexpr int threads = 128;
struct Vector { double x, y, z, rface; };
struct Params { double u,v,w,c,s,gm1,invGm1,energyFactor,constantPressure; bool sst; };
struct Tile {
    int block, first, count, base, width, di, dj, inward, offset, uniform;
    __device__ int index(int q) const { return base + (q%width)*di + (q/width)*dj; }
};
struct Pass {
    std::vector<Tile> tiles;
    Tile *device;
};
static Params params;
static std::vector<Pass> schedule[6];
static std::vector<Vector> geometry;
static const Vector *deviceGeometry;
__device__ inline void energy(const RBlock &b, int c, Params par) {
    const int n = b.pad;
    const double u = b.w[c+n], v = b.w[c+2*n], w = b.w[c+3*n];
    const double corr = par.sst ? (par.gm1-2./3.)*b.w[c]*b.w[c+5*n] : 0.;
    b.w[c+4*n] = par.energyFactor*(b.p[c]+corr) + 0.5*b.w[c]*(u*u+v*v+w*w);
}

template<int kind, bool second = false>
__global__ void boundary(const RBlock *blocks, const Tile *tiles, const Vector *vectors, Params par) {
    const Tile t = tiles[blockIdx.x];
    const int q = t.first + threadIdx.x;
    if (q >= t.count) return;
    const RBlock &b = blocks[t.block];
    const Vector g = vectors[t.offset + (t.uniform ? 0 : q)];
    const int n = b.pad, h = t.index(q), delta = t.inward;
    const int src = h + (second ? 2 : 1)*delta, dst = h - (second ? delta : 0);
    const double rho = b.w[src], u = b.w[src+n], v = b.w[src+2*n], w = b.w[src+3*n];
    const double pressure = b.p[src];
    double *state = b.w + dst;
    b.rlv[dst] = b.rlv[src];
    b.rev[dst] = kind == Wall ? -b.rev[src] : b.rev[src];

    if constexpr (kind == Symmetry) {
        const double vn = 2.0*(u*g.x + v*g.y + w*g.z);
        state[0] = rho;
        state[n] = u - vn*g.x;
        state[2*n] = v - vn*g.y;
        state[3*n] = w - vn*g.z;
        state[4*n] = b.w[src+4*n];
        b.gamma[dst] = b.gamma[src];
        b.p[dst] = pressure;
        return;
    } else if constexpr (kind == Slip) {
        const double vn = 2.0*(u*g.x + v*g.y + w*g.z);
        state[0]=rho;
        state[n]=u-vn*g.x;
        state[2*n]=v-vn*g.y;
        state[3*n]=w-vn*g.z;
        b.p[dst]=pressure;
    } else if constexpr (kind == Wall) {
        state[0] = rho;
        state[n] = -u + 2.0*g.x;
        state[2*n] = -v + 2.0*g.y;
        state[3*n] = -w + 2.0*g.z;
        double p = par.constantPressure ? pressure-(par.sst?(4./3.)*rho*b.w[src+5*n]:0.) : 2.0*pressure-b.p[src+delta];
        b.p[dst] = p <= 0.0 ? pressure : p;
    } else if constexpr (kind == Farfield) {
        const double q0 = par.u*g.x + par.v*g.y + par.w*g.z;
        const double vn = q0 - g.rface;
        const double qe = u*g.x + v*g.y + w*g.z;
        const double gamma = b.gamma[src];
        const double ce = sqrt(gamma*pressure*(1.0/rho));
        const double ac1 = vn > -par.c ? qe + 2.0*par.invGm1*ce : q0 + 2.0*par.invGm1*par.c;
        const double ac2 = vn >  par.c ? qe - 2.0*par.invGm1*ce : q0 - 2.0*par.invGm1*par.c;
        const double qf = 0.5*(ac1+ac2), cf = 0.25*(ac1-ac2)*par.gm1;
        const double dif = qf - (vn > 0.0 ? qe : q0);
        state[n] = (vn > 0.0 ? u : par.u) + dif*g.x;
        state[2*n] = (vn > 0.0 ? v : par.v) + dif*g.y;
        state[3*n] = (vn > 0.0 ? w : par.w) + dif*g.z;
        const double sf = vn > 0.0 ? pow(rho,gamma)/pressure : par.s;
        const double cc = cf*cf/gamma;
        state[0] = pow(sf*cc,par.invGm1);
        b.p[dst] = state[0]*cc;
    } else {
        state[0] = fmax(0.5*rho, 2.0*rho-b.w[src+delta]);
        state[n] = 2.0*u-b.w[src+delta+n];
        state[2*n] = 2.0*v-b.w[src+delta+2*n];
        state[3*n] = 2.0*w-b.w[src+delta+3*n];
        b.p[dst] = fmax(0.5*pressure,2.0*pressure-b.p[src+delta]);
    }
    energy(b,dst,par);
    // extrapolate2ndHalo, operating on the same normal line.
    const int outer = dst-delta;
    b.w[outer] = fmax(0.5*state[0], 2.0*state[0]-rho);
    b.w[outer+n] = 2.0*state[n]-u;
    b.w[outer+2*n] = 2.0*state[2*n]-v;
    b.w[outer+3*n] = 2.0*state[3*n]-w;
    b.p[outer] = fmax(0.5*b.p[dst], 2.0*b.p[dst]-pressure);
    b.rlv[outer] = b.rlv[dst];
    b.rev[outer] = b.rev[dst];
    energy(b,outer,par);
}

template<int kind, bool second = false>
void launch() {
    for (const auto &pass : schedule[kind]) {
        boundary<kind,second><<<pass.tiles.size(),threads>>>(deviceBlocks(),pass.device,deviceGeometry,params);
        GPU_CHECK(cudaGetLastError());
    }
}

} // namespace

extern "C" void adf_resident_bc(int nn, int nblocks, int count, const int *meta,
                                const double *values, const double *par,
                                double *w, double *pressure, double *mu) {
    if (nn == 1) {
        params = {par[0],par[1],par[2],par[3],par[4],par[5],par[6],par[7],par[8],usesSST()};
        for (auto &list : schedule) list.clear();
        geometry.clear();
    }
    const RBlock &b = hostBlock(nn-1);
    const int extent[] = {b.nx,b.ny,b.nz};
    const int stride[] = {1,b.nx+4,(b.nx+4)*(b.ny+4)};
    int ordinals[6] = {};
    for (int m = 0; m < count; ++m, meta += 10) {
        const int kind = meta[0], side = meta[1]-1, d = side/2;
        const int a = d == 0 ? 1 : 0, t = d == 2 ? 1 : 2;
        const int i0 = meta[2], j0 = meta[4];
        const int width = meta[3]-i0+1, rows = meta[5]-j0+1, n = width*rows;
        const int halo = side%2 ? extent[d]+2 : 1;
        const int delta = side%2 ? -stride[d] : stride[d];
        const int base = halo*stride[d]+i0*stride[a]+j0*stride[t];
        // Separate launches preserve nBocos order where extended subface
        // ranges share edges and corners.
        const int id = ordinals[kind]++;
        auto &passes = schedule[kind];
        if (int(passes.size()) <= id) passes.resize(id+1);
        bool uniform = true;
        for (int i = 4; i < 4*n; ++i) {
            if (values[i] != values[i%4]) { uniform = false; break; }
        }
        const int offset = int(geometry.size());
        for (int q = 0; q < (uniform ? 1 : n); ++q) {
            const double *g = values+4*q;
            geometry.push_back({g[0],g[1],g[2],g[3]});
        }
        values += 4*n;
        for (int q = 0; q < n; q += threads)
            passes[id].tiles.push_back({nn-1,q,n,base,width,stride[a],stride[t],delta,offset,int(uniform)});

    }
    if (nn != nblocks) return;
    deviceGeometry = residentAlloc<Vector>(geometry.size(),geometry.data());
    for (auto &list : schedule)
        for (auto &pass : list)
            pass.device = residentAlloc<Tile>(pass.tiles.size(),pass.tiles.data());
}

void batchBoundary() {
    // For nz=1, ww3 on kMin is ww1 on kMax. Finish both first layers
    // before mirroring the second. No host synchronization during capture.
    launch<Symmetry>();
    launch<Symmetry,true>();
    launch<Wall>();
    launch<Farfield>();
    launch<Extrap>();
    launch<Slip>();
}
