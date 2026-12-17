// Static fine-grid Spalart-Allmaras operator for ADflow.
// state/mu/vol/volRef/iblank include two halos. A metric has one halo
// transverse to its face. All work arrays use only the physical cells.
#include "gpu_common.cuh"
#include "resident.cuh"
#include <cmath>
#include <vector>

struct SAParams { // Mirrors the BIND(C) type in turbulence/sa.F90.
    int strainProd, ft2, approx, order2;
    double cv13, kar2Inv, cw36, cb3Inv, cb1, cb2, cw1, cw2, ct3, ct4;
    double omega[3], diagFactor, updateFactor;
};

namespace {
struct Grid {
    int nx, ny, nz, cells, padded;
    const double *w, *mu, *vol, *volRef, *area[3], *distance;
    const int *iblank;
    const double *bc;

    __device__ int halo(int i, int j, int k) const {
        return (i + 2) + (nx + 4) * ((j + 2) + (ny + 4) * (k + 2));
    }
};

struct Work {
    // The first two output planes are dw(itu1) and scratch(idvt).
    // In solve mode also return w(itu1) and rev after all three sweeps.
    double *output;
    double *diag, *mask, *lower, *upper, *pivot;
    double *dwSA, *qSA, *rev; // direct two-halo outputs in resident mode
};

__device__ inline double square(double x) { return x*x; }
__device__ inline double sixthPower(double x) {
    const double x3 = x*x*x;
    return x3*x3;
}

// Exactly the slope selection and order of the two corrections in
// turbAdvection. left identifies the low-index cell of the upwind pair.
__device__ inline double difference(const double *q, int h, int s,
                                    bool positive, bool order2) {
    const int left = positive ? h-s : h;
    const double d = q[left+s] - q[left];
    if (!order2) return d;
    const double dp = q[left+2*s] - q[left+s];
    const double dm = q[left] - q[left-s];
    const double half = positive ? 0.5 : -0.5;
    double result = d;
    if (d*dp > 0.) result += half * (fabs(d) < fabs(dp) ? d : dp);
    if (d*dm > 0.) result -= half * (fabs(d) < fabs(dm) ? d : dm);
    return result;
}

template<bool Solve>
__device__ inline void source(const SAParams &p, double strength, double nu,
                              double distance, double q, double &rhs, double &diag) {
    const double invD2 = 1./square(distance);
    const double chi = q/nu;
    const double chi2 = chi*chi;
    const double chi3 = chi*chi2;
    const double fv1 = chi3/(chi3 + p.cv13);
    const double fv2 = 1. - chi/(1. + chi*fv1);
    const double ft2 = p.ft2 ? p.ct3 * exp(-p.ct4*chi2) : 0.;
    const double sst = fmax(strength + q*fv2*p.kar2Inv*invD2, 1.e-10);
    const double r = fmin(q*p.kar2Inv*invD2/sst, 10.);
    const double g = r + p.cw2 * (sixthPower(r) - r);
    const double g6 = sixthPower(g);
    const double weight = pow((1. + p.cw36)/(g6 + p.cw36), 1./6.);
    const double t1 = p.approx ? 0. : p.cb1 * (1. - ft2) * strength;
    const double t2 = invD2 * (p.kar2Inv*p.cb1*((1. - ft2)*fv2 + ft2) - p.cw1*(g*weight));
    rhs = (t1 + t2*q)*q;
    if constexpr (Solve) {
        const double dfv1 = 3.*chi2*p.cv13 / square(chi3 + p.cv13);
        const double dfv2 = (chi2*dfv1 - 1.) / (nu*square(1. + chi*fv1));
        const double dft2 = -2.*p.ct4*chi*ft2/nu;
        const double dr = (1. - r*(fv2 + q*dfv2)) * p.kar2Inv*invD2/sst;
        const double dg = (1. - p.cw2 + 6.*p.cw2*(square(square(r))*r))*dr;
        const double dfw = (p.cw36/(g6 + p.cw36))*weight*dg;
        diag = fmax(-2.*t2*q - invD2*q*q *
                    (p.cb1*p.kar2Inv*(dfv2 - ft2*dfv2 - fv2*dft2 + dft2) - p.cw1*dfw), 0.);
    }
}

// One thread computes the complete SA row. Generate the off-diagonal
// coefficients while the face metrics are live, before updating any cell.
template<bool Solve, bool Resident>
__device__ inline void assembleCell(const Grid &a, const SAParams &p, const Work &work, int cell) {
    if (cell >= a.cells) return;
    const int nx = a.nx, ny = a.ny, nz = a.nz;
    const int i = cell % nx, j = cell / nx % ny, k = cell / (nx*ny);
    const int h = a.halo(i,j,k);
    const int pos[3] = {i,j,k};
    const int dim[3] = {nx,ny,nz};
    const int stride[3] = {1, nx+4, (nx+4)*(ny+4)};
    const int line[3] = {j + ny*k, ny*nz + i + nx*k, ny*nz + nx*nz + i + nx*j};
    const double *q = a.w + 5*a.padded;
    const double nu = a.mu[h] / a.w[h];
    const double volume = a.vol[h], vi = 1./volume;
    const double blank = fmax(double(a.iblank[h]), 0.);
    double grad[3][3] = {};
    double vel[3], cm[3], cp[3];

    #pragma unroll
    for (int d=0; d<3; ++d) {
        const int s = stride[d];
        const int ni = nx+2+(d==0), nj = ny+2+(d==1), nk = nz+2+(d==2);
        const int face = i+1+(d==0) + ni*(j+1+(d==1) + nj*(k+1+(d==2)));
        const int step = d==0 ? 1 : (d==1 ? ni : ni*nj);
        const double vm = 2./(volume+a.vol[h-s]), vp = 2./(volume+a.vol[h+s]);
        double tm = 0., tp = 0., uu = 0.;
        #pragma unroll
        for (int c=0; c<3; ++c) {
            const double *area = a.area[d] + c*(ni*nj*nk);
            const double m = area[face-step], b = area[face];
            #pragma unroll
            for (int u=0; u<3; ++u) {
                const double *v = a.w + (u+1)*a.padded;
                grad[u][c] += v[h+s]*b;
                grad[u][c] -= v[h-s]*m;
            }
            const double normal = 0.5*(b+m)*vi;
            uu += normal * a.w[h + (c+1)*a.padded];
            tm += (m*vm)*normal;
            tp += (b*vp)*normal;
        }
        vel[d] = uu;
        const double cnud = -p.cb2*q[h]*p.cb3Inv;
        const double nutm = 0.5*(q[h-s] + q[h]), nutp = 0.5*(q[h+s] + q[h]);
        const double num = 0.5*(a.mu[h-s]/a.w[h-s] + nu);
        const double nup = 0.5*(a.mu[h+s]/a.w[h+s] + nu);
        cm[d] = fmax((num + (1.+p.cb2)*nutm)*tm*p.cb3Inv + tm*cnud, 0.);
        cp[d] = fmax((nup + (1.+p.cb2)*nutp)*tp*p.cb3Inv + tp*cnud, 0.);
        if constexpr (Solve) {
            work.lower[cell + d*a.cells] = (-cm[d] - fmax(uu,0.))*blank;
            work.upper[cell + d*a.cells] = (-cp[d] + fmin(uu,0.))*blank;
        }
    }

    const double fact = 0.25/volume;
    double strength;
    if (p.strainProd) {
        const double xx = 2.*fact*grad[0][0], yy = 2.*fact*grad[1][1], zz = 2.*fact*grad[2][2];
        const double xy = fact*(grad[0][1]+grad[1][0]), xz = fact*(grad[0][2]+grad[2][0]);
        const double yz = fact*(grad[1][2]+grad[2][1]);
        const double mag = 2.*(xy*xy + xz*xz + yz*yz) + xx*xx + yy*yy + zz*zz;
        strength = sqrt(2.*mag - (2./3.)*square(xx + yy + zz));
    } else {
        const double x = 2.*fact*(grad[2][1]-grad[1][2]) - 2.*p.omega[0];
        const double y = 2.*fact*(grad[0][2]-grad[2][0]) - 2.*p.omega[1];
        const double z = 2.*fact*(grad[1][0]-grad[0][1]) - 2.*p.omega[2];
        strength = sqrt(x*x + y*y + z*z);
    }
    double rhs, diag = 0.;
    source<Solve>(p, strength, nu, a.distance[cell], q[h], rhs, diag);
    // Match the Fortran accumulation order: advection k,j,i then
    // viscous contributions k,j,i. The single-layer case has both ends.
    #pragma unroll
    for (int d=2; d>=0; --d) {
        const bool positive = vel[d] > 0.;
        rhs -= vel[d]*difference(q, h, stride[d], positive, p.order2);
        if constexpr (Solve) {
            diag += fabs(vel[d]);
            if (pos[d] == (positive ? 0 : dim[d]-1)) {
                diag += fabs(vel[d]) * fmax(a.bc[2*line[d]+(!positive)], 0.);
            }
        }
    }
    #pragma unroll
    for (int d=2; d>=0; --d) {
        const double total = cm[d]+cp[d];
        rhs = rhs + cm[d]*q[h-stride[d]] - total*q[h] + cp[d]*q[h+stride[d]];
        if constexpr (Solve) {
            diag += total;
            // saViscous uses IF / ELSE IF, not two independent tests.
            if (pos[d]==0) diag += cm[d]*fmax(a.bc[2*line[d]], 0.);
            else if (pos[d]==dim[d]-1) diag += cp[d]*fmax(a.bc[2*line[d]+1], 0.);
        }
    }
    if constexpr (Resident) work.dwSA[h] = -a.volRef[h]*rhs*blank;
    else work.output[cell] = -a.volRef[h]*rhs*blank;
    if constexpr (!Resident || Solve) work.output[cell + a.cells] = rhs;
    if constexpr (Solve) {
        work.diag[cell] = p.diagFactor*diag;
        work.mask[cell] = blank;
    }
}

template<bool Solve>
__global__ void assemble(Grid a, SAParams p, Work work) {
    assembleCell<Solve,false>(a,p,work,blockIdx.x*blockDim.x+threadIdx.x);
}

// DDADI uses reverse elimination then forward substitution, one thread
// per independent line. Preserve the diagonal rescaling between sweeps.
template<int D, bool Resident>
__device__ inline void sweepLine(const Grid &a, const SAParams &p, const Work &work, int line) {
    const int n = D==0 ? a.nx : (D==1 ? a.ny : a.nz);
    const int stride = D==0 ? 1 : (D==1 ? a.nx : a.nx*a.ny);
    if (line >= a.cells/n) return;
    const int start = (line/stride)*n*stride + line%stride;
    const int end = start + (n-1)*stride;
    double *rhs = work.output + a.cells;
    const double *lo = work.lower + D*a.cells, *hi = work.upper + D*a.cells;
    double c = work.diag[end], f = rhs[end]*work.mask[end];
    work.pivot[end] = c;
    rhs[end] = f;
    for (int t=end-stride; t>=start; t-=stride) {
        const double ratio = hi[t]/c;
        c = work.diag[t] - ratio*lo[t+stride];
        f = rhs[t]*work.mask[t] - ratio*f;
        work.pivot[t] = c;
        rhs[t] = f;
    }
    double solution = 0.;
    for (int t=start; t<=end; t+=stride) {
        const double value = (t==start ? rhs[t] : rhs[t]-lo[t]*solution);
        solution = value/work.pivot[t];
        if constexpr (D==2) {
            rhs[t] = solution;
            const int h = a.halo(line%a.nx, line/a.nx, (t-start)/stride);
            const double q = fmax(a.w[5*a.padded+h] + p.updateFactor*solution, 0.);
            const double rhoQ = q*a.w[h], chi = rhoQ/a.mu[h], chi3 = chi*chi*chi;
            if constexpr (Resident) {
                work.qSA[h] = q;
                work.rev[h] = (chi3/(chi3+p.cv13))*rhoQ;
            } else {
                work.output[t + 2*a.cells] = q;
                work.output[t + 3*a.cells] = (chi3/(chi3+p.cv13))*rhoQ;
            }
        } else {
            rhs[t] = solution*work.diag[t];
        }
    }
}

template<int D>
__global__ void sweep(Grid a, SAParams p, Work work) {
    sweepLine<D,false>(a,p,work,blockIdx.x*blockDim.x+threadIdx.x);
}
} // namespace

extern "C" void adflow_gpu_sa(int nx, int ny, int nz, int solve, const SAParams *p,
                               const double *state, const double *mu, const double *vol,
                               const double *volRef, const double *si, const double *sj,
                               const double *sk, const double *distance, const int *mask,
                               const double *bc, double *out) {
    GpuStage s(solve ? "sa_solve" : "sa_residual");
    const int cells = nx*ny*nz;
    const int padded = (nx+4)*(ny+4)*(nz+4);
    Grid a{nx, ny, nz, cells, padded,
           s.in(state, 6ull*padded), s.in(mu, padded),
           s.fixed(vol, padded), s.fixed(volRef, padded),
           {s.fixed(si, 3ull*(nx+3)*(ny+2)*(nz+2)),
            s.fixed(sj, 3ull*(nx+2)*(ny+3)*(nz+2)),
            s.fixed(sk, 3ull*(nx+2)*(ny+2)*(nz+3))},
           s.fixed(distance, cells), s.in(mask, padded), nullptr};
    const size_t count = (solve ? 4ull : 2ull)*cells;
    Work work{};
    work.output = s.alloc<double>(count);
    constexpr int threads = 128;
    const int blocks = (cells+threads-1)/threads;
    if (solve) {
        a.bc = s.in(bc, 2ull*(ny*nz + nx*nz + nx*ny));
        work.diag = s.alloc<double>(9ull*cells);
        work.mask = work.diag + cells;
        work.lower = work.mask + cells;
        work.upper = work.lower + 3*cells;
        work.pivot = work.upper + 3*cells;
        assemble<true><<<blocks,threads>>>(a,*p,work);
        GPU_CHECK(cudaGetLastError());
        sweep<1><<<(nx*nz+threads-1)/threads,threads>>>(a,*p,work);
        GPU_CHECK(cudaGetLastError());
        sweep<0><<<(ny*nz+threads-1)/threads,threads>>>(a,*p,work);
        GPU_CHECK(cudaGetLastError());
        sweep<2><<<(nx*ny+threads-1)/threads,threads>>>(a,*p,work);
    } else {
        assemble<false><<<blocks,threads>>>(a,*p,work);
    }
    GPU_CHECK(cudaGetLastError());
    s.out(out,work.output,count);
    s.finish();
}

// Resident execution. All tiles from one phase of the DDADI solve are
// launched together. Sweep tiles contain complete independent lines,
// so there is no change to the arithmetic along any line.
namespace {
struct SAFace {
    int start, count, wall, copyInterface;
};
struct SABoundary {
    int ghost, inward;
    double matrix, value;
};
struct SAResident {
    Grid a;
    Work work;
    SAParams params;
    int nface;
    const SAFace *faces;
    SABoundary *rows;
};
struct SATile { int block, first; };
enum { I_LINES, J_LINES, K_LINES, CELLS, NUM_LISTS };
constexpr int tileWidth[NUM_LISTS] = {32,32,128,128};
struct SABatch {
    SAResident *blocks;
    SATile *tiles[NUM_LISTS];
    int count[NUM_LISTS];
};
SABatch batch{};

template<bool Solve>
__global__ void assembleBatch(const SAResident *blocks, const SATile *tiles) {
    const SATile job = tiles[blockIdx.x];
    const SAResident &b = blocks[job.block];
    assembleCell<Solve,true>(b.a,b.params,b.work,job.first+threadIdx.x);
}

template<int D>
__global__ void sweepBatch(const SAResident *blocks, const SATile *tiles) {
    const SATile job = tiles[blockIdx.x];
    const SAResident &b = blocks[job.block];
    sweepLine<D,true>(b.a,b.params,b.work,job.first+threadIdx.x);
}

__global__ void eddyBatch(const SAResident *blocks, const SATile *tiles) {
    const SATile job = tiles[blockIdx.x];
    const SAResident &b = blocks[job.block];
    const Grid &a = b.a;
    const int cell = job.first+threadIdx.x;
    if (cell>=a.cells) return;
    const int h = a.halo(cell%a.nx, cell/a.nx%a.ny, cell/(a.nx*a.ny));
    const double rhoQ = b.work.qSA[h]*a.w[h], chi = rhoQ/a.mu[h], chi3 = chi*chi*chi;
    b.work.rev[h] = (chi3/(chi3+b.params.cv13))*rhoQ;
}

// BCData ranges include transverse halo cells. In particular, two
// adjacent faces can write the same edge. Use one CTA per domain to
// reproduce applyAllTurbBCThisBlock's face order at edges and corners.
__global__ void boundaryBatch(const SAResident *blocks) {
    const SAResident &b = blocks[blockIdx.x];
    double *q = b.work.qSA, *rev = b.work.rev;
    // bcTurbInterface takes a snapshot before the first face writes.
    for (int f=0; f<b.nface; ++f) {
        const auto face = b.faces[f];
        if (!face.copyInterface) continue;
        for (int r=threadIdx.x; r<face.count; r+=blockDim.x) {
            auto &row = b.rows[face.start+r];
            row.value = q[row.ghost];
        }
    }
    __syncthreads();
    for (int f=0; f<b.nface; ++f) {
        const auto face = b.faces[f];
        for (int r=threadIdx.x; r<face.count; r+=blockDim.x) {
            const auto row = b.rows[face.start+r];
            const int g = row.ghost, inside = g+row.inward, outside = g-row.inward;
            const double value = row.value-row.matrix*q[inside];
            const double eddy = face.wall ? -rev[inside] : rev[inside];
            q[g] = value;
            rev[g] = eddy;
            q[outside] = value;
            rev[outside] = eddy;
        }
        __syncthreads();
    }
}
} // namespace

extern "C" void adflow_resident_sa_setup(int domain, const SAParams *params, int nface,
                                          const int *table, const double *coeff) {
    static std::vector<SAResident> blocks;
    static std::vector<SATile> tiles[NUM_LISTS];
    if (domain==1) {
        blocks.clear();
        for (auto &list: tiles) list.clear();
    }
    const int id = domain-1;
    const RBlock &b = hostBlock(id);
    const int n = b.n, nx = b.nx, ny = b.ny, nz = b.nz;
    const int dim[3] = {nx,ny,nz};
    const int delta[3] = {1,nx+4,(nx+4)*(ny+4)};
    const int starts[3] = {0,ny*nz,ny*nz+nx*nz};
    const int counts[NUM_LISTS] = {ny*nz,nx*nz,nx*ny,n};
    for (int d=0; d<NUM_LISTS; ++d)
        for (int i=0; i<counts[d]; i+=tileWidth[d]) tiles[d].push_back({id,i});

    std::vector<double> lineBC(2*(ny*nz+nx*nz+nx*ny),0.);
    std::vector<SAFace> faces;
    std::vector<SABoundary> rows;
    for (int f=0; f<nface; ++f) {
        const int *t = table + 7*f;
        // ADflow face IDs: iMin=1,iMax=2,...,kMax=6.
        const int d = (t[0]-1)/2, plus = (t[0]-1)%2;
        const int inward = plus ? -delta[d] : delta[d];
        const int h = plus ? dim[d]+2 : 1;
        const int width = d==0 ? ny : nx, height = d==2 ? ny : nz;
        const int count = (t[2]-t[1]+1)*(t[4]-t[3]+1);
        faces.push_back({int(rows.size()),count,t[5],t[6]});
        for (int j=t[3]; j<=t[4]; ++j) {
            for (int i=t[1]; i<=t[2]; ++i) {
                const int g = d==0 ? b.cell(h,i,j) : d==1 ? b.cell(i,h,j) : b.cell(i,j,h);
                const double *values = coeff + 2*rows.size();
                rows.push_back({g,inward,values[0],values[1]});
                if (i>=2 && i<=width+1 && j>=2 && j<=height+1) {
                    const int line = starts[d]+(i-2)+width*(j-2);
                    lineBC[2*line+plus] = values[0];
                }
            }
        }
    }
    const auto bc = residentAlloc<double>(lineBC.size(),lineBC.data());
    Grid a{nx,ny,nz,n,b.pad,b.w,b.rlv,b.vol,b.volRef,
           {b.si,b.sj,b.sk},b.d2wall,b.iblank,bc};
    Work w{};
    w.output = residentAlloc<double>(11ull*n);
    w.diag = w.output+2*n;
    w.mask = w.diag+n;
    w.lower = w.mask+n;
    w.upper = w.lower+3*n;
    w.pivot = w.upper+3*n;
    w.dwSA = b.dw+5*b.pad;
    w.qSA = b.w+5*b.pad;
    w.rev = b.rev;
    blocks.push_back({a,w,*params,nface,
                      faces.empty() ? nullptr : residentAlloc<SAFace>(faces.size(),faces.data()),
                      rows.empty() ? nullptr : residentAlloc<SABoundary>(rows.size(),rows.data())});
    if (domain==blockCount()) {
        batch.blocks = residentAlloc<SAResident>(blocks.size(),blocks.data());
        for (int d=0; d<NUM_LISTS; ++d) {
            batch.count[d] = int(tiles[d].size());
            batch.tiles[d] = residentAlloc<SATile>(tiles[d].size(),tiles[d].data());
        }
    }
}

void batchSaBC() {
    boundaryBatch<<<blockCount(),256>>>(batch.blocks);
    GPU_CHECK(cudaGetLastError());
}

void batchSaEddy() {
    eddyBatch<<<batch.count[CELLS],tileWidth[CELLS]>>>(batch.blocks,batch.tiles[CELLS]);
    GPU_CHECK(cudaGetLastError());
}

void batchSa(bool solve) {
    if (!solve) {
        assembleBatch<false><<<batch.count[CELLS],tileWidth[CELLS]>>>(batch.blocks,batch.tiles[CELLS]);
        GPU_CHECK(cudaGetLastError());
        return;
    }
    assembleBatch<true><<<batch.count[CELLS],tileWidth[CELLS]>>>(batch.blocks,batch.tiles[CELLS]);
    GPU_CHECK(cudaGetLastError());
    sweepBatch<J_LINES><<<batch.count[J_LINES],tileWidth[J_LINES]>>>(batch.blocks,batch.tiles[J_LINES]);
    GPU_CHECK(cudaGetLastError());
    sweepBatch<I_LINES><<<batch.count[I_LINES],tileWidth[I_LINES]>>>(batch.blocks,batch.tiles[I_LINES]);
    GPU_CHECK(cudaGetLastError());
    sweepBatch<K_LINES><<<batch.count[K_LINES],tileWidth[K_LINES]>>>(batch.blocks,batch.tiles[K_LINES]);
    GPU_CHECK(cudaGetLastError());
    batchSaBC();
}
