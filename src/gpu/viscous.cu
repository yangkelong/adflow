#include "gpu_common.cuh"
#include "flux_batch.cuh"
#include "p0_wall.cuh"

namespace fb = flux_batch;
// Static-grid, full-block ADflow allNodalGradients + viscousFlux.  Use
// Fortran i,j,k throughout: 2..n+1 are owned cells, 1..n+1 physical nodes.
namespace {
struct Layout {
    int ni, nj, nk;
    __host__ __device__ int size() const { return ni * nj * nk; }
    __device__ int index(int i, int j, int k) const { return i + ni * (j + nj * k); }
    __device__ int stride(int d) const { return d == 0 ? 1 : (d == 1 ? ni : ni * nj); }
    __device__ int extent(int d) const { return d == 0 ? ni : (d == 1 ? nj : nk); }
    __device__ int3 point(int n) const {
        return make_int3(n % ni, (n / ni) % nj, n / (ni * nj));
    }
    __host__ __device__ Layout pad(int p) const { return {ni + p, nj + p, nk + p}; }
    __host__ __device__ Layout faces(int d) const { return {ni+(d==0), nj+(d==1), nk+(d==2)}; }
    __device__ int metric(int d, int i, int j, int k) const {
        // si(0:ie,1:je,1:ke), sj(1:ie,0:je,1:ke), sk(1:ie,1:je,0:ke).
        return index(i-(d!=0), j-(d!=1), k-(d!=2));
    }
};

struct alignas(16) FaceFlux {
    double x, y, z, w;
};

struct Block {
    Layout n;
    const double *fields[4]; // velocity components, speed of sound squared
    const double *gamma, *lam, *eddy, *x, *vol, *area[3];
    const int8_t *por[3];
    double filter, pr, prt;
    double *grad, *res, *wall;
    const int *wallIndex;
    FaceFlux *flux;
};

__device__ void gradientsAt(int id, Block b) {
    const Layout nodes = b.n.pad(1), cells = b.n.pad(4);
    if (id >= nodes.size()) return;
    const int3 p = nodes.point(id);
    const int i = p.x+1, j = p.y+1, k = p.z+1;
    const int c = cells.index(i,j,k);
    double g[12] = {};
    // Gather both sides instead of atomically scattering to adjacent nodes.
    // Match the original k, j, i order including the signs of the heat term.
    #pragma unroll
    for (int d = 2; d >= 0; --d) {
        const int a = d == 0 ? 1 : 0, t = d == 2 ? 1 : 2;
        const Layout m = b.n.pad(2).faces(d);
        const int md = m.stride(d), ma = m.stride(a), mt = m.stride(t);
        const int cd = cells.stride(d), ca = cells.stride(a), ct = cells.stride(t);
        #pragma unroll
        for (int side = 0; side < 2; ++side) {
            double normal[3];
            #pragma unroll
            for (int r = 0; r < 3; ++r) {
                const double *s = b.area[d] + r*m.size() + m.metric(d,i,j,k) + side*md;
                normal[r] = s[-md] + s[ma-md] + s[mt-md] + s[ma+mt-md]
                          + s[0] + s[ma] + s[mt] + s[ma+mt];
            }
            #pragma unroll
            for (int f = 0; f < 4; ++f) {
                const double *v = b.fields[f] + c + side*cd;
                double avg = 0.25 * (v[0] + v[ca] + v[ct] + v[ca+ct]);
                if ((f == 3) == (side == 1)) avg = -avg;
                #pragma unroll
                for (int r = 0; r < 3; ++r) g[f*3+r] += avg * normal[r];
            }
        }
    }
    const double *v = b.vol + c;
    const int y = cells.ni, z = cells.ni*cells.nj;
    const double inv = 1.0 / (v[0]+v[z]+v[1]+v[1+z]+v[y]+v[y+z]+v[1+y]+v[1+y+z]);
    #pragma unroll
    for (int l = 0; l < 12; ++l) b.grad[l*nodes.size()+id] = g[l]*inv;
}

__device__ void viscousAt(int id, Block b, int count) {
    if (id >= count) return;
    const Layout n = b.n, nodes = n.pad(1), cells = n.pad(4), xyz = n.pad(3);
    const int ni = n.faces(0).size(), nij = ni+n.faces(1).size();
    const int d = id < ni ? 0 : (id < nij ? 1 : 2);
    const int f = id - (d == 0 ? 0 : (d == 1 ? ni : nij));
    const int3 p = n.faces(d).point(f);
    const int i = p.x+2-(d==0), j = p.y+2-(d==1), k = p.z+2-(d==2);
    const int a = d == 0 ? 1 : 0, t = d == 2 ? 1 : 2;
    const int c = cells.index(i,j,k), cp = c + cells.stride(d);
    const double por = b.por[d][f] == -1 ? 0.0 : 0.5*b.filter;
    const double mul = por*(b.lam[c]+b.lam[cp]);
    const double mue = b.eddy ? por*(b.eddy[c]+b.eddy[cp]) : 0.0;
    const double mut = mul+mue, gm1 = 0.5*(b.gamma[c]+b.gamma[cp])-1.0;
    const double heat = mul*(1.0/(b.pr*gm1)) + mue*(1.0/(b.prt*gm1));

    // Direction between adjacent cell centers, using all eight coordinates.
    const int xd = xyz.stride(d), xa = xyz.stride(a), xt = xyz.stride(t);
    double s[3];
    #pragma unroll
    for (int r = 0; r < 3; ++r) {
        const double *x = b.x + r*xyz.size() + xyz.index(i,j,k);
        s[r] = 0.125 * (x[xd-xa-xt] - x[-xd-xa-xt] + x[xd-xa] - x[-xd-xa]
                      + x[xd-xt] - x[-xd-xt] + x[xd] - x[-xd]);
    }
    const double inv = 1.0 / sqrt(s[0]*s[0]+s[1]*s[1]+s[2]*s[2]);
    s[0] *= inv; s[1] *= inv; s[2] *= inv;
    const int node = nodes.index(i-1,j-1,k-1), na = nodes.stride(a), nt = nodes.stride(t);
    double g[4][3];
    #pragma unroll
    for (int l = 0; l < 4; ++l) {
        #pragma unroll
        for (int r = 0; r < 3; ++r) {
            const double *v = b.grad + (3*l+r)*nodes.size() + node;
            g[l][r] = 0.25*(v[-na-nt]+v[-nt]+v[-na]+v[0]);
        }
        const double delta = (b.fields[l][cp]-b.fields[l][c])*inv;
        const double corr = g[l][0]*s[0]+g[l][1]*s[1]+g[l][2]*s[2] + (l==3 ? delta : -delta);
        #pragma unroll
        for (int r = 0; r < 3; ++r) g[l][r] -= corr*s[r];
    }
    const double div = (2.0/3.0)*(g[0][0]+g[1][1]+g[2][2]);
    const double xx = mut*(2.0*g[0][0]-div), yy = mut*(2.0*g[1][1]-div), zz = mut*(2.0*g[2][2]-div);
    const double xy = mut*(g[0][1]+g[1][0]), xz = mut*(g[0][2]+g[2][0]), yz = mut*(g[1][2]+g[2][1]);
    const double qx = heat*g[3][0], qy = heat*g[3][1], qz = heat*g[3][2];
    const double u = 0.5*(b.fields[0][c]+b.fields[0][cp]);
    const double v = 0.5*(b.fields[1][c]+b.fields[1][cp]);
    const double w = 0.5*(b.fields[2][c]+b.fields[2][cp]);
    const Layout m = n.pad(2).faces(d);
    const double *normal = b.area[d] + m.metric(d,i,j,k);
    const double sx = normal[0], sy = normal[m.size()], sz = normal[2*m.size()];
    b.flux[id] = {xx*sx+xy*sy+xz*sz, xy*sx+yy*sy+yz*sz, xz*sx+yz*sy+zz*sz,
                  (u*xx+v*xy+w*xz)*sx + (u*xy+v*yy+w*yz)*sy + (u*xz+v*yz+w*zz)*sz
                  - qx*sx - qy*sy - qz*sz};

    const int along = d == 0 ? p.x : (d == 1 ? p.y : p.z);
    if (b.wall && (along == 0 || along == n.extent(d))) {
        const int ia = d == 0 ? p.y : p.x, it = d == 2 ? p.y : p.z;
        const int start = 2*((d >= 1 ? n.nj*n.nk : 0) + (d == 2 ? n.ni*n.nk : 0));
        const int side = (along != 0);
        const int fwall = start+ia+n.extent(a)*(it+side*n.extent(t));
        const int out = b.wallIndex ? b.wallIndex[fwall] : fwall;
        if (out < 0) return;
        double *wall = b.wall + 9*out;
        wall[0] = xx; wall[1] = yy; wall[2] = zz;
        wall[3] = xy; wall[4] = xz; wall[5] = yz;
        wall[6] = qx; wall[7] = qy; wall[8] = qz;
    }
}

__device__ void gatherViscousAt(int id, Block b) {
    // Include first halos: the Fortran face loops update both sides.
    const Layout n = b.n, box = n.pad(2), cells = n.pad(4);
    if (id >= box.size()) return;
    const int3 p = box.point(id);
    const bool ix = p.x >= 1 && p.x <= n.ni, iy = p.y >= 1 && p.y <= n.nj, iz = p.z >= 1 && p.z <= n.nk;
    if (int(ix)+int(iy)+int(iz) < 2) return;
    double *r = b.res + cells.index(p.x+1,p.y+1,p.z+1);
    const int stride = cells.size();
    FaceFlux v = {r[0], r[stride], r[2*stride], r[3*stride]};
    #pragma unroll
    for (int d = 2; d >= 0; --d) {
        if ((!ix && d!=0) || (!iy && d!=1) || (!iz && d!=2)) continue;
        const Layout faces = n.faces(d);
        const int start = (d>=1 ? n.faces(0).size() : 0) + (d==2 ? n.faces(1).size() : 0);
        const int q = start+faces.index(p.x-(d!=0),p.y-(d!=1),p.z-(d!=2));
        const int along = d==0 ? p.x : (d==1 ? p.y : p.z);
        if (along > 0) {
            const FaceFlux f = b.flux[q-faces.stride(d)];
            v.x += f.x; v.y += f.y; v.z += f.z; v.w += f.w;
        }
        if (along <= n.extent(d)) {
            const FaceFlux f = b.flux[q];
            v.x -= f.x; v.y -= f.y; v.z -= f.z; v.w -= f.w;
        }
    }
    r[0] = v.x; r[stride] = v.y; r[2*stride] = v.z; r[3*stride] = v.w;
}

__global__ void nodalGradients(Block b) {
    gradientsAt(blockIdx.x*blockDim.x+threadIdx.x,b);
}
__global__ void viscousFaces(Block b, int count) {
    viscousAt(blockIdx.x*blockDim.x+threadIdx.x,b,count);
}
__global__ void gatherViscous(Block b) {
    gatherViscousAt(blockIdx.x*blockDim.x+threadIdx.x,b);
}

enum class Stage { gradient, face, gather };
template<Stage stage>
__global__ void batchVisc(const fb::Tile *tiles, const RBlock *blocks, const fb::Storage *aux,
                          fb::Params p, double rFil, double *walls) {
    const auto t=tiles[blockIdx.x];
    const auto &r=blocks[t.b];
    const auto &s=aux[t.b];
    Block b{};
    b.n={r.nx,r.ny,r.nz};
    b.fields[0]=r.w+r.pad;
    b.fields[1]=r.w+2*r.pad;
    b.fields[2]=r.w+3*r.pad;
    b.fields[3]=r.aa;
    b.gamma=r.gamma;
    b.lam=r.rlv;
    b.eddy=p.eddy ? r.rev : nullptr;
    b.x=r.x;
    b.vol=r.vol;
    b.area[0]=r.si; b.area[1]=r.sj; b.area[2]=r.sk;
    b.por[0]=s.por[0]; b.por[1]=s.por[1]; b.por[2]=s.por[2];
    b.filter=rFil;
    b.pr=p.pr;
    b.prt=p.prt;
    b.grad=s.scratch;
    b.res=r.fw+r.pad;
    b.wall=s.wallIndex ? walls : nullptr;
    b.wallIndex=s.wallIndex;
    b.flux=reinterpret_cast<FaceFlux *>(s.face);
    if constexpr (stage==Stage::gradient) {
        gradientsAt(t.id(),b);
    } else if constexpr (stage==Stage::face) {
        const int nf=b.n.faces(0).size()+b.n.faces(1).size()+b.n.faces(2).size();
        viscousAt(t.id(),b,nf);
    } else {
        gatherViscousAt(t.id(),b);
    }
}
} // namespace

void batchViscous(double rFil, const flux_batch::Plan &p) {
    if (!p.param.viscous) return;
    batchVisc<Stage::gradient><<<p.nodes.count,fb::threads>>>(
        p.nodes.tiles,deviceBlocks(),p.storage,p.param,rFil,p.walls);
    batchVisc<Stage::face><<<p.faces.count,fb::threads>>>(
        p.faces.tiles,deviceBlocks(),p.storage,p.param,rFil,p.walls);
    batchVisc<Stage::gather><<<p.halo.count,fb::threads>>>(
        p.halo.tiles,deviceBlocks(),p.storage,p.param,rFil,p.walls);
}

extern "C" void adf_gpu_viscous(int nx, int ny, int nz, double filter, double pr, double prt,
                                const double *w, const double *aa, const double *gamma,
                                const double *lam, const double *eddy, const double *x, const double *vol,
                                const double *si, const double *sj, const double *sk,
                                const int8_t *pi, const int8_t *pj, const int8_t *pk,
                                double *fw, int nwall, double *wall) {
    GpuStage stage("viscous");
    Block b{};
    const Layout n = {nx, ny, nz};
    const int nc = n.pad(4).size(), nn = n.pad(1).size();
    b.n = n;
    b.filter = filter; b.pr = pr; b.prt = prt;
    const double *velocity = stage.in(w+nc, 3*nc);
    for (int l = 0; l < 3; ++l) b.fields[l] = velocity + l*nc;
    b.fields[3] = stage.in(aa,nc);
    b.gamma = stage.in(gamma,nc);
    b.lam = stage.in(lam,nc);
    b.eddy = eddy ? stage.in(eddy,nc) : nullptr;
    b.x = stage.fixed(x,3*n.pad(3).size());
    b.vol = stage.fixed(vol,nc);
    const double *area[3] = {si,sj,sk};
    const int8_t *por[3] = {pi,pj,pk};
    int nf = 0;
    for (int d = 0; d < 3; ++d) {
        b.area[d] = stage.fixed(area[d],3*n.pad(2).faces(d).size());
        b.por[d] = stage.fixed(por[d],n.faces(d).size());
        nf += n.faces(d).size();
    }
    b.res = stage.in(fw+nc,4*nc);
    b.grad = stage.alloc<double>(12*nn);
    b.flux = stage.alloc<FaceFlux>(nf);
    if (nwall) b.wall = stage.alloc<double>(9*nwall);
    nodalGradients<<<(nn+255)/256,256>>>(b);
    GPU_CHECK(cudaGetLastError());
    viscousFaces<<<(nf+255)/256,256>>>(b,nf);
    GPU_CHECK(cudaGetLastError());
    gatherViscous<<<(n.pad(2).size()+255)/256,256>>>(b);
    GPU_CHECK(cudaGetLastError());
    stage.out(fw+nc,b.res,4*nc);
    if (nwall) stage.out(wall,b.wall,9*nwall);
    stage.finish();
}
