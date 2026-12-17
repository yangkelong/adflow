#include "gpu_common.cuh"
#include "flux_batch.cuh"
#include <cmath>

namespace fb = flux_batch;
namespace {
constexpr int threads = 256;
int blocks(int n) { return (n + threads - 1) / threads; }

// Fortran storage is i-fastest. State arrays have two ghost cells on
// either side. Face fluxes are packed by direction, then by component.
struct Grid {
    int nx, ny, nz, sx, sy, n, fi, fj, fk, nf;
    __host__ __device__ Grid(int x, int y, int z)
        : nx(x), ny(y), nz(z), sx(x+4), sy(y+4), n(sx*sy*(z+4)),
          fi((x+1)*y*z), fj(x*(y+1)*z), fk(x*y*(z+1)), nf(fi+fj+fk) {}
};

template<class T>
struct Axes { const T *x, *y, *z;
    __device__ const T *operator[](int d) const { return d==0 ? x : (d==1 ? y : z); }
};

template<class T>
Axes<T> faceData(GpuStage &s, Grid g, const T *x, const T *y, const T *z) {
    return {s.fixed(x,g.fi), s.fixed(y,g.fj), s.fixed(z,g.fk)};
}

struct Face {
    int d, m, i, j, k, h, l, r;
    __device__ Face(Grid g, int f) {
        d = f < g.fi ? 0 : (f < g.fi+g.fj ? 1 : 2);
        m = f - (d==0 ? 0 : (d==1 ? g.fi : g.fi+g.fj));
        const int mx = g.nx+(d==0), my = g.ny+(d==1);
        i = m%mx + 2-(d==0);
        j = (m/mx)%my + 2-(d==1);
        k = m/(mx*my) + 2-(d==2);
        h = d==0 ? 1 : (d==1 ? g.sx : g.sx*g.sy);
        l = i + g.sx*(j + g.sy*k);
        r = l+h;
    }
};

__device__ void centralAt(int f, Grid g, const double *w, const double *p,
                             Axes<double> normals, Axes<int8_t> por,
                             Axes<int> family, Axes<int> factor,
                             double *mass, double *flux) {
    if (f>=g.nf) return;
    const Face a(g,f);
    const int d=a.d, l=a.l, r=a.r, n=g.n;
    // Face metrics have lower bound 0 in the normal direction, 1 elsewhere.
    const int mx=g.nx+2+(d==0), my=g.ny+2+(d==1), mz=g.nz+2+(d==2);
    const int idx=a.i-1+(d==0) + mx*(a.j-1+(d==1) + my*(a.k-1+(d==2)));
    const int span=mx*my*mz;
    const double *s=normals[d]+idx;
    const double nx=s[0], ny=s[span], nz=s[2*span];
    const int mask=por[d][a.m];
    const double pf=mask==-1 ? 0. : .5;  // noFlux
    const double vp=mask==0 ? 0. : w[r+n]*nx + w[r+2*n]*ny + w[r+3*n]*nz;
    const double vm=mask==0 ? 0. : w[l+n]*nx + w[l+2*n]*ny + w[l+3*n]*nz;
    const double qp=vp*pf, qm=vm*pf;
    const double rp=qp*w[r], rm=qm*w[l], pa=pf*(p[r]+p[l]);
    flux[f]=rp+rm;
    flux[f+g.nf]=rp*w[r+n] + rm*w[l+n] + pa*nx;
    flux[f+2*g.nf]=rp*w[r+2*n] + rm*w[l+2*n] + pa*ny;
    flux[f+3*g.nf]=rp*w[r+3*n] + rm*w[l+3*n] + pa*nz;
    flux[f+4*g.nf]=qp*w[r+4*n] + qm*w[l+4*n] + pf*(vp*p[r]+vm*p[l]);
    if (mass) {
        const int sign=factor[d][a.m];
        if (sign) atomicAdd(mass+family[d][a.m],sign*(rp+rm));
    }
}

__global__ void centralFaces(Grid g, const double *w, const double *p,
                             Axes<double> normals, Axes<int8_t> por,
                             Axes<int> family, Axes<int> factor,
                             double *mass, double *flux) {
    centralAt(blockIdx.x*blockDim.x+threadIdx.x,g,w,p,normals,por,family,factor,mass,flux);
}

__device__ void entropyAt(int t, int n, const double *w, const double *p,
                          const double *gamma, double *ss) {
    if (t<n) ss[t]=p[t]/pow(w[t],gamma[t]);
}

__global__ void entropyField(int n, const double *w, const double *p,
                             const double *gamma, double *ss) {
    entropyAt(blockIdx.x*blockDim.x+threadIdx.x,n,w,p,gamma,ss);
}

__device__ double sensor(const double *ss, int t, int h, double lim) {
    const double twice=2.*ss[t];
    return fabs((ss[t+h]-twice+ss[t-h])/(ss[t+h]+twice+ss[t-h]+lim));
}

__device__ double state(const double *w, const double *p, int t, int c, int n) {
    if (c==0) return w[t];
    if (c==4) return w[t+4*n]+p[t];
    return w[t+c*n]*w[t];
}

__device__ void jstAt(int f, Grid g, const double *w, const double *p, const double *ss,
                         Axes<int8_t> por, Axes<double> radius,
                         double lim, double c2, double c4, double *flux) {
    if (f>=g.nf) return;
    const Face a(g,f);
    const int d=a.d, l=a.l, r=a.r, h=a.h;
    const int mx=g.nx+2, my=g.ny+2;
    const int idx=a.i-1 + mx*(a.j-1 + my*(a.k-1));
    const int step=d==0 ? 1 : (d==1 ? mx : mx*my);
    const double scale=por[d][a.m]==1 ? .5 : 0.;
    const double rad=scale*(radius[d][idx]+radius[d][idx+step]);
    const double sw=fmax(sensor(ss,l,h,lim),sensor(ss,r,h,lim));
    const double dis2=c2*rad*fmin(.25,sw);
    const double dis4=fmax(c4*rad-dis2,0.);
    #pragma unroll
    for (int c=0;c<5;++c) {
        const double delta=state(w,p,r,c,g.n)-state(w,p,l,c,g.n);
        const double outer=state(w,p,r+h,c,g.n)-state(w,p,l-h,c,g.n);
        flux[f+c*g.nf]=dis2*delta-dis4*(outer-3.*delta);
    }
}

__global__ void jstFaces(Grid g, const double *w, const double *p, const double *ss,
                         Axes<int8_t> por, Axes<double> radius,
                         double lim, double c2, double c4, double *flux) {
    jstAt(blockIdx.x*blockDim.x+threadIdx.x,g,w,p,ss,por,radius,lim,c2,c4,flux);
}

// Gather both incident fluxes per axis, including the adjacent ghost cells.
// This preserves the CPU's order of additions with no residual atomics.
template<bool dissipation>
__device__ void gatherAt(int t, Grid g, const double *flux, double *res, double old) {
    if (t>=g.n) return;
    const int x=t%g.sx-2, y=(t/g.sx)%g.sy-2, z=t/(g.sx*g.sy)-2;
    const bool inX=x>=0 && x<g.nx, inY=y>=0 && y<g.ny, inZ=z>=0 && z<g.nz;
    const int i=x+(g.nx+1)*(y+g.ny*z);
    const int j=g.fi+x+g.nx*(y+(g.ny+1)*z);
    const int k=g.fi+g.fj+x+g.nx*(y+g.ny*z);
    constexpr double sign=dissipation ? 1. : -1.;
    #pragma unroll
    for (int c=0;c<5;++c) {
        const double *v=flux+c*g.nf;
        double q=res[t+c*g.n];
        if (dissipation) q*=old;
        if (inY && inZ) {
            if (x>=0 && x<=g.nx) q+=sign*v[i];
            if (x>=-1 && x<g.nx) q-=sign*v[i+1];
        }
        if (inX && inZ) {
            if (y>=0 && y<=g.ny) q+=sign*v[j];
            if (y>=-1 && y<g.ny) q-=sign*v[j+g.nx];
        }
        if (inX && inY) {
            if (z>=0 && z<=g.nz) q+=sign*v[k];
            if (z>=-1 && z<g.nz) q-=sign*v[k+g.nx*g.ny];
        }
        res[t+c*g.n]=q;
    }
}

template<bool dissipation>
__global__ void gather(Grid g, const double *flux, double *res, double old) {
    gatherAt<dissipation>(blockIdx.x*blockDim.x+threadIdx.x,g,flux,res,old);
}

__global__ void batchEntropy(const fb::Tile *tiles, const RBlock *blocks, const fb::Storage *aux) {
    const auto t=tiles[blockIdx.x];
    const auto &b=blocks[t.b];
    entropyAt(t.id(),b.pad,b.w,b.p,b.gamma,aux[t.b].scratch);
}

template<bool dissipation>
__global__ void batchFaces(const fb::Tile *tiles, const RBlock *blocks, const fb::Storage *aux,
                           double lim, double c2, double c4) {
    const auto t=tiles[blockIdx.x];
    const auto &b=blocks[t.b];
    const auto &s=aux[t.b];
    const Grid g(b.nx,b.ny,b.nz);
    const Axes<int8_t> por={s.por[0],s.por[1],s.por[2]};
    if (dissipation) {
        jstAt(t.id(),g,b.w,b.p,s.scratch ? s.scratch : b.p,por,
              {b.ri,b.rj,b.rk},lim,c2,c4,s.face);
    } else {
        // flux_setup rejects sliding interfaces before registering any tiles.
        centralAt(t.id(),g,b.w,b.p,{b.si,b.sj,b.sk},por,{},{},nullptr,s.face);
    }
}

template<bool dissipation>
__global__ void batchGather(const fb::Tile *tiles, const RBlock *blocks, const fb::Storage *aux,
                            double old) {
    const auto t=tiles[blockIdx.x];
    const auto &b=blocks[t.b];
    const Grid g(b.nx,b.ny,b.nz);
    gatherAt<dissipation>(t.id(),g,aux[t.b].face,dissipation ? b.fw : b.dw,old);
}
} // namespace

void batchCentral(const flux_batch::Plan &p) {
    batchFaces<false><<<p.faces.count,fb::threads>>>(p.faces.tiles,deviceBlocks(),p.storage,0.,0.,0.);
    batchGather<false><<<p.padded.count,fb::threads>>>(p.padded.tiles,deviceBlocks(),p.storage,1.);
}

void batchJst(double rFil, const flux_batch::Plan &p) {
    if (p.param.viscous)
        batchEntropy<<<p.padded.count,fb::threads>>>(p.padded.tiles,deviceBlocks(),p.storage);
    batchFaces<true><<<p.faces.count,fb::threads>>>(p.faces.tiles,deviceBlocks(),p.storage,
        p.param.sslim,rFil*p.param.vis2,rFil*p.param.vis4);
    batchGather<true><<<p.padded.count,fb::threads>>>(p.padded.tiles,deviceBlocks(),p.storage,1.-rFil);
}

extern "C" void adf_gpu_central(int nx, int ny, int nz, const double *w,
    const double *p, double *dw, const double *si, const double *sj, const double *sk,
    const int8_t *pi, const int8_t *pj, const int8_t *pk,
    const int *ii, const int *ij, const int *ik,
    const int *fi, const int *fj, const int *fk, double *mass, int nfam) {
    GpuStage s("inviscid");
    Grid g(nx,ny,nz);
    const Axes<double> normals={
        s.fixed(si,3*(nx+3)*(ny+2)*(nz+2)),
        s.fixed(sj,3*(nx+2)*(ny+3)*(nz+2)),
        s.fixed(sk,3*(nx+2)*(ny+2)*(nz+3))};
    const auto por=faceData(s,g,pi,pj,pk);
    const auto family=faceData(s,g,ii,ij,ik);
    const auto factor=faceData(s,g,fi,fj,fk);
    auto q=s.in(w,5*g.n), press=s.in(p,g.n), res=s.in(dw,5*g.n);
    auto accum=s.in(mass,nfam), flux=s.alloc<double>(5*g.nf);
    centralFaces<<<blocks(g.nf),threads>>>(g,q,press,normals,por,family,factor,accum,flux);
    gather<false><<<blocks(g.n),threads>>>(g,flux,res,1.);
    s.out(dw,res,5*g.n);
    s.out(mass,accum,nfam);
    s.finish();
}

extern "C" void adf_gpu_jst(int nx, int ny, int nz, const double *w, const double *p,
    double *fw, const double *gamma, const int8_t *pi, const int8_t *pj, const int8_t *pk,
    const double *ri, const double *rj, const double *rk, int entropy, double lim,
    double c2, double c4, double old) {
    GpuStage s("jst");
    Grid g(nx,ny,nz);
    const auto por=faceData(s,g,pi,pj,pk);
    const int nr=(nx+2)*(ny+2)*(nz+2);
    const Axes<double> radius={s.in(ri,nr),s.in(rj,nr),s.in(rk,nr)};
    auto q=s.in(w,5*g.n), press=s.in(p,g.n), res=s.in(fw,5*g.n);
    auto flux=s.alloc<double>(5*g.nf);
    auto ss=press;
    if (entropy) {
        auto gam=s.in(gamma,g.n);
        ss=s.alloc<double>(g.n);
        entropyField<<<blocks(g.n),threads>>>(g.n,q,press,gam,ss);
    }
    jstFaces<<<blocks(g.nf),threads>>>(g,q,press,ss,por,radius,lim,c2,c4,flux);
    gather<true><<<blocks(g.n),threads>>>(g,flux,res,old);
    s.out(fw,res,5*g.n);
    s.finish();
}
