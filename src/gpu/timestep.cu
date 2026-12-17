#include "gpu_common.cuh"
#include "flux_batch.cuh"
#include <cmath>

namespace fb = flux_batch;
namespace {
// One thread owns each cell in 1:ie,1:je,1:ke, including the first halo.
// Projected areas are staggered along the corresponding coordinate axis.
struct Cell {
    double u, v, w, c2, acoustic;
    __device__ double radius(const double *s, int h, int span, double &area2) const {
        const double x=s[0]+s[h];
        const double y=s[span]+s[span+h];
        const double z=s[2*span]+s[2*span+h];
        const double normal=u*x+v*y+w*z;
        area2=x*x+y*y+z*z;
        return .5*(fabs(normal)+acoustic*sqrt(c2*area2));
    }
};

__device__ double pressureJump(const double *p, int h, double floor) {
    return fabs(p[h]-2.*p[0]+p[-h])/(p[h]+2.*p[0]+p[-h]+floor);
}

__device__ void stepAt(int t, int x, int y, int z, const double *q, const double *p,
                         const double *gamma, const double *lam, const double *eddy,
                         const double *vol, const double *si, const double *sj, const double *sk,
                         double *ri, double *rj, double *rk, double *dt, int scale,
                         double plim, double clim2, double acoustic, double adis,
                         double eps, double b) {
    if (t>=x*y*z) return;
    const int i=t%x, j=(t/x)%y, k=t/(x*y);
    const int row=x+2, plane=row*(y+2), n=plane*(z+2);
    const int a=i+1 + row*(j+1) + plane*(k+1);
    const Cell cell={q[a+n],q[a+2*n],q[a+3*n],fmax(gamma[a]*p[a]/q[a],clim2),acoustic};
    double ai,aj,ak;
    double u=cell.radius(si+i+(x+1)*(j+y*k),1,(x+1)*y*z,ai);
    double v=cell.radius(sj+i+x*(j+(y+1)*k),x,x*(y+1)*z,aj);
    double w=cell.radius(sk+t,x*y,x*y*(z+1),ak);
    if (dt) {
        double den=u+v+w;
        if (i>0 && i<x-1 && j>0 && j<y-1 && k>0 && k<z-1) {
            if (lam) {
                const double mu=.5*(eddy ? lam[a]+eddy[a] : lam[a])/(q[a]*vol[a]);
                den+=mu*ai;
                den+=mu*aj;
                den+=mu*ak;
            }
            const double dpi=pressureJump(p+a,1,plim);
            const double dpj=pressureJump(p+a,row,plim);
            const double dpk=pressureJump(p+a,plane,plim);
            const double rfl=1./(1.+b*(dpi+dpj+dpk));
            dt[t]=rfl/den;
        } else {
            dt[t]=den;
        }
    }
    if (scale) {
        u=fmax(u,eps);
        v=fmax(v,eps);
        w=fmax(w,eps);
        const double rij=pow(u/v,adis), rjk=pow(v/w,adis), rki=pow(w/u,adis);
        u*=1.+1./rij+rki;
        v*=1.+1./rjk+rij;
        w*=1.+1./rki+rjk;
    }
    ri[t]=u;
    rj[t]=v;
    rk[t]=w;
}

__global__ void timeStep(int x, int y, int z, const double *q, const double *p,
                         const double *gamma, const double *lam, const double *eddy,
                         const double *vol, const double *si, const double *sj, const double *sk,
                         double *ri, double *rj, double *rk, double *dt, int scale,
                         double plim, double clim2, double acoustic, double adis,
                         double eps, double b) {
    stepAt(blockIdx.x*blockDim.x+threadIdx.x,x,y,z,q,p,gamma,lam,eddy,vol,si,sj,sk,
           ri,rj,rk,dt,scale,plim,clim2,acoustic,adis,eps,b);
}

__global__ void batchStep(const fb::Tile *tiles, const RBlock *blocks, fb::Params p, bool spectralOnly) {
    const auto t=tiles[blockIdx.x];
    const auto &b=blocks[t.b];
    stepAt(t.id(),b.nx+2,b.ny+2,b.nz+2,b.w,b.p,b.gamma,p.viscous ? b.rlv : nullptr,
           p.eddy ? b.rev : nullptr,b.vol,b.si,b.sj,b.sk,b.ri,b.rj,b.rk,
           spectralOnly ? nullptr : b.dtl,p.scale,p.plim,p.clim2,p.acoustic,p.adis,p.eps,2.);
}
} // namespace

void batchTimeStep(bool spectralOnly) {
    const auto &p=fb::plan;
    batchStep<<<p.halo.count,fb::threads>>>(p.halo.tiles,deviceBlocks(),p.param,spectralOnly);
}

extern "C" void adf_gpu_time_step(int x, int y, int z, const double *w, const double *p,
    const double *gamma, const double *lam, const double *eddy, const double *vol,
    const double *si, const double *sj, const double *sk, double *ri, double *rj,
    double *rk, double *dt, int scale, double plim, double clim2, double acoustic,
    double adis, double eps, double b) {
    GpuStage s("timestep");
    const int n=(x+2)*(y+2)*(z+2), nr=x*y*z;
    auto di=s.fixed(si,3*(x+1)*y*z), dj=s.fixed(sj,3*x*(y+1)*z), dk=s.fixed(sk,3*x*y*(z+1));
    auto q=s.in(w,4*n), press=s.in(p,n), gam=s.in(gamma,n);
    auto ml=lam ? s.in(lam,n) : nullptr;
    auto me=eddy ? s.in(eddy,n) : nullptr;
    auto volume=lam ? s.fixed(vol,n) : nullptr;
    auto r1=s.alloc<double>(nr), r2=s.alloc<double>(nr), r3=s.alloc<double>(nr);
    auto step=dt ? s.alloc<double>(nr) : nullptr;
    timeStep<<<(nr+255)/256,256>>>(x,y,z,q,press,gam,ml,me,volume,di,dj,dk,r1,r2,r3,
                                   step,scale,plim,clim2,acoustic,adis,eps,b);
    s.out(ri,r1,nr);
    s.out(rj,r2,nr);
    s.out(rk,r3,nr);
    if (dt) s.out(dt,step,nr);
    s.finish();
}
