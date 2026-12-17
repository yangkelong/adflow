#include "gpu_common.cuh"

#include "rk_update.cuh"

namespace {
// ADflow keeps the stage-zero state packed, dtl with one halo,
// and the evolving state and residuals with two halos.
__global__ void update(int nx,int ny,int n,int stride,double *w,double *p,double *dw,
                       const double *wn,const double *pn,const double *dtl,
                       double *mu,double scale,double gamma,double rhoFloor,double pFloor,
                       double gasR,double m0,double t0,double s0) {
    updateCell(blockIdx.x*blockDim.x+threadIdx.x,nx,ny,n,stride,w,p,dw,
               wn,pn,dtl,mu,scale,gamma,rhoFloor,pFloor,gasR,m0,t0,s0);
}
}
extern "C" void adgpu_rk(int nx,int ny,int nz,double *w,double *p,double *dw,
                         const double *wn,const double *pn,const double *dtl,
                         double *mu,double scale,double gamma,double rhoFloor,double pFloor,
                         double gasR,double m0,double t0,double s0) {
    GpuStage s("rk_state");
    const int n=nx*ny*nz, stride=(nx+4)*(ny+4)*(nz+4);
    auto *u=s.in(w,5*stride), *press=s.in(p,stride), *r=s.in(dw,5*stride);
    auto *u0=s.in(wn,4*n), *p0=s.in(pn,n), *dt=s.in(dtl,(nx+2)*(ny+2)*(nz+2));
    auto *visc=mu?s.in(mu,stride):nullptr;
    update<<<(n+127)/128,128>>>(nx,ny,n,stride,u,press,r,u0,p0,dt,visc,scale,gamma,rhoFloor,pFloor,gasR,m0,t0,s0);
    s.out(w,u,5*stride); s.out(p,press,stride); s.out(dw,r,5*stride);
    if(mu) s.out(mu,visc,stride);
    s.finish();
}
