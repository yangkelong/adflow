#pragma once
__device__ __forceinline__ void updateCell(int q,int nx,int ny,int n,int stride,double *w,double *p,double *dw,
                       const double *wn,const double *pn,const double *dtl,
                       double *mu,double scale,double gamma,double rhoFloor,double pFloor,
                       double gasR,double m0,double t0,double s0,bool sst=false) {
    if(q>=n) return;
    const int i=q%nx,j=q/nx%ny,k=q/(nx*ny);
    const int a=i+2+(nx+4)*(j+2+(ny+4)*(k+2));
    const int b=i+1+(nx+2)*(j+1+(ny+2)*(k+1));
    const double dt=scale*dtl[b],gm=gamma-1.0;
    double dr[5],v[3];
    #pragma unroll
    for(int m=0;m<5;++m) {
        dr[m]=dt*dw[a+m*stride];
        dw[a+m*stride]=dr[m];
    }
    const double u=w[a+stride],y=w[a+2*stride],z=w[a+3*stride];
    const double ovr=1./w[a],v2=u*u+y*y+z*z;
    const double kCorr=sst?(gamma-5./3.)*w[a+5*stride]:0.;
    const double dp=(ovr*p[a]+kCorr-gm*(ovr*w[a+4*stride]-v2))*dr[0]
                   +gm*(dr[4]-u*dr[1]-y*dr[2]-z*dr[3]);
    const double rho=fmax(wn[q]-dr[0],rhoFloor);
    w[a]=rho;
    #pragma unroll
    for(int m=0;m<3;++m) {
        v[m]=(1./rho)*(wn[q]*wn[q+(m+1)*n]-dr[m+1]);
        w[a+(m+1)*stride]=v[m];
    }
    const double pressure=fmax(pn[q]-dp,pFloor);
    p[a]=pressure;
    w[a+4*stride]=(1./gm)*(pressure+rho*kCorr)+0.5*rho*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
    if(mu) {
        const double T=(pressure-(sst?(2./3.)*rho*w[a+5*stride]:0.))/(gasR*rho);
        mu[a]=m0*((t0+s0)/(T+s0))*pow(T/t0,1.5);
    }
}
