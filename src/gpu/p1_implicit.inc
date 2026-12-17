#include <cfloat>

#ifndef P1_IMPLICIT_MAX_ITER
#define P1_IMPLICIT_MAX_ITER 40
#endif
#ifndef P1_IMPLICIT_MAX_BACKTRACK
#define P1_IMPLICIT_MAX_BACKTRACK 8
#endif
#ifndef P1_IMPLICIT_RTOL
#define P1_IMPLICIT_RTOL 1.e-6
#endif
#ifndef P1_IMPLICIT_DAMPING
#define P1_IMPLICIT_DAMPING 0.5
#endif

namespace {
constexpr int implicitSums=5, implicitMaxima=2;
constexpr int implicitValues=implicitSums+implicitMaxima;
constexpr int implicitMaxIter=P1_IMPLICIT_MAX_ITER;
constexpr int implicitMaxBacktrack=P1_IMPLICIT_MAX_BACKTRACK;
constexpr double implicitRtol=P1_IMPLICIT_RTOL;
constexpr double implicitDamping=P1_IMPLICIT_DAMPING;
static_assert(implicitMaxIter>0 && implicitMaxBacktrack>=0,"invalid implicit iteration limits");
static_assert(implicitRtol>0. && implicitDamping>0. && implicitDamping<=1.,"invalid implicit damping");

struct ImplicitRecord {
    double component[5],total,minDensity,minPressure,trialDensity,trialPressure,damping;
    int backtracks,status;
};
struct ImplicitState {
    bool initialized=false;
    int steps=0;
    double *local=nullptr,*values=nullptr,*reference=nullptr,*damping=nullptr;
    int *status=nullptr,*counts=nullptr;
    ImplicitRecord *records=nullptr;
} implicit;

__device__ inline void implicitOldState(const RBlock &a,int q,const Coeff &c,double *old) {
    const double rho=a.wn[q],u=a.wn[q+a.n],v=a.wn[q+2*a.n],w=a.wn[q+3*a.n];
    old[0]=rho;
    old[1]=rho*u;
    old[2]=rho*v;
    old[3]=rho*w;
    old[4]=a.pn[q]/(c.g-1.)+0.5*rho*(u*u+v*v+w*w);
}

__global__ void implicitDefect(const RBlock *blocks,Coeff c,double *out) {
    __shared__ double part[implicitValues][nt];
    const RBlock &a=blocks[blockIdx.x];
    const int t=threadIdx.x,n=a.pad;
    double v[implicitValues]={};
    v[5]=v[6]=-DBL_MAX;
    for(int q=t;q<a.n;q+=nt) {
        const int h=indexOf(a,q,2);
        const int i=q%a.nx,j=q/a.nx%a.ny,k=q/(a.nx*a.ny);
        const int b=i+1+(a.nx+2)*(j+1+(a.ny+2)*(k+1));
        const double rho=a.w[h],u=a.w[h+n],y=a.w[h+2*n],z=a.w[h+3*n];
        double old[5],cur[5]={rho,rho*u,rho*y,rho*z,a.w[h+4*n]};
        implicitOldState(a,q,c,old);
        const double dt=c.cfl*a.dtl[b];
        bool finite=isfinite(dt) && dt>0. && isfinite(a.p[h]);
        for(int l=0;l<5;++l) {
            const double f=cur[l]-old[l]+dt*a.dw[h+l*n];
            a.fw[h+l*n]=f;
            v[l]+=f*f;
            finite=finite && isfinite(f);
        }
        v[5]=fmax(v[5],-rho);
        v[6]=fmax(v[6],-a.p[h]);
        if(!finite || !isfinite(rho)) v[0]=NAN;
    }
    for(int l=0;l<implicitValues;++l) part[l][t]=v[l];
    for(int d=nt/2;d>0;d/=2) {
        __syncthreads();
        if(t<d) for(int l=0;l<implicitValues;++l) {
            double &x=part[l][t],y=part[l][t+d];
            x=l<implicitSums?x+y:fmax(x,y);
        }
    }
    if(t==0) for(int l=0;l<implicitValues;++l) out[blockIdx.x*implicitValues+l]=part[l][0];
}

__global__ void implicitCollect(const double *local,int blocks,double *values) {
    const int c=threadIdx.x;
    if(c>=implicitValues) return;
    double x=c<implicitSums?0.:-DBL_MAX;
    for(int b=0;b<blocks;++b) {
        const double v=local[b*implicitValues+c];
        x=c<implicitSums?x+v:fmax(x,v);
    }
    values[c]=x;
}

__global__ void implicitDecide(const double *v,double *reference,double *damping,
                               ImplicitRecord *r,bool first,bool last,int *status) {
    if(first) {
        *damping=implicitDamping;
        *reference=0.;
        for(int l=0;l<5;++l) *reference+=v[l];
    }
    const double scale=*reference;
    double total=0.;
    for(int l=0;l<5;++l) total+=v[l];
    for(int l=0;l<5;++l)
        r->component[l]=scale>0. && v[l]>=0.?sqrt(v[l]/scale):v[l]==0.?0.:NAN;
    r->total=scale>0. && total>=0.?sqrt(total/scale):total==0.?0.:NAN;
    r->minDensity=-v[5];
    r->minPressure=-v[6];
    r->trialDensity=r->minDensity;
    r->trialPressure=r->minPressure;
    r->damping=*damping;
    r->backtracks=0;
    bool finite=isfinite(scale) && isfinite(total) && isfinite(r->total);
    for(int l=0;l<implicitValues;++l) finite=finite && isfinite(v[l]);
    if(!finite) *status=-1;
    else if(!(r->minDensity>0. && r->minPressure>0.)) *status=-2;
    else if(r->total<=implicitRtol) *status=1;
    else if(last) *status=-3;
    else *status=0;
    r->status=*status;
}

__global__ void implicitTrial(const RBlock *blocks,Coeff c,const double *damping,double *out) {
    __shared__ double part[implicitValues][nt];
    const RBlock &a=blocks[blockIdx.x];
    const int t=threadIdx.x,n=a.pad;
    double v[implicitValues]={};
    v[5]=v[6]=-DBL_MAX;
    for(int q=t;q<a.n;q+=nt) {
        const int h=indexOf(a,q,2);
        const double rho=a.w[h],u=a.w[h+n],y=a.w[h+2*n],z=a.w[h+3*n];
        double cur[5]={rho,rho*u,rho*y,rho*z,a.w[h+4*n]},trial[5];
        bool finite=isfinite(*damping) && *damping>0.;
        for(int l=0;l<5;++l) {
            trial[l]=cur[l]-*damping*a.fw[h+l*n];
            a.dw[h+l*n]=trial[l];
            finite=finite && isfinite(trial[l]);
        }
        const double pressure=(c.g-1.)*(trial[4]-0.5*(trial[1]*trial[1]+trial[2]*trial[2]+trial[3]*trial[3])/trial[0]);
        finite=finite && isfinite(pressure);
        v[5]=fmax(v[5],-trial[0]);
        v[6]=fmax(v[6],-pressure);
        if(!finite) v[0]=NAN;
        else if(trial[0]<1.e-4*c.rho0 || pressure<1.e-4*c.p0) v[0]+=1.;
    }
    for(int l=0;l<implicitValues;++l) part[l][t]=v[l];
    for(int d=nt/2;d>0;d/=2) {
        __syncthreads();
        if(t<d) for(int l=0;l<implicitValues;++l) {
            double &x=part[l][t],y=part[l][t+d];
            x=l<implicitSums?x+y:fmax(x,y);
        }
    }
    if(t==0) for(int l=0;l<implicitValues;++l) out[blockIdx.x*implicitValues+l]=part[l][0];
}

__global__ void implicitTrialDecide(const double *v,Coeff c,double *damping,
                                    ImplicitRecord *r,int used,int *status) {
    r->trialDensity=-v[5];
    r->trialPressure=-v[6];
    r->backtracks=used;
    r->damping=*damping;
    bool finite=isfinite(*damping) && *damping>0.;
    for(int l=0;l<implicitValues;++l) finite=finite && isfinite(v[l]);
    const bool positive=v[0]==0. && r->trialDensity>=1.e-4*c.rho0 && r->trialPressure>=1.e-4*c.p0;
    if(finite && positive) *status=0;
    else if(used<implicitMaxBacktrack) {
        *damping*=0.5;
        r->damping=*damping;
        r->backtracks=used+1;
        *status=2;
    } else {
        *status=finite?-2:-1;
        r->status=*status;
    }
}

__global__ void implicitCommit(const RBlock *blocks,const Tile *tiles,Coeff c) {
    const Tile t=tiles[blockIdx.x];
    const RBlock &a=blocks[t.b];
    const int q=t.base+threadIdx.x;
    if(q>=a.n) return;
    const int h=indexOf(a,q,2),n=a.pad;
    double value[5];
    for(int l=0;l<5;++l) value[l]=a.dw[h+l*n];
    const double rho=value[0],ovr=1./rho;
    const double u=value[1]*ovr,v=value[2]*ovr,w=value[3]*ovr;
    const double pressure=(c.g-1.)*(value[4]-0.5*rho*(u*u+v*v+w*w));
    a.w[h]=rho;
    a.w[h+n]=u;
    a.w[h+2*n]=v;
    a.w[h+3*n]=w;
    a.w[h+4*n]=value[4];
    a.p[h]=pressure;
    const double temp=pressure/(c.gas*rho);
    a.rlv[h]=c.m0*((c.t0+c.s0)/(temp+c.s0))*pow(temp/c.t0,1.5);
}

__global__ void implicitRestore(const RBlock *blocks,const Tile *tiles,Coeff c) {
    const Tile t=tiles[blockIdx.x];
    const RBlock &a=blocks[t.b];
    const int q=t.base+threadIdx.x;
    if(q>=a.n) return;
    const int h=indexOf(a,q,2),n=a.pad;
    const double rho=a.wn[q],u=a.wn[q+a.n],v=a.wn[q+2*a.n],w=a.wn[q+3*a.n],pressure=a.pn[q];
    a.w[h]=rho;
    a.w[h+n]=u;
    a.w[h+2*n]=v;
    a.w[h+3*n]=w;
    a.w[h+4*n]=pressure/(c.g-1.)+0.5*rho*(u*u+v*v+w*w);
    a.p[h]=pressure;
    const double temp=pressure/(c.gas*rho);
    a.rlv[h]=c.m0*((c.t0+c.s0)/(temp+c.s0))*pow(temp/c.t0,1.5);
}

__global__ void implicitCount(int *counts,int step,int count) {
    counts[step]=count;
}

const char *implicitStatusName(int status) {
    switch(status) {
        case 1: return "converged";
        case 0: return "updated";
        case -1: return "nonfinite";
        case -2: return "positivity";
        case -3: return "iteration_limit";
        default: return "internal";
    }
}
}

void implicitInit(int steps) {
    require(!implicit.initialized,"P1 implicit initialized twice");
    require(steps>0,"P1 implicit requires a positive step budget");
    require(S.dev!=nullptr && P0.initialized,"P1 implicit requires initialized resident transport");
    implicit.steps=steps;
    implicit.local=residentAlloc<double>(implicitValues*blockCount());
    implicit.values=residentAlloc<double>(implicitValues);
    implicit.reference=residentAlloc<double>(1);
    implicit.damping=residentAlloc<double>(1);
    implicit.status=residentAlloc<int>(1);
    implicit.counts=residentAlloc<int>(steps);
    implicit.records=residentAlloc<ImplicitRecord>(size_t(steps)*implicitMaxIter);
    implicit.initialized=true;
}

bool implicitStep(int step) {
    require(implicit.initialized && step>0 && step<=implicit.steps,"P1 implicit step is out of range");
    const int at=step-1;
    apply<Save>();
    int count=0,flag=0;
    for(int iteration=0;iteration<implicitMaxIter;++iteration) {
        count=iteration+1;
        batchSaEddy();
        batchBoundary();
        exchangeAll<8>("implicit8");
        apply<ZeroAll>();
        flow(1.);
        implicitDefect<<<blockCount(),nt>>>(S.dev,S.coef,implicit.local);
        GPU_CHECK(cudaGetLastError());
        implicitCollect<<<1,32>>>(implicit.local,blockCount(),implicit.values);
        GPU_CHECK(cudaGetLastError());
        p0Reduce(implicit.values,implicitSums,implicitMaxima);
        ImplicitRecord *record=implicit.records+size_t(at)*implicitMaxIter+iteration;
        implicitDecide<<<1,1>>>(implicit.values,implicit.reference,implicit.damping,record,
                                iteration==0,iteration+1==implicitMaxIter,implicit.status);
        GPU_CHECK(cudaGetLastError());
        GPU_CHECK(cudaMemcpy(&flag,implicit.status,sizeof(int),cudaMemcpyDeviceToHost));
        S.monitoring+=sizeof(int);
        if(flag) break;

        int backtracks=0;
        for(;;) {
            implicitTrial<<<blockCount(),nt>>>(S.dev,S.coef,implicit.damping,implicit.local);
            GPU_CHECK(cudaGetLastError());
            implicitCollect<<<1,32>>>(implicit.local,blockCount(),implicit.values);
            GPU_CHECK(cudaGetLastError());
            p0Reduce(implicit.values,implicitSums,implicitMaxima);
            implicitTrialDecide<<<1,1>>>(implicit.values,S.coef,implicit.damping,record,backtracks,implicit.status);
            GPU_CHECK(cudaGetLastError());
            GPU_CHECK(cudaMemcpy(&flag,implicit.status,sizeof(int),cudaMemcpyDeviceToHost));
            S.monitoring+=sizeof(int);
            if(flag!=2) break;
            ++backtracks;
        }
        if(flag<0) break;
        implicitCommit<<<S.nOwned,nt>>>(S.dev,S.owned,S.coef);
        GPU_CHECK(cudaGetLastError());
    }
    implicitCount<<<1,1>>>(implicit.counts,at,count);
    GPU_CHECK(cudaGetLastError());
    if(flag<0) {
        implicitRestore<<<S.nOwned,nt>>>(S.dev,S.owned,S.coef);
        GPU_CHECK(cudaGetLastError());
        batchSaEddy();
        batchBoundary();
        exchangeAll<8>("implicit8");
        fprintf(stderr,"P1 implicit step %d failed: %s; restored old main-flow state after %d iterations\n",
                step,implicitStatusName(flag),count);
        return false;
    }
    batchSa(true);
    exchangeAll<3>("sa3");
    return true;
}

void implicitFinish() {
    require(implicit.initialized,"P1 implicit is not initialized");
    std::vector<int> counts(implicit.steps);
    std::vector<ImplicitRecord> records(size_t(implicit.steps)*implicitMaxIter);
    GPU_CHECK(cudaMemcpy(counts.data(),implicit.counts,counts.size()*sizeof(int),cudaMemcpyDeviceToHost));
    GPU_CHECK(cudaMemcpy(records.data(),implicit.records,records.size()*sizeof(ImplicitRecord),cudaMemcpyDeviceToHost));
    S.monitoring+=(counts.size()*sizeof(int)+records.size()*sizeof(ImplicitRecord));
    const char *rank=std::getenv("MPI_LOCALRANKID");
    FILE *f=fopen((std::string("implicit.")+(rank?rank:"0")+".csv").c_str(),"w");
    require(f!=nullptr,"Cannot open P1 implicit statistics");
    fprintf(f,"step,iteration,defect_rho,defect_x,defect_y,defect_z,defect_e,defect_total,"
              "min_density,min_pressure,trial_min_density,trial_min_pressure,damping,backtracks,status\n");
    for(int step=0;step<implicit.steps;++step) {
        require(counts[step]>=0 && counts[step]<=implicitMaxIter,"Invalid P1 implicit iteration count");
        for(int iteration=0;iteration<counts[step];++iteration) {
            const ImplicitRecord &r=records[size_t(step)*implicitMaxIter+iteration];
            fprintf(f,"%d,%d",step+1,iteration+1);
            for(double x:r.component) fprintf(f,",%.17g",x);
            fprintf(f,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%s\n",
                    r.total,r.minDensity,r.minPressure,r.trialDensity,r.trialPressure,
                    r.damping,r.backtracks,implicitStatusName(r.status));
        }
    }
    require(fclose(f)==0,"Cannot finish P1 implicit statistics");
    implicit=ImplicitState{};
}
