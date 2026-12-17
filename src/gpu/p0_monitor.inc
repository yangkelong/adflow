// Collective layout: eight residual sums, 12 dimensional force and moment
// components, three maxima. No individual block or face leaves the device.
namespace {
struct Control {
    double cells, absolute, relative, minimum, lift[3], drag[3], forceScale, arm, reference, maxDeviation;
};
struct Sample {
    double rms[7], total, wall[12], maxima[3], clp, clv, cdp, cdv, cl, cd;
};
constexpr int wallBegin=8, nsum=wallBegin+12, nmax=3;

__global__ void localNorm(const double *values,int blocks,double *collective) {
    const int c=threadIdx.x;
    if(c>=11) return;
    double x=0.;
    for(int i=0;i<blocks;++i) {
        const double v=values[i*11+c];
        x=c<8?x+v:fmax(x,v);
    }
    collective[c<8?c:nsum+c-8]=x;
}

__global__ void decide(const double *v,Control ctl,Sample *history,int step,int limit,int *flag) {
    Sample &s=history[step];
    s.total=sqrt(v[7]);
    for(int i=0;i<7;i++) s.rms[i]=sqrt(v[i]/ctl.cells);
    for(int i=0;i<12;i++) s.wall[i]=v[wallBegin+i]*ctl.forceScale/(i<6?1.:ctl.arm);
    s.clp=s.clv=s.cdp=s.cdv=0.;
    for(int i=0;i<3;i++) {
        s.maxima[i]=v[nsum+i];
        s.clp+=s.wall[i]*ctl.lift[i];
        s.clv+=s.wall[3+i]*ctl.lift[i];
        s.cdp+=s.wall[i]*ctl.drag[i];
        s.cdv+=s.wall[3+i]*ctl.drag[i];
    }
    s.cl=s.clp+s.clv;
    s.cd=s.cdp+s.cdv;
    const double reference=ctl.reference>0.?ctl.reference:history[0].total;
    *flag=step>0 && step>=ctl.minimum &&
          (s.total<ctl.absolute*reference || s.total<ctl.relative*history[0].total);
    if(step==limit && s.total>ctl.maxDeviation*reference*ctl.absolute) *flag|=2;
    for(int j=0;j<nsum+nmax;j++) if(!isfinite(v[j])) *flag=-1;
    if(!isfinite(s.cl) || !isfinite(s.cd)) *flag=-1;
}

void saveHistory(const std::vector<Sample> &samples,const std::vector<double> &times) {
    const char *rank=std::getenv("MPI_LOCALRANKID");
    FILE *f=fopen((std::string("p0.")+(rank?rank:"0")+".csv").c_str(),"w");
    require(f!=nullptr,"Cannot open P0 history");
    fprintf(f,"step,seconds,resrho,resx,resy,resz,rese,resturb,resomega,total,cfxp,cfyp,cfzp,cfxv,cfyv,cfzv,"
              "cmxp,cmyp,cmzp,cmxv,cmyv,cmzv,hdiff,mach,eddy,clp,clv,cdp,cdv,cl,cd\n");
    for(size_t i=0;i<samples.size();i++) {
        const auto &s=samples[i];
        fprintf(f,"%zu,%.9f",i,times[i]);
        for(double x:s.rms) fprintf(f,",%.17g",x);
        fprintf(f,",%.17g",s.total);
        for(double x:s.wall) fprintf(f,",%.17g",x);
        for(double x:s.maxima) fprintf(f,",%.17g",x);
        fprintf(f,",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",s.clp,s.clv,s.cdp,s.cdv,s.cl,s.cd);
    }
    require(fclose(f)==0,"Cannot finish P0 history");
}
}

extern "C" void p0_run(int steps,const double *settings,int *completed,int *done,double *summary) {
    require(steps>0 && steps<INT_MAX,"invalid iteration budget");
    Control ctl;
    static_assert(sizeof(ctl)==14*sizeof(double));
    std::memcpy(&ctl,settings,sizeof(ctl));
    require(ctl.cells>0 && ctl.arm>0 && ctl.forceScale>0,"invalid normalization");
    auto *status=residentAlloc<int>(1);
    auto *values=residentAlloc<double>(nsum+nmax);
    auto *log=residentAlloc<Sample>(size_t(steps)+1);
    const char *method=std::getenv("P1_METHOD");
    const bool be=method && std::string(method)=="be";
    require(!method || be || std::string(method)=="rk","unknown P1 method");
    require(!be || (!S.overset && S.coef.nw==6),"BE is available for B2B SA only");
    if(be) implicitInit(steps);
    std::vector<double> times;
    for(int step=0;step<=steps;++step) {
        auto start=Clock::now();
        // A cold CPU start restores state in getFreeStreamResidual and runs
        // blocketteRes once before the initial residual. whalo2 rebuilds E.
        if(!step && S.coef.nw==7 && ctl.reference==0.) prepareSST("sst.prepare");
        if(step && be && !implicitStep(step)) {
            residual(true);
            *done=-2;
            break;
        }
        if(step && !be) advanceRK();
        residual(step==0);
        localNorm<<<1,32>>>(S.mon,blockCount(),values);
        p0WallReduce(values+wallBegin);
        p0Reduce(values,nsum,nmax);
        decide<<<1,1>>>(values,ctl,log,step,steps,status);
        GPU_CHECK(cudaGetLastError());
        GPU_CHECK(cudaMemcpy(done,status,sizeof(int),cudaMemcpyDeviceToHost));
        if(step && overlap.enabled) for(auto &window : overlap.stages) window.collect();
        S.monitoring+=sizeof(int);
        times.push_back(elapsed(start));
        S.cycleSec+=times.back();
        S.cycles=step;
        if(*done) break;
    }
    auto start=Clock::now();
    std::vector<Sample> records(times.size());
    GPU_CHECK(cudaMemcpy(records.data(),log,records.size()*sizeof(Sample),cudaMemcpyDeviceToHost));
    S.monitoring+=records.size()*sizeof(Sample);
    *completed=S.cycles;
    summary[0]=records.front().rms[0];
    summary[1]=records.front().total;
    summary[2]=records.back().rms[0];
    summary[3]=records.back().total;
    if(be) implicitFinish();
    if(*done==-2) {
        const char *id=std::getenv("MPI_LOCALRANKID");
        FILE *f=fopen((std::string("rejected.")+(id?id:"0")).c_str(),"w");
        require(f,"Cannot record rejected step");
        fprintf(f,"%d\n",S.cycles+1);
        fclose(f);
    }
    saveHistory(records,times);
    S.monitorSec=elapsed(start);
}
