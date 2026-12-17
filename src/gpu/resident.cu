#include "resident.cuh"
#include "rk_update.cuh"
#include <limits>
#include <cstdlib>
#include <vector>
extern "C" void p0WallReduce(double *out);
#include <algorithm>
#include <chrono>
#include <cstring>
#include <map>
#include <string>

#include "flux_batch.cuh"
namespace flux_batch {
Plan selectBlocks(const std::vector<unsigned char> &remote,bool interface);
}
void batchTimeStep(bool);
void batchBoundary();
void batchSa(bool);
void batchSaBC();
void batchSaEddy();
void sstEddy();
void sstBC();
void sstSolve();
void downloadWalls();
size_t wallTensorBytes();

namespace {
using Clock=std::chrono::steady_clock;
using Stamp=Clock::time_point;
using Exchange=void (*)(int kind,int width,double *tx,double *rx);
double elapsed(Stamp start){return std::chrono::duration<double>(Clock::now()-start).count();}
struct Coeff { double cfl,g,rho0,p0,gas,m0,t0,s0,turbScale,hInf,nw,scale2; };
struct Tile { int b, base; };
struct Copy {double *cpu,*gpu;size_t count;};
struct TransferStats {
    int kind=0,width=0;
    unsigned long long calls=0,txBytes=0,rxBytes=0;
};
struct Map {
    int kind=-1,nlocal=0,nsend=0,nrecv=0;
    int2 *src=nullptr,*dst=nullptr;
    double *pack=nullptr,*rx=nullptr,*txHost=nullptr,*rxHost=nullptr;
    Exchange exchange=nullptr;
    cudaEvent_t rxCopied=nullptr;
    TransferStats total;
#ifdef ADFLOW_M5_TIMERS
    double deviceWait=0.,callback=0.,receive=0.;
#endif
};
struct State {
    int cycles=0,outputs=0,overset=0;
    size_t csrWire=0,available=0,allocated=0,pinned=0,upload=0,download=0,monitoring=0;
    double setupSec=0,cycleSec=0,monitorSec=0,outputSec=0;
    Stamp start;
    Coeff coef;
    double eta[5],dis[5];
    std::vector<void*> memory;
    std::vector<Copy> fields;
    std::vector<RBlock> blocks;
    std::map<std::string,TransferStats> stages;
    RBlock *dev=nullptr;
    double *mon=nullptr;
    Map halo{},dci{};
    Tile *owned=nullptr;
    int nOwned=0;
} S;
constexpr int nt=128;
void require(bool ok,const char *msg) {
    if (!ok) {fprintf(stderr,"resident setup: %s\n",msg);std::abort();}
}
void freeState() {
    for(Map *m:{&S.halo,&S.dci}) {
        if(m->txHost) GPU_CHECK(cudaFreeHost(m->txHost));
        if(m->rxHost) GPU_CHECK(cudaFreeHost(m->rxHost));
    }
    for(void *p:S.memory) GPU_CHECK(cudaFree(p));
    S=State{};
}
double *field(double *h,size_t count) {
    auto *d=residentAlloc<double>(count,h);
    S.fields.push_back({h,d,count});
    return d;
}
__device__ inline int indexOf(const RBlock &a,int q,int offset) {
    const int n=a.nx+2*(2-offset), m=a.ny+2*(2-offset);
    return a.cell(q%n+offset,q/n%m+offset,q/(n*m)+offset);
}
enum Action {Save, Advance, Energy, Laminar, ZeroFlow, ZeroAll, ZeroInitialSST, Sum};
template<Action act>
__global__ void cells(const RBlock *blocks,const Tile *tiles,Coeff c,double scale) {
    const Tile t=tiles[blockIdx.x];
    const RBlock &a=blocks[t.b];
    const int q=t.base+threadIdx.x;
    if(q>=a.n) return;
    const int h=indexOf(a,q,2);
    const int n=a.pad;
    if constexpr (act==Save) {
        for(int l=0;l<4;l++) a.wn[q+l*a.n]=a.w[h+l*n];
        a.pn[q]=a.p[h];
    } else if constexpr (act==Advance) {
        updateCell(q,a.nx,a.ny,a.n,n,a.w,a.p,a.dw,a.wn,a.pn,a.dtl,a.rlv,
                   scale,c.g,1.e-4*c.rho0,1.e-4*c.p0,c.gas,c.m0,c.t0,c.s0,c.nw==7);
    } else if constexpr (act==Energy || act==Laminar) {
        const double rho=a.w[h],u=a.w[h+n],v=a.w[h+2*n],w=a.w[h+3*n];
        const double ke=0.5*rho*(u*u+v*v+w*w);
        const double rk=c.nw==7 ? rho*a.w[h+5*n] : 0.;
        const double correction=(c.g-5./3.)*rk;
        if constexpr (act==Energy) a.w[h+4*n]=(1./(c.g-1))*(a.p[h]+correction)+ke;
        else {
            // Initial CPU blocketteRes uses computePressureSimple, including
            // for SST. Its input energy already contains the k contribution.
            const double p=fmax((c.g-1)*(a.w[h+4*n]-ke),1.e-4*c.p0);
            a.p[h]=p;
            const double temp=(p-(2./3.)*rk)/(c.gas*rho);
            a.rlv[h]=c.m0*((c.t0+c.s0)/(temp+c.s0))*pow(temp/c.t0,1.5);
        }
    } else if constexpr (act==ZeroFlow || act==ZeroAll || act==ZeroInitialSST) {
        for(int l=0;l<5;l++) {
            a.dw[h+l*n]=0.;
            if constexpr (act!=ZeroFlow) a.fw[h+l*n]=0.;
        }
        // CPU blockResCore has no SST source on the initial evaluation.
        // After RK the turbulence residual belongs to the DDADI solve.
        if constexpr (act==ZeroInitialSST) a.dw[h+5*n]=a.dw[h+6*n]=0.;
    } else if constexpr (act==Sum) {
        for(int l=0;l<5;l++) {
            const int j=h+l*n;
            a.dw[j]=(a.dw[j]+a.fw[j])*max(0,a.iblank[h]);
        }
    }
}
template<Action act> void apply(double scale=0.) {
    cells<act><<<S.nOwned,nt>>>(S.dev,S.owned,S.coef,scale);
}
template<int width> __device__ inline double &entry(const RBlock &a,int h,int c) {
    static_assert(width==1 || width==2 || width==3 || width==4 || width==6 || width==8 || width==9 || width==10);
    if constexpr(width==1) return a.blend[h];
    if constexpr(width==2) return a.w[h+c*a.pad];
    if constexpr(width==6) return c==5 ? a.p[h] : a.w[h+c*a.pad];
    constexpr int count=width<=4?width-2:width-3;
    if (c<count) return a.w[h+(width<=4?5+c:c)*a.pad];
    if (c==width-2) return a.rlv[h];
    if (c==width-1) return a.rev[h];
    return a.p[h];
}
template<int width> __global__ void packRows(const RBlock *blocks,const int2 *src,double *values,int count) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count) return;
    const int2 at=src[i];
    const RBlock &a=blocks[at.x];
    #pragma unroll
    for(int c=0;c<width;++c) values[size_t(i)*width+c]=entry<width>(a,at.y,c);
}
template<int width> __global__ void scatterRows(const RBlock *blocks,const int2 *dst,const double *values,int count) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count) return;
    const int2 at=dst[i];
    const RBlock &a=blocks[at.x];
    #pragma unroll
    for(int c=0;c<width;++c) entry<width>(a,at.y,c)=values[size_t(i)*width+c];
}
void recordExchange(Map &m,int width,const std::string &stage,size_t txBytes,size_t rxBytes) {
    ++m.total.calls;
    m.total.txBytes+=txBytes;
    m.total.rxBytes+=rxBytes;
    TransferStats &s=S.stages[stage];
    s.kind=m.kind;
    s.width=width;
    ++s.calls;
    s.txBytes+=txBytes;
    s.rxBytes+=rxBytes;
}
#include "p1_overlap.inc"
#include "p0_transport.inc"
#include "weighted.inc"

template<int width> void exchangeAll(const char *stage) {
    exchangeOne<width>(S.halo,stage);
    if(S.overset) {
        const std::string label(stage);
        if(weighted.empty()) exchangeOne<width>(S.dci,label+".dci");
        else weightedExchange<width>(label+".csr",P0.exchange);
        if constexpr(width>4) apply<Energy>();
        exchangeOne<width>(S.halo,label+".second");
        return;
    }
    if constexpr(width>4) apply<Energy>();
}
__global__ void norms(const RBlock *blocks,Coeff c,double *out) {
    __shared__ double part[11][nt];
    const RBlock &a=blocks[blockIdx.x];
    const int t=threadIdx.x;
    double v[11]={};
    for(int q=t;q<a.n;q+=nt) {
        const int h=indexOf(a,q,2);
        const double vol=a.vol[h],ov=1./vol;
        for(int l=0;l<int(c.nw);l++) {
            const double r=a.dw[h+l*a.pad];
            if (!isfinite(a.w[h+l*a.pad]) || !isfinite(r) || !(vol>0.)) v[7]=NAN;
            const double scaled=r*ov*(l==5?c.turbScale:l==6?c.scale2:1.);
            v[l]+=(r/vol)*(r/vol);
            v[7]+=scaled*scaled;
        }
        const int n=a.pad;
        const double u=a.w[h+n],y=a.w[h+2*n],z=a.w[h+3*n];
        v[8]=fmax(v[8],fabs((a.w[h+4*n]+a.p[h])/a.w[h]-c.hInf));
        v[9]=fmax(v[9],(u*u+y*y+z*z)*a.w[h]/(a.gamma[h]*a.p[h]));
        if(a.rlv[h]>0.) v[10]=fmax(v[10],a.rev[h]/a.rlv[h]);
    }
    for(int l=0;l<11;l++) part[l][t]=v[l];
    for(int d=nt/2;d>0;d/=2) {
        __syncthreads();
        if(t<d) for(int l=0;l<11;l++) {
            double &x=part[l][t],y=part[l][t+d];
            x=l<8?x+y:fmax(x,y);
        }
    }
    if(t==0) for(int l=0;l<11;l++) {
        double x=part[l][0];
        out[blockIdx.x*11+l]=l==8?x/c.hInf:l==9?sqrt(x):x;
    }
}
void flow(double filter) {
    fluxes(filter,flux_batch::plan);
    apply<Sum>();
}
} // namespace

void exchangeBlending(){exchangeOne<1>(S.halo,"sst.f1");}
bool usesSST(){return S.coef.nw==7;}
int blockCount(){return int(S.blocks.size());}
RBlock &hostBlock(int b){return S.blocks.at(b);}
RBlock *deviceBlocks(){return S.dev;}
void *residentBytes(size_t bytes,const void *initial) {
    if(!bytes) return nullptr;
    void *p;
    if(S.memory.empty()) {
        size_t total=0;
        GPU_CHECK(cudaMemGetInfo(&S.available,&total));
    }
    require(bytes<=S.available-S.allocated,"insufficient device memory for resident arrays");
    GPU_CHECK(cudaMalloc(&p,bytes));
    S.memory.push_back(p); S.allocated+=bytes;
    if(initial) {
        GPU_CHECK(cudaMemcpy(p,initial,bytes,cudaMemcpyHostToDevice));
        S.upload+=bytes;
    } else GPU_CHECK(cudaMemset(p,0,bytes));
    return p;
}
extern "C" void rs_begin(int nb,const double *eta,const double *dis,const double *params,int over) {
    freeState();
    S.start=Clock::now();
    S.blocks.resize(nb);
    S.overset=over;
    std::copy_n(eta,5,S.eta); std::copy_n(dis,5,S.dis);
    static_assert(sizeof(Coeff)==12*sizeof(double));
    std::memcpy(&S.coef,params,sizeof(S.coef));
}
extern "C" void rs_block(int nn,int nx,int ny,int nz,double *u,double *p,double *dw,double *fw,
                         double *gamma,double *lam,double *eddy,double *dt,double *ri,double *rj,double *rk,
                         double *si,double *sj,double *sk,double *x,double *vol,double *ref,double *dist,int *mask) {
    RBlock &a=hostBlock(nn-1);
    constexpr int limit=std::numeric_limits<int>::max()/16;
    require(nx>0 && ny>0 && nz>0 && nx<limit && ny<limit && nz<limit &&
            (nx+4)<=limit/(ny+4)/(nz+4),"invalid or overflowing padded block");
    a.nx=nx; a.ny=ny; a.nz=nz; a.n=nx*ny*nz;
    const int pad=a.pad=(nx+4)*(ny+4)*(nz+4),one=a.one=(nx+2)*(ny+2)*(nz+2);
    const int nw=int(S.coef.nw);
    require(lam && (nw==5 || (eddy && dist)),"missing viscosity or distance field");
    // Initial residual overwrites scratch. Keep only the physical state,
    // wall inputs and the final residual synchronized at the output point.
    a.w=field(u,nw*pad);
    a.p=field(p,pad);
    a.dw=residentAlloc<double>(nw*pad);
    S.fields.push_back({dw,a.dw,nw*size_t(pad)});
    a.fw=residentAlloc<double>(5*pad);
    a.gamma=residentAlloc<double>(pad,gamma);
    a.rlv=field(lam,pad);
    a.rev=eddy?field(eddy,pad):residentAlloc<double>(pad);
    a.dtl=residentAlloc<double>(one);
    a.ri=residentAlloc<double>(one);
    a.rj=residentAlloc<double>(one);
    a.rk=residentAlloc<double>(one);
    a.aa=residentAlloc<double>(pad);
    a.blend=nw==7?residentAlloc<double>(pad):nullptr;
    a.wn=residentAlloc<double>(4*a.n); a.pn=residentAlloc<double>(a.n);
    a.si=residentAlloc<double>(3*(nx+3)*(ny+2)*(nz+2),si);
    a.sj=residentAlloc<double>(3*(nx+2)*(ny+3)*(nz+2),sj);
    a.sk=residentAlloc<double>(3*(nx+2)*(ny+2)*(nz+3),sk);
    a.x=residentAlloc<double>(3*(nx+3)*(ny+3)*(nz+3),x);
    a.vol=residentAlloc<double>(pad,vol); a.volRef=residentAlloc<double>(pad,ref);
    a.d2wall=residentAlloc<double>(a.n,dist);
    a.iblank=residentAlloc<int>(pad,mask);
}
extern "C" void mg_map(int kind,int nlocal,int nsend,int nrecv,const int *src,const int *dst,Exchange exchange) {
    require(kind==0 || kind==2,"invalid transfer kind");
    require(nlocal>=0 && nsend>=0 && nrecv>=0,"negative transfer row count");
    require(static_cast<long long>(nlocal)+nsend<=std::numeric_limits<int>::max() &&
            static_cast<long long>(nlocal)+nrecv<=std::numeric_limits<int>::max(),"too many transfer rows");
    require((nlocal+nsend==0 || src!=nullptr) && (nlocal+nrecv==0 || dst!=nullptr),"null transfer table");
    require(exchange!=nullptr,"null exchange callback");
    Map &m=kind==0?S.dci:S.halo;
    require(m.exchange==nullptr,"transfer kind registered twice");
    auto addresses=[](const int *rows,int count) {
        std::vector<int2> idx(count);
        for(int i=0;i<count;++i) {
            const int *u=rows+size_t(i)*4;
            require(u[0]>=1 && u[0]<=blockCount(),"invalid transfer block");
            const RBlock &a=hostBlock(u[0]-1);
            require(u[1]>=0 && u[1]<a.nx+4 && u[2]>=0 && u[2]<a.ny+4 &&
                    u[3]>=0 && u[3]<a.nz+4,"transfer address out of range");
            idx[i]={u[0]-1,a.cell(u[1],u[2],u[3])};
        }
        return residentAlloc<int2>(count,idx.data());
    };
    m.kind=kind;
    m.nlocal=nlocal;
    m.nsend=nsend;
    m.nrecv=nrecv;
    m.src=addresses(src,nlocal+nsend);
    m.dst=addresses(dst,nlocal+nrecv);
    if(kind==2) {
        overlap.remote.assign(blockCount(),0);
        for(int i=nlocal;i<nlocal+nrecv;++i) overlap.remote[dst[size_t(i)*4]-1]=1;
    }
    m.pack=residentAlloc<double>(std::max<size_t>(1,size_t(nlocal+nsend)*10));
    m.rx=residentAlloc<double>(std::max<size_t>(1,size_t(nrecv)*10));
    const size_t txCapacity=std::max<size_t>(1,size_t(nsend)*10);
    const size_t rxCapacity=std::max<size_t>(1,size_t(nrecv)*10);
    GPU_CHECK(cudaHostAlloc(reinterpret_cast<void **>(&m.txHost),txCapacity*sizeof(double),cudaHostAllocDefault));
    GPU_CHECK(cudaHostAlloc(reinterpret_cast<void **>(&m.rxHost),rxCapacity*sizeof(double),cudaHostAllocDefault));
    S.pinned+=(txCapacity+rxCapacity)*sizeof(double);
    std::fill_n(m.txHost,txCapacity,0.);
    std::fill_n(m.rxHost,rxCapacity,0.);
    m.exchange=exchange;
    m.total.kind=kind;
}
extern "C" void rs_ready() {
    std::vector<Tile> owned;
    long long cells=0;
    for(int i=0;i<blockCount();i++) {
        cells+=S.blocks[i].n;
        for(int q=0;q<S.blocks[i].n;q+=nt) owned.push_back({i,q});
    }
    require(cells>0 && S.halo.exchange!=nullptr,"incomplete resident mesh or transfer maps");
    S.nOwned=owned.size();
    S.owned=residentAlloc<Tile>(owned.size(),owned.data());
    S.dev=residentAlloc<RBlock>(blockCount(),S.blocks.data());
    S.mon=residentAlloc<double>(11*blockCount());
    GPU_CHECK(cudaDeviceSynchronize());
    p0TransportInit();
    overlap.setup(P0.staged && P0.ranks==2);
    require(weighted.empty() || (S.overset && (P0.staged || P0.ranks==1)),
            "weighted DCI requires an overset mesh and staged MPI or a single rank");
    weightedReady();
    S.setupSec=elapsed(S.start);
    fprintf(stderr,"ADFLOW_RESIDENT blocks=%d cells=%lld tiles=%d halo=%d/%d/%d dci=%d/%d/%d overset=%d bytes=%zu pinned=%zu\n",
            blockCount(),cells,S.nOwned,S.halo.nlocal,S.halo.nsend,S.halo.nrecv,
            S.dci.nlocal,S.dci.nsend,S.dci.nrecv,S.overset,S.allocated,S.pinned);
}
static void advanceRK() {
    apply<Save>();
    for(int stage=0;stage<5;stage++) {
        apply<Advance>(S.coef.cfl*S.eta[stage]);
        if(S.coef.nw==6) batchSaEddy();
        if(S.coef.nw==7) sstEddy();
        batchBoundary();
        char label[16];
        std::snprintf(label,sizeof(label),"rk%d",stage+1);
        if(stage<4 && overlap.enabled) {
            const double filter=S.dis[stage+1];
            exchangeOne<8>(S.halo,label,&overlap.stages[stage],filter);
            fluxes(filter,overlap.interface.plan);
            apply<Sum>();
        } else {
            exchangeAll<8>(label);
            if(stage!=4) {
                apply<ZeroFlow>();
                flow(S.dis[stage+1]);
            }
        }
    }
    if(S.coef.nw==6) {
        batchSa(true);
        exchangeAll<3>("sa3");
    } else if(S.coef.nw==7) {
        sstSolve();
        sstEddy();
        sstBC();
        exchangeAll<4>("sst4");
    }
}
static void prepareSST(const char *stage) {
    apply<Laminar>();
    sstEddy();
    sstBC();
    batchBoundary();
    exchangeAll<10>(stage);
}

static void residual(bool initial) {
    if(initial && S.coef.nw==7) {
        prepareSST("initial10");
    } else if(initial || S.overset) {
        apply<Laminar>();
        if(S.coef.nw==6) {batchSaEddy(); batchSaBC();}
        batchBoundary();
        if(S.coef.nw==5) exchangeAll<8>("initial8");
        if(S.coef.nw==6) exchangeAll<9>("initial9");
        if(S.overset) {batchSaBC(); batchBoundary();}
    }
    batchTimeStep(false);
    if(initial && S.coef.nw==7) apply<ZeroInitialSST>();
    else apply<ZeroAll>();
    if((initial || S.overset) && S.coef.nw==6) batchSa(false);
    flow(1.);
    norms<<<blockCount(),nt>>>(S.dev,S.coef,S.mon);
    GPU_CHECK(cudaGetLastError());
}

#include "p1_implicit.inc"
#include "p0_monitor.inc"

extern "C" void rs_output(int last) {
    const auto start=Clock::now();
    for(const auto &copy:S.fields) {
        const size_t bytes=copy.count*sizeof(double);
        GPU_CHECK(cudaMemcpy(copy.cpu,copy.gpu,bytes,cudaMemcpyDeviceToHost));
        S.download+=bytes;
    }
    // w/p already include the wall-adjacent states. Only stresses need a separate copy.
    downloadWalls();
    S.download+=wallTensorBytes();
    S.outputSec+=elapsed(start);
    ++S.outputs;
    if(!last) return;
    const char *rank=std::getenv("MPI_LOCALRANKID");
    if(rank==nullptr || *rank=='\0') rank="0";
    const std::string path=std::string("resident.")+rank+".json";
    FILE *f=fopen(path.c_str(),"w");
    require(f!=nullptr,"Cannot save transfer statistics");
    fprintf(f,"{\n \"blocks\":%d,\"owned_tiles\":%d,\"cycles\":%d,\"full_downloads\":%d,\n"
            " \"dci_rows\":%d,\"halo_rows\":%d,\n"
            " \"dci_local_rows\":%d,\"dci_send_rows\":%d,\"dci_recv_rows\":%d,\n"
            " \"halo_local_rows\":%d,\"halo_send_rows\":%d,\"halo_recv_rows\":%d,\n"
            " \"dci_exchanges\":%llu,\"halo_exchanges\":%llu,\n"
            " \"dci_tx_B\":%llu,\"dci_rx_B\":%llu,\"halo_tx_B\":%llu,\"halo_rx_B\":%llu,\n"
            " \"storage_B\":%zu,\"pinned_B\":%zu,\"upload_B\":%zu,\"output_B\":%zu,\"monitor_B\":%zu,\n"
            " \"setup_s\":%.9f,\"cycles_to_norms_s\":%.9f,\"history_download_s\":%.9f,\"output_s\":%.9f,\n"
            " \"csr_sendrecv_one_way_B\":%zu,\"stages\":[\n",
            blockCount(),S.nOwned,S.cycles,S.outputs,S.dci.nlocal+S.dci.nrecv,S.halo.nlocal+S.halo.nrecv,
            S.dci.nlocal,S.dci.nsend,S.dci.nrecv,S.halo.nlocal,S.halo.nsend,S.halo.nrecv,
            S.dci.total.calls,S.halo.total.calls,S.dci.total.txBytes,S.dci.total.rxBytes,
            S.halo.total.txBytes,S.halo.total.rxBytes,S.allocated,S.pinned,S.upload,S.download,S.monitoring,
            S.setupSec,S.cycleSec,S.monitorSec,S.outputSec,S.csrWire);
    fprintf(f,"  {\"name\":\"%s\",\"kind\":-1,\"width\":0,\"calls\":1,\"tx_B\":0,\"rx_B\":0}",
            P0.ranks==1?"local":P0.staged?"staged":"ipc");

    for(const auto &item:S.stages) {
        const TransferStats &s=item.second;
        fprintf(f,",\n  {\"name\":\"%s\",\"kind\":%d,\"width\":%d,\"calls\":%llu,\"tx_B\":%llu,\"rx_B\":%llu}",
                item.first.c_str(),s.kind,s.width,s.calls,s.txBytes,s.rxBytes);

    }
    fprintf(f,"\n]\n}\n");
    require(fclose(f)==0,"Cannot finish transfer statistics");
#ifdef ADFLOW_M5_TIMERS
    const std::string clockPath=std::string("exchange.")+rank+".csv";
    FILE *times=fopen(clockPath.c_str(),"w");
    require(times!=nullptr,"Cannot write M5 timings");
    fprintf(times,"kind,device_wait_s,mpi_callback_s,receive_copy_s\n");
    for(const auto *m:{&S.halo,&S.dci})
        fprintf(times,"%s,%.9f,%.9f,%.9f\n",m==&S.halo?"halo":"dci",m->deviceWait,m->callback,m->receive);
    require(fclose(times)==0,"Cannot close M5 timings");
#endif
    overlap.finish(rank);
    p0TransportEnd();
    weightedEnd();
    freeState();
}
