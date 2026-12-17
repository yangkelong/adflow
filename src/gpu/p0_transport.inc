// Included at the former exchangeOne definition, inside resident.cu's anonymous namespace.
// Negative callback kinds are implemented by mgExchange in p0 mg_maps.inc.
constexpr int p0InfoKind=-101;
constexpr int p0HandleKind=-102;
constexpr int p0BarrierKind=-103;
constexpr int p0ReduceKind=-104;
constexpr int p0ReduceSizeKind=-105;
constexpr int p0MapInfoKind=-106;

struct P0Timing {
    bool scatterOnly=false;
    int kind=0,width=0;
    unsigned long long calls=0;
    unsigned long long packSamples=0,d2hSamples=0,localSamples=0,receiveSamples=0;
    unsigned long long reduceCopySamples=0,reduceApplySamples=0;
    double packMs=0.,d2hMs=0.,localMs=0.,receiveMs=0.;
    double reduceCopyMs=0.,reduceApplyMs=0.;
    double wait=0.,callback=0.,receiveHost=0.,total=0.;
};
enum P0GpuPhase {p0LocalGpu,p0ReceiveGpu};
struct P0GpuTimer {
    cudaEvent_t start=nullptr,stop=nullptr;
    bool pending=false;
    std::string stage;
    P0GpuPhase phase=p0LocalGpu;
};
struct P0Peer {
    double *pack=nullptr;
    int nlocal=0;
};
struct P0State {
    bool initialized=false,staged=false;
    int ranks=0,rank=-1,device=-1,peerRank=-1,peerDevice=-1;
    Exchange exchange=nullptr;
    P0Peer halo,dci;
    double *reduce=nullptr,*reducePeer=nullptr;
    size_t reduceCapacity=0;
    double *reduceTx=nullptr,*reduceRx=nullptr;
    size_t pinnedCapacity=0;
    cudaStream_t stream=nullptr;
    cudaEvent_t sourceReady=nullptr,remoteStart=nullptr,remotePacked=nullptr,txReady=nullptr;
    cudaEvent_t reduceCopyStart=nullptr,reduceReady=nullptr,reduceApplyStart=nullptr,reduceDone=nullptr;
    P0GpuTimer localGpu,receiveGpu;
    bool reducePending=false,reduceTimingPending=false;
    std::map<std::string,P0Timing> timings;
};
P0State P0;

P0Timing &p0Timing(const std::string &stage,int kind,int width) {
    P0Timing &timing=P0.timings[stage];
    timing.kind=kind;
    timing.width=width;
    return timing;
}

void p0CollectGpu(P0GpuTimer &timer,bool wait) {
    if(!timer.pending) return;
    if(wait) {
        GPU_CHECK(cudaEventSynchronize(timer.stop));
    } else {
        const cudaError_t status=cudaEventQuery(timer.stop);
        if(status==cudaErrorNotReady) return;
        GPU_CHECK(status);
    }
    float ms=0.;
    GPU_CHECK(cudaEventElapsedTime(&ms,timer.start,timer.stop));
    P0Timing &timing=P0.timings[timer.stage];
    if(timer.phase==p0LocalGpu) {
        timing.localMs+=ms;
        ++timing.localSamples;
    } else {
        timing.receiveMs+=ms;
        ++timing.receiveSamples;
    }
    timer.pending=false;
    timer.stage.clear();
}

bool p0StartGpu(P0GpuTimer &timer,const std::string &stage,P0GpuPhase phase) {
    p0CollectGpu(timer,false);
    if(timer.pending) return false;
    timer.stage=stage;
    timer.phase=phase;
    GPU_CHECK(cudaEventRecord(timer.start,0));
    return true;
}

void p0StopGpu(P0GpuTimer &timer,bool started) {
    if(!started) return;
    GPU_CHECK(cudaEventRecord(timer.stop,0));
    timer.pending=true;
}

void p0CollectReduceGpu() {
    if(!P0.reduceTimingPending) return;
    float ms=0.;
    GPU_CHECK(cudaEventElapsedTime(&ms,P0.reduceApplyStart,P0.reduceDone));
    P0Timing &timing=P0.timings["p0.reduce"];
    timing.reduceApplyMs+=ms;
    ++timing.reduceApplySamples;
    P0.reduceTimingPending=false;
}

void p0Barrier() {
    double tx=0.,rx=0.;
    P0.exchange(p0BarrierKind,0,&tx,&rx);
}

void p0FinishReduction() {
    if(!P0.reducePending) return;
    GPU_CHECK(cudaEventSynchronize(P0.reduceDone));
    p0CollectReduceGpu();
    if(!P0.staged && P0.ranks==2) p0Barrier();
    P0.reducePending=false;
}

void p0ExchangeHandle(const cudaIpcMemHandle_t &local,cudaIpcMemHandle_t &remote) {
    constexpr size_t bytes=sizeof(cudaIpcMemHandle_t);
    constexpr size_t words=(bytes+sizeof(double)-1)/sizeof(double);
    alignas(cudaIpcMemHandle_t) double tx[words]={};
    alignas(cudaIpcMemHandle_t) double rx[2*words]={};
    std::memcpy(tx,&local,bytes);
    P0.exchange(p0HandleKind,int(bytes),tx,rx);
    const auto *slots=reinterpret_cast<const unsigned char *>(rx);
    std::memcpy(&remote,slots+size_t(P0.peerRank)*bytes,bytes);
}

P0Peer &p0Peer(Map &m) {
    require(&m==&S.halo || &m==&S.dci,"P0 unknown transfer map");
    return &m==&S.halo?P0.halo:P0.dci;
}

void p0OpenMap(Map &m,P0Peer &peer) {
    double tx[3]={double(m.nlocal),double(m.nsend),double(m.nrecv)},rx[6]={};
    P0.exchange(p0MapInfoKind,3,tx,rx);
    const int at=3*P0.peerRank;
    require(rx[at]>=0. && rx[at]<=double(std::numeric_limits<int>::max()),"P0 invalid peer local row count");
    require(int(rx[at+1])==m.nrecv && int(rx[at+2])==m.nsend,"P0 asymmetric halo route counts");
    peer.nlocal=int(rx[at]);
    cudaIpcMemHandle_t local,remote;
    GPU_CHECK(cudaIpcGetMemHandle(&local,m.pack));
    p0ExchangeHandle(local,remote);
    GPU_CHECK(cudaIpcOpenMemHandle(reinterpret_cast<void **>(&peer.pack),remote,cudaIpcMemLazyEnablePeerAccess));
}

void p0OpenReduction() {
    cudaIpcMemHandle_t local,remote;
    GPU_CHECK(cudaIpcGetMemHandle(&local,P0.reduce));
    p0ExchangeHandle(local,remote);
    GPU_CHECK(cudaIpcOpenMemHandle(reinterpret_cast<void **>(&P0.reducePeer),remote,cudaIpcMemLazyEnablePeerAccess));
}

void p0MakeEvent(cudaEvent_t &event) {
    GPU_CHECK(cudaEventCreate(&event));
}

void p0Init() {
    require(!P0.initialized,"P0 transport initialized twice");
    require(S.dev!=nullptr && S.halo.exchange!=nullptr && S.dci.exchange!=nullptr,"P0 transport requires ready maps");
    const char *mode=std::getenv("P0_TRANSPORT");
    P0.staged=mode!=nullptr && std::strcmp(mode,"staged")==0;
    if(mode!=nullptr && *mode!='\0')
        require(P0.staged || std::strcmp(mode,"ipc")==0,"P0_TRANSPORT must be ipc or staged");
    P0.exchange=S.halo.exchange;
    GPU_CHECK(cudaGetDevice(&P0.device));

    double tx[3]={0.,double(P0.device),0.},rx[6]={};
    P0.exchange(p0InfoKind,3,tx,rx);
    P0.rank=int(tx[0]);
    P0.ranks=int(tx[2]);
    require((P0.ranks==1 || P0.ranks==2) && P0.rank>=0 && P0.rank<P0.ranks,
            "P0 transport supports only one or two ranks");
    for(int p=0;p<P0.ranks;++p) {
        require(int(rx[3*p])==p && int(rx[3*p+2])==P0.ranks,"P0 inconsistent MPI process information");
        require(rx[3*p+1]>=0. && rx[3*p+1]<=double(std::numeric_limits<int>::max()),"P0 invalid CUDA device ordinal");
    }
    P0.peerRank=P0.ranks==2?1-P0.rank:-1;
    P0.reduceCapacity=64;
    GPU_CHECK(cudaMalloc(reinterpret_cast<void **>(&P0.reduce),P0.reduceCapacity*sizeof(double)));
    p0MakeEvent(P0.sourceReady);
    p0MakeEvent(P0.remoteStart);
    p0MakeEvent(P0.remotePacked);
    p0MakeEvent(P0.txReady);
    p0MakeEvent(P0.reduceCopyStart);
    p0MakeEvent(P0.reduceReady);
    p0MakeEvent(P0.reduceApplyStart);
    p0MakeEvent(P0.reduceDone);
    p0MakeEvent(P0.localGpu.start);
    p0MakeEvent(P0.localGpu.stop);
    p0MakeEvent(P0.receiveGpu.start);
    p0MakeEvent(P0.receiveGpu.stop);
    for(Map *m:{&S.halo,&S.dci}) if(m->nrecv && !m->nsend) p0MakeEvent(m->rxCopied);
    if(P0.staged && P0.ranks==2) GPU_CHECK(cudaStreamCreateWithFlags(&P0.stream,cudaStreamNonBlocking));
    P0.initialized=true;

    if(P0.ranks==1 || P0.staged) return;
    P0.peerDevice=int(rx[3*P0.peerRank+1]);
    int devices=0,access=0;
    GPU_CHECK(cudaGetDeviceCount(&devices));
    require(P0.peerDevice>=0 && P0.peerDevice<devices && P0.peerDevice!=P0.device,
            "P0 IPC requires two distinct visible CUDA devices");
    GPU_CHECK(cudaDeviceCanAccessPeer(&access,P0.device,P0.peerDevice));
    require(access==1,"P0 IPC peer access is unavailable; use P0_TRANSPORT=staged explicitly");
    p0OpenMap(S.halo,P0.halo);
    p0OpenMap(S.dci,P0.dci);
    p0OpenReduction();
}

void p0WriteTimings() {
    const std::string path="p1_transport."+std::to_string(P0.rank)+".csv";
    FILE *f=fopen(path.c_str(),"w");
    require(f!=nullptr,"Cannot save P1 transport timings");
    fprintf(f,"stage,kind,width,calls,remote_pack_gpu_ms,pack_samples,d2h_gpu_ms,d2h_samples,"
              "local_gpu_ms,local_samples,receive_gpu_ms,receive_samples,reduce_copy_gpu_ms,reduce_copy_samples,"
              "reduce_apply_gpu_ms,reduce_apply_samples,device_wait_s,mpi_callback_s,receive_submit_s,host_total_s,receive_scope\n");
    for(const auto &item:P0.timings) {
        const P0Timing &t=item.second;
        fprintf(f,"\"%s\",%d,%d,%llu,%.9f,%llu,%.9f,%llu,%.9f,%llu,%.9f,%llu,%.9f,%llu,%.9f,%llu,%.9f,%.9f,%.9f,%.9f,%s\n",
                item.first.c_str(),t.kind,t.width,t.calls,t.packMs,t.packSamples,t.d2hMs,t.d2hSamples,
                t.localMs,t.localSamples,t.receiveMs,t.receiveSamples,t.reduceCopyMs,t.reduceCopySamples,
                t.reduceApplyMs,t.reduceApplySamples,t.wait,t.callback,t.receiveHost,t.total,
                t.scatterOnly?"scatter":(P0.staged && t.receiveSamples?"h2d_and_scatter":"other"));
    }
    require(fclose(f)==0,"Cannot finish P1 transport timings");
}

void p0End() {
    if(!P0.initialized) return;
    p0FinishReduction();
    GPU_CHECK(cudaDeviceSynchronize());
    p0CollectGpu(P0.localGpu,false);
    p0CollectGpu(P0.receiveGpu,false);
    p0WriteTimings();
    for(Map *m:{&S.halo,&S.dci}) if(m->rxCopied) GPU_CHECK(cudaEventDestroy(m->rxCopied));
    if(P0.halo.pack) GPU_CHECK(cudaIpcCloseMemHandle(P0.halo.pack));
    if(P0.dci.pack) GPU_CHECK(cudaIpcCloseMemHandle(P0.dci.pack));
    if(P0.reducePeer) GPU_CHECK(cudaIpcCloseMemHandle(P0.reducePeer));
    if(!P0.staged && P0.ranks==2) p0Barrier();
    if(P0.reduce) GPU_CHECK(cudaFree(P0.reduce));
    if(P0.reduceTx) GPU_CHECK(cudaFreeHost(P0.reduceTx));
    if(P0.reduceRx) GPU_CHECK(cudaFreeHost(P0.reduceRx));
    for(cudaEvent_t *event:{&P0.sourceReady,&P0.remoteStart,&P0.remotePacked,&P0.txReady,
                            &P0.reduceCopyStart,&P0.reduceReady,&P0.reduceApplyStart,&P0.reduceDone,
                            &P0.localGpu.start,&P0.localGpu.stop,&P0.receiveGpu.start,&P0.receiveGpu.stop})
        if(*event) GPU_CHECK(cudaEventDestroy(*event));
    if(P0.stream) GPU_CHECK(cudaStreamDestroy(P0.stream));
    P0=P0State{};
}

void p0EnsureReduction(int count) {
    if(size_t(count)<=P0.reduceCapacity) return;
    p0FinishReduction();
    size_t capacity=P0.reduceCapacity;
    while(capacity<size_t(count)) {
        require(capacity<=size_t(std::numeric_limits<int>::max())/2,"P0 reduction is too large");
        capacity*=2;
    }
    if(!P0.staged && P0.ranks==2) {
        if(P0.reducePeer) GPU_CHECK(cudaIpcCloseMemHandle(P0.reducePeer));
        P0.reducePeer=nullptr;
        p0Barrier();
    }
    GPU_CHECK(cudaFree(P0.reduce));
    P0.reduce=nullptr;
    GPU_CHECK(cudaMalloc(reinterpret_cast<void **>(&P0.reduce),capacity*sizeof(double)));
    P0.reduceCapacity=capacity;
    if(!P0.staged && P0.ranks==2) p0OpenReduction();
}

void p0EnsurePinned(int count) {
    if(size_t(count)<=P0.pinnedCapacity) return;
    p0FinishReduction();
    if(P0.reduceTx) GPU_CHECK(cudaFreeHost(P0.reduceTx));
    if(P0.reduceRx) GPU_CHECK(cudaFreeHost(P0.reduceRx));
    P0.reduceTx=P0.reduceRx=nullptr;
    const size_t bytes=size_t(count)*sizeof(double);
    GPU_CHECK(cudaHostAlloc(reinterpret_cast<void **>(&P0.reduceTx),bytes,cudaHostAllocDefault));
    GPU_CHECK(cudaHostAlloc(reinterpret_cast<void **>(&P0.reduceRx),bytes,cudaHostAllocDefault));
    P0.pinnedCapacity=count;
}

__global__ void p0ReduceValues(double *values,const double *peer,int nsum,int nmax) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=nsum+nmax) return;
    if(i<nsum) values[i]+=peer[i];
    else values[i]=fmax(values[i],peer[i]);
}

void p0RecordReduce(int count,size_t bytes,bool hostStaging) {
    TransferStats &data=S.stages["p0.reduce"];
    data.kind=p0ReduceKind;
    data.width=count;
    ++data.calls;
    if(P0.ranks==2) {
        data.txBytes+=bytes;
        data.rxBytes+=bytes;
    }
    TransferStats &staging=S.stages["p0.reduce.host_staging"];
    staging.kind=p0ReduceKind;
    staging.width=count;
    ++staging.calls;
    if(hostStaging && P0.ranks==2) {
        staging.txBytes+=bytes;
        staging.rxBytes+=bytes;
    }
}

void p0ReduceImpl(double *device,int nsum,int nmax) {
    require(P0.initialized,"p0Reduce requires p0TransportInit");
    require(nsum>=0 && nmax>=0 && nsum<=std::numeric_limits<int>::max()-nmax,"P0 invalid reduction size");
    const int count=nsum+nmax;
    if(count==0) return;
    require(device!=nullptr,"p0Reduce received a null device pointer");
    const auto totalStart=Clock::now();
    P0Timing &timing=p0Timing("p0.reduce",p0ReduceKind,count);
    ++timing.calls;
    if(P0.ranks==1) {
        p0RecordReduce(count,0.,false);
        timing.total+=elapsed(totalStart);
        return;
    }
    double sizes[2]={double(nsum),double(nmax)},peerSizes[4]={};
    const auto sizeStart=Clock::now();
    P0.exchange(p0ReduceSizeKind,2,sizes,peerSizes);
    timing.callback+=elapsed(sizeStart);
    for(int p=0;p<2;++p)
        require(int(peerSizes[2*p])==nsum && int(peerSizes[2*p+1])==nmax,
                "p0Reduce sizes must match on both ranks");

    const size_t bytes=size_t(count)*sizeof(double);
    if(!P0.staged) p0FinishReduction();
    p0EnsureReduction(count);
    const auto copyStart=Clock::now();
    if(P0.staged) {
        p0EnsurePinned(count);
        GPU_CHECK(cudaEventRecord(P0.reduceCopyStart,0));
        GPU_CHECK(cudaMemcpyAsync(P0.reduceTx,device,bytes,cudaMemcpyDeviceToHost,0));
        GPU_CHECK(cudaEventRecord(P0.reduceReady,0));
        GPU_CHECK(cudaEventSynchronize(P0.reduceReady));
        timing.wait+=elapsed(copyStart);
        p0CollectReduceGpu();
        float ms=0.;
        GPU_CHECK(cudaEventElapsedTime(&ms,P0.reduceCopyStart,P0.reduceReady));
        timing.reduceCopyMs+=ms;
        ++timing.reduceCopySamples;
        const auto exchangeStart=Clock::now();
        P0.exchange(p0ReduceKind,count,P0.reduceTx,P0.reduceRx);
        timing.callback+=elapsed(exchangeStart);
    } else {
        GPU_CHECK(cudaEventRecord(P0.reduceCopyStart,0));
        GPU_CHECK(cudaMemcpyAsync(P0.reduce,device,bytes,cudaMemcpyDeviceToDevice,0));
        GPU_CHECK(cudaEventRecord(P0.reduceReady,0));
        GPU_CHECK(cudaEventSynchronize(P0.reduceReady));
        timing.wait+=elapsed(copyStart);
        float ms=0.;
        GPU_CHECK(cudaEventElapsedTime(&ms,P0.reduceCopyStart,P0.reduceReady));
        timing.reduceCopyMs+=ms;
        ++timing.reduceCopySamples;
        const auto exchangeStart=Clock::now();
        p0Barrier();
        timing.callback+=elapsed(exchangeStart);
    }
    const auto receiveStart=Clock::now();
    GPU_CHECK(cudaEventRecord(P0.reduceApplyStart,0));
    if(P0.staged)
        GPU_CHECK(cudaMemcpyAsync(P0.reduce,P0.reduceRx,bytes,cudaMemcpyHostToDevice,0));
    const double *peer=P0.staged?P0.reduce:P0.reducePeer;
    p0ReduceValues<<<1+(count-1)/256,256>>>(device,peer,nsum,nmax);
    GPU_CHECK(cudaGetLastError());
    GPU_CHECK(cudaEventRecord(P0.reduceDone,0));
    P0.reducePending=true;
    P0.reduceTimingPending=true;
    timing.receiveHost+=elapsed(receiveStart);
    p0RecordReduce(count,bytes,P0.staged);
    timing.total+=elapsed(totalStart);
}

template<int width> void exchangeOne(Map &m,const std::string &stage,
                                    RKWindow *window=nullptr,double filter=0.) {
    require(P0.initialized,"exchangeOne requires p0TransportInit");
    const auto totalStart=Clock::now();
    P0Timing &timing=p0Timing(stage,m.kind,width);
    ++timing.calls;
    const int sources=m.nlocal+m.nsend;
    const size_t txCount=size_t(m.nsend)*width;
    const size_t rxCount=size_t(m.nrecv)*width;
    p0CollectGpu(P0.localGpu,false);
    p0CollectGpu(P0.receiveGpu,false);
    if(P0.ranks==1 || (!P0.staged && txCount==0 && rxCount==0)) {
        const bool localTimed=p0StartGpu(P0.localGpu,stage,p0LocalGpu);
        if(sources) {
            packRows<width><<<1+(sources-1)/256,256>>>(S.dev,m.src,m.pack,sources);
            GPU_CHECK(cudaGetLastError());
        }
        if(m.nlocal) {
            scatterRows<width><<<1+(m.nlocal-1)/256,256>>>(S.dev,m.dst,m.pack,m.nlocal);
            GPU_CHECK(cudaGetLastError());
        }
        p0StopGpu(P0.localGpu,localTimed && sources);
        recordExchange(m,width,stage,txCount*sizeof(double),rxCount*sizeof(double));
        timing.total+=elapsed(totalStart);
        return;
    }
    if(P0.staged) {
        if(txCount) {
            GPU_CHECK(cudaEventRecord(P0.sourceReady,0));
            GPU_CHECK(cudaStreamWaitEvent(P0.stream,P0.sourceReady,0));
            GPU_CHECK(cudaEventRecord(P0.remoteStart,P0.stream));
            packRows<width><<<1+(m.nsend-1)/256,256,0,P0.stream>>>(
                S.dev,m.src+m.nlocal,m.pack+size_t(m.nlocal)*width,m.nsend);
            GPU_CHECK(cudaGetLastError());
            GPU_CHECK(cudaEventRecord(P0.remotePacked,P0.stream));
        }
        bool localTimed=false;
        if(m.nlocal) {
            localTimed=p0StartGpu(P0.localGpu,stage,p0LocalGpu);
            packRows<width><<<1+(m.nlocal-1)/256,256>>>(S.dev,m.src,m.pack,m.nlocal);
            GPU_CHECK(cudaGetLastError());
        }
        if(txCount) {
            if(window) GPU_CHECK(cudaEventRecord(window->outgoing,P0.stream));
            GPU_CHECK(cudaMemcpyAsync(m.txHost,m.pack+size_t(m.nlocal)*width,
                                     txCount*sizeof(double),cudaMemcpyDeviceToHost,P0.stream));
            GPU_CHECK(cudaEventRecord(P0.txReady,P0.stream));
        }
        if(m.nlocal) {
            if(txCount) GPU_CHECK(cudaStreamWaitEvent(0,P0.remotePacked,0));
            scatterRows<width><<<1+(m.nlocal-1)/256,256>>>(S.dev,m.dst,m.pack,m.nlocal);
            GPU_CHECK(cudaGetLastError());
            p0StopGpu(P0.localGpu,localTimed);
        }
        if(window) {
            // The local scatter waits for remotePacked. With no local rows
            // we must still finish reading the send data before rewriting E.
            if(!m.nlocal) GPU_CHECK(cudaStreamWaitEvent(0,P0.remotePacked,0));
            apply<Energy>();
            apply<ZeroFlow>();
            GPU_CHECK(cudaEventRecord(window->begin,0));
            fluxes(filter,overlap.interior.plan);
            GPU_CHECK(cudaEventRecord(window->end,0));
        }
        const auto syncStart=Clock::now();
        if(txCount) {
            GPU_CHECK(cudaEventSynchronize(P0.txReady));
            float packMs=0.,d2hMs=0.;
            GPU_CHECK(cudaEventElapsedTime(&packMs,P0.remoteStart,P0.remotePacked));
            GPU_CHECK(cudaEventElapsedTime(&d2hMs,P0.remotePacked,P0.txReady));
            timing.packMs+=packMs;
            timing.d2hMs+=d2hMs;
            ++timing.packSamples;
            ++timing.d2hSamples;
        }
#ifdef ADFLOW_M5_TIMERS
        m.deviceWait+=elapsed(syncStart);
#endif
        timing.wait+=elapsed(syncStart);
        const auto exchangeStart=Clock::now();
        // With a send, txReady already depends on the previous default-stream H2D.
        if(m.rxCopied) GPU_CHECK(cudaEventSynchronize(m.rxCopied));
        m.exchange(m.kind,width,m.txHost,m.rxHost);
#ifdef ADFLOW_M5_TIMERS
        m.callback+=elapsed(exchangeStart);
#endif
        timing.callback+=elapsed(exchangeStart);
        const auto receiveStart=Clock::now();
        if(m.nrecv) {
            bool receiveTimed=false;
            timing.scatterOnly=window!=nullptr;
            if(window) GPU_CHECK(cudaEventRecord(window->incoming,P0.stream));
            else receiveTimed=p0StartGpu(P0.receiveGpu,stage,p0ReceiveGpu);
            GPU_CHECK(cudaMemcpyAsync(m.rx,m.rxHost,rxCount*sizeof(double),cudaMemcpyHostToDevice,
                                      window?P0.stream:0));
            if(window) {
                GPU_CHECK(cudaEventRecord(window->ready,P0.stream));
                GPU_CHECK(cudaStreamWaitEvent(0,window->ready,0));
                receiveTimed=p0StartGpu(P0.receiveGpu,stage,p0ReceiveGpu);
            }
            if(m.rxCopied) GPU_CHECK(cudaEventRecord(m.rxCopied,0));
            scatterRows<width><<<1+(m.nrecv-1)/256,256>>>(S.dev,m.dst+m.nlocal,m.rx,m.nrecv);
            GPU_CHECK(cudaGetLastError());
            p0StopGpu(P0.receiveGpu,receiveTimed);
        }
#ifdef ADFLOW_M5_TIMERS
        if(rxCount) m.receive+=elapsed(receiveStart);
#endif
        if(rxCount) timing.receiveHost+=elapsed(receiveStart);
    } else {
        P0Peer &peer=p0Peer(m);
        const bool localTimed=p0StartGpu(P0.localGpu,stage,p0LocalGpu);
        if(sources) {
            packRows<width><<<1+(sources-1)/256,256>>>(S.dev,m.src,m.pack,sources);
            GPU_CHECK(cudaGetLastError());
        }
        if(m.nlocal) {
            scatterRows<width><<<1+(m.nlocal-1)/256,256>>>(S.dev,m.dst,m.pack,m.nlocal);
            GPU_CHECK(cudaGetLastError());
        }
        p0StopGpu(P0.localGpu,localTimed && sources);
        const auto syncStart=Clock::now();
        GPU_CHECK(cudaEventRecord(P0.sourceReady,0));
        GPU_CHECK(cudaEventSynchronize(P0.sourceReady));
        p0CollectGpu(P0.localGpu,false);
#ifdef ADFLOW_M5_TIMERS
        m.deviceWait+=elapsed(syncStart);
        const auto exchangeStart=Clock::now();
#else
        const auto exchangeStart=Clock::now();
#endif
        timing.wait+=elapsed(syncStart);
        p0Barrier();
#ifdef ADFLOW_M5_TIMERS
        m.callback+=elapsed(exchangeStart);
        const auto receiveStart=Clock::now();
#else
        const auto receiveStart=Clock::now();
#endif
        timing.callback+=elapsed(exchangeStart);
        if(m.nrecv) {
            const bool receiveTimed=p0StartGpu(P0.receiveGpu,stage,p0ReceiveGpu);
            const double *values=peer.pack+size_t(peer.nlocal)*width;
            scatterRows<width><<<1+(m.nrecv-1)/256,256>>>(S.dev,m.dst+m.nlocal,values,m.nrecv);
            GPU_CHECK(cudaGetLastError());
            p0StopGpu(P0.receiveGpu,receiveTimed);
        }
        GPU_CHECK(cudaEventRecord(P0.sourceReady,0));
        GPU_CHECK(cudaEventSynchronize(P0.sourceReady));
        p0CollectGpu(P0.receiveGpu,false);
#ifdef ADFLOW_M5_TIMERS
        m.receive+=elapsed(receiveStart);
        const auto releaseStart=Clock::now();
#endif
        timing.receiveHost+=elapsed(receiveStart);
        p0Barrier();
#ifdef ADFLOW_M5_TIMERS
        m.callback+=elapsed(releaseStart);
        timing.callback+=elapsed(releaseStart);
#endif
    }
    recordExchange(m,width,stage,txCount*sizeof(double),rxCount*sizeof(double));
    timing.total+=elapsed(totalStart);
}

} // Close resident.cu's anonymous namespace for the externally callable API.

extern "C" void p0TransportInit() {p0Init();}
extern "C" void p0TransportEnd() {p0End();}
extern "C" void p0Reduce(double *device,int nsum,int nmax) {p0ReduceImpl(device,nsum,nmax);}

namespace {
// Resume resident.cu's anonymous namespace for exchangeAll and the remaining implementation.
