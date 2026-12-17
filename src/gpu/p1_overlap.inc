// The two parts of a stage write disjoint per-block buffers. Only the
// interface group needs remote halos. Both execute on the default stream.
struct FluxGroup {
    flux_batch::Plan plan{};
    int blocks=0;
    long long cells=0;
};

__global__ void soundSpeed(const RBlock *blocks,const flux_batch::Tile *tiles,bool sst) {
    const auto t=tiles[blockIdx.x];
    const auto &a=blocks[t.b];
    if(t.id()>=a.one) return;
    const int h=indexOf(a,t.id(),1);
    const double pk=sst?(2./3.)*a.w[h]*a.w[h+5*a.pad]:0.;
    a.aa[h]=a.gamma[h]*(a.p[h]-pk)/a.w[h];
}

void fluxes(double filter,const flux_batch::Plan &plan) {
    batchCentral(plan);
    if(filter!=0.) {
        batchJst(filter,plan);
        soundSpeed<<<plan.halo.count,flux_batch::threads>>>(S.dev,plan.halo.tiles,S.coef.nw==7);
        batchViscous(filter,plan);
    }
    GPU_CHECK(cudaGetLastError());
}

struct RKWindow {
    cudaEvent_t outgoing{},begin{},end{},incoming{},ready{};
    double transferMs=0.,computeMs=0.,concurrentMs=0.,h2dMs=0.,h2dConcurrentMs=0.;
    int calls=0;

    void allocate() {
        for(auto event : {&outgoing,&begin,&end,&incoming,&ready})
            GPU_CHECK(cudaEventCreate(event));
    }
    void release() {
        for(auto event : {outgoing,begin,end,incoming,ready})
            GPU_CHECK(cudaEventDestroy(event));
    }

    // All five events have completed at the existing end-of-step status read.
    void collect() {
        auto sinceSend=[&](cudaEvent_t event) {
            float ms;
            GPU_CHECK(cudaEventElapsedTime(&ms,outgoing,event));
            return double(ms);
        };
        const double fluxStart=sinceSend(begin), fluxEnd=sinceSend(end);
        const double copyStart=sinceSend(incoming), copyEnd=sinceSend(ready);
        auto intersection=[&](double start) {
            return std::max(0.,std::min(fluxEnd,copyEnd)-std::max(fluxStart,start));
        };
        transferMs+=copyEnd;
        computeMs+=fluxEnd-fluxStart;
        concurrentMs+=intersection(0.);
        h2dMs+=copyEnd-copyStart;
        h2dConcurrentMs+=intersection(copyStart);
        ++calls;
    }
};

struct RKOverlap {
    std::vector<unsigned char> remote;
    FluxGroup interior,interface;
    RKWindow stages[4];
    bool enabled=false;

    void setup(bool stagedPair) {
        const char *option=std::getenv("P1_OVERLAP");
        require(!option || !std::strcmp(option,"0") || !std::strcmp(option,"1"),
                "P1_OVERLAP must be 0 or 1");
        const char *method=std::getenv("P1_METHOD");
        if((option && *option=='0') || !stagedPair || S.overset ||
           (method && std::strcmp(method,"rk")) || !S.halo.nsend || !S.halo.nrecv) return;
        for(int b=0;b<blockCount();++b) {
            auto &g=remote.at(b)?interface:interior;
            ++g.blocks;
            g.cells+=hostBlock(b).n;
        }
        if(!interior.blocks || !interface.blocks) return;
        interior.plan=flux_batch::selectBlocks(remote,false);
        interface.plan=flux_batch::selectBlocks(remote,true);
        for(auto &w : stages) w.allocate();
        enabled=true;
    }

    void finish(const std::string &rank) {
        if(enabled) {
            FILE *out=fopen(("p1_overlap."+rank+".csv").c_str(),"w");
            require(out!=nullptr,"cannot create overlap timings");
            fprintf(out,"stage,calls,independent_blocks,interface_blocks,independent_cells,interface_cells,"
                        "pipeline_ms,independent_flux_ms,concurrent_ms,h2d_ms,h2d_concurrent_ms\n");
            int stage=0;
            for(auto &w:stages) {
                fprintf(out,"rk%d,%d,%d,%d,%lld,%lld,%.9f,%.9f,%.9f,%.9f,%.9f\n",
                        ++stage,w.calls,interior.blocks,interface.blocks,interior.cells,interface.cells,
                        w.transferMs,w.computeMs,w.concurrentMs,w.h2dMs,w.h2dConcurrentMs);
                w.release();
            }
            require(fclose(out)==0,"cannot finish overlap timings");
        }
        *this=RKOverlap{};
    }
} overlap;
