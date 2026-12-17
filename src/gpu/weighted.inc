// Included in resident.cu. Registration happens before rs_begin; all maps are
// immutable from weightedReady to weightedEnd. One CSR row per owned receiver.
struct Layer {
    int rows=0, sends=0, receives=0, passes=1;
    std::vector<int2> src, dst, col;
    std::vector<int> ptr;
    std::vector<double> weight;
    int2 *packIndex=nullptr,*targets=nullptr,*donors=nullptr;
    int *offsets=nullptr;
    double *coeff=nullptr,*scratch=nullptr;
};
std::vector<Layer> weighted;
double *wtx=nullptr,*wrx=nullptr,*wSend=nullptr,*wRecv=nullptr;

extern "C" void p1_operator(int rows,int ns,int nr,int passes,const int2 *src,const int2 *dst,
                            const int *ptr,const int2 *col,const double *weight) {
    require(rows>=0 && ns>=0 && nr>=0 && ptr[0]==0,"invalid CSR size");
    Layer &a=weighted.emplace_back();
    require(passes>0 && passes<=128,"DCI sweep count");
    a.passes=passes; a.rows=rows; a.sends=ns; a.receives=nr;
    a.src.assign(src,src+ns);
    a.dst.assign(dst,dst+rows);
    a.ptr.assign(ptr,ptr+rows+1);
    for(int i=0;i<rows;i++)
        require(ptr[i+1]>ptr[i] && ptr[i+1]-ptr[i]<=32,"invalid DCI stencil");
    a.col.assign(col,col+ptr[rows]);
    a.weight.assign(weight,weight+ptr[rows]);
}
void weightedReady() {
    int capacity=0;
    auto valid=[](int2 p) {
        return p.x>=0 && p.x<blockCount() && p.y>=0 && p.y<hostBlock(p.x).pad;
    };
    for(Layer &a:weighted) {
        for(auto p:a.src) require(valid(p),"DCI send address");
        for(auto p:a.dst) require(valid(p),"DCI target address");
        for(auto p:a.col)
            require(valid(p) || (p.x==-1 && p.y>=0 && p.y<a.receives),"DCI donor address");
        a.packIndex=residentAlloc<int2>(a.sends,a.src.data());
        if(a.passes>1) a.scratch=residentAlloc<double>(size_t(a.rows)*10);
        a.targets=residentAlloc<int2>(a.rows,a.dst.data());
        a.donors=residentAlloc<int2>(a.col.size(),a.col.data());
        a.offsets=residentAlloc<int>(a.ptr.size(),a.ptr.data());
        a.coeff=residentAlloc<double>(a.weight.size(),a.weight.data());
        capacity=std::max(capacity,std::max(a.sends,a.receives));
        fprintf(stderr,"P1_CSR rows=%d nnz=%zu send=%d recv=%d\n",a.rows,a.col.size(),a.sends,a.receives);
        a.src={}; a.dst={}; a.ptr={}; a.col={}; a.weight={};
    }
    if(capacity>0) {
        require(capacity<=INT_MAX/10,"DCI MPI count overflow");
        const size_t n=size_t(capacity)*10;
        wSend=residentAlloc<double>(n);
        wRecv=residentAlloc<double>(n);
        GPU_CHECK(cudaMallocHost(&wtx,n*sizeof(double)));
        GPU_CHECK(cudaMallocHost(&wrx,n*sizeof(double)));
        S.pinned+=2*n*sizeof(double);
        std::fill_n(wtx,n,0.);
    }
}
void weightedEnd() {
    if(wtx) GPU_CHECK(cudaFreeHost(wtx));
    if(wrx) GPU_CHECK(cudaFreeHost(wrx));
    wtx=wrx=wSend=wRecv=nullptr;
    weighted.clear();
}
template<int width>
__global__ void weightedRows(const RBlock *blocks,int rows,const int2 *targets,
                             const int *ptr,const int2 *col,const double *weight,const double *rx,double *scratch) {
    const int row=blockIdx.x*blockDim.x+threadIdx.x;
    if(row>=rows) return;
    double sum[width]={};
    for(int j=ptr[row];j<ptr[row+1];++j) {
        const int2 p=col[j];
        #pragma unroll
        for(int c=0;c<width;c++)
            sum[c]+=weight[j]*(p.x<0?rx[size_t(p.y)*width+c]:entry<width>(blocks[p.x],p.y,c));
    }
    const int2 r=targets[row];
    #pragma unroll
    for(int c=0;c<width;c++) {
        if(scratch) scratch[size_t(row)*width+c]=sum[c];
        else entry<width>(blocks[r.x],r.y,c)=sum[c];
    }
}
template<int width> void weightedExchange(const std::string &stage,Exchange callback) {
    for(const Layer &a:weighted) for(int pass=0;pass<a.passes;pass++) {
        const auto start=Clock::now();
        const size_t tx=size_t(a.sends)*width*sizeof(double);
        const size_t rx=size_t(a.receives)*width*sizeof(double);
        if(a.sends) {
            packRows<width><<<(a.sends+255)/256,256>>>(S.dev,a.packIndex,wSend,a.sends);
            GPU_CHECK(cudaMemcpy(wtx,wSend,tx,cudaMemcpyDeviceToHost));
        }
        // Sendrecv uses equal counts. Only packed real entries cross PCIe.
        const auto before=Clock::now();
        if(tx || rx) callback(p0ReduceKind,std::max(a.sends,a.receives)*width,wtx,wrx);
        const auto after=Clock::now();
        if(rx) GPU_CHECK(cudaMemcpy(wRecv,wrx,rx,cudaMemcpyHostToDevice));
        if(a.rows)
            weightedRows<width><<<(a.rows+255)/256,256>>>(S.dev,a.rows,a.targets,a.offsets,a.donors,a.coeff,wRecv,a.scratch);
        if(a.rows && a.scratch)
            scatterRows<width><<<(a.rows+255)/256,256>>>(S.dev,a.targets,a.scratch,a.rows);
        GPU_CHECK(cudaGetLastError());
        recordExchange(S.dci,width,stage,tx,rx);
        if(P0.initialized) {
            auto &timing=p0Timing(stage,S.dci.kind,width);
            ++timing.calls;
            timing.total+=elapsed(start);
            timing.wait+=std::chrono::duration<double>(before-start).count();
            timing.callback+=std::chrono::duration<double>(after-before).count();
            timing.receiveHost+=elapsed(after);
            S.csrWire+=std::max(tx,rx);
        }
    }
}

// Drive the exact production row kernel with two synthetic scalar channels.
// The independent validator uses dense physical addresses and no flow solver.
extern "C" void p1_probe(int device,int n,double *values,Exchange callback) {
    require(!weighted.empty() && S.blocks.empty() && n>0,"invalid standalone probe");
    GPU_CHECK(cudaSetDevice(device));
    S.blocks.resize(1);
    S.blocks[0].pad=n;
    S.blocks[0].w=residentAlloc<double>(size_t(n)*2,values);
    S.dev=residentAlloc<RBlock>(1,S.blocks.data());
    weightedReady();
    weightedExchange<2>("probe",callback);
    GPU_CHECK(cudaMemcpy(values,S.blocks[0].w,size_t(n)*2*sizeof(double),cudaMemcpyDeviceToHost));
    weightedEnd();
    freeState();
}
