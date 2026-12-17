#include "gpu_common.cuh"
#include <algorithm>
#include <chrono>
#include <map>
#include <string>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
int64_t now() {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now().time_since_epoch()).count();
}
struct Slot { void *p=nullptr; size_t bytes=0; };
struct Counts { int64_t calls=0,ns=0; size_t h2d=0,d2h=0; };
std::vector<Slot> scratch;
std::map<std::pair<uintptr_t,size_t>,void*> cache;
std::map<std::string,Counts> profile;
size_t fixedBytes=0;
char label[320], bus[32];
}
GpuStage::GpuStage(const char *tag): name(tag),start(now()) {}
void *GpuStage::reserve(size_t bytes) {
    if(next==scratch.size()) scratch.emplace_back();
    Slot &a=scratch[next++];
    if(bytes>a.bytes) {
        if(a.p) GPU_CHECK(cudaFree(a.p));
        a.bytes=(bytes+65535)&~size_t(65535);
        GPU_CHECK(cudaMalloc(&a.p,a.bytes));
    }
    return a.p;
}
void *GpuStage::geometry(const void *host,size_t bytes) {
    auto &p=cache[{reinterpret_cast<uintptr_t>(host),bytes}];
    if(!p) {
        GPU_CHECK(cudaMalloc(&p,bytes));
        GPU_CHECK(cudaMemcpyAsync(p,host,bytes,cudaMemcpyHostToDevice));
        fixedBytes+=bytes;
        h2d+=bytes;
    }
    return p;
}
void GpuStage::finish() {
    GPU_CHECK(cudaGetLastError());
    GPU_CHECK(cudaStreamSynchronize(0));
    auto &a=profile[name];
    ++a.calls; a.ns+=now()-start; a.h2d+=h2d; a.d2h+=d2h;
}
extern "C" int adgpu_init() {

    const char *var=std::getenv("P0_DEVICE");
    int ordinal=var?std::atoi(var):0;
    int n=0;
    auto err=cudaGetDeviceCount(&n);
    if(err!=cudaSuccess || n<1 || n>2 || ordinal<0 || ordinal>=n) {
        fprintf(stderr,"ADflow requires one or two visible devices, got %d (%s)\n",n,cudaGetErrorString(err));
        return 1;
    }
    GPU_CHECK(cudaSetDevice(ordinal));
    cudaDeviceProp info;
    GPU_CHECK(cudaGetDeviceProperties(&info,ordinal));
    GPU_CHECK(cudaDeviceGetPCIBusId(bus,sizeof bus,ordinal));
    snprintf(label,sizeof label,"%s sm_%d%d",info.name,info.major,info.minor);
    for(auto &kv:cache) GPU_CHECK(cudaFree(kv.second));
    cache.clear(); fixedBytes=0; profile.clear();
    fprintf(stderr,"ADFLOW_CUDA %s PCI %s FP64\n",label,bus);
    return 0;
}
extern "C" void adgpu_reset_profile() {profile.clear();}
extern "C" int adgpu_stats(const char *path) {
    FILE *f=fopen(path,"w");
    if(!f) return 1;
    size_t scratchBytes=0;
    for(auto &s:scratch) scratchBytes+=s.bytes;
    fprintf(f,"{\n \"device\":\"%s\",\"pci\":\"%s\",\"geometry_B\":%zu,\"scratch_B\":%zu,\n \"stages\":{",label,bus,fixedBytes,scratchBytes);
    bool first=true;
    for(auto &kv:profile) {
        auto a=kv.second;
        fprintf(f,"%s\n  \"%s\":{\"calls\":%lld,\"stage_s\":%.9f,\"h2d_B\":%zu,\"d2h_B\":%zu}",first?"":",",kv.first.c_str(),(long long)a.calls,a.ns*1.e-9,a.h2d,a.d2h);
        first=false;
    }
    fprintf(f,"\n }}\n");
    return fclose(f);
}
