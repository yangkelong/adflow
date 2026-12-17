#pragma once
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstddef>
#include <limits>

// This backend is synchronous at the boundary with the host ADflow routines.
// Slots and immutable grid data persist between calls. Each solver has its
// own Fortran flag; release cached allocations before changing grids.
inline void gpu_check(cudaError_t err, const char *expr, const char *file, int line) {
    if (err != cudaSuccess) {
        std::fprintf(stderr,"ADflow CUDA error %s:%d %s: %s\n",file,line,expr,cudaGetErrorString(err));
        std::abort();
    }
}
#define GPU_CHECK(call) gpu_check((call),#call,__FILE__,__LINE__)
struct GpuStage {
    explicit GpuStage(const char *label);
    GpuStage(const GpuStage &) = delete;
    void *reserve(size_t bytes);
    void *geometry(const void *host, size_t bytes);
    void finish();
    template<class T> T *alloc(size_t n) {
        if (n > std::numeric_limits<size_t>::max()/sizeof(T)) std::abort();
        return static_cast<T *>(reserve(n*sizeof(T)));
    }
    template<class T> T *in(const T *host, size_t n) {
        T *d = alloc<T>(n);
        if (n) GPU_CHECK(cudaMemcpyAsync(d,host,n*sizeof(T),cudaMemcpyHostToDevice));
        h2d += n*sizeof(T);
        return d;
    }
    template<class T> T *fixed(const T *host, size_t n) {
        return static_cast<T *>(geometry(host,n*sizeof(T)));
    }
    template<class T> void out(T *host, const T *d, size_t n) {
        if (n) GPU_CHECK(cudaMemcpyAsync(host,d,n*sizeof(T),cudaMemcpyDeviceToHost));
        d2h += n*sizeof(T);
    }
    const char *name;
    size_t next=0, h2d=0, d2h=0;
    int64_t start;
};
