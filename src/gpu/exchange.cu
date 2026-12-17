// Single-rank host_only DCI and local 1-to-1 cell halos. Fortran packs
// unique input cells in block order, then scatters the returned buffer
// to whichever realCommVars are bound for this call (including probes).
#include "gpu_common.cuh"

namespace {
__global__ void gatherScatter(int channels, int rows, const int *route,
                              const double *in, double *out) {
    const int row = blockIdx.x*blockDim.x + threadIdx.x;
    if (row >= rows) return;
    const int src = route[2*row]*channels;
    const int dst = route[2*row+1]*channels;
    // Every destination appears exactly once. All weights are exactly
    // one, so assignment preserves bit patterns without arithmetic.
    for (int c=0; c<channels; ++c) out[dst+c]=in[src+c];
}
}

extern "C" void adflow_gpu_exchange(int stage, int channels, int nin, int nout,
                                     const int *route, const double *src, double *dst) {
    GpuStage s(stage==0 ? "dci_host_only" : stage==1 ? "halo_1" : "halo_2");
    const int *map = s.fixed(route, 2ull*nout);
    const double *in = s.in(src, size_t(channels)*nin);
    double *out = s.alloc<double>(size_t(channels)*nout);
    gatherScatter<<<(nout+255)/256,256>>>(channels,nout,map,in,out);
    GPU_CHECK(cudaGetLastError());
    s.out(dst,out,size_t(channels)*nout);
    s.finish();
}
