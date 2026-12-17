#include "gpu_common.cuh"
__global__ void square(double *x) { x[0] *= x[0]; }
int main() {
    int n; GPU_CHECK(cudaGetDeviceCount(&n));
    cudaDeviceProp p; GPU_CHECK(cudaGetDeviceProperties(&p,0));
    printf("count=%d name=%s sm=%d%d mapped=%d pageable=%d hostpt=%d\n",n,p.name,p.major,p.minor,p.canMapHostMemory,p.pageableMemoryAccess,p.pageableMemoryAccessUsesHostPageTables);
    double x=3, *d; GPU_CHECK(cudaMalloc(&d,sizeof(double)));
    GPU_CHECK(cudaMemcpy(d,&x,sizeof x,cudaMemcpyHostToDevice));
    square<<<1,1>>>(d); GPU_CHECK(cudaMemcpy(&x,d,sizeof x,cudaMemcpyDeviceToHost));
    printf("FP64 square(3)=%f\n", x);
    GPU_CHECK(cudaFree(d)); return n!=1 || x!=9;
}
