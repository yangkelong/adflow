#pragma once
#include "gpu_common.cuh"
// All base pointers use Fortran ordering. Block indexes passed from Fortran
// start at one. In C++ and on device they start at zero.
struct RBlock {
    int nx,ny,nz,n,pad,one; // physical extents, product, 2-halo count, 1-halo count
    double *w,*p,*dw,*fw,*gamma,*rlv,*rev,*aa,*dtl,*ri,*rj,*rk,*wn,*pn;
    double *si,*sj,*sk,*x,*vol,*volRef,*d2wall,*blend;
    int *iblank;
    __host__ __device__ int cell(int i,int j,int k) const {
        return i+(nx+4)*(j+(ny+4)*k);
    }
};
RBlock &hostBlock(int b);  // host descriptor containing device pointers
RBlock *deviceBlocks();    // device array of all descriptors
int blockCount();
void *residentBytes(size_t bytes,const void *initial); // nullptr allocates uninitialized storage
template<class T> T *residentAlloc(size_t n,const T *initial=nullptr) {
    return static_cast<T*>(residentBytes(n*sizeof(T),initial));
}
