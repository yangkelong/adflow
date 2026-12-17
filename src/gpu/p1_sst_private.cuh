#pragma once
#include "resident.cuh"
#include <cmath>

namespace p1_sst {

constexpr int threads = 128;
constexpr double betaStar = 0.09;
constexpr double beta1 = 0.075;
constexpr double beta2 = 0.0828;
constexpr double sigmaK1 = 0.85;
constexpr double sigmaK2 = 1.0;
constexpr double sigmaW1 = 0.5;
constexpr double sigmaW2 = 0.856;
constexpr double a1 = 0.31;
constexpr double kappa = 0.41;
constexpr double tiny = 1.e-30;
constexpr double crossEps = 2.220446049250313e-16;

struct Params {
    double kInf, omegaInf, productionLimit, relaxDiag, relaxUpdate;
    double gamma1, gamma2, omegaFloor, velocity[3];
    bool vorticity, secondOrder;
};
struct Tile { int block, first; };
struct Work {
    double *cross, *production;
    double *rhs, *diag, *lo, *hi, *pivot;
    const unsigned char *wall;
};
struct Face { int first, count, kind; };
struct Row { int ghost, inward, side, distance; };
struct Boundary {
    int nface;
    const Face *faces;
    const Row *rows;
};
struct BlockWork {
    Work work;
    Boundary boundary;
};

__device__ __forceinline__ int clampCell(int x, int n) {
    return x < 0 ? 0 : (x >= n ? n-1 : x);
}
__device__ __forceinline__ int ownedHalo(const RBlock &b, int q) {
    const int i = q % b.nx, j = q / b.nx % b.ny, k = q / (b.nx*b.ny);
    return b.cell(i+2,j+2,k+2);
}
__device__ __forceinline__ int oneHalo(const RBlock &b, int q) {
    const int nx = b.nx+2, ny = b.ny+2;
    const int i = q % nx, j = q / nx % ny, k = q / (nx*ny);
    return b.cell(i+1,j+1,k+1);
}
__device__ __forceinline__ int oneIndex(const RBlock &b, int i, int j, int k) {
    return (i+1) + (b.nx+2)*((j+1) + (b.ny+2)*(k+1));
}
__device__ __forceinline__ int distanceIndex(const RBlock &b, int i, int j, int k) {
    return clampCell(i,b.nx) + b.nx*(clampCell(j,b.ny) + b.ny*clampCell(k,b.nz));
}
__device__ __forceinline__ double wallDistance(const RBlock &b, int i, int j, int k) {
    return fmax(b.d2wall[distanceIndex(b,i,j,k)],tiny);
}

__device__ __forceinline__ void metricPair(const RBlock &b, int i, int j, int k,
                                           int d, double *lo, double *hi) {
    const int ni = b.nx+2+(d==0), nj = b.ny+2+(d==1), nk = b.nz+2+(d==2);
    const int face = i+1+(d==0) + ni*(j+1+(d==1) + nj*(k+1+(d==2)));
    const int step = d==0 ? 1 : (d==1 ? ni : ni*nj);
    const int span = ni*nj*nk;
    const double *area = d==0 ? b.si : (d==1 ? b.sj : b.sk);
    #pragma unroll
    for (int c=0; c<3; ++c) {
        lo[c] = area[face-step+c*span];
        hi[c] = area[face+c*span];
    }
}

__device__ __forceinline__ void scalarDerivatives(const RBlock &b, int i, int j, int k,
                                                  int h, double omegaFloor,
                                                  double *gk, double *gw) {
    const int stride[3] = {1,b.nx+4,(b.nx+4)*(b.ny+4)};
    const double *pk = b.w+5*b.pad, *pw = b.w+6*b.pad;
    #pragma unroll
    for (int c=0; c<3; ++c) gk[c] = gw[c] = 0.;
    #pragma unroll
    for (int d=0; d<3; ++d) {
        double lo[3], hi[3];
        metricPair(b,i,j,k,d,lo,hi);
        const int s = stride[d];
        const double kp = pk[h+s], km = pk[h-s];
        const double wp = log(fmax(fabs(pw[h+s]),omegaFloor));
        const double wm = log(fmax(fabs(pw[h-s]),omegaFloor));
        #pragma unroll
        for (int c=0; c<3; ++c) {
            gk[c] += kp*hi[c]-km*lo[c];
            gw[c] += wp*hi[c]-wm*lo[c];
        }
    }
    const double scale = 0.5/b.vol[h];
    #pragma unroll
    for (int c=0; c<3; ++c) { gk[c] *= scale; gw[c] *= scale; }
}

__device__ __forceinline__ void velocityDerivatives(const RBlock &b, int i, int j, int k,
                                                    int h, double &vort2, double &strain2) {
    const int stride[3] = {1,b.nx+4,(b.nx+4)*(b.ny+4)};
    double g[3][3] = {};
    #pragma unroll
    for (int d=0; d<3; ++d) {
        double lo[3], hi[3];
        metricPair(b,i,j,k,d,lo,hi);
        const int s = stride[d];
        #pragma unroll
        for (int c=0; c<3; ++c) {
            #pragma unroll
            for (int u=0; u<3; ++u) {
                const double *v = b.w+(u+1)*b.pad;
                g[u][c] += v[h+s]*hi[c]-v[h-s]*lo[c];
            }
        }
    }
    const double scale = 0.5/b.vol[h];
    #pragma unroll
    for (int u=0; u<3; ++u)
        #pragma unroll
        for (int c=0; c<3; ++c) g[u][c] *= scale;
    const double wx = g[2][1]-g[1][2];
    const double wy = g[0][2]-g[2][0];
    const double wz = g[1][0]-g[0][1];
    vort2 = wx*wx+wy*wy+wz*wz;
    const double xy = 0.5*(g[0][1]+g[1][0]);
    const double xz = 0.5*(g[0][2]+g[2][0]);
    const double yz = 0.5*(g[1][2]+g[2][1]);
    const double div = g[0][0]+g[1][1]+g[2][2];
    strain2 = fmax(2.*(g[0][0]*g[0][0]+g[1][1]*g[1][1]+g[2][2]*g[2][2])
                   +4.*(xy*xy+xz*xz+yz*yz)-(2./3.)*div*div,0.);
}

__global__ void blendBatch(const RBlock *blocks, const BlockWork *works,
                           const Tile *tiles, Params p) {
    const Tile t = tiles[blockIdx.x];
    const int q = t.first+threadIdx.x;
    const RBlock &b = blocks[t.block];
    if (q >= b.one) return;
    const Work &work = works[t.block].work;
    const int nx = b.nx+2, ny = b.ny+2;
    const int ia = q % nx, ja = q / nx % ny, ka = q / (nx*ny);
    const int i = ia-1, j = ja-1, k = ka-1;
    if(i<0 || i>=b.nx || j<0 || j>=b.ny || k<0 || k>=b.nz) return;
    const int h = oneHalo(b,q);
    double gk[3], gw[3];
    scalarDerivatives(b,i,j,k,h,p.omegaFloor,gk,gw);
    if (i>=0 && i<b.nx && j>=0 && j<b.ny && k>=0 && k<b.nz) {
        double vort2, strain2;
        velocityDerivatives(b,i,j,k,h,vort2,strain2);
        work.production[i+b.nx*(j+b.ny*k)] = p.vorticity ? vort2 : strain2;
    }
    const double cross = gk[0]*gw[0]+gk[1]*gw[1]+gk[2]*gw[2];
    work.cross[q] = cross;
    const double rho = fmax(b.w[h],tiny);
    const double kval = fmax(b.w[h+5*b.pad],0.);
    const double omega = fmax(b.w[h+6*b.pad],p.omegaFloor);
    const double mu = fmax(b.rlv[h],0.);
    const double d = wallDistance(b,i,j,k);
    const double argA = fmax(sqrt(kval)/(betaStar*omega*d),500.*mu/(rho*omega*d*d));
    const double argB = 2.*kval/(fmax(crossEps,cross)*d*d);
    const double arg1 = fmin(argA,argB);
    const double arg12 = arg1*arg1;
    b.blend[h] = tanh(arg12*arg12);
}

__device__ inline double difference(const double *q, int h, int s,
                                    bool positive, bool order2) {
    const int left = positive ? h-s : h;
    const double d = q[left+s] - q[left];
    if (!order2) return d;
    const double dp = q[left+2*s] - q[left+s];
    const double dm = q[left] - q[left-s];
    const double half = positive ? 0.5 : -0.5;
    double result = d;
    if (d*dp > 0.) result += half * (fabs(d) < fabs(dp) ? d : dp);
    if (d*dm > 0.) result -= half * (fabs(d) < fabs(dm) ? d : dm);
    return result;
}

__global__ void assembleBatch(const RBlock *blocks, const BlockWork *works,
                              const Tile *tiles, Params p) {
    const Tile t = tiles[blockIdx.x];
    const int q = t.first+threadIdx.x;
    const RBlock &b = blocks[t.block];
    if (q >= b.n) return;
    const Work &work = works[t.block].work;
    const int i = q % b.nx, j = q / b.nx % b.ny, k = q / (b.nx*b.ny);
    const int h = ownedHalo(b,q), oi = oneIndex(b,i,j,k);
    const int stride[3] = {1,b.nx+4,(b.nx+4)*(b.ny+4)};
    const double *pk = b.w+5*b.pad, *pw = b.w+6*b.pad;
    const double rho = fmax(b.w[h],tiny);
    const double kval = fmax(pk[h],0.), omega = fmax(pw[h],p.omegaFloor);
    const double f1 = b.blend[h], f2 = 1.-f1;
    const double gamma = f1*p.gamma1+f2*p.gamma2;
    const double beta = f1*beta1+f2*beta2;
    const double destruction = betaStar*kval*omega;
    const double production = fmin(b.rev[h]*work.production[q]/rho,p.productionLimit*destruction);
    double rhs[2] = {production-destruction,
                     gamma*work.production[q]+2.*f2*sigmaW2*work.cross[oi]-beta*omega*omega};
    double cm[2][3] = {}, cp[2][3] = {};
    double diag[2] = {betaStar*omega, 2.*beta*omega};
    const int pos[3]={i,j,k}, extent[3]={b.nx,b.ny,b.nz};
    #pragma unroll
    for (int d=2; d>=0; --d) {
        double lo[3], hi[3];
        metricPair(b,i,j,k,d,lo,hi);
        const int s = stride[d];
        const double vi = 1./b.vol[h];
        const double normal[3] = {0.5*(hi[0]+lo[0])*vi,
                                  0.5*(hi[1]+lo[1])*vi,
                                  0.5*(hi[2]+lo[2])*vi};
        const double uu = normal[0]*b.w[h+b.pad]+normal[1]*b.w[h+2*b.pad]
                         +normal[2]*b.w[h+3*b.pad];
        const bool positive = uu>0.;
        #pragma unroll
        for(int e=0;e<2;++e) {
            rhs[e]-=uu*difference(e==0?pk:pw,h,s,positive,p.secondOrder);
            diag[e]+=fabs(uu);
            if(pos[d]==(positive?0:extent[d]-1) && work.wall[h+(positive?-s:s)])
                diag[e]+=fabs(uu);
        }
        const double vm = 2./(b.vol[h]+b.vol[h-s]);
        const double vp = 2./(b.vol[h]+b.vol[h+s]);
        const double ttm = (lo[0]*vm)*normal[0]+(lo[1]*vm)*normal[1]+(lo[2]*vm)*normal[2];
        const double ttp = (hi[0]*vp)*normal[0]+(hi[1]*vp)*normal[1]+(hi[2]*vp)*normal[2];
        const double mulm = 0.5*(b.rlv[h-s]+b.rlv[h]);
        const double mulp = 0.5*(b.rlv[h+s]+b.rlv[h]);
        const double fm = b.blend[h-s], fp = b.blend[h+s];
        const double sigKm = fm*sigmaK1+(1.-fm)*sigmaK2;
        const double sigKp = fp*sigmaK1+(1.-fp)*sigmaK2;
        const double sigK0 = f1*sigmaK1+f2*sigmaK2;
        const double sigWm = fm*sigmaW1+(1.-fm)*sigmaW2;
        const double sigWp = fp*sigmaW1+(1.-fp)*sigmaW2;
        const double sigW0 = f1*sigmaW1+f2*sigmaW2;
        cm[0][d] = ttm*(mulm+0.5*(sigKm*b.rev[h-s]+sigK0*b.rev[h]))/rho;
        cp[0][d] = ttp*(mulp+0.5*(sigKp*b.rev[h+s]+sigK0*b.rev[h]))/rho;
        cm[1][d] = ttm*(mulm+0.5*(sigWm*b.rev[h-s]+sigW0*b.rev[h]))/rho;
        cp[1][d] = ttp*(mulp+0.5*(sigWp*b.rev[h+s]+sigW0*b.rev[h]))/rho;
        for(int e=0;e<2;++e) {
            work.lo[q+(2*d+e)*b.n] = -cm[e][d]-fmax(uu,0.);
            work.hi[q+(2*d+e)*b.n] = -cp[e][d]+fmin(uu,0.);
        }
    }
    #pragma unroll
    for (int d=2; d>=0; --d) {
        const int s = stride[d];
        #pragma unroll
        for (int e=0; e<2; ++e) {
            const double *v = e==0 ? pk : pw;
            const double sum=cm[e][d]+cp[e][d];
            rhs[e]=rhs[e]+cm[e][d]*v[h-s]-sum*v[h]+cp[e][d]*v[h+s];
            diag[e]+=sum;
            if(pos[d]==0) diag[e]+=cm[e][d]*work.wall[h-s];
            else if(pos[d]==extent[d]-1) diag[e]+=cp[e][d]*work.wall[h+s];
        }
    }
    // SSTSolve uses steady DDADI, with the model's own relaxation.
    for(int e=0;e<2;++e) {
        work.rhs[q+e*b.n]=rhs[e];
        work.diag[q+e*b.n]=p.relaxDiag*diag[e];
        b.dw[h+(5+e)*b.pad]=-b.volRef[h]*rhs[e];
    }
}

// The supported BC matrices are diagonal. Keep the two pivots together
// to match the original 2 by 2 elimination and the J, I, K sweep order.
template<int D>
__global__ void sweep(const RBlock *blocks,const BlockWork *works,const Tile *tiles) {
    const Tile t=tiles[blockIdx.x];
    const RBlock &b=blocks[t.block];
    const Work &w=works[t.block].work;
    const int len=D==0?b.nx:D==1?b.ny:b.nz, step=D==0?1:D==1?b.nx:b.nx*b.ny;
    const int line=t.first+threadIdx.x;
    if(line>=b.n/len) return;
    const int start=(line/step)*len*step+line%step, end=start+(len-1)*step;
    const double *lo=w.lo+2*D*b.n, *hi=w.hi+2*D*b.n;
    w.pivot[end]=w.diag[end];
    w.pivot[end+b.n]=w.diag[end+b.n];
    for(int q=end-step;q>=start;q-=step) {
        double inv=1./(w.pivot[q+step]*w.pivot[q+step+b.n]);
        #pragma unroll
        for(int e=0;e<2;e++) {
            const int a=q+e*b.n;
            const double ratio=hi[a]*w.pivot[q+step+(1-e)*b.n]*inv;
            w.pivot[a]=w.diag[a]-ratio*lo[a+step];
            w.rhs[a]-=ratio*w.rhs[a+step];
        }
    }
    double x[2]={};
    for(int q=start;q<=end;q+=step) {
        const double inv=1./(w.pivot[q]*w.pivot[q+b.n]);
        #pragma unroll
        for(int e=0;e<2;e++) {
            const int a=q+e*b.n;
            double v=w.rhs[a]-lo[a]*x[e];
            x[e]=inv*(w.pivot[q+(1-e)*b.n]*v);
            w.rhs[a]=D==2?x[e]:x[e]*w.diag[a];
        }
    }
}

__global__ void updateBatch(const RBlock *blocks, const BlockWork *works, const Tile *tiles,
                            Params p) {
    const Tile t = tiles[blockIdx.x];
    const int q = t.first+threadIdx.x;
    const RBlock &b = blocks[t.block];
    if (q >= b.n || b.iblank[ownedHalo(b,q)]<=0) return;
    const Work &work = works[t.block].work;
    const int h = ownedHalo(b,q);
    #pragma unroll
    for (int e=0; e<2; ++e) {
        double *v = b.w+(5+e)*b.pad;
        const double delta = p.relaxUpdate*work.rhs[q+e*b.n];
        v[h] = fmax(v[h]+delta,e==0 ? 0. : p.omegaFloor);
    }
}

__global__ void eddyBatch(const RBlock *blocks, const Tile *tiles, Params p) {
    const Tile t = tiles[blockIdx.x];
    const int q = t.first+threadIdx.x;
    const RBlock &b = blocks[t.block];
    if (q >= b.n) return;
    const int i = q % b.nx, j = q / b.nx % b.ny, k = q / (b.nx*b.ny);
    const int h = ownedHalo(b,q);
    double vort2, strain2;
    velocityDerivatives(b,i,j,k,h,vort2,strain2);
    const double rho = b.w[h];
    const double kval = fmax(b.w[h+5*b.pad],0.);
    const double omega = fmax(b.w[h+6*b.pad],p.omegaFloor);
    const double d = wallDistance(b,i,j,k);
    const double arg2 = fmax(2.*sqrt(kval)/(betaStar*omega*d),
                             500.*fmax(b.rlv[h],0.)/(fmax(rho,tiny)*omega*d*d));
    const double f2 = tanh(arg2*arg2);
    b.rev[h] = rho*a1*kval/fmax(a1*omega,f2*sqrt(vort2));
}

__device__ __forceinline__ double outwardVelocity(const RBlock &b, int h, int side, Params p) {
    const int nx = b.nx+4, ny = b.ny+4;
    int i = h % nx-2, j = h / nx % ny-2, k = h / (nx*ny)-2;
    i = clampCell(i,b.nx); j = clampCell(j,b.ny); k = clampCell(k,b.nz);
    h = b.cell(i+2,j+2,k+2);
    const int d = side/2;
    double lo[3], hi[3];
    metricPair(b,i,j,k,d,lo,hi);
    const double *normal = side%2 ? hi : lo;
    return (side%2 ? 1. : -1.)*(normal[0]*p.velocity[0]+normal[1]*p.velocity[1]+normal[2]*p.velocity[2]);
}

__global__ void blendBoundary(const RBlock *blocks, const BlockWork *works) {
    const RBlock &b = blocks[blockIdx.x];
    const Boundary &bc = works[blockIdx.x].boundary;
    for(int f=0; f<bc.nface; ++f) {
        const Face face = bc.faces[f];
        for(int i=threadIdx.x;i<face.count;i+=blockDim.x) {
            const Row r=bc.rows[face.first+i];
            b.blend[r.ghost]=b.blend[r.ghost+r.inward];
        }
        __syncthreads();
    }
}

__global__ void boundaryBatch(const RBlock *blocks, const BlockWork *works, Params p) {
    const RBlock &b = blocks[blockIdx.x];
    const Boundary &bc = works[blockIdx.x].boundary;
    for (int f=0; f<bc.nface; ++f) {
        const Face face = bc.faces[f];
        for (int r=threadIdx.x; r<face.count; r+=blockDim.x) {
            const Row row = bc.rows[face.first+r];
            const int g = row.ghost, inside = g+row.inward, outside = g-row.inward;
            double kval, omega;
            if (face.kind==2) {
                const double d = fmax(b.d2wall[row.distance],tiny);
                const double nu = fmax(b.rlv[inside],0.)/fmax(b.w[inside],tiny);
                const double wallOmega = 60.*nu/(beta1*d*d);
                kval = -fmax(b.w[inside+5*b.pad],0.);
                omega = 2.*wallOmega-b.w[inside+6*b.pad];
                b.rev[g] = -b.rev[inside];
            } else if (face.kind==3 && outwardVelocity(b,inside,row.side,p)<=0.) {
                kval = fmax(p.kInf,0.);
                omega = fmax(p.omegaInf,p.omegaFloor);
                b.rev[g] = b.rev[inside];
            } else {
                kval = b.w[inside+5*b.pad];
                omega = b.w[inside+6*b.pad];
                b.rev[g] = b.rev[inside];
            }
            b.w[g+5*b.pad] = kval;
            b.w[g+6*b.pad] = omega;
            b.w[outside+5*b.pad] = kval;
            b.w[outside+6*b.pad] = omega;
            b.rev[outside] = b.rev[g];
        }
        __syncthreads();
    }
}

} // namespace p1_sst

void sstEddy();
void sstBC();
void sstSolve();
extern "C" void p1_sst_setup(int nn, int count, const int *meta, const double *params);
