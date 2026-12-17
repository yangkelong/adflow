#pragma once

#include "flux_batch.cuh"
#include <vector>

namespace p0_wall {
constexpr int threads = 256;

struct Face {
    int block, side, i, j, stress, blank, family;
};

struct Reference {
    double pInf, pRef, x, y, z;
};

std::vector<Face> faces;
Face *deviceFaces = nullptr;
Reference reference{};
int stressBase = 0;

__device__ inline int nodeOffset(const RBlock &b, int side, int i, int j,
                                 int di, int dj) {
    const int d = (side - 1) / 2;
    const int upper = (side - 1) % 2;
    const int extent = d == 0 ? b.nx : (d == 1 ? b.ny : b.nz);
    const int normal = upper ? extent + 1 : 1;
    // xx => x(1,:,:,:) has a one-based slice of a zero-based array.
    --i;
    --j;
    const int x = d == 0 ? normal : i + di;
    const int y = d == 1 ? normal : (d == 0 ? i + di : j + dj);
    const int z = d == 2 ? normal : j + dj;
    return x + (b.nx + 3) * (y + (b.ny + 3) * z);
}

__device__ inline int areaOffset(const RBlock &b, int side, int i, int j) {
    const int d = (side - 1) / 2;
    const int upper = (side - 1) % 2;
    if (d == 0) {
        const int normal = upper ? b.nx + 1 : 1;
        return normal + (b.nx + 3) * ((i - 1) + (b.ny + 2) * (j - 1));
    }
    if (d == 1) {
        const int normal = upper ? b.ny + 1 : 1;
        return (i - 1) + (b.nx + 2) * (normal + (b.ny + 3) * (j - 1));
    }
    const int normal = upper ? b.nz + 1 : 1;
    return (i - 1) + (b.nx + 2) * ((j - 1) + (b.ny + 2) * normal);
}

__device__ inline int pressureOffset(const RBlock &b, int side, int i, int j,
                                     bool second) {
    const int d = (side - 1) / 2;
    const int upper = (side - 1) % 2;
    const int extent = d == 0 ? b.nx : (d == 1 ? b.ny : b.nz);
    const int normal = upper ? (second ? extent + 1 : extent + 2)
                             : (second ? 2 : 1);
    const int x = d == 0 ? normal : i;
    const int y = d == 1 ? normal : (d == 0 ? i : j);
    const int z = d == 2 ? normal : j;
    return b.cell(x, y, z);
}

__global__ void clear(double *out) {
    if (threadIdx.x < 12) out[threadIdx.x] = 0.0;
}

__global__ void reduce(const RBlock *blocks, const Face *faces, int count,
                       const double *walls, Reference ref, int family,
                       bool allFamilies, double *out) {
    __shared__ double partial[12][threads];
    const int id = blockIdx.x * blockDim.x + threadIdx.x;
    double value[12] = {};

    if (id < count) {
        const Face f = faces[id];
        if (allFamilies || f.family == family) {
            const RBlock &b = blocks[f.block];
            const double fact = (f.side & 1) ? -1.0 : 1.0;
            const int p1 = pressureOffset(b, f.side, f.i, f.j, false);
            const int p2 = pressureOffset(b, f.side, f.i, f.j, true);
            const double pm1 = fact * (0.5 * (b.p[p2] + b.p[p1]) - ref.pInf) * ref.pRef;

            const int d = (f.side - 1) / 2;
            const double *area = d == 0 ? b.si : (d == 1 ? b.sj : b.sk);
            const int nx = d == 0 ? b.nx + 3 : b.nx + 2;
            const int ny = d == 0 ? b.ny + 2 : (d == 1 ? b.ny + 3 : b.ny + 2);
            const int nz = d == 2 ? b.nz + 3 : b.nz + 2;
            const int sa = areaOffset(b, f.side, f.i, f.j);
            const int as = nx * ny * nz;
            const double sx = area[sa], sy = area[sa + as], sz = area[sa + 2 * as];

            const int xyz = (b.nx + 3) * (b.ny + 3) * (b.nz + 3);
            const int n00 = nodeOffset(b, f.side, f.i, f.j, 0, 0);
            const int n10 = nodeOffset(b, f.side, f.i, f.j, 1, 0);
            const int n01 = nodeOffset(b, f.side, f.i, f.j, 0, 1);
            const int n11 = nodeOffset(b, f.side, f.i, f.j, 1, 1);
            const double xc = 0.25 * (b.x[n00] + b.x[n10] + b.x[n01] + b.x[n11]) - ref.x;
            const double yc = 0.25 * (b.x[xyz + n00] + b.x[xyz + n10]
                                    + b.x[xyz + n01] + b.x[xyz + n11]) - ref.y;
            const double zc = 0.25 * (b.x[2 * xyz + n00] + b.x[2 * xyz + n10]
                                    + b.x[2 * xyz + n01] + b.x[2 * xyz + n11]) - ref.z;

            double force[3] = {pm1 * sx, pm1 * sy, pm1 * sz};
            for (int l = 0; l < 3; ++l) value[l] = force[l] * f.blank;
            value[6] = (yc * force[2] - zc * force[1]) * f.blank;
            value[7] = (zc * force[0] - xc * force[2]) * f.blank;
            value[8] = (xc * force[1] - yc * force[0]) * f.blank;

            if (f.stress >= 0) {
                const double *tau = walls + 9 * f.stress;
                force[0] = -fact * (tau[0] * sx + tau[3] * sy + tau[4] * sz) * ref.pRef;
                force[1] = -fact * (tau[3] * sx + tau[1] * sy + tau[5] * sz) * ref.pRef;
                force[2] = -fact * (tau[4] * sx + tau[5] * sy + tau[2] * sz) * ref.pRef;
                for (int l = 0; l < 3; ++l) value[3 + l] = force[l] * f.blank;
                value[9] = (yc * force[2] - zc * force[1]) * f.blank;
                value[10] = (zc * force[0] - xc * force[2]) * f.blank;
                value[11] = (xc * force[1] - yc * force[0]) * f.blank;
            }
        }
    }

    for (int l = 0; l < 12; ++l) partial[l][threadIdx.x] = value[l];
    for (int stride = threads / 2; stride > 0; stride /= 2) {
        __syncthreads();
        if (threadIdx.x < stride)
            for (int l = 0; l < 12; ++l)
                partial[l][threadIdx.x] += partial[l][threadIdx.x + stride];
    }
    if (threadIdx.x == 0)
        for (int l = 0; l < 12; ++l) atomicAdd(out + l, partial[l][0]);
}

void launch(double *out, int family, bool allFamilies) {
    if (!out) return;
    clear<<<1, 12>>>(out);
    GPU_CHECK(cudaGetLastError());
    if (faces.empty()) return;
    reduce<<<(faces.size() + threads - 1) / threads, threads>>>(
        deviceBlocks(), deviceFaces, int(faces.size()), flux_batch::plan.walls,
        reference, family, allFamilies, out);
    GPU_CHECK(cudaGetLastError());
}
} // namespace p0_wall

extern "C" void p0_register_wall(int nn, int count, const int *meta,
                                  const double *ref) {
    using namespace p0_wall;
    if (nn == 1) {
        faces.clear();
        deviceFaces = nullptr;
        stressBase = 0;
        reference = {ref[0], ref[1], ref[2], ref[3], ref[4]};
    }
    int localCount = 0;
    for (int q = 0; q < count; ++q, meta += 6) {
        const int localStress = meta[3];
        faces.push_back({nn - 1, meta[0], meta[1], meta[2],
                         localStress < 0 ? -1 : stressBase + localStress,
                         meta[4], meta[5]});
        if (localStress >= 0) localCount = localStress + 1 > localCount ? localStress + 1 : localCount;
    }
    stressBase += localCount;
    if (nn == blockCount())
        deviceFaces = residentAlloc<Face>(faces.size(), faces.data());
}

extern "C" void p0WallReduce(double *out) {
    p0_wall::launch(out, 0, true);
}

extern "C" void p0WallReduceFamily(double *out, int family) {
    p0_wall::launch(out, family, false);
}
