#pragma once
#include "resident.cuh"

// A tile belongs to exactly one structured block. Different block dimensions
// only cause padding in the last CTA for that block.
namespace flux_batch {
constexpr int threads = 256;
struct Tile {
    int b, first;
    __device__ int id() const { return first+threadIdx.x; }
};
struct Schedule {
    int count;
    const Tile *tiles;
};
struct Storage {
    const int8_t *por[3];
    const int *wallIndex;
    double *face, *scratch;
};
struct Params {
    int viscous, eddy, scale;
    double vis2, vis4, sslim, plim, clim2, acoustic, adis, eps, pr, prt;
};
struct Plan {
    Schedule faces, padded, halo, nodes;
    Params param;
    const Storage *storage;
    double *walls;
};
extern Plan plan;
} // namespace flux_batch

void batchCentral(const flux_batch::Plan &p);
void batchJst(double rFil, const flux_batch::Plan &p);
void batchViscous(double rFil, const flux_batch::Plan &p);
void batchTimeStep(bool spectralOnly);
void downloadWalls();
size_t wallTensorBytes();
