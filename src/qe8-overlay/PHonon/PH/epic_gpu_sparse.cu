// Sparse FP64 GPU contraction for EPIC STAR (CUDA C helper).
//
// The host direct-sparse path updates sum(row, pair) once per nonzero
// Gaussian weight w(row-independent) * el_ph_abs(row, col).  This kernel
// performs the same ordered accumulation on one CUDA block per active
// (jj, kk) pair: a shared-memory tile is compacted to a deterministic
// nonzero list in column order, and one thread per symmetry row scans only
// those nonzeros.  It replaces the dense thin-cuBLAS zgemm path, whose
// FP64 dense product is unnecessarily large and requires a separate dense
// reduction pass.
//
// Fortran passes device pointers obtained from !$acc host_data use_device.
// Complex(dp) arrays are interleaved (re, im) double pairs in column-major
// order.  All pair, k, and Gaussian index arguments follow the Fortran
// conventions (1-based indices inside the device tables).

#include <cuda_runtime.h>
#include <math.h>
#include <stddef.h>

namespace {

constexpr int kWeightTile = 256;

__device__ __forceinline__ double gauss_at(const double* g, int nsub,
                                           int nkstot, int nsub_stride,
                                           int nkstot_stride, int jjmax,
                                           int isub, int ik, int jj) {
  if (isub < 1 || isub > nsub || ik < 1 || ik > nkstot ||
      jj < 1 || jj > jjmax) {
    return 0.0;
  }
  const size_t off = static_cast<size_t>(isub - 1) +
                     static_cast<size_t>(nsub_stride) *
                         (static_cast<size_t>(ik - 1) +
                          static_cast<size_t>(nkstot_stride) *
                              static_cast<size_t>(jj - 1));
  return g[off];
}

__global__ void sparse_pair_kernel(
    const double* __restrict__ el_ph_abs,  // complex (mmat, ncols), col-major
    const double* __restrict__ gauss_ee,   // (nsub, nkstot, jjmax)
    const double* __restrict__ wk,         // (nkstot)
    const int* __restrict__ ikks,          // (nksqtot), 1-based
    const int* __restrict__ ikqs,          // (nksqtot), 1-based
    const int* __restrict__ pair_jj_list,  // active pair -> local jj
    const int* __restrict__ pair_kk_list,  // active pair -> phonon kk
    double* __restrict__ sum_dev,          // complex (mmat, nmax_pairs)
    double* __restrict__ vtmp1_dev,
    double* __restrict__ lr_dev,
    int mmat, int nmodes, int nsub, int nsub_stride,
    int nkstot, int nkstot_stride, int jjmax,
    int nk0, int nkchunk, int jj0, int ndemax, int npairs_active,
    double weight0) {
  const int pair = blockIdx.x;
  if (pair >= npairs_active) return;

  const int tid = threadIdx.x;
  const int lane = tid & 31;
  const int warp = tid >> 5;
  const int nwarps = blockDim.x >> 5;
  const int jj_local = pair_jj_list[pair];   // 1-based
  const int kk = pair_kk_list[pair];         // 1-based
  const int jj_glob = jj0 + jj_local - 1;    // 1-based
  const int ncols = nkchunk * nsub * nsub;

  __shared__ double wsh[kWeightTile];
  __shared__ int idxsh[kWeightTile];
  __shared__ int warp_totals[32];
  __shared__ int warp_offsets[32];

  double acc_re = 0.0;
  double acc_im = 0.0;
  if (tid < mmat) {
    const size_t sm_off =
        2 * (static_cast<size_t>(tid) +
             static_cast<size_t>(mmat) * static_cast<size_t>(pair));
    acc_re = sum_dev[sm_off];
    acc_im = sum_dev[sm_off + 1];
  }

  double vtmp = 0.0;
  double lr_acc = 0.0;
  __shared__ double lr_shared[32];
  for (int tile0 = 0; tile0 < ncols; tile0 += kWeightTile) {
    const int tile_len =
        (ncols - tile0 < kWeightTile) ? (ncols - tile0) : kWeightTile;
    // Contiguous per-thread chunks keep the compacted list ordered by
    // column, so each row sums the weights in the same order as the host.
    const int chunk = (tile_len + blockDim.x - 1) / blockDim.x;
    double wloc[8];
    int iloc[8];
    int cnt = 0;
    const int cstart = tid * chunk;
    // Consecutive columns share one (ikc,isum) pair whenever nsub divides
    // the per-thread chunk.  Cache the three k-dependent Gaussian factors
    // for that pair instead of reloading them for every jsub column.  The
    // arithmetic for each surviving weight is unchanged and keeps the same
    // column order as the host direct-sparse loop.
    int cached_key = -1;
    int cached_ikk = 0, cached_ikq = 0, cached_isub = 0;
    double cached_weight1 = 0.0, cached_weight2 = 0.0;
    bool cached_active = false;
    for (int j = 0; j < chunk && cnt < 8; ++j) {
      const int i = cstart + j;
      if (i >= tile_len) break;
      const int col0 = tile0 + i;
      const int jsub = col0 % nsub + 1;
      const int key = col0 / nsub;  // (ikc * nsub + (isub - 1))
      if (key != cached_key) {
        cached_key = key;
        const int isub = key % nsub + 1;
        cached_isub = isub;
        const int ikc = key / nsub;  // 0-based k-chunk index
        const int ik = nk0 + ikc;    // 1-based epa.k index
        cached_ikk = ikks[ik - 1];
        cached_ikq = ikqs[ik - 1];
        const double weight = weight0 * wk[cached_ikk - 1];
        const double g_is_kk_j =
            gauss_at(gauss_ee, nsub, nkstot, nsub_stride, nkstot_stride,
                     jjmax, isub, cached_ikk, jj_glob);
        cached_active = (g_is_kk_j > 0.0);
        if (cached_active) {
          cached_weight1 = weight * g_is_kk_j;
          cached_weight2 =
              weight * gauss_at(gauss_ee, nsub, nkstot, nsub_stride,
                                 nkstot_stride, jjmax, isub,
                                 cached_ikk, kk + jj_glob - ndemax);
        }
      }
      double w = 0.0;
      if (cached_active) {
        const double g_js_ikq_shift =
            gauss_at(gauss_ee, nsub, nkstot, nsub_stride, nkstot_stride,
                     jjmax, jsub, cached_ikq, kk + jj_glob - ndemax);
        if (g_js_ikq_shift > 0.0) {
          w = cached_weight1 * g_js_ikq_shift +
              cached_weight2 * gauss_at(gauss_ee, nsub, nkstot,
                                        nsub_stride, nkstot_stride, jjmax,
                                        jsub, cached_ikq, jj_glob);
        }
        // The long-range scalar is a sum over (ikc, isub), independent of
        // jsub.  Add it once per key on the jsub==1 column so the serial
        // thread-0 loop over all k columns disappears.  The per-thread sum
        // is reduced below together with the other pair bookkeeping.
        if (jsub == 1) {
          const double g_is_ikq_shift =
              gauss_at(gauss_ee, nsub, nkstot, nsub_stride, nkstot_stride,
                       jjmax, cached_isub, cached_ikq,
                       kk + jj_glob - ndemax);
          if (g_is_ikq_shift > 0.0) {
            lr_acc += cached_weight1 * g_is_ikq_shift +
                      cached_weight2 * gauss_at(gauss_ee, nsub, nkstot,
                                                nsub_stride, nkstot_stride,
                                                jjmax, cached_isub,
                                                cached_ikq, jj_glob);
          }
        }
      }
      if (w != 0.0) {
        wloc[cnt] = w;
        iloc[cnt] = col0;
        ++cnt;
      }
    }

    // Exclusive prefix of the per-thread nonzero counts across the block.
    int incl = cnt;
    for (int d = 1; d < 32; d <<= 1) {
      const int n = __shfl_up_sync(0xffffffffu, incl, d);
      if (lane >= d) incl += n;
    }
    const int excl = incl - cnt;
    if (lane == 31) warp_totals[warp] = incl;
    __syncthreads();
    if (tid == 0) {
      int s = 0;
      for (int w = 0; w < nwarps; ++w) {
        warp_offsets[w] = s;
        s += warp_totals[w];
      }
    }
    __syncthreads();
    const int out_base = warp_offsets[warp] + excl;
    for (int j = 0; j < cnt; ++j) {
      idxsh[out_base + j] = iloc[j];
      wsh[out_base + j] = wloc[j];
    }
    __syncthreads();
    int nz = 0;
    for (int w = 0; w < nwarps; ++w) nz += warp_totals[w];

    if (tid < mmat) {
      for (int k = 0; k < nz; ++k) {
        const int col0 = idxsh[k];
        const double w = wsh[k];
        const size_t a_off =
            2 * (static_cast<size_t>(tid) +
                 static_cast<size_t>(mmat) * static_cast<size_t>(col0));
        acc_re += w * el_ph_abs[a_off];
        acc_im += w * el_ph_abs[a_off + 1];
      }
    }
    if (tid == 0) {
      for (int k = 0; k < nz; ++k) vtmp += wsh[k];
    }
    __syncthreads();
  }

  if (tid < mmat) {
    const size_t sm_off =
        2 * (static_cast<size_t>(tid) +
             static_cast<size_t>(mmat) * static_cast<size_t>(pair));
    sum_dev[sm_off] = acc_re;
    sum_dev[sm_off + 1] = acc_im;
  }

  // Reduce the long-range scalar accumulated during the column scan.  Use
  // a deterministic warp-then-block tree; the result differs from the old
  // serial thread-0 sum only at double-precision roundoff.
  for (int off = 16; off > 0; off >>= 1) {
    lr_acc += __shfl_down_sync(0xffffffffu, lr_acc, off);
  }
  if (lane == 0) lr_shared[warp] = lr_acc;
  __syncthreads();
  if (tid == 0) {
    double lr = 0.0;
    for (int w = 0; w < nwarps; ++w) lr += lr_shared[w];
    vtmp1_dev[pair] += vtmp;
    lr_dev[pair] += lr;
  }
}

}  // namespace

extern "C" int epic_gpu_sparse_contract(
    const double* el_ph_abs,
    const double* gauss_ee,
    const double* wk,
    const int* ikks,
    const int* ikqs,
    const int* pair_jj_list,
    const int* pair_kk_list,
    double* sum_dev,
    double* vtmp1_dev,
    double* lr_dev,
    int mmat,
    int nmodes,
    int nsub,
    int nsub_stride,
    int nkstot,
    int nkstot_stride,
    int jjmax,
    int nk0,
    int nkchunk,
    int jj0,
    int ndemax,
    int npairs_active,
    double weight0) {
  if (npairs_active <= 0 || nkchunk <= 0) return 0;

  // OpenACC device allocations may use a non-default stream; synchronize
  // before and after the CUDA Fortran-side launch so ordering is explicit.
  cudaError_t err = cudaDeviceSynchronize();
  if (err != cudaSuccess) return static_cast<int>(err);

  int threads = ((mmat + 31) / 32) * 32;
  if (threads < 64) threads = 64;
  if (threads > 256) threads = 256;
  if (mmat > 256) return -2;

  sparse_pair_kernel<<<npairs_active, threads>>>(
      el_ph_abs, gauss_ee, wk, ikks, ikqs, pair_jj_list, pair_kk_list,
      sum_dev, vtmp1_dev, lr_dev, mmat, nmodes, nsub, nsub_stride,
      nkstot, nkstot_stride, jjmax, nk0, nkchunk, jj0, ndemax,
      npairs_active, weight0);
  err = cudaGetLastError();
  if (err != cudaSuccess) return static_cast<int>(err);
  err = cudaDeviceSynchronize();
  return static_cast<int>(err);
}
