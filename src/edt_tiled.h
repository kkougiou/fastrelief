#ifndef FASTRELIEF_EDT_TILED_H
#define FASTRELIEF_EDT_TILED_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace frel {

// Exact O(n) 1D squared Euclidean distance transform (Felzenszwalb & Huttenlocher 2012)
static inline void edt_1d(const double* f,
                          double* d,
                          int n,
                          double step_sq,
                          std::vector<int>& v,
                          std::vector<double>& z) {
  int k = 0;
  v[0] = 0;
  z[0] = -std::numeric_limits<double>::infinity();
  z[1] =  std::numeric_limits<double>::infinity();
  for (int q = 1; q < n; ++q) {
    const double fq = f[q];
    if (!std::isfinite(fq)) continue;
    double s = 0.0;
    for (;;) {
      const int vk = v[static_cast<size_t>(k)];
      const double fv = f[vk];
      if (!std::isfinite(fv)) {
        k = -1;
        break;
      }
      const double dq = static_cast<double>(q);
      const double dv = static_cast<double>(vk);
      s = ((fq + step_sq * dq * dq) - (fv + step_sq * dv * dv)) / (2.0 * step_sq * (dq - dv));
      if (s <= z[static_cast<size_t>(k)]) {
        --k;
        if (k < 0) break;
      } else {
        break;
      }
    }
    ++k;
    v[static_cast<size_t>(k)] = q;
    z[static_cast<size_t>(k)] = (k == 0) ? -std::numeric_limits<double>::infinity() : s;
    z[static_cast<size_t>(k + 1)] = std::numeric_limits<double>::infinity();
  }
  int cur = 0;
  for (int q = 0; q < n; ++q) {
    while (z[static_cast<size_t>(cur + 1)] < static_cast<double>(q)) ++cur;
    const int vk = v[static_cast<size_t>(cur)];
    const double fv = f[vk];
    if (!std::isfinite(fv)) {
      d[q] = std::numeric_limits<double>::infinity();
    } else {
      const double df = static_cast<double>(q - vk);
      d[q] = step_sq * df * df + fv;
    }
  }
}

// 64-column cache-tiled, exception-safe OpenMP 2D squared EDT (matches column-by-column EDT in deterministic order).
// `is_land_fn(size_t idx)` returns true for zero-distance seed cells (land).
// `write_row_fn(int r, size_t ro, const double* d_sq)` writes final row values using caller convention.
template <typename IsLandFn, typename WriteRowFn>
static inline void edt_2d_tiled(int H,
                                int W,
                                const double* dxr,
                                double dy_m,
                                [[maybe_unused]] int nt,
                                IsLandFn&& is_land_fn,
                                WriteRowFn&& write_row_fn) {
  const size_t N = static_cast<size_t>(H) * static_cast<size_t>(W);
  const double INF = std::numeric_limits<double>::infinity();
  const double dy_sq = dy_m * dy_m;

  std::vector<double> tmp(N, INF);

  // Adaptive tile width <= 64 cols (caps per-thread tile buffers <= ~4 MB for H <= 262144; 1 col minimum for taller grids)
  const int tile_c = std::min(64, std::max(1, static_cast<int>(262144 / std::max(1, H))));
  const int n_tiles = (W + tile_c - 1) / tile_c;

  std::atomic<bool> failed(false);
  std::exception_ptr eptr = nullptr;

  // Pass 1: 64-column cache-tiled vertical 1D EDT (row-major gather/scatter -> contiguous cache lines)
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    std::vector<double> f_tile, d_tile, z;
    std::vector<int> v;
    bool local_ok = true;
    try {
      f_tile.resize(static_cast<size_t>(tile_c) * static_cast<size_t>(H));
      d_tile.resize(static_cast<size_t>(tile_c) * static_cast<size_t>(H));
      v.resize(static_cast<size_t>(H));
      z.resize(static_cast<size_t>(H) + 1ULL);
    } catch (...) {
      local_ok = false;
      if (!failed.exchange(true)) {
#ifdef _OPENMP
#pragma omp critical
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int t = 0; t < n_tiles; ++t) {
      if (!local_ok || failed.load(std::memory_order_relaxed)) continue;
      try {
        const int c0 = t * tile_c;
        const int tc = std::min(tile_c, W - c0);
        const size_t sH = static_cast<size_t>(H);
        const size_t sW = static_cast<size_t>(W);
        for (int r = 0; r < H; ++r) {
          const size_t ro = static_cast<size_t>(r) * sW + static_cast<size_t>(c0);
          for (int k = 0; k < tc; ++k) {
            f_tile[static_cast<size_t>(k) * sH + static_cast<size_t>(r)] =
              is_land_fn(ro + static_cast<size_t>(k)) ? 0.0 : INF;
          }
        }
        for (int k = 0; k < tc; ++k) {
          const size_t off = static_cast<size_t>(k) * sH;
          edt_1d(f_tile.data() + off, d_tile.data() + off, H, dy_sq, v, z);
        }
        for (int r = 0; r < H; ++r) {
          double* dst_row = tmp.data() + static_cast<size_t>(r) * sW + static_cast<size_t>(c0);
          for (int k = 0; k < tc; ++k) {
            dst_row[k] = d_tile[static_cast<size_t>(k) * sH + static_cast<size_t>(r)];
          }
        }
      } catch (...) {
        if (!failed.exchange(true)) {
#ifdef _OPENMP
#pragma omp critical
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  // Pass 2: row-wise horizontal 1D EDT (unit stride, per-row dx_row_m[r] for lon/lat accuracy)
#ifdef _OPENMP
#pragma omp parallel num_threads(nt)
#endif
  {
    std::vector<double> d, z;
    std::vector<int> v;
    bool local_ok = true;
    try {
      d.resize(static_cast<size_t>(W));
      v.resize(static_cast<size_t>(W));
      z.resize(static_cast<size_t>(W) + 1ULL);
    } catch (...) {
      local_ok = false;
      if (!failed.exchange(true)) {
#ifdef _OPENMP
#pragma omp critical
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int r = 0; r < H; ++r) {
      if (!local_ok || failed.load(std::memory_order_relaxed)) continue;
      try {
        const double dx_sq = dxr[r] * dxr[r];
        const size_t ro = static_cast<size_t>(r) * static_cast<size_t>(W);
        edt_1d(tmp.data() + ro, d.data(), W, dx_sq, v, z);
        write_row_fn(r, ro, d.data());
      } catch (...) {
        if (!failed.exchange(true)) {
#ifdef _OPENMP
#pragma omp critical
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);
}

} // namespace frel

#endif // FASTRELIEF_EDT_TILED_H
