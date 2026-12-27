#include <Rcpp.h>
#include "edt_tiled.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// 6. C++17 O(H * W) Sea Distance-to-Coast in Metres (for Coastal Waterlines)
//    64-column cache-tiled OpenMP 2D EDT (Felzenszwalb & Huttenlocher 2012; 1T == NT deterministic).
// [[Rcpp::export(rng = false)]]
NumericVector coast_dist_cpp(NumericVector dem_rowmajor,
                             int H, int W,
                             NumericVector dx_row_m,
                             double dy_m,
                             int n_threads = 1) {
  if (H < 1 || W < 1) stop("`H` and `W` must be positive integers.");
  if (n_threads < 1) stop("`n_threads` must be a positive integer.");
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  const int64_t max_rlen = static_cast<int64_t>(R_XLEN_T_MAX);
  if (h64 > max_rlen / w64) stop("Grid dimensions `H * W` exceed supported size.");
  const size_t N = static_cast<size_t>(h64 * w64);
  if (static_cast<size_t>(dem_rowmajor.size()) != N) stop("`dem_rowmajor` length must equal H * W.");
  if (dx_row_m.size() != H) stop("`dx_row_m` length must equal H.");
  const double* dem = REAL(dem_rowmajor);
  const double* dxr = REAL(dx_row_m);
  for (int r = 0; r < H; ++r) {
    if (!std::isfinite(dxr[r]) || dxr[r] <= 0.0) stop("`dx_row_m` must contain positive finite numbers.");
  }
  if (!std::isfinite(dy_m) || dy_m <= 0.0) stop("`dy_m` must be a positive finite number.");

  // Fast scan: skip EDT & temporary N-double buffer on all-land or all-sea grids
  bool has_land = false;
  bool has_sea = false;
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(dem[i])) {
      has_land = true;
    } else {
      has_sea = true;
    }
    if (has_land && has_sea) break;
  }
  if (!has_sea) {
    return NumericVector(static_cast<R_xlen_t>(N), 0.0);
  }
  if (!has_land) {
    return NumericVector(static_cast<R_xlen_t>(N), NA_REAL);
  }

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  NumericVector out(static_cast<R_xlen_t>(N), 0.0);
  double* op = REAL(out);

  frel::edt_2d_tiled(
    H, W, dxr, dy_m, nt,
    [dem](size_t idx) noexcept -> bool { return std::isfinite(dem[idx]); },
    [dem, op, W](int /*r*/, size_t ro, const double* d_sq) noexcept {
      for (int c = 0; c < W; ++c) {
        const size_t idx = ro + static_cast<size_t>(c);
        op[idx] = std::isfinite(dem[idx])
          ? 0.0
          : (std::isfinite(d_sq[c]) ? std::sqrt(d_sq[c]) : NA_REAL);
      }
    }
  );

  return out;
}
