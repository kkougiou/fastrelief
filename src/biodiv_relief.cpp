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

namespace {

static constexpr double FB_DEG2RAD = 3.14159265358979323846 / 180.0;

// Exact R nativeRaster pixel packing (R_RGBA convention: R bits 0..7, G 8..15, B 16..23, A 24..31)
static inline int32_t pack_rgba(uint8_t r, uint8_t g, uint8_t b, uint8_t a) noexcept {
  uint32_t px = (static_cast<uint32_t>(a) << 24) |
                (static_cast<uint32_t>(b) << 16) |
                (static_cast<uint32_t>(g) << 8)  |
                static_cast<uint32_t>(r);
  return static_cast<int32_t>(px);
}

static inline uint8_t clamp_u8(double v) noexcept {
  if (!std::isfinite(v) || v <= 0.0) return 0;
  if (v >= 255.0) return 255;
  return static_cast<uint8_t>(std::lround(v));
}

// Compute quantile from a copy/subsampled vector cleanly
static double fast_quantile(std::vector<double>& vals, double q) {
  if (vals.empty()) return 0.0;
  double pos = q * static_cast<double>(vals.size() - 1);
  size_t idx = static_cast<size_t>(std::max(0.0, std::min(static_cast<double>(vals.size() - 1), std::floor(pos))));
  std::nth_element(vals.begin(), vals.begin() + static_cast<ptrdiff_t>(idx), vals.end());
  return vals[idx];
}

} // namespace

// [[Rcpp::export(rng = false)]]
RawVector relief_compute_cpp(NumericVector dem_rowmajor,
                             int H,
                             int W,
                             NumericVector dx_row_m,
                             double dy_m,
                             NumericVector bathy_rowmajor,
                             NumericMatrix tint_lut_rgb,
                             NumericVector tint_breaks,
                             NumericVector sea_near_rgb,
                             NumericVector sea_far_rgb,
                             NumericVector sea_deep_rgb,
                             NumericVector shelf_rgb,
                             NumericMatrix bathy_lut_rgb,
                             double z_factor = 1.8,
                             double shade_k0 = 0.36,
                             double shade_k1 = 0.82,
                             double lr_weight = 0.16,
                             int lr_radius_px = 12,
                             double sea_scale_m = 60000.0,
                             int sea_mode = 0,
                             bool use_lgm_shelf = false,
                             double lgm_level = -120.0,
                             double bathy_max_depth = -3500.0,
                             bool grayscale_mode = false,
                             int n_threads = 1,
                             NumericVector waterline_m = NumericVector::create(),
                             double waterline_halfwidth_px = 0.85,
                             double lr_radius_m = -1.0,
                             NumericVector coast_dist_pre = NumericVector::create()) {
  if (H < 1 || W < 1) {
    stop("`H` and `W` must be positive integers.");
  }
  if (n_threads < 1) {
    stop("`n_threads` must be a positive integer.");
  }
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  const int64_t max_rlen = static_cast<int64_t>(R_XLEN_T_MAX);
  const int64_t max_n64 = max_rlen / 3LL;
  if (h64 > max_n64 / w64 || (h64 + 1LL) > max_rlen / (w64 + 1LL)) {
    stop("Grid dimensions `H * W` exceed supported output size.");
  }
  const size_t N = static_cast<size_t>(h64 * w64);
  if (static_cast<size_t>(dem_rowmajor.size()) != N) {
    stop("`dem_rowmajor` length must equal H * W.");
  }
  if (dx_row_m.size() != H) {
    stop("`dx_row_m` length must equal H.");
  }
  const double* dxr = REAL(dx_row_m);
  for (int r = 0; r < H; ++r) {
    if (!std::isfinite(dxr[r]) || dxr[r] <= 0.0) {
      stop("`dx_row_m` must contain positive finite numbers.");
    }
  }
  if (!std::isfinite(dy_m) || dy_m <= 0.0) {
    stop("`dy_m` must be a positive finite number.");
  }
  if (bathy_rowmajor.size() != 0 && static_cast<size_t>(bathy_rowmajor.size()) != N) {
    stop("`bathy_rowmajor` must be empty or have length H * W.");
  }
  if (coast_dist_pre.size() != 0 && static_cast<size_t>(coast_dist_pre.size()) != N) {
    stop("`coast_dist_pre` must be empty or have length H * W.");
  }
  if (tint_breaks.size() < 2) {
    stop("`tint_breaks` must contain at least 2 finite strictly increasing values.");
  }
  for (R_xlen_t k = 0; k < tint_breaks.size(); ++k) {
    if (!std::isfinite(tint_breaks[k]) || (k > 0 && tint_breaks[k] <= tint_breaks[k - 1])) {
      stop("`tint_breaks` must contain finite strictly increasing values.");
    }
  }
  if (!grayscale_mode) {
    if (tint_lut_rgb.nrow() < 2 || tint_lut_rgb.ncol() != 3) {
      stop("`tint_lut_rgb` must be a 3-column matrix with at least 2 rows.");
    }
    const double* tlp = REAL(tint_lut_rgb);
    for (R_xlen_t k = 0; k < tint_lut_rgb.size(); ++k) {
      if (!std::isfinite(tlp[k])) stop("`tint_lut_rgb` must contain finite values.");
    }
  }
  if (sea_near_rgb.size() < 3 || sea_far_rgb.size() < 3 ||
      sea_deep_rgb.size() < 3 || shelf_rgb.size() < 3) {
    stop("Sea and shelf RGB colour vectors must have length at least 3.");
  }
  for (int k = 0; k < 3; ++k) {
    if (!std::isfinite(sea_near_rgb[k]) || !std::isfinite(sea_far_rgb[k]) ||
        !std::isfinite(sea_deep_rgb[k]) || !std::isfinite(shelf_rgb[k])) {
      stop("Sea and shelf RGB colour vectors must contain finite values.");
    }
  }
  if (sea_mode < 0 || sea_mode > 2) {
    stop("`sea_mode` must be 0, 1, or 2.");
  }
  if (sea_mode == 2) {
    if (bathy_lut_rgb.nrow() < 2 || bathy_lut_rgb.ncol() != 3) {
      stop("`bathy_lut_rgb` must be a 3-column matrix with at least 2 rows for `sea_mode = 2`.");
    }
    const double* blp = REAL(bathy_lut_rgb);
    for (R_xlen_t k = 0; k < bathy_lut_rgb.size(); ++k) {
      if (!std::isfinite(blp[k])) stop("`bathy_lut_rgb` must contain finite values.");
    }
  }
  if (!std::isfinite(bathy_max_depth) || bathy_max_depth >= 0.0) {
    stop("`bathy_max_depth` must be a strictly negative finite number.");
  }
  if (use_lgm_shelf && !std::isfinite(lgm_level)) {
    stop("`lgm_level` must be finite when `use_lgm_shelf = TRUE`.");
  }
  if (!std::isfinite(z_factor) || z_factor < 0.0 ||
      !std::isfinite(shade_k0) || !std::isfinite(shade_k1) ||
      !std::isfinite(lr_weight) || lr_weight < 0.0 || lr_radius_px < 0 ||
      !std::isfinite(lr_radius_m) ||
      !std::isfinite(sea_scale_m) || sea_scale_m <= 0.0 ||
      !std::isfinite(waterline_halfwidth_px) || waterline_halfwidth_px <= 0.0) {
    stop("Scalar relief parameters must be finite and within valid domain.");
  }
  for (R_xlen_t k = 0; k < waterline_m.size(); ++k) {
    if (!std::isfinite(waterline_m[k]) || waterline_m[k] < 0.0) {
      stop("`waterline_m` must contain non-negative finite distances.");
    }
  }

  const double* dem = REAL(dem_rowmajor);
  bool has_bathy = (static_cast<size_t>(bathy_rowmajor.size()) == N);
  const double* bathy = has_bathy ? REAL(bathy_rowmajor) : nullptr;

  int nt = std::max(1, n_threads);
#ifndef _OPENMP
  nt = 1;
#endif

  // Classify land vs sea and compute mean land elevation for numerically stable integral image.
  // Preserve signed terrestrial elevations, including below-sea-level basins.
  std::vector<uint8_t> is_land(N, 0);
  double sum_land = 0.0;
  size_t n_land = 0;
  bool has_sea = false;
  for (size_t i = 0; i < N; ++i) {
    if (std::isfinite(dem[i])) {
      is_land[i] = 1;
      sum_land += dem[i];
      ++n_land;
    } else {
      has_sea = true;
    }
  }
  double mean_land = (n_land > 0) ? (sum_land / static_cast<double>(n_land)) : 0.0;

  // 1. 5-light multidirectional Horn (1981) hillshade across 4 azimuths (315, 270, 0, 225 deg)
  //    Weights: 0.30*(40,315) + 0.20*(40,270) + 0.15*(40,0) + 0.10*(40,225) + 0.25*(70,315)
  static const double sun_alt[5] = {40.0, 40.0, 40.0, 40.0, 70.0};
  static const double sun_az[5]  = {315.0, 270.0, 0.0, 225.0, 315.0};
  static const double sun_w[5]   = {0.30, 0.20, 0.15, 0.10, 0.25};
  double sx[5], sy[5], sz[5];
  for (int k = 0; k < 5; ++k) {
    double a = sun_alt[k] * FB_DEG2RAD;
    double z = sun_az[k]  * FB_DEG2RAD;
    sx[k] = std::cos(a) * std::sin(z);
    sy[k] = std::cos(a) * std::cos(z);
    sz[k] = std::sin(a);
  }

  std::vector<double> hs(N, 0.7);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int r = 0; r < H; ++r) {
    double inv_8dx = 1.0 / (8.0 * std::max(1e-6, dxr[r]));
    double inv_8dy = 1.0 / (8.0 * std::max(1e-6, dy_m));
    int r_up = std::max(0, r - 1);
    int r_dn = std::min(H - 1, r + 1);
    for (int c = 0; c < W; ++c) {
      size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
      if (!is_land[idx]) continue;

      double ze = dem[idx];
      int c_lf = std::max(0, c - 1);
      int c_rt = std::min(W - 1, c + 1);

      auto get_z = [&](int rr, int cc) noexcept -> double {
        size_t p = static_cast<size_t>(rr) * static_cast<size_t>(W) + static_cast<size_t>(cc);
        return is_land[p] ? dem[p] : ze;
      };

      double za = get_z(r_up, c_lf), zb = get_z(r_up, c), zc = get_z(r_up, c_rt);
      double zd = get_z(r,    c_lf),                      zf = get_z(r,    c_rt);
      double zg = get_z(r_dn, c_lf), zh = get_z(r_dn, c), zi = get_z(r_dn, c_rt);

      double dz_dx = ((zc + 2.0 * zf + zi) - (za + 2.0 * zd + zg)) * z_factor * inv_8dx;
      double dz_dy = ((zg + 2.0 * zh + zi) - (za + 2.0 * zb + zc)) * z_factor * inv_8dy;
      double inv_norm = 1.0 / std::sqrt(1.0 + dz_dx * dz_dx + dz_dy * dz_dy);
      double nx = -dz_dx * inv_norm;
      double ny =  dz_dy * inv_norm;
      double nz =  inv_norm;

      double h_acc = 0.0;
      for (int k = 0; k < 5; ++k) {
        double dot = nx * sx[k] + ny * sy[k] + nz * sz[k];
        if (dot > 0.0) h_acc += sun_w[k] * dot;
      }
      hs[idx] = h_acc;
    }
  }

  // Contrast-stretch hs to [q_0.005, q_0.995] over land pixels (stride = max(1, N / 250000); stride > 1 for N >= 500000)
  if (n_land > 10) {
    size_t stride = std::max<size_t>(1, N / 250000ULL);
    std::vector<double> hs_samp;
    hs_samp.reserve(std::min<size_t>(n_land, 250000ULL) + 16);
    for (size_t i = 0; i < N; i += stride) {
      if (is_land[i]) hs_samp.push_back(hs[i]);
    }
    double q_lo = fast_quantile(hs_samp, 0.005);
    double q_hi = fast_quantile(hs_samp, 0.995);
    double span = q_hi - q_lo;
    if (span > 1e-12) {
      double inv_span = 1.0 / span;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
        size_t i = static_cast<size_t>(ii);
        if (is_land[i]) {
          double v = (hs[i] - q_lo) * inv_span;
          hs[i] = std::max(0.0, std::min(1.0, v));
        }
      }
    }
  }

  // 2. Dual land-only 2D integral images (S_val, S_cnt) for O(1)/px coastal-halo-free local relief
  // Use 64-bit counts for large grids and separate radii for non-square cells.
  std::vector<double> lr(N, 0.0);
  const bool do_lr = (n_land > 10 && lr_weight > 0.0 && (lr_radius_m > 0.0 || lr_radius_px >= 1));
  if (do_lr) {
    size_t W1 = static_cast<size_t>(W) + 1ULL;
    size_t H1 = static_cast<size_t>(H) + 1ULL;
    std::vector<double> s_val(H1 * W1, 0.0);
    std::vector<int64_t> s_cnt(H1 * W1, 0);

    // 2-pass parallel summed-area table (Crow 1984): Pass 1 independent row prefixes,
    // Pass 2 64-column strips summed top-to-bottom in deterministic operand order (1T == NT).
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int r = 0; r < H; ++r) {
      double row_v = 0.0;
      int64_t row_c = 0;
      const size_t ro  = static_cast<size_t>(r) * static_cast<size_t>(W);
      const size_t ro1 = static_cast<size_t>(r + 1) * W1;
      for (int c = 0; c < W; ++c) {
        const size_t idx = ro + static_cast<size_t>(c);
        if (is_land[idx]) {
          row_v += (dem[idx] - mean_land);
          row_c += 1;
        }
        s_val[ro1 + static_cast<size_t>(c + 1)] = row_v;
        s_cnt[ro1 + static_cast<size_t>(c + 1)] = row_c;
      }
    }

    constexpr int INT_STRIP = 64;
    const int n_strips = (W + INT_STRIP - 1) / INT_STRIP;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int sb = 0; sb < n_strips; ++sb) {
      const int c0 = sb * INT_STRIP + 1;
      const int c1 = std::min(W, (sb + 1) * INT_STRIP);
      for (int r = 0; r < H; ++r) {
        const size_t ro0 = static_cast<size_t>(r) * W1;
        const size_t ro1 = static_cast<size_t>(r + 1) * W1;
        for (int c = c0; c <= c1; ++c) {
          const size_t sc = static_cast<size_t>(c);
          s_val[ro1 + sc] = s_val[ro0 + sc] + s_val[ro1 + sc];
          s_cnt[ro1 + sc] = s_cnt[ro0 + sc] + s_cnt[ro1 + sc];
        }
      }
    }

    const int rad_r = (lr_radius_m > 0.0)
      ? std::max(1, static_cast<int>(std::lround(lr_radius_m / dy_m)))
      : lr_radius_px;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int r = 0; r < H; ++r) {
      int r0 = std::max(0, r - rad_r);
      int r1 = std::min(H - 1, r + rad_r);
      int rad_c = (lr_radius_m > 0.0)
        ? std::max(1, static_cast<int>(std::lround(lr_radius_m / dxr[r])))
        : std::max(1, static_cast<int>(std::lround(static_cast<double>(lr_radius_px) * dy_m / dxr[r])));
      size_t row0 = static_cast<size_t>(r0) * W1;
      size_t row1 = static_cast<size_t>(r1 + 1) * W1;
      for (int c = 0; c < W; ++c) {
        size_t idx = static_cast<size_t>(r) * static_cast<size_t>(W) + static_cast<size_t>(c);
        if (!is_land[idx]) continue;
        int c0 = std::max(0, c - rad_c);
        int c1 = std::min(W - 1, c + rad_c);
        size_t cc0 = static_cast<size_t>(c0);
        size_t cc1 = static_cast<size_t>(c1 + 1);
        int64_t cnt = s_cnt[row1 + cc1] - s_cnt[row0 + cc1] - s_cnt[row1 + cc0] + s_cnt[row0 + cc0];
        if (cnt > 0) {
          double vsum = s_val[row1 + cc1] - s_val[row0 + cc1] - s_val[row1 + cc0] + s_val[row0 + cc0];
          double loc_mean = mean_land + vsum / static_cast<double>(cnt);
          lr[idx] = dem[idx] - loc_mean;
        }
      }
    }

    size_t stride = std::max<size_t>(1, N / 250000ULL);
    std::vector<double> abs_lr;
    abs_lr.reserve(std::min<size_t>(n_land, 250000ULL) + 16);
    for (size_t i = 0; i < N; i += stride) {
      if (is_land[i]) abs_lr.push_back(std::abs(lr[i]));
    }
    double q98 = fast_quantile(abs_lr, 0.98);
    if (std::isfinite(q98) && q98 > 1e-12) {
      double inv_q = 1.0 / q98;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
      for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
        size_t i = static_cast<size_t>(ii);
        if (is_land[i]) {
          lr[i] = std::max(-1.0, std::min(1.0, lr[i] * inv_q));
        }
      }
    } else {
      std::fill(lr.begin(), lr.end(), 0.0);
    }
  }

  // 3. Exact O(H * W) 2D Euclidean distance-to-land for sea pixels.
  // Only mixed land and sea grids without precomputed distances need the tiled transform.
  const bool use_pre_dist = (has_sea && static_cast<size_t>(coast_dist_pre.size()) == N);
  const double* cdp = use_pre_dist ? REAL(coast_dist_pre) : nullptr;
  std::vector<double> dist_m;
  if (has_sea && !use_pre_dist && n_land > 0) {
    dist_m.resize(N, 0.0);
    double* dist_p = dist_m.data();
    const uint8_t* land_p = is_land.data();
    frel::edt_2d_tiled(
      H, W, dxr, dy_m, nt,
      [land_p](size_t idx) noexcept -> bool { return land_p[idx] != 0; },
      [dist_p, W, sea_scale_m](int /*r*/, size_t ro, const double* d_sq) noexcept {
        for (int c = 0; c < W; ++c) {
          const double v_sq = d_sq[c];
          dist_p[ro + static_cast<size_t>(c)] = std::isfinite(v_sq) ? std::sqrt(std::max(0.0, v_sq)) : sea_scale_m;
        }
      }
    );
  }
  const double* dist_p = dist_m.empty() ? nullptr : dist_m.data();
  const uint8_t* land_p = is_land.data();
  auto get_dist_m = [use_pre_dist, cdp, dist_p, land_p, sea_scale_m](size_t idx) noexcept -> double {
    if (use_pre_dist) {
      if (land_p[idx]) return 0.0;
      const double v = cdp[idx];
      return std::isfinite(v) ? std::max(0.0, v) : sea_scale_m;
    }
    if (dist_p) return dist_p[idx];
    return land_p[idx] ? 0.0 : sea_scale_m;
  };

  // 4. Render hypsometric relief RGB base (H * W * 3 uint8 bytes, row-major)
  RawVector rgb_out(static_cast<R_xlen_t>(N * 3ULL));
  uint8_t* dst = reinterpret_cast<uint8_t*>(RAW(rgb_out));

  int n_lut = tint_lut_rgb.nrow();
  int n_brk = tint_breaks.size();
  const double* brk = REAL(tint_breaks);
  const double* lut_r = (!grayscale_mode && n_lut > 0) ? REAL(tint_lut_rgb) : nullptr;
  const double* lut_g = lut_r ? (lut_r + n_lut) : nullptr;
  const double* lut_b = lut_g ? (lut_g + n_lut) : nullptr;

  int n_blut = bathy_lut_rgb.nrow();
  const double* blut_r = (n_blut > 0) ? REAL(bathy_lut_rgb) : nullptr;
  const double* blut_g = (n_blut > 0) ? (blut_r + n_blut) : nullptr;
  const double* blut_b = (n_blut > 0) ? (blut_g + n_blut) : nullptr;

  double sn_r = sea_near_rgb[0], sn_g = sea_near_rgb[1], sn_b = sea_near_rgb[2];
  double sf_r = sea_far_rgb[0],  sf_g = sea_far_rgb[1],  sf_b = sea_far_rgb[2];
  double sd_r = sea_deep_rgb[0], sd_g = sea_deep_rgb[1], sd_b = sea_deep_rgb[2];
  double sh_r = shelf_rgb[0],    sh_g = shelf_rgb[1],    sh_b = shelf_rgb[2];
  double inv_sea_scale = (sea_scale_m > 0.0) ? (1.0 / sea_scale_m) : 0.0;
  int n_wl = waterline_m.size();
  const double* wlm = (n_wl > 0) ? REAL(waterline_m) : nullptr;
  double wl_sig = std::max(0.25, 0.55 * waterline_halfwidth_px);
  double wl_cut = waterline_halfwidth_px * 1.8;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
    size_t i = static_cast<size_t>(ii);
    double r_val, g_val, b_val;

    if (is_land[i]) {
      double br_c, bg_c, bb_c;
      if (grayscale_mode) {
        br_c = 0.91; bg_c = 0.90; bb_c = 0.88;
      } else {
        double el = dem[i];
        double t = 0.0;
        if (el <= brk[0]) {
          t = 0.0;
        } else if (el >= brk[n_brk - 1]) {
          t = 1.0;
        } else {
          // Piecewise linear mapping matching approx(TINT_BREAKS, seq(0,1,length.out=n_brk), el)
          int seg = 0;
          while (seg + 1 < n_brk && el > brk[seg + 1]) ++seg;
          double f = (brk[seg + 1] > brk[seg]) ? ((el - brk[seg]) / (brk[seg + 1] - brk[seg])) : 0.0;
          t = (static_cast<double>(seg) + f) / static_cast<double>(n_brk - 1);
        }
        int li = static_cast<int>(std::lround(std::max(0.0, std::min(1.0, t)) * static_cast<double>(n_lut - 1)));
        br_c = lut_r[li];
        bg_c = lut_g[li];
        bb_c = lut_b[li];
      }
      double k = (shade_k0 + shade_k1 * std::pow(std::max(0.0, hs[i]), 0.85)) * (1.0 + lr_weight * lr[i]);
      if (k > 1.15) k = 1.15;
      if (k < 0.0)  k = 0.0;
      r_val = std::min(1.0, br_c * k);
      g_val = std::min(1.0, bg_c * k);
      b_val = std::min(1.0, bb_c * k);
    } else {
      // Sea pixel
      const double d_here = get_dist_m(i);
      double t = std::pow(std::min(1.0, d_here * inv_sea_scale), 0.6);
      r_val = (1.0 - t) * sn_r + t * sf_r;
      g_val = (1.0 - t) * sn_g + t * sf_g;
      b_val = (1.0 - t) * sn_b + t * sf_b;

      if (has_bathy && std::isfinite(bathy[i])) {
        double zb = bathy[i];
        if (sea_mode == 1 && zb < 0.0) {
          // Smooth bathymetric deepening (calm coastal azure -> deep slate blue)
          double td = std::pow(std::min(1.0, std::max(0.0, zb / bathy_max_depth)), 0.55);
          r_val = (1.0 - 0.55 * td) * r_val + (0.55 * td) * sd_r;
          g_val = (1.0 - 0.55 * td) * g_val + (0.55 * td) * sd_g;
          b_val = (1.0 - 0.55 * td) * b_val + (0.55 * td) * sd_b;
        } else if (sea_mode == 2 && n_blut > 1 && zb <= 0.0) {
          // Deep oceanic bathymetry LUT
          double td = std::min(1.0, std::max(0.0, zb / bathy_max_depth));
          int bi = static_cast<int>(std::lround((1.0 - td) * static_cast<double>(n_blut - 1)));
          r_val = blut_r[bi];
          g_val = blut_g[bi];
          b_val = blut_b[bi];
        }
        if (use_lgm_shelf && zb >= lgm_level) {
          r_val = 0.42 * r_val + 0.58 * sh_r;
          g_val = 0.42 * g_val + 0.58 * sh_g;
          b_val = 0.42 * b_val + 0.58 * sh_b;
        }
      }

      // Optional C++17 anti-aliased baked offshore coastal waterlines (anisotropic pixel step)
      if (n_wl > 0 && d_here > 0.0) {
        int r_idx = static_cast<int>(i / static_cast<size_t>(W));
        int c_idx = static_cast<int>(i % static_cast<size_t>(W));
        double grad_r = 0.0;
        if (H > 1) {
          if (r_idx > 0 && r_idx + 1 < H) {
            grad_r = 0.5 * (get_dist_m(i + static_cast<size_t>(W)) - get_dist_m(i - static_cast<size_t>(W)));
          } else if (r_idx + 1 < H) {
            grad_r = get_dist_m(i + static_cast<size_t>(W)) - d_here;
          } else {
            grad_r = d_here - get_dist_m(i - static_cast<size_t>(W));
          }
        }
        double grad_c = 0.0;
        if (W > 1) {
          if (c_idx > 0 && c_idx + 1 < W) {
            grad_c = 0.5 * (get_dist_m(i + 1ULL) - get_dist_m(i - 1ULL));
          } else if (c_idx + 1 < W) {
            grad_c = get_dist_m(i + 1ULL) - d_here;
          } else {
            grad_c = d_here - get_dist_m(i - 1ULL);
          }
        }
        double px_m = std::hypot(grad_r, grad_c);
        if (!std::isfinite(px_m) || px_m < 1e-6) {
          px_m = std::max(1e-6, std::sqrt(dxr[r_idx] * dy_m));
        }
        double a_max = 0.0;
        for (int k = 0; k < n_wl; ++k) {
          double d_px = std::abs(d_here - wlm[k]) / px_m;
          if (d_px < wl_cut) {
            double fade = 1.0 - 0.45 * (static_cast<double>(k) / static_cast<double>(std::max(1, n_wl)));
            double ak = 0.36 * fade * std::exp(-0.5 * (d_px / wl_sig) * (d_px / wl_sig));
            if (ak > a_max) a_max = ak;
          }
        }
        if (a_max > 0.002) {
          // Blend gently toward nautical slate-blue (#567E9E)
          r_val = (1.0 - a_max) * r_val + a_max * 0.337;
          g_val = (1.0 - a_max) * g_val + a_max * 0.494;
          b_val = (1.0 - a_max) * b_val + a_max * 0.620;
        }
      }
    }

    size_t o = i * 3ULL;
    dst[o]     = clamp_u8(r_val * 255.0);
    dst[o + 1] = clamp_u8(g_val * 255.0);
    dst[o + 2] = clamp_u8(b_val * 255.0);
  }

  return rgb_out;
}

// [[Rcpp::export(rng = false)]]
List composite_nativeraster_cpp(RawVector base_rgb,
                                int H,
                                int W,
                                NumericVector overlay_vals,
                                IntegerMatrix lut_rgb,
                                bool is_categorical,
                                NumericVector class_codes,
                                double vmin,
                                double vmax,
                                double overlay_alpha = 0.80,
                                int n_threads = 1,
                                int ov_H = 0,
                                int ov_W = 0,
                                NumericVector dst_ext = NumericVector::create(),
                                NumericVector src_ext = NumericVector::create(),
                                bool auto_limits = false,
                                bool return_overlay = false) {
  if (H < 1 || W < 1) {
    stop("`H` and `W` must be positive integers.");
  }
  if (n_threads < 1) {
    stop("`n_threads` must be a positive integer.");
  }
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  const int64_t max_rlen = static_cast<int64_t>(R_XLEN_T_MAX);
  const int64_t max_n64 = max_rlen / 3LL;
  if (h64 > max_n64 / w64) {
    stop("Grid dimensions `H * W` exceed supported output size.");
  }
  const size_t N = static_cast<size_t>(h64 * w64);
  if (static_cast<size_t>(base_rgb.size()) != N * 3ULL) {
    stop("`base_rgb` length must equal H * W * 3.");
  }
  const bool use_affine = (ov_H != 0 || ov_W != 0);
  if (use_affine) {
    if (ov_H < 1 || ov_W < 1) {
      stop("`ov_H` and `ov_W` must be positive integers when using affine compositing.");
    }
    const int64_t ovh64 = static_cast<int64_t>(ov_H);
    const int64_t ovw64 = static_cast<int64_t>(ov_W);
    if (ovh64 > max_rlen / ovw64) {
      stop("Source overlay dimensions `ov_H * ov_W` exceed supported size.");
    }
    const size_t N_src = static_cast<size_t>(ovh64 * ovw64);
    if (static_cast<size_t>(overlay_vals.size()) != N_src) {
      stop("`overlay_vals` length must equal ov_H * ov_W for affine compositing.");
    }
    if (dst_ext.size() != 4 || src_ext.size() != 4) {
      stop("`dst_ext` and `src_ext` must each have length 4 (xmin, xmax, ymin, ymax).");
    }
    for (int k = 0; k < 4; ++k) {
      if (!std::isfinite(dst_ext[k]) || !std::isfinite(src_ext[k])) {
        stop("`dst_ext` and `src_ext` must contain finite coordinates.");
      }
    }
    if (dst_ext[1] <= dst_ext[0] || dst_ext[3] <= dst_ext[2] ||
        src_ext[1] <= src_ext[0] || src_ext[3] <= src_ext[2]) {
      stop("`dst_ext` and `src_ext` must satisfy xmax > xmin and ymax > ymin.");
    }
  } else {
    if (overlay_vals.size() != 0 && static_cast<size_t>(overlay_vals.size()) != N) {
      stop("`overlay_vals` must be empty or have length H * W.");
    }
  }
  if (lut_rgb.nrow() > 0 && lut_rgb.ncol() != 3) {
    stop("`lut_rgb` must have 3 columns when non-empty.");
  }
  if (!std::isfinite(overlay_alpha)) {
    stop("`overlay_alpha` must be finite.");
  }
  const bool has_ov = use_affine ? true : (static_cast<size_t>(overlay_vals.size()) == N);
  const uint8_t* brgb = reinterpret_cast<const uint8_t*>(RAW(base_rgb));
  const double* ov = has_ov ? REAL(overlay_vals) : nullptr;

  int n_lut = lut_rgb.nrow();
  if (n_lut > 0) {
    const int* lp = INTEGER(lut_rgb);
    for (R_xlen_t k = 0; k < lut_rgb.size(); ++k) {
      if (lp[k] == NA_INTEGER) stop("`lut_rgb` must not contain NA values.");
    }
  }
  if (!is_categorical && has_ov && n_lut > 0 && !auto_limits && (!std::isfinite(vmin) || !std::isfinite(vmax))) {
    stop("`vmin` and `vmax` must be finite for continuous overlay compositing.");
  }
  const int* lr = (n_lut > 0) ? INTEGER(lut_rgb) : nullptr;
  const int* lg = (n_lut > 0) ? (lr + n_lut) : nullptr;
  const int* lb = (n_lut > 0) ? (lg + n_lut) : nullptr;
  int n_cls = class_codes.size();
  const double* ccodes = (n_cls > 0) ? REAL(class_codes) : nullptr;
  if (is_categorical && n_cls > 0) {
    for (int k = 0; k < n_cls; ++k) {
      if (!std::isfinite(ccodes[k])) stop("`class_codes` must contain finite values.");
    }
  }

  // Precompute O(H + W) exact nearest-neighbour affine index tables when use_affine is active
  std::vector<int> row_map;
  std::vector<int> col_map;
  if (use_affine) {
    const double d_xmin = dst_ext[0], d_xmax = dst_ext[1], d_ymin = dst_ext[2], d_ymax = dst_ext[3];
    const double s_xmin = src_ext[0], s_xmax = src_ext[1], s_ymin = src_ext[2], s_ymax = src_ext[3];
    const double dxd = (d_xmax - d_xmin) / static_cast<double>(W);
    const double dyd = (d_ymax - d_ymin) / static_cast<double>(H);
    const double dxs = (s_xmax - s_xmin) / static_cast<double>(ov_W);
    const double dys = (s_ymax - s_ymin) / static_cast<double>(ov_H);

    row_map.assign(static_cast<size_t>(H), -1);
    col_map.assign(static_cast<size_t>(W), -1);
    std::vector<uint8_t> sr_used(static_cast<size_t>(ov_H), 0);
    std::vector<uint8_t> sc_used(static_cast<size_t>(ov_W), 0);

    for (int r = 0; r < H; ++r) {
      const double yr = d_ymax - (static_cast<double>(r) + 0.5) * dyd;
      const double sr_d = std::floor((s_ymax - yr) / dys);
      if (std::isfinite(sr_d) && sr_d >= 0.0 && sr_d < static_cast<double>(ov_H)) {
        const int sr = static_cast<int>(sr_d);
        row_map[static_cast<size_t>(r)] = sr;
        sr_used[static_cast<size_t>(sr)] = 1;
      }
    }
    for (int c = 0; c < W; ++c) {
      const double xc = d_xmin + (static_cast<double>(c) + 0.5) * dxd;
      const double sc_d = std::floor((xc - s_xmin) / dxs);
      if (std::isfinite(sc_d) && sc_d >= 0.0 && sc_d < static_cast<double>(ov_W)) {
        const int sc = static_cast<int>(sc_d);
        col_map[static_cast<size_t>(c)] = sc;
        sc_used[static_cast<size_t>(sc)] = 1;
      }
    }

    if (!is_categorical && auto_limits) {
      double lo = std::numeric_limits<double>::infinity();
      double hi = -std::numeric_limits<double>::infinity();
      bool any_fin = false;
      for (int sr = 0; sr < ov_H; ++sr) {
        if (!sr_used[static_cast<size_t>(sr)]) continue;
        const size_t sro = static_cast<size_t>(sr) * static_cast<size_t>(ov_W);
        for (int sc = 0; sc < ov_W; ++sc) {
          if (!sc_used[static_cast<size_t>(sc)]) continue;
          const double v = ov[sro + static_cast<size_t>(sc)];
          if (std::isfinite(v)) {
            if (v < lo) lo = v;
            if (v > hi) hi = v;
            any_fin = true;
          }
        }
      }
      if (any_fin) {
        vmin = lo;
        vmax = hi;
      } else {
        vmin = 0.0;
        vmax = 1.0;
      }
      if (vmax <= vmin) vmax = vmin + 1e-9;
    }
  }

  IntegerVector nat(static_cast<R_xlen_t>(N));
  nat.attr("dim")      = IntegerVector::create(H, W);
  nat.attr("class")    = "nativeRaster";
  nat.attr("channels") = IntegerVector::create(4);
  int32_t* dst = reinterpret_cast<int32_t*>(INTEGER(nat));

  NumericVector ov_aligned;
  double* ov_aligned_p = nullptr;
  if (use_affine && return_overlay) {
    ov_aligned = NumericVector(static_cast<R_xlen_t>(N));
    ov_aligned_p = REAL(ov_aligned);
  }

  double a  = std::max(0.0, std::min(1.0, overlay_alpha));
  double ia = 1.0 - a;
  double span = vmax - vmin;
  double inv_span = (span > 0.0) ? (1.0 / span) : 0.0;

#ifdef _OPENMP
  const int nt = n_threads;
#endif

  int64_t n_painted = 0;
  int64_t n_na_unpainted = 0;

  if (!use_affine) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n_painted,n_na_unpainted) num_threads(nt)
#endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(N); ++ii) {
      size_t i = static_cast<size_t>(ii);
      size_t o = i * 3ULL;
      uint8_t br = brgb[o];
      uint8_t bg = brgb[o + 1];
      uint8_t bb = brgb[o + 2];

      if (!has_ov || !std::isfinite(ov[i]) || n_lut <= 0) {
        dst[i] = pack_rgba(br, bg, bb, 255);
        if (has_ov) ++n_na_unpainted;
        continue;
      }

      int idx = -1;
      double val = ov[i];
      if (is_categorical) {
        for (int k = 0; k < n_cls; ++k) {
          if (std::abs(val - ccodes[k]) <= 1e-9) { idx = k; break; }
        }
        if (idx < 0 || idx >= n_lut) {
          // Unmapped / transparent category leaves underlying relief untouched!
          dst[i] = pack_rgba(br, bg, bb, 255);
          ++n_na_unpainted;
          continue;
        }
      } else {
        double t = (inv_span > 0.0) ? ((val - vmin) * inv_span) : 0.5;
        t = std::max(0.0, std::min(1.0, t));
        idx = static_cast<int>(std::lround(t * static_cast<double>(n_lut - 1)));
      }

      uint8_t rr = clamp_u8(a * static_cast<double>(lr[idx]) + ia * static_cast<double>(br));
      uint8_t gg = clamp_u8(a * static_cast<double>(lg[idx]) + ia * static_cast<double>(bg));
      uint8_t bb_out = clamp_u8(a * static_cast<double>(lb[idx]) + ia * static_cast<double>(bb));
      dst[i] = pack_rgba(rr, gg, bb_out, 255);
      ++n_painted;
    }

    return List::create(
      _["native"]         = nat,
      _["n_painted"]      = static_cast<double>(n_painted),
      _["n_na_unpainted"] = static_cast<double>(n_na_unpainted)
    );
  }

  // Direct affine coarse-over-fine OpenMP nearest-cell compositor (1T == NT deterministic on aligned grids)
  const int* rmap = row_map.data();
  const int* cmap = col_map.data();
  const double qnan = std::numeric_limits<double>::quiet_NaN();

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n_painted,n_na_unpainted) num_threads(nt)
#endif
  for (int r = 0; r < H; ++r) {
    const int sr = rmap[r];
    const size_t dst_ro = static_cast<size_t>(r) * static_cast<size_t>(W);
    const size_t src_ro = (sr >= 0) ? (static_cast<size_t>(sr) * static_cast<size_t>(ov_W)) : 0ULL;
    for (int c = 0; c < W; ++c) {
      const size_t i = dst_ro + static_cast<size_t>(c);
      const size_t o = i * 3ULL;
      const uint8_t br = brgb[o];
      const uint8_t bg = brgb[o + 1];
      const uint8_t bb = brgb[o + 2];

      const int sc = (sr >= 0) ? cmap[c] : -1;
      const double val = (sc >= 0) ? ov[src_ro + static_cast<size_t>(sc)] : qnan;
      if (ov_aligned_p) {
        // Normalise both missing values without calling R, retaining signed infinities.
        ov_aligned_p[i] = std::isnan(val) ? qnan : val;
      }

      if (!std::isfinite(val) || n_lut <= 0) {
        dst[i] = pack_rgba(br, bg, bb, 255);
        ++n_na_unpainted;
        continue;
      }

      int idx = -1;
      if (is_categorical) {
        for (int k = 0; k < n_cls; ++k) {
          if (std::abs(val - ccodes[k]) <= 1e-9) { idx = k; break; }
        }
        if (idx < 0 || idx >= n_lut) {
          dst[i] = pack_rgba(br, bg, bb, 255);
          ++n_na_unpainted;
          continue;
        }
      } else {
        double t = (inv_span > 0.0) ? ((val - vmin) * inv_span) : 0.5;
        t = std::max(0.0, std::min(1.0, t));
        idx = static_cast<int>(std::lround(t * static_cast<double>(n_lut - 1)));
      }

      uint8_t rr = clamp_u8(a * static_cast<double>(lr[idx]) + ia * static_cast<double>(br));
      uint8_t gg = clamp_u8(a * static_cast<double>(lg[idx]) + ia * static_cast<double>(bg));
      uint8_t bb_out = clamp_u8(a * static_cast<double>(lb[idx]) + ia * static_cast<double>(bb));
      dst[i] = pack_rgba(rr, gg, bb_out, 255);
      ++n_painted;
    }
  }

  if (return_overlay) {
    return List::create(
      _["native"]         = nat,
      _["n_painted"]      = static_cast<double>(n_painted),
      _["n_na_unpainted"] = static_cast<double>(n_na_unpainted),
      _["limits"]         = NumericVector::create(vmin, vmax),
      _["overlay_vals"]   = ov_aligned
    );
  }
  return List::create(
    _["native"]         = nat,
    _["n_painted"]      = static_cast<double>(n_painted),
    _["n_na_unpainted"] = static_cast<double>(n_na_unpainted),
    _["limits"]         = NumericVector::create(vmin, vmax)
  );
}
