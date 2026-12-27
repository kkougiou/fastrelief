test_that("biodiv_relief rejects empty, non-increasing, or malformed tint_breaks and scalar inputs", {
  dem <- terra::rast(nrows = 4L, ncols = 5L, xmin = 0, xmax = 500, ymin = 0, ymax = 400, crs = "EPSG:32634")
  terra::values(dem) <- seq(10, 2000, length.out = 20L)

  expect_error(biodiv_relief(dem, tint_breaks = numeric(0)), "tint_breaks")
  expect_error(biodiv_relief(dem, tint_breaks = 100), "tint_breaks")
  expect_error(biodiv_relief(dem, tint_breaks = c(0, 500, 500, 1000)), "tint_breaks")
  expect_error(biodiv_relief(dem, tint_breaks = c(0, 1000, 500)), "tint_breaks")
  expect_error(biodiv_relief(dem, tint_breaks = c(0, NA_real_, 1000)), "tint_breaks")
  expect_error(biodiv_relief(dem, tint_breaks = c(0, Inf)), "tint_breaks")

  expect_error(biodiv_relief(dem, shade_k = 0.5), "shade_k")
  expect_error(biodiv_relief(dem, shade_k = c(0.3, NA_real_)), "shade_k")
  expect_error(biodiv_relief(dem, shade_k = c(-0.1, 0.8)), "shade_k")
  expect_error(biodiv_relief(dem, z_factor = -1), "z_factor")
  expect_error(biodiv_relief(dem, z_factor = NA_real_), "z_factor")
  expect_error(biodiv_relief(dem, local_relief_radius_m = -5), "local_relief_radius_m")
  expect_error(biodiv_relief(dem, sea_scale_m = 0), "sea_scale_m")
  expect_error(biodiv_relief(dem, sea_scale_m = Inf), "sea_scale_m")
  expect_error(biodiv_relief(dem, lgm_sea_level = NA_real_), "lgm_sea_level")
  expect_error(biodiv_relief(dem, waterlines = NA), "waterlines")
  expect_error(biodiv_relief(dem, n_threads = 0L), "n_threads")

  # Valid minimal 2-break input succeeds cleanly
  rel <- biodiv_relief(dem, tint_breaks = c(0, 2000), n_threads = 1L)
  expect_s3_class(rel, "biodiv_relief")
  expect_identical(length(rel$rgb_raw), 4L * 5L * 3L)
})

test_that("native C++ relief, coast distance, and compositor entry points validate dimensions and buffers", {
  dem_v <- c(100, 200, NA_real_, 300)
  dx_ok <- c(100, 100)
  lut_ok <- matrix(seq(0, 1, length.out = 6L), nrow = 2L, ncol = 3L)
  col_ok <- c(0.5, 0.6, 0.7)

  expect_error(coast_dist_cpp(dem_v, 0L, 2L, dx_ok, 100), "positive")
  expect_error(coast_dist_cpp(dem_v, 2L, 2L, 100, 100), "dx_row_m")
  expect_error(coast_dist_cpp(dem_v, 2L, 2L, c(100, -1), 100), "dx_row_m")
  expect_error(coast_dist_cpp(dem_v, 2L, 2L, dx_ok, 0), "dy_m")

  expect_error(
    relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, numeric(0), lut_ok, numeric(0),
                       col_ok, col_ok, col_ok, col_ok, lut_ok),
    "tint_breaks"
  )
  expect_error(
    relief_compute_cpp(dem_v, 2L, 2L, 100, 100, numeric(0), lut_ok, c(0, 500),
                       col_ok, col_ok, col_ok, col_ok, lut_ok),
    "dx_row_m"
  )
  expect_error(
    relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, c(-10, -20), lut_ok, c(0, 500),
                       col_ok, col_ok, col_ok, col_ok, lut_ok),
    "bathy_rowmajor"
  )
  expect_error(
    relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, numeric(0), matrix(0, nrow = 2L, ncol = 2L),
                       c(0, 500), col_ok, col_ok, col_ok, col_ok, lut_ok),
    "tint_lut_rgb"
  )
  expect_error(
    relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, numeric(0), lut_ok, c(0, 500),
                       c(0.5, 0.5), col_ok, col_ok, col_ok, lut_ok),
    "RGB"
  )

  base_rgb <- as.raw(rep(128L, 2L * 2L * 3L))
  lut_int <- matrix(c(10L, 20L, 30L, 40L, 50L, 60L), nrow = 2L, ncol = 3L)
  expect_error(
    composite_nativeraster_cpp(base_rgb, 2L, 2L, c(1, 2), lut_int, FALSE, numeric(0), 0, 1),
    "overlay_vals"
  )
  expect_error(
    composite_nativeraster_cpp(base_rgb, 2L, 2L, c(1, 2, 3, 4), matrix(1L, 2L, 2L), FALSE, numeric(0), 0, 1),
    "lut_rgb"
  )
  expect_error(
    composite_nativeraster_cpp(base_rgb, 2L, 2L, c(1, 2, 3, 4), lut_int, FALSE, numeric(0), NA_real_, 1),
    "vmin"
  )
})
