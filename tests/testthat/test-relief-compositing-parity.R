test_that("streaming finite-only common_limits excludes +/-Inf and returns NULL on empty domain", {
  r1 <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(r1) <- c(NA_real_, -Inf, 2.5, seq(3, 35))
  r2 <- terra::rast(r1)
  terra::values(r2) <- c(Inf, seq(1, 35))
  r_empty <- terra::rast(r1)
  terra::values(r_empty) <- rep(NA_real_, 36L)
  r_inf_only <- terra::rast(r1)
  terra::values(r_inf_only) <- rep(c(Inf, -Inf), 18L)

  expect_identical(fastrelief:::.frel_raster_finite_range(r1), c(2.5, 35.0))
  expect_identical(fastrelief:::.frel_raster_finite_range(r2), c(1.0, 35.0))
  expect_null(fastrelief:::.frel_raster_finite_range(r_empty))
  expect_null(fastrelief:::.frel_raster_finite_range(r_inf_only))

  if (requireNamespace("patchwork", quietly = TRUE)) {
    pw <- biodiv_map_grid(list(A = r1, B = r2), common_limits = TRUE, scalebar = FALSE, north_arrow = FALSE)
    expect_true(inherits(pw, "patchwork") || inherits(pw, "ggplot"))
    pw_empty <- biodiv_map_grid(list(A = r_empty, B = r_inf_only), common_limits = TRUE, scalebar = FALSE, north_arrow = FALSE)
    expect_true(inherits(pw_empty, "patchwork") || inherits(pw_empty, "ggplot"))
  }
})

test_that("tiled distances and parallel relief retain exact pixel values", {
  # Grid wider than 2x 64-col tiles (70 x 135) with mixed land/sea and anisotropic dx != dy
  H <- 70L; W <- 135L
  dem <- terra::rast(nrows = H, ncols = W, xmin = 0, xmax = W * 500, ymin = 0, ymax = H * 1000, crs = "EPSG:3035")
  xy <- terra::xyFromCell(dem, seq_len(H * W))
  d_c <- sqrt(((xy[, 1L] - W * 250) / (W * 190))^2 + ((xy[, 2L] - H * 500) / (H * 360))^2)
  dem_v <- ifelse(d_c <= 1.0, 1800 * (1.0 - d_c^2) - 50, NA_real_)
  terra::values(dem) <- dem_v

  r1 <- biodiv_relief(dem, waterlines = TRUE, local_relief_radius_m = 3000, n_threads = 1L)
  r2 <- biodiv_relief(dem, waterlines = TRUE, local_relief_radius_m = 3000, n_threads = 2L)
  expect_identical(r1$rgb_raw, r2$rgb_raw)
  expect_identical(r1$coast_dist_m, r2$coast_dist_m)

  # keep_coast_dist = FALSE produces bit-identical rgb_raw while omitting 8 B/px coast_dist_m
  r_keep <- biodiv_relief(dem, waterlines = FALSE, keep_coast_dist = TRUE, n_threads = 2L)
  r_drop <- biodiv_relief(dem, waterlines = FALSE, keep_coast_dist = FALSE, n_threads = 2L)
  expect_identical(r_keep$rgb_raw, r_drop$rgb_raw)
  expect_equal(length(r_keep$coast_dist_m), H * W)
  expect_null(r_drop$coast_dist_m)

  # All-land DEM skips EDT cleanly (0.0 everywhere, bit-identical 1T == 2T)
  dem_land <- terra::rast(dem)
  terra::values(dem_land) <- seq(10, 1500, length.out = H * W)
  rl1 <- biodiv_relief(dem_land, n_threads = 1L)
  rl2 <- biodiv_relief(dem_land, n_threads = 2L)
  expect_identical(rl1$rgb_raw, rl2$rgb_raw)
  expect_identical(rl1$coast_dist_m, numeric(H * W))
  expect_identical(
    fastrelief:::coast_dist_cpp(as.numeric(terra::values(dem_land, mat = FALSE)), H, W, rep(500, H), 1000, 1L),
    numeric(H * W)
  )

  # All-sea DEM returns NA_REAL in coast_dist_cpp and renders cleanly in biodiv_relief
  dem_sea <- terra::rast(dem)
  terra::values(dem_sea) <- rep(NA_real_, H * W)
  cd_sea <- fastrelief:::coast_dist_cpp(rep(NA_real_, H * W), H, W, rep(500, H), 1000, 2L)
  expect_true(all(is.na(cd_sea)))
  rs1 <- biodiv_relief(dem_sea, n_threads = 1L)
  rs2 <- biodiv_relief(dem_sea, n_threads = 2L)
  expect_identical(rs1$rgb_raw, rs2$rgb_raw)
})

test_that("direct affine coarse-over-fine C++ compositing matches terra::project(near) at 0.0 ULP", {
  # Fine relief grid (45 x 60) vs coarser partially-overlapping thematic raster (15 x 22) in same projected CRS
  r_dem <- terra::rast(nrows = 45L, ncols = 60L, xmin = 0, xmax = 30000, ymin = 0, ymax = 22500, crs = "EPSG:3035")
  terra::values(r_dem) <- seq(50, 1800, length.out = 45L * 60L)
  rel <- biodiv_relief(r_dem, n_threads = 1L)

  ov_coarse <- terra::rast(nrows = 15L, ncols = 22L, xmin = 2000, xmax = 34000, ymin = -1000, ymax = 20000, crs = "EPSG:3035")
  set.seed(808L)
  v_src <- stats::runif(15L * 22L, 5, 50)
  v_src[sample.int(15L * 22L, 40L)] <- NA_real_
  terra::values(ov_coarse) <- v_src

  # Continuous auto-limits: compare direct affine path against exact float64 GDAL terra::project(near) oracle!
  comp_aff_1 <- fastrelief:::biodiv_composite_native(relief = rel, overlay = ov_coarse, n_threads = 1L)
  comp_aff_2 <- fastrelief:::biodiv_composite_native(relief = rel, overlay = ov_coarse, n_threads = 2L)
  ov_proj <- terra::project(ov_coarse, rel$template, method = "near", wopt = list(datatype = "FLT8S"))
  comp_ref <- fastrelief:::biodiv_composite_native(relief = rel, overlay = ov_proj, n_threads = 1L)

  expect_identical(comp_aff_1$native, comp_aff_2$native)
  expect_identical(comp_aff_1$native, comp_ref$native)
  expect_identical(comp_aff_1$limits, comp_ref$limits)
  expect_identical(comp_aff_1$overlay_vals, comp_ref$overlay_vals)
  expect_identical(comp_aff_1$n_painted, comp_ref$n_painted)
  expect_identical(comp_aff_1$n_na_unpainted, comp_ref$n_na_unpainted)

  # Categorical coarse-over-fine and pixel-level biodiv_verify_map() integrity
  ov_cat <- terra::rast(ov_coarse)
  terra::values(ov_cat) <- sample(c(0, 1, 2, 3, NA_real_), 15L * 22L, replace = TRUE)
  mp_cat <- biodiv_map_categorical(
    ov_cat, class_codes = c(1, 2, 3), class_labels = c("A", "B", "C"),
    class_colours = c("#D55E00", "#009E73", "#0072B2"), relief = rel,
    scalebar = FALSE, north_arrow = FALSE, n_threads = 2L
  )
  ov_cat_proj <- terra::project(ov_cat, rel$template, method = "near")
  mp_cat_ref <- biodiv_map_categorical(
    ov_cat_proj, class_codes = c(1, 2, 3), class_labels = c("A", "B", "C"),
    class_colours = c("#D55E00", "#009E73", "#0072B2"), relief = rel,
    scalebar = FALSE, north_arrow = FALSE, n_threads = 1L
  )
  expect_identical(mp_cat$composite$native, mp_cat_ref$composite$native)
  expect_true(biodiv_verify_map(mp_cat)$pass)

  # Corrupting a single unpainted pixel MUST still fail biodiv_verify_map()
  unp_idx <- which(!is.finite(mp_cat$composite$overlay_vals))[1L]
  mp_bad <- mp_cat
  mp_bad$composite$native[unp_idx] <- -1L
  expect_false(biodiv_verify_map(mp_bad)$pass)
})

test_that("top-level graticule closures, memoized Lab palettes, PSOCK auto-clamp & summary.* methods", {
  # 1. Top-level graticule break closures do NOT capture map composite environment
  r <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
  terra::values(r) <- seq_len(100L)
  mp <- biodiv_map_continuous(r, graticule = TRUE, scalebar = FALSE, north_arrow = FALSE)
  sx <- mp$plot$scales$get_scales("x")
  sy <- mp$plot$scales$get_scales("y")
  fx <- get("f", envir = environment(sx$breaks), inherits = FALSE)
  fy <- get("f", envir = environment(sy$breaks), inherits = FALSE)
  expect_identical(environment(fx), asNamespace("fastrelief"))
  expect_identical(environment(fy), asNamespace("fastrelief"))
  expect_false(exists("comp", envir = environment(sx$breaks), inherits = FALSE))
  expect_lt(length(serialize(fx, NULL)), 2000L)

  # 2. Memoized Lab palettes match fresh colorRampPalette bit-for-bit
  p1 <- biodiv_palette("spectral_diverging", 256L)
  p2 <- biodiv_palette("spectral_diverging", 256L)
  expect_identical(p1, p2)
  spectral_11 <- c("#8C1438", "#C23348", "#E36443", "#F09B54", "#F4CC78", "#F6F2D9",
                   "#D7E8B4", "#9ED1A8", "#5BB0A4", "#327DA8", "#434A8C")
  expect_identical(p1, grDevices::colorRampPalette(spectral_11, space = "Lab")(256L))

  # 3. PSOCK auto-clamp
  old_psock <- Sys.getenv("ESMVERSE_PSOCK_WORKER", unset = NA_character_)
  old_lim   <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc    <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_psock)) Sys.unsetenv("ESMVERSE_PSOCK_WORKER") else Sys.setenv("ESMVERSE_PSOCK_WORKER" = old_psock)
    if (is.na(old_lim))   Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_lim)
    if (is.na(old_nc))    Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)

  Sys.setenv("NOT_CRAN" = "true")
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "1")
  expect_identical(fastrelief:::.frel_resolve_threads(8L), 1L)
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "false")
  expect_identical(fastrelief:::.frel_resolve_threads(6L), 6L)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "false")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastrelief:::.frel_resolve_threads(6L), 6L)

  # 4. Thin S3 summary.* methods
  rel <- biodiv_relief(r, n_threads = 1L)
  sr <- summary(rel)
  expect_s3_class(sr, "data.frame")
  expect_equal(nrow(sr), 1L)
  expect_identical(sr$nrow, 10L)
  expect_identical(sr$ncol, 10L)

  sm <- summary(mp)
  expect_s3_class(sm, "data.frame")
  expect_equal(nrow(sm), 1L)
  expect_identical(sm$family, "continuous")
  expect_equal(sm$n_painted, 100)
})
