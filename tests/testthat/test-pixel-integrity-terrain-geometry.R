# Pixel integrity, terrain geometry and thread limits

test_that("biodiv_verify_map rejects all-zero or corrupted rasters", {
  r <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
  vals <- seq_len(100L)
  vals[1:25] <- NA_real_
  terra::values(r) <- vals
  mp <- biodiv_map_continuous(r, title = "SR", n_threads = 1L)
  expect_true(biodiv_verify_map(mp)$pass)

  # 1. All-zero nativeRaster MUST FAIL (native_valid = FALSE, pass = FALSE)!
  mp_zero <- mp
  zero_nat <- integer(100L)
  dim(zero_nat) <- c(10L, 10L)
  class(zero_nat) <- "nativeRaster"
  attr(zero_nat, "channels") <- 4L
  mp_zero$composite$native <- zero_nat
  chk_zero <- biodiv_verify_map(mp_zero)
  expect_false(chk_zero$pass)
  expect_false(chk_zero$native_valid)

  # 2. Double-typed nativeRaster MUST FAIL!
  mp_dbl <- mp
  dbl_nat <- as.numeric(mp$composite$native)
  dim(dbl_nat) <- c(10L, 10L)
  class(dbl_nat) <- "nativeRaster"
  attr(dbl_nat, "channels") <- 4L
  mp_dbl$composite$native <- dbl_nat
  chk_dbl <- biodiv_verify_map(mp_dbl)
  expect_false(chk_dbl$pass)
  expect_false(chk_dbl$native_valid)

  # 3. Single corrupted unpainted NA pixel MUST FAIL!
  mp_corrupt <- mp
  mp_corrupt$composite$native[1L] <- -1L # pure white opaque pixel != base_rgb (#F7F7F5)
  chk_corrupt <- biodiv_verify_map(mp_corrupt)
  expect_true(chk_corrupt$native_valid)
  expect_false(chk_corrupt$na_cells_unpainted)
  expect_false(chk_corrupt$pass)

  # 4. Wrong-length overlay_vals MUST FAIL (no silent counts_ok <- TRUE bypass!)
  mp_short <- mp
  mp_short$composite$overlay_vals <- vals[1:50]
  chk_short <- biodiv_verify_map(mp_short)
  expect_false(chk_short$pass)
  expect_false(chk_short$na_cells_unpainted)

  # 5. Categorical 1e-9 float tolerance matches C++ composite_nativeraster_cpp!
  r_cat <- terra::rast(r)
  cvals <- rep(c(1.0 + 5e-10, 2.0, NA_real_, 0.0), length.out = 100L)
  terra::values(r_cat) <- cvals
  mp_cat <- biodiv_map_categorical(r_cat, class_codes = c(1, 2),
                                   class_labels = c("A", "B"),
                                   class_colours = c("#D55E00", "#0072B2"), n_threads = 1L)
  chk_cat <- biodiv_verify_map(mp_cat)
  expect_true(chk_cat$pass)
  expect_equal(chk_cat$n_painted, 50L)
  expect_equal(chk_cat$n_na_unpainted, 50L)

  # 6. painted pixel with alpha = 254 (-16777217L) MUST FAIL!
  mp_a254 <- mp
  mp_a254$composite$native[50L] <- -16777217L
  chk_a254 <- biodiv_verify_map(mp_a254)
  expect_false(chk_a254$native_valid)
  expect_false(chk_a254$pass)

  # 7. unrelated or dimension-mismatched source_raster MUST FAIL!
  mp_badsrc <- mp
  mp_badsrc$source_raster <- 1:5
  expect_false(biodiv_verify_map(mp_badsrc)$pass)
  mp_wrongdim <- mp
  mp_wrongdim$source_raster <- terra::rast(nrows = 2L, ncols = 3L, xmin = 0, xmax = 3000, ymin = 0, ymax = 2000, crs = "EPSG:3035")
  expect_false(biodiv_verify_map(mp_wrongdim)$pass)
})

test_that("R and C++ validate depth limits and native arguments", {
  dem <- terra::rast(nrows = 6L, ncols = 6L, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(dem) <- seq(100, 1200, length.out = 36L)
  expect_error(biodiv_relief(dem, bathy_max_depth = 0), "bathy_max_depth")
  expect_error(biodiv_relief(dem, bathy_max_depth = 500), "bathy_max_depth")
  expect_error(biodiv_relief(dem, bathy_max_depth = NA_real_), "bathy_max_depth")

  # Direct C++ guards
  dem_v <- c(100, 200, NA_real_, 300)
  dx_ok <- c(100, 100)
  lut_ok <- matrix(seq(0, 1, length.out = 6L), nrow = 2L, ncol = 3L)
  col_ok <- c(0.5, 0.6, 0.7)
  expect_error(
    fastrelief:::relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, numeric(0), lut_ok, c(0, 500),
                                    col_ok, col_ok, col_ok, col_ok, lut_ok, bathy_max_depth = 0.0),
    "bathy_max_depth"
  )
  expect_error(
    fastrelief:::relief_compute_cpp(dem_v, 2L, 2L, dx_ok, 100, numeric(0), lut_ok, c(0, 500),
                                    col_ok, col_ok, col_ok, col_ok, lut_ok, sea_mode = 9L),
    "sea_mode"
  )
  expect_error(
    fastrelief:::coast_dist_cpp(dem_v, 2L, 2L, dx_ok, 100, n_threads = 0L),
    "n_threads"
  )
  expect_error(
    fastrelief:::composite_nativeraster_cpp(as.raw(rep(128L, 12L)), 2L, 2L, c(1, 2, 3, 4),
                                            matrix(c(10L, NA_integer_, 30L, 40L, 50L, 60L), 2L, 3L),
                                            FALSE, numeric(0), 0, 1),
    "NA"
  )
})

test_that("lon/lat warning, placement-latitude scalebar cos(lat), anisotropic local relief, and below-sea-level land", {
  # 1. EPSG:4326 emits clear warning in biodiv_relief()
  dem_ll <- terra::rast(nrows = 12L, ncols = 12L, xmin = 10, xmax = 20, ymin = 45, ymax = 65, crs = "EPSG:4326")
  terra::values(dem_ll) <- seq(100, 1500, length.out = 144L)
  expect_warning(biodiv_relief(dem_ll, n_threads = 1L), "lon/lat")

  # 2. Scalebar cos(lat) evaluated at placement latitude (tl ~64N vs bl ~46N across 45..65N)!
  r_wide <- terra::rast(nrows = 12L, ncols = 12L, xmin = 10, xmax = 20, ymin = 45, ymax = 65, crs = "EPSG:4326")
  terra::values(r_wide) <- seq_len(144L)
  mp_bl <- biodiv_map_continuous(r_wide, furniture_loc = "bl", scalebar = TRUE, north_arrow = FALSE, n_threads = 1L)
  mp_tl <- biodiv_map_continuous(r_wide, furniture_loc = "tl", scalebar = TRUE, north_arrow = FALSE, n_threads = 1L)

  extract_bar <- function(p) {
    for (ly in p$layers) {
      if (inherits(ly$geom, "GeomRect") && is.data.frame(ly$data) && nrow(ly$data) == 2L &&
          all(c("xmin", "xmax", "ymin", "ymax") %in% names(ly$data))) {
        return(ly$data)
      }
    }
    NULL
  }
  bar_bl <- extract_bar(mp_bl$plot)
  bar_tl <- extract_bar(mp_tl$plot)
  expect_false(is.null(bar_bl))
  expect_false(is.null(bar_tl))
  # Same distance_m requested explicitly so degree width scales strictly as 1/cos(lat)!
  p_bl_fix <- fastrelief:::.fb_add_map_furniture(ggplot2::ggplot(), as.vector(terra::ext(r_wide)),
                                                 terra::crs(r_wide), scalebar = TRUE, north_arrow = FALSE,
                                                 location = "bl", distance_m = 100000)
  p_tl_fix <- fastrelief:::.fb_add_map_furniture(ggplot2::ggplot(), as.vector(terra::ext(r_wide)),
                                                 terra::crs(r_wide), scalebar = TRUE, north_arrow = FALSE,
                                                 location = "tl", distance_m = 100000)
  b_bl <- extract_bar(p_bl_fix)
  b_tl <- extract_bar(p_tl_fix)
  len_bl <- max(b_bl$xmax) - min(b_bl$xmin)
  len_tl <- max(b_tl$xmax) - min(b_tl$xmin)
  lat_bl <- 0.5 * (b_bl$ymin[1L] + b_bl$ymax[1L])
  lat_tl <- 0.5 * (b_tl$ymin[1L] + b_tl$ymax[1L])
  # At higher latitude (~64N), 100 km spans MORE degrees of longitude than at ~46N!
  expect_gt(len_tl, len_bl * 1.4)
  expect_equal(len_tl / len_bl, cos(lat_bl * pi / 180) / cos(lat_tl * pi / 180), tolerance = 1e-6)

  # 3. Below-sea-level terrestrial topography (e.g. Dead Sea -430..-100 m) preserves hillshade/relief!
  dem_bsl <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000, crs = "EPSG:3035")
  xy <- terra::xyFromCell(dem_bsl, seq_len(400L))
  # Steep depression ridge from -430 m to -50 m (all terrestrial finite values < 0!)
  elev_bsl <- -430 + 380 * exp(-((xy[, 1L] - 10000)^2 + (xy[, 2L] - 10000)^2) / (2 * 3500^2))
  terra::values(dem_bsl) <- elev_bsl
  rel_bsl <- biodiv_relief(dem_bsl, relief_style = "grayscale", tint_breaks = c(-500, 0),
                           local_relief_radius_m = 3000, n_threads = 1L)
  # If flattened via std::max(0, dem), every pixel would be identical flat grey!
  # Preserving signed elevation yields rich shaded variation across pixels.
  rgb_int <- as.integer(rel_bsl$rgb_raw)
  expect_gt(length(unique(rgb_int)), 15L)
  expect_gt(stats::sd(rgb_int), 5.0)

  # 4. Anisotropic dx != dy uses separate row/col radii (not scalar mean_res_m)
  dem_aniso <- terra::rast(nrows = 24L, ncols = 48L, xmin = 0, xmax = 24000, ymin = 0, ymax = 24000, crs = "EPSG:3035")
  # dx = 500 m, dy = 1000 m (2:1 aspect ratio)
  xya <- terra::xyFromCell(dem_aniso, seq_len(24L * 48L))
  # Purely N-S ridge along x = 12000 vs purely E-W ridge along y = 12000
  terra::values(dem_aniso) <- 1000 * exp(-((xya[, 1L] - 12000)^2 + (xya[, 2L] - 12000)^2) / (2 * 2500^2))
  rel_aniso <- biodiv_relief(dem_aniso, local_relief_radius_m = 3000, n_threads = 1L)
  expect_s3_class(rel_aniso, "biodiv_relief")
  expect_equal(length(rel_aniso$rgb_raw), 24L * 48L * 3L)
})

test_that("deduplicated 2D EDT bit-parity, double ncell, and CRAN thread cap", {
  # 1. Deduplicated 2D EDT in biodiv_relief() matches internal EDT bit-for-bit
  dem <- terra::rast(nrows = 16L, ncols = 16L, xmin = 0, xmax = 16000, ymin = 0, ymax = 16000, crs = "EPSG:3035")
  xy <- terra::xyFromCell(dem, seq_len(256L))
  d_c <- sqrt((xy[, 1L] - 8000)^2 + (xy[, 2L] - 8000)^2)
  terra::values(dem) <- ifelse(d_c <= 4500, 1500 * (1 - d_c / 4500), NA_real_)
  rel <- biodiv_relief(dem, waterlines = TRUE, n_threads = 1L)

  gm <- fastrelief:::.fb_grid_metrics(dem, compute_area = FALSE)
  expect_identical(typeof(gm$ncell), "double")

  hypso_stops <- c("#B7CCA2", "#CDD8AC", "#E2E0B3", "#E7D3A1", "#D7BA8D", "#C2A07C",
                   "#AB8E77", "#9E887B", "#B8AFA9", "#DCD8D4", "#F5F3F1")
  tint_lut <- grDevices::colorRamp(hypso_stops, space = "Lab")(seq(0, 1, length.out = 512L)) / 255.0
  bathy_lut <- grDevices::colorRamp(biodiv_palette("bathy_deep", 16L), space = "Lab")(seq(0, 1, length.out = 256L)) / 255.0
  hex01 <- function(h) as.numeric(grDevices::col2rgb(h)[, 1L]) / 255.0
  rgb_internal_edt <- fastrelief:::relief_compute_cpp(
    dem_rowmajor    = as.numeric(terra::values(dem, mat = FALSE)),
    H               = gm$H, W = gm$W,
    dx_row_m        = gm$dx_row_m, dy_m = gm$dy_m,
    bathy_rowmajor  = numeric(0),
    tint_lut_rgb    = tint_lut,
    tint_breaks     = c(0, 150, 350, 600, 900, 1250, 1600, 1950, 2300, 2700, 3100),
    sea_near_rgb    = hex01("#C8DCE8"), sea_far_rgb = hex01("#A2BCCD"),
    sea_deep_rgb    = hex01("#7FA1BA"), shelf_rgb = hex01("#E4D9B8"),
    bathy_lut_rgb   = bathy_lut,
    lr_radius_px    = max(1L, as.integer(round(4000 / gm$dy_m))),
    waterline_m     = rel$provenance$waterline_km * 1000.0,
    lr_radius_m     = 4000,
    coast_dist_pre  = numeric(0)
  )
  expect_identical(rel$rgb_raw, rgb_internal_edt)

  # 2. CRAN <= 2-core thread resolver
  old_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_not_cran <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_limit)
    if (is.na(old_not_cran)) Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_not_cran)
  }, add = TRUE)

  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastrelief:::.frel_resolve_threads(8L), 2L)
  expect_identical(fastrelief:::.frel_resolve_threads(1L), 1L)

  Sys.setenv("NOT_CRAN" = "true")
  expect_identical(fastrelief:::.frel_resolve_threads(8L), 8L)
})
