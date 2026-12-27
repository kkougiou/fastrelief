test_that("v0.5.1 visual palettes and map QA remain exact after split", {
  # Default sequential palette is Crameri (2020) batlow
  p_def <- biodiv_palette()
  expect_identical(p_def, grDevices::hcl.colors(256L, palette = "Batlow"))
  expect_identical(biodiv_palette("batlow", 16L), grDevices::hcl.colors(16L, palette = "Batlow"))
  expect_equal(length(biodiv_palette("spectral_diverging", 11L)), 11L)
  expect_equal(length(biodiv_palette("canape_okabe")), 5L)
  expect_equal(length(biodiv_palette("hypso_swiss", 11L)), 11L)
  expect_equal(length(biodiv_palette("bathy_deep", 8L)), 8L)

  # Unknown / retired palette names are rejected cleanly
  expect_error(biodiv_palette("unknown_legacy_palette"))
  expect_error(biodiv_palette("nonexistent_preset"))

  # biodiv_map_continuous() defaults to Crameri batlow
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(r) <- seq_len(36L)
  mp <- biodiv_map_continuous(r, title = "SR")
  expect_identical(mp$composite$palette, biodiv_palette("batlow", 256L))
  expect_true(biodiv_verify_map(mp)$pass)
})

test_that("v0.5.1 relief preserves projected-unit scaling and CRS guards", {
  ft_m <- 1200 / 3937
  # Projected-unit scaling and empty-CRS guards.
  dem_ft <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:2263")
  dem_v  <- ifelse(seq_len(100L) <= 50L, 500 + 10 * seq_len(100L), NA_real_)
  terra::values(dem_ft) <- dem_v
  dem_m  <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000 * ft_m, ymin = 0, ymax = 10000 * ft_m, crs = "EPSG:3035")
  terra::values(dem_m) <- dem_v

  rel_ft <- biodiv_relief(dem_ft, local_relief_radius_m = 1000)
  rel_m  <- biodiv_relief(dem_m,  local_relief_radius_m = 1000)
  expect_equal(rel_ft$coast_dist_m, rel_m$coast_dist_m, tolerance = 1e-3)
  expect_identical(rel_ft$rgb_raw, rel_m$rgb_raw)

  # Empty CRS DEM errors strictly instead of silently assuming 1 m!
  dem_nocrs <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 600, ymin = 0, ymax = 600, crs = "")
  terra::values(dem_nocrs) <- 100
  crs_warnings <- character()
  expect_error(withCallingHandlers(biodiv_relief(dem_nocrs), warning = function(warning) {
    crs_warnings <<- c(crs_warnings, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }), "empty CRS")
  expect_true(all(grepl("[is.lonlat] unknown crs", crs_warnings, fixed = TRUE)))
})

test_that("auto_figures writes summaries from metrics schemas", {
  old_opt <- getOption("warnPartialMatchDollar")
  options(warnPartialMatchDollar = TRUE)
  on.exit(options(warnPartialMatchDollar = old_opt), add = TRUE)

  r0 <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000, crs = "EPSG:3035")

  alpha_raster <- terra::rast(lapply(seq_len(3L), function(layer_index) {
    raster_layer <- terra::rast(r0)
    terra::values(raster_layer) <- seq_len(64L) + layer_index - 1L
    raster_layer
  }))
  names(alpha_raster) <- c("SR", "PD", "PE")
  alpha_metrics <- data.frame(
    SR = seq_len(64L),
    PD = seq_len(64L) + 1,
    PE = seq_len(64L) + 2,
    stringsAsFactors = FALSE
  )
  al <- structure(
    list(metrics = alpha_metrics, raster = alpha_raster),
    class = "biodiv_alpha"
  )

  priority_raster <- terra::setValues(terra::rast(r0), seq_len(64L))
  priority_curves <- data.frame(
    pct_protected = c(0, 30, 100),
    mean_prop = c(0, 0.50, 1),
    median_prop = c(0, 0.45, 1),
    min_prop = c(0, 0.25, 1),
    n_spp_ge_30pct = c(0L, 1L, 3L),
    stringsAsFactors = FALSE
  )
  pr <- structure(
    list(curves = priority_curves, raster = priority_raster),
    class = "biodiv_priority"
  )
  out_dir <- tempfile("fb_auto_v051_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  expect_no_warning(
    res <- biodiv_auto_figures(
      out_dir = out_dir,
      alpha = al,
      priority = pr,
      write_xlsx = FALSE,
      waterlines = FALSE,
      dpi = 72L
    )
  )
  expect_true("alpha_summary" %in% names(res$tables))
  expect_true(file.exists(res$tables["alpha_summary"]))
  expect_true("priority_30x30_curve" %in% names(res$tables))
  expect_true(file.exists(res$tables["priority_30x30_curve"]))
  al_csv <- utils::read.csv(res$tables["alpha_summary"])
  expect_true(all(c("SR", "PD", "PE") %in% al_csv$metric))
})
