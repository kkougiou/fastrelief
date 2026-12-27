test_that("C++17 baked coastal waterlines, 3x3 square bivariate legend, graticule, and auto_figures work cleanly", {
  set.seed(703)
  dem <- terra::rast(nrows = 40, ncols = 50, xmin = 22.0, xmax = 22.6, ymin = 36.8, ymax = 37.3, crs = "EPSG:4326")
  xy <- terra::xyFromCell(dem, seq_len(terra::ncell(dem)))
  # Island mountain in the center, sea around the perimeter!
  d_ctr <- sqrt(((xy[, 1] - 22.3) / 0.18)^2 + ((xy[, 2] - 37.05) / 0.14)^2)
  elev <- ifelse(d_ctr <= 1.0, 2000 * (1.0 - d_ctr^2), NA_real_)
  terra::values(dem) <- elev

  rel_plain <- suppressWarnings(biodiv_relief(dem, waterlines = FALSE, n_threads = 2L))
  rel_wl    <- suppressWarnings(biodiv_relief(dem, waterlines = TRUE,  n_threads = 2L))
  expect_true(isTRUE(rel_wl$baked_waterlines))
  expect_false(isTRUE(rel_plain$baked_waterlines))
  # Baked waterlines must actually modify sea pixels in rgb_raw!
  expect_gt(sum(rel_wl$rgb_raw != rel_plain$rgb_raw), 20L)

  r_x <- dem; r_y <- dem
  terra::values(r_x) <- ifelse(is.finite(elev), 5 + 0.01 * elev, NA_real_)
  terra::values(r_y) <- ifelse(is.finite(elev), 0.1 + 0.0005 * (2000 - elev), NA_real_)

  # Continuous map with graticule = TRUE + baked waterlines
  mc <- biodiv_map_continuous(r_x, title = "SR", relief = rel_wl, waterlines = TRUE, graticule = TRUE, n_threads = 2L)
  expect_true(biodiv_verify_map(mc)$pass)

  # Bivariate 3x3 map with true square corner legend inset
  mb <- biodiv_map_bivariate(r_x, r_y, xlab = "SR", ylab = "PE", title = "Bivariate",
                             relief = rel_wl, waterlines = TRUE, graticule = TRUE, legend_loc = "br", n_threads = 2L)
  expect_identical(mb$family, "bivariate")
  expect_true(inherits(mb$legend_grob, "grob"))
  expect_true(biodiv_verify_map(mb)$pass)

  # Region-agnostic one-call biodiv_auto_figures()
  out_dir <- tempfile("fb_auto_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  # Auto-figure export consumes only this classed index schema.
  ref_obj <- structure(list(index = r_x), class = "biodiv_refugia")
  res_auto <- biodiv_auto_figures(
    out_dir = out_dir,
    refugia = ref_obj,
    relief  = rel_wl,
    waterlines = TRUE,
    graticule = TRUE,
    write_xlsx = FALSE,
    dpi = 150L,
    n_threads = 2L
  )
  expect_true(file.exists(res_auto$maps["map_refugia_index"]))
})
