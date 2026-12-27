##============================================================================##
## Thread-determinism contract ----
##============================================================================##

test_that("relief, coastal distance, and native compositing are 1T/8T identical", {
  skip_on_cran()

  n_row <- 24L
  n_col <- 30L
  dem <- terra::rast(
    nrows = n_row, ncols = n_col,
    xmin = 22.0, xmax = 22.6, ymin = 36.7, ymax = 37.3,
    crs = "EPSG:4326"
  )
  xy <- terra::xyFromCell(dem, seq_len(terra::ncell(dem)))
  distance <- sqrt((xy[, 1L] - 22.3)^2 + (xy[, 2L] - 37.0)^2)
  dem_values <- ifelse(distance <= 0.20, 1800 * (1 - distance / 0.20), NA_real_)
  terra::values(dem) <- dem_values

  bathy <- terra::rast(dem)
  terra::values(bathy) <- ifelse(is.na(dem_values), -600, NA_real_)

  relief_1t <- suppressWarnings(biodiv_relief(
    dem,
    bathy = bathy,
    relief_style = "hypso_swiss",
    sea_style = "bathymetry",
    waterlines = TRUE,
    n_threads = 1L
  ))
  relief_8t <- suppressWarnings(biodiv_relief(
    dem,
    bathy = bathy,
    relief_style = "hypso_swiss",
    sea_style = "bathymetry",
    waterlines = TRUE,
    n_threads = 8L
  ))

  expect_identical(relief_1t$rgb_raw, relief_8t$rgb_raw)
  expect_identical(relief_1t$coast_dist_m, relief_8t$coast_dist_m)
  expect_identical(relief_1t$baked_waterlines, relief_8t$baked_waterlines)

  overlay <- terra::rast(dem)
  terra::values(overlay) <- ifelse(is.finite(dem_values), seq_len(n_row * n_col), NA_real_)
  palette <- biodiv_palette("batlow", 32L)
  composite_1t <- fastrelief:::biodiv_composite_native(
    relief_1t, overlay = overlay, palette = palette, n_threads = 1L
  )
  composite_8t <- fastrelief:::biodiv_composite_native(
    relief_8t, overlay = overlay, palette = palette, n_threads = 8L
  )

  expect_identical(composite_1t$native, composite_8t$native)
  expect_identical(composite_1t$overlay_vals, composite_8t$overlay_vals)
  expect_identical(composite_1t$n_painted, composite_8t$n_painted)
  expect_identical(composite_1t$n_na_unpainted, composite_8t$n_na_unpainted)
})
