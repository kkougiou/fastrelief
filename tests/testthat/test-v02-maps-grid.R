test_that("biodiv_map_grid, halo labels, coastal waterlines, and locator inset work end-to-end", {
  # Synthetic coastal island DEM (half land, half sea)
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 22.0, xmax = 22.6, ymin = 36.7, ymax = 37.3, crs = "EPSG:4326")
  xy <- terra::crds(r, na.rm = FALSE)
  dist_c <- sqrt((xy[, 1] - 22.35)^2 + (xy[, 2] - 37.05)^2)
  elev <- ifelse(dist_c <= 0.22, 2200 * (1 - dist_c / 0.22), NA_real_)
  dem <- terra::setValues(r, elev)

  rel <- suppressWarnings(biodiv_relief(dem, relief_style = "hypso_swiss", sea_style = "coastal", n_threads = 2L))
  expect_equal(length(rel$coast_dist_m), 3600L)
  expect_true(max(rel$coast_dist_m, na.rm = TRUE) > 1000)

  r_sr <- terra::setValues(r, ifelse(is.finite(elev), 5 + 0.02 * elev, NA_real_))
  r_pd <- terra::setValues(r, ifelse(is.finite(elev), 0.2 + 0.0003 * elev, NA_real_))
  names(r_sr) <- "Species Richness"
  names(r_pd) <- "Phylogenetic Diversity"

  lbls <- data.frame(x = c(22.35, 22.12), y = c(37.05, 36.82),
                     label = c("Summit Peak", "Coastal Bay"), stringsAsFactors = FALSE)
  ctx <- sf::st_as_sf(data.frame(id = 1L),
                      geometry = sf::st_sfc(sf::st_polygon(list(rbind(
                        c(21.5, 36.2), c(23.2, 36.2), c(23.2, 37.8), c(21.5, 37.8), c(21.5, 36.2)
                      ))), crs = 4326))

  m1 <- biodiv_map_continuous(
    r_sr, title = "SR", relief = rel,
    waterlines = TRUE, place_labels = lbls,
    locator_inset = ctx, locator_loc = "tr"
  )
  expect_s3_class(m1, "biodiv_map")
  qa <- biodiv_verify_map(m1)
  expect_true(qa$pass)

  # Multi-panel grid with shared limits + collected guide + PNG export (optional Suggests: patchwork)
  if (requireNamespace("patchwork", quietly = TRUE)) {
    tmp_png <- tempfile(fileext = ".png")
    on.exit(unlink(tmp_png), add = TRUE)
    pw <- biodiv_map_grid(
      list("Scenario A" = r_sr, "Scenario B" = r_sr * 0.8),
      ncol = 2L, common_limits = TRUE, collect_guides = TRUE,
      relief = rel, save_path = tmp_png, width_mm = 160, dpi = 150L
    )
    expect_true(inherits(pw, "patchwork") || inherits(pw, "ggplot"))
    expect_true(file.exists(tmp_png) && file.info(tmp_png)$size > 10000)
  }
})
