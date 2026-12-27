test_that("biodiv_relief and biodiv_composite_native build exact Swiss-style Imhof nativeRaster maps with NA-transparent integrity", {
  set.seed(701L)
  # Build synthetic coastal mountain DEM (60 x 80, lon/lat with both land and sea + bathymetry)
  H <- 60L; W <- 80L
  dem <- terra::rast(nrows = H, ncols = W, xmin = 22.0, xmax = 22.8, ymin = 36.7, ymax = 37.3, crs = "EPSG:4326")
  xs <- rep(seq(22.005, 22.795, length.out = W), times = H)
  ys <- rep(seq(37.295, 36.705, length.out = H), each = W)
  elev <- 2400 * exp(-((xs - 22.45)^2 / 0.04 + (ys - 37.00)^2 / 0.05)) - 250
  bathy_v <- ifelse(elev < 0, elev * 4.0, NA_real_)
  dem_v   <- ifelse(elev >= 0, elev, NA_real_)
  terra::values(dem) <- dem_v
  bathy <- terra::rast(dem); terra::values(bathy) <- bathy_v

  # 1. C++17 Swiss-style Imhof hypsometric relief (serial == OpenMP 2T bit-identical on CRAN)
  rel1 <- suppressWarnings(biodiv_relief(dem, bathy = bathy, relief_style = "hypso_swiss", sea_style = "bathymetry",
                                         lgm_sea_level = -120, n_threads = 1L))
  rel2 <- suppressWarnings(biodiv_relief(dem, bathy = bathy, relief_style = "hypso_swiss", sea_style = "bathymetry",
                                         lgm_sea_level = -120, n_threads = 2L))
  expect_s3_class(rel1, "biodiv_relief")
  expect_identical(rel1$rgb_raw, rel2$rgb_raw)
  expect_equal(length(rel1$rgb_raw), H * W * 3L)

  # 2. Continuous biodiversity overlay (only on mountain core; outer land & sea are NA -> relief untouched!)
  sr <- terra::rast(dem)
  sr_v <- ifelse(!is.na(dem_v) & dem_v > 500, 10 + dem_v / 50, NA_real_)
  terra::values(sr) <- sr_v

  m_cont <- biodiv_map_continuous(sr, title = "Species Richness", relief = rel1, n_threads = 2L)
  expect_s3_class(m_cont, "biodiv_map")
  expect_s3_class(m_cont$plot, "ggplot")
  expect_s3_class(m_cont$composite$native, "nativeRaster")
  expect_identical(dim(m_cont$composite$native), c(H, W))
  chk <- biodiv_verify_map(m_cont)
  expect_true(chk$pass)
  expect_true(chk$na_cells_unpainted)
  expect_equal(chk$n_painted, sum(!is.na(sr_v)))

  # 3. Categorical CANAPE map (0 = Unoccupied stays transparent over relief!)
  r_can <- terra::rast(dem)
  can_v <- ifelse(is.na(dem_v), NA_integer_, ifelse(dem_v < 400, 0L, sample(1:5, H * W, replace = TRUE)))
  terra::values(r_can) <- can_v
  m_can <- biodiv_map_canape(r_can, relief = rel1)
  chk_c <- biodiv_verify_map(m_can)
  expect_true(chk_c$pass)
  expect_equal(chk_c$n_painted, sum(!is.na(can_v) & can_v >= 1L))

  # 4. 7-class Gi* map & 3x3 bivariate map
  r_gs <- terra::rast(dem)
  terra::values(r_gs) <- ifelse(is.na(dem_v), NA_integer_, sample(1:7, H * W, replace = TRUE))
  m_gs <- biodiv_map_gstar(r_gs, relief = rel1)
  expect_true(biodiv_verify_map(m_gs)$pass)

  r_y <- terra::rast(sr); terra::values(r_y) <- sr_v * runif(H * W, 0.5, 1.5)
  m_biv <- biodiv_map_bivariate(sr, r_y, xlab = "SR", ylab = "PE", title = "SR vs PE", relief = rel1)
  expect_true(biodiv_verify_map(m_biv)$pass)

  # 5. Render PNG cleanly via grDevices::png (no errors!)
  tmp_png <- tempfile(fileext = ".png")
  on.exit(unlink(tmp_png), add = TRUE)
  grDevices::png(tmp_png, width = 600, height = 500, res = 100)
  print(m_cont$plot)
  grDevices::dev.off()
  expect_true(file.exists(tmp_png) && file.info(tmp_png)$size > 5000)

  # 6. Publication non-map plots
  df_rc <- data.frame(grp = rep(c("A", "B"), each = 25), val = c(rnorm(25, 10, 2), rnorm(25, 14, 2)))
  expect_s3_class(biodiv_plot_raincloud(df_rc, x = "grp", y = "val", hline = 12), "ggplot")
})

test_that("biodiv_relief 4-thread determinism matches 1-thread (maintainer/CI)", {
  skip_on_cran()
  H <- 40L; W <- 50L
  dem <- terra::rast(nrows = H, ncols = W, xmin = 22.0, xmax = 22.5, ymin = 36.7, ymax = 37.1, crs = "EPSG:4326")
  terra::values(dem) <- seq(100, 2000, length.out = H * W)
  rel1 <- suppressWarnings(biodiv_relief(dem, relief_style = "hypso_swiss", n_threads = 1L))
  rel4 <- suppressWarnings(biodiv_relief(dem, relief_style = "hypso_swiss", n_threads = 4L))
  expect_identical(rel1$rgb_raw, rel4$rgb_raw)
})
