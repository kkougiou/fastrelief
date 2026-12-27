test_that("strict thematic relief checks land independently of DEM missingness", {
  dem <- terra::rast(nrow = 8, ncol = 8, xmin = 0, xmax = 8000, ymin = 0, ymax = 8000,
                     crs = "EPSG:3035", vals = (1:64)^2)
  land <- terra::setValues(dem, rep(c(1, 1, 1, 1, 1, 0, 0, 0), 8))
  depth <- terra::ifel(land == 0, -100, NA)
  terra::units(depth) <- "m"
  gap <- dem
  gap[1] <- NA
  expect_error(biodiv_relief(gap, land_mask = land, strict = TRUE), "land")
  dem[8] <- NA
  original <- terra::values(dem)
  m <- biodiv_map_continuous(land, dem = dem, land_mask = land, strict = TRUE,
                             bathy_raster = depth)
  expect_identical(m$relief$relief_style, "gray_hillshade")
  expect_identical(m$relief$sea_style, "bathymetry")
  expect_false(m$relief$baked_waterlines)
  expect_true(biodiv_verify_map(m)$pass)
  expect_identical(terra::values(dem), original)
  expect_true(terra::compareGeom(m$relief$template, dem))
  rgb <- matrix(as.integer(m$relief$rgb_raw), 3)
  expect_equal(rgb[1, 1:5], rgb[3, 1:5])
  expect_false(rgb[1, 8] == rgb[3, 8])
  expect_error(biodiv_map_continuous(land, relief = biodiv_relief(dem), strict = TRUE), "rebuild")
  expect_error(biodiv_relief(dem, bathy = depth, bathy_raster = -depth), "both")
  expect_error(biodiv_relief(dem, bathy_raster = -depth), "positive")
  expect_error(biodiv_relief(dem, sea_style = "bathymetry"), "depth")
  terra::units(depth) <- "ft"
  expect_error(biodiv_relief(dem, bathy_raster = depth), "metre")
  terra::units(depth) <- "m"
  depth[8] <- NA
  expect_error(biodiv_relief(dem, land_mask = land, bathy_raster = depth, strict = TRUE), "coverage")
  marine <- terra::setValues(land, 1 - terra::values(land, mat = FALSE))
  marine[8] <- 0
  partial <- biodiv_relief(dem, land_mask = land, bathy_raster = depth, strict = TRUE,
                           bathy_support = marine, relief_style = "gray_hillshade")
  expect_equal(partial$provenance$missing_depth, 1)
  expect_equal(as.integer(partial$rgb_raw[22:24]), c(215, 227, 236))
  expect_error(biodiv_relief(dem, land_mask = land, bathy_raster = depth, strict = TRUE,
                             bathy_support = land), "support")
  expect_error(biodiv_relief(dem, land_mask = land, bathy_raster = depth, strict = TRUE,
                             bathy_support = 1 - land), "coverage")
  flat <- biodiv_relief(dem, land_mask = land, sea_style = "flat")
  expect_equal(as.integer(flat$rgb_raw[22:24]), c(215, 227, 236))
  expect_identical(biodiv_relief(dem, sea_style = "gradient")$sea_style, "gradient")
  baked <- biodiv_relief(dem, land_mask = land, waterlines = TRUE, waterline_km = 1)
  expect_true(baked$baked_waterlines)
  expect_error(biodiv_map_continuous(land, relief = baked, strict = TRUE), "waterlines")
  expect_true(biodiv_verify_map(biodiv_map_continuous(land))$pass)
  expect_error(biodiv_map_continuous(land, strict = TRUE), "Strict mode")
  expect_identical(m$relief$provenance$bathymetry, "esm_bathy_soft")
})
