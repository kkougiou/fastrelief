test_that("biodiv_map_connectivity works duck-typed without fastbiodiv loaded across all layers & stretches", {
  r_tmpl <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:3035")
  set.seed(42)
  r_curr <- terra::setValues(r_tmpl, exp(runif(144, -8, -2)))  # small metric current ~1e-4..1e-1
  names(r_curr) <- "current"
  r_norm <- terra::setValues(r_tmpl, exp(rnorm(144, 0, 0.5)))  # ratio around 1
  names(r_norm) <- "norm_current"
  r_corr <- terra::setValues(r_tmpl, runif(144, 0, 1e5))       # large metric corridor cost
  names(r_corr) <- "corridor"
  r_dpc  <- terra::setValues(r_tmpl, runif(144, 0, 40))
  names(r_dpc) <- "dPC"
  r_res  <- terra::setValues(r_tmpl, runif(144, 1, 100))
  names(r_res) <- "resistance"
  r_dem  <- terra::setValues(r_tmpl, seq(200, 1800, length.out = 144))

  # Duck-typed biodiv_connectivity list (zero dependency on fastbiodiv being loaded!)
  duck_conn <- structure(
    list(
      dpc_raster = r_dpc,
      corridor   = list(raster = r_corr, lcp_xy = cbind(c(1500, 5500, 9500), c(1500, 5500, 9500))),
      current    = c(r_curr, r_norm),
      resistance = r_res
    ),
    class = "biodiv_connectivity"
  )

  # 1. Default auto selects current with positive-floor log10 stretch, zero baked title/subtitle
  m_cur <- biodiv_map_connectivity(duck_conn)
  expect_s3_class(m_cur, "biodiv_map")
  expect_identical(m_cur$family, "connectivity")
  expect_identical(m_cur$layer, "current")
  expect_identical(m_cur$stretch, "log10")
  expect_true(is.null(m_cur$plot$labels$title) || !nzchar(m_cur$plot$labels$title))
  expect_null(m_cur$plot$labels$subtitle)
  expect_identical(attr(m_cur, "esmverse_meta")$function_name, "biodiv_map_connectivity")

  # 2. norm_current uses log2_ratio symmetric diverging scale centred at 0 (= log2(1))
  m_nc <- biodiv_map_connectivity(duck_conn, layer = "norm_current")
  expect_identical(m_nc$layer, "norm_current")
  expect_identical(m_nc$stretch, "log2_ratio")
  expect_equal(m_nc$limits_used[1L], -m_nc$limits_used[2L], tolerance = 1e-12)
  expect_identical(m_nc$palette_used, rev(biodiv_palette("spectral_diverging", 256L)))

  # 3. corridor reverses sequential batlow palette (low cost = highlighted corridor)
  m_cor <- biodiv_map_connectivity(duck_conn, layer = "corridor")
  expect_identical(m_cor$layer, "corridor")
  expect_identical(m_cor$palette_used, rev(biodiv_palette("batlow", 256L)))

  # 4. dpc and resistance layers work with relief base
  rel <- biodiv_relief(r_dem)
  m_dpc <- biodiv_map_connectivity(duck_conn, layer = "dpc", relief = rel)
  m_res <- biodiv_map_connectivity(duck_conn, layer = "resistance", relief = rel)
  expect_s3_class(m_dpc, "biodiv_map")
  expect_s3_class(m_res, "biodiv_map")

  # 5. Missing $resistance in v1.0.0-style object raises clear error
  duck_old <- duck_conn; duck_old$resistance <- NULL
  expect_error(biodiv_map_connectivity(duck_old, layer = "resistance"), "no stored `\\$resistance`")

  # 6. Standalone SpatRaster works
  m_sr <- biodiv_map_connectivity(r_res, layer = "resistance")
  expect_s3_class(m_sr, "biodiv_map")
  expect_identical(m_sr$layer, "resistance")
})

test_that("biodiv_auto_figures preserves v1.0.0 dPC/corridor parity and adds circuit maps only when $current exists", {
  r_tmpl <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
  r_dpc  <- terra::setValues(r_tmpl, runif(100, 0, 50)); names(r_dpc) <- "dPC"
  r_corr <- terra::setValues(r_tmpl, runif(100, 0, 1000)); names(r_corr) <- "corridor"

  # v1.0.0-style connectivity (no $current)
  conn_v10 <- structure(
    list(patches = data.frame(patch_id = 1L, dPC = 50), dpc_raster = r_dpc,
         corridor = list(raster = r_corr)),
    class = "biodiv_connectivity"
  )
  d1 <- tempfile("af_v10_")
  af1 <- biodiv_auto_figures(out_dir = d1, connectivity = conn_v10, dpi = 72L)
  expect_identical(sort(names(af1$maps)), c("map_connectivity_dPC", "map_corridor"))

  # v1.1.0 connectivity with $current + norm_current
  r_cur <- terra::setValues(r_tmpl, runif(100, 0.01, 1)); names(r_cur) <- "current"
  r_nc  <- terra::setValues(r_tmpl, exp(rnorm(100, 0, 0.3))); names(r_nc) <- "norm_current"
  conn_v11 <- conn_v10
  conn_v11$current <- c(r_cur, r_nc)
  d2 <- tempfile("af_v11_")
  af2 <- biodiv_auto_figures(out_dir = d2, connectivity = conn_v11, dpi = 72L)
  expect_identical(
    sort(names(af2$maps)),
    c("map_connectivity_current", "map_connectivity_dPC", "map_connectivity_norm_current", "map_corridor")
  )
})

test_that("fastrelief and fastbiodiv have zero export-name collisions", {
  skip_if_not_installed("fastbiodiv")
  ov <- intersect(getNamespaceExports("fastrelief"), getNamespaceExports("fastbiodiv"))
  expect_length(ov, 0L)
})
