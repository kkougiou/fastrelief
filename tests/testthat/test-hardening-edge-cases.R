##============================================================================##
## Land support and affine resampling ----
##============================================================================##

#' Build a square synthetic DEM with one-kilometre cells.
#' Heights are in metres and the default grid has a unique centre cell.
metric_grid <- function(values = 1:25, side = 5L) {
  terra::rast(
    nrows = side,
    ncols = side,
    xmin = 0,
    xmax = 1000 * side,
    ymin = 0,
    ymax = 1000 * side,
    crs = "EPSG:3035",
    vals = values
  )
}

test_that("excluded elevations cannot change the hillshade of any land cell", {
  # Only the centre changes. The other 24 cells determine the land stretch.
  land <- seq_len(25) != 13
  mask <- metric_grid(as.integer(land))
  missing <- metric_grid(replace(1:25, 13, NA_real_))
  high <- metric_grid(replace(1:25, 13, 1000))
  style <- "gray_hillshade"
  reference <- biodiv_relief(missing, land_mask = mask, relief_style = style, strict = TRUE)
  raised <- biodiv_relief(high, land_mask = mask, relief_style = style, strict = TRUE)
  channels <- rep(land, each = 3)
  expect_length(reference$rgb_raw[channels], 72)
  expect_identical(raised$rgb_raw[channels], reference$rgb_raw[channels])
  expect_identical(raised$rgb_raw, reference$rgb_raw)

  # An unmasked elevation must still contribute to neighbouring slopes.
  control <- biodiv_relief(high, relief_style = style)
  expect_identical(biodiv_relief(missing, relief_style = style)$rgb_raw, reference$rgb_raw)
  expect_false(identical(control$rgb_raw[channels], reference$rgb_raw[channels]))

  # A second coastline exercises NA mask cells and positive excluded heights.
  coast <- rep(c(1, 1, 1, 0, NA), 5)
  shore <- metric_grid(coast)
  coastal_dem <- metric_grid(replace(1:25, !coast %in% 1, 8848))
  shoreline <- metric_grid(replace(1:25, !coast %in% 1, NA_real_))
  thematic <- biodiv_map_continuous(shoreline, dem = coastal_dem, land_mask = shore, strict = TRUE)
  expected <- biodiv_relief(shoreline, relief_style = style)
  expect_identical(thematic$relief$rgb_raw, expected$rgb_raw)
  expect_true(biodiv_verify_map(thematic)$pass)
  expect_equal(terra::values(coastal_dem, mat = FALSE)[4], 8848)
})

test_that("affine alignment preserves signed infinities and paints only finite cells", {
  # Distinct resolutions force the native nearest-cell path. Each cell covers two rows.
  fine <- biodiv_relief(metric_grid(1:36, 6L))
  row <- c(NA_real_, NaN, Inf, -Inf, 0, 7)
  coarse <- terra::rast(
    nrows = 3,
    ncols = 6,
    extent = terra::ext(fine$template),
    crs = terra::crs(fine$template),
    vals = rep(row, 3)
  )
  expected <- rep(c(NaN, NaN, Inf, -Inf, 0, 7), 6)
  pixels <- list()
  for (threads in 1:2) {
    map <- biodiv_map_continuous(coarse, relief = fine, n_threads = threads)
    aligned <- map$composite$overlay_vals
    expect_identical(aligned, expected)
    expect_identical(is.nan(aligned), is.nan(expected))
    expect_equal(map$composite$n_painted, 12)
    expect_equal(map$composite$n_na_unpainted, 24)
    expect_true(biodiv_verify_map(map)$pass)
    pixels[[threads]] <- map$composite$native
  }
  expect_identical(pixels[[1]], pixels[[2]])
})

##============================================================================##

##============================================================================##
## Geographic and degenerate grids ----
##============================================================================##

test_that("southern grids retain their order west of Greenwich and across the date line", {
  # A longitude translation at fixed latitude leaves local grid distances unchanged.
  heights <- rep(c(NA_real_, -4000, 0, 8848), 4)
  bases <- list()
  for (west in c(-74, 178)) {
    grid <- terra::rast(
      nrows = 4,
      ncols = 4,
      xmin = west,
      xmax = west + 4,
      ymin = -22,
      ymax = -18,
      crs = "EPSG:4326",
      vals = heights
    )
    expect_warning(
      base <- biodiv_relief(grid),
      "Geographic .*spherical .*Project .*metric CRS"
    )
    mapped <- biodiv_map_continuous(grid, relief = base, scalebar = FALSE, north_arrow = FALSE)
    expect_true(biodiv_verify_map(mapped)$pass)
    expect_equal(mapped$composite$overlay_vals, heights)
    expect_identical(base$ext, as.vector(terra::ext(grid)))
    expect_true(terra::same.crs(base$template, grid))
    bases[[as.character(west)]] <- base
  }
  expect_identical(bases[["-74"]]$rgb_raw, bases[["178"]]$rgb_raw)
  expect_identical(bases[["-74"]]$coast_dist_m, bases[["178"]]$coast_dist_m)
  expect_equal(bases[["178"]]$coast_dist_m[1], 111320 * cos(18.5 * pi / 180))
})

test_that("strict thematic relief rejects altered extent or reference system", {
  dem <- metric_grid()
  mask <- metric_grid(rep(1, 25))
  other_crs <- metric_grid()
  terra::crs(other_crs) <- "EPSG:32719"
  for (other in list(terra::shift(dem, dx = 500), other_crs)) {
    expect_error(
      biodiv_map_continuous(other, dem = dem, land_mask = mask, strict = TRUE),
      "analytical grid"
    )
    expect_error(biodiv_relief(dem, land_mask = other), "land_mask must match")
  }
  expect_error(biodiv_relief(dem, n_threads = 0), "n_threads.*positive integer")
})

test_that("tiny flat grids distinguish zero, missing data and measured depth", {
  for (side in 1:2) {
    flat <- metric_grid(rep(0, side^2), side)
    relief <- biodiv_relief(flat, relief_style = "gray_hillshade")
    expect_length(relief$rgb_raw, 3 * side^2)
    expect_length(unique(relief$rgb_raw), 1)
    constant <- biodiv_map_continuous(flat, relief = relief, scalebar = FALSE, north_arrow = FALSE)
    expect_gt(diff(constant$scale$limits), 0)
    expect_equal(constant$composite$n_painted, side^2)
    expect_true(biodiv_verify_map(constant)$pass)

    # Missing thematic values leave the original relief pixels unpainted.
    sea <- metric_grid(rep(NA_real_, side^2), side)
    empty <- biodiv_map_continuous(sea, relief = relief, scalebar = FALSE, north_arrow = FALSE)
    expect_true(biodiv_verify_map(empty)$pass)
    expect_equal(empty$composite$n_painted, 0)
    expect_equal(empty$composite$n_na_unpainted, side^2)
  }

  # Negative depths are observations at sea, independent of land elevation.
  sea <- metric_grid(rep(NA_real_, 4), 2)
  depth <- metric_grid(c(-4000, -1800, -200, -40), 2)
  marine <- biodiv_relief(sea, bathy_raster = depth)
  expect_identical(marine$provenance$bathymetry, "esm_bathy_soft")
  expect_equal(marine$provenance$missing_depth, 0)
  expect_true(all(is.na(marine$coast_dist_m)))
  expect_false(identical(marine$rgb_raw[1:3], marine$rgb_raw[10:12]))
  expect_error(biodiv_relief(sea, bathy_raster = -depth), "non-positive depths")
})

##============================================================================##

##============================================================================##
## Sparse diagnostic plots and headless output ----
##============================================================================##

test_that("diagnostic plots retain only supported observations for sparse groups", {
  # One valid draw cannot support a density.
  summary <- data.frame(
    metric = "AUC",
    observed = 0.8,
    null_mean = 0.5,
    null_sd = NA_real_,
    p_value = NA_real_,
    p_direction = "upper"
  )
  result <- structure(
    list(summary = summary, null_dist = data.frame(AUC = c(0.5, NA_real_))),
    class = "esm_null_test"
  )
  null <- biodiv_plot_null(result)
  expect_false(any(vapply(null$layers, function(x) inherits(x$geom, "GeomDensity"), logical(1))))
  expect_no_error(ggplot2::ggplot_build(null))

  # A single taxonomic dimension must retain both beta components.
  beta <- data.frame(metric = c("Brepl_TD", "Brich_TD"), median = c(0.3, 0.2))
  expect_identical(biodiv_plot_beta(beta)$data$median, beta$median)
  shifts <- data.frame(Shift_MinDisp = c(-1, NA_real_), Shift_Uncon = c(NA_real_, 2))
  expect_identical(biodiv_plot_elev_shift(list(per_species = shifts))$data$.y, c(-1, 2))

  # A missing curve value must remain a gap, never a zero.
  curves <- data.frame(
    pct_protected = c(0, 50, 100),
    mean_prop = c(0, NA, 1),
    median_prop = c(0, 0.45, 1),
    min_prop = c(0, 0.2, 1)
  )
  priority <- structure(list(curves = curves), class = "biodiv_priority")
  expect_identical(biodiv_plot_prioritize(priority)$data$rep[1:3], c(0, NA, 100))

  # Non-syntactic column names and a singleton group must keep the actual point.
  sparse <- data.frame("site #" = "A", "shift (m)" = c(NA, 3, Inf), check.names = FALSE)
  rain <- biodiv_plot_raincloud(sparse, "site #", "shift (m)")
  expect_identical(rain$data$.y, 3)
  expect_false(any(vapply(rain$layers, function(x) inherits(x$geom, "GeomHalfViolin"), logical(1))))
  expect_error(biodiv_plot_raincloud(sparse[1, ], "site #", "shift (m)"), "No finite observations")
})

test_that("decimal commas and Greek paths survive headless PNG rendering", {
  # Exercise the actual bar labels without changing the process-wide numeric locale.
  previous <- options(OutDec = ",")
  on.exit(options(previous), add = TRUE)
  grid <- metric_grid((0:24) / 24)
  map <- biodiv_map_continuous(
    grid,
    breaks = c(0, 0.5, 1),
    legend_title = "Index",
    scalebar = FALSE,
    north_arrow = FALSE
  )
  expect_true(biodiv_verify_map(map)$pass)
  expect_identical(map$scale$breaks, c(0, 0.5, 1))
  page <- ggplot2::ggplotGrob(map$plot)
  footer <- page$grobs[[which(page$layout$name == "axis-b")]]
  bar <- footer$grobs[[which(footer$layout$name == "fastrelief-bar")]]$children[[1]]
  expect_identical(bar$children[[4]]$label, c("0,0", "0,5", "1,0"))

  # Use an isolated directory and check the PNG signature and closing chunk.
  folder <- tempfile("map \u03b4\u03bf\u03ba\u03b9\u03bc\u03ae_fastrelief ")
  expect_true(dir.create(folder))
  path <- file.path(folder, "index map.png")
  device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else grDevices::png
  device(path, width = 480, height = 560)
  tryCatch(grid::grid.draw(page), finally = grDevices::dev.off())
  bytes <- readBin(path, "raw", n = file.size(path))
  expect_gt(length(bytes), 1000)
  expect_identical(bytes[1:8], as.raw(c(137, 80, 78, 71, 13, 10, 26, 10)))
  expect_identical(rawToChar(bytes[length(bytes) - 7:4]), "IEND")
})

##============================================================================##
