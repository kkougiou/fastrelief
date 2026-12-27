##============================================================================##
## Synthetic visual contract fixtures ----
##============================================================================##

test_that("halo labels preserve foreground coordinates and offset halo layers", {
  labels <- data.frame(
    x = c(10, 20),
    y = c(30, 40),
    label = c("Peak A", "Bay B"),
    size = c(2.5, 3.0),
    stringsAsFactors = FALSE
  )
  layers <- biodiv_halo_labels(
    labels,
    ext = c(xmin = 0, xmax = 30, ymin = 20, ymax = 50),
    halo_frac = 0.01
  )

  expect_length(layers, 17L)
  expect_true(all(vapply(layers, function(layer) inherits(layer, "Layer"), logical(1))))
  foreground <- layers[[17L]]$data
  expect_true(is.data.frame(foreground))
  expect_equal(foreground$x, labels$x)
  expect_equal(foreground$y, labels$y)
  built <- ggplot2::ggplot_build(ggplot2::ggplot() + layers)
  expect_equal(built$data[[17L]]$label, labels$label)
  expect_true(any(abs(layers[[1L]]$data$x - labels$x) > 0))
  expect_true(any(abs(layers[[5L]]$data$y - labels$y) > 0))
})

test_that("locator inset builds a panel for the requested context geometry", {
  context <- sf::st_as_sf(
    data.frame(id = 1L),
    geometry = sf::st_sfc(sf::st_polygon(list(rbind(
      c(0, 0), c(10, 0), c(10, 10), c(0, 10), c(0, 0)
    ))), crs = 4326)
  )
  inset <- biodiv_locator_inset(
    context_poly = context,
    focal_ext = c(xmin = 2, xmax = 5, ymin = 3, ymax = 7),
    focal_crs = 4326
  )

  expect_true(inherits(inset, "gtable"))
  panel_rows <- inset$layout[inset$layout$name == "panel", , drop = FALSE]
  expect_equal(nrow(panel_rows), 1L)
  expect_true(panel_rows$b >= panel_rows$t)
  expect_true(panel_rows$r >= panel_rows$l)
  expect_true(length(inset$widths) > 0L && length(inset$heights) > 0L)
})

test_that("categorical maps paint declared classes and preserve transparent cells", {
  raster <- terra::rast(
    nrows = 2L, ncols = 3L, xmin = 0, xmax = 3000, ymin = 0, ymax = 2000,
    crs = "EPSG:3035"
  )
  terra::values(raster) <- c(1, 2, 0, NA, 2, 1)
  map <- biodiv_map_categorical(
    raster,
    class_codes = c(1, 2),
    class_labels = c("Low", "High"),
    class_colours = c("#2166AC", "#B2182B"),
    title = "Synthetic classes"
  )
  audit <- biodiv_verify_map(map)

  expect_true(audit$pass)
  expect_equal(audit$dims, c(2L, 3L))
  expect_equal(audit$n_painted, 4L)
  expect_equal(audit$n_na_unpainted, 2L)
  expect_identical(map$composite$class_codes, c(1, 2))
  expect_true(inherits(map$composite$native, "nativeRaster"))
})

test_that("bioregion wrapper preserves class colours and painted-cell counts", {
  raster <- terra::rast(
    nrows = 2L, ncols = 3L, xmin = 0, xmax = 3000, ymin = 0, ymax = 2000,
    crs = "EPSG:3035"
  )
  terra::values(raster) <- c(1, 2, 2, NA, 1, 0)
  bioregions <- structure(
    list(
      raster = raster,
      k = 2L,
      bioregion_colors = c(North = "#1B4F72", South = "#D9822B")
    ),
    class = "biodiv_bioregions"
  )
  map <- biodiv_map_bioregions(bioregions, title = "Synthetic bioregions")
  audit <- biodiv_verify_map(map)

  expect_true(audit$pass)
  expect_equal(audit$n_painted, 4L)
  expect_identical(map$composite$class_codes, c(1, 2))
  expect_identical(map$composite$palette, c("#1B4F72", "#D9822B"))
})

test_that("beta plot filters metrics and preserves component labels", {
  beta_summary <- data.frame(
    metric = c("Brepl_TD", "Brich_TD", "Brepl_PD", "Brich_PD"),
    median = c(0.10, 0.02, 0.04, 0.01),
    stringsAsFactors = FALSE
  )
  plot <- biodiv_plot_beta(beta_summary, title = "Synthetic beta")

  expect_identical(plot$data$metric, beta_summary$metric)
  expect_identical(
    plot$data$dimension,
    c("Taxonomic (TBD)", "Taxonomic (TBD)", "Phylogenetic (PBD)", "Phylogenetic (PBD)")
  )
  expect_identical(
    as.character(plot$data$component),
    c("Replacement", "Richness difference", "Replacement", "Richness difference")
  )
  expect_identical(plot$data$lbl, c("0.10", "", "0.04", ""))
  expect_identical(attr(plot, "esmverse_meta")$function_name, "biodiv_plot_beta")

  # Duplicate rows without scenario MUST error; multi-scenario facets cleanly
  dup_beta <- rbind(beta_summary, beta_summary)
  expect_error(biodiv_plot_beta(dup_beta), "Duplicate beta rows")
  scen_beta <- rbind(
    cbind(beta_summary, scenario = "SSP245"),
    cbind(beta_summary, scenario = "SSP585")
  )
  p_scen <- biodiv_plot_beta(scen_beta)
  expect_true(inherits(p_scen$facet, "FacetWrap"))
  expect_no_error(ggplot2::ggplot_build(p_scen))
})

test_that("elevation-shift plot preserves both per-species dispersal series", {
  shift <- list(
    per_species = data.frame(
      Shift_MinDisp = c(-2, 0, 4),
      Shift_Uncon = c(-1, 1, 3)
    )
  )
  plot <- biodiv_plot_elev_shift(shift)

  expect_equal(nrow(plot$data), 6L)
  expect_identical(
    as.character(plot$data$.x),
    c(rep("Minimal dispersal", 3L), rep("Unconstrained dispersal", 3L))
  )
  expect_identical(plot$data$.y, c(-2, 0, 4, -1, 1, 3))
})

test_that("prioritisation plot consumes the documented synthetic curve schema", {
  curves <- data.frame(
    pct_protected = c(0, 30, 100),
    mean_prop = c(0, 0.50, 1),
    median_prop = c(0, 0.45, 1),
    min_prop = c(0, 0.25, 1),
    n_spp_ge_30pct = c(0L, 1L, 3L),
    stringsAsFactors = FALSE
  )
  priority <- structure(
    list(
      curves = curves,
      metadata = list(rule = "caz", phylogenetic = FALSE, n_species = 3L)
    ),
    class = "biodiv_priority"
  )
  plot <- biodiv_plot_prioritize(priority, target_pct = 30)

  expect_equal(plot$data$pct, rep(curves$pct_protected, 3L))
  expect_equal(
    plot$data$rep,
    c(100 * curves$mean_prop, 100 * curves$median_prop, 100 * curves$min_prop)
  )
  expect_identical(plot$labels$title, "")
  expect_identical(plot$labels$subtitle, "")
  labelled <- biodiv_plot_prioritize(priority, target_pct = 30,
                                     title = "Representation", subtitle = "CAZ")
  expect_identical(labelled$labels$title, "Representation")
  expect_identical(labelled$labels$subtitle, "CAZ")
})
