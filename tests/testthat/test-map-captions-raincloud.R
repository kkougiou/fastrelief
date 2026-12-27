test_that("raincloud layers preserve all y values and put density and points on opposite sides", {
  fixture <- data.frame(
    group = factor(rep(c("A", "B"), each = 20L), levels = c("B", "A")),
    value = c(seq(0.10, 0.90, length.out = 20L), seq(0.12, 0.91, length.out = 20L))
  )
  colours <- c(A = "#1B4F72", B = "#A84C39")
  plot <- biodiv_plot_raincloud(fixture, "group", "value", palette = colours)
  expect_null(plot$labels$title)
  expect_null(plot$labels$subtitle)
  expect_identical(plot$theme$plot.background$fill, "#FFFFFF")
  expect_s3_class(plot$layers[[1L]]$geom, "GeomHalfViolin")
  layers <- ggplot2::ggplot_build(plot)$data
  expect_length(layers, 3L)
  expect_true(all(layers[[1L]]$x > round(layers[[1L]]$x)))
  expect_true(all(layers[[3L]]$x < round(layers[[3L]]$x)))
  expect_identical(sort(layers[[3L]]$y), sort(fixture$value))
  expect_true(all(layers[[2L]]$fill == "#FFFFFF"))
  expect_setequal(layers[[2L]]$colour, unname(colours))
  expect_equal(sort(layers[[2L]]$middle), sort(tapply(fixture$value, fixture$group, stats::median)),
               ignore_attr = TRUE)
  grDevices::pdf(file = NULL)
  tryCatch(expect_no_error(ggplot2::ggplotGrob(plot)), finally = grDevices::dev.off())
  explicit <- biodiv_plot_raincloud(fixture, "group", "value", title = "Heading", subtitle = "Detail")
  expect_identical(explicit$labels$title, "Heading")
  expect_identical(explicit$labels$subtitle, "Detail")
  sparse <- biodiv_plot_raincloud(fixture[c(1:3, 21:23), ], "group", "value")
  expect_false(any(vapply(sparse$layers, function(layer) inherits(layer$geom, "GeomHalfViolin"),
                         logical(1))))
  expect_identical(nrow(ggplot2::ggplot_build(sparse)$data[[2L]]), 6L)
})

test_that("map wrappers and grids use caption-carried titles unless specified", {
  raster <- terra::rast(nrows = 2L, ncols = 4L, xmin = 22, xmax = 22.4, ymin = 36.8,
                        ymax = 37, crs = "EPSG:4326")
  terra::values(raster) <- c(1:5, 0, NA, 1)
  canape <- biodiv_map_canape(raster, waterlines = FALSE)
  gstar <- biodiv_map_gstar(raster, waterlines = FALSE)
  regions <- structure(list(raster = raster, k = 5L,
                            bioregion_colors = biodiv_palette("canape_okabe")),
                       class = "biodiv_bioregions")
  region <- biodiv_map_bioregions(regions, waterlines = FALSE)
  for (map in list(canape, gstar, region)) {
    expect_true(is.null(map$plot$labels$title) || identical(map$plot$labels$title, ""))
    expect_true(is.null(map$plot$labels$subtitle) || identical(map$plot$labels$subtitle, ""))
    expect_true(biodiv_verify_map(map)$pass)
  }
  explicit <- biodiv_map_canape(raster, title = "Heading", subtitle = "Detail", waterlines = FALSE)
  expect_identical(explicit$plot$labels$title, "Heading")
  expect_identical(explicit$plot$labels$subtitle, "Detail")
  skip_if_not_installed("patchwork")
  panels <- biodiv_map_grid(list(first = raster, second = raster), waterlines = FALSE)
  expect_true(all(vapply(seq_len(2), function(i) {
    is.null(panels[[i]]$labels$title) || identical(panels[[i]]$labels$title, "")
  }, logical(1))))
  named <- biodiv_map_grid(list(raster, raster), titles = c("First", "Second"), waterlines = FALSE)
  expect_identical(named[[1L]]$labels$title, "First")
  expect_identical(named[[2L]]$labels$title, "Second")
})
