test_that("paired terciles use both finite inputs and protect insets at draw time", {
  x <- terra::rast(nrow = 10, ncol = 10, xmin = 20, xmax = 30, ymin = 35, ymax = 42,
                   vals = c(rep(NA, 40), rep(1:3, 3), 1000, rep(NA, 50)))
  y <- terra::setValues(x, c(rep(NA, 40), rep(1:3, each = 3), NA, rep(NA, 50)))
  expect_error(biodiv_map_bivariate(x, terra::shift(y, dx = 1)), "grid")
  expect_error(biodiv_map_bivariate(x * 0, y), "terciles")
  m <- biodiv_map_bivariate(x, y, "CWE", "PE", legend_loc = "bl", furniture_loc = "bl",
                            locator_inset = grid::rectGrob(), locator_loc = "tr")
  expect_equal(m$composite$overlay_vals[41:49], 1:9)
  expect_true(is.na(m$composite$overlay_vals[50]))
  expect_equal(m$classification$n, 9L)
  expect_equal(m$classification$x, as.numeric(stats::quantile(rep(1:3, 3), (0:3)/3)))
  expect_identical(m$classification$axes, c("CWE", "PE"))
  expect_identical(unname(m$classification$palette), m$composite$palette)
  f <- attr(m$plot, "relief_furniture")
  expect_false(f$corner %in% c("bl", "tr"))
  expect_equal(f$segments, 4L)
  expect_lt(abs(f$verified_m - f$target_m), 1)
  expect_true(is.finite(f$rotation))
  late <- m$plot + ggplot2::annotate("segment", x = 20, xend = 30, y = 35, yend = 42, colour = "red")
  g <- ggplot2::ggplotGrob(late)
  order <- g$grobs[[which(g$layout$name == "panel")]]$childrenOrder
  expect_true(any(grepl("fastrelief-bivariate", order)))
  expect_true(any(grepl("fastrelief-locator", order)))
  expect_true(all(which(grepl("fastrelief-(bivariate|locator)", order)) > max(grep("segments", order))))
  expect_error(biodiv_map_bivariate(x, y, legend_loc = "tl", locator_loc = "tl",
                                    locator_inset = grid::rectGrob()), "corner")
  expect_true(biodiv_verify_map(biodiv_map_canape(y))$pass)
})
