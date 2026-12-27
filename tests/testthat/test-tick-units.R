test_that("a labelled multiplier preserves the original scale and square-root positions", {
  x <- terra::rast(nrows = 2, ncols = 3, vals = c(0, 1:4 / 100, 1 / 6))
  map <- biodiv_map_continuous(x, transform = "sqrt", tick_exponent = -3, legend_title = "CWE")
  expect_identical(map$scale$tick_labels, c("0", "6.67", "26.67", "60", "106.67", "166.67"))
  expect_equal(map$scale$positions, (0:5) / 5)
  expect_equal(map$scale$breaks, ((0:5) / 5)^2 / 6)
  page <- ggplot2::ggplotGrob(map$plot)
  footer <- page$grobs[[which(page$layout$name == "axis-b")]]
  bar <- footer$grobs[[which(footer$layout$name == "fastrelief-bar")]]$children[[1]]
  expect_identical(bar$children[[4]]$label, map$scale$tick_labels)
  expect_match(bar$children[[5]]$label, "CWE (\u00d710\u207b\u00b3)", fixed = TRUE)
  expect_error(biodiv_map_continuous(x, tick_exponent = -2.5), "integer")
  expect_error(biodiv_map_continuous(x, breaks = c(0, 1e-8), tick_exponent = -4), "distinct")
})