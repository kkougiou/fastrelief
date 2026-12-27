test_that("a single stretch controls native colours and original-unit ticks", {
  x <- terra::rast(nrow = 2, ncol = 3, vals = c(0, 1, 4, 9, 16, NA))
  v <- terra::values(x)
  m <- biodiv_map_continuous(x, transform = "sqrt", breaks = c(0, 1, 4, 9, 16),
                             overlay_alpha = 1, palette = c("black", "white"))
  expect_equal(m$scale$positions, (0:4) / 4)
  expect_equal(m$scale$breaks, c(0, 1, 4, 9, 16))
  expect_equal(m$composite$overlay_vals, as.numeric(v))
  expect_equal(terra::values(x), v)
  expect_true(m$scale$locked)
  page <- ggplot2::ggplotGrob(m$plot)
  footer <- page$grobs[[which(page$layout$name == "axis-b")]]
  expect_true("fastrelief-bar" %in% footer$layout$name)
  expect_true(biodiv_verify_map(m)$pass)
  a <- biodiv_map_continuous(x, transform = "pow", transform_param = 0.5,
                             overlay_alpha = 1, palette = c("black", "white"))
  expect_identical(a$composite$native, m$composite$native)
  expect_error(biodiv_map_continuous(-x, transform = "sqrt"), "negative")
  expect_error(biodiv_map_continuous(-x, transform = "pow", transform_param = 2), "negative")
  expect_error(biodiv_map_continuous(x, transform = "pow", transform_param = 0), "positive")
  expect_error(biodiv_map_continuous(x, transform = "signed_asinh", transform_param = Inf), "positive")
  expect_error(biodiv_map_continuous(x, transform = "sqrt", transform_param = 1), "parameter")
  for (type in c("signed_pow", "signed_asinh", "identity")) {
    q <- biodiv_map_continuous(x - 8, transform = type, breaks = c(-8, 0, 8))
    expect_equal(q$scale$positions, c(0, .5, 1))
    expect_equal(q$composite$limits, c(-8, 8))
  }
  expect_false(biodiv_map_continuous(x, frame_locked_colorbar = FALSE)$scale$locked)
})

test_that("no-analogue is a separate full-opacity display mask", {
  x <- terra::rast(nrow = 2, ncol = 3, vals = c(0, 1, 4, 9, 16, NA))
  mask <- terra::setValues(x, c(0, 1, 0, 0, NA, 1))
  expect_error(biodiv_map_continuous(x, no_analogue_mask = terra::shift(mask, dx = 1)), "grid")
  expect_error(biodiv_map_continuous(x, no_analogue_mask = mask * 2), "binary")
  m <- biodiv_map_continuous(x, no_analogue_mask = mask)
  expect_equal(m$composite$no_analogue, 2L)
  expect_identical(as.integer(m$composite$native)[2], -3158065L)
  expect_true(biodiv_verify_map(m)$pass)
  expect_true(is.na(m$composite$overlay_vals[6]))
})
