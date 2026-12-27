test_that("waterlines remain opt-in for relief and thematic maps", {
  for (renderer in list(
    biodiv_relief,
    biodiv_map_continuous,
    biodiv_map_categorical
  )) {
    expect_identical(formals(renderer)$waterlines, FALSE)
  }
})
