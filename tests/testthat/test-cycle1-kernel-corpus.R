##============================================================================##
## Complete compiled-kernel corpus and thread identity ----
##============================================================================##
source(test_path("fixtures", "kernel-corpus.R"), local = TRUE)

test_that("the corpus covers every registered kernel and preserves 1T/2T identity", {
  registered <- sort(sub("^_fastrelief_", "",
    names(getDLLRegisteredRoutines(getLoadedDLLs()[["fastrelief"]])$.Call)))
  one <- cycle1_fastrelief_kernels(1L)
  two <- cycle1_fastrelief_kernels(2L)
  expect_identical(sort(names(one)), registered)
  expect_identical(one, two)
})

test_that("the complete corpus is bit-identical at 1T and 8T", {
  skip_on_cran()
  one <- cycle1_fastrelief_kernels(1L)
  eight <- cycle1_fastrelief_kernels(8L)
  expect_identical(one, eight)
})
