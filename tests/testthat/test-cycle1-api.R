test_that("Cycle 1 API and dependency contracts are exact", {
  expected <- c(
    "biodiv_auto_figures",
    "biodiv_halo_labels",
    "biodiv_locator_inset",
    "biodiv_map_bioregions",
    "biodiv_map_bivariate",
    "biodiv_map_canape",
    "biodiv_map_categorical",
    "biodiv_map_connectivity",
    "biodiv_map_continuous",
    "biodiv_map_grid",
    "biodiv_map_gstar",
    "biodiv_palette",
    "biodiv_plot_beta",
    "biodiv_plot_elev_shift",
    "biodiv_plot_null",
    "biodiv_plot_prioritize",
    "biodiv_plot_raincloud",
    "biodiv_relief",
    "biodiv_verify_map",
    "fastrelief_has_openmp"
  )
  expect_identical(sort(getNamespaceExports("fastrelief")), expected)
  expect_type(fastrelief_has_openmp(), "logical")
  expect_length(fastrelief_has_openmp(), 1L)
  expect_false(is.na(fastrelief_has_openmp()))
  description <- utils::packageDescription("fastrelief")
  imports <- trimws(gsub("\\s*\\([^)]*\\)", "", strsplit(description$Imports, ",")[[1L]]))
  expect_false(any("fastbiodiv" %in% imports))
  expect_identical(description$License, "GPL-3")
})
