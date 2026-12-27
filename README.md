# fastrelief <img src="man/figures/logo.png" align="right" height="138" alt="fastrelief hex logo" />

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25688049.svg)](https://doi.org/10.5281/zenodo.25688049)

**Website:** [kkougiou.github.io/fastrelief](https://kkougiou.github.io/fastrelief/) · [Get started](https://kkougiou.github.io/fastrelief/articles/fastrelief.html) · [Reference](https://kkougiou.github.io/fastrelief/reference/index.html) · [Palette & Relief Gallery](https://kkougiou.github.io/fastrelief/articles/01-visual-palette-and-relief-gallery.html) · [ESM-verse Hub](https://kkougiou.github.io/esmverse/)

`fastrelief` is a convenience cartography and diagnostic-plotting package for Imhof-style topographic relief, raster-draped biodiversity maps, and white-canvas ecological diagnostics in R. Built on `terra`, `sf`, `ggplot2`, `ggspatial`, `patchwork`, and `ragg`, it combines a compiled C++17 / OpenMP relief compositor with frame-locked colour bars, haloed place labels, locator insets, and automated pixel verification (`20` exported functions).

## Key Capabilities

- **Topographic relief & raster draping:** reusable multi-light Horn/Imhof relief and coastal sea shading (`biodiv_relief()`) with unpainted `NA` transparency preservation.
- **Biodiversity & conservation maps:** continuous, categorical, and 3x3 bivariate maps (`biodiv_map_continuous()`, `biodiv_map_categorical()`, `biodiv_map_bivariate()`), plus specialized wrappers for CANAPE, Getis-Ord `Gi*`, bioregions, and connectivity.
- **Flexible palettes & diagnostics:** seven built-in palettes (`biodiv_palette()`, alongside arbitrary user hex vectors or `hcl.colors()` / `MetBrewer` ramps), white-canvas diagnostic plots (`biodiv_plot_*()`), multi-panel grids (`biodiv_map_grid()`), and map verification (`biodiv_verify_map()`).

## Workflow Architecture

<a href="https://kkougiou.github.io/fastrelief/reference/figures/fastrelief_architecture.svg" target="_blank" rel="noopener" title="Open full-resolution vector schematic in a new tab">
<img src="man/figures/fastrelief_architecture.svg" class="esm-hero-diagram" alt="Six-stage workflow architecture of fastrelief 2.2.1 covering reusable topographic relief and sea shading, perceptual palettes and scale stretches, core continuous and categorical and bivariate spatial maps, ESM-verse map wrappers, halo labels and locator insets and batch export, and white-canvas diagnostic plots with pixel-integrity QA" width="100%" />
</a>

## Installation

Install from R-universe (**R >= 4.4.0**; pre-built binaries avoid local compilation):

```r
install.packages("fastrelief", repos = c(
  "https://kkougiou.r-universe.dev", "https://cloud.r-project.org"
))
```

<details>
<summary>Alternative installation (GitHub source, platform tools, and release archives)</summary>

**GitHub source (once public):**

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github(
  "kkougiou/fastrelief@main",
  repos = "https://cloud.r-project.org",
  upgrade = "never"
)
```

**Source-build tools:** Windows requires Rtools matching your R version; macOS requires Xcode Command Line Tools and matching GNU Fortran (`gfortran`); Linux requires R development headers, `make`, a C++17 compiler, Fortran, GDAL/GEOS/PROJ/UDUNITS libraries, and FreeType/Fontconfig/HarfBuzz/FriBidi/PNG/JPEG/TIFF/WebP headers for `ragg`.

**Archived release tarball (`fastrelief 2.2.1`):** Download the `R CMD build` source archive from the [GitHub releases](https://github.com/kkougiou/fastrelief/releases) or Zenodo record, verify its checksum, install CRAN prerequisites first, and install locally:

```r
install.packages(c("Rcpp", "ggplot2", "ggspatial", "gtable", "sf", "terra"), repos = "https://cloud.r-project.org")
install.packages("path/to/fastrelief_2.2.1.tar.gz", repos = NULL, type = "source")
```

</details>

## Minimal Example

Compute a reusable 250 m relief base for Crete, drape the simulated teaching temperature raster from `esmverse`, and verify pixel integrity (requires `esmverse`: `install.packages("esmverse", repos = c("https://kkougiou.r-universe.dev", "https://cloud.r-project.org"))`, or see the [full suite installation](https://kkougiou.github.io/esmverse/#installation); a standalone synthetic-terrain example with zero external datasets is in [Get started](https://kkougiou.github.io/fastrelief/articles/fastrelief.html)):

```r
library(fastrelief)
library(esmverse)

env <- crete_load_env(include_relief = TRUE)
data("crete_boundary", package = "esmverse")

rel_crete <- biodiv_relief(
  env$relief, relief_style = "hypso_swiss", sea_style = "coastal",
  z_factor = 3.2, shade_k = c(0.24, 0.92),
  local_relief_radius_m = 3000, n_threads = 1L
)

crete_places <- data.frame(
  x = c(501000, 579000, 643000, 570000, 560000),
  y = c(3910000, 3897000, 3889000, 3944000, 3856000),
  label = c("Lefka Ori", "Mt. Psiloritis", "Mt. Dikti", "Cretan Sea", "Libyan Sea"),
  fontface = c("bold", "bold", "bold", "italic", "italic"),
  colour = c("#111827", "#111827", "#111827", "#24476B", "#24476B"),
  size = c(3.2, 3.2, 3.2, 2.9, 2.9)
)

mp <- biodiv_map_continuous(
  env$current[["temp"]],
  relief = rel_crete, boundary = crete_boundary,
  place_labels = crete_places,
  palette = rev(biodiv_palette("spectral_diverging", 100L)),
  limits = c(4, 20), breaks = c(4, 8, 12, 16, 20),
  overlay_alpha = 0.66, legend_title = "Mean annual temperature (deg C)",
  scalebar = TRUE, north_arrow = TRUE, furniture_loc = "bl", n_threads = 1L
)
mp$plot
biodiv_verify_map(mp)$pass
#> [1] TRUE
```

<img src="man/figures/fastrelief_quickstart_preview.svg" alt="Swiss-style Imhof 250 m relief map of Crete draped with a cool-to-warm spectral mean annual temperature surface, haloed mountain and sea labels, calibrated 25 km scalebar and north arrow, and a frame-locked bottom colour bar" width="100%" />

*Crete relief plate produced by `mp$plot` above (simulated temperature surface over DEM-derived coastline and 250 m topography derived from Copernicus WorldDEM™-90).*

## Ecosystem & Interoperability

`fastrelief` complements general-purpose spatial mapping packages such as `ggplot2`, `tidyterra`, `tmap`, and `rayshader`, and is not intended to replace them. Every map constructor returns a standard `ggplot2` object inside `$plot` (and `biodiv_map_grid()` returns a `patchwork` object) that can be styled or extended normally.

Full cartographic, palette, and software acknowledgements are documented in [REFERENCES.md](REFERENCES.md) and can be retrieved directly from map objects via `esmverse::esmverse_cite()`.

## Documentation

- [Package website](https://kkougiou.github.io/fastrelief/) · [Get started](https://kkougiou.github.io/fastrelief/articles/fastrelief.html)
- [1. Visual palette, relief, and map gallery](https://kkougiou.github.io/fastrelief/articles/01-visual-palette-and-relief-gallery.html)
- [2. Diagnostic plots, batch export, and cartographic QA](https://kkougiou.github.io/fastrelief/articles/02-diagnostic-plots-and-qa.html)
- [Function Reference](https://kkougiou.github.io/fastrelief/reference/index.html) · [Changelog](https://kkougiou.github.io/fastrelief/news/index.html) · [References](REFERENCES.md)

## Data Attribution & Licence

Crete example elevation surfaces loaded via `esmverse::crete_load_env()` use modified Copernicus data; all climate surfaces, species data, phylogenies, reserve polygons, and illustrative offshore depths in examples and articles are simulated teaching datasets.

produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.

The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90.

GPL-3 covers the package code. The Copernicus licence governs the elevation data and their derivatives. If you grant others the right to distribute the original or modified data or communicate them to the public, you must bind them to Article 6(a)–(d), including the applicable source and liability notices and the prohibition on implying official endorsement.

Licensed under **GNU GPL v3.0 only** (`GPL-3` / SPDX `GPL-3.0-only`). See `inst/COPYRIGHTS` for third-party notices.
