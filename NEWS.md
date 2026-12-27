# fastrelief 2.2.1

* Replaced the `sea_style = "bathymetry"` colour table with an original
  eight-stop ESM-verse soft shelf-to-basin ramp (`-4000` to `0 m`), and
  replaced the built-in `spectral_diverging`, `gstar_7class`, and `bathy_deep`
  colour stops with original ESM-verse palettes under GPL-3.0-only.
* Hardened `biodiv_verify_map()` to reject any `nativeRaster` pixel with
  `alpha != 255` and to validate `$source_raster` class and grid compatibility.
* Updated `biodiv_plot_beta()` to facet automatically by `scenario` when
  multiple scenarios are supplied and to reject duplicate rows per dimension
  and component.
* Updated `biodiv_plot_null()` to preserve supplied `status` and validated
  `p_direction` encodings (`"lower"`, `"upper"`, `"two.sided"`), avoid placing
  unlocated point-mass spikes when draws and `null_mean` are absent, and
  distinguish near-constant small-SD draws from exact `SD = 0`.
* Added optional `palette` overrides to `biodiv_map_canape()`,
  `biodiv_map_gstar()`, `biodiv_plot_beta()`, `biodiv_plot_elev_shift()`, and
  `biodiv_plot_prioritize()`, attached `esmverse_meta_v1` records to all
  diagnostic plotters and map constructors, added `xlsx_filename` (default
  `"esmverse_summary_tables.xlsx"`) to `biodiv_auto_figures()`, and required a
  verified relief base when `strict = TRUE`.
* Removed the unused `see` package from `Suggests`, updated `inst/COPYRIGHTS`
  and embedded SVG font declarations, added `REFERENCES.md`, and aligned
  vignette and gallery documentation with implemented defaults.

# fastrelief 2.2.0

* Thematic maps now use `gray_hillshade` with `waterlines = FALSE` by default,
  and bathymetric sea shading supports supplied depth rasters in metres.
* Continuous scales support `sqrt`, `pow`, `signed_pow`, and `signed_asinh`
  perceptual stretches with original-unit ticks, opaque `NOAN_GREY` no-analogue
  masks, and frame-locked colour bars aligned to within two pixels of the map
  panel on tested layouts.
* `biodiv_auto_figures()` remains exported for standalone multi-object
  CSV/XLSX/plot bundle workflows.

# fastrelief 2.1.1

* Updated citation metadata and package installation guidance.

# fastrelief 2.1.0

* Map and plot titles and subtitles are optional for caption-carried publication
  plates. Map grids retain panel tags and accept explicit panel titles.
* Raincloud plots place the half-density and individual observations on opposite
  sides of the boxplot, and retain individual observations and medians for
  sparse groups.

# fastrelief 2.0.0

* Updated `biodiv_plot_null()` for result objects from `fastnulls`, enforcing
  explicit 95% null reference interval labels and raw-draw strips when fewer
  than 10 null draws exist.

# fastrelief 1.1.0

* Added `biodiv_map_connectivity()` with layer-aware `log10` and `log2` scale
  stretches for circuit current density, normalised current, corridors, and
  patch importance.

# fastrelief 1.0.0

* Added programmatic pixel-integrity checks (`biodiv_verify_map()`) and
  single-pass C++17 `nativeRaster` compositing over reusable topographic relief.
