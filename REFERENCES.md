# Methodological and Software References (`fastrelief`)

This index maps every exported function and algorithm in `fastrelief` to its
primary methodological sources, runtime software dependencies, and prior-art
conventions. Cite the primary methods and upstream R packages used in your
workflow directly.

## 1. Relief, Distance Transforms & Native Compositing

- **`biodiv_relief()`** (5-light multidirectional Horn hillshade across 4
  azimuths `315`, `270`, `0`, and `225` deg; single-light `terra::shade()`
  `gray_hillshade`; dual land-only summed-area local relief; 2D squared
  Euclidean coast-distance transform; locally chosen Imhof-style hypsometric
  stops and original ESM-verse soft/deep bathymetry):
  - Crow, F. C. (1984). Summed-area tables for texture mapping. *ACM SIGGRAPH
    Computer Graphics*, 18(3), 207-212. https://doi.org/10.1145/964965.808600
  - Felzenszwalb, P. F., & Huttenlocher, D. P. (2012). Distance transforms of
    sampled functions. *Theory of Computing*, 8(1), 415-428.
    https://doi.org/10.4086/toc.2012.v008a019
  - Horn, B. K. P. (1981). Hill shading and the reflectance map. *Proceedings of
    the IEEE*, 69(1), 14-47. https://doi.org/10.1109/PROC.1981.11918
  - Imhof, E. (1982). *Cartographic Relief Presentation*. Walter de Gruyter.
    https://doi.org/10.1515/9783110844016
  - Hijmans, R. J., Brown, A., Barbosa, A. M., Cordano, E., Dyba, K., &
    Sumner, M. D. (2026). *terra: Spatial Data Analysis*. R package version
    1.9-67. https://doi.org/10.32614/CRAN.package.terra
  - Eddelbuettel, D., & François, R. (2011). Rcpp: Seamless R and C++
    integration. *Journal of Statistical Software*, 40(8), 1-18.
    https://doi.org/10.18637/jss.v040.i08
  - Eddelbuettel, D., & Balamuta, J. J. (2018). Extending R with C++: A brief
    introduction to Rcpp. *The American Statistician*, 72(1), 28-36.
    https://doi.org/10.1080/00031305.2017.1375990
- **`biodiv_composite_native()`, `biodiv_verify_map()`, `fastrelief_has_openmp()`**:
  - Porter, T., & Duff, T. (1984). Compositing digital images. *ACM SIGGRAPH
    Computer Graphics*, 18(3), 253-259. https://doi.org/10.1145/964965.808606

## 2. Built-in Palettes (`biodiv_palette()`)

- **`"batlow"`** (base R `grDevices::hcl.colors(..., palette = "Batlow")` HCL
  approximation):
  - Crameri, F., Shephard, G. E., & Heron, P. J. (2020). The misuse of colour in
    science communication. *Nature Communications*, 11(1), 5444.
    https://doi.org/10.1038/s41467-020-19160-7
- **`"canape_okabe"`** (three category colours matching Okabe & Ito 2008 and
  `canaper`, plus two local substitutions `#507FFF` and `#D9D9D9`):
  - Okabe, M., & Ito, K. (2008). Color universal design (CUD): how to make
    figures and presentations that are friendly to colorblind people. J*FLY Data
    Depository for Drosophila Researchers.
  - Nitta, J. H., Laffan, S. W., Mishler, B. D., & Iwasaki, W. (2023). canaper:
    Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
    e06638. https://doi.org/10.1111/ecog.06638
- **`"bivariate_3x3"`** (Stevens 2015 colour-cube convention and `DkBlue` keyed
  stops as distributed in `biscale` GPL-3 and `pals` MIT):
  - Stevens, J. (2015). Bivariate choropleth maps: a how-to guide.
  - Prener, C., Grossenbacher, T., & Zehr, A. (2025). *biscale: Tools and
    Palettes for Bivariate Thematic Mapping*. R package version 1.1.0.
    https://doi.org/10.32614/CRAN.package.biscale
  - Wright, K. (2025). *pals: Color Palettes, Colormaps, and Tools to Evaluate
    Them*. R package version 1.10. https://doi.org/10.32614/CRAN.package.pals
- **`"spectral_diverging"`, `"gstar_7class"`, `"hypso_swiss"`, `"bathy_deep"`**:
  - Original ESM-verse palettes authored for `fastrelief` (GPL-3.0-only).
- **Custom palette interoperability shown in documentation**:
  - Mills, B. R. (2022). *MetBrewer* (R package version 0.2.0). CRAN.
    https://doi.org/10.32614/CRAN.package.MetBrewer

## 3. Core Map Constructors, Labels, Insets & Multi-Panel Grids

- **`biodiv_map_continuous()`, `biodiv_map_categorical()`, `biodiv_map_bivariate()`,
  `biodiv_locator_inset()`, `biodiv_map_grid()`**:
  - Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
    Springer International Publishing. https://doi.org/10.1007/978-3-319-24277-4
  - Pebesma, E. (2018). Simple Features for R: Standardized support for spatial
    vector data. *The R Journal*, 10(1), 439-446.
    https://doi.org/10.32614/RJ-2018-009
  - Pebesma, E., & Bivand, R. (2023). *Spatial Data Science: With Applications
    in R*. Chapman and Hall/CRC. https://doi.org/10.1201/9780429459016
  - Dunnington, D. (2025). *ggspatial: Spatial Data Framework for ggplot2*. R
    package version 1.1.10. https://doi.org/10.32614/CRAN.package.ggspatial
  - Pedersen, T. L. (2025). *patchwork: The Composer of Plots*. R package
    version 1.3.2. https://doi.org/10.32614/CRAN.package.patchwork
- **`biodiv_halo_labels()`** (16-angle circular text halo + foreground layer):
  - Imhof, E. (1975). Positioning names on maps. *The American Cartographer*,
    2(2), 128-144. https://doi.org/10.1559/152304075784313304
  - Yu, G. (2026). *shadowtext: Shadow Text for Base Graphics, 'grid' and
    'ggplot2'*. R package version 0.2.0.
    https://doi.org/10.32614/CRAN.package.shadowtext

## 4. Specialized ESM-verse Map Wrappers

- **`biodiv_map_canape()`**:
  - Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan,
    S. W., & Miller, J. T. (2014). Phylogenetic measures of biodiversity and
    neo- and paleo-endemism in Australian *Acacia*. *Nature Communications*,
    5(1), 4473. https://doi.org/10.1038/ncomms5473
  - Nitta, J. H., Laffan, S. W., Mishler, B. D., & Iwasaki, W. (2023). canaper:
    Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
    e06638. https://doi.org/10.1111/ecog.06638
- **`biodiv_map_gstar()`**:
  - Ord, J. K., & Getis, A. (1995). Local spatial autocorrelation statistics:
    distributional issues and an application. *Geographical Analysis*, 27(4),
    286-306. https://doi.org/10.1111/j.1538-4632.1995.tb00912.x
- **`biodiv_map_bioregions()`** (`fastbiodiv`'s 3D PCoA RGB colours, distinct
  from `phyloregion`'s 2D NMDS HCL colouring):
  - Kreft, H., & Jetz, W. (2010). A framework for delineating biogeographical
    regions based on species distributions. *Journal of Biogeography*, 37(11),
    2029-2053. https://doi.org/10.1111/j.1365-2699.2010.02375.x
  - Daru, B. H., Karunarathne, P., & Schliep, K. (2020). phyloregion: R package
    for biogeographical regionalization and macroecology. *Methods in Ecology
    and Evolution*, 11(11), 1483-1491.
    https://doi.org/10.1111/2041-210X.13478
- **`biodiv_map_connectivity()`**:
  - McRae, B. H., Dickson, B. G., Keitt, T. H., & Shah, V. B. (2008). Using
    circuit theory to model connectivity in ecology, evolution, and
    conservation. *Ecology*, 89(10), 2712-2724.
    https://doi.org/10.1890/07-1861.1
  - Landau, V., Shah, V., Anantharaman, R., & Hall, K. (2021).
    Omniscape.jl: Software to compute omnidirectional landscape connectivity.
    *Journal of Open Source Software*, 6(57), 2829.
    https://doi.org/10.21105/joss.02829

## 5. Diagnostic Plotters & Batch Export

- **`biodiv_plot_raincloud()`**:
  - Allen, M., Poggiali, D., Whitaker, K., Marshall, T. R., van Langen, J., &
    Kievit, R. A. (2021). Raincloud plots: a multi-platform tool for robust data
    visualization. *Wellcome Open Research*, 4, 63.
    https://doi.org/10.12688/wellcomeopenres.15191.2
  - Tiedemann, F. (2022). *gghalves: Compose Half-Half Plots Using Your
    Favourite Geoms*. R package version 0.1.4.
    https://doi.org/10.32614/CRAN.package.gghalves
- **`biodiv_plot_beta()`** (stacked replacement vs. richness-difference
  components):
  - Carvalho, J. C., Cardoso, P., & Gomes, P. (2012). Determining the relative
    roles of species replacement and species richness differences in generating
    beta-diversity patterns. *Global Ecology and Biogeography*, 21(7), 760-771.
    https://doi.org/10.1111/j.1466-8238.2011.00694.x
  - Podani, J., & Schmera, D. (2011). A new conceptual and methodological
    framework for exploring and explaining pattern in presence-absence data.
    *Oikos*, 120(11), 1625-1638.
    https://doi.org/10.1111/j.1600-0706.2011.19451.x
- **`biodiv_plot_elev_shift()`** (raincloud display; ecological motivation for
  `fastbiodiv::biodiv_gradient_shift()`):
  - Allen, M., Poggiali, D., Whitaker, K., Marshall, T. R., van Langen, J., &
    Kievit, R. A. (2021). Raincloud plots: a multi-platform tool for robust data
    visualization. *Wellcome Open Research*, 4, 63.
    https://doi.org/10.12688/wellcomeopenres.15191.2
  - Lenoir, J., Gégout, J. C., Marquet, P. A., de Ruffray, P., & Brisse, H.
    (2008). A significant upward shift in plant species optimum elevation during
    the 20th century. *Science*, 320(5884), 1768-1771.
    https://doi.org/10.1126/science.1156831
- **`biodiv_plot_prioritize()`**:
  - Moilanen, A., Franco, A. M. A., Early, R. I., Fox, R., Wintle, B., &
    Thomas, C. D. (2005). Prioritizing multiple-use landscapes for conservation:
    methods for large multi-species planning problems. *Proceedings of the Royal
    Society B: Biological Sciences*, 272(1575), 1885-1891.
    https://doi.org/10.1098/rspb.2005.3164
- **`biodiv_plot_null()`**:
  - Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis* (2nd ed.).
    Springer International Publishing. https://doi.org/10.1007/978-3-319-24277-4
  - Primary null-model citations follow the upstream `fastesm`, `fastnulls`, or
    `fastbiodiv` producer object passed to `biodiv_plot_null()`.
- **`biodiv_auto_figures()` & Graphics Export (`ragg`, `openxlsx`)**:
  - Pedersen, T. L., & Shemanarev, M. (2026). *ragg: Graphic Devices Based on
    AGG*. R package version 1.6.0. https://doi.org/10.32614/CRAN.package.ragg
  - Schauberger, P., & Walker, A. (2026). *openxlsx: Read, Write and Edit xlsx
    Files*. R package version 4.2.9.
    https://doi.org/10.32614/CRAN.package.openxlsx

## 6. Complementary Mapping Suites Cited in Documentation

- Hernangómez, D. (2023). Using the tidyverse with terra objects: the tidyterra
  package. *Journal of Open Source Software*, 8(91), 5751.
  https://doi.org/10.21105/joss.05751
- Morgan-Wall, T. (2026). *rayshader: Create Maps and Visualize Data in 2D and
  3D*. R package version 0.41.2. https://doi.org/10.32614/CRAN.package.rayshader
- Tennekes, M. (2018). tmap: Thematic maps in R. *Journal of Statistical
  Software*, 84(6), 1-39. https://doi.org/10.18637/jss.v084.i06
