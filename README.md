# fastbiodiv <img src="man/figures/logo.png" align="right" height="138" alt="fastbiodiv hex logo" />

**Website:** [kkougiou.github.io/fastbiodiv](https://kkougiou.github.io/fastbiodiv/) · [Get started](https://kkougiou.github.io/fastbiodiv/articles/fastbiodiv.html) · [Reference](https://kkougiou.github.io/fastbiodiv/reference/index.html) · [Benchmarks](https://kkougiou.github.io/fastbiodiv/BENCHMARKS.html) · [ESM-verse Hub](https://kkougiou.github.io/esmverse/)

`fastbiodiv` provides `29` compiled C++17 / OpenMP functions for spatial macroecology, phylogenetic and functional diversity, CANAPE, beta and zeta diversity, bioregionalisation, hotspot transitions, landscape fragmentation, and protected-area coverage. It operates natively on 64-bit bit-packed range cubes (`esm_cube`), `terra::SpatRaster` objects, `sf` polygons, `ape::phylo` trees, and plain binary or continuous community matrices.

## Key Capabilities

- **Alpha, evolutionary & functional diversity:** binary and probabilistic richness, endemism, phylogenetic diversity/endemism (`biodiv_alpha()`, `biodiv_alpha_prob()`), evolutionary rates (`biodiv_evol_rates()`), and functional diversity/disparity (`biodiv_functional()`, `biodiv_disparity()`).
- **Null-tested endemism & assembly:** single-tree, `multiPhylo`, and probabilistic CANAPE (`biodiv_canape()`, `biodiv_canape_prob()`), phylogenetic and functional SES (`biodiv_ses_phylo()`, `biodiv_ses_functional()`), and SESAM probability ranking (`biodiv_sesam_prr()`).
- **Turnover, bioregions & landscape pattern:** spatial and temporal beta diversity (`biodiv_beta_spatial()`, `biodiv_beta_temporal()`), zeta decay (`biodiv_zeta()`), bioregions (`biodiv_bioregions()`), Getis-Ord `Gi*` hotspot transitions (`biodiv_gstar_transitions()`), fragmentation (`biodiv_fragmentation()`), and protected-area coverage (`biodiv_pa_coverage()`).

## Workflow Architecture

<a href="https://kkougiou.github.io/fastbiodiv/reference/figures/fastbiodiv_architecture.svg" target="_blank" rel="noopener" title="Open full-resolution vector schematic in a new tab">
<img src="man/figures/fastbiodiv_architecture.svg" class="esm-hero-diagram" alt="Six-stage workflow architecture of fastbiodiv 2.3.1 covering 64-bit range cubes and SESAM PRR assembly, binary and probabilistic alpha diversity and evolutionary rates, binary and multiPhylo and probabilistic CANAPE, phylogenetic and functional SES and disparity, beta and zeta diversity and bioregionalisation, and hotspots, Getis-Ord Gi* transitions, fragmentation, and planar polygon-intersection protected-area coverage" width="100%" />
</a>

## Installation

Install from R-universe (**R >= 4.4.0**; pre-built binaries avoid local compilation):

```r
install.packages("fastbiodiv", repos = c(
  "https://kkougiou.r-universe.dev", "https://cloud.r-project.org"
))
```

<details>
<summary>Alternative installation (GitHub source, platform tools, and release archives)</summary>

**GitHub source (once public):**

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github(
  "kkougiou/fastbiodiv@main",
  repos = "https://cloud.r-project.org",
  upgrade = "never"
)
```

**Source-build tools:** Windows requires Rtools matching your R version; macOS requires Xcode Command Line Tools and matching GNU Fortran (`gfortran`); Linux requires R development headers, `make`, a C++17 compiler, Fortran, and GDAL/GEOS/PROJ/UDUNITS libraries for `terra` and `sf`.

**Archived release tarball (`fastbiodiv 2.3.1`):** Download the `R CMD build` source archive from the [GitHub releases](https://github.com/kkougiou/fastbiodiv/releases) or Zenodo record, verify its checksum, install CRAN prerequisites first, and install locally:

```r
install.packages(c("Rcpp", "ape", "sf", "terra"), repos = "https://cloud.r-project.org")
install.packages("path/to/fastbiodiv_2.3.1.tar.gz", repos = NULL, type = "source")
```

</details>

## Minimal Example

Pack the 12-species simulated Crete Virtual Flora, run Curveball CANAPE, and map evolutionary endemism over 250 m relief (requires `esmverse` and `fastrelief`: `install.packages("esmverse", repos = c("https://kkougiou.r-universe.dev", "https://cloud.r-project.org"))`, or see the [full suite installation](https://kkougiou.github.io/esmverse/#installation); a self-contained quickstart requiring zero external datasets is in [Get started](https://kkougiou.github.io/fastbiodiv/articles/fastbiodiv.html)):

```r
library(fastbiodiv)
library(fastrelief)
library(esmverse)
library(terra)

env <- crete_load_env(include_relief = TRUE)
data("crete_community_probs", "crete_tree", "crete_boundary", package = "esmverse")

tmpl <- env$current[[1L]]
cur_prob <- do.call(c, lapply(seq_len(ncol(crete_community_probs$present)), function(j) {
  r <- rast(tmpl)
  vals <- rep(NA_real_, ncell(r))
  vals[crete_community_probs$cells] <- crete_community_probs$present[, j]
  values(r) <- vals
  names(r) <- colnames(crete_community_probs$present)[j]
  r
}))

cube <- biodiv_as_cube(
  cur_prob >= 0.25, valid_cells = crete_community_probs$cells,
  binary_policy = "strict_binary"
)
canape <- biodiv_canape(
  cube, tree = crete_tree, n_rand = 99L, burnin_trades = 6000L,
  thin_trades = 50L, n_chains = 4L, as_raster = TRUE, seed = 202L, n_threads = 1L
)
rel <- biodiv_relief(
  env$relief, relief_style = "hypso_swiss", sea_style = "coastal",
  z_factor = 3.2, shade_k = c(0.24, 0.92), local_relief_radius_m = 3000, n_threads = 1L
)
biodiv_map_canape(
  canape, relief = rel, boundary = crete_boundary, overlay_alpha = 0.66, n_threads = 1L
)$plot
```

<img src="man/figures/fastbiodiv_quickstart_preview.svg" alt="Swiss-style Imhof 250 m relief map of Crete showing binary CANAPE evolutionary endemism classes on the 12-species virtual flora, highlighting alpine neo-endemism on Lefka Ori, Mt. Psiloritis, and Mt. Dikti and western palaeo-, mixed-, and super-endemism" width="100%" />

*Crete CANAPE plate produced by `biodiv_map_canape()` above (simulated flora and phylogeny over 250 m topography derived from Copernicus WorldDEM™-90).*

## Ecosystem & Benchmarks

`fastbiodiv` builds upon and interoperates with the broader macroecological R ecosystem (including `canaper`, `phyloregion`, `phylospatial`, `nullcat`, `phyloraster`, `divraster`, `epm`, `ecospat`, `picante`, `FD`, `fundiversity`, `sfdep`, `spdep`, `SESraster`, `landscapemetrics`, `zetadiv`, and `exactextractr`) and is not intended to replace them. Use those dedicated packages directly whenever their interfaces or additional indices already fit your study.

Reproducible runtime, memory, and numerical agreement comparisons are documented in [BENCHMARKS.md](BENCHMARKS.md). Full software acknowledgements and primary methodological citations live in [REFERENCES.md](REFERENCES.md) and can be generated from any returned object via `esmverse::esmverse_cite()`.

## Documentation

- [Package website](https://kkougiou.github.io/fastbiodiv/) · [Get started](https://kkougiou.github.io/fastbiodiv/articles/fastbiodiv.html)
- [1. Alpha diversity, SESAM PRR, CANAPE, SES, and evolutionary rates](https://kkougiou.github.io/fastbiodiv/articles/01-alpha-diversity-and-canape.html)
- [2. Beta diversity, zeta decay, and bioregionalisation](https://kkougiou.github.io/fastbiodiv/articles/02-beta-zeta-and-bioregions.html)
- [3. Hotspots, Getis-Ord Gi* transitions, fragmentation, and protected areas](https://kkougiou.github.io/fastbiodiv/articles/03-hotspots-fragmentation-and-pas.html)
- [Function Reference](https://kkougiou.github.io/fastbiodiv/reference/index.html) · [Changelog](https://kkougiou.github.io/fastbiodiv/news/index.html) · [Benchmarks](https://kkougiou.github.io/fastbiodiv/BENCHMARKS.html) · [References](REFERENCES.md)

## Data Attribution & Licence

Example Crete topography loaded via `esmverse::crete_load_env()` uses modified Copernicus data; all species distributions, phylogenies, traits, climate projections, and reserve polygons in examples and articles are simulated teaching datasets.

produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.

The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90.

GPL-3 covers the package code. The Copernicus licence governs the elevation data and their derivatives. If you grant others the right to distribute the original or modified data or communicate them to the public, you must bind them to Article 6(a)–(d), including the applicable source and liability notices and the prohibition on implying official endorsement.

Licensed under **GNU GPL v3.0 only** (`GPL-3` / SPDX `GPL-3.0-only`). See `inst/COPYRIGHTS` for third-party notices.
