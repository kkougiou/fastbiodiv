# fastbiodiv 2.3.1

* Replaced the vignette spectral colour ramp in `vignettes/fastbiodiv.Rmd`
  with original ESM-verse GPL-3 colour stops, documented the modified
  CANAPE category palette substitutions (`#507FFF` and `#D9D9D9`), credited
  adapted `MetBrewer::Hokusai1` website stops, and updated `inst/COPYRIGHTS`
  with exact embedded webfont records and Copernicus WorldDEM(TM)-90 credits.
* Clarified methodological scope and estimator conventions across function
  help, README, and `REFERENCES.md`: inclusive add-one `(k + 1) / (n + 1)`
  Monte Carlo tail proportions in CANAPE (distinct from `canaper`'s strict
  tail fraction), fixed-orientation planar tiling in `site_groups`, positive
  empirical-quantile strata with a separate structural zero in
  `biodiv_canape_prob()`, out-degree polytomy weighting in `biodiv_evol_rates()`,
  simple random subsampling and frequency-prototype reassignment in
  `biodiv_bioregions()`, square-cell `COHESION` parity, zero-variance `Gi*`
  fallback, positive tie-free SESAM PRR scope, complete-row `NA` policy in
  `biodiv_alpha_prob()`, equal-weight raw-dissimilarity `RaoQ`, local-swap
  margins without autocorrelation guarantees, hard rejection of swap-weight
  matrices, and projected planar areas in `biodiv_pa_coverage()`.
* Attached deterministic `esmverse_meta_v1` metadata to `biodiv_fragmentation()`,
  `biodiv_pairwise_beta()`, `biodiv_gstar()`, `biodiv_gstar_transitions()`,
  `biodiv_gstar_consensus()`, `biodiv_pa_coverage()`, `biodiv_bioregions()`,
  `biodiv_beta_spatial()`, `biodiv_functional()`, `biodiv_zeta()`,
  `biodiv_endemism_weighted_change()`, and `SpatRaster` outputs of
  `biodiv_sesam_prr()` for accurate `esmverse::esmverse_cite()` routing, and
  removed retired conservation entries from `REFERENCES.md`.

# fastbiodiv 2.3.0

* `biodiv_bioregions(select_linkage = TRUE)` now names `$linkage_scores` using
  canonical `stats::hclust` method identifiers (`"average"`, `"single"`,
  `"complete"`, `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"`,
  `"centroid"`), preserving evaluation order, numerical scores, and
  tie-breaking.
* `biodiv_bioregions(chaining_guard = TRUE)` reports dominant clusters
  and compares linkage methods to help diagnose chaining.
* CANAPE scales Curveball trades with the number of presences (`n_ones`).

# fastbiodiv 2.2.0

- Binary range cubes and CANAPE subset active sites and species directly in the packed representation.
- Functional standardised effects stream packed null draws from one continuous randomisation run. The default uses compensated summation. Set `exact_two_pass = TRUE` to replay the draws with the historical calculation order.

# fastbiodiv 2.1.1

- Updated package citation and attribution metadata.

# fastbiodiv 2.1.0

- Added a little-endian packed format for binary ranges, retaining spatial support and site–species eligibility.
- Moved functional Gower distances into compiled code. The optional standard Gower mode supports ordered and asymmetric binary traits.

# fastbiodiv 2.0.0

- Community null models and conservation planning tools are provided by `fastnulls` and `fastcons`, respectively. Diversity, endemism and compositional turnover remain in `fastbiodiv`.

# fastbiodiv 1.1.0

- Added suitability-to-resistance conversion, circuit connectivity and moving-window current estimates. These tools moved to `fastcons` in the next major release.

# fastbiodiv 1.0.0

- Added posterior-tree CANAPE and standardised effect sizes, spatially stratified nulls and standardised recorded metadata for biodiversity results.
