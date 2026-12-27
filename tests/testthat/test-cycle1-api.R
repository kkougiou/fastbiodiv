test_that("The biodiversity API and dependency contracts are exact", {
  expected <- c(
    "biodiv_alpha",
    "biodiv_alpha_prob",
    "biodiv_as_bitmat",
    "biodiv_as_cube",
    "biodiv_beta_disparity",
    "biodiv_beta_spatial",
    "biodiv_beta_temporal",
    "biodiv_bioregions",
    "biodiv_bitmat_to_matrix",
    "biodiv_canape",
    "biodiv_canape_convergence",
    "biodiv_canape_prob",
    "biodiv_disparity",
    "biodiv_endemism_weighted_change",
    "biodiv_evol_rates",
    "biodiv_fragmentation",
    "biodiv_functional",
    "biodiv_gstar",
    "biodiv_gstar_consensus",
    "biodiv_gstar_transitions",
    "biodiv_hotspots",
    "biodiv_pa_coverage",
    "biodiv_pairwise_beta",
    "biodiv_ses_functional",
    "biodiv_ses_phylo",
    "biodiv_sesam_prr",
    "biodiv_to_raster",
    "biodiv_unpack",
    "biodiv_zeta"
  )
  expect_identical(sort(getNamespaceExports("fastbiodiv")), expected)
  description <- utils::packageDescription("fastbiodiv")
  imports <- trimws(gsub("\\s*\\([^)]*\\)", "", strsplit(description$Imports, ",")[[1L]]))
  expect_false(any(c("ggplot2", "grid", "fastnulls", "fastcons", "fastesm", "fastrelief") %in% imports))
  expect_identical(description$License, "GPL-3")
})
