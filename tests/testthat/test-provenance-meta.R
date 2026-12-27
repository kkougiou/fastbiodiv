test_that("esmverse_meta provenance envelope is present across core fastbiodiv functions", {
  set.seed(4022L)
  tr <- ape::rtree(8L, tip.label = paste0("sp", 1:8))
  B0 <- matrix(rbinom(20L * 8L, 1L, 0.5), nrow = 20L, ncol = 8L, dimnames = list(NULL, tr$tip.label))
  B0[1L, ] <- c(1L, 1L, 0L, 0L, 1L, 0L, 0L, 0L)
  B1 <- B0
  B1[, 1L] <- 0L
  P0 <- matrix(runif(20L * 8L), nrow = 20L, ncol = 8L, dimnames = list(NULL, tr$tip.label))

  req_keys <- c(
    "schema", "package", "pkg_version", "r_version", "platform",
    "null_model", "n_rand", "burnin_trades", "thin_trades", "n_chains",
    "multi_tree", "n_trees", "site_groups_mode", "n_threads", "seed", "parity_ref"
  )
  check_meta <- function(obj, label) {
    m <- attr(obj, "esmverse_meta")
    expect_true(is.list(m), info = label)
    expect_true(all(req_keys %in% names(m)), info = label)
    expect_identical(m$schema, "esmverse_meta_v1")
    expect_identical(m$package, "fastbiodiv")
    expect_identical(m$pkg_version, as.character(utils::packageVersion("fastbiodiv")))
  }

  check_meta(biodiv_alpha(B0, tree = tr), "biodiv_alpha")
  check_meta(biodiv_alpha_prob(P0, tree = tr), "biodiv_alpha_prob")
  check_meta(biodiv_canape(B0, tree = tr, n_rand = 19L, burnin_trades = 40L, thin_trades = 10L, n_chains = 2L), "biodiv_canape")
  check_meta(biodiv_canape_prob(P0, tree = tr, n_rand = 19L, burnin_trades = 40L, thin_trades = 10L, n_chains = 2L), "biodiv_canape_prob")
  check_meta(biodiv_ses_phylo(B0, tree = tr, metrics = "PD", n_rand = 19L, n_chains = 2L), "biodiv_ses_phylo")
  check_meta(biodiv_beta_temporal(B0, B1, tree = tr), "biodiv_beta_temporal")
  check_meta(biodiv_hotspots(seq_len(20L) * 0.1), "biodiv_hotspots")

  # Export count is strictly 29 (after PP-06B internalised biodiv_phylogeography)
  expect_identical(length(getNamespaceExports("fastbiodiv")), 29L)
})
