test_that("biodiv_alpha_prob matches installed phylospatial to <= 1e-12 and binary biodiv_alpha on {0,1}", {
  set.seed(201L)
  tr <- ape::rtree(12L, tip.label = paste0("sp", 1:12))
  tr <- ape::compute.brlen(tr, method = "Grafen")

  n_cells <- 80L
  P <- matrix(stats::runif(n_cells * 12L, 0, 1), nrow = n_cells, ncol = 12L,
              dimnames = list(NULL, paste0("sp", 1:12)))
  P[P < 0.45] <- 0.0
  # Keep at least 1 occupied cell per species
  for (j in seq_len(12L)) P[j, j] <- 0.85

  a1 <- biodiv_alpha_prob(P, tree = tr, clade_rule = "prob_union", proportional_pd = TRUE, n_threads = 1L)
  a2 <- biodiv_alpha_prob(P, tree = tr, clade_rule = "prob_union", proportional_pd = TRUE, n_threads = 2L)
  expect_s3_class(a1, "biodiv_alpha_prob")
  expect_equal(a1$metrics$PD_prob, a2$metrics$PD_prob, tolerance = 1e-12)
  expect_equal(a1$metrics$PE_prob, a2$metrics$PE_prob, tolerance = 1e-12)
  expect_equal(a1$metrics$RPE_prob, a2$metrics$RPE_prob, tolerance = 1e-12)

  # Direct parity against installed phylospatial!
  if (requireNamespace("phylospatial", quietly = TRUE)) {
    ps <- suppressMessages(phylospatial::phylospatial(P[, tr$tip.label, drop = FALSE], tr,
                                                      data_type = "probability", check = TRUE))
    psd <- phylospatial::ps_diversity(ps, metric = c("TD", "TE", "PD", "PE", "CE"), spatial = FALSE)
    expect_equal(a1$metrics$SR_prob, as.numeric(psd[, "TD"]), tolerance = 1e-12)
    expect_equal(a1$metrics$WE_prob, as.numeric(psd[, "TE"]), tolerance = 1e-12)
    expect_equal(a1$metrics$PD_prob, as.numeric(psd[, "PD"]), tolerance = 1e-12)
    expect_equal(a1$metrics$PE_prob, as.numeric(psd[, "PE"]), tolerance = 1e-12)
    expect_equal(a1$metrics$CE_prob, as.numeric(psd[, "CE"]), tolerance = 1e-12)
  }

  # Max clade rule executes cleanly and <= prob_union
  am <- biodiv_alpha_prob(P, tree = tr, clade_rule = "max", proportional_pd = TRUE, n_threads = 1L)
  expect_true(all(am$metrics$PD_prob <= a1$metrics$PD_prob + 1e-12))

  # Exact reduction to binary biodiv_alpha() on {0, 1} matrix!
  B <- ifelse(P > 0, 1L, 0L)
  ab_prob <- biodiv_alpha_prob(B, tree = tr, clade_rule = "prob_union", proportional_pd = FALSE)
  ab_bin  <- biodiv_alpha(B, tree = tr, proportional_pd = FALSE)
  expect_equal(ab_prob$metrics$SR_prob, as.numeric(ab_bin$metrics$SR), tolerance = 1e-12)
  expect_equal(ab_prob$metrics$WE_prob, ab_bin$metrics$WE, tolerance = 1e-12)
  expect_equal(ab_prob$metrics$PD_prob, ab_bin$metrics$PD, tolerance = 1e-12)
  expect_equal(ab_prob$metrics$PE_prob, ab_bin$metrics$PE, tolerance = 1e-12)
})

test_that("biodiv_canape_prob, include_rpd, and biodiv_canape_convergence are exact and 1T==2T", {
  set.seed(205L)
  tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  tr$edge.length <- stats::runif(nrow(tr$edge), 0.1, 3.0)

  n_cells <- 60L
  P <- matrix(stats::runif(n_cells * 10L), nrow = n_cells, ncol = 10L,
              dimnames = list(NULL, paste0("sp", 1:10)))
  P[P < 0.5] <- 0.0
  for (j in seq_len(10L)) P[j, j] <- 0.9

  cp1 <- biodiv_canape_prob(P, tr, n_strata = 4L, n_rand = 39L, burnin_trades = 200L,
                            thin_trades = 20L, n_chains = 4L, seed = 11L, n_threads = 1L)
  cp2 <- biodiv_canape_prob(P, tr, n_strata = 4L, n_rand = 39L, burnin_trades = 200L,
                            thin_trades = 20L, n_chains = 4L, seed = 11L, n_threads = 2L)
  expect_s3_class(cp1, "biodiv_canape")
  expect_identical(cp1$cells$code, cp2$cells$code)
  expect_equal(cp1$cells$PE_obs, cp2$cells$PE_obs, tolerance = 1e-12)
  expect_equal(cp1$cells$p_pe_o_hi, cp2$cells$p_pe_o_hi, tolerance = 1e-12)

  # Exact binary CANAPE with include_rpd = TRUE + 1T==2T
  B <- ifelse(P > 0, 1L, 0L)
  cr1 <- biodiv_canape(B, tr, n_rand = 39L, burnin_trades = 200L, thin_trades = 20L,
                       n_chains = 4L, include_rpd = TRUE, seed = 19L, n_threads = 1L)
  cr2 <- biodiv_canape(B, tr, n_rand = 39L, burnin_trades = 200L, thin_trades = 20L,
                       n_chains = 4L, include_rpd = TRUE, seed = 19L, n_threads = 2L)
  expect_true(all(c("PD_obs", "PD_alt", "RPD", "p_pd_o_hi", "p_rpd_hi", "p_rpd_lo") %in% names(cr1$cells)))
  expect_identical(cr1$cells$code, cr2$cells$code)
  expect_equal(cr1$cells$RPD, cr2$cells$RPD, tolerance = 1e-12)
  al_b <- biodiv_alpha(B, tree = tr, proportional_pd = FALSE)
  occ <- which(al_b$metrics$SR > 0)
  expect_equal(cr1$cells$PD_obs[occ], al_b$metrics$PD[occ], tolerance = 1e-12)

  # Curveball burn-in convergence diagnostic
  cv1 <- biodiv_canape_convergence(B, max_trades = 1500L, step_trades = 150L,
                                   n_chains = 4L, seed = 7L, n_threads = 1L)
  cv2 <- biodiv_canape_convergence(B, max_trades = 1500L, step_trades = 150L,
                                   n_chains = 4L, seed = 7L, n_threads = 2L)
  expect_s3_class(cv1, "biodiv_canape_convergence")
  expect_equal(cv1$curve$mean_sim[1L], 1.0, tolerance = 1e-12)
  expect_lt(utils::tail(cv1$curve$mean_sim, 1L), 1.0)
  expect_equal(cv1$curve$mean_sim, cv2$curve$mean_sim, tolerance = 1e-12)
})

test_that("biodiv_ses_phylo supports SESraster-style spatial_swap null deterministically", {
  set.seed(215L)
  tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  r0 <- terra::rast(nrows = 12L, ncols = 12L, xmin = 0, xmax = 12000, ymin = 0, ymax = 12000, crs = "EPSG:32634")
  xy <- terra::crds(r0, na.rm = FALSE)
  lyrs <- lapply(1:10, function(k) {
    cx <- 2000 + (k %% 5) * 2000; cy <- 3000 + (k %/% 6) * 5000
    v <- as.integer((xy[, 1] - cx)^2 + (xy[, 2] - cy)^2 < 4500^2)
    r <- terra::rast(r0); terra::values(r) <- v; names(r) <- paste0("sp", k); r
  })
  stk <- terra::rast(lyrs)

  s1 <- biodiv_ses_phylo(stk, tr, metrics = c("PD", "PE", "MPD", "MNTD"),
                         null_model = "spatial_swap", spatial_radius_cells = 3L,
                         n_rand = 29L, burnin_trades = 200L, thin_trades = 20L,
                         n_chains = 4L, seed = 13L, n_threads = 1L)
  s2 <- biodiv_ses_phylo(stk, tr, metrics = c("PD", "PE", "MPD", "MNTD"),
                         null_model = "spatial_swap", spatial_radius_cells = 3L,
                         n_rand = 29L, burnin_trades = 200L, thin_trades = 20L,
                         n_chains = 4L, seed = 13L, n_threads = 2L)
  expect_s3_class(s1, "biodiv_ses")
  expect_equal(s1$metrics$SES_PD, s2$metrics$SES_PD, tolerance = 1e-12)
  expect_equal(s1$metrics$SES_MNTD, s2$metrics$SES_MNTD, tolerance = 1e-12)
  expect_true(any(is.finite(s1$metrics$SES_PD)))
})
