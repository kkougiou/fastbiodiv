test_that("biodiv_canape_prob length-1 multiPhylo matches single-phylo bit-for-bit across prob_union, max, dequantize, and binary", {
  set.seed(321L)
  tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  tr$edge.length <- stats::runif(nrow(tr$edge), 0.1, 2.5)
  mp1 <- structure(list(t1 = tr), class = "multiPhylo")

  n_cells <- 42L
  P <- matrix(stats::runif(n_cells * 10L), nrow = n_cells, ncol = 10L,
              dimnames = list(NULL, paste0("sp", 1:10)))
  P[P < 0.45] <- 0.0
  P[1L, ] <- 0.0
  P[2L, 3L] <- NA_real_
  for (j in 1:10) P[j + 2L, j] <- 0.85

  for (rule in c("prob_union", "max")) {
    for (dq in c("cell", "stratum")) {
      s <- biodiv_canape_prob(P, tr, clade_rule = rule, n_strata = 4L, dequantize = dq,
                              n_rand = 29L, burnin_trades = 80L, thin_trades = 10L,
                              n_chains = 4L, seed = 17L, n_threads = 1L)
      m <- biodiv_canape_prob(P, mp1, clade_rule = rule, n_strata = 4L, dequantize = dq,
                              n_rand = 29L, burnin_trades = 80L, thin_trades = 10L,
                              n_chains = 4L, seed = 17L, n_threads = 1L)
      expect_true(isTRUE(m$metadata$multi_tree))
      expect_identical(m$cells$row_status, s$cells$row_status)
      expect_identical(m$cells$code, s$cells$code)
      expect_identical(m$cells$modal_code, s$cells$code)
      expect_identical(m$cells$PE_obs, s$cells$PE_obs)
      expect_identical(m$cells$PE_obs_q500, s$cells$PE_obs)
      expect_identical(m$cells$PE_alt, s$cells$PE_alt)
      expect_identical(m$cells$RPE, s$cells$RPE)
      expect_identical(m$cells$RPE_q500, s$cells$RPE)
      expect_identical(m$cells$p_pe_o_hi, s$cells$p_pe_o_hi)
      expect_identical(m$cells$p_pe_a_hi, s$cells$p_pe_a_hi)
      expect_identical(m$cells$p_rpe_hi, s$cells$p_rpe_hi)
      expect_identical(m$cells$p_rpe_lo, s$cells$p_rpe_lo)
      expect_true(is.na(m$cells$P_Unoccupied[2L]))
      expect_identical(m$cells$P_Unoccupied[1L], 1.0)
    }
  }

  # Strict binary {0, 1} routes through the binary multiPhylo kernel bit-for-bit
  B <- ifelse(is.na(P), NA_real_, ifelse(P > 0, 1.0, 0.0))
  sb <- biodiv_canape_prob(B, tr, n_rand = 29L, burnin_trades = 80L, thin_trades = 10L,
                           n_chains = 4L, seed = 19L, n_threads = 1L)
  mb <- biodiv_canape_prob(B, mp1, n_rand = 29L, burnin_trades = 80L, thin_trades = 10L,
                           n_chains = 4L, seed = 19L, n_threads = 1L)
  expect_true(isTRUE(mb$metadata$binary_dispatch))
  expect_identical(mb$cells$code, sb$cells$code)
  expect_identical(mb$cells$PE_obs, sb$cells$PE_obs)
  expect_identical(mb$cells$RPE, sb$cells$RPE)
  expect_identical(mb$cells$p_pe_o_hi, sb$cells$p_pe_o_hi)
  expect_identical(mb$cells$p_rpe_hi, sb$cells$p_rpe_hi)
})

test_that("biodiv_canape_prob M=12 multiPhylo matches independent per-tree loop to <= 1e-12", {
  set.seed(325L)
  base_tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  M <- 12L
  trees <- lapply(seq_len(M), function(m) {
    tr <- if (m %% 4L == 0L) ape::rtree(10L, tip.label = sample(paste0("sp", 1:10))) else base_tr
    tr$edge.length <- pmax(0.02, stats::runif(nrow(tr$edge), 0.1, 2.0))
    tr
  })
  names(trees) <- paste0("pt_", seq_len(M))
  mp <- structure(trees, class = "multiPhylo")

  n_cells <- 36L
  P <- matrix(stats::runif(n_cells * 10L), nrow = n_cells, ncol = 10L,
              dimnames = list(NULL, paste0("sp", 1:10)))
  P[P < 0.48] <- 0.0
  P[1L, ] <- 0.0
  for (j in 1:10) P[j + 1L, j] <- 0.9
  occ_idx <- which(rowSums(P) > 0)

  for (rule in c("prob_union", "max")) {
    mp_res <- biodiv_canape_prob(P, mp, clade_rule = rule, n_strata = 4L,
                                 n_rand = 29L, burnin_trades = 60L, thin_trades = 10L,
                                 n_chains = 4L, seed = 23L, n_threads = 1L,
                                 return_per_tree = TRUE, tree_block = 4L)
    per_res <- lapply(trees, function(tr_m) {
      biodiv_canape_prob(P, tr_m, clade_rule = rule, n_strata = 4L,
                         n_rand = 29L, burnin_trades = 60L, thin_trades = 10L,
                         n_chains = 4L, seed = 23L, n_threads = 1L)
    })

    codes_mat <- do.call(cbind, lapply(per_res, function(z) z$cells$code[occ_idx]))
    pe_mat    <- do.call(cbind, lapply(per_res, function(z) z$cells$PE_obs[occ_idx]))
    rpe_mat   <- do.call(cbind, lapply(per_res, function(z) z$cells$RPE[occ_idx]))

    expect_identical(unname(mp_res$per_tree_codes), unname(codes_mat))
    p_cols <- c("P_Unoccupied", "P_NS", "P_Neo", "P_Paleo", "P_Mixed", "P_Super")
    expect_equal(rowSums(as.matrix(mp_res$cells[, p_cols])), rep(1.0, n_cells), tolerance = 1e-12)
    for (k in 1:5) {
      expect_equal(mp_res$cells[[p_cols[k + 1L]]][occ_idx], rowMeans(codes_mat == k), tolerance = 1e-12)
    }
    q_rows <- function(mat, p) apply(mat, 1L, stats::quantile, probs = p, type = 7L, na.rm = TRUE, names = FALSE)
    expect_equal(mp_res$cells$PE_obs_q025[occ_idx], q_rows(pe_mat, 0.025), tolerance = 1e-12)
    expect_equal(mp_res$cells$PE_obs_q500[occ_idx], q_rows(pe_mat, 0.500), tolerance = 1e-12)
    expect_equal(mp_res$cells$PE_obs_q975[occ_idx], q_rows(pe_mat, 0.975), tolerance = 1e-12)
    expect_equal(mp_res$cells$RPE_q500[occ_idx],    q_rows(rpe_mat, 0.500), tolerance = 1e-12)

    mp_2t <- biodiv_canape_prob(P, mp, clade_rule = rule, n_strata = 4L,
                                n_rand = 29L, burnin_trades = 60L, thin_trades = 10L,
                                n_chains = 4L, seed = 23L, n_threads = 2L,
                                return_per_tree = TRUE, tree_block = 32L)
    expect_identical(mp_res$cells, mp_2t$cells)
    expect_identical(mp_res$per_tree_codes, mp_2t$per_tree_codes)
  }
})

test_that("biodiv_ses_phylo length-1 and M=12 multiPhylo match single-phylo across all 3 null models and 4 metrics", {
  set.seed(331L)
  base_tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  base_tr$edge.length <- stats::runif(nrow(base_tr$edge), 0.1, 2.0)
  mp1 <- structure(list(t1 = base_tr), class = "multiPhylo")

  M <- 12L
  trees <- lapply(seq_len(M), function(m) {
    tr <- if (m %% 4L == 0L) ape::rtree(10L, tip.label = sample(paste0("sp", 1:10))) else base_tr
    tr$edge.length <- pmax(0.02, stats::runif(nrow(tr$edge), 0.1, 2.0))
    tr
  })
  names(trees) <- paste0("ses_t", seq_len(M))
  mp12 <- structure(trees, class = "multiPhylo")

  r0 <- terra::rast(nrows = 7L, ncols = 7L, xmin = 0, xmax = 7000, ymin = 0, ymax = 7000, crs = "EPSG:32634")
  lyrs <- lapply(1:10, function(k) {
    v <- as.integer(stats::runif(49L) > 0.55)
    v[1L] <- 0L
    v[k + 1L] <- 1L
    r <- terra::rast(r0); terra::values(r) <- v; names(r) <- paste0("sp", k); r
  })
  stk <- terra::rast(lyrs)
  all_m <- c("PD", "PE", "MPD", "MNTD")

  for (nm in c("tip_shuffle", "curveball", "spatial_swap")) {
    # Length-1 bit-for-bit identity
    s1 <- biodiv_ses_phylo(stk, base_tr, metrics = all_m, null_model = nm,
                           spatial_radius_cells = 2L, n_rand = 29L,
                           burnin_trades = 60L, thin_trades = 10L,
                           n_chains = 4L, seed = 31L, n_threads = 1L)
    m1 <- biodiv_ses_phylo(stk, mp1, metrics = all_m, null_model = nm,
                           spatial_radius_cells = 2L, n_rand = 29L,
                           burnin_trades = 60L, thin_trades = 10L,
                           n_chains = 4L, seed = 31L, n_threads = 1L)
    expect_true(isTRUE(m1$metadata$multi_tree))
    expect_null(m1$per_tree_ses)
    expect_false("per_tree_ses" %in% names(m1))
    for (mc in all_m) {
      expect_identical(m1$metrics[[mc]], s1$metrics[[mc]])
      expect_identical(m1$metrics[[paste0(mc, "_null_mean")]], s1$metrics[[paste0(mc, "_null_mean")]])
      expect_identical(m1$metrics[[paste0(mc, "_null_sd")]], s1$metrics[[paste0(mc, "_null_sd")]])
      expect_identical(m1$metrics[[paste0("SES_", mc)]], s1$metrics[[paste0("SES_", mc)]])
      expect_identical(m1$metrics[[paste0("SES_", mc, "_q500")]], s1$metrics[[paste0("SES_", mc)]])
      expect_identical(m1$metrics[[paste0("p_", mc)]], s1$metrics[[paste0("p_", mc)]])
    }

    # M = 12 exact parity vs independent per-tree loop
    m12 <- biodiv_ses_phylo(stk, mp12, metrics = all_m, null_model = nm,
                            spatial_radius_cells = 2L, n_rand = 29L,
                            burnin_trades = 60L, thin_trades = 10L,
                            n_chains = 4L, seed = 31L, n_threads = 1L,
                            return_per_tree = TRUE, tree_block = 4L)
    per <- lapply(trees, function(tr_m) {
      biodiv_ses_phylo(stk, tr_m, metrics = all_m, null_model = nm,
                       spatial_radius_cells = 2L, n_rand = 29L,
                       burnin_trades = 60L, thin_trades = 10L,
                       n_chains = 4L, seed = 31L, n_threads = 1L)
    })
    occ_idx <- which(is.finite(per[[1L]]$metrics$PD))
    q_rows <- function(mat, p) {
      apply(mat, 1L, function(z) {
        zf <- z[is.finite(z)]
        if (length(zf) == 0L) NA_real_ else stats::quantile(zf, probs = p, type = 7L, names = FALSE)
      })
    }
    for (mc in all_m) {
      ses_mat <- do.call(cbind, lapply(per, function(z) z$metrics[[paste0("SES_", mc)]][occ_idx]))
      p_mat   <- do.call(cbind, lapply(per, function(z) z$metrics[[paste0("p_", mc)]][occ_idx]))
      obs_mat <- do.call(cbind, lapply(per, function(z) z$metrics[[mc]][occ_idx]))

      expect_equal(unname(m12$per_tree_ses[[mc]]), unname(ses_mat), tolerance = 1e-12)
      expect_equal(m12$metrics[[paste0("SES_", mc, "_q025")]][occ_idx], q_rows(ses_mat, 0.025), tolerance = 1e-12)
      expect_equal(m12$metrics[[paste0("SES_", mc, "_q500")]][occ_idx], q_rows(ses_mat, 0.500), tolerance = 1e-12)
      expect_equal(m12$metrics[[paste0("SES_", mc, "_q975")]][occ_idx], q_rows(ses_mat, 0.975), tolerance = 1e-12)

      fin_obs <- rowSums(is.finite(obs_mat))
      exp_over <- ifelse(fin_obs > 0L, rowSums(is.finite(ses_mat) & is.finite(p_mat) & p_mat < 0.05 & ses_mat > 0) / fin_obs, NA_real_)
      exp_clst <- ifelse(fin_obs > 0L, rowSums(is.finite(ses_mat) & is.finite(p_mat) & p_mat < 0.05 & ses_mat < 0) / fin_obs, NA_real_)
      expect_equal(m12$metrics[[paste0("P_overdisp_", mc)]][occ_idx], exp_over, tolerance = 1e-12)
      expect_equal(m12$metrics[[paste0("P_clust_", mc)]][occ_idx],    exp_clst, tolerance = 1e-12)
    }

    # 1T == 2T bit-identical
    m12_2t <- biodiv_ses_phylo(stk, mp12, metrics = all_m, null_model = nm,
                               spatial_radius_cells = 2L, n_rand = 29L,
                               burnin_trades = 60L, thin_trades = 10L,
                               n_chains = 4L, seed = 31L, n_threads = 2L,
                               return_per_tree = TRUE, tree_block = 32L)
    expect_identical(m12$metrics, m12_2t$metrics)
    expect_identical(m12$per_tree_ses, m12_2t$per_tree_ses)
  }

  # Print + as_raster check
  m_r <- biodiv_ses_phylo(stk, mp12, metrics = c("PD", "PE"), null_model = "tip_shuffle",
                          n_rand = 19L, n_chains = 2L, as_raster = TRUE, seed = 5L)
  expect_s4_class(m_r$raster, "SpatRaster")
  expect_true("SES_PD_q500" %in% names(m_r$raster))
  expect_output(print(m_r), "multiPhylo: 12 trees")
})

test_that("biodiv_canape_prob and biodiv_ses_phylo multiPhylo are bit-identical across 1T and 8T", {
  skip_on_cran()
  set.seed(337L)
  base_tr <- ape::rtree(10L, tip.label = paste0("sp", 1:10))
  mp <- structure(lapply(1:6, function(k) {
    tr <- base_tr
    tr$edge.length <- pmax(0.02, stats::runif(nrow(tr$edge), 0.1, 2.0))
    tr
  }), class = "multiPhylo")

  P <- matrix(stats::runif(32L * 10L), nrow = 32L, ncol = 10L,
              dimnames = list(NULL, paste0("sp", 1:10)))
  P[P < 0.5] <- 0.0
  for (j in 1:10) P[j, j] <- 0.9

  cp1 <- biodiv_canape_prob(P, mp, n_strata = 4L, n_rand = 39L, burnin_trades = 60L,
                            thin_trades = 10L, n_chains = 8L, seed = 41L, n_threads = 1L,
                            return_per_tree = TRUE)
  cp8 <- biodiv_canape_prob(P, mp, n_strata = 4L, n_rand = 39L, burnin_trades = 60L,
                            thin_trades = 10L, n_chains = 8L, seed = 41L, n_threads = 8L,
                            return_per_tree = TRUE)
  expect_identical(cp1$cells, cp8$cells)
  expect_identical(cp1$per_tree_codes, cp8$per_tree_codes)

  B <- ifelse(P > 0, 1L, 0L)
  for (nm in c("tip_shuffle", "curveball")) {
    s1 <- biodiv_ses_phylo(B, mp, null_model = nm, n_rand = 39L, burnin_trades = 60L,
                           thin_trades = 10L, n_chains = 8L, seed = 43L, n_threads = 1L,
                           return_per_tree = TRUE)
    s8 <- biodiv_ses_phylo(B, mp, null_model = nm, n_rand = 39L, burnin_trades = 60L,
                           thin_trades = 10L, n_chains = 8L, seed = 43L, n_threads = 8L,
                           return_per_tree = TRUE)
    expect_identical(s1$metrics, s8$metrics)
    expect_identical(s1$per_tree_ses, s8$per_tree_ses)
  }
})
