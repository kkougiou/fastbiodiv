test_that("SIMD forced-scalar vs AVX2+POPCNT dispatch is bit-identical across all bitset kernels", {
  on.exit(fastbiodiv:::fastbiodiv_set_simd_force_scalar_cpp(FALSE), add = TRUE)

  set.seed(20261209L)
  nr <- 6L
  nc <- 6L
  n_cells <- nr * nc
  n_sp <- 16L
  sp_names <- paste0("sp", seq_len(n_sp))

  mat1 <- matrix(stats::rbinom(n_cells * n_sp, 1L, 0.35), nrow = n_cells, ncol = n_sp)
  mat1[1L, ] <- 0L
  colnames(mat1) <- sp_names

  mat2 <- matrix(stats::rbinom(n_cells * n_sp, 1L, 0.35), nrow = n_cells, ncol = n_sp)
  mat2[1L, ] <- 0L
  colnames(mat2) <- sp_names

  gm <- list(
    nrow = nr, ncol = nc,
    ext = c(0, nc * 1000, 0, nr * 1000),
    crs = "EPSG:3857",
    valid_cells = seq_len(n_cells)
  )
  sl1 <- biodiv_as_cube(mat1, grid_meta = gm)
  sl2 <- biodiv_as_cube(mat2, grid_meta = gm)

  tr1 <- ape::rtree(n_sp, tip.label = sp_names)
  tr2 <- ape::rtree(n_sp, tip.label = sp_names)
  tr3 <- ape::rtree(n_sp, tip.label = sp_names)
  trees <- structure(list(tr1, tr2, tr3), class = "multiPhylo")
  sg <- rep(1:3, length.out = n_cells)

  run_suite <- function(force_scalar) {
    fastbiodiv:::fastbiodiv_set_simd_force_scalar_cpp(force_scalar)
    info <- fastbiodiv:::fastbiodiv_simd_info_cpp()
    if (isTRUE(force_scalar)) {
      expect_false(isTRUE(info[["simd_dispatch"]]))
    }
    list(
      alpha       = biodiv_alpha(sl1, tree = tr1, n_threads = 2L)$metrics,
      beta_t      = biodiv_beta_temporal(sl1, sl2, tree = tr1, n_threads = 2L)$metrics,
      pw_beta     = biodiv_pairwise_beta(sl1, tree = tr1, sites = 2:10, n_threads = 2L),
      sp_beta_pw  = biodiv_beta_spatial(sl1, tree = tr1, radius_cells = 1L, aggregation = "pairwise", n_threads = 2L)$metrics,
      sp_beta_epm = biodiv_beta_spatial(sl1, tree = tr1, radius_cells = 1L, family = "sorensen", aggregation = "epm_multisite", n_threads = 2L)$metrics,
      zeta_ex     = biodiv_zeta(sl1, max_order = 3L, exact_cap = 10000L, sam = 40L, seed = 42L, n_threads = 2L)$decay,
      zeta_mc     = biodiv_zeta(sl1, max_order = 3L, exact_cap = 10L, sam = 40L, seed = 42L, n_threads = 2L)$decay,
      canape_1    = biodiv_canape(sl1, tr1, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L, n_chains = 4L, include_rpd = FALSE, seed = 11L, n_threads = 2L)$cells,
      canape_rpd  = biodiv_canape(sl1, tr1, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L, n_chains = 4L, include_rpd = TRUE, seed = 11L, n_threads = 2L)$cells,
      canape_mp   = biodiv_canape(sl1, trees, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L, n_chains = 4L, include_rpd = TRUE, site_groups = sg, seed = 11L, n_threads = 2L)$cells,
      canape_conv = biodiv_canape_convergence(sl1, max_trades = 80L, step_trades = 20L, n_chains = 4L, seed = 11L, n_threads = 2L)$chain_sim,
      ses_ts      = biodiv_ses_phylo(sl1, tr1, null_model = "tip_shuffle", n_rand = 29L, n_chains = 4L, seed = 17L, n_threads = 2L)$metrics,
      ses_cb      = biodiv_ses_phylo(sl1, tr1, null_model = "curveball", n_rand = 29L, burnin_trades = 30L, thin_trades = 10L, n_chains = 4L, seed = 17L, n_threads = 2L)$metrics,
      ses_sp      = biodiv_ses_phylo(sl1, tr1, null_model = "spatial_swap", spatial_radius_cells = 2L, n_rand = 29L, burnin_trades = 30L, thin_trades = 10L, n_chains = 4L, seed = 17L, n_threads = 2L)$metrics,
      ses_mp_cb   = biodiv_ses_phylo(sl1, trees, null_model = "curveball", n_rand = 29L, burnin_trades = 30L, thin_trades = 10L, n_chains = 4L, seed = 17L, n_threads = 2L)$metrics,
      ses_mp_sp   = biodiv_ses_phylo(sl1, trees, null_model = "spatial_swap", spatial_radius_cells = 2L, n_rand = 29L, burnin_trades = 30L, thin_trades = 10L, n_chains = 4L, seed = 17L, n_threads = 2L)$metrics,
      cb_step     = fastbiodiv:::curveball_step_cpp(sl1$bits_raw, n_cells, n_sp, 50L, 99L)
    )
  }

  res_simd   <- run_suite(FALSE)
  res_scalar <- run_suite(TRUE)
  fastbiodiv:::fastbiodiv_set_simd_force_scalar_cpp(FALSE)

  for (nm in names(res_simd)) {
    expect_identical(res_simd[[nm]], res_scalar[[nm]], info = paste("scalar vs SIMD mismatch in", nm))
  }
})

test_that("multiPhylo multi-pass vs single-pass ram_budget_mb is bit-identical across CANAPE, Prob-CANAPE, and SES", {
  set.seed(20261210L)
  nr <- 5L
  nc <- 5L
  n_cells <- nr * nc
  n_sp <- 12L
  sp_names <- paste0("sp", seq_len(n_sp))

  mat <- matrix(stats::rbinom(n_cells * n_sp, 1L, 0.40), nrow = n_cells, ncol = n_sp)
  colnames(mat) <- sp_names
  gm <- list(
    nrow = nr, ncol = nc,
    ext = c(0, nc * 1000, 0, nr * 1000),
    crs = "EPSG:3857",
    valid_cells = seq_len(n_cells)
  )
  sl <- biodiv_as_cube(mat, grid_meta = gm)

  prob_mat <- matrix(stats::runif(n_cells * n_sp), nrow = n_cells, ncol = n_sp)
  prob_mat[prob_mat < 0.25] <- 0.0
  colnames(prob_mat) <- sp_names

  M <- 8L
  trees <- structure(lapply(seq_len(M), function(i) ape::rtree(n_sp, tip.label = sp_names)),
                     class = "multiPhylo")

  # Invalid ram_budget_mb rejected cleanly
  for (bad in list(0, -5, NA_real_, Inf, "256", c(10, 20))) {
    expect_error(biodiv_canape(sl, trees, n_rand = 19L, ram_budget_mb = bad), "ram_budget_mb")
    expect_error(biodiv_canape_prob(prob_mat, trees, n_rand = 19L, ram_budget_mb = bad), "ram_budget_mb")
    expect_error(biodiv_ses_phylo(sl, trees, n_rand = 19L, ram_budget_mb = bad), "ram_budget_mb")
  }

  # 1. Binary multiPhylo CANAPE (include_rpd = FALSE and TRUE)
  for (inc_rpd in c(FALSE, TRUE)) {
    r_one <- biodiv_canape(
      sl, trees, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L,
      n_chains = 4L, include_rpd = inc_rpd, return_per_tree = TRUE,
      seed = 77L, n_threads = 2L, ram_budget_mb = 2048
    )
    r_multi <- biodiv_canape(
      sl, trees, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L,
      n_chains = 4L, include_rpd = inc_rpd, return_per_tree = TRUE,
      seed = 77L, n_threads = 2L, ram_budget_mb = 0.005
    )
    expect_identical(r_one$metadata$n_passes_used, 1L)
    expect_gt(r_multi$metadata$n_passes_used, 1L)
    expect_identical(r_one$cells, r_multi$cells)
    expect_identical(r_one$per_tree_codes, r_multi$per_tree_codes)
    r_capped <- biodiv_canape(
      sl, trees, n_rand = 39L, burnin_trades = 40L, thin_trades = 10L,
      n_chains = 4L, include_rpd = inc_rpd, return_per_tree = TRUE,
      seed = 77L, n_threads = 2L, ram_budget_mb = 2048, tree_block = 3L
    )
    expect_identical(r_capped$metadata$pass_size_used, 3L)
    expect_identical(r_capped$metadata$n_passes_used, 3L)
    expect_identical(r_one$cells, r_capped$cells)
    expect_identical(r_one$per_tree_codes, r_capped$per_tree_codes)
  }

  # 2. Probabilistic multiPhylo CANAPE (cell and stratum dequantization)
  for (dq in c("cell", "stratum")) {
    p_one <- biodiv_canape_prob(
      prob_mat, trees, dequantize = dq, n_rand = 29L, burnin_trades = 30L, thin_trades = 10L,
      n_chains = 4L, return_per_tree = TRUE, seed = 88L, n_threads = 2L, ram_budget_mb = 2048
    )
    p_multi <- biodiv_canape_prob(
      prob_mat, trees, dequantize = dq, n_rand = 29L, burnin_trades = 30L, thin_trades = 10L,
      n_chains = 4L, return_per_tree = TRUE, seed = 88L, n_threads = 2L, ram_budget_mb = 0.005
    )
    expect_identical(p_one$metadata$n_passes_used, 1L)
    expect_gt(p_multi$metadata$n_passes_used, 1L)
    expect_identical(p_one$cells, p_multi$cells)
    expect_identical(p_one$per_tree_codes, p_multi$per_tree_codes)
    expect_identical(p_multi$metadata$dequant_workers_limit, 1L)
    expect_lte(p_multi$metadata$dequant_workers_limit * p_multi$metadata$dequant_bytes_per_worker,
               p_multi$metadata$dequant_workspace_budget_bytes)
    if (dq == "cell") {
      expect_equal(p_multi$metadata$dequant_bytes_per_worker, 17 * n_cells * n_sp)
    }
    p_capped <- biodiv_canape_prob(
      prob_mat, trees, dequantize = dq, n_rand = 29L, burnin_trades = 30L, thin_trades = 10L,
      n_chains = 4L, return_per_tree = TRUE, seed = 88L, n_threads = 2L,
      ram_budget_mb = 2048, tree_block = 3L
    )
    expect_identical(p_capped$metadata$pass_size_used, 3L)
    expect_identical(p_capped$metadata$n_passes_used, 3L)
    expect_identical(p_one$cells, p_capped$cells)
    expect_identical(p_one$per_tree_codes, p_capped$per_tree_codes)
  }

  # 3. Phylogenetic multiPhylo SES (tip_shuffle, curveball, spatial_swap)
  for (nm in c("tip_shuffle", "curveball", "spatial_swap")) {
    s_one <- biodiv_ses_phylo(
      sl, trees, metrics = c("PD", "PE", "MPD", "MNTD"), null_model = nm,
      spatial_radius_cells = 2L, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
      n_chains = 4L, seed = 99L, n_threads = 2L, ram_budget_mb = 2048
    )
    s_multi <- biodiv_ses_phylo(
      sl, trees, metrics = c("PD", "PE", "MPD", "MNTD"), null_model = nm,
      spatial_radius_cells = 2L, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
      n_chains = 4L, seed = 99L, n_threads = 2L, ram_budget_mb = 0.02
    )
    expect_identical(s_one$metadata$n_passes_used, 1L)
    expect_gt(s_multi$metadata$n_passes_used, 1L)
    expect_identical(s_one$metrics, s_multi$metrics)
    s_capped <- biodiv_ses_phylo(
      sl, trees, metrics = c("PD", "PE", "MPD", "MNTD"), null_model = nm,
      spatial_radius_cells = 2L, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
      n_chains = 4L, seed = 99L, n_threads = 2L, ram_budget_mb = 2048, tree_block = 3L
    )
    expect_identical(s_capped$metadata$pass_size_used, 3L)
    expect_identical(s_capped$metadata$n_passes_used, 3L)
    expect_identical(s_one$metrics, s_capped$metrics)
  }
})

test_that("L_alt = 0.1 repeated-add table preserves exact IEEE-754 sequential sum", {
  # 6 tips -> 10 rooted bifurcating edges, all length 0.1
  # Sequential addition of ten 0.1s in IEEE-754 binary64 is 0.9999999999999999 (!= 1.0)
  sp_names <- paste0("t", 1:6)
  tr <- ape::read.tree(text = "(((t1:0.1,t2:0.1):0.1,t3:0.1):0.1,((t4:0.1,t5:0.1):0.1,t6:0.1):0.1);")
  expect_identical(length(tr$edge.length), 10L)
  tr$edge.length[] <- 0.1

  seq_sum <- 0.0
  for (k in seq_len(10L)) seq_sum <- seq_sum + 0.1
  expect_false(identical(seq_sum, 10.0 * 0.1))

  mat <- rbind(
    c(1L, 1L, 1L, 1L, 1L, 1L),
    c(1L, 1L, 0L, 0L, 0L, 0L),
    c(0L, 0L, 1L, 1L, 0L, 0L),
    c(0L, 0L, 0L, 0L, 1L, 1L)
  )
  colnames(mat) <- sp_names

  r_single <- biodiv_canape(
    mat, tr, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
    n_chains = 2L, include_rpd = TRUE, seed = 7L, n_threads = 1L
  )
  trees <- structure(list(tr, tr), class = "multiPhylo")
  r_multi <- biodiv_canape(
    mat, trees, n_rand = 19L, burnin_trades = 20L, thin_trades = 5L,
    n_chains = 2L, include_rpd = TRUE, seed = 7L, n_threads = 1L
  )

  expect_identical(r_single$cells$PD_alt[1L], seq_sum)
  expect_identical(r_multi$cells$PD_alt[1L], seq_sum)
  expect_identical(r_single$cells$PD_obs[1L], seq_sum)
})

test_that("biodiv_disparity, epm_neighbourhoods_cpp, and biodiv_beta_disparity are exact and 1T == 2T", {
  set.seed(20261211L)
  nr <- 6L
  nc <- 7L
  n_cells <- nr * nc
  n_sp <- 14L
  sp_names <- paste0("sp", seq_len(n_sp))

  mat <- matrix(stats::rbinom(n_cells * n_sp, 1L, 0.45), nrow = n_cells, ncol = n_sp)
  mat[3L, ] <- 0L
  colnames(mat) <- sp_names
  valid_cells <- setdiff(seq_len(nr * nc), c(5L, 19L, 33L))
  mat <- mat[seq_along(valid_cells), , drop = FALSE]

  gm <- list(
    nrow = nr, ncol = nc,
    ext = c(0, nc * 1000, 0, nr * 1000),
    crs = "EPSG:3857",
    valid_cells = valid_cells
  )
  sl <- biodiv_as_cube(mat, grid_meta = gm)

  traits <- matrix(stats::rnorm(n_sp * 4L), nrow = n_sp, ncol = 4L,
                   dimnames = list(sp_names, paste0("tr", 1:4)))
  traits[2L, 3L] <- NA_real_

  # 1. Exact mean_pairwise_dist vs direct R formula & 1T == 2T
  d1 <- biodiv_disparity(sl, traits, metrics = c("mean", "variance", "mean_pairwise_dist", "sum_variances", "centroid_dist"), n_threads = 1L)
  d2 <- biodiv_disparity(sl, traits, metrics = c("mean", "variance", "mean_pairwise_dist", "sum_variances", "centroid_dist"), n_threads = 2L)
  expect_identical(d1$metrics, d2$metrics)

  # Verify cell-by-cell mean_pairwise_dist matches direct Euclidean computation bit-identically
  for (i in seq_len(nrow(mat))) {
    present <- which(mat[i, ] == 1L)
    complete <- present[stats::complete.cases(traits[present, , drop = FALSE])]
    if (length(complete) < 2L) {
      expect_true(is.na(d1$metrics$mean_pairwise_dist[i]))
    } else {
      ds <- 0.0
      np <- 0L
      for (a in seq_len(length(complete) - 1L)) {
        for (b in seq.int(a + 1L, length(complete))) {
          sq <- 0.0
          for (t in seq_len(ncol(traits))) {
            diff <- traits[complete[a], t] - traits[complete[b], t]
            sq <- sq + diff * diff
          }
          ds <- ds + sqrt(sq)
          np <- np + 1L
        }
      }
      expect_identical(d1$metrics$mean_pairwise_dist[i], ds / np)
    }
  }

  # 2. Compiled epm_neighbourhoods_cpp matches reference R neighbourhood builder bit-identically
  ref_nb <- function(slice, radius_cells, radius_m, include_focal) {
    g <- slice$grid_meta
    vc <- as.integer(g$valid_cells)
    dense <- rep.int(NA_integer_, g$nrow * g$ncol)
    dense[vc] <- seq_along(vc)
    rres <- (g$ext[4L] - g$ext[3L]) / g$nrow
    cres <- (g$ext[2L] - g$ext[1L]) / g$ncol
    if (!is.null(radius_m)) {
      rr <- min(g$nrow - 1L, as.integer(ceiling(radius_m / rres)))
      cr <- min(g$ncol - 1L, as.integer(ceiling(radius_m / cres)))
      off <- expand.grid(dr = seq.int(-rr, rr), dc = seq.int(-cr, cr))
      d2 <- (off$dc * cres)^2 + (off$dr * rres)^2
      off <- off[d2 <= radius_m^2 * (1.0 + 1e-12), , drop = FALSE]
    } else {
      rr <- min(radius_cells, g$nrow - 1L)
      cr <- min(radius_cells, g$ncol - 1L)
      off <- expand.grid(dr = seq.int(-rr, rr), dc = seq.int(-cr, cr))
      if (radius_cells > 1L) off <- off[off$dr^2 + off$dc^2 <= radius_cells^2, , drop = FALSE]
    }
    ri <- (vc - 1L) %/% g$ncol
    ci <- (vc - 1L) %% g$ncol
    lapply(seq_along(vc), function(f) {
      r_c <- ri[f] + off$dr
      c_c <- ci[f] + off$dc
      ok <- r_c >= 0L & r_c < g$nrow & c_c >= 0L & c_c < g$ncol
      nb <- dense[r_c[ok] * g$ncol + c_c[ok] + 1L]
      nb <- nb[!is.na(nb)]
      if (!include_focal) nb <- nb[nb != f]
      sort(unique(as.integer(nb)))
    })
  }

  for (inc in c(TRUE, FALSE)) {
    expect_identical(fastbiodiv:::.fb_epm_neighbourhoods(sl, 1L, NULL, inc), ref_nb(sl, 1L, NULL, inc))
    expect_identical(fastbiodiv:::.fb_epm_neighbourhoods(sl, 2L, NULL, inc), ref_nb(sl, 2L, NULL, inc))
    expect_identical(fastbiodiv:::.fb_epm_neighbourhoods(sl, 1L, 1500, inc), ref_nb(sl, 1L, 1500, inc))
  }

  # 3. biodiv_beta_disparity 1T == 2T across radius modes
  bd1 <- biodiv_beta_disparity(sl, traits, radius_cells = 2L, include_focal = TRUE, n_threads = 1L)
  bd2 <- biodiv_beta_disparity(sl, traits, radius_cells = 2L, include_focal = TRUE, n_threads = 2L)
  expect_identical(bd1$metrics, bd2$metrics)

  bdm1 <- biodiv_beta_disparity(sl, traits, radius_m = 1500, include_focal = FALSE, n_threads = 1L)
  bdm2 <- biodiv_beta_disparity(sl, traits, radius_m = 1500, include_focal = FALSE, n_threads = 2L)
  expect_identical(bdm1$metrics, bdm2$metrics)
})

test_that(".fb_resolve_threads auto-clamps PSOCK workers and parses _R_CHECK_LIMIT_CORES_ booleans", {
  old_psock    <- Sys.getenv("ESMVERSE_PSOCK_WORKER", unset = NA_character_)
  old_cran     <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_not_cran <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_psock))    Sys.unsetenv("ESMVERSE_PSOCK_WORKER") else Sys.setenv(ESMVERSE_PSOCK_WORKER = old_psock)
    if (is.na(old_cran))     Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv(`_R_CHECK_LIMIT_CORES_` = old_cran)
    if (is.na(old_not_cran)) Sys.unsetenv("NOT_CRAN") else Sys.setenv(NOT_CRAN = old_not_cran)
  }, add = TRUE)

  Sys.setenv(ESMVERSE_PSOCK_WORKER = "1")
  expect_identical(fastbiodiv:::.fb_resolve_threads(4L), 1L)
  Sys.setenv(ESMVERSE_PSOCK_WORKER = "true")
  expect_identical(fastbiodiv:::.fb_resolve_threads(4L), 1L)

  Sys.unsetenv("NOT_CRAN")
  Sys.setenv(ESMVERSE_PSOCK_WORKER = "0", `_R_CHECK_LIMIT_CORES_` = "true")
  expect_identical(fastbiodiv:::.fb_resolve_threads(4L), 2L)
  if (!is.na(old_not_cran)) Sys.setenv(NOT_CRAN = old_not_cran)

  skip_on_cran()
  # Outside CRAN: false/0 must NOT clamp when host has >= 4 cores
  Sys.setenv(ESMVERSE_PSOCK_WORKER = "false", `_R_CHECK_LIMIT_CORES_` = "false")
  if (isTRUE(fastbiodiv:::fastbiodiv_has_openmp_cpp()) && isTRUE(parallel::detectCores(logical = TRUE) >= 4L)) {
    expect_identical(fastbiodiv:::.fb_resolve_threads(4L), 4L)
  }

  # Real PSOCK worker auto-clamp via commandArgs(FALSE) RSOCK / MASTER= detection
  Sys.unsetenv("ESMVERSE_PSOCK_WORKER")
  Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
  cl <- parallel::makePSOCKcluster(1L)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  worker_res <- parallel::clusterCall(cl, function(lp) {
    .libPaths(lp)
    list(
      is_psock = fastbiodiv:::.fb_is_psock_worker(),
      threads  = fastbiodiv:::.fb_resolve_threads(4L)
    )
  }, .libPaths())[[1L]]
  expect_true(isTRUE(worker_res$is_psock))
  expect_identical(worker_res$threads, 1L)
})
