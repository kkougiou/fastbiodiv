# Spatially Constrained Tiled Block Curveball (`site_groups`)

make_f7_fixtures <- function() {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  set.seed(20260303L)
  n_sp <- 8L
  sp_names <- paste0("sp", seq_len(n_sp))

  tr1 <- ape::rtree(n_sp, tip.label = sp_names)
  tr2 <- tr1
  tr2$edge.length <- tr1$edge.length * seq(0.7, 1.4, length.out = length(tr1$edge.length))
  tr3 <- ape::rtree(n_sp, tip.label = sp_names)
  mt  <- structure(list(t1 = tr1, t2 = tr2, t3 = tr3), class = "multiPhylo")

  # 6 x 6 planar SpatRaster (36 cells) with clear spatial structure
  nr <- 6L
  nc <- 6L
  n_cells <- nr * nc
  r_base <- terra::rast(nrows = nr, ncols = nc, xmin = 0, xmax = 6000,
                        ymin = 0, ymax = 6000, crs = "EPSG:3857")
  xy <- terra::xyFromCell(r_base, seq_len(n_cells))

  bin_mat <- matrix(0L, nrow = n_cells, ncol = n_sp, dimnames = list(NULL, sp_names))
  prob_mat <- matrix(0.0, nrow = n_cells, ncol = n_sp, dimnames = list(NULL, sp_names))
  for (s in seq_len(n_sp)) {
    cx <- 1000 + ((s - 1L) %% 4L) * 1300
    cy <- 1500 + ((s - 1L) %/% 4L) * 3000
    d2 <- ((xy[, 1L] - cx)^2 + (xy[, 2L] - cy)^2) / (2500^2)
    p  <- exp(-d2) * stats::runif(n_cells, 0.55, 1.0)
    p[p < 0.25] <- 0.0
    prob_mat[, s] <- round(pmin(1.0, p), 4L)
    bin_mat[, s]  <- as.integer(p >= 0.42)
  }
  # Ensure at least one unoccupied cell and non-trivial occupancy across groups
  bin_mat[1L, ]  <- 0L
  prob_mat[1L, ] <- 0.0

  r_bin <- terra::rast(lapply(seq_len(n_sp), function(s) {
    r <- terra::rast(r_base)
    terra::values(r) <- bin_mat[, s]
    names(r) <- sp_names[s]
    r
  }))
  r_prob <- terra::rast(lapply(seq_len(n_sp), function(s) {
    r <- terra::rast(r_base)
    terra::values(r) <- prob_mat[, s]
    names(r) <- sp_names[s]
    r
  }))

  # Two balanced regional strata (west vs east)
  strata2 <- ifelse(xy[, 1L] < 3000, 1L, 2L)

  list(
    tr1 = tr1, mt = mt,
    bin_mat = bin_mat, prob_mat = prob_mat,
    r_bin = r_bin, r_prob = r_prob,
    xy = xy, strata2 = strata2
  )
}

test_that("grouped_trade_step_cpp preserves exact per-group ranges and cell multisets (binary + quantised, static + random tiles)", {
  fx <- make_f7_fixtures()
  occ_idx <- which(rowSums(fx$bin_mat) > 0L)
  B <- unname(fx$bin_mat[occ_idx, , drop = FALSE])
  nr <- nrow(B)
  nc <- ncol(B)

  # 1. Static strata including a singleton stratum (group 2 has 1 row)
  g_stat <- rep(0L, nr)
  g_stat[seq_len(nr) > (nr %/% 2L)] <- 1L
  g_stat[nr] <- 2L
  res_bin <- fastbiodiv:::grouped_trade_step_cpp(
    bin_mat = B, n_bins = 2L, group_mode = 1L,
    site_groups0 = g_stat, n_site_groups = 3L,
    occ_x = numeric(0), occ_y = numeric(0),
    tile_dx = 0.0, tile_dy = 0.0, n_trades = 500L, seed = 42L
  )
  M_bin <- res_bin$mat
  expect_identical(rowSums(M_bin), rowSums(B))
  for (g in 0:2) {
    idx <- which(g_stat == g)
    expect_identical(colSums(M_bin[idx, , drop = FALSE]),
                     colSums(B[idx, , drop = FALSE]))
  }
  # Singleton row untouched; non-singleton groups actually traded
  expect_identical(M_bin[nr, ], B[nr, ])
  expect_false(identical(M_bin, B))

  # 2. Quantised (4 bins: 0..3) static strata with pairs, triples, and singleton
  set.seed(111L)
  Q <- matrix(sample(0:3, nr * nc, replace = TRUE, prob = c(0.4, 0.25, 0.2, 0.15)),
              nrow = nr, ncol = nc)
  res_q <- fastbiodiv:::grouped_trade_step_cpp(
    bin_mat = Q, n_bins = 4L, group_mode = 1L,
    site_groups0 = g_stat, n_site_groups = 3L,
    occ_x = numeric(0), occ_y = numeric(0),
    tile_dx = 0.0, tile_dy = 0.0, n_trades = 600L, seed = 99L
  )
  M_q <- res_q$mat
  for (i in seq_len(nr)) {
    expect_identical(sort(M_q[i, ]), sort(Q[i, ]))
  }
  for (g in 0:2) {
    idx <- which(g_stat == g)
    for (s in seq_len(nc)) {
      expect_identical(sort(M_q[idx, s]), sort(Q[idx, s]))
    }
  }
  expect_identical(M_q[nr, ], Q[nr, ])
  expect_false(identical(M_q, Q))

  # 3. Per-replicate random grid (mode 2) and random hex (mode 3) preserve exact per-tile invariants
  ox <- fx$xy[occ_idx, 1L]
  oy <- fx$xy[occ_idx, 2L]
  for (gmode in c(2L, 3L)) {
    rb1 <- fastbiodiv:::grouped_trade_step_cpp(
      bin_mat = B, n_bins = 2L, group_mode = gmode,
      site_groups0 = integer(0), n_site_groups = 0L,
      occ_x = ox, occ_y = oy, tile_dx = 3000.0, tile_dy = 3000.0,
      n_trades = 400L, seed = 101L
    )
    rb2 <- fastbiodiv:::grouped_trade_step_cpp(
      bin_mat = B, n_bins = 2L, group_mode = gmode,
      site_groups0 = integer(0), n_site_groups = 0L,
      occ_x = ox, occ_y = oy, tile_dx = 3000.0, tile_dy = 3000.0,
      n_trades = 400L, seed = 202L
    )
    expect_identical(rowSums(rb1$mat), rowSums(B))
    for (g in unique(rb1$groups)) {
      idx <- which(rb1$groups == g)
      expect_identical(colSums(rb1$mat[idx, , drop = FALSE]),
                       colSums(B[idx, , drop = FALSE]))
    }
    expect_false(identical(rb1$groups, rb2$groups))

    rq1 <- fastbiodiv:::grouped_trade_step_cpp(
      bin_mat = Q, n_bins = 4L, group_mode = gmode,
      site_groups0 = integer(0), n_site_groups = 0L,
      occ_x = ox, occ_y = oy, tile_dx = 3000.0, tile_dy = 3000.0,
      n_trades = 400L, seed = 303L
    )
    for (i in seq_len(nr)) {
      expect_identical(sort(rq1$mat[i, ]), sort(Q[i, ]))
    }
    for (g in unique(rq1$groups)) {
      idx <- which(rq1$groups == g)
      for (s in seq_len(nc)) {
        expect_identical(sort(rq1$mat[idx, s]), sort(Q[idx, s]))
      }
    }
  }
})

test_that("site_groups = NULL remains bit-identical to baseline in biodiv_canape and biodiv_canape_prob", {
  strip_meta <- function(x) { attr(x, "esmverse_meta") <- NULL; x }
  fx <- make_f7_fixtures()

  c_base <- biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                          thin_trades = 20L, n_chains = 4L, include_rpd = TRUE,
                          seed = 77L, n_threads = 1L)
  c_null <- biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                          thin_trades = 20L, n_chains = 4L, include_rpd = TRUE,
                          seed = 77L, n_threads = 1L, site_groups = NULL)
  expect_identical(strip_meta(c_null), strip_meta(c_base))
  expect_identical(c_null$metadata$site_groups_mode, "unconstrained")
  expect_true(is.na(c_null$metadata$n_site_groups))

  # Full-object comparisons need the same workspace budget on every call.
  cm_base <- biodiv_canape(fx$bin_mat, fx$mt, ram_budget_mb = 256,
                           n_rand = 39L, burnin_trades = 80L,
                           thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L)
  cm_null <- biodiv_canape(fx$bin_mat, fx$mt, ram_budget_mb = 256,
                           n_rand = 39L, burnin_trades = 80L,
                           thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L,
                           site_groups = NULL)
  expect_identical(strip_meta(cm_null), strip_meta(cm_base))

  p_base <- biodiv_canape_prob(fx$prob_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                               thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L)
  p_null <- biodiv_canape_prob(fx$prob_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                               thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L,
                               site_groups = NULL)
  expect_identical(strip_meta(p_null), strip_meta(p_base))
  expect_identical(p_null$metadata$site_groups_mode, "unconstrained")
  expect_true(is.na(p_null$metadata$n_site_groups))

  pm_base <- biodiv_canape_prob(fx$prob_mat, fx$mt, ram_budget_mb = 256,
                                n_rand = 39L, burnin_trades = 80L,
                                thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L)
  pm_null <- biodiv_canape_prob(fx$prob_mat, fx$mt, ram_budget_mb = 256,
                                n_rand = 39L, burnin_trades = 80L,
                                thin_trades = 20L, n_chains = 4L, seed = 77L, n_threads = 1L,
                                site_groups = NULL)
  expect_identical(strip_meta(pm_null), strip_meta(pm_base))
})

test_that("static site_groups works end-to-end (binary + prob, phylo + multiPhylo), blocks cross-group swaps, and warns on singletons", {
  strip_meta <- function(x) {
    attr(x, "esmverse_meta") <- NULL
    x$metadata$dequant_workers_limit <- NULL
    x
  }
  fx <- make_f7_fixtures()

  # Factor vs integer encoding produces identical outputs; 1T == 2T
  c1 <- biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                      thin_trades = 20L, n_chains = 4L, include_rpd = TRUE,
                      seed = 55L, n_threads = 1L, site_groups = fx$strata2)
  c2 <- biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                      thin_trades = 20L, n_chains = 4L, include_rpd = TRUE,
                      seed = 55L, n_threads = 2L,
                      site_groups = factor(paste0("region_", fx$strata2)))
  expect_identical(strip_meta(c1), strip_meta(c2))
  expect_identical(c1$metadata$site_groups_mode, "static")
  expect_identical(c1$metadata$n_site_groups, 2L)

  cm1 <- biodiv_canape(fx$bin_mat, fx$mt, ram_budget_mb = 256,
                       n_rand = 39L, burnin_trades = 80L,
                       thin_trades = 20L, n_chains = 4L, seed = 55L,
                       n_threads = 1L, site_groups = fx$strata2)
  cm2 <- biodiv_canape(fx$bin_mat, fx$mt, ram_budget_mb = 256,
                       n_rand = 39L, burnin_trades = 80L,
                       thin_trades = 20L, n_chains = 4L, seed = 55L,
                       n_threads = 2L, site_groups = fx$strata2)
  expect_identical(strip_meta(cm1), strip_meta(cm2))
  expect_equal(rowSums(cm1$cells[, c("P_Unoccupied", "P_NS", "P_Neo", "P_Paleo", "P_Mixed", "P_Super")]),
               rep(1.0, nrow(cm1$cells)), tolerance = 1e-12)

  # Probabilistic CANAPE: continuous (prob_union + max, cell + stratum) & strict binary
  for (crule in c("prob_union", "max")) {
    for (dq in c("cell", "stratum")) {
      p1 <- biodiv_canape_prob(fx$prob_mat, fx$tr1, clade_rule = crule, dequantize = dq,
                               n_rand = 39L, burnin_trades = 80L, thin_trades = 20L,
                               n_chains = 4L, seed = 66L, n_threads = 1L,
                               site_groups = fx$strata2)
      p2 <- biodiv_canape_prob(fx$prob_mat, fx$tr1, clade_rule = crule, dequantize = dq,
                               n_rand = 39L, burnin_trades = 80L, thin_trades = 20L,
                               n_chains = 4L, seed = 66L, n_threads = 2L,
                               site_groups = fx$strata2)
      expect_identical(strip_meta(p1), strip_meta(p2))
      expect_identical(p1$metadata$site_groups_mode, "static")

      pm1 <- biodiv_canape_prob(fx$prob_mat, fx$mt, ram_budget_mb = 256,
                                clade_rule = crule, dequantize = dq,
                                n_rand = 39L, burnin_trades = 80L, thin_trades = 20L,
                                n_chains = 4L, seed = 66L, n_threads = 1L,
                                site_groups = fx$strata2)
      pm2 <- biodiv_canape_prob(fx$prob_mat, fx$mt, ram_budget_mb = 256,
                                clade_rule = crule, dequantize = dq,
                                n_rand = 39L, burnin_trades = 80L, thin_trades = 20L,
                                n_chains = 4L, seed = 66L, n_threads = 2L,
                                site_groups = fx$strata2)
      expect_identical(strip_meta(pm1), strip_meta(pm2))
    }
  }
  pb1 <- biodiv_canape_prob(fx$bin_mat, fx$tr1, n_rand = 39L, burnin_trades = 80L,
                            thin_trades = 20L, n_chains = 4L, seed = 55L,
                            n_threads = 1L, site_groups = fx$strata2)
  expect_true(isTRUE(pb1$metadata$binary_dispatch))
  expect_identical(pb1$metadata$site_groups_mode, "static")

  # End-to-end cross-group isolation check: 2 groups each with identical rows => zero swaps possible
  M_iso <- rbind(
    c(1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L),
    c(1L, 1L, 0L, 0L, 0L, 0L, 0L, 0L),
    c(0L, 0L, 1L, 1L, 0L, 0L, 0L, 0L),
    c(0L, 0L, 1L, 1L, 0L, 0L, 0L, 0L)
  )
  colnames(M_iso) <- colnames(fx$bin_mat)
  expect_warning(
    iso_res <- biodiv_canape(M_iso, fx$tr1, n_rand = 29L, burnin_trades = 100L,
                             thin_trades = 20L, n_chains = 2L, seed = 13L,
                             site_groups = c(1L, 1L, 2L, 2L)),
    "0 effective trades"
  )
  expect_true(all(iso_res$cells$p_pe_o_hi == 1.0))
  expect_true(all(iso_res$cells$p_pe_a_hi == 1.0))
  expect_identical(iso_res$metadata$null_diagnostics$effective_trades, 0)
  expect_identical(iso_res$metadata$null_diagnostics$frozen_cell_fraction, 1.0)

  # Singleton stratum triggers clean warning in both functions
  g_sing <- fx$strata2
  g_sing[nrow(fx$bin_mat)] <- 99L
  expect_warning(
    biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 19L, burnin_trades = 40L,
                  thin_trades = 10L, n_chains = 2L, site_groups = g_sing),
    "fewer than 2 occupied cells"
  )
  expect_warning(
    biodiv_canape_prob(fx$prob_mat, fx$tr1, n_rand = 19L, burnin_trades = 40L,
                       thin_trades = 10L, n_chains = 2L, site_groups = g_sing),
    "fewer than 2 occupied cells"
  )
})

test_that("per-replicate random_grid and random_hex tilings run on SpatRaster (phylo + multiPhylo) with 1T == 2T and unchanged RNG", {
  fx <- make_f7_fixtures()

  set.seed(12345L)
  seed_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  specs <- list(
    list(mode = "random_grid", cell_size = 3000),
    list(mode = "random_grid", n_tiles = 4L),
    list(mode = "random_hex",  cell_size = 3000),
    list(mode = "random_hex",  n_tiles = 4L)
  )
  for (sp in specs) {
    # Binary single phylo + as_raster
    c1 <- biodiv_canape(fx$r_bin, fx$tr1, n_rand = 29L, burnin_trades = 60L,
                        thin_trades = 15L, n_chains = 4L, as_raster = TRUE,
                        seed = 81L, n_threads = 1L, site_groups = sp)
    c2 <- biodiv_canape(fx$r_bin, fx$tr1, n_rand = 29L, burnin_trades = 60L,
                        thin_trades = 15L, n_chains = 4L, as_raster = TRUE,
                        seed = 81L, n_threads = 2L, site_groups = sp)
    expect_identical(c1$cells, c2$cells)
    expect_identical(c1$metadata$site_groups_mode, sp$mode)
    expect_true(is.na(c1$metadata$n_site_groups))
    expect_s4_class(c1$raster, "SpatRaster")

    # Binary multiPhylo + tree_block invariance
    cm1 <- biodiv_canape(fx$r_bin, fx$mt, n_rand = 29L, burnin_trades = 60L,
                         thin_trades = 15L, n_chains = 4L, tree_block = 1L,
                         as_raster = TRUE, seed = 82L, n_threads = 1L,
                         site_groups = sp)
    cm2 <- biodiv_canape(fx$r_bin, fx$mt, n_rand = 29L, burnin_trades = 60L,
                         thin_trades = 15L, n_chains = 4L, tree_block = 4L,
                         as_raster = TRUE, seed = 82L, n_threads = 2L,
                         site_groups = sp)
    expect_identical(cm1$cells, cm2$cells)
    expect_s4_class(cm1$raster, "SpatRaster")

    # Probabilistic single phylo & multiPhylo
    p1 <- biodiv_canape_prob(fx$r_prob, fx$tr1, n_rand = 29L, burnin_trades = 60L,
                             thin_trades = 15L, n_chains = 4L, seed = 83L,
                             n_threads = 1L, site_groups = sp)
    p2 <- biodiv_canape_prob(fx$r_prob, fx$tr1, n_rand = 29L, burnin_trades = 60L,
                             thin_trades = 15L, n_chains = 4L, seed = 83L,
                             n_threads = 2L, site_groups = sp)
    expect_identical(p1$cells, p2$cells)

    pm1 <- biodiv_canape_prob(fx$r_prob, fx$mt, n_rand = 29L, burnin_trades = 60L,
                              thin_trades = 15L, n_chains = 4L, tree_block = 1L,
                              seed = 84L, n_threads = 1L, site_groups = sp)
    pm2 <- biodiv_canape_prob(fx$r_prob, fx$mt, n_rand = 29L, burnin_trades = 60L,
                              thin_trades = 15L, n_chains = 4L, tree_block = 4L,
                              seed = 84L, n_threads = 2L, site_groups = sp)
    expect_identical(pm1$cells, pm2$cells)
  }

  # Deterministic C++17 calls never mutate caller .Random.seed
  seed_after <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  expect_identical(seed_after, seed_before)
})

test_that("1T == 8T bit-identity across static, random_grid, and random_hex in binary and probabilistic CANAPE", {
  testthat::skip_on_cran()
  fx <- make_f7_fixtures()

  modes <- list(
    fx$strata2,
    list(mode = "random_grid", cell_size = 3000),
    list(mode = "random_hex",  cell_size = 3000)
  )
  strip_meta <- function(x) {
    attr(x, "esmverse_meta") <- NULL
    x$metadata$dequant_workers_limit <- NULL
    x
  }
  for (sg in modes) {
    c1 <- biodiv_canape(fx$r_bin, fx$tr1, n_rand = 47L, burnin_trades = 80L,
                        thin_trades = 20L, n_chains = 8L, include_rpd = TRUE,
                        seed = 901L, n_threads = 1L, site_groups = sg)
    c8 <- biodiv_canape(fx$r_bin, fx$tr1, n_rand = 47L, burnin_trades = 80L,
                        thin_trades = 20L, n_chains = 8L, include_rpd = TRUE,
                        seed = 901L, n_threads = 8L, site_groups = sg)
    expect_identical(strip_meta(c1), strip_meta(c8))
    expect_identical(attr(c1, "esmverse_meta")$n_threads, 1L)
    expect_identical(attr(c8, "esmverse_meta")$n_threads, fastbiodiv:::.fb_resolve_threads(8L))

    cm1 <- biodiv_canape(fx$r_bin, fx$mt, ram_budget_mb = 256,
                         n_rand = 47L, burnin_trades = 80L,
                         thin_trades = 20L, n_chains = 8L, include_rpd = TRUE,
                         return_per_tree = TRUE, seed = 902L, n_threads = 1L,
                         site_groups = sg)
    cm8 <- biodiv_canape(fx$r_bin, fx$mt, ram_budget_mb = 256,
                         n_rand = 47L, burnin_trades = 80L,
                         thin_trades = 20L, n_chains = 8L, include_rpd = TRUE,
                         return_per_tree = TRUE, seed = 902L, n_threads = 8L,
                         site_groups = sg)
    expect_identical(strip_meta(cm1), strip_meta(cm8))

    p1 <- biodiv_canape_prob(fx$r_prob, fx$tr1, clade_rule = "prob_union",
                             dequantize = "stratum", n_rand = 47L,
                             burnin_trades = 80L, thin_trades = 20L,
                             n_chains = 8L, seed = 903L, n_threads = 1L,
                             site_groups = sg)
    p8 <- biodiv_canape_prob(fx$r_prob, fx$tr1, clade_rule = "prob_union",
                             dequantize = "stratum", n_rand = 47L,
                             burnin_trades = 80L, thin_trades = 20L,
                             n_chains = 8L, seed = 903L, n_threads = 8L,
                             site_groups = sg)
    expect_identical(strip_meta(p1), strip_meta(p8))

    pm1 <- biodiv_canape_prob(fx$r_prob, fx$mt, ram_budget_mb = 256,
                              clade_rule = "max",
                              dequantize = "cell", n_rand = 47L,
                              burnin_trades = 80L, thin_trades = 20L,
                              n_chains = 8L, return_per_tree = TRUE,
                              seed = 904L, n_threads = 1L, site_groups = sg)
    pm8 <- biodiv_canape_prob(fx$r_prob, fx$mt, ram_budget_mb = 256,
                              clade_rule = "max",
                              dequantize = "cell", n_rand = 47L,
                              burnin_trades = 80L, thin_trades = 20L,
                              n_chains = 8L, return_per_tree = TRUE,
                              seed = 904L, n_threads = 8L, site_groups = sg)
    expect_identical(strip_meta(pm1), strip_meta(pm8))
  }
})

test_that("site_groups validation rejects malformed strata, non-spatial tiling, and defunct distance-decay weights", {
  fx <- make_f7_fixtures()
  d_mat <- as.matrix(stats::dist(fx$xy))
  d_obj <- stats::dist(fx$xy)

  bad_specs <- list(
    rep(1L, 5L),                                             # wrong length
    c(NA_integer_, fx$strata2[-1L]),                         # NA
    c(Inf, as.numeric(fx$strata2[-1L])),                     # Inf
    c(1.5, as.numeric(fx$strata2[-1L])),                     # fractional numeric
    d_obj,                                                   # defunct dist object
    d_mat,                                                   # defunct distance matrix
    list(mode = "distance_decay", cell_size = 1000),         # defunct mode
    list(mode = "random_grid", cell_size = 1000, wt_row = rep(1, 36)),
    list(mode = "random_grid", cell_size = 1000, weights = d_mat),
    list(mode = "random_grid", cell_size = 1000, decay = 0.5),
    list(mode = "random_grid"),                              # missing cell_size/n_tiles
    list(mode = "random_grid", cell_size = -10),             # negative cell_size
    list(mode = "random_hex",  cell_size = c(1000, 2000)),   # non-scalar hex size
    list(mode = "random_grid", n_tiles = 0L),                # non-positive n_tiles
    list(mode = "random_grid", cell_size = 1000, bogus = 1)  # unknown field
  )
  for (bs in bad_specs) {
    expect_error(biodiv_canape(fx$r_bin, fx$tr1, n_rand = 19L, site_groups = bs))
    expect_error(biodiv_canape_prob(fx$r_prob, fx$tr1, n_rand = 19L, site_groups = bs))
  }

  # Random tiling on plain non-spatial matrix fails informatively
  expect_error(
    biodiv_canape(fx$bin_mat, fx$tr1, n_rand = 19L,
                  site_groups = list(mode = "random_grid", cell_size = 1000)),
    "requires spatial coordinates"
  )
  expect_error(
    biodiv_canape_prob(fx$prob_mat, fx$tr1, n_rand = 19L,
                       site_groups = list(mode = "random_hex", n_tiles = 4L)),
    "requires spatial coordinates"
  )
})
