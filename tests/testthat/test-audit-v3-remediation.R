test_that("biodiv_pa_coverage repairs bowtie rings by default and C++ rejects invalid rings", {
  r <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000, crs = "EPSG:3035")
  terra::values(r) <- 1L
  dom <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, xmax = 1000, ymin = 0, ymax = 1000), crs = 3035)))

  # Symmetric bowtie (area = 2 * 0.5 * 500 * 1000 = 500,000 m^2 = 0.5 km^2; signed shoelace = 0)
  bowtie_sym <- sf::st_polygon(list(rbind(
    c(0, 0), c(1000, 1000), c(1000, 0), c(0, 1000), c(0, 0)
  )))
  pa_sym <- sf::st_sf(geometry = sf::st_sfc(bowtie_sym, crs = 3035))

  # Default make_valid = TRUE repairs the bowtie and yields exact 0.5 km^2 (50%)
  res_sym <- biodiv_pa_coverage(r, domain_poly = dom, pa_polys = list(Bowtie = pa_sym))
  expect_lt(abs(res_sym$pa_overlap_km2[1L] - 0.5), 1e-6)
  expect_lt(abs(res_sym$pa_coverage_pct[1L] - 50.0), 1e-4)

  # Asymmetric bowtie also repairs accurately under default make_valid = TRUE
  bowtie_asym <- sf::st_polygon(list(rbind(
    c(0, 0), c(1000, 1000), c(1000, 200), c(0, 800), c(0, 0)
  )))
  pa_asym <- sf::st_sf(geometry = sf::st_sfc(bowtie_asym, crs = 3035))
  res_asym <- biodiv_pa_coverage(r, domain_poly = dom, pa_polys = list(Asym = pa_asym))
  expect_gt(res_asym$pa_overlap_km2[1L], 0.35)
  expect_lt(res_asym$pa_overlap_km2[1L], 0.45)

  # Bypassing R repair (make_valid = FALSE) triggers C++ self-intersection guard
  expect_error(
    biodiv_pa_coverage(r, domain_poly = dom, pa_polys = list(Bowtie = pa_sym), make_valid = FALSE),
    "self-intersecting|non-simple|make_valid"
  )
})

test_that("Gower distance returns NA_real_ for zero shared traits and fails loudly", {
  tr <- data.frame(
    t1 = c(1.0, NA_real_, 2.0),
    t2 = c(NA_real_, 5.0, 3.0),
    row.names = c("sp1", "sp2", "sp3")
  )
  D <- fastbiodiv:::.fb_gower_dist(tr)
  expect_true(is.na(D["sp1", "sp2"]))
  expect_true(is.na(D["sp2", "sp1"]))
  expect_identical(unname(diag(D)), c(0, 0, 0))
  expect_true(is.finite(D["sp1", "sp3"]))

  comm <- matrix(c(1, 1, 1, 1, 0, 1), nrow = 2L, ncol = 3L,
                 dimnames = list(c("s1", "s2"), c("sp1", "sp2", "sp3")))
  expect_error(
    biodiv_functional(comm, tr, dist_method = "gower"),
    "no shared non-missing traits|NA"
  )
  expect_error(
    biodiv_ses_functional(comm, tr, null_model = "trait_shuffle", n_rand = 9L),
    "no shared non-missing traits|NA"
  )
})

test_that("bioregions_k_diag_cpp excludes NA-cluster sites so k = 1 gives explained_var == 0", {
  set.seed(11)
  n <- 10L
  D <- as.matrix(stats::dist(matrix(stats::rnorm(n * 3L), nrow = n)))
  cl_mat <- matrix(c(
    c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, NA_integer_),
    c(1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, NA_integer_)
  ), nrow = n, ncol = 2L)
  diag_df <- fastbiodiv:::bioregions_k_diag_cpp(D, cl_mat, c(1L, 2L), n_threads = 1L)
  expect_equal(diag_df$explained_var[1L], 0.0, tolerance = 1e-12)
  expect_gte(diag_df$explained_var[2L], 0.0)
  expect_lte(diag_df$explained_var[2L], 1.0)
})

test_that("SES functional returns NA for nv < 2 and uses scale-invariant tie tolerance", {
  # Construct 2 sites, 4 species with tiny trait scale (~1e-13)
  comm <- matrix(c(
    1L, 1L, 0L, 0L,
    0L, 0L, 1L, 1L
  ), nrow = 2L, ncol = 4L, byrow = TRUE,
  dimnames = list(c("s1", "s2"), paste0("sp", 1:4)))
  tr_tiny <- data.frame(
    t1 = c(1e-13, 2e-13, 5e-13, 6e-13),
    row.names = paste0("sp", 1:4)
  )
  # n_rand = 1L => nv == 1 finite draw => null_sd and SES MUST be NA_real_ (not 0.0!)
  sf1 <- biodiv_ses_functional(comm, tr_tiny, null_model = "trait_shuffle",
                               metrics = "CWM", scale_traits = FALSE,
                               n_rand = 1L, seed = 17L, n_threads = 1L)
  expect_true(all(is.na(sf1$cwm$CWM_t1_null_sd)))
  expect_true(all(is.na(sf1$cwm$SES_CWM_t1)))

  # With n_rand = 19L on 1e-13-scale CWM, relative tie tol distinguishes 1.5e-13 vs 5.5e-13 cleanly!
  sf19 <- biodiv_ses_functional(comm, tr_tiny, null_model = "trait_shuffle",
                                metrics = "CWM", scale_traits = FALSE,
                                n_rand = 19L, seed = 17L, n_threads = 1L)
  expect_true(all(is.finite(sf19$cwm$SES_CWM_t1)))
  expect_lt(sf19$cwm$SES_CWM_t1[1L], 0)
  expect_gt(sf19$cwm$SES_CWM_t1[2L], 0)
  expect_lt(sf19$cwm$p_CWM_t1[1L], 1.0)
})

test_that("biodiv_gstar LOO Gi matches Ord & Getis (1995) and classifies Hotspot/Coldspot by perm_sign", {
  set.seed(22)
  vals <- c(
    10, 10, 9, 1, 1,
    10,  9, 8, 1, 2,
     9,  8, 5, 2, 1,
     1,  2, 2, 1, 1,
     1,  1, 1, 1, 1
  )
  r <- terra::rast(nrows = 5L, ncols = 5L, xmin = 0, xmax = 500, ymin = 0, ymax = 500, crs = "EPSG:3035")
  terra::values(r) <- vals

  res <- biodiv_gstar(r, directions = 4L, include_self = FALSE, nsim = 199L,
                      p_adjust = "none", alpha = 0.05, seed = 77L, n_threads = 1L)

  # Verify exact Ord & Getis (1995) LOO Gi for cell (row=1, col=1) -> index 1
  # 4-neighbors of cell 1 are cell 2 (val=10) and cell 6 (val=10)
  x_excl <- vals[-1L]
  n_m1 <- length(x_excl)
  xbar_i <- mean(x_excl)
  s2_i <- sum((x_excl - xbar_i)^2) / n_m1
  w_sum <- 2
  num <- (vals[2L] + vals[6L]) - w_sum * xbar_i
  den <- sqrt(s2_i) * sqrt((n_m1 * w_sum - w_sum^2) / (n_m1 - 1))
  expect_equal(res$cells$z[1L], num / den, tolerance = 1e-12)

  # High-Low inversion fixture: center cell has extreme high value (1000) surrounded by zeros
  # With include_self = FALSE, neighbors are all 0 => sum(w_ij x_j) = 0 (strictly cold neighbors)
  vals_hl <- rep(0, 25L)
  vals_hl[13L] <- 1000
  vals_hl[1L] <- 5
  vals_hl[25L] <- 5
  r_hl <- terra::rast(nrows = 5L, ncols = 5L, xmin = 0, xmax = 500, ymin = 0, ymax = 500, crs = "EPSG:3035")
  terra::values(r_hl) <- vals_hl
  res_hl <- biodiv_gstar(r_hl, directions = 8L, include_self = FALSE, nsim = 199L,
                         p_adjust = "none", alpha = 0.2, seed = 9L, n_threads = 1L)
  expect_false(identical(res_hl$cells$class[13L], "Hotspot"))
  expect_true(all(res_hl$cells$class[res_hl$cells$z < 0 & res_hl$cells$p_adj <= 0.2] %in% c("Coldspot", "Not significant")))
})

test_that("polytomy ES conservation, kilometre regex rejection, and bioregions tree warning", {
  # 1) Polytomy tree: sum(ES) MUST equal total tree length (sum(edge.length))
  tr_poly <- ape::read.tree(text = "((A:2,B:2,C:2):3,(D:1,E:1):4);")
  comm <- matrix(1L, nrow = 2L, ncol = 5L,
                 dimnames = list(c("s1", "s2"), tr_poly$tip.label))
  ev <- biodiv_evol_rates(comm, tr_poly, metrics = "DR", n_threads = 1L)
  es_vals <- 1 / ev$tip_rates$DR
  expect_equal(sum(es_vals), sum(tr_poly$edge.length), tolerance = 1e-12)

  # 2) Disparity rejects non-metre projected CRS ("kilometre") when radius_m is supplied
  r_km <- terra::rast(nrows = 4L, ncols = 4L, xmin = 0, xmax = 4, ymin = 0, ymax = 4,
                      crs = "+proj=laea +lat_0=40 +lon_0=20 +units=km +datum=WGS84")
  stk <- c(r_km, r_km)
  names(stk) <- c("sp1", "sp2")
  terra::values(stk) <- 1L
  traits <- data.frame(t1 = c(0, 1), row.names = c("sp1", "sp2"))
  expect_error(
    biodiv_beta_disparity(stk, traits, radius_m = 1000, n_threads = 1L),
    "metre"
  )

  # 3) biodiv_bioregions warns explicitly if n_occ > max_sites drops phylogeny
  set.seed(33)
  tr6 <- ape::rtree(6L)
  B <- matrix(sample(0:1, 60L, replace = TRUE, prob = c(0.3, 0.7)), nrow = 10L, ncol = 6L,
              dimnames = list(paste0("s", 1:10), tr6$tip.label))
  B[rowSums(B) == 0L, 1L] <- 1L
  expect_warning(
    biodiv_bioregions(B, tree = tr6, k = 2L, max_sites = 5L, n_threads = 1L),
    "phylogeny.*dropped|taxonomic"
  )
})

test_that("multiPhylo rejects unrooted or duplicate-tip trees and spatial_swap guards zero sd", {
  tr_unrooted <- ape::unroot(ape::rtree(6L))
  mp_unrooted <- structure(list(tr_unrooted, tr_unrooted), class = "multiPhylo")
  B <- matrix(1L, nrow = 6L, ncol = 6L, dimnames = list(paste0("s", 1:6), tr_unrooted$tip.label))
  B[1L, 1L] <- 0L
  expect_error(biodiv_canape(B, mp_unrooted, n_rand = 9L, n_threads = 1L), "rooted")

  tr_dup <- ape::rtree(6L)
  tr_dup$tip.label[2L] <- tr_dup$tip.label[1L]
  mp_dup <- structure(list(tr_dup), class = "multiPhylo")
  expect_error(biodiv_canape(B, mp_dup, n_rand = 9L, n_threads = 1L), "unique.*tip labels")

  # Constant richness / identical rows => spatial_swap has zero variance => SES must be NA_real_
  tr4 <- ape::rtree(4L)
  r_const <- terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 300, ymin = 0, ymax = 300, crs = "EPSG:3035")
  stk4 <- c(r_const, r_const, r_const, r_const)
  names(stk4) <- tr4$tip.label
  terra::values(stk4) <- 1L
  ses_const <- biodiv_ses_phylo(stk4, tr4, metrics = "PD", null_model = "spatial_swap",
                                n_rand = 9L, n_chains = 1L, seed = 5L, n_threads = 1L)
  expect_true(all(is.na(ses_const$metrics$PD_ses)))
})

test_that("streaming alpha_bitset_cpp is 1T == 2T bit-identical and quantize_cycle_trade supports >16 bins", {
  set.seed(44)
  n_cells <- 3000L
  n_sp <- 12L
  tr <- ape::rtree(n_sp)
  B <- matrix(sample(0:1, n_cells * n_sp, replace = TRUE, prob = c(0.6, 0.4)),
              nrow = n_cells, ncol = n_sp,
              dimnames = list(paste0("c", seq_len(n_cells)), tr$tip.label))
  a1 <- biodiv_alpha(B, tree = tr, n_threads = 1L)
  a2 <- biodiv_alpha(B, tree = tr, n_threads = 2L)
  expect_identical(a1$metrics, a2$metrics)

  # quantize_trade_step_cpp with n_bins = 16 (full 16-bin cycle) preserves row and column bin histograms exactly
  bins <- matrix(sample(0:15, 40L * 16L, replace = TRUE), nrow = 40L, ncol = 16L)
  out <- fastbiodiv:::quantize_trade_step_cpp(bins, n_bins = 16L, n_trades = 200L, seed = 99L)
  expect_identical(t(apply(out + 1L, 1L, tabulate, nbins = 16L)),
                   t(apply(bins + 1L, 1L, tabulate, nbins = 16L)))
  expect_identical(apply(out + 1L, 2L, tabulate, nbins = 16L),
                   apply(bins + 1L, 2L, tabulate, nbins = 16L))
})

test_that("OpenMP-active grid (>=2048 cells) is 1T == 2T bit-identical and null swaps randomize sites", {
  set.seed(55)
  n_cells <- 2200L
  n_sp <- 8L
  tr <- ape::rtree(n_sp)
  B <- matrix(sample(0:1, n_cells * n_sp, replace = TRUE, prob = c(0.65, 0.35)),
              nrow = n_cells, ncol = n_sp,
              dimnames = list(paste0("c", seq_len(n_cells)), tr$tip.label))
  a1 <- biodiv_alpha(B, tree = tr, n_threads = 1L)
  a2 <- biodiv_alpha(B, tree = tr, n_threads = 2L)
  expect_identical(a1$metrics, a2$metrics)

  # Genuine null-swap test: verify curveball null changes the matrix while preserving row/col sums
  B_sub <- B[1:80, , drop = FALSE]
  B_sub <- B_sub[rowSums(B_sub) > 0L & rowSums(B_sub) < ncol(B_sub), , drop = FALSE]
  packed <- fastbiodiv:::pack_matrix_u64_cpp(B_sub)
  swapped_raw <- fastbiodiv:::curveball_step_cpp(packed, nrow(B_sub), ncol(B_sub),
                                                 n_trades = 500L, seed = 12345L)
  B_swap <- matrix(0L, nrow(B_sub), ncol(B_sub))
  for (s in seq_len(ncol(B_sub))) {
    B_swap[, s] <- fastbiodiv:::unpack_species_u64_cpp(swapped_raw, nrow(B_sub), ncol(B_sub), s)
  }
  expect_identical(rowSums(B_swap), unname(rowSums(B_sub)))
  expect_identical(colSums(B_swap), unname(colSums(B_sub)))
  expect_false(identical(unname(B_swap), unname(B_sub)))
})

test_that("thread capping under _R_CHECK_LIMIT_CORES_, path traversal guard, and endemism_change threading", {
  old_lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc  <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_lim)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_lim)
    if (is.na(old_nc))  Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)

  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastbiodiv:::.fb_resolve_threads(8L), 2L)
  expect_identical(fastbiodiv:::.fb_resolve_threads(1L), 1L)
  Sys.setenv("NOT_CRAN" = "true")
  expect_identical(fastbiodiv:::.fb_resolve_threads(8L), 8L)

  # Path traversal guard in .fb_sanitize_id()
  expect_error(fastbiodiv:::.fb_sanitize_id(".."), "path traversal|empty token")
  expect_error(fastbiodiv:::.fb_sanitize_id("../escape"), "path traversal|empty token")
  expect_error(fastbiodiv:::.fb_sanitize_id("..."), "path traversal|empty token")
  expect_identical(fastbiodiv:::.fb_sanitize_id("a/b"), "a_b")
  expect_identical(fastbiodiv:::.fb_sanitize_id("ssp245_2050"), "ssp245_2050")

  # biodiv_endemism_weighted_change threads binary range computation cleanly (1T == 2T)
  set.seed(66)
  tr6 <- ape::rtree(6L)
  B0 <- matrix(sample(0:1, 60L, replace = TRUE), nrow = 10L, ncol = 6L,
               dimnames = list(paste0("c", 1:10), tr6$tip.label))
  B1 <- matrix(sample(0:1, 60L, replace = TRUE), nrow = 10L, ncol = 6L,
               dimnames = list(paste0("c", 1:10), tr6$tip.label))
  ec1 <- biodiv_endemism_weighted_change(B0, B1, tree = tr6, n_threads = 1L)
  ec2 <- biodiv_endemism_weighted_change(B0, B1, tree = tr6, n_threads = 2L)
  expect_identical(ec1$metrics, ec2$metrics)
  expect_identical(ec1$summary, ec2$summary)
  expect_identical(ec2$metadata$binary_range_threads, 2L)
})
