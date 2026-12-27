test_that("biodiv_pairwise_beta matches exact Simpson, Sorensen, nestedness, Jaccard (taxo & phylo)", {
  set.seed(11)
  n_sp <- 12L
  sp_nms <- paste0("sp_", seq_len(n_sp))
  tr <- ape::rtree(n_sp, tip.label = sp_nms)
  mat <- matrix(0L, nrow = 20L, ncol = n_sp, dimnames = list(NULL, sp_nms))
  # Structured 3-zone assemblage
  mat[1:7,  1:5]  <- 1L
  mat[8:14, 5:9]  <- 1L
  mat[15:20, 8:12] <- 1L

  d_sim <- as.matrix(biodiv_pairwise_beta(mat, metric = "simpson", n_threads = 2L))
  d_sor <- as.matrix(biodiv_pairwise_beta(mat, metric = "sorensen", n_threads = 2L))
  d_nes <- as.matrix(biodiv_pairwise_beta(mat, metric = "nestedness", n_threads = 2L))
  d_jac <- as.matrix(biodiv_pairwise_beta(mat, metric = "jaccard", n_threads = 2L))

  # Analytical hand-check: site 1 (sp 1:5) vs site 8 (sp 5:9) -> a=1, b=4, c=4
  expect_equal(d_sim[1, 8], 4 / (1 + 4), tolerance = 1e-12)
  expect_equal(d_sor[1, 8], 8 / (2 + 8), tolerance = 1e-12)
  expect_equal(d_nes[1, 8], 0.0, tolerance = 1e-12)
  expect_equal(d_jac[1, 8], 8 / 9, tolerance = 1e-12)
  # Identical sites -> 0 dissimilarity
  expect_equal(d_sim[1, 2], 0.0, tolerance = 1e-12)
  # Baselga additive identity: Bsor == Bsim + Bnes everywhere
  expect_equal(d_sor, d_sim + d_nes, tolerance = 1e-12)

  # Phylogenetic pairwise beta: 1T vs 2T exact parity & Baselga identity
  dp_sor1 <- as.matrix(biodiv_pairwise_beta(mat, tree = tr, metric = "sorensen", n_threads = 1L))
  dp_sor2 <- as.matrix(biodiv_pairwise_beta(mat, tree = tr, metric = "sorensen", n_threads = 2L))
  dp_sim2 <- as.matrix(biodiv_pairwise_beta(mat, tree = tr, metric = "simpson", n_threads = 2L))
  dp_nes2 <- as.matrix(biodiv_pairwise_beta(mat, tree = tr, metric = "nestedness", n_threads = 2L))
  expect_equal(dp_sor1, dp_sor2, tolerance = 1e-14)
  expect_equal(dp_sor2, dp_sim2 + dp_nes2, tolerance = 1e-12)
})

test_that("biodiv_bioregions recovers clear 3-bioregion structure with PCoA RGB colors and IndVal", {
  r <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 0, ymax = 12, crs = "EPSG:3857")
  sp_nms <- paste0("sp_", 1:9)
  lyrs <- lapply(1:9, function(s) {
    m <- matrix(0L, 12, 12)
    if (s <= 3) m[1:4, ]  <- 1L
    else if (s <= 6) m[5:8, ] <- 1L
    else m[9:12, ] <- 1L
    terra::setValues(r, as.integer(t(m)))
  })
  st <- terra::rast(lyrs); names(st) <- sp_nms

  br <- biodiv_bioregions(st, metric = "simpson", k = 3L, as_raster = TRUE, n_threads = 2L)
  expect_s3_class(br, "biodiv_bioregions")
  expect_equal(br$k, 3L)
  expect_equal(length(br$bioregion_colors), 3L)
  expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", br$bioregion_colors)))
  expect_equal(sort(br$bioregion_summary$n_cells), c(48L, 48L, 48L))
  expect_true(all(br$indval$indval == 1.0))
  expect_true(inherits(br$raster, "SpatRaster"))

  # Auto-k & subsampling path (max_sites = 40 < 144)
  br_sub <- biodiv_bioregions(st, metric = "simpson", k = 3L, max_sites = 40L, seed = 5L)
  expect_equal(sort(br_sub$bioregion_summary$n_cells), c(48L, 48L, 48L))
})

test_that("biodiv_beta_spatial computes exact 3x3 moving-window TBD and PBD", {
  set.seed(21)
  r <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8, ymin = 0, ymax = 8, crs = "EPSG:3857")
  sp_nms <- paste0("sp_", 1:6)
  tr <- ape::rtree(6, tip.label = sp_nms)
  # Left half has sp 1:3, right half has sp 4:6 -> sharp turnover ecotone along cols 4-5!
  lyrs <- lapply(1:6, function(s) {
    m <- matrix(0L, 8, 8)
    if (s <= 3) m[, 1:4] <- 1L else m[, 5:8] <- 1L
    terra::setValues(r, as.integer(t(m)))
  })
  st <- terra::rast(lyrs); names(st) <- sp_nms

  sb1 <- biodiv_beta_spatial(st, tree = tr, radius_cells = 1L, family = "jaccard", as_raster = TRUE, n_threads = 1L)
  sb2 <- biodiv_beta_spatial(st, tree = tr, radius_cells = 1L, family = "jaccard", as_raster = FALSE, n_threads = 2L)
  expect_equal(sb1$metrics, sb2$metrics, tolerance = 1e-14)
  expect_true(inherits(sb1$raster, "SpatRaster"))

  # Interior cells (col 2) have 0 turnover against all 8 neighbours; ecotone (col 4) has 3/8 = 0.375!
  m_tbd <- matrix(terra::values(sb1$raster[["TBD_total"]], mat = FALSE), 8, 8, byrow = TRUE)
  expect_equal(m_tbd[4, 2], 0.0, tolerance = 1e-12)
  expect_equal(m_tbd[4, 4], 3 / 8, tolerance = 1e-12)
  expect_equal(sb1$metrics$TBD_total, sb1$metrics$TBD_repl + sb1$metrics$TBD_rich, tolerance = 1e-12)
  expect_equal(sb1$metrics$PBD_total, sb1$metrics$PBD_repl + sb1$metrics$PBD_rich, tolerance = 1e-12)
})
