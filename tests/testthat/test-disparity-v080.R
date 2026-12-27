test_that("sum_variances is the epm disparity definition", {
  occupancy <- matrix(
    c(1, 1, 1, 1, 0, 0),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  traits <- matrix(
    c(0, 0, 2, 0, 0, 2),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(c("sp_a", "sp_b", "sp_c"), c("trait_x", "trait_y"))
  )
  result <- biodiv_disparity(
    occupancy,
    traits,
    metrics = c("sum_variances", "mean_pairwise_dist", "centroid_dist"),
    n_threads = 1L
  )
  expect_equal(result$metrics$sum_variances[1L], 8 / 3, tolerance = 1e-14)
  expect_equal(
    result$metrics$mean_pairwise_dist[1L],
    (2 + 2 + sqrt(8)) / 3,
    tolerance = 1e-14
  )
  expect_equal(result$metrics$centroid_dist[1L], (sqrt(8) + 2 * sqrt(20)) / 9, tolerance = 1e-14)
  expect_true(is.na(result$metrics$sum_variances[2L]))
})

test_that("univariate summaries and partial missingness are explicit", {
  occupancy <- matrix(
    c(1, 1, 1, 1, 0, 0),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  traits <- c(sp_a = 0, sp_b = 2, sp_c = 4)
  result <- biodiv_disparity(
    occupancy,
    traits,
    metrics = c("mean", "variance", "sd", "range", "iqr"),
    n_threads = 1L
  )
  expect_equal(result$metrics$mean[1L], 2)
  expect_equal(result$metrics$variance[1L], 4)
  expect_equal(result$metrics$sd[1L], 2)
  expect_equal(result$metrics$range[1L], 4)
  expect_equal(result$metrics$iqr[1L], 2)
  expect_true(is.na(result$metrics$variance[2L]))

  partial_traits <- c(sp_a = 0, sp_b = NA_real_, sp_c = 4)
  partial <- biodiv_disparity(occupancy, partial_traits, metrics = "variance", na_rm = TRUE)
  expect_equal(partial$metrics$variance[1L], 8, tolerance = 1e-14)
  expect_true(is.na(biodiv_disparity(occupancy, partial_traits, metrics = "variance", na_rm = FALSE)$metrics$variance[1L]))
})

test_that("min_species one keeps singleton mathematical domains explicit", {
  occupancy <- matrix(
    c(1, 0, 0, 0, 1, 1),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  traits <- c(sp_a = 0, sp_b = 2, sp_c = 4)
  result <- biodiv_disparity(
    occupancy,
    traits,
    metrics = c("variance", "sd", "range", "iqr", "mean_pairwise_dist", "centroid_dist"),
    min_species = 1L
  )
  expect_true(is.na(result$metrics$variance[1L]))
  expect_true(is.na(result$metrics$sd[1L]))
  expect_true(is.na(result$metrics$mean_pairwise_dist[1L]))
  expect_equal(result$metrics$range[1L], 0)
  expect_equal(result$metrics$iqr[1L], 0)
  expect_equal(result$metrics$centroid_dist[1L], 0)
})

test_that("moving-window disparity uses global partial proportions and is thread invariant", {
  occupancy <- matrix(
    c(1, 1, 0, 0, 1, 0),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  grid_meta <- list(
    nrow = 1L,
    ncol = 2L,
    ext = c(0, 2, 0, 1),
    crs = "",
    valid_cells = 1:2
  )
  traits <- matrix(
    c(0, 0, 2, 0, 0, 2),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(c("sp_a", "sp_b", "sp_c"), c("trait_x", "trait_y"))
  )
  slice <- biodiv_as_cube(occupancy, grid_meta = grid_meta)
  first <- biodiv_beta_disparity(
    slice,
    traits,
    radius_cells = 1L,
    n_threads = 1L
  )
  second <- biodiv_beta_disparity(
    slice,
    traits,
    radius_cells = 1L,
    n_threads = 2L
  )
  expect_identical(first$metrics, second$metrics)
  expect_equal(first$metrics$disparityTurnover, first$metrics$neighbourhood_partial_sd)
  expect_true(all(first$metrics$n_window_cells == 2L))
  expect_equal(first$metrics$focal_partial_proportion[1L], 7 / 12)
  expect_true(is.na(first$metrics$focal_partial_proportion[2L]))
  expect_equal(first$metrics$disparityTurnover[1L], 1 / (6 * sqrt(2)))

  missing_occupancy <- matrix(
    c(1, 1, 0, 0, 0, 1),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  missing_traits <- matrix(
    c(0, 0, 2, 0, NA_real_, NA_real_),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(c("sp_a", "sp_b", "sp_c"), c("trait_x", "trait_y"))
  )
  missing_slice <- biodiv_as_cube(missing_occupancy, grid_meta = grid_meta)
  missing_result <- biodiv_beta_disparity(
    missing_slice,
    missing_traits,
    radius_cells = 1L,
    na_rm = TRUE,
    n_threads = 1L
  )
  expect_true(is.finite(missing_result$metrics$focal_disparity[1L]))
  expect_equal(missing_result$metrics$n_window_cells[1L], 1L)
  expect_true(is.na(missing_result$metrics$disparityTurnover[1L]))
})

test_that("epm multisite spatial beta is explicit and preserves the default route", {
  occupancy <- matrix(
    c(
      1, 1, 0,
      1, 0, 0,
      0, 0, 1
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c"))
  )
  grid_meta <- list(
    nrow = 1L,
    ncol = 3L,
    ext = c(0, 3, 0, 1),
    crs = "",
    valid_cells = 1:3
  )
  x <- biodiv_as_cube(occupancy, grid_meta = grid_meta)
  epm_mode <- biodiv_beta_spatial(
    x,
    family = "sorensen",
    aggregation = "epm_multisite"
  )
  pairwise_mode <- biodiv_beta_spatial(x, family = "sorensen")
  expect_true(all(c("TBD_sor", "TBD_sim", "TBD_nes", "n_neighbors") %in% names(epm_mode$metrics)))
  expect_equal(epm_mode$metrics$TBD_sor[2L], 3 / 4)
  expect_equal(pairwise_mode$metrics$TBD_sor[2L], 2 / 3)
  expect_error(biodiv_beta_spatial(x, aggregation = "epm_multisite", family = "jaccard"), "requires")
})

# The installed-peer comparison lives in inst/benchmarks/test-epm-parity.R.
# This exact shared-stem counterexample remains in the dependency-free suite.
test_that("multisite phylogenetic beta retains the shared full-tree stem", {
  tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):100,(sp_c:1,sp_d:1):1);")
  occupancy <- matrix(c(1, 0, 0, 1), nrow = 2L, byrow = TRUE,
                      dimnames = list(NULL, c("sp_a", "sp_b")))
  slice <- biodiv_as_cube(occupancy, grid_meta = list(
    nrow = 1L, ncol = 2L, ext = c(0, 2000, 0, 1000),
    crs = "EPSG:3857", valid_cells = 1:2
  ))
  result <- biodiv_beta_spatial(slice, tree = tree, radius_cells = 1L,
                               family = "sorensen", aggregation = "epm_multisite",
                               n_threads = 1L)
  expect_equal(result$metrics$PBD_sor, c(1 / 101, 1 / 101), tolerance = 1e-12)
  expect_identical(result$metadata$tree_scope, "full")
})
