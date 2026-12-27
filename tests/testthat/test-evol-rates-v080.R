test_that("biodiv_evol_rates follows the equal-splits analytical oracle", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):2,(sp_c:1,sp_d:1):2);")
  occupancy <- matrix(
    c(
      1, 1, 0, 0,
      1, 0, 1, 0,
      1, 0, 0, 0
    ),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(NULL, tree$tip.label)
  )

  result <- biodiv_evol_rates(
    occupancy,
    tree = tree,
    metrics = c("DR", "terminal_bl", "mean_patristic", "min_patristic"),
    n_threads = 1L
  )

  expect_equal(result$tip_rates$DR, rep(0.5, 4L), tolerance = 0)
  expect_equal(result$tip_rates$ES_ED, rep(2, 4L), tolerance = 0)
  expect_equal(result$tip_rates$terminal_bl, rep(1, 4L), tolerance = 0)
  expect_equal(result$metrics$DR[1:2], c(0.5, 0.5), tolerance = 0)
  expect_equal(result$metrics$mean_patristic[1:2], c(2, 6), tolerance = 0)
  expect_equal(result$metrics$min_patristic[1:2], c(2, 6), tolerance = 0)
  expect_true(is.na(result$metrics$mean_patristic[3L]))
  expect_equal(result$metrics$DR[3L], 0.5, tolerance = 0)

  variance <- biodiv_evol_rates(
    occupancy,
    tree = tree,
    metrics = "DR",
    summary_fun = "variance"
  )
  expect_true(is.na(variance$metrics$DR[3L]))

  singleton_iqr <- biodiv_evol_rates(
    occupancy,
    tree = tree,
    metrics = "DR",
    summary_fun = "iqr",
    min_species = 1L
  )
  expect_equal(singleton_iqr$metrics$DR[3L], 0)
})

test_that("terminal branch summaries use terminal branch lengths", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((sp_a:1,sp_b:3):2,(sp_c:5,sp_d:7):2);")
  occupancy <- matrix(
    c(1, 1, 0, 0, 0, 0, 1, 1),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, tree$tip.label)
  )
  result <- biodiv_evol_rates(
    occupancy,
    tree = tree,
    metrics = "terminal_bl",
    n_rand = 5L,
    seed = 801L
  )
  expect_equal(result$metrics$terminal_bl, c(2, 6), tolerance = 0)
  expect_true(all(is.finite(result$ses$terminal_bl_null_mean)))
  expect_false(isTRUE(all.equal(
    result$ses$terminal_bl_null_mean,
    result$ses$DR_null_mean
  )))
})

test_that("full and pruned tree scopes are explicit", {
  testthat::skip_if_not_installed("ape")
  full_tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):2,(sp_c:1,(sp_d:1,sp_e:1):1):2);")
  occupancy <- matrix(
    c(1, 1, 0, 0, 1, 0, 1, 0),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(NULL, c("sp_a", "sp_b", "sp_c", "sp_d"))
  )
  full_result <- biodiv_evol_rates(occupancy, full_tree, tree_scope = "full")
  pruned_result <- biodiv_evol_rates(occupancy, full_tree, tree_scope = "pruned")

  expect_equal(full_result$metadata$n_tips_full, 5L)
  expect_equal(full_result$metadata$n_tips_matched, 4L)
  expect_false(isTRUE(all.equal(full_result$tip_rates$DR, pruned_result$tip_rates$DR)))
  expect_error(
    biodiv_evol_rates(occupancy, full_tree, metrics = "mean_branch_length"),
    "deferred"
  )
})

test_that("tip-shuffle SES is deterministic and does not alter R RNG state", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((sp_a:1,sp_b:3):2,(sp_c:5,sp_d:7):2);")
  occupancy <- matrix(
    c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0),
    nrow = 3L,
    byrow = TRUE,
    dimnames = list(NULL, tree$tip.label)
  )
  set.seed(417L)
  before <- .Random.seed
  first <- biodiv_evol_rates(occupancy, tree, n_rand = 7L, seed = 801L)
  after <- .Random.seed
  second <- biodiv_evol_rates(occupancy, tree, n_rand = 7L, seed = 801L)

  expect_identical(before, after)
  expect_identical(first$ses, second$ses)
  expect_identical(first$ses, biodiv_evol_rates(occupancy, tree, n_rand = 7L, seed = 801L, n_threads = 2L)$ses)
  expect_identical(
    unname(unlist(first$ses[1L, ], use.names = FALSE)),
    unname(unlist(first$ses[2L, ], use.names = FALSE))
  )
  expect_true(any(first$ses$terminal_bl_null_sd > 0, na.rm = TRUE))
  expect_identical(
    biodiv_evol_rates(occupancy, tree, n_threads = 1L)$metrics,
    biodiv_evol_rates(occupancy, tree, n_threads = 2L)$metrics
  )
})

test_that("evolutionary rates reject non-binary cells and invalid integer inputs", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "(sp_a:1,sp_b:1);")
  expect_error(
    biodiv_evol_rates(matrix(c(1, 2), nrow = 1L, dimnames = list(NULL, tree$tip.label)), tree),
    "binary"
  )
  expect_error(
    biodiv_evol_rates(matrix(c(1, 1), nrow = 1L), tree),
    "species names"
  )
  expect_error(
    biodiv_evol_rates(matrix(c(1, 1), nrow = 1L, dimnames = list(NULL, tree$tip.label)), tree, seed = -2147483648),
    "outside.*integer range"
  )
})

# Installed-peer DR comparisons live in inst/benchmarks/test-epm-parity.R.
