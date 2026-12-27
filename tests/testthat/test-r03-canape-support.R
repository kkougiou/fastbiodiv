test_that("C14: binary CANAPE rejects diagonal structural-zero eligibility", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  occupancy <- diag(2L)
  colnames(occupancy) <- c("a", "b")
  restricted <- biodiv_as_bitmat(occupancy, admissible_mask = occupancy)
  fully_eligible <- biodiv_as_bitmat(occupancy, admissible_mask = matrix(TRUE, 2L, 2L))

  expect_error(biodiv_canape(restricted, tree, n_rand = 19L), "structural-zero eligibility")
  trees <- structure(list(tree, tree), class = "multiPhylo")
  expect_error(biodiv_canape(restricted, trees, n_rand = 19L), "structural-zero eligibility")
  expect_s3_class(biodiv_canape(fully_eligible, tree, n_rand = 19L, n_chains = 1L,
                               burnin_trades = 0L, thin_trades = 1L), "biodiv_canape")
})

test_that("C15: binary and probabilistic CANAPE require coherent levels and areas", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
  trees <- structure(list(tree, tree), class = "multiPhylo")
  occupancy <- rbind(c(1L, 0L), c(0L, 1L), c(1L, 1L))
  colnames(occupancy) <- c("a", "b")
  for (reference in list(tree, trees)) {
    for (binary in c(TRUE, FALSE)) {
      analyse <- if (binary) biodiv_canape else biodiv_canape_prob
      community <- if (binary) occupancy else 0.1 + occupancy * 0.7
      expect_error(analyse(community, reference, alpha = 0.005, alpha_super = 0.01),
                   "0 < alpha_super <= alpha < 1")
      expect_error(analyse(community, reference, cell_area_km2 = c(1, 2)),
                   "positive finite vector matching all valid cells")
      expect_error(analyse(community, reference, cell_area_km2 = c(1, Inf, 2)),
                   "positive finite vector matching all valid cells")
    }
  }
})
