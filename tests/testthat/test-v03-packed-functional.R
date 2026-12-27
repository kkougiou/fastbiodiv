test_that("packed CANAPE filtering preserves the dense reference axes and payload", {
  community <- matrix(0L, 10L, 133L, dimnames = list(NULL, paste0("sp", seq_len(133L))))
  retained <- c(2:65, 69L, 128L, 129L, 133L)
  community[2L, retained] <- 1L
  community[4L, retained[c(1L, 32L, 64L, 66L)]] <- 1L
  community[9L, retained[c(1L, 8L, 65L, 67L)]] <- 1L
  slice <- biodiv_as_cube(community)
  kept_sites <- which(rowSums(community) > 0L)
  kept_species <- which(colSums(community) > 0L)
  packed <- fastbiodiv:::pack_matrix_u64_cpp(community[kept_sites, kept_species, drop = FALSE])
  testthat::local_mocked_bindings(biodiv_unpack = function(...) stop("Dense expansion was attempted"),
                                  .package = "fastbiodiv")
  subset <- fastbiodiv:::.fb_occupied_subset(slice, slice_bits = TRUE, filter_species = TRUE)
  expect_identical(subset$occ_idx, kept_sites)
  expect_identical(subset$occ_sp, kept_species)
  expect_identical(subset$sp_present, colnames(community)[kept_species])
  expect_identical(subset$occ_bits_raw, packed)
  expect_identical(subset$area_occ, slice$cell_area_km2[kept_sites])
  index_only <- fastbiodiv:::.fb_occupied_subset(slice, filter_species = TRUE)
  expect_identical(index_only$occ_idx, kept_sites)
  expect_identical(index_only$occ_bits_raw, raw())
  community[] <- 0L
  empty <- fastbiodiv:::.fb_occupied_subset(biodiv_as_cube(community), TRUE, TRUE)
  expect_identical(empty$occ_idx, integer())
  expect_identical(empty$occ_sp, integer())
  expect_identical(empty$occ_bits_raw, raw())
})

test_that("packed functional draws retain the same chain across processing batches", {
  skip_if_not_installed("fastnulls")
  set.seed(228L)
  community <- matrix(as.integer(stats::runif(40L * 12L) < 0.35), 40L, 12L,
                      dimnames = list(NULL, paste0("sp", seq_len(12L))))
  community[1L, ] <- 0L
  sampler_args <- list(x = community, method = "sim9", n_rep = 31L, n_chains = 3L,
                       burnin_trades = 69L, thin_trades = 21L, seed = 121L)
  dense_draws <- do.call(fastnulls::null_randomize, sampler_args)$matrices
  draws <- do.call(fastnulls::null_randomize, c(sampler_args,
                  list(output = "bitpacked", disk_directory = tempdir())))$matrices
  paths <- vapply(draws, function(draw) draw$path, character(1L))
  on.exit({
    unlink(paths)
    unlink(unique(dirname(paths)), recursive = FALSE)
  })
  for (i in seq_along(paths)) {
    actual <- readBin(paths[i], "raw", n = file.size(paths[i]))
    expect_identical(actual, fastbiodiv:::pack_matrix_u64_cpp(dense_draws[[i]]))
  }
  native <- fastbiodiv:::ses_functional_packed_cpp
  raw_traits <- matrix(c(-10L, seq_len(11L)), ncol = 1L)
  mode(raw_traits) <- "numeric"
  observed_bits <- biodiv_as_bitmat(community)$bits_raw
  run <- function(batch_size, exact_two_pass) {
    native(observed_bits, nrow(community), ncol(community), paths, FALSE,
           raw_traits, raw_traits, matrix(0, 0L, 0L), rep(1, nrow(community)),
           list(), numeric(), TRUE, TRUE, FALSE, FALSE, FALSE, length(paths),
           121L, exact_two_pass, batch_size)
  }
  exact <- run(5L, TRUE)
  streamed <- run(5L, FALSE)
  expect_true(identical(run(25L, TRUE), exact, num.eq = FALSE, single.NA = FALSE))
  expect_true(identical(run(25L, FALSE), streamed, num.eq = FALSE, single.NA = FALSE))
  for (metric in list(c(exact$CWM, list(exact$FDis)), c(streamed$CWM, list(streamed$FDis)))) {
    for (outcome in metric) {
      expect_identical(outcome$n_valid[1L], 0L)
      expect_true(all(outcome$n_valid[-1L] %in% c(0L, length(paths))))
    }
  }
  for (field in c("null_mean", "null_sd", "ses")) {
    difference <- abs(exact$CWM[[1L]][[field]] - streamed$CWM[[1L]][[field]])
    expect_lte(max(difference[is.finite(difference)]), 1e-12)
  }
})
