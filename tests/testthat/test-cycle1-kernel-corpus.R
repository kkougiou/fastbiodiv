##============================================================================##
## Complete compiled-kernel corpus and thread identity ----
##============================================================================##
source(test_path("fixtures", "kernel-corpus.R"), local = TRUE)

kernel_values <- function(corpus) {
  corpus$canape_prob_multiphylo_v5_cpp$dequant_workers_limit <- NULL
  corpus
}

test_that("the corpus covers every registered kernel and preserves 1T/2T identity", {
  registered <- sort(sub("^_fastbiodiv_", "",
    names(getDLLRegisteredRoutines(getLoadedDLLs()[["fastbiodiv"]])$.Call)))
  one <- cycle1_fastbiodiv_kernels(1L)
  two <- cycle1_fastbiodiv_kernels(2L)
  expect_identical(sort(names(one)), registered)
  expect_identical(one$canape_prob_multiphylo_v5_cpp$dequant_workers_limit, 1L)
  expect_lte(two$canape_prob_multiphylo_v5_cpp$dequant_workers_limit, 2L)
  expect_identical(kernel_values(one), kernel_values(two))
})

test_that("the complete corpus is bit-identical at 1T and 8T", {
  skip_on_cran()
  one <- cycle1_fastbiodiv_kernels(1L)
  eight <- cycle1_fastbiodiv_kernels(8L)
  expect_lte(eight$canape_prob_multiphylo_v5_cpp$dequant_workers_limit, 8L)
  expect_identical(kernel_values(one), kernel_values(eight))
})
