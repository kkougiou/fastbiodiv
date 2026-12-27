test_that("occupied sites control the strict dominance limits independently of area", {
  make_sites <- function(counts) {
    group <- rep(seq_along(counts), counts)
    mat <- diag(length(counts))[group, , drop = FALSE]
    colnames(mat) <- paste0("sp", seq_along(counts))
    biodiv_bioregions(mat, k = length(counts), metric = "jaccard", chaining_guard = TRUE)
  }
  balanced <- make_sites(c(5, 5))
  expect_false(balanced$chaining$flagged)
  expect_length(balanced$chaining$comparisons, 0)
  boundary <- make_sites(c(8, 2))
  expect_equal(boundary$chaining$sample$max_cluster_share, .8)
  expect_false(boundary$chaining$flagged)
  # The uncorrected Gini is 7 * 48 / (8 * 56), exactly .75.
  equal_gini <- .fb_partition_summary(rep(1:8, c(49, rep(1, 7))), 8, rep(1, 56))
  expect_equal(equal_gini$gini, .75)
  expect_false(equal_gini$gini_flag)
  expect_true(equal_gini$share_flag)
  unequal <- .fb_partition_summary(rep(1:8, c(50, rep(1, 7))), 8, rep(1, 57))
  expect_true(unequal$gini_flag)
  areas <- .fb_partition_summary(c(1, 1, 2, 2), 2, c(1, 1, 1, 300))
  expect_equal(areas$area_km2, c(2, 301))
  expect_false(areas$flagged)
})

test_that("dominance arising after assignment keeps the selected partition and matched k", {
  set.seed(15)
  selected <- sort(sample.int(100, 10))
  group <- rep(1L, 102)
  group[selected[1:5]] <- 2L
  mat <- cbind(one = group == 1, two = group == 2) * 1L
  mat[101:102, ] <- 0L
  fit <- function(guard) biodiv_bioregions(mat, k = 2L, max_sites = 10L, seed = 15L,
                                           metric = "jaccard", chaining_guard = guard)
  baseline <- fit(FALSE)
  guarded <- fit(TRUE)
  expect_identical(guarded$cluster, baseline$cluster)
  expect_identical(guarded$bioregion_summary, baseline$bioregion_summary)
  expect_null(baseline$chaining)
  guard <- guarded$chaining
  expect_identical(guard$sites, selected)
  expect_false(guard$sample$flagged)
  expect_equal(sort(guard$sample$sizes), c(5, 5))
  expect_equal(sort(guard$final$sizes), c(5, 95))
  expect_true(guard$final$flagged)
  expect_true(guard$flagged)
  expect_named(guard$comparisons, c("average", "complete", "ward.D2", "pam"))
  has_cluster <- requireNamespace("cluster", quietly = TRUE)
  comparisons <- guard$comparisons
  if (!has_cluster) {
    expect_false(comparisons$pam$available)
    expect_match(comparisons$pam$reason, "cluster unavailable")
    comparisons$pam <- NULL
  }
  for (candidate in comparisons) {
    expect_true(candidate$available)
    expect_equal(candidate$k, 2)
    if (has_cluster) {
      expect_equal(candidate$mean_silhouette, 1)
    } else {
      expect_true(is.na(candidate$mean_silhouette))
      expect_match(candidate$silhouette_reason, "cluster unavailable")
    }
    expect_equal(sort(candidate$sample$sizes), c(5, 5))
    expect_equal(sort(candidate$final$sizes), c(5, 95))
    expect_match(candidate$assignment, "prototype")
  }
  expect_null(guard$comparisons$pam$cophenetic)
  expect_equal(guard$comparisons$average$cophenetic, 1)
  expect_match(guard$comparisons$ward.D2$limitation, "Euclidean")
  expect_error(fit(NA), "chaining_guard")
  trivial <- biodiv_bioregions(mat, k = 1L, chaining_guard = TRUE)
  expect_false(trivial$chaining$comparisons$pam$available)
  expect_match(trivial$chaining$comparisons$pam$reason, "k")
  expect_true(is.na(trivial$chaining$comparisons$complete$mean_silhouette))
})
