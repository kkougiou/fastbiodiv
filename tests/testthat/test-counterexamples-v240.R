test_that("named ranges map to one unambiguous species per column", {
  x <- cbind(a = c(1, 0, 1), b = c(0, 1, 1))
  metrics <- function(ranges, mat = x) {
    biodiv_alpha(mat, external_range_km2 = ranges)$metrics
  }
  expect_identical(metrics(c(a = 4, b = 7)), metrics(c(b = 7, a = 4)))
  expect_identical(metrics(c(a = 4, b = 7)), metrics(c(4, 7)))
  expect_error(metrics(c(a = 4, a = 9, b = 7)), "unique")
  expect_error(metrics(c(a = 9, a = 4, b = 7)), "unique")

  duplicate <- x
  colnames(duplicate) <- c("a", "a")
  expect_error(metrics(c(a = 4, b = 7), duplicate), "unique")
  for (unknown in c(NA_character_, "")) {
    missing <- x
    colnames(missing)[2] <- unknown
    ranges <- stats::setNames(c(4, 7), c("a", unknown))
    expect_error(metrics(ranges, missing), "non-missing")
  }
})
