test_that("C17: occupancy and branch packs use exact little-endian bytes", {
  occupancy <- matrix(0L, nrow = 2L, ncol = 65L)
  occupancy[1L, c(1L, 9L, 64L, 65L)] <- 1L
  occupancy[2L, c(2L, 10L)] <- 1L
  expected <- as.raw(c(1L, 1L, rep(0L, 5L), 128L, 1L, rep(0L, 7L),
                       2L, 2L, rep(0L, 14L)))

  encoded <- fastbiodiv:::pack_matrix_u64_cpp(occupancy)
  expect_identical(encoded, expected)
  expect_identical(fastbiodiv:::pack_edge_desc_u64_cpp(
    list(c(1L, 9L, 64L, 65L), c(2L, 10L)), 65L
  ), expected)
  expect_identical(fastbiodiv:::unpack_species_u64_cpp(expected, 2, 65L, 1:65),
                   occupancy)

  dirty <- expected
  dirty[9L] <- as.raw(3L)
  expect_error(fastbiodiv:::unpack_species_u64_cpp(dirty, 2, 65L, 65L), "padding bits")
})

test_that("C17: native code uses byte access at the R raw-vector boundary", {
  source <- testthat::test_path("..", "..", "src")
  skip_if_not(dir.exists(source), "Requires the package source checkout")
  files <- list.files(source, pattern = "\\.(cpp|h)$", full.names = TRUE)
  cast <- "reinterpret_cast\\s*<[^>]*uint64_t[^>]*>\\s*\\(\\s*RAW(?:_RO)?\\("
  unsafe <- vapply(files, function(path) {
    code <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    grepl(cast, code, perl = TRUE)
  }, logical(1))
  expect_length(files[unsafe], 0L)
})

test_that("C17: the bitmat bridge preserves canonical bytes in both directions", {
  occupancy <- matrix(0L, nrow = 2L, ncol = 65L)
  occupancy[1L, c(1L, 65L)] <- 1L
  occupancy[2L, 9L] <- 1L
  expected <- as.raw(c(1L, rep(0L, 7L), 1L, rep(0L, 7L), 0L, 1L, rep(0L, 14L)))
  record <- biodiv_as_bitmat(occupancy, admissible_mask = occupancy)
  expect_identical(record$bits_raw, expected)
  expect_identical(record$eligible_bits_raw, expected)
  slice <- biodiv_as_cube(record)
  expect_identical(slice$bits_raw, expected)
  expect_identical(slice$eligible_bits_raw, expected)
  expect_identical(unname(biodiv_bitmat_to_matrix(record)), occupancy)

  source <- testthat::test_path("..", "..", "R", "bitmat.R")
  if (file.exists(source)) {
    bridge <- readLines(source, warn = FALSE, encoding = "UTF-8")
    expect_false(any(grepl(".Platform$endian", bridge, fixed = TRUE)))
  }
})
