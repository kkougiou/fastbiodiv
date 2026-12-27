test_that("packed communities preserve axis order, native bytes and eligibility", {
  incidence <- matrix(0L, 6L, 65L,
                      dimnames = list(letters[seq_len(6L)], paste0("sp", seq_len(65L))))
  incidence[cbind(c(1L, 2L, 3L, 4L), c(1L, 63L, 64L, 65L))] <- 1L
  allowed <- matrix(1L, nrow(incidence), ncol(incidence), dimnames = dimnames(incidence))
  allowed[6L, 65L] <- 0L
  slice <- biodiv_as_cube(incidence)
  packed <- biodiv_as_bitmat(incidence, admissible_mask = allowed)
  expect_identical(packed$layout, "cell_major_u64_le")
  expect_identical(packed$n_words, 2L)
  expect_identical(as.integer(packed$bits_raw[c(1L, 24L, 40L, 57L)]), c(1L, 64L, 128L, 1L))
  if (.Platform$endian == "little") expect_identical(packed$bits_raw, slice$bits_raw)
  expect_identical(biodiv_bitmat_to_matrix(packed), incidence)
  expect_identical(biodiv_as_cube(packed)$bits_raw, slice$bits_raw)
  expect_identical(biodiv_as_bitmat(biodiv_as_cube(packed))$eligible_bits_raw, packed$eligible_bits_raw)
  short <- packed
  short$bits_raw <- head(short$bits_raw, -1L)
  expect_error(biodiv_bitmat_to_matrix(short), "byte length")
  dirty <- packed
  dirty$bits_raw[16L] <- as.raw(128L)
  expect_error(biodiv_bitmat_to_matrix(dirty), "padding bits")
  allowed[1L, 1L] <- 0L
  expect_error(biodiv_as_bitmat(incidence, admissible_mask = allowed), "outside packed eligible")
})

test_that("spatial packed draws preserve raster structural missingness", {
  skip_if_not_installed("fastnulls", minimum_version = "1.1.0")
  template <- terra::rast(nrows = 2L, ncols = 4L, xmin = 500000, xmax = 504000,
                          ymin = 4000000, ymax = 4002000, crs = "EPSG:32634")
  matrix_values <- cbind(one = c(1, NA, 0, NA, 1, 0, 0, 1),
                         two = c(0, 1, 1, NA, 1, 0, NA, 1))
  raster <- terra::setValues(terra::rast(template, nlyrs = 2L), matrix_values)
  names(raster) <- colnames(matrix_values)
  packed <- biodiv_as_bitmat(raster)
  expect_identical(as.integer(packed$grid_meta$valid_cells), c(1:3, 5:8))
  expect_true(is.raw(packed$eligible_bits_raw))
  options <- list(n_rep = 4L, burnin_trades = 41L, thin_trades = 11L, seed = 41L)
  dense <- do.call(fastnulls::null_randomize, c(list(x = raster), options))
  packed_draws <- do.call(fastnulls::null_randomize, c(list(x = packed, output = "bitpacked"), options))
  expect_identical(lapply(packed_draws$matrices, biodiv_bitmat_to_matrix), dense$matrices)
  expect_identical(packed_draws$diagnostics, dense$diagnostics)
})

test_that("compiled Gower matches legacy and standard mixed-trait oracles", {
  legacy_oracle <- function(traits) {
    n <- nrow(traits)
    numerator <- denominator <- matrix(0.0, n, n)
    overlap <- matrix(0L, n, n)
    for (column in traits) {
      observed <- !is.na(column)
      supported <- outer(observed, observed, "&")
      overlap <- overlap + supported
      if (sum(observed) < 2L) next
      if (is.numeric(column)) {
        span <- diff(range(column[observed]))
        if (!is.finite(span) || span <= 0.0) next
        metric <- abs(outer(column, column, "-")) / span
      } else {
        label <- as.character(column)
        metric <- outer(label, label, function(a, b) as.numeric(a != b))
      }
      metric[!supported] <- 0.0
      numerator <- numerator + metric
      denominator <- denominator + supported
    }
    value <- ifelse(denominator > 0, numerator / denominator, ifelse(overlap > 0, 0, NA_real_))
    diag(value) <- 0.0
    dimnames(value) <- list(rownames(traits), rownames(traits))
    value
  }
  gower <- getFromNamespace(".fb_gower_dist", "fastbiodiv")
  traits <- data.frame(
    height = c(NA_real_, 5.2, 1.3, 0.2, 12.9, NA_real_),
    constant = c(NA_real_, 7, 7, 7, 7, 7),
    habitat = factor(c(NA, "forest", "meadow", "scrub", "forest", "forest")),
    abundance = ordered(c(NA, "low", "medium", "high", "medium", NA),
                        levels = c("low", "medium", "high")),
    perennial = c(NA, TRUE, FALSE, FALSE, TRUE, FALSE)
  )
  expect_identical(gower(traits), legacy_oracle(traits))
  expect_identical(gower(traits, n_threads = 2L), legacy_oracle(traits))
  expect_true(is.na(gower(traits)[1L, 2L]))
  skip_if_not_installed("cluster")
  reference_traits <- traits[2:6, ]
  reference_traits$perennial <- as.integer(reference_traits$perennial)
  reference <- as.matrix(cluster::daisy(reference_traits, metric = "gower",
                                       type = list(asymm = "perennial")))
  expect_equal(gower(reference_traits, mode = "standard", asymmetric = "perennial"),
               reference, tolerance = 1e-14)
})
