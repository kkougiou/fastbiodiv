# Resolve counts in double precision before conversion to native loop bounds.
.fb_curveball_controls <- function(n_ones, burn, thin) {
  checked <- function(x, minimum, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != floor(x) ||
        x < minimum || x > .Machine$integer.max) {
      stop(name, " must be a representable integer >= ", minimum, ".")
    }
    as.integer(x)
  }
  if (is.null(burn)) burn <- max(10000, 5 * as.double(n_ones))
  if (is.null(thin)) thin <- max(100, ceiling(as.double(n_ones) / 2))
  list(burn = checked(burn, 0L, "burnin_trades"), thin = checked(thin, 1L, "thin_trades"))
}

# The occupied bitset is padded with zeros. Bound temporary storage per block.
.fb_count_presences <- function(bits) {
  counts <- colSums(matrix(as.integer(rawToBits(as.raw(0:255))), nrow = 8L))
  total <- 0
  for (start in seq(1, length(bits), by = 1048576)) {
    idx <- seq(start, min(length(bits), start + 1048575))
    total <- total + sum(counts[as.integer(bits[idx]) + 1L])
  }
  total
}
