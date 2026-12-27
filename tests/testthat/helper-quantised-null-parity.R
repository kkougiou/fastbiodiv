##============================================================================##
## REQ-007 fixture and null-distribution extraction ----
##============================================================================##

req007_fixture <- function() {
  set.seed(7007)
  tree <- ape::rtree(12L)
  # A Newick round trip numbers tips in traversal order for ps_rand 1.7.0.
  tree <- ape::read.tree(text = ape::write.tree(tree))
  levels <- c(0, 0.025, 0.075, 0.2, 0.45, 0.85)
  probabilities <- matrix(0, 48L, 12L,
                          dimnames = list(paste0("cell", 1:48), tree$tip.label))
  for (species in seq_len(ncol(probabilities))) {
    probabilities[, species] <- sample(c(rep(0, 28L), rep(levels[-1], each = 4L)))
  }
  stopifnot(all(rowSums(probabilities) > 0))
  bins <- matrix(match(probabilities, levels) - 1L, nrow(probabilities),
                 dimnames = dimnames(probabilities))
  list(tree = tree, probabilities = probabilities, levels = levels, bins = bins,
       breaks = c(0, levels[2:5]))
}

req007_fb_draws <- function(fixture, n_rand = 199L, n_iter = 1000L, seed = 17007L) {
  draws <- array(NA_real_, c(nrow(fixture$probabilities), 3L, n_rand),
                 dimnames = list(NULL, c("PE", "RPE", "CE"), NULL))
  row_histograms <- t(apply(fixture$bins, 1L, tabulate, nbins = 6L))
  col_histograms <- apply(fixture$bins, 2L, tabulate, nbins = 6L)
  for (replicate in seq_len(n_rand)) {
    # One independent chain per draw, exactly the production seed schedule.
    bins <- fastbiodiv:::quantize_trade_step_cpp(
      fixture$bins, n_bins = 6L, n_trades = n_iter,
      seed = seed + replicate * 1000003L
    )
    stopifnot(identical(t(apply(bins, 1L, tabulate, nbins = 6L)),
                        unname(row_histograms)),
              identical(apply(bins, 2L, tabulate, nbins = 6L),
                        unname(col_histograms)))
    probabilities <- matrix(fixture$levels[bins + 1L], nrow(bins),
                             dimnames = dimnames(fixture$probabilities))
    metrics <- fastbiodiv::biodiv_alpha_prob(
      probabilities, fixture$tree, clade_rule = "prob_union",
      proportional_pd = TRUE, n_threads = 1L
    )$metrics
    draws[, , replicate] <- as.matrix(metrics[, c("PE_prob", "RPE_prob", "CE_prob")])
  }
  draws
}

req007_ps_draws <- function(fixture, n_rand = 199L, n_iter = 1000L,
                            seed = 27007L, matched = TRUE) {
  if (!requireNamespace("phylospatial", quietly = TRUE)) {
    stop("Package 'phylospatial' is required for REQ-007 reference draws.", call. = FALSE)
  }
  ps <- phylospatial::phylospatial(
    fixture$probabilities, fixture$tree, data_type = "probability", rescale = "sum1"
  )
  tip_indices <- phylospatial:::tip_indices(ps$tree)
  stopifnot(identical(as.integer(ps$tree$edge[tip_indices, 2L]),
                      seq_along(ps$tree$tip.label)))
  # Inspect a local copy's existing rand array; the installed function is untouched.
  capture_rand <- phylospatial::ps_rand
  function_body <- body(capture_rand)
  stopifnot(identical(function_body[[length(function_body)]], quote(q)))
  function_body[[length(function_body)]] <- quote(list(summary = q, draws = rand))
  body(capture_rand) <- function_body
  arguments <- list(
    ps = ps, metric = c("PE", "RPE", "CE"), fun = "quantize",
    method = "curvecat", n_strata = 5L, fixed = "cell",
    n_rand = n_rand, n_iter = n_iter, spatial = FALSE, progress = FALSE, n_cores = 1L
  )
  if (matched) {
    arguments$breaks <- fixture$breaks
  }
  set.seed(seed)
  result <- do.call(capture_rand, arguments)
  dimnames(result$draws) <- list(NULL, arguments$metric, NULL)
  list(observed = result$draws[, , 1L], draws = result$draws[, , -1L, drop = FALSE],
       summary = result$summary, arguments = arguments)
}

req007_quantiles <- function(draws, observed) {
  apply(draws, 3L, function(draw) (observed > draw) + 0.5 * (observed == draw)) |>
    rowMeans() |>
    matrix(nrow = nrow(observed), dimnames = dimnames(observed))
}

req007_ks_distance <- function(x, y) {
  support <- sort(unique(c(x, y)))
  max(abs(stats::ecdf(x)(support) - stats::ecdf(y)(support)))
}

req007_inclusive_p <- function(draws, observed, lower = FALSE) {
  counts <- apply(draws, 3L, function(draw) {
    tolerance <- 1e-12 * pmax(abs(observed), abs(draw))
    if (lower) draw <= observed + tolerance else draw >= observed - tolerance
  })
  matrix((rowSums(counts) + 1) / (dim(draws)[3L] + 1), nrow(observed),
         dimnames = dimnames(observed))
}
