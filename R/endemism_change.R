# Temporal differences preserve cell/species alignment and explicit range weights.

#' @noRd
.fb_change_input <- function(x, probabilistic, regime, scenario, cell_area_km2) {
  grid <- template <- slice <- NULL
  if (inherits(x, "SpatRaster")) {
    template <- x[[1L]]
    full <- terra::values(x, mat = TRUE)
    cells <- which(rowSums(!is.na(full)) > 0L)
    if (!length(cells)) stop("A temporal input has no non-missing cells.", call. = FALSE)
    matrix <- full[cells, , drop = FALSE]
    grid <- list(nrow = terra::nrow(x), ncol = terra::ncol(x),
                 ext = as.vector(terra::ext(x)), crs = terra::crs(x), valid_cells = cells)
    area <- if (is.null(cell_area_km2) && !probabilistic) {
      .fb_grid_metrics(x, valid_cells = cells)$area_km2
    } else if (isTRUE(cell_area_km2)) {
      .fb_grid_metrics(x, valid_cells = cells)$area_km2
    } else cell_area_km2
    row_ids <- NULL
  } else if (is.matrix(x) || is.data.frame(x)) {
    matrix <- as.matrix(x)
    cells <- seq_len(nrow(matrix))
    row_ids <- rownames(matrix)
    area <- cell_area_km2
    if (isTRUE(area)) stop("Automatic cell areas require a spatial input.", call. = FALSE)
  } else {
    if (probabilistic) stop("Probabilistic inputs must be matrices or SpatRasters.", call. = FALSE)
    slice <- biodiv_as_cube(x, regime = regime, scenario = scenario)
    matrix <- biodiv_unpack(slice)
    grid <- slice$grid_meta
    cells <- if (is.null(grid$valid_cells)) seq_len(nrow(matrix)) else grid$valid_cells
    if (!is.null(grid)) template <- .fb_template_from_meta(grid)
    row_ids <- NULL
    area <- if (is.null(cell_area_km2)) slice$cell_area_km2 else cell_area_km2
    if (isTRUE(area)) {
      if (is.null(template)) stop("Automatic cell areas require grid metadata.", call. = FALSE)
      area <- .fb_grid_metrics(template, valid_cells = cells)$area_km2
    }
  }
  if ((!is.numeric(matrix) && !is.logical(matrix)) || nrow(matrix) < 1L || ncol(matrix) < 1L) {
    stop("Inputs must contain a non-empty numeric cells-by-species matrix.", call. = FALSE)
  }
  storage.mode(matrix) <- "double"
  if (is.null(colnames(matrix))) colnames(matrix) <- paste0("sp_", seq_len(ncol(matrix)))
  if (anyNA(colnames(matrix)) || any(!nzchar(colnames(matrix))) || anyDuplicated(colnames(matrix))) {
    stop("Species names must be unique and non-missing.", call. = FALSE)
  }
  values <- matrix[!is.na(matrix)]
  if (any(!is.finite(values)) || any(values < 0 | values > 1) ||
      (!probabilistic && any(!values %in% c(0, 1)))) {
    stop(if (probabilistic) "Suitability values must be finite in [0, 1]." else "Binary inputs must contain only 0, 1 or NA.", call. = FALSE)
  }
  if (is.null(area)) area <- 1
  if (!is.numeric(area) || !length(area) || any(!is.finite(area) | area <= 0) ||
      !length(area) %in% c(1L, nrow(matrix))) stop("Cell areas must be positive and match the analysed cells.", call. = FALSE)
  area <- rep(as.numeric(area), length.out = nrow(matrix))
  # Retain exact sparse IDs on large grids and the integer type on smaller grids.
  cells <- if (any(cells > .Machine$integer.max)) as.double(cells) else as.integer(cells)
  list(matrix = matrix, cells = cells, row_ids = row_ids,
       row_valid = rowSums(is.na(matrix)) == 0L, area = area, grid = grid, template = template)
}

#' @noRd
.fb_change_snapshot <- function(input, tree, probabilistic, clade_rule, ratio_scale, n_threads) {
  if (probabilistic) {
    values <- biodiv_alpha_prob(input$matrix, tree = tree, cell_area_km2 = input$area,
      clade_rule = clade_rule, ratio_scale = ratio_scale, proportional_pd = FALSE,
      na_action = "propagate", empty_cells = "zero", n_threads = n_threads)$metrics
    names(values) <- sub("_prob$", "", names(values))
    values$CWE <- ifelse(values$SR > 0, values$WE / values$SR, 0)
    keep <- c("SR", "WE", "CWE", if (!is.null(tree)) c("PD", "PE", "RPD", "RPE"))
    return(values[, keep, drop = FALSE])
  }
  clean <- input$matrix
  clean[!input$row_valid, ] <- 0
  # Binary global range sums are merged in deterministic ascending chunk order
  # inside biodiv_alpha(), keeping 1T == NT bit-identity.
  values <- biodiv_alpha(clean, tree = tree, cell_area_km2 = input$area,
                        proportional_pd = FALSE, n_threads = n_threads)$metrics
  keep <- c("SR", "WE", "CWE", if (!is.null(tree)) c("PD", "PE"))
  values <- values[, keep, drop = FALSE]
  if (!is.null(tree)) {
    ratios <- biodiv_alpha_prob(clean, tree = tree, cell_area_km2 = input$area,
      clade_rule = clade_rule, ratio_scale = ratio_scale, n_threads = n_threads)$metrics
    values$RPD <- ratios$RPD_prob
    values$RPE <- ratios$RPE_prob
  }
  values[!input$row_valid, ] <- NA_real_
  values
}

#' @noRd
.fb_change_ranges <- function(input, tree_bits, clade_rule, n_threads) {
  has_tree <- !is.null(tree_bits)
  alpha_prob_pass1_chunk_cpp(input$matrix, input$area, input$row_valid, has_tree,
    if (has_tree) tree_bits$tip_to_sp0 else integer(),
    if (has_tree) tree_bits$po_parent0 else integer(),
    if (has_tree) tree_bits$po_child0 else integer(),
    if (has_tree) tree_bits$edge_child0 else integer(),
    if (has_tree) tree_bits$n_nodes else 0L,
    if (has_tree) length(tree_bits$edge_len) else 0L,
    if (clade_rule == "prob_union") 0L else 1L, n_threads)
}

#' @noRd
.fb_change_fixed_ranges <- function(input, ranges, tree_bits, clade_rule, ratio_scale, n_threads) {
  has_tree <- !is.null(tree_bits)
  values <- alpha_prob_pass2_chunk_cpp(input$matrix, input$row_valid,
    ranges$sp_range, ranges$cl_range, has_tree,
    if (has_tree) tree_bits$tip_to_sp0 else integer(),
    if (has_tree) tree_bits$po_parent0 else integer(),
    if (has_tree) tree_bits$po_child0 else integer(),
    if (has_tree) tree_bits$edge_child0 else integer(),
    if (has_tree) tree_bits$n_nodes else 0L,
    if (has_tree) tree_bits$edge_len else numeric(),
    if (clade_rule == "prob_union") 0L else 1L, FALSE,
    if (ratio_scale == "phylospatial") 0L else 1L, FALSE, n_threads)
  values <- as.data.frame(values)
  names(values) <- sub("_prob$", "", names(values))
  values$CWE <- ifelse(values$SR > 0, values$WE / values$SR, 0)
  values
}

#' @noRd
.fb_change_undefined_rows <- function(input, ranges, tree_bits) {
  missing_species <- which(ranges$sp_range == 0)
  affected <- if (length(missing_species)) {
    rowSums(input$matrix[, missing_species, drop = FALSE] > 0, na.rm = TRUE) > 0
  } else rep(FALSE, nrow(input$matrix))
  affected_pe <- rep(FALSE, nrow(input$matrix))
  if (!is.null(tree_bits)) {
    nt <- length(tree_bits$tip_to_sp0)
    descendants <- vector("list", tree_bits$n_nodes)
    for (tip in seq_len(nt)) descendants[[tip]] <- tree_bits$tip_to_sp0[tip] + 1L
    for (edge in seq_along(tree_bits$po_parent0)) {
      parent <- tree_bits$po_parent0[edge] + 1L
      child <- tree_bits$po_child0[edge] + 1L
      descendants[[parent]] <- c(descendants[[parent]], descendants[[child]])
    }
    undefined_edges <- which(ranges$cl_range == 0 & tree_bits$edge_len > 0)
    affected_species <- unique(unlist(descendants[tree_bits$edge_child0[undefined_edges] + 1L]))
    if (length(affected_species)) {
      affected_pe <- rowSums(input$matrix[, affected_species, drop = FALSE] > 0, na.rm = TRUE) > 0
    }
  }
  flags <- data.frame(cell_id = input$cells, undefined_species_weight = affected,
    undefined_PE_weight = affected_pe,
    undefined_RPE_weight = if (is.null(tree_bits)) FALSE else affected)
  flags[!input$row_valid, -1L] <- NA
  flags
}

#' @noRd
.fb_change_same_grid <- function(left, right) {
  identical(terra::nrow(left), terra::nrow(right)) &&
    identical(terra::ncol(left), terra::ncol(right)) &&
    identical(as.vector(terra::ext(left)), as.vector(terra::ext(right))) &&
    identical(terra::res(left), terra::res(right)) &&
    isTRUE(terra::compareGeom(left, right, stopOnError = FALSE))
}

#' @noRd
.fb_change_group <- function(x, input, label) {
  if (inherits(x, "biodiv_bioregions")) x <- if (!is.null(x$raster)) x$raster else x$cluster
  if (inherits(x, "SpatRaster")) {
    if (is.null(input$template) || terra::nlyr(x) != 1L ||
        !.fb_change_same_grid(input$template, x)) {
      stop("`", label, "` raster must match the temporal grid exactly.", call. = FALSE)
    }
    x <- terra::values(x, mat = FALSE)[input$cells]
  }
  if (length(x) != nrow(input$matrix)) stop("`", label, "` must align with analysed cell rows.", call. = FALSE)
  x
}

#' @noRd
.fb_change_summary <- function(delta, groups, type, tol) {
  labels <- unique(as.character(groups[!is.na(groups)]))
  if (!length(labels)) return(NULL)
  do.call(rbind, lapply(labels, function(label) {
    index <- !is.na(groups) & as.character(groups) == label
    do.call(rbind, lapply(names(delta), function(metric) {
      values <- delta[[metric]][index]
      finite <- values[is.finite(values)]
      n <- length(finite)
      data.frame(stratum_type = type, stratum = label, metric = metric,
        n_cells = sum(index), n_valid = n,
        mean = if (n) mean(finite) else NA_real_,
        median = if (n) stats::median(finite) else NA_real_,
        IQR = if (n) stats::IQR(finite) else NA_real_,
        pct_gain = if (n) 100 * mean(finite > tol) else NA_real_,
        pct_loss = if (n) 100 * mean(finite < -tol) else NA_real_,
        pct_stable = if (n) 100 * mean(abs(finite) <= tol) else NA_real_,
        net_sum = if (n) sum(finite) else NA_real_)
    }))
  }))
}

#' Temporal Change in Diversity and Range-Weighted Endemism
#'
#' Computes future minus baseline diversity for exactly aligned species and
#' cells. Endemism can use each snapshot's ranges or fixed baseline ranges.
#'
#' @details `independent` compares standard snapshot endemism. With
#' `baseline_pooled`, future species and clade contributions use inverse ranges
#' pooled over the entire baseline domain. Thus contraction does not increase
#' the weight of surviving occurrences. This label does not pool baseline and
#' future ranges. Range weights remain specific to the supplied spatial domain.
#' A future occurrence with no baseline range makes its affected WE/CWE and
#' PE/RPE contributions undefined. Those cell metrics become `NA` and are
#' identified in `$flags`; SR, PD and RPD remain defined. Zero-length branches
#' do not affect PE but still enter the RPE comparison denominator.
#'
#' PD and PE use the original pruned branch-length units. RPD and RPE follow
#' the explicitly chosen comparison-tree convention in [biodiv_alpha_prob()].
#' Probabilistic clade unions assume conditional independence among descendant
#' taxa; uncalibrated SDM suitability retains its suitability interpretation.
#' Partial-NA rows are propagated across all metrics. Both snapshots must have
#' identical cell masks and species order; no resampling or reordering occurs.
#'
#' Summary means and net sums use equal cell weights after the metric itself
#' has been calculated. Net SR change sums cell-level richness changes, not
#' regional species gains minus extinctions. Percentage changes are undefined
#' when the baseline metric is zero. Binary range reductions merge chunks in
#' deterministic ascending order across `n_threads`; cell-level probabilistic
#' calculations also use `n_threads`.
#'
#' @param cur,fut Binary `esm_cube`, cube directory, `biodiv_slice`, matrix or
#'   `SpatRaster` inputs; continuous matrices or rasters when `probabilistic`.
#' @param tree Optional phylogeny with non-negative branch lengths.
#' @param probabilistic Use continuous `[0, 1]` suitability values when `TRUE`.
#' @param range_reference Independent snapshot ranges or fixed baseline ranges.
#' @param regime Common cube regime, when relevant.
#' @param scenario_cur,scenario_fut Cube scenario selectors.
#' @param cell_area_km2 Positive scalar or vector aligned with analysed cells;
#'   `TRUE` computes raster areas. With `NULL`, binary spatial inputs retain
#'   [biodiv_alpha()] areas, matrices use unit cells, and probabilistic inputs
#'   retain [biodiv_alpha_prob()] unit-cell weighting. Supply the same explicit
#'   areas when comparing binary and probabilistic results.
#' @param clade_rule Probabilistic clade rule from [biodiv_alpha_prob()].
#' @param ratio_scale RPD/RPE convention from [biodiv_alpha_prob()].
#' @param bioregions Optional aligned `biodiv_bioregions`, integer vector or
#'   single-layer `SpatRaster` for stratified summaries.
#' @param elevation Optional aligned elevation raster or numeric vector.
#' @param elev_breaks Strictly increasing elevation-band boundaries. Bins are
#'   right-closed, including the lowest boundary; outside values remain unassigned.
#' @param tol Non-negative absolute tolerance defining stable cells, in the
#'   units of each delta metric.
#' @param as_raster Attach delta rasters when grid metadata are available.
#' @param n_threads Positive integer thread count for deterministic native calls.
#' @return A `biodiv_endemism_change` with `$baseline`, `$future`, `$metrics`
#'   (absolute and percentage deltas), `$summary`, `$stratified_summary`,
#'   `$flags`, optional `$raster` and `$metadata`. Raster layers can be passed directly to
#'   `fastrelief::biodiv_map_continuous()` with a centred diverging palette and
#'   `font_family = "Palatino Linotype"`.
#' @references
#' Crisp, M. D., Laffan, S., Linder, H. P. & Monro, A. (2001). Endemism in the
#' Australian flora. *Journal of Biogeography*, 28(2), 183-198.
#' <https://doi.org/10.1046/j.1365-2699.2001.00524.x>.
#'
#' Rosauer, D., Laffan, S. W., Crisp, M. D., Donnellan, S. C. & Cook, L. G.
#' (2009). Phylogenetic endemism: a new approach for identifying geographical
#' concentrations of evolutionary history. *Molecular Ecology*, 18(19),
#' 4061-4072. <https://doi.org/10.1111/j.1365-294X.2009.04311.x>.
#'
#' Kling, M. M., Mishler, B. D., Thornhill, A. H., Baldwin, B. G. & Ackerly,
#' D. D. (2019). Facets of phylodiversity: evolutionary diversification,
#' divergence and survival as conservation targets. *Philosophical Transactions
#' of the Royal Society B: Biological Sciences*, 374(1763), 20170397.
#' <https://doi.org/10.1098/rstb.2017.0397>.
#'
#' Daru, B. H., Karunarathne, P. & Schliep, K. (2020). phyloregion: R package
#' for biogeographical regionalization and macroecology. *Methods in Ecology
#' and Evolution*, 11(11), 1483-1491.
#' <https://doi.org/10.1111/2041-210X.13478>.
#'
#' Alves-Ferreira, G., Mota, F. M. M., Talora, D. C., Oliveira, C. V., Solé, M.
#' & Heming, N. M. (2024). phyloraster: an R package to calculate measures of
#' endemism and evolutionary diversity for rasters. *Ecography*, 2024(4),
#' e06902. <https://doi.org/10.1111/ecog.06902>.
#' @examples
#' cur <- matrix(c(1, 1, 0, 0, 1, 0, 1, 0), 4, 2,
#'               dimnames = list(NULL, c("sp1", "sp2")))
#' fut <- cur
#' fut[2, 1] <- 0
#' change <- biodiv_endemism_weighted_change(cur, fut,
#'   range_reference = "baseline_pooled")
#' change$metrics
#' change$summary
#' @export
biodiv_endemism_weighted_change <- function(cur, fut, tree = NULL, probabilistic = FALSE,
    range_reference = c("independent", "baseline_pooled"), regime = NULL,
    scenario_cur = NULL, scenario_fut = NULL, cell_area_km2 = NULL,
    clade_rule = c("prob_union", "max"), ratio_scale = c("phylospatial", "canaper"),
    bioregions = NULL, elevation = NULL, elev_breaks = NULL, tol = 1e-12,
    as_raster = FALSE, n_threads = 1L) {
  range_reference <- match.arg(range_reference)
  clade_rule <- match.arg(clade_rule)
  ratio_scale <- match.arg(ratio_scale)
  if (!is.logical(probabilistic) || length(probabilistic) != 1L || is.na(probabilistic)) stop("`probabilistic` must be TRUE or FALSE.", call. = FALSE)
  if (length(tol) != 1L || !is.finite(tol) || tol < 0) stop("`tol` must be finite and non-negative.", call. = FALSE)
  n_threads <- .fb_resolve_threads(n_threads)
  baseline_input <- .fb_change_input(cur, probabilistic, regime, scenario_cur, cell_area_km2)
  future_input <- .fb_change_input(fut, probabilistic, regime, scenario_fut, cell_area_km2)
  for (field in c("cells", "row_ids", "row_valid", "area")) {
    if (!identical(baseline_input[[field]], future_input[[field]])) stop("Temporal inputs must have identical aligned `", field, "`.", call. = FALSE)
  }
  if (!identical(dim(baseline_input$matrix), dim(future_input$matrix)) ||
      !identical(colnames(baseline_input$matrix), colnames(future_input$matrix))) stop("Temporal species order and dimensions must match exactly.", call. = FALSE)
  if (xor(is.null(baseline_input$template), is.null(future_input$template))) stop("Both temporal inputs must share grid metadata.", call. = FALSE)
  if (!is.null(baseline_input$template) && !.fb_change_same_grid(
      baseline_input$template, future_input$template)) stop("Temporal raster geometry/CRS must match exactly.", call. = FALSE)
  baseline <- .fb_change_snapshot(baseline_input, tree, probabilistic, clade_rule, ratio_scale, n_threads)
  future <- .fb_change_snapshot(future_input, tree, probabilistic, clade_rule, ratio_scale, n_threads)
  ranges <- NULL
  flags <- data.frame(cell_id = baseline_input$cells, undefined_species_weight = FALSE,
                      undefined_PE_weight = FALSE, undefined_RPE_weight = FALSE)
  flags[!baseline_input$row_valid, -1L] <- NA
  if (range_reference == "baseline_pooled") {
    tree_bits <- if (!is.null(tree)) .fb_prepare_tree_bits(tree, colnames(baseline_input$matrix)) else NULL
    ranges <- .fb_change_ranges(baseline_input, tree_bits, clade_rule, n_threads)
    flags <- .fb_change_undefined_rows(future_input, ranges, tree_bits)
    fixed <- .fb_change_fixed_ranges(future_input, ranges, tree_bits, clade_rule, ratio_scale, n_threads)
    weighted <- c("WE", "CWE", if (!is.null(tree)) c("PE", "RPE"))
    future[weighted] <- fixed[weighted]
    future[which(flags$undefined_species_weight), c("WE", "CWE")] <- NA_real_
    if (!is.null(tree)) {
      future$PE[which(flags$undefined_PE_weight)] <- NA_real_
      future$RPE[which(flags$undefined_RPE_weight)] <- NA_real_
    }
  }
  delta <- future - baseline
  names(delta) <- paste0("d", names(delta))
  metrics <- delta
  for (metric in intersect(c("SR", "WE", "PE"), names(baseline))) {
    denominator <- baseline[[metric]]
    metrics[[paste0("pct_d", metric)]] <- ifelse(is.finite(denominator) & denominator != 0,
      100 * (future[[metric]] - denominator) / denominator, NA_real_)
  }
  summary <- .fb_change_summary(delta, rep("landscape", nrow(delta)), "landscape", tol)
  stratified <- list()
  missing_groups <- integer()
  if (!is.null(bioregions)) {
    group <- .fb_change_group(bioregions, baseline_input, "bioregions")
    if (!is.numeric(group) || any(!is.na(group) & (!is.finite(group) | group != floor(group)))) stop("Bioregions must contain integer IDs or NA.", call. = FALSE)
    stratified$bioregion <- .fb_change_summary(delta, group, "bioregion", tol)
    missing_groups["bioregion"] <- sum(is.na(group))
  }
  if (!is.null(elevation)) {
    height <- .fb_change_group(elevation, baseline_input, "elevation")
    if (!is.numeric(height) || is.null(elev_breaks) || length(elev_breaks) < 2L ||
        anyNA(elev_breaks) || any(diff(elev_breaks) <= 0)) stop("Supply numeric elevation and increasing `elev_breaks`.", call. = FALSE)
    group <- cut(height, breaks = elev_breaks, include.lowest = TRUE, right = TRUE)
    stratified$elevation <- .fb_change_summary(delta, group, "elevation", tol)
    missing_groups["elevation"] <- sum(is.na(group))
  }
  raster <- if (isTRUE(as_raster) && !is.null(baseline_input$grid)) biodiv_to_raster(metrics, baseline_input$grid) else NULL
  if (isTRUE(as_raster) && is.null(baseline_input$grid)) stop("`as_raster = TRUE` requires grid metadata.", call. = FALSE)
  out_ec <- structure(list(baseline = baseline, future = future, metrics = metrics,
    summary = summary, stratified_summary = do.call(rbind, stratified), flags = flags, raster = raster,
    metadata = list(range_reference = range_reference, probabilistic = probabilistic,
      clade_rule = clade_rule, ratio_scale = ratio_scale, branch_length_scale = "raw",
      species = colnames(baseline_input$matrix), valid_cells = baseline_input$cells,
      row_valid = baseline_input$row_valid, cell_area_km2 = baseline_input$area,
      baseline_ranges = ranges,
      undefined_baseline_species = if (is.null(ranges)) character() else colnames(baseline_input$matrix)[ranges$sp_range == 0],
      undefined_baseline_edges = if (is.null(ranges)) integer() else which(ranges$cl_range == 0),
      undefined_weight_policy = "NA for affected endemism metrics; retain defined SR/PD/RPD",
      missing_groups = missing_groups, tol = tol,
      n_threads_requested = as.integer(n_threads), binary_range_threads = if (probabilistic) NA_integer_ else as.integer(n_threads),
      grid_meta = baseline_input$grid)), class = "biodiv_endemism_change")
  .fb_attach_meta(
    out_ec,
    function_name = "biodiv_endemism_weighted_change",
    n_trees = if (!is.null(tree)) 1L else 0L,
    n_threads = as.integer(n_threads),
    extra = list(
      probabilistic = isTRUE(probabilistic),
      range_reference = range_reference,
      has_tree = !is.null(tree)
    )
  )
}

#' @export
print.biodiv_endemism_change <- function(x, ...) {
  cat(sprintf("<biodiv_endemism_change> %d cells | %d species | range_reference='%s'\n",
    nrow(x$metrics), length(x$metadata$species), x$metadata$range_reference))
  print(x$summary, row.names = FALSE)
  invisible(x)
}
