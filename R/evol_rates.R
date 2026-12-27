##============================================================================##
## Input and tree validation --------------------------------------------------
##============================================================================##

.fb_epm_integer_scalar <- function(value, name, minimum = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value != floor(value)) {
    stop(sprintf("`%s` must be a finite integer >= %d.", name, minimum), call. = FALSE)
  }
  if (value < -.Machine$integer.max || value > .Machine$integer.max) {
    stop(sprintf("`%s` is outside the supported R integer range [%d, %d].",
                 name, -.Machine$integer.max, .Machine$integer.max),
         call. = FALSE)
  }
  if (value < minimum) {
    stop(sprintf("`%s` must be a finite integer >= %d.", name, minimum), call. = FALSE)
  }
  integer_value <- suppressWarnings(as.integer(value))
  if (is.na(integer_value)) {
    stop(sprintf("`%s` is outside the supported R integer range.", name), call. = FALSE)
  }
  integer_value
}

.fb_epm_logical_scalar <- function(value, name) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(sprintf("`%s` must be a single non-missing logical value.", name), call. = FALSE)
  }
  isTRUE(value)
}

.fb_epm_validate_species_vector <- function(species, source = "input") {
  if (!is.character(species) || anyNA(species) || any(!nzchar(species)) ||
      anyDuplicated(species)) {
    stop(sprintf("`%s` must carry unique, non-missing and non-empty species names.", source), call. = FALSE)
  }
  invisible(species)
}

.fb_epm_validate_input_species_names <- function(x) {
  if (is.matrix(x) || is.data.frame(x)) {
    species <- colnames(x)
    if (is.null(species)) {
      stop("Binary matrix inputs must have unique, non-empty species names.", call. = FALSE)
    }
    .fb_epm_validate_species_vector(species, "binary matrix")
  } else if (inherits(x, "SpatRaster")) {
    species <- names(x)
    if (is.null(species)) {
      stop("SpatRaster inputs must have unique, non-empty species names.", call. = FALSE)
    }
    .fb_epm_validate_species_vector(species, "SpatRaster")
  }
  invisible(x)
}

.fb_epm_prepare_tree <- function(tree, species, tree_scope) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  }
  if (is.null(tree$tip.label) || anyNA(tree$tip.label) ||
      any(!nzchar(tree$tip.label)) || anyDuplicated(tree$tip.label)) {
    stop("`tree` must have unique, non-empty tip labels.", call. = FALSE)
  }
  if (!isTRUE(ape::is.rooted(tree))) {
    stop("`tree` must be rooted.", call. = FALSE)
  }
  if (is.null(tree$edge.length) || length(tree$edge.length) != nrow(tree$edge) ||
      any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths for every edge.", call. = FALSE)
  }
  if (anyDuplicated(species) || anyNA(species) || any(!nzchar(species))) {
    stop("Input species names must be unique, non-missing and non-empty.", call. = FALSE)
  }
  missing_species <- setdiff(species, tree$tip.label)
  if (length(missing_species) > 0L) {
    stop(sprintf(
      "Species missing from `tree`: %s",
      paste(utils::head(missing_species, 10L), collapse = ", ")
    ), call. = FALSE)
  }

  phy <- if (identical(tree_scope, "full")) tree else ape::keep.tip(tree, species)
  if (length(phy$tip.label) < 2L) {
    stop("The selected tree must contain at least two matched tips.", call. = FALSE)
  }
  if (sum(phy$edge.length) <= 0) {
    stop("The selected tree has zero total branch length.", call. = FALSE)
  }

  tip_to_species <- match(phy$tip.label, species) - 1L
  tip_to_species[is.na(tip_to_species)] <- -1L
  distance_matrix <- ape::cophenetic.phylo(phy)
  species_order <- match(species, phy$tip.label)
  if (anyNA(species_order)) {
    stop("The selected tree does not contain every input species.", call. = FALSE)
  }
  distance_matrix <- distance_matrix[species_order, species_order, drop = FALSE]

  list(
    phy = phy,
    tip_to_species = as.integer(tip_to_species),
    parent0 = as.integer(phy$edge[, 1L] - 1L),
    child0 = as.integer(phy$edge[, 2L] - 1L),
    edge_length = as.numeric(phy$edge.length),
    n_tips = length(phy$tip.label),
    n_nodes = length(phy$tip.label) + phy$Nnode,
    patristic = distance_matrix
  )
}

##============================================================================##
## Evolutionary-rate mapping --------------------------------------------------
##============================================================================##

#' C++17 OpenMP Jetz Diversification Rates and Patristic Cell Summaries
#'
#' Computes tip-level equal-splits diversification rates (`DR`), equal-splits
#' evolutionary distinctiveness (`ES_ED`), terminal branch lengths, and cell
#' summaries of pairwise patristic distances from a rooted phylogeny. The
#' default `tree_scope = "full"` computes tip rates on the complete supplied
#' tree before mapping them to the species present in `x`; `"pruned"` is an
#' explicit alternative for comparison workflows that prune first.
#'
#' @details
#' **Out-degree rule on polytomies:** Walking rootward from each tip,
#' `biodiv_evol_rates()` divides ancestral branch weights by each internal
#' node's actual out-degree (`1 / out_degree`). On strictly bifurcating trees
#' (`out_degree == 2` at every internal node), this reduces identically to the
#' Redding & Mooers / Jetz et al. (2012) halving rule and matches
#' `epm::DRstat()` to machine precision (`<= 1.8e-15` on tested bifurcating
#' fixtures with identical tree scope, tip ordering, and pruning). On
#' multifurcating trees containing polytomies (`out_degree > 2`), the
#' generalised out-degree rule differs from `epm::DRstat()`, which divides by
#' `2` at every internal node regardless of degree.
#'
#' `mean_branch_length` is not implemented because no accepted definition is
#' established in `epm` (Title et al., 2022).
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, binary
#'   `terra::SpatRaster` stack, or binary cells-by-species matrix.
#' @param tree A rooted `ape::phylo` tree with finite non-negative edge lengths.
#' @param tree_scope Whether tip metrics are computed on the complete supplied
#'   tree (`"full"`, default) or on one tree pruned once to the input species
#'   (`"pruned"`). Trees are never pruned separately for individual cells.
#' @param metrics Requested cell metrics: `"DR"`, `"terminal_bl"`,
#'   `"mean_patristic"`, and/or `"min_patristic"`.
#' @param summary_fun Summary for cell-level tip metrics (`"mean"`,
#'   `"median"`, `"variance"`, or `"iqr"`). Pairwise patristic metrics are
#'   returned as their within-cell mean or minimum and are not re-summarised.
#' @param min_species Minimum valid cell richness for dispersion and pairwise
#'   metrics (default `2L`). Cells below this threshold are `NA_real_`; sample
#'   variance remains undefined for a singleton, whereas Type-7 IQR is zero
#'   when `min_species = 1L`.
#' @param n_rand Number of deterministic internal tip-shuffle repetitions for
#'   optional SES output (default `0L`). The internal PRNG does not touch
#'   `.Random.seed`.
#' @param seed Integer seed for the internal tip-shuffle generator.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE` and grid metadata are available, attach
#'   a multi-layer `terra::SpatRaster` in `$raster`.
#' @param n_threads Positive integer OpenMP thread count (default `1L`).
#'
#' @return An object of class `"biodiv_evol_rates"` with `$tip_rates` (a
#'   species-level data frame containing `DR`, `ES_ED`, and `terminal_bl`),
#'   `$metrics`, optional deterministic `$ses`, optional `$raster`, and
#'   `$metadata`.
#' @references
#' Jetz, W., Thomas, G. H., Joy, J. B., Hartmann, K. & Mooers, A. O. (2012).
#' The global diversity of birds in space and time. *Nature*, 491(7424),
#' 444-448. <https://doi.org/10.1038/nature11631>.
#'
#' Title, P. O., Swiderski, D. L. & Zelditch, M. L. (2022). EcoPhyloMapper: An
#' R package for integrating geographical ranges, phylogeny and morphology.
#' *Methods in Ecology and Evolution*, 13(9), 1912-1922.
#' <https://doi.org/10.1111/2041-210X.13914>.
#' @examples
#' tree <- ape::read.tree(text = "((sp_a:1,sp_b:1):2,(sp_c:1,sp_d:1):2);")
#' occupancy <- matrix(
#'   c(1, 1, 0, 0, 1, 0, 1, 0),
#'   nrow = 2L,
#'   byrow = TRUE,
#'   dimnames = list(NULL, tree$tip.label)
#' )
#' biodiv_evol_rates(occupancy, tree, metrics = c("DR", "mean_patristic"))
#' @export
biodiv_evol_rates <- function(x,
                             tree,
                             tree_scope = c("full", "pruned"),
                             metrics = c("DR", "terminal_bl", "mean_patristic", "min_patristic"),
                             summary_fun = c("mean", "median", "variance", "iqr"),
                             min_species = 2L,
                             n_rand = 0L,
                             seed = 1L,
                             regime = NULL,
                             scenario = NULL,
                             as_raster = FALSE,
                             n_threads = 1L) {
  tree_scope <- match.arg(tree_scope)
  available_metrics <- c("DR", "terminal_bl", "mean_patristic", "min_patristic")
  if (any(metrics %in% "mean_branch_length")) {
    stop("`mean_branch_length` is deferred and is not an available metric.", call. = FALSE)
  }
  metrics <- unique(match.arg(metrics, choices = available_metrics, several.ok = TRUE))
  summary_fun <- match.arg(summary_fun)
  summary_code <- match(summary_fun, c("mean", "median", "variance", "iqr")) - 1L
  min_species <- .fb_epm_integer_scalar(min_species, "min_species", minimum = 1L)
  n_rand <- .fb_epm_integer_scalar(n_rand, "n_rand", minimum = 0L)
  seed <- .fb_epm_integer_scalar(seed, "seed", minimum = -.Machine$integer.max)
  n_threads <- .fb_resolve_threads(n_threads)
  as_raster <- .fb_epm_logical_scalar(as_raster, "as_raster")

  .fb_epm_validate_input_species_names(x)
  ## Strict ingestion prevents non-binary values and partial-cell missingness
  ## from being silently converted into a different species assemblage.
  sl <- biodiv_as_cube(
    x,
    regime = regime,
    scenario = scenario,
    binary_policy = "strict_binary",
    na_policy = "error"
  )
  .fb_epm_validate_species_vector(sl$species, "x")

  tree_info <- .fb_epm_prepare_tree(tree, sl$species, tree_scope)
  metric_codes <- match(metrics, available_metrics) - 1L
  native <- evol_rates_epm_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    tip_to_sp0 = tree_info$tip_to_species,
    parent0 = tree_info$parent0,
    child0 = tree_info$child0,
    edge_len = tree_info$edge_length,
    n_tips = tree_info$n_tips,
    n_nodes = tree_info$n_nodes,
    patristic = tree_info$patristic,
    metric_codes = as.integer(metric_codes),
    summary_code = as.integer(summary_code),
    min_species = min_species,
    n_rand = n_rand,
    seed = seed,
    n_threads = n_threads
  )

  tip_matrix <- as.data.frame(native$tip_rates, stringsAsFactors = FALSE)
  names(tip_matrix) <- c("DR", "ES_ED", "terminal_bl")
  matched_tips <- match(sl$species, tree_info$phy$tip.label)
  tip_rates <- data.frame(
    species = sl$species,
    tip_matrix[matched_tips, , drop = FALSE],
    stringsAsFactors = FALSE,
    row.names = sl$species
  )
  metrics_df <- as.data.frame(native$metrics, stringsAsFactors = FALSE)
  names(metrics_df) <- metrics

  ses_df <- NULL
  if (!is.null(native$ses)) {
    ses_df <- as.data.frame(native$ses, stringsAsFactors = FALSE)
    names(ses_df) <- c(
      "DR_null_mean", "DR_null_sd", "SES_DR",
      "terminal_bl_null_mean", "terminal_bl_null_sd", "SES_terminal_bl"
    )
  }
  raster_out <- if (as_raster && !is.null(sl$grid_meta)) biodiv_to_raster(metrics_df, sl) else NULL

  structure(
    list(
      tip_rates = tip_rates,
      metrics = metrics_df,
      ses = ses_df,
      raster = raster_out,
      metadata = list(
        tree_scope = tree_scope,
        summary_fun = summary_fun,
        min_species = min_species,
        n_rand = n_rand,
        seed = seed,
        n_tips_full = length(tree$tip.label),
        n_tips_matched = length(sl$species),
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species
      )
    ),
    class = "biodiv_evol_rates"
  )
}

