.fb_validate_canape_levels <- function(alpha, alpha_super) {
  valid_level <- function(value) {
    is.numeric(value) &&
      !is.complex(value) &&
      length(value) == 1L &&
      is.finite(value) &&
      value > 0 &&
      value < 1
  }
  if (!valid_level(alpha) || !valid_level(alpha_super) || alpha_super > alpha) {
    stop("CANAPE significance levels must satisfy 0 < alpha_super <= alpha < 1.", call. = FALSE)
  }
}

.fb_canape_area_weights <- function(weights, n_cells) {
  if (is.null(weights)) {
    return(1.0)
  }
  if (
    !is.numeric(weights) ||
      is.complex(weights) ||
      !(length(weights) %in% c(1L, n_cells)) ||
      any(!is.finite(weights) | weights <= 0)
  ) {
    stop(
      "`cell_area_km2` must be a positive finite scalar or a positive finite vector matching all valid cells.",
      call. = FALSE
    )
  }
  as.numeric(weights)
}

.fb_validate_canape_eligibility <- function(slice) {
  eligibility <- slice$eligible_bits_raw
  if (is.null(eligibility)) {
    return(invisible(NULL))
  }
  row_bytes <- 8 * slice$n_sp_words
  if (!is.raw(eligibility) || length(eligibility) != as.double(slice$n_valid_cells) * row_bytes) {
    stop("Packed CANAPE eligibility must match the cube's site and species axes.", call. = FALSE)
  }
  if (!length(eligibility)) {
    return(invisible(NULL))
  }

  # A fully eligible row has all declared species bits set and zero padding bits.
  complete_bytes <- slice$n_species %/% 8L
  partial_bits <- slice$n_species %% 8L
  unrestricted <- raw(row_bytes)
  unrestricted[seq_len(complete_bytes)] <- as.raw(255L)
  if (partial_bits > 0L) {
    unrestricted[complete_bytes + 1L] <- as.raw(2^partial_bits - 1L)
  }
  rows_per_block <- max(1L, floor(2^20 / row_bytes))
  for (first in seq.int(1L, slice$n_valid_cells, by = rows_per_block)) {
    last <- min(slice$n_valid_cells, first + rows_per_block - 1L)
    indices <- seq.int((first - 1) * row_bytes + 1, last * row_bytes)
    if (!identical(unname(eligibility[indices]), rep(unrestricted, times = last - first + 1L))) {
      stop(
        "Binary Curveball CANAPE does not support taxon-specific structural-zero eligibility masks.",
        call. = FALSE
      )
    }
  }
}

# Internal helper: validate and prepare static or random-tiled site_groups
.fb_prepare_site_groups <- function(
  site_groups,
  n_cells,
  occ_rows,
  grid_meta = NULL,
  r_tmpl = NULL,
  valid_cells = NULL,
  warn_singletons = TRUE
) {
  if (is.null(site_groups)) {
    return(list(
      group_mode = 0L,
      mode_label = "unconstrained",
      site_groups0 = integer(0),
      n_site_groups = 0L,
      occ_x = numeric(0),
      occ_y = numeric(0),
      tile_dx = 0.0,
      tile_dy = 0.0
    ))
  }

  # Local API decision: strictly reject distance-decay swap weights (motivated by
  # the stationary-distribution property noted in nullcat 0.3.0; unlike nullcat,
  # which deprecates weight matrices with a warning and converts nonzero connectivity
  # to discrete groups, fastbiodiv rejects weight matrices outright).
  if (inherits(site_groups, "dist") || is.matrix(site_groups)) {
    stop(
      "Distance-decay or pairwise swap-weight matrices are rejected by `fastbiodiv` in `site_groups` (connected weight graphs mix asymptotically to the unconstrained null; unlike `nullcat`, `fastbiodiv` does not convert weight matrices to groups). Supply a static stratum vector or `list(mode = 'random_grid' | 'random_hex', ...)`.",
      call. = FALSE
    )
  }

  if (is.list(site_groups) && !is.data.frame(site_groups)) {
    nms <- names(site_groups)
    if (is.null(nms) || any(!nzchar(nms))) {
      stop(
        "List `site_groups` must be a named list specifying `mode` and `cell_size` or `n_tiles`.",
        call. = FALSE
      )
    }
    disallowed <- intersect(
      nms,
      c("wt_row", "wt_col", "weights", "weight", "decay", "distance_decay", "dist_mat")
    )
    if (length(disallowed) > 0L) {
      stop(
        sprintf(
          "Distance-decay / swap-weight option(s) (%s) are not supported in `site_groups` (deprecated in `nullcat 0.3.0` because connected weight graphs converge to the unconstrained null).",
          paste(disallowed, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    unknown <- setdiff(nms, c("mode", "cell_size", "n_tiles"))
    if (length(unknown) > 0L) {
      stop(
        sprintf(
          "Unknown field(s) in `site_groups`: %s. Allowed fields: `mode`, `cell_size`, `n_tiles`.",
          paste(unknown, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    mode <- site_groups$mode
    if (
      !is.character(mode) ||
        length(mode) != 1L ||
        is.na(mode) ||
        !(mode %in% c("random_grid", "random_hex"))
    ) {
      stop("`site_groups$mode` must be either `'random_grid'` or `'random_hex'`.", call. = FALSE)
    }
    has_cs <- !is.null(site_groups$cell_size)
    has_nt <- !is.null(site_groups$n_tiles)
    if (!has_cs && !has_nt) {
      stop("Random tiling `site_groups` must specify `cell_size` or `n_tiles`.", call. = FALSE)
    }
    if (has_cs) {
      cs <- site_groups$cell_size
      if (!is.numeric(cs) || !(length(cs) %in% c(1L, 2L)) || any(!is.finite(cs)) || any(cs <= 0)) {
        stop(
          "`site_groups$cell_size` must contain strictly positive finite numeric value(s).",
          call. = FALSE
        )
      }
      if (mode == "random_hex" && length(cs) != 1L) {
        stop(
          "`site_groups$cell_size` must be a single positive scalar when `mode = 'random_hex'`.",
          call. = FALSE
        )
      }
    }
    if (has_nt) {
      nt <- site_groups$n_tiles
      if (!is.numeric(nt) || length(nt) != 1L || !is.finite(nt) || nt < 1 || nt != floor(nt)) {
        stop("`site_groups$n_tiles` must be a single positive integer.", call. = FALSE)
      }
    }

    # Resolve occupied-cell planar coordinates
    occ_x <- numeric(0)
    occ_y <- numeric(0)
    res_xy <- c(1.0, 1.0)
    if (!is.null(r_tmpl) && !is.null(valid_cells)) {
      res_xy <- as.numeric(terra::res(r_tmpl))
      if (length(occ_rows) > 0L) {
        xy <- terra::xyFromCell(r_tmpl, valid_cells[occ_rows])
        occ_x <- as.numeric(xy[, 1L])
        occ_y <- as.numeric(xy[, 2L])
      }
    } else if (
      !is.null(grid_meta) &&
        !is.null(grid_meta$valid_cells) &&
        !is.null(grid_meta$ext) &&
        !is.null(grid_meta$nrow) &&
        !is.null(grid_meta$ncol)
    ) {
      nc_g <- as.integer(grid_meta$ncol)
      nr_g <- as.integer(grid_meta$nrow)
      ext_v <- as.numeric(grid_meta$ext)
      dx_g <- (ext_v[2L] - ext_v[1L]) / nc_g
      dy_g <- (ext_v[4L] - ext_v[3L]) / nr_g
      res_xy <- c(dx_g, dy_g)
      if (length(occ_rows) > 0L) {
        vc_occ <- as.double(grid_meta$valid_cells[occ_rows])
        r0 <- (vc_occ - 1L) %/% nc_g
        c0 <- (vc_occ - 1L) %% nc_g
        occ_x <- ext_v[1L] + (c0 + 0.5) * dx_g
        occ_y <- ext_v[4L] - (r0 + 0.5) * dy_g
      }
    } else {
      stop(
        "Per-replicate random tiling (`site_groups$mode = 'random_grid' | 'random_hex'`) requires spatial coordinates from a `SpatRaster` or `grid_meta`.",
        call. = FALSE
      )
    }
    if (length(occ_x) > 0L && (any(!is.finite(occ_x)) || any(!is.finite(occ_y)))) {
      stop(
        "Non-finite spatial coordinates detected for random tiling `site_groups`.",
        call. = FALSE
      )
    }

    if (has_cs) {
      cs <- as.numeric(site_groups$cell_size)
      tile_dx <- cs[1L]
      tile_dy <- if (length(cs) == 2L) cs[2L] else cs[1L]
    } else {
      span_x <- if (length(occ_x) > 0L) {
        (max(occ_x) - min(occ_x) + abs(res_xy[1L]))
      } else {
        abs(res_xy[1L])
      }
      span_y <- if (length(occ_y) > 0L) {
        (max(occ_y) - min(occ_y) + abs(res_xy[2L]))
      } else {
        abs(res_xy[2L])
      }
      area_bbox <- max(1e-12, span_x * span_y)
      nt_d <- as.numeric(site_groups$n_tiles)
      if (mode == "random_grid") {
        tile_dx <- sqrt(area_bbox / nt_d)
        tile_dy <- tile_dx
      } else {
        tile_dx <- sqrt(area_bbox / (nt_d * sqrt(3.0) / 2.0))
        tile_dy <- tile_dx
      }
    }

    return(list(
      group_mode = if (mode == "random_grid") 2L else 3L,
      mode_label = mode,
      site_groups0 = integer(0),
      n_site_groups = 0L,
      occ_x = occ_x,
      occ_y = occ_y,
      tile_dx = as.numeric(tile_dx),
      tile_dy = as.numeric(tile_dy)
    ))
  }

  # Static stratum vector (integer, integer-valued numeric, factor, character, or logical)
  if (is.data.frame(site_groups) || (!is.atomic(site_groups) && !is.factor(site_groups))) {
    stop(
      "`site_groups` must be NULL, an integer/factor stratum vector of length `n_cells`, or a random-tiling list specification.",
      call. = FALSE
    )
  }
  if (length(site_groups) != n_cells) {
    stop(
      sprintf(
        "`site_groups` length (%d) must match valid cell count (%d).",
        length(site_groups),
        n_cells
      ),
      call. = FALSE
    )
  }
  if (is.numeric(site_groups)) {
    if (any(!is.finite(site_groups)) || any(site_groups != floor(site_groups))) {
      stop(
        "Numeric `site_groups` must contain only finite integer values without NA/NaN/Inf.",
        call. = FALSE
      )
    }
  } else if (anyNA(site_groups)) {
    stop("`site_groups` must not contain missing (`NA`) values.", call. = FALSE)
  }

  if (length(occ_rows) == 0L) {
    return(list(
      group_mode = 1L,
      mode_label = "static",
      site_groups0 = integer(0),
      n_site_groups = 0L,
      n_non_singleton_cells = 0L,
      occ_x = numeric(0),
      occ_y = numeric(0),
      tile_dx = 0.0,
      tile_dy = 0.0
    ))
  }

  g_occ <- site_groups[occ_rows]
  u_g <- unique(g_occ)
  g0 <- as.integer(match(g_occ, u_g) - 1L)
  n_g <- length(u_g)
  tab_g <- tabulate(g0 + 1L, nbins = n_g)
  if (isTRUE(warn_singletons) && any(tab_g < 2L)) {
    warning(
      sprintf(
        "%d occupied `site_groups` stratum/strata contain fewer than 2 occupied cells and cannot trade under spatially stratified Curveball.",
        sum(tab_g < 2L)
      ),
      call. = FALSE
    )
  }

  list(
    group_mode = 1L,
    mode_label = "static",
    site_groups0 = g0,
    n_site_groups = as.integer(n_g),
    n_non_singleton_cells = as.integer(sum(tab_g[tab_g >= 2L])),
    occ_x = numeric(0),
    occ_y = numeric(0),
    tile_dx = 0.0,
    tile_dy = 0.0
  )
}

# Internal helper: extract grouped Curveball trade-mobility diagnostics and warn on immobile nulls
.fb_grouped_null_diagnostics <- function(cb_raw, sg) {
  if (is.null(sg) || sg$group_mode <= 0L) {
    return(NULL)
  }
  diag <- list(
    attempted_trades = as.numeric(cb_raw$attempted_trades),
    effective_trades = as.numeric(cb_raw$effective_trades),
    n_movable_cells = as.integer(cb_raw$n_movable_cells),
    frozen_cell_fraction = as.numeric(cb_raw$frozen_cell_fraction)
  )
  if (is.finite(diag$effective_trades) && diag$effective_trades <= 0) {
    warning(
      "Grouped Curveball performed 0 effective trades (100% of occupied cells remained frozen); null p-values are uninformative.",
      call. = FALSE
    )
  } else if (
    sg$group_mode == 1L &&
      !is.null(sg$n_non_singleton_cells) &&
      sg$n_non_singleton_cells > 0L &&
      is.finite(diag$n_movable_cells) &&
      (sg$n_non_singleton_cells - diag$n_movable_cells) >= 0.5 * sg$n_non_singleton_cells
  ) {
    n_frz <- sg$n_non_singleton_cells - diag$n_movable_cells
    warning(
      sprintf(
        "Grouped Curveball left %d of %d non-singleton occupied cell(s) frozen across null draws (frozen_cell_fraction = %.3f).",
        n_frz,
        sg$n_non_singleton_cells,
        diag$frozen_cell_fraction
      ),
      call. = FALSE
    )
  }
  diag
}

# Internal helper: validate multiPhylo posterior tree options
.fb_validate_multiphylo_opts <- function(return_per_tree, tree_block) {
  if (!is.logical(return_per_tree) || length(return_per_tree) != 1L || is.na(return_per_tree)) {
    stop(
      "`return_per_tree` must be a single non-missing logical (`TRUE` or `FALSE`).",
      call. = FALSE
    )
  }
  if (
    !is.numeric(tree_block) ||
      length(tree_block) != 1L ||
      !is.finite(tree_block) ||
      tree_block < 1 ||
      tree_block > .Machine$integer.max ||
      tree_block != floor(tree_block)
  ) {
    stop("`tree_block` must be a single positive integer.", call. = FALSE)
  }
  list(return_per_tree = isTRUE(return_per_tree), tree_block = as.integer(tree_block))
}

# Internal helper: validate basic multiPhylo structure (even before pruning)
.fb_validate_multiphylo_basic <- function(trees) {
  if (!inherits(trees, "multiPhylo")) {
    stop("`tree` must be an `ape::phylo` or `ape::multiPhylo` object.", call. = FALSE)
  }
  M <- length(trees)
  if (M < 1L) {
    stop("`tree` (`multiPhylo`) must contain at least one `ape::phylo` tree.", call. = FALSE)
  }
  tip_attr <- attr(trees, "TipLabel")
  for (m in seq_len(M)) {
    tr_m <- trees[[m]]
    if (!inherits(tr_m, "phylo")) {
      stop(
        sprintf("Element %d of `tree` (`multiPhylo`) is not an `ape::phylo` object.", m),
        call. = FALSE
      )
    }
    if (is.null(tr_m$tip.label) && !is.null(tip_attr)) {
      tr_m$tip.label <- tip_attr
    }
    if (!isTRUE(ape::is.rooted(tr_m))) {
      stop(
        sprintf(
          "Tree %d in `tree` (`multiPhylo`) must be rooted (`ape::is.rooted()` is FALSE).",
          m
        ),
        call. = FALSE
      )
    }
    if (
      is.null(tr_m$tip.label) ||
        anyNA(tr_m$tip.label) ||
        any(!nzchar(trimws(tr_m$tip.label))) ||
        anyDuplicated(tr_m$tip.label) > 0L
    ) {
      stop(
        sprintf("Tree %d in `tree` (`multiPhylo`) must have unique, non-missing tip labels.", m),
        call. = FALSE
      )
    }
    if (
      is.null(tr_m$edge.length) || any(!is.finite(tr_m$edge.length)) || any(tr_m$edge.length < 0)
    ) {
      stop(
        sprintf(
          "Tree %d in `tree` (`multiPhylo`) must have finite non-negative branch lengths (`edge.length`).",
          m
        ),
        call. = FALSE
      )
    }
  }
  M
}

# Internal helper: validate, prune, and pack M rooted trees in a multiPhylo for C++ DAG deduplication
.fb_prepare_multiphylo_trees <- function(trees, species_vec, keep_phys = FALSE) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit(
    {
      if (!had_seed) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    },
    add = TRUE
  )

  M <- .fb_validate_multiphylo_basic(trees)
  sp_uniq <- unique(species_vec)
  if (length(sp_uniq) < 2L) {
    stop(
      "Phylogenetic calculations with `tree` require at least 2 distinct species in `x`.",
      call. = FALSE
    )
  }
  n_sp_u <- length(sp_uniq)
  tip_attr <- attr(trees, "TipLabel")

  tip_to_sp0_list <- vector("list", M)
  po_parent0_list <- vector("list", M)
  po_child0_list <- vector("list", M)
  edge_child0_list <- vector("list", M)
  edge_len_obs_list <- vector("list", M)
  edge_len_alt_list <- vector("list", M)
  n_nodes_vec <- integer(M)
  phys_list <- if (isTRUE(keep_phys)) vector("list", M) else NULL

  for (m in seq_len(M)) {
    tr_m <- trees[[m]]
    if (is.null(tr_m$tip.label) && !is.null(tip_attr)) {
      tr_m$tip.label <- tip_attr
    }
    miss <- setdiff(species_vec, tr_m$tip.label)
    if (length(miss) > 0L) {
      stop(
        sprintf(
          "Tree %d in `tree` (`multiPhylo`) is missing species: %s",
          m,
          paste(utils::head(miss, 10L), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (length(tr_m$tip.label) == n_sp_u && all(tr_m$tip.label %in% species_vec)) {
      phy <- tr_m
    } else {
      phy <- ape::keep.tip(tr_m, species_vec)
    }
    if (is.null(phy) || !inherits(phy, "phylo") || length(phy$tip.label) < 2L) {
      stop(
        sprintf("Pruning tree %d to species in `x` yielded fewer than 2 tips.", m),
        call. = FALSE
      )
    }
    if (!isTRUE(ape::is.rooted(phy))) {
      stop(
        sprintf(
          "Pruned tree %d in `tree` (`multiPhylo`) is not rooted (`ape::is.rooted()` is FALSE).",
          m
        ),
        call. = FALSE
      )
    }
    elen <- as.numeric(phy$edge.length)
    if (length(elen) == 0L || any(!is.finite(elen)) || any(elen < 0) || sum(elen) <= 0) {
      stop(sprintf("Pruned tree %d has invalid or zero total branch length.", m), call. = FALSE)
    }

    nt <- length(phy$tip.label)
    nn <- phy$Nnode
    tip_to_sp <- match(phy$tip.label, species_vec)
    po <- ape::reorder.phylo(phy, "postorder")$edge

    tip_to_sp0_list[[m]] <- as.integer(tip_to_sp - 1L)
    po_parent0_list[[m]] <- as.integer(po[, 1L] - 1L)
    po_child0_list[[m]] <- as.integer(po[, 2L] - 1L)
    edge_child0_list[[m]] <- as.integer(phy$edge[, 2L] - 1L)
    n_nodes_vec[m] <- as.integer(nt + nn)
    edge_len_obs_list[[m]] <- elen
    edge_len_alt_list[[m]] <- rep(mean(elen), length(elen))
    if (isTRUE(keep_phys)) phys_list[[m]] <- phy
  }

  tr_nms <- names(trees)
  if (is.null(tr_nms) || length(tr_nms) != M || any(!nzchar(tr_nms))) {
    tr_nms <- paste0("tree_", seq_len(M))
  }

  list(
    M = as.integer(M),
    tip_to_sp0 = tip_to_sp0_list,
    po_parent0 = po_parent0_list,
    po_child0 = po_child0_list,
    edge_child0 = edge_child0_list,
    n_nodes = n_nodes_vec,
    edge_len_obs = edge_len_obs_list,
    edge_len_alt = edge_len_alt_list,
    tree_names = tr_nms,
    phys = phys_list
  )
}

#' Bitwise Fixed-Marginal Curveball CANAPE (Categorical Analysis of Neo- and Paleo-Endemism)
#'
#' Executes compiled C++17 OpenMP fixed-marginal Strona et al. (2014) bitwise
#' Curveball null-model randomizations to identify centres of Neo-, Paleo-,
#' Mixed-, and Super-endemism following Mishler et al. (2014). Automatically
#' filters out unoccupied cells (`SR == 0`) and absent species (`colSums == 0`),
#' prunes dead phylogenetic branches via `ape::keep.tip()` prior to constructing
#' the equal-branch comparison tree, applies floating-point tie tolerances, and
#' uses a fixed number of independent RNG chains (`n_chains`) so serial and
#' multi-threaded runs are bit-for-bit identical.
#'
#' When `tree` is an `ape::multiPhylo` posterior tree distribution, executes
#' two-level cost-sharing posterior-tree CANAPE in compiled C++17 OpenMP: Curveball
#' null chains and 64-cell bitset transposes are computed once per draw across
#' all trees (Level 1), identical rooted clades across posterior trees are
#' deduplicated into a global topologically sorted unique-clade DAG (Level 2),
#' and per-tree classifications are streamed across tree blocks into bounded-RAM
#' posterior class probabilities, modal class stability, normalised Shannon
#' entropy, and posterior quantiles (`q025`, `q500`, `q975`).
#'
#' @details
#' **Posterior-tree (`multiPhylo`) shared randomisations (common random numbers):**
#' Level-1 permutation reuse evaluates every posterior tree against the exact same
#' set of `n_rand` randomised community matrices. This common-random-number
#' (CRN) coupling eliminates between-tree Monte Carlo jitter in pairwise tree
#' contrasts, but leaves a shared \eqn{O(1 / n_{\text{rand}})} Monte Carlo
#' variance component that does not average out as the number of posterior trees
#' \eqn{M} increases. Because `class_stability` is convex and `class_entropy` is
#' concave in per-tree class indicators, small `n_rand` can upward-bias
#' `class_stability` and downward-bias `class_entropy` when tree uncertainty
#' straddles `alpha`. Use `n_rand >= 999L` whenever estimating multi-tree
#' `class_stability` or `class_entropy`.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`,
#'   `"esmverse_bitmat_v1"`, `SpatRaster`, or binary matrix (forwarded to
#'   [biodiv_as_cube()]). Binary Curveball accepts unrestricted eligibility.
#' @param tree Rooted `ape::phylo` phylogeny or `ape::multiPhylo` posterior
#'   distribution of rooted trees with finite non-negative branch lengths.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param cell_area_km2 Optional cell-area weights (`NULL` = equal-area weight
#'   `1.0` per occupied cell following `canaper`/`phylospatial` conventions, or pass `TRUE`
#'   to use `slice$cell_area_km2`). Supply a positive finite scalar or a vector
#'   of positive finite weights in valid-cell order.
#' @param n_rand Number of Curveball null randomizations (default `999L`).
#' @param burnin_trades Here n_ones counts presences after removing empty rows
#'   and absent species. Number of Curveball pair trades per chain before the
#'   first draw (default `NULL` -> `max(10000, 5 * n_ones)`).
#' @param thin_trades Number of Curveball pair trades between consecutive draws
#'   (default `NULL` -> `max(100, ceiling(n_ones / 2))`).
#' @param n_chains Number of independent Markov chains (default `8L`; kept fixed
#'   across `n_threads` for bit-identical serial/parallel reproducibility).
#' @param alpha One-tailed significance level for `PE_obs`/`PE_alt` and
#'   two-tailed total level (`alpha / 2` per tail) for `RPE` (default `0.05`).
#' @param alpha_super One-tailed significance level for Super-endemism requiring
#'   BOTH `PE_obs` and `PE_alt` significant (default `0.01`). The levels must
#'   satisfy `0 < alpha_super <= alpha < 1`.
#' @param include_rpd Logical; if `TRUE`, also computes Relative Phylogenetic
#'   Diversity (`PD_obs`, `PD_alt`, `RPD = PD_obs / PD_alt`, and inclusive
#'   add-one finite-sample Monte Carlo tail proportions `(k + 1) / (n_valid + 1)`
#'   `p_pd_o_hi`, `p_pd_o_lo`, `p_rpd_hi`, `p_rpd_lo` subject to Monte Carlo
#'   standard error; see Details for how this estimator differs from `canaper`'s
#'   strict tail fraction) in the same Curveball pass (default `FALSE`, keeping
#'   the v0.3 binary hot loop untouched).
#' @param as_raster Logical; if `TRUE`, attaches `$raster` `SpatRaster` with
#'   categorical levels for the 6 CANAPE classes (and posterior probability /
#'   stability / entropy / median layers when `tree` is a `multiPhylo`).
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads across chains (default `1L`).
#' @param return_per_tree Logical; when `tree` is an `ape::multiPhylo`, if
#'   `TRUE`, attaches a compact `n_occ x M` integer matrix of per-tree CANAPE
#'   codes (`1..5`) in `$per_tree_codes` (default `FALSE`).
#' @param tree_block Maximum number of trees processed in each `multiPhylo`
#'   pass (default `32L`). `$metadata` records `pass_size_used` and
#'   `n_passes_used`. The pass budget can reduce the block size further.
#' @param site_groups Optional spatial stratification for spatially constrained
#'   tiled block Curveball randomisation (default `NULL` = unconstrained global
#'   Curveball): either an integer/factor stratum vector of length `n_cells`
#'   (e.g., ecoregions, islands, or precomputed static group IDs from
#'   `phylospatial::ps_tile_groups()` / `nullcat::tile_groups()`) OR a named
#'   list `list(mode = "random_grid" | "random_hex", cell_size = ..., n_tiles = ...)`
#'   generating a fresh randomly translated, **fixed-orientation planar**
#'   regular grid or pointy-top hexagonal tiling per null replicate (requires
#'   spatial `SpatRaster` or `grid_meta`). Unlike `nullcat::tile_groups()` and
#'   `phylospatial::ps_tile_groups()`, the built-in planar tiling omits random
#'   60-degree hex rotation and spherical/geographic tiling, and uses C++
#'   `std::round` with strict `dr > ds` cube-coordinate tie resolution; identical
#'   group partitions are shared only when identical static `site_groups`
#'   vectors are supplied. All Curveball trades occur strictly within group/tile
#'   buckets, preserving exact per-group species ranges and per-cell richness
#'   with zero cross-group swaps. As a local API decision, `fastbiodiv` hard-
#'   rejects distance-decay swap-weight matrices (motivated by the stationary-
#'   distribution property noted in `nullcat 0.3.0`, whereas `nullcat`
#'   deprecates weight matrices and converts nonzero connectivity to groups).
#' @param ram_budget_mb Optional positive finite numeric memory budget in MiB
#'   for multi-tree pass sizing (default `NULL`, auto-sized from available host
#'   RAM clamped to `256`--`4096` MiB). Larger budgets allow more posterior
#'   trees per Curveball pass with bit-identical (`0.0`-ULP) outputs.
#'
#' @details
#' **Monte Carlo tail estimator vs. `canaper` classification precedence:**
#' For each occupied cell, `fastbiodiv` computes inclusive add-one Monte Carlo
#' tail proportions `p_hi = (k_hi + 1) / (n_valid + 1)` and
#' `p_lo = (k_lo + 1) / (n_valid + 1)` over the `n_valid` finite null draws,
#' counting ties within relative tolerance `1e-12 * max(|obs|, |null|)` in both
#' tails (and returning `NA` when `n_valid == 0` or the observed statistic is
#' non-finite). This inclusive add-one estimator is a local `fastbiodiv`
#' convention and differs from `canaper` (which divides strict comparison
#' counts by `n_valid`), so finite-sample boundary decisions can differ even on
#' identical null draws. Once tail probabilities are computed, classification
#' precedence (`Neo`/`Paleo` via two-tailed `RPE` at `alpha / 2` overriding
#' `Super` at `alpha_super` and `Mixed` at `alpha`, with `NA` `RPE` tails never
#' triggering `Neo`/`Paleo`) follows Mishler et al. (2014) and
#' `canaper::cpr_classify_endem()`.
#'
#' @return An object of class `"biodiv_canape"` containing `$cells`
#'   (`data.frame` with `code`, `class`, `row_status`, `PE_obs`, `PE_alt`,
#'   `RPE`, all four finite-sample Monte Carlo tail proportions
#'   `(k + 1) / (n + 1)` subject to Monte Carlo standard error, and optional
#'   `PD_obs`/`PD_alt`/`RPD`
#'   columns; when `tree` is an `ape::multiPhylo`, additionally includes
#'   posterior class probabilities `P_Unoccupied`, `P_NS`, `P_Neo`, `P_Paleo`,
#'   `P_Mixed`, `P_Super`, `modal_code`, `modal_class`, `class_stability`,
#'   `class_entropy`, and posterior `q025`/`q500`/`q975` intervals of `PE_obs`,
#'   `RPE`, and `RPD`), `$summary`, optional `$raster`, optional
#'   `$per_tree_codes` (strictly when `return_per_tree = TRUE`), and `$metadata`.
#' @references
#' Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan,
#' S. W. & Miller, J. T. (2014). Phylogenetic measures of biodiversity and
#' neo- and paleo-endemism in Australian *Acacia*. *Nature Communications*,
#' 5(1), 4473. <https://doi.org/10.1038/ncomms5473>.
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary matrices
#' with fixed row and column totals. *Nature Communications*, 5(1), 4114.
#' <https://doi.org/10.1038/ncomms5114>.
#'
#' Nitta, J. H., Laffan, S. W., Mishler, B. D. & Iwasaki, W. (2023). canaper:
#' Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
#' e06638. <https://doi.org/10.1111/ecog.06638>. (Conceptual reference:
#' `canaper`.)
#'
#' Kling, M. M. (2026). *phylospatial: Spatial Phylogenetic Analysis*. R package
#' version 1.7.0. <https://doi.org/10.32614/CRAN.package.phylospatial>.
#' (Conceptual reference for tiled spatial stratification in `ps_rand()`;
#' `fastbiodiv` uses fixed-orientation planar tiling when `site_groups` is a
#' `random_grid`/`random_hex` list and matches common groups when identical
#' static memberships are supplied.)
#'
#' Allen, J. M., Germain-Aubrey, C. C., Barve, N., Neubig, K. M., Majure, L. C.,
#' Laffan, S. W., Mishler, B. D., Owens, H. L., Smith, S. A., Whitten, W. M.,
#' Abbott, J. R., Soltis, D. E., Guralnick, R. & Soltis, P. S. (2019). Spatial
#' phylogenetics of Florida vascular plants: the effects of calibration and
#' uncertainty on diversity estimates. *iScience*, 11, 57-70.
#' <https://doi.org/10.1016/j.isci.2018.12.002>. (Precedent for propagating
#' posterior-tree uncertainty into modal significance stability for PD and RPD;
#' did not evaluate PE or CANAPE.)
#' @examples
#' set.seed(17)
#' sites <- matrix(stats::rbinom(200, 1, 0.5), 20)
#' colnames(sites) <- paste0("sp", 1:10)
#' tree <- ape::rtree(10, tip.label = colnames(sites))
#' fit <- biodiv_canape(sites, tree, n_rand = 19L, seed = 17L)
#' fit$metadata[c("n_ones", "burnin_trades", "thin_trades")]
#' @export
biodiv_canape <- function(
  x,
  tree,
  regime = NULL,
  scenario = NULL,
  cell_area_km2 = NULL,
  n_rand = 999L,
  burnin_trades = NULL,
  thin_trades = NULL,
  n_chains = 8L,
  alpha = 0.05,
  alpha_super = 0.01,
  include_rpd = FALSE,
  as_raster = FALSE,
  seed = 123L,
  n_threads = 1L,
  return_per_tree = FALSE,
  tree_block = 32L,
  site_groups = NULL,
  ram_budget_mb = NULL
) {
  .fb_validate_canape_levels(alpha, alpha_super)
  n_threads <- .fb_resolve_threads(n_threads)
  is_multi <- inherits(tree, "multiPhylo")
  mp_opts <- .fb_validate_multiphylo_opts(return_per_tree, tree_block)
  ram_budget_mb_val <- .fb_validate_ram_budget_mb(ram_budget_mb)
  M_trees <- if (is_multi) .fb_validate_multiphylo_basic(tree) else 1L

  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)
  n_cells <- sl$n_valid_cells
  .fb_validate_canape_eligibility(sl)
  if (isTRUE(cell_area_km2) && is.null(sl$cell_area_km2)) {
    stop("The cube slice must supply cell areas when `cell_area_km2 = TRUE`.", call. = FALSE)
  }
  area_weights <- .fb_canape_area_weights(
    if (isTRUE(cell_area_km2)) sl$cell_area_km2 else cell_area_km2,
    n_cells
  )
  n_rand <- max(19L, as.integer(n_rand))
  n_chains <- max(1L, as.integer(n_chains))

  class_levels <- c(
    "Unoccupied",
    "Not significant",
    "Neo-endemism",
    "Paleo-endemism",
    "Mixed endemism",
    "Super-endemism"
  )

  # Strictly filter to OCCUPIED cells (SR > 0) and PRESENT species (colSums > 0)
  occ <- .fb_occupied_subset(sl, slice_bits = TRUE, filter_species = TRUE)
  occ_rows <- occ$occ_idx
  n_occ <- occ$n_occ
  n_sp_occ <- occ$n_sp_occ

  sg <- .fb_prepare_site_groups(
    site_groups = site_groups,
    n_cells = n_cells,
    occ_rows = occ_rows,
    grid_meta = sl$grid_meta,
    warn_singletons = (n_occ >= 2L && n_sp_occ >= 2L)
  )

  if (n_occ < 2L || n_sp_occ < 2L) {
    code_vec <- rep(0L, n_cells)
    class_vec <- rep("Unoccupied", n_cells)
    status_vec <- rep("unoccupied", n_cells)
    if (n_occ > 0L) {
      code_vec[occ_rows] <- NA_integer_
      class_vec[occ_rows] <- NA_character_
      status_vec[occ_rows] <- "unassessable_insufficient_data"
    }
    cls_fac <- factor(class_vec, levels = class_levels)

    if (is_multi) {
      p_unocc <- rep(1.0, n_cells)
      p_zero <- rep(0.0, n_cells)
      c_stab <- rep(1.0, n_cells)
      c_ent <- rep(0.0, n_cells)
      if (n_occ > 0L) {
        p_unocc[occ_rows] <- NA_real_
        p_zero[occ_rows] <- NA_real_
        c_stab[occ_rows] <- NA_real_
        c_ent[occ_rows] <- NA_real_
      }
      df_empty <- data.frame(
        code = code_vec,
        class = cls_fac,
        row_status = status_vec,
        modal_code = code_vec,
        modal_class = cls_fac,
        P_Unoccupied = p_unocc,
        P_NS = p_zero,
        P_Neo = p_zero,
        P_Paleo = p_zero,
        P_Mixed = p_zero,
        P_Super = p_zero,
        class_stability = c_stab,
        class_entropy = c_ent,
        PE_obs = rep(NA_real_, n_cells),
        PE_alt = rep(NA_real_, n_cells),
        RPE = rep(NA_real_, n_cells),
        PE_obs_q025 = rep(NA_real_, n_cells),
        PE_obs_q500 = rep(NA_real_, n_cells),
        PE_obs_q975 = rep(NA_real_, n_cells),
        RPE_q025 = rep(NA_real_, n_cells),
        RPE_q500 = rep(NA_real_, n_cells),
        RPE_q975 = rep(NA_real_, n_cells),
        RPD_q025 = rep(NA_real_, n_cells),
        RPD_q500 = rep(NA_real_, n_cells),
        RPD_q975 = rep(NA_real_, n_cells),
        p_pe_o_hi = rep(NA_real_, n_cells),
        p_pe_a_hi = rep(NA_real_, n_cells),
        p_rpe_hi = rep(NA_real_, n_cells),
        p_rpe_lo = rep(NA_real_, n_cells),
        stringsAsFactors = FALSE
      )
      if (isTRUE(include_rpd)) {
        df_empty$PD_obs <- rep(NA_real_, n_cells)
        df_empty$PD_alt <- rep(NA_real_, n_cells)
        df_empty$RPD <- rep(NA_real_, n_cells)
        df_empty$PD_obs_q025 <- rep(NA_real_, n_cells)
        df_empty$PD_obs_q500 <- rep(NA_real_, n_cells)
        df_empty$PD_obs_q975 <- rep(NA_real_, n_cells)
        df_empty$p_pd_o_hi <- rep(NA_real_, n_cells)
        df_empty$p_pd_o_lo <- rep(NA_real_, n_cells)
        df_empty$p_rpd_hi <- rep(NA_real_, n_cells)
        df_empty$p_rpd_lo <- rep(NA_real_, n_cells)
      }
      r_empty <- NULL
      if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
        r_empty <- biodiv_to_raster(
          df_empty[,
            c(
              "modal_code",
              "class_stability",
              "class_entropy",
              "P_Unoccupied",
              "P_NS",
              "P_Neo",
              "P_Paleo",
              "P_Mixed",
              "P_Super",
              "PE_obs_q500",
              "RPE_q500",
              "RPD_q500"
            ),
            drop = FALSE
          ],
          sl
        )
        terra::set.cats(
          r_empty,
          layer = 1L,
          value = data.frame(id = 0:5, modal_code = class_levels)
        )
      }
      res_empty <- list(
        cells = df_empty,
        summary = data.frame(
          code = 0:5,
          class = class_levels,
          n_cells = c(as.integer(n_cells - n_occ), rep(0L, 5L)),
          pct_occupied = rep(NA_real_, 6L),
          stringsAsFactors = FALSE
        ),
        raster = r_empty,
        metadata = list(
          n_cells = n_cells,
          n_occ = n_occ,
          n_unassessable_occupied = as.integer(n_occ),
          n_sp_present = n_sp_occ,
          n_rand = n_rand,
          multi_tree = TRUE,
          n_trees = as.integer(M_trees),
          n_unique_clades = 0L,
          tree_block = mp_opts$tree_block,
          return_per_tree = mp_opts$return_per_tree,
          skipped = TRUE
        )
      )
      if (mp_opts$return_per_tree) {
        tr_nms <- names(tree)
        if (is.null(tr_nms) || length(tr_nms) != M_trees || any(!nzchar(tr_nms))) {
          tr_nms <- paste0("tree_", seq_len(M_trees))
        }
        ptc <- matrix(NA_integer_, nrow = n_occ, ncol = M_trees)
        colnames(ptc) <- tr_nms
        res_empty$per_tree_codes <- ptc
      }
      return(.fb_attach_meta(
        structure(res_empty, class = "biodiv_canape"),
        function_name = "biodiv_canape",
        null_model = "curveball",
        n_rand = n_rand,
        burnin_trades = NA_integer_,
        thin_trades = NA_integer_,
        n_chains = n_chains,
        multi_tree = TRUE,
        n_trees = as.integer(M_trees),
        site_groups_mode = sg$mode_label,
        n_threads = max(1L, as.integer(n_threads)),
        seed = as.integer(seed),
        parity_ref = .fb_parity_ver("canaper")
      ))
    }

    df_empty <- data.frame(
      code = code_vec,
      class = cls_fac,
      row_status = status_vec,
      PE_obs = rep(NA_real_, n_cells),
      PE_alt = rep(NA_real_, n_cells),
      RPE = rep(NA_real_, n_cells),
      p_pe_o_hi = rep(NA_real_, n_cells),
      p_pe_a_hi = rep(NA_real_, n_cells),
      p_rpe_hi = rep(NA_real_, n_cells),
      p_rpe_lo = rep(NA_real_, n_cells),
      stringsAsFactors = FALSE
    )
    if (isTRUE(include_rpd)) {
      df_empty$PD_obs <- rep(NA_real_, n_cells)
      df_empty$PD_alt <- rep(NA_real_, n_cells)
      df_empty$RPD <- rep(NA_real_, n_cells)
      df_empty$p_pd_o_hi <- rep(NA_real_, n_cells)
      df_empty$p_pd_o_lo <- rep(NA_real_, n_cells)
      df_empty$p_rpd_hi <- rep(NA_real_, n_cells)
      df_empty$p_rpd_lo <- rep(NA_real_, n_cells)
    }
    r_empty <- NULL
    if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
      r_empty <- biodiv_to_raster(code_vec, sl, layer_names = "CANAPE")
      terra::set.cats(r_empty, layer = 1L, value = data.frame(id = 0:5, CANAPE = class_levels))
    }
    return(.fb_attach_meta(
      structure(
        list(
          cells = df_empty,
          summary = data.frame(
            code = 0:5,
            class = class_levels,
            n_cells = c(as.integer(n_cells - n_occ), rep(0L, 5L)),
            pct_occupied = rep(NA_real_, 6L),
            stringsAsFactors = FALSE
          ),
          raster = r_empty,
          metadata = list(
            n_cells = n_cells,
            n_occ = n_occ,
            n_unassessable_occupied = as.integer(n_occ),
            n_sp_present = n_sp_occ,
            n_rand = n_rand,
            skipped = TRUE
          )
        ),
        class = "biodiv_canape"
      ),
      function_name = "biodiv_canape",
      null_model = "curveball",
      n_rand = n_rand,
      burnin_trades = NA_integer_,
      thin_trades = NA_integer_,
      n_chains = n_chains,
      multi_tree = FALSE,
      n_trees = 1L,
      site_groups_mode = sg$mode_label,
      n_threads = max(1L, as.integer(n_threads)),
      seed = as.integer(seed),
      parity_ref = .fb_parity_ver("canaper")
    ))
  }

  sp_present <- occ$sp_present
  occ_bits_raw <- occ$occ_bits_raw

  # Cell area weights on occupied rows
  area_occ <- if (length(area_weights) == 1L) {
    rep(area_weights, n_occ)
  } else {
    area_weights[occ_rows]
  }

  n_ones <- .fb_count_presences(occ_bits_raw)
  controls <- .fb_curveball_controls(n_ones, burnin_trades, thin_trades)
  b_tr <- controls$burn
  t_tr <- controls$thin

  expand_vec <- function(v, fill = NA_real_) {
    out <- rep(fill, n_cells)
    out[occ_rows] <- v
    out
  }

  if (is_multi) {
    mt <- .fb_prepare_multiphylo_trees(tree, sp_present, keep_phys = FALSE)
    cb <- canape_multiphylo_v5_cpp(
      occ_bits_raw = occ_bits_raw,
      n_occ = n_occ,
      n_sp = n_sp_occ,
      area_occ = area_occ,
      trees_tip_to_sp0 = mt$tip_to_sp0,
      trees_po_parent0 = mt$po_parent0,
      trees_po_child0 = mt$po_child0,
      trees_edge_child0 = mt$edge_child0,
      trees_n_nodes = mt$n_nodes,
      trees_edge_len_obs = mt$edge_len_obs,
      trees_edge_len_alt = mt$edge_len_alt,
      include_rpd = isTRUE(include_rpd),
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      alpha = as.numeric(alpha),
      alpha_super = as.numeric(alpha_super),
      return_per_tree = mp_opts$return_per_tree,
      tree_block = mp_opts$tree_block,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads)),
      group_mode = sg$group_mode,
      site_groups0 = sg$site_groups0,
      n_site_groups = sg$n_site_groups,
      occ_x = sg$occ_x,
      occ_y = sg$occ_y,
      tile_dx = sg$tile_dx,
      tile_dy = sg$tile_dy,
      ram_budget_mb = ram_budget_mb_val
    )

    modal_full <- rep(0L, n_cells)
    modal_full[occ_rows] <- as.integer(cb$modal_code)
    modal_fac <- factor(class_levels[modal_full + 1L], levels = class_levels)
    status_full <- rep("unoccupied", n_cells)
    status_full[occ_rows] <- "assessed"

    cells_df <- data.frame(
      code = modal_full,
      class = modal_fac,
      row_status = status_full,
      modal_code = modal_full,
      modal_class = modal_fac,
      P_Unoccupied = expand_vec(cb$P_Unoccupied, fill = 1.0),
      P_NS = expand_vec(cb$P_NS, fill = 0.0),
      P_Neo = expand_vec(cb$P_Neo, fill = 0.0),
      P_Paleo = expand_vec(cb$P_Paleo, fill = 0.0),
      P_Mixed = expand_vec(cb$P_Mixed, fill = 0.0),
      P_Super = expand_vec(cb$P_Super, fill = 0.0),
      class_stability = expand_vec(cb$class_stability, fill = 1.0),
      class_entropy = expand_vec(cb$class_entropy, fill = 0.0),
      PE_obs = expand_vec(cb$PE_obs_q500),
      PE_alt = expand_vec(cb$PE_alt_q500),
      RPE = expand_vec(cb$RPE_q500),
      PE_obs_q025 = expand_vec(cb$PE_obs_q025),
      PE_obs_q500 = expand_vec(cb$PE_obs_q500),
      PE_obs_q975 = expand_vec(cb$PE_obs_q975),
      RPE_q025 = expand_vec(cb$RPE_q025),
      RPE_q500 = expand_vec(cb$RPE_q500),
      RPE_q975 = expand_vec(cb$RPE_q975),
      RPD_q025 = expand_vec(cb$RPD_q025),
      RPD_q500 = expand_vec(cb$RPD_q500),
      RPD_q975 = expand_vec(cb$RPD_q975),
      p_pe_o_hi = expand_vec(cb$p_pe_o_hi),
      p_pe_a_hi = expand_vec(cb$p_pe_a_hi),
      p_rpe_hi = expand_vec(cb$p_rpe_hi),
      p_rpe_lo = expand_vec(cb$p_rpe_lo),
      stringsAsFactors = FALSE
    )
    if (isTRUE(include_rpd)) {
      cells_df$PD_obs <- expand_vec(cb$PD_obs_q500)
      cells_df$PD_alt <- expand_vec(cb$PD_alt_q500)
      cells_df$RPD <- expand_vec(cb$RPD_q500)
      cells_df$PD_obs_q025 <- expand_vec(cb$PD_obs_q025)
      cells_df$PD_obs_q500 <- expand_vec(cb$PD_obs_q500)
      cells_df$PD_obs_q975 <- expand_vec(cb$PD_obs_q975)
      cells_df$p_pd_o_hi <- expand_vec(cb$p_pd_o_hi)
      cells_df$p_pd_o_lo <- expand_vec(cb$p_pd_o_lo)
      cells_df$p_rpd_hi <- expand_vec(cb$p_rpd_hi)
      cells_df$p_rpd_lo <- expand_vec(cb$p_rpd_lo)
    }

    cnts <- tabulate(modal_full + 1L, nbins = 6L)
    sum_df <- data.frame(
      code = 0:5,
      class = class_levels,
      n_cells = as.integer(cnts),
      pct_occupied = c(NA_real_, 100 * cnts[2:6] / n_occ),
      stringsAsFactors = FALSE
    )

    r_out <- NULL
    if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
      r_cols <- c(
        "modal_code",
        "class_stability",
        "class_entropy",
        "P_Unoccupied",
        "P_NS",
        "P_Neo",
        "P_Paleo",
        "P_Mixed",
        "P_Super",
        "PE_obs_q500",
        "RPE_q500",
        "RPD_q500"
      )
      r_out <- biodiv_to_raster(cells_df[, r_cols, drop = FALSE], sl)
      terra::set.cats(r_out, layer = 1L, value = data.frame(id = 0:5, modal_code = class_levels))
    }

    n_u <- as.integer(cb$n_unique_clades)
    n_te <- as.integer(cb$n_total_edges)
    res_obj <- list(
      cells = cells_df,
      summary = sum_df,
      raster = r_out,
      metadata = list(
        n_cells = n_cells,
        n_occ = n_occ,
        n_sp_present = n_sp_occ,
        n_ones = n_ones,
        n_rand = n_rand,
        burnin_trades = b_tr,
        thin_trades = t_tr,
        n_chains = n_chains,
        alpha = alpha,
        alpha_super = alpha_super,
        include_rpd = isTRUE(include_rpd),
        seed = as.integer(seed),
        multi_tree = TRUE,
        n_trees = mt$M,
        n_unique_clades = n_u,
        n_total_edges = n_te,
        clade_dedup_ratio = if (n_te > 0L) n_u / n_te else NA_real_,
        tree_block = mp_opts$tree_block,
        pass_size_used = as.integer(cb$pass_size_used),
        n_passes_used = as.integer(cb$n_passes_used),
        ram_budget_mb_used = as.numeric(cb$ram_budget_mb_used),
        return_per_tree = mp_opts$return_per_tree,
        site_groups_mode = sg$mode_label,
        n_site_groups = if (sg$group_mode == 1L) sg$n_site_groups else NA_integer_
      )
    )
    null_diag <- .fb_grouped_null_diagnostics(cb, sg)
    if (!is.null(null_diag)) {
      res_obj$metadata$null_diagnostics <- null_diag
    }
    if (mp_opts$return_per_tree) {
      ptc <- cb$per_tree_codes
      colnames(ptc) <- mt$tree_names
      res_obj$per_tree_codes <- ptc
    }
    return(.fb_attach_meta(
      structure(res_obj, class = "biodiv_canape"),
      function_name = "biodiv_canape",
      null_model = if (sg$group_mode > 0L) "curveball_grouped" else "curveball",
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      multi_tree = TRUE,
      n_trees = mt$M,
      site_groups_mode = sg$mode_label,
      n_threads = max(1L, as.integer(n_threads)),
      seed = as.integer(seed),
      parity_ref = .fb_parity_ver("canaper")
    ))
  }

  # Single-tree path: Prune tree cleanly to present species BEFORE constructing equal-branch comparison tree!
  tb <- .fb_prepare_tree_bits(tree, sp_present)
  elen_obs <- tb$edge_len
  elen_alt <- rep(mean(elen_obs), length(elen_obs))

  cb <- if (sg$group_mode > 0L) {
    mp_cb <- canape_multiphylo_v5_cpp(
      occ_bits_raw = occ_bits_raw,
      n_occ = n_occ,
      n_sp = n_sp_occ,
      area_occ = area_occ,
      trees_tip_to_sp0 = list(tb$tip_to_sp0),
      trees_po_parent0 = list(tb$po_parent0),
      trees_po_child0 = list(tb$po_child0),
      trees_edge_child0 = list(tb$edge_child0),
      trees_n_nodes = as.integer(tb$n_nodes),
      trees_edge_len_obs = list(elen_obs),
      trees_edge_len_alt = list(elen_alt),
      include_rpd = isTRUE(include_rpd),
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      alpha = as.numeric(alpha),
      alpha_super = as.numeric(alpha_super),
      return_per_tree = FALSE,
      tree_block = 1L,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads)),
      group_mode = sg$group_mode,
      site_groups0 = sg$site_groups0,
      n_site_groups = sg$n_site_groups,
      occ_x = sg$occ_x,
      occ_y = sg$occ_y,
      tile_dx = sg$tile_dx,
      tile_dy = sg$tile_dy,
      ram_budget_mb = ram_budget_mb_val
    )
    out_cb <- list(
      PE_obs = mp_cb$PE_obs_q500,
      PE_alt = mp_cb$PE_alt_q500,
      RPE = mp_cb$RPE_q500,
      p_pe_o_hi = mp_cb$p_pe_o_hi,
      p_pe_a_hi = mp_cb$p_pe_a_hi,
      p_rpe_hi = mp_cb$p_rpe_hi,
      p_rpe_lo = mp_cb$p_rpe_lo,
      null_diagnostics = .fb_grouped_null_diagnostics(mp_cb, sg)
    )
    if (isTRUE(include_rpd)) {
      out_cb$PD_obs <- mp_cb$PD_obs_q500
      out_cb$PD_alt <- mp_cb$PD_alt_q500
      out_cb$RPD <- mp_cb$RPD_q500
      out_cb$p_pd_o_hi <- mp_cb$p_pd_o_hi
      out_cb$p_pd_o_lo <- mp_cb$p_pd_o_lo
      out_cb$p_rpd_hi <- mp_cb$p_rpd_hi
      out_cb$p_rpd_lo <- mp_cb$p_rpd_lo
    }
    out_cb
  } else if (isTRUE(include_rpd)) {
    canape_rpd_v4_cpp(
      occ_bits_raw = occ_bits_raw,
      n_occ = n_occ,
      n_sp = n_sp_occ,
      area_occ = area_occ,
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len_obs = elen_obs,
      edge_len_alt = elen_alt,
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads))
    )
  } else {
    canape_curveball_v3_cpp(
      occ_bits_raw = occ_bits_raw,
      n_occ = n_occ,
      n_sp = n_sp_occ,
      area_occ = area_occ,
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len_obs = elen_obs,
      edge_len_alt = elen_alt,
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads))
    )
  }

  # Mishler et al. (2014) & canaper::cpr_classify_endem() 6-class precedence
  # applied to fastbiodiv's inclusive add-one (k + 1) / (n_valid + 1) tails:
  # 0=Unoccupied, 1=Not significant, 2=Neo, 3=Paleo, 4=Mixed, 5=Super
  # Neo- and Paleo-endemism (two-tailed significant RPE) take precedence over Mixed & Super.
  sig_any <- (cb$p_pe_o_hi <= alpha) | (cb$p_pe_a_hi <= alpha)
  sig_both <- (cb$p_pe_o_hi <= alpha_super) & (cb$p_pe_a_hi <= alpha_super)
  half_a <- alpha / 2.0

  cat_occ <- rep(1L, n_occ)
  cat_occ[sig_any] <- 4L
  cat_occ[sig_both] <- 5L
  cat_occ[sig_any & !is.na(cb$p_rpe_lo) & (cb$p_rpe_lo <= half_a)] <- 2L
  cat_occ[sig_any & !is.na(cb$p_rpe_hi) & (cb$p_rpe_hi <= half_a)] <- 3L

  code_full <- rep(0L, n_cells)
  code_full[occ_rows] <- cat_occ

  status_full <- rep("unoccupied", n_cells)
  status_full[occ_rows] <- "assessed"
  cells_df <- data.frame(
    code = code_full,
    class = factor(class_levels[code_full + 1L], levels = class_levels),
    row_status = status_full,
    PE_obs = expand_vec(cb$PE_obs),
    PE_alt = expand_vec(cb$PE_alt),
    RPE = expand_vec(cb$RPE),
    p_pe_o_hi = expand_vec(cb$p_pe_o_hi),
    p_pe_a_hi = expand_vec(cb$p_pe_a_hi),
    p_rpe_hi = expand_vec(cb$p_rpe_hi),
    p_rpe_lo = expand_vec(cb$p_rpe_lo),
    stringsAsFactors = FALSE
  )
  if (isTRUE(include_rpd)) {
    cells_df$PD_obs <- expand_vec(cb$PD_obs)
    cells_df$PD_alt <- expand_vec(cb$PD_alt)
    cells_df$RPD <- expand_vec(cb$RPD)
    cells_df$p_pd_o_hi <- expand_vec(cb$p_pd_o_hi)
    cells_df$p_pd_o_lo <- expand_vec(cb$p_pd_o_lo)
    cells_df$p_rpd_hi <- expand_vec(cb$p_rpd_hi)
    cells_df$p_rpd_lo <- expand_vec(cb$p_rpd_lo)
  }

  cnts <- tabulate(code_full + 1L, nbins = 6L)
  sum_df <- data.frame(
    code = 0:5,
    class = class_levels,
    n_cells = as.integer(cnts),
    pct_occupied = c(NA_real_, 100 * cnts[2:6] / n_occ),
    stringsAsFactors = FALSE
  )

  r_out <- NULL
  if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
    r_out <- biodiv_to_raster(code_full, sl, layer_names = "CANAPE")
    terra::set.cats(r_out, layer = 1L, value = data.frame(id = 0:5, CANAPE = class_levels))
  }

  meta_out <- list(
    n_cells = n_cells,
    n_occ = n_occ,
    n_sp_present = n_sp_occ,
    n_ones = n_ones,
    n_rand = n_rand,
    burnin_trades = b_tr,
    thin_trades = t_tr,
    n_chains = n_chains,
    alpha = alpha,
    alpha_super = alpha_super,
    seed = as.integer(seed),
    site_groups_mode = sg$mode_label,
    n_site_groups = if (sg$group_mode == 1L) sg$n_site_groups else NA_integer_
  )
  if (!is.null(cb$null_diagnostics)) {
    meta_out$null_diagnostics <- cb$null_diagnostics
  }

  .fb_attach_meta(
    structure(
      list(
        cells = cells_df,
        summary = sum_df,
        raster = r_out,
        metadata = meta_out
      ),
      class = "biodiv_canape"
    ),
    function_name = "biodiv_canape",
    null_model = if (sg$group_mode > 0L) "curveball_grouped" else "curveball",
    n_rand = n_rand,
    burnin_trades = b_tr,
    thin_trades = t_tr,
    n_chains = n_chains,
    multi_tree = FALSE,
    n_trees = 1L,
    site_groups_mode = sg$mode_label,
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed),
    parity_ref = .fb_parity_ver("canaper")
  )
}

#' @export
print.biodiv_canape <- function(x, ...) {
  if (isTRUE(x$metadata$multi_tree)) {
    cat(sprintf(
      "<biodiv_canape [multiPhylo: %d trees, %d unique clades]> %d occupied / %d cells | %d present species | %d perms\n",
      x$metadata$n_trees,
      x$metadata$n_unique_clades,
      x$metadata$n_occ,
      x$metadata$n_cells,
      x$metadata$n_sp_present,
      x$metadata$n_rand
    ))
  } else {
    cat(sprintf(
      "<biodiv_canape> %d occupied / %d cells | %d present species | %d Curveball perms\n",
      x$metadata$n_occ,
      x$metadata$n_cells,
      x$metadata$n_sp_present,
      x$metadata$n_rand
    ))
  }
  s <- x$summary[x$summary$code > 0L, , drop = FALSE]
  for (i in seq_len(nrow(s))) {
    cat(sprintf("  %-18s : %6d (%.1f%%)\n", s$class[i], s$n_cells[i], s$pct_occupied[i]))
  }
  invisible(x)
}
