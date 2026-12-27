# Internal helper: validate phylo tree, prune to species_vec, and build packed edge descendant bitsets
.fb_prepare_tree_bits <- function(tree, species_vec) {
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
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  }
  .fb_check_taxa(species_vec, length(species_vec))
  .fb_check_taxa(tree$tip.label, length(tree$tip.label), "tip labels in `tree`")
  if (!isTRUE(ape::is.rooted(tree))) {
    stop("`tree` must be rooted before pruning. Supply a rooted phylogeny.", call. = FALSE)
  }
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths (`edge.length`).", call. = FALSE)
  }
  if (length(species_vec) < 2L) {
    stop(
      "Phylogenetic calculations with `tree` require at least 2 distinct species in `x`.",
      call. = FALSE
    )
  }
  miss <- setdiff(species_vec, tree$tip.label)
  if (length(miss) > 0L) {
    stop(
      sprintf("Species missing from `tree`: %s", paste(utils::head(miss, 10L), collapse = ", ")),
      call. = FALSE
    )
  }
  if (
    length(tree$tip.label) == length(species_vec) && all(tree$tip.label %in% species_vec)
  ) {
    phy <- tree
  } else {
    phy <- ape::keep.tip(tree, species_vec)
  }
  if (is.null(phy) || !inherits(phy, "phylo") || length(phy$tip.label) < 2L) {
    stop(
      "Pruning `tree` to species in `x` yielded fewer than 2 tips; phylogenetic calculations require at least 2 matched species.",
      call. = FALSE
    )
  }
  if (!isTRUE(ape::is.rooted(phy))) {
    stop("The pruned `tree` must remain rooted for phylogenetic metrics.", call. = FALSE)
  }
  if (sum(phy$edge.length) <= 0) {
    stop("Pruned `tree` has zero total branch length.", call. = FALSE)
  }

  nt <- length(phy$tip.label)
  nn <- phy$Nnode
  # Map tip index in phy -> 1-based species index in species_vec
  tip_to_sp <- match(phy$tip.label, species_vec)
  desc <- vector("list", nt + nn)
  for (i in seq_len(nt)) {
    desc[[i]] <- tip_to_sp[i]
  }

  po <- ape::reorder.phylo(phy, "postorder")$edge
  for (r in seq_len(nrow(po))) {
    p <- po[r, 1L]
    ch <- po[r, 2L]
    desc[[p]] <- c(desc[[p]], desc[[ch]])
  }

  n_edges <- nrow(phy$edge)
  edge_desc <- lapply(seq_len(n_edges), function(ei) desc[[phy$edge[ei, 2L]]])
  ebits <- pack_edge_desc_u64_cpp(edge_desc, length(species_vec))
  list(
    phy = phy,
    edge_bits = ebits,
    edge_len = as.numeric(phy$edge.length),
    tip_to_sp0 = as.integer(tip_to_sp - 1L),
    po_parent0 = as.integer(po[, 1L] - 1L),
    po_child0 = as.integer(po[, 2L] - 1L),
    edge_child0 = as.integer(phy$edge[, 2L] - 1L),
    n_nodes = as.integer(nt + nn)
  )
}

#' Bitset Alpha Diversity, Faith's PD, and Within-Domain / Full-Range Endemism
#'
#' Computes Species Richness (`SR`), Weighted Endemism (`WE`), Corrected
#' Weighted Endemism (`CWE`), Faith's or proportional Phylogenetic Diversity
#' (`PD`), and Rosauer (2009) Phylogenetic Endemism (`PE`) in a single compiled
#' C++17 OpenMP pass over `cell_major_u64` bitsets. When external full-range
#' species areas (`external_range_km2`) are supplied, eliminates closed-domain
#' edge bias in `CWE` and computes the overlap-scaled full-range `PE` alongside
#' exact mathematical branch-union bounds (`PE_bound_lo <= PE <= PE_bound_hi`)
#' and exact within-domain `PE_within_domain`.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix (forwarded to [biodiv_as_cube()]).
#' @param tree Optional rooted `ape::phylo` phylogeny with non-negative branch
#'   lengths covering all species in `x`. Species IDs and tip labels must each
#'   be unique, non-missing and non-blank. The tree must remain rooted after pruning.
#' @param regime,scenario Passed to [biodiv_as_cube()] when `x` is an `esm_cube`.
#' @param cell_area_km2 Optional scalar or length-`n_valid_cells` numeric vector
#'   of cell areas in \eqn{\text{km}^2}. Explicit values override the areas in
#'   a packed slice for this call and its returned slice. The input is unchanged.
#' @param external_range_km2 Optional named (or species-aligned) numeric vector
#'   of full-range species areas in \eqn{\text{km}^2} (e.g., national or global
#'   range sizes) for edge-corrected `CWE` and bounded full-range `PE`.
#'   Named ranges require unique, non-missing species IDs in both inputs.
#' @param proportional_pd Logical; if `TRUE` (default), scales `PD` to `[0, 1]`
#'   by dividing by total pruned tree length.
#' @param as_raster Logical; if `TRUE` and `grid_meta` is available, returns a
#'   multi-layer `terra::SpatRaster` in `$raster`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_alpha"` containing `$metrics`
#'   (`data.frame`), optional `$raster`, and `$metadata`.
#' @references
#' Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity.
#' *Biological Conservation*, 61(1), 1-10.
#' <https://doi.org/10.1016/0006-3207(92)91201-3>.
#'
#' Crisp, M. D., Laffan, S., Linder, H. P. & Monro, A. (2001). Endemism in the
#' Australian flora. *Journal of Biogeography*, 28(2), 183-198.
#' <https://doi.org/10.1046/j.1365-2699.2001.00524.x>. (Weighted and
#' Corrected Weighted Endemism.)
#'
#' Rosauer, D., Laffan, S. W., Crisp, M. D., Donnellan, S. C. & Cook, L. G.
#' (2009). Phylogenetic endemism: a new approach for identifying geographical
#' concentrations of evolutionary history. *Molecular Ecology*, 18(19),
#' 4061-4072. <https://doi.org/10.1111/j.1365-294X.2009.04311.x>.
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
#' @export
biodiv_alpha <- function(
  x,
  tree = NULL,
  regime = NULL,
  scenario = NULL,
  cell_area_km2 = NULL,
  external_range_km2 = NULL,
  proportional_pd = TRUE,
  as_raster = FALSE,
  n_threads = 1L
) {
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario, cell_area_km2 = cell_area_km2)
  has_tree <- !is.null(tree)
  ebits <- raw(0)
  elen <- numeric(0)
  if (has_tree) {
    tb <- .fb_prepare_tree_bits(tree, sl$species)
    ebits <- tb$edge_bits
    elen <- tb$edge_len
  }

  has_ext <- !is.null(external_range_km2)
  ext_vec <- numeric(0)
  if (has_ext) {
    if (!is.null(names(external_range_km2))) {
      # match() otherwise accepts missing IDs and silently takes the first duplicate.
      for (ids in list(sl$species, names(external_range_km2))) {
        if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
          stop(
            "Named ranges require unique, non-missing species IDs in both inputs.",
            call. = FALSE
          )
        }
      }
      idx <- match(sl$species, names(external_range_km2))
      if (any(is.na(idx))) {
        stop("`external_range_km2` is missing entries for some species in `x`.", call. = FALSE)
      }
      ext_vec <- as.numeric(external_range_km2[idx])
    } else {
      if (length(external_range_km2) != sl$n_species) {
        stop("Unnamed `external_range_km2` must have length equal to `n_species`.", call. = FALSE)
      }
      ext_vec <- as.numeric(external_range_km2)
    }
    if (any(!is.finite(ext_vec) | ext_vec < 0)) {
      stop(
        "`external_range_km2` must contain only finite non-negative values (>= 0).",
        call. = FALSE
      )
    }
  }

  res <- alpha_bitset_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    area_v = sl$cell_area_km2,
    has_tree = has_tree,
    edge_bits_raw = ebits,
    edge_len = elen,
    has_ext_range = has_ext,
    ext_range_km2 = ext_vec,
    proportional_pd = isTRUE(proportional_pd),
    n_threads = max(1L, as.integer(n_threads))
  )

  df <- as.data.frame(res, stringsAsFactors = FALSE)
  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) biodiv_to_raster(df, sl) else NULL

  res_obj <- structure(
    list(
      metrics = df,
      raster = r_out,
      slice = sl,
      metadata = list(
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species,
        has_tree = has_tree,
        proportional_pd = isTRUE(proportional_pd),
        full_range_mode = has_ext
      )
    ),
    class = "biodiv_alpha"
  )
  .fb_attach_meta(
    res_obj,
    function_name = "biodiv_alpha",
    multi_tree = FALSE,
    n_trees = if (has_tree) 1L else 0L,
    n_threads = max(1L, as.integer(n_threads)),
    seed = NA_integer_,
    parity_ref = paste(.fb_parity_ver("phyloregion"), .fb_parity_ver("phyloraster"), sep = "; ")
  )
}

#' Identify Top-Percentile Priority Hotspots (`L1`/`L5`/`L10`), Persistent Anthropocene Refugia, and Conservation Gaps
#'
#' Flags top-percentile priority hotspots strictly over positive finite cells
#' (`x > 0`) for either a single biodiversity metric (e.g., `SR`, `PD`, `CWE`,
#' `PE`) or multiple metrics combined via intersection (default: `CWE` \eqn{\cap}
#' `PE` Priority Hotspots) or union. When multiple future surfaces are supplied,
#' identifies persistent candidate Anthropocene refugia remaining hotspots across
#' baseline and future scenarios under strict (`100%`), majority (`>= 50%`), or
#' custom `refugia_fraction` persistence rules. When protected-area coverage
#' (`pa_coverage_pct` or `pa_mask`) is supplied, flags Priority Conservation Gaps
#' falling below `gap_threshold_pct` (default `10%`).
#'
#' @param baseline Numeric vector or single-layer `terra::SpatRaster` for
#'   single-metric hotspots, OR a multi-layer `SpatRaster`, named `list` of
#'   vectors/`SpatRaster`s (e.g., `list(CWE = ..., PE = ...)`), or multi-column
#'   numeric matrix/`data.frame` for multi-metric Priority Hotspots.
#' @param futures Optional future scenario surfaces. In single-metric mode: a
#'   numeric matrix (`n_cells x n_futures`), `list` of numeric vectors or
#'   single-layer `SpatRaster`s, multi-layer `SpatRaster`, or single vector. In
#'   multi-metric mode: either (a) a scenario-major `list` where each element is
#'   a multi-layer `SpatRaster`, named `list` of metric vectors/`SpatRaster`s, or
#'   `n_cells x n_metrics` matrix (one element per scenario), or (b) a
#'   metric-major named `list` keyed by the baseline metric names where each
#'   element holds that metric's future stack/matrix/list across scenarios.
#' @param top_pcts Numeric vector of top-percentage thresholds in `(0, 100]`
#'   (default `c(1, 5, 10)` yielding `L1`, `L5`, `L10`).
#' @param refugia_rule Persistence criterion across future scenarios for
#'   `$refugia`: `"majority"` (default, `>= 0.5`), `"strict"` (`1.0`, all
#'   futures), or `"fraction"` (uses `refugia_fraction`).
#' @param refugia_fraction Minimum fraction of future scenarios in `(0, 1]`
#'   required when `refugia_rule = "fraction"` (default `0.5`).
#' @param combine Multi-metric combination rule: `"intersect"` (default, cells
#'   flagged in every metric, e.g., `CWE` \eqn{\cap} `PE` Priority Hotspots) or
#'   `"union"` (cells flagged in at least one metric). Ignored for single-metric
#'   inputs.
#' @param pa_coverage_pct Optional numeric vector (length `n_cells`) or
#'   single-layer `SpatRaster` giving per-cell protected-area coverage in
#'   percent (`0` to `100`). Mutually exclusive with `pa_mask`.
#' @param pa_mask Optional logical or binary `0`/`1` vector (length `n_cells`)
#'   or single-layer `SpatRaster` indicating protected cells (`TRUE`/`1` =
#'   `100%` protected, `FALSE`/`0`/`NA` = `0%`). Mutually exclusive with
#'   `pa_coverage_pct`.
#' @param gap_threshold_pct Percentage protected-area threshold below which a
#'   hotspot or refugium cell is flagged as a Priority Conservation Gap
#'   (default `10`).
#' @param as_raster Logical; if `TRUE` and spatial raster inputs were supplied,
#'   returns aligned multi-layer `terra::SpatRaster` layers in `$raster`.
#'
#' @return An object of class `"biodiv_hotspots"` (with `attr(out, "esmverse_meta")`
#'   recorded metadata) containing:
#'   - `$hotspots`: logical matrix (`n_cells x length(top_pcts)`) of baseline
#'     (Priority) Hotspots;
#'   - `$thresholds`: named numeric vector (single-metric) or `n_metrics x length(top_pcts)`
#'     matrix (multi-metric) of positive-cell quantile cutoffs;
#'   - `$metric_hotspots`: named list of per-metric logical matrices in
#'     multi-metric mode (`NULL` in single-metric mode);
#'   - `$refugia`, `$refugia_strict`, `$refugia_majority`, `$future_persistence_frac`:
#'     logical/numeric persistence matrices when `futures` is provided (`NULL`
#'     otherwise);
#'   - `$conservation_gaps`, `$refugia_gaps`: logical gap matrices when
#'     `pa_coverage_pct` or `pa_mask` is supplied (`NULL` otherwise);
#'   - `$summary`: `data.frame` of per-tier counts, percentages, retention, and
#'     optional conservation-gap summaries;
#'   - `$raster`: optional aligned `SpatRaster` when `as_raster = TRUE`;
#'   - `$metadata`: run configuration metadata.
#' @references
#' Prendergast, J. R., Quinn, R. M., Lawton, J. H., Eversham, B. C. & Gibbons,
#' D. W. (1993). Rare species, the coincidence of diversity hotspots and
#' conservation strategies. *Nature*, 365(6444), 335-337.
#' <https://doi.org/10.1038/365335a0>.
#'
#' Williams, P., Gibbons, D., Margules, C., Rebelo, A., Humphries, C. & Pressey,
#' R. (1996). A comparison of richness hotspots, rarity hotspots, and
#' complementary areas for conserving diversity of British birds. *Conservation
#' Biology*, 10(1), 155-174. <https://doi.org/10.1046/j.1523-1739.1996.10010155.x>.
#'
#' Keppel, G., Van Niel, K. P., Wardell-Johnson, G. W., Yates, C. J., Byrne, M.,
#' Mucina, L., Schut, A. G. T., Hopper, S. D. & Franklin, S. E. (2012). Refugia:
#' identifying and understanding safe havens for biodiversity under climate
#' change. *Global Ecology and Biogeography*, 21(4), 393-404.
#' <https://doi.org/10.1111/j.1466-8238.2011.00686.x>.
#'
#' Kougioumoutzis, K., Kokkoris, I. P., Trigas, P., Strid, A. & Dimopoulos, P.
#' (2025). Projected impacts of climate and land use change on endemic plant
#' distributions in a Mediterranean island hotspot: The case of Evvia (Aegean,
#' Greece). *Climate*, 13(5), 100. <https://doi.org/10.3390/cli13050100>.
#' @export
biodiv_hotspots <- function(
  baseline,
  futures = NULL,
  top_pcts = c(1, 5, 10),
  refugia_rule = c("majority", "strict", "fraction"),
  refugia_fraction = 0.5,
  combine = c("intersect", "union"),
  pa_coverage_pct = NULL,
  pa_mask = NULL,
  gap_threshold_pct = 10,
  as_raster = FALSE
) {
  refugia_rule <- match.arg(refugia_rule)
  combine <- match.arg(combine)

  if (
    !is.numeric(top_pcts) ||
      length(top_pcts) < 1L ||
      any(!is.finite(top_pcts)) ||
      any(top_pcts <= 0 | top_pcts > 100)
  ) {
    stop("`top_pcts` must be a non-empty numeric vector with values in (0, 100].", call. = FALSE)
  }
  top_pcts <- as.numeric(top_pcts)
  if (identical(refugia_rule, "fraction")) {
    if (
      !is.numeric(refugia_fraction) ||
        length(refugia_fraction) != 1L ||
        !is.finite(refugia_fraction) ||
        refugia_fraction <= 0 ||
        refugia_fraction > 1
    ) {
      stop("`refugia_fraction` must be a single finite number in (0, 1].", call. = FALSE)
    }
  }
  frac_req <- switch(
    refugia_rule,
    majority = 0.5,
    strict = 1.0,
    fraction = as.numeric(refugia_fraction)
  )

  if (!is.null(pa_coverage_pct) && !is.null(pa_mask)) {
    stop("Supply at most one of `pa_coverage_pct` or `pa_mask`, not both.", call. = FALSE)
  }
  if (
    !is.numeric(gap_threshold_pct) ||
      length(gap_threshold_pct) != 1L ||
      !is.finite(gap_threshold_pct) ||
      gap_threshold_pct < 0 ||
      gap_threshold_pct > 100
  ) {
    stop("`gap_threshold_pct` must be a single finite number in [0, 100].", call. = FALSE)
  }
  gap_threshold_pct <- as.numeric(gap_threshold_pct)

  tmpl_r <- NULL
  check_geom <- function(r_new, ctx) {
    r1 <- r_new[[1L]]
    if (is.null(tmpl_r)) {
      tmpl_r <<- r1
    } else if (!isTRUE(terra::compareGeom(tmpl_r, r1, stopOnError = FALSE))) {
      stop(
        sprintf(
          "Spatial geometry mismatch in %s; all `SpatRaster` inputs must share identical grid geometry.",
          ctx
        ),
        call. = FALSE
      )
    }
  }

  # Parse baseline into an (n_cells x n_metrics) numeric matrix
  parse_slice <- function(obj, expected_names = NULL, expected_n = NULL, ctx = "`baseline`") {
    if (inherits(obj, "SpatRaster")) {
      check_geom(obj, ctx)
      mat <- terra::values(obj, mat = TRUE)
      if (!is.matrix(mat)) {
        mat <- matrix(as.numeric(mat), ncol = terra::nlyr(obj))
      }
      storage.mode(mat) <- "double"
      nms <- names(obj)
      if (is.null(nms) || length(nms) != ncol(mat) || any(!nzchar(nms))) {
        nms <- paste0("M", seq_len(ncol(mat)))
      }
      colnames(mat) <- nms
    } else if (is.list(obj) && !is.data.frame(obj)) {
      if (length(obj) < 1L) {
        stop(sprintf("%s cannot be an empty list.", ctx), call. = FALSE)
      }
      vecs <- lapply(seq_along(obj), function(i) {
        el <- obj[[i]]
        if (inherits(el, "SpatRaster")) {
          if (terra::nlyr(el) != 1L) {
            stop(
              sprintf("Each `SpatRaster` element of %s list must be single-layer.", ctx),
              call. = FALSE
            )
          }
          check_geom(el, ctx)
          as.numeric(terra::values(el, mat = FALSE))
        } else {
          as.numeric(el)
        }
      })
      lens <- vapply(vecs, length, integer(1))
      if (length(unique(lens)) != 1L) {
        stop(
          sprintf("All metric entries in %s must have identical cell counts.", ctx),
          call. = FALSE
        )
      }
      mat <- do.call(cbind, vecs)
      if (!is.matrix(mat)) {
        mat <- matrix(numeric(0), nrow = 0L, ncol = length(vecs))
      }
      nms <- names(obj)
      if (is.null(nms) || length(nms) != ncol(mat) || any(!nzchar(nms))) {
        nms <- paste0("M", seq_len(ncol(mat)))
      }
      colnames(mat) <- nms
    } else if (is.matrix(obj) || is.data.frame(obj)) {
      mat <- as.matrix(obj)
      storage.mode(mat) <- "double"
      nms <- colnames(mat)
      if (is.null(nms) || length(nms) != ncol(mat) || any(!nzchar(nms))) {
        nms <- paste0("M", seq_len(ncol(mat)))
      }
      colnames(mat) <- nms
    } else {
      v <- as.numeric(obj)
      mat <- matrix(v, nrow = length(v), ncol = 1L, dimnames = list(NULL, "Metric"))
    }

    if (!is.null(expected_n) && nrow(mat) != expected_n) {
      stop(
        sprintf("Cell count mismatch in %s (%d vs expected %d).", ctx, nrow(mat), expected_n),
        call. = FALSE
      )
    }
    if (!is.null(expected_names)) {
      if (ncol(mat) != length(expected_names)) {
        stop(
          sprintf(
            "Metric count mismatch in %s (%d vs expected %d).",
            ctx,
            ncol(mat),
            length(expected_names)
          ),
          call. = FALSE
        )
      }
      if (!is.null(colnames(mat)) && all(expected_names %in% colnames(mat))) {
        mat <- mat[, expected_names, drop = FALSE]
      } else {
        colnames(mat) <- expected_names
      }
    }
    mat
  }

  b_mat <- parse_slice(baseline, ctx = "`baseline`")
  n <- nrow(b_mat)
  n_metrics <- ncol(b_mat)
  metric_names <- colnames(b_mat)
  is_multi <- (n_metrics >= 2L)

  flag_one <- function(v, pct) {
    ok <- is.finite(v) & (v > 0)
    if (!any(ok)) {
      return(list(flag = rep(FALSE, length(v)), thr = NA_real_))
    }
    v_ok <- v[ok]
    if (min(v_ok) == max(v_ok)) {
      thr <- v_ok[1L]
    } else {
      thr <- stats::quantile(v_ok, probs = 1 - pct / 100, na.rm = TRUE, names = FALSE)
    }
    list(flag = ok & (v >= thr), thr = thr)
  }

  combine_flags <- function(flag_list) {
    if (length(flag_list) == 1L) {
      return(flag_list[[1L]])
    }
    if (identical(combine, "intersect")) {
      Reduce(`&`, flag_list)
    } else {
      Reduce(`|`, flag_list)
    }
  }

  lbls <- paste0("L", top_pcts)
  n_tiers <- length(top_pcts)
  h_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))

  if (!is_multi) {
    thrs <- stats::setNames(numeric(n_tiers), lbls)
    metric_hotspots <- NULL
    for (k in seq_len(n_tiers)) {
      f <- flag_one(b_mat[, 1L], top_pcts[k])
      h_mat[, k] <- f$flag
      thrs[k] <- f$thr
    }
  } else {
    thrs <- matrix(NA_real_, nrow = n_metrics, ncol = n_tiers, dimnames = list(metric_names, lbls))
    metric_hotspots <- stats::setNames(
      lapply(seq_len(n_metrics), function(m) {
        matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      }),
      metric_names
    )
    for (k in seq_len(n_tiers)) {
      tier_flags <- vector("list", n_metrics)
      for (m in seq_len(n_metrics)) {
        f <- flag_one(b_mat[, m], top_pcts[k])
        metric_hotspots[[m]][, k] <- f$flag
        thrs[m, k] <- f$thr
        tier_flags[[m]] <- f$flag
      }
      h_mat[, k] <- combine_flags(tier_flags)
    }
  }

  # Helper to parse a single-metric future stack into (n x n_scen) numeric matrix
  parse_single_future_stack <- function(fobj, ctx = "`futures`") {
    if (inherits(fobj, "SpatRaster")) {
      check_geom(fobj, ctx)
      fm <- terra::values(fobj, mat = TRUE)
      if (!is.matrix(fm)) {
        fm <- matrix(as.numeric(fm), ncol = terra::nlyr(fobj))
      }
      storage.mode(fm) <- "double"
    } else if (is.list(fobj) && !is.data.frame(fobj)) {
      if (length(fobj) < 1L) {
        stop(sprintf("%s cannot be an empty list.", ctx), call. = FALSE)
      }
      vecs <- lapply(fobj, function(el) {
        if (inherits(el, "SpatRaster")) {
          if (terra::nlyr(el) != 1L) {
            stop(
              sprintf("List elements of %s must be single-layer `SpatRaster`s.", ctx),
              call. = FALSE
            )
          }
          check_geom(el, ctx)
          as.numeric(terra::values(el, mat = FALSE))
        } else {
          as.numeric(el)
        }
      })
      fm <- do.call(cbind, vecs)
      if (!is.matrix(fm)) fm <- matrix(numeric(0), nrow = 0L, ncol = length(vecs))
    } else if (is.matrix(fobj) || is.data.frame(fobj)) {
      fm <- as.matrix(fobj)
      storage.mode(fm) <- "double"
    } else {
      v <- as.numeric(fobj)
      fm <- matrix(v, nrow = length(v), ncol = 1L)
    }
    if (nrow(fm) != n) {
      stop("`futures` row count must match `baseline`.", call. = FALSE)
    }
    if (ncol(fm) < 1L) {
      stop("`futures` must contain at least one scenario.", call. = FALSE)
    }
    fm
  }

  ref_mat <- NULL
  ref_strict_mat <- NULL
  ref_majority_mat <- NULL
  fut_frac <- NULL
  n_scen <- 0L

  if (!is.null(futures)) {
    if (!is_multi) {
      fmat <- parse_single_future_stack(futures, ctx = "`futures`")
      n_scen <- ncol(fmat)
      ref_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      ref_strict_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      ref_majority_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      fut_frac <- matrix(0.0, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      for (k in seq_len(n_tiers)) {
        cnt <- integer(n)
        for (s in seq_len(n_scen)) {
          cnt <- cnt + as.integer(flag_one(fmat[, s], top_pcts[k])$flag)
        }
        fr <- cnt / n_scen
        fut_frac[, k] <- fr
        ref_mat[, k] <- h_mat[, k] & (fr >= frac_req - 1e-12)
        ref_strict_mat[, k] <- h_mat[, k] & (cnt == n_scen)
        ref_majority_mat[, k] <- h_mat[, k] & (fr >= 0.5 - 1e-12)
      }
    } else {
      # Multi-metric futures: support metric-major (named list matching metric_names)
      # OR scenario-major (list of multi-layer SpatRasters / named lists / matrices, or single SpatRaster)
      is_metric_major <- is.list(futures) &&
        !is.data.frame(futures) &&
        !is.null(names(futures)) &&
        length(futures) == n_metrics &&
        all(metric_names %in% names(futures))

      if (is_metric_major) {
        m_stacks <- lapply(metric_names, function(mn) {
          parse_single_future_stack(futures[[mn]], ctx = sprintf("`futures[['%s']]`", mn))
        })
        sc_counts <- vapply(m_stacks, ncol, integer(1))
        if (length(unique(sc_counts)) != 1L) {
          stop(
            "All metrics in metric-major `futures` must have identical numbers of scenarios.",
            call. = FALSE
          )
        }
        n_scen <- sc_counts[1L]
        scen_mats <- lapply(seq_len(n_scen), function(s) {
          sm <- do.call(cbind, lapply(m_stacks, function(ms) ms[, s]))
          if (!is.matrix(sm)) {
            sm <- matrix(numeric(0), nrow = 0L, ncol = n_metrics)
          }
          colnames(sm) <- metric_names
          sm
        })
      } else {
        scen_list <- if (
          inherits(futures, "SpatRaster") || is.matrix(futures) || is.data.frame(futures)
        ) {
          list(futures)
        } else if (is.list(futures) && length(futures) >= 1L) {
          futures
        } else {
          stop(
            "Multi-metric `futures` must be a non-empty list of scenario objects or a metric-named list of stacks.",
            call. = FALSE
          )
        }
        n_scen <- length(scen_list)
        scen_mats <- lapply(seq_len(n_scen), function(s) {
          parse_slice(
            scen_list[[s]],
            expected_names = metric_names,
            expected_n = n,
            ctx = sprintf("`futures[[%d]]`", s)
          )
        })
      }

      ref_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      ref_strict_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      ref_majority_mat <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      fut_frac <- matrix(0.0, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      for (k in seq_len(n_tiers)) {
        cnt <- integer(n)
        for (s in seq_len(n_scen)) {
          sm <- scen_mats[[s]]
          s_flags <- lapply(seq_len(n_metrics), function(m) flag_one(sm[, m], top_pcts[k])$flag)
          cnt <- cnt + as.integer(combine_flags(s_flags))
        }
        fr <- cnt / n_scen
        fut_frac[, k] <- fr
        ref_mat[, k] <- h_mat[, k] & (fr >= frac_req - 1e-12)
        ref_strict_mat[, k] <- h_mat[, k] & (cnt == n_scen)
        ref_majority_mat[, k] <- h_mat[, k] & (fr >= 0.5 - 1e-12)
      }
    }
  }

  # Optional Protected-Area Conservation Gaps (< gap_threshold_pct)
  has_pa <- !is.null(pa_coverage_pct) || !is.null(pa_mask)
  conservation_gaps <- NULL
  refugia_gaps <- NULL
  pa_pct_clean <- NULL

  if (has_pa) {
    if (!is.null(pa_coverage_pct)) {
      pa_raw <- if (inherits(pa_coverage_pct, "SpatRaster")) {
        if (terra::nlyr(pa_coverage_pct) != 1L) {
          stop("`pa_coverage_pct` must be a single-layer `SpatRaster`.", call. = FALSE)
        }
        check_geom(pa_coverage_pct, "`pa_coverage_pct`")
        as.numeric(terra::values(pa_coverage_pct, mat = FALSE))
      } else {
        as.numeric(pa_coverage_pct)
      }
      if (length(pa_raw) != n) {
        stop("Length of `pa_coverage_pct` must match `baseline` cell count.", call. = FALSE)
      }
      fin_pa <- is.finite(pa_raw)
      if (any(pa_raw[fin_pa] < -1e-9 | pa_raw[fin_pa] > 100 + 1e-9)) {
        stop("`pa_coverage_pct` values must lie in [0, 100].", call. = FALSE)
      }
      pa_pct_clean <- ifelse(fin_pa, pmin(100.0, pmax(0.0, pa_raw)), 0.0)
    } else {
      pm_raw <- if (inherits(pa_mask, "SpatRaster")) {
        if (terra::nlyr(pa_mask) != 1L) {
          stop("`pa_mask` must be a single-layer `SpatRaster`.", call. = FALSE)
        }
        check_geom(pa_mask, "`pa_mask`")
        terra::values(pa_mask, mat = FALSE)
      } else {
        pa_mask
      }
      if (length(pm_raw) != n) {
        stop("Length of `pa_mask` must match `baseline` cell count.", call. = FALSE)
      }
      is_prot <- if (is.logical(pm_raw)) {
        !is.na(pm_raw) & pm_raw
      } else {
        pv <- as.numeric(pm_raw)
        is.finite(pv) & (pv > 0)
      }
      pa_pct_clean <- ifelse(is_prot, 100.0, 0.0)
    }

    is_gap_cell <- pa_pct_clean < gap_threshold_pct
    conservation_gaps <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
    for (k in seq_len(n_tiers)) {
      conservation_gaps[, k] <- h_mat[, k] & is_gap_cell
    }
    if (!is.null(ref_mat)) {
      refugia_gaps <- matrix(FALSE, nrow = n, ncol = n_tiers, dimnames = list(NULL, lbls))
      for (k in seq_len(n_tiers)) {
        refugia_gaps[, k] <- ref_mat[, k] & is_gap_cell
      }
    }
  }

  # Summary table (preserving exact single-metric column compatibility)
  pos_mat <- is.finite(b_mat) & (b_mat > 0)
  n_pos <- if (!is_multi || identical(combine, "intersect")) {
    sum(rowSums(pos_mat) == n_metrics)
  } else {
    sum(rowSums(pos_mat) >= 1L)
  }
  h_cnts <- as.integer(colSums(h_mat))

  sum_df <- data.frame(
    tier = lbls,
    top_pct = top_pcts,
    threshold = if (!is_multi) as.numeric(thrs) else rep(NA_real_, n_tiers),
    n_hotspot_cells = h_cnts,
    pct_of_positive = if (n_pos > 0L) 100 * h_cnts / n_pos else rep(NA_real_, n_tiers),
    n_refugia_cells = if (!is.null(ref_mat)) {
      as.integer(colSums(ref_mat))
    } else {
      rep(NA_integer_, n_tiers)
    },
    pct_retained = if (!is.null(ref_mat)) {
      ifelse(h_cnts > 0L, 100 * colSums(ref_mat) / h_cnts, NA_real_)
    } else {
      rep(NA_real_, n_tiers)
    },
    stringsAsFactors = FALSE
  )
  if (!is.null(ref_mat)) {
    sum_df$n_refugia_strict <- as.integer(colSums(ref_strict_mat))
    sum_df$n_refugia_majority <- as.integer(colSums(ref_majority_mat))
  }
  if (has_pa) {
    g_cnts <- as.integer(colSums(conservation_gaps))
    sum_df$n_gap_cells <- g_cnts
    sum_df$pct_hotspot_unprotected <- ifelse(h_cnts > 0L, 100 * g_cnts / h_cnts, NA_real_)
    sum_df$mean_hotspot_pa_pct <- vapply(
      seq_len(n_tiers),
      function(k) {
        idx <- which(h_mat[, k])
        if (length(idx) == 0L) NA_real_ else mean(pa_pct_clean[idx])
      },
      numeric(1)
    )
    if (!is.null(refugia_gaps)) {
      rg_cnts <- as.integer(colSums(refugia_gaps))
      r_cnts <- as.integer(colSums(ref_mat))
      sum_df$n_refugia_gap_cells <- rg_cnts
      sum_df$pct_refugia_unprotected <- ifelse(r_cnts > 0L, 100 * rg_cnts / r_cnts, NA_real_)
    }
  }

  # Optional aligned SpatRaster output
  r_out <- NULL
  if (isTRUE(as_raster)) {
    if (is.null(tmpl_r)) {
      stop(
        "`as_raster = TRUE` requires at least one `terra::SpatRaster` input (`baseline`, `futures`, or `pa_*`).",
        call. = FALSE
      )
    }
    valid_dom <- if (!is_multi || identical(combine, "intersect")) {
      rowSums(is.finite(b_mat)) == n_metrics
    } else {
      rowSums(is.finite(b_mat)) >= 1L
    }
    make_lyr <- function(v, nm, as_int = TRUE) {
      r <- terra::rast(tmpl_r)
      vals <- if (as_int) rep(NA_integer_, n) else rep(NA_real_, n)
      vals[valid_dom] <- if (as_int) as.integer(v[valid_dom]) else as.numeric(v[valid_dom])
      terra::values(r) <- vals
      names(r) <- nm
      r
    }
    lyrs <- list()
    for (k in seq_len(n_tiers)) {
      lyrs[[paste0("hotspot_", lbls[k])]] <- make_lyr(h_mat[, k], paste0("hotspot_", lbls[k]), TRUE)
    }
    if (!is.null(ref_mat)) {
      for (k in seq_len(n_tiers)) {
        lyrs[[paste0("refugia_", lbls[k])]] <- make_lyr(
          ref_mat[, k],
          paste0("refugia_", lbls[k]),
          TRUE
        )
        lyrs[[paste0("future_persistence_", lbls[k])]] <- make_lyr(
          fut_frac[, k],
          paste0("future_persistence_", lbls[k]),
          FALSE
        )
      }
    }
    if (!is.null(conservation_gaps)) {
      for (k in seq_len(n_tiers)) {
        lyrs[[paste0("gap_hotspot_", lbls[k])]] <- make_lyr(
          conservation_gaps[, k],
          paste0("gap_hotspot_", lbls[k]),
          TRUE
        )
      }
    }
    if (!is.null(refugia_gaps)) {
      for (k in seq_len(n_tiers)) {
        lyrs[[paste0("gap_refugia_", lbls[k])]] <- make_lyr(
          refugia_gaps[, k],
          paste0("gap_refugia_", lbls[k]),
          TRUE
        )
      }
    }
    r_out <- terra::rast(lyrs)
  }

  out <- structure(
    list(
      hotspots = h_mat,
      thresholds = thrs,
      metric_hotspots = metric_hotspots,
      refugia = ref_mat,
      refugia_strict = ref_strict_mat,
      refugia_majority = ref_majority_mat,
      future_persistence_frac = fut_frac,
      conservation_gaps = conservation_gaps,
      refugia_gaps = refugia_gaps,
      summary = sum_df,
      raster = r_out,
      metadata = list(
        mode = if (is_multi) "multi_metric" else "single_metric",
        metrics = metric_names,
        combine = if (is_multi) combine else NA_character_,
        top_pcts = top_pcts,
        refugia_rule = refugia_rule,
        refugia_fraction = frac_req,
        n_cells = n,
        n_positive_cells = as.integer(n_pos),
        n_futures = as.integer(n_scen),
        has_pa = has_pa,
        gap_threshold_pct = if (has_pa) gap_threshold_pct else NA_real_
      )
    ),
    class = "biodiv_hotspots"
  )

  .fb_attach_meta(
    out,
    function_name = "biodiv_hotspots",
    multi_tree = FALSE,
    n_trees = 0L,
    n_threads = 1L,
    seed = NA_integer_,
    parity_ref = "Prendergast et al. (1993); Williams et al. (1996); Keppel et al. (2012); Kougioumoutzis et al. (2025)",
    extra = list(
      mode = out$metadata$mode,
      metrics = metric_names,
      combine = out$metadata$combine,
      refugia_rule = refugia_rule,
      refugia_fraction = frac_req,
      n_futures = as.integer(n_scen),
      has_pa = has_pa,
      gap_threshold_pct = out$metadata$gap_threshold_pct
    )
  )
}

#' Bitwise Temporal Taxonomic & Phylogenetic Beta Diversity (`TBD` / `PBD`)
#'
#' Computes per-cell temporal beta diversity and its replacement vs.
#' richness-difference/nestedness partitioning between baseline (`cur`) and
#' future (`fut`) assemblages using hardware `popcount64` operations. Matches
#' `divraster::temp.beta` (`family = "jaccard"`, Carvalho/Podani) and Baselga
#' (2010) (`family = "sorensen"`) under unconstrained or minimal dispersal.
#'
#' @param cur,fut Baseline and future assemblage inputs (forwarded to
#'   [biodiv_as_cube()], must share identical `n_valid_cells` and `species`).
#' @param tree Optional rooted `ape::phylo` tree for phylogenetic temporal beta
#'   diversity (`PBD`).
#' @param regime,cur_scenario,fut_scenario Optional selectors when `cur`/`fut`
#'   are `esm_cube` handles.
#' @param family Partitioning family: `"jaccard"` (default; Carvalho/Podani:
#'   `Btotal`, `Brepl`, `Brich`, `Bratio`) or `"sorensen"` (Baselga: `Bsor`,
#'   `Bsim`, `Bnes`, `Bratio`).
#' @param dispersal `"unconstrained"` (default) or `"minimal"` (restricts future
#'   occupancy bitwise to `cur & fut`).
#' @param as_raster Logical; if `TRUE`, attaches `$raster` `SpatRaster`.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_beta"` with `$metrics` (`data.frame`),
#'   `$summary` (medians/IQRs), optional `$raster`, and `$metadata`.
#' @references
#' Baselga, A. (2010). Partitioning the turnover and nestedness components of
#' beta diversity. *Global Ecology and Biogeography*, 19(1), 134-143.
#' <https://doi.org/10.1111/j.1466-8238.2009.00490.x>.
#'
#' Carvalho, J. C., Cardoso, P. & Gomes, P. (2012). Determining the relative
#' roles of species replacement and species richness differences in generating
#' beta-diversity patterns. *Global Ecology and Biogeography*, 21(7), 760-771.
#' <https://doi.org/10.1111/j.1466-8238.2011.00694.x>.
#'
#' Leprieur, F., Albouy, C., De Bortoli, J., Cowman, P. F., Bellwood, D. R. &
#' Mouillot, D. (2012). Quantifying phylogenetic beta diversity: distinguishing
#' between 'true' turnover of lineages and phylogenetic diversity gradients.
#' *PLoS ONE*, 7(8), e42760. <https://doi.org/10.1371/journal.pone.0042760>.
#'
#' Mota, F. M. M., Alves-Ferreira, G., Talora, D. C. & Heming, N. M. (2023).
#' divraster: an R package to calculate taxonomic, functional and phylogenetic
#' diversity from rasters. *Ecography*, 2023(12), e06905.
#' <https://doi.org/10.1111/ecog.06905>.
#' @export
biodiv_beta_temporal <- function(
  cur,
  fut,
  tree = NULL,
  regime = NULL,
  cur_scenario = NULL,
  fut_scenario = NULL,
  family = c("jaccard", "sorensen"),
  dispersal = c("unconstrained", "minimal"),
  as_raster = FALSE,
  n_threads = 1L
) {
  family <- match.arg(family)
  dispersal <- match.arg(dispersal)
  n_threads <- .fb_resolve_threads(n_threads)

  sl0 <- biodiv_as_cube(cur, regime = regime, scenario = cur_scenario)
  sl1 <- biodiv_as_cube(fut, regime = regime, scenario = fut_scenario)
  if (!identical(sl0$species, sl1$species)) {
    stop("`cur` and `fut` must have identical species names and ordering.", call. = FALSE)
  }
  if (sl0$n_valid_cells != sl1$n_valid_cells) {
    stop(
      sprintf(
        "`cur` and `fut` must have identical valid cell counts (%d vs %d).",
        sl0$n_valid_cells,
        sl1$n_valid_cells
      ),
      call. = FALSE
    )
  }

  # B1: Enforce strict spatial identity when spatial metadata is present (no silent resampling/reordering)
  gm0 <- sl0$grid_meta
  gm1 <- sl1$grid_meta
  has_gm0 <- !is.null(gm0)
  has_gm1 <- !is.null(gm1)
  if (has_gm0 != has_gm1) {
    stop("`cur` and `fut` cannot mix spatially referenced and non-spatial inputs.", call. = FALSE)
  }
  if (has_gm0 && has_gm1) {
    if (
      !identical(as.integer(gm0$nrow), as.integer(gm1$nrow)) ||
        !identical(as.integer(gm0$ncol), as.integer(gm1$ncol))
    ) {
      stop(
        sprintf(
          "Spatial grid dimensions of `cur` (%dx%d) and `fut` (%dx%d) do not match.",
          as.integer(gm0$nrow),
          as.integer(gm0$ncol),
          as.integer(gm1$nrow),
          as.integer(gm1$ncol)
        ),
        call. = FALSE
      )
    }
    e0 <- as.numeric(gm0$ext)
    e1 <- as.numeric(gm1$ext)
    if (
      length(e0) != 4L || length(e1) != 4L || max(abs(e0 - e1)) > 1e-9 * max(1.0, abs(e0), abs(e1))
    ) {
      stop("Spatial extents of `cur` and `fut` do not match.", call. = FALSE)
    }
    c0 <- if (is.null(gm0$crs)) "" else trimws(as.character(gm0$crs)[1L])
    c1 <- if (is.null(gm1$crs)) "" else trimws(as.character(gm1$crs)[1L])
    crs_ok <- if (!nzchar(c0) && !nzchar(c1)) {
      TRUE
    } else if (!nzchar(c0) || !nzchar(c1)) {
      FALSE
    } else {
      isTRUE(tryCatch(terra::same.crs(c0, c1), error = function(e) identical(c0, c1)))
    }
    if (!crs_ok) {
      stop("Coordinate reference systems (CRS) of `cur` and `fut` do not match.", call. = FALSE)
    }
    # Distinct sparse cells above the signed integer limit must never alias.
    vc0 <- .fb_grid_ids(gm0, sl0$n_valid_cells)
    vc1 <- .fb_grid_ids(gm1, sl1$n_valid_cells)
    if (!identical(vc0, vc1)) {
      stop(
        "Valid-cell masks/ordering (`valid_cells`) of `cur` and `fut` do not match; align grids explicitly before temporal beta comparison.",
        call. = FALSE
      )
    }
  }

  has_tree <- !is.null(tree)
  ebits <- raw(0)
  elen <- numeric(0)
  if (has_tree) {
    tb <- .fb_prepare_tree_bits(tree, sl0$species)
    ebits <- tb$edge_bits
    elen <- tb$edge_len
  }

  res <- beta_temporal_cpp(
    cur_raw = sl0$bits_raw,
    fut_raw = sl1$bits_raw,
    n_cells_d = as.numeric(sl0$n_valid_cells),
    n_sp = sl0$n_species,
    has_tree = has_tree,
    edge_bits_raw = ebits,
    edge_len = elen,
    minimal_dispersal = identical(dispersal, "minimal"),
    family_code = if (family == "jaccard") 0L else 1L,
    n_threads = max(1L, as.integer(n_threads))
  )

  df <- as.data.frame(res, stringsAsFactors = FALSE)
  r_out <- if (isTRUE(as_raster) && !is.null(sl0$grid_meta)) biodiv_to_raster(df, sl0) else NULL

  sum_df <- data.frame(
    metric = names(df),
    median = vapply(
      df,
      function(z) if (any(is.finite(z))) stats::median(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    iqr = vapply(
      df,
      function(z) if (any(is.finite(z))) stats::IQR(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    mean = vapply(
      df,
      function(z) if (any(is.finite(z))) mean(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    n_valid = vapply(df, function(z) sum(is.finite(z)), integer(1)),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  res_obj <- structure(
    list(
      metrics = df,
      summary = sum_df,
      raster = r_out,
      metadata = list(
        family = family,
        dispersal = dispersal,
        has_tree = has_tree,
        n_cells = sl0$n_valid_cells,
        n_species = sl0$n_species
      )
    ),
    class = "biodiv_beta"
  )
  .fb_attach_meta(
    res_obj,
    function_name = "biodiv_beta_temporal",
    multi_tree = FALSE,
    n_trees = if (has_tree) 1L else 0L,
    n_threads = max(1L, as.integer(n_threads)),
    seed = NA_integer_,
    parity_ref = .fb_parity_ver("divraster"),
    extra = list(family = family, dispersal = dispersal, has_tree = has_tree)
  )
}

#' Per-Species Environmental / Elevational Gradient Shift Under Minimal vs. Unconstrained Dispersal
#'
#' Computes each species' median and mean position along any continuous gradient
#' (e.g., elevation in metres, latitude, aridity) at baseline and future under
#' minimal (`cur & fut`) and/or unconstrained (`fut`) dispersal, plus assemblage
#' Wilcoxon signed-rank tests.
#'
#' @param cur,fut Baseline and future assemblage inputs (forwarded to
#'   [biodiv_as_cube()]).
#' @param gradient Numeric vector of length `n_valid_cells` (or single-layer
#'   `SpatRaster` aligned to `cur$grid_meta`).
#' @param regime,cur_scenario,fut_scenario Optional `esm_cube` selectors.
#'
#' @return A list with `$per_species` (`data.frame`) and `$summary` (Wilcoxon
#'   tests for minimal and unconstrained dispersal).
#' @references
#' Chen, I.-C., Hill, J. K., Ohlemüller, R., Roy, D. B. & Thomas, C. D. (2011).
#' Rapid range shifts of species associated with high levels of climate warming.
#' *Science*, 333(6045), 1024-1026. <https://doi.org/10.1126/science.1206432>.
#'
#' Lenoir, J., Gégout, J. C., Marquet, P. A., de Ruffray, P. & Brisse, H.
#' (2008). A significant upward shift in plant species optimum elevation during
#' the 20th century. *Science*, 320(5884), 1768-1771.
#' <https://doi.org/10.1126/science.1156831>.
#' @keywords internal
biodiv_gradient_shift <- function(
  cur,
  fut,
  gradient,
  regime = NULL,
  cur_scenario = NULL,
  fut_scenario = NULL
) {
  sl0 <- biodiv_as_cube(cur, regime = regime, scenario = cur_scenario)
  sl1 <- biodiv_as_cube(fut, regime = regime, scenario = fut_scenario)
  if (sl0$n_valid_cells != sl1$n_valid_cells || !identical(sl0$species, sl1$species)) {
    stop("`cur` and `fut` must share identical cell counts and species.", call. = FALSE)
  }

  g_vec <- if (inherits(gradient, "SpatRaster")) {
    if (is.null(sl0$grid_meta$valid_cells)) {
      stop("`cur` lacks `grid_meta$valid_cells` to index `gradient` raster.", call. = FALSE)
    }
    as.numeric(terra::values(gradient, mat = FALSE)[sl0$grid_meta$valid_cells])
  } else {
    as.numeric(gradient)
  }
  if (length(g_vec) != sl0$n_valid_cells) {
    stop("Length of `gradient` must equal `n_valid_cells`.", call. = FALSE)
  }

  m0 <- biodiv_unpack(sl0)
  m1 <- biodiv_unpack(sl1)
  n_sp <- sl0$n_species

  rows <- vector("list", n_sp)
  for (s in seq_len(n_sp)) {
    v0 <- m0[, s] == 1L
    v1 <- m1[, s] == 1L
    vm <- v0 & v1
    cur_med <- if (any(v0)) stats::median(g_vec[v0], na.rm = TRUE) else NA_real_
    unc_med <- if (any(v1)) stats::median(g_vec[v1], na.rm = TRUE) else NA_real_
    min_med <- if (any(vm)) stats::median(g_vec[vm], na.rm = TRUE) else NA_real_
    rows[[s]] <- data.frame(
      species = sl0$species[s],
      N_Cur = sum(v0),
      N_Fut_MinDisp = sum(vm),
      N_Fut_Uncon = sum(v1),
      Cur_Median = cur_med,
      Fut_MinDisp_Med = min_med,
      Shift_MinDisp = min_med - cur_med,
      Fut_Uncon_Med = unc_med,
      Shift_Uncon = unc_med - cur_med,
      stringsAsFactors = FALSE
    )
  }
  sp_df <- do.call(rbind, rows)

  test_col <- function(vals, label) {
    v <- vals[is.finite(vals)]
    if (length(v) < 2L) {
      return(data.frame(
        dispersal = label,
        n_persisting = length(v),
        median_shift = if (length(v) == 1L) v else NA_real_,
        iqr_shift = NA_real_,
        mean_shift = if (length(v) == 1L) v else NA_real_,
        pct_positive = if (length(v) == 1L) 100 * as.numeric(v > 0) else NA_real_,
        V_stat = NA_real_,
        p_value = NA_real_,
        stringsAsFactors = FALSE
      ))
    }
    wt <- suppressWarnings(stats::wilcox.test(v, mu = 0, exact = FALSE))
    data.frame(
      dispersal = label,
      n_persisting = length(v),
      median_shift = stats::median(v),
      iqr_shift = stats::IQR(v),
      mean_shift = mean(v),
      pct_positive = 100 * mean(v > 0),
      V_stat = unname(wt$statistic),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  }
  sum_df <- rbind(
    test_col(sp_df$Shift_MinDisp, "minimal"),
    test_col(sp_df$Shift_Uncon, "unconstrained")
  )

  list(per_species = sp_df, summary = sum_df)
}

#' @export
print.biodiv_alpha <- function(x, ...) {
  cat(sprintf(
    "<biodiv_alpha> %d cells x %d species | tree=%s | full_range=%s\n",
    x$metadata$n_cells,
    x$metadata$n_species,
    x$metadata$has_tree,
    x$metadata$full_range_mode
  ))
  cat(sprintf(
    "  Median SR=%.1f (max=%.0f) | Median CWE=%.5f%s\n",
    stats::median(x$metrics$SR),
    max(x$metrics$SR),
    stats::median(x$metrics$CWE),
    if (x$metadata$has_tree) {
      sprintf(
        " | Median PD=%.3f | Median PE=%.5f",
        stats::median(x$metrics$PD),
        stats::median(x$metrics$PE)
      )
    } else {
      ""
    }
  ))
  invisible(x)
}

#' @export
print.biodiv_hotspots <- function(x, ...) {
  m <- x$metadata
  mode_txt <- if (identical(m$mode, "multi_metric")) {
    sprintf(
      "%s (%s)",
      paste(m$metrics, collapse = if (identical(m$combine, "intersect")) " & " else " | "),
      m$combine
    )
  } else {
    m$metrics[1L]
  }
  cat(sprintf(
    "<biodiv_hotspots> %d cells (%d positive) | %s | futures=%d (%s) | PA=%s\n",
    m$n_cells,
    m$n_positive_cells,
    mode_txt,
    m$n_futures,
    m$refugia_rule,
    m$has_pa
  ))
  print(x$summary, row.names = FALSE)
  invisible(x)
}
