#' C++17 OpenMP Pairwise Taxonomic & Phylogenetic Beta Diversity
#'
#' Computes exact pairwise site-by-site taxonomic or phylogenetic dissimilarity
#' directly on `cell_major_u64` bitsets using hardware `popcount64` instructions
#' and branch-presence bitsets. Returns a standard R `"dist"` object ready for
#' hierarchical clustering, ordination, or [biodiv_bioregions()].
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix (forwarded to [biodiv_as_cube()]).
#' @param tree Optional rooted `ape::phylo` phylogeny covering all species in `x`
#'   for phylogenetic dissimilarity (`phylobeta`).
#' @param metric Dissimilarity index: `"simpson"` (default; Lennon/Baselga
#'   turnover component, following `phyloregion`), `"sorensen"` (total Sorensen),
#'   `"nestedness"` (Baselga nestedness-resultant component), or `"jaccard"`
#'   (total Jaccard).
#' @param sites Optional 1-based integer vector of valid-cell indices to include
#'   (defaults to all occupied cells with `SR > 0`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return A `"dist"` object with attributes `site_indices` (1-based valid-cell
#'   indices), `metric`, and `phylogenetic`.
#' @references
#' Baselga, A. (2010). Partitioning the turnover and nestedness components of
#' beta diversity. *Global Ecology and Biogeography*, 19(1), 134-143.
#' <https://doi.org/10.1111/j.1466-8238.2009.00490.x>.
#'
#' Lennon, J. J., Koleff, P., Greenwood, J. J. D. & Gaston, K. J. (2001). The
#' geographical structure of British bird distributions: diversity, spatial
#' turnover and scale. *Journal of Animal Ecology*, 70(6), 966-979.
#' <https://doi.org/10.1046/j.0021-8790.2001.00563.x>.
#'
#' Daru, B. H., Karunarathne, P. & Schliep, K. (2020). phyloregion: R package
#' for biogeographical regionalization and macroecology. *Methods in Ecology
#' and Evolution*, 11(11), 1483-1491.
#' <https://doi.org/10.1111/2041-210X.13478>.
#' @export
biodiv_pairwise_beta <- function(
  x,
  tree = NULL,
  metric = c("simpson", "sorensen", "nestedness", "jaccard"),
  sites = NULL,
  regime = NULL,
  scenario = NULL,
  n_threads = 1L
) {
  metric <- match.arg(metric)
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)

  if (is.null(sites)) {
    sites <- .fb_occupied_subset(sl)$occ_idx
  } else {
    if (!is.numeric(sites) || any(!is.finite(sites)) || any(sites != floor(sites))) {
      stop("`sites` must be finite 1-based integer cell indices without NAs.", call. = FALSE)
    }
    sites <- as.integer(sites)
    if (any(sites < 1L | sites > sl$n_valid_cells)) {
      stop(
        sprintf("`sites` contains out-of-range indices (valid range: 1..%d).", sl$n_valid_cells),
        call. = FALSE
      )
    }
  }
  if (length(sites) < 2L) {
    stop("At least 2 occupied sites are required for pairwise beta diversity.", call. = FALSE)
  }

  has_tree <- !is.null(tree)
  ebits <- raw(0)
  elen <- numeric(0)
  if (has_tree) {
    tb <- .fb_prepare_tree_bits(tree, sl$species)
    ebits <- tb$edge_bits
    elen <- tb$edge_len
  }

  mcode <- switch(metric, simpson = 0L, sorensen = 1L, nestedness = 2L, jaccard = 3L)
  dvec <- pairwise_beta_u64_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    site_idx_1based = sites,
    has_tree = has_tree,
    edge_bits_raw = ebits,
    edge_len = elen,
    metric_code = mcode,
    n_threads = max(1L, as.integer(n_threads))
  )

  out_d <- structure(
    dvec,
    Size = length(sites),
    Labels = as.character(sites),
    Diag = FALSE,
    Upper = FALSE,
    method = paste0(if (has_tree) "phylo_" else "taxo_", metric),
    site_indices = sites,
    phylogenetic = has_tree,
    class = "dist"
  )
  meta_d <- .fb_make_meta(
    function_name = "biodiv_pairwise_beta",
    n_trees = if (has_tree) 1L else 0L,
    n_threads = NA_integer_,
    extra = list(metric = metric, phylogenetic = has_tree)
  )
  meta_d$timestamp_utc <- NA_character_
  attr(out_d, "esmverse_meta") <- meta_d
  out_d
}

#' C++17 Taxonomic & Phylogenetic Bioregionalization
#'
#' Identifies biogeographical or phylogenetic regions from an assemblage slice
#' using C++17 OpenMP pairwise dissimilarity, UPGMA/Ward hierarchical
#' clustering, automatic optimal-`k` elbow + silhouette diagnostics, 3D PCoA
#' RGB biogeographic coloration (so compositionally similar bioregions receive
#' similar hues), and Dufrêne-Legendre indicator species (`IndVal`). For large
#' grids (`n_occ > max_sites`), clusters a simple random subsample
#' (`sample.int`) of `max_sites` occupied cells, forms each cluster's fractional
#' species-frequency prototype vector, and reassigns all occupied cells
#' (including subsampled cells) to their nearest frequency prototype so
#' 70,000+ cell landscapes complete rapidly.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param tree Optional rooted `ape::phylo` phylogeny for phylogenetic
#'   regionalization (`phyloregions`).
#' @param metric Dissimilarity index: `"simpson"` (default), `"sorensen"`, or
#'   `"jaccard"`.
#' @param k Optional integer number of bioregions. When `NULL` (default),
#'   automatically selects optimal `k` over `k_range` using the explained-
#'   variance (Kneedle elbow) criterion.
#' @param k_range Integer vector of candidate `k` values evaluated when `k` is
#'   `NULL` (default `2:10`).
#' @param clust_method Linkage method passed to [stats::hclust()]: `"average"`
#'   (UPGMA, default), `"ward.D2"`, `"complete"`, `"single"`, `"ward.D"`,
#'   `"mcquitty"`, `"median"`, or `"centroid"`. Overridden automatically when
#'   `select_linkage = TRUE`.
#' @param select_linkage Logical; if `TRUE`, evaluates all 8 hierarchical
#'   linkages via cophenetic correlation (matching `phyloregion::select_linkage()`
#'   numerically to `<= 1e-12`), stores `$linkage_scores` named by canonical
#'   `stats::hclust` method identifiers (`"average"`, `"single"`, `"complete"`,
#'   `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"`, `"centroid"`), and
#'   selects the highest-cophenetic linkage automatically (default `FALSE`).
#' @param fuzzy Logical; if `TRUE`, computes C++17 OpenMP soft fuzzy
#'   Grade-of-Membership weights (`$membership`, rows summing to `1.0` per
#'   occupied cell) and normalized biogeographic transition entropy
#'   (`$ecotone_entropy`) plus optional multi-layer `$membership_raster`
#'   (default `FALSE`).
#' @param fuzzy_m Fuzzifier exponent `m > 1` for soft membership weights
#'   (default `2.0`; smaller values approach crisp assignment).
#' @param max_sites Maximum occupied sites clustered directly via full pairwise
#'   `dist` matrix (default `2500L`); larger grids draw a simple random
#'   subsample of `max_sites` occupied cells for hierarchical clustering, then
#'   compute each group's fractional species-frequency prototype (not an
#'   observed medoid site) and reassign all occupied cells to the nearest
#'   prototype.
#' @param compute_indval Logical; compute Dufrêne-Legendre indicator species
#'   (`IndVal`) per bioregion (default `TRUE`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, attaches `$raster` (`SpatRaster` with
#'   integer bioregion IDs `1..k`) and optional `$membership_raster`.
#' @param seed Deterministic integer seed for large-grid subsampling (default `1L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @param chaining_guard If TRUE, check occupied-site counts in the sample and
#'   final assignments separately. A largest share above 0.80 or an uncorrected
#'   size Gini above 0.75 triggers comparisons at the selected k on the same
#'   dissimilarities. The selected partition is retained.
#' @return An object of class `"biodiv_bioregions"` with `$cluster`, `$k`,
#'   `$bioregion_colors`, `$bioregion_summary`, `$k_diagnostics`, `$indval`,
#'   `$hclust`, optional `$linkage_scores`, optional `$membership` and
#'   `$ecotone_entropy`, optional `$raster` and `$membership_raster`, and
#'   `$metadata`. When enabled, `$chaining` contains occupied-site counts,
#'   areas, flags and any comparisons. Silhouettes and tree cophenetic
#'   correlations use the clustered sample. Remaining cells use the same
#'   prototype rule as the selected partition. Unavailable scores have reasons.
#' @examples
#' sites <- cbind(a = c(rep(1, 9), 0), b = c(rep(0, 9), 1))
#' biodiv_bioregions(sites, k = 2L, chaining_guard = TRUE)$chaining$flagged
#' @references
#' Daru, B. H., Karunarathne, P. & Schliep, K. (2020). phyloregion: R package
#' for biogeographical regionalization and macroecology. *Methods in Ecology
#' and Evolution*, 11(11), 1483-1491.
#' <https://doi.org/10.1111/2041-210X.13478>. (R package `phyloregion`.)
#'
#' Kreft, H. & Jetz, W. (2010). A framework for delineating biogeographical
#' regions based on species distributions. *Journal of Biogeography*, 37(11),
#' 2029-2053. <https://doi.org/10.1111/j.1365-2699.2010.02375.x>.
#'
#' Dufrêne, M. & Legendre, P. (1997). Species assemblages and indicator species:
#' the need for a flexible asymmetrical approach. *Ecological Monographs*,
#' 67(3), 345-366.
#' <https://doi.org/10.1890/0012-9615%281997%29067%5B0345:SAAIST%5D2.0.CO;2>.
#' (IndVal.)
#' @export
biodiv_bioregions <- function(
  x,
  tree = NULL,
  metric = c("simpson", "sorensen", "jaccard"),
  k = NULL,
  k_range = 2:10,
  clust_method = c(
    "average",
    "ward.D2",
    "complete",
    "single",
    "ward.D",
    "mcquitty",
    "median",
    "centroid"
  ),
  select_linkage = FALSE,
  fuzzy = FALSE,
  fuzzy_m = 2.0,
  max_sites = 2500L,
  compute_indval = TRUE,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  seed = 1L,
  n_threads = 1L,
  chaining_guard = TRUE
) {
  if (!is.logical(chaining_guard) || length(chaining_guard) != 1L || is.na(chaining_guard)) {
    stop("chaining_guard must be TRUE or FALSE.")
  }
  metric <- match.arg(metric)
  clust_method <- match.arg(clust_method)
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)

  occ <- .fb_occupied_subset(sl)
  occ_idx <- occ$occ_idx
  n_occ <- occ$n_occ
  if (n_occ < 3L) {
    stop("At least 3 occupied cells are required for bioregionalization.", call. = FALSE)
  }

  if (!is.numeric(max_sites) || length(max_sites) != 1L || !is.finite(max_sites) || max_sites < 3) {
    stop("`max_sites` must be a single finite integer >= 3.", call. = FALSE)
  }
  max_sites_i <- as.integer(max_sites)
  subsampled <- n_occ > max_sites_i
  if (subsampled) {
    if (!is.null(tree)) {
      warning(
        sprintf(
          "`biodiv_bioregions()`: `n_occ` (%d) exceeds `max_sites` (%d); phylogenetic dissimilarity (`tree`) is used to cluster the %d-site subsample, whereas prototype assignment of remaining sites%s uses taxonomic species-frequency centroids. Increase `max_sites >= %d` to retain phylogenetic dissimilarities across all occupied sites.",
          n_occ,
          max_sites_i,
          max_sites_i,
          if (isTRUE(fuzzy)) " and fuzzy membership (`fuzzy = TRUE`)" else "",
          n_occ
        ),
        call. = FALSE
      )
    }
    samp_pos <- .fb_with_seed(seed, sort(sample.int(n_occ, size = max_sites_i, replace = FALSE)))
    clust_sites <- occ_idx[samp_pos]
  } else {
    clust_sites <- occ_idx
  }

  k_int <- NULL
  if (!is.null(k)) {
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != floor(k)) {
      stop("`k` must be a single finite integer.", call. = FALSE)
    }
    k_int <- as.integer(k)
    if (k_int < 1L || k_int > length(clust_sites)) {
      stop(
        sprintf(
          "`k` (%d) must be between 1 and the number of clustered sites (%d).",
          k_int,
          length(clust_sites)
        ),
        call. = FALSE
      )
    }
  }

  d_obj <- biodiv_pairwise_beta(
    sl,
    tree = tree,
    metric = metric,
    sites = clust_sites,
    n_threads = n_threads
  )
  d_mat <- as.matrix(d_obj)
  d_mat[!is.finite(d_mat)] <- 1.0
  diag(d_mat) <- 0.0
  dist_clean <- stats::as.dist(d_mat)

  linkage_scores <- NULL
  if (isTRUE(select_linkage)) {
    hc_methods <- c(
      "average",
      "single",
      "complete",
      "ward.D",
      "ward.D2",
      "mcquitty",
      "median",
      "centroid"
    )
    coph_cor <- vapply(
      hc_methods,
      function(m) {
        hc_m <- stats::hclust(dist_clean, method = m)
        as.numeric(suppressWarnings(stats::cor(
          dist_clean,
          stats::cophenetic(hc_m),
          use = "complete.obs"
        )))
      },
      numeric(1)
    )
    names(coph_cor) <- hc_methods
    linkage_scores <- coph_cor
    best_i <- which.max(coph_cor)
    if (length(best_i) == 1L && is.finite(coph_cor[best_i])) clust_method <- hc_methods[best_i]
  }
  hc <- stats::hclust(dist_clean, method = clust_method)

  # Evaluate k_range via C++17 OpenMP explained dissimilarity variance (R^2) & exact average silhouette
  k_cands <- sort(unique(as.integer(k_range)))
  k_cands <- k_cands[k_cands >= 2L & k_cands < length(clust_sites)]
  if (!is.null(k_int)) {
    k_cands <- sort(unique(c(k_int, k_cands)))
  }
  if (length(k_cands) == 0L) {
    k_cands <- 2L
  }

  cutree_mat <- vapply(
    k_cands,
    function(kk) as.integer(stats::cutree(hc, k = kk)),
    integer(length(clust_sites))
  )
  if (!is.matrix(cutree_mat)) {
    cutree_mat <- matrix(cutree_mat, ncol = 1L)
  }
  k_diag <- bioregions_k_diag_cpp(
    d_mat = d_mat,
    cutree_mat = cutree_mat,
    k_vals = as.integer(k_cands),
    n_threads = max(1L, as.integer(n_threads))
  )

  if (is.null(k)) {
    # Kneedle elbow on explained_var curve (max perpendicular distance to chord)
    if (nrow(k_diag) >= 3L) {
      x_n <- (k_diag$k - min(k_diag$k)) / max(1e-9, max(k_diag$k) - min(k_diag$k))
      y_n <- (k_diag$explained_var - min(k_diag$explained_var)) /
        max(1e-9, max(k_diag$explained_var) - min(k_diag$explained_var))
      dist_line <- y_n - x_n
      k_opt <- k_diag$k[which.max(dist_line)]
    } else {
      k_opt <- k_diag$k[which.max(k_diag$mean_silhouette)]
    }
  } else {
    k_opt <- as.integer(k)
  }

  cl_sub <- as.integer(stats::cutree(hc, k = k_opt))

  # Direct C++17 OpenMP bitset prototype assignment & per-bioregion species frequencies (ZERO biodiv_unpack!)
  asgn <- bioregions_assign_proto_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    occ_idx_1based = as.integer(occ_idx),
    clust_sites_1based = as.integer(clust_sites),
    cl_sub_1based = as.integer(cl_sub),
    k_opt = as.integer(k_opt),
    assign_all = isTRUE(subsampled),
    n_threads = max(1L, as.integer(n_threads))
  )
  cluster_all <- asgn$cluster
  reg_freq <- asgn$reg_freq
  reg_cells <- asgn$reg_cells

  if (k_opt >= 2L) {
    d_reg <- stats::dist(reg_freq, method = "euclidean")
    nd <- min(3L, k_opt - 1L)
    ord <- tryCatch(stats::cmdscale(d_reg, k = nd), error = function(e) NULL)
    if (is.matrix(ord) && nrow(ord) == k_opt && ncol(ord) >= 1L) {
      scale01 <- function(v) {
        r <- range(v, na.rm = TRUE)
        if (!is.finite(r[2L] - r[1L]) || (r[2L] - r[1L]) < 1e-12) {
          rep(0.5, length(v))
        } else {
          (v - r[1L]) / (r[2L] - r[1L])
        }
      }
      r_ch <- 0.22 + 0.68 * scale01(ord[, 1L])
      g_ch <- if (ncol(ord) >= 2L) 0.22 + 0.65 * scale01(ord[, 2L]) else rep(0.55, k_opt)
      b_ch <- if (ncol(ord) >= 3L) {
        0.22 + 0.68 * scale01(ord[, 3L])
      } else {
        0.85 - 0.60 * scale01(ord[, 1L])
      }
      reg_cols <- grDevices::rgb(r_ch, g_ch, b_ch)
    } else {
      reg_cols <- grDevices::hcl.colors(k_opt, palette = "Dark 3")
    }
  } else {
    reg_cols <- "#2B6CB0"
  }
  names(reg_cols) <- paste0("Bioregion ", seq_len(k_opt))

  # Dufrene-Legendre IndVal per species x bioregion
  indval_df <- NULL
  if (isTRUE(compute_indval)) {
    freq_sum <- colSums(reg_freq)
    iv_mat <- matrix(0.0, nrow = sl$n_species, ncol = k_opt)
    for (g in seq_len(k_opt)) {
      A_g <- ifelse(freq_sum > 0, reg_freq[g, ] / freq_sum, 0.0)
      B_g <- reg_freq[g, ]
      iv_mat[, g] <- A_g * B_g
    }
    best_g <- max.col(iv_mat, ties.method = "first")
    best_iv <- iv_mat[cbind(seq_len(sl$n_species), best_g)]
    indval_df <- data.frame(
      species = sl$species,
      bioregion = best_g,
      indval = best_iv,
      specificity = ifelse(
        freq_sum > 0,
        reg_freq[cbind(best_g, seq_len(sl$n_species))] / freq_sum,
        0.0
      ),
      fidelity = reg_freq[cbind(best_g, seq_len(sl$n_species))],
      stringsAsFactors = FALSE
    )
    indval_df <- indval_df[order(indval_df$bioregion, -indval_df$indval), , drop = FALSE]
    rownames(indval_df) <- NULL
  }

  reg_summary <- data.frame(
    bioregion = seq_len(k_opt),
    label = names(reg_cols),
    n_cells = reg_cells,
    area_km2 = vapply(
      seq_len(k_opt),
      function(g) sum(sl$cell_area_km2[which(cluster_all == g)]),
      numeric(1)
    ),
    n_species = as.integer(rowSums(reg_freq > 0)),
    colour = unname(reg_cols),
    stringsAsFactors = FALSE
  )

  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
    biodiv_to_raster(cluster_all, sl, layer_names = "bioregion")
  } else {
    NULL
  }

  membership_mat <- NULL
  ecotone_ent <- NULL
  mem_raster <- NULL
  if (isTRUE(fuzzy)) {
    if (!is.numeric(fuzzy_m) || length(fuzzy_m) != 1L || !is.finite(fuzzy_m) || fuzzy_m <= 1.0) {
      stop(
        "`fuzzy_m` must be a single finite numeric value strictly greater than 1.",
        call. = FALSE
      )
    }
    if (!subsampled) {
      # Exact metric- and phylogeny-aware mean cluster dissimilarity [n_occ x k_opt]!
      d_to_cl <- matrix(0.0, nrow = length(clust_sites), ncol = k_opt)
      for (g in seq_len(k_opt)) {
        idx_g <- which(cl_sub == g)
        if (length(idx_g) > 0L) {
          d_to_cl[, g] <- rowMeans(d_mat[, idx_g, drop = FALSE])
        } else {
          d_to_cl[, g] <- 1.0
        }
      }
      fz <- bioregions_fuzzy_dist_cpp(
        dist_to_proto = d_to_cl,
        n_cells_d = as.numeric(sl$n_valid_cells),
        occ_idx_1based = as.integer(occ_idx),
        fuzzifier_m = as.numeric(fuzzy_m),
        n_threads = max(1L, as.integer(n_threads))
      )
    } else {
      fz <- bioregions_fuzzy_gom_cpp(
        bits_raw = sl$bits_raw,
        n_cells_d = as.numeric(sl$n_valid_cells),
        n_sp = sl$n_species,
        occ_idx_1based = as.integer(occ_idx),
        reg_freq = reg_freq,
        fuzzifier_m = as.numeric(fuzzy_m),
        n_threads = max(1L, as.integer(n_threads))
      )
    }
    membership_mat <- fz$membership
    colnames(membership_mat) <- paste0("Bioregion_", seq_len(k_opt))
    ecotone_ent <- fz$ecotone_entropy
    if (isTRUE(as_raster) && !is.null(sl$grid_meta)) {
      mem_df <- as.data.frame(membership_mat, stringsAsFactors = FALSE)
      mem_df$ecotone_entropy <- ecotone_ent
      mem_raster <- biodiv_to_raster(mem_df, sl)
    }
  }

  result <- structure(
    list(
      cluster = cluster_all,
      k = k_opt,
      bioregion_colors = reg_cols,
      bioregion_summary = reg_summary,
      k_diagnostics = k_diag,
      linkage_scores = linkage_scores,
      membership = membership_mat,
      ecotone_entropy = ecotone_ent,
      indval = indval_df,
      hclust = hc,
      raster = r_out,
      membership_raster = mem_raster,
      metadata = list(
        metric = metric,
        phylogenetic = !is.null(tree),
        clust_method = clust_method,
        select_linkage = isTRUE(select_linkage),
        fuzzy = isTRUE(fuzzy),
        fuzzy_m = as.numeric(fuzzy_m),
        n_occ = n_occ,
        subsampled = subsampled,
        max_sites = as.integer(max_sites)
      )
    ),
    class = "biodiv_bioregions"
  )
  if (chaining_guard) {
    result$chaining <- .fb_chaining(
      sl,
      occ_idx,
      clust_sites,
      dist_clean,
      k_opt,
      cl_sub,
      cluster_all,
      clust_method,
      n_threads
    )
  }
  .fb_attach_meta(
    result,
    function_name = "biodiv_bioregions",
    n_trees = if (!is.null(tree)) 1L else 0L,
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed),
    extra = list(
      metric = metric,
      phylogenetic = !is.null(tree),
      select_linkage = isTRUE(select_linkage),
      compute_indval = isTRUE(compute_indval)
    )
  )
}

#' @export
print.biodiv_bioregions <- function(x, ...) {
  cat(sprintf(
    "<biodiv_bioregions> k=%d %s bioregions (%s | %s)\n",
    x$k,
    if (x$metadata$phylogenetic) "phylogenetic" else "taxonomic",
    x$metadata$metric,
    x$metadata$clust_method
  ))
  for (i in seq_len(nrow(x$bioregion_summary))) {
    r <- x$bioregion_summary[i, ]
    cat(sprintf(
      "  %-13s: %6d cells | %7.1f km2 | %3d spp | %s\n",
      r$label,
      r$n_cells,
      r$area_km2,
      r$n_species,
      r$colour
    ))
  }
  invisible(x)
}

# Internal epm-only tree preparation. Unlike .fb_prepare_tree_bits(), this
# retains the complete supplied tree so shared stems outside the input species
# clade remain available to the epm multisite phylogenetic denominator.
.fb_epm_prepare_tree_bits_full <- function(tree, species_vec) {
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
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths (`edge.length`).", call. = FALSE)
  }
  .fb_epm_validate_species_vector(species_vec, "x")
  .fb_check_taxa(tree$tip.label, length(tree$tip.label), "tip labels in `tree`")
  missing_species <- setdiff(species_vec, tree$tip.label)
  if (length(missing_species) > 0L) {
    stop(
      sprintf(
        "Species missing from `tree`: %s",
        paste(utils::head(missing_species, 10L), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (length(unique(species_vec)) < 2L || length(tree$tip.label) < 2L) {
    stop(
      "Phylogenetic multisite beta requires at least two tree tips and input species.",
      call. = FALSE
    )
  }
  if (sum(tree$edge.length) <= 0) {
    stop("The supplied tree has zero total branch length.", call. = FALSE)
  }

  n_tips <- length(tree$tip.label)
  n_nodes <- n_tips + tree$Nnode
  tip_to_species <- match(tree$tip.label, species_vec)
  descendants <- rep(list(integer(0)), n_nodes)
  for (tip in seq_len(n_tips)) {
    if (!is.na(tip_to_species[tip])) descendants[[tip]] <- tip_to_species[tip]
  }
  postorder_edges <- ape::reorder.phylo(tree, "postorder")$edge
  for (edge in seq_len(nrow(postorder_edges))) {
    parent <- postorder_edges[edge, 1L]
    child <- postorder_edges[edge, 2L]
    descendants[[parent]] <- c(descendants[[parent]], descendants[[child]])
  }
  edge_descendants <- lapply(seq_len(nrow(tree$edge)), function(edge) {
    descendants[[tree$edge[edge, 2L]]]
  })
  list(
    edge_bits = pack_edge_desc_u64_cpp(edge_descendants, length(species_vec)),
    edge_len = as.numeric(tree$edge.length),
    full_tree = TRUE
  )
}

#' C++17 OpenMP Moving-Window Spatial Taxonomic & Phylogenetic Beta Diversity
#'
#' Computes each grid cell's mean pairwise taxonomic and (optionally)
#' phylogenetic beta diversity against its occupied spatial neighbours within a
#' 3x3 Queen window (`radius_cells = 1L`, following `divraster::spat.beta`) or
#' circular disk (`radius_cells > 1L`), partitioned into total turnover,
#' replacement, and richness-difference/nestedness components directly on
#' `cell_major_u64` bitsets.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, or `SpatRaster`
#'   (must carry `grid_meta` with `nrow`, `ncol`, `valid_cells`).
#' @param tree Optional rooted `ape::phylo` phylogeny for spatial phylogenetic
#'   beta diversity (`PBD`).
#' @param radius_cells Neighbourhood radius in grid cells (`1L` = 8-neighbour
#'   3x3 Queen window, `> 1L` = circular disk).
#' @param family `"jaccard"` (default; Carvalho/Podani: `TBD_total`,
#'   `TBD_repl`, `TBD_rich`) or `"sorensen"` (Baselga: `TBD_sor`, `TBD_sim`,
#'   `TBD_nes`).
#' @param aggregation `"pairwise"` (default; the existing focal-to-neighbour
#'   aggregation) or `"epm_multisite"` (explicit full Sørensen multisite
#'   aggregation over the focal cell and occupied neighbours). The latter
#'   requires `family = "sorensen"` and preserves the existing return slots.
#' @details
#' The `epm_multisite` mode retains the complete supplied phylogeny when
#' computing branch-presence bitsets, including shared stems outside the input
#' species clade.
#' The `epm` package (Title et al., 2022) labels its minimum-difference component
#' `"nestedness"` and its residual component `"turnover"`; this API retains
#' the standard public meanings of `TBD_sim`/`PBD_sim` (minimum-difference
#' component) and `TBD_nes`/`PBD_nes` (Sørensen total minus that component).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, attaches `$raster` (`SpatRaster`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_beta"` with `$metrics`, `$summary`,
#'   optional `$raster`, and `$metadata`.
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
#' Mota, F. M. M., Alves-Ferreira, G., Talora, D. C. & Heming, N. M. (2023).
#' divraster: an R package to calculate taxonomic, functional and phylogenetic
#' diversity from rasters. *Ecography*, 2023(12), e06905.
#' <https://doi.org/10.1111/ecog.06905>.
#'
#' Title, P. O., Swiderski, D. L. & Zelditch, M. L. (2022). EcoPhyloMapper: An
#' R package for integrating geographical ranges, phylogeny and morphology.
#' *Methods in Ecology and Evolution*, 13(9), 1912-1922.
#' <https://doi.org/10.1111/2041-210X.13914>.
#' @export
biodiv_beta_spatial <- function(
  x,
  tree = NULL,
  radius_cells = 1L,
  family = c("jaccard", "sorensen"),
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  n_threads = 1L,
  aggregation = c("pairwise", "epm_multisite")
) {
  family <- match.arg(family)
  aggregation <- match.arg(aggregation)
  n_threads <- .fb_resolve_threads(n_threads)
  if (identical(aggregation, "epm_multisite") && !identical(family, "sorensen")) {
    stop("`aggregation = 'epm_multisite'` requires `family = 'sorensen'`.", call. = FALSE)
  }
  sl <- if (identical(aggregation, "epm_multisite")) {
    .fb_epm_validate_input_species_names(x)
    biodiv_as_cube(
      x,
      regime = regime,
      scenario = scenario,
      binary_policy = "strict_binary",
      na_policy = "error"
    )
  } else {
    biodiv_as_cube(x, regime = regime, scenario = scenario)
  }
  if (identical(aggregation, "epm_multisite")) {
    .fb_epm_validate_species_vector(sl$species, "x")
  }
  if (is.null(sl$grid_meta) || is.null(sl$grid_meta$valid_cells)) {
    stop(
      "`biodiv_beta_spatial()` requires spatial `grid_meta` (`nrow`, `ncol`, `valid_cells`).",
      call. = FALSE
    )
  }
  if (identical(aggregation, "epm_multisite")) {
    grid_nrow <- .fb_epm_integer_scalar(sl$grid_meta$nrow, "grid_meta$nrow", minimum = 1L)
    grid_ncol <- .fb_epm_integer_scalar(sl$grid_meta$ncol, "grid_meta$ncol", minimum = 1L)
    grid_size <- as.double(grid_nrow) * as.double(grid_ncol)
    valid_cells_raw <- sl$grid_meta$valid_cells
    if (
      !is.numeric(valid_cells_raw) ||
        anyNA(valid_cells_raw) ||
        any(!is.finite(valid_cells_raw)) ||
        any(valid_cells_raw != floor(valid_cells_raw)) ||
        !is.finite(grid_size) ||
        grid_size > .Machine$integer.max ||
        length(valid_cells_raw) != sl$n_valid_cells ||
        any(as.double(valid_cells_raw) < 1 | as.double(valid_cells_raw) > grid_size) ||
        anyDuplicated(valid_cells_raw)
    ) {
      stop("`grid_meta$valid_cells` is not a valid unique integer cell mapping.", call. = FALSE)
    }
    valid_cells <- as.integer(valid_cells_raw)
  }

  has_tree <- !is.null(tree)
  ebits <- raw(0)
  elen <- numeric(0)
  if (has_tree) {
    tb <- if (identical(aggregation, "epm_multisite")) {
      .fb_epm_prepare_tree_bits_full(tree, sl$species)
    } else {
      .fb_prepare_tree_bits(tree, sl$species)
    }
    ebits <- tb$edge_bits
    elen <- tb$edge_len
  }

  if (identical(aggregation, "epm_multisite")) {
    radius_cells <- .fb_epm_integer_scalar(radius_cells, "radius_cells", minimum = 1L)
    n_threads <- .fb_epm_integer_scalar(n_threads, "n_threads", minimum = 1L)
  } else {
    ## Preserve the legacy pairwise route's coercion and lower-bound behaviour.
    legacy_radius_cells <- max(1L, as.integer(radius_cells))
    legacy_n_threads <- max(1L, as.integer(n_threads))
  }
  res <- if (identical(aggregation, "epm_multisite")) {
    spatial_beta_epm_multisite_cpp(
      bits_raw = sl$bits_raw,
      n_cells_d = as.numeric(sl$n_valid_cells),
      n_sp = sl$n_species,
      valid_cells_1based = valid_cells,
      nrow = grid_nrow,
      ncol = grid_ncol,
      radius_cells = radius_cells,
      has_tree = has_tree,
      edge_bits_raw = ebits,
      edge_len = elen,
      n_threads = n_threads
    )
  } else {
    spatial_beta_window_cpp(
      bits_raw = sl$bits_raw,
      n_cells_d = as.numeric(sl$n_valid_cells),
      n_sp = sl$n_species,
      valid_cells_1based = .fb_grid_ids(sl$grid_meta, sl$n_valid_cells, dense = TRUE),
      nrow = as.integer(sl$grid_meta$nrow),
      ncol = as.integer(sl$grid_meta$ncol),
      radius_cells = legacy_radius_cells,
      has_tree = has_tree,
      edge_bits_raw = ebits,
      edge_len = elen,
      family_code = if (family == "jaccard") 0L else 1L,
      n_threads = legacy_n_threads
    )
  }

  df <- as.data.frame(res, stringsAsFactors = FALSE)
  r_out <- if (isTRUE(as_raster)) biodiv_to_raster(df, sl) else NULL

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

  metadata <- list(
    type = "spatial_moving_window",
    radius_cells = as.integer(radius_cells),
    family = family,
    has_tree = has_tree,
    n_cells = sl$n_valid_cells,
    n_species = sl$n_species
  )
  if (identical(aggregation, "epm_multisite")) {
    metadata$aggregation <- aggregation
  }
  if (identical(aggregation, "epm_multisite") && has_tree) {
    metadata$tree_scope <- "full"
  }

  out_sb <- structure(
    list(
      metrics = df,
      summary = sum_df,
      raster = r_out,
      metadata = metadata
    ),
    class = "biodiv_beta"
  )
  .fb_attach_meta(
    out_sb,
    function_name = "biodiv_beta_spatial",
    n_trees = if (has_tree) 1L else 0L,
    n_threads = max(1L, as.integer(n_threads)),
    extra = list(
      family = family,
      aggregation = aggregation,
      has_tree = has_tree
    )
  )
}
