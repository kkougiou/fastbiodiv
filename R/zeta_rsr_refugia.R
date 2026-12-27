# Internal O(n_edges) compiled C++17 exact Fair-Proportion Evolutionary Distinctiveness (Isaac et al. 2007)
.fb_fair_proportion_ed <- function(tree) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be an `ape::phylo` object.", call. = FALSE)
  }
  if (is.null(tree$edge.length) || any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0)) {
    stop("`tree` must have finite non-negative branch lengths.", call. = FALSE)
  }
  nt <- length(tree$tip.label)
  nn <- as.integer(tree$Nnode)
  ed_tips <- fair_proportion_ed_cpp(
    parent0 = as.integer(tree$edge[, 1L] - 1L),
    child0 = as.integer(tree$edge[, 2L] - 1L),
    edge_len = as.numeric(tree$edge.length),
    n_tips = as.integer(nt),
    n_nodes = nn
  )
  stats::setNames(ed_tips, tree$tip.label)
}

#' C++17 OpenMP Multi-Site Zeta Diversity Decay (\eqn{\zeta_k})
#'
#' Computes Hui & McGeoch (2014) multi-site zeta diversity \eqn{\zeta_k} (the
#' mean number of species shared across \eqn{k} sites, for orders
#' \eqn{k = 1 \dots K}) directly on 64-bit bit-packed `cell_major_u64` presence
#' slices using exact exhaustive combination enumeration whenever
#' \eqn{\binom{M}{k} \le \text{exact\_cap}} and deterministic OpenMP
#' hardware-popcount Monte Carlo sampling otherwise. Optionally fits exponential
#' and power-law zeta-decay models to diagnose stochastic versus deterministic
#' compositional turnover.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param max_order Maximum zeta order \eqn{K} (default `10L`).
#' @param sam Number of deterministic Monte Carlo \eqn{k}-site draws when
#'   \eqn{\binom{M}{k} > \text{exact\_cap}} (default `1000L`).
#' @param exact_cap Maximum combination count evaluated exhaustively (default
#'   `50000L`).
#' @param sites Optional 1-based integer vector of valid-cell indices (defaults
#'   to all occupied cells with `SR > 0`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param fit_decay Logical; fit exponential and power-law zeta-decay models to
#'   positive \eqn{\zeta_k} values (default `TRUE`).
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_zeta"` with `$decay` (`data.frame` with
#'   `order`, `zeta_val`, `zeta_sd`, `zeta_ratio`, `n_samples`, `exact`),
#'   `$fits` (`exponential` and `power_law` `R2`/`AIC`/`slope`), `$best_model`,
#'   and `$metadata`.
#' @references
#' Hui, C. & McGeoch, M. A. (2014). Zeta diversity as a concept and metric that
#' unifies incidence-based biodiversity patterns. *The American Naturalist*,
#' 184(5), 684-694. <https://doi.org/10.1086/678125>.
#'
#' Latombe, G., McGeoch, M. A., Nipperess, D. A. & Hui, C. (2018). zetadiv: An
#' R package for computing compositional change across multiple sites,
#' assemblages or cases. *bioRxiv*. <https://doi.org/10.1101/324897>.
#' (Conceptual reference: `zetadiv`.)
#' @export
biodiv_zeta <- function(
  x,
  max_order = 10L,
  sam = 1000L,
  exact_cap = 50000L,
  sites = NULL,
  regime = NULL,
  scenario = NULL,
  fit_decay = TRUE,
  seed = 123L,
  n_threads = 1L
) {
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
    if (anyDuplicated(sites)) {
      stop("`sites` must not contain duplicate cell indices.", call. = FALSE)
    }
  }
  if (length(sites) < 2L) {
    stop("At least 2 occupied sites are required for `biodiv_zeta()`.", call. = FALSE)
  }

  df <- zeta_u64_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    site_idx_1based = sites,
    max_order = max(2L, as.integer(max_order)),
    sam = max(10L, as.integer(sam)),
    exact_cap = max(1L, as.integer(exact_cap)),
    seed = as.integer(seed),
    n_threads = max(1L, as.integer(n_threads))
  )

  # Retention rate (zeta ratio = zeta_{k+1} / zeta_k)
  zr <- rep(NA_real_, nrow(df))
  if (nrow(df) >= 2L) {
    for (k in seq_len(nrow(df) - 1L)) {
      if (is.finite(df$zeta_val[k]) && df$zeta_val[k] > 0) {
        zr[k] <- df$zeta_val[k + 1L] / df$zeta_val[k]
      }
    }
  }
  df$zeta_ratio <- zr

  fits <- NULL
  best_mod <- NA_character_
  if (isTRUE(fit_decay)) {
    ok <- is.finite(df$zeta_val) & df$zeta_val > 0
    if (sum(ok) >= 3L) {
      dsub <- df[ok, , drop = FALSE]
      m_exp <- stats::lm(log(zeta_val) ~ order, data = dsub)
      m_pow <- stats::lm(log(zeta_val) ~ log(order), data = dsub)
      s_exp <- summary(m_exp)
      s_pow <- summary(m_pow)
      aic_e <- stats::AIC(m_exp)
      aic_p <- stats::AIC(m_pow)
      fits <- data.frame(
        model = c("exponential", "power_law"),
        intercept = c(unname(stats::coef(m_exp)[1L]), unname(stats::coef(m_pow)[1L])),
        slope = c(unname(stats::coef(m_exp)[2L]), unname(stats::coef(m_pow)[2L])),
        r_squared = c(s_exp$r.squared, s_pow$r.squared),
        aic = c(aic_e, aic_p),
        stringsAsFactors = FALSE
      )
      best_mod <- if (aic_p < aic_e) "power_law" else "exponential"
    }
  }

  out_z <- structure(
    list(
      decay = df,
      fits = fits,
      best_model = best_mod,
      metadata = list(
        n_sites = length(sites),
        n_species = sl$n_species,
        max_order = nrow(df),
        sam = as.integer(sam),
        exact_cap = as.integer(exact_cap),
        seed = as.integer(seed)
      )
    ),
    class = "biodiv_zeta"
  )
  .fb_attach_meta(
    out_z,
    function_name = "biodiv_zeta",
    n_trees = 0L,
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed)
  )
}

#' @export
print.biodiv_zeta <- function(x, ...) {
  cat(sprintf(
    "<biodiv_zeta> orders 1..%d across %d sites | best decay: %s\n",
    x$metadata$max_order,
    x$metadata$n_sites,
    if (is.na(x$best_model)) "n/a" else x$best_model
  ))
  print(utils::head(x$decay, 6L), row.names = FALSE)
  invisible(x)
}

#' Range-Size Rarity (`RSR`), Phylogenetic RSR (`PRSR`), and Bioregion Evolutionary Distinctiveness
#'
#' Computes exact cell-level Range-Size Rarity (`RSR` = sum of inverse species
#' range sizes, equivalent to Weighted Endemism), mean rarity (`RSR_mean` =
#' `RSR / SR`), optional Phylogenetic Range-Size Rarity (`PRSR` = Rosauer `PE`),
#' and optional bioregion-level Evolutionary Distinctiveness (`ED_bioregion`)
#' and Bioregion RSR summarizing clade uniqueness across bioregions.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param tree Optional rooted `ape::phylo` phylogeny for `PRSR` and bioregion
#'   Fair-Proportion `ED`.
#' @param bioregions Optional `"biodiv_bioregions"` object or length-`n_valid_cells`
#'   integer bioregion assignment vector for per-bioregion RSR & ED summaries.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, attaches `$raster` (`SpatRaster`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"biodiv_rsr"` with `$cells` (`SR`, `RSR`,
#'   `RSR_mean`, optional `PRSR`), optional `$bioregion_summary`, optional
#'   `$raster`, and `$metadata`.
#' @references
#' Williams, P., Gibbons, D., Margules, C., Rebelo, A., Humphries, C. &
#' Pressey, R. (1996). A comparison of richness hotspots, rarity hotspots, and
#' complementary areas for conserving diversity of British birds. *Conservation
#' Biology*, 10(1), 155-174.
#' <https://doi.org/10.1046/j.1523-1739.1996.10010155.x>.
#'
#' Crisp, M. D., Laffan, S., Linder, H. P. & Monro, A. (2001). Endemism in the
#' Australian flora. *Journal of Biogeography*, 28(2), 183-198.
#' <https://doi.org/10.1046/j.1365-2699.2001.00524.x>.
#'
#' Rosauer, D., Laffan, S. W., Crisp, M. D., Donnellan, S. C. & Cook, L. G.
#' (2009). Phylogenetic endemism: a new approach for identifying geographical
#' concentrations of evolutionary history. *Molecular Ecology*, 18(19),
#' 4061-4072. <https://doi.org/10.1111/j.1365-294X.2009.04311.x>.
#' @keywords internal
biodiv_rsr <- function(
  x,
  tree = NULL,
  bioregions = NULL,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  n_threads = 1L
) {
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)
  al <- biodiv_alpha(sl, tree = tree, proportional_pd = FALSE, n_threads = n_threads)
  df <- data.frame(
    SR = al$metrics$SR,
    RSR = al$metrics$WE,
    RSR_mean = al$metrics$CWE,
    stringsAsFactors = FALSE
  )
  if (!is.null(tree) && "PE" %in% names(al$metrics)) {
    df$PRSR <- al$metrics$PE
  }

  bio_sum <- NULL
  if (!is.null(bioregions)) {
    cl <- if (inherits(bioregions, "biodiv_bioregions")) {
      bioregions$cluster
    } else {
      as.integer(bioregions)
    }
    if (length(cl) != sl$n_valid_cells) {
      stop("`bioregions` cluster length must match `n_valid_cells`.", call. = FALSE)
    }
    regs <- sort(unique(cl[!is.na(cl)]))
    k_reg <- length(regs)

    # Compute bioregion presence matrix [k_reg x n_sp] directly from bitsets via C++!
    cl_mapped <- match(cl, regs)
    asgn <- bioregions_assign_proto_cpp(
      bits_raw = sl$bits_raw,
      n_cells_d = as.numeric(sl$n_valid_cells),
      n_sp = sl$n_species,
      occ_idx_1based = which(!is.na(cl_mapped)),
      clust_sites_1based = which(!is.na(cl_mapped)),
      cl_sub_1based = as.integer(cl_mapped[!is.na(cl_mapped)]),
      k_opt = as.integer(k_reg),
      assign_all = FALSE,
      n_threads = max(1L, as.integer(n_threads))
    )
    reg_pres <- (asgn$reg_freq > 0) # [k_reg x n_sp]
    sp_nreg <- colSums(reg_pres)
    reg_rsr <- vapply(
      seq_len(k_reg),
      function(g) {
        sp_in <- which(reg_pres[g, ])
        if (length(sp_in) == 0L) 0.0 else sum(1.0 / sp_nreg[sp_in])
      },
      numeric(1)
    )

    ed_sum <- rep(NA_real_, k_reg)
    ed_mean <- rep(NA_real_, k_reg)
    if (!is.null(tree)) {
      ed_map <- .fb_fair_proportion_ed(tree)
      sp_ed <- as.numeric(ed_map[sl$species])
      for (g in seq_len(k_reg)) {
        sp_in <- which(reg_pres[g, ])
        vals_e <- sp_ed[sp_in]
        vals_e <- vals_e[is.finite(vals_e)]
        ed_sum[g] <- if (length(vals_e) > 0L) sum(vals_e) else 0.0
        ed_mean[g] <- if (length(vals_e) > 0L) mean(vals_e) else NA_real_
      }
    }

    bio_sum <- data.frame(
      bioregion = regs,
      n_cells = asgn$reg_cells,
      n_species = as.integer(rowSums(reg_pres)),
      RSR_bioregion = reg_rsr,
      RSR_mean_cell = vapply(regs, function(g) mean(df$RSR[cl == g], na.rm = TRUE), numeric(1)),
      ED_sum = ed_sum,
      ED_mean = ed_mean,
      stringsAsFactors = FALSE
    )
  }

  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) biodiv_to_raster(df, sl) else NULL
  structure(
    list(
      cells = df,
      bioregion_summary = bio_sum,
      raster = r_out,
      metadata = list(
        has_tree = !is.null(tree),
        has_bioregions = !is.null(bioregions),
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species
      )
    ),
    class = "biodiv_rsr"
  )
}

#' @export
print.biodiv_rsr <- function(x, ...) {
  cat(sprintf(
    "<biodiv_rsr> %d cells x %d species | median RSR=%.4f\n",
    x$metadata$n_cells,
    x$metadata$n_species,
    stats::median(x$cells$RSR, na.rm = TRUE)
  ))
  if (!is.null(x$bioregion_summary)) {
    print(x$bioregion_summary, row.names = FALSE)
  }
  invisible(x)
}
