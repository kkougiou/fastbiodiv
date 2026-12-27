# Internal helper: strict scalar finite integer validator
.fb_validate_int_scalar <- function(val, name, min_val = 1L) {
  if (
    !is.numeric(val) ||
      length(val) != 1L ||
      !is.finite(val) ||
      val != floor(val) ||
      val < min_val ||
      val > .Machine$integer.max
  ) {
    stop(
      sprintf("`%s` must be a single finite integer >= %d.", name, as.integer(min_val)),
      call. = FALSE
    )
  }
  as.integer(val)
}

# Internal helper: convert matrix / SpatRaster / esm_cube / biodiv_slice to explicit Sites x Species matrix
# Crucially preserves ALL eligible zero sites (never blindly strips zero-richness rows!)
.fb_as_site_species_matrix <- function(x, regime = NULL, scenario = NULL, binary = TRUE) {
  grid_meta <- NULL
  valid_cells <- NULL
  r_tmpl <- NULL
  sp_names <- NULL
  site_names <- NULL

  if (
    inherits(x, "esm_cube") ||
      inherits(x, "biodiv_slice") ||
      (is.character(x) && length(x) == 1L && dir.exists(x))
  ) {
    sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)
    grid_meta <- sl$grid_meta
    valid_cells <- if (!is.null(grid_meta)) grid_meta$valid_cells else NULL
    sp_names <- sl$species
    M <- .fb_bits_to_int_matrix(sl$bits_raw, sl$n_valid_cells, sl$n_species)
    colnames(M) <- sp_names
    return(list(
      mat = M,
      grid_meta = grid_meta,
      valid_cells = valid_cells,
      r_tmpl = NULL,
      species = sp_names,
      sites = rownames(M),
      is_binary = TRUE,
      admissible_from_na = NULL,
      cell_area_km2 = as.numeric(sl$cell_area_km2)
    ))
  }
  if (inherits(x, "SpatRaster")) {
    r_tmpl <- x[[1L]]
    vals <- terra::values(x, mat = TRUE)
    storage.mode(vals) <- "double"
    # Eligible sites = cells with at least one non-NA layer (all-NA sea/mask cells excluded as structural NA)
    has_any <- rowSums(is.finite(vals)) > 0L
    valid_cells <- which(has_any)
    if (!length(valid_cells)) {
      stop("`SpatRaster` contains no finite cells.", call. = FALSE)
    }
    M_raw <- vals[valid_cells, , drop = FALSE]
    # preserve species-specific structural NAs as an automatic admissible_mask!
    adm_from_na <- if (any(!is.finite(M_raw))) {
      matrix(
        as.integer(is.finite(M_raw)),
        nrow = nrow(M_raw),
        ncol = ncol(M_raw),
        dimnames = list(NULL, names(x))
      )
    } else {
      NULL
    }
    M <- M_raw
    if (isTRUE(binary)) {
      M <- matrix(
        as.integer(is.finite(M_raw) & M_raw > 0),
        nrow = nrow(M_raw),
        ncol = ncol(M_raw),
        dimnames = list(NULL, names(x))
      )
    }
    sp_names <- names(x)
    # inherit exact real km^2 cell areas (incl. lon/lat per-cell areas) matching biodiv_as_cube()!
    gm_info <- .fb_grid_metrics(
      x,
      valid_cells = valid_cells,
      cell_area_km2 = NULL,
      context = "SpatRaster `x`",
      compute_area = TRUE
    )
    av <- as.numeric(gm_info$area_km2)
    grid_meta <- list(
      nrow = gm_info$H,
      ncol = gm_info$W,
      ext = gm_info$ext,
      crs = gm_info$crs,
      valid_cells = valid_cells,
      cell_area_km2 = av,
      cell_area_vec_km2 = av,
      mean_cell_area_km2 = mean(av, na.rm = TRUE),
      area_mode = gm_info$area_mode
    )
    return(list(
      mat = M,
      grid_meta = grid_meta,
      valid_cells = valid_cells,
      r_tmpl = r_tmpl,
      species = sp_names,
      sites = NULL,
      is_binary = isTRUE(binary),
      admissible_from_na = adm_from_na,
      cell_area_km2 = av
    ))
  }
  if (is.matrix(x) || is.data.frame(x)) {
    M <- as.matrix(x)
    sp_names <- colnames(M)
    if (is.null(sp_names)) {
      sp_names <- paste0("sp", seq_len(ncol(M)))
    }
    site_names <- rownames(M)
    if (isTRUE(binary)) {
      if (anyNA(M)) {
        stop(
          "Binary randomization does not allow NA entries in matrix `x`; remove structural NA rows/cols or encode forbidden cells via `admissible_mask`.",
          call. = FALSE
        )
      }
      M <- matrix(
        as.integer(M != 0),
        nrow = nrow(M),
        ncol = ncol(M),
        dimnames = list(site_names, sp_names)
      )
    }
    return(list(
      mat = M,
      grid_meta = NULL,
      valid_cells = NULL,
      r_tmpl = NULL,
      species = sp_names,
      sites = site_names,
      is_binary = isTRUE(binary),
      admissible_from_na = NULL,
      cell_area_km2 = rep(1.0, nrow(M))
    ))
  }
  stop("`x` must be a matrix, data.frame, SpatRaster, biodiv_slice, or esm_cube.", call. = FALSE)
}

# Fast helper to unpack cell_major_u64 RawVector into N x S integer matrix (zero extra C++ export needed)
.fb_bits_to_int_matrix <- function(bits_raw, n_cells, n_sp) {
  W <- as.integer((n_sp + 63L) %/% 64L)
  bytes_per_row <- W * 8L
  raw_mat <- matrix(bits_raw, nrow = bytes_per_row, ncol = n_cells)
  out <- matrix(0L, nrow = n_cells, ncol = n_sp)
  for (s in seq_len(n_sp)) {
    byte_idx <- ((s - 1L) %/% 8L) + 1L
    bit_pos <- (s - 1L) %% 8L
    b_vals <- as.integer(raw_mat[byte_idx, ])
    out[, s] <- as.integer(bitwAnd(bitwShiftR(b_vals, bit_pos), 1L))
  }
  out
}

#' C++17 OpenMP Standardized Phylogenetic Effect Sizes (`SES.PD`, `SES.PE`, `SES.MPD`, `SES.MNTD`)
#'
#' Computes observed values, null-model mean and SD, Standardized Effect Sizes
#' (`SES = (obs - null_mean) / null_sd`), and exact two-tailed Monte Carlo
#' p-values for Faith's `PD`, Rosauer within-domain `PE`, Webb's Mean Pairwise
#' Phylogenetic Distance (`MPD`), and Mean Nearest Taxon Distance (`MNTD`) in
#' compiled C++17 + OpenMP. Supports both `"tip_shuffle"` (`picante::taxa.labels`)
#' and Strona et al. (2014) fixed-marginal bitwise `"curveball"` null models,
#' with deterministic chunked Chan-Welford merging so outputs are thread-count
#' invariant (`1T` == `8T`).
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param tree Rooted `ape::phylo` phylogeny or `ape::multiPhylo` posterior
#'   distribution of rooted trees covering all species in `x`.
#' @param metrics Character subset of `c("PD", "PE", "MPD", "MNTD")` to compute
#'   (default all four).
#' @param null_model `"tip_shuffle"` (default; permutes phylogeny tip labels
#'   independently per replicate), `"curveball"` (fixed-marginal Strona
#'   Curveball null across `n_chains` independent chains), or `"spatial_swap"`
#'   (locally restricted Curveball whose pair-trade proposals are limited to
#'   occupied cells within `spatial_radius_cells`, preserving per-cell richness
#'   and per-connected-component species range sizes; unlike
#'   `SESraster::bootspat_str()`'s richness-weighted spatial sampler, this
#'   local-neighbourhood Curveball kernel does not guarantee preservation of
#'   spatial autocorrelation).
#' @param spatial_radius_cells Grid-cell neighborhood radius for
#'   `null_model = "spatial_swap"` (default `3L`). Note that separate connected
#'   neighborhood components retain their per-component species ranges under
#'   strict local trading.
#' @param isolated_action Behavior for isolated occupied cells with zero
#'   occupied neighbors inside `spatial_radius_cells`: `"skip"` (default;
#'   strictly respects the local radius by skipping trades for isolated cells)
#'   or `"global_fallback"` (explicit opt-in to trade isolated cells globally).
#' @param n_rand Number of null randomizations (default `999L`).
#' @param burnin_trades,thin_trades Curveball burn-in and thinning trade counts
#'   (used when `null_model` is `"curveball"` or `"spatial_swap"`).
#' @param n_chains Number of deterministic parallel chunks/chains (default `8L`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, returns a multi-layer `SpatRaster` in
#'   `$raster`.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param return_per_tree Logical; when `tree` is an `ape::multiPhylo`, if
#'   `TRUE`, attaches a named list of `n_occ x M` per-tree SES matrices in
#'   `$per_tree_ses` (default `FALSE`).
#' @param tree_block Maximum number of trees processed in each `multiPhylo`
#'   pass (default `32L`). `$metadata` records `pass_size_used` and
#'   `n_passes_used`. The pass budget can reduce the block size further.
#' @param ram_budget_mb Optional positive finite numeric memory budget in MiB
#'   for multi-tree pass sizing (default `NULL`, auto-sized from available host
#'   RAM clamped to `256`--`4096` MiB). Larger budgets allow more posterior
#'   trees per null pass with bit-identical (`0.0`-ULP) outputs.
#'
#' @return An object of class `"biodiv_ses"` with `$metrics` (`data.frame` of
#'   length `n_valid_cells` with `obs`, `null_mean`, `null_sd`, `SES`, and
#'   `p_val` columns per requested metric; when `tree` is an `ape::multiPhylo`,
#'   additionally includes `SES_<m>_q025`, `SES_<m>_q500`, `SES_<m>_q975`,
#'   `P_overdisp_<m>`, and `P_clust_<m>`), optional `$canape_tails` (attached
#'   when `null_model = "spatial_swap"` and `"PE"` is in `metrics`: a
#'   `data.frame` aligned with `$metrics` containing `PE_obs`, `PE_alt`, `RPE`,
#'   exact inclusive upper/lower tail counts `n_pe_o_hi`, `n_pe_o_lo`,
#'   `n_pe_o_valid`, `n_pe_a_hi`, `n_pe_a_lo`, `n_pe_a_valid`, `n_rpe_hi`,
#'   `n_rpe_lo`, `n_rpe_valid` under relative tie tolerance
#'   `1e-12 * max(|obs|, |null|)`, and exact add-one one-sided p-values
#'   `p_pe_o_hi`, `p_pe_o_lo`, `p_pe_a_hi`, `p_pe_a_lo`, `p_rpe_hi`, `p_rpe_lo`
#'   for direct input to common CANAPE classifiers; for `ape::multiPhylo`,
#'   observed columns report posterior medians, counts sum across trees, and
#'   `p_*` report mean per-tree one-sided p-values), optional `$raster`,
#'   optional `$per_tree_ses` (strictly when `return_per_tree = TRUE`), and
#'   `$metadata`.
#' @references
#' Webb, C. O., Ackerly, D. D., McPeek, M. A. & Donoghue, M. J. (2002).
#' Phylogenies and community ecology. *Annual Review of Ecology and
#' Systematics*, 33(1), 475-505.
#' <https://doi.org/10.1146/annurev.ecolsys.33.010802.150448>.
#'
#' Kembel, S. W., Cowan, P. D., Helmus, M. R., Cornwell, W. K., Morlon, H.,
#' Ackerly, D. D., Blomberg, S. P. & Webb, C. O. (2010). Picante: R tools for
#' integrating phylogenies and ecology. *Bioinformatics*, 26(11), 1463-1464.
#' <https://doi.org/10.1093/bioinformatics/btq166>. (Conceptual reference:
#' `picante`.)
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary matrices
#' with fixed row and column totals. *Nature Communications*, 5(1), 4114.
#' <https://doi.org/10.1038/ncomms5114>.
#'
#' Heming, N. M., Mota, F. M. M. & Alves-Ferreira, G. (2024). *SESraster:
#' Raster Randomization for Null Hypothesis Testing*. R package version 0.7.1.
#' <https://doi.org/10.32614/CRAN.package.SESraster>. (Complementary spatially
#' structured weighted-placement raster comparator; distinct from
#' `fastbiodiv`/`fastnulls`'s local neighbourhood-limited Curveball
#' `null_model = "spatial_swap"`.)
#' @export
biodiv_ses_phylo <- function(
  x,
  tree,
  metrics = c("PD", "PE", "MPD", "MNTD"),
  null_model = c("tip_shuffle", "curveball", "spatial_swap"),
  spatial_radius_cells = 3L,
  isolated_action = c("skip", "global_fallback"),
  n_rand = 999L,
  burnin_trades = 1000L,
  thin_trades = 100L,
  n_chains = 8L,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  seed = 123L,
  n_threads = 1L,
  return_per_tree = FALSE,
  tree_block = 32L,
  ram_budget_mb = NULL
) {
  null_model <- match.arg(null_model)
  n_threads <- .fb_resolve_threads(n_threads)
  isolated_action <- match.arg(isolated_action)
  metrics <- unique(match.arg(metrics, choices = c("PD", "PE", "MPD", "MNTD"), several.ok = TRUE))
  is_multi <- inherits(tree, "multiPhylo")
  mp_opts <- .fb_validate_multiphylo_opts(return_per_tree, tree_block)
  ram_budget_mb_val <- .fb_validate_ram_budget_mb(ram_budget_mb)
  if (is_multi) {
    .fb_validate_multiphylo_basic(tree)
  }

  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)

  # Identify occupied cells (SR > 0) and slice raw u64 rows strictly to occupied cells
  occ <- .fb_occupied_subset(sl, slice_bits = TRUE)
  occ_idx <- occ$occ_idx
  n_occ <- occ$n_occ
  if (n_occ == 0L) {
    stop("No occupied cells (SR > 0) found in `x`.", call. = FALSE)
  }
  occ_bits <- occ$occ_bits_raw
  area_occ <- occ$area_occ
  need_coph <- any(c("MPD", "MNTD") %in% metrics)

  expand_canape_tails <- function(ct_raw) {
    if (is.null(ct_raw)) {
      return(NULL)
    }
    int_cols <- c(
      "n_pe_o_hi",
      "n_pe_o_lo",
      "n_pe_o_valid",
      "n_pe_a_hi",
      "n_pe_a_lo",
      "n_pe_a_valid",
      "n_rpe_hi",
      "n_rpe_lo",
      "n_rpe_valid"
    )
    ct_cols <- list()
    for (nm in names(ct_raw)) {
      if (nm %in% int_cols) {
        v <- rep(NA_integer_, sl$n_valid_cells)
        v[occ_idx] <- as.integer(ct_raw[[nm]])
      } else {
        v <- rep(NA_real_, sl$n_valid_cells)
        v[occ_idx] <- as.numeric(ct_raw[[nm]])
      }
      ct_cols[[nm]] <- v
    }
    as.data.frame(ct_cols, stringsAsFactors = FALSE)
  }

  if (is_multi) {
    mt <- .fb_prepare_multiphylo_trees(tree, sl$species, keep_phys = need_coph)
    coph_list <- if (need_coph) {
      lapply(mt$phys, function(phy_m) {
        cm <- ape::cophenetic.phylo(phy_m)
        cm[sl$species, sl$species, drop = FALSE]
      })
    } else {
      list()
    }

    occ_r0 <- integer(0)
    occ_c0 <- integer(0)
    nr_g <- 0L
    nc_g <- 0L
    nm_code <- switch(null_model, tip_shuffle = 0L, curveball = 1L, spatial_swap = 2L)
    if (null_model == "spatial_swap") {
      if (is.null(sl$grid_meta) || is.null(sl$grid_meta$valid_cells)) {
        stop(
          "`null_model = 'spatial_swap'` requires spatial `grid_meta` (`nrow`, `ncol`, `valid_cells`).",
          call. = FALSE
        )
      }
      vc_occ <- .fb_grid_ids(sl$grid_meta, sl$n_valid_cells, dense = TRUE)[occ_idx]
      nc_g <- as.integer(sl$grid_meta$ncol)
      nr_g <- as.integer(sl$grid_meta$nrow)
      occ_r0 <- as.integer((vc_occ - 1L) %/% nc_g)
      occ_c0 <- as.integer((vc_occ - 1L) %% nc_g)
    }

    res <- ses_phylo_multiphylo_v5_cpp(
      occ_bits_raw = occ_bits,
      n_occ = as.integer(n_occ),
      n_sp = sl$n_species,
      area_occ = area_occ,
      occ_rows0 = occ_r0,
      occ_cols0 = occ_c0,
      H = nr_g,
      W_grid = nc_g,
      radius_cells = max(1L, as.integer(spatial_radius_cells)),
      isolated_global_fallback = identical(isolated_action, "global_fallback"),
      trees_tip_to_sp0 = mt$tip_to_sp0,
      trees_po_parent0 = mt$po_parent0,
      trees_po_child0 = mt$po_child0,
      trees_edge_child0 = mt$edge_child0,
      trees_n_nodes = mt$n_nodes,
      trees_edge_len = mt$edge_len_obs,
      trees_cophenetic = coph_list,
      compute_pd = "PD" %in% metrics,
      compute_pe = "PE" %in% metrics,
      compute_mpd = "MPD" %in% metrics,
      compute_mntd = "MNTD" %in% metrics,
      null_model = nm_code,
      n_rand = max(0L, as.integer(n_rand)),
      burnin_trades = max(1L, as.integer(burnin_trades)),
      thin_trades = max(1L, as.integer(thin_trades)),
      n_chains = max(1L, as.integer(n_chains)),
      return_per_tree = mp_opts$return_per_tree,
      tree_block = mp_opts$tree_block,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads)),
      ram_budget_mb = ram_budget_mb_val
    )

    cols <- list()
    pt_ses_list <- if (mp_opts$return_per_tree) list() else NULL
    for (mc in metrics) {
      sub <- res[[mc]]
      for (fld in c(
        "obs",
        "null_mean",
        "null_sd",
        "ses",
        "p_two_tailed",
        "ses_q025",
        "ses_q500",
        "ses_q975",
        "p_overdisp",
        "p_clust"
      )) {
        v <- rep(NA_real_, sl$n_valid_cells)
        v[occ_idx] <- sub[[fld]]
        nm <- switch(
          fld,
          obs = mc,
          null_mean = paste0(mc, "_null_mean"),
          null_sd = paste0(mc, "_null_sd"),
          ses = paste0("SES_", mc),
          p_two_tailed = paste0("p_", mc),
          ses_q025 = paste0("SES_", mc, "_q025"),
          ses_q500 = paste0("SES_", mc, "_q500"),
          ses_q975 = paste0("SES_", mc, "_q975"),
          p_overdisp = paste0("P_overdisp_", mc),
          p_clust = paste0("P_clust_", mc)
        )
        cols[[nm]] <- v
      }
      if (mp_opts$return_per_tree) {
        pm <- sub$per_tree_ses
        colnames(pm) <- mt$tree_names
        pt_ses_list[[mc]] <- pm
      }
    }
    df <- as.data.frame(cols, stringsAsFactors = FALSE)
    r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) biodiv_to_raster(df, sl) else NULL

    n_u <- as.integer(res$n_unique_clades)
    n_te <- as.integer(res$n_total_edges)
    out_obj <- list(
      metrics = df,
      raster = r_out,
      metadata = list(
        metrics = metrics,
        null_model = null_model,
        n_rand = as.integer(n_rand),
        n_occ = n_occ,
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species,
        seed = as.integer(seed),
        multi_tree = TRUE,
        n_trees = mt$M,
        n_unique_clades = n_u,
        n_total_edges = n_te,
        clade_dedup_ratio = if (n_te > 0L) n_u / n_te else NA_real_,
        tree_block = mp_opts$tree_block,
        pass_size_used = as.integer(res$pass_size_used),
        n_passes_used = as.integer(res$n_passes_used),
        ram_budget_mb_used = as.numeric(res$ram_budget_mb_used),
        return_per_tree = mp_opts$return_per_tree
      )
    )
    if (mp_opts$return_per_tree) {
      out_obj$per_tree_ses <- pt_ses_list
    }
    if (!is.null(res$canape_tails)) {
      out_obj$canape_tails <- expand_canape_tails(res$canape_tails)
    }
    return(.fb_attach_meta(
      structure(out_obj, class = "biodiv_ses"),
      function_name = "biodiv_ses_phylo",
      null_model = null_model,
      n_rand = as.integer(n_rand),
      burnin_trades = if (null_model == "tip_shuffle") NA_integer_ else as.integer(burnin_trades),
      thin_trades = if (null_model == "tip_shuffle") NA_integer_ else as.integer(thin_trades),
      n_chains = as.integer(n_chains),
      multi_tree = TRUE,
      n_trees = mt$M,
      site_groups_mode = if (null_model == "spatial_swap") "spatial_swap" else "unconstrained",
      n_threads = max(1L, as.integer(n_threads)),
      seed = as.integer(seed),
      parity_ref = .fb_parity_ver("picante")
    ))
  }

  tb <- .fb_prepare_tree_bits(tree, sl$species)
  coph_mat <- if (need_coph) {
    cm <- ape::cophenetic.phylo(tb$phy)
    cm[sl$species, sl$species, drop = FALSE]
  } else {
    matrix(0.0, nrow = 0L, ncol = 0L)
  }

  res <- if (null_model == "spatial_swap") {
    if (is.null(sl$grid_meta) || is.null(sl$grid_meta$valid_cells)) {
      stop(
        "`null_model = 'spatial_swap'` requires spatial `grid_meta` (`nrow`, `ncol`, `valid_cells`).",
        call. = FALSE
      )
    }
    vc_occ <- .fb_grid_ids(sl$grid_meta, sl$n_valid_cells, dense = TRUE)[occ_idx]
    nc_g <- as.integer(sl$grid_meta$ncol)
    nr_g <- as.integer(sl$grid_meta$nrow)
    occ_r0 <- as.integer((vc_occ - 1L) %/% nc_g)
    occ_c0 <- as.integer((vc_occ - 1L) %% nc_g)
    ses_phylo_spatial_null_cpp(
      occ_bits_raw = occ_bits,
      n_occ = as.integer(n_occ),
      n_sp = sl$n_species,
      area_occ = area_occ,
      occ_rows0 = occ_r0,
      occ_cols0 = occ_c0,
      H = nr_g,
      W_grid = nc_g,
      radius_cells = max(1L, as.integer(spatial_radius_cells)),
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len = tb$edge_len,
      cophenetic_mat = coph_mat,
      compute_pd = "PD" %in% metrics,
      compute_pe = "PE" %in% metrics,
      compute_mpd = "MPD" %in% metrics,
      compute_mntd = "MNTD" %in% metrics,
      isolated_global_fallback = identical(isolated_action, "global_fallback"),
      n_rand = max(0L, as.integer(n_rand)),
      burnin_trades = max(1L, as.integer(burnin_trades)),
      thin_trades = max(1L, as.integer(thin_trades)),
      n_chains = max(1L, as.integer(n_chains)),
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads))
    )
  } else {
    ses_phylo_v3_cpp(
      occ_bits_raw = occ_bits,
      n_occ = as.integer(n_occ),
      n_sp = sl$n_species,
      area_occ = area_occ,
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len = tb$edge_len,
      cophenetic_mat = coph_mat,
      compute_pd = "PD" %in% metrics,
      compute_pe = "PE" %in% metrics,
      compute_mpd = "MPD" %in% metrics,
      compute_mntd = "MNTD" %in% metrics,
      null_model = if (null_model == "tip_shuffle") 0L else 1L,
      n_rand = max(0L, as.integer(n_rand)),
      burnin_trades = max(1L, as.integer(burnin_trades)),
      thin_trades = max(1L, as.integer(thin_trades)),
      n_chains = max(1L, as.integer(n_chains)),
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads))
    )
  }

  # Expand occupied results back to full n_valid_cells (NA on unoccupied cells)
  cols <- list()
  for (mc in metrics) {
    sub <- res[[mc]]
    for (fld in c("obs", "null_mean", "null_sd", "ses", "p_two_tailed")) {
      v <- rep(NA_real_, sl$n_valid_cells)
      v[occ_idx] <- sub[[fld]]
      nm <- switch(
        fld,
        obs = mc,
        null_mean = paste0(mc, "_null_mean"),
        null_sd = paste0(mc, "_null_sd"),
        ses = paste0("SES_", mc),
        p_two_tailed = paste0("p_", mc)
      )
      cols[[nm]] <- v
    }
  }
  df <- as.data.frame(cols, stringsAsFactors = FALSE)
  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta)) biodiv_to_raster(df, sl) else NULL

  out_obj <- list(
    metrics = df,
    raster = r_out,
    metadata = list(
      metrics = metrics,
      null_model = null_model,
      n_rand = as.integer(n_rand),
      n_occ = n_occ,
      n_cells = sl$n_valid_cells,
      n_species = sl$n_species,
      seed = as.integer(seed)
    )
  )
  if (!is.null(res$canape_tails)) {
    out_obj$canape_tails <- expand_canape_tails(res$canape_tails)
  }
  .fb_attach_meta(
    structure(out_obj, class = "biodiv_ses"),
    function_name = "biodiv_ses_phylo",
    null_model = null_model,
    n_rand = as.integer(n_rand),
    burnin_trades = if (null_model == "tip_shuffle") NA_integer_ else as.integer(burnin_trades),
    thin_trades = if (null_model == "tip_shuffle") NA_integer_ else as.integer(thin_trades),
    n_chains = as.integer(n_chains),
    multi_tree = FALSE,
    n_trees = 1L,
    site_groups_mode = if (null_model == "spatial_swap") "spatial_swap" else "unconstrained",
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed),
    parity_ref = .fb_parity_ver("picante")
  )
}

#' @export
print.biodiv_ses <- function(x, ...) {
  if (isTRUE(x$metadata$multi_tree)) {
    cat(sprintf(
      "<biodiv_ses [multiPhylo: %d trees]> %d occupied cells | null='%s' (n_rand=%d)\n",
      x$metadata$n_trees,
      x$metadata$n_occ,
      x$metadata$null_model,
      x$metadata$n_rand
    ))
    for (mc in x$metadata$metrics) {
      sv <- x$metrics[[paste0("SES_", mc, "_q500")]]
      po <- x$metrics[[paste0("P_overdisp_", mc)]]
      pc <- x$metrics[[paste0("P_clust_", mc)]]
      cat(sprintf(
        "  %-4s: median SES_q500=%+.2f | mean P_overdisp=%.3f | mean P_clust=%.3f\n",
        mc,
        stats::median(sv, na.rm = TRUE),
        mean(po, na.rm = TRUE),
        mean(pc, na.rm = TRUE)
      ))
    }
    return(invisible(x))
  }
  cat(sprintf(
    "<biodiv_ses> %d occupied cells | null='%s' (n_rand=%d)\n",
    x$metadata$n_occ,
    x$metadata$null_model,
    x$metadata$n_rand
  ))
  for (mc in x$metadata$metrics) {
    sc <- paste0("SES_", mc)
    pc <- paste0("p_", mc)
    sv <- x$metrics[[sc]]
    pv <- x$metrics[[pc]]
    cat(sprintf(
      "  %-4s: median SES=%+.2f | sig_overdisp(p<0.05 & SES>0)=%d | sig_clust(p<0.05 & SES<0)=%d\n",
      mc,
      stats::median(sv, na.rm = TRUE),
      sum(is.finite(pv) & pv < 0.05 & sv > 0),
      sum(is.finite(pv) & pv < 0.05 & sv < 0)
    ))
  }
  invisible(x)
}

# Encode mixed traits once, then evaluate the upper triangle in native code.
.fb_gower_dist <- function(
  trait_df,
  mode = c("legacy", "standard"),
  asymmetric = NULL,
  n_threads = 1L
) {
  mode <- match.arg(mode)
  legacy <- identical(mode, "legacy")
  if (
    !is.null(asymmetric) &&
      (legacy ||
        !is.character(asymmetric) ||
        anyNA(asymmetric) ||
        !all(asymmetric %in% names(trait_df)))
  ) {
    stop(
      "Asymmetric binary traits require standard Gower mode and existing trait names.",
      call. = FALSE
    )
  }
  values <- matrix(NA_real_, nrow(trait_df), ncol(trait_df))
  type <- integer(ncol(trait_df))
  span <- numeric(ncol(trait_df))
  for (variable in seq_along(trait_df)) {
    column <- trait_df[[variable]]
    observed <- !is.na(column)
    if (names(trait_df)[variable] %in% asymmetric) {
      if (
        !(is.logical(column) || is.numeric(column)) ||
          any(!column[observed] %in% c(0, 1))
      ) {
        stop("Asymmetric traits must be logical or numeric 0/1.", call. = FALSE)
      }
      values[, variable] <- as.numeric(column)
      type[variable] <- 3L
    } else if (is.numeric(column) || (!legacy && is.ordered(column))) {
      values[, variable] <- as.numeric(column)
      if (sum(observed) >= 2L) {
        width <- diff(range(values[observed, variable]))
        if (is.finite(width) && (width > 0 || !legacy)) {
          span[variable] <- if (width > 0) width else 1
          type[variable] <- 1L
        }
      }
    } else {
      labels <- as.character(column)
      values[observed, variable] <- match(labels[observed], unique(labels[observed]))
      if (sum(observed) >= 2L) type[variable] <- 2L
    }
  }
  distance <- biodiv_gower_cpp(values, type, span, legacy, n_threads)
  dimnames(distance) <- list(rownames(trait_df), rownames(trait_df))
  distance
}

#' C++17 OpenMP Spatial Functional Diversity (`CWM`, `FDis`, `RaoQ`, `FD`, `FE`, `FTBD`)
#'
#' Computes continuous and dendrogram-based functional diversity across gridded
#' assemblages in compiled C++17 + OpenMP directly on `cell_major_u64` bitsets:
#' - `CWM`: per-trait unweighted mean across present species (equal weights
#'   \eqn{p_i = 1 / \mathrm{SR}}),
#' - `FDis`: mean Euclidean distance to the unweighted centroid in standardized
#'   numeric trait space (following Laliberté & Legendre, 2010 on equal-weight
#'   binary assemblages; distinct from abundance-weighted PCoA-ordinated
#'   `FD::fdisp()`),
#' - `RaoQ`: Botta-Dukát (2005) Rao's Quadratic Entropy evaluated as
#'   \eqn{\sum_{i,j} p_i p_j d_{ij}} using equal weights \eqn{p_i = 1 / \mathrm{SR}}
#'   and raw supplied Gower or Euclidean pairwise dissimilarities \eqn{d_{ij}}
#'   (distinct from `FD::dbFD()` / `ade4::divc()`, which computes
#'   \eqn{\sum_{i,j} p_i p_j d_{ij}^2 / 2} using half squared distances),
#' - `FD` & `FE`: Petchey & Gaston (2002) dendrogram Functional Diversity and
#'   Functional Endemism via a UPGMA trait dendrogram fed into our bit-exact
#'   `alpha_bitset_cpp()` engine,
#' - `FTBD`: optional temporal functional beta diversity when `future` is supplied.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param traits A `data.frame` or numeric matrix of species traits with species
#'   names in `rownames(traits)` (or a `"species"` column) covering all species
#'   in `x`.
#' @param dist_method Trait dissimilarity method for `RaoQ` and trait dendrogram:
#'   `"gower"` (default; handles mixed numeric and categorical traits) or
#'   `"euclidean"` (numeric traits only, z-scored when `scale_traits = TRUE`).
#' @param scale_traits Logical; z-score numeric traits for `FDis` and Euclidean
#'   distance (default `TRUE`).
#' @param tree_method Agglomeration method passed to [stats::hclust()] for
#'   dendrogram `FD`/`FE` (default `"average"`, UPGMA).
#' @param metrics Subset of `c("CWM", "FDis", "RaoQ", "FD", "FE")`.
#' @param future Optional future assemblage slice (aligned to `x`) for temporal
#'   functional beta diversity (`$temporal_ftbd`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, returns multi-layer `SpatRaster`s in
#'   `$raster` (and `$cwm_raster`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @param gower_mode Preserve legacy trait handling or use standard Gower distances
#'   with ranked ordered factors and explicit asymmetric binary traits.
#' @param gower_asymmetric Names of 0/1 numeric or logical traits whose
#'   joint absences are excluded in standard mode.
#'
#' @return An object of class `"biodiv_functional"` with `$metrics` (`FDis`,
#'   `RaoQ`, `FD`, `FE`), `$cwm` (`data.frame` of per-trait CWMs), optional
#'   `$temporal_ftbd`, `$trait_tree`, optional `$raster`, and `$metadata`.
#' @references
#' Laliberté, E. & Legendre, P. (2010). A distance-based framework for
#' measuring functional diversity from multiple traits. *Ecology*, 91(1),
#' 299-305. <https://doi.org/10.1890/08-2244.1>. (FDis; R package `FD`.)
#'
#' Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of functional
#' diversity based on multiple traits. *Journal of Vegetation Science*, 16(5),
#' 533-540. <https://doi.org/10.1111/j.1654-1103.2005.tb02393.x>.
#'
#' Petchey, O. L. & Gaston, K. J. (2002). Functional diversity (FD), species
#' richness and community composition. *Ecology Letters*, 5(3), 402-411.
#' <https://doi.org/10.1046/j.1461-0248.2002.00339.x>.
#'
#' Gower, J. C. (1971). A general coefficient of similarity and some of its
#' properties. *Biometrics*, 27(4), 857-871. <https://doi.org/10.2307/2528823>.
#'
#' Garnier, E., Cortez, J., Billès, G., Navas, M.-L., Roumet, C., Debussche, M.,
#' Laurent, G., Blanchard, A., Aubry, D., Bellmann, A., Neill, C. & Toussaint,
#' J.-P. (2004). Plant functional markers capture ecosystem properties during
#' secondary succession. *Ecology*, 85(9), 2630-2637.
#' <https://doi.org/10.1890/03-0799>. (Community-weighted means, `CWM`.)
#'
#' Grenié, M. & Gruson, H. (2023). fundiversity: a modular R package to compute
#' functional diversity indices. *Ecography*, 2023(3), e06585.
#' <https://doi.org/10.1111/ecog.06585>. (Euclidean `FDis`/`RaoQ` parity
#' reference.)
#' @export
biodiv_functional <- function(
  x,
  traits,
  dist_method = c("gower", "euclidean"),
  scale_traits = TRUE,
  tree_method = "average",
  metrics = c("CWM", "FDis", "RaoQ", "FD", "FE"),
  future = NULL,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  n_threads = 1L,
  gower_mode = c("legacy", "standard"),
  gower_asymmetric = NULL
) {
  gower_mode <- match.arg(gower_mode)
  dist_method <- match.arg(dist_method)
  n_threads <- .fb_resolve_threads(n_threads)
  metrics <- unique(match.arg(
    metrics,
    choices = c("CWM", "FDis", "RaoQ", "FD", "FE"),
    several.ok = TRUE
  ))
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)

  tr_df <- as.data.frame(traits)
  if ("species" %in% names(tr_df)) {
    sp_rn <- as.character(tr_df$species)
    if (anyNA(sp_rn) || any(!nzchar(sp_rn))) {
      stop("`traits$species` must not contain missing or empty species names.", call. = FALSE)
    }
    if (anyDuplicated(sp_rn) > 0L) {
      stop(
        "`traits$species` contains duplicate species entries; supply one row per species.",
        call. = FALSE
      )
    }
    tr_df$species <- NULL
    rownames(tr_df) <- sp_rn
  }
  miss <- setdiff(sl$species, rownames(tr_df))
  if (length(miss) > 0L) {
    stop(
      sprintf("`traits` missing species: %s", paste(utils::head(miss, 8L), collapse = ", ")),
      call. = FALSE
    )
  }
  tr_df <- tr_df[sl$species, , drop = FALSE]

  num_cols <- names(tr_df)[vapply(tr_df, is.numeric, logical(1))]
  if (length(num_cols) == 0L && any(c("CWM", "FDis") %in% metrics)) {
    stop("`CWM` and `FDis` require at least one numeric trait column.", call. = FALSE)
  }

  tr_raw <- if (length(num_cols) > 0L) {
    as.matrix(tr_df[, num_cols, drop = FALSE])
  } else {
    matrix(0.0, sl$n_species, 0L)
  }
  storage.mode(tr_raw) <- "double"

  tr_std <- tr_raw
  if (ncol(tr_std) > 0L && isTRUE(scale_traits)) {
    for (j in seq_len(ncol(tr_std))) {
      v <- tr_std[, j]
      s <- stats::sd(v, na.rm = TRUE)
      m <- mean(v, na.rm = TRUE)
      tr_std[, j] <- if (is.finite(s) && s > 0) (v - m) / s else (v - m)
    }
  }

  need_dist <- any(c("RaoQ", "FD", "FE") %in% metrics) || !is.null(future)
  d_mat <- if (need_dist) {
    if (dist_method == "gower") {
      d_g <- .fb_gower_dist(tr_df, gower_mode, gower_asymmetric, n_threads)
      if (any(!is.finite(d_g))) {
        n_na_pairs <- sum(!is.finite(d_g[upper.tri(d_g)]))
        stop(
          sprintf(
            "`dist_method = 'gower'` produced %d undefined (`NA`) pairwise species distance(s) due to zero shared non-missing traits. Impute or remove incomplete trait records before computing `RaoQ`, `FD`, `FE`, or `FTBD`.",
            n_na_pairs
          ),
          call. = FALSE
        )
      }
      d_g
    } else {
      if (ncol(tr_std) == 0L) {
        stop("`dist_method = 'euclidean'` requires numeric traits.", call. = FALSE)
      }
      d_eu <- as.matrix(stats::dist(tr_std, method = "euclidean"))
      if (any(!is.finite(d_eu))) {
        stop(
          "`dist_method = 'euclidean'` produced non-finite pairwise distances due to missing (`NA`) trait values. Impute/remove missing traits or use `dist_method = 'gower'`.",
          call. = FALSE
        )
      }
      d_eu
    }
  } else {
    matrix(0.0, 0L, 0L)
  }

  do_cwm <- "CWM" %in% metrics && ncol(tr_raw) > 0L
  do_fdis <- "FDis" %in% metrics && ncol(tr_std) > 0L
  do_raoq <- "RaoQ" %in% metrics

  ft_res <- functional_traits_cpp(
    bits_raw = sl$bits_raw,
    n_cells_d = as.numeric(sl$n_valid_cells),
    n_sp = sl$n_species,
    traits_raw = tr_raw,
    traits_std = tr_std,
    dist_mat = d_mat,
    compute_cwm = do_cwm,
    compute_fdis = do_fdis,
    compute_raoq = do_raoq,
    n_threads = max(1L, as.integer(n_threads))
  )

  cwm_df <- if (do_cwm) {
    d <- as.data.frame(ft_res$CWM, stringsAsFactors = FALSE)
    names(d) <- paste0("CWM_", num_cols)
    d
  } else {
    NULL
  }

  m_cols <- list()
  if (do_fdis) {
    m_cols$FDis <- ft_res$FDis
  }
  if (do_raoq) {
    m_cols$RaoQ <- ft_res$RaoQ
  }

  # Dendrogram FD / FE / optional temporal FTBD reuses bit-exact alpha_bitset_cpp & beta_temporal_cpp!
  tr_tree <- NULL
  temp_ftbd <- NULL
  if (any(c("FD", "FE") %in% metrics) || !is.null(future)) {
    if (sl$n_species < 2L) {
      warning(
        "Dendrogram functional metrics (`FD`, `FE`, `FTBD`) require at least 2 species; skipping trait dendrogram and returning `NA` for `FD`/`FE`.",
        call. = FALSE
      )
      if ("FD" %in% metrics) {
        m_cols$FD <- rep(NA_real_, sl$n_valid_cells)
      }
      if ("FE" %in% metrics) m_cols$FE <- rep(NA_real_, sl$n_valid_cells)
    } else {
      hc_tr <- stats::hclust(stats::as.dist(d_mat), method = tree_method)
      tr_tree <- ape::as.phylo(hc_tr)
      # Guard against tiny numerical negative edge lengths from non-ultrametric merges
      tr_tree$edge.length <- pmax(0.0, as.numeric(tr_tree$edge.length))
      if (sum(tr_tree$edge.length) > 0) {
        if (any(c("FD", "FE") %in% metrics)) {
          al_f <- biodiv_alpha(sl, tree = tr_tree, proportional_pd = TRUE, n_threads = n_threads)
          if ("FD" %in% metrics) {
            m_cols$FD <- al_f$metrics$PD
          }
          if ("FE" %in% metrics) m_cols$FE <- al_f$metrics$PE
        }
        if (!is.null(future)) {
          bt_f <- biodiv_beta_temporal(sl, future, tree = tr_tree, n_threads = n_threads)
          pd_cols <- grep("_PD$", names(bt_f$metrics), value = TRUE)
          temp_ftbd <- bt_f$metrics[, pd_cols, drop = FALSE]
          names(temp_ftbd) <- sub("_PD$", "_FD", names(temp_ftbd))
        }
      } else {
        if ("FD" %in% metrics) {
          m_cols$FD <- rep(NA_real_, sl$n_valid_cells)
        }
        if ("FE" %in% metrics) m_cols$FE <- rep(NA_real_, sl$n_valid_cells)
      }
    }
  }

  m_df <- if (length(m_cols) > 0L) {
    as.data.frame(m_cols, stringsAsFactors = FALSE)
  } else {
    data.frame(row.names = seq_len(sl$n_valid_cells))
  }
  r_out <- if (isTRUE(as_raster) && !is.null(sl$grid_meta) && ncol(m_df) > 0L) {
    biodiv_to_raster(m_df, sl)
  } else {
    NULL
  }
  r_cwm <- if (isTRUE(as_raster) && !is.null(sl$grid_meta) && !is.null(cwm_df)) {
    biodiv_to_raster(cwm_df, sl)
  } else {
    NULL
  }

  out_fn <- structure(
    list(
      metrics = m_df,
      cwm = cwm_df,
      temporal_ftbd = temp_ftbd,
      trait_tree = tr_tree,
      raster = r_out,
      cwm_raster = r_cwm,
      metadata = list(
        metrics = metrics,
        dist_method = dist_method,
        scale_traits = isTRUE(scale_traits),
        n_traits = ncol(tr_df),
        n_numeric_traits = length(num_cols),
        n_cells = sl$n_valid_cells,
        n_species = sl$n_species
      )
    ),
    class = "biodiv_functional"
  )
  .fb_attach_meta(
    out_fn,
    function_name = "biodiv_functional",
    n_trees = 0L,
    n_threads = max(1L, as.integer(n_threads)),
    extra = list(
      metrics = metrics,
      dist_method = dist_method,
      has_cwm = !is.null(cwm_df)
    )
  )
}

#' @export
print.biodiv_functional <- function(x, ...) {
  cat(sprintf(
    "<biodiv_functional> %d cells x %d species (%d traits | %s)\n",
    x$metadata$n_cells,
    x$metadata$n_species,
    x$metadata$n_traits,
    x$metadata$dist_method
  ))
  if (ncol(x$metrics) > 0L) {
    parts <- vapply(
      names(x$metrics),
      function(nm) {
        sprintf("%s=%.3f", nm, stats::median(x$metrics[[nm]], na.rm = TRUE))
      },
      character(1)
    )
    cat("  Medians:", paste(parts, collapse = " | "), "\n")
  }
  invisible(x)
}

#' C++17 OpenMP Standardized Functional Diversity Effect Sizes (`SES.CWM`, `SES.FDis`, `SES.RaoQ`, `SES.FD`, `SES.FE`)
#'
#' Computes observed values, null-model mean/SD, Standardized Effect Sizes
#' (`SES`), exact two-tailed Monte Carlo p-values, and per-cell valid null
#' counts (`n_valid`) for functional diversity metrics (`CWM`, `FDis`, `RaoQ`,
#' `FD`, `FE`) in compiled C++17 + OpenMP with strict `1T == NT` bit-determinism
#' (even under unequal cell areas).
#'
#' Preserves exact [biodiv_functional()] empty/singleton conventions on every
#' null draw (empty sites: `NA` for `CWM`/`FDis`/`RaoQ`, `0` for `FD`/`FE`;
#' singletons: `0` for `FDis`/`RaoQ`, species trait for `CWM`, exact branch
#' value for `FD`/`FE`) and recomputes branch occupied-area denominators for
#' `FE` on every draw.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary Sites \eqn{\times} Species matrix.
#' @param traits A `data.frame` or numeric matrix of species traits (with
#'   species names in `rownames(traits)` or a `"species"` column).
#' @param null_model Null model family: `"trait_shuffle"` (default; applies one
#'   coherent species permutation simultaneously to trait rows, distance matrix,
#'   and dendrogram tips), richness-preserving community nulls (`"sim9"` /
#'   `"curveball"`, `"sim3"`, `"sim5"`, `"spatial_swap"`), or general Gotelli
#'   nulls (`"sim1"`, `"sim2"`, `"sim4"`, `"sim6"`, `"sim7"`, `"sim8"`, which
#'   emit a clear ecological warning because site richness varies across draws).
#' @param metrics Subset of `c("CWM", "FDis", "RaoQ", "FD", "FE")`.
#' @param dist_method Trait dissimilarity (`"gower"` or `"euclidean"`).
#' @param scale_traits Logical; z-score numeric traits (default `TRUE`).
#' @param tree_method Agglomeration method passed to [stats::hclust()] for
#'   `FD`/`FE` (default `"average"`).
#' @param n_rand Number of null randomizations (default `99L`).
#' @param area_vec Optional positive numeric vector of per-site cell areas for
#'   `FE` (automatically inherited from `grid_meta$cell_area_vec_km2` when
#'   available, else unit area `1.0`).
#' @param site_groups,spatial_radius_cells,admissible_mask,burnin_trades,thin_trades,n_chains
#'   Community randomization controls forwarded to `fastnulls::null_randomize()` when
#'   `null_model != "trait_shuffle"`.
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param as_raster Logical; if `TRUE`, returns multi-layer `SpatRaster` in
#'   `$raster`.
#' @param seed Deterministic integer seed (default `123L`).
#' @param exact_two_pass Logical. Replay the packed null draws for the
#'   original two-pass variance calculation. The default (`FALSE`) computes
#'   community-null moments in a single pass with compensated summation.
#'   Trait shuffles retain the original two-pass arithmetic.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @param gower_mode Preserve legacy trait handling or use standard Gower distances
#'   with ranked ordered factors and explicit asymmetric binary traits.
#' @param gower_asymmetric Names of 0/1 numeric or logical traits whose
#'   joint absences are excluded in standard mode.
#'
#' @return An object of class `"biodiv_ses_functional"` with `$metrics`,
#'   optional `$cwm`, `$trait_tree`, optional `$raster`, `$metadata`, and
#'   `esmverse_meta_v1`.
#' @references
#' Laliberté, E. & Legendre, P. (2010). A distance-based framework for
#' measuring functional diversity from multiple traits. *Ecology*, 91(1),
#' 299-305. <https://doi.org/10.1890/08-2244.1>.
#'
#' Petchey, O. L. & Gaston, K. J. (2002). Functional diversity (FD), species
#' richness and community composition. *Ecology Letters*, 5(3), 402-411.
#' <https://doi.org/10.1046/j.1461-0248.2002.00339.x>.
#'
#' Swenson, N. G. (2014). *Functional and Phylogenetic Ecology in R*. Springer
#' New York. <https://doi.org/10.1007/978-1-4614-9542-0>.
#'
#' Garnier, E., Cortez, J., Billès, G., Navas, M.-L., Roumet, C., Debussche, M.,
#' Laurent, G., Blanchard, A., Aubry, D., Bellmann, A., Neill, C. & Toussaint,
#' J.-P. (2004). Plant functional markers capture ecosystem properties during
#' secondary succession. *Ecology*, 85(9), 2630-2637.
#' <https://doi.org/10.1890/03-0799>. (Community-weighted means, `CWM`.)
#'
#' Grenié, M. & Gruson, H. (2023). fundiversity: a modular R package to compute
#' functional diversity indices. *Ecography*, 2023(3), e06585.
#' <https://doi.org/10.1111/ecog.06585>. (Euclidean `FDis`/`RaoQ` parity
#' reference.)
#' @export
biodiv_ses_functional <- function(
  x,
  traits,
  null_model = c(
    "trait_shuffle",
    "sim9",
    "sim3",
    "sim5",
    "spatial_swap",
    "sim1",
    "sim2",
    "sim4",
    "sim6",
    "sim7",
    "sim8"
  ),
  metrics = c("CWM", "FDis", "RaoQ", "FD", "FE"),
  dist_method = c("gower", "euclidean"),
  scale_traits = TRUE,
  tree_method = "average",
  n_rand = 99L,
  area_vec = NULL,
  site_groups = NULL,
  spatial_radius_cells = 3L,
  admissible_mask = NULL,
  burnin_trades = 1000L,
  thin_trades = 100L,
  n_chains = 4L,
  regime = NULL,
  scenario = NULL,
  as_raster = FALSE,
  seed = 123L,
  n_threads = 1L,
  gower_mode = c("legacy", "standard"),
  gower_asymmetric = NULL,
  exact_two_pass = FALSE
) {
  if (!is.logical(exact_two_pass) || length(exact_two_pass) != 1L || is.na(exact_two_pass)) {
    stop("`exact_two_pass` must be TRUE or FALSE.", call. = FALSE)
  }
  gower_mode <- match.arg(gower_mode)
  if (
    is.character(null_model) &&
      length(null_model) == 1L &&
      identical(tolower(null_model), "curveball")
  ) {
    null_model <- "sim9"
  }
  null_model <- match.arg(null_model)
  dist_method <- match.arg(dist_method)
  metrics <- unique(match.arg(
    metrics,
    choices = c("CWM", "FDis", "RaoQ", "FD", "FE"),
    several.ok = TRUE
  ))
  n_rand <- .fb_validate_int_scalar(n_rand, "n_rand", 1L)
  nt <- .fb_resolve_threads(n_threads)
  burnin_trades <- .fb_validate_int_scalar(burnin_trades, "burnin_trades", 1L)
  thin_trades <- .fb_validate_int_scalar(thin_trades, "thin_trades", 1L)
  n_chains <- .fb_validate_int_scalar(n_chains, "n_chains", 1L)

  if (null_model %in% c("sim1", "sim2", "sim4", "sim6", "sim7", "sim8")) {
    warning(
      sprintf(
        "`null_model = '%s'` allows site species richness to vary across null draws; functional diversity SES may confound richness shifts with trait assembly (use `'trait_shuffle'`, `'sim9'`/`'curveball'`, `'sim3'`, `'sim5'`, or `'spatial_swap'` to hold richness constant).",
        null_model
      ),
      call. = FALSE
    )
  }

  if (
    inherits(x, c("esm_cube", "biodiv_slice", "esmverse_bitmat_v1")) ||
      (is.character(x) && length(x) == 1L && dir.exists(x))
  ) {
    slice <- biodiv_as_cube(x, regime = regime, scenario = scenario)
    # Existing cube inputs use the explicit admissible mask in this workflow.
    if (!inherits(x, "esmverse_bitmat_v1")) {
      slice$eligible_bits_raw <- NULL
    }
    community <- biodiv_as_bitmat(slice)
    parsed <- list(
      grid_meta = slice$grid_meta,
      cell_area_km2 = slice$cell_area_km2,
      species = slice$species,
      admissible_from_na = NULL
    )
  } else {
    parsed <- .fb_as_site_species_matrix(x, regime = regime, scenario = scenario, binary = TRUE)
    matrix_input <- parsed$mat
    unpacked_dimensions <- dim(matrix_input)
    community <- structure(
      list(
        bits_raw = pack_matrix_u64_cpp(matrix_input),
        n_sites = unpacked_dimensions[1L],
        n_species = unpacked_dimensions[2L],
        n_words = as.integer(ceiling(unpacked_dimensions[2L] / 64)),
        site_names = rownames(matrix_input),
        species_names = colnames(matrix_input),
        layout = "cell_major_u64_le",
        grid_meta = parsed$grid_meta,
        cell_area_km2 = parsed$cell_area_km2,
        eligible_bits_raw = NULL
      ),
      class = "esmverse_bitmat_v1"
    )
    parsed$mat <- NULL
    rm(matrix_input)
  }
  N <- community$n_sites
  S <- community$n_species
  sp_names <- parsed$species

  tr_df <- as.data.frame(traits)
  if ("species" %in% names(tr_df)) {
    sp_rn <- as.character(tr_df$species)
    if (anyNA(sp_rn) || any(!nzchar(sp_rn)) || anyDuplicated(sp_rn) > 0L) {
      stop("`traits$species` must contain unique non-empty species names.", call. = FALSE)
    }
    tr_df$species <- NULL
    rownames(tr_df) <- sp_rn
  }
  miss <- setdiff(sp_names, rownames(tr_df))
  if (length(miss) > 0L) {
    stop(
      sprintf("`traits` missing species: %s", paste(utils::head(miss, 8L), collapse = ", ")),
      call. = FALSE
    )
  }
  tr_df <- tr_df[sp_names, , drop = FALSE]

  num_cols <- names(tr_df)[vapply(tr_df, is.numeric, logical(1))]
  if (length(num_cols) == 0L && any(c("CWM", "FDis") %in% metrics)) {
    stop("`CWM` and `FDis` require at least one numeric trait column.", call. = FALSE)
  }
  tr_raw <- if (length(num_cols) > 0L) {
    as.matrix(tr_df[, num_cols, drop = FALSE])
  } else {
    matrix(0.0, S, 0L)
  }
  storage.mode(tr_raw) <- "double"
  tr_std <- tr_raw
  if (ncol(tr_std) > 0L && isTRUE(scale_traits)) {
    for (j in seq_len(ncol(tr_std))) {
      v <- tr_std[, j]
      s <- stats::sd(v, na.rm = TRUE)
      m <- mean(v, na.rm = TRUE)
      tr_std[, j] <- if (is.finite(s) && s > 0) (v - m) / s else (v - m)
    }
  }

  need_dist <- any(c("RaoQ", "FD", "FE") %in% metrics)
  d_mat <- if (need_dist) {
    if (dist_method == "gower") {
      d_g <- .fb_gower_dist(tr_df, gower_mode, gower_asymmetric, nt)
      if (any(!is.finite(d_g))) {
        n_na_pairs <- sum(!is.finite(d_g[upper.tri(d_g)]))
        stop(
          sprintf(
            "`dist_method = 'gower'` produced %d undefined (`NA`) pairwise species distance(s) due to zero shared non-missing traits. Impute or remove incomplete trait records before computing `RaoQ`, `FD`, or `FE`.",
            n_na_pairs
          ),
          call. = FALSE
        )
      }
      d_g
    } else {
      if (ncol(tr_std) == 0L) {
        stop("`dist_method = 'euclidean'` requires numeric traits.", call. = FALSE)
      }
      d_eu <- as.matrix(stats::dist(tr_std, method = "euclidean"))
      if (any(!is.finite(d_eu))) {
        stop(
          "Non-finite Euclidean trait distances; impute missing traits or use `dist_method = 'gower'`.",
          call. = FALSE
        )
      }
      d_eu
    }
  } else {
    matrix(0.0, 0L, 0L)
  }

  # Build trait dendrogram & exact edge -> descendant species list (0-based into sp_names!)
  tr_tree <- NULL
  edge_tips_0b <- list()
  edge_len <- numeric(0)
  do_fd <- "FD" %in% metrics
  do_fe <- "FE" %in% metrics
  if ((do_fd || do_fe) && S >= 2L) {
    hc <- stats::hclust(stats::as.dist(d_mat), method = tree_method)
    tr_tree <- ape::as.phylo(hc)
    tr_tree$edge.length <- pmax(0.0, as.numeric(tr_tree$edge.length))
    if (sum(tr_tree$edge.length) > 0) {
      n_tip <- length(tr_tree$tip.label)
      n_tot <- n_tip + tr_tree$Nnode
      tip_sp0 <- match(tr_tree$tip.label, sp_names) - 1L
      # Build descendant tip sets bottom-up
      desc <- vector("list", n_tot)
      for (t in seq_len(n_tip)) {
        desc[[t]] <- tip_sp0[t]
      }
      adj_ch <- split(tr_tree$edge[, 2L], tr_tree$edge[, 1L])
      # Postorder traversal from root (n_tip + 1)
      ord_nodes <- rev(unique(c(n_tip + 1L, tr_tree$edge[, 2L])))
      # Safe recursive closure for exact descendants
      get_desc <- function(nd) {
        if (!is.null(desc[[nd]])) {
          return(desc[[nd]])
        }
        ch <- adj_ch[[as.character(nd)]]
        d_all <- unique(unlist(lapply(ch, get_desc), use.names = FALSE))
        desc[[nd]] <<- d_all
        d_all
      }
      edge_tips_0b <- lapply(seq_len(nrow(tr_tree$edge)), function(e) {
        as.integer(get_desc(tr_tree$edge[e, 2L]))
      })
      edge_len <- as.numeric(tr_tree$edge.length)
    }
  }

  # Cell area vector for FE (exact parity with biodiv_as_cube / biodiv_functional!)
  if (is.null(area_vec)) {
    if (!is.null(parsed$cell_area_km2) && length(parsed$cell_area_km2) == N) {
      area_vec <- as.numeric(parsed$cell_area_km2)
    } else if (
      !is.null(parsed$grid_meta) &&
        !is.null(parsed$grid_meta$cell_area_vec_km2) &&
        length(parsed$grid_meta$cell_area_vec_km2) == N
    ) {
      area_vec <- as.numeric(parsed$grid_meta$cell_area_vec_km2)
    } else {
      area_vec <- rep(1.0, N)
    }
  } else {
    area_vec <- as.numeric(area_vec)
    if (length(area_vec) != N || any(!is.finite(area_vec) | area_vec <= 0)) {
      stop(
        "`area_vec` must be a strictly positive finite numeric vector of length `nrow(x)`.",
        call. = FALSE
      )
    }
  }

  # preserve combined explicit + raster species-specific NA mask when passing M to biodiv_randomize()!
  comb_mask <- parsed$admissible_from_na
  if (!is.null(admissible_mask)) {
    am <- as.matrix(admissible_mask)
    if (nrow(am) != N || ncol(am) != S) {
      stop(
        "`admissible_mask` dimensions must match Sites x Species dimensions of `x`.",
        call. = FALSE
      )
    }
    am_u <- matrix(as.integer(!is.na(am) & am != 0), nrow = N, ncol = S)
    comb_mask <- if (is.null(comb_mask)) {
      am_u
    } else {
      matrix(as.integer(comb_mask != 0L & am_u != 0L), nrow = N, ncol = S)
    }
  }

  is_ts <- identical(null_model, "trait_shuffle")
  draw_paths <- character(0)
  if (!is_ts) {
    if (
      !requireNamespace("fastnulls", quietly = TRUE) ||
        !"disk_directory" %in% names(formals(fastnulls::null_randomize))
    ) {
      stop(
        sprintf(
          "Install a version of `fastnulls` with packed disk output to use `null_model = '%s'`.",
          null_model
        ),
        call. = FALSE
      )
    }
    needs_spatial <- identical(null_model, "spatial_swap") || is.list(site_groups)
    use_raw_mask <- needs_spatial && inherits(x, "SpatRaster")
    x_for_rand <- if (use_raw_mask) x else community
    draws <- fastnulls::null_randomize(
      x_for_rand,
      method = if (null_model == "spatial_swap") "sim9" else null_model,
      n_rep = n_rand,
      site_groups = site_groups,
      spatial_swap = identical(null_model, "spatial_swap"),
      spatial_radius_cells = spatial_radius_cells,
      admissible_mask = if (use_raw_mask) admissible_mask else comb_mask,
      burnin_trades = burnin_trades,
      thin_trades = thin_trades,
      n_chains = n_chains,
      seed = seed,
      n_threads = nt,
      output = "bitpacked",
      disk_directory = tempdir()
    )$matrices
    draw_paths <- vapply(draws, function(draw) draw$path, character(1L))
    on.exit(
      {
        unlink(draw_paths)
        unlink(unique(dirname(draw_paths)), recursive = FALSE)
      },
      add = TRUE
    )
  }

  do_cwm <- "CWM" %in% metrics && ncol(tr_raw) > 0L
  do_fdis <- "FDis" %in% metrics && ncol(tr_std) > 0L
  do_raoq <- "RaoQ" %in% metrics

  raw <- ses_functional_packed_cpp(
    obs_bits = community$bits_raw,
    n_sites = N,
    n_species = S,
    null_paths = draw_paths,
    is_trait_shuffle = is_ts,
    traits_raw = tr_raw,
    traits_std = tr_std,
    dist_mat = d_mat,
    area_vec = area_vec,
    edge_tips_0b = edge_tips_0b,
    edge_len = edge_len,
    do_cwm = do_cwm,
    do_fdis = do_fdis,
    do_raoq = do_raoq,
    do_fd = do_fd,
    do_fe = do_fe,
    n_rand = n_rand,
    seed = as.integer(seed),
    exact_two_pass = exact_two_pass
  )

  cols <- list()
  for (mc in intersect(c("FDis", "RaoQ", "FD", "FE"), metrics)) {
    sub <- raw[[mc]]
    if (is.null(sub)) {
      next
    }
    cols[[mc]] <- sub$obs
    cols[[paste0(mc, "_null_mean")]] <- sub$null_mean
    cols[[paste0(mc, "_null_sd")]] <- sub$null_sd
    cols[[paste0("SES_", mc)]] <- sub$ses
    cols[[paste0("p_", mc)]] <- sub$p_two_tailed
    cols[[paste0("n_valid_", mc)]] <- sub$n_valid
  }
  df <- if (length(cols) > 0L) {
    as.data.frame(cols, stringsAsFactors = FALSE)
  } else {
    data.frame(row.names = seq_len(N))
  }

  cwm_out <- NULL
  if (do_cwm && !is.null(raw$CWM)) {
    cwm_cols <- list()
    for (t in seq_along(num_cols)) {
      tn <- num_cols[t]
      sub <- raw$CWM[[t]]
      cwm_cols[[paste0("CWM_", tn)]] <- sub$obs
      cwm_cols[[paste0("CWM_", tn, "_null_mean")]] <- sub$null_mean
      cwm_cols[[paste0("CWM_", tn, "_null_sd")]] <- sub$null_sd
      cwm_cols[[paste0("SES_CWM_", tn)]] <- sub$ses
      cwm_cols[[paste0("p_CWM_", tn)]] <- sub$p_two_tailed
      cwm_cols[[paste0("n_valid_CWM_", tn)]] <- sub$n_valid
    }
    cwm_out <- as.data.frame(cwm_cols, stringsAsFactors = FALSE)
  }

  r_out <- NULL
  if (isTRUE(as_raster) && !is.null(parsed$grid_meta) && ncol(df) > 0L) {
    r_out <- biodiv_to_raster(df, parsed$grid_meta)
  }

  out <- structure(
    list(
      metrics = df,
      cwm = cwm_out,
      trait_tree = tr_tree,
      raster = r_out,
      metadata = list(
        metrics = metrics,
        null_model = null_model,
        n_rand = n_rand,
        n_sites = N,
        n_species = S,
        dist_method = dist_method,
        scale_traits = isTRUE(scale_traits),
        seed = as.integer(seed),
        exact_two_pass = exact_two_pass || is_ts
      )
    ),
    class = "biodiv_ses_functional"
  )
  .fb_attach_meta(
    out,
    function_name = "biodiv_ses_functional",
    null_model = null_model,
    n_rand = n_rand,
    n_threads = nt,
    seed = as.integer(seed),
    parity_ref = "Laliberte & Legendre (2010) / Petchey & Gaston (2002)",
    extra = list(metrics = metrics, dist_method = dist_method)
  )
}

#' @export
print.biodiv_ses_functional <- function(x, ...) {
  m <- x$metadata
  cat(sprintf(
    "<biodiv_ses_functional> %d sites x %d species | null='%s' (n_rand=%d)\n",
    m$n_sites,
    m$n_species,
    m$null_model,
    m$n_rand
  ))
  for (mc in intersect(c("FDis", "RaoQ", "FD", "FE"), m$metrics)) {
    sc <- paste0("SES_", mc)
    pc <- paste0("p_", mc)
    if (sc %in% names(x$metrics)) {
      sv <- x$metrics[[sc]]
      pv <- x$metrics[[pc]]
      cat(sprintf(
        "  %-4s: median SES=%+.2f | sig(p<0.05)=%d\n",
        mc,
        stats::median(sv, na.rm = TRUE),
        sum(is.finite(pv) & pv < 0.05)
      ))
    }
  }
  invisible(x)
}
