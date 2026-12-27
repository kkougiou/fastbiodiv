#' C++17 OpenMP Probabilistic Phylogenetic Alpha Diversity (`SR_prob`, `WE_prob`, `PD_prob`, `PE_prob`, `CD_prob`, `CE_prob`, `RPD_prob`, `RPE_prob`)
#'
#' Computes continuous `[0, 1]` suitability-based taxonomic and phylogenetic
#' alpha diversity and endemism in compiled C++17 + OpenMP via a numerically
#' stable `log1p`/`expm1` postorder tree sweep. Automated tests compare the observed
#' `TD`, `TE`, `PD`, `PE` and `CE` values with `phylospatial` at a tolerance
#' of `1e-12`. Results are bit-identical with one and eight threads.
#' Reduces identically to binary [biodiv_alpha()] on `{0, 1}` data when
#' `proportional_pd = FALSE` and `empty_cells = "zero"`.
#'
#' @param x Either a multi-layer `terra::SpatRaster` of continuous `[0, 1]`
#'   species suitability layers or a numeric matrix / `data.frame`
#'   (`n_cells x n_species`) with species names as column/layer names.
#' @param tree Optional rooted `ape::phylo` phylogeny covering all species in
#'   `x` (with non-negative branch lengths).
#' @param clade_rule Clade occurrence probability aggregation rule:
#'   `"prob_union"` (default, exact `phylospatial` rule
#'   \eqn{P(e \text{ in } i) = 1 - \prod_{s \in \text{desc}(e)} (1 - p_{is})})
#'   or `"max"` (\eqn{\max_{s \in \text{desc}(e)} p_{is}}).
#' @param cell_area_km2 Optional cell-area weights (`NULL` = uniform `1.0` per
#'   cell following `phylospatial` conventions, `TRUE` = raster cell area in \eqn{\text{km}^2},
#'   or a numeric vector of length `n_valid_cells`).
#' @param proportional_pd Logical; if `TRUE`, normalizes branch lengths by total
#'   tree length \eqn{\sum L_e} (matching `phylospatial::phylospatial()` default
#'   scaling of `PD` and `PE`; default `FALSE`).
#' @param ratio_scale Convention for `RPD_prob` and `RPE_prob`:
#'   `"phylospatial"` (default; `PD / CD` and `PE / CE`, following the
#'   `phylospatial` ratio convention) or `"canaper"` (equal-mean-length
#'   comparison-tree ratios `PD / PD_alt` and `PE / PE_alt`).
#' @param na_action Handling of rows with partial `NA` values across species:
#'   `"propagate"` (default; local complete-row policy where any cell with one
#'   or more `NA` species values is masked to `NA` across all metrics, distinct
#'   from `phylospatial`'s retention of partially missing rows for `TD` with
#'   `na.rm = TRUE`) or `"zero"` (treat missing species values within otherwise
#'   valid rows as `0`). Negative, `> 1`, or infinite values always raise an
#'   error. Numeric comparisons against `phylospatial` require matched retained
#'   taxa (`biodiv_alpha_prob()` does not trim zero-occurrence tips prior to
#'   scaling), cell weights, branch-length scaling (`proportional_pd`),
#'   empty-cell handling, and complete-row missingness.
#' @param empty_cells Handling of valid all-zero rows (`SR_prob == 0`):
#'   `"zero"` (default; returns `0` for `SR`/`WE`/`PD`/`PE`/`CD`/`CE` and `NA`
#'   for `RPD`/`RPE`, matching binary [biodiv_alpha()]) or `"na"` (returns `NA`
#'   across all metrics, following the `phylospatial` convention row expansion).
#' @param as_raster Logical; if `TRUE` and `x` is a `SpatRaster`, attaches a
#'   multi-layer `SpatRaster` in `$raster` (automatically `TRUE` when
#'   `filename` is supplied).
#' @param chunk_rows Optional positive integer number of raster rows per chunk
#'   for bounded-memory two-pass streaming when `x` is a `SpatRaster`. Pass 1
#'   accumulates exact global species and clade effective ranges across row
#'   blocks; Pass 2 evaluates all metrics using those exact global denominators
#'   (matching in-memory results to `<= 1e-12`). Defaults to `256L` whenever
#'   `filename` is non-`NULL`.
#' @param filename Optional output raster file path (e.g. `.tif`) for
#'   bounded-memory disk-streaming via `terra::writeStart()` when `x` is a
#'   `SpatRaster`. Pass `wopt = list(datatype = "FLT8S")` if double-precision
#'   GeoTIFF output is required (default `terra` GeoTIFF datatype is `FLT4S`).
#' @param overwrite Logical; passed to `terra::writeStart()` when `filename` is
#'   supplied (default `FALSE`).
#' @param wopt Optional list of write options passed to `terra::writeStart()`.
#' @param return_metrics Logical; whether to materialize the cell-level
#'   `$metrics` `data.frame` in RAM during chunked streaming. Defaults to
#'   `is.null(filename)` so disk-streamed runs remain strictly memory-bounded.
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @details
#' **Ecological and probability semantics:** Values in `[0, 1]` derived from
#' presence-pseudo-absence or presence-background species distribution models
#' represent relative habitat suitability instead of calibrated absolute
#' occurrence probabilities unless explicitly calibrated against prevalence or
#' presence-absence data. Under `clade_rule = "prob_union"`, clade-level
#' probabilities \eqn{1 - \prod_{s \in \text{desc}(e)} (1 - p_{is})} assume
#' conditional independence among descendant species within each grid cell
#' (following `phylospatial`).
#'
#' @return An object of class `"biodiv_alpha_prob"` containing `$metrics`
#'   (`data.frame` over valid cells, or `NULL` when `return_metrics = FALSE`),
#'   `$summary`, optional `$raster`, and `$metadata`.
#' @references
#' Kling, M. M. (2025). phylospatial: An R package for spatial phylogenetic
#' analysis with quantitative community data. *Methods in Ecology and
#' Evolution*, 16(6), 1075-1083. <https://doi.org/10.1111/2041-210X.70056>.
#'
#' Kling, M. M., Mishler, B. D., Thornhill, A. H., Baldwin, B. G. & Ackerly,
#' D. D. (2019). Facets of phylodiversity: evolutionary diversification,
#' divergence and survival as conservation targets. *Philosophical Transactions
#' of the Royal Society B: Biological Sciences*, 374(1763), 20170397.
#' <https://doi.org/10.1098/rstb.2017.0397>.
#'
#' Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity.
#' *Biological Conservation*, 61(1), 1-10.
#' <https://doi.org/10.1016/0006-3207(92)91201-3>.
#'
#' Rosauer, D., Laffan, S. W., Crisp, M. D., Donnellan, S. C. & Cook, L. G.
#' (2009). Phylogenetic endemism: a new approach for identifying geographical
#' concentrations of evolutionary history. *Molecular Ecology*, 18(19),
#' 4061-4072. <https://doi.org/10.1111/j.1365-294X.2009.04311.x>.
#'
#' Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan,
#' S. W. & Miller, J. T. (2014). Phylogenetic measures of biodiversity and
#' neo- and paleo-endemism in Australian *Acacia*. *Nature Communications*,
#' 5(1), 4473. <https://doi.org/10.1038/ncomms5473>.
#' @export
biodiv_alpha_prob <- function(
  x,
  tree = NULL,
  clade_rule = c("prob_union", "max"),
  cell_area_km2 = NULL,
  proportional_pd = FALSE,
  ratio_scale = c("phylospatial", "canaper"),
  na_action = c("propagate", "zero"),
  empty_cells = c("zero", "na"),
  as_raster = FALSE,
  chunk_rows = NULL,
  filename = NULL,
  overwrite = FALSE,
  wopt = list(),
  return_metrics = is.null(filename),
  n_threads = 1L
) {
  clade_rule <- match.arg(clade_rule)
  ratio_scale <- match.arg(ratio_scale)
  na_action <- match.arg(na_action)
  empty_cells <- match.arg(empty_cells)
  is_rast <- inherits(x, "SpatRaster")
  write_to_disk <- !is.null(filename) && nzchar(filename)
  if (write_to_disk && !is_rast) {
    stop("`filename` streaming requires `x` to be a `terra::SpatRaster`.", call. = FALSE)
  }
  if (!is.null(chunk_rows)) {
    if (
      !is.numeric(chunk_rows) ||
        length(chunk_rows) != 1L ||
        !is.finite(chunk_rows) ||
        chunk_rows < 1
    ) {
      stop("`chunk_rows` must be a single positive integer.", call. = FALSE)
    }
    chunk_rows <- as.integer(chunk_rows)
  }
  use_stream <- is_rast && (!is.null(chunk_rows) || write_to_disk)
  if (use_stream && is.null(chunk_rows)) {
    chunk_rows <- 256L
  }

  r_tmpl <- NULL
  valid_cells <- NULL
  has_tree <- !is.null(tree)
  nt <- .fb_resolve_threads(n_threads)
  n_threads <- nt
  c_rule_code <- if (clade_rule == "prob_union") 0L else 1L
  r_scale_code <- if (ratio_scale == "phylospatial") 0L else 1L
  e_as_na <- identical(empty_cells, "na")

  if (use_stream) {
    r_tmpl <- x[[1L]]
    sp_names <- names(x)
    n_sp <- terra::nlyr(x)
    .fb_check_taxa(sp_names, n_sp)
    nr <- terra::nrow(r_tmpl)
    nc <- terra::ncol(r_tmpl)
    chunk_rows <- min(nr, max(1L, chunk_rows))

    tb <- NULL
    if (has_tree) {
      miss_sp <- setdiff(sp_names, tree$tip.label)
      if (length(miss_sp) > 0L) {
        stop(
          sprintf(
            "Species in `x` not found in `tree$tip.label`: %s",
            paste(utils::head(miss_sp, 5L), collapse = ", ")
          ),
          call. = FALSE
        )
      }
      tb <- .fb_prepare_tree_bits(tree, sp_names)
    }

    # Resolve per-chunk cell areas cleanly without loading full species stack
    area_mode <- "uniform"
    area_scalar <- 1.0
    r_area <- NULL
    area_vec_user <- NULL
    if (is.null(cell_area_km2)) {
      area_mode <- "uniform"
      area_scalar <- 1.0
    } else if (isTRUE(cell_area_km2)) {
      gm_p <- .fb_grid_metrics(r_tmpl, compute_area = FALSE, context = "SpatRaster `x`")
      if (gm_p$is_lonlat) {
        area_mode <- "raster"
        r_area <- terra::cellSize(r_tmpl, unit = "km")
      } else {
        area_mode <- "uniform"
        area_scalar <- (gm_p$dx_row_m[1L] * gm_p$dy_m) / 1e6
      }
    } else if (length(cell_area_km2) == 1L) {
      area_mode <- "uniform"
      area_scalar <- as.numeric(cell_area_km2)
      if (!is.finite(area_scalar) || area_scalar <= 0) {
        stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
      }
    } else {
      area_mode <- "vector"
      area_vec_user <- as.numeric(cell_area_km2)
      if (any(!is.finite(area_vec_user) | area_vec_user <= 0)) {
        stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
      }
    }

    row_starts <- seq.int(1L, nr, by = chunk_rows)
    terra::readStart(x)
    on.exit(try(terra::readStop(x), silent = TRUE), add = TRUE)
    if (!is.null(r_area)) {
      terra::readStart(r_area)
      on.exit(try(terra::readStop(r_area), silent = TRUE), add = TRUE)
    }

    # Pass 1: validate [0,1], count valid cells, accumulate global species & clade ranges
    sp_range_tot <- numeric(n_sp)
    cl_range_tot <- if (has_tree) numeric(length(tb$edge_len)) else numeric(0)
    n_valid_tot <- 0L
    vc_list <- if (isTRUE(return_metrics) || isTRUE(as_raster)) {
      vector("list", length(row_starts))
    } else {
      NULL
    }
    vc_cursor <- 0L

    for (bi in seq_along(row_starts)) {
      r0 <- row_starts[bi]
      n_blk <- min(chunk_rows, nr - r0 + 1L)
      vals <- terra::readValues(x, row = r0, nrows = n_blk, mat = TRUE)
      storage.mode(vals) <- "double"
      has_any <- rowSums(!is.na(vals)) > 0L
      loc_idx <- which(has_any)
      n_loc <- length(loc_idx)
      if (n_loc == 0L) {
        next
      }

      M_blk <- vals[loc_idx, , drop = FALSE]
      non_na <- !is.na(M_blk)
      if (any(is.infinite(M_blk[non_na]))) {
        stop("`x` contains infinite values; probabilities must be finite in [0, 1].", call. = FALSE)
      }
      if (any(M_blk[non_na] < 0.0 | M_blk[non_na] > 1.0)) {
        stop(
          "`x` contains values outside [0, 1]; supply valid occurrence probabilities.",
          call. = FALSE
        )
      }

      if (na_action == "propagate") {
        rv_blk <- rowSums(is.na(M_blk)) == 0L
      } else {
        rv_blk <- rep(TRUE, n_loc)
        M_blk[is.na(M_blk)] <- 0.0
      }

      if (area_mode == "uniform") {
        av_blk <- rep(area_scalar, n_loc)
      } else if (area_mode == "raster") {
        av_all <- as.numeric(terra::readValues(r_area, row = r0, nrows = n_blk, mat = FALSE))
        av_blk <- av_all[loc_idx]
      } else {
        if (vc_cursor + n_loc > length(area_vec_user)) {
          stop("`cell_area_km2` length must match valid cells.", call. = FALSE)
        }
        av_blk <- area_vec_user[(vc_cursor + 1L):(vc_cursor + n_loc)]
      }

      p1 <- alpha_prob_pass1_chunk_cpp(
        prob_mat = M_blk,
        area_v = av_blk,
        row_valid_mask = rv_blk,
        has_tree = has_tree,
        tip_to_sp0 = if (has_tree) tb$tip_to_sp0 else integer(0),
        po_parent0 = if (has_tree) tb$po_parent0 else integer(0),
        po_child0 = if (has_tree) tb$po_child0 else integer(0),
        edge_child0 = if (has_tree) tb$edge_child0 else integer(0),
        n_nodes = if (has_tree) tb$n_nodes else 0L,
        n_edges = if (has_tree) length(tb$edge_len) else 0L,
        clade_rule = c_rule_code,
        n_threads = nt
      )
      sp_range_tot <- sp_range_tot + p1$sp_range
      if (has_tree) {
        cl_range_tot <- cl_range_tot + p1$cl_range
      }

      n_valid_tot <- n_valid_tot + n_loc
      vc_cursor <- vc_cursor + n_loc
      if (!is.null(vc_list)) {
        cell_base <- (r0 - 1L) * nc
        vc_list[[bi]] <- cell_base + loc_idx
      }
    }

    if (n_valid_tot == 0L) {
      stop("No valid cells found in `x`.", call. = FALSE)
    }
    if (area_mode == "vector" && vc_cursor != length(area_vec_user)) {
      stop("`cell_area_km2` length must match valid cells.", call. = FALSE)
    }

    metric_names <- if (has_tree) {
      c("SR_prob", "WE_prob", "PD_prob", "PE_prob", "CD_prob", "CE_prob", "RPD_prob", "RPE_prob")
    } else {
      c("SR_prob", "WE_prob")
    }
    n_met <- length(metric_names)

    out_r <- NULL
    write_open <- FALSE
    if (write_to_disk) {
      out_r <- terra::rast(r_tmpl, nlyrs = n_met)
      names(out_r) <- metric_names
      terra::writeStart(out_r, filename = filename, overwrite = overwrite, wopt = wopt)
      write_open <- TRUE
      on.exit(if (write_open) try(terra::writeStop(out_r), silent = TRUE), add = TRUE)
    }

    # Streaming summary accumulators (plus optional in-memory metrics collector)
    s_n <- numeric(n_met)
    s_sum <- numeric(n_met)
    s_max <- rep(-Inf, n_met)
    met_chunks <- if (isTRUE(return_metrics) || (isTRUE(as_raster) && !write_to_disk)) {
      vector("list", length(row_starts))
    } else {
      NULL
    }

    # Pass 2: compute exact metrics chunk-by-chunk using exact Pass-1 global denominators
    for (bi in seq_along(row_starts)) {
      r0 <- row_starts[bi]
      n_blk <- min(chunk_rows, nr - r0 + 1L)
      n_blk_cells <- n_blk * nc
      vals <- terra::readValues(x, row = r0, nrows = n_blk, mat = TRUE)
      storage.mode(vals) <- "double"
      has_any <- rowSums(!is.na(vals)) > 0L
      loc_idx <- which(has_any)
      n_loc <- length(loc_idx)

      blk_out <- if (write_to_disk) matrix(NA_real_, nrow = n_blk_cells, ncol = n_met) else NULL
      if (n_loc > 0L) {
        M_blk <- vals[loc_idx, , drop = FALSE]
        if (na_action == "propagate") {
          rv_blk <- rowSums(is.na(M_blk)) == 0L
        } else {
          rv_blk <- rep(TRUE, n_loc)
          M_blk[is.na(M_blk)] <- 0.0
        }

        p2 <- alpha_prob_pass2_chunk_cpp(
          prob_mat = M_blk,
          row_valid_mask = rv_blk,
          sp_range_global = sp_range_tot,
          cl_range_global = cl_range_tot,
          has_tree = has_tree,
          tip_to_sp0 = if (has_tree) tb$tip_to_sp0 else integer(0),
          po_parent0 = if (has_tree) tb$po_parent0 else integer(0),
          po_child0 = if (has_tree) tb$po_child0 else integer(0),
          edge_child0 = if (has_tree) tb$edge_child0 else integer(0),
          n_nodes = if (has_tree) tb$n_nodes else 0L,
          edge_len = if (has_tree) tb$edge_len else numeric(0),
          clade_rule = c_rule_code,
          proportional_pd = isTRUE(proportional_pd),
          ratio_scale_code = r_scale_code,
          empty_as_na = e_as_na,
          n_threads = nt
        )

        for (mi in seq_len(n_met)) {
          mv <- p2[[metric_names[mi]]]
          ok_m <- is.finite(mv)
          if (any(ok_m)) {
            mv_ok <- mv[ok_m]
            s_n[mi] <- s_n[mi] + length(mv_ok)
            s_sum[mi] <- s_sum[mi] + sum(mv_ok)
            mx_b <- max(mv_ok)
            if (mx_b > s_max[mi]) s_max[mi] <- mx_b
          }
          if (write_to_disk) blk_out[loc_idx, mi] <- mv
        }

        if (!is.null(met_chunks)) {
          met_chunks[[bi]] <- as.data.frame(p2, stringsAsFactors = FALSE)
        }
      }

      if (write_to_disk) {
        terra::writeValues(out_r, blk_out, start = r0, nrows = n_blk)
      }
    }

    if (write_to_disk) {
      terra::writeStop(out_r)
      write_open <- FALSE
      out_r <- terra::rast(filename)
    }

    df <- NULL
    if (!is.null(met_chunks)) {
      non_empty <- !vapply(met_chunks, is.null, logical(1))
      df <- do.call(rbind, met_chunks[non_empty])
      rownames(df) <- NULL
    }
    if (!is.null(vc_list)) {
      valid_cells <- unlist(vc_list, use.names = FALSE)
    }

    if (!write_to_disk && isTRUE(as_raster) && !is.null(df)) {
      nc_tot <- terra::ncell(r_tmpl)
      lyrs <- lapply(metric_names, function(nm) {
        v <- rep(NA_real_, nc_tot)
        v[valid_cells] <- df[[nm]]
        r <- terra::rast(r_tmpl)
        terra::values(r) <- v
        names(r) <- nm
        r
      })
      out_r <- terra::rast(lyrs)
    }

    sum_df <- data.frame(
      metric = metric_names,
      median = if (!is.null(df)) {
        vapply(
          df,
          function(z) if (any(is.finite(z))) stats::median(z, na.rm = TRUE) else NA_real_,
          numeric(1)
        )
      } else {
        rep(NA_real_, n_met)
      },
      mean = ifelse(s_n > 0, s_sum / s_n, NA_real_),
      max = ifelse(s_n > 0, s_max, NA_real_),
      stringsAsFactors = FALSE,
      row.names = NULL
    )

    if (!isTRUE(return_metrics)) {
      df <- NULL
    }

    return(.fb_attach_meta(
      structure(
        list(
          metrics = df,
          summary = sum_df,
          raster = out_r,
          metadata = list(
            n_cells = n_valid_tot,
            n_species = n_sp,
            has_tree = has_tree,
            clade_rule = clade_rule,
            proportional_pd = isTRUE(proportional_pd),
            ratio_scale = ratio_scale,
            na_action = na_action,
            empty_cells = empty_cells,
            valid_cells = valid_cells,
            streamed = TRUE,
            chunk_rows = chunk_rows,
            filename = if (write_to_disk) {
              normalizePath(filename, winslash = "/", mustWork = FALSE)
            } else {
              NULL
            }
          )
        ),
        class = "biodiv_alpha_prob"
      ),
      function_name = "biodiv_alpha_prob",
      multi_tree = FALSE,
      n_trees = if (has_tree) 1L else 0L,
      n_threads = nt,
      seed = NA_integer_,
      parity_ref = .fb_parity_ver("phylospatial"),
      extra = list(clade_rule = clade_rule, ratio_scale = ratio_scale, streamed = TRUE)
    ))
  }

  if (is_rast) {
    r_tmpl <- x[[1L]]
    sp_names <- names(x)
    M_full <- terra::values(x, mat = TRUE)
    storage.mode(M_full) <- "double"
    has_any <- rowSums(!is.na(M_full)) > 0L
    valid_cells <- which(has_any)
    if (length(valid_cells) == 0L) {
      stop("No valid cells found in `x`.", call. = FALSE)
    }
    M <- M_full[valid_cells, , drop = FALSE]
  } else if (is.matrix(x) || is.data.frame(x)) {
    M <- as.matrix(x)
    storage.mode(M) <- "double"
    sp_names <- colnames(M)
    if (is.null(sp_names)) sp_names <- paste0("sp_", seq_len(ncol(M)))
  } else {
    stop("`x` must be a `terra::SpatRaster`, numeric matrix, or data.frame.", call. = FALSE)
  }

  .fb_check_taxa(sp_names, ncol(M))
  # Strictly reject non-probability values (Inf, < 0, > 1) instead of silently altering them
  non_na <- !is.na(M)
  if (any(is.infinite(M[non_na]))) {
    stop("`x` contains infinite values; probabilities must be finite in [0, 1].", call. = FALSE)
  }
  if (any(M[non_na] < 0.0 | M[non_na] > 1.0)) {
    stop(
      "`x` contains values outside [0, 1]; supply valid occurrence probabilities.",
      call. = FALSE
    )
  }

  n_cells <- nrow(M)
  n_sp <- ncol(M)
  if (na_action == "propagate") {
    row_valid <- rowSums(is.na(M)) == 0L
  } else {
    row_valid <- rep(TRUE, n_cells)
    M[is.na(M)] <- 0.0
  }

  area_v <- if (is.null(cell_area_km2)) {
    rep(1.0, n_cells)
  } else if (isTRUE(cell_area_km2) && is_rast) {
    .fb_grid_metrics(
      r_tmpl,
      valid_cells = valid_cells,
      context = "SpatRaster `x`",
      compute_area = TRUE
    )$area_km2
  } else if (length(cell_area_km2) == 1L) {
    rep(as.numeric(cell_area_km2), n_cells)
  } else {
    if (length(cell_area_km2) != n_cells) {
      stop("`cell_area_km2` length must match valid cells.", call. = FALSE)
    }
    as.numeric(cell_area_km2)
  }
  if (any(!is.finite(area_v) | area_v <= 0)) {
    stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
  }

  has_tree <- !is.null(tree)
  if (has_tree) {
    # Match biodiv_alpha(): retain full species set (do NOT silently drop absent tips or unmatched species!)
    miss_sp <- setdiff(sp_names, tree$tip.label)
    if (length(miss_sp) > 0L) {
      stop(
        sprintf(
          "Species in `x` not found in `tree$tip.label`: %s",
          paste(utils::head(miss_sp, 5L), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    tb <- .fb_prepare_tree_bits(tree, sp_names)
    res <- alpha_prob_cpp(
      prob_mat = M,
      area_v = area_v,
      row_valid_mask = row_valid,
      has_tree = TRUE,
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len = tb$edge_len,
      clade_rule = if (clade_rule == "prob_union") 0L else 1L,
      proportional_pd = isTRUE(proportional_pd),
      ratio_scale_code = if (ratio_scale == "phylospatial") 0L else 1L,
      empty_as_na = identical(empty_cells, "na"),
      n_threads = max(1L, as.integer(n_threads))
    )
  } else {
    res <- alpha_prob_cpp(
      prob_mat = M,
      area_v = area_v,
      row_valid_mask = row_valid,
      has_tree = FALSE,
      tip_to_sp0 = integer(0),
      po_parent0 = integer(0),
      po_child0 = integer(0),
      edge_child0 = integer(0),
      n_nodes = 0L,
      edge_len = numeric(0),
      clade_rule = if (clade_rule == "prob_union") 0L else 1L,
      proportional_pd = isTRUE(proportional_pd),
      ratio_scale_code = if (ratio_scale == "phylospatial") 0L else 1L,
      empty_as_na = identical(empty_cells, "na"),
      n_threads = max(1L, as.integer(n_threads))
    )
  }

  df <- as.data.frame(res, stringsAsFactors = FALSE)
  sum_df <- data.frame(
    metric = names(df),
    median = vapply(
      df,
      function(z) if (any(is.finite(z))) stats::median(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    mean = vapply(
      df,
      function(z) if (any(is.finite(z))) mean(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    max = vapply(
      df,
      function(z) if (any(is.finite(z))) max(z, na.rm = TRUE) else NA_real_,
      numeric(1)
    ),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  r_out <- NULL
  if (isTRUE(as_raster) && is_rast) {
    nc_tot <- terra::ncell(r_tmpl)
    lyrs <- lapply(names(df), function(nm) {
      v <- rep(NA_real_, nc_tot)
      v[valid_cells] <- df[[nm]]
      r <- terra::rast(r_tmpl)
      terra::values(r) <- v
      names(r) <- nm
      r
    })
    r_out <- terra::rast(lyrs)
  }

  .fb_attach_meta(
    structure(
      list(
        metrics = df,
        summary = sum_df,
        raster = r_out,
        metadata = list(
          n_cells = n_cells,
          n_species = n_sp,
          has_tree = has_tree,
          clade_rule = clade_rule,
          proportional_pd = isTRUE(proportional_pd),
          ratio_scale = ratio_scale,
          na_action = na_action,
          empty_cells = empty_cells,
          valid_cells = valid_cells
        )
      ),
      class = "biodiv_alpha_prob"
    ),
    function_name = "biodiv_alpha_prob",
    multi_tree = FALSE,
    n_trees = if (has_tree) 1L else 0L,
    n_threads = nt,
    seed = NA_integer_,
    parity_ref = .fb_parity_ver("phylospatial"),
    extra = list(clade_rule = clade_rule, ratio_scale = ratio_scale, streamed = FALSE)
  )
}

#' @export
print.biodiv_alpha_prob <- function(x, ...) {
  cat(sprintf(
    "<biodiv_alpha_prob> %d cells x %d spp | rule='%s' | ratio='%s' | prop_pd=%s\n",
    x$metadata$n_cells,
    x$metadata$n_species,
    x$metadata$clade_rule,
    x$metadata$ratio_scale,
    isTRUE(x$metadata$proportional_pd)
  ))
  print(x$summary, row.names = FALSE)
  invisible(x)
}

#' C++17 OpenMP Probabilistic Quantize-Curveball CANAPE
#'
#' Performs Categorical Analysis of Neo- and Paleo-Endemism directly on
#' continuous `[0, 1]` species suitability surfaces using a dequantized
#' multiset Curveball + reversible multistratum directed-cycle null model in
#' compiled C++17 + OpenMP. Preserves exact per-cell and per-species stratum
#' histograms, evaluates observed and null statistics on the exact same
#' continuous scale (matching `nullcat::quantize`), enforces Mishler et al.
#' (2014) & `canaper` classification precedence (Neo/Paleo override Super),
#' reduces in distribution to binary [biodiv_canape()] on `{0, 1}` inputs, and
#' guarantees `1T == 8T` bit-determinism across parallel chains.
#'
#' @param x Multi-layer `terra::SpatRaster` of continuous `[0, 1]` suitability
#'   or numeric matrix (`n_cells x n_species`).
#' @param tree Rooted `ape::phylo` phylogeny or `ape::multiPhylo` posterior
#'   distribution of rooted trees with finite non-negative branch lengths.
#' @param clade_rule `"prob_union"` (default) or `"max"`.
#' @param cell_area_km2 Optional cell-area weights (`NULL` = uniform `1.0`).
#'   Supply a positive finite scalar or one positive finite weight per valid
#'   cell in input order. For raster inputs, `TRUE` derives cell areas.
#' @param n_strata Number of **positive empirical-quantile strata** (clamped to
#'   `1..12`, default `5L`) assigned to strictly positive suitability values
#'   (`> 0`), while exact zeros (`== 0`) always occupy a separate structural
#'   zero class (`0`), yielding up to `n_strata + 1` total classes. Distinct
#'   from `nullcat::quantize()` / `phylospatial::ps_rand(fun = "quantize")`,
#'   which default to `n_strata` equal-width bins including zeros (or
#'   `n_strata - 1` positive bins when a separate zero class is enabled).
#' @param dequantize Continuous value mapping during null randomization:
#'   `"cell"` (default; exact continuous values travel with their stratum tokens
#'   by index during trades, sharing the index-preservation convention of
#'   `nullcat::quantize(fixed = "cell")` under `fastbiodiv`'s positive-quantile
#'   binning and multiset/cycle trade kernel) or `"stratum"` (re-draws
#'   continuous values without replacement from each stratum's empirical value
#'   pool per null replicate).
#' @param n_rand Number of null randomizations (default `199L`).
#' @param burnin_trades,thin_trades Number of multiset Curveball + cycle trades
#'   for burn-in and thinning (auto-scaled to `n_occ` when `NULL`).
#' @param n_chains Number of independent parallel Markov chains (default `8L`).
#' @param alpha,alpha_super Mishler et al. (2014) significance levels (default
#'   `0.05` and `0.01`), satisfying `0 < alpha_super <= alpha < 1`.
#' @param as_raster Logical; if `TRUE` and `x` is a `SpatRaster`, attaches a
#'   categorical CANAPE `SpatRaster` (and posterior probability / stability /
#'   entropy / median layers when `tree` is a `multiPhylo`) in `$raster`.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#' @param return_per_tree Logical; when `tree` is an `ape::multiPhylo`, if
#'   `TRUE`, attaches an `n_occ x M` integer matrix of per-tree CANAPE codes in
#'   `$per_tree_codes` (default `FALSE`).
#' @param tree_block Maximum number of trees processed in each `multiPhylo`
#'   pass (default `32L`). `$metadata` records `pass_size_used` and
#'   `n_passes_used`. The pass budget can reduce the block size further.
#' @param site_groups Optional spatial stratification for spatially constrained
#'   tiled block Curveball randomisation (default `NULL` = unconstrained global
#'   Curveball): either an integer/factor stratum vector of length `n_cells`
#'   (matching common memberships when precomputed static IDs from
#'   `phylospatial::ps_tile_groups()` / `nullcat::tile_groups()` are supplied)
#'   OR a named list `list(mode = "random_grid" | "random_hex", cell_size = ..., n_tiles = ...)`
#'   generating a fresh randomly translated, fixed-orientation planar grid or
#'   pointy-top hexagonal tiling per null replicate (requires `SpatRaster`
#'   input; omits random 60-degree rotation and spherical tiling). All binary
#'   and quantised trades (pairwise multiset Curveball, 2-row directed cycles,
#'   and 3-row/2-column swaps) occur strictly within group buckets, preserving
#'   exact per-group stratum multisets with zero cross-group swaps. As a local
#'   API decision, `fastbiodiv` hard-rejects distance-decay swap-weight
#'   matrices (unlike `nullcat`, which deprecates and converts them to groups).
#' @param ram_budget_mb Optional positive finite numeric memory budget in MiB
#'   for multi-tree pass sizing (default `NULL`, auto-sized from available host
#'   RAM clamped to `256`--`4096` MiB). Larger budgets allow more posterior
#'   trees per null pass with bit-identical (`0.0`-ULP) outputs.
#'   The continuous multi-tree engine uses a separate budget of the same size
#'   for per-worker dequantisation arrays, allowing at least one worker.
#'   Metadata reports `dequant_workers_limit`, `dequant_bytes_per_worker`, and
#'   `dequant_workspace_budget_bytes`, including any single-worker minimum.
#'   These figures cover the quantised and decoded matrices and stratum buffers.
#'
#' @details
#' **Posterior-tree (`multiPhylo`) mode & shared randomisations (CRN):** When
#' `tree` is an `ape::multiPhylo`, strict binary `{0, 1}` inputs automatically
#' route through the binary `multiPhylo` bitset kernel, while continuous
#' `[0, 1]` inputs share each quantised multiset Curveball + cycle +
#' 3-row/2-column null draw across all trees (Level-1 common random numbers,
#' CRN) and deduplicate identical rooted clades across trees into a global
#' unique-clade DAG for both `"prob_union"` and `"max"` clade rules. Because
#' all \eqn{M} posterior trees are evaluated against the same `n_rand` null
#' draws, shared Monte Carlo variance of order \eqn{O(1 / n_{\text{rand}})} does
#' not vanish as \eqn{M} grows; by Jensen's inequality, small `n_rand` (such as
#' the default `199L`) can upward-bias convex `class_stability` and downward-bias
#' concave `class_entropy` when phylogenetic uncertainty spans `alpha`. Set
#' `n_rand >= 999L` when estimating multi-tree `class_stability` or
#' `class_entropy`.
#'
#' **Quantised null mixing scope:** Each randomisation combines pairwise
#' multiset Curveball trades, reversible 2-row directed-cycle trades, and
#' symmetric 3-row / 2-column multiset swaps that preserve exact per-cell and
#' per-species discrete stratum histograms instead of exact continuous row
#' sums, making this an approximate quantitative null by construction. On binary
#' inputs (`K = 2`) this reduces to standard ergodic Curveball; for
#' `n_strata > 2` the 3-row / 2-column moves can escape some Latin-square
#' configurations (such as 3-bin cycles), though universal irreducibility
#' across arbitrary `K > 2` tables (for example, prime-order `K >= 5` cyclic
#' Latin squares) is not guaranteed.
#'
#' **Ecological, probability, and missingness semantics:** Presence–pseudo-absence
#' suitability scores in `[0, 1]` are not calibrated occurrence probabilities unless
#' explicitly calibrated; `clade_rule = "prob_union"` assumes conditional
#' independence across descendant taxa within each cell. Code `0L` (`"Unoccupied"`)
#' is assigned exclusively to complete rows with zero total suitability across all
#' species. Rows with missing (`NA`) species entries (`row_status = "incomplete"`)
#' or occupied rows when fewer than two occupied cells or species remain
#' (`row_status = "unassessable_insufficient_data"`) retain `NA_integer_` for
#' `code` and `NA` for `class` instead of being mislabelled as `"Unoccupied"`.
#'
#' @return An object of class `"biodiv_canape"` with `$cells` (including
#'   `row_status`), `$summary`, optional `$raster`, and `$metadata`.
#' @references
#' Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan,
#' S. W. & Miller, J. T. (2014). Phylogenetic measures of biodiversity and
#' neo- and paleo-endemism in Australian *Acacia*. *Nature Communications*,
#' 5(1), 4473. <https://doi.org/10.1038/ncomms5473>.
#'
#' Kling, M. M. (2025). phylospatial: An R package for spatial phylogenetic
#' analysis with quantitative community data. *Methods in Ecology and
#' Evolution*, 16(6), 1075-1083. <https://doi.org/10.1111/2041-210X.70056>.
#' (Conceptual reference for quantitative spatial phylogenetics and tiled
#' spatial stratification; `fastbiodiv` uses positive empirical-quantile bins
#' with a separate structural zero and fixed-orientation planar tiling.)
#'
#' Kling, M. M., Mishler, B. D., Thornhill, A. H., Baldwin, B. G. & Ackerly,
#' D. D. (2019). Facets of phylodiversity: evolutionary diversification,
#' divergence and survival as conservation targets. *Philosophical Transactions
#' of the Royal Society B: Biological Sciences*, 374(1763), 20170397.
#' <https://doi.org/10.1098/rstb.2017.0397>.
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary matrices
#' with fixed row and column totals. *Nature Communications*, 5(1), 4114.
#' <https://doi.org/10.1038/ncomms5114>.
#'
#' Nitta, J. H., Laffan, S. W., Mishler, B. D. & Iwasaki, W. (2023). canaper:
#' Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
#' e06638. <https://doi.org/10.1111/ecog.06638>. (R package `canaper`.)
#' @export
biodiv_canape_prob <- function(
  x,
  tree,
  clade_rule = c("prob_union", "max"),
  cell_area_km2 = NULL,
  n_strata = 5L,
  dequantize = c("cell", "stratum"),
  n_rand = 199L,
  burnin_trades = NULL,
  thin_trades = NULL,
  n_chains = 8L,
  alpha = 0.05,
  alpha_super = 0.01,
  as_raster = FALSE,
  seed = 123L,
  n_threads = 1L,
  return_per_tree = FALSE,
  tree_block = 32L,
  site_groups = NULL,
  ram_budget_mb = NULL
) {
  .fb_validate_canape_levels(alpha, alpha_super)
  clade_rule <- match.arg(clade_rule)
  dequantize <- match.arg(dequantize)
  n_threads <- .fb_resolve_threads(n_threads)
  is_multi <- inherits(tree, "multiPhylo")
  mp_opts <- .fb_validate_multiphylo_opts(return_per_tree, tree_block)
  ram_budget_mb_val <- .fb_validate_ram_budget_mb(ram_budget_mb)
  M_trees <- if (is_multi) .fb_validate_multiphylo_basic(tree) else 1L

  n_rand <- max(19L, as.integer(n_rand))
  n_chains <- max(1L, as.integer(n_chains))
  n_strata <- max(1L, min(12L, as.integer(n_strata)))
  class_levels <- c(
    "Unoccupied",
    "Not significant",
    "Neo-endemism",
    "Paleo-endemism",
    "Mixed endemism",
    "Super-endemism"
  )

  is_rast <- inherits(x, "SpatRaster")
  r_tmpl <- NULL
  valid_cells <- NULL
  if (is_rast) {
    r_tmpl <- x[[1L]]
    sp_names <- names(x)
    M_full <- terra::values(x, mat = TRUE)
    storage.mode(M_full) <- "double"
    valid_cells <- which(rowSums(!is.na(M_full)) > 0L)
    M <- M_full[valid_cells, , drop = FALSE]
  } else {
    M <- as.matrix(x)
    storage.mode(M) <- "double"
    sp_names <- colnames(M)
    if (is.null(sp_names)) sp_names <- paste0("sp_", seq_len(ncol(M)))
  }

  .fb_check_taxa(sp_names, ncol(M))
  non_na <- !is.na(M)
  if (any(is.infinite(M[non_na])) || any(M[non_na] < 0.0 | M[non_na] > 1.0)) {
    stop("`x` must contain finite probabilities in [0, 1] (or NA).", call. = FALSE)
  }
  if (is_multi) {
    tip_attr <- attr(tree, "TipLabel")
    for (m in seq_len(M_trees)) {
      tl <- tree[[m]]$tip.label
      if (is.null(tl) && !is.null(tip_attr)) {
        tl <- tip_attr
      }
      miss_sp <- setdiff(sp_names, tl)
      if (length(miss_sp) > 0L) {
        stop(
          sprintf(
            "Species in `x` not found in `tree[[%d]]$tip.label`: %s",
            m,
            paste(utils::head(miss_sp, 5L), collapse = ", ")
          ),
          call. = FALSE
        )
      }
    }
  } else {
    miss_sp <- setdiff(sp_names, tree$tip.label)
    if (length(miss_sp) > 0L) {
      stop(
        sprintf(
          "Species in `x` not found in `tree$tip.label`: %s",
          paste(utils::head(miss_sp, 5L), collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }

  row_complete <- rowSums(is.na(M)) == 0L
  row_incomplete <- !row_complete
  n_cells <- nrow(M)
  raster_area <- isTRUE(cell_area_km2) && is_rast
  if (!raster_area) {
    area_weights <- .fb_canape_area_weights(
      if (isTRUE(cell_area_km2)) 1.0 else cell_area_km2,
      n_cells
    )
  }
  row_sums_comp <- rep(NA_real_, n_cells)
  if (any(row_complete)) {
    row_sums_comp[row_complete] <- rowSums(M[row_complete, , drop = FALSE])
  }
  row_zero_complete <- row_complete & (row_sums_comp == 0.0)
  row_pos_complete <- row_complete & (row_sums_comp > 0.0)

  occ_rows <- which(row_pos_complete)
  n_occ <- length(occ_rows)
  occ_sp <- if (n_occ > 0L) sp_names[colSums(M[occ_rows, , drop = FALSE]) > 0] else character(0)
  n_sp_occ <- length(occ_sp)

  n_unocc <- sum(row_zero_complete)
  n_incomp <- sum(row_incomplete)

  sg <- .fb_prepare_site_groups(
    site_groups = site_groups,
    n_cells = n_cells,
    occ_rows = occ_rows,
    r_tmpl = r_tmpl,
    valid_cells = valid_cells,
    warn_singletons = (n_occ >= 2L && n_sp_occ >= 2L)
  )

  if (n_occ < 2L || n_sp_occ < 2L) {
    code_empty <- rep(NA_integer_, n_cells)
    code_empty[row_zero_complete] <- 0L
    status_empty <- rep("incomplete", n_cells)
    status_empty[row_zero_complete] <- "unoccupied"
    status_empty[row_pos_complete] <- "unassessable_insufficient_data"
    cls_empty <- factor(
      ifelse(is.na(code_empty), NA_character_, class_levels[code_empty + 1L]),
      levels = class_levels
    )
    if (is_multi) {
      p_unocc <- rep(NA_real_, n_cells)
      p_unocc[row_zero_complete] <- 1.0
      p_zero <- rep(NA_real_, n_cells)
      p_zero[row_zero_complete] <- 0.0
      c_stab <- rep(NA_real_, n_cells)
      c_stab[row_zero_complete] <- 1.0
      c_ent <- rep(NA_real_, n_cells)
      c_ent[row_zero_complete] <- 0.0
      df_empty <- data.frame(
        code = code_empty,
        class = cls_empty,
        row_status = status_empty,
        modal_code = code_empty,
        modal_class = cls_empty,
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
      r_empty <- NULL
      if (isTRUE(as_raster) && is_rast) {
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
        nc_tot <- terra::ncell(r_tmpl)
        lyrs <- lapply(r_cols, function(nm) {
          v <- rep(NA_real_, nc_tot)
          v[valid_cells] <- as.numeric(df_empty[[nm]])
          r <- terra::rast(r_tmpl)
          terra::values(r) <- v
          names(r) <- nm
          r
        })
        r_empty <- terra::rast(lyrs)
        terra::set.cats(
          r_empty,
          layer = 1L,
          value = data.frame(id = 0:5, modal_code = class_levels)
        )
      }
      res_e <- list(
        cells = df_empty,
        summary = data.frame(
          code = 0:5,
          class = class_levels,
          n_cells = c(as.integer(n_unocc), rep(0L, 5L)),
          pct_occupied = rep(NA_real_, 6L),
          stringsAsFactors = FALSE
        ),
        raster = r_empty,
        metadata = list(
          n_cells = n_cells,
          n_occ = n_occ,
          n_sp_present = n_sp_occ,
          n_unoccupied = as.integer(n_unocc),
          n_incomplete = as.integer(n_incomp),
          n_unassessable_occupied = as.integer(n_occ),
          n_assessed = 0L,
          n_rand = n_rand,
          probabilistic = TRUE,
          skipped = TRUE,
          multi_tree = TRUE,
          n_trees = as.integer(M_trees),
          n_unique_clades = 0L,
          tree_block = mp_opts$tree_block,
          return_per_tree = mp_opts$return_per_tree,
          skip_reason = if (n_occ < 2L) {
            "fewer_than_2_occupied_cells"
          } else {
            "fewer_than_2_present_species"
          },
          prob_union_independence_assumed = identical(clade_rule, "prob_union"),
          site_groups_mode = sg$mode_label,
          n_site_groups = if (sg$group_mode == 1L) sg$n_site_groups else NA_integer_
        )
      )
      if (mp_opts$return_per_tree) {
        tr_nms <- names(tree)
        if (is.null(tr_nms) || length(tr_nms) != M_trees || any(!nzchar(tr_nms))) {
          tr_nms <- paste0("tree_", seq_len(M_trees))
        }
        ptc <- matrix(NA_integer_, nrow = n_occ, ncol = M_trees)
        colnames(ptc) <- tr_nms
        res_e$per_tree_codes <- ptc
      }
      return(.fb_attach_meta(
        structure(res_e, class = "biodiv_canape"),
        function_name = "biodiv_canape_prob",
        null_model = "quantize_curveball",
        n_rand = n_rand,
        burnin_trades = NA_integer_,
        thin_trades = NA_integer_,
        n_chains = n_chains,
        multi_tree = TRUE,
        n_trees = as.integer(M_trees),
        site_groups_mode = sg$mode_label,
        n_threads = max(1L, as.integer(n_threads)),
        seed = as.integer(seed),
        parity_ref = paste(.fb_parity_ver("phylospatial"), .fb_parity_ver("nullcat"), sep = "; ")
      ))
    }
    df_empty <- data.frame(
      code = code_empty,
      class = cls_empty,
      row_status = status_empty,
      PE_obs = rep(NA_real_, n_cells),
      PE_alt = rep(NA_real_, n_cells),
      RPE = rep(NA_real_, n_cells),
      p_pe_o_hi = rep(NA_real_, n_cells),
      p_pe_a_hi = rep(NA_real_, n_cells),
      p_rpe_hi = rep(NA_real_, n_cells),
      p_rpe_lo = rep(NA_real_, n_cells),
      stringsAsFactors = FALSE
    )
    r_empty <- NULL
    if (isTRUE(as_raster) && is_rast) {
      v_f <- rep(NA_integer_, terra::ncell(r_tmpl))
      v_f[valid_cells] <- code_empty
      r_empty <- terra::rast(r_tmpl)
      terra::values(r_empty) <- v_f
      names(r_empty) <- "CANAPE_prob"
      terra::set.cats(r_empty, layer = 1L, value = data.frame(id = 0:5, CANAPE_prob = class_levels))
    }
    return(.fb_attach_meta(
      structure(
        list(
          cells = df_empty,
          summary = data.frame(
            code = 0:5,
            class = class_levels,
            n_cells = c(as.integer(n_unocc), rep(0L, 5L)),
            pct_occupied = rep(NA_real_, 6L),
            stringsAsFactors = FALSE
          ),
          raster = r_empty,
          metadata = list(
            n_cells = n_cells,
            n_occ = n_occ,
            n_sp_present = n_sp_occ,
            n_unoccupied = as.integer(n_unocc),
            n_incomplete = as.integer(n_incomp),
            n_unassessable_occupied = as.integer(n_occ),
            n_assessed = 0L,
            n_rand = n_rand,
            probabilistic = TRUE,
            skipped = TRUE,
            skip_reason = if (n_occ < 2L) {
              "fewer_than_2_occupied_cells"
            } else {
              "fewer_than_2_present_species"
            },
            prob_union_independence_assumed = identical(clade_rule, "prob_union"),
            site_groups_mode = sg$mode_label,
            n_site_groups = if (sg$group_mode == 1L) sg$n_site_groups else NA_integer_
          )
        ),
        class = "biodiv_canape"
      ),
      function_name = "biodiv_canape_prob",
      null_model = "quantize_curveball",
      n_rand = n_rand,
      burnin_trades = NA_integer_,
      thin_trades = NA_integer_,
      n_chains = n_chains,
      multi_tree = FALSE,
      n_trees = 1L,
      site_groups_mode = sg$mode_label,
      n_threads = max(1L, as.integer(n_threads)),
      seed = as.integer(seed),
      parity_ref = paste(.fb_parity_ver("phylospatial"), .fb_parity_ver("nullcat"), sep = "; ")
    ))
  }

  M_occ <- M[occ_rows, occ_sp, drop = FALSE]

  area_occ <- if (raster_area) {
    area <- .fb_grid_metrics(
      r_tmpl,
      valid_cells = valid_cells[occ_rows],
      context = "SpatRaster `x`",
      compute_area = TRUE
    )$area_km2
    rep_len(.fb_canape_area_weights(area, n_occ), n_occ)
  } else if (length(area_weights) == 1L) {
    rep(area_weights, n_occ)
  } else {
    area_weights[occ_rows]
  }

  b_tr <- if (is.null(burnin_trades)) {
    max(1000L, as.integer(5L * n_occ))
  } else {
    max(0L, as.integer(burnin_trades))
  }
  t_tr <- if (is.null(thin_trades)) {
    max(100L, as.integer(n_occ %/% 2L))
  } else {
    max(1L, as.integer(thin_trades))
  }

  is_strict_bin <- all(M_occ == 0.0 | M_occ == 1.0)

  if (is_multi) {
    mt <- .fb_prepare_multiphylo_trees(tree, occ_sp, keep_phys = FALSE)
    if (is_strict_bin) {
      occ_bits_raw <- pack_matrix_u64_cpp(matrix(
        as.integer(M_occ > 0.5),
        nrow = n_occ,
        ncol = n_sp_occ
      ))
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
        include_rpd = FALSE,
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
    } else {
      cb <- canape_prob_multiphylo_v5_cpp(
        prob_occ = M_occ,
        area_occ = area_occ,
        trees_tip_to_sp0 = mt$tip_to_sp0,
        trees_po_parent0 = mt$po_parent0,
        trees_po_child0 = mt$po_child0,
        trees_edge_child0 = mt$edge_child0,
        trees_n_nodes = mt$n_nodes,
        trees_edge_len_obs = mt$edge_len_obs,
        trees_edge_len_alt = mt$edge_len_alt,
        clade_rule = if (clade_rule == "prob_union") 0L else 1L,
        n_strata = n_strata,
        dequant_mode = if (dequantize == "cell") 0L else 1L,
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
    }

    modal_full <- rep(NA_integer_, n_cells)
    modal_full[row_zero_complete] <- 0L
    modal_full[occ_rows] <- as.integer(cb$modal_code)
    modal_fac <- factor(
      ifelse(is.na(modal_full), NA_character_, class_levels[modal_full + 1L]),
      levels = class_levels
    )
    status_full <- rep("incomplete", n_cells)
    status_full[row_zero_complete] <- "unoccupied"
    status_full[occ_rows] <- "assessed"

    expand_prob_vec <- function(v, zero_fill = NA_real_) {
      out <- rep(NA_real_, n_cells)
      if (!is.na(zero_fill)) {
        out[row_zero_complete] <- zero_fill
      }
      out[occ_rows] <- v
      out
    }

    cells_df <- data.frame(
      code = modal_full,
      class = modal_fac,
      row_status = status_full,
      modal_code = modal_full,
      modal_class = modal_fac,
      P_Unoccupied = expand_prob_vec(cb$P_Unoccupied, zero_fill = 1.0),
      P_NS = expand_prob_vec(cb$P_NS, zero_fill = 0.0),
      P_Neo = expand_prob_vec(cb$P_Neo, zero_fill = 0.0),
      P_Paleo = expand_prob_vec(cb$P_Paleo, zero_fill = 0.0),
      P_Mixed = expand_prob_vec(cb$P_Mixed, zero_fill = 0.0),
      P_Super = expand_prob_vec(cb$P_Super, zero_fill = 0.0),
      class_stability = expand_prob_vec(cb$class_stability, zero_fill = 1.0),
      class_entropy = expand_prob_vec(cb$class_entropy, zero_fill = 0.0),
      PE_obs = expand_prob_vec(cb$PE_obs_q500),
      PE_alt = expand_prob_vec(cb$PE_alt_q500),
      RPE = expand_prob_vec(cb$RPE_q500),
      PE_obs_q025 = expand_prob_vec(cb$PE_obs_q025),
      PE_obs_q500 = expand_prob_vec(cb$PE_obs_q500),
      PE_obs_q975 = expand_prob_vec(cb$PE_obs_q975),
      RPE_q025 = expand_prob_vec(cb$RPE_q025),
      RPE_q500 = expand_prob_vec(cb$RPE_q500),
      RPE_q975 = expand_prob_vec(cb$RPE_q975),
      RPD_q025 = expand_prob_vec(cb$RPD_q025),
      RPD_q500 = expand_prob_vec(cb$RPD_q500),
      RPD_q975 = expand_prob_vec(cb$RPD_q975),
      p_pe_o_hi = expand_prob_vec(cb$p_pe_o_hi),
      p_pe_a_hi = expand_prob_vec(cb$p_pe_a_hi),
      p_rpe_hi = expand_prob_vec(cb$p_rpe_hi),
      p_rpe_lo = expand_prob_vec(cb$p_rpe_lo),
      stringsAsFactors = FALSE
    )

    cnts <- tabulate(modal_full[!is.na(modal_full)] + 1L, nbins = 6L)
    sum_df <- data.frame(
      code = 0:5,
      class = class_levels,
      n_cells = as.integer(cnts),
      pct_occupied = c(NA_real_, 100 * cnts[2:6] / n_occ),
      stringsAsFactors = FALSE
    )

    r_out <- NULL
    if (isTRUE(as_raster) && is_rast) {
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
      nc_tot <- terra::ncell(r_tmpl)
      lyrs <- lapply(r_cols, function(nm) {
        v <- rep(NA_real_, nc_tot)
        v[valid_cells] <- as.numeric(cells_df[[nm]])
        r <- terra::rast(r_tmpl)
        terra::values(r) <- v
        names(r) <- nm
        r
      })
      r_out <- terra::rast(lyrs)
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
        n_unoccupied = as.integer(n_unocc),
        n_incomplete = as.integer(n_incomp),
        n_unassessable_occupied = 0L,
        n_assessed = as.integer(n_occ),
        n_rand = n_rand,
        n_strata = n_strata,
        clade_rule = clade_rule,
        dequantize = dequantize,
        binary_dispatch = is_strict_bin,
        burnin_trades = b_tr,
        thin_trades = t_tr,
        n_chains = n_chains,
        probabilistic = TRUE,
        alpha = alpha,
        alpha_super = alpha_super,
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
        prob_union_independence_assumed = identical(clade_rule, "prob_union"),
        site_groups_mode = sg$mode_label,
        n_site_groups = if (sg$group_mode == 1L) sg$n_site_groups else NA_integer_
      )
    )
    if (!is_strict_bin) {
      res_obj$metadata$dequant_workers_limit <- as.integer(cb$dequant_workers_limit)
      res_obj$metadata$dequant_bytes_per_worker <- as.numeric(cb$dequant_bytes_per_worker)
      res_obj$metadata$dequant_workspace_budget_bytes <- as.numeric(
        cb$dequant_workspace_budget_bytes
      )
    }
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
      function_name = "biodiv_canape_prob",
      null_model = if (is_strict_bin) "curveball" else "quantize_curveball",
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      multi_tree = TRUE,
      n_trees = mt$M,
      site_groups_mode = sg$mode_label,
      n_threads = max(1L, as.integer(n_threads)),
      seed = as.integer(seed),
      parity_ref = paste(.fb_parity_ver("phylospatial"), .fb_parity_ver("nullcat"), sep = "; "),
      extra = list(n_strata = n_strata, clade_rule = clade_rule, dequantize = dequantize)
    ))
  }

  tb <- .fb_prepare_tree_bits(tree, occ_sp)
  elen_obs <- tb$edge_len
  elen_alt <- rep(mean(elen_obs), length(elen_obs))

  # If input is strictly binary {0, 1}, dispatch through binary Curveball!
  if (sg$group_mode > 0L) {
    mp_cb <- if (is_strict_bin) {
      occ_bits_raw <- pack_matrix_u64_cpp(matrix(
        as.integer(M_occ > 0.5),
        nrow = n_occ,
        ncol = n_sp_occ
      ))
      canape_multiphylo_v5_cpp(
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
        include_rpd = FALSE,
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
    } else {
      canape_prob_multiphylo_v5_cpp(
        prob_occ = M_occ,
        area_occ = area_occ,
        trees_tip_to_sp0 = list(tb$tip_to_sp0),
        trees_po_parent0 = list(tb$po_parent0),
        trees_po_child0 = list(tb$po_child0),
        trees_edge_child0 = list(tb$edge_child0),
        trees_n_nodes = as.integer(tb$n_nodes),
        trees_edge_len_obs = list(elen_obs),
        trees_edge_len_alt = list(elen_alt),
        clade_rule = if (clade_rule == "prob_union") 0L else 1L,
        n_strata = n_strata,
        dequant_mode = if (dequantize == "cell") 0L else 1L,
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
    }
    cb <- list(
      PE_obs = mp_cb$PE_obs_q500,
      PE_alt = mp_cb$PE_alt_q500,
      RPE = mp_cb$RPE_q500,
      p_pe_o_hi = mp_cb$p_pe_o_hi,
      p_pe_a_hi = mp_cb$p_pe_a_hi,
      p_rpe_hi = mp_cb$p_rpe_hi,
      p_rpe_lo = mp_cb$p_rpe_lo,
      null_diagnostics = .fb_grouped_null_diagnostics(mp_cb, sg)
    )
  } else if (is_strict_bin) {
    occ_bits_raw <- pack_matrix_u64_cpp(matrix(
      as.integer(M_occ > 0.5),
      nrow = n_occ,
      ncol = n_sp_occ
    ))
    cb <- canape_curveball_v3_cpp(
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
    cb <- canape_prob_quantize_cpp(
      prob_occ = M_occ,
      area_occ = area_occ,
      tip_to_sp0 = tb$tip_to_sp0,
      po_parent0 = tb$po_parent0,
      po_child0 = tb$po_child0,
      edge_child0 = tb$edge_child0,
      n_nodes = tb$n_nodes,
      edge_len_obs = elen_obs,
      edge_len_alt = elen_alt,
      clade_rule = if (clade_rule == "prob_union") 0L else 1L,
      n_strata = n_strata,
      dequant_mode = if (dequantize == "cell") 0L else 1L,
      n_rand = n_rand,
      burnin_trades = b_tr,
      thin_trades = t_tr,
      n_chains = n_chains,
      seed = as.integer(seed),
      n_threads = max(1L, as.integer(n_threads))
    )
  }

  # Exact Mishler et al. (2014) & canaper precedence: Neo/Paleo override Super!
  sig_any <- (cb$p_pe_o_hi <= alpha) | (cb$p_pe_a_hi <= alpha)
  sig_both <- (cb$p_pe_o_hi <= alpha_super) & (cb$p_pe_a_hi <= alpha_super)
  half_a <- alpha / 2.0

  cat_occ <- rep(1L, n_occ)
  cat_occ[sig_any] <- 4L
  cat_occ[sig_both] <- 5L
  cat_occ[sig_any & !is.na(cb$p_rpe_lo) & (cb$p_rpe_lo <= half_a)] <- 2L
  cat_occ[sig_any & !is.na(cb$p_rpe_hi) & (cb$p_rpe_hi <= half_a)] <- 3L

  code_full <- rep(NA_integer_, n_cells)
  code_full[row_zero_complete] <- 0L
  code_full[occ_rows] <- cat_occ
  status_full <- rep("incomplete", n_cells)
  status_full[row_zero_complete] <- "unoccupied"
  status_full[occ_rows] <- "assessed"
  expand_vec <- function(v) {
    out <- rep(NA_real_, n_cells)
    out[occ_rows] <- v
    out
  }

  cells_df <- data.frame(
    code = code_full,
    class = factor(
      ifelse(is.na(code_full), NA_character_, class_levels[code_full + 1L]),
      levels = class_levels
    ),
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

  cnts <- tabulate(code_full[!is.na(code_full)] + 1L, nbins = 6L)
  sum_df <- data.frame(
    code = 0:5,
    class = class_levels,
    n_cells = as.integer(cnts),
    pct_occupied = c(NA_real_, 100 * cnts[2:6] / n_occ),
    stringsAsFactors = FALSE
  )

  r_out <- NULL
  if (isTRUE(as_raster) && is_rast) {
    v_f <- rep(NA_integer_, terra::ncell(r_tmpl))
    v_f[valid_cells] <- code_full
    r_out <- terra::rast(r_tmpl)
    terra::values(r_out) <- v_f
    names(r_out) <- "CANAPE_prob"
    terra::set.cats(r_out, layer = 1L, value = data.frame(id = 0:5, CANAPE_prob = class_levels))
  }

  meta_out <- list(
    n_cells = n_cells,
    n_occ = n_occ,
    n_sp_present = n_sp_occ,
    n_unoccupied = as.integer(n_unocc),
    n_incomplete = as.integer(n_incomp),
    n_unassessable_occupied = 0L,
    n_assessed = as.integer(n_occ),
    n_rand = n_rand,
    n_strata = n_strata,
    clade_rule = clade_rule,
    dequantize = dequantize,
    binary_dispatch = is_strict_bin,
    burnin_trades = b_tr,
    thin_trades = t_tr,
    n_chains = n_chains,
    probabilistic = TRUE,
    alpha = alpha,
    alpha_super = alpha_super,
    seed = as.integer(seed),
    prob_union_independence_assumed = identical(clade_rule, "prob_union"),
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
    function_name = "biodiv_canape_prob",
    null_model = if (is_strict_bin) "curveball" else "quantize_curveball",
    n_rand = n_rand,
    burnin_trades = b_tr,
    thin_trades = t_tr,
    n_chains = n_chains,
    multi_tree = FALSE,
    n_trees = 1L,
    site_groups_mode = sg$mode_label,
    n_threads = max(1L, as.integer(n_threads)),
    seed = as.integer(seed),
    parity_ref = paste(.fb_parity_ver("phylospatial"), .fb_parity_ver("nullcat"), sep = "; "),
    extra = list(n_strata = n_strata, clade_rule = clade_rule, dequantize = dequantize)
  )
}

#' C++17 OpenMP Curveball Markov-Chain Burn-in Convergence Diagnostic
#'
#' Tracks the exact binary agreement similarity (`1 - hamming / (n_occ * n_sp)`)
#' between the observed occupancy matrix and randomized Curveball matrices as a
#' function of cumulative trade count across independent chains. Users should
#' inspect the full similarity trajectory `$curve` (following `canaper::cpr_iter_sim()`),
#' as `$recommended_burnin` uses a sustained plateau as a heuristic.
#' A plateau does not establish stationarity.
#'
#' @param x An `"esm_cube"`, cube directory, `"biodiv_slice"`, `SpatRaster`, or
#'   binary matrix.
#' @param max_trades Maximum cumulative Curveball trades to simulate (default
#'   `NULL` -> `max(5000L, 10L * n_occ)`).
#' @param step_trades Trade interval between similarity checkpoints (default
#'   `NULL` -> `max(100L, as.integer(max_trades %/% 25L))`).
#' @param n_chains Number of independent chains (default `4L`).
#' @param regime,scenario Optional `esm_cube` selectors.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads across chains (default `1L`).
#'
#' @return An object of class `"biodiv_canape_convergence"` with `$curve`,
#'   `$chain_sim`, advisory `$recommended_burnin`, and `$metadata`.
#' @references
#' Nitta, J. H., Laffan, S. W., Mishler, B. D. & Iwasaki, W. (2023). canaper:
#' Categorical analysis of neo- and paleo-endemism in R. *Ecography*, 2023(9),
#' e06638. <https://doi.org/10.1111/ecog.06638>. (`canaper::cpr_iter_sim()`.)
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary matrices
#' with fixed row and column totals. *Nature Communications*, 5(1), 4114.
#' <https://doi.org/10.1038/ncomms5114>.
#' @export
biodiv_canape_convergence <- function(
  x,
  max_trades = NULL,
  step_trades = NULL,
  n_chains = 4L,
  regime = NULL,
  scenario = NULL,
  seed = 123L,
  n_threads = 1L
) {
  n_threads <- .fb_resolve_threads(n_threads)
  sl <- biodiv_as_cube(x, regime = regime, scenario = scenario)
  occ <- .fb_occupied_subset(sl, slice_bits = TRUE, filter_species = TRUE)
  n_occ <- occ$n_occ
  n_sp_occ <- occ$n_sp_occ
  if (n_occ < 2L || n_sp_occ < 2L) {
    stop("Need >= 2 occupied cells and >= 2 present species.", call. = FALSE)
  }

  occ_bits <- occ$occ_bits_raw
  mt <- if (is.null(max_trades)) {
    max(5000L, as.integer(10L * n_occ))
  } else {
    max(10L, as.integer(max_trades))
  }
  st <- if (is.null(step_trades)) {
    max(50L, as.integer(mt %/% 25L))
  } else {
    max(1L, as.integer(step_trades))
  }
  ckpts <- unique(c(0L, seq(st, mt, by = st), mt))

  sim_mat <- canape_convergence_cpp(
    occ_bits_raw = occ_bits,
    n_occ = n_occ,
    n_sp = n_sp_occ,
    checkpoints = as.integer(ckpts),
    n_chains = max(1L, as.integer(n_chains)),
    seed = as.integer(seed),
    n_threads = max(1L, as.integer(n_threads))
  )

  mean_s <- rowMeans(sim_mat)
  sd_s <- if (ncol(sim_mat) > 1L) apply(sim_mat, 1L, stats::sd) else rep(0.0, nrow(sim_mat))
  df <- data.frame(
    trades = as.integer(ckpts),
    mean_sim = mean_s,
    sd_sim = sd_s,
    min_sim = apply(sim_mat, 1L, min),
    max_sim = apply(sim_mat, 1L, max),
    stringsAsFactors = FALSE
  )

  # Sustained relative plateau heuristic: require >= 3 consecutive checkpoints
  # after meaningful mixing (drop >= 50% of total observed drop) where step
  # changes remain <= 2% of total drop (never triggered by a single rejected trade!)
  tot_drop <- max(0.0, mean_s[1L] - min(mean_s))
  rec_b <- NA_integer_
  if (tot_drop > 1e-9 && length(mean_s) >= 5L) {
    diffs <- abs(diff(mean_s))
    rel_tol_step <- 0.02 * tot_drop
    win <- 3L
    for (i in seq_len(length(diffs) - win + 1L)) {
      moved_enough <- (mean_s[1L] - mean_s[i + 1L]) >= 0.50 * tot_drop
      if (moved_enough && all(diffs[i:(i + win - 1L)] <= rel_tol_step)) {
        rec_b <- as.integer(ckpts[i + 1L])
        break
      }
    }
  }
  if (is.na(rec_b)) {
    rec_b <- as.integer(mt)
  }

  structure(
    list(
      curve = df,
      chain_sim = sim_mat,
      recommended_burnin = rec_b,
      metadata = list(
        n_occ = n_occ,
        n_sp_present = n_sp_occ,
        n_chains = as.integer(n_chains),
        max_trades = mt,
        total_similarity_drop = tot_drop
      )
    ),
    class = "biodiv_canape_convergence"
  )
}

#' @export
print.biodiv_canape_convergence <- function(x, ...) {
  cv <- x$curve
  cat(sprintf(
    "<biodiv_canape_convergence> %d occ x %d spp | %d chains | sim: %.4f -> %.4f | advisory_burnin=%d trades\n",
    x$metadata$n_occ,
    x$metadata$n_sp_present,
    x$metadata$n_chains,
    cv$mean_sim[1L],
    cv$mean_sim[nrow(cv)],
    x$recommended_burnin
  ))
  invisible(x)
}
