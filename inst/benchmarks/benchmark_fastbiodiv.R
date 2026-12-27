# ==============================================================================
# Reproducible Multi-Replicate Synthetic Benchmark for `fastbiodiv` (v0.8.0)
# 100% synthetic community assemblages and dated phylogenies.
#
# Benchmark contract (v0.8.0):
# - Symmetric 1-warmup + `n_reps` timed replicates for BOTH peer & `fastbiodiv`.
# - Matched Curveball work budget (495,000 total trades in both `canaper` and
#   `fastbiodiv`).
# - Explicit `work_scope` tagging: `equal_work` where work is strictly matched,
#   `task_output` where upstream peer computes extra unrequested outputs
#   (`phyloregion::phylobeta` returns 3 components vs 1; `landscapemetrics`
#   evaluates classes 0 & 1 vs presence class 1 only).
# - Explicit `SKIPPED` logging if any optional peer package is absent.
# - Optional peer functions are resolved only through `requireNamespace()` and
#   `getExportedValue()`; no peer is added to `DESCRIPTION`.
# - A `.partial` summary and replicate CSV is written after every completed row.
# ==============================================================================

run_fastbiodiv_benchmark <- function(
    out_csv = NULL,
    reps_csv = NULL,
    n_reps_slow = 5L,
    n_reps_fast = 5L,
    seed = 2026L,
    resume_summary = NULL,
    resume_replicates = NULL
) {
  library(fastbiodiv)
  library(terra)
  library(ape)
  set.seed(seed)

  ##============================================================================##
  ## Optional peer resolution and timing safeguards ----
  ##============================================================================##
  peer_export <- function(package, symbol) {
    if (!requireNamespace(package, quietly = TRUE)) return(NULL)
    getExportedValue(package, symbol)
  }

  peer_version <- function(package) {
    if (!requireNamespace(package, quietly = TRUE)) return(NA_character_)
    as.character(utils::packageVersion(package))
  }

  elapsed_seconds <- function(fn) {
    start <- as.numeric(Sys.time())
    value <- fn()
    elapsed <- as.numeric(Sys.time()) - start
    list(value = value, elapsed = as.numeric(elapsed))
  }

  bench_reps <- function(fn, n_reps = 5L, min_rep_sec = 0.04,
                         max_inner = 1000L) {
    warm <- elapsed_seconds(fn)
    if (!is.finite(warm$elapsed) || warm$elapsed < 0) {
      stop("The elapsed-time clock returned an invalid warmup interval.", call. = FALSE)
    }

    # Keep one warmup outside the raw replicate record. A short warmup is
    # batched only to avoid clock quantisation; no zero interval is fabricated.
    k_inner <- 1L
    if (warm$elapsed <= 0) {
      repeat {
        k_inner <- min(max_inner, max(2L, k_inner * 2L))
        calibrated <- elapsed_seconds(function() {
          value <- warm$value
          for (ii in seq_len(k_inner)) value <- fn()
          value
        })
        warm$value <- calibrated$value
        warm$elapsed <- calibrated$elapsed / k_inner
        if (warm$elapsed > 0 || k_inner >= max_inner) break
      }
    }
    if (warm$elapsed <= 0) {
      stop("The elapsed-time clock could not resolve a positive benchmark interval.", call. = FALSE)
    }
    if (warm$elapsed < min_rep_sec) {
      k_inner <- min(max_inner, max(2L, as.integer(ceiling(min_rep_sec / warm$elapsed))))
    }

    # The timing protocol permits three symmetric replicates only when the peer
    # warmup itself exceeds 60 s. The caller uses the returned length for ours.
    n_reps <- if (warm$elapsed > 60) min(as.integer(n_reps), 3L) else as.integer(n_reps)
    times <- numeric(n_reps)
    value <- warm$value
    for (replicate in seq_len(n_reps)) {
      timed <- elapsed_seconds(function() {
        result <- value
        for (ii in seq_len(k_inner)) result <- fn()
        result
      })
      if (!is.finite(timed$elapsed) || timed$elapsed <= 0) {
        stop("A timed benchmark replicate was not strictly positive.", call. = FALSE)
      }
      times[replicate] <- timed$elapsed / k_inner
      value <- timed$value
    }
    list(
      times = times,
      med = stats::median(times),
      iqr = stats::IQR(times),
      k_inner = k_inner,
      warmup_sec = warm$elapsed,
      value = value
    )
  }

  ratio_summary <- function(num_vec, den_vec) {
    ratios <- as.numeric(outer(num_vec, den_vec, `/`))
    c(med = stats::median(ratios),
      q25 = unname(stats::quantile(ratios, 0.25)),
      q75 = unname(stats::quantile(ratios, 0.75)))
  }

  max_abs_difference <- function(left, right) {
    left <- as.numeric(left)
    right <- as.numeric(right)
    if (length(left) != length(right)) return(Inf)
    if (!identical(is.na(left), is.na(right))) return(Inf)
    if (!identical(is.infinite(left), is.infinite(right))) return(Inf)
    inf_idx <- is.infinite(left)
    if (any(inf_idx) && any(sign(left[inf_idx]) != sign(right[inf_idx]))) return(Inf)
    keep <- is.finite(left) & is.finite(right)
    if (!any(keep)) return(0)
    max(abs(left[keep] - right[keep]))
  }

  thread_difference <- function(one_thread, eight_threads) {
    if (!identical(as.numeric(one_thread), as.numeric(eight_threads))) {
      stop("The compared 1T and 8T outputs are not bit-identical.", call. = FALSE)
    }
    max_abs_difference(one_thread, eight_threads)
  }

  # Synthetic 250 x 200 (50,000-cell) landscape x 80 endemic species + ultrametric phylogeny
  H <- 250L; W <- 200L
  n_cells <- H * W
  n_sp <- 80L
  sp_names <- paste0("Sp_", sprintf("%02d", seq_len(n_sp)))
  tree <- ape::rcoal(n_sp, tip.label = sp_names)

  r0 <- rast(nrows = H, ncols = W, xmin = 0, xmax = W * 100, ymin = 0, ymax = H * 100, crs = "EPSG:3035")
  xy <- crds(r0, na.rm = FALSE)
  xn <- (xy[, 1L] - mean(xy[, 1L])) / stats::sd(xy[, 1L])
  yn <- (xy[, 2L] - mean(xy[, 2L])) / stats::sd(xy[, 2L])

  cx <- stats::runif(n_sp, -1.5, 1.5)
  cy <- stats::runif(n_sp, -1.5, 1.5)
  sw <- stats::runif(n_sp, 0.35, 0.90)
  P_50k <- matrix(0, nrow = n_cells, ncol = n_sp, dimnames = list(paste0("c", seq_len(n_cells)), sp_names))
  for (s in seq_len(n_sp)) {
    d2 <- ((xn - cx[s])^2 + (yn - cy[s])^2) / (2 * sw[s]^2)
    P_50k[, s] <- exp(-d2)
  }
  B_50k <- ifelse(P_50k >= 0.40, 1L, 0L)
  storage.mode(B_50k) <- "integer"
  dimnames(B_50k) <- dimnames(P_50k)
  sl_50k <- biodiv_as_cube(B_50k)

  occ_rows <- which(rowSums(B_50k) >= 2L)
  idx_10k <- occ_rows[round(seq(1, length(occ_rows), length.out = 10000L))]
  idx_500 <- occ_rows[round(seq(1, length(occ_rows), length.out = 500L))]
  idx_250 <- occ_rows[round(seq(1, length(occ_rows), length.out = 250L))]

  B_10k <- B_50k[idx_10k, , drop = FALSE]; P_10k <- P_50k[idx_10k, , drop = FALSE]
  keep10k <- which(colSums(B_10k) >= 1L)
  B_10k <- B_10k[, keep10k, drop = FALSE]; P_10k <- P_10k[, keep10k, drop = FALSE]
  tree_10k <- ape::keep.tip(tree, colnames(B_10k))
  B_10k <- B_10k[, tree_10k$tip.label, drop = FALSE]
  P_10k <- P_10k[, tree_10k$tip.label, drop = FALSE]

  B_500 <- B_50k[idx_500, , drop = FALSE]
  keep500 <- which(colSums(B_500) >= 2L)
  B_500 <- B_500[, keep500, drop = FALSE]
  tree_500 <- ape::keep.tip(tree, colnames(B_500))
  B_500 <- B_500[, tree_500$tip.label, drop = FALSE]
  sl_500 <- biodiv_as_cube(B_500)

  B_250 <- B_50k[idx_250, , drop = FALSE]
  keep250 <- which(colSums(B_250) >= 2L)
  B_250 <- B_250[, keep250, drop = FALSE]
  tree_250 <- ape::keep.tip(tree, colnames(B_250))
  B_250 <- B_250[, tree_250$tip.label, drop = FALSE]
  sl_250 <- biodiv_as_cube(B_250)

  ##============================================================================##
  ## Wave 4 peer fixtures ----
  ##============================================================================##
  # The 10k raster is represented twice: a lon-lat copy for phyloraster and a
  # projected copy for epm/Queen-neighbour workflows. Both carry the same
  # cells-by-species values and species order.
  r_10k_lonlat <- rast(
    nrows = 100L, ncols = 100L, xmin = 20, xmax = 21,
    ymin = 37, ymax = 38, crs = "EPSG:4326", nlyrs = ncol(B_10k)
  )
  values(r_10k_lonlat) <- B_10k
  names(r_10k_lonlat) <- colnames(B_10k)

  r_10k_projected <- rast(
    nrows = 100L, ncols = 100L, xmin = 0, xmax = 100000,
    ymin = 0, ymax = 100000, crs = "EPSG:3857", nlyrs = ncol(B_10k)
  )
  values(r_10k_projected) <- B_10k
  names(r_10k_projected) <- colnames(B_10k)

  B_future <- B_10k
  B_future[seq.int(1L, nrow(B_future), by = 13L), 1L] <- 0L
  B_future[seq.int(2L, nrow(B_future), by = 17L), 2L] <- 1L
  r_future_lonlat <- r_10k_lonlat
  values(r_future_lonlat) <- B_future

  r_500_lonlat <- rast(
    nrows = 20L, ncols = 25L, xmin = 20, xmax = 21,
    ymin = 37, ymax = 38, crs = "EPSG:4326", nlyrs = ncol(B_500)
  )
  values(r_500_lonlat) <- B_500
  names(r_500_lonlat) <- colnames(B_500)

  traits_10k <- matrix(
    stats::rnorm(length(tree_10k$tip.label) * 5L),
    nrow = length(tree_10k$tip.label), ncol = 5L,
    dimnames = list(tree_10k$tip.label, paste0("trait", seq_len(5L)))
  )

  full_species <- c(
    tree_10k$tip.label,
    paste0("Extra_", sprintf("%03d", seq_len(420L)))
  )
  full_tree_500 <- ape::rcoal(500L, tip.label = full_species)
  threat_table <- data.frame(
    species = tree_10k$tip.label,
    category = rep(c("LC", "NT", "VU", "EN", "CR"), length.out = length(tree_10k$tip.label)),
    stringsAsFactors = FALSE
  )

  make_epm_grid <- function(grid, community, traits = NULL, phylogeny = NULL,
                            resolution = terra::res(grid)[1L]) {
    site_species <- lapply(seq_len(nrow(community)), function(cell) {
      colnames(community)[community[cell, ] == 1L]
    })
    grid_layers <- rast(nlyr = 2L, nrows = nrow(grid), ncols = ncol(grid),
                        xmin = xmin(grid), xmax = xmax(grid),
                        ymin = ymin(grid), ymax = ymax(grid), crs = crs(grid))
    values(grid_layers) <- cbind(seq_len(ncell(grid)), rowSums(community))
    names(grid_layers) <- c("uniqueComm", "spRichness")
    obj <- list(
      grid = grid_layers,
      speciesList = site_species,
      cellCommInd = seq_len(nrow(community)),
      geogSpecies = sort(colnames(community)),
      cellCount = colSums(community),
      data = traits,
      phylo = phylogeny
    )
    class(obj) <- "epmGrid"
    attr(obj, "resolution") <- as.numeric(resolution)
    attr(obj, "crs") <- terra::crs(grid)
    attr(obj, "projected") <- !terra::is.lonlat(grid)
    attr(obj, "gridType") <- "square"
    obj
  }

  epm_grid_10k <- make_epm_grid(
    r_10k_projected, B_10k, traits = traits_10k, phylogeny = tree_10k,
    resolution = terra::res(r_10k_projected)[1L]
  )

  prepare_phyloraster_inputs <- function(raster, phylogeny) {
    phylo_presence <- peer_export("phyloraster", "phylo.pres")(
      raster, phylogeny, full_tree_metr = TRUE
    )
    aligned_raster <- phylo_presence$x
    aligned_values <- terra::values(aligned_raster, mat = TRUE)
    inverse_values <- matrix(
      rep(1 / colSums(aligned_values), each = nrow(aligned_values)),
      nrow = nrow(aligned_values), ncol = ncol(aligned_values),
      dimnames = dimnames(aligned_values)
    )
    inverse_range <- aligned_raster
    terra::values(inverse_range) <- inverse_values
    list(
      x = aligned_raster,
      inv_R = inverse_range,
      edge_path = phylo_presence$edge.path,
      branch_length = phylo_presence$branch.length,
      branch_length_alt = phylo_presence$branch.length.alt,
      n_descendants = phylo_presence$n.descendants
    )
  }

  neighbourhood_cells <- function(cell, nrow_grid = 100L, ncol_grid = 100L,
                                   radius = 1L) {
    row <- (as.integer(cell) - 1L) %/% ncol_grid + 1L
    column <- (as.integer(cell) - 1L) %% ncol_grid + 1L
    rows <- seq.int(max(1L, row - radius), min(nrow_grid, row + radius))
    columns <- seq.int(max(1L, column - radius), min(ncol_grid, column + radius))
    neighbours <- as.integer(outer((rows - 1L) * ncol_grid, columns, "+"))
    setdiff(neighbours, as.integer(cell))
  }

  rows <- list()
  rep_rows <- list()
  # A failed optional-peer adapter need not invalidate completed rows.
  # All shared fixtures above are recreated from the same seed; the new null
  # workflows below set their own explicit seed before each evaluation.
  resume_legacy <- !is.null(resume_summary) || !is.null(resume_replicates)
  resume_count <- 0L
  if (resume_legacy) {
    stopifnot(!is.null(resume_summary), !is.null(resume_replicates))
    previous <- utils::read.csv(resume_summary, stringsAsFactors = FALSE)
    previous_reps <- utils::read.csv(resume_replicates, stringsAsFactors = FALSE)
    completed_ids <- c("alpha_phyloregion", "alpha_ps_bin", "alpha_ps_prob", "ses_phylo", "canape", "phylobeta", "fragstats", "gstar", "sesam_prr", "alpha_phyloraster_geo", "delta_phyloraster", "alpha_epm_grid", "rates_epm", "disparity_epm", "edge_phyloregion", "beta_ps_dissim_tax", "beta_ps_dissim_phylo", "beta_epm_taxonomic", "beta_epm_phylogenetic", "beta_epm_disparity", "regions_phyloregion_ps")
    resume_count <- nrow(previous)
    stopifnot(resume_count %in% c(9L, 21L),
      identical(previous$task_id, head(completed_ids, resume_count)),
      all(previous$status == "OK"),
      setequal(unique(previous_reps$task_id), previous$task_id),
      all(is.finite(previous_reps$elapsed_s)), all(previous_reps$elapsed_s > 0))
    for (index in seq_len(nrow(previous))) {
      times <- previous_reps[previous_reps$task_id == previous$task_id[index], ]
      counts <- table(times$method_role)
      stopifnot(all(counts == previous$n_reps[index]))
    }
    rows <- lapply(seq_len(nrow(previous)), function(index) previous[index, , drop = FALSE])
    rep_rows <- list(previous_reps)
    cat("REUSED_COMPLETED_ROWS", nrow(previous), "\n")
  }

  checkpoint <- function() {
    if (!is.null(out_csv)) {
      dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(do.call(rbind, rows), paste0(out_csv, ".partial"), row.names = FALSE)
    }
    if (!is.null(reps_csv)) {
      dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
      partial_reps <- if (length(rep_rows)) do.call(rbind, rep_rows) else data.frame()
      utils::write.csv(partial_reps, paste0(reps_csv, ".partial"), row.names = FALSE)
    }
  }

  record_reps <- function(task_id, task_label, method_role, method_label, threads, times) {
    rep_rows[[length(rep_rows) + 1L]] <<- data.frame(
      package      = "fastbiodiv",
      task_id      = task_id,
      task         = task_label,
      method_role  = method_role,
      method_label = method_label,
      threads      = as.integer(threads),
      rep          = seq_along(times),
      elapsed_s    = as.numeric(times),
      stringsAsFactors = FALSE
    )
  }

  add_row <- function(task_id, task, peer, peer_ver, b_peer, b_our1, b_our8,
                      has_8t, work_scope, parity_label, parity_val, note) {
    if (!identical(length(b_peer$times), length(b_our1$times)) ||
        (isTRUE(has_8t) && !identical(length(b_peer$times), length(b_our8$times)))) {
      stop("Peer and fastbiodiv replicate counts are not symmetric.", call. = FALSE)
    }
    r1 <- ratio_summary(b_peer$times, b_our1$times)
    r8 <- if (isTRUE(has_8t)) ratio_summary(b_peer$times, b_our8$times) else c(med = NA_real_, q25 = NA_real_, q75 = NA_real_)
    record_reps(task_id, task, "peer_1t", paste0(peer, " (1T)"), 1L, b_peer$times)
    record_reps(task_id, task, "our_1t", "fastbiodiv (1T)", 1L, b_our1$times)
    if (isTRUE(has_8t)) record_reps(task_id, task, "our_8t", "fastbiodiv (8T)", 8L, b_our8$times)

    rows[[length(rows) + 1L]] <<- data.frame(
      package        = "fastbiodiv",
      task_id        = task_id,
      task           = task,
      peer           = peer,
      peer_version   = peer_ver,
      n_reps         = length(b_peer$times),
      has_8t         = isTRUE(has_8t),
      work_scope     = work_scope,
      status         = "OK",
      peer_1t_med_s  = b_peer$med,
      peer_1t_iqr_s  = b_peer$iqr,
      our_1t_med_s   = b_our1$med,
      our_1t_iqr_s   = b_our1$iqr,
      our_8t_med_s   = if (isTRUE(has_8t)) b_our8$med else NA_real_,
      our_8t_iqr_s   = if (isTRUE(has_8t)) b_our8$iqr else NA_real_,
      speedup_1t_med = unname(r1["med"]),
      speedup_1t_q25 = unname(r1["q25"]),
      speedup_1t_q75 = unname(r1["q75"]),
      speedup_8t_med = unname(r8["med"]),
      speedup_8t_q25 = unname(r8["q25"]),
      speedup_8t_q75 = unname(r8["q75"]),
      peer_warmup_s = b_peer$warmup_sec,
      our_1t_warmup_s = b_our1$warmup_sec,
      our_8t_warmup_s = if (isTRUE(has_8t)) b_our8$warmup_sec else NA_real_,
      peer_inner_calls = b_peer$k_inner,
      our_1t_inner_calls = b_our1$k_inner,
      our_8t_inner_calls = if (isTRUE(has_8t)) b_our8$k_inner else NA_integer_,
      parity_label   = parity_label,
      parity_val     = parity_val,
      note           = note,
      stringsAsFactors = FALSE
    )
    checkpoint()
    cat("COMPLETED_ROW", task_id, "OK\n")
  }

  add_skip <- function(task_id, task, peer, reason) {
    rows[[length(rows) + 1L]] <<- data.frame(
      package = "fastbiodiv", task_id = task_id, task = task, peer = peer,
      peer_version = NA_character_, n_reps = 0L, has_8t = FALSE,
      work_scope = "skipped", status = paste0("SKIPPED: ", reason),
      peer_1t_med_s = NA_real_, peer_1t_iqr_s = NA_real_,
      our_1t_med_s = NA_real_, our_1t_iqr_s = NA_real_,
      our_8t_med_s = NA_real_, our_8t_iqr_s = NA_real_,
      speedup_1t_med = NA_real_, speedup_1t_q25 = NA_real_, speedup_1t_q75 = NA_real_,
      speedup_8t_med = NA_real_, speedup_8t_q25 = NA_real_, speedup_8t_q75 = NA_real_,
      peer_warmup_s = NA_real_, our_1t_warmup_s = NA_real_, our_8t_warmup_s = NA_real_,
      peer_inner_calls = NA_integer_, our_1t_inner_calls = NA_integer_, our_8t_inner_calls = NA_integer_,
      parity_label = NA_character_, parity_val = NA_character_, note = reason,
      stringsAsFactors = FALSE
    )
    checkpoint()
  }

  if (!resume_legacy) {
  # 1. Binary alpha (SR + PD + WE + PE) vs phyloregion (50k x 80)
  if (requireNamespace("phyloregion", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
    cat("[fastbiodiv] 1/9: Binary alpha vs phyloregion...\n")
    matrix_constructor <- peer_export("Matrix", "Matrix")
    phylo_region_pd <- peer_export("phyloregion", "PD")
    phylo_region_pe <- peer_export("phyloregion", "phylo_endemism")
    phylo_region_we <- peer_export("phyloregion", "weighted_endemism")
    M_sp <- matrix_constructor(B_50k, sparse = TRUE)
    b_pr <- bench_reps(function() {
      list(pd = phylo_region_pd(M_sp, tree),
           pe = phylo_region_pe(M_sp, tree),
           we = phylo_region_we(M_sp))
    }, n_reps = n_reps_fast)
    b_fb1 <- bench_reps(function() biodiv_alpha(sl_50k, tree = tree, proportional_pd = FALSE, n_threads = 1L),
                        n_reps = length(b_pr$times))
    b_fb8 <- bench_reps(function() biodiv_alpha(sl_50k, tree = tree, proportional_pd = FALSE, n_threads = 8L),
                        n_reps = length(b_pr$times))
    pe_diff <- max(abs(b_fb1$value$metrics$PE - as.numeric(b_pr$value$pe[rownames(B_50k)])), na.rm = TRUE)
    pd_diff <- max(abs(b_fb1$value$metrics$PD - as.numeric(b_pr$value$pd[rownames(B_50k)])), na.rm = TRUE)
    stopifnot(pe_diff <= 1e-13, pd_diff <= 1e-13, max(abs(b_fb1$value$metrics$PE - b_fb8$value$metrics$PE)) == 0)
    add_row(
      task_id = "alpha_phyloregion", task = "Binary alpha: SR+PD+WE+PE (50k x 80 spp)",
      peer = "phyloregion", peer_ver = peer_version("phyloregion"),
      b_peer = b_pr, b_our1 = b_fb1, b_our8 = b_fb8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|PE diff|", parity_val = sprintf("%.2e", pe_diff),
      note = sprintf("max|PD diff|=%.2e; 1T==8T bit-identical", pd_diff)
    )
  } else add_skip("alpha_phyloregion", "Binary alpha: SR+PD+WE+PE", "phyloregion", "phyloregion or Matrix not installed")

  # 2 & 3. Binary & Probabilistic phylo alpha end-to-end vs phylospatial (10k x 80)
  if (requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 2/9 & 3/8: Binary & Prob alpha vs phylospatial...\n")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_diversity <- peer_export("phylospatial", "ps_diversity")
    b_ps_b <- bench_reps(function() {
      ps_b <- ps_make(B_10k, tree_10k, data_type = "binary", check = FALSE)
      ps_diversity(ps_b, metric = c("PD", "PE", "RPD", "RPE"))
    }, n_reps = n_reps_fast)
    b_fb_b1 <- bench_reps(function() biodiv_alpha(B_10k, tree = tree_10k, proportional_pd = TRUE, n_threads = 1L),
                          n_reps = length(b_ps_b$times))
    b_fb_b8 <- bench_reps(function() biodiv_alpha(B_10k, tree = tree_10k, proportional_pd = TRUE, n_threads = 8L),
                          n_reps = length(b_ps_b$times))
    pd_b_diff <- max(abs(b_fb_b1$value$metrics$PD - b_ps_b$value[, "PD"]), na.rm = TRUE)
    stopifnot(pd_b_diff <= 1e-13)
    add_row(
      task_id = "alpha_ps_bin", task = "Binary phylo alpha end-to-end (10k x 80 spp)",
      peer = "phylospatial", peer_ver = peer_version("phylospatial"),
      b_peer = b_ps_b, b_our1 = b_fb_b1, b_our8 = b_fb_b8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|PD diff|", parity_val = sprintf("%.2e", pd_b_diff),
      note = "Includes object build in both; 1T==8T bit-identical"
    )

    b_ps_p <- bench_reps(function() {
      ps_p <- ps_make(P_10k, tree_10k, data_type = "probability", check = FALSE)
      ps_diversity(ps_p, metric = c("PD", "PE", "RPD", "RPE"))
    }, n_reps = n_reps_fast)
    b_fb_p1 <- bench_reps(function() biodiv_alpha_prob(P_10k, tree = tree_10k, clade_rule = "prob_union", proportional_pd = TRUE, n_threads = 1L),
                          n_reps = length(b_ps_p$times))
    b_fb_p8 <- bench_reps(function() biodiv_alpha_prob(P_10k, tree = tree_10k, clade_rule = "prob_union", proportional_pd = TRUE, n_threads = 8L),
                          n_reps = length(b_ps_p$times))
    pd_p_diff <- max(abs(b_fb_p1$value$metrics$PD - b_ps_p$value[, "PD"]), na.rm = TRUE)
    pe_p_diff <- max(abs(b_fb_p1$value$metrics$PE - b_ps_p$value[, "PE"]), na.rm = TRUE)
    stopifnot(pd_p_diff <= 1e-13, pe_p_diff <= 1e-13)
    add_row(
      task_id = "alpha_ps_prob", task = "Probabilistic phylo alpha end-to-end (10k x 80)",
      peer = "phylospatial", peer_ver = peer_version("phylospatial"),
      b_peer = b_ps_p, b_our1 = b_fb_p1, b_our8 = b_fb_p8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|pPD diff|", parity_val = sprintf("%.2e", pd_p_diff),
      note = sprintf("max|pPE diff|=%.2e; includes clade build in both", pe_p_diff)
    )
  } else {
    add_skip("alpha_ps_bin", "Binary phylo alpha end-to-end", "phylospatial", "phylospatial not installed")
    add_skip("alpha_ps_prob", "Probabilistic phylo alpha end-to-end", "phylospatial", "phylospatial not installed")
  }

  # 4. Phylogenetic SES (PD + MPD + MNTD, 99 tip-shuffle perms) vs picante (250 sites x ~80 spp so 5 symmetric reps run cleanly)
  if (requireNamespace("picante", quietly = TRUE)) {
    cat("[fastbiodiv] 4/9: Phylo SES vs picante (250 sites x ~80 spp, 99 perms)...\n")
    pic_ses_pd <- peer_export("picante", "ses.pd")
    pic_ses_mpd <- peer_export("picante", "ses.mpd")
    pic_ses_mntd <- peer_export("picante", "ses.mntd")
    coph <- stats::cophenetic(tree_250)
    b_pic <- bench_reps(function() {
      list(pd   = pic_ses_pd(B_250, tree_250, null.model = "taxa.labels", runs = 99L, include.root = TRUE),
           mpd  = pic_ses_mpd(B_250, coph, null.model = "taxa.labels", runs = 99L, abundance.weighted = FALSE),
           mntd = pic_ses_mntd(B_250, coph, null.model = "taxa.labels", runs = 99L, abundance.weighted = FALSE))
    }, n_reps = n_reps_slow)
    b_ses1 <- bench_reps(function() biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "MPD", "MNTD"),
                                                     null_model = "tip_shuffle", n_rand = 99L, seed = 1L, n_threads = 1L),
                         n_reps = length(b_pic$times))
    b_ses8 <- bench_reps(function() biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "MPD", "MNTD"),
                                                     null_model = "tip_shuffle", n_rand = 99L, seed = 1L, n_threads = 8L),
                         n_reps = length(b_pic$times))
    mntd_diff <- max(abs(b_ses1$value$metrics$MNTD - b_pic$value$mntd$mntd.obs), na.rm = TRUE)
    mpd_diff  <- max(abs(b_ses1$value$metrics$MPD  - b_pic$value$mpd$mpd.obs),   na.rm = TRUE)
    stopifnot(mntd_diff <= 1e-12, mpd_diff <= 1e-12)
    add_row(
      task_id = "ses_phylo", task = "Phylo SES: PD+MPD+MNTD (250 x 80, 99 perms)",
      peer = "picante", peer_ver = peer_version("picante"),
      b_peer = b_pic, b_our1 = b_ses1, b_our8 = b_ses8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|obs MNTD|", parity_val = sprintf("%.2e", mntd_diff),
      note = sprintf("max|obs MPD|=%.2e; matched 99 tip-shuffles", mpd_diff)
    )
  } else add_skip("ses_phylo", "Phylo SES: PD+MPD+MNTD", "picante", "picante not installed")

  # 5. Curveball CANAPE with EXACTLY MATCHED 495,000 trades vs canaper
  if (requireNamespace("canaper", quietly = TRUE)) {
    cat("[fastbiodiv] 5/9: Curveball CANAPE vs canaper (matched 495k trades)...\n")
    canaper_cpr <- peer_export("canaper", "cpr_rand_test")
    b_can <- bench_reps(function() {
      set.seed(1L)
      canaper_cpr(comm = B_500, phy = tree_500, null_model = "curveball",
                  n_reps = 99L, n_iterations = 5000L, tbl_out = FALSE)
    }, n_reps = n_reps_slow)
    b_c1 <- bench_reps(function() biodiv_canape(sl_500, tree = tree_500, n_rand = 99L,
                                                burnin_trades = 5000L, thin_trades = 5000L,
                                                n_chains = 1L, seed = 1L, n_threads = 1L),
                       n_reps = length(b_can$times))
    b_c8 <- bench_reps(function() biodiv_canape(sl_500, tree = tree_500, n_rand = 99L,
                                                burnin_trades = 5000L, thin_trades = 5000L,
                                                n_chains = 8L, seed = 1L, n_threads = 8L),
                       n_reps = length(b_can$times))
    rpe_diff <- max(abs(b_c1$value$cells$RPE - b_can$value[, "rpe_obs"]), na.rm = TRUE)
    stopifnot(rpe_diff <= 1e-13)
    add_row(
      task_id = "canape", task = "Curveball CANAPE (500 x 80, matched 495k trades)",
      peer = "canaper", peer_ver = peer_version("canaper"),
      b_peer = b_can, b_our1 = b_c1, b_our8 = b_c8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|obs RPE|", parity_val = sprintf("%.2e", rpe_diff),
      note = "Identical 495,000 Curveball trades in both packages"
    )
  } else add_skip("canape", "Curveball CANAPE", "canaper", "canaper not installed")

  # 6. Pairwise phylogenetic beta (task_output: 1 vs 3 Baselga components)
  if (requireNamespace("phyloregion", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
    cat("[fastbiodiv] 6/9: Pairwise phylo beta vs phyloregion::phylobeta...\n")
    matrix_constructor <- peer_export("Matrix", "Matrix")
    phylo_region_beta <- peer_export("phyloregion", "phylobeta")
    M500 <- matrix_constructor(B_500, sparse = TRUE)
    b_pb_pr <- bench_reps(function() phylo_region_beta(M500, tree_500), n_reps = n_reps_fast)
    b_pb_1  <- bench_reps(function() biodiv_pairwise_beta(sl_500, tree = tree_500, metric = "sorensen", n_threads = 1L),
                          n_reps = length(b_pb_pr$times))
    b_pb_8  <- bench_reps(function() biodiv_pairwise_beta(sl_500, tree = tree_500, metric = "sorensen", n_threads = 8L),
                          n_reps = length(b_pb_pr$times))
    pb_diff <- max(abs(as.numeric(b_pb_1$value) - as.numeric(b_pb_pr$value$phylo.beta.sor)), na.rm = TRUE)
    stopifnot(pb_diff <= 1e-13, max(abs(as.numeric(b_pb_1$value) - as.numeric(b_pb_8$value))) == 0)
    add_row(
      task_id = "phylobeta", task = "Pairwise phylo beta Sorensen (500 x 80 spp)",
      peer = "phyloregion::phylobeta", peer_ver = peer_version("phyloregion"),
      b_peer = b_pb_pr, b_our1 = b_pb_1, b_our8 = b_pb_8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "max|diff|", parity_val = sprintf("%.2e", pb_diff),
      note = "Task-output comparison: phylobeta returns 3 Baselga components vs 1 Sorensen; 1T==8T bit-identical"
    )
  } else add_skip("phylobeta", "Pairwise phylo beta", "phyloregion::phylobeta", "phyloregion or Matrix not installed")

  # 7. FRAGSTATS 8 class metrics vs landscapemetrics (task_output: class 1 vs classes 0+1)
  if (requireNamespace("landscapemetrics", quietly = TRUE)) {
    cat("[fastbiodiv] 7/9: FRAGSTATS 8 metrics vs landscapemetrics...\n")
    calculate_lsm <- peer_export("landscapemetrics", "calculate_lsm")
    r100 <- rast(nrows = 100L, ncols = 100L, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
    xy100 <- crds(r100, na.rm = FALSE)
    xn1 <- (xy100[, 1L] - 5000) / 2800; yn1 <- (xy100[, 2L] - 5000) / 2800
    sp20_lyrs <- lapply(seq_len(20L), function(s) {
      d2 <- ((xn1 - cx[s])^2 + (yn1 - cy[s])^2) / (2 * sw[s]^2)
      v <- ifelse(exp(-d2) + 0.12 * sin(xn1 * (s + 1)) >= 0.45, 1L, 0L)
      setValues(rast(r100), v)
    })
    stk20 <- rast(sp20_lyrs); names(stk20) <- sp_names[seq_len(20L)]
    sl20  <- biodiv_as_cube(stk20)

    b_lsm <- bench_reps(function() {
      lapply(seq_len(20L), function(s) {
        calculate_lsm(stk20[[s]], what = c("lsm_c_np", "lsm_c_pland", "lsm_c_lpi",
                                           "lsm_c_mesh", "lsm_c_te", "lsm_c_ed",
                                           "lsm_c_cohesion", "lsm_c_ai"),
                      directions = 8L)
      })
    }, n_reps = n_reps_fast)
    b_fr1 <- bench_reps(function() biodiv_fragmentation(sl20, directions = 8L, n_threads = 1L),
                        n_reps = length(b_lsm$times))
    b_fr8 <- bench_reps(function() biodiv_fragmentation(sl20, directions = 8L, n_threads = 8L),
                        n_reps = length(b_lsm$times))
    np_lsm <- vapply(b_lsm$value, function(df) {
      x <- df$value[df$class == 1 & df$metric == "np"]; if (length(x)) x[1L] else 0
    }, numeric(1))
    mesh_lsm <- vapply(b_lsm$value, function(df) {
      x <- df$value[df$class == 1 & df$metric == "mesh"]; if (length(x)) x[1L] else 0
    }, numeric(1))
    stopifnot(all(b_fr1$value$NP == np_lsm))
    mesh_rel <- max(abs(b_fr1$value$MESH_ha - mesh_lsm) / pmax(1, abs(mesh_lsm)), na.rm = TRUE)
    stopifnot(mesh_rel <= 1e-6)
    add_row(
      task_id = "fragstats", task = "FRAGSTATS 8 class metrics (100x100 x 20 spp)",
      peer = "landscapemetrics", peer_ver = peer_version("landscapemetrics"),
      b_peer = b_lsm, b_our1 = b_fr1, b_our8 = b_fr8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "NP / MESH rel", parity_val = sprintf("NP exact, rel=%.1e", mesh_rel),
      note = "Task-output comparison: landscapemetrics scores classes 0+1 vs presence class 1 only"
    )
  } else add_skip("fragstats", "FRAGSTATS 8 class metrics", "landscapemetrics", "landscapemetrics not installed")

  # 8. Getis-Ord Gi* conditional permutation vs spdep::localG_perm
  if (requireNamespace("spdep", quietly = TRUE)) {
    cat("[fastbiodiv] 8/9: Getis-Ord Gi* vs spdep::localG_perm...\n")
    dnearneigh <- peer_export("spdep", "dnearneigh")
    nb2listw <- peer_export("spdep", "nb2listw")
    include_self <- peer_export("spdep", "include.self")
    local_g_perm <- peer_export("spdep", "localG_perm")
    r_g <- rast(nrows = 100L, ncols = 100L, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000, crs = "EPSG:3035")
    g_vals <- values(setValues(r_g, as.numeric(rowSums(B_50k[seq_len(10000L), ]))), mat = FALSE)
    r_g <- setValues(r_g, g_vals)
    xy_g <- crds(r_g, na.rm = FALSE)

    t_nb <- system.time({
      nb <- dnearneigh(xy_g, d1 = 0, d2 = 150)
      lw <- nb2listw(include_self(nb), style = "B")
    })[["elapsed"]]
    b_lg  <- bench_reps(function() local_g_perm(g_vals, lw, nsim = 199L), n_reps = n_reps_slow)
    b_gs1 <- bench_reps(function() biodiv_gstar(r_g, directions = 8L, include_self = TRUE, nsim = 199L, seed = 1L, n_threads = 1L),
                        n_reps = length(b_lg$times))
    b_gs8 <- bench_reps(function() biodiv_gstar(r_g, directions = 8L, include_self = TRUE, nsim = 199L, seed = 1L, n_threads = 8L),
                        n_reps = length(b_lg$times))
    gi_diff <- max(abs(b_gs1$value$cells$z - as.numeric(b_lg$value)), na.rm = TRUE)
    stopifnot(gi_diff <= 1e-11)
    add_row(
      task_id = "gstar", task = "Getis-Ord Gi* (10k cells, Queen+self, 199 perms)",
      peer = "spdep::localG_perm", peer_ver = peer_version("spdep"),
      b_peer = b_lg, b_our1 = b_gs1, b_our8 = b_gs8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|Gi* diff|", parity_val = sprintf("%.2e", gi_diff),
      note = sprintf("Excludes spdep graph build (+%.2fs); 1T==8T bit-identical", t_nb)
    )
  } else add_skip("gstar", "Getis-Ord Gi*", "spdep::localG_perm", "spdep not installed")

  # 9. SESAM Probability Ranking Rule (25k sites x 80 spp) vs ecospat::ecospat.SESAM.prr
  if (requireNamespace("ecospat", quietly = TRUE)) {
    cat("[fastbiodiv] 9/9: SESAM PRR (25k x 80) vs ecospat::ecospat.SESAM.prr...\n")
    set.seed(seed + 99L)
    P_sesam <- P_50k[seq_len(25000L), , drop = FALSE]
    # Add tiny unique jitter to guarantee strictly tie-free deterministic parity
    P_sesam[] <- pmin(1.0, pmax(0.0, P_sesam + stats::runif(length(P_sesam), 0, 1e-7)))
    sr_vec <- round(rowSums(P_sesam))
    eco_prr <- getExportedValue("ecospat", "ecospat.SESAM.prr")
    b_eco_prr <- bench_reps(function() eco_prr(proba = P_sesam, sr = data.frame(sr = sr_vec)), n_reps = n_reps_slow)
    b_fb_prr1 <- bench_reps(function() biodiv_sesam_prr(P_sesam, sr = sr_vec, seed = 1L, n_threads = 1L),
                            n_reps = length(b_eco_prr$times))
    b_fb_prr8 <- bench_reps(function() biodiv_sesam_prr(P_sesam, sr = sr_vec, seed = 1L, n_threads = 8L),
                            n_reps = length(b_eco_prr$times))
    prr_mis <- sum(as.matrix(b_eco_prr$value) != b_fb_prr1$value)
    stopifnot(prr_mis == 0L, identical(b_fb_prr1$value, b_fb_prr8$value))
    add_row(
      task_id = "sesam_prr", task = "SESAM PRR assembly (25k sites x 80 spp)",
      peer = "ecospat.SESAM.prr", peer_ver = peer_version("ecospat"),
      b_peer = b_eco_prr, b_our1 = b_fb_prr1, b_our8 = b_fb_prr8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "mismatches", parity_val = sprintf("%d / 2M exact", as.integer(prr_mis)),
      note = "Equal-work O(S) nth_element PRR on 2.0M site-species entries; 1T==8T bit-identical"
    )
  } else add_skip("sesam_prr", "SESAM PRR assembly", "ecospat.SESAM.prr", "ecospat not installed")

  } # End of the nine legacy benchmark rows.

  ##============================================================================##
  ## Wave 4 — alpha, endemism, evolutionary rates and disparity ----
  ##============================================================================##
  if (resume_count < 21L) {
  # 10. Raster phylo alpha vs phyloraster::geo.phylo. The peer computes ED in
  # addition to the selected SR/PD/WE/PE metrics, so the row is task_output.
  if (requireNamespace("phyloraster", quietly = TRUE)) {
    cat("[fastbiodiv] 10/23: Raster alpha vs phyloraster geo.phylo...\n")
    geo.phylo <- peer_export("phyloraster", "geo.phylo")
    geo_input <- prepare_phyloraster_inputs(r_10k_lonlat, tree_10k)
    geo_work <- function() {
      geo.phylo(
        geo_input$x,
        inv.R = geo_input$inv_R,
        edge.path = geo_input$edge_path,
        branch.length = geo_input$branch_length,
        n.descen = geo_input$n_descendants,
        full_tree_metr = TRUE
      )
    }
    b_geo <- bench_reps(geo_work, n_reps = n_reps_fast)
    b_geo_our1 <- bench_reps(
      function() biodiv_alpha(r_10k_lonlat, tree = tree_10k, cell_area_km2 = 1,
                              proportional_pd = FALSE, n_threads = 1L),
      n_reps = length(b_geo$times)
    )
    b_geo_our8 <- bench_reps(
      function() biodiv_alpha(r_10k_lonlat, tree = tree_10k, cell_area_km2 = 1,
                              proportional_pd = FALSE, n_threads = 8L),
      n_reps = length(b_geo$times)
    )
    geo_values <- terra::values(b_geo$value, mat = TRUE)
    our_geo <- b_geo_our1$value$metrics
    geo_diff <- stats::setNames(vapply(c("SR", "PD", "WE", "PE"), function(metric) {
      max_abs_difference(geo_values[, metric], our_geo[[metric]])
    }, numeric(1)), c("SR", "PD", "WE", "PE"))
    thread_diff <- thread_difference(
      unlist(b_geo_our1$value$metrics[c("SR", "PD", "WE", "PE")]),
      unlist(b_geo_our8$value$metrics[c("SR", "PD", "WE", "PE")])
    )
    stopifnot(all(is.finite(geo_diff)), all(geo_diff[c("SR", "PD", "WE")] <= 1e-10))
    add_row(
      task_id = "alpha_phyloraster_geo",
      task = "Raster alpha SR+PD+WE+PE (10k x 80) vs geo.phylo",
      peer = "phyloraster::geo.phylo", peer_ver = peer_version("phyloraster"),
      b_peer = b_geo, b_our1 = b_geo_our1, b_our8 = b_geo_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "SR/PD/WE common; PE scope check",
      parity_val = sprintf("SR=%.2e; PD=%.2e; WE=%.2e; PE=%.2e",
                           geo_diff[["SR"]], geo_diff[["PD"]],
                           geo_diff[["WE"]], geo_diff[["PE"]]),
      note = sprintf(
        "lon-lat input; explicit unit-cell weighting in both paths; geo.phylo ED is extra output; 1T==8T diff=%.2e; PE is non-equivalent: peer recycles branch lengths across species layers without edge.path; standard branch-range-union PE is unchanged",
        thread_diff
      )
    )
  } else {
    add_skip("alpha_phyloraster_geo", "Raster alpha vs geo.phylo", "phyloraster", "phyloraster not installed")
  }

  # 11. End-to-end temporal alpha plus delta.grid. delta.grid itself only
  # subtracts rasters; the timed peer closure therefore computes both alpha
  # surfaces before subtracting SR/WE/PE, and discloses the selected scope.
  if (requireNamespace("phyloraster", quietly = TRUE)) {
    cat("[fastbiodiv] 11/23: Temporal alpha change vs phyloraster delta.grid...\n")
    geo.phylo <- peer_export("phyloraster", "geo.phylo")
    delta_grid <- peer_export("phyloraster", "delta.grid")
    delta_metrics <- c("SR", "WE", "PE")
    delta_peer_work <- function() {
      base_input <- prepare_phyloraster_inputs(r_10k_lonlat, tree_10k)
      future_input <- prepare_phyloraster_inputs(r_future_lonlat, tree_10k)
      base_geo <- geo.phylo(
        base_input$x, inv.R = base_input$inv_R,
        edge.path = base_input$edge_path, branch.length = base_input$branch_length,
        n.descen = base_input$n_descendants, full_tree_metr = TRUE
      )
      future_geo <- geo.phylo(
        future_input$x, inv.R = future_input$inv_R,
        edge.path = future_input$edge_path, branch.length = future_input$branch_length,
        n.descen = future_input$n_descendants, full_tree_metr = TRUE
      )
      stats::setNames(lapply(delta_metrics, function(metric) {
        delta_grid(base_geo[[metric]], future_geo[[metric]])
      }), delta_metrics)
    }
    b_delta_peer <- bench_reps(delta_peer_work, n_reps = n_reps_fast)
    b_delta_our1 <- bench_reps(
      function() biodiv_endemism_weighted_change(
        r_10k_lonlat, r_future_lonlat, tree = tree_10k,
        range_reference = "independent", cell_area_km2 = 1, as_raster = FALSE, n_threads = 1L
      ),
      n_reps = length(b_delta_peer$times)
    )
    b_delta_our8 <- bench_reps(
      function() biodiv_endemism_weighted_change(
        r_10k_lonlat, r_future_lonlat, tree = tree_10k,
        range_reference = "independent", cell_area_km2 = 1, as_raster = FALSE, n_threads = 8L
      ),
      n_reps = length(b_delta_peer$times)
    )
    peer_delta_values <- vapply(delta_metrics, function(metric) {
      as.numeric(terra::values(b_delta_peer$value[[metric]], mat = FALSE))
    }, numeric(nrow(B_10k)))
    our_delta_values <- b_delta_our1$value$metrics[, paste0("d", delta_metrics), drop = FALSE]
    delta_diff <- stats::setNames(vapply(seq_along(delta_metrics), function(index) {
      max_abs_difference(peer_delta_values[, index], our_delta_values[[index]])
    }, numeric(1)), delta_metrics)
    thread_diff <- thread_difference(
      unlist(b_delta_our1$value$metrics[, paste0("d", delta_metrics), drop = FALSE]),
      unlist(b_delta_our8$value$metrics[, paste0("d", delta_metrics), drop = FALSE])
    )
    stopifnot(all(is.finite(delta_diff)), all(delta_diff[c("SR", "WE")] <= 1e-10))
    add_row(
      task_id = "delta_phyloraster",
      task = "Temporal delta SR+WE+PE (10k x 80) vs delta.grid",
      peer = "phyloraster::delta.grid", peer_ver = peer_version("phyloraster"),
      b_peer = b_delta_peer, b_our1 = b_delta_our1, b_our8 = b_delta_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "dSR/dWE common; dPE scope check",
      parity_val = sprintf("dSR=%.2e; dWE=%.2e; dPE=%.2e",
                           delta_diff[["SR"]], delta_diff[["WE"]], delta_diff[["PE"]]),
      note = sprintf(
        "Peer timing includes two geo.phylo alpha runs plus delta.grid; delta.grid is subtraction only; both paths use unit-cell weights; PE definition scope retained; 1T==8T diff=%.2e",
        thread_diff
      )
    )
  } else {
    add_skip("delta_phyloraster", "Temporal delta vs delta.grid", "phyloraster", "phyloraster not installed")
  }

  # 12. EPM grid alpha/endemism. The peer and candidate both compute PD, WE
  # and PE on the same prebuilt full-work epmGrid fixture.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 12/23: Grid alpha/endemism vs epm gridMetrics...\n")
    grid_metrics <- peer_export("epm", "gridMetrics")
    epm_alpha_work <- function() {
      stats::setNames(lapply(c("pd", "weightedEndemism", "phyloWeightedEndemism"), function(metric) {
        grid_metrics(epm_grid_10k, metric = metric, verbose = FALSE)
      }), c("pd", "WE", "PE"))
    }
    b_epm_alpha <- bench_reps(epm_alpha_work, n_reps = n_reps_fast)
    b_epm_alpha_our1 <- bench_reps(
      function() biodiv_alpha(r_10k_projected, tree = tree_10k, cell_area_km2 = 1,
                              proportional_pd = FALSE, n_threads = 1L),
      n_reps = length(b_epm_alpha$times)
    )
    b_epm_alpha_our8 <- bench_reps(
      function() biodiv_alpha(r_10k_projected, tree = tree_10k, cell_area_km2 = 1,
                              proportional_pd = FALSE, n_threads = 8L),
      n_reps = length(b_epm_alpha$times)
    )
    epm_alpha_values <- list(
      PD = terra::values(b_epm_alpha$value$pd$grid[["pd"]], mat = FALSE),
      WE = terra::values(b_epm_alpha$value$WE$grid[["weightedEndemism"]], mat = FALSE),
      PE = terra::values(b_epm_alpha$value$PE$grid[["phyloWeightedEndemism"]], mat = FALSE)
    )
    our_epm_alpha <- b_epm_alpha_our1$value$metrics
    epm_alpha_diff <- vapply(names(epm_alpha_values), function(metric) {
      max_abs_difference(epm_alpha_values[[metric]], our_epm_alpha[[metric]])
    }, numeric(1))
    thread_diff <- thread_difference(
      unlist(b_epm_alpha_our1$value$metrics[c("SR", "PD", "WE", "PE")]),
      unlist(b_epm_alpha_our8$value$metrics[c("SR", "PD", "WE", "PE")])
    )
    stopifnot(all(is.finite(epm_alpha_diff)), all(epm_alpha_diff <= 1e-10))
    add_row(
      task_id = "alpha_epm_grid",
      task = "Grid alpha/endemic PD+WE+PE (10k x 80) vs gridMetrics",
      peer = "epm::gridMetrics", peer_ver = peer_version("epm"),
      b_peer = b_epm_alpha, b_our1 = b_epm_alpha_our1, b_our8 = b_epm_alpha_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|PD/WE/PE diff|",
      parity_val = sprintf("PD=%.2e; WE=%.2e; PE=%.2e",
                           epm_alpha_diff[["PD"]], epm_alpha_diff[["WE"]], epm_alpha_diff[["PE"]]),
      note = sprintf("Prebuilt epmGrid; all PD/WE/PE differences checked <=1e-10; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("alpha_epm_grid", "Grid alpha/endemic vs gridMetrics", "epm", "epm not installed")
  }

  # 13. Full-tree DR and patristic maps vs epm DRstat/gridMetrics.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 13/23: Evolutionary rates vs epm DRstat/gridMetrics...\n")
    dr_stat <- peer_export("epm", "DRstat")
    grid_metrics <- peer_export("epm", "gridMetrics")
    epm_grid_rates <- make_epm_grid(
      r_10k_projected, B_10k, traits = NULL, phylogeny = full_tree_500,
      resolution = terra::res(r_10k_projected)[1L]
    )
    rate_map_names <- c(
      DR = "DR",
      mean_patristic = "meanPatristic",
      min_patristic = "minPatristicNN"
    )
    epm_rates_work <- function() {
      rates <- dr_stat(full_tree_500)
      maps <- stats::setNames(lapply(unname(rate_map_names), function(metric) {
        grid_metrics(epm_grid_rates, metric = metric, verbose = FALSE)
      }), names(rate_map_names))
      list(tip_rates = rates, maps = maps)
    }
    b_epm_rates <- bench_reps(epm_rates_work, n_reps = n_reps_fast)
    b_epm_rates_our1 <- bench_reps(
      function() biodiv_evol_rates(
        r_10k_projected, tree = full_tree_500, tree_scope = "full",
        metrics = c("DR", "mean_patristic", "min_patristic"),
        summary_fun = "mean", n_threads = 1L
      ),
      n_reps = length(b_epm_rates$times)
    )
    b_epm_rates_our8 <- bench_reps(
      function() biodiv_evol_rates(
        r_10k_projected, tree = full_tree_500, tree_scope = "full",
        metrics = c("DR", "mean_patristic", "min_patristic"),
        summary_fun = "mean", n_threads = 8L
      ),
      n_reps = length(b_epm_rates$times)
    )
    species_match <- intersect(tree_10k$tip.label, names(b_epm_rates$value$tip_rates))
    dr_diff <- max_abs_difference(
      b_epm_rates$value$tip_rates[species_match],
      b_epm_rates_our1$value$tip_rates[species_match, "DR"]
    )
    map_diff <- vapply(names(b_epm_rates$value$maps), function(metric) {
      peer_layer <- rate_map_names[[metric]]
      peer_map <- terra::values(b_epm_rates$value$maps[[metric]]$grid[[peer_layer]], mat = FALSE)
      max_abs_difference(peer_map, b_epm_rates_our1$value$metrics[[metric]])
    }, numeric(1))
    thread_diff <- thread_difference(
      unlist(b_epm_rates_our1$value$metrics[c("DR", "mean_patristic", "min_patristic")]),
      unlist(b_epm_rates_our8$value$metrics[c("DR", "mean_patristic", "min_patristic")])
    )
    stopifnot(is.finite(dr_diff), dr_diff <= 1e-10,
              all(is.finite(map_diff)), all(map_diff <= 1e-10))
    add_row(
      task_id = "rates_epm",
      task = "Full-tree DR+patristic maps (500 tree, 10k grid) vs epm",
      peer = "epm::DRstat + gridMetrics", peer_ver = peer_version("epm"),
      b_peer = b_epm_rates, b_our1 = b_epm_rates_our1, b_our8 = b_epm_rates_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "tip DR/mean/min patristic",
      parity_val = sprintf("DR=%.2e; mean=%.2e; min=%.2e",
                           max(dr_diff, map_diff[["DR"]]), map_diff[["mean_patristic"]], map_diff[["min_patristic"]]),
      note = sprintf("Full 500-tip tree retained in both; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("rates_epm", "DR/patristic maps vs epm", "epm", "epm not installed")
  }

  # 14. Multivariate disparity uses the author-approved epm definition:
  # sum of sample trait variances, not mean pairwise distance.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 14/23: Morphological disparity vs epm gridMetrics...\n")
    grid_metrics <- peer_export("epm", "gridMetrics")
    b_epm_disp <- bench_reps(
      function() grid_metrics(epm_grid_10k, metric = "disparity", verbose = FALSE),
      n_reps = n_reps_fast
    )
    b_epm_disp_our1 <- bench_reps(
      function() biodiv_disparity(r_10k_projected, traits = traits_10k,
                                  metrics = "sum_variances", n_threads = 1L),
      n_reps = length(b_epm_disp$times)
    )
    b_epm_disp_our8 <- bench_reps(
      function() biodiv_disparity(r_10k_projected, traits = traits_10k,
                                  metrics = "sum_variances", n_threads = 8L),
      n_reps = length(b_epm_disp$times)
    )
    epm_disp_values <- terra::values(b_epm_disp$value$grid[["disparity"]], mat = FALSE)
    disp_diff <- max_abs_difference(epm_disp_values, b_epm_disp_our1$value$metrics$sum_variances)
    thread_diff <- thread_difference(
      b_epm_disp_our1$value$metrics$sum_variances,
      b_epm_disp_our8$value$metrics$sum_variances
    )
    stopifnot(disp_diff <= 1e-10)
    add_row(
      task_id = "disparity_epm",
      task = "Morphological disparity (10k x 80 x 5 traits) vs epm",
      peer = "epm::gridMetrics(disparity)", peer_ver = peer_version("epm"),
      b_peer = b_epm_disp, b_our1 = b_epm_disp_our1, b_our8 = b_epm_disp_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|sum sample variance diff|",
      parity_val = sprintf("%.2e", disp_diff),
      note = sprintf("Author-approved epm definition; mean_pairwise_dist is separate; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("disparity_epm", "Morphological disparity vs epm", "epm", "epm not installed")
  }

  # 15a. Full-tree species-level EDGE + ED against phyloregion (matched equal work).
  if (requireNamespace("phyloregion", quietly = TRUE)) {
    cat("[fastbiodiv] 15a/28: Species-level EDGE/ED vs phyloregion (equal work)...\n")
    phylo_region_edge <- peer_export("phyloregion", "EDGE")
    phylo_region_ed <- peer_export("phyloregion", "evol_distinct")
    edge_weights <- c(LC = 0.001, NT = 0.01, VU = 0.1, EN = 0.67, CR = 0.999)
    b_edge_peer <- bench_reps(
      function() list(
        EDGE = phylo_region_edge(threat_table, full_tree_500, Redlist = "category"),
        ED = phylo_region_ed(full_tree_500, type = "fair.proportion")
      ),
      n_reps = n_reps_fast
    )
    b_edge_our1 <- bench_reps(
      function() biodiv_edge(
        full_tree_500, threat_table, cube = NULL,
        ge_weights = edge_weights, audit_pruned = FALSE, n_threads = 1L
      ),
      n_reps = length(b_edge_peer$times)
    )
    edge_diff <- max_abs_difference(
      b_edge_peer$value$EDGE[threat_table$species],
      b_edge_our1$value$species_table$EDGE
    )
    ed_diff <- max_abs_difference(
      b_edge_peer$value$ED[threat_table$species],
      b_edge_our1$value$species_table$ED_full
    )
    stopifnot(edge_diff <= 1e-12, ed_diff <= 1e-12)
    add_row(
      task_id = "edge_phyloregion",
      task = "Full-tree EDGE+ED (500 tips, species vector) vs phyloregion",
      peer = "phyloregion::EDGE + evol_distinct", peer_ver = peer_version("phyloregion"),
      b_peer = b_edge_peer, b_our1 = b_edge_our1, b_our8 = NULL,
      has_8t = FALSE, work_scope = "equal_work",
      parity_label = "max|EDGE/ED diff|",
      parity_val = sprintf("EDGE=%.2e; ED=%.2e", edge_diff, ed_diff),
      note = "Matched species-level Fair-Proportion ED and EDGE with phyloregion weights (LC=0.001..CR=0.999)"
    )

    # 15b. Full-tree EDGE + spatial Sum_EDGE across 10k x 80 cells (matched equal work).
    cat("[fastbiodiv] 15b/28: Spatial Sum_EDGE (10k x 80) vs phyloregion + Matrix...\n")
    M_10k_sp <- Matrix::Matrix(B_10k, sparse = TRUE)
    sl_10k_bin <- biodiv_as_cube(B_10k)
    b_edge_sp_peer <- bench_reps(
      function() {
        ev <- phylo_region_edge(threat_table, full_tree_500, Redlist = "category")
        as.numeric(M_10k_sp %*% ev[colnames(B_10k)])
      },
      n_reps = n_reps_fast
    )
    b_edge_sp_our1 <- bench_reps(
      function() biodiv_edge(
        full_tree_500, threat_table, cube = sl_10k_bin,
        ge_weights = edge_weights, audit_pruned = FALSE, n_threads = 1L
      ),
      n_reps = length(b_edge_sp_peer$times)
    )
    b_edge_sp_our8 <- bench_reps(
      function() biodiv_edge(
        full_tree_500, threat_table, cube = sl_10k_bin,
        ge_weights = edge_weights, audit_pruned = FALSE, n_threads = 8L
      ),
      n_reps = length(b_edge_sp_peer$times)
    )
    sum_edge_diff <- max_abs_difference(
      b_edge_sp_peer$value,
      b_edge_sp_our1$value$spatial$Sum_EDGE_cur
    )
    sum_edge_tdiff <- thread_difference(
      b_edge_sp_our1$value$spatial$Sum_EDGE_cur,
      b_edge_sp_our8$value$spatial$Sum_EDGE_cur
    )
    stopifnot(sum_edge_diff <= 1e-11, sum_edge_tdiff == 0)
    add_row(
      task_id = "edge_phyloregion_spatial",
      task = "Spatial Sum_EDGE (500 tips, 10k x 80) vs phyloregion",
      peer = "phyloregion::EDGE + Matrix", peer_ver = peer_version("phyloregion"),
      b_peer = b_edge_sp_peer, b_our1 = b_edge_sp_our1, b_our8 = b_edge_sp_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|Sum_EDGE diff|",
      parity_val = sprintf("%.2e", sum_edge_diff),
      note = sprintf("Matched pre-packed 10k x 80 community Sum_EDGE; 1T==8T diff=%.2e", sum_edge_tdiff)
    )
  } else {
    add_skip("edge_phyloregion", "EDGE/ED vs phyloregion", "phyloregion", "phyloregion not installed")
    add_skip("edge_phyloregion_spatial", "Spatial Sum_EDGE vs phyloregion", "phyloregion", "phyloregion not installed")
  }

  ##============================================================================##
  ## Wave 4 — beta turnover, regions, CANAPE and prioritisation ----
  ##============================================================================##
  focal_sites <- unique(as.integer(round(seq(1L, nrow(B_10k), length.out = 100L))))
  focal_neighbours <- lapply(focal_sites, neighbourhood_cells)
  selected_window_means <- function(focal_to_all) {
    vapply(seq_along(focal_sites), function(index) {
      mean(focal_to_all[focal_neighbours[[index]], index], na.rm = TRUE)
    }, numeric(1))
  }

  # 16-17. phylospatial focal dissimilarity is computed against all sites and
  # then reduced to moving-window means. This extra all-site work is explicit.
  if (requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 16/23: Taxonomic focal beta vs phylospatial...\n")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_dissim_focal <- peer_export("phylospatial", "ps_dissim_focal")
    ps_tax_work <- function() {
      ps <- ps_make(B_10k, tree = NULL, data_type = "binary", check = FALSE)
      distances <- ps_dissim_focal(
        ps, site = focal_sites, method = "sorensen", spatial = FALSE, normalize = FALSE
      )
      list(distances = distances, selected = selected_window_means(distances))
    }
    b_ps_tax <- bench_reps(ps_tax_work, n_reps = n_reps_fast)
    b_ps_tax_our1 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, radius_cells = 1L, family = "sorensen",
        aggregation = "pairwise", n_threads = 1L
      ),
      n_reps = length(b_ps_tax$times)
    )
    b_ps_tax_our8 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, radius_cells = 1L, family = "sorensen",
        aggregation = "pairwise", n_threads = 8L
      ),
      n_reps = length(b_ps_tax$times)
    )
    tax_metric <- b_ps_tax_our1$value$metrics[["TBD_sor"]]
    tax_diff <- max_abs_difference(b_ps_tax$value$selected, tax_metric[focal_sites])
    stopifnot(is.finite(tax_diff), tax_diff <= 1e-10)
    thread_diff <- thread_difference(
      b_ps_tax_our1$value$metrics[["TBD_sor"]],
      b_ps_tax_our8$value$metrics[["TBD_sor"]]
    )
    add_row(
      task_id = "beta_ps_dissim_tax",
      task = "Moving-window taxonomic beta (10k grid) vs ps_dissim_focal",
      peer = "phylospatial::ps_dissim_focal", peer_ver = peer_version("phylospatial"),
      b_peer = b_ps_tax, b_our1 = b_ps_tax_our1, b_our8 = b_ps_tax_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "selected focal-window Sørensen",
      parity_val = sprintf("%.2e", tax_diff),
      note = sprintf("Peer computes focal-to-all distances then selects 100 window means; 1T==8T diff=%.2e", thread_diff)
    )

    cat("[fastbiodiv] 17/23: Phylogenetic focal beta vs phylospatial...\n")
    ps_phylo_work <- function() {
      ps <- ps_make(B_10k, tree = tree_10k, data_type = "binary", check = FALSE)
      distances <- ps_dissim_focal(
        ps, site = focal_sites, method = "sorensen", spatial = FALSE, normalize = FALSE
      )
      list(distances = distances, selected = selected_window_means(distances))
    }
    b_ps_phylo <- bench_reps(ps_phylo_work, n_reps = n_reps_fast)
    b_ps_phylo_our1 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, tree = tree_10k, radius_cells = 1L,
        family = "sorensen", aggregation = "pairwise", n_threads = 1L
      ),
      n_reps = length(b_ps_phylo$times)
    )
    b_ps_phylo_our8 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, tree = tree_10k, radius_cells = 1L,
        family = "sorensen", aggregation = "pairwise", n_threads = 8L
      ),
      n_reps = length(b_ps_phylo$times)
    )
    phylo_metric <- b_ps_phylo_our1$value$metrics[["PBD_sor"]]
    phylo_diff <- max_abs_difference(b_ps_phylo$value$selected, phylo_metric[focal_sites])
    stopifnot(is.finite(phylo_diff), phylo_diff <= 1e-10)
    thread_diff <- thread_difference(
      b_ps_phylo_our1$value$metrics[["PBD_sor"]],
      b_ps_phylo_our8$value$metrics[["PBD_sor"]]
    )
    add_row(
      task_id = "beta_ps_dissim_phylo",
      task = "Moving-window phylo beta (10k grid) vs ps_dissim_focal",
      peer = "phylospatial::ps_dissim_focal", peer_ver = peer_version("phylospatial"),
      b_peer = b_ps_phylo, b_our1 = b_ps_phylo_our1, b_our8 = b_ps_phylo_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "selected focal-window phylo Sørensen",
      parity_val = sprintf("%.2e", phylo_diff),
      note = sprintf("Peer computes focal-to-all phylogenetic distances then selects 100 window means; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("beta_ps_dissim_tax", "Taxonomic focal beta vs ps_dissim_focal", "phylospatial", "phylospatial not installed")
    add_skip("beta_ps_dissim_phylo", "Phylo focal beta vs ps_dissim_focal", "phylospatial", "phylospatial not installed")
  }

  # 18. EPM taxonomic multisite Sørensen. This is the explicit full
  # focal-plus-neighbours mode, with the same Queen window and radius.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 18/23: Taxonomic spatial beta vs epm...\n")
    epm_beta_taxonomic <- peer_export("epm", "betadiv_taxonomic")
    b_epm_beta_tax <- bench_reps(
      function() epm_beta_taxonomic(epm_grid_10k, radius = 1500, nThreads = 1L),
      n_reps = n_reps_fast
    )
    b_epm_beta_tax_our1 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, radius_cells = 1L, family = "sorensen",
        aggregation = "epm_multisite", n_threads = 1L
      ),
      n_reps = length(b_epm_beta_tax$times)
    )
    b_epm_beta_tax_our8 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, radius_cells = 1L, family = "sorensen",
        aggregation = "epm_multisite", n_threads = 8L
      ),
      n_reps = length(b_epm_beta_tax$times)
    )
    epm_tax_values <- terra::values(b_epm_beta_tax$value, mat = FALSE)
    tax_beta_diff <- max_abs_difference(
      epm_tax_values,
      b_epm_beta_tax_our1$value$metrics[["TBD_sor"]]
    )
    thread_diff <- thread_difference(
      b_epm_beta_tax_our1$value$metrics[["TBD_sor"]],
      b_epm_beta_tax_our8$value$metrics[["TBD_sor"]]
    )
    stopifnot(tax_beta_diff <= 1e-10)
    add_row(
      task_id = "beta_epm_taxonomic",
      task = "Spatial taxonomic beta (10k grid, Queen) vs epm",
      peer = "epm::betadiv_taxonomic", peer_ver = peer_version("epm"),
      b_peer = b_epm_beta_tax, b_our1 = b_epm_beta_tax_our1, b_our8 = b_epm_beta_tax_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|multisite Sørensen diff|",
      parity_val = sprintf("%.2e", tax_beta_diff),
      note = sprintf("Radius 1500 m on 1000 m cells; focal cell included; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("beta_epm_taxonomic", "Taxonomic spatial beta vs epm", "epm", "epm not installed")
  }

  # 19. EPM phylogenetic multisite Sørensen.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 19/23: Phylogenetic spatial beta vs epm...\n")
    epm_beta_phylogenetic <- peer_export("epm", "betadiv_phylogenetic")
    b_epm_beta_phylo <- bench_reps(
      function() epm_beta_phylogenetic(epm_grid_10k, radius = 1500, nThreads = 1L),
      n_reps = n_reps_fast
    )
    b_epm_beta_phylo_our1 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, tree = tree_10k, radius_cells = 1L,
        family = "sorensen", aggregation = "epm_multisite", n_threads = 1L
      ),
      n_reps = length(b_epm_beta_phylo$times)
    )
    b_epm_beta_phylo_our8 <- bench_reps(
      function() biodiv_beta_spatial(
        r_10k_projected, tree = tree_10k, radius_cells = 1L,
        family = "sorensen", aggregation = "epm_multisite", n_threads = 8L
      ),
      n_reps = length(b_epm_beta_phylo$times)
    )
    epm_phylo_values <- terra::values(b_epm_beta_phylo$value, mat = FALSE)
    phylo_beta_diff <- max_abs_difference(
      epm_phylo_values,
      b_epm_beta_phylo_our1$value$metrics[["PBD_sor"]]
    )
    thread_diff <- thread_difference(
      b_epm_beta_phylo_our1$value$metrics[["PBD_sor"]],
      b_epm_beta_phylo_our8$value$metrics[["PBD_sor"]]
    )
    stopifnot(phylo_beta_diff <= 1e-10)
    add_row(
      task_id = "beta_epm_phylogenetic",
      task = "Spatial phylogenetic beta (10k grid, Queen) vs epm",
      peer = "epm::betadiv_phylogenetic", peer_ver = peer_version("epm"),
      b_peer = b_epm_beta_phylo, b_our1 = b_epm_beta_phylo_our1, b_our8 = b_epm_beta_phylo_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|phylo multisite Sørensen diff|",
      parity_val = sprintf("%.2e", phylo_beta_diff),
      note = sprintf("Full tree and focal-inclusive Queen window; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("beta_epm_phylogenetic", "Phylogenetic spatial beta vs epm", "epm", "epm not installed")
  }

  # 20. EPM moving-window disparity turnover. The epm and fastbiodiv
  # implementations both include the focal cell and use global partial traits.
  if (requireNamespace("epm", quietly = TRUE)) {
    cat("[fastbiodiv] 20/23: Disparity turnover vs epm...\n")
    epm_beta_disparity <- peer_export("epm", "betadiv_disparity")
    b_epm_beta_disp <- bench_reps(
      function() epm_beta_disparity(epm_grid_10k, radius = 1500, nThreads = 1L),
      n_reps = n_reps_fast
    )
    b_epm_beta_disp_our1 <- bench_reps(
      function() biodiv_beta_disparity(
        r_10k_projected, traits = traits_10k, radius_cells = 1L,
        include_focal = TRUE, n_threads = 1L
      ),
      n_reps = length(b_epm_beta_disp$times)
    )
    b_epm_beta_disp_our8 <- bench_reps(
      function() biodiv_beta_disparity(
        r_10k_projected, traits = traits_10k, radius_cells = 1L,
        include_focal = TRUE, n_threads = 8L
      ),
      n_reps = length(b_epm_beta_disp$times)
    )
    epm_disp_beta_values <- terra::values(b_epm_beta_disp$value, mat = FALSE)
    disp_beta_diff <- max_abs_difference(
      epm_disp_beta_values,
      b_epm_beta_disp_our1$value$metrics$disparityTurnover
    )
    thread_diff <- thread_difference(
      b_epm_beta_disp_our1$value$metrics$disparityTurnover,
      b_epm_beta_disp_our8$value$metrics$disparityTurnover
    )
    stopifnot(disp_beta_diff <= 1e-10)
    add_row(
      task_id = "beta_epm_disparity",
      task = "Moving-window disparity turnover (10k grid) vs epm",
      peer = "epm::betadiv_disparity", peer_ver = peer_version("epm"),
      b_peer = b_epm_beta_disp, b_our1 = b_epm_beta_disp_our1, b_our8 = b_epm_beta_disp_our8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|disparityTurnover diff|",
      parity_val = sprintf("%.2e", disp_beta_diff),
      note = sprintf("Global partial disparities; focal cell included; 1T==8T diff=%.2e", thread_diff)
    )
  } else {
    add_skip("beta_epm_disparity", "Disparity turnover vs epm", "epm", "epm not installed")
  }

  # 21. Regionalisation from the same pairwise dissimilarity. The peer branch
  # deliberately retains both phyloregion's linkage/ordination workflow and
  # phylospatial's dissimilarity-plus-regions workflow; this is task_output,
  # and comparison is label-invariant co-membership rather than cluster IDs.
  if (requireNamespace("phyloregion", quietly = TRUE) &&
      requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 21/23: Regionalisation workflows...\n")
    phylo_region_fn <- peer_export("phyloregion", "phyloregion")
    select_linkage_fn <- peer_export("phyloregion", "select_linkage")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_add_dissim <- peer_export("phylospatial", "ps_add_dissim")
    ps_regions <- peer_export("phylospatial", "ps_regions")
    peer_linkage_methods <- c(
      UPGMA = "average", Single = "single", Complete = "complete",
      "ward.D" = "ward.D", "ward.D2" = "ward.D2", WPGMA = "mcquitty",
      WPGMC = "median", UPGMC = "centroid"
    )
    region_peer_work <- function() {
      d_region <- biodiv_pairwise_beta(
        B_500, tree = tree_500, metric = "sorensen", n_threads = 1L
      )
      linkage <- select_linkage_fn(d_region)
      best_name <- names(linkage)[which.max(linkage)]
      best_method <- unname(peer_linkage_methods[[best_name]])
      if (!length(best_method) || is.na(best_method)) best_method <- "average"
      pr <- phylo_region_fn(d_region, k = 4L, method = best_method, pol = NULL)
      ps <- ps_make(B_500, tree = tree_500, data_type = "binary", check = FALSE)
      ps <- ps_add_dissim(ps, method = "sorensen", normalize = FALSE)
      list(
        phyloregion = pr,
        linkage = linkage,
        ps_regions = ps_regions(ps, k = 4L, method = best_method)
      )
    }
    b_region_peer <- bench_reps(region_peer_work, n_reps = n_reps_fast)
    b_region_our1 <- bench_reps(
      function() biodiv_bioregions(
        B_500, tree = tree_500, metric = "sorensen", k = 4L,
        clust_method = "average", select_linkage = TRUE,
        compute_indval = FALSE, n_threads = 1L
      ),
      n_reps = length(b_region_peer$times)
    )
    b_region_our8 <- bench_reps(
      function() biodiv_bioregions(
        B_500, tree = tree_500, metric = "sorensen", k = 4L,
        clust_method = "average", select_linkage = TRUE,
        compute_indval = FALSE, n_threads = 8L
      ),
      n_reps = length(b_region_peer$times)
    )
    comembership_agreement <- function(left, right) {
      left <- as.integer(left)
      right <- as.integer(right)
      keep <- is.finite(left) & is.finite(right) & !is.na(left) & !is.na(right)
      if (!any(keep)) return(NA_real_)
      mean(outer(left[keep], left[keep], "==") ==
             outer(right[keep], right[keep], "=="))
    }
    pr_membership <- b_region_peer$value$phyloregion$membership
    pr_cluster <- pr_membership$cluster
    pr_grid <- match(seq_len(nrow(B_500)), as.integer(pr_membership$grids))
    if (anyNA(pr_grid)) pr_grid <- seq_len(nrow(B_500))
    ps_cluster <- as.integer(b_region_peer$value$ps_regions)
    our_cluster <- as.integer(b_region_our1$value$cluster)
    pr_agreement <- comembership_agreement(pr_cluster[pr_grid], our_cluster)
    ps_agreement <- comembership_agreement(ps_cluster, our_cluster)
    thread_diff <- thread_difference(
      b_region_our1$value$cluster, b_region_our8$value$cluster
    )
    add_row(
      task_id = "regions_phyloregion_ps",
      task = "Bioregionalisation (500 sites, k=4) vs phyloregion + phylospatial",
      peer = "phyloregion::phyloregion/select_linkage + phylospatial::ps_regions",
      peer_ver = paste(
        peer_version("phyloregion"), peer_version("phylospatial"), sep = "; "
      ),
      b_peer = b_region_peer, b_our1 = b_region_our1, b_our8 = b_region_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "label-invariant co-membership agreement",
      parity_val = sprintf("phyloregion=%.6f; ps_regions=%.6f", pr_agreement, ps_agreement),
      note = sprintf(
        "Same Sørensen distance and k=4; peer retains linkage selection and phyloregion ordination plus ps_regions workflow; 1T==8T cluster diff=%g",
        thread_diff
      )
    )
  } else {
    add_skip(
      "regions_phyloregion_ps", "Bioregionalisation vs phyloregion + phylospatial",
      "phyloregion/phylospatial", "phyloregion or phylospatial not installed"
    )
  }

  } # End of completed rows 10 through 21.

  # 22. Public CANAPE routes from phyloraster and phylospatial. Both peer
  # routes use 19 randomisations, but their null models, weights and tails are
  # not equivalent. The row therefore reports task_output and only promotes
  # the named observed PE cross-check against the fastbiodiv probability path.
  # Retain the continuous synthetic probabilities for the probability route.
  P_500 <- P_50k[idx_500, colnames(B_500), drop = FALSE]
  dimnames(P_500) <- dimnames(B_500)
  if (requireNamespace("phyloraster", quietly = TRUE) &&
      requireNamespace("SESraster", quietly = TRUE) &&
      requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 22/23: CANAPE routes...\n")
    rast.pe.ses <- peer_export("phyloraster", "rast.pe.ses")
    rast_canape <- peer_export("phyloraster", "canape.rast")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_rand <- peer_export("phylospatial", "ps_rand")
    ps_canape <- peer_export("phylospatial", "ps_canape")
    ps_diversity <- peer_export("phylospatial", "ps_diversity")
    canape_peer_work <- function() {
      set.seed(seed + 501L)
      geo_input <- prepare_phyloraster_inputs(r_500_lonlat, tree_500)
      ses <- rast.pe.ses(
        geo_input$x, tree = tree_500,
        branch.length = geo_input$branch_length,
        branch.length.alt = geo_input$branch_length_alt,
        inv.R = geo_input$inv_R,
        full_tree_metr = TRUE,
        metric = "all",
        spat_alg = getExportedValue("SESraster", "bootspat_str"),
        aleats = 19L,
        cores = 1L,
        overwrite = TRUE
      )
      rast_class <- rast_canape(
        ses[["p.upper.PE"]], ses[["p.upper.PE.alt"]],
        ses[["p.upper.RPE"]], ses[["p.lower.RPE"]]
      )
      ps <- ps_make(
        P_500, tree = tree_500, data_type = "probability",
        check = FALSE, rescale = "raw"
      )
      ps_observed <- ps_diversity(
        ps, metric = c("PE", "RPE", "CE"), spatial = FALSE
      )
      ps_null <- ps_rand(
        ps, metric = c("PE", "RPE", "CE"), fun = "tip_shuffle",
        n_rand = 19L, spatial = FALSE, n_cores = 1L, progress = FALSE
      )
      ps_class <- ps_canape(ps_null, alpha = 0.05)
      list(
        raster_ses = ses, raster_class = rast_class,
        ps_observed = ps_observed, ps_class = ps_class
      )
    }
    b_canape_peer <- bench_reps(canape_peer_work, n_reps = n_reps_fast)
    b_canape_our1 <- bench_reps(
      function() {
        set.seed(seed + 501L)
        list(
          raster = biodiv_canape(
            r_500_lonlat, tree = tree_500, n_rand = 19L,
            burnin_trades = 500L, thin_trades = 100L, n_chains = 1L,
            seed = seed + 501L, n_threads = 1L
          ),
          probability = biodiv_canape_prob(
            P_500, tree = tree_500, clade_rule = "prob_union", n_rand = 19L,
            burnin_trades = 500L, thin_trades = 100L, n_chains = 1L,
            seed = seed + 501L, n_threads = 1L
          )
        )
      },
      n_reps = length(b_canape_peer$times)
    )
    b_canape_our8 <- bench_reps(
      function() {
        set.seed(seed + 501L)
        list(
          raster = biodiv_canape(
            r_500_lonlat, tree = tree_500, n_rand = 19L,
            burnin_trades = 500L, thin_trades = 100L, n_chains = 1L,
            seed = seed + 501L, n_threads = 8L
          ),
          probability = biodiv_canape_prob(
            P_500, tree = tree_500, clade_rule = "prob_union", n_rand = 19L,
            burnin_trades = 500L, thin_trades = 100L, n_chains = 1L,
            seed = seed + 501L, n_threads = 8L
          )
        )
      },
      n_reps = length(b_canape_peer$times)
    )
    phyloraster_pe <- terra::values(
      b_canape_peer$value$raster_ses[["Observed.PE"]], mat = FALSE
    )
    fast_raster_pe <- b_canape_our1$value$raster$cells$PE_obs
    fast_probability_pe <- b_canape_our1$value$probability$cells$PE_obs
    raster_pe_diff <- max_abs_difference(phyloraster_pe, fast_raster_pe)
    ps_pe <- as.numeric(b_canape_peer$value$ps_observed[, "PE"])
    probability_pe_diff <- max_abs_difference(ps_pe, fast_probability_pe)
    thread_diff <- thread_difference(
      b_canape_our1$value$raster$cells$PE_obs,
      b_canape_our8$value$raster$cells$PE_obs
    )
    thread_diff <- max(
      thread_diff,
      thread_difference(
        b_canape_our1$value$probability$cells$PE_obs,
        b_canape_our8$value$probability$cells$PE_obs
      )
    )
    add_row(
      task_id = "canape_phyloraster_ps",
      task = "Raster/probability CANAPE observed PE + 19-null classification (500 x 80)",
      peer = "phyloraster::rast.pe.ses/canape.rast + phylospatial::ps_rand/ps_canape",
      peer_ver = paste(
        peer_version("phyloraster"), peer_version("phylospatial"), sep = "; "
      ),
      b_peer = b_canape_peer, b_our1 = b_canape_our1, b_our8 = b_canape_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "observed PE comparison",
      parity_val = sprintf(
        "raster/phyloraster=%.2e; probability/phylospatial=%.2e",
        raster_pe_diff, probability_pe_diff
      ),
      note = sprintf(
        "Matched n_rand=19; continuous input probabilities retained; fastbiodiv probability nulls quantise occupancy; peer null models/weights/tails differ and CANAPE classes are task output; named observed PE differences include these scopes; 1T==8T PE diff=%.2e",
        thread_diff
      )
    )
  } else {
    add_skip(
      "canape_phyloraster_ps", "CANAPE routes vs phyloraster + phylospatial",
      "phyloraster/SESraster/phylospatial",
      "phyloraster, SESraster or phylospatial not installed"
    )
  }

  # 23. Prioritisation ordering: ps_prioritize greedily adds cells, whereas
  # fastbiodiv CAZ reports a reverse-greedy removal order. Only descriptive
  # rank agreement is reported; the algorithms are not treated as identical.
  if (requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 23/23: Prioritisation ordering...\n")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_prioritize <- peer_export("phylospatial", "ps_prioritize")
    prioritize_peer_work <- function() {
      ps <- ps_make(B_500, tree = tree_500, data_type = "binary", check = FALSE)
      ps_prioritize(
        ps, method = "optimal", n_cores = 1L, spatial = FALSE,
        progress = FALSE
      )
    }
    b_prioritize_peer <- bench_reps(prioritize_peer_work, n_reps = n_reps_fast)
    b_prioritize_our1 <- bench_reps(
      function() biodiv_prioritize(
        B_500, rule = "caz", tree = tree_500, n_threads = 1L
      ),
      n_reps = length(b_prioritize_peer$times)
    )
    b_prioritize_our8 <- bench_reps(
      function() biodiv_prioritize(
        B_500, rule = "caz", tree = tree_500, n_threads = 8L
      ),
      n_reps = length(b_prioritize_peer$times)
    )
    peer_priority <- as.numeric(b_prioritize_peer$value[, "priority"])
    our_priority <- as.numeric(b_prioritize_our1$value$priority_rank)
    keep <- is.finite(peer_priority) & is.finite(our_priority)
    rank_cor <- if (sum(keep) >= 3L) {
      suppressWarnings(stats::cor(-peer_priority[keep], our_priority[keep], method = "spearman"))
    } else {
      NA_real_
    }
    thread_diff <- thread_difference(
      b_prioritize_our1$value$removal_order,
      b_prioritize_our8$value$removal_order
    )
    add_row(
      task_id = "prioritize_ps",
      task = "CAZ prioritisation ordering (500 sites) vs ps_prioritize",
      peer = "phylospatial::ps_prioritize", peer_ver = peer_version("phylospatial"),
      b_peer = b_prioritize_peer, b_our1 = b_prioritize_our1, b_our8 = b_prioritize_our8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "descriptive Spearman rank agreement",
      parity_val = sprintf("rho=%.6f", rank_cor),
      note = sprintf(
        "Peer greedily adds cells; fastbiodiv CAZ reports reverse-greedy removal order; rho aligns higher importance using negative peer addition rank and CAZ priority rank; it is descriptive only; 1T==8T priority diff=%g",
        thread_diff
      )
    )
  } else {
    add_skip(
      "prioritize_ps", "CAZ prioritisation vs ps_prioritize", "phylospatial",
      "phylospatial not installed"
    )
  }

  # 24. Multi-peer phylogenetic SES: phyloregion::PD_ses (250 x 80, 99 tip-shuffle)
  if (requireNamespace("phyloregion", quietly = TRUE)) {
    cat("[fastbiodiv] 24/28: SES.PD vs phyloregion::PD_ses (250 x 80, 99 perms)...\n")
    pr_pd_ses <- peer_export("phyloregion", "PD_ses")
    M_250_sp <- Matrix::Matrix(B_250, sparse = TRUE)
    b_ses_pr <- bench_reps(function() {
      set.seed(1L)
      pr_pd_ses(M_250_sp, tree_250, model = "tipshuffle", reps = 99L)
    }, n_reps = n_reps_fast)
    b_ses_pr1 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = "PD", null_model = "tip_shuffle",
                       n_rand = 99L, seed = 1L, n_threads = 1L)
    }, n_reps = length(b_ses_pr$times))
    b_ses_pr8 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = "PD", null_model = "tip_shuffle",
                       n_rand = 99L, seed = 1L, n_threads = 8L)
    }, n_reps = length(b_ses_pr$times))
    pd_diff_pr <- max_abs_difference(b_ses_pr$value$pd_obs, b_ses_pr1$value$metrics$PD)
    tdiff_pr <- thread_difference(b_ses_pr1$value$metrics$SES_PD, b_ses_pr8$value$metrics$SES_PD)
    stopifnot(pd_diff_pr <= 1e-12, tdiff_pr == 0)
    add_row(
      task_id = "ses_phyloregion",
      task = "Phylo SES: PD (250 x 80, 99 tip-shuffles) vs phyloregion",
      peer = "phyloregion::PD_ses", peer_ver = peer_version("phyloregion"),
      b_peer = b_ses_pr, b_our1 = b_ses_pr1, b_our8 = b_ses_pr8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|obs PD diff|",
      parity_val = sprintf("%.2e", pd_diff_pr),
      note = sprintf("Matched 99 tip-shuffle permutations on identical sparse/cube inputs; 1T==8T SES diff=%.2e", tdiff_pr)
    )
  } else {
    add_skip("ses_phyloregion", "SES.PD vs phyloregion", "phyloregion", "phyloregion not installed")
  }

  # 25. Multi-peer phylogenetic SES: phylospatial::ps_rand (250 x 80, 99 tip-shuffle, PD+PE)
  if (requireNamespace("phylospatial", quietly = TRUE)) {
    cat("[fastbiodiv] 25/28: SES.PD+PE vs phylospatial::ps_rand (250 x 80, 99 perms)...\n")
    ps_make <- peer_export("phylospatial", "phylospatial")
    ps_rand_fn <- peer_export("phylospatial", "ps_rand")
    ps_div_fn <- peer_export("phylospatial", "ps_diversity")
    ps_250 <- ps_make(B_250, tree = tree_250, data_type = "binary", check = FALSE)
    ps_250_obs <- ps_div_fn(ps_250, metric = c("PD", "PE"), spatial = FALSE)
    L_250 <- sum(tree_250$edge.length)
    b_ses_ps <- bench_reps(function() {
      set.seed(1L)
      ps_rand_fn(ps_250, metric = c("PD", "PE"), fun = "tip_shuffle",
                 n_rand = 99L, summary = "zscore", spatial = FALSE, progress = FALSE)
    }, n_reps = n_reps_fast)
    b_ses_ps1 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "PE"), null_model = "tip_shuffle",
                       n_rand = 99L, seed = 1L, n_threads = 1L)
    }, n_reps = length(b_ses_ps$times))
    b_ses_ps8 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "PE"), null_model = "tip_shuffle",
                       n_rand = 99L, seed = 1L, n_threads = 8L)
    }, n_reps = length(b_ses_ps$times))
    pd_diff_ps <- max_abs_difference(ps_250_obs[, "PD"], b_ses_ps1$value$metrics$PD / L_250)
    pe_diff_ps <- max_abs_difference(ps_250_obs[, "PE"], b_ses_ps1$value$metrics$PE / L_250)
    tdiff_ps <- thread_difference(b_ses_ps1$value$metrics$SES_PE, b_ses_ps8$value$metrics$SES_PE)
    stopifnot(pd_diff_ps <= 1e-12, pe_diff_ps <= 1e-12, tdiff_ps == 0)
    add_row(
      task_id = "ses_phylospatial",
      task = "Phylo SES: PD+PE (250 x 80, 99 tip-shuffles) vs phylospatial",
      peer = "phylospatial::ps_rand", peer_ver = peer_version("phylospatial"),
      b_peer = b_ses_ps, b_our1 = b_ses_ps1, b_our8 = b_ses_ps8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|obs PD/PE diff|",
      parity_val = sprintf("PD=%.2e; PE=%.2e", pd_diff_ps, pe_diff_ps),
      note = sprintf("Proportional-scale matched (z-scores scale-invariant); 99 tip-shuffles; 1T==8T diff=%.2e", tdiff_ps)
    )
  } else {
    add_skip("ses_phylospatial", "SES.PD+PE vs phylospatial", "phylospatial", "phylospatial not installed")
  }

  # 26. Multi-peer phylogenetic SES: canaper::cpr_rand_test (250 x 80, 99 Curveball, PD+PE)
  if (requireNamespace("canaper", quietly = TRUE)) {
    cat("[fastbiodiv] 26/28: SES.PD+PE vs canaper::cpr_rand_test (250 x 80, 99 Curveball)...\n")
    cpr_fn <- peer_export("canaper", "cpr_rand_test")
    L_250 <- sum(tree_250$edge.length)
    b_ses_can <- bench_reps(function() {
      set.seed(1L)
      cpr_fn(comm = B_250, phy = tree_250, null_model = "curveball",
             n_reps = 99L, n_iterations = 2000L, metrics = c("pd", "pe"),
             tbl_out = FALSE, quiet = TRUE)
    }, n_reps = n_reps_fast)
    b_ses_can1 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "PE"), null_model = "curveball",
                       n_rand = 99L, burnin_trades = 2000L, thin_trades = 2000L,
                       n_chains = 1L, seed = 1L, n_threads = 1L)
    }, n_reps = length(b_ses_can$times))
    b_ses_can8 <- bench_reps(function() {
      biodiv_ses_phylo(sl_250, tree_250, metrics = c("PD", "PE"), null_model = "curveball",
                       n_rand = 99L, burnin_trades = 2000L, thin_trades = 2000L,
                       n_chains = 8L, seed = 1L, n_threads = 8L)
    }, n_reps = length(b_ses_can$times))
    pd_diff_can <- max_abs_difference(b_ses_can$value[, "pd_obs"], b_ses_can1$value$metrics$PD / L_250)
    pe_diff_can <- max_abs_difference(b_ses_can$value[, "pe_obs"], b_ses_can1$value$metrics$PE / L_250)
    stopifnot(pd_diff_can <= 1e-12, pe_diff_can <= 1e-12)
    add_row(
      task_id = "ses_canaper",
      task = "Phylo SES: PD+PE (250 x 80, 99 Curveball) vs canaper",
      peer = "canaper::cpr_rand_test", peer_ver = peer_version("canaper"),
      b_peer = b_ses_can, b_our1 = b_ses_can1, b_our8 = b_ses_can8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|obs PD/PE diff|",
      parity_val = sprintf("PD=%.2e; PE=%.2e", pd_diff_can, pe_diff_can),
      note = "Matched 198,000 Curveball trades; proportional-scale matched (z-scores scale-invariant)"
    )
  } else {
    add_skip("ses_canaper", "SES.PD+PE vs canaper", "canaper", "canaper not installed")
  }

  # 27. Multi-peer phylogenetic SES: phyloraster::rast.pd.ses (500 x 80 raster, 19 spatial nulls)
  if (requireNamespace("phyloraster", quietly = TRUE) &&
      requireNamespace("SESraster", quietly = TRUE)) {
    cat("[fastbiodiv] 27/28: Raster SES.PD vs phyloraster::rast.pd.ses (500 x 80, 19 nulls)...\n")
    prast_pd_ses <- peer_export("phyloraster", "rast.pd.ses")
    b_ses_prast <- bench_reps(function() {
      set.seed(1L)
      gi <- prepare_phyloraster_inputs(r_500_lonlat, tree_500)
      prast_pd_ses(
        gi$x, tree = tree_500, edge.path = gi$edge_path,
        branch.length = gi$branch_length, full_tree_metr = TRUE,
        spat_alg = getExportedValue("SESraster", "bootspat_str"),
        aleats = 19L
      )
    }, n_reps = n_reps_fast)
    b_ses_prast1 <- bench_reps(function() {
      biodiv_ses_phylo(r_500_lonlat, tree_500, metrics = "PD", null_model = "tip_shuffle",
                       n_rand = 19L, seed = 1L, n_threads = 1L)
    }, n_reps = length(b_ses_prast$times))
    b_ses_prast8 <- bench_reps(function() {
      biodiv_ses_phylo(r_500_lonlat, tree_500, metrics = "PD", null_model = "tip_shuffle",
                       n_rand = 19L, seed = 1L, n_threads = 8L)
    }, n_reps = length(b_ses_prast$times))
    pd_obs_prast <- terra::values(b_ses_prast$value[["Observed.PD"]], mat = FALSE)
    pd_diff_prast <- max_abs_difference(pd_obs_prast, b_ses_prast1$value$metrics$PD)
    tdiff_prast <- thread_difference(b_ses_prast1$value$metrics$SES_PD, b_ses_prast8$value$metrics$SES_PD)
    stopifnot(pd_diff_prast <= 1e-12, tdiff_prast == 0)
    add_row(
      task_id = "ses_phyloraster",
      task = "Raster SES: PD (500 x 80, 19 nulls) vs phyloraster",
      peer = "phyloraster::rast.pd.ses", peer_ver = peer_version("phyloraster"),
      b_peer = b_ses_prast, b_our1 = b_ses_prast1, b_our8 = b_ses_prast8,
      has_8t = TRUE, work_scope = "task_output",
      parity_label = "max|obs PD diff|",
      parity_val = sprintf("%.2e", pd_diff_prast),
      note = sprintf("Matched 19 nulls on SpatRaster; bootspat_str vs tip-shuffle null models differ; 1T==8T diff=%.2e", tdiff_prast)
    )
  } else {
    add_skip("ses_phyloraster", "Raster SES.PD vs phyloraster", "phyloraster", "phyloraster/SESraster not installed")
  }

  # 28. Equal-work functional diversity (FDis + RaoQ) vs fundiversity (10k x 80 x 5 traits)
  if (requireNamespace("fundiversity", quietly = TRUE) &&
      requireNamespace("Matrix", quietly = TRUE)) {
    cat("[fastbiodiv] 28/29: Functional FDis+RaoQ vs fundiversity (10k x 80 x 5)...\n")
    fd_fdis_fn <- peer_export("fundiversity", "fd_fdis")
    fd_raoq_fn <- peer_export("fundiversity", "fd_raoq")
    M_10k_sp <- Matrix::Matrix(B_10k, sparse = TRUE)
    b_fundiv <- bench_reps(function() {
      list(
        fdis = fd_fdis_fn(traits_10k, M_10k_sp),
        raoq = fd_raoq_fn(traits_10k, M_10k_sp)
      )
    }, n_reps = n_reps_fast)
    b_fundiv1 <- bench_reps(function() {
      biodiv_functional(
        B_10k, traits_10k, dist_method = "euclidean",
        scale_traits = FALSE, metrics = c("FDis", "RaoQ"), n_threads = 1L
      )
    }, n_reps = length(b_fundiv$times))
    b_fundiv8 <- bench_reps(function() {
      biodiv_functional(
        B_10k, traits_10k, dist_method = "euclidean",
        scale_traits = FALSE, metrics = c("FDis", "RaoQ"), n_threads = 8L
      )
    }, n_reps = length(b_fundiv$times))
    fdis_diff_fd <- max_abs_difference(b_fundiv$value$fdis$FDis, b_fundiv1$value$metrics$FDis)
    raoq_diff_fd <- max_abs_difference(b_fundiv$value$raoq$Q,    b_fundiv1$value$metrics$RaoQ)
    tdiff_fd <- thread_difference(
      c(b_fundiv1$value$metrics$FDis, b_fundiv1$value$metrics$RaoQ),
      c(b_fundiv8$value$metrics$FDis, b_fundiv8$value$metrics$RaoQ)
    )
    stopifnot(fdis_diff_fd <= 1e-13, raoq_diff_fd <= 1e-13, tdiff_fd == 0)
    add_row(
      task_id = "func_fundiversity",
      task = "Functional div: FDis+RaoQ (10k x 80 x 5 traits) vs fundiversity",
      peer = "fundiversity::fd_fdis + fd_raoq", peer_ver = peer_version("fundiversity"),
      b_peer = b_fundiv, b_our1 = b_fundiv1, b_our8 = b_fundiv8,
      has_8t = TRUE, work_scope = "equal_work",
      parity_label = "max|FDis/RaoQ diff|",
      parity_val = sprintf("FDis=%.2e; RaoQ=%.2e", fdis_diff_fd, raoq_diff_fd),
      note = sprintf("Sparse Matrix input for fundiversity; raw Euclidean traits (scale_traits=FALSE); 1T==8T diff=%.2e", tdiff_fd)
    )
  } else {
    add_skip("func_fundiversity", "Functional FDis+RaoQ vs fundiversity", "fundiversity", "fundiversity or Matrix not installed")
  }

  res <- do.call(rbind, rows)
  res$r_version   <- R.version.string
  res$pkg_version <- as.character(utils::packageVersion("fastbiodiv"))
  reps_df <- if (length(rep_rows)) do.call(rbind, rep_rows) else data.frame()

  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(res, out_csv, row.names = FALSE)
  }
  if (!is.null(reps_csv)) {
    dir.create(dirname(reps_csv), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(reps_df, reps_csv, row.names = FALSE)
  }
  print(res[, c("task_id", "peer", "status", "work_scope", "n_reps",
                "peer_1t_med_s", "our_1t_med_s", "our_8t_med_s", "speedup_1t_med", "speedup_8t_med", "parity_val")])
  stopifnot(nrow(res) == 29L, all(res$status == "OK"))
  invisible(list(summary = res, replicates = reps_df))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  out_f  <- if (length(args) >= 1L) args[1L] else NULL
  reps_f <- if (length(args) >= 2L) args[2L] else NULL
  resume_f <- if (length(args) >= 3L) args[3L] else NULL
  resume_r <- if (length(args) >= 4L) args[4L] else NULL
  run_fastbiodiv_benchmark(out_csv = out_f, reps_csv = reps_f,
    resume_summary = resume_f, resume_replicates = resume_r)
}
