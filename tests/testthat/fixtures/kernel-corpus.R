# Cycle 1 fastbiodiv compiled-kernel probe.
#
# This scratch helper calls every generated Rcpp wrapper once with a compact,
# deterministic fixture.  It is intentionally independent of the package's
# higher-level ecological objects: the returned values are the wrapper outputs,
# not pointers, paths, timings, or other process-specific diagnostics.

cycle1_fastbiodiv_kernels <- function(n_threads = 1L) {
  n_threads <- as.integer(n_threads)
  if (length(n_threads) != 1L || is.na(n_threads) || n_threads < 1L) {
    stop("`n_threads` must be a positive integer.", call. = FALSE)
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(120208L)

  call_cpp <- function(name, ...) {
    getFromNamespace(name, "fastbiodiv")(...)
  }

  # --------------------------------------------------------------------------
  # Small binary cube, phylogeny, traits, and probability fixtures.
  # --------------------------------------------------------------------------
  n_cells <- 4L
  n_sp <- 3L
  occ <- matrix(
    c(
      1L, 1L, 0L,
      1L, 0L, 1L,
      0L, 1L, 1L,
      1L, 1L, 1L
    ),
    nrow = n_cells,
    byrow = TRUE
  )
  bits <- call_cpp("pack_matrix_u64_cpp", occ)

  fut_occ <- occ
  fut_occ[1L, 3L] <- 1L
  fut_occ[2L, 1L] <- 0L
  fut_bits <- call_cpp("pack_matrix_u64_cpp", fut_occ)
  area <- rep(1.0, n_cells)

  # Three tips (0:2), two internal nodes (3:4), and four postorder edges.
  # The edge descendant sets are 1, 2, {1, 2}, and 3.
  tip_to_sp0 <- as.integer(0:2)
  parent0 <- c(3L, 3L, 4L, 4L)
  child0 <- c(0L, 1L, 3L, 2L)
  edge_len <- rep(1.0, 4L)
  po_parent0 <- parent0
  po_child0 <- child0
  edge_child0 <- child0
  n_nodes <- 5L
  edge_bits <- call_cpp(
    "pack_edge_desc_u64_cpp",
    list(1L, 2L, c(1L, 2L), 3L),
    n_sp
  )

  patristic <- matrix(
    c(
      0.0, 2.0, 3.0,
      2.0, 0.0, 3.0,
      3.0, 3.0, 0.0
    ),
    nrow = n_sp,
    byrow = TRUE
  )
  traits <- matrix(
    c(
      1.0, 2.0,
      2.0, 3.0,
      3.0, 4.0
    ),
    nrow = n_sp,
    byrow = TRUE
  )
  dist_mat <- matrix(
    c(
      0.0, 1.0, 2.0,
      1.0, 0.0, 1.5,
      2.0, 1.5, 0.0
    ),
    nrow = n_sp,
    byrow = TRUE
  )
  cophenetic_mat <- patristic

  prob_mat <- matrix(
    c(
      0.8, 0.2, 0.0,
      0.4, 0.7, 0.3,
      0.5, 0.9, 0.1,
      0.1, 0.8, 0.6
    ),
    nrow = n_cells,
    byrow = TRUE
  )
  row_valid_mask <- rep(TRUE, n_cells)
  prob_sp_range <- colSums(prob_mat * area)
  prob_occ <- prob_mat

  neighbourhoods <- list(
    c(1L, 2L),
    c(2L, 3L),
    c(3L, 4L),
    4L
  )
  partial <- c(0.2, 0.3, 0.5)

  # 1024 rows reach the SESAM OpenMP threshold while keeping the input small.
  proba <- matrix(rep(c(0.8, 0.2, 0.4, 0.6, 0.7, 0.3), 512L),
                  ncol = 3L, byrow = TRUE)
  target_richness <- rep(c(1L, 2L), 512L)
  sparse_p <- as.integer(c(0L, cumsum(colSums(proba > 0))))
  sparse_row_idx <- as.integer(unlist(lapply(seq_len(n_sp),
    function(column) which(proba[, column] > 0) - 1L)))
  sparse_x <- unlist(lapply(seq_len(n_sp),
    function(column) proba[proba[, column] > 0, column]))

  # The binary file is an implementation fixture only; its path is not
  # returned and is removed when this probe exits.
  cube_path <- tempfile("cycle1-fastbiodiv-cube-", fileext = ".bin")
  on.exit(unlink(cube_path), add = TRUE)
  writeBin(bits, cube_path)

  # --------------------------------------------------------------------------
  # One semantic call for each generated wrapper in R/RcppExports.R.
  # --------------------------------------------------------------------------
  results <- list(
    evol_rates_epm_cpp = call_cpp(
      "evol_rates_epm_cpp", bits, as.numeric(n_cells), n_sp,
      tip_to_sp0, parent0, child0, edge_len, 3L, n_nodes,
      patristic, as.integer(0:3), 0L, 1L, 8L, 11L, n_threads
    ),
    disparity_epm_cpp = call_cpp(
      "disparity_epm_cpp", bits, as.numeric(n_cells), n_sp,
      traits, as.integer(0:8), 1L, TRUE, n_threads
    ),
    epm_neighbourhoods_cpp = call_cpp(
      "epm_neighbourhoods_cpp", as.integer(1:n_cells), 2L, 2L,
      FALSE, 1L, 0.0, 1.0, 1.0, TRUE
    ),
    beta_disparity_epm_cpp = call_cpp(
      "beta_disparity_epm_cpp", bits, as.numeric(n_cells), n_sp,
      traits, partial, sum(partial), neighbourhoods, 1L, TRUE, n_threads
    ),
    spatial_beta_epm_multisite_cpp = call_cpp(
      "spatial_beta_epm_multisite_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells), 2L, 2L, 1L, FALSE, raw(0), numeric(0), n_threads
    ),
    validate_cube_bits_u64_cpp = call_cpp(
      "validate_cube_bits_u64_cpp", bits, as.numeric(n_cells), n_sp
    ),
    reverse_cube_words_cpp = call_cpp("reverse_cube_words_cpp", bits),
    validate_bitmat_eligibility_cpp = call_cpp("validate_bitmat_eligibility_cpp", bits, bits),
    fastbiodiv_has_openmp_cpp = call_cpp("fastbiodiv_has_openmp_cpp"),
    read_cube_bin_cpp = call_cpp(
      "read_cube_bin_cpp", cube_path, as.numeric(n_cells), n_sp
    ),
    occupied_words_subset_cpp = call_cpp("occupied_words_subset_cpp", bits, n_cells, n_sp, TRUE),
    pack_matrix_u64_cpp = call_cpp("pack_matrix_u64_cpp", occ),
    unpack_species_u64_cpp = call_cpp(
      "unpack_species_u64_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_sp)
    ),
    pack_edge_desc_u64_cpp = call_cpp(
      "pack_edge_desc_u64_cpp", list(1L, 2L, c(1L, 2L), 3L), n_sp
    ),
    alpha_bitset_cpp = call_cpp(
      "alpha_bitset_cpp", bits, as.numeric(n_cells), n_sp, area,
      TRUE, edge_bits, edge_len, TRUE, c(4.0, 5.0, 6.0), FALSE, n_threads
    ),
    beta_temporal_cpp = call_cpp(
      "beta_temporal_cpp", bits, fut_bits, as.numeric(n_cells), n_sp,
      TRUE, edge_bits, edge_len, FALSE, 0L, n_threads
    ),
    curveball_step_cpp = call_cpp(
      "curveball_step_cpp", bits, n_cells, n_sp, 2L, 101L
    ),
    canape_curveball_cpp = call_cpp(
      "canape_curveball_cpp", bits, n_cells, n_sp, area, edge_bits,
      edge_len, edge_len, 8L, 1L, 1L, 8L, 11L, n_threads
    ),
    fragmentation_uf_cpp = call_cpp(
      "fragmentation_uf_cpp", bits, as.numeric(n_cells), n_sp, 1L,
      as.integer(1:n_cells), 2L, 2L, 100.0, 100.0, 4L, FALSE, n_threads
    ),
    gstar_csr_cpp = call_cpp(
      "gstar_csr_cpp", c(1.0, 2.0, 3.0, 4.0), as.integer(1:n_cells),
      2L, 2L, 4L, TRUE, 2L, 12L, n_threads
    ),
    fair_proportion_ed_cpp = call_cpp(
      "fair_proportion_ed_cpp", parent0, child0, edge_len, 3L, 2L
    ),
    sesam_prr_cpp = call_cpp(
      "sesam_prr_cpp", proba, target_richness, 1L, 19, n_threads, 0.0
    ),
    sesam_prr_sparse_cpp = call_cpp(
      "sesam_prr_sparse_cpp", sparse_p, sparse_row_idx, sparse_x,
      1024L, 3L, target_richness, 1L, 19, n_threads, 0.0
    ),
    pairwise_beta_u64_cpp = call_cpp(
      "pairwise_beta_u64_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells), FALSE, raw(0), numeric(0), 0L, n_threads
    ),
    spatial_beta_window_cpp = call_cpp(
      "spatial_beta_window_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells), 2L, 2L, 1L, FALSE, raw(0), numeric(0), 0L,
      n_threads
    ),
    ses_phylo_cpp = call_cpp(
      "ses_phylo_cpp", bits, n_cells, n_sp, area, edge_bits, edge_len,
      cophenetic_mat, TRUE, TRUE, TRUE, TRUE, 0L, 8L, 1L, 1L, 8L, 23L,
      n_threads
    ),
    functional_traits_cpp = call_cpp(
      "functional_traits_cpp", bits, as.numeric(n_cells), n_sp, traits,
      traits, dist_mat, TRUE, TRUE, TRUE, n_threads
    ),
    fastbiodiv_simd_info_cpp = call_cpp("fastbiodiv_simd_info_cpp"),
    fastbiodiv_set_simd_force_scalar_cpp = call_cpp("fastbiodiv_set_simd_force_scalar_cpp", FALSE),
    canape_curveball_v3_cpp = call_cpp(
      "canape_curveball_v3_cpp", bits, n_cells, n_sp, area, tip_to_sp0,
      po_parent0, po_child0, edge_child0, n_nodes, edge_len, edge_len,
      8L, 1L, 1L, 8L, 29L, n_threads
    ),
    ses_phylo_v3_cpp = call_cpp(
      "ses_phylo_v3_cpp", bits, n_cells, n_sp, area, tip_to_sp0,
      po_parent0, po_child0, edge_child0, n_nodes, edge_len,
      cophenetic_mat, TRUE, TRUE, TRUE, TRUE, 0L, 8L, 1L, 1L, 8L, 31L,
      n_threads
    ),
    bioregions_k_diag_cpp = call_cpp(
      "bioregions_k_diag_cpp",
      matrix(
        c(
          0.0, 1.0, 2.0, 3.0,
          1.0, 0.0, 1.5, 2.5,
          2.0, 1.5, 0.0, 1.0,
          3.0, 2.5, 1.0, 0.0
        ),
        nrow = 4L,
        byrow = TRUE
      ),
      cbind(c(1L, 1L, 2L, 2L), c(1L, 1L, 2L, 3L)),
      c(2L, 3L), n_threads
    ),
    bioregions_assign_proto_cpp = call_cpp(
      "bioregions_assign_proto_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells), as.integer(1:n_cells), c(1L, 1L, 2L, 2L),
      2L, TRUE, n_threads
    ),
    zeta_u64_cpp = call_cpp(
      "zeta_u64_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells), 3L, 64L, 1L, 37L, n_threads
    ),
    dijkstra_corridor_cpp = call_cpp(
      "dijkstra_corridor_cpp", c(1.0, 2.0, 3.0, 4.0), 2L, 2L,
      c(1000.0, 1000.0), 1000.0, 1L, 4L
    ),
    alpha_prob_cpp = call_cpp(
      "alpha_prob_cpp", prob_mat, area, row_valid_mask, FALSE,
      integer(0), integer(0), integer(0), integer(0), 0L, numeric(0),
      0L, FALSE, 0L, FALSE, n_threads
    ),
    alpha_prob_pass1_chunk_cpp = call_cpp(
      "alpha_prob_pass1_chunk_cpp", prob_mat, area, row_valid_mask, FALSE,
      integer(0), integer(0), integer(0), integer(0), 0L, 0L, 0L, n_threads
    ),
    alpha_prob_pass2_chunk_cpp = call_cpp(
      "alpha_prob_pass2_chunk_cpp", prob_mat, row_valid_mask, prob_sp_range,
      numeric(0), FALSE, integer(0), integer(0), integer(0), integer(0),
      0L, numeric(0), 0L, FALSE, 0L, FALSE, n_threads
    ),
    canape_prob_quantize_cpp = call_cpp(
      "canape_prob_quantize_cpp", prob_occ, area, tip_to_sp0, po_parent0,
      po_child0, edge_child0, n_nodes, edge_len, edge_len, 0L, 3L, 0L,
      8L, 1L, 1L, 8L, 41L, n_threads
    ),
    quantize_trade_step_cpp = call_cpp(
      "quantize_trade_step_cpp",
      matrix(c(0L, 1L, 2L, 1L, 2L, 0L, 2L, 0L, 1L), nrow = 3L, byrow = TRUE),
      3L, 1L, 43L
    ),
    canape_rpd_v4_cpp = call_cpp(
      "canape_rpd_v4_cpp", bits, n_cells, n_sp, area, tip_to_sp0,
      po_parent0, po_child0, edge_child0, n_nodes, edge_len, edge_len,
      8L, 1L, 1L, 8L, 47L, n_threads
    ),
    canape_convergence_cpp = call_cpp(
      "canape_convergence_cpp", bits, n_cells, n_sp, c(0L, 1L, 2L),
      8L, 53L, n_threads
    ),
    ses_phylo_spatial_null_cpp = call_cpp(
      "ses_phylo_spatial_null_cpp", bits, n_cells, n_sp, area,
      c(0L, 0L, 1L, 1L), c(0L, 1L, 0L, 1L), 2L, 2L, 1L, tip_to_sp0,
      po_parent0, po_child0, edge_child0, n_nodes, edge_len,
      cophenetic_mat, TRUE, TRUE, TRUE, TRUE, TRUE, 8L, 1L, 1L, 8L, 59L,
      n_threads
    ),
    bioregions_fuzzy_gom_cpp = call_cpp(
      "bioregions_fuzzy_gom_cpp", bits, as.numeric(n_cells), n_sp,
      as.integer(1:n_cells),
      matrix(c(0.8, 0.2, 0.1, 0.2, 0.8, 0.9), nrow = 2L, byrow = TRUE),
      2.0, n_threads
    ),
    bioregions_fuzzy_dist_cpp = call_cpp(
      "bioregions_fuzzy_dist_cpp",
      matrix(c(0.1, 0.8, 0.4, 0.2, 0.7, 0.3, 0.2, 0.6), nrow = 4L, byrow = TRUE),
      as.numeric(n_cells), as.integer(1:n_cells), 2.0, n_threads
    ),
    phylogeography_kde_grid_cpp = call_cpp(
      "phylogeography_kde_grid_cpp", c(0.5, 2.5), c(0.5, 2.5),
      3L, 3L, 0.0, 3.0, 0.0, 3.0, rep(1.0, 3L), 1.0, 1.0,
      rep(TRUE, 9L), n_threads
    ),
    # Keep workspace metadata identical even when free host RAM changes.
    canape_multiphylo_v5_cpp = call_cpp(
      "canape_multiphylo_v5_cpp", bits, n_cells, n_sp, area,
      list(tip_to_sp0, tip_to_sp0), list(po_parent0, po_parent0),
      list(po_child0, po_child0), list(edge_child0, edge_child0),
      c(n_nodes, n_nodes), list(edge_len, edge_len * 1.5),
      list(edge_len, edge_len * 1.5), TRUE, 8L, 1L, 1L, 8L,
      0.05, 0.01, TRUE, 2L, 61L, n_threads, ram_budget_mb = 256
    ),
    canape_prob_multiphylo_v5_cpp = call_cpp(
      "canape_prob_multiphylo_v5_cpp", prob_occ, area,
      list(tip_to_sp0, tip_to_sp0), list(po_parent0, po_parent0),
      list(po_child0, po_child0), list(edge_child0, edge_child0),
      c(n_nodes, n_nodes), list(edge_len, edge_len * 1.5),
      list(edge_len, edge_len * 1.5), 0L, 3L, 0L, 8L, 1L, 1L, 8L,
      0.05, 0.01, TRUE, 2L, 67L, n_threads, ram_budget_mb = 256
    ),
    ses_phylo_multiphylo_v5_cpp = call_cpp(
      "ses_phylo_multiphylo_v5_cpp", bits, n_cells, n_sp, area,
      c(0L, 0L, 1L, 1L), c(0L, 1L, 0L, 1L), 2L, 2L, 1L, TRUE,
      list(tip_to_sp0, tip_to_sp0), list(po_parent0, po_parent0),
      list(po_child0, po_child0), list(edge_child0, edge_child0),
      c(n_nodes, n_nodes), list(edge_len, edge_len * 1.5),
      list(cophenetic_mat, cophenetic_mat * 1.5),
      TRUE, TRUE, TRUE, TRUE, 2L, 8L, 1L, 1L, 8L, TRUE, 2L, 71L, n_threads,
      ram_budget_mb = 256
    ),
    grouped_trade_step_cpp = call_cpp(
      "grouped_trade_step_cpp", occ, 2L, 1L, c(0L, 0L, 1L, 1L), 2L,
      numeric(0), numeric(0), 0.0, 0.0, 10L, 73L
    ),
    exact_poly_cell_frac_cpp = call_cpp(
      "exact_poly_cell_frac_cpp",
      c(0.25, 1.75, 1.75, 0.25, 0.25),
      c(0.25, 0.25, 1.75, 1.75, 0.25),
      1L, 5L, FALSE, 2L, 2L, 0.0, 2.0, 1.0, 1.0, n_threads
    ),
    exact_pa_coverage_cpp = call_cpp(
      "exact_pa_coverage_cpp",
      sf::st_sfc(sf::st_polygon(list(rbind(
        c(0.15, 0.15), c(1.85, 0.15), c(1.85, 1.85), c(0.15, 1.85), c(0.15, 0.15)
      )))),
      list(sf::st_sfc(
        sf::st_polygon(list(rbind(
          c(0.25, 0.25), c(1.50, 0.25), c(1.50, 1.25), c(0.25, 1.25), c(0.25, 0.25)
        ))),
        sf::st_polygon(list(rbind(
          c(0.75, 0.75), c(1.95, 0.75), c(1.95, 1.75), c(0.75, 1.75), c(0.75, 0.75)
        )))
      )),
      2L, 2L, 0.0, 2.0, 1.0, 1.0, n_threads
    ),
    biodiv_gower_cpp = call_cpp(
      "biodiv_gower_cpp", matrix(c(1, 2, 3, 1, 2, 2), 3L, 2L),
      c(1L, 2L), c(2.0, 1.0), TRUE, n_threads
    ),
    ses_functional_packed_cpp = call_cpp(
      "ses_functional_packed_cpp", bits, n_cells, n_sp, character(), TRUE,
      traits, traits, dist_mat, area, list(0L, 1L, c(0L, 1L), 2L), edge_len,
      TRUE, TRUE, TRUE, TRUE, TRUE, 2L, 97L
    ),
    ses_functional_cpp = call_cpp(
      "ses_functional_cpp",
      occ, list(), TRUE, traits, traits, dist_mat, area,
      list(0L, 1L, c(0L, 1L), 2L), edge_len,
      TRUE, TRUE, TRUE, TRUE, TRUE, 2L, 97L, n_threads
    )
  )

  wrapper_names <- c(
    "evol_rates_epm_cpp", "disparity_epm_cpp", "epm_neighbourhoods_cpp", "beta_disparity_epm_cpp",
    "spatial_beta_epm_multisite_cpp", "validate_cube_bits_u64_cpp",
    "reverse_cube_words_cpp", "validate_bitmat_eligibility_cpp",
    "fastbiodiv_has_openmp_cpp", "read_cube_bin_cpp", "occupied_words_subset_cpp", "pack_matrix_u64_cpp",
    "unpack_species_u64_cpp", "pack_edge_desc_u64_cpp", "alpha_bitset_cpp",
    "beta_temporal_cpp", "curveball_step_cpp", "canape_curveball_cpp",
    "fragmentation_uf_cpp", "gstar_csr_cpp",
    "fair_proportion_ed_cpp", "sesam_prr_cpp", "sesam_prr_sparse_cpp",
    "pairwise_beta_u64_cpp", "spatial_beta_window_cpp", "ses_phylo_cpp",
    "functional_traits_cpp",
    "fastbiodiv_simd_info_cpp", "fastbiodiv_set_simd_force_scalar_cpp", "canape_curveball_v3_cpp", "ses_phylo_v3_cpp",
    "bioregions_k_diag_cpp", "bioregions_assign_proto_cpp", "zeta_u64_cpp",
    "dijkstra_corridor_cpp",
    "alpha_prob_cpp", "alpha_prob_pass1_chunk_cpp",
    "alpha_prob_pass2_chunk_cpp", "canape_prob_quantize_cpp",
    "quantize_trade_step_cpp", "canape_rpd_v4_cpp", "canape_convergence_cpp",
    "ses_phylo_spatial_null_cpp",
    "bioregions_fuzzy_gom_cpp",
    "bioregions_fuzzy_dist_cpp", "phylogeography_kde_grid_cpp",
    "canape_multiphylo_v5_cpp", "canape_prob_multiphylo_v5_cpp",
    "ses_phylo_multiphylo_v5_cpp", "grouped_trade_step_cpp",
    "exact_poly_cell_frac_cpp", "exact_pa_coverage_cpp",
    "biodiv_gower_cpp", "ses_functional_packed_cpp", "ses_functional_cpp"
  )
  if (!identical(names(results), wrapper_names)) {
    stop("The kernel probe did not return the complete generated-wrapper set.", call. = FALSE)
  }
  results
}
