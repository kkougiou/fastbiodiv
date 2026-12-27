# Validation scripts rely on these three internal helpers and their exact defaults.
# Changing the reference contract requires explicit author approval.

test_that("Internal helper names and formals match the validation contract", {
  frozen_contract <- list(
    curveball_step_cpp     = c(bits_raw = "", n_occ = "", n_sp = "", n_trades = "", seed = "123L"),
    pack_matrix_u64_cpp    = c(mat = ""),
    unpack_species_u64_cpp = c(bits_raw = "", n_cells_d = "", n_sp = "", sp_idx_1based = "")
  )

  ns <- asNamespace("fastbiodiv")
  for (sym in names(frozen_contract)) {
    fn <- get0(sym, envir = ns, inherits = FALSE)
    expect_true(is.function(fn), info = sprintf("Missing frozen internal helper: %s", sym))
    fm <- formals(fn)
    got <- vapply(fm, function(v) paste(deparse(v), collapse = ""), character(1L))
    expect_identical(got, frozen_contract[[sym]], info = sprintf("Formals drifted for frozen helper: %s", sym))
  }
})
