test_that("T00 sparse SESAM processes every row when OpenMP limits the team", {
  skip_on_cran()
  skip_if_not_installed("Matrix")
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  libraries <- paste(capture.output(dput(.libPaths())), collapse = "")
  writeLines(c(
    paste0(".libPaths(", libraries, ")"),
    "library(fastbiodiv)",
    "prob <- Matrix::sparseMatrix(i = seq_len(1024L), j = rep(seq_len(8L), 128L), x = 0.9, dims = c(1024L, 8L))",
    "one <- biodiv_sesam_prr(prob, sr = rep(1L, 1024L), n_threads = 1L, return_sparse = TRUE)",
    "four <- biodiv_sesam_prr(prob, sr = rep(1L, 1024L), n_threads = 4L, return_sparse = TRUE)",
    "stopifnot(identical(one, four), all(Matrix::rowSums(four) == 1))"
  ), script)
  executable <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  variables <- c("OMP_THREAD_LIMIT", "OMP_NUM_THREADS", "OMP_DYNAMIC")
  previous <- Sys.getenv(variables, unset = NA_character_)
  on.exit({
    Sys.unsetenv(variables[is.na(previous)])
    restore <- as.list(previous[!is.na(previous)])
    if (length(restore)) do.call(Sys.setenv, restore)
  }, add = TRUE)
  Sys.setenv(OMP_THREAD_LIMIT = "1", OMP_NUM_THREADS = "4", OMP_DYNAMIC = "FALSE")
  output <- system2(executable, c("--vanilla", shQuote(script)),
                    stdout = TRUE, stderr = TRUE)
  status <- attr(output, "status")
  expect_true(is.null(status) || identical(status, 0L), info = paste(output, collapse = "\n"))
})
