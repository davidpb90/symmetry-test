# Small helpers shared by the stage scripts.

results_dir <- function(...) file.path("results", ...)

#' Number of worker processes; all cores unless SYMTEST_CORES is set.
n_cores <- function() {
  as.integer(Sys.getenv("SYMTEST_CORES", parallel::detectCores()))
}

#' parallel::mclapply that fails loudly: stops with the first worker error
#' instead of silently returning try-error objects.
mc_map <- function(x, f) {
  out <- parallel::mclapply(x, f, mc.cores = n_cores(), mc.preschedule = FALSE)
  # a worker that dies (signal, out of memory) leaves NULL, not a try-error
  bad <- vapply(out, function(o) is.null(o) || inherits(o, "try-error"), logical(1))
  if (any(bad)) {
    stop(sum(bad), " of ", length(out), " jobs failed; first error: ", format(out[[which(bad)[1]]]))
  }
  out
}

#' Record a stage's parameters, package versions and timing in
#' results/run.json (merged with what earlier stages wrote).
write_run_info <- function(stage, params = list()) {
  path <- results_dir("run.json")
  info <- if (file.exists(path)) jsonlite::read_json(path) else list()
  pkgs <- c(
    "dplyr", "tidyr", "readr", "purrr", "tibble", "ggplot2", "mrfDepth",
    "testthat", "jsonlite", "svglite"
  )
  info$r_version <- R.version.string
  info$packages <- as.list(vapply(pkgs, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  }, character(1)))
  info$stages[[stage]] <- c(list(finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), params)
  jsonlite::write_json(info, path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}

#' Write a tidy CSV; non-integer numbers are rounded to 6 significant digits.
write_result <- function(df, name) {
  round_frac <- function(x) {
    if (all(x == round(x), na.rm = TRUE)) x else signif(x, 6)
  }
  df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.double), round_frac))
  readr::write_csv(df, results_dir(name), na = "")
  invisible(df)
}

#' Read a CSV from results/.
read_result <- function(name) {
  readr::read_csv(results_dir(name), show_col_types = FALSE)
}
