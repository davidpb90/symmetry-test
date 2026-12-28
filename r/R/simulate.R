# Monte Carlo driver: draw a sample per replication, apply every requested
# test to that same sample, and summarise rejection rates.

#' Run one Monte Carlo replication.
#'
#' @param scenario scenario name
#' @param d dimension
#' @param n sample size
#' @param tests character vector, any of "central", "angular" (the thesis
#'   tests), "hkm", "dgc" (comparison tests), "code2016_central",
#'   "code2016_angular" (the 2016 script's steps, d = 2)
#' @param B bootstrap samples for the thesis tests and the 2016 variant
#' @param B_compare reference samples for the comparison tests
#' @param seed RNG seed of this replication
#' @return tibble: test, variant, statistic, critical, reject, p_value
run_replication <- function(scenario, d, n, tests, B, B_compare = B, seed) {
  set.seed(seed)
  x <- sample_scenario(scenario, n, d)
  purrr::map(tests, function(test) {
    res <- switch(test,
      central = symmetry_test(x, "central", B = B),
      angular = symmetry_test(x, "angular", B = B),
      hkm = hkm_test(x, B = B_compare),
      dgc = dgc_test(x, B = B_compare),
      code2016_central = code2016_test(x, "central", B = B),
      code2016_angular = code2016_test(x, "angular", B = B),
      stop("unknown test ", test)
    )
    dplyr::mutate(res, test = test, .before = 1)
  }) |>
    purrr::list_rbind()
}

#' Run a design of Monte Carlo cells in parallel.
#'
#' Replication r of cell i uses seed base_seed + 100000 * i + r, so any cell
#' can be re-run on its own. Stage base seeds are 10^7 apart (stage k uses
#' k * 10^7), so no two stages share a seed.
#'
#' @param design tibble with columns cell (integer id), scenario, d, n,
#'   tests (list column), B, B_compare, reps
#' @param base_seed integer
#' @return tibble with one row per replication and test variant
run_design <- function(design, base_seed) {
  jobs <- purrr::pmap(design, function(cell, scenario, d, n, tests, B, B_compare, reps, ...) {
    purrr::map(seq_len(reps), function(r) {
      list(
        cell = cell, scenario = scenario, d = d, n = n, tests = tests,
        B = B, B_compare = B_compare, rep = r,
        seed = base_seed + 100000L * cell + r
      )
    })
  }) |>
    purrr::list_flatten()
  out <- mc_map(jobs, function(j) {
    run_replication(j$scenario, j$d, j$n, j$tests, j$B, j$B_compare, j$seed) |>
      dplyr::mutate(cell = j$cell, scenario = j$scenario, d = j$d, n = j$n, rep = j$rep, .before = 1)
  })
  purrr::list_rbind(out)
}

#' Rejection rate per cell, test and variant, with its Monte Carlo
#' standard error sqrt(p (1 - p) / R).
summarise_rejections <- function(reps) {
  reps |>
    dplyr::summarise(
      reps = dplyr::n(),
      rejection = mean(.data$reject),
      mc_se = sqrt(.data$rejection * (1 - .data$rejection) / .data$reps),
      .by = c("scenario", "d", "n", "test", "variant")
    )
}
