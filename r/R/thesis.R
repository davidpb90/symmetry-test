# Rejection rates reported in Tables 5.1-5.8 of the thesis (100 replications
# each; levels in % converted to proportions).

thesis_tables <- tibble::tribble(
  ~table, ~test, ~d, ~scenario, ~n, ~thesis,
  "5.1", "central", 2, "S1", 100, 0.03, "5.1", "central", 2, "S1", 200, 0.04,
  "5.1", "central", 2, "S2", 100, 0.04, "5.1", "central", 2, "S2", 200, 0.05,
  "5.1", "central", 2, "S3", 100, 0.05, "5.1", "central", 2, "S3", 200, 0.02,
  "5.1", "central", 2, "S4", 100, 0.00, "5.1", "central", 2, "S4", 200, 0.00,
  "5.2", "central", 2, "A1", 100, 0.92, "5.2", "central", 2, "A1", 200, 0.96,
  "5.2", "central", 2, "A2", 100, 0.87, "5.2", "central", 2, "A2", 200, 0.91,
  "5.2", "central", 2, "A3", 100, 0.45, "5.2", "central", 2, "A3", 200, 0.81,
  "5.2", "central", 2, "A4", 100, 1.00, "5.2", "central", 2, "A4", 200, 1.00,
  "5.2", "central", 2, "A5", 100, 0.98, "5.2", "central", 2, "A5", 200, 0.99,
  "5.2", "central", 2, "A6", 100, 0.99, "5.2", "central", 2, "A6", 200, 1.00,
  "5.2", "central", 2, "A7", 100, 0.13, "5.2", "central", 2, "A7", 200, 0.13,
  "5.2", "central", 2, "A8", 100, 0.87, "5.2", "central", 2, "A8", 200, 1.00,
  "5.3", "central", 5, "S1", 50, 0.01,
  "5.3", "central", 5, "S2", 50, 0.00,
  "5.3", "central", 5, "S3", 50, 0.05,
  "5.4", "central", 5, "A1", 50, 1.00,
  "5.4", "central", 5, "A2", 50, 0.65,
  "5.4", "central", 5, "A3", 50, 0.14,
  "5.4", "central", 5, "A4", 50, 1.00,
  "5.4", "central", 5, "A5", 50, 0.90,
  "5.4", "central", 5, "A8", 50, 0.55,
  "5.5", "angular", 2, "S1", 100, 0.05, "5.5", "angular", 2, "S1", 200, 0.03,
  "5.5", "angular", 2, "S2", 100, 0.02, "5.5", "angular", 2, "S2", 200, 0.01,
  "5.5", "angular", 2, "S3", 100, 0.05, "5.5", "angular", 2, "S3", 200, 0.04,
  "5.5", "angular", 2, "S4", 100, 0.03, "5.5", "angular", 2, "S4", 200, 0.03,
  "5.5", "angular", 2, "S5", 100, 0.01, "5.5", "angular", 2, "S5", 200, 0.00,
  "5.6", "angular", 2, "A1", 100, 0.74, "5.6", "angular", 2, "A1", 200, 0.97,
  "5.6", "angular", 2, "A2", 100, 0.13, "5.6", "angular", 2, "A2", 200, 0.19,
  "5.6", "angular", 2, "A3", 100, 0.05, "5.6", "angular", 2, "A3", 200, 0.09,
  "5.6", "angular", 2, "A4", 100, 0.78, "5.6", "angular", 2, "A4", 200, 0.99,
  "5.6", "angular", 2, "A5", 100, 0.46, "5.6", "angular", 2, "A5", 200, 0.44,
  "5.6", "angular", 2, "A6", 100, 0.98, "5.6", "angular", 2, "A6", 200, 1.00,
  "5.6", "angular", 2, "A7", 100, 0.06, "5.6", "angular", 2, "A7", 200, 0.10,
  "5.7", "angular", 5, "S1", 50, 0.03,
  "5.7", "angular", 5, "S2", 50, 0.01,
  "5.7", "angular", 5, "S3", 50, 0.04,
  "5.7", "angular", 5, "S5", 50, 0.03,
  "5.8", "angular", 5, "A1", 50, 0.77,
  "5.8", "angular", 5, "A2", 50, 0.25,
  "5.8", "angular", 5, "A3", 50, 0.13,
  "5.8", "angular", 5, "A4", 50, 0.85,
  "5.8", "angular", 5, "A5", 50, 0.38
)

#' Scenarios of chapter 5 by dimension (A8 is run once and reported as S5
#' for the angular test).
thesis_scenarios <- list(
  `2` = c("S1", "S2", "S3", "S4", paste0("A", 1:8)),
  `5` = c("S1", "S2", "S3", paste0("A", 1:5), "A8")
)

#' Thesis settings per dimension: sample sizes and bootstrap samples.
thesis_settings <- tibble::tibble(d = c(2, 2, 5), n = c(100, 200, 50), B = c(1000, 1000, 200))

#' Rename A8 to S5 in angular-test rows, as the thesis does.
angular_names <- function(df) {
  dplyr::mutate(df, scenario = dplyr::if_else(
    .data$scenario == "A8" & .data$test %in% c("angular", "code2016_angular", "dgc"),
    "S5", .data$scenario
  ))
}

#' Design for the thesis scenarios (and optional extras) at thesis settings.
thesis_design <- function(reps, tests_d2, tests_d5, extra = character(), first_cell = 1L) {
  out <- purrr::pmap(thesis_settings, function(d, n, B) {
    tests <- if (d == 2) tests_d2 else tests_d5
    tibble::tibble(
      scenario = c(thesis_scenarios[[as.character(d)]], extra),
      d = d, n = n, B = B, tests = list(tests)
    )
  }) |>
    purrr::list_rbind()
  dplyr::mutate(out, cell = first_cell - 1L + dplyr::row_number(), B_compare = .data$B, reps = reps, .before = 1)
}
