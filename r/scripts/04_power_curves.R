# Stage 4: rejection rate as a function of the sample size. The thesis
# tests and the HKM test on the same samples (the DGC test is left out here:
# its half-space median costs about 0.2 s per sample at n = 400, which would
# put this stage far over the time budget). To keep the stage near 1.5 hours
# on 12 cores the grid is coarse (n doubling from 25), with 500 replications
# per point, 500 bootstrap samples for d = 2 and 200 for d = 5, and 200
# sign-change samples for HKM.
#
# Run from the r/ folder: Rscript scripts/04_power_curves.R
for (f in list.files("R", full.names = TRUE)) source(f)

reps <- as.integer(Sys.getenv("SYMTEST_REPS", "500"))
seed <- 40000000L
grid <- list(
  `2` = list(n = c(25, 50, 100, 200, 400), B = 500, scenarios = c("S3", "A2", "A3", "A5", "A7", "A8", "S6")),
  `5` = list(n = c(25, 50, 100, 200), B = 200, scenarios = c("S3", "A2", "A3", "A5", "A8", "S6"))
)
design <- purrr::imap(grid, function(g, d) {
  tidyr::expand_grid(scenario = g$scenarios, n = g$n) |>
    dplyr::mutate(d = as.integer(d), B = g$B)
}) |>
  purrr::list_rbind() |>
  dplyr::mutate(
    cell = dplyr::row_number(), tests = list(c("central", "angular", "hkm")),
    B_compare = 200, reps = reps, .before = 1
  )

started <- Sys.time()
res <- run_design(design, seed) |> angular_names()
summary <- summarise_rejections(res)
write_result(summary, "power_curves.csv")

write_run_info("04_power_curves", list(
  reps = reps, alpha = 0.05, grid = grid, hkm_sign_change_samples = 200,
  seed = sprintf("%d + 100000 * cell + replication", seed),
  minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
))
