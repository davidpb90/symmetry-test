# Stage 1: replication of Tables 5.1-5.8 at the thesis's settings: 100
# replications per scenario; d = 2 with n = 100 and 200 and 1,000 bootstrap
# samples; d = 5 with n = 50 and 200 bootstrap samples; 5% level. Each
# sample is tested for central and angular symmetry (and, for d = 2, with
# the 2016 script's steps).
#
# Run from the r/ folder: Rscript scripts/01_replication.R
for (f in list.files("R", full.names = TRUE)) source(f)

reps <- as.integer(Sys.getenv("SYMTEST_REPS", "100"))
seed <- 10000000L
tests_d2 <- c("central", "angular", "code2016_central", "code2016_angular")
tests_d5 <- c("central", "angular")
design <- thesis_design(reps, tests_d2, tests_d5)

started <- Sys.time()
res <- run_design(design, seed) |> angular_names()
summary <- summarise_rejections(res)
write_result(summary, "replication_rejections.csv")

comparison <- thesis_tables |>
  dplyr::left_join(
    dplyr::filter(summary, .data$variant == "thesis"),
    by = c("test", "d", "scenario", "n")
  ) |>
  dplyr::left_join(
    summary |>
      dplyr::filter(.data$variant == "code2016") |>
      dplyr::mutate(test = sub("code2016_", "", .data$test)) |>
      dplyr::select("test", "d", "scenario", "n", code2016 = "rejection"),
    by = c("test", "d", "scenario", "n")
  ) |>
  dplyr::select("table", "test", "d", "scenario", "n", "thesis", rerun = "rejection", "mc_se", "code2016")
write_result(comparison, "replication_vs_thesis.csv")

write_run_info("01_replication", list(
  reps = reps, alpha = 0.05, settings = thesis_settings,
  seed = sprintf("%d + 100000 * cell + replication", seed),
  minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
))
