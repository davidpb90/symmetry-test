# Stage 2: the same tables with 1,000 replications per scenario (thesis
# settings otherwise) and Monte Carlo standard errors, plus the extension
# scenario S6 (angularly symmetric about its mean, not centrally symmetric).
# About 1.5 hours on 12 cores.
#
# Run from the r/ folder: Rscript scripts/02_extension.R
for (f in list.files("R", full.names = TRUE)) source(f)

reps <- as.integer(Sys.getenv("SYMTEST_REPS", "1000"))
seed <- 20000000L
tests_d2 <- c("central", "angular", "code2016_central", "code2016_angular")
tests_d5 <- c("central", "angular")
design <- thesis_design(reps, tests_d2, tests_d5, extra = "S6")

started <- Sys.time()
res <- run_design(design, seed) |> angular_names()
summary <- summarise_rejections(res)
write_result(summary, "extension_rejections.csv")

write_run_info("02_extension", list(
  reps = reps, alpha = 0.05, settings = thesis_settings, extra_scenarios = "S6",
  seed = sprintf("%d + 100000 * cell + replication", seed),
  minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
))
