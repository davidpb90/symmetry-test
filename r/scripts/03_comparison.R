# Stage 3: comparison with established tests on the same samples: Henze,
# Klar and Meintanis (2003) for central symmetry and Dutta, Ghosh and
# Chaudhuri (2011) for angular symmetry, next to the thesis tests, at the
# thesis's sample sizes. The half-space median is the costly step (about
# 47 ms per sample at n = 200, d = 2, against about 1 s for both thesis
# tests together), so this stage is reduced to 400 replications per
# scenario and 200 reference samples for both comparison tests (the thesis
# tests keep their bootstrap sizes). About 2.5 hours on 12 cores.
#
# Run from the r/ folder: Rscript scripts/03_comparison.R
for (f in list.files("R", full.names = TRUE)) source(f)

reps <- as.integer(Sys.getenv("SYMTEST_REPS", "200"))
b_compare <- as.integer(Sys.getenv("SYMTEST_B_COMPARE", "200"))
seed <- 30000000L
tests <- c("central", "angular", "hkm", "dgc")
design <- thesis_design(reps, tests, tests, extra = "S6") |>
  dplyr::mutate(B_compare = b_compare)

started <- Sys.time()
dir.create("cache", showWarnings = FALSE)
res <- purrr::map(seq_len(nrow(design)), function(i) {
  # the key holds every setting of the cell; delete cache/ after changing
  # the test code
  key <- with(design[i, ], sprintf(
    "03_comparison_%s_d%d_n%d_B%d_Bc%d_reps%d_seed%d.rds",
    scenario, d, n, B, B_compare, reps, seed + 100000L * cell
  ))
  path <- file.path("cache", key)
  if (file.exists(path)) {
    return(readRDS(path))
  }
  out <- run_design(design[i, ], seed)
  saveRDS(out, path)
  out
}) |>
  purrr::list_rbind() |>
  angular_names()
summary <- summarise_rejections(res)
write_result(summary, "comparison_rejections.csv")

write_run_info("03_comparison", list(
  reps = reps, alpha = 0.05, settings = thesis_settings, extra_scenarios = "S6",
  hkm = list(a = 1, sign_change_samples = b_compare),
  dgc = list(
    reference_samples = b_compare,
    depth = "mrfDepth::hdepthmedian: exact for d = 2, random directions for d = 5"
  ),
  seed = sprintf("%d + 100000 * cell + replication", seed),
  minutes = round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
))
