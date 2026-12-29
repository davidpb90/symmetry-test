# Stage 5: figures (light and dark, PNG and SVG) from the CSVs of stages
# 1-4. Each figure is skipped if its input does not exist yet.
#
# Run from the r/ folder: Rscript scripts/05_figures.R
for (f in list.files("R", full.names = TRUE)) source(f)

panel_label <- function(d, n) sprintf("d = %d, n = %d", as.integer(d), as.integer(n))

scenario_order <- rev(c(paste0("S", 1:6), paste0("A", 1:8)))

#' Vertical position of a point: its row among the scenarios present,
#' shifted per series so that the series of one scenario sit side by side.
row_position <- function(scenario, series) {
  k <- nlevels(series)
  rows <- scenario_order[scenario_order %in% scenario]
  match(scenario, rows) + 0.25 * ((k + 1) / 2 - as.integer(series))
}

scale_scenario_rows <- function(present) {
  rows <- scenario_order[scenario_order %in% present]
  ggplot2::scale_y_continuous(breaks = seq_along(rows), labels = rows, minor_breaks = NULL)
}

# Thesis tables against the 1,000-replication re-run (with 95% Monte Carlo
# intervals) and the 2016 script's steps
if (file.exists(results_dir("extension_rejections.csv"))) {
  ext <- read_result("extension_rejections.csv")
  for (tst in c("central", "angular")) {
    rerun <- ext |>
      dplyr::filter(.data$test == tst, .data$variant == "thesis") |>
      dplyr::mutate(series = "Re-run, thesis method")
    code <- ext |>
      dplyr::filter(.data$test == paste0("code2016_", tst)) |>
      dplyr::mutate(series = "Re-run, 2016 script's steps", mc_se = NA_real_)
    thesis <- thesis_tables |>
      dplyr::filter(.data$test == tst) |>
      dplyr::transmute(.data$scenario, .data$d, .data$n, rejection = .data$thesis, mc_se = NA_real_, series = "Thesis (2014)")
    df <- dplyr::bind_rows(rerun, code, thesis) |>
      dplyr::mutate(
        panel = panel_label(.data$d, .data$n),
        series = factor(.data$series, levels = c("Re-run, thesis method", "Re-run, 2016 script's steps", "Thesis (2014)")),
        row = row_position(.data$scenario, .data$series)
      )
    levels_used <- levels(droplevels(df$series))
    save_figure(function(mode) {
      ggplot2::ggplot(df, ggplot2::aes(.data$rejection, .data$row, colour = .data$series, shape = .data$series)) +
        ggplot2::geom_vline(xintercept = 0.05, colour = theme_inks[[mode]]$neutral, linetype = "dashed", linewidth = 0.4) +
        ggplot2::geom_errorbar(
          ggplot2::aes(xmin = pmax(0, .data$rejection - 1.96 * .data$mc_se), xmax = pmin(1, .data$rejection + 1.96 * .data$mc_se)),
          width = 0, orientation = "y", na.rm = TRUE
        ) +
        ggplot2::geom_point(size = 2.2) +
        ggplot2::facet_wrap(~ .data$panel) +
        scale_scenario_rows(df$scenario) +
        scale_series(mode, levels_used) +
        ggplot2::scale_shape_manual(values = c(16, 17, 4), breaks = levels_used) +
        ggplot2::scale_x_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.75, 1), labels = c(".05", ".25", ".5", ".75", "1")) +
        ggplot2::labs(
          title = sprintf("%s symmetry test: rejection rate at the 5%% level", tools::toTitleCase(tst)),
          subtitle = "Re-run: 1,000 replications per scenario, 95% Monte Carlo interval; thesis: 100 replications",
          x = "Rejection rate", y = NULL
        ) +
        theme_sym(mode)
    }, sprintf("replication_%s", tst), width = 9, height = 5.5)
  }
}

# Power against sample size: thesis tests (both weightings) and HKM
if (file.exists(results_dir("power_curves.csv"))) {
  pc <- read_result("power_curves.csv") |>
    dplyr::mutate(series = dplyr::case_when(
      .data$test == "central" & .data$variant == "thesis" ~ "Central test (thesis)",
      .data$test == "angular" & .data$variant == "thesis" ~ "Angular test (thesis)",
      .data$test == "hkm" ~ "Central: HKM (2003)",
      .data$test == "central" & .data$variant == "inverse" ~ "Central test, inverse weight",
      .data$test == "angular" & .data$variant == "inverse" ~ "Angular test, inverse weight"
    )) |>
    dplyr::filter(!is.na(.data$series)) |>
    dplyr::mutate(scenario = dplyr::if_else(.data$scenario == "S5", "A8", .data$scenario))
  levels_used <- c(
    "Central test (thesis)", "Central: HKM (2003)", "Angular test (thesis)",
    "Central test, inverse weight", "Angular test, inverse weight"
  )
  for (dd in c(2, 5)) {
    df <- dplyr::filter(pc, .data$d == dd) |>
      dplyr::mutate(series = factor(.data$series, levels = levels_used))
    save_figure(function(mode) {
      ggplot2::ggplot(df, ggplot2::aes(.data$n, .data$rejection, colour = .data$series, shape = .data$series)) +
        ggplot2::geom_hline(yintercept = 0.05, colour = theme_inks[[mode]]$neutral, linetype = "dashed", linewidth = 0.4) +
        ggplot2::geom_line(linewidth = 0.7) +
        ggplot2::geom_point(size = 1.8) +
        ggplot2::facet_wrap(~ .data$scenario, ncol = 4, labeller = ggplot2::as_labeller(function(s) ifelse(s == "A8", "A8 (S5 for the angular test)", s))) +
        scale_series(mode, levels_used) +
        ggplot2::scale_shape_manual(values = c(16, 17, 15, 1, 2), breaks = levels_used) +
        ggplot2::scale_x_continuous(trans = "log2", breaks = unique(df$n)) +
        ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.75, 1), labels = c(".05", ".25", ".5", ".75", "1")) +
        ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2), shape = ggplot2::guide_legend(nrow = 2)) +
        ggplot2::labs(
          title = sprintf("Rejection rate against sample size, d = %d", dd),
          subtitle = "500 replications per point; dashed line: the 5% level",
          x = "Sample size n (log scale)", y = "Rejection rate"
        ) +
        theme_sym(mode)
    }, sprintf("power_curves_d%d", dd), width = 9.5, height = 6)
  }
}

# Thesis tests against the established tests on the same samples
if (file.exists(results_dir("comparison_rejections.csv"))) {
  cmp <- read_result("comparison_rejections.csv") |>
    dplyr::filter(.data$variant %in% c("thesis", "hkm", "dgc")) |>
    dplyr::mutate(
      family = dplyr::if_else(.data$test %in% c("central", "hkm"), "Central symmetry", "Angular symmetry"),
      series = dplyr::case_when(
        .data$test %in% c("central", "angular") ~ "Thesis test",
        .data$test == "hkm" ~ "HKM (2003)",
        .data$test == "dgc" ~ "DGC (2011)"
      ),
      scenario = dplyr::if_else(.data$scenario == "S5", "A8", .data$scenario),
      panel = panel_label(.data$d, .data$n)
    )
  levels_used <- c("Thesis test", "HKM (2003)", "DGC (2011)")
  for (fam in c("Central symmetry", "Angular symmetry")) {
    df <- dplyr::filter(cmp, .data$family == fam) |>
      dplyr::mutate(
        series = factor(.data$series, levels = levels_used),
        row = row_position(.data$scenario, droplevels(.data$series))
      )
    used <- levels(droplevels(df$series))
    save_figure(function(mode) {
      ggplot2::ggplot(df, ggplot2::aes(.data$rejection, .data$row, colour = .data$series, shape = .data$series)) +
        ggplot2::geom_vline(xintercept = 0.05, colour = theme_inks[[mode]]$neutral, linetype = "dashed", linewidth = 0.4) +
        ggplot2::geom_errorbar(
          ggplot2::aes(xmin = pmax(0, .data$rejection - 1.96 * .data$mc_se), xmax = pmin(1, .data$rejection + 1.96 * .data$mc_se)),
          width = 0, orientation = "y"
        ) +
        ggplot2::geom_point(size = 2.2) +
        ggplot2::facet_wrap(~ .data$panel) +
        scale_scenario_rows(df$scenario) +
        scale_series(mode, used) +
        ggplot2::scale_shape_manual(values = c(16, 17), breaks = used) +
        ggplot2::scale_x_continuous(limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.75, 1), labels = c(".05", ".25", ".5", ".75", "1")) +
        ggplot2::labs(
          title = sprintf("%s: thesis test and an established test on the same samples", fam),
          subtitle = "200 replications per scenario, 95% Monte Carlo interval; A8 is S5 for the angular tests",
          x = "Rejection rate", y = NULL
        ) +
        theme_sym(mode)
    }, sprintf("comparison_%s", tolower(sub(" symmetry", "", fam))), width = 9, height = 5.5)
  }
}
