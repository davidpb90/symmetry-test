# Shared look for every figure: one colour per series (the same in every
# figure), a light and a dark variant, PNG at 2x and SVG.
#
# Colours: the categorical palette of the language-evolution re-run
# (checked for colour vision deficiency). Series are also named in the
# legend and told apart by point shape, so no figure relies on colour alone.

palette_slots <- list(
  light = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#8c8c8c"),
  dark = c("#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#9c9c9c")
)

theme_inks <- list(
  light = list(bg = "#ffffff", text = "#191919", muted = "#666666", grid = "#e6e6e6", neutral = "#8c8c8c"),
  dark = list(bg = "#111111", text = "#efefef", muted = "#9c9c9c", grid = "#2b2b2b", neutral = "#8c8c8c")
)

theme_sym <- function(mode = c("light", "dark"), base_size = 13) {
  mode <- match.arg(mode)
  ink <- theme_inks[[mode]]
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = ink$bg, colour = NA),
      panel.background = ggplot2::element_rect(fill = ink$bg, colour = NA),
      text = ggplot2::element_text(colour = ink$text),
      axis.text = ggplot2::element_text(colour = ink$muted),
      plot.subtitle = ggplot2::element_text(colour = ink$muted),
      plot.caption = ggplot2::element_text(colour = ink$muted, hjust = 0, size = base_size * 0.7),
      panel.grid.major = ggplot2::element_line(colour = ink$grid, linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = ink$text, face = "bold", hjust = 0),
      legend.position = "top",
      legend.justification = "left",
      legend.title = ggplot2::element_blank(),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.title = ggplot2::element_text(face = "bold")
    )
}

#' Colour scale giving the series `levels` the palette slots in order (a
#' level called "Thesis (2014)" always gets the neutral grey).
scale_series <- function(mode, levels, aesthetics = "colour") {
  pal <- palette_slots[[mode]]
  values <- stats::setNames(pal[seq_along(levels)], levels)
  values[levels == "Thesis (2014)"] <- pal[length(pal)]
  ggplot2::scale_colour_manual(values = values, breaks = levels, aesthetics = aesthetics)
}

#' Save a figure function in light and dark, PNG (2x) and SVG.
#'
#' @param make function(mode) returning a ggplot
#' @param name file stem inside results/figures
#' @param svg also write an SVG
save_figure <- function(make, name, width = 7, height = 5.5, svg = TRUE) {
  dir <- results_dir("figures")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (mode in c("light", "dark")) {
    p <- make(mode)
    stem <- file.path(dir, sprintf("%s_%s", name, mode))
    # 2x: 140 dpi, so a 7 in figure is 980 px wide, sharp in a ~490 px column
    ggplot2::ggsave(paste0(stem, ".png"), p,
      width = width, height = height, dpi = 140, bg = theme_inks[[mode]]$bg,
      device = grDevices::png, type = "cairo"
    )
    if (svg) {
      ggplot2::ggsave(paste0(stem, ".svg"), p, width = width, height = height, device = svglite::svglite)
    }
  }
  invisible(name)
}
