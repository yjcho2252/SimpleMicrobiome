plot_legend_font_sizes <- function(base_size) {
  c(title = base_size * 0.9, labels = base_size * 0.85)
}

plot_legend_theme <- function() {
  sizes <- plot_legend_font_sizes(1)
  ggplot2::theme(
    legend.title = ggplot2::element_text(size = ggplot2::rel(sizes[["title"]])),
    legend.text = ggplot2::element_text(size = ggplot2::rel(sizes[["labels"]]))
  )
}

plot_colourbar_guide <- function(theme = ggplot2::theme()) {
  ggplot2::guide_colourbar(theme = ggplot2::theme(
    legend.frame = ggplot2::element_rect(colour = "black", linewidth = 0.3),
    legend.ticks = ggplot2::element_blank()
  ) + theme)
}

differential_heatmap_fill <- function(title, limits = NULL) {
  ggplot2::scale_fill_gradient2(
    name = title, low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = limits, na.value = "#EEEEEE", guide = plot_colourbar_guide()
  )
}
