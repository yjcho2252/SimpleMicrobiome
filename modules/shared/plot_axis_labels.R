plot_axis_label_size <- function(base_size, default_base_size) {
  if (length(base_size) != 1L || !is.finite(base_size)) base_size <- default_base_size
  10 * base_size / default_base_size
}

plot_axis_label_theme <- function(base_size, default_base_size) {
  ggplot2::theme(
    axis.text = ggplot2::element_text(
      size = plot_axis_label_size(base_size, default_base_size),
      colour = "black"
    ),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
    axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
    axis.title.x.top = ggplot2::element_text(margin = ggplot2::margin(b = 8)),
    axis.title.y.right = ggplot2::element_text(margin = ggplot2::margin(l = 8))
  )
}

plotly_axis_title_spacing <- function(layout, x_gap = 11, y_gap = 11) {
  axes <- grep("^[xy]axis[0-9]*$", names(layout), value = TRUE)
  for (axis in axes) {
    title <- layout[[axis]]$title
    if (is.character(title)) title <- list(text = title)
    if (length(title$text) != 1L || is.na(title$text) || !nzchar(trimws(title$text))) next
    title$standoff <- if (startsWith(axis, "x")) x_gap else y_gap
    layout[[axis]]$title <- title
    layout[[axis]]$automargin <- TRUE
  }
  layout
}
