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

plotly_free_x_domains <- function(layout) {
  axis_names <- grep("^xaxis[0-9]*$", names(layout), value = TRUE)
  if (length(axis_names) < 2L) return(layout)

  # ggplotly gives free-width facets equal domains. Match each width to its axis span.
  axis_names <- axis_names[order(vapply(layout[axis_names], function(axis) axis$domain[1L], numeric(1)))]
  old_domains <- do.call(rbind, lapply(layout[axis_names], function(axis) axis$domain))
  spans <- vapply(layout[axis_names], function(axis) diff(axis$range), numeric(1))
  widths <- sum(old_domains[, 2L] - old_domains[, 1L]) * spans / sum(spans)
  gaps <- old_domains[-1L, 1L] - old_domains[-nrow(old_domains), 2L]
  starts <- old_domains[1L, 1L] + c(0, cumsum(head(widths, -1L) + gaps))
  new_domains <- cbind(starts, starts + widths)
  map_x <- stats::approxfun(c(t(old_domains)), c(t(new_domains)), ties = "ordered", rule = 2)
  for (i in seq_along(axis_names)) layout[[axis_names[i]]]$domain <- unname(new_domains[i, ])
  layout$shapes <- lapply(layout$shapes, function(shape) {
    if (identical(shape$xref, "paper")) {
      shape$x0 <- map_x(shape$x0)
      shape$x1 <- map_x(shape$x1)
    }
    shape
  })
  layout$annotations <- lapply(layout$annotations, function(annotation) {
    if (identical(annotation$xref, "paper") && !identical(annotation$annotationType, "axis")) {
      annotation$x <- map_x(annotation$x)
    }
    annotation
  })
  layout
}
