plot_x_label_angle_choices <- c(
  "0\u00b0 Horizontal" = "0", "45\u00b0 Diagonal" = "45", "90\u00b0 Vertical" = "90"
)

plot_label_width_px <- function(labels, font_size, dpi = 96) {
  if (!length(labels)) return(0)
  ragg::agg_capture(width = 1, height = 1, units = "in", res = dpi)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = "sans", fontsize = font_size)))
  max(grid::convertWidth(grid::stringWidth(labels), "inches", valueOnly = TRUE)) * dpi
}

resolve_x_label_angle <- function(spacing_px, label_width_px, label_height_px) {
  gap_px <- 6
  if (label_width_px + gap_px <= spacing_px) return(0)
  # Rotated labels can pass alongside one another when their baselines are far enough apart.
  if (spacing_px * sin(pi / 4) >= label_height_px + gap_px) return(45)
  90
}

plot_guide_angle <- function(metrics, width) {
  metrics <- metrics()
  if (is.null(metrics)) return(0)
  resolve_x_label_angle(max(1, width() - metrics$inset) / metrics$positions,
                        metrics$width, metrics$height)
}

plot_label_angle_control <- function(input, session, plot_base, initial_angle) {
  manual <- shiny::reactiveVal(NULL)
  displayed <- NULL
  initial <- shiny::reactive({
    plot_base()
    angle <- shiny::isolate(initial_angle())
    shiny::updateSelectInput(session, "x_label_angle", selected = as.character(angle))
    # Associate a manual choice with the plot for which it was made.
    displayed <<- list(angle = angle, plot = new.env(parent = emptyenv()))
    displayed
  })

  shiny::observeEvent(input$x_label_angle, {
    choice <- input$x_label_angle
    if (is.null(displayed) || !choice %in% plot_x_label_angle_choices) return()
    angle <- as.numeric(choice)
    if (angle != displayed$angle) {
      manual(list(angle = angle, plot = displayed$plot))
    } else if (identical(manual()$plot, displayed$plot)) {
      manual(NULL)
    }
  }, ignoreInit = TRUE)

  shiny::reactive({
    default <- initial()
    override <- manual()
    if (identical(override$plot, default$plot)) override$angle else default$angle
  })
}

plot_axis_label_size <- function(base_size, default_base_size) {
  if (length(base_size) != 1L || !is.finite(base_size)) base_size <- default_base_size
  10 * base_size / default_base_size
}

plot_strip_label_size <- function(base_size, default_base_size) {
  1.1 * plot_axis_label_size(base_size, default_base_size)
}

# Plot titles drawn inside ggplot keep a 12 pt gap above the panels or facet strips.
# With a subtitle, the gap goes below the subtitle instead. Plots without a font size
# input pass size = NULL to keep the theme's default title size.
plot_title_theme <- function(base_size = NULL, size = if (!is.null(base_size)) base_size + 3,
                             hjust = NULL, subtitle = FALSE) {
  title <- ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = size, face = "bold", hjust = hjust,
      margin = ggplot2::margin(b = if (subtitle) 4 else 12)
    )
  )
  if (!subtitle) return(title)
  title + ggplot2::theme(
    plot.subtitle = ggplot2::element_text(hjust = hjust, margin = ggplot2::margin(b = 12))
  )
}

plot_axis_label_theme <- function(base_size, default_base_size) {
  ggplot2::theme(
    axis.text = ggplot2::element_text(
      size = plot_axis_label_size(base_size, default_base_size),
      colour = "black"
    ),
    # Facet labels are bold and 1.1 times the tick label size in every module.
    strip.text = ggplot2::element_text(
      size = plot_strip_label_size(base_size, default_base_size),
      face = "bold"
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
