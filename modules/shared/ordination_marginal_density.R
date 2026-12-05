add_ordination_marginal_density <- function(p, group_var, use_secondary = FALSE, palette = NULL) { # nolint: object_length_linter.
  groups <- p$data[[group_var]]
  if (is.null(groups)) return(p)

  points <- data.frame(
    x = rlang::eval_tidy(p$mapping$x, data = p$data),
    y = rlang::eval_tidy(p$mapping$y, data = p$data),
    group = groups
  )
  points <- points[is.finite(points$x) & is.finite(points$y) & !is.na(points$group), , drop = FALSE]
  counts <- table(points$group)
  points <- points[points$group %in% names(counts)[counts >= 2L], , drop = FALSE]
  if (!nrow(points)) return(p)

  if (use_secondary) {
    p <- p + ggplot2::labs(shape = paste0(group_var, " (Shapes)"))
  }
  density_title <- if (use_secondary) paste0(group_var, " (Density)") else group_var
  levels <- levels(droplevels(factor(points$group)))
  built <- ggplot2::ggplot_build(p)
  colors <- if (use_secondary) {
    setNames(group_plot_colors(length(levels), palette), levels)
  } else {
    color_scale <- built$plot$scales$get_scales("colour")
    setNames(color_scale$map(levels), levels)
  }
  ranges <- built$layout$panel_params[[1L]]
  density_panel <- function(horizontal) {
    mapping <- if (horizontal) ggplot2::aes(x = x, colour = group) else ggplot2::aes(y = y, colour = group)
    density_breaks <- scales::breaks_extended(n = 3)
    density_padding <- ggplot2::expansion(mult = c(0, 0.12))
    density_scale <- if (horizontal) {
      ggplot2::scale_y_continuous(breaks = density_breaks, expand = density_padding)
    } else {
      ggplot2::scale_x_continuous(breaks = density_breaks, expand = density_padding)
    }
    ggplot2::ggplot(points, mapping) +
      ggplot2::geom_density(
        ggplot2::aes(fill = ggplot2::after_scale(scales::alpha(colour, 0.22))),
        orientation = if (horizontal) "x" else "y", linewidth = 0.65,
        key_glyph = ggplot2::draw_key_path
      ) +
      density_scale +
      ggplot2::scale_colour_manual(name = density_title, values = colors, breaks = levels) +
      ggplot2::coord_cartesian(
        xlim = if (horizontal) ranges$x.range else NULL,
        ylim = if (horizontal) NULL else ranges$y.range,
        expand = c(top = horizontal, right = !horizontal, bottom = FALSE, left = FALSE)
      ) +
      p$theme +
      ggplot2::theme(
        panel.background = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.5),
        axis.title = ggplot2::element_blank(),
        axis.line = ggplot2::element_blank(),
        axis.text.y.left = if (horizontal) ggplot2::element_text(size = 8, margin = ggplot2::margin(r = 3)) else ggplot2::element_blank(),
        axis.text.x.bottom = if (!horizontal) ggplot2::element_text(size = 8, margin = ggplot2::margin(t = 3)) else ggplot2::element_blank(),
        axis.ticks.y.left = if (horizontal) ggplot2::element_line(linewidth = 0.4) else ggplot2::element_blank(),
        axis.ticks.x.bottom = if (!horizontal) ggplot2::element_line(linewidth = 0.4) else ggplot2::element_blank(),
        axis.ticks.length = grid::unit(2, "pt"),
        legend.position = if (use_secondary && horizontal) "right" else "none"
      )
  }
  upper <- ggplot2::ggplotGrob(density_panel(TRUE))
  right <- ggplot2::ggplotGrob(density_panel(FALSE))
  composite <- ggplot2::ggplot_gtable(built)
  panel <- composite$layout[composite$layout$name == "panel", ]
  density_size <- grid::unit(32, "pt")
  panel_gap <- grid::unit(5, "pt")
  composite <- gtable::gtable_add_rows(composite, grid::unit.c(density_size, panel_gap), pos = panel$t - 1L)
  composite <- gtable::gtable_add_cols(composite, grid::unit.c(panel_gap, density_size), pos = panel$r)
  right_col <- panel$r + 2L
  bottom_axis_row <- panel$b + 3L
  composite <- gtable::gtable_add_grob(
    composite, upper$grobs[[match("panel", upper$layout$name)]],
    t = panel$t, l = panel$l, r = panel$r, name = "density-top"
  )
  composite <- gtable::gtable_add_grob(
    composite, right$grobs[[match("panel", right$layout$name)]],
    t = panel$t + 2L, b = panel$b + 2L, l = right_col, name = "density-right"
  )
  upper_axis <- upper$grobs[[match("axis-l", upper$layout$name)]]
  right_axis <- right$grobs[[match("axis-b", right$layout$name)]]
  composite <- gtable::gtable_add_grob(
    composite, upper_axis, t = panel$t, l = panel$l - 1L,
    clip = "off", name = "density-top-axis"
  )
  composite <- gtable::gtable_add_grob(
    composite, right_axis, t = bottom_axis_row, l = right_col,
    clip = "off", name = "density-right-axis"
  )
  composite$widths[panel$l - 1L] <- grid::unit.pmax(
    composite$widths[panel$l - 1L], grid::grobWidth(upper_axis)
  )
  composite$heights[bottom_axis_row] <- grid::unit.pmax(
    composite$heights[bottom_axis_row], grid::grobHeight(right_axis)
  )
  if (use_secondary) {
    guide <- upper$grobs[[match("guide-box-right", upper$layout$name)]]
    guide_index <- match("guide-box-right", composite$layout$name)
    existing <- composite$grobs[[guide_index]]
    legend_width <- grid::unit.pmax(grid::grobWidth(existing), grid::grobWidth(guide))
    gap <- grid::unit(if (inherits(existing, "zeroGrob")) 0 else 5, "pt")
    legends <- gtable::gtable(
      widths = legend_width,
      heights = grid::unit.c(grid::grobHeight(existing), gap, grid::grobHeight(guide))
    )
    align_left <- function(grob) {
      grid::grobTree(grob, vp = grid::viewport(x = 0, just = "left", width = grid::grobWidth(grob)))
    }
    legends <- gtable::gtable_add_grob(legends, align_left(existing), t = 1, l = 1)
    legends <- gtable::gtable_add_grob(legends, align_left(guide), t = 3, l = 1, name = "density-legend")
    composite$grobs[[guide_index]] <- legends
    composite$widths[composite$layout$l[guide_index]] <- legend_width
  }
  composite
}
