# Only publish known redistributable font pairs with their package notices.
# Never expose a system font directory as a Shiny resource.
tree_font_dependency <- function(faces) {
  packages <- c(dejavu = "fonts-dejavu-core", liberation = "fonts-liberation",
                liberation2 = "fonts-liberation2", noto = "fonts-noto-core")
  pair <- switch(faces$family[1],
    "DejaVu Sans" = c("DejaVuSans.ttf", "DejaVuSans-Bold.ttf"),
    "Liberation Sans" = c("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf"),
    "Noto Sans" = c("NotoSans-Regular.ttf", "NotoSans-Bold.ttf"))
  if (is.null(pair) || !identical(basename(faces$path), pair)) return(NULL)
  folder <- basename(dirname(faces$path[1]))
  if (!folder %in% names(packages) ||
      !identical(faces$path, file.path("/usr/share/fonts/truetype", folder, pair))) return(NULL)
  notice <- file.path("/usr/share/doc", packages[[folder]], "copyright")
  if (!file.exists(notice)) return(NULL)

  dest <- tempfile("tree-sans-")
  if (!dir.create(dest) || !all(file.copy(c(faces$path, notice), dest))) return(NULL)
  writeLines(c(
    "/* Font attribution and license: see copyright in this directory. */",
    sprintf("@font-face {font-family: TreeServerSans; src: url('%s') format('truetype'); font-weight: %d; font-display: swap;}",
            pair, c(400, 700)),
    ".tree-font-scope .ggiraph-svg text {font-family: TreeServerSans, sans-serif;}"
  ), file.path(dest, "tree.css"))
  list(htmltools::htmlDependency(paste0("tree-sans-", folder), "1.0.0",
                                 src = c(file = dest), stylesheet = "tree.css"))
}

# Resolve the same sans family as ragg once per R process, including on local installs.
tree_server_font <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      faces <- systemfonts::font_info("sans", weight = c("normal", "bold"))
      cached <<- list(fonts = list(sans = faces$family[1]),
                      dependencies = tree_font_dependency(faces))
    }
    cached
  }
})

# Register a private alias without changing the default font of other plots.
tree_outline_family <- function() {
  # Keep native library paths and raw R errors in the server log.
  diagnose <- function(step, expr) {
    tryCatch(expr, error = function(e) {
      detail <- conditionMessage(e)
      message("Taxonomic Tree: ", step, " ", detail)
      reason <- if (grepl("permission denied", detail, ignore.case = TRUE)) {
        "Access denied."
      } else if (grepl("unable to load shared object|DLL load|shared libraries", detail, ignore.case = TRUE)) {
        "A required native library could not be loaded."
      } else if (grepl("version .*required|version .*needed", detail, ignore.case = TRUE)) {
        "A dependency version is incompatible."
      } else "See the server log for the underlying R error."
      stop(step, " ", reason, call. = FALSE)
    })
  }
  for (pkg in c("sysfonts", "showtextdb", "showtext", "systemfonts")) {
    if (!nzchar(system.file(package = pkg))) {
      stop(sprintf("The server cannot find the R package '%s' in its active libraries.", pkg), call. = FALSE)
    }
    diagnose(sprintf("The server failed to load '%s'.", pkg), loadNamespace(pkg))
  }
  alias <- "SimpleMicrobiomeTreeSans"
  registered <- diagnose("Could not read the sysfonts registry.", sysfonts::font_families())
  if (!alias %in% registered) {
    faces <- diagnose("Could not resolve the server's default sans font.",
                      systemfonts::font_info("sans", weight = c("normal", "bold")))
    if (nrow(faces) != 2L) stop("The server could not resolve both regular and bold sans fonts.", call. = FALSE)
    for (i in 1:2) {
      face <- sprintf("%s (%s)", faces$family[i], c("regular", "bold")[i])
      if (is.na(faces$index[i]) || faces$index[i] != 0)
        stop(sprintf("%s has unsupported font index %s. Only index 0 is supported.", face, faces$index[i]), call. = FALSE)
      if (!file.exists(faces$path[i])) stop("Missing server font file for ", face, ".", call. = FALSE)
      if (file.access(faces$path[i], 4) != 0) stop("The server cannot read the font file for ", face, ".", call. = FALSE)
    }
    diagnose(sprintf("sysfonts could not register %s (regular) and %s (bold).", faces$family[1], faces$family[2]),
             sysfonts::font_add(alias, regular = faces$path[1], bold = faces$path[2]))
  }
  alias
}

print_tree_svg <- function(draw, family) {
  if (is.null(family)) return(print_taxonomic_tree(draw()))
  showtext::showtext_begin()
  on.exit(showtext::showtext_end(), add = TRUE)
  print_taxonomic_tree(draw(family))
}

mod_taxonomic_tree_ui <- function(id, shotgun = FALSE) {
  ns <- NS(id)
  plot_scroll_layout(
    sidebarPanel(
      width = 2,
      h4(icon("sitemap"), "Taxonomic Tree"),
      hr(),
      conditionalPanel("input.mode != 'all'", ns = ns,
        selectInput(ns("source"), "Significance Source",
                    c("Wilcoxon rank-sum test" = "internal", if (!shotgun) c("ANCOM-BC2", "MaAsLin2"), "MaAsLin3")),
        conditionalPanel("input.source != 'internal'", ns = ns,
          selectInput(ns("contrast"), "Comparison", NULL),
          conditionalPanel("input.source == 'MaAsLin3'", ns = ns,
            selectInput(ns("model"), "Model", c("Abundance", "Prevalence", "Joint"))),
          uiOutput(ns("da_status"), style = "margin-bottom: 12px;")
        )
      ),
      conditionalPanel("input.mode != 'all' && input.source == 'internal'", ns = ns,
        profile_group_selectors(ns, "primary", "Primary Variable", "secondary", "Secondary Variable"),
        conditionalPanel("input.mode == 'heat'", ns = ns,
          selectizeInput(ns("heat_groups"), "Groups (inner to outer)", NULL, multiple = TRUE,
                         options = list(plugins = list("remove_button")))
        ),
        conditionalPanel("input.mode != 'heat'", ns = ns,
          display_options_grid(
            selectInput(ns("ref"), "Reference", NULL),
            selectInput(ns("cmp"), "Comparison", NULL)
          )
        ),
        hr()
      ),
      h4(icon("sliders"), "Module Settings"),
      selectInput(ns("mode"), "View", c("Overall composition" = "all",
        "Paired bars" = "paired", "Separate rings" = "rings",
        "Heatmap rings" = "heat", "Difference" = "diff",
        "Paired bars and difference" = "both")),
      display_options_grid(
        conditionalPanel("input.mode == 'all' || input.source == 'internal'", ns = ns,
          selectInput(ns("rank"), "Tree Depth", if (!shotgun) "ASV")),
        numericInput(ns("top"), "Top N Taxa", 200, 1, 1000),
        numericInput(ns("min_ra"), "Minimum Mean Abundance (%)", 0.01, 0, 100, 0.01),
        numericInput(ns("prev"), "Minimum Prevalence (%)", 0, 0, 100),
        selectInput(ns("outer"), "Branch and Outer Ring", NULL),
        selectInput(ns("inner"), "Inner Ring", NULL)
      ),
      hr(),
      conditionalPanel("input.mode != 'all' && (input.source != 'internal' || input.mode != 'heat' || (input.heat_groups || []).length == 2)", ns = ns,
        tags$details(
          tags$summary(
            h4(icon("sliders"), "Statistical Testing", style = "display: inline; margin: 0;")
          ),
          br(),
          numericInput(ns("alpha"), "Adjusted p-value Threshold", .05, min = 0, max = 1, step = .01),
          conditionalPanel("input.source != 'internal'", ns = ns,
            checkboxInput(ns("tested_only"), "Show Tested Taxa Only", FALSE)),
          checkboxInput(ns("sig_only"), "Show Significant Taxa Only", FALSE),
          checkboxInput(ns("show_sig"), "Show Significance Markers", TRUE),
          conditionalPanel("input.show_sig", ns = ns,
            selectInput(ns("sig_location"), "Display Location",
                        c("Tree only" = "tree", "Ring only" = "ring", "Tree and Ring" = "both")),
            conditionalPanel("input.sig_location != 'ring'", ns = ns,
              selectInput(ns("tree_marker"), "Tree Marker",
                          c("Colored Nodes" = "nodes", "Colored Branches" = "branches",
                            "Nodes and Branches" = "both")),
              checkboxInput(ns("ancestry"), "Highlight Ancestral Paths", FALSE),
              conditionalPanel("input.ancestry", ns = ns,
                selectInput(ns("path_style"), "Highlight Style",
                            c("Nodes and Branches" = "both", "Branches Only" = "branches",
                              "Nodes Only" = "nodes")),
                checkboxInput(ns("fade_paths"), "Fade Non-significant Branches", TRUE),
                checkboxInput(ns("shade_paths"), "Shade Immediate Parent Clades", FALSE)
              )
            ),
            conditionalPanel("input.sig_location != 'tree'", ns = ns,
              selectInput(ns("sig_style"), "Ring Marker",
                          c("Colored dots" = "dots", "Diamonds" = "diamonds", "Tiles" = "tiles"))
            )
          )
        ),
        hr()
      ),
      h4(icon("up-right-and-down-left-from-center"), "Display Options"),
      display_options_grid(
        selectInput(ns("layout"), "Layout", c("Fan" = "fan", "Circular" = "circular",
                                               "Rectangular" = "rectangular")),
        selectInput(ns("scale"), "Abundance Scale", c("Linear", "Log10"), selected = "Log10"),
        numericInput(ns("base_size"), "Base Font Size", value = 12, min = 6, max = 30, step = 1),
        selectInput(ns("color_palette"), "Color Palette", taxa_plot_palettes, selected = "Paired"),
        conditionalPanel("input.layout != 'rectangular'", ns = ns,
          numericInput(ns("radius"), "Tree Size (%)", value = 80, min = 50, max = 200, step = 1)),
        conditionalPanel("input.layout == 'fan'", ns = ns,
          numericInput(ns("gap"), "Opening Angle (°)", value = 20, min = 0, max = 90, step = 1))
      ),
      conditionalPanel("input.mode == 'heat'", ns = ns,
        selectInput(ns("heat_palette"), "Heatmap Palette",
                    c("White to Blue" = "white_blue", "Automatic" = "auto", sequential_plot_palettes),
                    selected = "white_blue"),
        sliderInput(ns("ring_width"), "Ring Thickness (% of Tree Radius)", 3, 30, 10, step = 1)
      ),
      display_options_end(
        display_options_grid(
          checkboxInput(ns("highlight"), "Highlight Clades", FALSE),
          checkboxInput(ns("prevalence"), "Show Prevalence Ring", FALSE),
          checkboxInput(ns("labels"), "Show Tip Labels", FALSE),
          conditionalPanel("input.layout == 'fan'", ns = ns,
            checkboxInput(ns("ring_labels"), "Show Ring Labels", TRUE))
        ),
        checkboxInput(ns("outline_text"), "Render Text as Paths", TRUE)
      ),
      h5(icon("download"), "Download"),
      div(style = "display:flex; flex-wrap:wrap; gap:4px;",
        lapply(c("png", "pdf", "csv"), function(format) {
          downloadButton(ns(format), toupper(format),
                         style = "flex:1 0 auto; padding:3px 6px;")
        })
      )
    ),
    mainPanel(
      width = 10,
      h4(if (shotgun) "Shotgun Taxonomic Tree" else "Taxonomic Tree"),
      if (shotgun) uiOutput(ns("shotgun_info")),
      div(class = "tree-font-scope", style = "overflow:auto;",
          diversity_plot_stage(ns, "tree_stage", "tree_frame", "taxonomic tree", 800, 672)),
      tags$style("
        .tree-font-scope .taxa-plot-stage:has(.girafe):not(:has(.shiny-output-error, .ggiraph-svg))
          > .taxa-plot-loading { display: flex; }
        .tree-font-scope .girafe.shiny-output-error > .plot-status {
          min-height: var(--taxa-plot-loading-height);
        }
      "),
      plot_legend_output(ns, "tree_legend_box", "tree"),
      div(style = "width: 800px; max-width: 100%;", DT::DTOutput(ns("table")))
    )
  )
}

# A shotgun profile already ends at its reported rank and has no ASV level.
tree_ranks <- function(ps, profile = FALSE) {
  ranks <- colnames(phyloseq::tax_table(ps, errorIfNULL = FALSE))
  if (profile) return(ranks)
  c(setdiff(ranks, "ASV"), "ASV")
}

# Compute statistics for all detected taxa before applying any display filters.
tree_summary <- function(ps, rank, groups, selected, external, profile = FALSE) {
  counts <- as(phyloseq::otu_table(ps), "matrix")
  if (!phyloseq::taxa_are_rows(ps)) counts <- t(counts)
  totals <- colSums(counts)
  keep <- totals > 0 & groups %in% selected
  groups <- groups[keep]
  sizes <- tabulate(match(groups, selected), length(selected))
  validate(need(all(sizes > 0), "Each selected group needs a sample with positive abundance."))
  # Profiles are fractions of the denominator selected in Preprocessing.
  ra <- if (profile) 100 * counts[, keep, drop = FALSE] else
    sweep(counts[, keep, drop = FALSE], 2, totals[keep] / 100, "/")
  taxonomy <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
  validate(need(!is.null(taxonomy), "Load a taxonomy table to display the tree."))
  paths <- as.data.frame(as(taxonomy, "matrix")[rownames(counts), , drop = FALSE],
                         stringsAsFactors = FALSE)
  if (!profile) paths$ASV <- rownames(counts)
  ranks <- tree_ranks(ps, profile)
  paths <- paths[ranks[seq_len(match(rank, ranks))]]
  paths[] <- lapply(paths, function(x) {
    x <- trimws(x)
    x[is.na(x) | !nzchar(x)] <- "Unclassified"
    x
  })
  # Keep identically named taxa under different parents separate.
  key <- do.call(paste, c(unname(paths), sep = "\034"))
  ra <- rowsum(ra, key, reorder = FALSE)
  paths <- paths[!duplicated(key), , drop = FALSE]
  abundance <- vapply(selected, function(g) rowMeans(ra[, groups == g, drop = FALSE]),
                      numeric(nrow(ra)))
  abundance <- matrix(abundance, nrow(ra), dimnames = list(NULL, selected))
  avg <- rowMeans(ra)
  prevalence <- rowMeans(ra > 0) * 100
  tests <- NULL
  if (length(selected) == 2L && !external) {
    first <- groups == selected[1]
    detected <- avg > 0
    p <- adj <- rep(NA_real_, nrow(ra))
    p[detected] <- apply(ra[detected, , drop = FALSE], 1, function(x) {
      if (all(x == x[1])) return(1)
      stats::wilcox.test(x[first], x[!first], exact = FALSE)$p.value
    })
    adj[detected] <- stats::p.adjust(p[detected], "BH")
    delta <- abundance[,2] - abundance[,1]
    tests <- data.frame(P_value = p, BH_adjusted_P = adj, Significant = FALSE,
                        Higher_mean = ifelse(delta == 0, "Tie", selected[1L + (delta > 0)]),
                        row.names = NULL)
  }
  list(paths = paths, abundance = abundance, avg = avg, prevalence = prevalence,
       sizes = sizes, tests = tests)
}

tree_display <- function(summary, outer, inner, top, min_ra, prev, alpha, sig_only,
                         da = NULL, tested_only = FALSE) {
  paths <- summary$paths
  abundance <- summary$abundance
  selected <- colnames(abundance)
  avg <- summary$avg
  prevalence <- summary$prevalence
  tests <- summary$tests
  totals_by_rank <- rowsum(abundance, paths[[outer]])
  show <- which(avg > 0 & avg >= min_ra & prevalence >= prev)
  if (length(selected) == 2L) {
    validate(need(is.finite(alpha) && alpha > 0 && alpha <= 1, "Choose a threshold above 0 and at most 1."))
    if (!is.null(da)) {
      keys <- if ("ASV" %in% names(paths)) paths$ASV else da_lineage(paths)
      tests <- da_tests(da, keys, selected, alpha)
      validate(need(any(tests$Status != "Not tested"), "No tested taxa match this tree."))
      if (tested_only) show <- intersect(show, which(tests$Status != "Not tested"))
    } else {
      tests$Significant <- tests$BH_adjusted_P < alpha
    }
    if (sig_only) show <- intersect(show, which(tests$Significant))
  }
  validate(need(length(show), "No taxa pass the filters. Lower the thresholds."))
  show <- head(show[order(-avg[show])], top)
  show <- show[do.call(order, unname(paths[show, , drop = FALSE]))]
  list(paths = paths[show, , drop = FALSE], values = abundance[show, , drop = FALSE],
       tests = if (!is.null(tests)) tests[show, , drop = FALSE], alpha = alpha,
       prevalence = prevalence[show], totals = totals_by_rank, sizes = summary$sizes,
       source = da$source, joint = da$joint,
       direction = if (!is.null(da)) tests$Direction[show] else tests$Higher_mean[show],
       outer = outer, inner = inner)
}

# Assign node IDs by complete lineage so homonyms never merge across parents.
taxonomic_phylo <- function(paths, outer) {
  n <- nrow(paths)
  parent <- rep.int(n + 1L, n)
  last <- n + 1L
  edges <- list()
  ancestry <- matrix(NA_integer_, n, ncol(paths))
  for (j in seq_along(paths)) {
    lineage <- paste(parent, paths[[j]], sep = "/")
    first <- !duplicated(lineage)
    child <- if (j == ncol(paths)) seq_len(n) else last + match(lineage, unique(lineage))
    edges[[j]] <- cbind(parent[first], child[first])
    ancestry[, j] <- child
    if (names(paths)[j] == outer) clades <- child
    last <- max(last, child)
    parent <- child
  }
  edge <- unname(do.call(rbind, edges))
  tree <- structure(list(edge = edge, edge.length = rep(1, nrow(edge)),
                         tip.label = paste0("tip_", seq_len(n)), Nnode = last - n),
                    class = "phylo")
  list(tree = ape::reorder.phylo(tree), clades = clades, ancestry = ancestry)
}

# Aggregate displayed significant tips by lineage ID, never by taxon name alone.
tree_path_marks <- function(phy, nodes, d, ink) {
  i <- which(d$tests$Significant)
  paths <- phy$ancestry[i, , drop = FALSE]
  descendants <- split(rep(i, ncol(paths)), as.vector(paths))
  id <- as.integer(names(descendants))
  first <- vapply(descendants, function(idx) idx[1], integer(1))
  rank <- max.col(phy$ancestry[first, , drop = FALSE] == id, ties.method = "first")
  colors <- vapply(descendants, function(idx) {
    direction <- unique(d$direction[idx])
    if (length(direction) == 1L && direction %in% names(ink)) ink[[direction]] else "#424242"
  }, character(1))
  pos <- match(id, nodes$node)
  parent <- match(nodes$parent[pos], nodes$node)
  label <- as.matrix(d$paths)[cbind(first, rank)]
  data.frame(id = id, parent = nodes$parent[pos], x = nodes$x[pos], y = nodes$y[pos],
             parent_x = nodes$x[parent], path_color = colors,
             hover_text = paste0(htmltools::htmlEscape(paste(names(d$paths)[rank], label)),
               " | Significant displayed descendants: ", lengths(descendants), " | Ancestor not tested"))
}

# Use final panel coordinates because geom_fruit rescales each track separately.
fan_gap_midpoint <- function(n, period) ((n + period + 1) / 2) %% period

tree_abundance_ticks <- function(high, scale) {
  if (scale == "Log10") {
    upper <- ceiling(log10(high) - 1e-12)
    return(10^seq(min(-2, upper - 2), upper))
  }
  breaks <- pretty(c(0, high), n = 5)
  breaks[breaks > 0]
}

annotate_taxonomic_rings <- function(plot, n, titles, zoom, mode, abundance_ticks, delta_max, font_scale, family) {
  built <- ggplot2::ggplot_build(plot)
  panel <- built$layout$panel_params[[1]]
  centers <- numeric()
  bar_grids <- list()
  for (i in seq_along(plot$layers)) {
    source_data <- plot$layers[[i]]$data
    if (!"tip" %in% names(source_data)) next
    layer <- built$data[[i]]
    if ("track" %in% names(source_data)) {
      centers <- c(centers, sort(unique(layer$x)))
    } else if ("amount" %in% names(source_data)) {
      # Include the grid extent even if every difference is zero.
      grid <- built$data[[i - 1L]]
      grid_x <- sort(unique(grid$x[grid$x == grid$xend]))
      centers <- c(centers, mean(range(grid_x, layer$xmin, layer$xmax, na.rm = TRUE)))
      bar_grids[[as.character(length(centers))]] <- grid_x
    }
  }
  if (length(centers) != length(titles)) return(plot)
  period <- diff(panel$theta.range)
  mid <- fan_gap_midpoint(n, period)
  for (key in names(bar_grids)) {
    index <- as.integer(key)
    ticks <- bar_grids[[key]]
    is_diff <- mode == "diff" || (mode == "both" && key == tail(names(bar_grids), 1))
    if (is_diff && delta_max == 0) {
      titles[index] <- "0 pp"
      next
    }
    # Keep tick labels aligned with the grid even when a group has a smaller maximum.
    span <- diff(range(ticks))
    if (!is.finite(span) || span <= 0) next
    pixels <- span / diff(panel$r.range) * 260 * zoom / font_scale
    if (!is_diff) {
      amount <- abundance_ticks
      ticks <- ticks[-1]
    } else {
      count <- min(length(ticks), max(2, floor(pixels / 16) + 1))
      ticks <- ticks[round(seq(1, length(ticks), length.out = count))]
      amount <- (ticks - min(ticks)) / span * delta_max
    }
    labels <- paste0(sprintf("%.3g", amount), if (is_diff) " pp" else "%")
    # Adjacent panels share a narrow boundary. Keep the preceding maximum visible.
    if (is_diff && key != names(bar_grids)[1]) labels[1] <- ""
    point <- plot$coordinates$transform(data.frame(x = ticks, y = mid), panel)
    rotation <- atan2(point$y - .5, point$x - .5) * 180 / pi + 90
    plot <- plot + ggplot2::annotate("text", x = ticks, y = mid, label = labels,
                                     angle = rotation, family = family,
                                     size = font_scale * (if (!is_diff && pixels < 65) 2 else 2.4),
                                     colour = "#22374A")
    titles[index] <- ""
  }
  anchor <- plot$coordinates$transform(data.frame(x = centers, y = mid), panel)
  angle <- atan2(anchor$y - .5, anchor$x - .5) * 180 / pi + 90
  # Estimate space along the chord of the opening, in display pixels.
  room <- 2 * anchor$r * 650 * zoom * sin(pi * (period - n) / period)
  short <- nzchar(titles) & nchar(titles, type = "width") * 5.4 * font_scale + 8 > room
  if (any(short)) {
    key <- paste(which(short), titles[short], sep = ". ", collapse = "   |   ")
    plot <- plot + labs(caption = paste(c(strwrap(key, 90), plot$labels$caption), collapse = "\n"))
    titles[short] <- as.character(which(short))
  }
  plot + ggplot2::annotate("text", x = centers, y = mid, label = titles, angle = angle,
                           size = 2.65 * font_scale, family = family, colour = "#22374A", fontface = "bold")
}

# Expand only this tree's polar projection, keeping the origin and angular scale fixed.
tree_polar_coord <- function(coord) {
  ggplot2::ggproto(NULL, coord, transform = function(self, data, panel_params) {
    point <- ggplot2::ggproto_parent(coord, self)$transform(data, panel_params)
    if (is.null(point$r)) return(point)
    factor <- .475 / .4
    point$r <- point$r * factor
    point$x <- .5 + (point$x - .5) * factor
    point$y <- .5 + (point$y - .5) * factor
    point
  })
}

# Measure on the target device so SVG, PNG and PDF use their own font metrics.
tree_plot_grob <- function(plot) {
  g <- ggplot2::ggplotGrob(plot)
  scale <- 1
  for (attempt in 1:3) {
    i <- match("guide-box-right", g$layout$name)
    if (is.na(i) || !inherits(g$grobs[[i]], "gtable")) break
    available <- grid::convertHeight(grid::unit(1, "npc") - sum(g$heights), "mm", valueOnly = TRUE) - 2
    needed <- grid::convertHeight(sum(g$grobs[[i]]$heights), "mm", valueOnly = TRUE)
    if (needed <= available || available <= 0) break
    # Tighten spacing first. Reduce only legend text if the keys still overflow.
    if (attempt > 1L) scale <- scale * (available / needed)^1.4 * 0.92
    plot <- plot + ggplot2::theme(
      legend.margin = ggplot2::margin(1, 1, 1, 1),
      legend.spacing.y = grid::unit(scale, "mm"),
      legend.key.spacing.y = grid::unit(0.1 * scale, "mm"),
      legend.key.height = grid::unit(3 * scale, "mm"),
      legend.title = ggplot2::element_text(size = ggplot2::rel(0.9 * scale)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.85 * scale))
    )
    g <- ggplot2::ggplotGrob(plot)
  }
  g
}

# A fixed-aspect panel otherwise centers itself in the space left by the legend.
print_taxonomic_tree <- function(plot) {
  grid::grid.newpage()
  g <- tree_plot_grob(plot)
  if (!inherits(plot$coordinates, "CoordPolar")) return(grid::grid.draw(g))
  fixed_width <- grid::convertWidth(sum(g$widths), "inches")
  fixed_height <- grid::convertHeight(sum(g$heights), "inches")
  height <- grid::convertHeight(grid::unit(1, "npc"), "inches")
  width <- grid::unit.pmin(grid::unit(1, "npc"), height - fixed_height + fixed_width)
  g$vp <- grid::viewport(x = 0, just = "left", width = width)
  grid::grid.draw(g)
}

draw_taxonomic_tree <- function(d, mode, scale, gap, labels, layout = "fan",
                                highlight = FALSE, prevalence = FALSE, palette = "Paired",
                                heat_palette = "white_blue", ring_labels = TRUE, zoom = 1, ring_width = .1,
                                sig_style = "dots", base_size = 12, family = "sans") {
  font_scale <- base_size / 10
  paths <- d$paths
  values <- d$values
  groups <- colnames(values)
  ink <- if (length(groups) > 2L) taxa_plot_colors(groups, palette)[groups] else
    setNames(c("#2475AF", "#D85A22")[seq_along(groups)], groups)
  n <- nrow(paths)
  external <- !is.null(d$source)
  track_label <- if (external) "DA" else "BH"
  lineage <- htmltools::htmlEscape(apply(paths, 1, paste, collapse = " / "))
  if (!is.null(d$tests)) {
    lineage <- paste0(lineage, " | ", htmltools::htmlEscape(groups[1]), sprintf(" %.4g%%", values[,1]),
      " | ", htmltools::htmlEscape(groups[2]), sprintf(" %.4g%%", values[,2]),
      sprintf(" | Difference %+.4g pp", values[,2] - values[,1]))
    statistic <- if (external) {
      ifelse(d$tests$Status == "Not tested", paste(d$source, "Not tested"),
             paste0(d$source, sprintf(" | q %.4g | ", d$tests$Q_value),
                    d$tests$Status, " | ", htmltools::htmlEscape(d$direction)))
    } else {
      paste0(sprintf("p %.4g | BH-adjusted p %.4g", d$tests$P_value, d$tests$BH_adjusted_P),
             " | Higher mean: ", htmltools::htmlEscape(d$direction))
    }
    lineage <- paste0(lineage, " | ", statistic)
  }
  bar_text <- function(i, group) {
    if (!is.null(d$tests)) return(lineage[i])
    value <- values[cbind(i, match(group, colnames(values)))]
    paste0(lineage[i], " | ", htmltools::htmlEscape(as.character(group)),
           sprintf("   %.4g%%", value))
  }
  if (n == 1L) {
    # A single lineage has no branching structure for geom_fruit to align.
    tab <- data.frame(group = factor(colnames(values), levels = colnames(values)),
                      abundance = as.numeric(values))
    caption <- sprintf("Prevalence %.2f%%", d$prevalence)
    if (ncol(values) == 2L) {
      caption <- paste(caption, sprintf("| Comparison - reference %+.3g pp", diff(tab$abundance)))
    }
    if (isTRUE(d$sig_ring) || !is.null(d$tree_marker)) {
      caption <- paste(caption, "|", statistic)
    }
    return(ggplot(tab, aes(group, abundance, fill = group)) +
      ggiraph::geom_col_interactive(aes(tooltip = bar_text(rep(1L, nrow(tab)), group)),
                                    width = .55, show.legend = FALSE) +
      geom_text(aes(label = sprintf("%.3g%%", abundance)), vjust = -.4,
                family = family, size = base_size / ggplot2::.pt) +
      scale_fill_manual(values = ink) +
      scale_y_continuous(expand = expansion(mult = c(0, .12))) +
      labs(x = NULL, y = "Mean abundance (%)",
           subtitle = paste(strwrap(paste(unlist(paths), collapse = " / "), 80), collapse = "\n"),
           caption = caption) + theme_minimal(base_size = base_size, base_family = family))
  }
  phy <- taxonomic_phylo(paths, d$outer)
  ids <- phy$tree$tip.label
  outer <- paths[[d$outer]]
  # Weight group means by sample count to match the bar plot's pooled mean.
  rank_taxa <- function(totals) {
    names(sort(setNames(drop(totals %*% d$sizes), rownames(totals)), decreasing = TRUE))
  }
  outer_order <- intersect(rank_taxa(d$totals), outer)
  colors <- taxa_plot_colors(outer_order, palette)[outer_order]
  p <- ggtree::ggtree(phy$tree, layout = layout, ladderize = FALSE,
                      open.angle = if (layout == "fan") gap else 0, linewidth = .35)
  # Branch colors are keyed by the outer ring, not the significance scale.
  for (layer in p$layers) layer$show.legend <- FALSE
  if (layout == "fan") {
    # Center the gap between the last and first half-tile edges at six o'clock.
    period <- diff(p$scales$get_scales("y")$limits)
    mid <- fan_gap_midpoint(n, period)
    p$coordinates$start <- -pi - 2 * pi * mid / period
    p$data$angle <- (270 + 360 * (p$data$y - mid) / period) %% 360
  }
  # Color each edge from the chosen rank down to the tips.
  nodes <- p$data
  branch <- rep("grey65", nrow(nodes))
  branch[phy$clades] <- colors[outer]
  for (j in seq_len(ncol(paths) - match(d$outer, names(paths)))) {
    below <- which(branch[nodes$parent] != "grey65")
    branch[nodes$node[below]] <- branch[nodes$parent[below]]
  }
  paths_active <- !is.null(d$path_style) && any(d$tests$Significant)
  if (paths_active) {
    marks_path <- tree_path_marks(phy, nodes, d, ink)
    if (d$fade_paths) branch[!seq_along(branch) %in% marks_path$id] <- "grey85"
  }
  p$data$edge_color <- branch[nodes$node]
  p <- p + aes(colour = I(edge_color))
  if (paths_active && d$shade_paths) {
    parents <- phy$ancestry[d$tests$Significant, ncol(phy$ancestry) - 1L]
    for (k in unique(parents)) {
      col <- marks_path$path_color[match(k, marks_path$id)]
      if (k > n) p <- p + ggtree::geom_hilight(node = k, fill = col, alpha = .14)
    }
  } else if (highlight) {
    for (k in unique(phy$clades)) {
      if (k > n) p <- p + ggtree::geom_hilight(node = k, fill = colors[outer[match(k, phy$clades)]], alpha = .12)
    }
  }
  # External panels join by unique tip IDs, independent of the displayed names.
  # Discrete fruit tracks apply offset twice and measure from the last center.
  # Bars instead start at the previous extent and apply offset once.
  uniform <- mode == "heat"
  spacing <- if (uniform) .012 else .035
  tile_offset <- function(distance) if (uniform) (distance + ring_width / 2) / 2 else distance
  offset <- spacing
  tile <- function(plot, category, palette, title, offset, width, legend = TRUE) {
    if (uniform) width <- ring_width
    tab <- data.frame(tip = ids, track = title, category = category)
    plot + ggnewscale::new_scale_fill() +
      ggtreeExtra::geom_fruit(data = tab, geom = geom_tile, offset = tile_offset(offset),
        width = width * ncol(paths), pwidth = width, mapping = aes(y = tip, x = track, fill = category)) +
      scale_fill_manual(name = title, values = palette,
                        guide = if (legend) guide_legend(ncol = 1) else "none")
  }
  if (d$inner != "None") {
    x <- paths[[d$inner]]
    major <- head(rank_taxa(rowsum(values, x)), 15)
    x[!x %in% major] <- "Others"
    fill <- if (d$inner == d$outer) c(colors, Others = "gray80") else taxa_plot_colors(major, palette)
    p <- tile(p, x, fill, d$inner, offset, .06)
    offset <- if (uniform) spacing + ring_width / 2 else spacing
  }
  transform_ra <- function(x) if (scale == "Log10") log10(1 + x / .001) else x
  high <- max(values)
  abundance_ticks <- tree_abundance_ticks(high, scale)
  # Share the rounded upper bound across all displayed abundance groups.
  z <- if (mode == "heat") {
    transform_ra(values) / transform_ra(high)
  } else if (scale == "Log10") {
    first <- abundance_ticks[1]
    (pmin(values / first, 1) + log10(pmax(values, first) / first)) / length(abundance_ticks)
  } else values / max(abundance_ticks)
  bars <- function(plot, amount, category, title, offset, dodge = FALSE,
                   separate = FALSE, legend = TRUE, difference = FALSE) {
    tab <- data.frame(tip = ids, amount = as.vector(amount), series = factor(category, levels = groups))
    tab$hover_text <- if (difference && is.null(d$tests)) {
      paste0(lineage, " | ", htmltools::htmlEscape(groups[2]), " - ",
             htmltools::htmlEscape(groups[1]), sprintf("   %+.4g pp", values[,2] - values[,1]))
    } else bar_text(match(tab$tip, ids), tab$series)
    # A transparent endpoint fixes the same radial range for separate panels.
    tab <- rbind(data.frame(tip = ids[1], amount = 1, series = NA, hover_text = NA_character_), tab)
    plot <- plot + ggnewscale::new_scale_fill() +
      ggtreeExtra::geom_fruit(data = tab, geom = geom_col_interactive, orientation = "y",
        mapping = aes(y = tip, x = amount, fill = series, tooltip = hover_text, group = series),
        offset = offset, pwidth = if (difference) .25 else if (separate) .23 else .4,
        position = if (dodge) ggtreeExtra::position_dodgex() else ggtreeExtra::position_identityx(),
        grid.params = list(color = "grey85", linewidth = .2), width = .86,
        show.legend = c(fill = legend, colour = FALSE)) +
      scale_fill_manual(name = title, values = ink, limits = groups, na.value = "transparent",
                        guide = if (legend) "legend" else "none")
    # Remove the scaling endpoint before SVG hit testing.
    layer <- plot$layers[[length(plot$layers)]]
    layer$data <- layer$data[!is.na(layer$data$series), , drop = FALSE]
    if (!difference) {
      # Replace the default normalized grid, retaining its two boundary segments.
      grid <- plot$layers[[length(plot$layers) - 1L]]
      lines <- grid$data
      radial <- lines$x == lines$xend
      positions <- seq(min(lines$x), max(lines$x), length.out = length(abundance_ticks) + 1L)
      rings <- lines[rep(which(radial)[1], length(positions)), , drop = FALSE]
      rings$x <- rings$xend <- positions
      grid$data <- rbind(rings, lines[!radial, , drop = FALSE])
    }
    plot
  }
  if (mode %in% c("paired", "both", "all")) {
    p <- bars(p, z, rep(groups, each = n), "Mean abundance", offset, mode != "all")
  }
  if (mode == "rings") {
    p <- bars(p, z[,1], groups[1], "Inner / outer", offset, separate = TRUE)
    p <- bars(p, z[,2], groups[2], NULL, spacing, separate = TRUE, legend = FALSE)
  }
  heat <- function(plot, x, title, color, offset, percent = FALSE) {
    tab <- data.frame(tip = ids, track = title, score = x)
    ticks <- c(0, .5, 1)
    scores <- if (percent) ticks * 100 else if (scale == "Log10") {
      .001 * (10^(ticks * transform_ra(high)) - 1)
    } else ticks * high
    plot + ggnewscale::new_scale_fill() +
      ggtreeExtra::geom_fruit(data = tab, geom = geom_tile, offset = tile_offset(offset),
        width = (if (uniform) ring_width else .09) * ncol(paths),
        pwidth = if (uniform) ring_width else .1, mapping = aes(y = tip, x = track, fill = score)) +
      scale_fill_gradient(name = title, low = "#F1F4F8", high = color, limits = c(0, 1),
                          breaks = ticks, labels = sprintf("%.3g%%", scores))
  }
  note <- sprintf("Mean abundance (%s) | maximum %.3g%%", scale, high)
  if (scale == "Log10" && mode != "heat") {
    note <- paste(note, sprintf("| Linear below %.3g%%", abundance_ticks[1]))
  }
  next_offset <- spacing
  if (mode == "heat" && (length(groups) > 2L || heat_palette != "auto")) {
    # Map all groups in one layer so identical values have identical colors.
    k <- length(groups)
    if (heat_palette == "auto") heat_palette <- "viridis"
    ramp <- if (heat_palette == "white_blue") c("#FFFFFF", "#0057B8") else sequential_plot_colors(heat_palette)
    span <- (ring_width + spacing) * (k - 1)
    track <- rep(seq_len(k), each = n)
    tab <- data.frame(tip = ids, track = factor(track, levels = seq_len(k)), score = as.vector(z),
                      hover_text = bar_text(rep(seq_len(n), k), groups[track]))
    ticks <- c(0, .5, 1)
    scores <- if (scale == "Log10") .001 * (10^(ticks * transform_ra(high)) - 1) else ticks * high
    p <- p + ggnewscale::new_scale_fill() +
      ggtreeExtra::geom_fruit(data = tab, geom = geom_tile_interactive, offset = tile_offset(offset),
        pwidth = span, width = ring_width * ncol(paths),
        mapping = aes(y = tip, x = track, fill = score, tooltip = hover_text)) +
      scale_fill_gradientn(name = "Mean abundance", colours = ramp,
                           limits = c(0, 1), breaks = ticks, labels = sprintf("%.3g%%", scores))
    order_label <- paste(if (layout == "rectangular") "Left to right" else "Inner to outer",
                         paste(groups, collapse = " > "), sep = " | ")
    note <- paste(c(strwrap(order_label, 85), note), collapse = "\n")
  } else if (mode == "heat") {
    p <- heat(p, z[,1], groups[1], ink[1], offset)
    p <- heat(p, z[,2], groups[2], ink[2], spacing + ring_width / 2)
  }
  if (mode == "heat") next_offset <- spacing + ring_width / 2
  if (mode %in% c("diff", "both")) {
    delta <- values[,2] - values[,1]
    limit <- max(abs(delta))
    p <- bars(p, abs(delta) / if (limit > 0) limit else 1,
              groups[1 + (delta > 0)], "Higher group",
              if (mode == "both") spacing else offset, separate = TRUE, difference = TRUE)
    note <- paste(if (mode == "both") note else "", sprintf("Maximum difference %.3g pp", limit))
  }
  if (prevalence) {
    p <- heat(p, d$prevalence / 100, "Prevalence", "#008579", next_offset, TRUE)
    next_offset <- if (uniform) spacing + ring_width / 2 else spacing
  }
  if (isTRUE(d$sig_ring) || !is.null(d$tree_marker)) {
    dot_colors <- ink
    neutral <- if (external) "Undirected" else "Tie"
    if (isTRUE(d$joint)) dot_colors <- character()
    if (isTRUE(d$joint) || any(d$direction[d$tests$Significant] == neutral)) dot_colors[neutral] <- "grey45"
    if (external && any(d$tests$Status == "Not tested")) {
      if (isTRUE(d$sig_ring)) {
        dot_colors["Not tested"] <- "grey80"
      } else {
        i <- which(d$tests$Status == "Not tested")
        tips <- nodes[match(ids[i], nodes$label), ]
        tips$hover_text <- lineage[i]
        p <- p + ggiraph::geom_point_interactive(data = tips, inherit.aes = FALSE,
          aes(x = x, y = y, tooltip = hover_text), shape = 1, colour = "grey65", size = 1.8)
      }
    }
    marker_title <- if (external) paste0(d$source, "\nq < ", d$alpha) else paste0("BH p < ", d$alpha, "\nHigher mean")
  }
  if (!is.null(d$tree_marker) && any(d$tests$Significant)) {
    path_lines <- paths_active && d$path_style %in% c("branches", "both")
    if (paths_active) {
      ancestors <- marks_path[marks_path$id > n, , drop = FALSE]
      if (path_lines && nrow(ancestors)) {
        # Connect the radial edges along the parent's arc (vertical in rectangular layout).
        children <- split(marks_path$y, marks_path$parent)
        spans <- vapply(seq_len(nrow(ancestors)), function(j) {
          range(ancestors$y[j], children[[as.character(ancestors$id[j])]])
        }, numeric(2))
        ancestors$low <- spans[1, ]
        ancestors$high <- spans[2, ]
        p <- p + geom_segment(data = ancestors, inherit.aes = FALSE,
          aes(x = x, xend = x, y = low, yend = high, colour = I(path_color)),
          linewidth = .9, show.legend = FALSE) +
          ggiraph::geom_segment_interactive(data = ancestors, inherit.aes = FALSE,
            aes(x = parent_x, xend = x, y = y, yend = y, colour = I(path_color), tooltip = hover_text),
            linewidth = .9, show.legend = FALSE)
      }
      if (d$path_style %in% c("nodes", "both") && nrow(ancestors)) {
        p <- p + ggiraph::geom_point_interactive(data = ancestors, inherit.aes = FALSE,
          aes(x = x, y = y, colour = I(path_color), tooltip = hover_text),
          size = 2, show.legend = FALSE)
      }
    }
    # Match by tip ID because the plotted tip order can differ from the test table.
    i <- which(d$tests$Significant)
    tips <- nodes[match(ids[i], nodes$label), ]
    marks <- data.frame(x = tips$x, y = tips$y, parent_x = nodes$x[match(tips$parent, nodes$node)],
                        higher = d$direction[i], hover_text = lineage[i])
    if (path_lines || d$tree_marker %in% c("branches", "both")) {
      p <- p + ggiraph::geom_segment_interactive(data = marks, inherit.aes = FALSE,
        aes(x = parent_x, xend = x, y = y, yend = y, colour = higher, tooltip = hover_text),
        linewidth = .9,
        show.legend = c(colour = !d$sig_ring && d$tree_marker == "branches", fill = FALSE))
    }
    if (d$tree_marker %in% c("nodes", "both")) {
      p <- p + ggiraph::geom_point_interactive(data = marks, inherit.aes = FALSE,
        aes(x = x, y = y, colour = higher, tooltip = hover_text),
        size = 2.3, show.legend = c(colour = !d$sig_ring, fill = FALSE))
    }
    p <- p + scale_colour_manual(name = marker_title, values = dot_colors, limits = names(dot_colors),
                                 guide = guide_legend(override.aes = list(shape = 15, size = 3.5)))
  }
  if (isTRUE(d$sig_ring)) {
    markers <- data.frame(tip = ids, track = track_label, hover_text = lineage,
                       higher = ifelse(d$tests$Significant, d$direction, NA_character_))
    if (external) markers$higher[d$tests$Status == "Not tested"] <- "Not tested"
    marker_map <- aes(y = tip, x = track, fill = higher, tooltip = hover_text)
    marker_layer <- if (sig_style == "tiles") {
      ggtreeExtra::geom_fruit(data = markers, geom = geom_tile_interactive, mapping = marker_map,
        offset = (next_offset + .025) / 2, pwidth = .05, width = .05 * ncol(paths),
        show.legend = c(fill = TRUE, colour = FALSE))
    } else {
      ggtreeExtra::geom_fruit(data = markers, geom = geom_point_interactive, mapping = marker_map,
        offset = (next_offset + .025) / 2, pwidth = .05, shape = if (sig_style == "diamonds") 23 else 21,
        colour = "transparent", stroke = 0, size = 2, show.legend = c(fill = TRUE, colour = FALSE))
    }
    p <- p + ggnewscale::new_scale_fill() + marker_layer +
      scale_fill_manual(name = marker_title, values = dot_colors,
                        limits = names(dot_colors), na.value = "transparent",
                        guide = guide_legend(override.aes = list(shape = 22, size = 3.5)))
    next_offset <- spacing + .025
  }
  totals <- d$totals[names(colors), , drop = FALSE]
  key <- if (length(groups) > 2L) names(colors) else
    paste(names(colors), apply(totals, 1, function(x) paste(sprintf("%.1f%%", x), collapse = " / ")))
  tip_colors <- unname(colors[outer])
  names(colors) <- key
  p <- tile(p, key[match(outer, rownames(totals))], colors, d$outer, next_offset, .045)
  p <- p + labs(caption = note) + plot_legend_theme() +
    theme(text = element_text(family = family, size = base_size), legend.position = "right",
    legend.key.size = grid::unit(3.6, "mm"), plot.margin = ggplot2::margin(4, 8, 8, 2))
  if (layout %in% c("fan", "circular")) p$coordinates <- tree_polar_coord(p$coordinates)
  if (labels) {
    # Measure the final tile edge after all optional tracks have been laid out.
    built <- ggplot2::ggplot_build(p)
    edge <- max(built$data[[length(p$layers)]]$xmax)
    tips <- nodes[match(ids, nodes$label), ]
    tip_names <- paths[[ncol(paths)]]
    polar <- layout != "rectangular"
    angle <- rep(0, n)
    if (polar) {
      point <- p$coordinates$transform(data.frame(x = edge, y = tips$y),
                                       built$layout$panel_params[[1]])
      angle <- atan2(point$y - .5, point$x - .5) * 180 / pi
    }
    left <- abs(angle) > 90
    # Reserve space for the longest name at the current tree and font sizes.
    fraction <- min(.75, max(nchar(tip_names, type = "width")) * font_scale /
                      (zoom * (if (polar) 58 else 130)))
    p <- p + ggplot2::annotate("text", x = edge * 1.015, y = tips$y, label = tip_names,
      angle = ifelse(left, angle + 180, angle), hjust = as.numeric(left),
      size = 2.3 * font_scale, family = family, colour = tip_colors) +
      ggplot2::expand_limits(x = edge * 1.015 / (1 - fraction))
  }
  if (layout == "fan" && gap > 0 && ring_labels) {
    titles <- c(if (d$inner != "None") d$inner,
                switch(mode, all = "Mean RA", paired = "Paired RA", rings = groups,
                       heat = groups, diff = "Difference", both = c("Paired RA", "Difference")),
                if (prevalence) "Prevalence", if (isTRUE(d$sig_ring)) track_label, d$outer)
    if (mode == "rings") {
      p <- p + labs(caption = paste("Inner to outer", paste(groups, collapse = " > "), note, sep = " | "))
    }
    p <- annotate_taxonomic_rings(p, n, titles, zoom, mode, abundance_ticks,
                                  if (mode %in% c("both", "diff")) limit else 0, font_scale, family)
  }
  p
}

mod_taxonomic_tree_server <- function(id, ps_obj, active = function() TRUE, da_sources = list(),
                                      shotgun = FALSE) {
  moduleServer(id, function(input, output, session) {
    if (shotgun) {
      # Metadata stays separate so that a new rank keeps the selected variables.
      source <- ps_obj
      ps_obj <- shotgun_model_samples(source)
      model_data <- shotgun_model_input(source, input, output, session, "rank", drop_empty = TRUE,
                                        note = "Classified taxa only.")
    } else {
      model_data <- ps_obj
    }
    external <- reactive(!identical(input$mode, "all") && isTRUE(input$source %in% names(da_sources)))
    imported <- reactive({
      if (!external()) return(NULL)
      tryCatch(da_sources[[input$source]](), shiny.silent.error = function(e) NULL)
    })
    da_prompt <- reactive({
      if (external() && is.null(imported())) paste("Please run", input$source, "first.")
    })
    depth <- reactive(if (external()) req(imported())$rank else input$rank)
    observe({
      run <- imported()
      choices <- run$choices
      labels <- paste(choices, "vs.", run$reference)
      updateSelectInput(session, "contrast", choices = if (length(choices)) setNames(choices, labels) else character())
    })
    output$da_status <- renderUI({
      if (!external()) return(NULL)
      run <- imported()
      if (is.null(run)) return(da_prompt())
      div(strong(run$group), " | Tree depth: ", run$rank, textOutput(session$ns("da_counts")))
    })
    output$da_counts <- renderText({
      d <- result()
      sig <- d$tests$Significant
      groups <- colnames(d$values)
      paste0(sprintf("Displayed: %d tested, %d significant, %d not tested.",
                     sum(d$tests$Status != "Not tested"), sum(sig),
                     sum(d$tests$Status == "Not tested")),
             if (!isTRUE(d$joint)) paste0(" Model direction: ",
               paste(groups, tabulate(match(d$direction[sig], groups), 2L), collapse = ", ")))
    })
    metadata <- reactive({
      ps <- req(ps_obj())
      md <- phyloseq::sample_data(ps, errorIfNULL = FALSE)
      if (is.null(md)) return(data.frame(row.names = phyloseq::sample_names(ps)))
      as(md, "data.frame")[phyloseq::sample_names(ps), , drop = FALSE]
    })
    register_profile_group_selectors(input, output, session,
      reactive(names(metadata())[tolower(names(metadata())) != "sampleid"]),
      "primary", "secondary", secondary_none = c("None" = ""))
    if (!shotgun) observeEvent(ps_obj(), {
      updateSelectInput(session, "rank", choices = tree_ranks(ps_obj()), selected = "ASV")
    })
    observe({
      ps <- if (external()) req(imported())$ps else req(model_data())
      ranks <- tree_ranks(ps, shotgun)
      req(depth() %in% ranks)
      ranks <- ranks[seq_len(match(depth(), ranks))]
      updateSelectInput(session, "outer", choices = ranks,
                        selected = if ("Phylum" %in% ranks) "Phylum" else ranks[1])
      updateSelectInput(session, "inner", choices = c("None", ranks),
                        selected = if ("Genus" %in% ranks) "Genus" else "None")
    })
    groups <- reactive({
      if (req(input$mode) == "all") {
        ps <- req(ps_obj())
        return(rep("All samples", phyloseq::nsamples(ps)))
      }
      md <- metadata()
      validate(need(input$primary %in% names(md), "Select a metadata variable for comparison."))
      cols <- intersect(c(input$primary, input$secondary), names(md))
      g <- do.call(paste, c(lapply(cols, function(col) md[[col]]), sep = " / "))
      g[!complete.cases(md[cols]) | !nzchar(trimws(g))] <- NA_character_
      g
    })
    observe({
      req(input$mode, input$mode != "all")
      choices <- sort(unique(groups()))
      if (input$mode == "heat") {
        updateSelectizeInput(session, "heat_groups", choices = choices, selected = choices)
        return()
      }
      updateSelectInput(session, "ref", choices = choices, selected = head(choices, 1))
      updateSelectInput(session, "cmp", choices = choices, selected = head(choices[-1], 1))
    })
    # Subscribe to tab changes only while waiting to start work.
    analysis <- cached_analysis(function() {
      if (!isolate(active())) req(active())
      run <- imported()
      req(is.null(da_prompt()))
      ps <- if (external()) run$ps else if (!is.null(ps_obj())) model_data()
      validate_taxa_plot_data(ps, "taxonomic tree")
      g <- if (external()) run$groups else groups()
      if (shotgun && !external()) {
        # Samples without classified abundance are absent from the profile.
        g <- g[match(phyloseq::sample_names(ps), phyloseq::sample_names(ps_obj()))]
      }
      selected <- "All samples"
      if (external()) {
        req(input$contrast %in% run$choices)
        selected <- c(run$reference, input$contrast)
      } else if (input$mode == "heat") {
        selected <- unique(input$heat_groups)
        validate(need(length(selected) >= 2L && all(selected %in% g),
                      "Select at least two groups for heatmap rings."))
      } else if (input$mode != "all") {
        selected <- c(input$ref, input$cmp)
        validate(need(length(unique(selected)) == 2 && all(selected %in% g),
                      "Select two distinct groups."))
      }
      req(depth() %in% tree_ranks(ps, shotgun))
      list(ps = ps, rank = depth(), groups = g, selected = selected, external = external(),
           profile = shotgun)
    }, function(args) do.call(tree_summary, args))
    comparison <- reactive({
      if (!external()) return(NULL)
      da_contrast(req(imported()), input$source, input$contrast,
                  if (input$source == "MaAsLin3") req(input$model) else "main")
    })
    result <- reactive({
      summary <- analysis()
      ranks <- names(summary$paths)
      req(input$outer %in% ranks, input$inner %in% c("None", ranks))
      req(input$top, input$min_ra, input$prev)
      validate(need(input$top >= 1 && input$top <= 1000 && input$top == floor(input$top),
                    "Choose 1 to 1000 tips."))
      tree_display(summary, input$outer, input$inner, input$top, input$min_ra, input$prev,
                   input$alpha, isTRUE(input$sig_only), comparison(), isTRUE(input$tested_only))
    })
    display_data <- reactive({
      d <- result()
      enabled <- !is.null(d$tests) && isTRUE(input$show_sig)
      d$sig_ring <- enabled && input$sig_location %in% c("ring", "both")
      if (enabled && input$sig_location %in% c("tree", "both")) d$tree_marker <- input$tree_marker
      if (!is.null(d$tree_marker) && isTRUE(input$ancestry) && ncol(d$paths) > 1L) {
        d$path_style <- req(input$path_style)
        d$fade_paths <- isTRUE(input$fade_paths)
        d$shade_paths <- isTRUE(input$shade_paths)
      }
      d
    })
    marker_style <- reactive(if (is.null(input$sig_style)) "dots" else input$sig_style)
    output$tree_legend_box <- renderUI({
      req_plot_legend_tab(session, if (shotgun) "Shotgun Taxonomic Tree" else "Taxonomic Tree")
      d <- display_data()
      groups <- colnames(d$values)
      n <- nrow(d$paths)
      rectangular <- input$layout == "rectangular"
      details <- c(
        if (shotgun) "Samples with zero classified abundance are excluded." else
          "Samples with zero total counts are excluded.",
        if (n == 1) "Only one taxon passes the filters. Bars show mean relative abundance."
        else c(
          "Branch lengths represent taxonomic levels, not evolutionary distances.",
          if (!rectangular) "Sector width reflects the number of displayed tips.",
          if (is.null(d$path_style)) sprintf("Branch colors indicate %s.", d$outer)
          else sprintf("Outer ring colors indicate %s.", d$outer),
          if (length(groups) <= 2) "Legend percentages include all taxa before display filtering, in the group order shown above.",
          switch(input$mode,
            all = "Bars show mean relative abundance across samples.",
            paired = "Paired bars show each group's mean relative abundance.",
            both = "Paired bars show each group's mean relative abundance.",
            rings = paste("Bars show mean relative abundance", if (rectangular) "from left to right" else "from inner to outer", "in group order."),
            heat = paste("Color intensity shows mean relative abundance", if (rectangular) "from left to right" else "from inner to outer", "in group order.")),
          if (input$mode %in% c("diff", "both")) "Difference bars show the absolute gap in percentage points (pp). Color identifies the group with the higher mean.",
          if (isTRUE(input$prevalence)) "Prevalence is the percentage of included samples in which the taxon was detected."
        ),
        if (length(groups) == 2) c(
          sprintf("Signed differences are %s minus %s in percentage points.", groups[2], groups[1]),
          if (!is.null(d$source)) sprintf("%s results for %s vs. %s use q < %g before display filtering.",
                                          d$source, groups[2], groups[1], d$alpha) else
          sprintf("Two-sided Wilcoxon rank-sum tests compare independent samples. Significance requires BH-adjusted p < %g across taxa detected in either group at the selected depth before display filtering.", d$alpha),
          if (n > 1 && !is.null(d$source) && any(d$tests$Status == "Not tested")) {
            if (d$sig_ring) "Light gray ring markers indicate untested taxa."
            else if (!is.null(d$tree_marker)) "Open gray nodes indicate untested taxa."
          },
          if (n > 1 && !is.null(d$tree_marker)) paste(
            switch(d$tree_marker, nodes = "Colored tip nodes", branches = "Thick terminal branches",
                   both = "Colored tip nodes and thick terminal branches"),
            "mark significant taxa at the selected depth. Parent clades were not tested."),
          if (n > 1 && !is.null(d$path_style) && any(d$tests$Significant)) c(
            "Highlighted ancestors trace displayed significant tips. Dark gray indicates mixed or undirected effects.",
            if (d$fade_paths) "Light gray branches lie outside those paths.",
            if (d$shade_paths) sprintf(
              "Shading marks only the immediate parent clades (%s) of displayed significant %s tips. It replaces standard clade shading and does not imply significance at the parent level.",
              names(d$paths)[ncol(d$paths) - 1L], depth())),
          if (n > 1 && d$sig_ring) paste(
            switch(marker_style(), dots = "Dots", diamonds = "Diamonds", tiles = "Tiles"),
            "mark significant taxa in the outer track."),
          if (n > 1 && (d$sig_ring || !is.null(d$tree_marker)))
            if (!is.null(d$source)) paste(sum(d$tests$Significant), "of", n, "displayed taxa are significant.",
              if (isTRUE(d$joint)) "Joint tests have no single direction." else
                "Marker colors follow model effects. Positive effects favor the comparison group.") else
            sprintf("%d of %d displayed taxa are significant. Marker colors indicate the group with the higher mean. Gray indicates equal means.",
                    sum(d$tests$Significant), n),
          if (isTRUE(input$sig_only)) "Only significant taxa are shown."
        )
      )
      tagList(
        tags$div(class = "app-legend-text",
          tags$strong(sprintf("%s | %d %s", depth(), n, if (n == 1) "tip" else "tips")),
          " | ", paste(sprintf("%s (n = %d)", groups, d$sizes), collapse = " vs "),
          tags$div(paste(details, collapse = " "))),
        tags$hr(class = "app-result-separator")
      )
    })
    outputOptions(output, "tree_legend_box", suspendWhenHidden = FALSE, priority = -10)
    table_data <- reactive({
      d <- result()
      tab <- cbind(d$paths, setNames(as.data.frame(d$values), paste0(colnames(d$values), " (%)")),
                   "Prevalence (%)" = d$prevalence)
      if (ncol(d$values) == 2) tab[["Comparison - reference (pp)"]] <- d$values[,2] - d$values[,1]
      if (!is.null(d$tests)) tab <- cbind(tab, d$tests)
      tab
    })
    output$table <- DT::renderDT({
      tab <- table_data()
      widget <- DT::datatable(tab, rownames = FALSE, options = list(scrollX = TRUE))
      probs <- intersect(names(tab), c("P_value", "BH_adjusted_P", "Q_value"))
      if (length(probs)) widget <- DT::formatSignif(widget, columns = probs, digits = 4)
      DT::formatRound(widget, columns = which(vapply(tab, is.numeric, logical(1)) & !names(tab) %in% probs), digits = 2)
    })
    draw <- function(family = "sans") {
      req(input$layout, input$mode, input$scale)
      gap <- if (input$layout == "fan") req(input$gap) else 0
      validate(need(gap >= 0 && gap <= 90, "Choose an opening angle from 0 to 90 degrees."))
      base_size <- req(input$base_size)
      validate(need(base_size >= 6 && base_size <= 30, "Choose a base font size from 6 to 30."))
      draw_taxonomic_tree(display_data(), input$mode, input$scale, gap, input$labels,
                          input$layout, input$highlight, input$prevalence, req(input$color_palette),
                          if (input$mode == "heat") req(input$heat_palette) else "auto",
                          !identical(input$ring_labels, FALSE), radius(),
                          ring_width = if (input$mode == "heat") req(input$ring_width) / 100 else NULL,
                          sig_style = marker_style(), base_size = base_size, family = family)
    }
    download_plot <- function() {
      draw() +
        labs(title = "Taxonomic Tree") +
        plot_title_theme(input$base_size, hjust = 0, subtitle = nrow(result()$paths) == 1L) +
        theme(plot.title.position = "plot")
    }
    radius <- reactive({
      if (identical(input$layout, "rectangular")) return(1)
      size <- req(input$radius)
      validate(need(size >= 50 && size <= 200, "Choose a tree size from 50% to 200%."))
      size / 100
    })
    tree_size <- reactive(list(width = round(1000 * radius()), height = round(840 * radius())))
    register_plot_area_size("tree_stage", tree_size, active = active)
    output$tree_frame <- renderUI({
      size <- tree_size()
      prompt <- da_prompt()
      if (!is.null(prompt)) {
        return(htmltools::tagAppendAttributes(plot_status_ui(prompt),
          style = sprintf("width: %dpx; height: %dpx; box-sizing: border-box;", size$width, size$height)))
      }
      ggiraph::girafeOutput(session$ns("tree"), width = paste0(size$width, "px"),
                            height = paste0(size$height, "px"))
    })
    output$tree <- ggiraph::renderGirafe({
      req(input$mode, input$base_size)
      family <- NULL
      if (isTRUE(input$outline_text)) {
        notice <- session$ns("outline_error")
        family <- tryCatch(tree_outline_family(), error = function(e) {
          updateCheckboxInput(session, "outline_text", value = FALSE)
          showNotification(tags$div(tags$strong("Font outlines are unavailable."),
                                    tags$div(conditionMessage(e)),
                                    tags$div("Render Text as Paths was turned off. Using browser-rendered text.")),
                           id = notice, duration = NULL, type = "warning", session = session)
          NULL
        })
        if (!is.null(family)) removeNotification(notice, session = session)
      }
      font <- if (is.null(family)) tryCatch(tree_server_font(), error = function(e) {
        message("Taxonomic Tree: browser font fallback: ", conditionMessage(e))
        list(fonts = list())
      }) else list(fonts = list())
      widget <- ggiraph::girafe(code = print_tree_svg(draw, family), width_svg = 1000 / 96 * radius(), height_svg = 8.75 * radius(),
        fonts = font$fonts, dependencies = font$dependencies,
        options = list(ggiraph::opts_tooltip(
          css = "background:#17324a;color:white;padding:8px 12px;border-radius:5px;max-width:360px;white-space:normal;font-size:13px;",
          delay_mouseover = 60, delay_mouseout = 80)))
      htmlwidgets::onRender(widget, "function(el) {
        el.dispatchEvent(new CustomEvent('plotlegend:widgetready', {bubbles: true}));
      }")
    })
    output$png <- downloadHandler("taxonomic-tree.png", function(file) {
      png(file, width = round(3750 * radius()), height = round(3000 * radius()), res = 300)
      on.exit(dev.off())
      print_taxonomic_tree(download_plot())
    })
    output$pdf <- downloadHandler("taxonomic-tree.pdf", function(file) {
      pdf(file, width = 12.5 * radius(), height = 10 * radius())
      on.exit(dev.off())
      print_taxonomic_tree(download_plot())
    })
    output$csv <- downloadHandler("taxonomic-tree.csv", function(file) {
      write.csv(table_data(), file, row.names = FALSE)
    })
  })
}
