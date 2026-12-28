taxa_comparison_plot_types <- c(
  "Box plot" = "boxplot", "Violin plot" = "violin", "Jitter plot" = "jitter",
  "Bar plot" = "barplot", "Scatter plot" = "scatter"
)

taxa_comparison_y_transform <- function(scale) {
  # Keep plotted intervals and fitted curves within the abundance scale at zero.
  switch(
    scale,
    hellinger = scales::new_transform(
      "Square root of relative abundance",
      transform = function(x) sqrt(pmax(x, 0) / 100),
      inverse = function(x) 100 * x^2
    ),
    log_tss = scales::new_transform(
      "Log10(relative abundance % + 1)",
      transform = function(x) log10(pmax(x, 0) + 1),
      inverse = function(x) 10^x - 1
    )
  )
}

compute_taxa_comparison_auto_dims <- function(n_x_positions, n_facet_rows) { # nolint: object_length_linter.
  width <- min(max(300, 220 + n_x_positions * 20), 1200)
  height <- min(max(360, 220 + n_facet_rows * 200), 1600)
  list(width = width, height = height)
}

taxa_comparison_facet_layout <- function(options, n_panels) {
  if (!options$manual_facet_layout) return(list(ncol = NULL, nrow = NULL))
  facet_count <- function(value) {
    if (length(value) == 1L && is.finite(value) && value >= 1) min(as.integer(value), n_panels) else NULL
  }
  ncol <- facet_count(options$facet_ncol)
  nrow <- facet_count(options$facet_nrow)
  if (!is.null(ncol) && !is.null(nrow) && ncol * nrow < n_panels) nrow <- ceiling(n_panels / ncol)
  list(ncol = ncol, nrow = nrow)
}

taxa_plot_outliers <- function(values) {
  if (length(values) < 5L) return(rep(FALSE, length(values)))
  quartiles <- stats::quantile(values, c(0.25, 0.75), names = FALSE)
  spread <- diff(quartiles)
  values < quartiles[1L] - 1.5 * spread | values > quartiles[2L] + 1.5 * spread
}

taxa_detection_counts <- function(grouped_data) {
  dplyr::summarise(
    grouped_data,
    detected = dplyr::n_distinct(Sample[Detected]),
    samples = dplyr::n_distinct(Sample),
    prevalence = 100 * detected / samples,
    .groups = "drop"
  )
}

taxa_comparison_bar_layer <- function(data, group_levels, use_pattern) {
  if (use_pattern && requireNamespace("ggpattern", quietly = TRUE) &&
        "geom_crossbar_pattern" %in% getNamespaceExports("ggpattern")) {
    patterns <- setNames(rep(c("stripe", "stripe", "crosshatch", "none"), length.out = length(group_levels)), group_levels)
    angles <- setNames(rep(c(45, -45, 0, 0), length.out = length(group_levels)), group_levels)
    return(list(
      ggpattern::geom_crossbar_pattern(
        data = data,
        mapping = ggplot2::aes(x = Group, y = mean_ab, ymin = pmin(scale_min, mean_ab), ymax = pmax(scale_min, mean_ab),
                               fill = Group, pattern = Group, pattern_angle = Group),
        inherit.aes = FALSE, alpha = 0.85, width = 0.7, color = "#333333", linewidth = 0.25,
        middle.linewidth = 0, pattern_fill = "white", pattern_colour = "#222222", pattern_density = 0.01,
        pattern_spacing = 0.03
      ),
      ggpattern::scale_pattern_manual(values = patterns, drop = FALSE),
      ggpattern::scale_pattern_angle_manual(values = angles, drop = FALSE),
      ggplot2::guides(pattern = "none", pattern_angle = "none")
    ))
  }
  ggplot2::geom_crossbar(
    data = data,
    mapping = ggplot2::aes(x = Group, y = mean_ab, ymin = pmin(scale_min, mean_ab), ymax = pmax(scale_min, mean_ab),
                           fill = Group),
    inherit.aes = FALSE, alpha = 0.8, width = 0.7, color = "#333333", linewidth = 0.25, middle.linewidth = 0
  )
}

## UI
mod_taxa_comparison_ui <- function(id, shotgun = FALSE, functional = FALSE) {
  ns <- NS(id)
  tagList(
    tags$style(HTML("
      /* Loading and wait messages follow the computed plot size (see register_plot_area_size()). */
      .taxa-comparison-stage {
        --taxa-plot-loading-width: var(--plot-area-width, 900px);
        --taxa-plot-loading-height: var(--plot-area-height, 700px);
      }
      .taxa-comparison-stage:not(:has(.shiny-output-error, .shiny-plot-output img[src])) {
        width: min(var(--taxa-plot-loading-width), 100%);
        min-height: var(--taxa-plot-loading-height);
      }
      .taxa-comparison-stage:not(:has(.shiny-output-error, .shiny-plot-output img[src])) > .taxa-plot-loading {
        display: flex;
      }
    ")),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("square-poll-vertical"), if (functional) "Functional Comparison" else "Taxa Comparison"),
        hr(),
        profile_group_selectors(ns, "group_var", "Primary Variable",
                                "secondary_group_var", "Secondary Variable"),
        hr(),
        h4(icon("sliders"), "Module Settings"),
        if (!functional) selectInput(
          ns("tax_level"),
          "Taxonomic Level",
          choices = if (shotgun) NULL else c("ASV", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
          selected = "Genus"
        ),
        selectizeInput(
          ns("taxa_selected"),
          if (functional) "Features to Compare" else "Taxa to Compare",
          choices = NULL,
          multiple = TRUE,
          options = list(
            placeholder = if (functional) "Select one or more features" else "Select one or more taxa",
            plugins = list("remove_button")
          )
        ),
        checkboxInput(
          ns("show_p_lt_0_05_only"),
          "Show only q-value < 0.05",
          value = FALSE
        ),
        selectInput(
          ns("abundance_mode"),
          "Transformation",
          choices = if (shotgun) c("Relative abundance (%)" = "relative",
                                   "Log10(percent + 1)" = "log_tss",
                                   if (!functional) c("Centered log-ratio (CLR)" = "clr")) else c(
            "Centered log-ratio (CLR)" = "clr",
            "Relative abundance (TSS)" = "relative",
            "Log TSS (plot and tests)" = "log_tss"
          ),
          selected = if (shotgun) "relative" else "clr"
        ),
        conditionalPanel(
          "input.abundance_mode === 'relative'", ns = ns,
          selectInput(
            ns("y_axis_scale"),
            "Y-axis Scale",
            choices = c("Raw" = "raw", "Square Root (Hellinger)" = "hellinger", "Log TSS (Log10(% + 1))" = "log_tss"),
            selected = "raw"
          )
        ),
        selectInput(
          ns("plot_type"),
          "Plot Type",
          choices = taxa_comparison_plot_types,
          selected = "violin"
        ),
        checkboxInput(ns("enable_longitudinal"), "Within-Subject Pairing", value = FALSE),
        conditionalPanel(
          condition = sprintf("input['%s'] == true", ns("enable_longitudinal")),
          selectInput(
            ns("subject_id_var"),
            "Subject Identifier",
            choices = character(0),
            selected = NULL
          )
        ),
        checkboxInput(ns("show_trend_line"), "Regression Line", value = FALSE),
        conditionalPanel(
          condition = sprintf("input['%s'] == true", ns("show_trend_line")),
          tagList(
            selectInput(
              ns("trend_group_type"),
              "Group Variable Type",
              choices = c(
                "Categorical" = "categorical",
                "Continuous (numeric)" = "continuous"
              ),
              selected = "categorical"
            ),
            selectInput(
              ns("trend_line_method"),
              "Regression Method",
              choices = c(
                "Spearman" = "spearman",
                "Pearson" = "pearson"
              ),
              selected = "spearman"
            )
          )
        ),
        hr(),
        tags$details(
          tags$summary(
            h4(icon("sliders"), "Statistical Testing", style = "display: inline; margin: 0;")
          ),
          br(),
          conditionalPanel(
            condition = sprintf("!input['%s']", ns("show_trend_line")),
            checkboxInput(ns("show_overall"), "Show Kruskal-Wallis p-value (3+ groups)", FALSE)
          ),
          checkboxInput(ns("show_p_val"), "Pairwise p-value Bars", value = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == true", ns("show_p_val")),
            checkboxInput(ns("show_sig_only"), "Only p-values < 0.05", value = TRUE),
            checkboxInput(ns("show_sig_as_marks"), "Significance Marks", value = TRUE)
          ),
          selectInput(
            ns("stat_method"),
            "Pairwise Statistical Method",
            choices = c(
              "Wilcoxon" = "wilcox.test",
              "T-test" = "t.test"
            ),
            selected = "wilcox.test"
          ),
          selectInput(
            ns("p_adjust_method"),
            "Pairwise Multiple Testing Correction",
            choices = c(
              "None" = "none",
              "Holm" = "holm",
              "BH (FDR)" = "BH",
              "Bonferroni" = "bonferroni"
            ),
            selected = "BH"
          ),
          numericInput(ns("min_prevalence"), "Minimum Prevalence for Testing (%)",
                       value = 10, min = 0, max = 100, step = 1),
          tags$small("Use 0 to test without a prevalence filter.")
        ),
        hr(),
        h4(icon("up-right-and-down-left-from-center"), "Display Options"),
        htmltools::tagAppendAttributes(
          checkboxInput(ns("manual_facet_layout"), "Manual Facet Rows/Cols", value = FALSE),
          style = "margin-bottom: 2px;"
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] == true", ns("manual_facet_layout")),
          display_options_grid(
            numericInput(ns("facet_ncol"), "Facet Columns (ncol)", value = 0, min = 0, step = 1),
            numericInput(ns("facet_nrow"), "Facet Rows (nrow)", value = 0, min = 0, step = 1)
          ),
          tags$small("Use 0 to keep automatic value for each field.")
        ),
        automatic_plot_size_inputs(
          ns,
          numericInput(ns("plot_width"), "Plot Width (px)", value = 400, min = 300, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)", value = 500, min = 300, step = 50)
        ),
        display_options_grid(
          numericInput(ns("base_size"), "Base Font Size", value = 14, min = 6, max = 30, step = 1),
          numericInput(ns("dot_size"), "Dot Size", value = 4, min = 0.5, max = 10, step = 0.5)
        ),
        display_options_grid(
          selectInput(ns("x_label_angle"), "X label angle",
                      choices = plot_x_label_angle_choices, selected = "0"),
          selectInput(ns("color_palette"), "Color Palette", group_plot_palettes, selected = "set2")
        ),
        htmltools::tagAppendAttributes(
          checkboxInput(ns("use_ggpattern"), "Use ggpattern (Bar Plot)", value = FALSE),
          style = "margin-bottom: 2px;"
        ),
        display_options_end(
          checkboxInput(ns("exclude_plot_outliers"), "Exclude Outliers from Plot", value = FALSE)
        ),
        h5(icon("download"), "Download Plot"),
        div(
          style = "display: flex; gap: 4px; flex-wrap: nowrap;",
          downloadButton(
            ns("download_taxa_plot"),
            "Plot (PNG)",
            class = "app-download-pair"
          ),
          downloadButton(
            ns("download_taxa_data"),
            "Data (TSV)",
            class = "app-download-pair"
          )
        ),
        if (!shotgun) taxa_full_matrix_ui(ns)
      ),
      mainPanel(
        width = 10,
        h4(profile_plot_spec("compare", shotgun, functional)$title),
        if (shotgun) uiOutput(ns("shotgun_info")),
        div(
          class = "taxa-comparison-result",
          div(
            id = ns("taxa_comparison_stage"),
            class = "taxa-plot-stage taxa-comparison-stage",
            `data-plot-area` = NA,
            uiOutput(ns("taxa_comparison_container"), class = "taxa-plot-container"),
            taxa_plot_loading(if (functional) "functional comparison plot" else "taxa comparison plot")
          ),
          conditionalPanel(
            "output.taxa_comparison_plot_ready === 'ready'", ns = ns,
            plot_legend_output(ns, "taxa_legend_box", c("taxa_comparison_plot")),
            uiOutput(ns("taxa_detection_summary")),
            uiOutput(ns("test_notices")),
            uiOutput(ns("taxa_status_separator")),
            h5(icon("circle-info"), "Comparison Status"),
            uiOutput(ns("comparison_status_box"))
          )
        )
      )
    )
  )
}

## Server
taxa_overall_p <- function(values, groups, subjects = NULL) {
  if (is.null(subjects)) return(stats::kruskal.test(values, groups)$p.value)

  # Reduce replicate measurements before retaining complete subject blocks.
  valid <- !is.na(subjects) & nzchar(as.character(subjects))
  if (!any(valid)) return(NA_real_)
  blocks <- tapply(values[valid], list(as.character(subjects[valid]), as.character(groups[valid])),
                   stats::median, na.rm = TRUE)
  blocks <- blocks[complete.cases(blocks), , drop = FALSE]
  if (nrow(blocks) < 2L || ncol(blocks) < 3L) return(NA_real_)
  stats::friedman.test(blocks)$p.value
}

# Keep the reason beside each p-value in both inline and queued panel results.
taxa_pairwise_results <- function(request) {
  skipped <- function(reason) list(p = NA_real_, reason = reason)
  compare <- function(data, groups) {
    if (request$paired) {
      ids <- data$LongitudinalSubject
      data <- data[!is.na(ids) & nzchar(ids), , drop = FALSE]
      paired_values <- function(group) {
        data[data$Group == group, , drop = FALSE] |>
          dplyr::group_by(LongitudinalSubject) |>
          dplyr::summarise(value = stats::median(AbundancePlot, na.rm = TRUE), .groups = "drop")
      }
      pairs <- dplyr::inner_join(paired_values(groups[1]), paired_values(groups[2]),
                                 by = "LongitudinalSubject", suffix = c(".a", ".b"))
      pairs <- pairs[is.finite(pairs$value.a) & is.finite(pairs$value.b), , drop = FALSE]
      if (nrow(pairs) < 2L) {
        return(skipped(sprintf("Matched subjects: %d. At least 2 are required.", nrow(pairs))))
      }
      data <- data[data$LongitudinalSubject %in% pairs$LongitudinalSubject, , drop = FALSE]
      a <- pairs$value.a
      b <- pairs$value.b
    } else {
      a <- data$AbundancePlot[data$Group == groups[1]]
      b <- data$AbundancePlot[data$Group == groups[2]]
      if (length(a) < 2L || length(b) < 2L) {
        return(skipped(sprintf("Sample counts: %d vs %d. Each group needs at least 2 samples.", length(a), length(b))))
      }
    }
    if (request$is_clr && !any(data$Detected & is.finite(data$AbundancePlot) & data$Group %in% groups)) {
      return(skipped("The taxon was not detected in either group among the samples used for this comparison."))
    }

    p <- tryCatch({
      if (request$method == "fisher.test") {
        detected <- c(sum(a == 1), sum(b == 1))
        stats::fisher.test(cbind(detected, c(length(a), length(b)) - detected))$p.value
      } else if (request$method == "wilcox.test") {
        stats::wilcox.test(a, b, paired = request$paired)$p.value
      } else {
        stats::t.test(a, b, paired = request$paired)$p.value
      }
    }, error = function(e) NA_real_)
    if (is.finite(p)) return(list(p = p, reason = ""))
    if (request$paired && isTRUE(all(a == b))) return(skipped("All paired differences are zero."))
    values <- c(a, b)
    if (!request$paired && all(values == 0, na.rm = TRUE) && any(is.finite(values))) {
      return(skipped("All observed values are zero."))
    }
    if (length(unique(values[is.finite(values)])) == 1L) return(skipped("All observed values are identical."))
    if (request$method == "t.test") {
      if (min(sum(is.finite(a)), sum(is.finite(b))) < 2L) return(skipped("The t-test requires 2 valid observations per group."))
      return(skipped("The t-test could not estimate a reliable standard error."))
    }
    skipped("The test did not return a finite p-value.")
  }
  lapply(request$data, function(panel) {
    tests <- lapply(panel$comparisons, function(groups) compare(panel$data, groups))
    list(p = vapply(tests, `[[`, numeric(1), "p"),
         reason = vapply(tests, `[[`, character(1), "reason"))
  })
}

mod_taxa_comparison_server <- function(id, ps_obj, meta_cols, active_tab = NULL, plot_order = function() NULL,
                                       preview = NULL, shotgun = FALSE, functional = FALSE) {
  moduleServer(id, function(input, output, session) {
    plot_tab <- profile_plot_spec("compare", shotgun, functional)$tab
    if (shotgun) ps_obj <- shotgun_plot_input(ps_obj, input, output, session, "tax_level", functional)
    is_preview <- !is.null(preview)
    if (is_preview) input <- preview$input
    if (!is_preview) observeEvent(input$enable_longitudinal, {
      paired <- isTRUE(input$enable_longitudinal)
      labels <- if (paired) c("Wilcoxon signed-rank", "Paired t-test") else c("Wilcoxon", "T-test")
      updateSelectInput(session, "stat_method", choices = setNames(c("wilcox.test", "t.test"), labels),
                        selected = input$stat_method)
      method <- if (paired) "Friedman" else "Kruskal-Wallis"
      updateCheckboxInput(session, "show_overall", label = paste("Show", method, "p-value (3+ groups)"))
    })
    tax_level <- reactive(if (is_preview) preview$selection()$rank else if (functional) functional_feature_name(ps_obj()) else input$tax_level)
    primary_group <- reactive(if (is_preview) preview$selection()$primary_group else input$group_var)
    secondary_group <- reactive({
      if (is_preview) return(preview$selection()$secondary_group)
      if (!identical(input$secondary_group_var, "none")) input$secondary_group_var
    })

    resolve_meta_colname <- function(requested, available) {
      if (is.null(requested) || is.null(available) || length(available) == 0) {
        return(requested)
      }
      if (requested %in% available) {
        return(requested)
      }
      matched <- available[make.names(available) == make.names(requested)]
      if (length(matched) > 0) {
        return(matched[1])
      }
      requested
    }

    taxa_selected_memory <- reactiveVal(character(0))

    get_manual_facet_layout <- function(is_secondary, n_taxa) {
      if (isTRUE(is_secondary) || !isTRUE(input$manual_facet_layout)) return(list(ncol = NULL, nrow = NULL))
      taxa_comparison_facet_layout(
        list(manual_facet_layout = TRUE, facet_ncol = input$facet_ncol, facet_nrow = input$facet_nrow),
        max(1L, as.integer(n_taxa))
      )
    }

    measure_facet_layout <- function(df, is_secondary, manual_ncol = NULL, manual_nrow = NULL) {
      if (nrow(df) == 0) {
        return(list(n_facet_cols = 1L, n_facet_rows = 1L))
      }
      if (isTRUE(is_secondary)) {
        return(list(
          n_facet_cols = max(1L, as.integer(dplyr::n_distinct(df$PrimaryGroup))),
          n_facet_rows = max(1L, as.integer(dplyr::n_distinct(df$Taxa)))
        ))
      }

      p_layout <- ggplot2::ggplot(df, ggplot2::aes(x = Group, y = AbundancePlot)) +
        ggplot2::geom_blank() +
        ggplot2::facet_wrap(~ Taxa, scales = "free_y", ncol = manual_ncol, nrow = manual_nrow)
      layout_df <- ggplot2::ggplot_build(p_layout)$layout$layout
      if (is.null(layout_df) || nrow(layout_df) == 0) {
        return(list(n_facet_cols = 1L, n_facet_rows = 1L))
      }
      list(
        n_facet_cols = max(1L, as.integer(max(layout_df$COL, na.rm = TRUE))),
        n_facet_rows = max(1L, as.integer(max(layout_df$ROW, na.rm = TRUE)))
      )
    }

    is_active_tab <- reactive({
      if (is.null(active_tab)) {
        return(TRUE)
      }
      current_tab <- tryCatch(active_tab(), error = function(e) NULL)
      identical(current_tab, plot_tab)
    })
    # Keep processing queued prerequisites after the user leaves the tab.
    opened <- reactiveVal(FALSE)
    observeEvent(is_active_tab(), {
      if (is_active_tab()) opened(TRUE)
    })
    
    if (!is_preview) {
      register_profile_group_selectors(
        input, output, session, meta_cols, "group_var", "secondary_group_var",
        secondary_none = c("(None)" = "none"), exclude_sample_id = TRUE
      )
    }

    observe({
      if (is_preview) return()
      req(meta_cols(), input$group_var)
      resolved_primary <- resolve_meta_colname(input$group_var, meta_cols())
      resolved_secondary <- resolve_meta_colname(input$secondary_group_var, meta_cols())
      longitudinal_choices <- setdiff(
        meta_cols(),
        c("SampleID", input$group_var, resolved_primary, input$secondary_group_var, resolved_secondary)
      )
      selected_subject <- isolate(input$subject_id_var)
      if (!is.null(selected_subject) && selected_subject %in% longitudinal_choices) {
        next_selected <- selected_subject
      } else if (length(longitudinal_choices) > 0) {
        next_selected <- longitudinal_choices[1]
      } else {
        next_selected <- character(0)
      }
      updateSelectInput(
        session,
        "subject_id_var",
        choices = longitudinal_choices,
        selected = next_selected
      )
    })

    previous_plot_type <- reactiveVal("violin")
    current_plot_type <- reactive({
      if (isTRUE(input$show_trend_line)) return("scatter")
      if (isTruthy(input$plot_type) && input$plot_type %in% taxa_comparison_plot_types) {
        return(input$plot_type)
      }
      "violin"
    })

    observeEvent(input$show_trend_line, {
      if (is_preview) return()
      if (isTRUE(input$show_trend_line)) {
        if (isTruthy(input$plot_type) && input$plot_type %in% taxa_comparison_plot_types) {
          previous_plot_type(input$plot_type)
        }
        updateSelectInput(session, "plot_type", choices = taxa_comparison_plot_types["Scatter plot"], selected = "scatter")
        if (isTRUE(input$show_p_val)) updateCheckboxInput(session, "show_p_val", value = FALSE)
      } else {
        updateSelectInput(session, "plot_type", choices = taxa_comparison_plot_types, selected = previous_plot_type())
        if (!isTRUE(input$show_p_val)) {
          updateCheckboxInput(session, "show_p_val", value = TRUE)
        }
      }
    }, ignoreInit = TRUE)

    taxa_abundance_matrix <- if (shotgun) reactive({
      req(opened())
      shotgun_comparison_data(ps_obj(), req(input$abundance_mode))
    }) else queued_analysis("Taxa Comparison / Abundance transformation", function() {
      req(opened())
      list(ps = tax_level_ps_raw(), settings = list(tax_level = tax_level(), abundance_mode = input$abundance_mode))
    }, function(request) {
      ps <- request$ps
      otu <- phyloseq::otu_table(ps)
      abundance <- as(otu, "matrix")
      if (!phyloseq::taxa_are_rows(otu)) abundance <- t(abundance)

      labels <- rownames(abundance)
      if (!identical(request$settings$tax_level, "ASV")) {
        taxonomy <- as(phyloseq::tax_table(ps), "matrix")
        labels <- taxonomy[rownames(abundance), request$settings$tax_level]
        missing <- is.na(labels) | !nzchar(labels)
        labels[missing] <- rownames(abundance)[missing]
      }

      detected <- is.finite(abundance) & abundance > 0
      mode <- request$settings$abundance_mode
      if (identical(mode, "relative") || identical(mode, "log_tss")) {
        totals <- colSums(abundance)
        totals[totals == 0 & !is.na(totals)] <- 1
        abundance <- sweep(abundance, 2L, totals, "/")
        values <- 100 * abundance
        if (identical(mode, "log_tss")) values <- log10(values + 1)
      } else {
        logged <- log(abundance + 1)
        abundance <- sweep(logged, 2L, colMeans(logged, na.rm = TRUE), "-")
        values <- abundance
      }
      metadata <- as(phyloseq::sample_data(ps), "data.frame")
      list(values = values, abundance = abundance, detected = detected, labels = unname(labels),
           metadata = metadata[colnames(values), , drop = FALSE])
    })

    taxa_grouped_samples <- reactive({
      primary_var <- req(primary_group())
      secondary_var <- secondary_group()
      metadata <- taxa_abundance_matrix()$metadata
      primary <- resolve_meta_colname(primary_var, names(metadata))
      secondary <- resolve_meta_colname(secondary_var, names(metadata))
      validate(need(length(primary) == 1L && primary %in% names(metadata),
                    paste0("Primary grouping variable '", primary_var, "' is not available.")))
      metadata$PrimaryGroup <- as.factor(metadata[[primary]])
      keep <- !is.na(metadata$PrimaryGroup)
      if (!is.null(secondary)) {
        validate(need(secondary %in% names(metadata),
                      paste0("Secondary grouping variable '", secondary_var, "' is not available.")))
        metadata$SecondaryGroup <- as.factor(metadata[[secondary]])
        metadata$Group <- metadata$SecondaryGroup
        keep <- keep & !is.na(metadata$SecondaryGroup)
      } else {
        metadata$Group <- metadata$PrimaryGroup
      }
      list(metadata = metadata, samples = which(keep))
    })

    build_taxa_long_data <- function(data, grouped, selected_taxa = NULL) {
      taxa <- if (is.null(selected_taxa)) seq_along(data$labels) else which(data$labels %in% selected_taxa)
      values <- data$values[taxa, grouped$samples, drop = FALSE]
      cells <- which(is.finite(values), arr.ind = TRUE)
      sample_rows <- grouped$samples[cells[, 2L]]
      taxon_rows <- taxa[cells[, 1L]]
      df <- grouped$metadata[sample_rows, , drop = FALSE]
      df$Sample <- colnames(data$values)[sample_rows]
      df$OTU <- rownames(data$values)[taxon_rows]
      df$Taxa <- data$labels[taxon_rows]
      df$Abundance <- data$abundance[cbind(taxon_rows, sample_rows)]
      df$AbundancePlot <- values[cells]
      df$Detected <- data$detected[cbind(taxon_rows, sample_rows)]
      df[order(df$Abundance, decreasing = TRUE), , drop = FALSE]
    }

    taxa_mean_abundance <- queued_analysis("Taxa Comparison / Abundance means", function() {
      list(data = taxa_abundance_matrix(), samples = taxa_grouped_samples()$samples)
    }, function(request) {
      data <- request$data
      values <- data$values[, request$samples, drop = FALSE]
      finite <- is.finite(values)
      values[!finite] <- 0
      totals <- rowsum(cbind(total = rowSums(values), n = rowSums(finite)), data$labels)
      keep <- totals[, "n"] > 0
      data.frame(Taxa = rownames(totals)[keep],
                 mean_abundance = totals[keep, "total"] / totals[keep, "n"])
    })

    min_prevalence <- reactive({
      value <- input$min_prevalence
      if (length(value) != 1L || !is.finite(value)) return(10)
      max(0, min(100, value))
    })

    taxa_stats <- queued_analysis("Taxa Comparison / Statistical tests", function() {
      req(opened())
      list(data = taxa_abundance_matrix(), grouped = taxa_grouped_samples(),
           settings = list(
             trend_group_type = input$trend_group_type,
             trend_line_method = input$trend_line_method,
             show_trend_line = input$show_trend_line,
             subject_id_var = input$subject_id_var,
             enable_longitudinal = input$enable_longitudinal,
             stat_method = input$stat_method,
             abundance_mode = input$abundance_mode,
             p_adjust_method = input$p_adjust_method,
             min_prevalence = min_prevalence()
           ))
    }, function(request) {
      df <- build_taxa_long_data(request$data, request$grouped)
      if (request$settings$min_prevalence > 0) {
        counts <- taxa_detection_counts(dplyr::group_by(df, Taxa))
        eligible <- counts$Taxa[counts$prevalence >= request$settings$min_prevalence]
        df <- dplyr::filter(df, Taxa %in% eligible)
      }
      trend_group_type <- request$settings$trend_group_type
      trend_method <- request$settings$trend_line_method
      show_regression_line <- isTRUE(request$settings$show_trend_line)
      is_clr <- identical(request$settings$abundance_mode, "clr")
      subject_col <- resolve_meta_colname(request$settings$subject_id_var, names(df))
      has_subject <- isTRUE(request$settings$enable_longitudinal) &&
        !is.null(subject_col) &&
        nzchar(subject_col) &&
        subject_col %in% names(df)

      out_stats <- df %>%
        dplyr::group_by(Taxa) %>%
        dplyr::summarise(
          mean_abundance = mean(AbundancePlot, na.rm = TRUE),
          p_value = tryCatch({
            n_groups <- dplyr::n_distinct(Group)
            if (show_regression_line) {
              if (is.null(trend_method) || !trend_method %in% c("spearman", "pearson")) {
                trend_method <- "spearman"
              }
              if (identical(trend_group_type, "continuous")) {
                x_vals <- suppressWarnings(as.numeric(as.character(Group)))
              } else {
                x_vals <- as.numeric(factor(Group))
              }
              y_vals <- AbundancePlot
              ok <- is.finite(x_vals) & is.finite(y_vals)
              if (sum(ok) < 3) {
                NA_real_
              } else if (identical(trend_method, "spearman")) {
                suppressWarnings(stats::cor.test(x_vals[ok], y_vals[ok], method = "spearman", exact = FALSE)$p.value)
              } else {
                suppressWarnings(stats::cor.test(x_vals[ok], y_vals[ok], method = "pearson")$p.value)
              }
            } else if (n_groups == 2) {
              if (!has_subject) {
                if (is_clr && !any(Detected & is.finite(AbundancePlot))) {
                  NA_real_
                } else if (identical(request$settings$stat_method, "t.test")) {
                  stats::t.test(AbundancePlot ~ Group)$p.value
                } else {
                  stats::wilcox.test(AbundancePlot ~ Group)$p.value
                }
              } else {
                sub_df <- dplyr::cur_data_all()
                valid_subject <- !is.na(sub_df[[subject_col]]) & nzchar(as.character(sub_df[[subject_col]]))
                sub_df <- sub_df[valid_subject, , drop = FALSE]
                if (nrow(sub_df) == 0) {
                  return(NA_real_)
                }
                g_levels <- unique(as.character(sub_df$Group))
                if (length(g_levels) != 2) {
                  return(NA_real_)
                }

                g1 <- sub_df[sub_df$Group == g_levels[1], c(subject_col, "AbundancePlot"), drop = FALSE]
                g2 <- sub_df[sub_df$Group == g_levels[2], c(subject_col, "AbundancePlot"), drop = FALSE]
                colnames(g1) <- c("Subject", "v1")
                colnames(g2) <- c("Subject", "v2")
                g1 <- g1 %>%
                  dplyr::group_by(Subject) %>%
                  dplyr::summarise(v1 = stats::median(v1, na.rm = TRUE), .groups = "drop")
                g2 <- g2 %>%
                  dplyr::group_by(Subject) %>%
                  dplyr::summarise(v2 = stats::median(v2, na.rm = TRUE), .groups = "drop")
                paired_df <- dplyr::inner_join(g1, g2, by = "Subject")
                paired_df <- paired_df[is.finite(paired_df$v1) & is.finite(paired_df$v2), , drop = FALSE]
                if (nrow(paired_df) <= 1) {
                  return(NA_real_)
                }
                if (is_clr && !any(sub_df$Detected & is.finite(sub_df$AbundancePlot) &
                                   sub_df[[subject_col]] %in% paired_df$Subject)) {
                  NA_real_
                } else if (identical(request$settings$stat_method, "t.test")) {
                  stats::t.test(paired_df$v1, paired_df$v2, paired = TRUE)$p.value
                } else {
                  stats::wilcox.test(paired_df$v1, paired_df$v2, paired = TRUE)$p.value
                }
              }
            } else if (n_groups > 2) {
              taxa_overall_p(AbundancePlot, Group, if (has_subject) .data[[subject_col]])
            } else {
              NA_real_
            }
          }, error = function(e) NA_real_),
          .groups = "drop"
        )
      p_adjust_method <- request$settings$p_adjust_method
      if (is.null(p_adjust_method) || !p_adjust_method %in% c("none", "holm", "BH", "bonferroni")) {
        p_adjust_method <- "none"
      }
      out_stats$q_value <- NA_real_
      ok <- is.finite(out_stats$p_value)
      if (any(ok)) {
        if (identical(p_adjust_method, "none")) {
          out_stats$q_value[ok] <- out_stats$p_value[ok]
        } else {
          out_stats$q_value[ok] <- stats::p.adjust(out_stats$p_value[ok], method = p_adjust_method)
        }
      }
      out_stats
    },
    helpers = list(resolve_meta_colname = resolve_meta_colname, build_taxa_long_data = build_taxa_long_data,
                   taxa_detection_counts = taxa_detection_counts, taxa_overall_p = taxa_overall_p))
    
    tax_level_ps_raw <- if (!shotgun) queued_analysis("Taxa Comparison / Taxonomic aggregation", function() {
      req(opened())
      list(ps = req(ps_obj()), settings = list(tax_level = req(tax_level())))
    }, aggregate_full_matrix_rank,
    helpers = list(disambiguate_full_matrix_rank = disambiguate_full_matrix_rank))

    last_taxa_choices <- reactiveVal(NULL)
    taxa_choice_summary <- reactive({
      req(!is_preview)
      if (isTRUE(input$show_p_lt_0_05_only)) {
        taxa_stats() %>%
          dplyr::filter(!is.na(q_value) & q_value < 0.05) %>%
          dplyr::arrange(q_value, dplyr::desc(mean_abundance))
      } else {
        taxa_mean_abundance() %>%
          dplyr::arrange(dplyr::desc(mean_abundance), Taxa)
      }
    })

    observeEvent(taxa_choice_summary(), {
      taxa_summary <- taxa_choice_summary()
      
      taxa_choices <- as.character(taxa_summary$Taxa)
      taxa_choices <- taxa_choices[!is.na(taxa_choices) & nzchar(taxa_choices)]
      
      current_selected <- input$taxa_selected
      if (is.null(current_selected)) current_selected <- character(0)
      remembered_selected <- taxa_selected_memory()
      candidate_selected <- unique(c(as.character(current_selected), as.character(remembered_selected)))

      default_selected <- if (length(candidate_selected) > 0) {
        intersect(candidate_selected, taxa_choices)
      } else {
        head(taxa_choices, 1)
      }
      if (length(default_selected) == 0 && length(taxa_choices) > 0) {
        default_selected <- head(taxa_choices, 1)
      }
      if (length(default_selected) > 0) {
        taxa_selected_memory(default_selected)
      }
      
      if (identical(taxa_choices, last_taxa_choices()) &&
            identical(default_selected, as.character(current_selected))) {
        return()
      }
      updateSelectizeInput(
        session,
        "taxa_selected",
        choices = taxa_choices,
        selected = default_selected,
        server = TRUE
      )
      last_taxa_choices(taxa_choices)
    })

    observeEvent(input$taxa_selected, {
      if (is_preview) return()
      selected_now <- input$taxa_selected
      if (!is.null(selected_now) && length(selected_now) > 0) {
        taxa_selected_memory(as.character(selected_now))
      }
    }, ignoreInit = FALSE)
    
    taxa_plot_data <- reactive({
      req(opened(), cancelOutput = TRUE)
      req(primary_group())
      if (is_preview) {
        data <- preview$selection()$data
        validate(need(nrow(data) > 0L, "No samples are available for the selected taxon and groups."))
        return(data)
      }
      selected_taxa <- input$taxa_selected
      if (!length(selected_taxa)) req(!is.null(last_taxa_choices()), cancelOutput = TRUE)

      validate(need(
        length(selected_taxa) > 0,
        if (isTRUE(input$show_p_lt_0_05_only) && identical(last_taxa_choices(), character(0))) {
          "No taxa meet the q-value < 0.05 filter."
        } else {
          if (functional) "Select at least one feature." else "Select at least one taxon to display the comparison."
        }
      ))
      
      df_sub <- build_taxa_long_data(taxa_abundance_matrix(), taxa_grouped_samples(), selected_taxa)

      selected_order <- unique(as.character(selected_taxa))
      available_taxa <- unique(as.character(df_sub$Taxa))
      taxa_order <- selected_order[selected_order %in% available_taxa]
      if (length(taxa_order) == 0) {
        taxa_order <- available_taxa
      }
      df_sub$Taxa <- factor(df_sub$Taxa, levels = taxa_order)
      
      df_sub
    })

    taxa_detection_totals <- reactive({
      taxa_detection_counts(dplyr::group_by(taxa_plot_data(), Taxa))
    })

    testable_taxa <- reactive({
      totals <- taxa_detection_totals()
      totals$Taxa[totals$prevalence >= min_prevalence()]
    })

    taxa_plot_layout <- reactive({
      df <- tryCatch(taxa_plot_data(), shiny.silent.error = function(e) NULL)
      if (is.null(df) || nrow(df) == 0L) return(NULL)
      is_secondary <- !is.null(secondary_group())
      n_taxa <- dplyr::n_distinct(df$Taxa)
      manual_layout <- get_manual_facet_layout(is_secondary, n_taxa)
      measured_layout <- measure_facet_layout(df, is_secondary, manual_layout$ncol, manual_layout$nrow)
      n_x_positions <- if (is_secondary) {
        dplyr::n_distinct(df$PrimaryGroup, df$Group)
      } else {
        measured_layout$n_facet_cols * dplyr::n_distinct(df$Group)
      }
      c(measured_layout, list(n_x_positions = n_x_positions))
    })

    size_overrides <- if (is_preview) {
      function() list()
    } else {
      plot_size_overrides(
        input, session,
        reactive(list(ps_obj(), tax_level(), primary_group(), secondary_group(), input$taxa_selected,
                      input$abundance_mode, current_plot_type(), input$manual_facet_layout,
                      input$facet_ncol, input$facet_nrow)),
        function() {
          req(is_active_tab(), taxa_plot_layout())
          plot_dimensions()
        }
      )
    }
    plot_dimensions <- reactive({
      layout <- taxa_plot_layout()
      if (is.null(layout)) return(list(width = 400, height = 500))
      dims <- compute_taxa_comparison_auto_dims(layout$n_x_positions, layout$n_facet_rows)
      utils::modifyList(dims, size_overrides())
    })

    taxa_panel_tests <- function(label, compute, can_run_inline) {
      cache <- new.env(parent = emptyenv())
      requested <- reactiveVal(NULL)
      batch <- reactiveVal(NULL)
      revision <- reactiveVal(0L)
      failed <- character()
      result <- queued_analysis(label, function() batch()$request, compute, trigger = batch)

      uncached_keys <- function(keys) {
        keys[!vapply(keys, exists, logical(1), envir = cache, inherits = FALSE)]
      }
      cache_results <- function(keys, values) {
        for (i in seq_along(keys)) cache[[keys[[i]]]] <- values[[i]]
      }

      # Let a submitted batch finish so its results can be reused after selection changes.
      observe({
        req(is.null(batch()))
        current <- req(requested())
        missing <- current$keys %in% setdiff(uncached_keys(current$keys), failed)
        if (!any(missing)) return()
        batch(list(
          keys = current$keys[missing],
          request = c(list(data = current$data[missing]), current$settings)
        ))
      })

      observe({
        current <- req(batch())
        outcome <- tryCatch(
          queued_analysis_outcome(result),
          `analysis-queue-pending` = function(e) NULL
        )
        if (is.null(outcome)) return()
        selected_keys <- intersect(current$keys, isolate(requested())$keys)
        if (isTRUE(outcome$ok)) {
          cache_results(current$keys, outcome$value)
          if (length(selected_keys)) revision(isolate(revision()) + 1L)
        } else {
          failed <<- union(failed, selected_keys)
          if (length(selected_keys)) showNotification(outcome$message, type = "error")
        }
        batch(NULL)
      })

      function(data = list(), settings = list()) {
        if (!length(data)) {
          requested(NULL)
          return(list())
        }
        keys <- vapply(data, function(panel) {
          digest::digest(list(settings, panel), algo = "xxhash64")
        }, character(1), USE.NAMES = FALSE)
        panel_order <- order(keys)
        panel_order <- panel_order[!duplicated(keys[panel_order])]
        if (!identical(keys[panel_order], isolate(requested())$keys)) {
          failed <<- character()
          requested(list(keys = keys[panel_order], data = unname(data[panel_order]), settings = settings))
        }
        # Budget only uncached work and let the worker finish panels it already owns.
        missing <- setdiff(uncached_keys(keys[panel_order]), c(failed, isolate(batch())$keys))
        if (length(missing)) {
          missing_data <- unname(data[match(missing, keys)])
          if (can_run_inline(missing_data, settings)) {
            cache_results(missing, compute(c(list(data = missing_data), settings)))
          }
        }
        revision()
        mget(keys, envir = cache, ifnotfound = list(NULL), inherits = FALSE)
      }
    }

    pairwise_taxa_tests <- taxa_panel_tests(
      "Taxa Comparison / Pairwise tests", taxa_pairwise_results, can_run_inline = function(data, settings) {
        if (settings$paired) return(FALSE)
        # Keep synchronous work within the small unpaired benchmark on the Shiny process.
        comparisons <- sum(vapply(data, function(panel) length(panel$comparisons), integer(1)))
        samples <- vapply(data, function(panel) nrow(panel$data), integer(1))
        comparisons <= 72L && all(samples <= 200L)
      }
    )

    taxa_trend_tests <- taxa_panel_tests("Taxa Comparison / Trend tests", function(request) {
      vapply(request$data, function(sub_data) {
        x <- sub_data$x
        y <- sub_data$y
        ok <- is.finite(x) & is.finite(y)
        if (sum(ok) < 3L) return(NA_real_)
        tryCatch({
          if (identical(request$method, "spearman")) {
            suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE)$p.value)
          } else {
            suppressWarnings(stats::cor.test(x[ok], y[ok], method = "pearson")$p.value)
          }
        }, error = function(e) NA_real_)
      }, numeric(1))
    }, can_run_inline = function(data, settings) {
      sum(vapply(data, function(panel) length(panel$x), integer(1))) <= 5000L
    })

    taxa_y_transform <- reactive({
      if (is_preview) {
        selection <- preview$selection()
        if (identical(selection$mode, "relative")) return(taxa_comparison_y_transform(selection$scale))
        return(NULL)
      }
      if (identical(input$abundance_mode, "relative") && !is.null(input$y_axis_scale)) {
        taxa_comparison_y_transform(input$y_axis_scale)
      }
    })

    taxa_plot_base <- reactive({
      df <- tryCatch(taxa_plot_data(), shiny.silent.error = function(e) {
        pairwise_taxa_tests()
        taxa_trend_tests()
        stop(e)
      })
      primary_col <- primary_group()
      secondary_col <- secondary_group()
      is_secondary <- !is.null(secondary_col)
      selection <- if (is_preview) preview$selection()
      enable_longitudinal <- !is_preview && isTRUE(input$enable_longitudinal)
      subject_col <- resolve_meta_colname(input$subject_id_var, names(df))
      has_subject <- enable_longitudinal && !is.null(subject_col) && nzchar(subject_col) && subject_col %in% names(df)
      abundance_mode <- if (is_preview) selection$mode else input$abundance_mode
      if (is.null(abundance_mode) || !abundance_mode %in% c("clr", "relative", "log_tss", "prevalence")) {
        abundance_mode <- "clr"
      }
      y_label <- switch(
        abundance_mode,
        "relative" = "Relative abundance (%)",
        "log_tss" = "Log10(relative abundance % + 1)",
        "prevalence" = "Detection (0 = absent, 1 = detected)",
        "CLR Abundance"
      )
      base_size <- input$base_size
      if (is.null(base_size) || !is.finite(base_size)) {
        base_size <- 14
      }
      # Apply the preprocessing plot order before deriving group levels (default: alphabetical).
      order_config <- plot_order()
      df$PrimaryGroup <- plot_order_factor(df$PrimaryGroup, primary_col, order_config)
      if (is_secondary) {
        df$SecondaryGroup <- plot_order_factor(df$SecondaryGroup, secondary_col, order_config)
      }
      df$Group <- if (is_secondary) df$SecondaryGroup else df$PrimaryGroup
      group_levels <- levels(factor(df$Group))
      num_groups <- length(group_levels)
      plot_type <- if (is_preview && !is.null(df$PreviewX)) "scatter" else current_plot_type()
      dot_size <- input$dot_size
      if (length(dot_size) != 1L || !is.finite(dot_size) || dot_size < 0.5 || dot_size > 10) {
        dot_size <- 4
      }
      plot_title <- if (functional) paste(tax_level(), "comparison") else paste0(tax_level(), "-Level Taxa Comparison")
      n_groups <- max(1, length(group_levels))
      fill_values <- group_plot_colors(n_groups, input$color_palette)
      names(fill_values) <- group_levels
      y_plot_col <- "AbundancePlot"
      y_labels_fn <- if (identical(abundance_mode, "relative")) {
        scales::label_number()
      } else {
        scales::label_number(accuracy = 0.1, trim = TRUE)
      }
      y_breaks <- ggplot2::waiver()
      y_transform <- taxa_y_transform()
      if (!is.null(y_transform)) {
        y_label <- y_transform$name
        y_labels_fn <- function(values) scales::label_number()(y_transform$transform(values))
        y_breaks <- function(limits) {
          breaks <- scales::breaks_extended(n = 5)(y_transform$transform(limits))
          y_transform$inverse(breaks[breaks >= 0])
        }
      }
      use_continuous_x <- if (is_preview) {
        !is.null(df$PreviewX)
      } else {
        identical(plot_type, "scatter") && isTRUE(input$show_trend_line) &&
          identical(input$trend_group_type, "continuous")
      }
      if (use_continuous_x) {
        df$GroupContinuous <- if (is_preview) df$PreviewX else suppressWarnings(as.numeric(as.character(df$Group)))
      }
      if (isTRUE(use_continuous_x) && sum(is.finite(df$GroupContinuous)) < 3) {
        use_continuous_x <- FALSE
      }
      if (has_subject) {
        df$LongitudinalSubject <- as.character(df[[subject_col]])
      }
      df$.plot_outlier <- FALSE
      exclusion_note <- NULL
      if (!is_preview && isTRUE(input$exclude_plot_outliers)) {
        df <- df %>%
          dplyr::group_by(Taxa, PrimaryGroup, Group) %>%
          dplyr::mutate(.plot_outlier = taxa_plot_outliers(AbundancePlot)) %>%
          dplyr::ungroup()
        counts <- df %>%
          dplyr::filter(.plot_outlier) %>%
          dplyr::count(Taxa, PrimaryGroup, Group, name = "Excluded")
        group_labels <- if (is_secondary) paste(counts$PrimaryGroup, counts$Group, sep = " / ") else counts$Group
        exclusion_note <- if (nrow(counts) > 0L) {
          details <- paste0(counts$Taxa, " / ", group_labels, ": ", counts$Excluded)
          paste(strwrap(paste("Excluded from plot:", paste(details, collapse = "; ")), width = 65), collapse = "\n")
        } else {
          "Excluded from plot: 0"
        }
      }
      notices <- list()
      panel_name <- function(panel) {
        taxon <- as.character(panel$Taxa[1L])
        if (is_secondary) paste(taxon, panel$PrimaryGroup[1L], sep = " / ") else taxon
      }
      add_notice <- function(panel, comparison, reason) {
        notices[[length(notices) + 1L]] <<- data.frame(
          panel = panel, comparison = comparison, reason = reason, stringsAsFactors = FALSE
        )
      }
      show_pairs <- isTRUE(input$show_p_val) && !(is_preview && use_continuous_x)
      show_trend <- !is_preview && isTRUE(input$show_trend_line)
      show_overall <- !is_preview && !show_trend && isTRUE(input$show_overall) && num_groups >= 3L
      facet_vars <- if (is_secondary) c("PrimaryGroup", "Taxa") else "Taxa"
      if (show_pairs || show_trend || show_overall) {
        totals <- taxa_detection_totals()
        low <- totals[totals$prevalence < min_prevalence(), , drop = FALSE]
        if (nrow(low)) {
          add_notice(as.character(low$Taxa), "Prevalence filter",
                     sprintf("Detected in %d of %d samples (%.2f%%). Minimum prevalence is %g%%.",
                             low$detected, low$samples, low$prevalence, min_prevalence()))
        }
      }
      test_df <- df
      df <- df[!df$.plot_outlier, , drop = FALSE]
      x_var <- if (isTRUE(use_continuous_x)) "GroupContinuous" else "Group"
      # geom_blank() trains every displayed group first, so layers that drop groups
      # (e.g. single-sample violins) cannot push those groups to the end of a free x-axis.
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_var]], y = .data[[y_plot_col]], fill = Group)) +
        ggplot2::geom_blank() +
        ggplot2::scale_y_continuous(
          breaks = y_breaks,
          labels = y_labels_fn,
          expand = ggplot2::expansion(mult = c(0, if (show_overall) 0.25 else 0.08))
        ) +
        ggplot2::theme_bw(base_size = base_size) +
        plot_axis_label_theme(base_size, 14) +
        plot_title_theme(base_size) +
        ggplot2::labs(title = plot_title,
                      x = if (is_secondary) secondary_col else primary_col, y = y_label,
                      caption = if (!is.null(exclusion_note)) paste(exclusion_note, "Tests use all samples.", sep = "\n")) +
        ggplot2::scale_fill_manual(values = fill_values, drop = FALSE) +
        ggplot2::theme(
          plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 12, l = -4)),
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
          legend.position = "none",
          strip.background = ggplot2::element_rect(fill = "grey85", color = "grey20"),
          strip.text = ggplot2::element_text(face = "bold"),
          plot.margin = ggplot2::margin(t = 8, r = 8, b = 8, l = 8)
        )
      if (plot_type == "barplot") {
        facet_group_cols <- c("Taxa")
        if (is_secondary) {
          facet_group_cols <- c(facet_group_cols, "PrimaryGroup")
        }
        summary_group_cols <- c(facet_group_cols, "Group")
        summary_df <- df %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(summary_group_cols))) %>%
          dplyr::summarise(
            mean_ab = mean(.data[[y_plot_col]], na.rm = TRUE),
            se_ab = stats::sd(.data[[y_plot_col]], na.rm = TRUE) / sqrt(dplyr::n()),
            .groups = "drop"
          )
        # Each taxon row shares a y-axis and a bar baseline across primary groups.
        scale_baseline_df <- df %>%
          dplyr::group_by(Taxa) %>%
          dplyr::summarise(
            scale_min = {
              vals <- .data[[y_plot_col]]
              vals <- vals[is.finite(vals)]
              if (length(vals) == 0) 0 else min(vals)
            },
            .groups = "drop"
          )
        summary_df <- dplyr::left_join(summary_df, scale_baseline_df, by = "Taxa")
        summary_df$mean_ab[!is.finite(summary_df$mean_ab)] <- NA_real_
        summary_df$se_ab[!is.finite(summary_df$se_ab)] <- 0
        summary_df$scale_min[!is.finite(summary_df$scale_min)] <- 0
        summary_df <- summary_df[is.finite(summary_df$mean_ab), , drop = FALSE]
        if (nrow(summary_df) > 0) {
          p <- p +
            taxa_comparison_bar_layer(summary_df, group_levels, isTRUE(input$use_ggpattern)) +
            ggplot2::geom_errorbar(
              data = summary_df,
              mapping = ggplot2::aes(
                x = Group,
                ymin = pmax(mean_ab - se_ab, scale_min),
                ymax = mean_ab + se_ab
              ),
              inherit.aes = FALSE,
              width = 0.2,
              linewidth = 0.4
            )
        }
      } else if (plot_type == "boxplot") {
        p <- p + ggplot2::geom_boxplot(color = "black", outlier.shape = NA, alpha = 0.7, box.linewidth = 0.45)
      } else if (plot_type == "violin") {
        violin_data <- df %>%
          dplyr::group_by(Taxa, PrimaryGroup, Group) %>%
          dplyr::filter(dplyr::n_distinct(AbundancePlot) >= 2L) %>%
          dplyr::ungroup()
        p <- p +
          ggplot2::geom_violin(data = violin_data, color = NA, alpha = 0.65, trim = FALSE, scale = "width") +
          ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.35, box.linewidth = 0.45)
      }
      if (plot_type != "scatter") {
        p <- p + ggplot2::geom_point(
          mapping = ggplot2::aes(
            fill = ggplot2::stage(start = Group, after_scale = colorspace::darken(fill, amount = 0.25))
          ),
          position = if (has_subject) "identity" else ggplot2::position_jitter(
            width = if (plot_type == "jitter") 0.18 else 0.1, height = 0
          ),
          shape = 21, colour = "white", stroke = 0.25, alpha = 0.8, size = dot_size
        )
      } else {
        if (has_subject) {
          p <- p + ggplot2::geom_point(alpha = 0.7, size = dot_size)
        } else {
          jitter_width <- if (isTRUE(use_continuous_x)) 0 else 0.15
          p <- p + ggplot2::geom_jitter(width = jitter_width, height = 0, alpha = 0.65, size = dot_size)
        }
      }

      if (is_secondary) {
        p <- p + ggplot2::facet_grid(
          rows = ggplot2::vars(Taxa), cols = ggplot2::vars(PrimaryGroup), scales = "free",
          space = if (use_continuous_x) "fixed" else "free_x"
        )
      } else {
        n_taxa <- dplyr::n_distinct(df$Taxa)
        manual_layout <- get_manual_facet_layout(is_secondary = FALSE, n_taxa = n_taxa)
        if (!is.null(manual_layout$ncol) || !is.null(manual_layout$nrow)) {
          p <- p + ggplot2::facet_wrap(
            ~ Taxa,
            scales = "free_y",
            ncol = manual_layout$ncol,
            nrow = manual_layout$nrow
          )
        } else {
          p <- p + ggplot2::facet_wrap(~ Taxa, scales = "free_y")
        }
      }

      if (show_trend) {
        trend_df <- test_df
        trend_group_type <- input$trend_group_type
        if (is.null(trend_group_type) || !trend_group_type %in% c("categorical", "continuous")) {
          trend_group_type <- "categorical"
        }
        if (isTRUE(use_continuous_x)) {
          trend_df$TrendX <- trend_df$GroupContinuous
        } else if (identical(trend_group_type, "continuous")) {
          trend_df$TrendX <- suppressWarnings(as.numeric(as.character(trend_df$Group)))
        } else {
          # Keep the original group coding for the categorical trend test.
          trend_df$TrendX <- as.numeric(factor(trend_df$Group, levels = group_levels))
        }
        valid_trend <- is.finite(trend_df$TrendX) & is.finite(trend_df[[y_plot_col]])
        trend_counts <- trend_df |>
          dplyr::mutate(.valid = valid_trend) |>
          dplyr::filter(Taxa %in% testable_taxa()) |>
          dplyr::group_by(dplyr::across(dplyr::all_of(facet_vars))) |>
          dplyr::summarise(n = sum(.valid), .groups = "drop")
        for (i in which(trend_counts$n < 3L)) {
          add_notice(panel_name(trend_counts[i, ]), "Trend",
                     sprintf("Valid observations: %d. At least 3 are required.", trend_counts$n[i]))
        }
        trend_df <- trend_df[valid_trend, , drop = FALSE]
        if (is_secondary && !use_continuous_x) {
          # All taxa in a primary-group column use the same displayed x positions.
          x_positions <- df %>%
            dplyr::distinct(PrimaryGroup, Group) %>%
            dplyr::arrange(Group) %>%
            dplyr::group_by(PrimaryGroup) %>%
            dplyr::mutate(PlotX = dplyr::row_number()) %>%
            dplyr::ungroup()
          trend_df <- dplyr::left_join(trend_df, x_positions, by = c("PrimaryGroup", "Group"))
        } else if (use_continuous_x) {
          trend_df$PlotX <- trend_df$TrendX
        } else {
          trend_df$PlotX <- match(as.character(trend_df$Group), levels(droplevels(df$Group)))
        }
        if (nrow(trend_df) >= 3) {
          trend_method <- input$trend_line_method
          if (is.null(trend_method) || !trend_method %in% c("spearman", "pearson")) {
            trend_method <- "spearman"
          }
          smooth_method <- if (identical(trend_method, "spearman")) "loess" else "lm"
          p <- p + ggplot2::geom_smooth(
            data = trend_df[!trend_df$.plot_outlier & is.finite(trend_df$PlotX), , drop = FALSE],
            mapping = ggplot2::aes(x = PlotX, y = .data[[y_plot_col]], group = 1),
            inherit.aes = FALSE,
            method = smooth_method,
            se = TRUE,
            color = "#d62728",
            linewidth = 0.8
          )

          trend_test_df <- dplyr::filter(trend_df, Taxa %in% testable_taxa())
          facet_split <- interaction(trend_test_df[, facet_vars, drop = FALSE], drop = TRUE, lex.order = TRUE)
          trend_facet_data <- split(trend_test_df, facet_split)
          trend_p_rows <- vector("list", length(trend_facet_data))
          trend_results <- taxa_trend_tests(
            data = lapply(trend_facet_data, function(facet) list(x = facet$TrendX, y = facet[[y_plot_col]])),
            settings = list(method = trend_method)
          )
          # Adjust trend p-values only when the entire selected family is available.
          trend_p_vals <- if (all(lengths(trend_results) > 0L)) {
            unlist(trend_results, use.names = FALSE)
          } else {
            numeric()
          }
          trend_idx <- 0L

          for (facet_i in seq_along(trend_p_vals)) {
            sub_data <- trend_facet_data[[facet_i]]
            if (!is.finite(trend_p_vals[[facet_i]])) {
              if (nrow(sub_data) >= 3L) {
                reason <- if (length(unique(sub_data$TrendX)) < 2L) {
                  "The grouping variable has no variation."
                } else if (length(unique(sub_data[[y_plot_col]])) < 2L) {
                  "All observed values are identical."
                } else "The correlation test did not return a finite p-value."
                add_notice(panel_name(sub_data), "Trend", reason)
              }
              next
            }
            y_vals <- sub_data[[y_plot_col]]
            ok <- is.finite(sub_data$TrendX) & is.finite(y_vals)

            displayed <- ok & !sub_data$.plot_outlier & is.finite(sub_data$PlotX)
            x_min <- suppressWarnings(min(sub_data$PlotX[displayed], na.rm = TRUE))
            x_max <- suppressWarnings(max(sub_data$PlotX[displayed], na.rm = TRUE))
            y_min <- suppressWarnings(min(y_vals[displayed], na.rm = TRUE))
            y_max <- suppressWarnings(max(y_vals[displayed], na.rm = TRUE))
            if (!is.finite(x_min) || !is.finite(x_max)) next
            if (!is.finite(y_min) || !is.finite(y_max)) next
            x_span <- max(1e-9, x_max - x_min)
            y_span <- max(1e-9, y_max - y_min)
            ann <- data.frame(
              x = x_min + 0.05 * x_span,
              y = y_max + 0.06 * y_span,
              facet_index = facet_i,
              stringsAsFactors = FALSE
            )
            for (fv in facet_vars) {
              ann[[fv]] <- sub_data[[fv]][1]
            }
            trend_idx <- trend_idx + 1L
            trend_p_rows[[trend_idx]] <- ann
          }

          trend_p_rows <- trend_p_rows[seq_len(trend_idx)]
          if (length(trend_p_rows) > 0) {
            trend_p_df <- do.call(rbind, trend_p_rows)
            pvals_ok <- is.finite(trend_p_vals)
            trend_q_vals <- rep(NA_real_, length(trend_p_vals))
            p_adjust_method <- input$p_adjust_method
            if (is.null(p_adjust_method) || !p_adjust_method %in% c("none", "holm", "BH", "bonferroni")) {
              p_adjust_method <- "none"
            }
            if (any(pvals_ok)) {
              if (identical(p_adjust_method, "none")) {
                trend_q_vals[pvals_ok] <- trend_p_vals[pvals_ok]
              } else {
                trend_q_vals[pvals_ok] <- stats::p.adjust(trend_p_vals[pvals_ok], method = p_adjust_method)
              }
            }
            trend_q_for_label <- trend_q_vals[trend_p_df$facet_index]
            trend_p_df$p_label <- paste0("q-value = ", formatC(trend_q_for_label, format = "g", digits = 3))
            p <- p + ggplot2::geom_text(
              data = trend_p_df,
              mapping = ggplot2::aes(x = x, y = y, label = p_label),
              inherit.aes = FALSE,
              hjust = 0.5,
              vjust = 0,
              size = max(3.4, base_size * 0.34),
              color = "#111111"
            )
          }
        } else {
          taxa_trend_tests()
        }
      } else {
        taxa_trend_tests()
      }

      if (has_subject) {
        df$LongitudinalOrder <- as.numeric(factor(df$Group, levels = group_levels))

        line_df <- df %>%
          dplyr::filter(!is.na(LongitudinalSubject) & nzchar(LongitudinalSubject))
        if (is_secondary) {
          line_df <- line_df %>%
            dplyr::group_by(Taxa, PrimaryGroup, LongitudinalSubject) %>%
            dplyr::filter(dplyr::n_distinct(Group) >= 2) %>%
            dplyr::arrange(LongitudinalOrder, .by_group = TRUE) %>%
            dplyr::ungroup()
        } else {
          line_df <- line_df %>%
            dplyr::group_by(Taxa, LongitudinalSubject) %>%
            dplyr::filter(dplyr::n_distinct(Group) >= 2) %>%
            dplyr::arrange(LongitudinalOrder, .by_group = TRUE) %>%
            dplyr::ungroup()
        }

        if (nrow(line_df) > 0) {
          line_group_aes <- if (is_secondary) {
            quote(interaction(PrimaryGroup, Taxa, LongitudinalSubject))
          } else {
            quote(interaction(Taxa, LongitudinalSubject))
          }
          p <- p + ggplot2::geom_line(
            data = line_df,
            mapping = ggplot2::aes(
              x = .data[[x_var]],
              y = .data[[y_plot_col]],
              group = !!line_group_aes
            ),
            inherit.aes = FALSE,
            color = "#2F4F4F",
            linewidth = 0.35,
            alpha = 0.5
          )
        }
      }

      if (!is.null(y_transform)) {
        # Transform positions after group summaries and regression fits are computed.
        p <- p + ggplot2::coord_transform(y = y_transform)
      }

      if (show_pairs && num_groups < 2L && any(test_df$Taxa %in% testable_taxa())) {
        add_notice("All eligible taxa", "Pairwise", "At least two groups are required.")
      }
      if (show_pairs && num_groups >= 2) {
        all_comps <- utils::combn(group_levels, 2, simplify = FALSE)
        sig_only <- isTRUE(input$show_sig_only)
        sig_as_marks <- isTRUE(input$show_sig_as_marks)
        paired_mode <- has_subject
        pairwise_method <- if (is_preview && identical(abundance_mode, "prevalence")) "fisher.test" else input$stat_method
        p_adjust_method <- input$p_adjust_method
        if (is.null(p_adjust_method) || !p_adjust_method %in% c("none", "holm", "BH", "bonferroni")) {
          p_adjust_method <- "none"
        }
        pairwise_vjust <- if (sig_as_marks) 0.50 else -0.15

        signif_mark <- function(pv) {
          if (!is.finite(pv)) return("ns")
          if (pv < 0.001) return("***")
          if (pv < 0.01) return("**")
          if (pv < 0.05) return("*")
          "ns"
        }

        pairwise_df <- dplyr::filter(test_df, Taxa %in% testable_taxa())
        facet_split <- interaction(pairwise_df[, facet_vars, drop = FALSE], drop = TRUE, lex.order = TRUE)
        facet_data <- split(pairwise_df, facet_split)
        is_clr <- identical(abundance_mode, "clr")
        test_columns <- c("Group", "AbundancePlot", if (is_clr) "Detected",
                          if (paired_mode) "LongitudinalSubject")
        panel_comparisons <- lapply(facet_data, function(sub_data) {
          groups <- unique(as.character(sub_data$Group))
          which(vapply(all_comps, function(pair) all(pair %in% groups), logical(1)))
        })
        testable <- which(lengths(panel_comparisons) > 0L)
        test_inputs <- lapply(testable, function(i) {
          columns <- as.data.frame(facet_data[[i]][, test_columns, drop = FALSE])
          columns$Group <- as.character(columns$Group)
          rownames(columns) <- NULL
          list(data = columns, comparisons = all_comps[panel_comparisons[[i]]])
        })
        p_values <- vector("list", length(facet_data))
        p_values[testable] <- pairwise_taxa_tests(
          test_inputs, settings = list(method = pairwise_method, paired = paired_mode, is_clr = is_clr)
        )
        annotation_rows <- vector("list", length(facet_data))
        row_idx <- 0L

        for (i in seq_along(facet_data)) {
          sub_data <- facet_data[[i]]
          if (nrow(sub_data) == 0) next
          if (!length(panel_comparisons[[i]])) {
            add_notice(panel_name(sub_data), "Pairwise", "At least two groups are required in this panel.")
            next
          }
          result <- p_values[[i]]
          if (is.null(result)) next  # The worker has not returned this panel yet.
          unavailable <- which(nzchar(result$reason))
          if (length(unavailable)) {
            pairs <- all_comps[panel_comparisons[[i]][unavailable]]
            add_notice(panel_name(sub_data), vapply(pairs, paste, character(1), collapse = " vs "),
                       result$reason[unavailable])
          }
          adj_p <- result$p
          if (p_adjust_method != "none") {
            ok <- is.finite(adj_p)
            if (any(ok)) {
              adj_p[ok] <- stats::p.adjust(adj_p[ok], method = p_adjust_method)
            }
          }

          valid_idx <- which(is.finite(adj_p))
          if (sig_only) valid_idx <- valid_idx[adj_p[valid_idx] < 0.05]
          if (length(valid_idx) == 0) next
          comparisons <- all_comps[panel_comparisons[[i]][valid_idx]]

          y_range <- range(sub_data[[y_plot_col]][!sub_data$.plot_outlier], finite = TRUE)
          if (!all(is.finite(y_range))) next
          if (diff(y_range) == 0 && !any(sub_data$.plot_outlier)) next

          ann_df <- data.frame(
            group1 = vapply(comparisons, `[[`, character(1), 1),
            group2 = vapply(comparisons, `[[`, character(1), 2),
            p.adj = adj_p[valid_idx],
            stringsAsFactors = FALSE
          )
          ann_df$p.signif <- vapply(ann_df$p.adj, signif_mark, character(1))
          ann_df$p.format <- vapply(ann_df$p.adj, format_plot_p_value, character(1))
          for (fv in facet_vars) {
            ann_df[[fv]] <- sub_data[[fv]][1]
          }

          row_idx <- row_idx + 1L
          annotation_rows[[row_idx]] <- ann_df
        }

        annotation_rows <- annotation_rows[seq_len(row_idx)]
        if (length(annotation_rows) > 0) {
          annotation_df <- do.call(rbind, annotation_rows)
          # Space brackets in display coordinates before they expand the y-axis.
          built <- ggplot2::ggplot_build(p)
          panels <- built$layout$layout
          annotation_df$y.position <- NA_real_
          base_gap <- if (sig_as_marks) 0.12 else 0.20
          step_gap <- if (sig_as_marks) 0.08 else 0.12
          for (i in seq_len(nrow(panels))) {
            in_panel <- rep(TRUE, nrow(annotation_df))
            for (fv in facet_vars) {
              in_panel <- in_panel & as.character(annotation_df[[fv]]) == as.character(panels[[fv]][i])
            }
            if (!any(in_panel)) next

            upper <- unlist(lapply(built$data, function(layer) {
              y_cols <- intersect(c("y", "ymax", "yend"), names(layer))
              unlist(layer[layer$PANEL == panels$PANEL[i], y_cols, drop = FALSE], use.names = FALSE)
            }), use.names = FALSE)
            y_range <- built$layout$panel_params[[i]]$y.range
            upper <- upper[is.finite(upper)]
            panel_top <- if (length(upper)) max(upper) else y_range[2L]
            if (length(upper) && !is.null(y_transform)) {
              panel_top <- y_transform$transform(panel_top)
            }
            positions <- panel_top +
              diff(y_range) * (base_gap + step_gap * (seq_len(sum(in_panel)) - 1L))
            # Bracket geometry takes data coordinates and is transformed with the plot.
            annotation_df$y.position[in_panel] <- if (is.null(y_transform)) positions else y_transform$inverse(positions)
          }
          p <- p + ggpubr::geom_bracket(
            data = annotation_df,
            label = if (sig_as_marks) annotation_df$p.signif else annotation_df$p.format,
            type = if (sig_as_marks) "text" else "expression",
            xmin = annotation_df$group1,
            xmax = annotation_df$group2,
            y.position = annotation_df$y.position,
            tip.length = 0.01,
            label.size = max(2, base_size / 3.2) * (if (sig_as_marks) 1.25 else 1),
            fontface = if (sig_as_marks) "bold" else "plain",
            size = 0.3,
            vjust = pairwise_vjust,
            inherit.aes = FALSE
          )
        }

      } else {
        pairwise_taxa_tests()
      }

      if (show_overall) {
        method <- if (enable_longitudinal) "Friedman" else "Kruskal-Wallis"
        eligible <- dplyr::filter(test_df, Taxa %in% testable_taxa())
        panels <- split(eligible, interaction(eligible[facet_vars], drop = TRUE))
        labels <- lapply(panels, function(panel) {
          if (dplyr::n_distinct(panel$Group) < 3L) return(NULL)
          pv <- if (enable_longitudinal && !has_subject) NA_real_ else
            taxa_overall_p(panel$AbundancePlot, panel$Group, if (has_subject) panel$LongitudinalSubject)
          if (!is.finite(pv)) {
            add_notice(panel_name(panel), method, "Overall test unavailable. Check groups and subject IDs.")
            return(NULL)
          }
          row <- panel[1L, facet_vars, drop = FALSE]
          row$label <- sprintf("%s p = %.3g", method, pv)
          row
        })
        labels <- dplyr::bind_rows(labels)
        if (nrow(labels)) {
          p <- p + ggplot2::geom_text(data = labels, ggplot2::aes(label = label),
            x = -Inf, y = Inf, hjust = -0.03, vjust = 1.2, inherit.aes = FALSE,
            size = max(2, base_size / 3.5))
        }
      }

      list(plot = p, notices = dplyr::bind_rows(notices), labels = group_levels, label_size = plot_axis_label_size(base_size, 14),
           continuous_x = use_continuous_x, secondary = is_secondary)
    })

    taxa_axis_metrics <- reactive({
      base <- taxa_plot_base()
      if (!length(base$labels)) return(NULL)
      layout <- taxa_plot_layout()
      labels <- base$labels
      n_positions <- layout$n_x_positions
      if (base$continuous_x) {
        df <- base$plot$data
        axis_values <- if (base$secondary) split(df$GroupContinuous, df$PrimaryGroup, drop = TRUE) else list(df$GroupContinuous)
        axis_breaks <- lapply(axis_values, function(values) {
          values <- values[is.finite(values)]
          if (!length(values)) return(numeric())
          scales::breaks_extended(n = 5)(range(values))
        })
        labels <- as.character(unlist(axis_breaks))
        n_positions <- layout$n_facet_cols * max(0L, lengths(axis_breaks))
      }
      if (length(labels) < 2L || n_positions < 2L) return(NULL)
      list(width = plot_label_width_px(labels, base$label_size, dpi = 72),
           height = base$label_size, positions = n_positions,
           inset = 80 + 8 * (layout$n_facet_cols - 1L))
    })

    taxa_plot_width <- reactive(plot_dimensions()$width)

    taxa_label_angle <- if (is_preview) {
      reactive({
        taxa_plot_base()
        isolate(plot_guide_angle(taxa_axis_metrics, taxa_plot_width))
      })
    } else {
      plot_label_angle_control(input, session, taxa_plot_base, function() {
        plot_guide_angle(taxa_axis_metrics, taxa_plot_width)
      })
    }

    taxa_plot_reactive <- reactive({
      base <- taxa_plot_base()
      angle <- taxa_label_angle()
      if (angle == 0) return(base$plot)
      base$plot + ggplot2::guides(x = ggplot2::guide_axis(angle = angle))
    })
    
    comparison_plot_ready <- reactiveVal(FALSE)
    output$taxa_comparison_plot_ready <- renderText(if (comparison_plot_ready()) "ready" else "waiting")
    outputOptions(output, "taxa_comparison_plot_ready", suspendWhenHidden = FALSE)

    output$taxa_comparison_container <- renderUI({
      if (shotgun) req(ps_obj()) else validate_taxa_plot_data(ps_obj(), "taxa comparison plot")
      plotOutput(session$ns("taxa_comparison_plot"), height = "auto")
    })

    output$taxa_comparison_plot <- renderPlot({
      plot <- withCallingHandlers(
        tryCatch(taxa_plot_reactive(),
          `analysis-queue-pending` = function(e) req(FALSE, cancelOutput = !is_preview)
        ),
        error = function(e) {
          if (!inherits(e, "shiny.output.cancel")) comparison_plot_ready(FALSE)
        }
      )
      comparison_plot_ready(TRUE)
      plot
    }, height = function() plot_dimensions()$height,
    width = function() plot_dimensions()$width)
    if (!is_preview) {
      # Until the auto layout is known, keep the last size instead of the 400x500 placeholder.
      register_plot_area_size("taxa_comparison_stage", function() {
        if (is.null(taxa_plot_layout())) return(NULL)
        plot_dimensions()
      }, active = is_active_tab)
    }

    output$test_notices <- renderUI({
      req(comparison_plot_ready())
      notes <- taxa_plot_base()$notices
      if (!nrow(notes)) return(NULL)
      tags$div(class = "app-result-card",
        tags$h5(icon("circle-info"), " Statistical Test Notice"),
        tags$div(class = "table-responsive", style = "max-height: 180px;",
          tags$table(class = "table table-sm mb-0",
            tags$thead(tags$tr(tags$th(if (functional) "Feature / Panel" else "Taxon / Panel"), tags$th("Comparison"), tags$th("Reason"))),
            tags$tbody(lapply(seq_len(nrow(notes)), function(i) {
              tags$tr(tags$td(notes$panel[i]), tags$td(notes$comparison[i]), tags$td(notes$reason[i]))
            }))
          )
        )
      )
    })

    output$taxa_detection_summary <- renderUI({
      req(comparison_plot_ready())
      totals <- taxa_detection_totals()
      threshold <- min_prevalence()
      rows <- lapply(seq_len(nrow(totals)), function(i) {
        total <- totals[i, ]
        tags$tr(
          tags$th(scope = "row", as.character(total$Taxa)),
          tags$td(sprintf("%d / %d (%s)", total$detected, total$samples,
                          scales::label_percent(accuracy = 0.01)(total$prevalence / 100))),
          tags$td(if (total$prevalence >= threshold) "Pass" else "Fail")
        )
      })
      tags$div(
        class = "app-result-card",
        tags$h5("Detection Summary"),
        tags$div(class = "table-responsive", style = "max-height: 120px; overflow-y: auto;",
          tabindex = "0", role = "region", `aria-label` = "Detection Summary table",
          tags$table(class = "table table-sm mb-0", style = "font-size: inherit; line-height: inherit;",
            tags$thead(tags$tr(lapply(c(if (functional) tax_level() else "Taxon", "Detected / Samples", "Prevalence Status"),
                                     function(label) tags$th(scope = "col", label)))),
            tags$tbody(rows)
          )
        )
      )
    })

    if (is_preview) return(invisible(NULL))

    output$comparison_status <- renderText({
      req(taxa_plot_data(), input$group_var, input$stat_method)
      df <- taxa_plot_data()
      secondary_col <- input$secondary_group_var
      is_secondary <- !is.null(secondary_col) && secondary_col != "none"
      subject_col <- resolve_meta_colname(input$subject_id_var, names(df))
      has_subject <- isTRUE(input$enable_longitudinal) &&
        !is.null(subject_col) &&
        nzchar(subject_col) &&
        subject_col %in% names(df)

      group_levels <- levels(factor(df$Group))
      n_groups <- length(group_levels)
      plot_type <- current_plot_type()
      p_adjust_method <- input$p_adjust_method
      if (is.null(p_adjust_method) || !p_adjust_method %in% c("none", "holm", "BH", "bonferroni")) {
        p_adjust_method <- "none"
      }
      use_pattern_requested <- isTRUE(input$use_ggpattern)
      pattern_status <- if (plot_type == "barplot") {
        if (use_pattern_requested) {
          if (requireNamespace("ggpattern", quietly = TRUE)) {
            "On (stripe 45°, stripe -45°, crosshatch, solid; density = 0.01)"
          } else {
            "Requested, but ggpattern is not installed (fallback to standard fill)"
          }
        } else {
          "Off"
        }
      } else {
        "Not used"
      }
      method_label <- if (identical(input$stat_method, "t.test")) {
        "T-test"
      } else {
        "Wilcoxon test"
      }

      overall_label <- if (!has_subject) {
        if (n_groups > 2) {
          "Kruskal-Wallis (overall)"
        } else {
          paste0(method_label, " (overall)")
        }
      } else if (n_groups == 2) {
        paste0(method_label, " with paired = TRUE (overall)")
      } else {
        "Friedman test (overall, repeated measures)"
      }

      paste(
        c(
          paste0("Primary grouping variable: ", input$group_var),
          paste0("Secondary grouping variable: ", if (is_secondary) secondary_col else "(None)"),
          paste0("Plot type: ", names(taxa_comparison_plot_types)[match(plot_type, taxa_comparison_plot_types)]),
          paste0("ggpattern: ", pattern_status),
          paste0("Pairing condition axis: ", if (is_secondary) "Secondary group" else "Primary group"),
          paste0(if (functional) "Selected features: " else "Selected taxa count: ", dplyr::n_distinct(df$Taxa)),
          paste0("Group levels compared: ", paste(group_levels, collapse = ", ")),
          paste0("Within-subject pairing: ", if (isTRUE(input$enable_longitudinal)) "On" else "Off"),
          paste0("Subject ID variable: ", if (has_subject) input$subject_id_var else "Not applied"),
          paste0("Comparison mode: ", if (has_subject) "Paired / repeated" else "Independent groups"),
          paste0("Pairwise test: ", method_label, if (has_subject) " with paired = TRUE" else ""),
          paste0("Pairwise correction: ", p_adjust_method),
          paste0("Overall test: ", overall_label),
          if (isTRUE(input$exclude_plot_outliers)) {
            c(
              "Plot outlier exclusion: On",
              "For each taxon and group within a panel, values below Q1 - 1.5 x IQR",
              "or above Q3 + 1.5 x IQR are excluded from the plot. IQR = Q3 - Q1.",
              "All values are plotted when the group has fewer than 5 samples.",
              "Statistical tests use the full data before plot outlier exclusion."
            )
          }
        ),
        collapse = "\n"
      )
    })

    output$comparison_status_box <- renderUI({
      tags$div(
        class = "app-result-card app-status-card",
        verbatimTextOutput(session$ns("comparison_status"))
      )
    })
    
    output$download_taxa_plot <- downloadHandler(
      filename = function() paste0(if (functional) paste0(tolower(tax_level()), "_plot_") else "taxa_plot_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
      content = function(file) {
        dimensions <- plot_dimensions()
        ggplot2::ggsave(file, plot = taxa_plot_reactive(), device = "png",
                        width = dimensions$width / 100, height = dimensions$height / 100,
                        dpi = 300)
      }
    )
    
    output$download_taxa_data <- downloadHandler(
      filename = function() paste0(if (functional) paste0(tolower(tax_level()), "_data_") else "taxa_data_", Sys.Date(), ".tsv"),
      content = function(file) {
        plot_df <- taxa_plot_data()
        secondary_col <- input$secondary_group_var
        is_secondary <- !is.null(secondary_col) && secondary_col != "none"
        abundance_col <- if (input$abundance_mode == "relative") {
          "Relative_Abundance_percent"
        } else if (input$abundance_mode == "log_tss") {
          "Log_TSS_log10_percent_plus1"
        } else {
          "CLR_Abundance"
        }

        if (is_secondary) {
          selected_cols <- c("Sample", "PrimaryGroup", "SecondaryGroup", "Taxa", "AbundancePlot")
          output_names <- c("SampleID", input$group_var, secondary_col, "Taxa", abundance_col)

          if (isTRUE(input$enable_longitudinal) && !is.null(input$subject_id_var) &&
                nzchar(input$subject_id_var)) {
            subject_col <- resolve_meta_colname(input$subject_id_var, names(plot_df))
            if (!is.null(subject_col) && nzchar(subject_col) && subject_col %in% names(plot_df)) {
              selected_cols <- c(selected_cols, subject_col)
              output_names <- c(output_names, input$subject_id_var)
            }
          }

          out_df <- plot_df[, selected_cols, drop = FALSE]
          colnames(out_df) <- output_names
        } else {
          out_df <- plot_df[, c("Sample", "Group", "Taxa", "AbundancePlot")]
          colnames(out_df) <- c("SampleID", input$group_var, "Taxa", abundance_col)
        }
        if (functional) names(out_df)[if (is_secondary) 4L else 3L] <- tax_level()
        readr::write_tsv(out_df, file)
      }
    )
    
    if (!shotgun) register_taxa_full_matrix_downloads(output, ps_obj, tax_level)

    output$taxa_legend_box <- renderUI({
      req_plot_legend_tab(session, plot_tab)
      tags$div(
        tags$div(
          class = "app-legend-text",
          taxa_figure_legend()
        )
      )
    })
    outputOptions(output, "taxa_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$taxa_status_separator <- renderUI({
      tags$hr(class = "app-result-separator")
    })

    taxa_figure_legend <- function() {
      if (functional) return(paste("Group comparisons use",
        if (identical(input$abundance_mode, "log_tss")) "log10(feature share in percent + 1)." else "feature share in percent.",
        "Detection means positive abundance."))
      req(input$tax_level, input$plot_type, input$abundance_mode)
      tax_level_label <- tolower(input$tax_level)
      figure_title <- paste0(input$tax_level, "-Level Taxa Comparison")
      plot_type_label <- switch(
        current_plot_type(),
        barplot = "bar plots summarize group means with standard error bars",
        violin = "violin plots show distribution shape with an inset box plot and overlaid sample points",
        jitter = "jitter plots show individual sample values with horizontal displacement",
        scatter = "scatter plots show individual sample points by group",
        "box plots summarize group distributions with overlaid sample points"
      )
      y_transform <- taxa_y_transform()
      abundance_label <- if (!is.null(y_transform)) {
        tolower(y_transform$name)
      } else if (identical(input$abundance_mode, "relative")) {
        "relative abundance"
      } else if (identical(input$abundance_mode, "log_tss")) {
        "log-transformed relative abundance"
      } else {
        "centered log-ratio transformed abundance"
      }
      longitudinal_sentence <- if (isTRUE(input$enable_longitudinal) &&
                                     !is.null(input$subject_id_var) &&
                                     nzchar(input$subject_id_var)) {
        paste0(
          " Within-subject pairing is applied using ",
          input$subject_id_var,
          " as the subject identifier."
        )
      } else {
        ""
      }
      regression_sentence <- if (isTRUE(input$show_trend_line)) {
        fit_sentence <- if (identical(input$trend_line_method, "pearson")) {
          " The line shows a linear regression fit, with significance assessed by a Pearson correlation test."
        } else {
          " The curve shows a LOESS fit, with significance assessed by a Spearman correlation test."
        }
        paste0(
          fit_sentence,
          " The shaded band shows the pointwise 95% confidence interval for the fitted mean."
        )
      } else {
        ""
      }
      correction <- switch(
        req(input$p_adjust_method),
        holm = "Holm",
        BH = "BH (FDR)",
        bonferroni = "Bonferroni",
        NULL
      )
      pairwise_sentence <- if (isTRUE(input$show_p_val)) {
        test_label <- if (identical(input$stat_method, "t.test")) {
          if (isTRUE(input$enable_longitudinal)) "paired t-test" else "t-test"
        } else if (isTRUE(input$enable_longitudinal)) "Wilcoxon signed-rank test" else "Wilcoxon rank-sum test"
        paste0(
          " When shown, brackets summarize pairwise comparisons using the ", test_label, ".",
          if (is.null(correction)) {
            " Brackets use unadjusted p-values."
          } else {
            paste0(" Brackets use p-values adjusted with ", correction, " across comparisons within each panel.")
          },
          if (isTRUE(input$show_sig_only)) {
            " Only comparisons with a p-value below 0.05 after any selected correction are shown."
          },
          if (isTRUE(input$show_sig_as_marks)) {
            " The symbols *, **, and *** indicate p-values below 0.05, 0.01, and 0.001, respectively. The label ns indicates p-values of 0.05 or greater."
          } else {
            " Numeric labels use scientific notation with three significant digits for nonzero p-values."
          }
        )
      }
      taxa_filter_sentence <- if (isTRUE(input$show_p_lt_0_05_only)) {
        if (is.null(correction)) {
          " The Taxa to Compare list includes taxa with an unadjusted taxon-level p-value below 0.05."
        } else {
          paste0(
            " The Taxa to Compare list includes taxa with a taxon-level p-value below 0.05 ",
            "after applying ", correction, " across tested taxa."
          )
        }
      }
      threshold <- min_prevalence()
      prevalence_sentence <- if (threshold > 0) {
        sprintf(
          " Taxa must have a positive raw read count in at least %g%% of samples in the testing dataset.",
          threshold
        )
      }
      tags$div(
        tags$div(
          class = "app-legend-title",
          figure_title
        ),
        tags$div(
          paste0(
            "This figure compares microbial taxa at ",
            tax_level_label,
            " level across groups; ",
            plot_type_label,
            ". The y-axis represents ",
            abundance_label,
            ".",
            if (isTRUE(input$show_overall) && !isTRUE(input$show_trend_line)) {
              paste0(" Overall labels show unadjusted ",
                     if (isTRUE(input$enable_longitudinal)) "Friedman" else "Kruskal-Wallis",
                     " p-values for panels with at least three groups.")
            },
            pairwise_sentence,
            taxa_filter_sentence,
            longitudinal_sentence,
            regression_sentence,
            prevalence_sentence,
            if (isTRUE(input$exclude_plot_outliers)) " Statistical tests use samples before plot outlier exclusion."
          )
        )
      )
    }

    input
  })
}
