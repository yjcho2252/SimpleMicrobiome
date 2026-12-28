alpha_stat_choices <- function(paired = FALSE) {
  labels <- if (paired) {
    c("Wilcoxon signed-rank", "Paired t-test", "Friedman")
  } else {
    c("Wilcoxon", "T-test", "Kruskal-Wallis")
  }
  setNames(c("wilcox.test", "t.test", "kruskal.test"), labels)
}

## UI
mod_alpha_ui <- function(id, shotgun = FALSE) {
  ns <- NS(id)
  tagList(
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("circle-nodes"), "Alpha Diversity"),
        hr(),
        uiOutput(ns("local_group_selector")),
        uiOutput(ns("secondary_group_selector")), 
        hr(),
        
        tags$details(
          tags$summary(
            h4(icon("list-check"), "Index Selection", style = "display: inline;")
          ),
          br(),
          tags$style(HTML(sprintf(
            "#%s > label.control-label { display: none; margin: 0; } #%s { margin-bottom: 4px; }",
            ns("alpha_methods"), ns("alpha_methods")
          ))),
          checkboxGroupInput(
            ns("alpha_methods"), "",
            choices = profile_diversity_methods(shotgun)$alpha,
            selected = unname(profile_diversity_methods(shotgun)$alpha)
          )
        ),
        hr(),
        h4(icon("sliders"), "Module Settings"),
        selectInput(
          ns("plot_type"),
          "Plot Type",
          choices = c(
            "Box plot" = "boxplot",
            "Violin plot" = "violin",
            "Jitter plot" = "jitter",
            "Bar plot" = "barplot"
          ),
          selected = "violin"
        ),
        selectInput(ns("tax_level"), "Taxonomic Level", choices = if (shotgun) NULL else "ASV"),
        checkboxInput(ns("enable_within_subject_pairing"), "Within-Subject Pairing", value = FALSE),
        uiOutput(ns("subject_id_selector")),
        
        hr(),
        tags$details(
          tags$summary(
            h4(icon("sliders"), "Statistical Testing", style = "display: inline;")
          ),
          br(),
          tags$style(HTML(sprintf(
            "#%s { margin-bottom: 2px; } #%s, #%s { margin-top: 0; margin-bottom: 4px; }",
            ns("show_p_val"), ns("show_sig_only"), ns("show_sig_as_marks")
          ))),
          checkboxInput(ns("show_p_val"), "p-value Bars", value = TRUE),

          conditionalPanel(
            condition = sprintf("input['%s'] == true", ns("show_p_val")),
            checkboxInput(ns("show_sig_only"), "Only p-values < 0.05", value = TRUE),
            checkboxInput(ns("show_sig_as_marks"), "Significance Marks", value = TRUE)
          ),

          selectInput(ns("stat_method"), "Statistical Method",
                      choices = alpha_stat_choices(),
                      selected = "wilcox.test"),
          selectInput(
            ns("p_adjust_method"),
            "Pairwise Multiple Testing Correction",
            choices = c(
              "None" = "none",
              "Holm" = "holm",
              "BH" = "BH",
              "Bonferroni" = "bonferroni"
            ),
            selected = "BH"
          ),
        ),
        
        hr(),
        h4(icon("up-right-and-down-left-from-center"), "Display Options"),
        display_options_grid(
          numericInput(ns("plot_width"), "Plot Width (px)", value = 500, min = 300, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)", value = 700, min = 300, step = 50),
          numericInput(ns("base_size"), "Base Font Size", value = 14, min = 6, max = 30, step = 1),
          numericInput(ns("dot_size"), "Dot Size", value = 4, min = 0.5, max = 10, step = 0.5),
          selectInput(ns("x_label_angle"), "X label angle",
                      choices = plot_x_label_angle_choices, selected = "0"),
          selectInput(ns("color_palette"), "Color Palette", group_plot_palettes, selected = "set2")
        ),
        display_options_end(
          checkboxInput(ns("use_ggpattern"), "Use ggpattern (Bar Plot)", value = FALSE)
        ),
        h5(icon("download"), "Download"),
        tags$div(
          style = "display: flex; gap: 4px; align-items: center; flex-wrap: nowrap;",
          downloadButton(
            ns("download_alpha_plot"),
            "Plot (PNG)",
            class = "app-download-pair"
          ),
          downloadButton(
            ns("download_alpha_data"),
            "Data (TSV)",
            class = "app-download-pair"
          )
        )
      ),
      mainPanel(
        width = 10,
        h4(if (shotgun) "Shotgun Alpha Diversity" else "Alpha Diversity"),
        if (shotgun) uiOutput(ns("shotgun_info")),
        plot_data_wait_view(ns,
          diversity_plot_stage(ns, "alpha_plot_stage", "alpha_plot_ui", "alpha diversity plot", 500, 700),
          plot_legend_output(ns, "alpha_legend_box", c("alpha_plot_out"))
        )
      )
    )
  )
}

## Server
mod_alpha_server <- function(id, ps_obj, meta_cols, active_tab = NULL, plot_order = function() NULL,
                             shotgun = FALSE) {
  moduleServer(id, function(input, output, session) {
    tab <- if (shotgun) "Shotgun Alpha Diversity" else "Alpha Diversity"
    if (shotgun) ps_obj <- shotgun_diversity_input(ps_obj, input, output, session, "tax_level")
    register_plot_data_wait(output, ps_obj, "alpha diversity plot")

    tax_level_choices <- reactive({
      ps <- ps_obj()
      taxonomy <- if (!is.null(ps)) phyloseq::tax_table(ps, errorIfNULL = FALSE)
      unique(c("ASV", colnames(taxonomy)))
    })

    tax_level <- reactive({
      if (shotgun) return(req(input$tax_level))
      selected <- input$tax_level
      if (is.null(selected) || !selected %in% tax_level_choices()) "ASV" else selected
    })

    if (!shotgun) observeEvent(tax_level_choices(), {
      updateSelectInput(session, "tax_level", choices = tax_level_choices(), selected = tax_level())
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

    is_active_tab <- reactive({
      if (is.null(active_tab)) {
        return(TRUE)
      }
      current_tab <- tryCatch(active_tab(), error = function(e) NULL)
      identical(current_tab, tab)
    })

    observeEvent(input$enable_within_subject_pairing, {
      updateSelectInput(session, "stat_method",
                        choices = alpha_stat_choices(isTRUE(input$enable_within_subject_pairing)),
                        selected = input$stat_method)
    })

    observeEvent(input$stat_method, {
      if (identical(input$stat_method, "kruskal.test")) {
        updateCheckboxInput(session, "show_sig_as_marks", value = FALSE)
      }
    }, ignoreInit = TRUE)

    paired_stat_method <- reactive({
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return(input$stat_method)
      }
      if (identical(input$stat_method, "kruskal.test")) {
        return("friedman.test")
      }
      input$stat_method
    })

    paired_ready <- reactive({
      req(alpha_long_reactive(), input$group_var)
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return(FALSE)
      }
      alpha_long <- alpha_long_reactive()
      primary_col <- resolve_meta_colname(input$group_var, colnames(alpha_long))
      secondary_col <- resolve_meta_colname(input$secondary_group_var, colnames(alpha_long))
      is_secondary <- !is.null(secondary_col) && secondary_col != "none"
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      if (!("SubjectID" %in% colnames(alpha_long))) {
        return(FALSE)
      }
      if (is.null(x_axis_col) || !nzchar(x_axis_col) || !(x_axis_col %in% colnames(alpha_long))) {
        return(FALSE)
      }
      check_df <- alpha_long %>%
        dplyr::filter(!is.na(SubjectID) & nzchar(as.character(SubjectID))) %>%
        dplyr::mutate(.paired_subject = as.character(SubjectID)) %>%
        dplyr::group_by(.paired_subject) %>%
        dplyr::summarise(
          n_groups = dplyr::n_distinct(.data[[x_axis_col]]),
          n_points = dplyr::n(),
          .groups = "drop"
        )
      any(check_df$n_groups >= 2 & check_df$n_points >= 2, na.rm = TRUE)
    })

    paired_ready_reason <- reactive({
      req(alpha_long_reactive(), input$group_var)
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return("Within-subject pairing is off.")
      }
      alpha_long <- alpha_long_reactive()
      primary_col <- resolve_meta_colname(input$group_var, colnames(alpha_long))
      secondary_col <- resolve_meta_colname(input$secondary_group_var, colnames(alpha_long))
      is_secondary <- !is.null(secondary_col) && secondary_col != "none"
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      if (!("SubjectID" %in% colnames(alpha_long))) {
        return("SubjectID was not found in the alpha data.")
      }
      if (is.null(x_axis_col) || !nzchar(x_axis_col) || !(x_axis_col %in% colnames(alpha_long))) {
        return("The selected x-axis column was not found in the alpha data.")
      }
      check_df <- alpha_long %>%
        dplyr::filter(!is.na(SubjectID) & nzchar(as.character(SubjectID))) %>%
        dplyr::mutate(.paired_subject = as.character(SubjectID)) %>%
        dplyr::group_by(.paired_subject) %>%
        dplyr::summarise(
          n_groups = dplyr::n_distinct(.data[[x_axis_col]]),
          n_points = dplyr::n(),
          .groups = "drop"
        )
      if (nrow(check_df) == 0) {
        return("No rows remain after filtering to non-empty subject IDs.")
      }
      if (!any(check_df$n_groups >= 2 & check_df$n_points >= 2, na.rm = TRUE)) {
        return(paste0(
          "No subject has repeated measurements across at least 2 ",
          x_axis_col,
          " levels."
        ))
      }
      "Paired data are available."
    })
    
    output$local_group_selector <- renderUI({
      req(meta_cols())
      group_choices <- setdiff(meta_cols(), "SampleID")
      selectInput(session$ns("group_var"), "Primary Variable",
                  choices = group_choices, selected = group_choices[1]) 
    })
    
    output$secondary_group_selector <- renderUI({
      req(meta_cols())
      primary_input <- input$group_var
      if (is.null(primary_input) || !nzchar(primary_input)) {
        group_base <- setdiff(meta_cols(), "SampleID")
        primary_input <- if (length(group_base) > 0) group_base[1] else NULL
      }
      resolved_primary <- resolve_meta_colname(primary_input, meta_cols())
      group_choices <- setdiff(meta_cols(), c("SampleID", primary_input, resolved_primary))
      selectInput(session$ns("secondary_group_var"), "Secondary Variable",
                  choices = c("(None)" = "none", group_choices), selected = "none")
    })

    output$subject_id_selector <- renderUI({
      req(meta_cols())
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return(NULL)
      }
      subject_choices <- setdiff(meta_cols(), c("SampleID", input$group_var, input$secondary_group_var))
      selectInput(
        session$ns("subject_id_var"),
        "Subject ID Variable",
        choices = subject_choices,
        selected = if (length(subject_choices) > 0) subject_choices[1] else NULL
      )
    })
    
    rarefaction_size <- reactive({
      min(rarefaction_size_raw(), 100000)
    })

    rarefaction_size_raw <- reactive({
      req_active_analysis(is_active_tab)
      req(ps_obj())
      min(phyloseq::sample_sums(ps_obj()))
    })
    
    # Every index is computed once; the Index Selection only filters what is shown,
    # so changing it does not rerun rarefaction or the statistical tests.
    all_alpha_methods <- unname(profile_diversity_methods(shotgun)$alpha)
    selected_alpha_indices <- reactive({
      req(input$alpha_methods)
      ifelse(input$alpha_methods == "Simpson", "Simpson (1-D)", input$alpha_methods)
    })
    select_alpha_indices <- function(alpha_long) {
      alpha_long[alpha_long$Alpha_Index %in% selected_alpha_indices(), , drop = FALSE]
    }

    alpha_long_reactive <- queued_analysis("Alpha Diversity / Richness and diversity", function() {
      req_active_analysis(is_active_tab)
      req(ps_obj(), input$group_var)
      list(
        ps = ps_obj(), depth = if (!shotgun) rarefaction_size(),
        indices = if (shotgun) shotgun_alpha_metrics(ps_obj()),
        settings = list(
          group_var = input$group_var,
          secondary_group_var = input$secondary_group_var,
          subject_id_var = input$subject_id_var,
          enable_within_subject_pairing = input$enable_within_subject_pairing,
          tax_level = tax_level(),
          alpha_methods = all_alpha_methods
        )
      )
    }, function(request) {
      physeq_rarefied <- if (!is.null(request$indices)) request$ps else phyloseq::rarefy_even_depth(
        request$ps, sample.size = request$depth, rngseed = 42, replace = FALSE, verbose = FALSE
      )
      meta_data <- as(phyloseq::sample_data(physeq_rarefied), "data.frame")
      primary_col <- resolve_meta_colname(request$settings$group_var, colnames(meta_data))
      secondary_col <- resolve_meta_colname(request$settings$secondary_group_var, colnames(meta_data))
      subject_col <- resolve_meta_colname(request$settings$subject_id_var, colnames(meta_data))
      is_secondary <- !is.null(secondary_col) && secondary_col != "none"
      has_subject <- isTRUE(request$settings$enable_within_subject_pairing) &&
        !is.null(subject_col) &&
        nzchar(subject_col) &&
        subject_col %in% colnames(meta_data)
      validate(need(primary_col %in% colnames(meta_data), paste0("Primary grouping variable '", request$settings$group_var, "' was not found in metadata.")))
      if (is_secondary) {
        validate(need(secondary_col %in% colnames(meta_data), paste0("Secondary grouping variable '", request$settings$secondary_group_var, "' was not found in metadata.")))
      }
      valid_cols <- c(primary_col, if (is_secondary) secondary_col else NULL, if (has_subject) subject_col else NULL)
      valid_samples <- complete.cases(meta_data[, valid_cols, drop = FALSE])
      validate(need(any(valid_samples), "No samples have complete grouping information."))
      if (is.null(request$indices)) physeq_filtered <- phyloseq::prune_samples(valid_samples, physeq_rarefied)
      meta_filtered <- meta_data[valid_samples, , drop = FALSE]
      if (is.null(request$indices) && !identical(request$settings$tax_level, "ASV")) {
        taxonomy <- as(phyloseq::tax_table(physeq_filtered), "matrix")
        if (ncol(taxonomy) == 1L) {
          # phyloseq's merge drops dimensions on a single-column taxonomy table.
          phyloseq::tax_table(physeq_filtered) <- phyloseq::tax_table(
            cbind(taxonomy, .alpha_merge_placeholder = NA_character_)
          )
        }
        physeq_filtered <- phyloseq::tax_glom(
          physeq_filtered, taxrank = request$settings$tax_level, NArm = FALSE
        )
      }
      alpha_df <- if (!is.null(request$indices)) {
        request$indices[rownames(meta_filtered), , drop = FALSE]
      } else {
        phyloseq::estimate_richness(physeq_filtered, measures = request$settings$alpha_methods)
      }
      alpha_df[[primary_col]] <- factor(meta_filtered[[primary_col]])
      if (is_secondary) alpha_df[[secondary_col]] <- factor(meta_filtered[[secondary_col]])
      if (has_subject) alpha_df$SubjectID <- as.character(meta_filtered[[subject_col]])
      alpha_df$SampleID <- rownames(alpha_df)
      out_long <- tidyr::pivot_longer(
        alpha_df,
        cols = tidyselect::any_of(request$settings$alpha_methods),
        names_to = "Alpha_Index",
        values_to = "Value"
      )
      out_long$Alpha_Index <- ifelse(
        out_long$Alpha_Index == "Simpson",
        "Simpson (1-D)",
        out_long$Alpha_Index
      )
      out_long
    },
    helpers = list(resolve_meta_colname = resolve_meta_colname))
    
    alpha_tests <- queued_calculation("Alpha Diversity / Statistical comparisons", function(request) {
      alpha_long <- request$data
      x_axis_col <- request$x_axis
      group_levels <- request$groups
      pairwise <- request$method %in% c("wilcox.test", "t.test")
      if (pairwise) all_comps <- utils::combn(group_levels, 2, simplify = FALSE)
      p_adjust_method <- request$adjust
      if (is.null(p_adjust_method) || !p_adjust_method %in% c("none", "holm", "BH", "bonferroni")) {
        p_adjust_method <- "none"
      }

      signif_mark <- function(pv) {
        if (!is.finite(pv)) return("ns")
        if (pv < 0.001) return("***")
        if (pv < 0.01) return("**")
        if (pv < 0.05) return("*")
        "ns"
      }

      facet_vars <- request$facet_vars
      facet_split <- interaction(alpha_long[, facet_vars, drop = FALSE], drop = TRUE, lex.order = TRUE)
      facet_data <- split(alpha_long, facet_split)
      annotation_rows <- vector("list", length(facet_data))
      row_idx <- 0L

      for (sub_data in facet_data) {
        if (nrow(sub_data) == 0) next
        if (identical(request$method, "kruskal.test")) {
          overall <- tryCatch(
            stats::kruskal.test(sub_data$Value, sub_data[[x_axis_col]]),
            error = function(e) NULL
          )
        } else if (identical(request$method, "friedman.test")) {
          if (!request$paired) next
          paired_subjects <- sub_data[!is.na(sub_data$SubjectID) & nzchar(sub_data$SubjectID), , drop = FALSE]
          if (nrow(paired_subjects) == 0) next
          paired_subjects$SubjectID <- as.character(paired_subjects$SubjectID)
          paired_subjects$Group <- factor(paired_subjects[[x_axis_col]], levels = group_levels)
          paired_subjects <- paired_subjects %>%
            dplyr::group_by(SubjectID, Group) %>%
            dplyr::summarise(Value = stats::median(Value, na.rm = TRUE), .groups = "drop")
          expected_groups <- dplyr::n_distinct(paired_subjects$Group)
          paired_subjects <- paired_subjects %>%
            dplyr::group_by(SubjectID) %>%
            dplyr::filter(dplyr::n_distinct(Group) == expected_groups) %>%
            dplyr::ungroup()
          overall <- tryCatch(
            stats::friedman.test(Value ~ Group | SubjectID, data = paired_subjects),
            error = function(e) NULL
          )
        }
        if (!pairwise) {
          if (is.null(overall) || !is.finite(overall$p.value)) next
          ann_df <- data.frame(
            p.adj = overall$p.value,
            p.format = paste0('"p-value" == ', format_plot_p_value(overall$p.value))
          )
        } else {
          comp_pvals <- vapply(all_comps, function(this_comp) {
            if (!request$paired) {
              d1 <- sub_data$Value[sub_data[[x_axis_col]] == this_comp[1]]
              d2 <- sub_data$Value[sub_data[[x_axis_col]] == this_comp[2]]
              if (length(d1) <= 1 || length(d2) <= 1) {
                return(NA_real_)
              }
              return(tryCatch(
                if (identical(request$method, "wilcox.test")) stats::wilcox.test(d1, d2)$p.value else stats::t.test(d1, d2)$p.value,
                error = function(e) NA_real_
              ))
            }

            valid_subject <- !is.na(sub_data$SubjectID) & nzchar(as.character(sub_data$SubjectID))
            paired_data <- sub_data[valid_subject, , drop = FALSE]
            if (nrow(paired_data) == 0) {
              return(NA_real_)
            }

            g1 <- paired_data[paired_data[[x_axis_col]] == this_comp[1], c("SubjectID", "Value"), drop = FALSE]
            g2 <- paired_data[paired_data[[x_axis_col]] == this_comp[2], c("SubjectID", "Value"), drop = FALSE]
            if (nrow(g1) == 0 || nrow(g2) == 0) {
              return(NA_real_)
            }
            colnames(g1) <- c("SubjectID", "v1")
            colnames(g2) <- c("SubjectID", "v2")
            g1 <- g1 %>%
              dplyr::group_by(SubjectID) %>%
              dplyr::summarise(v1 = stats::median(v1, na.rm = TRUE), .groups = "drop")
            g2 <- g2 %>%
              dplyr::group_by(SubjectID) %>%
              dplyr::summarise(v2 = stats::median(v2, na.rm = TRUE), .groups = "drop")
            paired_df <- dplyr::inner_join(g1, g2, by = "SubjectID")
            paired_df <- paired_df[is.finite(paired_df$v1) & is.finite(paired_df$v2), , drop = FALSE]
            if (nrow(paired_df) <= 1) {
              return(NA_real_)
            }
            tryCatch(
              if (identical(request$method, "wilcox.test")) stats::wilcox.test(paired_df$v1, paired_df$v2, paired = TRUE)$p.value else stats::t.test(paired_df$v1, paired_df$v2, paired = TRUE)$p.value,
              error = function(e) NA_real_
            )
          }, numeric(1))

          adj_pvals <- comp_pvals
          if (p_adjust_method != "none") {
            ok <- is.finite(adj_pvals)
            if (any(ok)) {
              adj_pvals[ok] <- stats::p.adjust(adj_pvals[ok], method = p_adjust_method)
            }
          }

          valid_idx <- which(is.finite(adj_pvals))
          if (length(valid_idx) == 0) next

          ann_df <- data.frame(
            group1 = vapply(all_comps[valid_idx], `[[`, character(1), 1),
            group2 = vapply(all_comps[valid_idx], `[[`, character(1), 2),
            p.adj = adj_pvals[valid_idx],
            stringsAsFactors = FALSE
          )
          ann_df$p.signif <- vapply(ann_df$p.adj, signif_mark, character(1))
          ann_df$p.format <- vapply(ann_df$p.adj, format_plot_p_value, character(1))
        }
        for (fv in facet_vars) ann_df[[fv]] <- sub_data[[fv]][1]
        row_idx <- row_idx + 1L
        annotation_rows[[row_idx]] <- ann_df
      }

      annotation_rows <- annotation_rows[seq_len(row_idx)]
      if (length(annotation_rows)) do.call(rbind, annotation_rows)
    })

    alpha_plot_base <- reactive({
      req_active_analysis(is_active_tab)
      req(alpha_long <- alpha_long_reactive())
      primary_col <- resolve_meta_colname(input$group_var, colnames(alpha_long))
      secondary_col <- resolve_meta_colname(input$secondary_group_var, colnames(alpha_long))
      is_secondary <- !is.null(secondary_col) && secondary_col != "none"
      has_subject <- isTRUE(input$enable_within_subject_pairing) && "SubjectID" %in% colnames(alpha_long)
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      order_config <- plot_order()
      alpha_long[[primary_col]] <- plot_order_factor(alpha_long[[primary_col]], input$group_var, order_config)
      if (is_secondary) {
        alpha_long[[secondary_col]] <- plot_order_factor(alpha_long[[secondary_col]], input$secondary_group_var, order_config)
      }
      # Tests run on every index so their queued request does not change with the Index Selection.
      alpha_long_all <- alpha_long
      alpha_long <- select_alpha_indices(alpha_long_all)
      req(nrow(alpha_long) > 0L)
      # Derive group levels after the plot order so colors and comparisons follow it.
      group_levels <- levels(factor(alpha_long[[x_axis_col]]))
      num_groups <- length(group_levels)
      plot_type <- input$plot_type
      if (is.null(plot_type) || !plot_type %in% c("boxplot", "violin", "jitter", "barplot")) {
        plot_type <- "violin"
      }
      dot_size <- input$dot_size
      if (length(dot_size) != 1L || !is.finite(dot_size) || dot_size < 0.5 || dot_size > 10) {
        dot_size <- 4
      }
      base_size <- input$base_size
      if (is.null(base_size) || !is.finite(base_size)) {
        base_size <- 14
      }
      n_groups <- max(1, length(group_levels))
      fill_values <- group_plot_colors(n_groups, input$color_palette)
      names(fill_values) <- group_levels
      use_pattern <- plot_type == "barplot" && isTRUE(input$use_ggpattern) && requireNamespace("ggpattern", quietly = TRUE)
      pattern_values <- rep(c("stripe", "stripe", "crosshatch", "none"), length.out = n_groups)
      names(pattern_values) <- group_levels
      pattern_angle_values <- rep(c(45, -45, 0, 0), length.out = n_groups)
      names(pattern_angle_values) <- group_levels
      
      # geom_blank() trains every group first so later layers cannot reorder a free x-axis.
      p <- ggplot2::ggplot(alpha_long, ggplot2::aes(x = .data[[x_axis_col]], y = Value, fill = .data[[x_axis_col]])) +
        ggplot2::geom_blank() +
        ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 14) +
        plot_title_theme(base_size) +
        ggplot2::scale_fill_manual(values = fill_values, drop = FALSE) +
        ggplot2::labs(
          title = paste0("Alpha Diversity Comparison (", tax_level(), " Level)"),
          y = "Alpha Diversity"
        ) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme(
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          strip.text = ggplot2::element_text(face = "bold"),
          plot.margin = ggplot2::margin(t = 26, r = 8, b = 8, l = 8)
        )
      n_panels <- if (is_secondary) dplyr::n_distinct(alpha_long[[primary_col]]) else
        min(2L, dplyr::n_distinct(alpha_long$Alpha_Index))
      n_positions <- if (is_secondary) dplyr::n_distinct(alpha_long[[primary_col]], alpha_long[[x_axis_col]]) else
        n_panels * num_groups

      if (plot_type == "barplot") {
        facet_group_cols <- c("Alpha_Index")
        if (is_secondary) {
          facet_group_cols <- c(facet_group_cols, primary_col)
        }
        # The facet grid shares y-scales by index and x-scales by primary group.
        # Use row-level minima so bar baselines align with the effective y-domain.
        scale_group_cols <- c("Alpha_Index")
        summary_group_cols <- c(facet_group_cols, x_axis_col)
        summary_df <- alpha_long %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(summary_group_cols))) %>%
          dplyr::summarise(
            mean_val = mean(Value, na.rm = TRUE),
            se_val = stats::sd(Value, na.rm = TRUE) / sqrt(dplyr::n()),
            .groups = "drop"
          )
        scale_baseline_df <- alpha_long %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(scale_group_cols))) %>%
          dplyr::summarise(
            scale_min = {
              vals <- Value[is.finite(Value)]
              if (length(vals) == 0) 0 else min(vals, na.rm = TRUE)
            },
            .groups = "drop"
          )
        summary_df <- dplyr::left_join(summary_df, scale_baseline_df, by = scale_group_cols)
        summary_df$mean_val[!is.finite(summary_df$mean_val)] <- NA_real_
        summary_df$se_val[!is.finite(summary_df$se_val)] <- 0
        summary_df$scale_min[!is.finite(summary_df$scale_min)] <- 0
        summary_df <- summary_df[is.finite(summary_df$mean_val), , drop = FALSE]

        if (use_pattern) {
          if ("geom_crossbar_pattern" %in% getNamespaceExports("ggpattern")) {
            p <- p +
              ggpattern::geom_crossbar_pattern(
                data = summary_df,
                mapping = ggplot2::aes(
                  x = .data[[x_axis_col]],
                  y = mean_val,
                  ymin = scale_min,
                  ymax = mean_val,
                  fill = .data[[x_axis_col]],
                  pattern = .data[[x_axis_col]],
                  pattern_angle = .data[[x_axis_col]]
                ),
                inherit.aes = FALSE,
                color = "black",
                linewidth = 0.25,
                alpha = 0.85,
                width = 0.7,
                fatten = 0,
                pattern_fill = "white",
                pattern_colour = "#222222",
                pattern_density = 0.01,
                pattern_spacing = 0.03
              ) +
              ggpattern::scale_pattern_manual(values = pattern_values, drop = FALSE) +
              ggpattern::scale_pattern_angle_manual(values = pattern_angle_values, drop = FALSE) +
              ggplot2::guides(pattern = "none", pattern_angle = "none")
          } else {
            p <- p +
              ggplot2::geom_crossbar(
                data = summary_df,
                mapping = ggplot2::aes(
                  x = .data[[x_axis_col]],
                  y = mean_val,
                  ymin = scale_min,
                  ymax = mean_val,
                  fill = .data[[x_axis_col]]
                ),
                inherit.aes = FALSE,
                alpha = 0.8,
                width = 0.7,
                color = "#333333",
                linewidth = 0.25,
                fatten = 0
              )
          }
          p <- p +
            ggplot2::geom_errorbar(
              data = summary_df,
              mapping = ggplot2::aes(
                x = .data[[x_axis_col]],
                ymin = pmax(mean_val - se_val, scale_min),
                ymax = mean_val + se_val
              ),
              inherit.aes = FALSE,
              width = 0.2,
              linewidth = 0.4
            )
        } else {
          p <- p +
            ggplot2::geom_crossbar(
              data = summary_df,
              mapping = ggplot2::aes(
                x = .data[[x_axis_col]],
                y = mean_val,
                ymin = scale_min,
                ymax = mean_val,
                fill = .data[[x_axis_col]]
              ),
              inherit.aes = FALSE,
              alpha = 0.8,
              width = 0.7,
              color = "#333333",
              linewidth = 0.25,
              fatten = 0
            ) +
            ggplot2::geom_errorbar(
              data = summary_df,
              mapping = ggplot2::aes(
                x = .data[[x_axis_col]],
                ymin = pmax(mean_val - se_val, scale_min),
                ymax = mean_val + se_val
              ),
              inherit.aes = FALSE,
              width = 0.2,
              linewidth = 0.4
            )
        }
      } else if (plot_type == "boxplot") {
        p <- p +
          ggplot2::geom_boxplot(color = "black", outlier.shape = NA, alpha = 0.7, box.linewidth = 0.45)
      } else if (plot_type == "violin") {
        p <- p +
          ggplot2::geom_violin(color = NA, alpha = 0.65, trim = FALSE, scale = "width") +
          ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.35, box.linewidth = 0.45)
      }
      p <- p + ggplot2::geom_point(
        mapping = ggplot2::aes(
          fill = ggplot2::stage(start = .data[[x_axis_col]],
                                after_scale = colorspace::darken(fill, amount = 0.25))
        ),
        position = ggplot2::position_jitter(
          width = if (plot_type == "jitter") 0.18 else 0.1,
          height = if (plot_type == "barplot") 0 else NULL
        ),
        shape = 21, colour = "white", stroke = 0.25, alpha = 0.8, size = dot_size
      )

      if (isTRUE(paired_ready())) {
        line_df <- alpha_long %>%
          dplyr::filter(!is.na(SubjectID) & nzchar(as.character(SubjectID)))

        if (nrow(line_df) > 0) {
          if (is_secondary) {
            line_df <- line_df %>%
              dplyr::group_by(Alpha_Index, !!rlang::sym(primary_col), SubjectID) %>%
              dplyr::filter(dplyr::n_distinct(.data[[x_axis_col]]) >= 2) %>%
              dplyr::arrange(.data[[x_axis_col]], .by_group = TRUE) %>%
              dplyr::ungroup() %>%
              dplyr::mutate(LineGroup = interaction(Alpha_Index, .data[[primary_col]], SubjectID, drop = TRUE))
          } else {
            line_df <- line_df %>%
              dplyr::group_by(Alpha_Index, SubjectID) %>%
              dplyr::filter(dplyr::n_distinct(.data[[x_axis_col]]) >= 2) %>%
              dplyr::arrange(.data[[x_axis_col]], .by_group = TRUE) %>%
              dplyr::ungroup() %>%
              dplyr::mutate(LineGroup = interaction(Alpha_Index, SubjectID, drop = TRUE))
          }

          if (nrow(line_df) > 0) {
            p <- p + ggplot2::geom_line(
              data = line_df,
              mapping = ggplot2::aes(
                x = .data[[x_axis_col]],
                y = Value,
                group = LineGroup
              ),
              inherit.aes = FALSE,
              color = "#2F4F4F",
              linewidth = 0.35,
              alpha = 0.5
            )
          }
        }
      }
      
      if (is_secondary) {
        p <- p + ggplot2::facet_grid(
          stats::as.formula(paste("Alpha_Index ~", primary_col)),
          scales = "free", space = "free_x"
        )
      } else {
        p <- p + ggplot2::facet_wrap(~ Alpha_Index, scales = "free_y", ncol = 2)
      }
      
      if (isTRUE(input$show_p_val) && num_groups >= 2) {
        sig_as_marks <- isTRUE(input$show_sig_as_marks)
        facet_vars <- c("Alpha_Index", if (is_secondary) primary_col)
        annotation_df <- alpha_tests(list(
          data = alpha_long_all, facet_vars = facet_vars, x_axis = x_axis_col, groups = group_levels,
          method = paired_stat_method(), paired = isTRUE(paired_ready()), adjust = input$p_adjust_method
        ))
        if (!is.null(annotation_df)) {
          annotation_df <- annotation_df[annotation_df$Alpha_Index %in% selected_alpha_indices(), , drop = FALSE]
        }
        if (!is.null(annotation_df) && isTRUE(input$show_sig_only) &&
              !(isTRUE(paired_ready()) && identical(paired_stat_method(), "friedman.test"))) {
          annotation_df <- annotation_df[annotation_df$p.adj < 0.05, , drop = FALSE]
        }
        if (!is.null(annotation_df) && nrow(annotation_df) > 0L) {
          # Measure the data layers before adding annotations that expand the y-axis.
          built <- ggplot2::ggplot_build(p)
          panels <- built$layout$layout
          annotation_df$y.position <- NA_real_
          base_gap <- if (sig_as_marks) 0.08 else 0.12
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
            y_span <- diff(y_range)
            annotation_df$y.position[in_panel] <- panel_top +
              y_span * (base_gap + step_gap * (seq_len(sum(in_panel)) - 1L))
          }
          if (input$stat_method == "kruskal.test") {
            p <- p + ggplot2::geom_text(
              data = annotation_df,
              ggplot2::aes(
                x = 1,
                y = y.position,
                label = p.format
              ),
              inherit.aes = FALSE,
              parse = TRUE,
              size = max(2, base_size / 3.2),
              hjust = 0,
              vjust = 0,
              fontface = "plain"
            )
          } else {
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
              vjust = if (sig_as_marks) 0.50 else -0.15,
              inherit.aes = FALSE
            )
          }
        }
      }
      p <- p + ggplot2::theme(
        legend.position = "none",
        strip.background = ggplot2::element_rect(fill = "grey85", color = "grey20")
      )
      list(plot = p, labels = group_levels, label_size = plot_axis_label_size(base_size, 14),
           positions = n_positions, inset = 80 + 8 * (n_panels - 1L))
    })

    alpha_axis_metrics <- reactive({
      base <- alpha_plot_base()
      if (length(base$labels) < 2L || base$positions < 2L) return(NULL)
      list(width = plot_label_width_px(base$labels, base$label_size, dpi = 72),
           height = base$label_size, positions = base$positions, inset = base$inset)
    })

    alpha_label_angle <- plot_label_angle_control(input, session, alpha_plot_base, function() {
      plot_guide_angle(alpha_axis_metrics, function() input$plot_width)
    })

    alpha_plot_reactive <- reactive({
      base <- alpha_plot_base()
      angle <- alpha_label_angle()
      if (angle == 0) return(base$plot)
      base$plot + ggplot2::guides(x = ggplot2::guide_axis(angle = angle))
    })


    register_plot_area_size("alpha_plot_stage", function() {
      list(width = input$plot_width, height = input$plot_height)
    })
    output$alpha_plot_ui <- fixed_size_plot_ui("alpha_plot_out", 500, 700)

    output$alpha_plot_out <- renderPlot({
      validate_taxa_plot_data(ps_obj(), "alpha diversity plot")
      alpha_plot_reactive()
    },
    height = function() { 
      input$plot_height 
    },
    width = function() { 
      input$plot_width 
    })
    
    output$download_alpha_plot <- downloadHandler(
      filename = function() { 
        paste0("alpha_plot_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png") 
      },
      content = function(file) {
        ggplot2::ggsave(file, plot = alpha_plot_reactive(), device = "png", 
                        width = input$plot_width / 72, height = input$plot_height / 72, dpi = 300)
      }
    )
    
    output$download_alpha_data <- downloadHandler(
      filename = function() { 
        paste0("alpha_data_", tolower(tax_level()), "_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        utils::write.table(select_alpha_indices(alpha_long_reactive()), file,
                           sep = "\t", row.names = FALSE, quote = FALSE)
      }
    )

    output$alpha_legend_box <- renderUI({
      req_plot_legend_tab(session, tab)
      tags$div(
        tags$div(
          class = "app-legend-text",
          alpha_figure_legend()
        )
      )
    })
    outputOptions(output, "alpha_legend_box", suspendWhenHidden = FALSE, priority = -10)

    alpha_figure_legend <- function() {
      req(input$alpha_methods, input$plot_type)
      selected_indices <- input$alpha_methods
      if (is.null(selected_indices) || length(selected_indices) == 0) {
        selected_indices <- if (shotgun) all_alpha_methods else c("Chao1", "Shannon")
      }
      meta_data <- tryCatch(
        as(phyloseq::sample_data(ps_obj()), "data.frame"),
        error = function(e) NULL
      )
      primary_col <- if (!is.null(meta_data)) resolve_meta_colname(input$group_var, colnames(meta_data)) else NULL
      secondary_col <- if (!is.null(meta_data)) resolve_meta_colname(input$secondary_group_var, colnames(meta_data)) else NULL
      is_secondary <- !is.null(secondary_col) && secondary_col != "none" && !is.null(meta_data) && secondary_col %in% colnames(meta_data)
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      n_groups <- if (!is.null(meta_data) && !is.null(x_axis_col) && x_axis_col %in% colnames(meta_data)) {
        length(unique(stats::na.omit(meta_data[[x_axis_col]])))
      } else {
        0
      }
      stat_method_label <- switch(
        paired_stat_method(),
        "t.test" = if (isTRUE(input$enable_within_subject_pairing)) "paired t-test" else "t-test",
        "wilcox.test" = if (isTRUE(input$enable_within_subject_pairing)) "paired Wilcoxon signed-rank test" else "Wilcoxon rank-sum test",
        "friedman.test" = "Friedman test",
        "kruskal.test" = "Kruskal-Wallis test",
        if (isTRUE(input$enable_within_subject_pairing)) "paired Wilcoxon signed-rank test" else "Wilcoxon rank-sum test"
      )
      p_adjust_label <- switch(
        input$p_adjust_method,
        "holm" = "Holm",
        "BH" = "Benjamini-Hochberg (BH)",
        "bonferroni" = "Bonferroni",
        "none" = "no multiple-testing correction",
        "BH"
      )
      pairing_sentence <- if (isTRUE(input$enable_within_subject_pairing) && isTRUE(paired_ready()) && !is.null(input$subject_id_var) && nzchar(input$subject_id_var)) {
        paste0(" Within-subject pairing is applied using ", input$subject_id_var, " as the subject identifier.")
      } else if (isTRUE(input$enable_within_subject_pairing)) {
        paste0(" Within-subject pairing is enabled, but pairing is not ready: ", paired_ready_reason())
      } else {
        ""
      }
      sig_sentence <- if (identical(paired_stat_method(), "friedman.test")) {
        " Overall group significance is annotated using the Friedman test for repeated measures."
      } else if (identical(input$stat_method, "kruskal.test")) {
        " Overall group significance is annotated using the Kruskal-Wallis test."
      } else if (n_groups >= 3) {
        paste0(
          " Pairwise significance is annotated above each comparison using ",
          stat_method_label,
          " with ",
          p_adjust_label,
          ".",
          pairing_sentence
        )
      } else if (n_groups == 2) {
        paste0(
          " Pairwise significance is annotated using ",
          stat_method_label,
          " (single comparison).",
          pairing_sentence
        )
      } else {
        ""
      }
      index_label <- paste(selected_indices, collapse = ", ")
      plot_type_label <- if (identical(input$plot_type, "barplot")) {
        "bar plots summarize group means with standard error bars (SE)"
      } else if (identical(input$plot_type, "violin")) {
        "violin plots show distribution shape with an inset box plot and overlaid sample points"
      } else if (identical(input$plot_type, "jitter")) {
        "jitter plots show individual sample values with slight horizontal displacement"
      } else {
        "box plots summarize group distributions with overlaid sample points"
      }
      rarefaction_sentence <- if (shotgun) {
        paste("Diversity was calculated from classified taxonomic proportions at the",
              tax_level(), "level without rarefaction. Observed counts taxa with positive abundance.")
      } else {
        depth <- rarefaction_size()
        raw_depth <- rarefaction_size_raw()
        paste0("Samples were rarefied to ", scales::comma(depth), " reads per sample.",
               if (raw_depth > depth) paste0(" The minimum sample depth before applying the cap was ",
                                             scales::comma(raw_depth), " reads."))
      }
      tags$div(
        tags$div(
          class = "app-legend-title",
          "Alpha diversity comparison plot"
        ),
        tags$div(
          paste0(
            "This figure shows alpha diversity indices ",
            index_label,
            " across groups; ",
            plot_type_label,
            ".",
            if (isTRUE(input$show_p_val)) sig_sentence else "",
            if (isTRUE(input$show_p_val) && isTRUE(input$show_sig_as_marks) &&
                  n_groups >= 2 && !identical(input$stat_method, "kruskal.test")) {
              " When shown, *, **, and *** mark p-values below 0.05, 0.01, and 0.001, respectively. The label ns indicates that the comparison did not meet the 0.05 threshold."
            } else if (isTRUE(input$show_p_val) && n_groups >= 2) {
              " Numeric p-values use scientific notation with three significant digits for nonzero values."
            } else {
              ""
            }
          )
        ),
        tags$p(style = "margin: 6px 0 0;", rarefaction_sentence)
      )
    }
  })
}
