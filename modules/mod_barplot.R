barplot_cluster_samples <- function(request) {
  groups <- request$groups
  labels <- names(groups)
  panels <- lapply(seq_along(groups), function(i) {
    ids <- sort(groups[[i]])
    abundance <- t(request$abundance[, ids, drop = FALSE])
    totals <- rowSums(abundance)
    populated <- ids[totals > 0]
    tree <- if (length(populated) > 1L) {
      relative <- abundance[populated, , drop = FALSE] / totals[populated]
      stats::hclust(vegan::vegdist(relative, method = "bray"), method = "average")
    }
    if (!is.null(tree)) populated <- tree$labels[tree$order]
    ordered <- c(populated, ids[totals == 0])
    leaf_x <- setNames(seq_along(ordered), ordered)
    segments <- data.frame(x = numeric(), xend = numeric(), height = numeric(),
                           yend = numeric(), group = character())
    if (!is.null(tree)) {
      centers <- numeric(length(tree$height))
      branches <- lapply(seq_along(tree$height), function(j) {
        children <- tree$merge[j, ]
        x <- vapply(children, function(child) {
          if (child < 0L) leaf_x[[tree$labels[-child]]] else centers[child]
        }, numeric(1))
        y <- vapply(children, function(child) if (child < 0L) 0 else tree$height[child], numeric(1))
        height <- tree$height[j]
        centers[j] <<- mean(x)
        data.frame(x = c(x, x[1L]), xend = c(x, x[2L]),
                   height = c(y, height), yend = height, group = labels[i])
      })
      segments <- do.call(rbind, branches)
    }
    list(order = ordered, segments = segments)
  })
  list(order = unlist(lapply(panels, `[[`, "order"), use.names = FALSE),
       segments = do.call(rbind, lapply(panels, `[[`, "segments")))
}

## UI
mod_barplot_ui <- function(id, shotgun = FALSE, functional = FALSE) {
  ns <- NS(id)
  tax_ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species", "Strain")
  
  
  tagList(
    tags$style(HTML("
      .taxa-barplot-view { width: max-content; max-width: 100%; }
      .taxa-barplot-stage { display: flex; align-items: flex-start; gap: 12px; overflow-x: auto; }
      .taxa-barplot-taxon-legend { min-width: 220px; }
      .taxa-barplot-view:has(> .taxa-barplot-stage[data-auto-width] [data-taxa-ready]) { width: 100%; }
      .taxa-barplot-view:has(.taxa-plot-container:is(:empty, .shiny-output-error-taxa-plot-wait)),
      .taxa-barplot-view:has(.plotly.html-widget-output:not(.shiny-output-error, [data-taxa-ready])) {
        width: min(var(--taxa-plot-loading-width), 100%);
      }
      .taxa-barplot-stage:not(:has(.shiny-output-error, [data-taxa-ready])) {
        min-height: var(--taxa-plot-loading-height);
      }
      .taxa-barplot-stage:not(:has(.shiny-output-error, [data-taxa-ready])) > .taxa-plot-loading {
        display: flex;
      }
      .taxa-barplot-stage > .taxa-plot-container { flex: 0 0 auto; }
      .taxa-barplot-stage > .taxa-plot-container:has(.plotly.html-widget-output) {
        position: relative;
        width: var(--taxa-barplot-width, max-content);
        overflow: clip;
      }
      .taxa-barplot-stage:has(> .taxa-plot-container.shiny-output-error-taxa-plot-wait) {
        display: block;
      }
      .taxa-barplot-stage > .taxa-plot-container.shiny-output-error-taxa-plot-wait {
        width: 100%;
      }
      .taxa-barplot-stage:has(> .taxa-plot-container:is(:empty, .shiny-output-error)) > .taxa-barplot-taxon-legend,
      .taxa-barplot-stage:has(> .shiny-output-error) > .taxa-plot-loading {
        display: none;
      }
      .taxa-barplot-stage:has([data-plot-refresh-visible]) .plot-status[data-plot-status=loading] {
        display: none;
      }
      [data-shiny-busy-spinners] .taxa-barplot-stage .recalculating::after { content: none; }
    ")),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("chart-bar"), if (functional) "Functional Bar Plot" else "Taxa Bar Plot"),
        hr(),
        
        profile_group_selectors(ns, "group_var", "Primary Variable",
                                "secondary_var", "Secondary Variable"),

        uiOutput(ns("shared_sort_notice")),
        conditionalPanel(
          condition = paste0("input['", ns("plot_mode"), "'] == 'Sample'"),

          selectInput(ns("sort_method"), "Primary Sort",
                      choices = c(
                        setNames("taxa_top1", if (functional) "Top Feature Abundance" else "Top Taxa Abundance"),
                        "Sample Name" = "sample_name",
                        "Metadata Variable" = "metadata_var",
                        "Hierarchical Clustering" = "hierarchical"
                      ),
                      selected = "taxa_top1"),

          conditionalPanel(
            condition = paste0("input['", ns("sort_method"), "'] == 'metadata_var'"),
            hr(),
            uiOutput(ns("sort_by_metadata_ui")),
            selectInput(ns("secondary_sort"), "Secondary Sort",
                        choices = c(
                          "None" = "none",
                          setNames("taxa_top1", if (functional) "Top Feature Abundance" else "Top Taxa Abundance"),
                          "Sample Name" = "sample_name_asc"
                        ),
                        selected = "taxa_top1")
          )
        ),
        hr(),
        h4(icon("sliders"), "Module Settings"),
        selectInput(ns("plot_mode"), "Plot Display Mode",
                    choices = c("Sample Level" = "Sample",
                                "Group Mean" = "Group_Mean"),
                    selected = "Sample"),        
        
        conditionalPanel(
          condition = paste0("input['", ns("plot_mode"), "'] == 'Sample'"),
          selectInput(ns("group_display"), "Group Display",
                      choices = c("Facets" = "facets", "Group Color Bars" = "color_bars"),
                      selected = "facets")
        ),

        if (!functional) selectInput(ns("tax_level"), "Taxonomic Level",
                    choices = if (shotgun) NULL else tax_ranks,
                    selected = "Genus"),        
        selectInput(ns("taxa_display_mode"), if (functional) "Feature Display Mode" else "Taxa Display Mode",
                    choices = c(
                      setNames("top_n", if (functional) "Top N Features" else "Top N Taxa"),
                      "Abundance Threshold" = "abundance_threshold"
                    ),
                    selected = "top_n"),
        conditionalPanel(
          condition = paste0("input['", ns("taxa_display_mode"), "'] == 'top_n'"),
          numericInput(ns("top_n_taxa"), if (functional) "Number of Features" else "Taxa Numbers to Display",
                       value = 15, min = 1, max = 50, step = 1),
          radioButtons(ns("top_n_basis"), if (functional) "Select Top Features from" else "Select Top Taxa from",
                       choices = c("All selected samples" = "overall", "Each group" = "each_group"),
                       selected = "overall")
        ),
        conditionalPanel(
          condition = paste0("input['", ns("taxa_display_mode"), "'] == 'abundance_threshold'"),
          numericInput(ns("min_taxa_abundance_pct"), "Abundance Threshold (%)",
                       value = 1, min = 0, max = 100, step = 0.1),
          radioButtons(ns("abundance_threshold_basis"), "Threshold Applied to",
                       choices = c("Mean across selected samples" = "mean",
                                   "Mean in at least one group" = "any_group"),
                       selected = "mean")
        ),
        if (!functional) selectInput(ns("name_display_mode"), "Taxa Rank to Display",
                    choices = c("Full Hierarchy" = "full",
                                "Current Rank" = "current"),
                    selected = "current"),
        hr(),
        h4(icon("sliders"), "Display Options"),
        automatic_plot_size_inputs(
          ns,
          numericInput(ns("plot_width"), "Plot Width (px)",
                       value = 1000, min = 200, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)",
                       value = 400, min = 300, step = 50)
        ),
        display_options_end(
          keep_input_spacing = TRUE,
          display_options_grid(
            numericInput(ns("base_size"), "Base Font Size",
                         value = 10, min = 6, max = 30, step = 1),
            selectInput(ns("color_palette"), "Color Palette", taxa_plot_palettes, selected = "Paired")
          )
        ),
        h5(icon("download"), "Download"),
        tags$div(
          style = "display: flex; gap: 4px; align-items: center; flex-wrap: nowrap;",
          downloadButton(
            ns("download_barplot"),
            "Plot (PNG)",
            class = "app-download-pair"
          ),
          downloadButton(
            ns("download_barplot_matrix"),
            "Matrix (TSV)",
            class = "app-download-pair"
          )
        ),
        if (!shotgun) taxa_full_matrix_ui(ns)
      ),
      mainPanel(
        width = 10,
        h4(profile_plot_spec("bar", shotgun, functional)$title),
        if (shotgun) uiOutput(ns("shotgun_info")),
        div(
          id = ns("barplot_view"),
          class = "taxa-barplot-view",
          uiOutput(ns("barplot_title")),
          div(
            class = "taxa-plot-stage taxa-barplot-stage",
            tabindex = "0", role = "region", "aria-label" = "Bar plot and legend",
            uiOutput(ns("barplot_container"), class = "taxa-plot-container"),
            div(
              id = ns("barplot_taxa_legend"),
              class = "taxa-barplot-taxon-legend",
              style = "flex: 0 0 auto; align-self: center; margin: 4px 0; white-space: nowrap;"
            ),
            taxa_plot_loading(if (functional) "functional bar plot" else "taxa bar plot")
          )
        ),
        plot_legend_output(ns, "barplot_legend_box", c("barplot_out"), class = "taxa-plot-details")
      )
    )
  )
}

## Server
mod_barplot_server <- function(id, ps_obj, meta_cols, plot_order = function() NULL,
                               active = function() TRUE, shotgun = FALSE, functional = FALSE) {
  moduleServer(id, function(input, output, session) {
    plot_tab <- profile_plot_spec("bar", shotgun, functional)$tab
    if (shotgun) ps_obj <- shotgun_plot_input(ps_obj, input, output, session, "tax_level", functional)
    bar_level <- reactive(if (functional) functional_feature_name(ps_obj()) else input$tax_level)
    label_mode <- reactive(if (functional) "current" else input$name_display_mode)
    supported_taxonomic_ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species", "Strain")
    output$shared_sort_notice <- renderUI({
      samples <- plot_order()$samples
      active <- identical(input$plot_mode, "Sample") && length(samples) > 0L
      if (active) helpText("Sample order is set in Preprocessing.")
    })
    ps_barplot <- if (!shotgun) queued_analysis("Taxa Bar Plot / Rarefaction", function() {
      require_analysis_queue_tab(session, "Taxa Bar Plot")
      req(ps_obj())
    }, function(ps) {
      if (is.null(ps) || phyloseq::nsamples(ps) == 0L) {
        return(ps)
      }
      sample_depths <- phyloseq::sample_sums(ps)
      rarefaction_depth <- 2000L
      validate(need(all(sample_depths > 0), "Deselect samples with zero reads in Preprocessing."))
      counts <- as(phyloseq::otu_table(ps), "matrix")
      if (!phyloseq::taxa_are_rows(ps)) counts <- t(counts)
      sample_depths <- sample_depths[colnames(counts)]

      deep_samples <- which(sample_depths > rarefaction_depth)
      if (length(deep_samples) > 0L) {
        if (nrow(counts) == 1L) {
          counts[1L, deep_samples] <- rarefaction_depth
        } else {
          # vegan expects samples in rows and draws without replacement.
          rarefied <- withr::with_seed(
            42,
            vegan::rrarefy(t(counts[, deep_samples, drop = FALSE]), rarefaction_depth)
          )
          counts[, deep_samples] <- t(rarefied)
        }
      }
      phyloseq::otu_table(ps) <- phyloseq::otu_table(counts, taxa_are_rows = TRUE)
      phyloseq::prune_taxa(phyloseq::taxa_sums(ps) > 0, ps)
    }, report_errors = TRUE)

    if (!shotgun) observeEvent(ps_obj(), {
      ps <- ps_obj()
      available_ranks <- tryCatch(phyloseq::rank_names(ps), error = function(e) character(0))
      rank_choices <- supported_taxonomic_ranks[supported_taxonomic_ranks %in% available_ranks]
      current_rank <- isolate(input$tax_level)
      selected_rank <- if (!is.null(current_rank) && current_rank %in% rank_choices) {
        current_rank
      } else if ("Genus" %in% rank_choices) {
        "Genus"
      } else if (length(rank_choices) > 0) {
        tail(rank_choices, 1)
      } else {
        NULL
      }
      updateSelectInput(session, "tax_level", choices = rank_choices, selected = selected_rank)
    }, ignoreInit = FALSE)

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

    max_auto_width <- 1200
    auto_plot_width <- function(n_bars) {
      n_bars <- max(1, as.numeric(n_bars))
      per_bar_px <- min(26, max(6, 89.44 / sqrt(n_bars)))
      ceiling(min(max(300, 220 + n_bars * per_bar_px), max_auto_width))
    }

    apply_disambiguated_taxrank <- function(ps, tax_level) {
      if (is.null(ps) || is.null(tax_level) || !nzchar(tax_level)) {
        return(ps)
      }
      tt_obj <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
      if (is.null(tt_obj)) {
        return(ps)
      }
      tt <- as.data.frame(tt_obj, stringsAsFactors = FALSE)
      tax_cols <- colnames(tt)
      if (!tax_level %in% tax_cols) {
        return(ps)
      }

      target_raw <- as.character(tt[[tax_level]])
      target_norm <- tolower(trimws(target_raw))
      target_norm <- gsub("^[a-z]__", "", target_norm)
      idx_placeholder <- !is.na(target_norm) & grepl("(uncultured|unassigned)", target_norm)
      if (!any(idx_placeholder)) {
        return(ps)
      }

      tax_ranks <- phyloseq::rank_names(ps)
      rank_pos <- match(tax_level, tax_ranks)
      parent_candidates <- character(0)
      if (!is.na(rank_pos) && rank_pos > 1) {
        parent_candidates <- rev(tax_ranks[seq_len(rank_pos - 1)])
        parent_candidates <- parent_candidates[parent_candidates %in% tax_cols]
      }

      parent_val <- rep("UnclassifiedParent", nrow(tt))
      if (length(parent_candidates) > 0) {
        for (parent_rank in parent_candidates) {
          candidate_val <- as.character(tt[[parent_rank]])
          candidate_norm <- tolower(trimws(candidate_val))
          candidate_norm <- gsub("^[a-z]__", "", candidate_norm)
          candidate_is_placeholder <- is.na(candidate_norm) | !nzchar(candidate_norm) | grepl("(uncultured|unassigned)", candidate_norm)
          use_idx <- idx_placeholder & parent_val == "UnclassifiedParent" & !candidate_is_placeholder
          parent_val[use_idx] <- candidate_val[use_idx]
        }
      }

      tt[[tax_level]][idx_placeholder] <- parent_val[idx_placeholder]
      phyloseq::tax_table(ps) <- phyloseq::tax_table(as.matrix(tt))
      ps
    }
    
    register_profile_group_selectors(
      input, output, session, meta_cols, "group_var", "secondary_var",
      primary_extra = c("None" = "__no_facet__"), secondary_none = c("None" = "None")
    )
    
    group_var <- reactive({
      req(input$group_var)
      if (identical(input$group_var, "__no_facet__")) return(NULL)
      resolve_meta_colname(input$group_var, meta_cols())
    })
    
    secondary_var <- reactive({
      req(input$secondary_var)
      if (input$secondary_var == "None") {
        return(NULL)
      } else {
        return(resolve_meta_colname(input$secondary_var, meta_cols()))
      }
    })

    sort_metadata_var_resolved <- reactive({
      req(input$sort_metadata_var)
      resolve_meta_colname(input$sort_metadata_var, meta_cols())
    })
    
    output$sort_by_metadata_ui <- renderUI({
      req(meta_cols(), input$group_var)
      selectInput(session$ns("sort_metadata_var"), "Metadata Variable for Primary Sort",
                  choices = meta_cols(),
                  selected = group_var())
    })
    
    build_disambiguated_rank_labels <- function(df_taxa, current_rank, rank_order) { # nolint: object_length_linter.
      if (!current_rank %in% colnames(df_taxa)) {
        return(rep("Unassigned", nrow(df_taxa)))
      }
      rank_prefix_map <- c(
        Kingdom = "k__",
        Phylum = "p__",
        Class = "c__",
        Order = "o__",
        Family = "f__",
        Genus = "g__",
        Species = "s__",
        Strain = "t__"
      )
      get_rank_unassigned_label <- function(rank_name) {
        prefix <- rank_prefix_map[[rank_name]]
        if (is.null(prefix) || !nzchar(prefix)) {
          prefix <- paste0(substr(tolower(rank_name), 1, 1), "__")
        }
        paste0(prefix, "Unassigned")
      }

      is_unassigned_val <- function(x) {
        x <- as.character(x)
        x_trim <- trimws(x)
        is.na(x_trim) | !nzchar(x_trim) | grepl("unassigned|uncultured", x_trim, ignore.case = TRUE)
      }

      base_label <- as.character(df_taxa[[current_rank]])
      out <- base_label

      # For unassigned values at current rank, keep only the nearest parent rank label.
      parent_ranks <- rank_order[rank_order %in% colnames(df_taxa)]
      current_idx <- match(current_rank, parent_ranks)
      if (!is.na(current_idx) && current_idx > 1) {
        parent_ranks_above <- parent_ranks[seq_len(current_idx - 1)]
        is_unassigned_idx <- is_unassigned_val(base_label)
        if (any(is_unassigned_idx) && length(parent_ranks_above) > 0) {
          parent_vals <- rep("UnclassifiedParent", nrow(df_taxa))
          for (parent_rank in rev(parent_ranks_above)) {
            candidate_vals <- as.character(df_taxa[[parent_rank]])
            candidate_placeholder_idx <- is_unassigned_val(candidate_vals)
            use_idx <- is_unassigned_idx & parent_vals == "UnclassifiedParent" & !candidate_placeholder_idx
            parent_vals[use_idx] <- candidate_vals[use_idx]
          }
          out[is_unassigned_idx] <- parent_vals[is_unassigned_idx]
        }
      }

      # Remove "__Unassigned" placeholders for display
      out <- gsub("__Unassigned", "", out, fixed = TRUE)
      out[is.na(out) | !nzchar(out)] <- get_rank_unassigned_label(current_rank)

      # Handle duplicates with parent rank disambiguation
      parent_ranks <- rank_order[rank_order %in% colnames(df_taxa)]
      current_idx <- match(current_rank, parent_ranks)
      if (!is.na(current_idx) && current_idx > 1) {
        parent_ranks <- parent_ranks[seq_len(current_idx - 1)]
      } else {
        parent_ranks <- character(0)
      }

      # Default label scope: include parent ranks only up to Family (not broader than Order/Class/Phylum).
      if ("Family" %in% parent_ranks) {
        fam_idx <- match("Family", parent_ranks)
        parent_ranks <- parent_ranks[fam_idx:length(parent_ranks)]
      }

      dup_vals <- unique(out[duplicated(out) | duplicated(out, fromLast = TRUE)])
      if (length(dup_vals) > 0 && length(parent_ranks) > 0) {
        for (val in dup_vals) {
          idx <- which(out == val)
          sub_df <- df_taxa[idx, , drop = FALSE]
          suffix <- rep("", length(idx))

          for (r in rev(parent_ranks)) {
            rv <- as.character(sub_df[[r]])
            rv[is.na(rv) | !nzchar(rv)] <- get_rank_unassigned_label(r)
            if (length(unique(rv)) > 1) {
              suffix <- ifelse(nzchar(suffix), paste0(rv, ";", suffix), rv)
            }
          }

          if (any(nzchar(suffix))) {
            out[idx] <- paste0(val, " [", suffix, "]")
          }
        }
      }
      out
    }

    resolve_taxa_selection <- function(abundance, display_mode, top_n_taxa, min_taxa_abundance_pct,
                                       threshold_basis, top_n_basis, sample_data, group_columns) {
      totals <- rowSums(abundance)
      taxa_ids <- names(sort(totals, decreasing = TRUE))
      if (is.null(taxa_ids) || length(taxa_ids) == 0) {
        return(character(0))
      }

      display_mode <- if (is.null(display_mode)) "top_n" else display_mode
      by_group <- if (identical(display_mode, "abundance_threshold")) {
        identical(threshold_basis, "any_group")
      } else {
        identical(top_n_basis, "each_group")
      }
      if (by_group) {
        groups <- sample_data %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(group_columns))) %>%
          dplyr::group_rows()
        group_means <- lapply(groups, function(indices) {
          means <- rowMeans(abundance[, indices, drop = FALSE])
          means[order(names(means), method = "radix")]
        })
      }
      if (identical(display_mode, "abundance_threshold")) {
        threshold <- suppressWarnings(as.numeric(min_taxa_abundance_pct))
        if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0) {
          threshold <- 0
        }
        threshold <- threshold / 100
        selected_ids <- if (by_group) {
          unique(unlist(lapply(group_means, function(means) names(means)[means >= threshold])))
        } else {
          means <- totals / ncol(abundance)
          names(means)[means >= threshold]
        }
        if (length(selected_ids) == 0) {
          selected_ids <- taxa_ids[1]
        }
        return(selected_ids)
      }

      top_n <- suppressWarnings(as.integer(top_n_taxa))
      if (length(top_n) != 1L || !is.finite(top_n) || top_n < 1) {
        top_n <- 1L
      }
      if (by_group) {
        return(unique(unlist(lapply(group_means, function(means) {
          head(names(sort(means[!is.na(means) & means > 0], decreasing = TRUE)), top_n)
        }))))
      }
      taxa_ids[seq_len(min(top_n, length(taxa_ids)))]
    }

    barplot_rank_data <- if (shotgun) reactive({
      req(active())
      shotgun_bar_data(ps_obj())
    }) else queued_analysis("Taxa Bar Plot / Taxonomic aggregation", function() {
      list(ps = req(ps_barplot()), rank = req(input$tax_level))
    }, function(request) {
      current_rank <- request$rank
      ps_rel <- phyloseq::transform_sample_counts(request$ps, function(x) {
        total <- sum(x, na.rm = TRUE)
        if (!is.finite(total) || total <= 0) x else x / total
      })
      validate(
        need(
          current_rank %in% phyloseq::rank_names(ps_rel),
          paste0("Taxonomic rank '", current_rank, "' is not available in the loaded dataset.")
        )
      )
      ps_rel <- apply_disambiguated_taxrank(ps_rel, current_rank)
      ps_glom <- phyloseq::tax_glom(ps_rel, taxrank = current_rank)

      tax_df <- as.data.frame(phyloseq::tax_table(ps_glom))
      tax_ranks <- phyloseq::rank_names(ps_glom)
      rank_prefix_map <- c(
        Kingdom = "k__",
        Phylum = "p__",
        Class = "c__",
        Order = "o__",
        Family = "f__",
        Genus = "g__",
        Species = "s__",
        Strain = "t__"
      )
      tax_df$Full_Taxa_Name <- apply(tax_df, 1, function(taxa) {
        valid_ranks <- taxa[tax_ranks[tax_ranks %in% names(taxa)]]
        full_name_parts <- c()
        for (i in seq_along(valid_ranks)) {
          part <- valid_ranks[i]
          if (is.na(part) || part == "") {
            rk <- names(valid_ranks)[i]
            prefix <- rank_prefix_map[[rk]]
            if (is.null(prefix) || !nzchar(prefix)) {
              prefix <- paste0(substr(tolower(rk), 1, 1), "__")
            }
            part <- paste0(prefix, "Unassigned")
          }
          full_name_parts <- c(full_name_parts, part)
        }
        paste(full_name_parts, collapse = ";")
      })
      otu <- phyloseq::otu_table(ps_glom)
      abundance <- as(otu, "matrix")
      if (!phyloseq::taxa_are_rows(otu)) abundance <- t(abundance)
      metadata <- as(phyloseq::sample_data(ps_rel), "data.frame")
      list(abundance = abundance, taxonomy = tax_df, metadata = metadata, tax_ranks = tax_ranks)
    }, helpers = list(apply_disambiguated_taxrank = apply_disambiguated_taxrank),
    report_errors = TRUE)

    barplot_summary <- queued_analysis("Taxa Bar Plot / Abundance summary", function() {
      req(ps_obj(), input$group_var, bar_level(), label_mode(),
          input$plot_mode, input$taxa_display_mode)
      list(
        ranked = barplot_rank_data(), primary = group_var(), secondary = secondary_var(), order = plot_order(),
        settings = list(
          tax_level = bar_level(),
          plot_mode = input$plot_mode,
          taxa_display_mode = input$taxa_display_mode,
          min_taxa_abundance_pct = input$min_taxa_abundance_pct,
          group_var = input$group_var,
          name_display_mode = label_mode(),
          top_n_taxa = input$top_n_taxa,
          abundance_threshold_basis = input$abundance_threshold_basis,
          top_n_basis = input$top_n_basis
        )
      )
    }, function(request) {
      current_rank <- request$settings$tax_level
      primary_var <- request$primary
      secondary_var_val <- request$secondary
      plot_mode <- request$settings$plot_mode
      taxa_display_mode <- request$settings$taxa_display_mode
      min_taxa_abundance_pct <- request$settings$min_taxa_abundance_pct

      ranked <- request$ranked
      abundance <- ranked$abundance
      meta_df_base <- ranked$metadata[colnames(abundance), , drop = FALSE]
      tax_ranks <- ranked$tax_ranks
      primary_var <- resolve_meta_colname(primary_var, names(meta_df_base))
      secondary_var_val <- resolve_meta_colname(secondary_var_val, names(meta_df_base))
      has_primary <- !identical(request$settings$group_var, "__no_facet__")
      if (!has_primary) {
        primary_var <- tail(make.unique(c(names(meta_df_base), ".barplot_group")), 1L)
        meta_df_base[[primary_var]] <- "All samples"
      }

      if (is.null(primary_var) || !primary_var %in% names(meta_df_base)) {
        validate(need(FALSE, paste0("Primary grouping variable '", primary_var, "' was not found in sample data.")))
      }
      order_config <- request$order
      if (!is.null(secondary_var_val) && !secondary_var_val %in% names(meta_df_base)) {
        validate(need(FALSE, paste0("Secondary grouping variable '", secondary_var_val, "' was not found in sample data.")))
      }
      group_columns <- unique(c(primary_var, secondary_var_val))
      groups <- meta_df_base[, group_columns, drop = FALSE]
      for (column in group_columns) {
        groups[[column]] <- plot_order_factor(groups[[column]], column, order_config)
      }

      taxonomy <- ranked$taxonomy[rownames(abundance), , drop = FALSE]
      labels <- if (request$settings$name_display_mode == "full") {
        taxonomy$Full_Taxa_Name
      } else if (!is.null(ranked$labels)) {
        ranked$labels
      } else {
        build_disambiguated_rank_labels(
          df_taxa = taxonomy,
          current_rank = current_rank,
          rank_order = tax_ranks
        )
      }

      selected_otu_ids <- resolve_taxa_selection(
        abundance = abundance,
        display_mode = taxa_display_mode,
        top_n_taxa = request$settings$top_n_taxa,
        min_taxa_abundance_pct = min_taxa_abundance_pct,
        threshold_basis = request$settings$abundance_threshold_basis,
        top_n_basis = request$settings$top_n_basis,
        sample_data = groups,
        group_columns = group_columns
      )

      selected <- rownames(abundance) %in% selected_otu_ids
      display_matrix <- abundance[selected, , drop = FALSE]
      display_labels <- as.character(labels[selected])
      if (any(!selected)) {
        display_matrix <- rbind(display_matrix, colSums(abundance[!selected, , drop = FALSE], na.rm = TRUE))
        display_labels <- c(display_labels, "Others")
      }
      if (!is.null(ranked$unknown) && any(ranked$unknown > 0)) {
        display_matrix <- rbind(display_matrix, ranked$unknown)
        display_labels <- c(display_labels, "UNCLASSIFIED")
      }
      sample_indices <- rep(seq_len(ncol(display_matrix)), each = nrow(display_matrix))
      df_sample <- data.frame(
        Sample = colnames(display_matrix)[sample_indices],
        Taxa_Group = rep(display_labels, ncol(display_matrix)),
        Abundance = as.vector(display_matrix),
        stringsAsFactors = FALSE
      )
      for (column in group_columns) {
        df_sample[[column]] <- groups[[column]][sample_indices]
      }

      taxa_mean_abundance <- df_sample %>%
        dplyr::group_by(Taxa_Group) %>%
        dplyr::summarise(Mean_Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(desc(Mean_Abundance))

      ordered_taxa_levels <- taxa_mean_abundance$Taxa_Group
      if ("Others" %in% ordered_taxa_levels) {
        ordered_taxa_levels <- c(setdiff(ordered_taxa_levels, "Others"), "Others")
      }
      df_sample$Taxa_Group <- factor(df_sample$Taxa_Group, levels = ordered_taxa_levels)

      sample_metadata <- meta_df_base
      if (!is.null(secondary_var_val)) {
        meta_df_base[[primary_var]] <- plot_order_factor(meta_df_base[[primary_var]], primary_var, order_config)
        meta_df_base[[secondary_var_val]] <- plot_order_factor(meta_df_base[[secondary_var_val]], secondary_var_val, order_config)

        meta_df_tibble <- tibble::as_tibble(meta_df_base)
        if (has_primary) {
          unique_groups <- meta_df_tibble %>%
            dplyr::arrange(.data[[primary_var]], .data[[secondary_var_val]]) %>%
            dplyr::mutate(Combined_Group = paste(.data[[primary_var]], .data[[secondary_var_val]], sep = "_")) %>%
            dplyr::select(Combined_Group) %>%
            unique() %>%
            dplyr::pull(Combined_Group)

          df_sample$Combined_Group <- paste(df_sample[[primary_var]], df_sample[[secondary_var_val]], sep = "_")
          df_sample$Combined_Group <- factor(df_sample$Combined_Group, levels = unique_groups)
        } else {
          df_sample$Combined_Group <- df_sample[[secondary_var_val]]
        }
      } else {
        df_sample$Combined_Group <- df_sample[[primary_var]]
      }

      if (plot_mode == "Group_Mean") {
        df_sample_grouped <- df_sample %>%
          dplyr::group_by(Sample, Combined_Group, .data[[primary_var]], Taxa_Group) %>%
          dplyr::summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

        df_plot <- df_sample_grouped %>%
          dplyr::group_by(Combined_Group, .data[[primary_var]], Taxa_Group) %>%
          dplyr::summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop")
      } else {
        df_plot <- df_sample
      }

      list(
        df_plot = df_plot, metadata = sample_metadata, primary_var = primary_var,
        secondary_var = secondary_var_val, taxa_levels = ordered_taxa_levels, has_primary = has_primary
      )
    }, helpers = list(resolve_meta_colname = resolve_meta_colname,
                      build_disambiguated_rank_labels = build_disambiguated_rank_labels,
                      resolve_taxa_selection = resolve_taxa_selection),
    report_errors = TRUE)

    clustering_enabled <- reactive({
      identical(input$plot_mode, "Sample") && identical(input$sort_method, "hierarchical") &&
        !length(plot_order()$samples)
    })

    cluster_across_groups <- reactive(
      identical(input$group_display, "color_bars") && is.null(secondary_var())
    )

    barplot_clusters <- queued_analysis("Taxa Bar Plot / Hierarchical clustering", function() {
      req(clustering_enabled())
      data <- barplot_summary()
      samples <- unique(data$df_plot[, c("Sample", data$primary_var), drop = FALSE])
      groups <- if (cluster_across_groups()) {
        list(all = samples$Sample)
      } else {
        primary <- plot_order_factor(samples[[data$primary_var]], data$primary_var, plot_order())
        split(samples$Sample, addNA(droplevels(primary), ifany = TRUE))
      }
      list(abundance = barplot_rank_data()$abundance, groups = groups)
    }, barplot_cluster_samples, active = active)

    barplot_state <- reactive({
      tryCatch(
        {
          data <- barplot_summary()
          if (clustering_enabled()) data$clusters <- barplot_clusters()
          list(data = data, pending = FALSE)
        },
        `analysis-queue-pending` = function(e) list(pending = TRUE)
      )
    })

    observe({
      req(isTRUE(active()))
      pending <- tryCatch(barplot_state()$pending, error = function(e) FALSE)
      session$sendCustomMessage("analysis-queue-result-pending", list(
        id = session$ns("barplot_view"), pending = pending
      ))
    })

    barplot_data <- reactive({
      state <- barplot_state()
      req(!state$pending, cancelOutput = TRUE)
      state$data
    })

    req_barplot_ready <- function() {
      req(tryCatch(barplot_data(), error = function(e) NULL))
    }

    barplot_matrix_reactive <- reactive({
      data <- barplot_data()
      req(data)
      df_plot <- data$df_plot
      primary_var <- if (data$has_primary) data$primary_var
      secondary_var_val <- data$secondary_var
      export <- if (!is.null(secondary_var_val) && secondary_var_val %in% names(df_plot)) {
        df_plot %>%
          dplyr::select(any_of(c("Sample", "Combined_Group", primary_var, secondary_var_val, "Taxa_Group", "Abundance")))
      } else {
        df_plot %>%
          dplyr::select(any_of(c("Sample", "Combined_Group", primary_var, "Taxa_Group", "Abundance")))
      }
      if (functional) {
        export <- dplyr::rename(export, Pathway = Taxa_Group, Pathway_share_percent = Abundance)
        export$Pathway_share_percent <- 100 * export$Pathway_share_percent
        names(export)[names(export) == "Pathway"] <- bar_level()
        names(export)[names(export) == "Pathway_share_percent"] <- paste0(bar_level(), "_share_percent")
      }
      export
    })

    automatic_plot_width <- reactive({
      data <- barplot_data()
      req(data)
      df_plot <- data$df_plot
      x_var <- if (identical(input$plot_mode, "Group_Mean")) "Combined_Group" else "Sample"
      n_bars <- length(unique(as.character(df_plot[[x_var]])))
      auto_plot_width(n_bars)
    })

    size_overrides <- plot_size_overrides(
      input, session,
      reactive(list(ps_obj(), bar_level(), input$plot_mode, group_var(), secondary_var(),
                    input$taxa_display_mode, input$top_n_taxa, input$top_n_basis,
                    input$min_taxa_abundance_pct, input$abundance_threshold_basis)),
      function() {
        req(active())
        list(width = effective_plot_width(), height = effective_plot_height())
      }
    )
    effective_plot_width <- reactive(size_overrides()$width %||% automatic_plot_width())
    effective_plot_height <- reactive(size_overrides()$height %||% 400)
    
    build_barplot <- function(interactive = FALSE) {
      data <- barplot_data()
      req(data, input$color_palette, input$base_size)
      current_rank <- bar_level()
      primary_var <- data$primary_var
      secondary_var_val <- data$secondary_var
      ordered_taxa_levels <- data$taxa_levels
      df_plot <- data$df_plot
      order_config <- plot_order()
      plot_mode <- input$plot_mode
      base_size <- input$base_size
      subgroup_label_size <- base_size / 3.6
      subgroup_headroom <- 0
      subgroup_label_fraction <- 0.45
      group_columns <- unique(c(if (data$has_primary) primary_var, secondary_var_val))
      show_group_bars <- identical(plot_mode, "Sample") && length(group_columns) > 0L &&
        identical(input$group_display, "color_bars")
      fill_label <- if (label_mode() == "full") {
        paste(current_rank, "Taxa (Full Hierarchy)")
      } else {
        current_rank
      }
      if (plot_mode == "Group_Mean") {
        x_var <- "Combined_Group"
        x_label <- paste(primary_var, if (!is.null(secondary_var_val)) secondary_var_val else "")
        
        df_plot[[x_var]] <- factor(df_plot[[x_var]])
        
      } else {
        x_var <- "Sample"
        x_label <- ""
        subgroup_rect_df <- NULL
        subgroup_boundary_df <- NULL
        subgroup_label_df <- NULL
        
        if (length(order_config$samples)) {
          ordered_sample_levels <- plot_order_levels(
            sort(unique(as.character(df_plot$Sample))), order_config$samples
          )
        } else if (!is.null(data$clusters)) {
          ordered_sample_levels <- data$clusters$order
        } else {
          req(input$sort_method)
          sort_method <- input$sort_method
          ordered_sample_levels <- c()
          meta_df_base <- data$metadata
          if (!"Sample" %in% names(meta_df_base)) meta_df_base$Sample <- rownames(meta_df_base)

          required_vars <- c("Sample", primary_var)
          if (!is.null(secondary_var_val)) required_vars <- c(required_vars, secondary_var_val)

          if (sort_method == "metadata_var") {
            req(input$sort_metadata_var)
            sort_meta_var <- sort_metadata_var_resolved()
            if (sort_meta_var %in% names(meta_df_base)) {
              required_vars <- c(required_vars, sort_meta_var)
            } else {
              showNotification(paste0("Error: Metadata variable '", input$sort_metadata_var, "' not found in sample data."), type = "error")
              return(NULL)
            }
          }

          valid_vars <- required_vars[required_vars %in% names(meta_df_base)]
          meta_df_temp <- meta_df_base[, valid_vars, drop = FALSE]
          meta_df <- unique(meta_df_temp)
          meta_df <- tibble::as_tibble(meta_df)
          req(nrow(meta_df) > 0)
          for (variable in intersect(required_vars[-1L], names(order_config$groups))) {
            meta_df[[variable]] <- plot_order_factor(meta_df[[variable]], variable, order_config)
          }

          sort_args <- list(dplyr::sym(primary_var))
          if (!is.null(secondary_var_val)) {
            sort_args <- c(sort_args, dplyr::sym(secondary_var_val))
          }

          if (sort_method == "taxa_top1") {
            main_top_taxa_name <- as.character(ordered_taxa_levels[1])
            df_sort <- df_plot %>%
              dplyr::filter(Taxa_Group == main_top_taxa_name) %>%
              dplyr::group_by_at(c("Sample", primary_var, if (!is.null(secondary_var_val)) secondary_var_val)) %>%
              dplyr::summarise(Sort_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

            sort_args_taxa <- c(sort_args, dplyr::quo(dplyr::desc(!!dplyr::sym("Sort_Abundance"))), dplyr::sym("Sample"))
            df_sort_ordered <- df_sort %>% dplyr::arrange(!!!sort_args_taxa)
            ordered_sample_levels <- unique(df_sort_ordered$Sample)

          } else if (sort_method == "sample_name") {
            sort_args_name <- c(sort_args, dplyr::sym("Sample"))
            ordered_sample_levels <- meta_df %>% dplyr::arrange(!!!sort_args_name) %>% dplyr::pull(Sample)

          } else if (sort_method == "metadata_var") {
            req(input$secondary_sort)
            sort_meta_var <- sort_metadata_var_resolved()
            secondary_sort_crit <- input$secondary_sort
            meta_df_sortable <- meta_df

            if (secondary_sort_crit == "taxa_top1") {
              main_top_taxa_name <- as.character(ordered_taxa_levels[1])
              taxa_abun_data <- df_plot %>% dplyr::filter(Taxa_Group == main_top_taxa_name) %>% dplyr::group_by(Sample) %>% dplyr::summarise(Sort_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")
              meta_df_sortable <- meta_df_sortable %>% dplyr::left_join(taxa_abun_data, by = "Sample")
            }

            sort_args_meta <- c(sort_args, dplyr::sym(sort_meta_var))
            if (secondary_sort_crit == "taxa_top1") {
              sort_args_meta <- c(sort_args_meta, dplyr::quo(dplyr::desc(!!dplyr::sym("Sort_Abundance"))))
            } else if (secondary_sort_crit == "sample_name_asc") {
              sort_args_meta <- c(sort_args_meta, dplyr::sym("Sample"))
            }

            meta_df_sorted <- meta_df_sortable %>% dplyr::arrange(!!!sort_args_meta)
            ordered_sample_levels <- meta_df_sorted %>% dplyr::pull(Sample) %>% unique()

          } else {
            sort_args_fallback <- c(sort_args, dplyr::sym("Sample"))
            ordered_sample_levels <- meta_df %>% dplyr::arrange(!!!sort_args_fallback) %>% dplyr::pull(Sample)
          }

        }
        df_plot$Sample <- factor(df_plot$Sample, levels = ordered_sample_levels)

        if (!show_group_bars && !is.null(secondary_var_val) && secondary_var_val %in% names(df_plot)) {
          sample_group_df <- df_plot %>%
            dplyr::distinct(.data[[primary_var]], Sample, .data[[secondary_var_val]]) %>%
            dplyr::mutate(
              Sample = as.character(Sample),
              sample_rank_global = as.numeric(factor(Sample, levels = levels(df_plot$Sample)))
            ) %>%
            dplyr::group_by(.data[[primary_var]]) %>%
            dplyr::arrange(sample_rank_global, .by_group = TRUE) %>%
            dplyr::mutate(
              x_pos = dplyr::row_number(),
              subgroup_block = dplyr::consecutive_id(.data[[secondary_var_val]])
            ) %>%
            dplyr::ungroup()

          subgroup_blocks <- sample_group_df %>%
            dplyr::mutate(subgroup_label = as.character(.data[[secondary_var_val]])) %>%
            dplyr::group_by(.data[[primary_var]], subgroup_label, subgroup_block) %>%
            dplyr::summarise(
              xmin = min(x_pos) - 0.5,
              xmax = max(x_pos) + 0.5,
              .groups = "drop"
            ) %>%
            dplyr::group_by(.data[[primary_var]]) %>%
            dplyr::arrange(xmin, .by_group = TRUE) %>%
            dplyr::ungroup()

          subgroup_rect_df <- subgroup_blocks %>%
            dplyr::group_by(.data[[primary_var]]) %>%
            dplyr::mutate(block_order = dplyr::row_number()) %>%
            dplyr::filter(block_order %% 2 == 1) %>%
            dplyr::ungroup()

          subgroup_boundary_df <- subgroup_blocks %>%
            dplyr::group_by(.data[[primary_var]]) %>%
            dplyr::arrange(xmin, .by_group = TRUE) %>%
            dplyr::mutate(xintercept = xmax) %>%
            dplyr::filter(dplyr::row_number() < dplyr::n()) %>%
            dplyr::ungroup()

          label_height_px <- subgroup_label_size * 96 / 25.4
          label_band_px <- 1.4 * label_height_px + 6
          panel_height_px <- max(100, effective_plot_height() - 120)
          subgroup_headroom <- label_band_px / (panel_height_px - label_band_px)
          subgroup_label_df <- subgroup_blocks %>%
            dplyr::mutate(
              xmid = (xmin + xmax) / 2,
              y = 1 + subgroup_headroom * subgroup_label_fraction
            )
        }
      }
      
      taxa_colors <- taxa_plot_colors(ordered_taxa_levels, input$color_palette)
      missing_levels <- setdiff(ordered_taxa_levels, names(taxa_colors))
      if (length(missing_levels) > 0) {
        extra_colors <- rep("gray50", length(missing_levels))
        names(extra_colors) <- missing_levels
        taxa_colors <- c(taxa_colors, extra_colors)
      }
      
      fill_var <- "Taxa_Group"
      bar_mapping <- NULL
      tree_segments <- data$clusters$segments
      show_tree <- !is.null(tree_segments) && nrow(tree_segments) > 0L
      show_upper_annotations <- show_tree || show_group_bars
      if (show_tree || show_group_bars) {
        axis_samples <- unique(df_plot[, unique(c("Sample", primary_var, group_columns)), drop = FALSE])
        if (show_group_bars) {
          axis_order <- if (!is.null(data$clusters)) order(axis_samples$Sample) else
            order(axis_samples[[primary_var]], axis_samples$Sample)
          axis_samples <- axis_samples[axis_order, , drop = FALSE]
          sample_levels <- as.character(axis_samples$Sample)
          df_plot$Sample <- factor(df_plot$Sample, levels = sample_levels)
          axis_samples$Sample <- factor(axis_samples$Sample, levels = sample_levels)
        }
      }
      group_label_size <- base_size * 0.75
      group_strip_step <- 0.065
      if (show_group_bars && length(group_columns) > 1L) {
        panel_height <- max(100, effective_plot_height() - 120)
        group_strip_step <- max(group_strip_step, (group_label_size * 96 / 72 + 3) *
                                  (if (show_tree) 1.55 else 1.2) / panel_height)
      }
      if (show_tree) {
        if (show_group_bars && !cluster_across_groups()) {
          group_starts <- which(!duplicated(axis_samples[[primary_var]]))
          offsets <- group_starts[match(tree_segments$group,
                                        as.character(axis_samples[[primary_var]][group_starts]))] - 1L
          tree_segments$x <- tree_segments$x + offsets
          tree_segments$xend <- tree_segments$xend + offsets
        }
        tree_base <- 1 + subgroup_headroom + 0.04
        if (show_group_bars) tree_base <- tree_base + length(group_columns) * group_strip_step
        height_scale <- 0.25 / max(c(tree_segments$height, 0.25))
        tree_segments$y <- tree_base + tree_segments$height * height_scale
        tree_segments$yend <- tree_base + tree_segments$yend * height_scale
        tree_columns <- make.unique(c(primary_var, "x", "xend", "y", "yend"))
        tree_segments <- setNames(
          tree_segments[, c("group", "x", "xend", "y", "yend")],
          tree_columns
        )
      }

      group_keys <- NULL
      if (show_group_bars) {
        group_rows <- lapply(seq_along(group_columns), function(i) {
          variable <- group_columns[i]
          values <- axis_samples[[variable]]
          levels_in_plot <- levels(droplevels(factor(values)))
          labels <- c(levels_in_plot, if (anyNA(values)) "Missing")
          indices <- match(as.character(values), levels_in_plot)
          indices[is.na(indices)] <- length(labels)
          keys <- paste(i, seq_along(labels), sep = "-")
          colors <- c(group_plot_colors(length(levels_in_plot), c("dark2", "okabe_ito")[i]),
                      if (anyNA(values)) "#BDBDBD")
          runs <- rle(indices)
          ends <- cumsum(runs$lengths)
          ymin <- 1 + 0.035 + (length(group_columns) - i) * group_strip_step
          list(
            strips = data.frame(
              xmin = ends - runs$lengths + 0.5, xmax = ends + 0.5,
              ymin = ymin, ymax = ymin + 0.052, key = keys[runs$values],
              tooltip = paste0(htmltools::htmlEscape(variable), ": ",
                               htmltools::htmlEscape(labels[runs$values]))
            ),
            keys = data.frame(variable = variable, key = keys, label = labels, color = colors)
          )
        })
        group_strips <- do.call(rbind, lapply(group_rows, `[[`, "strips"))
        group_keys <- do.call(rbind, lapply(group_rows, `[[`, "keys"))
        group_centers <- vapply(group_rows, function(row) {
          (row$strips$ymin[1L] + row$strips$ymax[1L]) / 2
        }, numeric(1))
        label_gp <- grid::gpar(fontsize = group_label_size, fontface = "bold", col = "#333333")
        grDevices::pdf(NULL)
        label_width <- tryCatch({
          labels <- grid::textGrob(group_columns, gp = label_gp)
          grid::convertWidth(grid::grobWidth(labels), "pt", valueOnly = TRUE)
        }, finally = grDevices::dev.off())
      }

      if (interactive) {
        bar_columns <- unique(c(x_var, primary_var))
        df_plot <- df_plot %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(c(bar_columns, fill_var)))) %>%
          dplyr::summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(bar_columns))) %>%
          dplyr::mutate(Displayed_Abundance = if (.env$shotgun) Abundance else Abundance / sum(Abundance)) %>%
          dplyr::ungroup() %>%
          dplyr::filter(Abundance > 0)
        df_plot$Tooltip <- sprintf(
          if (functional) "%s: %s<br>Feature: %s<br>Feature share: %.2f%%" else "%s: %s<br>Taxon: %s<br>Relative abundance: %.2f%%",
          if (plot_mode == "Sample") "Sample" else "Group",
          htmltools::htmlEscape(as.character(df_plot[[x_var]])),
          htmltools::htmlEscape(as.character(df_plot[[fill_var]])),
          100 * df_plot$Displayed_Abundance
        )
        bar_mapping <- ggplot2::aes(text = Tooltip, group = Taxa_Group, key = Taxa_Group)
      }
      
      p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .data[[x_var]], y = Abundance, fill = .data[[fill_var]]))
      
      # Plotly uses text and key from the plot mapping, outside geom_bar's aesthetics.
      if (shotgun && interactive) {
        p <- p + bar_mapping
        bar_mapping <- NULL
      }
      if (show_tree || show_group_bars) {
        # Keep samples with no visible bars on the shared sample axis.
        p <- p + ggplot2::geom_blank(
          data = axis_samples, ggplot2::aes(x = Sample, y = 0), inherit.aes = FALSE
        )
      }

      if (!is.null(secondary_var_val) && identical(plot_mode, "Sample") && !is.null(subgroup_rect_df) && nrow(subgroup_rect_df) > 0) {
        p <- p + ggplot2::geom_rect(
          data = subgroup_rect_df,
          ggplot2::aes(xmin = xmin, xmax = xmax),
          ymin = -Inf,
          ymax = if (show_tree) 1 + subgroup_headroom else Inf,
          inherit.aes = FALSE,
          fill = "grey70",
          alpha = 0.10
        )
      }
      
      legend_key_size <- grid::unit(6, "pt")
      draw_bar_key <- function(data, params, size) {
        grid::grobTree(
          ggplot2::draw_key_rect(data, params, size),
          vp = grid::viewport(width = legend_key_size, height = legend_key_size)
        )
      }
      p <- p +
        ggplot2::geom_bar(
          mapping = bar_mapping, stat = "identity", position = if (shotgun) "stack" else "fill",
          width = 0.9,
          key_glyph = if (interactive) ggplot2::draw_key_rect else draw_bar_key
        ) +
        ggplot2::scale_fill_manual(values = taxa_colors) + 
        
        if (!show_group_bars && data$has_primary && (plot_mode == "Sample" || !is.null(secondary_var_val))) {
          ggplot2::facet_grid(
            cols = ggplot2::vars(.data[[primary_var]]),
            scales = "free_x",
            space = "free_x"
          )
        } else {
          NULL 
        }
      
      if (!is.null(secondary_var_val) && identical(plot_mode, "Sample") && !is.null(subgroup_boundary_df) && nrow(subgroup_boundary_df) > 0) {
        if (show_tree) {
          p <- p + ggplot2::geom_segment(
            data = subgroup_boundary_df,
            ggplot2::aes(x = xintercept, xend = xintercept),
            y = 0, yend = 1 + subgroup_headroom, inherit.aes = FALSE,
            linetype = "dotted", linewidth = 0.24, color = "grey30"
          )
        } else {
          p <- p + ggplot2::geom_vline(
            data = subgroup_boundary_df,
            ggplot2::aes(xintercept = xintercept),
            inherit.aes = FALSE,
            linetype = "dotted",
            linewidth = 0.24,
            color = "grey30"
          )
        }
      }

      if (!is.null(secondary_var_val) && identical(plot_mode, "Sample") && !is.null(subgroup_label_df) && nrow(subgroup_label_df) > 0) {
        p <- p + ggplot2::geom_text(
          data = subgroup_label_df,
          ggplot2::aes(x = xmid, y = y, label = subgroup_label),
          inherit.aes = FALSE,
          size = subgroup_label_size,
          fontface = "bold",
          color = "grey20",
          vjust = 0.5
        )
      }
      
      if (show_tree) {
        p <- p + ggplot2::geom_segment(
          data = tree_segments,
          ggplot2::aes(
            x = .data[[tree_columns[2L]]], xend = .data[[tree_columns[3L]]],
            y = .data[[tree_columns[4L]]], yend = .data[[tree_columns[5L]]]
          ),
          inherit.aes = FALSE, linewidth = 0.4, color = "#404040"
        )
      }

      if (show_group_bars) {
        strip_mapping <- ggplot2::aes(
          xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
          colour = key, fill = ggplot2::after_scale(colour)
        )
        if (interactive) strip_mapping$text <- ggplot2::aes(text = tooltip)$text
        p <- p +
          ggplot2::geom_rect(
            data = group_strips, mapping = strip_mapping, inherit.aes = FALSE, linewidth = 0
          ) +
          ggplot2::scale_colour_manual(
            name = "Groups", values = setNames(group_keys$color, group_keys$key),
            breaks = group_keys$key, labels = paste(group_keys$variable, group_keys$label, sep = ": "),
            guide = ggplot2::guide_legend(order = 2)
          ) +
          ggplot2::guides(fill = ggplot2::guide_legend(order = 1))
        attr(p, "group_keys") <- group_keys
        if (!interactive) {
          for (i in seq_along(group_columns)) {
            label <- grid::textGrob(group_columns[i], x = grid::unit(-4, "pt"),
                                    just = "right", gp = label_gp)
            p <- p + ggplot2::annotation_custom(label, ymin = group_centers[i], ymax = group_centers[i])
          }
        }
      }

      p <- p +
        ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 10) +
        (if (shotgun) ggplot2::expand_limits(y = c(0, 1))) +
        ggplot2::scale_y_continuous(
          breaks = if (show_tree || show_group_bars) seq(0, 1, by = 0.25) else ggplot2::waiver(),
          expand = if (subgroup_headroom > 0) {
            # Without a tree, the label sets the data maximum. Preserve the full band.
            top_fraction <- if (show_tree) 0.5 else 1 - subgroup_label_fraction
            ggplot2::expansion(add = c(0, subgroup_headroom * top_fraction))
          } else {
            ggplot2::expansion(mult = c(0, 0.03))
          }
        ) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5
          ),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          panel.border = if (show_upper_annotations) {
            ggplot2::element_blank()
          } else {
            ggplot2::element_rect(colour = "#595959", fill = NA, linewidth = 0.5)
          },
          strip.background = ggplot2::element_rect(colour = "#595959", fill = "grey85", linewidth = 0.5),
          strip.text = ggplot2::element_text(face = "bold"),
          panel.grid.major = ggplot2::element_line(color = "white", linewidth = 0.1),
          panel.grid.minor = ggplot2::element_line(color = "white", linewidth = 0.1),
          axis.title.x = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(6, 10, 4, 5.5)
        ) +
        ggplot2::labs(
          y = "Relative Abundance",
          fill = fill_label
        )
      if (interactive || identical(x_var, "Sample")) {
        p <- p + ggplot2::scale_x_discrete(
          labels = if (!shotgun && identical(x_var, "Sample")) sample_plot_labels(session) else ggplot2::waiver(),
          expand = if (interactive) ggplot2::expansion(add = 0.5) else ggplot2::waiver()
        )
      }
      if (!interactive) {
        p <- p + ggplot2::theme(
          legend.key.size = legend_key_size,
          legend.key.spacing.y = grid::unit(0, "pt"),
          legend.text = ggplot2::element_text(margin = ggplot2::margin(l = 3))
        )
        if (show_upper_annotations) {
          p <- p + ggplot2::annotate(
            "rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1,
            colour = "#595959", fill = NA, linewidth = 0.5
          )
        }
      }

      if (show_group_bars) {
        if (!interactive) {
          p <- p + ggplot2::theme(axis.title.y = ggplot2::element_text(
            margin = ggplot2::margin(r = max(5, label_width + 8 - base_size * 2))
          ))
        }
        attr(p, "group_labels") <- list(names = group_columns, centers = group_centers,
                                       size = group_label_size * 96 / 72, width = label_width * 96 / 72)
      }
      attr(p, "show_upper_annotations") <- show_upper_annotations
      return(p)
    }

    barplot_reactive <- reactive(build_barplot())
    barplot_title <- reactive(if (functional) paste(bar_level(), "composition") else paste0(req(input$tax_level), "-Level Microbial Community Composition"))

    output$barplot_title <- renderUI({
      req_barplot_ready()
      req(input$base_size)
      tags$h5(
        style = sprintf("font: bold %gpt sans-serif; margin: 4px 0 12px 6px; white-space: nowrap;", input$base_size + 3),
        barplot_title()
      )
    })

    output$barplot_container <- renderUI({
      if (shotgun) req(ps_obj()) else validate_taxa_plot_data(ps_obj(), "taxa bar plot")
      plotly::plotlyOutput(session$ns("barplot_out"), width = "auto", height = "auto")
    })

    barplot_widget <- function() {
      legend_fonts <- plot_legend_font_sizes(input$base_size)
      plot <- build_barplot(interactive = TRUE)
      plot_width <- effective_plot_width()
      group_labels <- attr(plot, "group_labels")
      if (!is.null(group_labels) && is.null(size_overrides()$width)) {
        plot_width <- min(max_auto_width, max(plot_width, ceiling(group_labels$width + 190)))
      }
      widget <- plotly::ggplotly(
        plot, tooltip = "text", dynamicTicks = FALSE,
        width = plot_width, height = effective_plot_height()
      )
      # Plotly may combine guide names when the plot has both taxa and group colors.
      widget$x$data <- lapply(widget$x$data, function(trace) {
        if (identical(trace$type, "bar") && length(trace$key)) {
          taxon <- as.character(trace$key[[1L]])
          trace$name <- taxon
          trace$legendgroup <- taxon
        }
        trace
      })
      layout <- plotly_free_x_domains(plotly_axis_title_spacing(widget$x$layout))
      if (!is.null(group_labels)) {
        extra <- max(0, ceiling(group_labels$width + 10 - input$base_size * 2))
        layout$margin$l <- layout$margin$l + extra
        layout$yaxis$title$standoff <- 11 + extra
        labels <- lapply(seq_along(group_labels$names), function(i) {
          list(xref = "paper", x = 0, xanchor = "right", xshift = -5,
               yref = "y", y = group_labels$centers[i], yanchor = "middle", showarrow = FALSE,
               text = paste0("<b>", htmltools::htmlEscape(group_labels$names[i]), "</b>"),
               font = list(size = group_labels$size, color = "#333333"))
        })
        layout$annotations <- c(layout$annotations, labels)
      }
      axis_names <- grep("^xaxis[0-9]*$", names(layout), value = TRUE)
      if (inherits(plot$facet, "FacetGrid") || identical(input$group_var, "__no_facet__")) {
        # ggplotly keeps the strip background but drops its border width.
        strip_indices <- which(vapply(layout$shapes, function(shape) {
          identical(shape$type, "rect") && identical(shape$xref, "paper") &&
            identical(shape$yref, "paper") && identical(shape$ysizemode, "pixel")
        }, logical(1)))
        for (i in strip_indices) {
          strip <- layout$shapes[[i]]
          layout$shapes[[i]]$line <- list(color = "#595959", width = 1)
          label_indices <- which(vapply(layout$annotations, function(annotation) {
            identical(annotation$xref, "paper") && identical(annotation$yref, "paper") &&
              !identical(annotation$annotationType, "axis") &&
              identical(annotation$yanchor, "bottom") &&
              isTRUE(all.equal(annotation$y, strip$yanchor)) &&
              isTRUE(all.equal(annotation$x, mean(c(strip$x0, strip$x1))))
          }, logical(1)))
          for (j in label_indices) {
            layout$annotations[[j]]$yanchor <- "middle"
            layout$annotations[[j]]$yshift <- mean(c(strip$y0, strip$y1))
            if (!startsWith(layout$annotations[[j]]$text, "<b>")) {
              layout$annotations[[j]]$text <- paste0("<b>", layout$annotations[[j]]$text, "</b>")
            }
          }
        }
      }
      group_borders <- lapply(axis_names, function(axis_name) {
        axis <- layout[[axis_name]]
        y_axis_name <- sub("^y", "yaxis", axis$anchor)
        y_domain <- layout[[y_axis_name]]$domain
        show_upper_annotations <- isTRUE(attr(plot, "show_upper_annotations"))
        list(
          type = "rect", xref = "paper",
          yref = if (show_upper_annotations) axis$anchor else "paper",
          x0 = axis$domain[1L], x1 = axis$domain[2L],
          y0 = if (show_upper_annotations) 0 else y_domain[1L],
          y1 = if (show_upper_annotations) 1 else y_domain[2L],
          line = list(color = "#595959", width = 1), layer = "above"
        )
      })
      layout$shapes <- c(layout$shapes, group_borders)
      layout$hovermode <- "closest"
      layout$showlegend <- FALSE
      layout$autosize <- FALSE
      if (input$plot_mode == "Sample" && !is.null(secondary_var())) {
        widget$x$data <- lapply(widget$x$data, function(trace) {
          if (identical(trace$mode, "text")) {
            plain <- !startsWith(trace$text, "<b>")
            trace$text[plain] <- paste0("<b>", trace$text[plain], "</b>")
          }
          trace
        })
      }
      font_family <- "sans-serif"
      layout$font$family <- font_family
      layout$hoverlabel$font$family <- font_family
      for (axis_name in grep("^[xy]axis[0-9]*$", names(layout), value = TRUE)) {
        layout[[axis_name]]$tickfont$family <- font_family
        layout[[axis_name]]$tickfont$size <- plot_axis_label_size(input$base_size, 10) * 96 / 72
        layout[[axis_name]]$tickfont$color <- "black"
      }
      layout$annotations <- lapply(layout$annotations, function(annotation) {
        annotation$font$family <- font_family
        annotation
      })
      widget$x$layout <- layout
      group_keys <- attr(plot, "group_keys")
      group_legend <- lapply(unique(group_keys$variable), function(variable) {
        keys <- group_keys[group_keys$variable == variable, , drop = FALSE]
        list(title = variable, items = lapply(seq_len(nrow(keys)), function(i) {
          list(label = keys$label[i], color = keys$color[i])
        }))
      })
      htmlwidgets::onRender(widget, "function(el, x, config) {
        const legend = document.getElementById(config.id);
        const container = el.closest('.taxa-plot-container');
        if (!legend || !container) return;
        const canvas = container.parentElement;
        const panel = canvas.parentElement.parentElement;
        const preferredWidth = x.layout.width;
        canvas.toggleAttribute('data-auto-width', config.autoWidth);
        function setPlotWidth(width) {
          container.style.setProperty('--taxa-barplot-width', width + 'px');
          el.style.width = width + 'px';
        }
        setPlotWidth(preferredWidth);
        legend.replaceChildren();
        legend.style.fontFamily = config.fontFamily;
        legend.style.fontSize = config.legendTextSize + 'pt';
        const title = document.createElement('strong');
        title.textContent = config.title;
        title.style.fontSize = config.legendTitleSize + 'pt';
        legend.appendChild(title);
        const items = document.createElement('div');
        items.style.cssText = 'display:flex;flex-direction:column;gap:1px;align-items:flex-start;';
        legend.appendChild(items);
        const buttons = new Map();
        let selected = null;
        function toggleTaxon(taxon) {
          selected = selected === taxon ? null : taxon;
          const indices = [];
          const opacity = [];
          el.data.forEach(function(item, index) {
            if (item.type !== 'bar') return;
            indices.push(index);
            opacity.push(selected === null || (item.legendgroup || item.name) === selected ? 1 : 0.2);
          });
          Plotly.restyle(el, {opacity: opacity}, indices);
          buttons.forEach(function(button, name) {
            button.setAttribute('aria-pressed', String(name === selected));
            button.style.opacity = selected === null || name === selected ? '1' : '0.45';
          });
        }
        el.data.forEach(function(trace) {
          if (trace.type !== 'bar') return;
          const taxon = trace.legendgroup || trace.name;
          if (buttons.has(taxon)) return;
          const button = document.createElement('button');
          button.type = 'button';
          button.setAttribute('aria-pressed', 'false');
          button.style.cssText = 'display:inline-flex;align-items:baseline;gap:3px;padding:0 2px;border:0;background:transparent;color:inherit;font:inherit;line-height:1.15;text-align:left;white-space:nowrap;';
          const swatch = document.createElement('span');
          swatch.setAttribute('aria-hidden', 'true');
          swatch.style.cssText = 'display:inline-block;flex:0 0 8px;height:8px;';
          swatch.style.backgroundColor = Array.isArray(trace.marker.color) ? trace.marker.color[0] : trace.marker.color;
          const label = document.createElement('span');
          label.textContent = taxon;
          button.append(swatch, label);
          button.addEventListener('click', function() { toggleTaxon(taxon); });
          items.appendChild(button);
          buttons.set(taxon, button);
        });
        if (buttons.size > 1 && legend.getBoundingClientRect().height > x.layout.height) {
          items.style.cssText = 'display:grid;grid-auto-flow:column;gap:1px 10px;justify-items:start;';
          items.style.gridTemplateRows = 'repeat(' + Math.ceil(buttons.size / 2) + ', max-content)';
        }
        config.groups.forEach(function(group) {
          const section = document.createElement('div');
          section.style.cssText = 'margin-top:8px;display:grid;gap:2px;';
          const heading = document.createElement('strong');
          heading.textContent = group.title;
          section.appendChild(heading);
          group.items.forEach(function(item) {
            const row = document.createElement('div');
            row.style.cssText = 'display:flex;align-items:center;gap:4px;';
            const swatch = document.createElement('span');
            swatch.setAttribute('aria-hidden', 'true');
            swatch.style.cssText = 'flex:0 0 8px;height:8px;';
            swatch.style.backgroundColor = item.color;
            const label = document.createElement('span');
            label.textContent = item.label;
            row.append(swatch, label);
            section.appendChild(row);
          });
          legend.appendChild(section);
        });
        if (el.taxaWidthObserver) el.taxaWidthObserver.disconnect();
        if (el.taxaWidthFrame) {
          cancelAnimationFrame(el.taxaWidthFrame);
          el.taxaWidthFrame = null;
        }
        let appliedWidth = preferredWidth;
        function fitWidth() {
          el.taxaWidthFrame = null;
          if (!el.isConnected || !panel.clientWidth) return;
          const panelStyle = getComputedStyle(panel);
          const gap = parseFloat(getComputedStyle(canvas).columnGap) || 0;
          const panelWidth = panel.clientWidth - parseFloat(panelStyle.paddingLeft) - parseFloat(panelStyle.paddingRight);
          const besideLegend = Math.floor(panelWidth - legend.getBoundingClientRect().width - gap);
          // Keep the legend beside the plot and let the row scroll at the minimum plot width.
          const width = Math.min(preferredWidth, Math.max(config.minWidth, besideLegend));
          if (width === appliedWidth) return;
          appliedWidth = width;
          setPlotWidth(width);
          Plotly.relayout(el, {width: width});
        }
        function scheduleFit() {
          if (!el.isConnected) {
            el.taxaWidthObserver.disconnect();
            return;
          }
          if (!el.taxaWidthFrame) el.taxaWidthFrame = requestAnimationFrame(fitWidth);
        }
        if (config.autoWidth) {
          fitWidth();
          el.taxaWidthObserver = new ResizeObserver(scheduleFit);
          el.taxaWidthObserver.observe(panel);
          el.taxaWidthObserver.observe(legend);
        }
        el.setAttribute('data-taxa-ready', 'true');
        el.dispatchEvent(new Event('plotlegend:widgetready', {bubbles: true}));
      }", data = list(id = session$ns("barplot_taxa_legend"), title = plot$labels$fill, groups = group_legend,
                      legendTitleSize = legend_fonts[["title"]], legendTextSize = legend_fonts[["labels"]],
                      minWidth = if (is.null(group_labels)) 150 else max(150, layout$margin$l + layout$margin$r + 100),
                      fontFamily = font_family, autoWidth = is.null(size_overrides()$width)))
    }

    output$barplot_out <- plotly::renderPlotly({
      withCallingHandlers(barplot_widget(), error = function(e) {
        # Let Shiny handle pending and validation conditions without rethrowing them.
        if (!inherits(e, "shiny.silent.error")) stop(shiny::safeError(e))
      })
    })
    
    output$download_barplot <- downloadHandler(
      filename = function() paste0(if (functional) paste0(tolower(bar_level()), "_barplot_") else paste0("taxa_barplot_", input$tax_level, "_"), input$plot_mode, ".png"),
      content = function(file) {
        plot_width_in <- effective_plot_width() / 72
        plot_height_in <- effective_plot_height() / 72
        
        title_grob <- grid::textGrob(
          barplot_title(), x = grid::unit(6, "pt"), just = "left",
          gp = grid::gpar(fontfamily = "sans", fontface = "bold", fontsize = input$base_size + 3)
        )
        grDevices::pdf(NULL)
        sizes <- tryCatch({
          plot <- barplot_reactive()
          group_labels <- attr(plot, "group_labels")
          if (!is.null(group_labels) && is.null(size_overrides()$width)) {
            plot_width_in <- min(max_auto_width / 72, max(plot_width_in, (group_labels$width + 190) / 72))
          }
          plot_grob <- ggplot2::ggplotGrob(plot)
          legend_index <- match("guide-box-right", plot_grob$layout$name)
          legend_width <- if (!is.na(legend_index)) grid::grobWidth(plot_grob$grobs[[legend_index]]) else grid::unit(0, "in")
          chart_width <- plot_width_in + grid::convertWidth(legend_width, "in", valueOnly = TRUE)
          title_width <- grid::convertWidth(grid::grobWidth(title_grob) + grid::unit(16, "pt"), "in", valueOnly = TRUE)
          title_height <- grid::convertHeight(grid::grobHeight(title_grob) + grid::unit(18, "pt"), "in", valueOnly = TRUE)
          list(chart_width = chart_width, width = max(chart_width, title_width), title_height = title_height)
        }, finally = grDevices::dev.off())

        figure <- gtable::gtable(
          widths = grid::unit(c(sizes$chart_width, sizes$width - sizes$chart_width), "in"),
          heights = grid::unit(c(sizes$title_height, plot_height_in), "in")
        )
        figure <- gtable::gtable_add_grob(figure, title_grob, t = 1, l = 1, r = 2, clip = "off")
        figure <- gtable::gtable_add_grob(figure, plot_grob, t = 2, l = 1)
        ggplot2::ggsave(
          file, plot = figure, device = "png", width = sizes$width,
          height = plot_height_in + sizes$title_height, dpi = 300, bg = "white"
        )
      }
    )

    output$download_barplot_matrix <- downloadHandler(
      filename = function() paste0(if (functional) paste0(tolower(bar_level()), "_barplot_matrix_") else paste0("taxa_barplot_matrix_", input$tax_level, "_"), input$plot_mode, ".tsv"),
      content = function(file) {
        req(barplot_matrix_reactive())
        readr::write_tsv(barplot_matrix_reactive(), file)
      }
    )

    if (!shotgun) register_taxa_full_matrix_downloads(output, ps_obj, function() input$tax_level)

    output$barplot_legend_box <- renderUI({
      req_plot_legend_tab(session, plot_tab)
      req_barplot_ready()
      tags$div(
        tags$div(
          class = "app-legend-text",
          barplot_figure_legend()
        )
      )
    })
    outputOptions(output, "barplot_legend_box", suspendWhenHidden = FALSE, priority = -10)

    barplot_figure_legend <- function() {
      if (functional) return("Bars show feature shares per sample or their group means. Others combines features outside the display filter.")
      req(input$tax_level, input$plot_mode, input$name_display_mode, input$taxa_display_mode)
      secondary_group <- tryCatch(secondary_var(), error = function(e) NULL)
      secondary_label <- if (!is.null(secondary_group) && nzchar(secondary_group)) {
        secondary_group
      } else {
        "None"
      }
      tax_level_label <- tolower(input$tax_level)
      first_sentence <- if (identical(input$plot_mode, "Group_Mean")) {
        "Stacked bar plots show group-level mean relative abundance of microbial taxa"
      } else {
        "Stacked bar plots show the relative abundance of microbial taxa across samples"
      }
      taxa_name_label <- if (identical(input$name_display_mode, "full")) "full taxonomy hierarchy" else "current rank name"
      sort_sentence <- ""
      if (!identical(input$plot_mode, "Group_Mean")) {
        sort_method <- input$sort_method
        if (length(plot_order()$samples)) {
          sort_sentence <- "Sample order follows the Plot Order settings in Preprocessing. "
        } else if (identical(sort_method, "sample_name")) {
          sort_sentence <- "Within each group, sample order is alphabetical by sample name. "
        } else if (identical(sort_method, "hierarchical")) {
          clustering_scope <- if (identical(input$group_var, "__no_facet__") || cluster_across_groups()) {
            "across all selected samples"
          } else {
            paste0("separately within each primary group defined by ", group_var())
          }
          sort_sentence <- paste0(
            "Hierarchical clustering was performed ", clustering_scope,
            " using Bray–Curtis distance and average linkage before applying the taxa display limit. "
          )
        } else if (identical(sort_method, "metadata_var")) {
          secondary_sort <- input$secondary_sort
          if (identical(secondary_sort, "taxa_top1")) {
            sort_sentence <- "Within each group, sample order is determined first by the selected metadata variable and then by the relative abundance of the dominant taxon at the selected rank. "
          } else if (identical(secondary_sort, "sample_name_asc")) {
            sort_sentence <- "Within each group, sample order is determined first by the selected metadata variable and then alphabetically by sample name. "
          } else {
            sort_sentence <- "Within each group, sample order is determined by the selected metadata variable. "
          }
        } else {
          sort_sentence <- "Within each group, sample order is determined by the relative abundance of the dominant taxon at the selected rank. "
        }
        if (identical(input$group_var, "__no_facet__") && is.null(secondary_group)) {
          sort_sentence <- sub("^Within each group, sample", "Sample", sort_sentence)
        }
      }
      tags$div(
        tags$div(
          class = "app-legend-title",
          "Taxonomic composition bar plot"
        ),
        tags$div(
          paste0(
            first_sentence,
            " at ",
            tax_level_label,
            if (shotgun) {
              if (ps_obj()$renormalized) " level. Classified percentages were rescaled to 100%. " else
                " level. Original MetaPhlAn proportions are shown with unclassified abundance separate from Others. "
            } else paste0(
              " level. To visualize the relative abundance of major taxa, samples with more than 2,000 reads ",
              "were rarefied to 2,000 reads before relative abundance was calculated. ",
              "This caps the number of reads used per sample in the bar plot calculation. "),
            "Each colored segment represents a taxon, and its height shows that taxon's share of the bar. ",
            if (identical(input$taxa_display_mode, "top_n")) {
              if (identical(input$top_n_basis, "each_group")) {
                paste0("The top ", input$top_n_taxa,
                       " taxa by mean abundance are selected separately for each group. The combined list uses a common color key, and remaining taxa are grouped as Others")
              } else {
                paste0("Taxa outside the top ", input$top_n_taxa,
                       " most abundant taxa across selected samples are grouped as Others")
              }
            } else if (identical(input$abundance_threshold_basis, "any_group")) {
              paste0("Taxa with mean abundance below ", input$min_taxa_abundance_pct,
                     "% in every group are grouped as Others")
            } else {
              paste0("Taxa with mean abundance below ", input$min_taxa_abundance_pct,
                     "% across selected samples are grouped as Others")
            },
            if (!identical(secondary_label, "None")) paste0(" and sub-grouped by ", secondary_label) else "",
            ". ",
            sort_sentence,
            "The y-axis represents relative abundance, and taxa labels are shown as ",
            taxa_name_label,
            "; for unassigned entries, the closest annotated higher taxonomic rank is shown instead."
          )
        )
      )
    }

  })
}
