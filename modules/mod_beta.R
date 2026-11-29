## UI
mod_beta_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$style(HTML("
      .well h4 { font-size: 16px; }
      .well h5 { font-size: 13px; }
      .well .control-label { font-size: 12px; }
      .well .checkbox label { font-size: 12px; }
      .well .form-control { font-size: 12px; }
      .well .btn { font-size: 11px; }
    ")),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("project-diagram"), "Beta Diversity"),
        hr(),
        
        selectInput(ns("primary_group_var"), "Primary Variable (Color)", choices = character(0), selected = NULL),
        selectInput(ns("secondary_group_var"), "Secondary Variable (Shape)", choices = c("None"), selected = "None"),
        hr(),
        h4(icon("sliders"), "Analysis Settings"),
        selectInput(ns("analysis_method"), "Analysis Method",
                    choices = c("PCoA", "NMDS"), selected = "PCoA"),
        selectInput(
          ns("distance_metric"),
          "Distance Metric",
          choices = c(
            "Bray-Curtis" = "bray",
            "Jaccard" = "jaccard",
            "Jensen-Shannon" = "jsd",
            "Aitchison" = "aitchison"
          ),
          selected = "bray"
        ),
        selectInput(
          ns("beta_tax_level"),
          "Taxonomic Level",
          choices = c("ASV" = "ASV", "Species" = "Species", "Genus" = "Genus"),
          selected = "ASV"
        ),
        uiOutput(ns("subject_id_selector")),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("PERMANOVA")),
          br(),
          uiOutput(ns("pairwise_permanova_control")),
          checkboxInput(ns("enable_within_subject_pairing"), "Within-Subject Pairing", value = FALSE),
          conditionalPanel(
            condition = sprintf("!input['%s']", ns("enable_within_subject_pairing")),
            checkboxInput(ns("permanova_adjust"), "Adjust for Covariates", value = FALSE),
            conditionalPanel(
              condition = sprintf("input['%s']", ns("permanova_adjust")),
              selectizeInput(ns("permanova_covariates"), "Covariates", choices = NULL, multiple = TRUE)
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s']", ns("enable_within_subject_pairing")),
            helpText("Covariate adjustment is available for independent samples.")
          )
        ),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("PERMDISP")),
          br(),
          checkboxInput(ns("show_permdisp"), "Show PERMDISP Results", value = FALSE),
          uiOutput(ns("pairwise_permdisp_control"))
        ),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("EnvFit")),
          br(),
          uiOutput(ns("envfit_var_selector")),
          uiOutput(ns("envfit_taxa_selector")),
          checkboxInput(ns("envfit_only_sig"), "Show Only Significant Vectors", value = TRUE),
          numericInput(ns("envfit_p_cutoff"), "p-value Cutoff", value = 0.05, min = 0.001, max = 1, step = 0.01),
          checkboxInput(ns("show_envfit_vectors"), "Overlay EnvFit Vectors on Plots", value = TRUE),
          actionButton(ns("run_envfit"), "Run EnvFit", class = "btn-secondary btn-sm", style = "font-size: 12px;"),
          tags$script(HTML(
            "Shiny.addCustomMessageHandler('toggle-envfit-run-btn', function(msg) {
               var btn = document.getElementById(msg.id);
               if (!btn) return;
               btn.disabled = !!msg.disabled;
               if (msg.label) btn.textContent = msg.label;
            });
            Shiny.addCustomMessageHandler('set-tab-container-width', function(msg) {
              var el = document.getElementById(msg.id);
              if (!el) return;
              el.style.width = msg.width;
              el.style.maxWidth = '100%';
            });"
          ))
        ),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("Clustering")),
          br(),
          selectInput(
            ns("cluster_mode"),
            "Clustering Mode",
            choices = c("Manual k" = "manual", "Auto k (Silhouette)" = "auto"),
            selected = "manual"
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'manual'", ns("cluster_mode")),
            numericInput(ns("cluster_k"), "Manual k", value = 3, min = 2, max = 20, step = 1)
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'auto'", ns("cluster_mode")),
            numericInput(ns("cluster_k_min"), "Auto k Min", value = 2, min = 2, max = 20, step = 1),
            numericInput(ns("cluster_k_max"), "Auto k Max", value = 10, min = 3, max = 30, step = 1)
          ),
          checkboxInput(ns("show_cluster_labels"), "Show Cluster Labels on Plot", value = TRUE),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'none'", ns("sample_color_by")),
            checkboxInput(ns("overlay_cluster_colors"), "Overlay Cluster Colors on Dots", value = FALSE)
          ),
          tags$div(
            style = "display: flex; gap: 8px; align-items: center; flex-wrap: wrap;",
            actionButton(ns("run_clustering"), "Run Clustering", class = "btn-secondary btn-sm", style = "font-size: 12px;"),
            downloadButton(ns("download_clustering_table"), "Download Cluster Assignment", class = "btn-secondary btn-sm", style = "font-size: 12px;")
          ),
          tags$script(HTML(
            "Shiny.addCustomMessageHandler('toggle-cluster-run-btn', function(msg) {
               var btn = document.getElementById(msg.id);
               if (!btn) return;
               btn.disabled = !!msg.disabled;
               if (msg.label) btn.textContent = msg.label;
            });"
          ))
        ),
        hr(),

        h4(icon("sliders"), "Display Options"),
        numericInput(ns("plot_width_px"), "Plot Width (px)", value = 700, min = 300, max = 1500, step = 50),
        numericInput(ns("plot_height_px"), "Plot Height (px)", value = 500, min = 300, max = 1500, step = 50),
        numericInput(ns("base_size"), "Base Font Size", value = 14, min = 6, max = 30, step = 1),
        numericInput(ns("dot_size"), "Dot Size (Point Size)", value = 5, min = 0.5, max = 10, step = 0.5),
        selectInput(ns("primary_color_palette"), "Color Palette", group_plot_palettes, selected = "set2"),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("Plot Overlays & Annotations")),
          br(),
          checkboxInput(ns("show_dot_outline"), "Show Dot Outline", value = TRUE),
          checkboxInput(ns("show_marginal_density"), "Show Marginal Density", value = FALSE),
          conditionalPanel(
            "input.show_marginal_density", ns = ns,
            selectInput(ns("density_group"), "Density Group",
                        choices = c("Primary" = "primary", "Secondary" = "secondary"))
          ),
          checkboxInput(ns("show_ellipses"), "Show Group Ellipses", value = FALSE),
          checkboxInput(ns("show_group_hulls"), "Show Group Hulls", value = FALSE),
          checkboxInput(ns("show_centroid_lines"), "Show Sample-to-Centroid Lines", value = FALSE),
          checkboxInput(ns("connect_subject_samples"), "Connect Samples within Subjects", value = FALSE),
          checkboxInput(ns("show_centroids"), "Show Centroids", value = FALSE),
          conditionalPanel(
            "input.show_centroids || input.show_centroid_lines", ns = ns,
            selectInput(ns("centroid_group"), "Centroid Group",
                        choices = c("Auto (Secondary when selected)" = "auto", "Primary" = "primary"))
          ),
          checkboxInput(ns("show_sample_names"), "Show Sample Names", value = FALSE)
        ),
        tags$details(
          tags$summary(strong("Sample Color Overlay")),
          br(),
          selectInput(
            ns("sample_color_by"), "Color by",
            choices = c("None" = "none", "Alpha Diversity" = "alpha",
                        "Taxon Relative Abundance" = "taxon")
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'alpha'", ns("sample_color_by")),
            selectInput(
              ns("sample_alpha_metric"), "Alpha Metric",
              choices = c("Shannon", "Observed", "Chao1", "Simpson (1-D)" = "Simpson")
            )
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] == 'taxon'", ns("sample_color_by")),
            uiOutput(ns("sample_color_tax_rank_ui")),
            selectizeInput(ns("sample_color_taxon"), "Taxon", choices = NULL)
          )
        ),
        uiOutput(ns("primary_color_controls")),
        tags$details(style = "margin-top: 8px; margin-bottom: 8px;",
          tags$summary(strong("Axis Limits")),
          br(),
          numericInput(ns("x_min"), "X-Axis Minimum", value = NA),
          numericInput(ns("x_max"), "X-Axis Maximum", value = NA),
          numericInput(ns("y_min"), "Y-Axis Minimum", value = NA),
          numericInput(ns("y_max"), "Y-Axis Maximum", value = NA)
        ),
        hr(),
        h5(icon("download"), "Download"),
        tags$div(
          style = "display: flex; gap: 4px; align-items: center; flex-wrap: nowrap;",
          downloadButton(
            ns("download_beta_plot"),
            "Plot (PNG)",
            style = "font-size: 11px; padding: 3px 6px; width: calc(50% - 2px); white-space: nowrap; overflow: hidden; text-overflow: ellipsis;"
          )
        )
      ),
      
      mainPanel(
        width = 9,
        h4("Beta Diversity"),
        plot_data_wait_view(ns,
          tags$div(
            id = ns("beta_tab_container"),
            style = "max-width: 100%;",
            conditionalPanel(
              "input.analysis_method === 'PCoA'", ns = ns,
              uiOutput(ns("pcoa_plot_ui"))
            ),
            conditionalPanel(
              "input.analysis_method === 'NMDS'", ns = ns,
              uiOutput(ns("nmds_plot_ui")),
              tags$div(
                style = "margin-top: 12px; display: flex; gap: 10px; align-items: center;",
                actionButton(
                  ns("redraw_nmds"),
                  "Re-run NMDS",
                  style = "width: 150px; height: 32px; font-size: 11px; padding: 3px 8px;"
                )
              )
            )
          ),
          plot_legend_output(ns, "beta_legend_box", c("pcoa_plot_out", "nmds_plot_out")),

          uiOutput(ns("beta_results_separator")),
          uiOutput(ns("beta_results_boxes"))
        )
      )
    )
  )
}

## Server
mod_beta_server <- function(id, ps_obj, meta_cols, plot_order = function() NULL) {
  moduleServer(id, function(input, output, session) {
    register_plot_data_wait(output, ps_obj, "beta diversity plot")
    observe({
      width_px <- suppressWarnings(as.integer(input$plot_width_px))
      if (length(width_px) != 1L || !is.finite(width_px) || width_px <= 0) width_px <- 700L
      session$sendCustomMessage(
        "set-tab-container-width",
        list(id = session$ns("beta_tab_container"), width = paste0(width_px, "px"))
      )
    })

    apply_disambiguated_taxrank <- function(ps, tax_level) {
      if (is.null(ps) || identical(tax_level, "ASV")) {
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

    categorical_group_choices <- reactive({
      req(ps_obj())
      metadata <- as(phyloseq::sample_data(ps_obj()), "data.frame")
      candidates <- setdiff(colnames(metadata), "SampleID")
      candidates[vapply(candidates, function(variable) {
        values <- metadata[[variable]]
        is_categorical <- is.factor(values) || is.character(values) || is.logical(values)
        if (!is_categorical) return(FALSE)
        values <- as.character(values)
        values <- values[!is.na(values) & nzchar(trimws(values))]
        length(unique(values)) >= 2L
      }, logical(1))]
    })
    
    observe({
      group_choices <- categorical_group_choices()
      if (length(group_choices) == 0L) {
        updateSelectInput(session, "primary_group_var", choices = character(0), selected = NULL)
        updateSelectInput(session, "secondary_group_var", choices = "None", selected = "None")
        return()
      }
      current_primary <- input$primary_group_var
      if (is.null(current_primary) || !current_primary %in% group_choices) {
        current_primary <- group_choices[1]
      }
      updateSelectInput(session, "primary_group_var", choices = group_choices, selected = current_primary)

      resolved_primary <- resolve_meta_colname(current_primary, group_choices)
      secondary_choices <- c("None", setdiff(group_choices, c(current_primary, resolved_primary)))
      current_secondary <- input$secondary_group_var
      if (is.null(current_secondary) || !current_secondary %in% secondary_choices) {
        current_secondary <- "None"
      }
      updateSelectInput(session, "secondary_group_var", choices = secondary_choices, selected = current_secondary)
    })
    
    primary_group_var <- reactive({
      req(input$primary_group_var, ps_obj())
      metadata <- as(phyloseq::sample_data(ps_obj()), "data.frame")
      resolved <- resolve_meta_colname(input$primary_group_var, colnames(metadata))
      validate(need(resolved %in% categorical_group_choices(), "Select a categorical primary variable."))
      resolved
    })
    secondary_group_var <- reactive({
      req(ps_obj())
      if (is.null(input$secondary_group_var) || identical(input$secondary_group_var, "None")) {
        return("None")
      }
      metadata <- as(phyloseq::sample_data(ps_obj()), "data.frame")
      resolved <- resolve_meta_colname(input$secondary_group_var, colnames(metadata))
      validate(need(resolved %in% categorical_group_choices(), "Select a categorical secondary variable."))
      resolved
    })

    output$subject_id_selector <- renderUI({
      req(meta_cols())
      if (!isTRUE(input$enable_within_subject_pairing) && !isTRUE(input$connect_subject_samples)) {
        return(NULL)
      }
      subject_choices <- setdiff(meta_cols(), c("SampleID", input$primary_group_var, input$secondary_group_var))
      selected_subject <- isolate(input$subject_id_var)
      if (!isTruthy(selected_subject) || !selected_subject %in% subject_choices) {
        selected_subject <- head(subject_choices, 1L)
      }
      selectInput(
        session$ns("subject_id_var"),
        "Subject ID Variable",
        choices = subject_choices,
        selected = selected_subject
      )
    })

    observe({
      req(meta_cols())
      if (!isTRUE(input$enable_within_subject_pairing) && !isTRUE(input$connect_subject_samples)) {
        return()
      }
      subject_choices <- setdiff(meta_cols(), c("SampleID", input$primary_group_var, input$secondary_group_var))
      current_subject <- input$subject_id_var
      if (is.null(current_subject) || !current_subject %in% subject_choices) {
        current_subject <- if (length(subject_choices) > 0) subject_choices[1] else NULL
      }
      updateSelectInput(session, "subject_id_var", choices = subject_choices, selected = current_subject)
    })

    paired_ready <- reactive({
      req(data_prepared(), primary_group_var())
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return(FALSE)
      }
      metadata <- data_prepared()$metadata
      primary_col <- primary_group_var()
      secondary_col <- secondary_group_var()
      subject_col <- resolve_meta_colname(input$subject_id_var, colnames(metadata))
      is_secondary <- !is.null(secondary_col) && !identical(secondary_col, "None")
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      if (is.null(subject_col) || !nzchar(subject_col) || !(subject_col %in% colnames(metadata))) {
        return(FALSE)
      }
      if (is.null(x_axis_col) || !nzchar(x_axis_col) || !(x_axis_col %in% colnames(metadata))) {
        return(FALSE)
      }
      check_df <- metadata[, c(subject_col, x_axis_col), drop = FALSE]
      check_df[[subject_col]] <- as.character(check_df[[subject_col]])
      check_df <- check_df[!is.na(check_df[[subject_col]]) & nzchar(check_df[[subject_col]]), , drop = FALSE]
      if (nrow(check_df) == 0) {
        return(FALSE)
      }
      pair_counts <- stats::aggregate(
        check_df[[x_axis_col]],
        by = list(SubjectID = check_df[[subject_col]]),
        FUN = function(x) length(unique(x))
      )
      any(pair_counts$x >= 2, na.rm = TRUE)
    })

    paired_ready_reason <- reactive({
      req(data_prepared(), primary_group_var())
      if (!isTRUE(input$enable_within_subject_pairing)) {
        return("Within-subject pairing is off.")
      }
      metadata <- data_prepared()$metadata
      primary_col <- primary_group_var()
      secondary_col <- secondary_group_var()
      subject_col <- resolve_meta_colname(input$subject_id_var, colnames(metadata))
      is_secondary <- !is.null(secondary_col) && !identical(secondary_col, "None")
      x_axis_col <- if (is_secondary) secondary_col else primary_col
      if (is.null(subject_col) || !nzchar(subject_col) || !(subject_col %in% colnames(metadata))) {
        return("Subject ID variable was not found in the metadata.")
      }
      if (is.null(x_axis_col) || !nzchar(x_axis_col) || !(x_axis_col %in% colnames(metadata))) {
        return("The selected grouping variable was not found in the metadata.")
      }
      check_df <- metadata[, c(subject_col, x_axis_col), drop = FALSE]
      check_df[[subject_col]] <- as.character(check_df[[subject_col]])
      check_df <- check_df[!is.na(check_df[[subject_col]]) & nzchar(check_df[[subject_col]]), , drop = FALSE]
      if (nrow(check_df) == 0) {
        return("No rows remain after filtering to non-empty subject IDs.")
      }
      pair_counts <- stats::aggregate(
        check_df[[x_axis_col]],
        by = list(SubjectID = check_df[[subject_col]]),
        FUN = function(x) length(unique(x))
      )
      if (!any(pair_counts$x >= 2, na.rm = TRUE)) {
        return(paste0(
          "No subject has repeated measurements across at least 2 ",
          x_axis_col,
          " levels."
        ))
      }
      "Paired data are available."
    })

    coerce_group_vars_to_factor <- function(ps_data, primary_var, secondary_var = "None") {
      if (is.null(ps_data)) return(ps_data)
      sdata <- phyloseq::sample_data(ps_data)
      sdata_df <- as(sdata, "data.frame")

      if (!is.null(primary_var) && primary_var %in% colnames(sdata_df)) {
        sdata_df[[primary_var]] <- as.factor(as.character(sdata_df[[primary_var]]))
      }
      if (!is.null(secondary_var) && !identical(secondary_var, "None") && secondary_var %in% colnames(sdata_df)) {
        sdata_df[[secondary_var]] <- as.factor(as.character(sdata_df[[secondary_var]]))
      }

      phyloseq::sample_data(ps_data) <- phyloseq::sample_data(sdata_df)
      ps_data
    }
    
    default_group_colors <- reactive({
      req(ps_obj(), primary_group_var())
      metadata <- as(phyloseq::sample_data(ps_obj()), "data.frame")
      validate(
        need(primary_group_var() %in% colnames(metadata), "Selected primary variable was not found in metadata.")
      )
      level_values <- unique(as.character(metadata[[primary_group_var()]]))
      level_values <- level_values[!is.na(level_values) & nzchar(level_values)]
      if (length(level_values) == 0) {
        return(list(levels = character(0), colors = character(0)))
      }
      default_colors <- group_plot_colors(length(level_values), input$primary_color_palette)
      names(default_colors) <- level_values
      list(levels = level_values, colors = default_colors)
    })

    primary_color_id <- function(index) {
      palette <- input$primary_color_palette
      if (length(palette) == 1L && palette %in% group_plot_palettes && palette != "set2") {
        return(paste0("primary_color_", palette, "_", index))
      }
      paste0("primary_color_", index)
    }
    
    output$primary_color_controls <- renderUI({
      group_info <- default_group_colors()
      req(length(group_info$levels) > 0)
      ns <- session$ns
      
      controls <- lapply(seq_along(group_info$levels), function(i) {
        lvl <- group_info$levels[i]
        input_id <- primary_color_id(i)
        input_id_ns <- ns(input_id)
        shiny_set_value_js <- sprintf(
          "Shiny.setInputValue('%s', this.value, {priority: 'event'})",
          input_id_ns
        )
        
        tagList(
          tags$label(`for` = input_id_ns, paste0("Color - ", lvl)),
          tags$input(
            id = input_id_ns,
            type = "color",
            value = group_info$colors[[lvl]],
            style = "width: 100%; height: 40px; padding: 2px;",
            oninput = shiny_set_value_js,
            onchange = shiny_set_value_js
          )
        )
      })
      
      tags$div(        
        tags$details(
          style = "margin-top: 6px; margin-bottom: 6px;",
          tags$summary(strong("Primary Group Colors")),
          br(),
          do.call(tagList, controls)
        )        
      )
    })
    
    primary_color_map <- reactive({
      group_info <- default_group_colors()
      req(length(group_info$levels) > 0)
      color_values <- vapply(seq_along(group_info$levels), function(i) {
        input_val <- input[[primary_color_id(i)]]
        if (is.null(input_val) || !grepl("^#([A-Fa-f0-9]{6})$", input_val)) {
          group_info$colors[i]
        } else {
          input_val
        }
      }, FUN.VALUE = character(1))
      names(color_values) <- group_info$levels
      color_values
    })
    
    plot_shape_var <- reactive({
      if (secondary_group_var() == "None") { NULL } else { secondary_group_var() }
    })
    
    dist_method <- reactive({
      req(input$distance_metric)
      if (identical(input$distance_metric, "aitchison")) {
        "euclidean"
      } else if (identical(input$distance_metric, "jsd")) {
        "jsd"
      } else if (identical(input$distance_metric, "jaccard")) {
        "jaccard"
      } else {
        "bray"
      }
    })

    output$envfit_var_selector <- renderUI({
      req(data_prepared())
      meta_df <- data_prepared()$metadata
      candidate_vars <- setdiff(colnames(meta_df), "SampleID")
      selectizeInput(
        session$ns("envfit_vars"),
        "EnvFit Variables (Numeric + Categorical)",
        choices = candidate_vars,
        selected = head(candidate_vars, min(1, length(candidate_vars))),
        multiple = TRUE,
        options = list(
          placeholder = "Select one or more metadata variables",
          plugins = list("remove_button")
        )
      )
    })

    output$envfit_taxa_selector <- renderUI({
      req(ps_normalized_local())
      otu_mat <- as(phyloseq::otu_table(ps_normalized_local()), "matrix")
      if (!phyloseq::taxa_are_rows(ps_normalized_local())) {
        otu_mat <- t(otu_mat)
      }
      taxa_choices <- rownames(otu_mat)
      taxa_choices <- taxa_choices[order(rowSums(otu_mat, na.rm = TRUE), decreasing = TRUE)]

      selectizeInput(
        session$ns("envfit_taxa_vars"),
        "Additional Taxa Abundance Variables (Optional)",
        choices = taxa_choices,
        selected = character(0),
        multiple = TRUE,
        options = list(
          placeholder = "Select taxa to include as EnvFit variables",
          plugins = list("remove_button")
        )
      )
    })

    observeEvent(data_prepared(), {
      meta_df <- data_prepared()$metadata
      candidate_vars <- setdiff(colnames(meta_df), "SampleID")
      current_sel <- input$envfit_vars
      if (is.null(current_sel)) current_sel <- character(0)
      current_sel <- intersect(current_sel, candidate_vars)
      if (length(current_sel) == 0 && length(candidate_vars) > 0) {
        current_sel <- candidate_vars[1]
      }
      updateSelectizeInput(
        session,
        "envfit_vars",
        choices = candidate_vars,
        selected = current_sel,
        server = TRUE
      )
    }, ignoreInit = FALSE)

    distance_label <- reactive({
      if (identical(dist_method(), "euclidean")) {
        "Aitchison"
      } else if (identical(dist_method(), "jsd")) {
        "Jensen-Shannon"
      } else if (identical(dist_method(), "jaccard")) {
        "Jaccard"
      } else {
        "Bray-Curtis"
      }
    })

    nmds_dimensions <- 2L
    nmds_trymax <- 20L

    sample_color_mode <- reactive({
      if (is.null(input$sample_color_by)) "none" else input$sample_color_by
    })

    output$sample_color_tax_rank_ui <- renderUI({
      req(sample_color_mode() == "taxon", ps_obj())
      taxonomy <- phyloseq::tax_table(ps_obj(), errorIfNULL = FALSE)
      ranks <- c("ASV", intersect(c("Species", "Genus"), colnames(taxonomy)))
      selectInput(session$ns("sample_color_tax_rank"), "Taxonomic Level", choices = ranks)
    })

    sample_color_tax_counts <- reactive({
      req(sample_color_mode() == "taxon", ps_obj(), input$sample_color_tax_rank)
      ps <- ps_obj()
      counts <- as(phyloseq::otu_table(ps), "matrix")
      if (!phyloseq::taxa_are_rows(ps)) {
        counts <- t(counts)
      }
      rank <- input$sample_color_tax_rank
      if (rank == "ASV") {
        return(counts)
      }
      taxonomy <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
      req(rank %in% colnames(taxonomy))
      taxonomy <- phyloseq::tax_table(apply_disambiguated_taxrank(ps, rank))
      taxa <- as.character(taxonomy[rownames(counts), rank])
      missing <- is.na(taxa) | !nzchar(trimws(taxa))
      taxa[missing] <- rownames(counts)[missing]
      rowsum(counts, taxa)
    })

    observe({
      counts <- sample_color_tax_counts()
      choices <- sort(rownames(counts))
      updateSelectizeInput(session, "sample_color_taxon",
                           choices = c("Choose a taxon" = "", choices), selected = "", server = TRUE)
    })

    sample_color_alpha <- reactive({
      req(ps_obj(), input$sample_alpha_metric)
      ps <- ps_obj()
      depth <- min(phyloseq::sample_sums(ps), 100000)
      if (!is.finite(depth) || depth <= 0) {
        return(NULL)
      }
      ps <- phyloseq::rarefy_even_depth(
        ps, sample.size = depth, rngseed = 42, replace = FALSE, verbose = FALSE
      )
      metric <- input$sample_alpha_metric
      richness <- phyloseq::estimate_richness(ps, measures = metric)
      list(values = setNames(richness[[metric]], rownames(richness)),
           label = if (metric == "Simpson") "Simpson (1-D)" else metric)
    })

    sample_color_data <- reactive({
      mode <- sample_color_mode()
      if (mode == "alpha" && !is.null(input$sample_alpha_metric)) {
        return(sample_color_alpha())
      }
      if (mode != "taxon" || !isTruthy(input$sample_color_taxon) ||
          !isTruthy(input$sample_color_tax_rank)) {
        return(NULL)
      }
      counts <- sample_color_tax_counts()
      taxon <- input$sample_color_taxon
      if (!taxon %in% rownames(counts)) {
        return(NULL)
      }
      values <- 100 * counts[taxon, ] / colSums(counts)
      values[!is.finite(values)] <- NA_real_
      list(values = values, label = paste0(taxon, " (%)"))
    })

    jaccard_rarefaction <- reactive({
      req(identical(input$distance_metric, "jaccard"), ps_obj())
      ps <- ps_obj()
      reads <- phyloseq::sample_sums(ps)
      validate(need(length(reads) > 0L && all(is.finite(reads) & reads >= 1),
                    "Jaccard rarefaction requires selected samples with positive read counts."))
      list(depth = min(reads), subsample = any(reads > min(reads)))
    })

    ps_normalized_local <- reactive({
      req(ps_obj(), input$distance_metric, input$beta_tax_level)
      ps_data <- ps_obj()
      validate(
        need(phyloseq::nsamples(ps_data) > 0, "No samples available for beta diversity."),
        need(phyloseq::ntaxa(ps_data) > 0, "No taxa available for beta diversity.")
      )

      if (identical(input$distance_metric, "jaccard")) {
        info <- jaccard_rarefaction()
        if (info$subsample) {
          ps_data <- withr::with_preserve_seed(phyloseq::rarefy_even_depth(
            ps_data, sample.size = info$depth, rngseed = 42, replace = FALSE,
            trimOTUs = TRUE, verbose = FALSE
          ))
        }
      }

      tax_level <- input$beta_tax_level
      if (!identical(tax_level, "ASV")) {
        validate(
          need(!is.null(phyloseq::tax_table(ps_data)), "Taxonomy table is required for taxonomic aggregation.")
        )
        tax_cols <- colnames(phyloseq::tax_table(ps_data))
        validate(
          need(tax_level %in% tax_cols, paste0("Taxonomic rank '", tax_level, "' is not available in taxonomy table."))
        )
        ps_data <- apply_disambiguated_taxrank(ps_data, tax_level)
        ps_data <- phyloseq::tax_glom(ps_data, taxrank = tax_level, NArm = FALSE)

        tax_df <- as.data.frame(phyloseq::tax_table(ps_data), stringsAsFactors = FALSE)
        rank_values <- as.character(tax_df[[tax_level]])
        missing_idx <- is.na(rank_values) | rank_values == ""
        rank_values[missing_idx] <- phyloseq::taxa_names(ps_data)[missing_idx]
        phyloseq::taxa_names(ps_data) <- make.unique(rank_values)
      }

      if (identical(input$distance_metric, "aitchison")) {
        phyloseq::transform_sample_counts(ps_data, function(x) {
          x_num <- as.numeric(x)
          names(x_num) <- names(x)
          log_x <- log(x_num + 1)
          clr_x <- log_x - mean(log_x)
          names(clr_x) <- names(x)
          clr_x
        })
      } else if (identical(input$distance_metric, "jaccard")) {
        phyloseq::transform_sample_counts(ps_data, function(x) {
          x_num <- as.numeric(x)
          names(x_num) <- names(x)
          pa_x <- ifelse(x_num > 0, 1, 0)
          names(pa_x) <- names(x)
          pa_x
        })
      } else {
        phyloseq::transform_sample_counts(ps_data, function(x) {
          total <- sum(x)
          if (total <= 0) x else x / total
        })
      }
    })

    beta_distance <- reactive({
      req(ps_normalized_local(), dist_method())
      phyloseq::distance(ps_normalized_local(), method = dist_method())
    })

    data_prepared <- reactive({
      req(ps_normalized_local(), dist_method(), primary_group_var())
      ps_data <- ps_normalized_local()
      ps_data <- coerce_group_vars_to_factor(ps_data, primary_group_var(), secondary_group_var())
      dist_mat <- beta_distance()
      metadata <- as(phyloseq::sample_data(ps_data), "data.frame")
      list(ps = ps_data, dist_mat = dist_mat, metadata = metadata, dist_method = dist_method())
    })

    ordination_distance <- reactive({
      method <- dist_method()
      if (identical(method, "jaccard")) beta_distance() else method
    })

    phyloseq_signature <- function(ps) {
      otu <- as(phyloseq::otu_table(ps), "matrix")
      if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
      values <- as.numeric(otu)
      metadata <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
      metadata[] <- lapply(metadata, as.character)
      tax_obj <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
      taxonomy <- if (is.null(tax_obj)) NULL else as.data.frame(tax_obj, stringsAsFactors = FALSE)
      if (!is.null(taxonomy)) taxonomy[] <- lapply(taxonomy, as.character)
      list(
        samples = sort(phyloseq::sample_names(ps)),
        taxa = sort(phyloseq::taxa_names(ps)),
        ranks = phyloseq::rank_names(ps),
        abundance = c(
          total = sum(values, na.rm = TRUE),
          squares = sum(values^2, na.rm = TRUE),
          weighted = sum(values * seq_along(values), na.rm = TRUE)
        ),
        metadata = metadata,
        taxonomy = taxonomy
      )
    }

    current_cluster_settings <- reactive({
      req(data_prepared())
      mode <- input$cluster_mode
      list(
        data = phyloseq_signature(data_prepared()$ps),
        distance_metric = input$distance_metric,
        cluster_mode = mode,
        cluster_k = if (identical(mode, "manual")) as.integer(input$cluster_k) else NULL,
        cluster_k_min = if (identical(mode, "auto")) as.integer(input$cluster_k_min) else NULL,
        cluster_k_max = if (identical(mode, "auto")) as.integer(input$cluster_k_max) else NULL
      )
    })

    current_envfit_settings <- reactive({
      req(data_prepared())
      list(
        data = phyloseq_signature(data_prepared()$ps),
        distance_metric = input$distance_metric,
        envfit_vars = as.character(input$envfit_vars),
        envfit_taxa_vars = as.character(input$envfit_taxa_vars),
        envfit_only_sig = isTRUE(input$envfit_only_sig),
        envfit_p_cutoff = as.numeric(input$envfit_p_cutoff),
        nmds_redraw = input$redraw_nmds
      )
    })

    cluster_result_val <- reactiveVal(list(
      result = NULL,
      note = "Clustering has not been run yet."
    ))
    cluster_running <- reactiveVal(FALSE)
    cluster_next_allowed_at <- reactiveVal(as.POSIXct(NA))

    observeEvent(input$run_clustering, {
      now_ts <- Sys.time()
      next_allowed <- cluster_next_allowed_at()
      if (isTRUE(cluster_running())) {
        showNotification("Clustering is already running. Please wait for completion.", type = "message", duration = 3)
        return(invisible(NULL))
      }
      if (!is.na(next_allowed) && now_ts < next_allowed) {
        wait_sec <- ceiling(as.numeric(difftime(next_allowed, now_ts, units = "secs")))
        showNotification(paste0("Please wait ", wait_sec, " second(s) before running again."), type = "message", duration = 2)
        return(invisible(NULL))
      }
      cluster_next_allowed_at(now_ts + 10)
      cluster_running(TRUE)
      on.exit(cluster_running(FALSE), add = TRUE)

      if (!requireNamespace("cluster", quietly = TRUE)) {
        cluster_result_val(list(
          result = NULL,
          note = "The 'cluster' package is required for silhouette-based clustering."
        ))
        return()
      }

      if (is.null(data_prepared())) {
        cluster_result_val(list(
          result = NULL,
          note = "Data is not ready for clustering yet."
        ))
        return()
      }

      session$sendCustomMessage("toggle-cluster-run-btn", list(
        id = session$ns("run_clustering"),
        disabled = TRUE,
        label = "Running..."
      ))
      on.exit({
        session$sendCustomMessage("toggle-cluster-run-btn", list(
          id = session$ns("run_clustering"),
          disabled = FALSE,
          label = "Run Clustering"
        ))
      }, add = TRUE)

      run_result <- tryCatch({
        dmat <- as.matrix(data_prepared()$dist_mat)
        n <- nrow(dmat)

        validate(
          need(n >= 3, "At least 3 samples are required for clustering."),
          need(!is.null(rownames(dmat)), "Sample IDs are missing in distance matrix.")
        )

        run_pam <- function(k_val) {
          pam_fit <- cluster::pam(dmat, k = k_val, diss = TRUE)
          sil <- cluster::silhouette(pam_fit$clustering, dist = as.dist(dmat))
          mean_sil <- mean(sil[, "sil_width"], na.rm = TRUE)
          list(fit = pam_fit, mean_sil = mean_sil)
        }

        if (identical(input$cluster_mode, "auto")) {
          k_min <- max(2, as.integer(input$cluster_k_min))
          k_max <- max(k_min, as.integer(input$cluster_k_max))
          k_max <- min(k_max, n - 1)
          k_min <- min(k_min, k_max)

          candidate_k <- seq(k_min, k_max)
          validate(
            need(length(candidate_k) > 0, "No valid k range for auto clustering. Adjust k min/max.")
          )

          candidate_res <- lapply(candidate_k, run_pam)
          sil_values <- vapply(candidate_res, function(x) x$mean_sil, numeric(1))
          best_idx <- which.max(sil_values)
          best_k <- candidate_k[best_idx]
          best <- candidate_res[[best_idx]]

          list(
            mode = "auto",
            k = best_k,
            silhouette = best$mean_sil,
            cluster = as.integer(best$fit$clustering),
            sample_ids = names(best$fit$clustering),
            k_min = k_min,
            k_max = k_max
          )
        } else {
          k_val <- max(2, min(as.integer(input$cluster_k), n - 1))
          one <- run_pam(k_val)
          list(
            mode = "manual",
            k = k_val,
            silhouette = one$mean_sil,
            cluster = as.integer(one$fit$clustering),
            sample_ids = names(one$fit$clustering)
          )
        }
      }, error = function(e) {
        cluster_result_val(list(
          result = NULL,
          note = paste0("Clustering failed: ", conditionMessage(e))
        ))
        NULL
      })

      if (!is.null(run_result)) {
        run_result$run_settings <- isolate(current_cluster_settings())
        cluster_result_val(list(
          result = run_result,
          note = "Clustering completed successfully."
        ))
      }
    }, ignoreInit = TRUE)

    cluster_lookup <- reactive({
      cluster_obj <- cluster_result_val()
      res <- cluster_obj$result
      req(res)
      validate(
        need(
          identical(res$run_settings, current_cluster_settings()),
          "Beta-diversity settings changed after clustering. Click 'Run Clustering' again."
        )
      )
      data.frame(
        SampleID = as.character(res$sample_ids),
        Cluster = as.factor(res$cluster),
        stringsAsFactors = FALSE
      )
    })

    envfit_result_val <- reactiveVal(list(
      pcoa = data.frame(),
      nmds = data.frame(),
      note = "EnvFit has not been run yet."
    ))
    envfit_running <- reactiveVal(FALSE)
    envfit_next_allowed_at <- reactiveVal(as.POSIXct(NA))

    observeEvent(input$run_envfit, {
      now_ts <- Sys.time()
      next_allowed <- envfit_next_allowed_at()
      if (isTRUE(envfit_running())) {
        showNotification("EnvFit is already running. Please wait for completion.", type = "message", duration = 3)
        return(invisible(NULL))
      }
      if (!is.na(next_allowed) && now_ts < next_allowed) {
        wait_sec <- ceiling(as.numeric(difftime(next_allowed, now_ts, units = "secs")))
        showNotification(paste0("Please wait ", wait_sec, " second(s) before running again."), type = "message", duration = 2)
        return(invisible(NULL))
      }
      envfit_next_allowed_at(now_ts + 10)
      envfit_running(TRUE)
      on.exit(envfit_running(FALSE), add = TRUE)

      if (!requireNamespace("vegan", quietly = TRUE)) {
        envfit_result_val(list(
          pcoa = data.frame(),
          nmds = data.frame(),
          note = "The 'vegan' package is required for EnvFit."
        ))
        return()
      }

      if (is.null(data_prepared())) {
        envfit_result_val(list(
          pcoa = data.frame(),
          nmds = data.frame(),
          note = "Data is not ready for EnvFit yet."
        ))
        return()
      }

      vars_selected <- input$envfit_vars
      if (is.null(vars_selected)) vars_selected <- character(0)
      vars_selected <- vars_selected[nzchar(vars_selected)]
      taxa_selected <- input$envfit_taxa_vars
      if (is.null(taxa_selected)) taxa_selected <- character(0)
      taxa_selected <- taxa_selected[nzchar(taxa_selected)]

      if (length(vars_selected) == 0 && length(taxa_selected) == 0) {
        meta_df_default <- data_prepared()$metadata
        fallback_vars <- setdiff(colnames(meta_df_default), "SampleID")
        fallback_vars <- fallback_vars[vapply(fallback_vars, function(vn) {
          vv <- meta_df_default[[vn]]
          if (is.numeric(vv)) {
            is.finite(stats::sd(vv, na.rm = TRUE)) && stats::sd(vv, na.rm = TRUE) > 0
          } else {
            ux <- unique(as.character(vv))
            ux <- ux[!is.na(ux) & nzchar(ux)]
            length(ux) > 1
          }
        }, logical(1))]
        vars_selected <- head(fallback_vars, min(1, length(fallback_vars)))
        if (length(vars_selected) > 0) {
          updateSelectizeInput(session, "envfit_vars", selected = vars_selected, server = TRUE)
        } else {
          envfit_result_val(list(
            pcoa = data.frame(),
            nmds = data.frame(),
            note = "No valid metadata variables selected for EnvFit."
          ))
          return()
        }
      }

      session$sendCustomMessage("toggle-envfit-run-btn", list(
        id = session$ns("run_envfit"),
        disabled = TRUE,
        label = "Running..."
      ))
      on.exit({
        session$sendCustomMessage("toggle-envfit-run-btn", list(
          id = session$ns("run_envfit"),
          disabled = FALSE,
          label = "Run EnvFit"
        ))
      }, add = TRUE)

      ps_for_envfit <- tryCatch(ps_plot_obj(), error = function(e) data_prepared()$ps)

      build_envfit_df <- function(ord_obj, axis_x, axis_y) {
        if (is.null(ord_obj)) {
          return(data.frame())
        }
        ord_df <- phyloseq::plot_ordination(ps_for_envfit, ord_obj, justDF = TRUE)
        if (!all(c(axis_x, axis_y, "SampleID") %in% colnames(ord_df))) {
          return(data.frame())
        }

        ord_df$SampleID <- as.character(ord_df$SampleID)
        ord_df <- ord_df[!is.na(ord_df[[axis_x]]) & !is.na(ord_df[[axis_y]]), , drop = FALSE]

        meta_df <- data_prepared()$metadata
        meta_df$SampleID <- rownames(meta_df)
        common_samples <- intersect(ord_df$SampleID, meta_df$SampleID)
        if (length(common_samples) < 3) {
          return(data.frame())
        }

        ord_sub <- ord_df[match(common_samples, ord_df$SampleID), , drop = FALSE]
        env_sub <- if (length(vars_selected) > 0) {
          meta_df[match(common_samples, meta_df$SampleID), vars_selected, drop = FALSE]
        } else {
          data.frame(row.names = common_samples)
        }
        env_sub <- as.data.frame(env_sub, stringsAsFactors = FALSE)
        taxa_name_map <- character(0)

        if (length(taxa_selected) > 0) {
          otu_mat <- as(phyloseq::otu_table(ps_normalized_local()), "matrix")
          if (!phyloseq::taxa_are_rows(ps_normalized_local())) {
            otu_mat <- t(otu_mat)
          }
          taxa_selected_safe <- intersect(taxa_selected, rownames(otu_mat))
          if (length(taxa_selected_safe) > 0) {
            taxa_df <- as.data.frame(t(otu_mat[taxa_selected_safe, , drop = FALSE]), stringsAsFactors = FALSE)
            taxa_df$SampleID <- rownames(taxa_df)
            taxa_df <- taxa_df[match(common_samples, taxa_df$SampleID), , drop = FALSE]
            taxa_df$SampleID <- NULL
            proposed_taxa_names <- paste0("EnvFitTaxa_", seq_along(taxa_selected_safe))
            taxa_internal_names <- tail(
              make.unique(c(colnames(env_sub), proposed_taxa_names), sep = "_"),
              length(proposed_taxa_names)
            )
            taxa_name_map <- stats::setNames(taxa_selected_safe, taxa_internal_names)
            colnames(taxa_df) <- taxa_internal_names
            env_sub <- cbind(env_sub, taxa_df)
          }
        }

        primary_var <- primary_group_var()
        secondary_var <- secondary_group_var()
        if (!is.null(primary_var) && primary_var %in% colnames(env_sub)) {
          env_sub[[primary_var]] <- as.factor(as.character(env_sub[[primary_var]]))
        }
        if (!is.null(secondary_var) && !identical(secondary_var, "None") && secondary_var %in% colnames(env_sub)) {
          env_sub[[secondary_var]] <- as.factor(as.character(env_sub[[secondary_var]]))
        }

        for (cn in colnames(env_sub)) {
          if (!is.numeric(env_sub[[cn]])) {
            env_sub[[cn]] <- as.factor(as.character(env_sub[[cn]]))
          }
        }

        keep_valid <- vapply(env_sub, function(x) {
          if (is.numeric(x)) {
            is.finite(stats::sd(x, na.rm = TRUE)) && stats::sd(x, na.rm = TRUE) > 0
          } else {
            ux <- unique(as.character(x))
            ux <- ux[!is.na(ux) & nzchar(ux)]
            length(ux) > 1
          }
        }, logical(1))
        env_sub <- env_sub[, keep_valid, drop = FALSE]
        if (ncol(env_sub) == 0) {
          return(data.frame())
        }

        complete_idx <- stats::complete.cases(env_sub)
        env_sub <- env_sub[complete_idx, , drop = FALSE]
        ord_sub <- ord_sub[complete_idx, , drop = FALSE]
        if (nrow(env_sub) < 3) {
          return(data.frame())
        }

        ord_mat <- as.matrix(ord_sub[, c(axis_x, axis_y), drop = FALSE])
        rownames(ord_mat) <- ord_sub$SampleID

        # Fix RNG seed for reproducible permutation p-values across reruns.
        set.seed(20260424)
        fit <- vegan::envfit(ord_mat, env_sub, permutations = 999, na.rm = TRUE)
        vec_num <- tryCatch(vegan::scores(fit, display = "vectors"), error = function(e) NULL)
        vec_fac <- tryCatch(vegan::scores(fit, display = "factors"), error = function(e) NULL)

        vec_num <- if (is.null(vec_num)) data.frame() else as.data.frame(vec_num)
        vec_fac <- if (is.null(vec_fac)) data.frame() else as.data.frame(vec_fac)

        out_parts <- list()

        if (nrow(vec_num) > 0) {
          vec_num$variable <- rownames(vec_num)
          vector_names <- names(fit$vectors$r)
          vector_r2 <- stats::setNames(as.numeric(fit$vectors$r), vector_names)
          vector_p <- stats::setNames(as.numeric(fit$vectors$pvals), vector_names)
          vec_num$r2 <- unname(vector_r2[vec_num$variable])
          vec_num$p_value <- unname(vector_p[vec_num$variable])
          names(vec_num)[1:2] <- c("v1", "v2")
          vec_num$type <- "numeric"
          out_parts[[length(out_parts) + 1]] <- vec_num
        }

        if (nrow(vec_fac) > 0) {
          vec_fac$level <- rownames(vec_fac)
          factor_vars <- names(fit$factors$r)
          factor_r2 <- stats::setNames(as.numeric(fit$factors$r), factor_vars)
          factor_p <- stats::setNames(as.numeric(fit$factors$pvals), factor_vars)
          resolve_factor_var <- function(level_name) {
            colon_var <- sub("^([^:]+):.*$", "\\1", level_name)
            if (colon_var %in% factor_vars) return(colon_var)

            dot_var <- sub("^(.*?)\\..*$", "\\1", level_name)
            if (dot_var %in% factor_vars) return(dot_var)

            prefix_matches <- factor_vars[startsWith(level_name, factor_vars)]
            if (length(prefix_matches) > 0) {
              return(prefix_matches[which.max(nchar(prefix_matches))])
            }

            NA_character_
          }
          vec_fac$variable <- vapply(vec_fac$level, resolve_factor_var, character(1))
          vec_fac$r2 <- unname(factor_r2[vec_fac$variable])
          vec_fac$p_value <- unname(factor_p[vec_fac$variable])
          names(vec_fac)[1:2] <- c("v1", "v2")
          vec_fac$type <- "factor"
          out_parts[[length(out_parts) + 1]] <- vec_fac
        }

        if (length(out_parts) == 0) {
          return(data.frame())
        }

        vec <- dplyr::bind_rows(out_parts)

        if (isTRUE(input$envfit_only_sig)) {
          cutoff <- as.numeric(input$envfit_p_cutoff)
          if (is.na(cutoff)) cutoff <- 0.05
          vec <- vec[!is.na(vec$p_value) & vec$p_value <= cutoff, , drop = FALSE]
        }

        if (nrow(vec) == 0) {
          return(vec)
        }

        vec$is_taxa <- as.character(vec$variable) %in% names(taxa_name_map)
        scale_ref <- vec[!vec$is_taxa, , drop = FALSE]
        if (nrow(scale_ref) == 0) {
          scale_ref <- vec
        }

        xr <- range(ord_sub[[axis_x]], na.rm = TRUE)
        yr <- range(ord_sub[[axis_y]], na.rm = TRUE)
        max_v1 <- max(abs(scale_ref$v1), na.rm = TRUE)
        max_v2 <- max(abs(scale_ref$v2), na.rm = TRUE)
        max_v1 <- ifelse(is.finite(max_v1) && max_v1 > 0, max_v1, 1)
        max_v2 <- ifelse(is.finite(max_v2) && max_v2 > 0, max_v2, 1)
        scale_factor <- min(diff(xr) / (2 * max_v1), diff(yr) / (2 * max_v2))
        if (!is.finite(scale_factor) || scale_factor <= 0) scale_factor <- 1
        scale_factor <- scale_factor * 0.8

        vec$x <- 0
        vec$y <- 0
        vec$xend <- vec$v1 * scale_factor
        vec$yend <- vec$v2 * scale_factor
        vec$variable_label <- as.character(vec$variable)
        if (any(vec$is_taxa)) {
          vec$variable_label[vec$is_taxa] <- unname(
            taxa_name_map[as.character(vec$variable[vec$is_taxa])]
          )
        }
        if ("level" %in% colnames(vec)) {
          vec$level_label <- as.character(vec$level)

          factor_idx <- vec$type == "factor" & !is.na(vec$variable)
          vec$level_label[factor_idx] <- mapply(
            function(level_name, variable_name) {
              level_name <- as.character(level_name)
              variable_name <- as.character(variable_name)
              variable_pattern <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", variable_name)
              clean_level <- sub(paste0("^", variable_pattern, "[:._ ]*"), "", level_name)
              if (!nzchar(clean_level)) level_name else clean_level
            },
            as.character(vec$level[factor_idx]),
            as.character(vec$variable[factor_idx]),
            USE.NAMES = FALSE
          )
        }

        vec$label <- ifelse(
          vec$is_taxa,
          vec$variable_label,
          ifelse(
            vec$type == "factor" & "level_label" %in% colnames(vec),
            paste0(vec$variable_label, " (", vec$level_label, ")"),
            paste0(vec$variable_label, " (p=", format(round(vec$p_value, 3), nsmall = 3), ")")
          )
        )
        vec
      }

      pcoa_ord <- tryCatch(pcoa_ordination_reactive(), error = function(e) NULL)
      if (is.null(pcoa_ord)) {
        pcoa_ord <- tryCatch(
          phyloseq::ordinate(ps_for_envfit, method = "PCoA", distance = beta_distance()),
          error = function(e) NULL
        )
      }

      nmds_ord <- tryCatch(nmds_ordination_reactive(), error = function(e) NULL)
      if (is.null(nmds_ord)) {
        nmds_ord <- tryCatch(
          run_beta_nmds(ps_for_envfit),
          error = function(e) NULL
        )
      }

      envfit_run_settings <- isolate(current_envfit_settings())
      envfit_run_settings$envfit_vars <- as.character(vars_selected)
      envfit_run_settings$envfit_taxa_vars <- as.character(taxa_selected)

      out <- tryCatch({
        pcoa_vec <- build_envfit_df(pcoa_ord, "Axis.1", "Axis.2")
        nmds_vec <- build_envfit_df(nmds_ord, "NMDS1", "NMDS2")
        list(
          pcoa = pcoa_vec,
          nmds = nmds_vec,
          note = NULL,
          run_settings = envfit_run_settings
        )
      }, error = function(e) {
        list(
          pcoa = data.frame(),
          nmds = data.frame(),
          note = paste0("EnvFit execution issue: ", conditionMessage(e))
        )
      })

      envfit_result_val(out)
    }, ignoreInit = TRUE)

    cluster_results_stale <- reactive({
      res <- cluster_result_val()$result
      !is.null(res) && !identical(res$run_settings, current_cluster_settings())
    })

    envfit_results_stale <- reactive({
      res <- envfit_result_val()
      !is.null(res$run_settings) && !identical(res$run_settings, current_envfit_settings())
    })

    display_envfit_result <- reactive({
      res <- envfit_result_val()
      validate(
        need(
          !envfit_results_stale(),
          "Beta-diversity or EnvFit settings changed after the last run. Click 'Run EnvFit' again."
        )
      )
      res
    })

    output$download_clustering_table <- downloadHandler(
      filename = function() {
        paste0("beta_clustering_assignments_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        cluster_obj <- cluster_result_val()
        req(cluster_obj$result)
        res <- cluster_obj$result
        validate(
          need(
            !cluster_results_stale(),
            "Beta-diversity settings changed after clustering. Click 'Run Clustering' again."
          )
        )
        assignment_df <- data.frame(
          SampleID = as.character(res$sample_ids),
          Cluster = as.integer(res$cluster),
          stringsAsFactors = FALSE
        )
        assignment_df <- assignment_df[order(assignment_df$Cluster, assignment_df$SampleID), , drop = FALSE]
        assignment_df$Mode <- res$mode
        assignment_df$Selected_k <- res$k
        assignment_df$Average_Silhouette <- round(res$silhouette, 6)
        readr::write_tsv(assignment_df, file)
      }
    )
    
    ps_plot_obj <- reactive({
      req(data_prepared())
      
      ps_data <- data_prepared()$ps      
      shape_var <- plot_shape_var()
      
      if (!is.null(shape_var)) {
        sdata <- phyloseq::sample_data(ps_data)
        
        if (shape_var %in% names(sdata)) {
          current_col <- sdata[[shape_var]]
          
          if (!is.factor(current_col) && (is.numeric(current_col) || is.character(current_col))) {
            sdata[[shape_var]] <- as.factor(current_col)
            phyloseq::sample_data(ps_data) <- sdata
          }
        }
      }
      return(ps_data)
    })

    add_sample_points <- function(p) {
      overlay <- sample_color_data()
      dot_size <- input$dot_size
      shape_var <- plot_shape_var()
      shape_levels <- if (!is.null(shape_var)) levels(droplevels(factor(p$data[[shape_var]])))
      p$layers <- list()
      if (length(shape_levels)) {
        use_fillable_shapes <- length(shape_levels) <= 5L &&
          (!is.null(overlay) || isTRUE(input$show_dot_outline))
        preferred_shapes <- c(16L, 17L, 15L, 3L, 7L, 8L, 18L, 4L, 6L, 12L)
        palette <- if (use_fillable_shapes) 21:25 else c(preferred_shapes, setdiff(0:25, preferred_shapes))
        # Reuse symbols beyond the standard palette so every sample remains visible.
        p <- p + ggplot2::scale_shape_manual(
          values = setNames(rep_len(palette, length(shape_levels)), shape_levels),
          na.value = 16
        )
      }
      if (is.null(overlay)) {
        if (!isTRUE(input$show_dot_outline)) {
          return(p + ggplot2::geom_point(size = dot_size))
        }
        if (length(shape_levels) > 5L) {
          # Draw an outline behind the group symbol when fillable shapes are insufficient.
          return(p + ggplot2::geom_point(color = "black", size = dot_size + 0.4, show.legend = FALSE) +
            ggplot2::geom_point(size = dot_size))
        }
        group_var <- primary_group_var()
        point_mapping <- ggplot2::aes(
          colour = ggplot2::stage(start = .data[[group_var]], after_scale = "#262626"),
          fill = ggplot2::after_scale(colour)
        )
        if (is.null(shape_var)) {
          return(p + ggplot2::geom_point(point_mapping, shape = 21, size = dot_size, stroke = 0.7))
        }
        return(p + ggplot2::geom_point(point_mapping, size = dot_size, stroke = 0.7))
      }

      point_data <- p$data
      point_data$.sample_overlay_value <- unname(overlay$values[rownames(point_data)])
      stroke <- if (isTRUE(input$show_dot_outline)) 1.2 else 0.7
      if (is.null(shape_var)) {
        p <- p + ggplot2::geom_point(
          ggplot2::aes(fill = .data$.sample_overlay_value),
          data = point_data, shape = 21, size = dot_size, stroke = stroke
        )
      } else {
        if (length(shape_levels) <= 5L) {
          p <- p + ggplot2::geom_point(
            ggplot2::aes(fill = .data$.sample_overlay_value),
            data = point_data, size = dot_size, stroke = stroke
          )
        } else {
          # Keep the secondary shapes when there are more groups than fillable symbols.
          p <- p + ggplot2::geom_point(size = dot_size, stroke = stroke) +
            ggplot2::geom_point(
              ggplot2::aes(fill = .data$.sample_overlay_value),
              data = point_data, shape = 21, color = NA, size = dot_size / 2, stroke = 0
            )
        }
      }
      values <- point_data$.sample_overlay_value
      max_value <- max(c(0, values[is.finite(values)]))
      legend_max <- if (max_value > 0) max(pretty(c(0, max_value), n = 2)) else 0
      legend_breaks <- if (legend_max > 0) seq(0, legend_max, length.out = 3) else 0
      p + ggplot2::scale_fill_gradient(
        name = overlay$label, low = "#DEEBF7", high = "#08519C", na.value = "#BDBDBD",
        limits = c(0, legend_max), breaks = legend_breaks,
        guide = plot_colourbar_guide(ggplot2::theme(
          legend.title = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 10)),
          legend.key.height = grid::unit(17, "mm"),
          legend.key.width = grid::unit(4, "mm")
        ))
      )
    }
    
    output$pcoa_plot_ui <- renderUI({ 
      req(input$plot_width_px, input$plot_height_px)
      tags$div(
        style = "margin-top: 12px;",
        plotOutput(
          session$ns("pcoa_plot_out"),
          height = paste0(input$plot_height_px, "px"),
          width = paste0(input$plot_width_px, "px")
        )
      )
    })
    
    output$nmds_plot_ui <- renderUI({ 
      req(input$plot_width_px, input$plot_height_px)
      tags$div(
        style = "margin-top: 12px;",
        plotOutput(
          session$ns("nmds_plot_out"),
          height = paste0(input$plot_height_px, "px"),
          width = paste0(input$plot_width_px, "px")
        )
      )
    })
    
    axis_limits <- reactive({
      build_limits <- function(min_val, max_val) {
        if (all(is.na(c(min_val, max_val)))) { NULL } else { c(min_val, max_val) }
      }
      list(x = build_limits(input$x_min, input$x_max),
           y = build_limits(input$y_min, input$y_max))
    })

    build_group_hull_df <- function(df, x_col, y_col, group_col) {
      if (is.null(df) || nrow(df) < 3 || !all(c(x_col, y_col, group_col) %in% colnames(df))) {
        return(data.frame())
      }
      out <- lapply(split(df, as.character(df[[group_col]])), function(gdf) {
        gdf <- gdf[!is.na(gdf[[x_col]]) & !is.na(gdf[[y_col]]) & !is.na(gdf[[group_col]]), , drop = FALSE]
        if (nrow(gdf) < 3) {
          return(NULL)
        }
        idx <- grDevices::chull(gdf[[x_col]], gdf[[y_col]])
        gdf[idx, , drop = FALSE]
      })
      out <- out[!vapply(out, is.null, logical(1))]
      if (length(out) == 0) {
        return(data.frame())
      }
      dplyr::bind_rows(out)
    }

    add_centroid_labels <- function(p, centroids, label_size) {
      if (!isTRUE(input$show_centroids) || is.null(centroids) || nrow(centroids) == 0L) {
        return(p)
      }
      group_var <- primary_group_var()
      p + ggplot2::geom_label(
        ggplot2::aes(x = x, y = y, label = .data[[group_var]], colour = I(CentroidColor)),
        data = centroids, inherit.aes = FALSE, show.legend = FALSE,
        fill = "white", text.colour = "#262626", fontface = "bold",
        size = label_size, linewidth = 0.45,
        label.padding = grid::unit(0.18, "lines")
      )
    }

    centroid_group_var <- reactive({
      secondary <- plot_shape_var()
      if (!identical(input$centroid_group, "primary") && !is.null(secondary)) secondary else primary_group_var()
    })

    build_centroid_df <- function(df, x_col, y_col, group_col) {
      if (is.null(df) || nrow(df) == 0 || !all(c(x_col, y_col, group_col) %in% colnames(df))) {
        return(data.frame())
      }
      df <- df[is.finite(df[[x_col]]) & is.finite(df[[y_col]]) & !is.na(df[[group_col]]), , drop = FALSE]
      if (nrow(df) == 0) {
        return(data.frame())
      }
      dplyr::group_by(df, .data[[group_col]]) %>%
        dplyr::summarise(
          x = mean(.data[[x_col]], na.rm = TRUE),
          y = mean(.data[[y_col]], na.rm = TRUE),
          .groups = "drop"
        )
    }
    
    
    pcoa_ordination_reactive <- reactive({
      req(ps_normalized_local())
      phyloseq::ordinate(ps_normalized_local(), method = "PCoA", distance = beta_distance())
    })
    
    pcoa_plot_reactive <- reactive({
      req(ps_plot_obj(), primary_group_var(), ord <- pcoa_ordination_reactive(), input$dot_size)
      ps_data_for_plot <- ps_plot_obj()
      base_size <- input$base_size
      if (is.null(base_size) || !is.finite(base_size)) {
        base_size <- 14
      }
      text_size_sample <- max(2.2, base_size / 3.6)
      text_size_cluster <- max(2.0, base_size / 4.1)
      text_size_env_arrow <- max(2.2, base_size / 3.6)
      text_size_env_point <- max(2.0, base_size / 3.9)
      
      if (!is.null(ord$values) && "Eigenvalues" %in% colnames(ord$values)) {
        eigenvalues <- ord$values$Eigenvalues
        total_var <- sum(eigenvalues)
        pc1_percent <- round(eigenvalues[1] / total_var * 100, 2)
        pc2_percent <- round(eigenvalues[2] / total_var * 100, 2)
        x_axis_label <- paste0("PC1 (", pc1_percent, "%)")
        y_axis_label <- paste0("PC2 (", pc2_percent, "%)")
      } else {
        x_axis_label <- "PC1"
        y_axis_label <- "PC2"
      }
      
      if (is.null(plot_shape_var())) {
        p <- phyloseq::plot_ordination(ps_data_for_plot, ord, color = primary_group_var())
      } else {
        p <- phyloseq::plot_ordination(ps_data_for_plot, ord, color = primary_group_var(), shape = plot_shape_var())
      }
      p <- add_sample_points(p)
      p <- p + ggplot2::scale_color_manual(values = primary_color_map())
      
      if (input$show_ellipses) {
        p <- p + ggplot2::stat_ellipse(ggplot2::aes_string(group = primary_group_var()), level = 0.80)
      }
      
      p <- p + ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 14) +
        ggplot2::labs(title = paste0("PCoA - ", distance_label(), " (", input$beta_tax_level, " Level)"),
                      color = primary_group_var(),
                      shape = if (is.null(plot_shape_var())) NULL else plot_shape_var(),
                      x = x_axis_label,
                      y = y_axis_label) +
        ggplot2::theme(
          panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
          plot.title = ggplot2::element_text(size = base_size + 3, face = "bold"),
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          legend.title = ggplot2::element_text(face = "bold")
        )
      
      plot_data <- phyloseq::plot_ordination(ps_data_for_plot, ord, justDF = TRUE)
      if (isTRUE(input$connect_subject_samples)) {
        metadata <- as.data.frame(phyloseq::sample_data(ps_data_for_plot))
        subject_col <- resolve_meta_colname(input$subject_id_var, names(metadata))
        p <- add_subject_pair_lines(p, plot_data, metadata, subject_col, "Axis.1", "Axis.2")
      }
      centroid_df <- NULL
      centroid_line_df <- NULL
      centroid_group <- centroid_group_var()
      if (isTRUE(input$show_centroid_lines) || isTRUE(input$show_centroids)) {
        centroid_df <- build_centroid_df(plot_data, "Axis.1", "Axis.2", centroid_group)
        if (nrow(centroid_df) > 0) {
          centroid_df$CentroidColor <- if (identical(centroid_group, primary_group_var())) {
            unname(primary_color_map()[as.character(centroid_df[[centroid_group]])])
          } else {
            "#333333"
          }
          centroid_df$CentroidColor[is.na(centroid_df$CentroidColor)] <- "#333333"
          if (isTRUE(input$show_centroid_lines)) {
            centroid_line_df <- dplyr::left_join(
              plot_data,
              centroid_df,
              by = centroid_group
            )
          }
        }
      }
      if (isTRUE(input$show_group_hulls)) {
        hull_df <- build_group_hull_df(plot_data, "Axis.1", "Axis.2", primary_group_var())
        if (nrow(hull_df) > 0) {
          hull_df$HullFill <- unname(primary_color_map()[as.character(hull_df[[primary_group_var()]])])
          hull_df$HullFill[is.na(hull_df$HullFill)] <- "#BDBDBD"
          p <- p + ggplot2::geom_polygon(
            data = hull_df,
            mapping = ggplot2::aes_string(x = "Axis.1", y = "Axis.2", group = primary_group_var(), fill = "I(HullFill)"),
            inherit.aes = FALSE,
            alpha = 0.14,
            color = NA,
            show.legend = FALSE
          )
        }
      }
      if (isTRUE(input$show_centroid_lines) && !is.null(centroid_line_df) && nrow(centroid_line_df) > 0) {
        for (group_name in unique(as.character(centroid_df[[centroid_group]]))) {
          group_df <- centroid_line_df[which(centroid_line_df[[centroid_group]] == group_name), , drop = FALSE]
          group_color <- unique(group_df$CentroidColor)
          group_color <- group_color[is.finite(match(group_color, group_color))]
          if (length(group_color) == 0 || is.na(group_color[1])) {
            group_color <- "#333333"
          } else {
            group_color <- group_color[1]
          }
          p <- p + ggplot2::geom_segment(
            data = group_df,
            ggplot2::aes(x = Axis.1, y = Axis.2, xend = x, yend = y),
            inherit.aes = FALSE,
            linewidth = 0.3,
            alpha = 0.45,
            color = group_color
          )
        }
      }
      if (sample_color_mode() == "none" && isTRUE(input$overlay_cluster_colors) && !is.null(cluster_result_val()$result) && !cluster_results_stale()) {
        clu_df <- tryCatch(cluster_lookup(), error = function(e) NULL)
        if (!is.null(clu_df)) {
          plot_data$SampleID <- as.character(plot_data$SampleID)
          plot_data <- dplyr::left_join(plot_data, clu_df, by = "SampleID")
          if ("Cluster" %in% colnames(plot_data)) {
            plot_data <- plot_data[!is.na(plot_data$Cluster), , drop = FALSE]
            if (nrow(plot_data) > 0) {
              cluster_levels <- levels(factor(plot_data$Cluster))
              cluster_colors <- grDevices::hcl.colors(length(cluster_levels), palette = "Dark 3")
              names(cluster_colors) <- cluster_levels
              p <- p +
                ggplot2::geom_point(
                  data = plot_data,
                  mapping = ggplot2::aes(x = Axis.1, y = Axis.2, fill = Cluster),
                  inherit.aes = FALSE,
                  shape = 21,
                  color = "black",
                  stroke = 0.25,
                  size = input$dot_size + 0.2,
                  alpha = 0.85
                ) +
                ggplot2::scale_fill_manual(values = cluster_colors, drop = FALSE, name = "Cluster")
            }
          }
        }
      }
      
      if (input$show_sample_names) {
        if (requireNamespace("ggrepel", quietly = TRUE)) {
          p <- p + ggrepel::geom_text_repel(
            data = plot_data,
            mapping = ggplot2::aes(x = Axis.1, y = Axis.2, label = SampleID),
            color = "black",
            size = text_size_sample,
            box.padding = 0.25,
            point.padding = 0.3,
            max.overlaps = Inf,
            seed = 1001
          )
        } else {
          p <- p + ggplot2::geom_text(
            data = plot_data,
            mapping = ggplot2::aes(x = Axis.1, y = Axis.2, label = SampleID),
            color = "black",
            size = text_size_sample,
            hjust = -0.1,
            vjust = 0.5
          )
        }
      }

      if (isTRUE(input$show_cluster_labels) && !is.null(cluster_result_val()$result) && !cluster_results_stale()) {
        clu_df <- tryCatch(cluster_lookup(), error = function(e) NULL)
        if (!is.null(clu_df)) {
          plot_data$SampleID <- as.character(plot_data$SampleID)
          plot_data <- dplyr::left_join(plot_data, clu_df, by = "SampleID")
          if ("Cluster" %in% colnames(plot_data)) {
            plot_data$ClusterLabel <- ifelse(is.na(plot_data$Cluster), "", paste0("C", plot_data$Cluster))
            p <- p + ggplot2::geom_text(
              data = plot_data,
              mapping = ggplot2::aes(x = Axis.1, y = Axis.2, label = ClusterLabel),
              color = "black", size = text_size_cluster, vjust = -0.8, show.legend = FALSE
            )
          }
        }
      }

      if (isTRUE(input$show_envfit_vectors) && isTRUE(input$run_envfit > 0) && !envfit_results_stale()) {
        vec_obj <- display_envfit_result()
        vec_df <- if (is.null(vec_obj)) NULL else vec_obj$pcoa
        if (!is.null(vec_df) && nrow(vec_df) > 0) {
          x_rng <- range(plot_data$Axis.1, na.rm = TRUE)
          y_rng <- range(plot_data$Axis.2, na.rm = TRUE)
          x_pad <- ifelse(is.finite(diff(x_rng)) && diff(x_rng) > 0, diff(x_rng) * 0.02, 0)
          y_pad <- ifelse(is.finite(diff(y_rng)) && diff(y_rng) > 0, diff(y_rng) * 0.02, 0)
          x_min <- x_rng[1] + x_pad
          x_max <- x_rng[2] - x_pad
          y_min <- y_rng[1] + y_pad
          y_max <- y_rng[2] - y_pad

          taxa_flag <- if ("is_taxa" %in% colnames(vec_df)) as.logical(vec_df$is_taxa) else rep(FALSE, nrow(vec_df))
          taxa_flag[is.na(taxa_flag)] <- FALSE
          vec_arrow <- vec_df[!taxa_flag, , drop = FALSE]
          vec_taxa <- vec_df[taxa_flag, , drop = FALSE]

          if (nrow(vec_arrow) > 0) {
            vec_arrow$xend_plot <- pmin(pmax(vec_arrow$xend, x_min), x_max)
            vec_arrow$yend_plot <- pmin(pmax(vec_arrow$yend, y_min), y_max)
            p <- p +
              ggplot2::geom_point(
                data = data.frame(x0 = 0, y0 = 0),
                ggplot2::aes(x = x0, y = y0),
                inherit.aes = FALSE,
                shape = 21,
                fill = "#2E7D32",
                color = "white",
                stroke = 0.4,
                size = 2.6
              ) +
              ggplot2::geom_segment(
                data = vec_arrow,
                ggplot2::aes(x = x, y = y, xend = xend_plot, yend = yend_plot),
                inherit.aes = FALSE,
                arrow = grid::arrow(length = grid::unit(0.18, "cm")),
                color = "#2E7D32",
                linewidth = 0.6
              )
            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_text_repel(
                data = vec_arrow,
                ggplot2::aes(x = xend_plot, y = yend_plot, label = label),
                inherit.aes = FALSE,
                color = "#1B5E20",
                size = text_size_env_arrow,
                fontface = "bold",
                min.segment.length = 0,
                box.padding = 0.2,
                point.padding = 0.15,
                max.overlaps = Inf
              )
            } else {
              p <- p + ggplot2::geom_text(
                data = vec_arrow,
                ggplot2::aes(x = xend_plot, y = yend_plot, label = label),
                inherit.aes = FALSE,
                color = "#1B5E20",
                size = text_size_env_arrow,
                fontface = "bold",
                hjust = -0.05,
                check_overlap = TRUE
              )
            }
          }

          if (nrow(vec_taxa) > 0) {
            vec_taxa$x_plot <- pmin(pmax(vec_taxa$xend, x_min), x_max)
            vec_taxa$y_plot <- pmin(pmax(vec_taxa$yend, y_min), y_max)
            taxa_repel_df <- data.frame(
              x_plot = vec_taxa$x_plot,
              y_plot = vec_taxa$y_plot,
              label = vec_taxa$label,
              repel_point_size = 1,
              stringsAsFactors = FALSE
            )
            if (isTRUE(input$show_centroids) && !is.null(centroid_df) && nrow(centroid_df) > 0) {
              taxa_repel_df <- dplyr::bind_rows(
                taxa_repel_df,
                data.frame(
                  x_plot = centroid_df$x,
                  y_plot = centroid_df$y,
                  label = "",
                  repel_point_size = 12,
                  stringsAsFactors = FALSE
                )
              )
            }

            p <- p +
              ggplot2::geom_segment(
                data = vec_taxa,
                ggplot2::aes(x = 0, y = 0, xend = x_plot, yend = y_plot),
                inherit.aes = FALSE,
                arrow = grid::arrow(length = grid::unit(0.22, "cm")),
                color = "#7B1FA2",
                linewidth = 0.9
              )
            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_label_repel(
                data = taxa_repel_df,
                ggplot2::aes(
                  x = x_plot,
                  y = y_plot,
                  label = label,
                  point.size = repel_point_size
                ),
                inherit.aes = FALSE,
                show.legend = FALSE,
                color = "#4A148C",
                fill = "white",
                size = text_size_env_point,
                fontface = "bold",
                label.size = 0.25,
                min.segment.length = 0,
                box.padding = 0.3,
                point.padding = 0.25,
                max.overlaps = Inf,
                seed = 1002
              )
            } else {
              p <- p + ggplot2::geom_label(
                data = vec_taxa,
                ggplot2::aes(x = x_plot, y = y_plot, label = label),
                inherit.aes = FALSE,
                color = "#4A148C",
                fill = "white",
                size = text_size_env_point,
                fontface = "bold",
                label.size = 0.25,
                hjust = -0.05,
                vjust = -0.2
              )
            }
          }
        }
      }
      
      
      p <- add_centroid_labels(p, centroid_df, text_size_sample)
      limits <- axis_limits()
      if (!is.null(limits$x) || !is.null(limits$y)) {
        p <- p + ggplot2::coord_cartesian(xlim = limits$x, ylim = limits$y)
      }
      
      return(p)
    })
    
    add_marginal_density <- function(p) {
      if (!isTRUE(input$show_marginal_density)) return(p)
      secondary <- plot_shape_var()
      use_secondary <- identical(input$density_group, "secondary") &&
        !is.null(secondary) && secondary %in% names(p$data)
      group_var <- if (use_secondary) secondary else primary_group_var()
      add_ordination_marginal_density(p, group_var, use_secondary, input$primary_color_palette)
    }

    output$pcoa_plot_out <- renderPlot({
      tryCatch(
        {
          plot <- add_marginal_density(pcoa_plot_reactive())
          if (inherits(plot, "gtable")) grid::grid.draw(plot) else plot
        },
        error = function(e) {
          msg <- conditionMessage(e)
          if (grepl("No samples are currently selected|at least one sample", msg, ignore.case = TRUE)) {
            graphics::plot.new()
            graphics::text(
              0.5, 0.5,
              "No samples are currently selected.\nPlease select at least one sample in Preprocessing.",
              cex = 0.85
            )
          } else {
            graphics::plot.new()
            graphics::text(
              0.5, 0.5,
              paste0("PCoA plot is not ready yet. Please wait...\n", msg),
              cex = 0.85
            )
          }
        }
      )
    })
    
    run_beta_nmds <- function(ps) {
      distance <- ordination_distance()
      if (inherits(distance, "dist")) {
        # phyloseq::ordinate() drops NMDS settings when given a distance object.
        return(vegan::metaMDS(distance, k = nmds_dimensions, trymax = nmds_trymax))
      }
      phyloseq::ordinate(
        ps,
        method = "NMDS",
        distance = distance,
        k = nmds_dimensions,
        trymax = nmds_trymax
      )
    }

    nmds_ordination_reactive <- reactive({
      req(ps_normalized_local(), dist_method())
      redraw_index <- if (is.null(input$redraw_nmds)) 0L else as.integer(input$redraw_nmds)
      set.seed(42L + redraw_index)
      run_beta_nmds(ps_normalized_local())
    })

    nmds_run_info <- reactive({
      ord <- nmds_ordination_reactive()
      points_mat <- ord$points
      dims <- if (!is.null(points_mat) && !is.null(dim(points_mat)) && length(dim(points_mat)) >= 2) {
        ncol(points_mat)
      } else {
        nmds_dimensions
      }
      stress <- suppressWarnings(as.numeric(ord$stress))
      if (length(stress) != 1 || is.na(stress)) stress <- NA_real_
      tries <- suppressWarnings(as.integer(ord$tries))
      if (length(tries) != 1 || is.na(tries)) tries <- NA_integer_
      converged <- ord$converged
      convergence_label <- if (is.null(converged)) {
        "not reported"
      } else if (is.logical(converged)) {
        if (isTRUE(converged)) "converged" else "not converged"
      } else if (is.numeric(converged)) {
        if (is.finite(converged) && converged > 0) {
          paste0("best solution repeated ", as.integer(converged), " time(s)")
        } else {
          "not reported"
        }
      } else {
        as.character(converged)
      }
      list(
        dimensions = dims,
        stress = stress,
        tries = tries,
        trymax = nmds_trymax,
        convergence = convergence_label
      )
    })
    
    nmds_plot_reactive <- reactive({
      req(ps_plot_obj(), primary_group_var(), ord <- nmds_ordination_reactive(), input$dot_size)
      ps_data_for_plot <- ps_plot_obj()
      base_size <- input$base_size
      if (is.null(base_size) || !is.finite(base_size)) {
        base_size <- 14
      }
      text_size_sample <- max(2.2, base_size / 3.6)
      text_size_cluster <- max(2.0, base_size / 4.1)
      text_size_env_arrow <- max(2.2, base_size / 3.6)
      text_size_env_point <- max(2.0, base_size / 3.9)
      
      if (is.null(plot_shape_var())) {
        p <- phyloseq::plot_ordination(ps_data_for_plot, ord, color = primary_group_var())
      } else {
        p <- phyloseq::plot_ordination(ps_data_for_plot, ord, color = primary_group_var(), shape = plot_shape_var())
      }
      p <- add_sample_points(p)
      p <- p + ggplot2::scale_color_manual(values = primary_color_map())
      
      if (input$show_ellipses) {
        p <- p + ggplot2::stat_ellipse(ggplot2::aes_string(group = primary_group_var()), level = 0.80)
      }
      
      p <- p + ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 14) +
        ggplot2::labs(title = paste0("NMDS - ", distance_label(), " (", input$beta_tax_level, " Level, Stress: ", round(ord$stress, 3), ")"),
                      color = primary_group_var(),
                      shape = if (is.null(plot_shape_var())) NULL else plot_shape_var()) +
        ggplot2::theme(
          panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
          plot.title = ggplot2::element_text(size = base_size + 3, face = "bold"),
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          legend.title = ggplot2::element_text(face = "bold")
        )
      
      plot_data <- phyloseq::plot_ordination(ps_data_for_plot, ord, justDF = TRUE)
      if (isTRUE(input$connect_subject_samples)) {
        metadata <- as.data.frame(phyloseq::sample_data(ps_data_for_plot))
        subject_col <- resolve_meta_colname(input$subject_id_var, names(metadata))
        p <- add_subject_pair_lines(p, plot_data, metadata, subject_col, "NMDS1", "NMDS2")
      }
      centroid_df <- NULL
      centroid_line_df <- NULL
      centroid_group <- centroid_group_var()
      if (isTRUE(input$show_centroid_lines) || isTRUE(input$show_centroids)) {
        centroid_df <- build_centroid_df(plot_data, "NMDS1", "NMDS2", centroid_group)
        if (nrow(centroid_df) > 0) {
          centroid_df$CentroidColor <- if (identical(centroid_group, primary_group_var())) {
            unname(primary_color_map()[as.character(centroid_df[[centroid_group]])])
          } else {
            "#333333"
          }
          centroid_df$CentroidColor[is.na(centroid_df$CentroidColor)] <- "#333333"
          if (isTRUE(input$show_centroid_lines)) {
            centroid_line_df <- dplyr::left_join(
              plot_data,
              centroid_df,
              by = centroid_group
            )
          }
        }
      }
      if (isTRUE(input$show_group_hulls)) {
        hull_df <- build_group_hull_df(plot_data, "NMDS1", "NMDS2", primary_group_var())
        if (nrow(hull_df) > 0) {
          hull_df$HullFill <- unname(primary_color_map()[as.character(hull_df[[primary_group_var()]])])
          hull_df$HullFill[is.na(hull_df$HullFill)] <- "#BDBDBD"
          p <- p + ggplot2::geom_polygon(
            data = hull_df,
            mapping = ggplot2::aes_string(x = "NMDS1", y = "NMDS2", group = primary_group_var(), fill = "I(HullFill)"),
            inherit.aes = FALSE,
            alpha = 0.14,
            color = NA,
            show.legend = FALSE
          )
        }
      }
      if (isTRUE(input$show_centroid_lines) && !is.null(centroid_line_df) && nrow(centroid_line_df) > 0) {
        for (group_name in unique(as.character(centroid_df[[centroid_group]]))) {
          group_df <- centroid_line_df[which(centroid_line_df[[centroid_group]] == group_name), , drop = FALSE]
          group_color <- unique(group_df$CentroidColor)
          if (length(group_color) == 0 || is.na(group_color[1])) {
            group_color <- "#333333"
          } else {
            group_color <- group_color[1]
          }
          p <- p + ggplot2::geom_segment(
            data = group_df,
            ggplot2::aes(x = NMDS1, y = NMDS2, xend = x, yend = y),
            inherit.aes = FALSE,
            linewidth = 0.3,
            alpha = 0.45,
            color = group_color
          )
        }
      }
      if (sample_color_mode() == "none" && isTRUE(input$overlay_cluster_colors) && !is.null(cluster_result_val()$result) && !cluster_results_stale()) {
        clu_df <- tryCatch(cluster_lookup(), error = function(e) NULL)
        if (!is.null(clu_df)) {
          plot_data$SampleID <- as.character(plot_data$SampleID)
          plot_data <- dplyr::left_join(plot_data, clu_df, by = "SampleID")
          if ("Cluster" %in% colnames(plot_data)) {
            plot_data <- plot_data[!is.na(plot_data$Cluster), , drop = FALSE]
            if (nrow(plot_data) > 0) {
              cluster_levels <- levels(factor(plot_data$Cluster))
              cluster_colors <- grDevices::hcl.colors(length(cluster_levels), palette = "Dark 3")
              names(cluster_colors) <- cluster_levels
              p <- p +
                ggplot2::geom_point(
                  data = plot_data,
                  mapping = ggplot2::aes(x = NMDS1, y = NMDS2, fill = Cluster),
                  inherit.aes = FALSE,
                  shape = 21,
                  color = "black",
                  stroke = 0.25,
                  size = input$dot_size + 0.2,
                  alpha = 0.85
                ) +
                ggplot2::scale_fill_manual(values = cluster_colors, drop = FALSE, name = "Cluster")
            }
          }
        }
      }
      
      if (input$show_sample_names) {
        if (requireNamespace("ggrepel", quietly = TRUE)) {
          p <- p + ggrepel::geom_text_repel(
            data = plot_data,
            mapping = ggplot2::aes(x = NMDS1, y = NMDS2, label = SampleID),
            color = "black",
            size = text_size_sample,
            box.padding = 0.25,
            point.padding = 0.3,
            max.overlaps = Inf,
            seed = 1001
          )
        } else {
          p <- p + ggplot2::geom_text(
            data = plot_data,
            mapping = ggplot2::aes(x = NMDS1, y = NMDS2, label = SampleID),
            color = "black",
            size = text_size_sample,
            hjust = -0.1,
            vjust = 0.5
          )
        }
      }

      if (isTRUE(input$show_cluster_labels) && !is.null(cluster_result_val()$result) && !cluster_results_stale()) {
        clu_df <- tryCatch(cluster_lookup(), error = function(e) NULL)
        if (!is.null(clu_df)) {
          plot_data$SampleID <- as.character(plot_data$SampleID)
          plot_data <- dplyr::left_join(plot_data, clu_df, by = "SampleID")
          if ("Cluster" %in% colnames(plot_data)) {
            plot_data$ClusterLabel <- ifelse(is.na(plot_data$Cluster), "", paste0("C", plot_data$Cluster))
            p <- p + ggplot2::geom_text(
              data = plot_data,
              mapping = ggplot2::aes(x = NMDS1, y = NMDS2, label = ClusterLabel),
              color = "black", size = text_size_cluster, vjust = -0.8, show.legend = FALSE
            )
          }
        }
      }

      if (isTRUE(input$show_envfit_vectors) && isTRUE(input$run_envfit > 0) && !envfit_results_stale()) {
        vec_obj <- display_envfit_result()
        vec_df <- if (is.null(vec_obj)) NULL else vec_obj$nmds
        if (!is.null(vec_df) && nrow(vec_df) > 0) {
          x_rng <- range(plot_data$NMDS1, na.rm = TRUE)
          y_rng <- range(plot_data$NMDS2, na.rm = TRUE)
          x_pad <- ifelse(is.finite(diff(x_rng)) && diff(x_rng) > 0, diff(x_rng) * 0.02, 0)
          y_pad <- ifelse(is.finite(diff(y_rng)) && diff(y_rng) > 0, diff(y_rng) * 0.02, 0)
          x_min <- x_rng[1] + x_pad
          x_max <- x_rng[2] - x_pad
          y_min <- y_rng[1] + y_pad
          y_max <- y_rng[2] - y_pad

          taxa_flag <- if ("is_taxa" %in% colnames(vec_df)) as.logical(vec_df$is_taxa) else rep(FALSE, nrow(vec_df))
          taxa_flag[is.na(taxa_flag)] <- FALSE
          vec_arrow <- vec_df[!taxa_flag, , drop = FALSE]
          vec_taxa <- vec_df[taxa_flag, , drop = FALSE]

          if (nrow(vec_arrow) > 0) {
            vec_arrow$xend_plot <- pmin(pmax(vec_arrow$xend, x_min), x_max)
            vec_arrow$yend_plot <- pmin(pmax(vec_arrow$yend, y_min), y_max)
            p <- p +
              ggplot2::geom_point(
                data = data.frame(x0 = 0, y0 = 0),
                ggplot2::aes(x = x0, y = y0),
                inherit.aes = FALSE,
                shape = 21,
                fill = "#2E7D32",
                color = "white",
                stroke = 0.4,
                size = 2.6
              ) +
              ggplot2::geom_segment(
                data = vec_arrow,
                ggplot2::aes(x = x, y = y, xend = xend_plot, yend = yend_plot),
                inherit.aes = FALSE,
                arrow = grid::arrow(length = grid::unit(0.18, "cm")),
                color = "#2E7D32",
                linewidth = 0.6
              )
            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_text_repel(
                data = vec_arrow,
                ggplot2::aes(x = xend_plot, y = yend_plot, label = label),
                inherit.aes = FALSE,
                color = "#1B5E20",
                size = text_size_env_arrow,
                fontface = "bold",
                min.segment.length = 0,
                box.padding = 0.2,
                point.padding = 0.15,
                max.overlaps = Inf
              )
            } else {
              p <- p + ggplot2::geom_text(
                data = vec_arrow,
                ggplot2::aes(x = xend_plot, y = yend_plot, label = label),
                inherit.aes = FALSE,
                color = "#1B5E20",
                size = text_size_env_arrow,
                fontface = "bold",
                hjust = -0.05,
                check_overlap = TRUE
              )
            }
          }

          if (nrow(vec_taxa) > 0) {
            vec_taxa$x_plot <- pmin(pmax(vec_taxa$xend, x_min), x_max)
            vec_taxa$y_plot <- pmin(pmax(vec_taxa$yend, y_min), y_max)
            taxa_repel_df <- data.frame(
              x_plot = vec_taxa$x_plot,
              y_plot = vec_taxa$y_plot,
              label = vec_taxa$label,
              repel_point_size = 1,
              stringsAsFactors = FALSE
            )
            if (isTRUE(input$show_centroids) && !is.null(centroid_df) && nrow(centroid_df) > 0) {
              taxa_repel_df <- dplyr::bind_rows(
                taxa_repel_df,
                data.frame(
                  x_plot = centroid_df$x,
                  y_plot = centroid_df$y,
                  label = "",
                  repel_point_size = 12,
                  stringsAsFactors = FALSE
                )
              )
            }

            p <- p +
              ggplot2::geom_segment(
                data = vec_taxa,
                ggplot2::aes(x = 0, y = 0, xend = x_plot, yend = y_plot),
                inherit.aes = FALSE,
                arrow = grid::arrow(length = grid::unit(0.22, "cm")),
                color = "#7B1FA2",
                linewidth = 0.9
              )
            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_label_repel(
                data = taxa_repel_df,
                ggplot2::aes(
                  x = x_plot,
                  y = y_plot,
                  label = label,
                  point.size = repel_point_size
                ),
                inherit.aes = FALSE,
                show.legend = FALSE,
                color = "#4A148C",
                fill = "white",
                size = text_size_env_point,
                fontface = "bold",
                label.size = 0.25,
                min.segment.length = 0,
                box.padding = 0.3,
                point.padding = 0.25,
                max.overlaps = Inf,
                seed = 1002
              )
            } else {
              p <- p + ggplot2::geom_label(
                data = vec_taxa,
                ggplot2::aes(x = x_plot, y = y_plot, label = label),
                inherit.aes = FALSE,
                color = "#4A148C",
                fill = "white",
                size = text_size_env_point,
                fontface = "bold",
                label.size = 0.25,
                hjust = -0.05,
                vjust = -0.2
              )
            }
          }
        }
      }
      
      
      p <- add_centroid_labels(p, centroid_df, text_size_sample)
      limits <- axis_limits()
      if (!is.null(limits$x) || !is.null(limits$y)) {
        p <- p + ggplot2::coord_cartesian(xlim = limits$x, ylim = limits$y)
      }
      
      return(p)
    })
    
    nmds_legend_info <- reactiveVal(NULL)

    output$nmds_plot_out <- renderPlot({
      tryCatch(
        {
          plot <- nmds_plot_reactive()
          nmds_legend_info(tryCatch(nmds_run_info(), error = function(e) NULL))
          plot <- add_marginal_density(plot)
          if (inherits(plot, "gtable")) grid::grid.draw(plot) else plot
        },
        error = function(e) {
          nmds_legend_info(NULL)
          msg <- conditionMessage(e)
          if (grepl("No samples are currently selected|at least one sample", msg, ignore.case = TRUE)) {
            graphics::plot.new()
            graphics::text(
              0.5, 0.5,
              "No samples are currently selected.\nPlease select at least one sample in Preprocessing.",
              cex = 0.85
            )
          } else {
            graphics::plot.new()
            graphics::text(
              0.5, 0.5,
              paste0("NMDS plot is not ready yet. Please wait...\n", msg),
              cex = 0.85
            )
          }
        }
      )
    })
    
    output$download_beta_plot <- downloadHandler(
      filename = function() {
        paste0(req(input$analysis_method), "_", gsub("-", "", distance_label()),
               "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png")
      },
      content = function(file) {
        method <- req(input$analysis_method)
        plot <- if (identical(method, "NMDS")) nmds_plot_reactive() else pcoa_plot_reactive()
        plot <- add_marginal_density(plot)
        width_in <- input$plot_width_px / 72
        height_in <- input$plot_height_px / 72
        ggplot2::ggsave(file, plot = plot, device = "png",
                        width = width_in, height = height_in, units = "in", dpi = 300)
      }
    )
    
    beta_test_group_var <- reactive({
      secondary_col <- secondary_group_var()
      if (!is.null(secondary_col) && !identical(secondary_col, "None")) {
        secondary_col
      } else {
        primary_group_var()
      }
    })

    permanova_covariate_choices <- reactive({
      req(ps_obj(), beta_test_group_var())
      columns <- colnames(phyloseq::sample_data(ps_obj()))
      sample_ids <- columns[gsub("[^a-z0-9]", "", tolower(columns)) == "sampleid"]
      subject_id <- resolve_meta_colname(input$subject_id_var, columns)
      setdiff(columns, c(sample_ids, beta_test_group_var(), subject_id))
    })

    observe({
      choices <- permanova_covariate_choices()
      selected <- isolate(input$permanova_covariates)
      updateSelectizeInput(session, "permanova_covariates", choices = choices,
                           selected = intersect(selected, choices), server = TRUE)
    })

    adjusted_permanova <- function(dist, metadata, group_var, covariates) {
      variables <- c(group_var, covariates)
      model_data <- metadata[attr(dist, "Labels"), variables, drop = FALSE]
      keep <- complete.cases(model_data)
      for (column in model_data) {
        valid <- if (is.numeric(column)) is.finite(column) else nzchar(trimws(as.character(column)))
        keep <- keep & valid
      }
      model_data <- droplevels(model_data[keep, , drop = FALSE])
      valid_terms <- vapply(model_data, function(column) length(unique(column)) >= 2L, logical(1))
      validate(need(all(valid_terms), paste(
        "At least two observed values are required for each model variable:",
        paste(variables[!valid_terms], collapse = ", ")
      )))
      if (!all(keep)) {
        dist <- stats::as.dist(as.matrix(dist)[keep, keep, drop = FALSE])
      }
      validate(need(all(is.finite(dist)) && any(dist > 0),
                    "Adjusted PERMANOVA requires finite distances with some variation."))

      # Internal names allow metadata labels with spaces or punctuation.
      terms <- c("Group", paste0("Covariate", seq_along(covariates)))
      names(model_data) <- terms
      formula <- stats::reformulate(terms, response = "dist")
      design <- stats::model.matrix(stats::delete.response(stats::terms(formula)), data = model_data)
      validate(
        need(qr(design)$rank == ncol(design),
             "Some model variables are confounded or redundant. Select a different set of covariates."),
        need(nrow(design) > ncol(design),
             "There are too few complete samples for this model. Select fewer covariates.")
      )
      permutations <- withr::with_seed(42L, permute::shuffleSet(nrow(model_data), nset = 999))
      statistics <- c("R2", "F", "Pr(>F)")
      test <- vegan::adonis2(formula, data = model_data, permutations = permutations, by = "margin")
      results <- test[terms, statistics, drop = FALSE]
      validate(need(all(is.finite(as.matrix(results))),
                    "The adjusted model could not produce finite test results."))
      unadjusted <- vegan::adonis2(dist ~ Group, data = model_data, permutations = permutations)
      comparison <- rbind(Unadjusted = unadjusted["Model", statistics, drop = FALSE],
                          Adjusted = results["Group", , drop = FALSE])
      rownames(comparison) <- c("Unadjusted", "Adjusted")
      list(grouping_var = group_var, variables = variables, results = results, comparison = comparison,
           n = sum(keep), n_excluded = sum(!keep), n_permutations = nrow(permutations))
    }

    permanova_reactive <- reactive({
      req(data_prepared(), primary_group_var())
      data <- data_prepared()
      
      if (!requireNamespace("vegan", quietly = TRUE)) {
        stop("The 'vegan' package is required for PERMANOVA. Please install it.")
      }

      metadata <- data$metadata
      x_axis_col <- beta_test_group_var()
      if (isTRUE(input$permanova_adjust) && !isTRUE(input$enable_within_subject_pairing)) {
        covariates <- intersect(input$permanova_covariates, permanova_covariate_choices())
        validate(need(length(covariates) > 0L, "Select at least one covariate for adjusted PERMANOVA."))
        sample_data <- phyloseq::sample_data(ps_obj())
        metadata_original <- as(sample_data, "data.frame")
        names(metadata_original) <- colnames(sample_data)
        return(adjusted_permanova(data$dist_mat, metadata_original, x_axis_col, covariates))
      }
      subject_col <- if (isTRUE(input$enable_within_subject_pairing)) resolve_meta_colname(input$subject_id_var, colnames(metadata)) else NULL
      set.seed(42L)

      if (isTRUE(paired_ready()) && !is.null(subject_col) && subject_col %in% colnames(metadata)) {
        permanova_formula <- as.formula(paste("data$dist_mat ~", x_axis_col))
        permanova_result <- vegan::adonis2(
          permanova_formula,
          data = metadata,
          permutations = 999,
          strata = metadata[[subject_col]]
        )
      } else {
        permanova_formula <- as.formula(paste("data$dist_mat ~", x_axis_col))
        permanova_result <- vegan::adonis2(
          permanova_formula,
          data = metadata,
          permutations = 999
        )
      }
      
      R2 <- permanova_result$R2[[1]]
      Pval <- permanova_result$`Pr(>F)`[[1]]
      
      list(
        R2 = R2,
        Pval = Pval,
        n = nrow(metadata),
        paired = isTRUE(paired_ready()),
        pairing_var = if (isTRUE(paired_ready()) && !is.null(subject_col)) subject_col else NULL,
        grouping_var = x_axis_col
      )
    })

    permdisp_data <- reactive({
      req(isTRUE(input$show_permdisp))
      data <- data_prepared()
      group_var <- beta_test_group_var()
      dist <- data$dist_mat
      sample_ids <- attr(dist, "Labels")
      group <- data$metadata[sample_ids, group_var]
      keep <- !is.na(group) & nzchar(trimws(as.character(group)))
      group <- droplevels(factor(group[keep]))
      list(group_var = group_var, group = group, group_sizes = table(group),
           dist = dist, keep = keep)
    })

    output$pairwise_permdisp_control <- renderUI({
      req(!isTRUE(input$enable_within_subject_pairing))
      data <- permdisp_data()
      req(length(data$group_sizes) >= 3L, all(data$group_sizes >= 2L))
      checkboxInput(session$ns("run_pairwise_permdisp"), "Run pairwise comparisons",
                    value = isTRUE(isolate(input$run_pairwise_permdisp)))
    })

    permdisp_reactive <- reactive({
      data <- permdisp_data()
      group_sizes <- data$group_sizes
      validate(
        need(length(group_sizes) >= 2L, "PERMDISP requires at least two groups."),
        need(all(group_sizes >= 2L), "PERMDISP requires at least two samples in each group.")
      )
      dist <- data$dist
      keep <- data$keep
      if (!all(keep)) {
        dist <- stats::as.dist(as.matrix(dist)[keep, keep, drop = FALSE])
      }
      validate(need(all(is.finite(dist)), "PERMDISP requires finite sample distances."))
      dispersion <- vegan::betadisper(dist, data$group, type = "median")
      repeated <- isTRUE(input$enable_within_subject_pairing)
      list(
        group_var = data$group_var, group_sizes = group_sizes, repeated = repeated,
        points = data.frame(Group = data$group, Distance = unname(dispersion$distances)),
        dispersion = dispersion
      )
    })

    permdisp_test <- reactive({
      result <- permdisp_reactive()
      if (result$repeated || length(unique(result$dispersion$distances)) <= 1L) {
        return(NULL)
      }
      pairwise <- length(result$group_sizes) >= 3L && isTRUE(input$run_pairwise_permdisp)
      withr::with_seed(42L, vegan::permutest(result$dispersion, pairwise = pairwise,
                                           permutations = 999))
    })

    output$permdisp_results_out <- renderUI({
      result <- permdisp_reactive()
      permutation_test <- permdisp_test()
      test <- permutation_test$tab
      test_summary <- if (result$repeated) {
        "Within-subject pairing is enabled. Only descriptive dispersion is shown."
      } else if (is.null(test) || !is.finite(test[1L, "F"]) || !is.finite(test[1L, "Pr(>F)"])) {
        "The permutation test could not produce a finite result."
      } else {
        sprintf("Permutations: %d | F: %.3f | p-value: %.4g",
                test[1L, "N.Perm"], test[1L, "F"], test[1L, "Pr(>F)"])
      }
      tagList(
        tags$div(tags$strong("Grouping variable: "), result$group_var),
        tags$div(tags$strong("Distance metric: "), distance_label()),
        tags$div(tags$strong("Taxonomic level: "), input$beta_tax_level),
        tags$div(tags$strong("Samples: "), nrow(result$points)),
        tags$div(test_summary),
        plotOutput(session$ns("permdisp_plot"), height = "300px"),
        uiOutput(session$ns("pairwise_permdisp_results"))
      )
    })

    output$pairwise_permdisp_results <- renderUI({
      test <- permdisp_test()
      p <- unname(test$pairwise$permuted)
      req(length(p) > 0L)
      group_sizes <- permdisp_reactive()$group_sizes
      pairs <- combn(test$groups, 2L)
      tested <- is.finite(p)
      adjusted_p <- rep(NA_real_, length(p))
      adjusted_p[tested] <- stats::p.adjust(p[tested], method = "holm")
      headers <- c("Group A", "Group B", "n A", "n B", "Permutation p-value",
                   "Holm-adjusted p-value")
      tags$div(
        tags$hr(),
        tags$p(sprintf("Pairwise PERMDISP without covariate adjustment. Holm correction across %d tested pairs.",
                       sum(tested))),
        tags$div(style = "overflow-x: auto;",
          tags$table(class = "table table-sm",
            tags$thead(tags$tr(lapply(headers, tags$th))),
            tags$tbody(lapply(order(adjusted_p), function(i) {
              groups <- pairs[, i]
              tags$tr(
                tags$td(groups[1L]), tags$td(groups[2L]),
                tags$td(as.integer(group_sizes[groups[1L]])),
                tags$td(as.integer(group_sizes[groups[2L]])),
                tags$td(if (tested[i]) format(p[i], digits = 4) else "Unavailable"),
                tags$td(if (tested[i]) format(adjusted_p[i], digits = 4) else "Unavailable")
              )
            }))
          )
        )
      )
    })

    output$permdisp_plot <- renderPlot({
      result <- permdisp_reactive()
      result$points$Group <- plot_order_factor(result$points$Group, result$group_var, plot_order())
      colors <- if (identical(result$group_var, primary_group_var())) {
        primary_color_map()
      } else {
        setNames(group_plot_colors(length(result$group_sizes), input$primary_color_palette),
                 names(result$group_sizes))
      }
      ggplot2::ggplot(result$points, ggplot2::aes(Group, Distance, fill = Group)) +
        ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7) +
        ggplot2::geom_point(
          shape = 21, colour = "#262626", size = 2,
          position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 42)
        ) +
        ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::scale_x_discrete(labels = function(groups) {
          paste0(groups, "\n(n = ", result$group_sizes[groups], ")")
        }) +
        ggplot2::labs(x = result$group_var, y = "Distance to group spatial median") +
        ggplot2::theme_bw() +
          plot_axis_label_theme(input$base_size, 14)
    })
    
    pairwise_permanova_data <- reactive({
      req(data_prepared(), beta_test_group_var())
      data <- data_prepared()
      group_var <- beta_test_group_var()
      covariates <- character()
      metadata <- data$metadata
      if (isTRUE(input$permanova_adjust)) {
        covariates <- intersect(input$permanova_covariates, permanova_covariate_choices())
        sample_data <- phyloseq::sample_data(ps_obj())
        metadata <- as(sample_data, "data.frame")
        names(metadata) <- colnames(sample_data)
      }
      model_data <- metadata[attr(data$dist_mat, "Labels"), c(group_var, covariates), drop = FALSE]
      if (length(covariates)) names(model_data)[-1L] <- paste0("Covariate", seq_along(covariates))
      names(model_data)[1L] <- "Group"
      keep <- complete.cases(model_data)
      for (column in model_data) {
        keep <- keep & if (is.numeric(column)) is.finite(column) else nzchar(trimws(as.character(column)))
      }
      model_data <- droplevels(model_data[keep, , drop = FALSE])
      model_data$Group <- factor(model_data$Group)
      list(model_data = model_data, dist = data$dist_mat, adjusted = length(covariates) > 0L)
    })

    output$pairwise_permanova_control <- renderUI({
      if (isTRUE(input$enable_within_subject_pairing)) {
        return(tags$small("Pairwise PERMANOVA is available for unpaired analyses."))
      }
      data <- pairwise_permanova_data()
      if (isTRUE(input$permanova_adjust) && !data$adjusted) {
        return(NULL)
      }
      if (nlevels(data$model_data$Group) < 3L) {
        return(tags$small("Pairwise comparisons require at least three groups with complete data."))
      }
      checkboxInput(session$ns("run_pairwise_permanova"), "Run pairwise comparisons",
                    value = isTRUE(isolate(input$run_pairwise_permanova)))
    })

    output$pairwise_permanova_results <- renderUI({
      req(isTRUE(input$run_pairwise_permanova), !isTRUE(input$enable_within_subject_pairing))
      data <- pairwise_permanova_data()
      groups <- levels(data$model_data$Group)
      req(length(groups) >= 3L, !isTRUE(input$permanova_adjust) || data$adjusted)
      distance_matrix <- as.matrix(data$dist)
      rows <- lapply(combn(groups, 2L, simplify = FALSE), function(pair) {
        model_data <- droplevels(data$model_data[data$model_data$Group %in% pair, , drop = FALSE])
        counts <- table(model_data$Group)
        row <- data.frame(Group_A = pair[1], Group_B = pair[2], n_A = unname(counts[1]),
                          n_B = unname(counts[2]), F = NA_real_, R2 = NA_real_,
                          p = NA_real_, status = "")
        if (any(counts < 2L)) {
          row$status <- "Each group needs at least two samples."
          return(row)
        }
        ids <- rownames(model_data)
        dist <- stats::as.dist(distance_matrix[ids, ids, drop = FALSE])
        if (!all(is.finite(dist)) || !any(dist > 0)) {
          row$status <- "Distances must be finite and show variation."
          return(row)
        }
        fit <- tryCatch({
          if (any(vapply(model_data, function(column) length(unique(column)) < 2L, logical(1)))) {
            stop("A model variable has no variation in this pair.")
          }
          design <- stats::model.matrix(stats::reformulate(names(model_data)), model_data)
          if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
            stop("The model is confounded or has too few samples.")
          }
          permutations <- withr::with_seed(42L, permute::shuffleSet(nrow(model_data), nset = 999))
          if (nrow(permutations) < 1L) stop("No permutations are available.")
          formula <- stats::reformulate(names(model_data), response = "dist")
          result <- vegan::adonis2(formula, data = model_data, permutations = permutations,
                                   by = if (data$adjusted) "margin" else NULL)
          values <- unlist(result[if (data$adjusted) "Group" else "Model", c("F", "R2", "Pr(>F)")])
          if (!all(is.finite(values))) stop("The model did not produce finite test statistics.")
          values
        }, error = identity)
        if (inherits(fit, "error")) {
          row$status <- conditionMessage(fit)
        } else {
          row$F <- fit[[1]]
          row$R2 <- fit[[2]]
          row$p <- fit[[3]]
        }
        row
      })
      results <- do.call(rbind, rows)
      tested <- is.finite(results$p)
      results$adjusted_p <- NA_real_
      results$adjusted_p[tested] <- stats::p.adjust(results$p[tested], method = "holm")
      results <- results[order(results$adjusted_p), ]
      headers <- c("Group A", "Group B", "n A", "n B", "Pseudo-F", "R²",
                   "p-value", "Holm-adjusted p-value", "Status")
      columns <- c("Group_A", "Group_B", "n_A", "n_B", "F", "R2", "p", "adjusted_p", "status")
      tags$div(
        tags$hr(),
        tags$p(sprintf("%s model. Holm correction across %d tested pairs.",
                       if (data$adjusted) "Covariate-adjusted" else "Unadjusted", sum(tested))),
        tags$div(style = "overflow-x: auto;",
          tags$table(class = "table table-sm",
            tags$thead(tags$tr(lapply(headers, tags$th))),
            tags$tbody(lapply(seq_len(nrow(results)), function(i) {
              tags$tr(lapply(results[i, columns], function(value) {
                tags$td(if (is.na(value)) "" else if (is.numeric(value)) format(value, digits = 4) else value)
              }))
            }))
          )
        )
      )
    })

    output$permanova_results_out <- renderUI({
      req(permanova_result <- permanova_reactive(), primary_group_var())
      if (!is.null(permanova_result$results)) {
        variables <- permanova_result$variables
        result_table <- function(results, heading, labels) {
          tags$table(
            class = "table table-condensed",
            tags$thead(tags$tr(tags$th(heading), tags$th("R-squared"), tags$th("Pseudo-F"), tags$th("p-value"))),
            tags$tbody(lapply(seq_along(labels), function(i) {
              tags$tr(
                tags$td(labels[[i]]),
                tags$td(sprintf("%.3f", results[i, "R2"])),
                tags$td(sprintf("%.3f", results[i, "F"])),
                tags$td(sprintf("%.4g", results[i, "Pr(>F)"]))
              )
            }))
          )
        }
        return(tagList(
          tags$div(tags$strong("Test group: "), permanova_result$grouping_var),
          tags$div(tags$strong("Distance metric: "), distance_label()),
          tags$div(tags$strong("Adjusted model: "), paste("Distance ~", paste(variables, collapse = " + "))),
          tags$div(sprintf("Samples used: %d | Excluded for missing or invalid values: %d",
                           permanova_result$n, permanova_result$n_excluded)),
          tags$div(sprintf("Shared permutations: %d", permanova_result$n_permutations)),
          tags$h6("Group effect before and after adjustment"),
          result_table(permanova_result$comparison, "Model", rownames(permanova_result$comparison)),
          tags$h6("Adjusted model by variable"),
          result_table(permanova_result$results, "Variable",
                       c(list(tags$strong(variables[1L])), as.list(variables[-1L])))
        ))
      }
      pairing_line <- if (isTRUE(permanova_result$paired) && !is.null(permanova_result$pairing_var)) {
        paste0(
          "<strong>Pairing:</strong> within-subject pairing enabled using <strong>",
          permanova_result$pairing_var,
          "</strong> as the blocking variable.<br>"
        )
      } else if (isTRUE(input$enable_within_subject_pairing)) {
        paste0(
          "<strong>Pairing:</strong> within-subject pairing enabled but not ready (",
          paired_ready_reason(),
          ").<br>"
        )
      } else {
        "<strong>Pairing:</strong> none<br>"
      }
      HTML(paste0(
        "<strong>Tool:</strong> vegan::adonis2 (PERMANOVA)<br>",
        "<strong>Grouping Variable:</strong> ", permanova_result$grouping_var, "<br>",
        "<strong>Distance Metric:</strong> ", distance_label(), "<br>",
        "<strong>Samples:</strong> ", permanova_result$n, "<br>",
        pairing_line,
        "<strong>R-squared:</strong> ", format(permanova_result$R2, digits = 3, nsmall = 3), "<br>",
        "<strong>P-value:</strong> ", format(permanova_result$Pval, digits = 3),
        if (isTRUE(permanova_result$paired)) "<br><strong>Permutation mode:</strong> restricted by subject" else ""
      ))
    })

    output$beta_legend_box <- renderUI({
      req_plot_legend_tab(session, "Beta Diversity")
      req(input$plot_width_px)
      box_width <- if (is.null(input$plot_width_px) || !is.finite(input$plot_width_px)) 500 else input$plot_width_px
      tags$div(
        style = sprintf("width: %spx;", box_width),
        tags$div(
          style = "color: #1f2937; font-size: 12.5px; line-height: 1.55;",
          beta_figure_legend()
        )
      )
    })
    outputOptions(output, "beta_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$beta_results_separator <- renderUI({
      req(input$plot_width_px)
      box_width <- if (is.null(input$plot_width_px) || !is.finite(input$plot_width_px)) 500 else input$plot_width_px
      tags$hr(
        style = paste(
          sprintf("width: %spx;", box_width),
          "max-width: 100%;",
          "margin: 14px 0 12px 0;",
          "border-top: 1px solid #d1d5db;"
        )
      )
    })

    beta_figure_legend <- function() {
      req(input$analysis_method, input$distance_metric, input$beta_tax_level)
      ord_label <- paste(input$analysis_method, "beta diversity ordination plot")
      metric_label <- distance_label()
      metric_phrase <- if (grepl("Aitchison", metric_label, fixed = TRUE)) metric_label else paste0(metric_label, " distance")
      tax_level_label <- tolower(input$beta_tax_level)
      rarefaction_sentence <- ""
      if (identical(input$distance_metric, "jaccard")) {
        info <- jaccard_rarefaction()
        rarefaction_sentence <- paste0(
          " Jaccard rarefaction depth: ", scales::comma(info$depth), " reads per sample.",
          if (!info$subsample) " Input samples were already at equal depth." else ""
        )
      }
      pairing_sentence <- if (isTRUE(input$enable_within_subject_pairing) && isTRUE(paired_ready()) && !is.null(input$subject_id_var) && nzchar(input$subject_id_var)) {
        paste0(" PERMANOVA uses ", input$subject_id_var, " as the within-subject blocking variable.")
      } else if (isTRUE(input$enable_within_subject_pairing)) {
        paste0(" Within-subject pairing is enabled, but PERMANOVA pairing is not ready: ", paired_ready_reason())
      } else {
        ""
      }
      nmds_sentence <- ""
      if (identical(input$analysis_method, "NMDS")) {
        info <- nmds_legend_info()
        if (!is.null(info)) {
          stress_text <- if (is.finite(info$stress)) format(round(info$stress, 3), nsmall = 3) else "not available"
          tries_text <- if (length(info$tries) > 0 && !is.na(info$tries)) {
            paste0(info$tries, " start(s)")
          } else {
            paste0("up to ", info$trymax, " starts")
          }
          nmds_sentence <- paste0(
            " NMDS run details: dimensions = ", info$dimensions,
            ", stress = ", stress_text,
            ", starts = ", tries_text,
            ", trymax = ", info$trymax,
            ", convergence = ", info$convergence,
            "."
          )
        }
      }
      primary <- primary_group_var()
      secondary <- plot_shape_var()
      overlay <- sample_color_data()
      density_sentence <- NULL
      if (isTRUE(input$show_marginal_density)) {
        secondary_requested <- identical(input$density_group, "secondary")
        density_sentence <- paste0(
          "The top and right curves show the sample coordinate distributions along the horizontal and vertical axes, respectively. ",
          "The top panel's vertical axis and the right panel's horizontal axis show probability density. ",
          "Curve height indicates local concentration. The area under a group's curve over a coordinate interval estimates the proportion of that group's samples in the interval. ",
          if (secondary_requested && !is.null(secondary)) {
            paste0("Curves are grouped by ", secondary, " and use a separate color key. ")
          } else {
            paste0("Curves are grouped by ", primary, " and use the primary group colors. ")
          },
          if (secondary_requested && is.null(secondary)) {
            "Primary grouping is used because no secondary variable is selected. "
          } else "",
          "A density curve requires at least two samples in its group."
        )
      }
      tags$div(
        tags$div(
          style = "font-weight: 600; margin-bottom: 4px;",
          ord_label
        ),
        tags$div(
          paste0(
            "This figure shows beta diversity structure based on ",
            metric_phrase,
            " at ",
            tax_level_label,
            " level. Each point represents a sample. Primary group colors represent ", primary, ". ",
            if (!is.null(secondary)) paste0("Point shapes represent ", secondary, ". ") else "",
            if (!is.null(overlay)) paste0("The sample color overlay shows ", overlay$label, ". ") else "",
            if (sample_color_mode() == "none" && isTRUE(input$overlay_cluster_colors) &&
                !is.null(cluster_result_val()$result) && !cluster_results_stale()) {
              "Filled circles indicate PAM cluster membership. "
            } else "",
            if (isTRUE(input$show_sample_names)) "Sample labels show sample IDs. " else "",
            if (isTRUE(input$show_cluster_labels) && !is.null(cluster_result_val()$result) &&
                !cluster_results_stale()) "C labels identify PAM clusters. " else "",
            if (isTRUE(input$show_envfit_vectors) && isTRUE(input$run_envfit > 0) && !envfit_results_stale()) {
              "EnvFit overlays indicate the direction of association with fitted metadata or taxa. "
            } else "",
            if (identical(input$analysis_method, "PCoA")) {
              "Axis percentages, when shown, indicate the variation represented by each displayed axis. "
            } else {
              "NMDS uses the rank order of dissimilarities, and stress summarizes how well that order is represented. "
            },
            if (isTRUE(input$show_ellipses)) "Ellipses show the fitted 80% contours for each group. " else "",
            if (isTRUE(input$show_centroids)) paste0("Centroids mark group centers for ", centroid_group_var(), ". ") else "",
            if (isTRUE(input$show_centroid_lines)) paste0("Lines connect samples to centroids grouped by ", centroid_group_var(), ". ") else "",
            if (isTRUE(input$connect_subject_samples) && isTruthy(input$subject_id_var)) {
              "Thin gray lines connect pairs of samples from the same subject. "
            } else "",
            if (isTRUE(input$show_group_hulls)) "Group hulls show convex envelopes (chull). " else "",
            rarefaction_sentence,
            pairing_sentence,
            nmds_sentence
          )
        ),
        if (!is.null(density_sentence)) tags$div(style = "margin-top: 6px;", density_sentence)
      )
    }

    output$nmds_results_out <- renderUI({
      req(identical(input$analysis_method, "NMDS"))
      info <- req(nmds_legend_info())
      stress_text <- if (is.finite(info$stress)) format(round(info$stress, 3), nsmall = 3) else "not available"
      tries_text <- if (length(info$tries) > 0 && !is.na(info$tries)) {
        paste0(info$tries, " start(s)")
      } else {
        paste0("up to ", info$trymax, " starts")
      }
      HTML(paste0(
        "<strong>Tool:</strong> phyloseq::ordinate / vegan::metaMDS<br>",
        "<strong>Taxonomic level:</strong> ", input$beta_tax_level, "<br>",
        "<strong>Distance metric:</strong> ", distance_label(), "<br>",
        "<strong>Dimensions:</strong> ", info$dimensions, "<br>",
        "<strong>Final stress:</strong> ", stress_text, "<br>",
        "<strong>Starts:</strong> ", tries_text, "<br>",
        "<strong>Trymax:</strong> ", info$trymax, "<br>",
        "<strong>Convergence:</strong> ", info$convergence
      ))
    })

    output$beta_results_boxes <- renderUI({
      req(input$plot_width_px)
      box_width <- if (is.null(input$plot_width_px) || !is.finite(input$plot_width_px)) 500 else input$plot_width_px
      tags$div(
        if (identical(input$analysis_method, "NMDS") && !is.null(nmds_legend_info())) {
          tagList(
            tags$h5(icon("project-diagram"), "NMDS Run Details"),
            tags$div(
              class = "app-result-card app-status-card",
              style = paste0("width: ", box_width, "px; max-width: 100%;"),
              htmlOutput(session$ns("nmds_results_out"))
            )
          )
        },
        tags$h5(icon("flask"), "Statistical Test: PERMANOVA Results"),
        tags$div(
          class = "app-result-card app-status-card",
          style = paste0("width: ", box_width, "px; max-width: 100%;",
                         if (isTRUE(input$run_pairwise_permanova) ||
                             (isTRUE(input$permanova_adjust) &&
                              !isTRUE(input$enable_within_subject_pairing))) "height: auto;"),
          htmlOutput(session$ns("permanova_results_out")),
          uiOutput(session$ns("pairwise_permanova_results"))
        ),
        if (isTRUE(input$show_permdisp)) {
          tagList(
            tags$h5(icon("flask"), "PERMDISP Results"),
            tags$div(
              class = "app-result-card app-status-card",
              style = paste0("width: ", box_width, "px; height: auto; margin-bottom: 8px;"),
              uiOutput(session$ns("permdisp_results_out"))
            )
          )
        },
        if (isTRUE(input$run_clustering > 0)) {
          tagList(
            tags$h5(icon("object-group"), "Clustering Results"),
            tags$div(
              class = "app-result-card app-status-card",
              style = paste0("width: ", box_width, "px; max-width: 100%;"),
              verbatimTextOutput(session$ns("clustering_results_out"))
            )
          )
        },
        if (isTRUE(input$run_envfit > 0)) {
          tagList(
            tags$h5(icon("arrows-to-dot"), "EnvFit Results"),
            tags$div(
              class = "app-result-card app-status-card",
              style = paste0("width: ", box_width, "px; max-width: 100%;"),
              verbatimTextOutput(session$ns("envfit_results_out"))
            )
          )
        }
      )
    })

    output$clustering_results_out <- renderText({
      cluster_obj <- cluster_result_val()
      res <- cluster_obj$result
      if (is.null(res)) {
        return(cluster_obj$note)
      }
      if (cluster_results_stale()) {
        return("Beta-diversity or clustering settings changed after the last run. Click 'Run Clustering' again. Previous cluster labels are not overlaid.")
      }
      cluster_counts <- table(res$cluster)
      cluster_lines <- paste0("Cluster ", names(cluster_counts), ": ", as.integer(cluster_counts), " sample(s)")

      mode_line <- if (identical(res$mode, "auto")) {
        paste0("Mode: Auto k (Silhouette), searched k=", res$k_min, " to ", res$k_max)
      } else {
        "Mode: Manual k"
      }

      paste(
        c(
          "Method: PAM (Partitioning Around Medoids)",
          mode_line,
          paste0("Selected k: ", res$k),
          paste0("Average silhouette width: ", format(round(res$silhouette, 4), nsmall = 4)),
          "Definition: average silhouette width is the mean of silhouette widths across all samples (not a mean of cluster means).",
          "Selection rule: the optimal k is chosen as the k with the maximum average silhouette width.",
          "Cluster sizes:",
          cluster_lines
        ),
        collapse = "\n"
      )
    })

    output$envfit_results_out <- renderText({
      if (!isTRUE(input$run_envfit > 0)) {
        return("EnvFit has not been run yet.\nOpen Advanced Options and click 'Run EnvFit'.")
      }
      if (envfit_results_stale()) {
        return("Beta-diversity or EnvFit settings changed after the last run. Click 'Run EnvFit' again. Previous vectors are not overlaid.")
      }
      env_obj <- display_envfit_result()
      if (is.null(env_obj)) {
        return("EnvFit is running or did not return results yet. Please click 'Run EnvFit' again.")
      }
      pcoa_n <- if (is.null(env_obj$pcoa)) 0 else nrow(env_obj$pcoa)
      nmds_n <- if (is.null(env_obj$nmds)) 0 else nrow(env_obj$nmds)
      run_settings <- env_obj$run_settings
      vars_selected <- if (!is.null(run_settings)) run_settings$envfit_vars else input$envfit_vars
      if (is.null(vars_selected)) vars_selected <- character(0)
      taxa_selected <- if (!is.null(run_settings)) run_settings$envfit_taxa_vars else input$envfit_taxa_vars
      if (is.null(taxa_selected)) taxa_selected <- character(0)
      env_note <- env_obj$note

      pcoa_taxa <- if (!is.null(env_obj$pcoa) && nrow(env_obj$pcoa) > 0) {
        env_obj$pcoa[isTRUE(any(env_obj$pcoa$is_taxa)) & env_obj$pcoa$is_taxa,
                         c("variable_label", "r2", "p_value"), drop = FALSE]
      } else data.frame()
      nmds_taxa <- if (!is.null(env_obj$nmds) && nrow(env_obj$nmds) > 0) {
        env_obj$nmds[isTRUE(any(env_obj$nmds$is_taxa)) & env_obj$nmds$is_taxa,
                         c("variable_label", "r2", "p_value"), drop = FALSE]
      } else data.frame()

      fmt_taxa_lines <- function(df, title) {
        if (is.null(df) || nrow(df) == 0) {
          return(c(paste0(title, ": None")))
        }
        df <- df[order(df$r2, decreasing = TRUE), , drop = FALSE]
        top_df <- head(df, 10)
        lines <- paste0(
          "- ",
          as.character(top_df$variable_label),
          " | r2=",
          format(round(as.numeric(top_df$r2), 4), nsmall = 4),
          " | p=",
          format(round(as.numeric(top_df$p_value), 4), nsmall = 4)
        )
        c(paste0(title, " (top ", nrow(top_df), " by r2):"), lines)
      }

      taxa_effect_lines <- c(
        fmt_taxa_lines(pcoa_taxa, "Taxa effect size in PCoA"),
        fmt_taxa_lines(nmds_taxa, "Taxa effect size in NMDS")
      )

      paste(
        c(
          paste0("Selected metadata variables: ", if (length(vars_selected) == 0) "None" else paste(vars_selected, collapse = ", ")),
          paste0("Selected taxa variables: ", if (length(taxa_selected) == 0) "None" else paste(taxa_selected, collapse = ", ")),
          if (!is.null(env_note) && nzchar(env_note)) paste0("Note: ", env_note) else NULL,
          paste0("Only significant vectors: ", ifelse(isTRUE(if (!is.null(run_settings)) run_settings$envfit_only_sig else input$envfit_only_sig), "Yes", "No")),
          paste0("p-value cutoff: ", if (!is.null(run_settings)) run_settings$envfit_p_cutoff else input$envfit_p_cutoff),
          paste0("PCoA vectors shown: ", pcoa_n),
          paste0("NMDS vectors shown: ", nmds_n),
          "",
          taxa_effect_lines
        ),
        collapse = "\n"
      )
    })

  })
}
