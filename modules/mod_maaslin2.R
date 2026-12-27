## UI
mod_maaslin2_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$style(HTML("
      .well h4 { font-size: 16px; }
      .well h5 { font-size: 13px; }
      .well .control-label { font-size: 12px; }
      .well .checkbox label { font-size: 12px; }
      .well .form-control { font-size: 12px; }
      .well .btn { font-size: 11px; }
      .maaslin2-run-btn .maaslin2-run-icon {
        display: none;
        margin-right: 6px;
      }
      .maaslin2-run-btn .maaslin2-run-icon i {
        display: inline-block;
      }
      .maaslin2-run-btn.is-running .maaslin2-run-icon {
        display: inline-block;
        animation: maaslin2-run-spin 0.9s linear infinite;
      }
      .maaslin2-run-btn.is-running .maaslin2-run-label {
        opacity: 0.85;
      }
      @keyframes maaslin2-run-spin {
        from { transform: rotate(0deg); }
        to { transform: rotate(360deg); }
      }
    ")),
    tags$style(HTML(paste0(
      "#", ns("maaslin2_table"), " th, #", ns("maaslin2_table"), " td {",
      "font-size: 11px !important;",
      "padding: 4px !important;",
      "}"
    ))),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("flask"), "MaAsLin2"),
        hr(),

        differential_group_selectors_ui(ns, show_primary_type = TRUE),

        selectInput(ns("tax_level"), "4. Taxonomic Level",
                    choices = c("ASV", "Genus", "Species", "Strain"), selected = "Genus"),

        selectInput(ns("volcano_y_axis"), "5. Statistical Metric",
                    choices = c("Adjusted p-value (q)" = "q_val",
                                "p-value" = "p_val"),
                    selected = "q_val"),

        numericInput(
          ns("prevalence_filter_pct"),
          "6. Prevalence Filter (0-20%)",
          value = 10,
          min = 0,
          max = 20,
          step = 1
        ),

        numericInput(ns("min_abundance"), "7. Minimum Abundance (Reads)", 0, min = 0, step = 1),
        numericInput(ns("plot_alpha"), "8. Significance Threshold (q)", 0.1,
                     min = 0.001, max = 1, step = 0.001),
        tags$details(style = "margin-bottom: 12px;",
          tags$summary(strong("Advanced Options")),
          br(),
          selectInput(
            ns("analysis_method"),
            "9. Analysis Method",
            choices = c("LM" = "LM", "ZINB" = "ZINB"),
            selected = "LM"
          ),
          selectizeInput(
            ns("fix_covariates"),
            "10. Additional Covariates for Fixed Effects (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select metadata covariates to adjust for",
              plugins = list("remove_button")
            )
          ),
          selectizeInput(
            ns("fix_interactions"),
            "11. Interaction Terms for Fixed Effects (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select interaction terms among fixed effects",
              plugins = list("remove_button")
            )
          ),
          selectizeInput(
            ns("random_effects"),
            "12. Random Effects (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select grouping variables for random effects",
              plugins = list("remove_button")
            )
          ),
          selectInput(ns("correction"), "13. Multiple Testing Correction",
                      c("BH", "BY", "Holm" = "holm", "Bonferroni" = "bonferroni")),
          checkboxInput(ns("standardize"), "Standardize Continuous Variables", FALSE),
          uiOutput(ns("model_formula_preview"))
        ),
        hr(),
        h4(icon("up-right-and-down-left-from-center"), "Display Options"),
        numericInput(ns("effect_cutoff"), "Volcano Minimum Absolute Effect", 0.5, min = 0, step = 0.1),
        plot_size_controls(
          numericInput(ns("plot_width"), "Plot Width (px)", value = 700, min = 400, max = 2000, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)", value = 400, min = 300, max = 2000, step = 50)
        ),
        numericInput(ns("base_size"), "Base Font Size", value = 11, min = 6, max = 30, step = 1),
        tags$button(
          id = ns("run_maaslin2_btn"),
          type = "button",
          class = "action-button btn btn-danger maaslin2-run-btn",
          `data-val` = 0,
          style = "font-size: 12px;",
          tags$span(class = "maaslin2-run-icon", icon("spinner", class = "fa-spin")),
          tags$span(class = "maaslin2-run-label", "Run MaAsLin2")
        ),
        tags$script(HTML(
          "function setmaaslin2RunButton(btn, msg) {
             if (!btn) return;
             btn.disabled = !!msg.disabled;
             btn.classList.toggle('is-running', !!msg.running);
             var label = btn.querySelector('.maaslin2-run-label');
             if (label && msg.label) label.textContent = msg.label;
           }
           Shiny.addCustomMessageHandler('toggle-maaslin2-run-btn', function(msg) {
             setmaaslin2RunButton(document.getElementById(msg.id), msg);
           });
           $(document).on('click.maaslin2', '.maaslin2-run-btn', function() {
             setmaaslin2RunButton(this, { disabled: true, running: true, label: 'Running...' });
           });"
        )),
        differential_download_section(
          ns, "run_maaslin2_btn",
          differential_download_button(ns("download_association_heatmap"), "Heatmap (PNG)"),
          differential_download_button(ns("download_volcano"), "Volcano plot (PNG)"),
          differential_download_button(ns("download_forest"), "Forest plot (PNG)"),
          differential_download_button(ns("download_barplot"), "Bar plot (PNG)"),
          differential_download_button(ns("download_maaslin2_table"), "Results table (TSV)")
        )
      ),
      mainPanel(
        width = 10,
        h4("MaAsLin2"),
        analysis_run_view(ns, "run_maaslin2_btn", loading_label = "MaAsLin2 results",
          tags$div(
            id = ns("maaslin2_tab_container"),
            style = "width: var(--plot-area-width, 700px); max-width: 100%;",
            tabsetPanel(
              id = ns("maaslin2_active_tab"),
              selected = "Summary Plot",
              tabPanel("Summary Plot",
                       numericInput(ns("association_q"), "q-value threshold", 0.05, min = 0, max = 1, step = 0.01),
                       numericInput(ns("association_top"), "Maximum taxa", 20, min = 1, max = 50, step = 1),
                       p("Click a cell to see its coefficient and q-value."),
                       uiOutput(ns("association_heatmap_container")),
                       textOutput(ns("association_detail"))),
              tabPanel("Volcano plot",
                       tags$div(
                         style = "margin-top: 8px;",
                         uiOutput(ns("maaslin2_plot_ui"))
                       )),
              tabPanel("Bar plot",
                       tags$div(
                         style = "margin-top: 8px;",
                         uiOutput(ns("maaslin2_barplot_ui"))
                       )),
              tabPanel("Forest plot", uiOutput(ns("maaslin2_forest_ui"))),
              tabPanel("Table",
                       tags$div(
                         style = "position: relative; z-index: 1; margin-bottom: 18px;",
                         p("Select a result row to inspect the observed values."),
                         DTOutput(ns("maaslin2_table"))
                       ),
                       uiOutput(ns("table_association_detail")))
            )
          ),
          plot_legend_output(ns, "maaslin2_legend_box", c("maaslin2_plot", "maaslin2_barplot", "maaslin2_forest", "association_heatmap", "maaslin2_table")),
          div(
            style = "clear: both; margin-top: 16px;",
            uiOutput(ns("maaslin2_status_separator")),
            h5(icon("circle-info"), "MaAsLin2 Status"),
            uiOutput(ns("maaslin2_status_box"))
          )
        )
      )
    )
  )
}

## Server
mod_maaslin2_server <- function(id, ps_obj, plot_order = function() NULL) {
  moduleServer(id, function(input, output, session) {
    supported_taxonomic_ranks <- c("Genus", "Species", "Strain")

    observeEvent(ps_obj(), {
      ps <- ps_obj()
      available_ranks <- tryCatch(phyloseq::rank_names(ps), error = function(e) character(0))
      rank_choices <- c("ASV", supported_taxonomic_ranks[supported_taxonomic_ranks %in% available_ranks])
      current_rank <- isolate(input$tax_level)
      selected_rank <- if (!is.null(current_rank) && current_rank %in% rank_choices) {
        current_rank
      } else if ("Genus" %in% rank_choices) {
        "Genus"
      } else {
        "ASV"
      }
      updateSelectInput(session, "tax_level", choices = rank_choices, selected = selected_rank)
    }, ignoreInit = FALSE)


    register_analysis_run_width("run_maaslin2_btn", 700)

    taxa_counts <- reactiveVal(list(before = NA_integer_, after = NA_integer_))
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
    group_var_resolved <- reactive({
      req(ps_obj(), input$group_var)
      meta_df <- as.data.frame(phyloseq::sample_data(ps_obj()), stringsAsFactors = FALSE)
      resolve_meta_colname(input$group_var, colnames(meta_df))
    })
    groups <- register_differential_group_selectors(
      input, output, session, ps_obj, primary = group_var_resolved, allow_continuous = TRUE
    )
    output$run_prompt <- analysis_run_prompt("Run MaAsLin2", note = groups$run_note)
    continuous_primary <- reactive(!groups$categorical())
    observeEvent(continuous_primary(), {
      updateNumericInput(session, "effect_cutoff", value = if (continuous_primary()) 0 else 0.5)
    })
    observeEvent(input$volcano_y_axis, {
      metric <- if (identical(input$volcano_y_axis, "p_val")) "p" else "q"
      updateNumericInput(session, "plot_alpha", label = sprintf("8. Significance Threshold (%s)", metric))
    })

    plot_alpha <- reactive({
      alpha <- input$plot_alpha
      validate(need(length(alpha) == 1L && is.finite(alpha) && alpha > 0 && alpha <= 1,
                    "Choose a significance threshold above 0 and at most 1."))
      alpha
    })
    effect_unit <- reactive(if (isTRUE(input$standardize)) "standard deviation" else "unit")
    subgroup_active <- groups$subgroup_active
    secondary_var_resolved <- groups$secondary
    
    build_interaction_choices <- function(group_var, fix_covariates) {
      if (is.null(group_var) || !nzchar(group_var)) {
        return(character(0))
      }
      covariates <- fix_covariates
      if (is.null(covariates) || length(covariates) == 0) {
        covariates <- character(0)
      }
      covariates <- covariates[nzchar(covariates)]
      covariates <- unique(setdiff(covariates, group_var))
      fixed_terms <- unique(c(group_var, covariates))
      if (length(fixed_terms) < 2) {
        return(character(0))
      }
      comb_mat <- utils::combn(fixed_terms, 2)
      apply(comb_mat, 2, function(x) paste(x[1], x[2], sep = ":"))
    }

    expand_interaction_columns <- function(metadata_df, interaction_terms) {
      sanitize_name <- function(x) {
        x <- gsub("[^A-Za-z0-9]+", "_", as.character(x))
        x <- gsub("^_+|_+$", "", x)
        if (!nzchar(x)) {
          return("x")
        }
        x
      }

      if (is.null(interaction_terms) || length(interaction_terms) == 0) {
        return(list(metadata = metadata_df, interaction_effects = character(0)))
      }

      out_metadata <- metadata_df
      created_effects <- character(0)
      interaction_terms <- interaction_terms[nzchar(interaction_terms)]

      for (term in interaction_terms) {
        parts <- strsplit(term, ":", fixed = TRUE)[[1]]
        if (length(parts) != 2) {
          next
        }
        vars <- trimws(parts)
        if (any(!vars %in% colnames(out_metadata))) {
          next
        }

        design_df <- data.frame(
          lhs = out_metadata[[vars[1]]],
          rhs = out_metadata[[vars[2]]],
          stringsAsFactors = FALSE
        )

        interaction_mat <- tryCatch(
          stats::model.matrix(~ 0 + lhs:rhs, data = design_df),
          error = function(e) NULL
        )
        if (is.null(interaction_mat) || ncol(interaction_mat) == 0) {
          next
        }

        keep_col <- vapply(seq_len(ncol(interaction_mat)), function(i) {
          vals <- as.numeric(interaction_mat[, i])
          any(!is.na(vals)) && stats::sd(vals, na.rm = TRUE) > 0
        }, logical(1))
        interaction_mat <- interaction_mat[, keep_col, drop = FALSE]
        if (ncol(interaction_mat) == 0) {
          next
        }

        for (j in seq_len(ncol(interaction_mat))) {
          mm_name <- colnames(interaction_mat)[j]
          mm_label <- gsub("^lhs", paste0(vars[1], "_"), mm_name)
          mm_label <- gsub(":rhs", paste0("_X_", vars[2], "_"), mm_label, fixed = TRUE)
          mm_label <- gsub("^rhs", paste0(vars[2], "_"), mm_label)
          mm_label <- sanitize_name(mm_label)
          base_name <- paste0(
            "int_",
            sanitize_name(vars[1]),
            "_X_",
            sanitize_name(vars[2]),
            "__",
            mm_label
          )
          new_name <- base_name
          suffix <- 1L
          while (new_name %in% colnames(out_metadata)) {
            suffix <- suffix + 1L
            new_name <- paste0(base_name, "_", suffix)
          }
          out_metadata[[new_name]] <- as.numeric(interaction_mat[, j])
          created_effects <- c(created_effects, new_name)
        }
      }

      list(metadata = out_metadata, interaction_effects = created_effects)
    }

    observe({
      primary <- group_var_resolved()
      secondary <- secondary_var_resolved()
      variables <- colnames(phyloseq::sample_data(ps_obj()))
      covariate_choices <- setdiff(variables, c("SampleID", primary, secondary))
      random_choices <- setdiff(variables, "SampleID")
      updateSelectizeInput(session, "fix_covariates", choices = covariate_choices,
                           selected = intersect(isolate(input$fix_covariates), covariate_choices), server = TRUE)
      updateSelectizeInput(session, "random_effects", choices = random_choices,
                           selected = intersect(isolate(input$random_effects), random_choices), server = TRUE)
    })

    observe({
      primary <- group_var_resolved()
      secondary <- secondary_var_resolved()
      group_var <- if (is.null(secondary)) primary else secondary
      choices <- build_interaction_choices(group_var, input$fix_covariates)
      updateSelectizeInput(session, "fix_interactions", choices = choices,
                           selected = intersect(isolate(input$fix_interactions), choices), server = TRUE)
    })

    group_selection_info <- reactive({
      if (continuous_primary()) {
        primary <- group_var_resolved()
        meta <- as.data.frame(phyloseq::sample_data(ps_obj()), stringsAsFactors = FALSE)
        values <- meta[[primary]]
        return(list(primary_var = primary, group_var = primary, using_secondary = FALSE,
                    selected_levels = character(), selected_ids = rownames(meta)[is.finite(values)],
                    counts_by_level = numeric()))
      }

      groups$selection()
    })

    output$group_sample_counts <- renderText({
      req(ps_obj(), input$group_var)
      info <- group_selection_info()
      counts <- taxa_counts()

      lines <- c(
        "Selected Sample Counts",
        if (continuous_primary()) "Continuous explanatory variable mode" else if (isTRUE(info$using_secondary)) paste0("Primary explanatory variable filter: ", info$primary_var, " = ", info$primary_level) else "Primary explanatory variable comparison mode",
        if (isTRUE(info$using_secondary)) paste0("Secondary grouping variable: ", info$group_var) else paste0("Primary explanatory variable: ", info$group_var),
        if (!continuous_primary()) paste0("Explanatory variable levels to compare: ", paste(info$selected_levels, collapse = ", ")),
        paste0("Total selected samples: ", length(info$selected_ids)),
        paste0("Prevalence filter: > ", input$prevalence_filter_pct, "%"),
        paste("Detection requires more than", input$min_abundance, "reads"),
        paste("Multiple testing correction:", input$correction),
        paste("Standardize continuous variables:", if (isTRUE(input$standardize)) "Yes" else "No"),
        "Zero-variance taxa: removed before MaAsLin2 fitting"
      )

      if (length(info$counts_by_level) > 0) {
        per_level <- paste0(names(info$counts_by_level), ": ", as.integer(info$counts_by_level), " sample(s)")
        lines <- c(lines, per_level)
      }

      if (!is.na(counts$before) && !is.na(counts$after)) {
        lines <- c(
          lines,
          paste0("Taxa before prevalence filter: ", counts$before),
          paste0("Taxa after prevalence filter: ", counts$after)
        )
      }

      paste(lines, collapse = "\n")
    })

    filter_model_input <- function(request) {
      config <- request$settings
      info <- request$groups
      selected_levels <- info$selected_levels

      validate(
        need(config$continuous || length(selected_levels) >= 2, "ERROR: Select at least two group levels.")
      )
      validate(
        need(config$continuous || config$reference_level %in% selected_levels,
             "ERROR: Select a valid reference level from included levels.")
      )

      ps <- request$ps
      selected_ids <- info$selected_ids
      validate(
        need(length(selected_ids) > 0, "ERROR: No samples found for selected filter combination.")
      )
      if (config$continuous) {
        values <- phyloseq::sample_data(ps)[[info$group_var]]
        validate(need(length(unique(values[is.finite(values)])) >= 2,
                      "The continuous primary variable must have at least two distinct finite values."))
      }
      ps_sub <- phyloseq::prune_samples(selected_ids, ps)

      if (config$tax_level != "ASV") {
        tax_rank <- config$tax_level
        validate(
          need(!is.null(phyloseq::tax_table(ps_sub)), "ERROR: Taxonomic table missing for aggregation.")
        )
        tax_cols <- colnames(phyloseq::tax_table(ps_sub))
        validate(
          need(tax_rank %in% tax_cols, paste("ERROR: Taxonomic rank", tax_rank, "not found in taxonomy table."))
        )
        ps_sub <- apply_disambiguated_taxrank(ps_sub, tax_rank)
        ps_sub <- phyloseq::tax_glom(ps_sub, taxrank = tax_rank, NArm = TRUE)

        validate(
          need(phyloseq::ntaxa(ps_sub) > 0, paste("ERROR: After aggregating to", tax_rank, ", no taxa remain."))
        )

        tax_table_sub <- phyloseq::tax_table(ps_sub)
        if (!is.null(tax_table_sub) && tax_rank %in% colnames(tax_table_sub)) {
          tax_df <- as.data.frame(tax_table_sub)
          rank_values <- as.character(tax_df[[tax_rank]])
          rank_values[is.na(rank_values) | rank_values == ""] <- phyloseq::taxa_names(ps_sub)[is.na(rank_values) | rank_values == ""]
          phyloseq::taxa_names(ps_sub) <- make.unique(rank_values)
        }
      }

      ps_sub
    }

    maaslin2_running <- reactiveVal(FALSE)
    maaslin2_run_nonce <- reactiveVal(0L)
    maaslin2_next_allowed_at <- reactiveVal(as.POSIXct(NA))
    last_run_settings <- reactiveVal(NULL)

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

    current_analysis_settings <- reactive({
      req(ps_obj())
      use_subgroup <- subgroup_active()
      continuous <- continuous_primary()
      list(
        data = phyloseq_signature(ps_obj()),
        group_var = input$group_var,
        continuous = continuous,
        use_subgroup = use_subgroup,
        primary_level = if (use_subgroup) input$primary_level,
        secondary_var = if (use_subgroup) input$secondary_var,
        group_levels = if (!continuous) as.character(input$group_levels),
        reference_level = if (!continuous) input$reference_level,
        tax_level = input$tax_level,
        prevalence_filter_pct = as.numeric(input$prevalence_filter_pct),
        fix_covariates = as.character(input$fix_covariates),
        fix_interactions = as.character(input$fix_interactions),
        random_effects = as.character(input$random_effects),
        min_abundance = input$min_abundance, correction = input$correction,
        standardize = isTRUE(input$standardize),
        analysis_method = input$analysis_method
      )
    })

    results_stale <- reactive({
      previous <- last_run_settings()
      !is.null(previous) && !identical(previous, current_analysis_settings())
    })

    observeEvent(input$run_maaslin2_btn, {
      now_ts <- Sys.time()
      next_allowed <- maaslin2_next_allowed_at()

      if (isTRUE(maaslin2_running())) {
        showNotification("MaAsLin2 is already running. Please wait for completion.", type = "message", duration = 3)
        return(invisible(NULL))
      }

      if (!is.na(next_allowed) && now_ts < next_allowed) {
        wait_sec <- ceiling(as.numeric(difftime(next_allowed, now_ts, units = "secs")))
        showNotification(
          paste0("Please wait ", wait_sec, " second(s) before running again."),
          type = "message",
          duration = 2
        )
        return(invisible(NULL))
      }

      maaslin2_next_allowed_at(now_ts + 10)
      maaslin2_run_nonce(maaslin2_run_nonce() + 1L)
    }, ignoreInit = TRUE)

    maaslin2_job <- queued_analysis("MaAsLin2", function() {
      req(ps_obj(), input$group_var, input$tax_level)
      list(ps = ps_obj(), groups = group_selection_info(), settings = current_analysis_settings())
    }, function(request) {
      validate(need(requireNamespace("Maaslin2", quietly = TRUE),
                    "MaAsLin2 package is not installed. Please install 'Maaslin2' first."))
      config <- request$settings
      current_group_var <- request$groups$group_var
      notices <- character()
      ps_current <- filter_model_input(request)
      otu_for_var <- as.matrix(phyloseq::otu_table(ps_current))
      if (!phyloseq::taxa_are_rows(phyloseq::otu_table(ps_current))) {
        otu_for_var <- t(otu_for_var)
      }
      taxa_var <- apply(otu_for_var, 1, stats::var, na.rm = TRUE)
      keep_taxa <- rownames(otu_for_var)[is.finite(taxa_var) & taxa_var > 0]
      removed_taxa <- setdiff(phyloseq::taxa_names(ps_current), keep_taxa)
      if (length(removed_taxa) > 0) {
        ps_current <- phyloseq::prune_taxa(keep_taxa, ps_current)
        preview_removed <- paste(utils::head(removed_taxa, 5), collapse = ", ")
        more_suffix <- if (length(removed_taxa) > 5) paste0(" ... (+", length(removed_taxa) - 5, " more)") else ""
        notices <- paste0("Removed ", length(removed_taxa),
                          " zero-variance taxa before MaAsLin2: ", preview_removed, more_suffix)
      }
      validate(
        need(phyloseq::ntaxa(ps_current) > 0, "No taxa remain after removing zero-variance taxa.")
      )

      otu_mat <- as.matrix(phyloseq::otu_table(ps_current))
      if (!phyloseq::taxa_are_rows(phyloseq::otu_table(ps_current))) {
        otu_mat <- t(otu_mat)
      }
      input_data <- as.data.frame(t(otu_mat), stringsAsFactors = FALSE, check.names = FALSE)

      input_metadata <- as(phyloseq::sample_data(ps_current), "data.frame")
      input_metadata$SampleID <- rownames(input_metadata)
      rownames(input_metadata) <- input_metadata$SampleID

      common_samples <- intersect(rownames(input_data), rownames(input_metadata))
      input_data <- input_data[common_samples, , drop = FALSE]
      input_metadata <- input_metadata[common_samples, , drop = FALSE]

      covariates <- config$fix_covariates
      if (is.null(covariates) || length(covariates) == 0) {
        covariates <- character(0)
      }
      covariates <- covariates[nzchar(covariates)]
      covariates <- unique(setdiff(covariates, current_group_var))
      interaction_terms <- config$fix_interactions
      if (is.null(interaction_terms) || length(interaction_terms) == 0) {
        interaction_terms <- character(0)
      }
      interaction_terms <- interaction_terms[nzchar(interaction_terms)]
      valid_interactions <- build_interaction_choices(current_group_var, covariates)
      interaction_terms <- intersect(interaction_terms, valid_interactions)
      random_effects <- config$random_effects
      if (is.null(random_effects) || length(random_effects) == 0) {
        random_effects <- character(0)
      }
      random_effects <- random_effects[nzchar(random_effects)]
      random_effects <- unique(setdiff(random_effects, "SampleID"))
      main_effects <- c(current_group_var, covariates)

      validate(
        need(all(main_effects %in% colnames(input_metadata)),
             "One or more fixed-effect metadata columns are missing.")
      )
      validate(
        need(all(random_effects %in% colnames(input_metadata)),
             "One or more random-effect metadata columns are missing.")
      )

      metadata_cols <- unique(c("SampleID", main_effects, random_effects))
      input_metadata <- input_metadata[, metadata_cols, drop = FALSE]
      input_metadata <- as.data.frame(input_metadata, stringsAsFactors = FALSE, check.names = FALSE)
      colnames(input_metadata) <- make.unique(colnames(input_metadata))

      for (col in unique(c(main_effects, random_effects))) {
        if (col %in% colnames(input_metadata)) {
          if (is.data.frame(input_metadata[[col]])) {
            input_metadata[[col]] <- input_metadata[[col]][, 1, drop = TRUE]
          }
          if (is.list(input_metadata[[col]])) {
            input_metadata[[col]] <- vapply(input_metadata[[col]], function(x) as.character(x)[1], character(1))
          }
          input_metadata[[col]] <- as.vector(input_metadata[[col]])
        }
      }

      if (!config$continuous) {
        input_metadata[[current_group_var]] <- stats::relevel(
          factor(input_metadata[[current_group_var]]), ref = config$reference_level
        )
      }
      expanded_interactions <- expand_interaction_columns(input_metadata, interaction_terms)
      input_metadata <- expanded_interactions$metadata
      interaction_effects <- expanded_interactions$interaction_effects
      fixed_effects <- unique(c(main_effects, interaction_effects))
      random_effects_arg <- if (length(random_effects) > 0) random_effects else NULL

      prevalence_cutoff <- config$prevalence_filter_pct
      if (is.null(prevalence_cutoff) || length(prevalence_cutoff) == 0 || is.na(prevalence_cutoff)) {
        prevalence_cutoff <- 10
      }
      prevalence_cutoff <- max(0, min(20, as.numeric(prevalence_cutoff)))

      model_taxonomy <- as(phyloseq::tax_table(ps_current), "matrix")
      taxa_before_filter <- phyloseq::ntaxa(ps_current)

      # Match MaAsLin2's strict detection-count threshold on the model samples.
      min_prevalence <- prevalence_cutoff / 100
      minimum <- config$min_abundance
      validate(need(length(minimum) == 1L && is.finite(minimum) && minimum >= 0 && minimum == floor(minimum),
                    "Minimum abundance must be a nonnegative whole number of reads."))
      keep_taxa <- colSums(input_data > minimum, na.rm = TRUE) > nrow(input_data) * min_prevalence
      validate(
        need(
          any(keep_taxa),
          paste0(
            "ERROR: No taxa remain after prevalence filtering (cutoff = ",
            prevalence_cutoff,
            "%). Lower the cutoff."
          )
        )
      )

      input_data <- input_data[, keep_taxa, drop = FALSE]
      ps_current <- phyloseq::prune_taxa(colnames(input_data), ps_current)
      taxa_after_filter <- ncol(input_data)

      if (length(interaction_terms) > 0 && length(interaction_effects) == 0) {
        notices <- c(notices, "Selected interaction terms could not be encoded and were skipped.")
      }

      make_reference <- function(var_name, ref_level) {
        paste0(var_name, ",", ref_level)
      }

      reference_terms <- character(0)
      if (!config$continuous) {
        reference_terms <- c(reference_terms, make_reference(current_group_var, config$reference_level))
      }

      for (col in setdiff(main_effects, current_group_var)) {
        if (!col %in% colnames(input_metadata)) {
          next
        }
        col_vals <- input_metadata[[col]]
        if (is.numeric(col_vals)) {
          next
        }
        lvl <- unique(as.character(col_vals))
        lvl <- lvl[!is.na(lvl) & nzchar(lvl)]
        if (length(lvl) > 2) {
          ref_level <- sort(lvl)[1]
          reference_terms <- c(reference_terms, make_reference(col, ref_level))
        }
      }

      out_dir <- tempfile("maaslin2-")
      dir.create(out_dir)
      on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

      input_data_path <- file.path(out_dir, "maaslin2_input_data.tsv")
      input_metadata_path <- file.path(out_dir, "maaslin2_input_metadata.tsv")

      input_data_out <- tibble::rownames_to_column(input_data, var = "SampleID")
      readr::write_tsv(input_data_out, input_data_path)
      readr::write_tsv(input_metadata, input_metadata_path)

      analysis_method_selected <- config$analysis_method
      if (is.null(analysis_method_selected) || !analysis_method_selected %in% c("LM", "ZINB")) {
        analysis_method_selected <- "LM"
      }
      normalization_selected <- if (identical(analysis_method_selected, "ZINB")) "NONE" else "TSS"
      transform_selected <- if (identical(analysis_method_selected, "ZINB")) "NONE" else "LOG"

      fit <- Maaslin2::Maaslin2(
        input_data = input_data_path,
        input_metadata = input_metadata[, setdiff(names(input_metadata), "SampleID"), drop = FALSE],
        output = out_dir,
        fixed_effects = fixed_effects,
        reference = if (length(reference_terms)) reference_terms else NULL,
        random_effects = random_effects_arg,
        normalization = normalization_selected,
        transform = transform_selected,
        analysis_method = analysis_method_selected,
        min_prevalence = min_prevalence,
        min_abundance = minimum,
        correction = config$correction,
        standardize = config$standardize,
        cores = 1,
        max_significance = 1,
        plot_heatmap = FALSE,
        plot_scatter = FALSE
      )

      res <- fit$results
      if (is.null(res) || nrow(res) == 0) {
        results_path <- file.path(out_dir, "all_results.tsv")
        if (file.exists(results_path)) {
          res <- readr::read_tsv(results_path, show_col_types = FALSE)
        }
      }

      validate(
        need(!is.null(res) && nrow(res) > 0, "MaAsLin2 returned no results.")
      )

      res <- as.data.frame(res, stringsAsFactors = FALSE)
      association_results <- res
      taxonomy <- as.data.frame(phyloseq::tax_table(ps_current))
      association_results$taxon_label <- as.character(association_results$feature)
      if (config$tax_level %in% names(taxonomy)) {
        association_results$taxon_label <- as.character(
          taxonomy[match(association_results$feature, rownames(taxonomy)), config$tax_level]
        )
      }
      if ("metadata" %in% colnames(res)) {
        metadata_chr <- as.character(res$metadata)
        metadata_chr[is.na(metadata_chr)] <- ""
        metadata_keep <- metadata_chr == current_group_var
        if (!any(metadata_keep)) {
          metadata_keep <- endsWith(metadata_chr, current_group_var)
        }
        if (!any(metadata_keep)) {
          metadata_keep <- grepl(current_group_var, metadata_chr, fixed = TRUE)
        }
        res <- res[metadata_keep, , drop = FALSE]
      }
      if (!config$continuous && "value" %in% colnames(res)) {
        selected_levels <- request$groups$selected_levels
        contrast_levels <- setdiff(selected_levels, config$reference_level)
        value_chr <- as.character(res$value)
        value_chr[is.na(value_chr)] <- ""

        normalize_value_to_level <- function(v, levels, group_var_name) {
          if (!nzchar(v)) return(NA_character_)
          if (v %in% levels) return(v)

          prefix <- paste0(group_var_name)
          if (startsWith(v, prefix)) {
            candidate <- substring(v, nchar(prefix) + 1)
            if (candidate %in% levels) return(candidate)
          }

          suffix_hits <- levels[endsWith(v, levels)]
          if (length(suffix_hits) == 1) return(suffix_hits)
          if (length(suffix_hits) > 1) return(suffix_hits[which.max(nchar(suffix_hits))])

          contains_hits <- levels[grepl(v, levels, fixed = TRUE)]
          if (length(contains_hits) == 1) return(contains_hits)
          if (length(contains_hits) > 1) return(contains_hits[which.max(nchar(contains_hits))])

          NA_character_
        }

        value_norm <- vapply(
          value_chr,
          normalize_value_to_level,
          character(1),
          levels = contrast_levels,
          group_var_name = current_group_var
        )

        res$value <- value_norm
        res <- res[!is.na(res$value) & nzchar(res$value), , drop = FALSE]
      }
      validate(
        need(nrow(res) > 0, "No results were found for the primary variable.")
      )

      source_id <- if ("feature" %in% colnames(res)) as.character(res$feature) else as.character(rownames(res))
      res$feature_id <- source_id

      tax_table_current <- phyloseq::tax_table(ps_current)
      if (!is.null(tax_table_current)) {
        tax_df <- as.data.frame(tax_table_current)
        tax_df$feature_id <- as.character(rownames(tax_df))
        res <- dplyr::left_join(res, tax_df, by = "feature_id")
      }

      taxonomy_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
      rank_default_unassigned <- c(
        Kingdom = "k__Unassigned",
        Phylum = "p__Unassigned",
        Class = "c__Unassigned",
        Order = "o__Unassigned",
        Family = "f__Unassigned",
        Genus = "g__Unassigned",
        Species = "s__Unassigned",
        Strain = "t__Unassigned"
      )
      for (rk in taxonomy_ranks) {
        if (!rk %in% colnames(res)) {
          res[[rk]] <- NA_character_
        }
        vals <- as.character(res[[rk]])
        vals <- gsub("_+$", "", vals)
        vals[is.na(vals) | !nzchar(trimws(vals))] <- rank_default_unassigned[[rk]]
        res[[rk]] <- vals
      }

      current_labels <- resolve_current_taxa_labels(res, config$tax_level)
      res$feature_id <- current_labels
      if ("feature" %in% colnames(res)) {
        res$feature <- NULL
      }
      row_key <- if ("value" %in% colnames(res)) {
        paste0(res$feature_id, "__", as.character(res$value))
      } else {
        as.character(res$feature_id)
      }
      row_key <- make.unique(row_key)
      res$feature_id <- row_key
      rownames(res) <- row_key
      attr(res, "da_input") <- list(ids = rownames(input_metadata), group = current_group_var,
                                    taxonomy = model_taxonomy, features = source_id)
      attr(res, "adjusted") <- length(covariates) > 0
      attr(res, "association_results") <- association_results
      transformed_path <- file.path(out_dir, "features", "filtered_data_norm_transformed.tsv")
      if (file.exists(transformed_path)) {
        abundances <- readr::read_tsv(transformed_path, show_col_types = FALSE,
                                      name_repair = "minimal",
                                      col_types = readr::cols(.default = readr::col_character()))
        attr(res, "table_association_data") <- list(
          features = setNames(source_id, row_key),
          abundance = abundances,
          predictor = setNames(input_metadata[[current_group_var]], rownames(input_metadata)),
          variable = current_group_var,
          method = analysis_method_selected,
          reference = if (!config$continuous) config$reference_level
        )
      }

      list(result = res, settings = config, notices = notices,
           counts = list(before = taxa_before_filter, after = taxa_after_filter))
    }, helpers = list(
      filter_model_input = filter_model_input,
      apply_disambiguated_taxrank = apply_disambiguated_taxrank,
      build_interaction_choices = build_interaction_choices,
      expand_interaction_columns = expand_interaction_columns,
      resolve_current_taxa_labels = resolve_current_taxa_labels
    ), trigger = function() if (maaslin2_run_nonce() > 0L) maaslin2_run_nonce(),
    report_errors = TRUE)

    register_queue_button(maaslin2_job, maaslin2_running, session, "toggle-maaslin2-run-btn",
                          "run_maaslin2_btn", "Run MaAsLin2")
    observe({
      outcome <- queued_analysis_outcome(maaslin2_job)
      if (!outcome$ok) {
        showNotification(paste("MaAsLin2 execution failed:", outcome$message), type = "error", duration = NULL)
        return(invisible(NULL))
      }
      run <- outcome$value
      last_run_settings(run$settings)
      taxa_counts(run$counts)
      for (notice in run$notices) showNotification(notice, type = "warning", duration = 8)
    })

    maaslin2_res <- reactive({
      run <- tryCatch(maaslin2_job(),
        `analysis-queue-pending` = function(e) req(FALSE, cancelOutput = TRUE)
      )
      run$result
    })

    display_maaslin2_res <- reactive({
      req(!is.null(input$run_maaslin2_btn) && input$run_maaslin2_btn > 0)
      result <- maaslin2_res()
      validate(
        need(!is.null(last_run_settings()), "Click 'Run MaAsLin2' to generate results."),
        need(!results_stale(), "Analysis settings changed after the last run. Click 'Run MaAsLin2' to update all result tabs.")
      )
      result
    })

    association_cells <- reactive({
      res <- attr(display_maaslin2_res(), "association_results")
      q <- input$association_q
      top <- input$association_top
      validate(
        need(length(q) == 1L && is.finite(q) && q >= 0 && q <= 1, "Enter a q-value threshold between 0 and 1."),
        need(length(top) == 1L && is.finite(top) && top %in% 1:50, "Enter a maximum between 1 and 50 taxa."),
        need(all(c("feature", "metadata", "value", "coef", "qval") %in% names(res)),
             "Association estimates are unavailable for this run.")
      )
      res <- res[order(res$qval, na.last = TRUE), , drop = FALSE]
      significant <- is.finite(res$coef) & is.finite(res$qval) & res$qval <= q
      taxa <- head(unique(as.character(res$feature[significant])), top)
      validate(need(length(taxa) > 0, sprintf("No associations meet q ≤ %g.", q)))
      res <- res[res$feature %in% taxa, , drop = FALSE]
      res$term <- as.character(res$metadata)
      has_level <- !is.na(res$value) & nzchar(res$value) & res$value != res$metadata
      res$term[has_level] <- paste(res$metadata[has_level], res$value[has_level], sep = " / ")
      terms <- unique(res$term)
      res$x <- match(res$term, terms)
      res$y <- match(res$feature, rev(taxa))
      labels <- res$taxon_label[match(rev(taxa), res$feature)]
      missing <- is.na(labels) | !nzchar(labels)
      labels[missing] <- rev(taxa)[missing]
      duplicated_labels <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
      labels[duplicated_labels] <- paste0(labels[duplicated_labels], " [", rev(taxa)[duplicated_labels], "]")
      cells <- tidyr::expand_grid(x = seq_along(terms), y = seq_along(taxa))
      values <- res[, c("x", "y", "coef", "qval")]
      cells <- dplyr::left_join(cells, values[!duplicated(values[c("x", "y")]), ], by = c("x", "y"))
      cells$coef[!is.finite(cells$coef)] <- NA_real_
      list(data = cells, terms = terms, taxa = labels, q = q)
    })

    association_plot <- reactive({
      view <- association_cells()
      cells <- view$data
      marked <- cells[which(is.finite(cells$coef) & cells$qval <= view$q), , drop = FALSE]
      font_size <- input$base_size
      req(isTruthy(font_size), is.finite(font_size))
      ggplot2::ggplot(cells, ggplot2::aes(x, y, fill = coef)) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(data = marked, label = "*", colour = "black",
                           size = 5 * font_size / 11, vjust = 0.8) +
        differential_heatmap_fill("Model coefficient") +
        ggplot2::scale_x_continuous(breaks = seq_along(view$terms), labels = view$terms) +
        ggplot2::scale_y_continuous(breaks = seq_along(view$taxa), labels = view$taxa) +
        ggplot2::labs(x = "Model term / level", y = NULL,
                      subtitle = if (continuous_primary()) sprintf("* q ≤ %g", view$q) else
                        sprintf("* q ≤ %g | Selected group reference: %s", view$q, input$reference_level),
                      caption = "Gray indicates an unavailable estimate.") +
        ggplot2::theme_minimal(base_size = font_size) +
        plot_legend_theme() +
        plot_axis_label_theme(font_size, 11) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
                       axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                       legend.position = "right")
    })

    association_dimensions <- reactive({
      width <- input$plot_width
      height <- input$plot_height
      req(isTruthy(width), isTruthy(height), is.finite(width), is.finite(height), width > 0, height > 0)
      list(width = as.integer(width), height = as.integer(height))
    })

    output$association_heatmap_container <- renderUI({
      size <- association_dimensions()
      div(
        style = "overflow-x: auto; margin-bottom: 12px;",
        analysis_plot_loading(
          plotOutput(session$ns("association_heatmap"),
                     width = paste0(size$width, "px"), height = paste0(size$height, "px"),
                     click = session$ns("association_cell")),
          "MaAsLin2 association heatmap", width = paste0(size$width, "px")
        )
      )
    })

    output$association_heatmap <- renderPlot(
      association_plot(),
      width = function() association_dimensions()$width,
      height = function() association_dimensions()$height
    )

    output$association_detail <- renderText({
      view <- association_cells()
      click <- input$association_cell
      req(click)
      x <- round(click$x)
      y <- round(click$y)
      cell <- view$data[view$data$x == x & view$data$y == y, , drop = FALSE]
      req(nrow(cell) == 1)
      sprintf("%s | %s | Coefficient: %s | q-value: %s",
              view$taxa[y], view$terms[x],
              if (is.na(cell$coef)) "unavailable" else format(cell$coef, digits = 4),
              if (is.na(cell$qval)) "unavailable" else format(cell$qval, digits = 4))
    })

    output$download_association_heatmap <- downloadHandler(
      "maaslin2-association-heatmap.png",
      function(file) {
        size <- association_dimensions()
        ggplot2::ggsave(file, association_plot(), device = "png", dpi = 300,
                        units = "in", width = size$width / 72, height = size$height / 72)
      }
    )

    output$model_formula_preview <- renderUI({
      req(input$group_var)
      group_var <- group_selection_info()$group_var
      covariates <- input$fix_covariates
      if (is.null(covariates) || length(covariates) == 0) {
        covariates <- character(0)
      }
      covariates <- covariates[nzchar(covariates)]
      covariates <- unique(setdiff(covariates, group_var))
      interaction_terms <- input$fix_interactions
      if (is.null(interaction_terms) || length(interaction_terms) == 0) {
        interaction_terms <- character(0)
      }
      interaction_terms <- interaction_terms[nzchar(interaction_terms)]
      valid_interactions <- build_interaction_choices(group_var, covariates)
      interaction_terms <- intersect(interaction_terms, valid_interactions)
      random_effects <- input$random_effects
      if (is.null(random_effects) || length(random_effects) == 0) {
        random_effects <- character(0)
      }
      random_effects <- random_effects[nzchar(random_effects)]
      random_effects <- unique(setdiff(random_effects, "SampleID"))
      fixed_effects <- unique(c(group_var, covariates))
      model_formula_box(c(
        paste0("Applied fixed_effects: ", paste(fixed_effects, collapse = " + ")),
        if (length(interaction_terms) > 0) {
          paste0("Selected interactions (expanded into derived metadata columns at run time): ",
                 paste(interaction_terms, collapse = ", "))
        },
        paste0("Applied random_effects: ",
               if (length(random_effects) > 0) paste(random_effects, collapse = " + ") else "NULL")
      ))
    })

    round_numeric_columns <- function(df, digits = 2, exclude_cols = c("pval", "qval", "p_val", "q_val")) {
      is_num_col <- vapply(df, is.numeric, logical(1))
      round_target_cols <- setdiff(names(df)[is_num_col], exclude_cols)
      df[round_target_cols] <- lapply(df[round_target_cols], function(x) round(x, digits))
      df
    }

    maaslin2_table_data <- reactive({
      req(display_maaslin2_res())
      res <- display_maaslin2_res()

      if (!continuous_primary() && "coef" %in% colnames(res)) {
        coef_num_raw <- suppressWarnings(as.numeric(res$coef))
        coef_num <- coef_num_raw
        res$coef <- coef_num
        res$exp_coef <- exp(coef_num)
        res$lfc <- coef_num / log(2)
      } else if (!continuous_primary()) {
        res$exp_coef <- NA_real_
        res$lfc <- NA_real_
      }

      core_cols <- c("metadata", "value", "coef", "exp_coef", "lfc", "stderr", "N", "pval", "qval")
      taxonomy_cols <- intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), colnames(res))
      id_cols <- intersect(c("feature_id"), colnames(res))
      metric_cols <- intersect(core_cols, colnames(res))
      used_cols <- unique(c(taxonomy_cols, id_cols, metric_cols))
      remaining_cols <- setdiff(colnames(res), c(used_cols, "feature"))
      res[, c(used_cols, remaining_cols), drop = FALSE]
    })

    maaslin2_processed <- reactive({
      req(display_maaslin2_res())
      res <- display_maaslin2_res()
      selected_levels <- group_selection_info()$selected_levels
      ref_level <- input$reference_level

      coef_values_raw <- suppressWarnings(as.numeric(res$coef))
      coef_values <- coef_values_raw
      lfc_values <- coef_values / log(2)
      se_values <- if ("stderr" %in% colnames(res)) suppressWarnings(as.numeric(res$stderr)) else rep(NA_real_, nrow(res))
      p_values <- if ("pval" %in% colnames(res)) suppressWarnings(as.numeric(res$pval)) else rep(NA_real_, nrow(res))
      q_values <- if ("qval" %in% colnames(res)) suppressWarnings(as.numeric(res$qval)) else p.adjust(p_values, method = input$correction)

      taxonomy_cols <- intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), colnames(res))
      taxonomy_df <- if (length(taxonomy_cols) > 0) res[, taxonomy_cols, drop = FALSE] else NULL

      base_df <- data.frame(
        contrast = if ("value" %in% colnames(res)) as.character(res$value) else NA_character_,
        feature_id = res$feature_id,
        coef = coef_values,
        lfc = lfc_values,
        se = se_values,
        p_val = p_values,
        q_val = q_values,
        stringsAsFactors = FALSE
      )

      if (!is.null(taxonomy_df)) {
        base_df <- cbind(taxonomy_df, base_df)
      }
      facet_levels <- setdiff(selected_levels, ref_level)
      if (length(facet_levels) > 0) {
        base_df$contrast <- factor(base_df$contrast, levels = facet_levels)
      } else {
        base_df$contrast <- factor(base_df$contrast)
      }

      contrast_label <- as.character(base_df$contrast)
      contrast_label[is.na(contrast_label) | !nzchar(contrast_label)] <- "selected comparison levels"
      base_df$direction <- ifelse(
        base_df$lfc > 0,
        paste0("Increase in ", contrast_label),
        paste0("Decrease in ", contrast_label)
      )
      base_df
    })

    selected_plot_data <- reactive({
      req(maaslin2_processed())
      maaslin2_processed()
    })

    output$maaslin2_table <- renderDT({
      req(maaslin2_table_data())
      res <- maaslin2_table_data()
      datatable(
        res,
        options = list(scrollX = TRUE),
        selection = "single",
        class = "compact stripe hover cell-border",
        style = "bootstrap"
      ) %>%
        DT::formatRound(columns = names(res)[vapply(res, is.numeric, logical(1))], digits = 2) %>%
        formatStyle(
          columns = colnames(res),
          `font-size` = "11px",
          `padding` = "4px"
        )
    })

    selected_table_association <- reactive({
      res <- display_maaslin2_res()
      selected <- input$maaslin2_table_rows_selected
      req(length(selected) == 1L, selected %in% seq_len(nrow(res)))
      row <- res[selected, , drop = FALSE]
      detail <- attr(res, "table_association_data")
      feature <- unname(detail$features[row$feature_id])
      validate(need(length(feature) == 1L && feature %in% names(detail$abundance),
                    "Observed values are unavailable for this result."))
      ids <- detail$abundance[[1L]]
      data <- data.frame(
        predictor = unname(detail$predictor[ids]),
        abundance = as.numeric(detail$abundance[[feature]])
      )
      if (!is.null(detail$reference)) {
        levels <- c(detail$reference, as.character(row$value))
        data$predictor <- factor(as.character(data$predictor), levels = unique(levels))
      }
      data <- data[!is.na(data$predictor) & is.finite(data$abundance), , drop = FALSE]
      validate(need(nrow(data) > 0L, "No observed values are available for this result."))
      list(data = data, row = row, variable = detail$variable, method = detail$method,
           feature = feature, reference = detail$reference)
    })

    output$table_association_detail <- renderUI({
      detail <- selected_table_association()
      size <- association_dimensions()
      row <- detail$row
      contrast <- if (!is.null(detail$reference)) {
        paste0(" (", row$value, " vs ", detail$reference, ")")
      }
      tagList(
        hr(), h5("Association Detail"),
        p(strong(paste0(detail$feature, " / ", detail$variable, contrast))),
        p(sprintf("Model coefficient: %s | q-value: %s",
                  format(row$coef, digits = 4), format(row$qval, digits = 4))),
        p("The figure shows observed sample values. The coefficient and q-value come from the fitted model."),
        div(style = "overflow-x: auto;",
            analysis_plot_loading(
              plotOutput(session$ns("table_association_plot"),
                         width = paste0(size$width, "px"), height = paste0(size$height, "px")),
              "association detail plot", width = paste0(size$width, "px")
            ))
      )
    })

    output$table_association_plot <- renderPlot({
      detail <- selected_table_association()
      plot <- ggplot2::ggplot(detail$data, ggplot2::aes(predictor, abundance))
      if (is.factor(detail$data$predictor)) {
        plot <- plot +
          ggplot2::geom_boxplot(ggplot2::aes(fill = predictor), width = 0.48, alpha = 0.55,
                                colour = "#264653", outlier.shape = NA, box.linewidth = 0.45, show.legend = FALSE) +
          ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42),
                              colour = "#264653", alpha = 0.55, size = 1.8) +
          ggplot2::scale_fill_manual(values = c("#8ab7c8", "#e9a47e")) +
          ggplot2::scale_x_discrete(
            limits = function(values) levels(plot_order_factor(values, detail$variable, plot_order(), values)),
            labels = scales::label_wrap(18)
          )
      } else {
        plot <- plot + ggplot2::geom_point(colour = "#287a8b", alpha = 0.7, size = 2)
      }
      plot + ggplot2::labs(x = detail$variable,
                           y = if (identical(detail$method, "ZINB")) "Read count" else "Log-transformed relative abundance") +
        ggplot2::theme_minimal(base_size = input$base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                       panel.grid.major.x = ggplot2::element_blank(),
                       axis.title = ggplot2::element_text(face = "bold", colour = "#243746"))
    }, width = function() association_dimensions()$width,
    height = function() association_dimensions()$height)

    output$download_maaslin2_table <- downloadHandler(
      filename = function() {
        paste0("maaslin2_table_", maaslin2_download_tag(), "_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        req(maaslin2_table_data())
        readr::write_tsv(round_numeric_columns(maaslin2_table_data(), digits = 2), file)
      }
    )

    resolve_current_taxa_labels <- function(df, tax_level) {
      is_unassigned_taxa <- function(x) {
        x <- as.character(x)
        x_trim <- trimws(x)
        is.na(x_trim) | !nzchar(x_trim) | grepl("unassigned|uncultured", x_trim, ignore.case = TRUE)
      }

      is_raw_placeholder_taxa <- function(x) {
        x <- as.character(x)
        x_trim <- trimws(x)
        x_norm <- tolower(gsub("^[a-z]__", "", x_trim))
        is.na(x_trim) | !nzchar(x_trim) | grepl("unassigned|uncultured", x_norm, ignore.case = TRUE)
      }

      # Extract the token that matches the requested rank prefix from a hierarchy string.
      extract_current_rank <- function(x, rank_name) {
        x <- as.character(x)
        if (is.na(x) || !nzchar(trimws(x))) {
          return(NA_character_)
        }

        prefix_map <- list(
          Kingdom = c("k__", "d__", "kingdom__", "domain__"),
          Phylum = c("p__", "phylum__"),
          Class = c("c__", "class__"),
          Order = c("o__", "order__"),
          Family = c("f__", "family__"),
          Genus = c("g__", "genus__"),
          Species = c("s__", "species__"),
          Strain = c("t__", "strain__")
        )
        prefixes <- prefix_map[[rank_name]]
        if (is.null(prefixes) || length(prefixes) == 0) {
          return(x)
        }

        x_trim <- trimws(x)
        parts <- if (grepl(";", x_trim, fixed = TRUE)) {
          trimws(unlist(strsplit(x_trim, ";", fixed = TRUE)))
        } else {
          x_trim
        }
        parts <- parts[nzchar(parts)]
        if (length(parts) == 0) {
          return(NA_character_)
        }

        lower_parts <- tolower(parts)
        hit_mask <- Reduce(`|`, lapply(prefixes, function(px) {
          startsWith(lower_parts, tolower(px))
        }))
        hit_idx <- which(hit_mask)
        if (length(hit_idx) > 0) {
          token <- parts[hit_idx[1]]
          token <- gsub("_+$", "", token)
          return(token)
        }

        # For non-hierarchy scalar values, keep the original token.
        if (!grepl(";", x_trim, fixed = TRUE)) {
          return(x_trim)
        }

        NA_character_
      }

      rank_order <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "Strain")
      out <- if (identical(tax_level, "ASV")) {
        if ("feature_id" %in% colnames(df)) as.character(df$feature_id) else rep(NA_character_, nrow(df))
      } else {
        label_vec <- rep(NA_character_, nrow(df))
        if (tax_level %in% rank_order) {
          selected_idx <- match(tax_level, rank_order)
          raw_rank_vals <- as.character(df[[tax_level]])
          current_rank_vals <- sapply(raw_rank_vals, function(x) extract_current_rank(x, tax_level), USE.NAMES = FALSE)
          
          # Initialize with extracted current rank value
          label_vec <- current_rank_vals

          # For unassigned current taxa, use the nearest parent rank label.
          is_unassigned_idx <- is_unassigned_taxa(label_vec)
          if (any(is_unassigned_idx)) {
            # Get parent ranks in order
            parent_ranks <- rev(rank_order[seq_len(selected_idx - 1)])
            parent_ranks <- parent_ranks[parent_ranks %in% colnames(df)]
            if (length(parent_ranks) > 0) {
              parent_vals <- rep("UnclassifiedParent", nrow(df))
              for (parent_rank in parent_ranks) {
                candidate_vals <- as.character(df[[parent_rank]])
                candidate_vals <- sapply(candidate_vals, function(x) extract_current_rank(x, parent_rank), USE.NAMES = FALSE)
                candidate_placeholder_idx <- is_unassigned_taxa(candidate_vals)
                use_idx <- is_unassigned_idx & parent_vals == "UnclassifiedParent" & !candidate_placeholder_idx
                parent_vals[use_idx] <- candidate_vals[use_idx]
              }
              label_vec[is_unassigned_idx] <- parent_vals[is_unassigned_idx]
            }
          }
        }
        label_vec
      }

      fallback_label <- rep("UnclassifiedParent", nrow(df))
      out[is.na(out) | !nzchar(out) | is_raw_placeholder_taxa(out)] <- fallback_label[is.na(out) | !nzchar(out) | is_raw_placeholder_taxa(out)]
      out
    }

    maaslin2_download_tag <- function() {
      group <- gsub("[^A-Za-z0-9_]+", "_", group_selection_info()$group_var)
      if (continuous_primary()) return(paste0(group, "_continuous"))
      paste0(group, "_ref_", gsub("[^A-Za-z0-9_]+", "_", input$reference_level))
    }

    forest_plot_reactive <- reactive({
      res <- selected_plot_data()
      predictor <- group_selection_info()$group_var
      if (continuous_primary()) res$contrast <- predictor
      res <- res %>%
        dplyr::filter(is.finite(coef), is.finite(se), se >= 0) %>%
        dplyr::group_by(contrast) %>%
        dplyr::arrange(dplyr::desc(abs(coef)), feature_id, .by_group = TRUE) %>%
        dplyr::slice_head(n = 10) %>%
        dplyr::ungroup()
      validate(need(nrow(res) > 0, "No estimates with finite standard errors are available."))
      res$margin <- stats::qnorm(0.975) * res$se
      res$plot_row <- factor(res$feature_id, levels = rev(res$feature_id))
      labels <- stats::setNames(resolve_current_taxa_labels(res, input$tax_level), res$feature_id)
      ggplot2::ggplot(res, ggplot2::aes(coef, plot_row)) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = "dotted") +
        ggplot2::geom_segment(ggplot2::aes(x = coef - margin, xend = coef + margin, yend = plot_row),
                              linewidth = 0.55, colour = "#007782") +
        ggplot2::geom_point(size = 2.5, colour = "#007782") +
        ggplot2::facet_wrap(~ contrast, scales = "free_y") +
        ggplot2::scale_y_discrete(labels = labels) +
        ggplot2::labs(x = "Regression coefficient (\u03b2)", y = NULL,
                      subtitle = if (!continuous_primary()) paste(predictor, "| Reference group", input$reference_level),
                      caption = "Up to 10 estimates per contrast. Lines show approximate 95% Wald CIs.") +
        ggplot2::theme_bw(base_size = req(input$base_size)) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11)
    })

    output$maaslin2_forest_ui <- fixed_size_plot_ui("maaslin2_forest", 700, 400,
                                                    plot_label = "MaAsLin2 forest plot")
    output$maaslin2_forest <- renderPlot({
      if (isTRUE(maaslin2_running())) {
        plot_status_stop(plot_loading_message("MaAsLin2 forest plot"), "loading")
      }
      forest_plot_reactive()
    }, width = function() req(input$plot_width), height = function() req(input$plot_height))

    volcano_plot_reactive <- reactive({
      req(selected_plot_data(), input$volcano_y_axis, input$base_size)
      res <- selected_plot_data()
      continuous <- continuous_primary()
      if (continuous) res$lfc <- res$coef
      selected_levels <- group_selection_info()$selected_levels
      target_levels <- setdiff(selected_levels, input$reference_level)
      target_label <- if (length(target_levels) == 1) target_levels[1] else "selected comparison levels"

      y_col_name <- input$volcano_y_axis
      y_axis_label <- if (y_col_name == "q_val") expression("-log"[10] * "(adjusted p-value)") else expression("-log"[10] * "(p-value)")
      y_data <- res[[y_col_name]]

      valid <- is.finite(res$lfc) & is.finite(y_data) & y_data >= 0 & y_data <= 1
      plot_df <- res[valid, , drop = FALSE]
      validate(
        need(nrow(plot_df) > 0, "No valid rows to plot. Check MaAsLin2 results.")
      )
      effect_cutoff <- input$effect_cutoff
      validate(need(length(effect_cutoff) == 1L && is.finite(effect_cutoff) && effect_cutoff >= 0,
                    "Choose a nonnegative absolute effect threshold."))
      alpha <- plot_alpha()
      metric <- y_data[valid]
      plot_df$y_metric <- -log10(metric)
      zero_caption <- NULL
      if (any(metric == 0)) {
        peak <- max(-log10(alpha), plot_df$y_metric[metric > 0])
        cap <- peak + max(1, peak * 0.05)
        plot_df$y_metric[metric == 0] <- cap
        zero_caption <- sprintf("Zero %s-values are shown at y = %.2f.", substr(y_col_name, 1, 1), cap)
      }
      significant <- metric < alpha & abs(plot_df$lfc) >= effect_cutoff
      plot_df$diffexpressed <- dplyr::case_when(
        significant & plot_df$lfc > 0 ~ "Increased",
        significant & plot_df$lfc < 0 ~ "Decreased",
        TRUE ~ "Not significant"
      )
      plot_df$diffexpressed <- factor(plot_df$diffexpressed, levels = c("Decreased", "Not significant", "Increased"))
      label_by_rank <- make.unique(resolve_current_taxa_labels(plot_df, input$tax_level))
      plot_df$delabel <- ifelse(plot_df$diffexpressed == "Not significant", "", label_by_rank)
      y_upper <- max(5, max(plot_df$y_metric, -log10(alpha)) + 1)
      x_abs_max <- max(1, ceiling(max(abs(plot_df$lfc), effect_cutoff) + 0.5))
      x_lim <- c(-x_abs_max, x_abs_max)
      x_step <- max(1, ceiling((2 * x_abs_max) / 10))
      x_breaks <- seq(from = -x_abs_max, to = x_abs_max, by = x_step)

      p <- ggplot(plot_df, aes(x = lfc, y = y_metric, col = diffexpressed, label = delabel)) +
        geom_vline(xintercept = unique(c(-effect_cutoff, effect_cutoff)), col = "gray", linetype = "dashed", linewidth = 0.4) +
        geom_hline(yintercept = -log10(alpha), col = "gray", linetype = "dashed", linewidth = 0.4) +
        geom_point(size = 2.8, alpha = 0.9) +
        scale_color_manual(
          values = c("Decreased" = "#00AFBB", "Not significant" = "grey", "Increased" = "#bb0c00"),
          breaks = c("Decreased", "Not significant", "Increased"),
          labels = c(
            "Decreased" = "Decreased",
            "Not significant" = "Not significant",
            "Increased" = "Increased"
          ),
          drop = FALSE
        ) +
        coord_cartesian(ylim = c(0, y_upper), xlim = x_lim) +
        scale_x_continuous(breaks = x_breaks) +
        labs(title = if (continuous) "MaAsLin2 volcano plot" else
               paste0(input$tax_level, "-Level MaAsLin2 Volcano plot (reference: ", input$reference_level, ")"),
             x = if (continuous) paste("Coefficient per", effect_unit(), "of", group_var_resolved()) else expression("log"[2] * "FC"),
             caption = zero_caption, y = y_axis_label,
             color = "Direction",
             subtitle = if (continuous) paste("Continuous predictor:", group_var_resolved()) else
               paste0("Positive log2FC = increased in ", target_label, " (vs ", input$reference_level, ")")) +
        theme_minimal(base_size = input$base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11) +
        plot_title_theme(input$base_size, subtitle = TRUE) +
        theme(
          plot.subtitle = element_text(size = 12),
          axis.title = element_text(size = 14)
        )

      if (!continuous && "contrast" %in% colnames(plot_df)) {
        p <- p + facet_wrap(~ contrast, scales = "free_x", drop = FALSE)
      }

      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(max.overlaps = Inf, size = 3.5, show.legend = FALSE)
      } else {
        p <- p + geom_text(size = 3.5, vjust = -0.8, show.legend = FALSE, check_overlap = TRUE)
      }

      p
    })

    bar_plot_reactive <- reactive({
      req(selected_plot_data(), input$volcano_y_axis, input$base_size)
      res <- selected_plot_data()
      continuous <- continuous_primary()
      if (continuous) res$lfc <- res$coef
      selected_levels <- group_selection_info()$selected_levels
      target_levels <- setdiff(selected_levels, input$reference_level)
      target_label <- if (length(target_levels) == 1) target_levels[1] else "selected comparison levels"
      sig_col <- input$volcano_y_axis
      plot_df <- res[is.finite(res[[sig_col]]) & res[[sig_col]] < plot_alpha() & is.finite(res$lfc), , drop = FALSE]
      if (nrow(plot_df) == 0) {
        plot_df <- res[is.finite(res$lfc), , drop = FALSE]
      }
      validate(
        need(nrow(plot_df) > 0, "No valid rows to plot for bar chart.")
      )

      top_n <- 10

      if ("contrast" %in% colnames(plot_df)) {
        res_top <- plot_df %>%
          dplyr::group_by(contrast) %>%
          dplyr::slice_max(order_by = abs(lfc), n = top_n, with_ties = FALSE) %>%
          dplyr::ungroup()
      } else {
        res_top <- plot_df[order(abs(plot_df$lfc), decreasing = TRUE), , drop = FALSE]
        res_top <- res_top[seq_len(min(top_n, nrow(res_top))), , drop = FALSE]
      }

      sig_values <- suppressWarnings(as.numeric(res_top[[sig_col]]))
      res_top$stat_value_label <- ifelse(
        is.na(sig_values),
        "NA",
        formatC(sig_values, format = "e", digits = 2)
      )
      res_top$taxa_label_current <- make.unique(resolve_current_taxa_labels(res_top, input$tax_level))

      res_top$direction <- ifelse(res_top$lfc > 0, "Increased", "Decreased")
      res_top$direction <- factor(res_top$direction, levels = c("Decreased", "Increased"))
      y_abs_max <- max(abs(res_top$lfc), na.rm = TRUE)
      if (!is.finite(y_abs_max) || y_abs_max <= 0) {
        y_abs_max <- 1
      }
      label_offset <- y_abs_max * 0.08
      label_right <- max(0, max(res_top$lfc, na.rm = TRUE)) + label_offset
      res_top$label_y <- label_right
      res_top$label_hjust <- 0
      y_limits <- c(min(res_top$lfc, na.rm = TRUE), label_right + (label_offset * 4))

      p <- ggplot(res_top, aes(x = reorder(taxa_label_current, lfc), y = lfc, fill = direction)) +
        geom_col(color = "black") +
        geom_text(
          aes(y = label_y, label = stat_value_label, hjust = label_hjust),
          size = 3
        ) +
        coord_flip(clip = "off") +
        scale_y_continuous(limits = y_limits) +
        scale_fill_manual(
          values = c("Decreased" = "blue", "Increased" = "red"),
          breaks = c("Decreased", "Increased"),
          labels = c(
            "Decreased" = if (continuous) "Negative coefficient" else paste0("Decrease in ", target_label),
            "Increased" = if (continuous) "Positive coefficient" else paste0("Increase in ", target_label)
          ),
          drop = FALSE
        ) +
        labs(title = if (continuous) "Top MaAsLin2 associations by coefficient magnitude" else
               paste0("Top ", top_n, " ", input$tax_level, "-Level Differential Taxa by log2FC (reference: ", input$reference_level, ")"),
             x = input$tax_level,
             y = if (continuous) paste("Coefficient per", effect_unit(), "of", group_var_resolved()) else expression("log"[2] * "FC"),
             fill = "Direction") +
        theme_bw(base_size = input$base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11) +
        plot_title_theme(input$base_size) +
        theme(
          plot.margin = ggplot2::margin(6, 90, 6, 90)
        )

      if (!continuous && "contrast" %in% colnames(res_top)) {
        p <- p + facet_wrap(~ contrast, scales = "free_y", drop = FALSE)
      }

      p
    })

    output$maaslin2_plot_ui <- fixed_size_plot_ui("maaslin2_plot", 700, 400,
                                                  plot_label = "MaAsLin2 volcano plot")
    output$maaslin2_plot <- renderPlot(
      {
        if (is.null(input$run_maaslin2_btn) || input$run_maaslin2_btn < 1) {
          plot_status_stop("Click 'Run MaAsLin2' to start analysis.")
        }
        if (isTRUE(maaslin2_running())) {
          plot_status_stop(plot_loading_message("MaAsLin2 volcano plot"), "loading")
        }
        volcano_plot_reactive()
      },
      height = function() {
        if (is.null(input$run_maaslin2_btn) || input$run_maaslin2_btn < 1) {
          200
        } else {
          h <- suppressWarnings(as.numeric(input$plot_height))
          if (!is.finite(h) || is.na(h) || h <= 0) 400 else h
        }
      },
      width = function() {
        w <- suppressWarnings(as.numeric(input$plot_width))
        if (!is.finite(w) || is.na(w) || w <= 0) 700 else w
      }
    )

    output$maaslin2_barplot_ui <- fixed_size_plot_ui("maaslin2_barplot", 700, 400,
                                                     plot_label = "MaAsLin2 coefficient bar plot")
    output$maaslin2_barplot <- renderPlot(
      {
        if (is.null(input$run_maaslin2_btn) || input$run_maaslin2_btn < 1) {
          plot_status_stop("Click 'Run MaAsLin2' to start analysis.")
        }
        if (isTRUE(maaslin2_running())) {
          plot_status_stop(plot_loading_message("MaAsLin2 coefficient bar plot"), "loading")
        }
        bar_plot_reactive()
      },
      height = function() {
        if (is.null(input$run_maaslin2_btn) || input$run_maaslin2_btn < 1) {
          200
        } else {
          h <- suppressWarnings(as.numeric(input$plot_height))
          if (!is.finite(h) || is.na(h) || h <= 0) 400 else h
        }
      },
      width = function() {
        w <- suppressWarnings(as.numeric(input$plot_width))
        if (!is.finite(w) || is.na(w) || w <= 0) 700 else w
      }
    )

    output$download_volcano <- downloadHandler(
      filename = function() {
        paste0("maaslin2_volcano_", maaslin2_download_tag(), ".png")
      },
      content = function(file) {
        req(input$plot_height, input$plot_width)
        ggplot2::ggsave(file, plot = volcano_plot_reactive(), device = "png",
                        width = input$plot_width / 100, height = input$plot_height / 100,
                        dpi = 300)
      }
    )

    output$download_forest <- downloadHandler(
      filename = function() paste0("maaslin2_forest_", maaslin2_download_tag(), ".png"),
      content = function(file) {
        ggplot2::ggsave(file, plot = forest_plot_reactive(), device = "png",
                        width = req(input$plot_width) / 100, height = req(input$plot_height) / 100,
                        dpi = 300)
      }
    )

    output$download_barplot <- downloadHandler(
      filename = function() {
        paste0("maaslin2_barplot_", maaslin2_download_tag(), ".png")
      },
      content = function(file) {
        req(input$plot_height, input$plot_width)
        ggplot2::ggsave(file, plot = bar_plot_reactive(), device = "png",
                        width = input$plot_width / 100, height = input$plot_height / 100,
                        dpi = 300)
      }
    )

    output$maaslin2_legend_box <- renderUI({
      req_plot_legend_tab(session, "MaAsLin2")
      active_tab <- if (is.null(input$maaslin2_active_tab) || !nzchar(input$maaslin2_active_tab)) "Summary Plot" else input$maaslin2_active_tab
      if (active_tab %in% c("Table", "Summary Plot")) {
        return(NULL)
      }
      tags$div(
        style = "clear: both; position: relative; z-index: 2;",
        tags$div(
          style = "color: #1f2937; font-size: 12.5px; line-height: 1.55;",
          maaslin2_figure_legend()
        )
      )
    })
    outputOptions(output, "maaslin2_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$maaslin2_status_box <- renderUI({
      tags$div(
        class = "app-result-card app-status-card",
        style = "position: relative; z-index: 2;",
        verbatimTextOutput(session$ns("group_sample_counts"))
      )
    })

    output$maaslin2_status_separator <- renderUI({
      tags$hr(class = "app-result-separator", style = "position: relative; z-index: 2;")
    })

    maaslin2_figure_legend <- function() {
      req(display_maaslin2_res())
      req(input$tax_level)
      active_tab <- if (is.null(input$maaslin2_active_tab) || !nzchar(input$maaslin2_active_tab)) "Summary Plot" else input$maaslin2_active_tab
      y_metric_label <- if (identical(input$volcano_y_axis, "q_val")) {
        paste(input$correction, "adjusted p-value (q-value)")
      } else {
        "raw p-value"
      }
      legend_title <- if (identical(active_tab, "Forest plot")) {
        "MaAsLin2 forest plot"
      } else if (identical(active_tab, "Summary Plot")) {
        "MaAsLin2 association heatmap"
      } else if (identical(active_tab, "Bar plot")) {
        "MaAsLin2 differential taxa bar plot"
      } else if (identical(active_tab, "Table")) {
        "MaAsLin2 results table"
      } else {
        "MaAsLin2 volcano plot"
      }
      legend_body <- if (identical(active_tab, "Forest plot")) {
        sprintf("Points show %sregression coefficients with approximate 95%% confidence intervals (normal approximation). Each panel shows up to 10 taxa ranked by absolute coefficient.",
                if (isTRUE(attr(display_maaslin2_res(), "adjusted"))) "adjusted " else "")
      } else if (identical(active_tab, "Summary Plot")) {
        sprintf(
          "Cell colors show model coefficients. Red is positive, blue is negative, and gray indicates an unavailable estimate. An asterisk (*) marks a coefficient with q ≤ %g.",
          association_cells()$q
        )
      } else if (continuous_primary() && identical(active_tab, "Volcano plot")) {
        paste0(
          "The x-axis shows the model effect per ", effect_unit(), " increase in ", group_var_resolved(),
          ", with other model terms held fixed. The y-axis shows -log10(", y_metric_label,
          "). Dashed lines mark an absolute effect of ", input$effect_cutoff, " and ", plot_alpha(), " ",
          "on the selected significance scale."
        )
      } else if (continuous_primary()) {
        paste0("Effects are estimated per ", effect_unit(), " increase in ", group_var_resolved(),
               " on the fitted model scale, with other model terms held fixed.")
      } else if (identical(active_tab, "Bar plot")) {
        paste0(
          "Bars show the top 10 taxa ranked by absolute log2 fold-change (log2FC) from MaAsLin2 at ",
          tolower(input$tax_level),
          " level against reference group ",
          input$reference_level,
          ". Red indicates taxa increased in the comparison group and blue indicates taxa decreased. ",
          "After model terms are set, taxa are filtered by prevalence > ",
          input$prevalence_filter_pct,
          "% and zero-variance taxa are removed."
        )
      } else if (identical(active_tab, "Table")) {
        paste0(
          "This table reports MaAsLin2 coefficient estimates, transformed effect sizes, and significance values for selected contrasts at ",
          tolower(input$tax_level),
          " level. Reference group is ",
          input$reference_level,
          ". After model terms are set, prevalence filtering (> ",
          input$prevalence_filter_pct,
          "%) and zero-variance removal are applied."
        )
      } else {
        paste0(
          "Points represent taxa modeled by MaAsLin2 at ",
          tolower(input$tax_level),
          " level. The x-axis is log2FC relative to reference group ",
          input$reference_level,
          ", and the y-axis is -log10(",
          y_metric_label,
          "). Dashed lines indicate |log2FC| = ", input$effect_cutoff, " and p/q = ", plot_alpha(), ". ",
          "After model terms are set, taxa are filtered by prevalence > ",
          input$prevalence_filter_pct,
          "% and zero-variance taxa are removed."
        )
      }
      tags$div(
        tags$div(
          style = "font-weight: 600; margin-bottom: 4px;",
          legend_title
        ),
        tags$div(legend_body)
      )
    }


    reactive({
      tab <- display_maaslin2_res()
      req(!continuous_primary())
      model <- attr(tab, "da_input")
      rank <- input$tax_level
      ps <- apply_disambiguated_taxrank(ps_obj(), rank)
      da_result(ps, rank, model$group, input$reference_level, model$ids, model$taxonomy,
                da_rows(model$features, tab$value, tab$coef, tab$pval, tab$qval), "Coefficient")
    })
  })
}
