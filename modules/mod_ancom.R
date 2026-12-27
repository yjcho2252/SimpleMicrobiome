## UI
mod_ancom_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$style(HTML("
      .well h4 { font-size: 16px; }
      .well h5 { font-size: 13px; }
      .well .control-label { font-size: 12px; }
      .well .checkbox label { font-size: 12px; }
      .well .form-control { font-size: 12px; }
      .well .btn { font-size: 11px; }
      .ancom-run-btn .ancom-run-icon {
        display: none;
        margin-right: 6px;
      }
      .ancom-run-btn .ancom-run-icon i {
        display: inline-block;
      }
      .ancom-run-btn.is-running .ancom-run-icon {
        display: inline-block;
        animation: ancom-run-spin 0.9s linear infinite;
      }
      .ancom-run-btn.is-running .ancom-run-label {
        opacity: 0.85;
      }
      @keyframes ancom-run-spin {
        from { transform: rotate(0deg); }
        to { transform: rotate(360deg); }
      }
    ")),
    tags$style(HTML(paste0(
      "#", ns("ancom_table"), " th, #", ns("ancom_table"), " td {",
      "font-size: 11px !important;",
      "padding: 4px !important;",
      "}"
    ))),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("vial-circle-check"), "ANCOM-BC2"),
        hr(),

        differential_group_selectors_ui(ns),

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
        
        span(class = "control-label", "7. Structural Zero Detection"),
        checkboxInput(ns("struc_zero"), "Detect structural zeros", value = FALSE),
        conditionalPanel(
          condition = "input.struc_zero === true", ns = ns,
          div(style = "margin-left: 18px;",
              checkboxInput(ns("neg_lb"), "Apply lower-bound criterion", value = FALSE))
        ),
        numericInput(ns("plot_alpha"), "8. Significance Threshold (q)", 0.05,
                     min = 0.001, max = 1, step = 0.001),
        tags$details(style = "margin-bottom: 12px;",
          tags$summary(strong("Advanced Options")),
          br(),
          selectizeInput(
            ns("fix_covariates"),
            "9. Additional Covariates for fix_formula (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select metadata covariates to adjust for",
              plugins = list("remove_button")
            )
          ),
          selectizeInput(
            ns("fix_interactions"),
            "10. Interaction Terms for fix_formula (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select interaction terms among fixed effects",
              plugins = list("remove_button")
            )
          ),
          selectizeInput(
            ns("rand_covariates"),
            "11. Random-Effect Grouping Variables (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select grouping variables for random intercepts",
              plugins = list("remove_button")
            )
          ),
          checkboxInput(
            ns("enable_trend_test"),
            "12. Enable Ordered Trend Test",
            value = FALSE
          ),
          uiOutput(ns("formula_preview")),
          selectInput(ns("correction"), "13. Multiple Testing Correction",
                      c("BH", "BY", "Holm" = "holm", "Bonferroni" = "bonferroni"),
                      selected = "holm")
        ),
        hr(),
        h4(icon("up-right-and-down-left-from-center"), "Display Options"),
        plot_size_controls(
          numericInput(ns("plot_width"), "Plot Width (px)", value = 700, min = 400, max = 2000, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)", value = 400, min = 300, max = 2000, step = 50)
        ),
        numericInput(ns("base_size"), "Base Font Size", value = 11, min = 6, max = 30, step = 1),
        tags$button(
          id = ns("run_ancom_btn"),
          type = "button",
          class = "action-button btn btn-danger ancom-run-btn",
          `data-val` = 0,
          style = "font-size: 12px;",
          tags$span(class = "ancom-run-icon", icon("spinner", class = "fa-spin")),
          tags$span(class = "ancom-run-label", "Run ANCOM-BC2")
        ),
        tags$script(HTML(
          "function setancomRunButton(btn, msg) {
             if (!btn) return;
             btn.disabled = !!msg.disabled;
             btn.classList.toggle('is-running', !!msg.running);
             var label = btn.querySelector('.ancom-run-label');
             if (label && msg.label) label.textContent = msg.label;
           }
           Shiny.addCustomMessageHandler('toggle-ancom-run-btn', function(msg) {
             setancomRunButton(document.getElementById(msg.id), msg);
           });
           $(document).on('click.ancom', '.ancom-run-btn', function() {
             setancomRunButton(this, { disabled: true, running: true, label: 'Running...' });
           });"
        )),
        differential_download_section(
          ns, "run_ancom_btn",
          differential_download_button(ns("download_contrast_heatmap"), "Heatmap (PNG)"),
          differential_download_button(ns("download_volcano"), "Volcano plot (PNG)"),
          differential_download_button(ns("download_barplot"), "Bar plot (PNG)"),
          differential_download_button(ns("download_forest"), "Forest plot (PNG)"),
          differential_download_button(ns("download_ancom_table"), "Results table (TSV)")
        )
      ),
      mainPanel(
        width = 10,
        h4("ANCOM-BC2"),
        analysis_run_view(ns, "run_ancom_btn", loading_label = "ANCOM-BC2 results",
          tags$div(
            id = ns("ancom_tab_container"),
            style = "width: var(--plot-area-width, 700px); max-width: 100%;",
            tabsetPanel(
              id = ns("ancom_active_tab"),
              selected = "Summary Plot",
              tabPanel("Summary Plot",
                       uiOutput(ns("ancom_contrast_heatmap_ui"))),
              tabPanel("Volcano plot",
                       tags$div(
                         style = "margin-top: 8px;",
                         uiOutput(ns("ancom_plot_ui"))
                       )),
              tabPanel("Bar plot",
                       tags$div(
                         style = "margin-top: 8px;",
                         uiOutput(ns("ancom_barplot_ui"))
                       )),
              tabPanel("Forest plot",
                       uiOutput(ns("ancom_forest_ui"))),
              tabPanel("Table",
                       tags$div(
                         style = "position: relative; z-index: 1; margin-bottom: 18px;",
                         p("Select a result row to see the observed relative abundance."),
                         DTOutput(ns("ancom_table"))
                       ),
                       uiOutput(ns("ancom_taxon_detail")))
            )
          ),
          plot_legend_output(ns, "ancom_legend_box", c("ancom_plot", "ancom_barplot", "ancom_forest", "ancom_contrast_heatmap", "ancom_table")),
          uiOutput(ns("ancom_status_separator")),
          h5(icon("circle-info"), "ANCOM-BC2 Status"),
          uiOutput(ns("ancom_status_box"))
        )
      )
    )
  )
}

## Server
mod_ancom_server <- function(id, ps_obj, plot_order = function() NULL) {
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


    register_analysis_run_width("run_ancom_btn", 700)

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
    groups <- register_differential_group_selectors(input, output, session, ps_obj, primary = group_var_resolved)
    output$run_prompt <- analysis_run_prompt("Run ANCOM-BC2", note = groups$run_note)
    secondary_var_resolved <- groups$secondary
    group_selection_info <- groups$selection
    
    build_interaction_choices <- function(group_var, all_metadata_cols) {
      if (is.null(group_var) || !nzchar(group_var)) {
        return(character(0))
      }
      all_vars <- setdiff(all_metadata_cols, c("SampleID", group_var))
      
      if (length(all_vars) == 0) {
        return(character(0))
      }
      
      # Single variables (for group_var * variable interactions)
      single_interactions <- all_vars
      
      # Multi-variable interactions
      if (length(all_vars) >= 2) {
        comb_mat <- utils::combn(all_vars, 2)
        multi_interactions <- apply(comb_mat, 2, function(x) paste(x[1], x[2], sep = ":"))
        c(single_interactions, multi_interactions)
      } else {
        single_interactions
      }
    }

    observe({
      primary <- group_var_resolved()
      secondary <- secondary_var_resolved()
      variables <- colnames(phyloseq::sample_data(ps_obj()))
      covariate_choices <- setdiff(variables, c("SampleID", primary, secondary))
      updateSelectizeInput(session, "fix_covariates", choices = covariate_choices,
                           selected = intersect(isolate(input$fix_covariates), covariate_choices), server = TRUE)
      updateSelectizeInput(session, "rand_covariates", choices = covariate_choices,
                           selected = intersect(isolate(input$rand_covariates), covariate_choices), server = TRUE)

      group_var <- if (is.null(secondary)) primary else secondary
      choices <- build_interaction_choices(group_var, variables)
      updateSelectizeInput(session, "fix_interactions", choices = choices,
                           selected = intersect(isolate(input$fix_interactions), choices), server = TRUE)
    })

    output$group_sample_counts <- renderText({
      req(ps_obj(), input$group_var)
      info <- group_selection_info()
      counts <- taxa_counts()

      lines <- c(
        "Selected Sample Counts",
        if (isTRUE(info$using_secondary)) paste0("Primary explanatory variable filter: ", info$primary_var, " = ", info$primary_level) else "Primary explanatory variable comparison mode",
        if (isTRUE(info$using_secondary)) paste0("Secondary grouping variable: ", info$group_var) else paste0("Primary explanatory variable: ", info$group_var),
        paste0("Ordered trend test: ", if (isTRUE(input$enable_trend_test)) "Enabled" else "Disabled"),
        paste0("Explanatory variable levels to compare: ", paste(info$selected_levels, collapse = ", ")),
        paste0("Total selected samples: ", length(info$selected_ids)),
        paste0("Prevalence filter: >= ", input$prevalence_filter_pct, "%"),
        paste0("Significance threshold (alpha): ", input$plot_alpha),
        paste0("Multiple testing correction: ", input$correction),
        "Zero-variance taxa: removed before ANCOM-BC2 fitting",
        paste0("Structural zero detection: ", if (isTRUE(input$struc_zero)) "Enabled" else "Disabled"),
        paste0("Lower-bound criterion: ", if (isTRUE(input$struc_zero) && isTRUE(input$neg_lb)) "Enabled" else "Disabled")
      )

      if (length(info$counts_by_level) > 0) {
        per_level <- paste0(names(info$counts_by_level), ": ", as.integer(info$counts_by_level), " sample(s)")
        lines <- c(lines, per_level)
      }

      if (!is.na(counts$before) && !is.na(counts$after) && !results_stale()) {
        lines <- c(
          lines,
          paste0("Taxa before prevalence filter: ", counts$before),
          paste0("Taxa after prevalence filter: ", counts$after),
          paste0("Structural zero taxa: ", if (isTRUE(input$struc_zero)) counts$structural else "Not assessed"),
          paste0("Taxa included in model-based tests: ", counts$tested)
        )
      }

      paste(lines, collapse = "\n")
    })

    filter_model_input <- function(request) {
      config <- request$settings
      info <- request$groups
      selected_levels <- info$selected_levels

      validate(
        need(length(selected_levels) >= 2, "ERROR: Select at least two group levels.")
      )
      validate(
        need(!is.null(config$reference_level) && config$reference_level %in% selected_levels,
             "ERROR: Select a valid reference level from included levels.")
      )

      ps <- request$ps
      selected_ids <- info$selected_ids
      validate(
        need(length(selected_ids) > 0, "ERROR: No samples found for selected primary/secondary filter combination.")
      )
      ps_sub <- phyloseq::prune_samples(selected_ids, ps)

      ref_level <- config$reference_level
      non_ref_levels <- setdiff(selected_levels, ref_level)
      ordered_levels <- c(ref_level, non_ref_levels)
      group_var <- info$group_var
      group_vals <- as.character(phyloseq::sample_data(ps_sub)[[group_var]])
      phyloseq::sample_data(ps_sub)[[group_var]] <- factor(group_vals, levels = ordered_levels)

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

    ancom_running <- reactiveVal(FALSE)
    ancom_run_nonce <- reactiveVal(0L)
    ancom_next_allowed_at <- reactiveVal(as.POSIXct(NA))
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

    observeEvent(input$volcano_y_axis, {
      metric <- if (identical(input$volcano_y_axis, "p_val")) "p" else "q"
      updateNumericInput(session, "plot_alpha", label = sprintf("8. Significance Threshold (%s)", metric))
    })

    current_analysis_settings <- reactive({
      req(ps_obj())
      use_subgroup <- groups$subgroup_active()
      list(
        data = phyloseq_signature(ps_obj()),
        group_var = input$group_var,
        use_subgroup = use_subgroup,
        primary_level = if (use_subgroup) input$primary_level,
        secondary_var = if (use_subgroup) input$secondary_var,
        group_levels = as.character(input$group_levels),
        reference_level = input$reference_level,
        tax_level = input$tax_level,
        prevalence_filter_pct = as.numeric(input$prevalence_filter_pct),
        alpha = input$plot_alpha,
        correction = input$correction,
        struc_zero = isTRUE(input$struc_zero),
        neg_lb = isTRUE(input$struc_zero) && isTRUE(input$neg_lb),
        fix_covariates = as.character(input$fix_covariates),
        fix_interactions = as.character(input$fix_interactions),
        rand_covariates = as.character(input$rand_covariates),
        enable_trend_test = isTRUE(input$enable_trend_test)
      )
    })

    results_stale <- reactive({
      previous <- last_run_settings()
      !is.null(previous) && !identical(previous, current_analysis_settings())
    })

    observeEvent(input$run_ancom_btn, {
      now_ts <- Sys.time()
      next_allowed <- ancom_next_allowed_at()

      if (isTRUE(ancom_running())) {
        showNotification("ANCOM-BC2 is already running. Please wait for completion.", type = "message", duration = 3)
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

      if (!isTRUE(is.finite(input$plot_alpha) & input$plot_alpha >= 0.001 & input$plot_alpha <= 1)) {
        showNotification("Enter a significance threshold between 0.001 and 1.", type = "error")
        return(invisible(NULL))
      }
      ancom_next_allowed_at(now_ts + 10)
      ancom_run_nonce(ancom_run_nonce() + 1L)
    }, ignoreInit = TRUE)

    ancom_job <- queued_analysis("ANCOM-BC2", function() {
      req(ps_obj(), input$group_var, input$tax_level)
      list(ps = ps_obj(), groups = group_selection_info(), settings = current_analysis_settings())
    }, function(request) {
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
                          " zero-variance taxa before ANCOM-BC2: ", preview_removed, more_suffix)
      }
      validate(
        need(phyloseq::ntaxa(ps_current) > 0, "No taxa remain after removing zero-variance taxa.")
      )
      tax_level_arg <- if (config$tax_level == "ASV") NULL else config$tax_level
      selected_levels <- request$groups$selected_levels
      use_multi_group_tests <- length(selected_levels) >= 3
      use_trend_test <- isTRUE(config$enable_trend_test) && (length(selected_levels) >= 3)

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
      all_metadata_cols <- colnames(as.data.frame(phyloseq::sample_data(ps_current), stringsAsFactors = FALSE))
      valid_interactions <- build_interaction_choices(current_group_var, all_metadata_cols)
      interaction_terms <- intersect(interaction_terms, valid_interactions)

      # Process interaction terms: single variables and multi-variable interactions
      interaction_terms_formatted <- sapply(interaction_terms, function(term) {
        if (grepl(":", term)) {
          # Multi-variable interaction: Age:BMI → Age*BMI
          gsub(":", "*", term)
        } else {
          # Single variable: Age → group_var*Age
          paste0(current_group_var, "*", term)
        }
      }, USE.NAMES = FALSE)

      # Check if any interaction term already contains current_group_var
      has_group_interaction <- any(grepl(paste0("^", current_group_var, "\\*"), interaction_terms_formatted))

      # Build formula without duplicating current_group_var
      if (has_group_interaction) {
        fix_formula_str <- paste(c(covariates, interaction_terms_formatted), collapse = " + ")
      } else {
        fix_formula_str <- paste(c(current_group_var, covariates, interaction_terms_formatted), collapse = " + ")
      }

      rand_covariates <- config$rand_covariates
      if (is.null(rand_covariates) || length(rand_covariates) == 0) {
        rand_covariates <- character(0)
      }
      rand_covariates <- rand_covariates[nzchar(rand_covariates)]
      rand_covariates <- unique(setdiff(rand_covariates, current_group_var))
      rand_covariates <- setdiff(rand_covariates, covariates)
      rand_formula_str <- if (length(rand_covariates) > 0) {
        paste0("(1|", rand_covariates, ")", collapse = " + ")
      } else {
        NULL
      }

      prevalence_cutoff <- config$prevalence_filter_pct
      if (is.null(prevalence_cutoff) || length(prevalence_cutoff) == 0 || is.na(prevalence_cutoff)) {
        prevalence_cutoff <- 10
      }
      prevalence_cutoff <- max(0, min(20, as.numeric(prevalence_cutoff)))

      taxa_before_filter <- phyloseq::ntaxa(ps_current)

      otu_mat <- as.matrix(phyloseq::otu_table(ps_current))
      if (!phyloseq::taxa_are_rows(phyloseq::otu_table(ps_current))) {
        otu_mat <- t(otu_mat)
      }

      prv_cut <- prevalence_cutoff / 100
      keep_taxa <- rowMeans(otu_mat > 0) >= prv_cut
      ps_current <- phyloseq::prune_taxa(keep_taxa, ps_current)

      taxa_after_filter <- phyloseq::ntaxa(ps_current)

      validate(
        need(
          phyloseq::ntaxa(ps_current) > 0,
          paste0(
            "ERROR: No taxa remain after prevalence filtering (cutoff = ",
            prevalence_cutoff,
            "%). Lower the cutoff."
          )
        )
      )

      trend_control_arg <- NULL
      if (isTRUE(use_trend_test)) {
        # Build monotonic increasing trend constraints following ANCOM-BC2 vignette.
        n_levels <- length(selected_levels)
        n_contrasts <- n_levels - 1L
        contrast_mat <- matrix(0, nrow = n_contrasts, ncol = n_contrasts)
        contrast_mat[1, 1] <- 1
        if (n_contrasts >= 2) {
          for (i in 2:n_contrasts) {
            contrast_mat[i, i - 1] <- -1
            contrast_mat[i, i] <- 1
          }
        }
        trend_control_arg <- list(
          contrast = list(contrast_mat),
          node = list(as.integer(n_contrasts)),
          solver = "ECOS",
          B = 100L
        )
      }

      ancom_args <- list(
        data = ps_current,
        tax_level = tax_level_arg,
        fix_formula = fix_formula_str,
        rand_formula = rand_formula_str,
        group = current_group_var,
        prv_cut = prv_cut,
        struc_zero = config$struc_zero,
        neg_lb = config$neg_lb,
        global = use_multi_group_tests,
        pairwise = use_multi_group_tests,
        trend = use_trend_test,
        alpha = config$alpha,
        p_adj_method = config$correction,
        n_cl = 1
      )
      if (!is.null(trend_control_arg)) {
        ancom_args$trend_control <- trend_control_arg
      }
      set.seed(42L)
      out <- do.call(ANCOMBC::ancombc2, ancom_args)
      structural_count <- if (config$struc_zero) {
        flags <- out$zero_ind[, names(out$zero_ind) != "taxon", drop = FALSE]
        sum(rowSums(flags, na.rm = TRUE) > 0)
      } else NA_integer_

      res <- out$res
      res$feature_id <- as.character(res$taxon)

      tax_table_current <- phyloseq::tax_table(ps_current)
      if (!is.null(tax_table_current)) {
        tax_df <- as.data.frame(tax_table_current)
        tax_df$feature_id <- rownames(tax_df)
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
      }

      for (rk in taxonomy_ranks) {
        vals <- as.character(res[[rk]])
        vals <- gsub("_+$", "", vals)
        vals[is.na(vals) | !nzchar(trimws(vals))] <- rank_default_unassigned[[rk]]
        res[[rk]] <- vals
      }

      current_labels <- resolve_current_taxa_labels(res, config$tax_level)
      res$feature_id <- current_labels

      rownames(res) <- make.unique(as.character(res$feature_id))
      result <- list(
        res = res,
        trend = out$res_trend,
        model_input = ps_current,
        model_group = current_group_var,
        reference = config$reference_level
      )
      list(result = result, settings = config, notices = notices,
           counts = list(before = taxa_before_filter, after = taxa_after_filter,
                         structural = structural_count, tested = nrow(out$res)))
    }, helpers = list(
      filter_model_input = filter_model_input,
      apply_disambiguated_taxrank = apply_disambiguated_taxrank,
      build_interaction_choices = build_interaction_choices,
      resolve_current_taxa_labels = resolve_current_taxa_labels
    ), trigger = function() if (ancom_run_nonce() > 0L) ancom_run_nonce(),
    report_errors = TRUE)

    register_queue_button(ancom_job, ancom_running, session, "toggle-ancom-run-btn",
                          "run_ancom_btn", "Run ANCOM-BC2")
    observe({
      outcome <- queued_analysis_outcome(ancom_job)
      if (!outcome$ok) {
        showNotification(paste("ANCOM-BC2 execution failed:", outcome$message), type = "error", duration = NULL)
        return(invisible(NULL))
      }
      run <- outcome$value
      last_run_settings(run$settings)
      taxa_counts(run$counts)
      for (notice in run$notices) showNotification(notice, type = "warning", duration = 8)
    })

    ancom_res <- reactive({
      run <- tryCatch(ancom_job(),
        `analysis-queue-pending` = function(e) req(FALSE, cancelOutput = TRUE)
      )
      run$result
    })

    display_ancom_res <- reactive({
      req(!is.null(input$run_ancom_btn) && input$run_ancom_btn > 0)
      result <- ancom_res()
      validate(
        need(!is.null(last_run_settings()), "Click 'Run ANCOM-BC2' to generate results."),
        need(!results_stale(), "Analysis settings changed after the last run. Click 'Run ANCOM-BC2' to update all result tabs.")
      )
      result
    })

    output$formula_preview <- renderUI({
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
      all_metadata_cols_preview <- colnames(as.data.frame(phyloseq::sample_data(ps_obj()), stringsAsFactors = FALSE))
      valid_interactions <- build_interaction_choices(group_var, all_metadata_cols_preview)
      interaction_terms <- intersect(interaction_terms, valid_interactions)
      
      # Process interaction terms for display: single variables and multi-variable interactions
      interaction_terms_formatted <- sapply(interaction_terms, function(term) {
        if (grepl(":", term)) {
          # Multi-variable interaction: Age:BMI → Age*BMI
          gsub(":", "*", term)
        } else {
          # Single variable: Age → group_var*Age
          paste0(group_var, "*", term)
        }
      }, USE.NAMES = FALSE)
      
      # Check if any interaction term already contains group_var
      has_group_interaction <- any(grepl(paste0("^", group_var, "\\*"), interaction_terms_formatted))
      
      # Build formula without duplicating group_var
      if (has_group_interaction) {
        fix_formula_str <- paste(c(covariates, interaction_terms_formatted), collapse = " + ")
      } else {
        fix_formula_str <- paste(c(group_var, covariates, interaction_terms_formatted), collapse = " + ")
      }
      
      rand_covariates <- input$rand_covariates
      if (is.null(rand_covariates) || length(rand_covariates) == 0) {
        rand_covariates <- character(0)
      }
      rand_covariates <- rand_covariates[nzchar(rand_covariates)]
      rand_covariates <- unique(setdiff(rand_covariates, group_var))
      
      rand_formula_str <- if (length(rand_covariates) > 0) {
        paste0("(1|", rand_covariates, ")", collapse = " + ")
      } else {
        "None"
      }

      model_formula_box(c(
        paste0("Applied fix_formula: ", fix_formula_str),
        paste0("Applied rand_formula: ", rand_formula_str)
      ))
    })

    round_numeric_columns <- function(df, digits = 2, exclude_cols = c("p_val", "q_val")) {
      is_num_col <- vapply(df, is.numeric, logical(1))
      round_target_cols <- setdiff(names(df)[is_num_col], exclude_cols)
      df[round_target_cols] <- lapply(df[round_target_cols], function(x) round(x, digits))
      df
    }

    ancom_processed <- reactive({
      req(display_ancom_res(), input$reference_level)
      ancom_obj <- display_ancom_res()
      res <- ancom_obj$res
      info <- group_selection_info()
      current_group_var <- info$group_var
      selected_levels <- info$selected_levels
      ref_level <- input$reference_level
      contrast_levels <- setdiff(selected_levels, ref_level)

      validate(
        need(length(contrast_levels) > 0, "ERROR: At least one non-reference group level is required.")
      )

      to_numeric <- function(values) suppressWarnings(as.numeric(values))
      pick_col <- function(df, names_to_try) {
        hit <- names_to_try[names_to_try %in% colnames(df)]
        if (length(hit) == 0) return(NA_character_)
        hit[1]
      }

      normalize_token <- function(x) {
        x <- as.character(x)
        x <- gsub("[^A-Za-z0-9]", "", x)
        tolower(x)
      }

      group_norm <- normalize_token(current_group_var)

      build_suffix_candidates <- function(level_name) {
        level_raw <- as.character(level_name)
        level_clean <- gsub("[^A-Za-z0-9]", "", level_raw)
        level_norm <- normalize_token(level_raw)
        unique(c(
          paste0(current_group_var, level_raw),
          paste0(current_group_var, "_", level_raw),
          paste0(current_group_var, level_clean),
          paste0(current_group_var, "_", level_clean),
          paste0(group_norm, level_norm),
          paste0(group_norm, "_", level_norm),
          level_raw,
          level_clean,
          level_norm,
          paste0(level_raw, "V"),
          paste0(level_clean, "V"),
          paste0(level_norm, "V")
        ))
      }

      all_cols_norm <- setNames(normalize_token(colnames(res)), colnames(res))

      get_col_for_level <- function(prefixes, suffix_candidates, fallbacks = character()) {
        direct_candidates <- unique(c(
          unlist(lapply(prefixes, function(pref) paste0(pref, suffix_candidates))),
          fallbacks
        ))
        direct_hit <- pick_col(res, direct_candidates)
        if (!is.na(direct_hit)) {
          return(direct_hit)
        }

        for (pref in prefixes) {
          pref_norm <- normalize_token(pref)
          suffix_norm <- unique(normalize_token(suffix_candidates))
          match_names <- names(all_cols_norm)[startsWith(all_cols_norm, pref_norm)]
          if (length(match_names) == 0) {
            next
          }
          tail_norm <- substring(all_cols_norm[match_names], nchar(pref_norm) + 1)
          hit_idx <- which(tail_norm %in% suffix_norm)
          if (length(hit_idx) > 0) {
            return(match_names[hit_idx[1]])
          }
        }

        NA_character_
      }

      taxonomy_cols <- intersect(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), colnames(res))
      taxonomy_df <- if (length(taxonomy_cols) > 0) res[, taxonomy_cols, drop = FALSE] else NULL
      trend_cols <- character(0)
      trend_df <- NULL
      if (isTRUE(input$enable_trend_test)) {
        trend_source <- ancom_obj$trend
        if (!is.null(trend_source) && is.data.frame(trend_source) && nrow(trend_source) > 0) {
          trend_cols <- setdiff(colnames(trend_source), c("taxon"))
          if (length(trend_cols) > 0) {
            trend_df <- trend_source[, trend_cols, drop = FALSE]
            colnames(trend_df) <- paste0("trend_", colnames(trend_df))
            if ("taxon" %in% colnames(trend_source)) {
              rownames(trend_df) <- as.character(trend_source$taxon)
            }
            trend_df <- trend_df[match(as.character(res$taxon), rownames(trend_df)), , drop = FALSE]
          }
        }
      }

      contrast_results <- lapply(contrast_levels, function(level_name) {
        suffix_candidates <- build_suffix_candidates(level_name)

        lfc_col <- get_col_for_level(c("lfc_"), suffix_candidates, fallbacks = c("lfc"))
        se_col <- get_col_for_level(c("se_"), suffix_candidates)
        w_col <- get_col_for_level(c("W_"), suffix_candidates, fallbacks = c("W"))
        p_col <- get_col_for_level(c("p_"), suffix_candidates, fallbacks = c("p_val", "pvalue"))
        q_col <- get_col_for_level(c("q_", "q_val_"), suffix_candidates, fallbacks = c("q_val", "padj"))
        diff_col <- get_col_for_level(c("diff_"), suffix_candidates, fallbacks = c("diff", "diff_abn"))

        lfc_values <- if (!is.na(lfc_col)) to_numeric(res[[lfc_col]]) else rep(NA_real_, nrow(res))
        se_values <- if (!is.na(se_col)) to_numeric(res[[se_col]]) else rep(NA_real_, nrow(res))
        w_values <- if (!is.na(w_col)) to_numeric(res[[w_col]]) else rep(NA_real_, nrow(res))
        p_values <- if (!is.na(p_col)) to_numeric(res[[p_col]]) else rep(NA_real_, nrow(res))
        q_values <- if (!is.na(q_col)) to_numeric(res[[q_col]]) else p.adjust(p_values, method = last_run_settings()$correction)

        diff_values <- if (!is.na(diff_col) && diff_col %in% colnames(res)) res[[diff_col]] else res[["diff_abn"]]
        if (is.null(diff_values)) {
          diff_values <- rep(FALSE, nrow(res))
        }
        diff_values <- as.logical(diff_values)
        diff_values[is.na(diff_values)] <- FALSE

        base_df <- data.frame(
          contrast = as.character(level_name),
          feature_id = res$feature_id,
          .taxon_id = as.character(res$taxon),
          lfc = lfc_values,
          se = se_values,
          W = w_values,
          p_val = p_values,
          q_val = q_values,
          diff = diff_values,
          stringsAsFactors = FALSE
        )

        if (!is.null(taxonomy_df)) {
          base_df <- cbind(taxonomy_df, base_df)
        }
        if (!is.null(trend_df)) {
          base_df <- cbind(base_df, trend_df)
        }

        base_df
      })

      base_df <- dplyr::bind_rows(contrast_results)
      base_df$contrast <- factor(base_df$contrast, levels = contrast_levels)
      contrast_key <- as.character(base_df$contrast)
      contrast_key[is.na(contrast_key) | !nzchar(contrast_key)] <- "selected_comparison_levels"
      base_df$feature_id <- make.unique(paste0(as.character(base_df$feature_id), "__", contrast_key))
      contrast_label <- as.character(base_df$contrast)
      contrast_label[is.na(contrast_label) | !nzchar(contrast_label)] <- "selected comparison levels"
      base_df$direction <- ifelse(
        base_df$lfc > 0,
        paste0("Increase in ", contrast_label),
        paste0("Decrease in ", contrast_label)
      )
      base_df
    })

    output$ancom_table <- renderDT({
      req(ancom_processed())
      res <- dplyr::select(ancom_processed(), -.taxon_id)
      leading_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "contrast", "feature_id")
      existing_leading <- intersect(leading_cols, colnames(res))
      remaining_cols <- setdiff(colnames(res), existing_leading)
      res <- res[, c(existing_leading, remaining_cols), drop = FALSE]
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

    output$download_ancom_table <- downloadHandler(
      filename = function() {
        group_tag <- gsub("[^A-Za-z0-9_]+", "_", group_selection_info()$group_var)
        ref_tag <- gsub("[^A-Za-z0-9_]+", "_", input$reference_level)
        paste0("ancombc2_table_", group_tag, "_ref_", ref_tag, "_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        req(ancom_processed())
        rounded_res <- round_numeric_columns(dplyr::select(ancom_processed(), -.taxon_id), digits = 2)
        readr::write_tsv(rounded_res, file)
      }
    )

    ancom_effect_data <- reactive({
      res <- ancom_processed()
      original <- display_ancom_res()$res
      labels <- make.unique(as.character(original$feature_id))
      res$taxon_label <- labels[match(res$.taxon_id, original$taxon)]
      res
    })

    selected_taxon_detail <- reactive({
      res <- ancom_effect_data()
      index <- input$ancom_table_rows_selected
      req(length(index) == 1L, index %in% seq_len(nrow(res)))
      row <- res[index, , drop = FALSE]
      run <- display_ancom_res()
      ps <- run$model_input
      levels <- c(run$reference, as.character(row$contrast))
      validate(need(row$.taxon_id %in% phyloseq::taxa_names(ps),
                    "Observed abundances are unavailable for this taxon."))
      metadata <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
      totals <- phyloseq::sample_sums(ps)
      groups <- as.character(metadata[[run$model_group]][match(names(totals), rownames(metadata))])
      keep <- groups %in% levels & is.finite(totals) & totals > 0
      ids <- names(totals)[keep]
      validate(need(length(ids) > 0, "No samples with positive library sizes are available for this contrast."))
      counts <- as(phyloseq::otu_table(ps), "matrix")
      observed <- if (phyloseq::taxa_are_rows(ps)) counts[row$.taxon_id, ids] else counts[ids, row$.taxon_id]
      data <- data.frame(
        group = factor(groups[keep], levels = levels),
        abundance = 100 * unname(observed) / unname(totals[ids])
      )
      list(row = row, data = data, reference = run$reference, variable = run$model_group)
    })

    output$ancom_taxon_detail <- renderUI({
      detail <- selected_taxon_detail()
      req(input$plot_width, input$plot_height)
      row <- detail$row
      format_stat <- function(x) if (is.finite(x)) format(signif(x, 3), trim = TRUE) else "NA"
      tagList(
        hr(),
        h5("Association Detail"),
        p(strong(paste(row$taxon_label, "—", row$contrast, "vs", detail$reference))),
        p(sprintf(
          "Adjusted log fold change (natural log) %s · SE %s · q-value %s",
          format_stat(row$lfc), format_stat(row$se), format_stat(row$q_val)
        )),
        p("Points show observed relative abundance in the samples supplied to ANCOM-BC2."),
        div(
          style = sprintf("width: %gpx; max-width: 100%%;", input$plot_width),
          analysis_plot_loading(
            plotOutput(session$ns("ancom_taxon_distribution"), height = paste0(input$plot_height, "px")),
            "taxon abundance plot"
          )
        )
      )
    })

    output$ancom_taxon_distribution <- renderPlot({
      detail <- selected_taxon_detail()
      detail$data$group <- plot_order_factor(detail$data$group, detail$variable, plot_order())
      ggplot2::ggplot(detail$data, ggplot2::aes(group, abundance, fill = group)) +
        ggplot2::geom_boxplot(width = 0.45, alpha = 0.55, outlier.shape = NA, box.linewidth = 0.45) +
        ggplot2::geom_point(
          position = ggplot2::position_jitter(width = 0.10, height = 0, seed = 42),
          shape = 21, colour = "white", stroke = 0.25, size = 2.5, alpha = 0.85
        ) +
        ggplot2::labs(x = NULL, y = "Observed relative abundance (%)") +
        ggplot2::theme_bw(base_size = req(input$base_size)) +
        plot_axis_label_theme(req(input$base_size), 11) +
        ggplot2::theme(legend.position = "none")
    })

    forest_plot_reactive <- reactive({
      res <- ancom_effect_data() %>%
        dplyr::filter(is.finite(lfc), is.finite(se), se >= 0) %>%
        dplyr::group_by(contrast) %>%
        dplyr::arrange(dplyr::desc(diff), dplyr::desc(abs(lfc)), .taxon_id, .by_group = TRUE) %>%
        dplyr::slice_head(n = 10) %>%
        dplyr::ungroup()
      validate(need(nrow(res) > 0, "No estimates with finite standard errors are available."))
      res$plot_row <- factor(res$feature_id, levels = rev(res$feature_id))
      labels <- stats::setNames(res$taxon_label, res$feature_id)
      res$margin <- stats::qnorm(0.975) * res$se
      ggplot2::ggplot(res, ggplot2::aes(lfc, plot_row, colour = diff)) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = "dotted") +
        ggplot2::geom_segment(ggplot2::aes(x = lfc - margin, xend = lfc + margin, yend = plot_row), linewidth = 0.55) +
        ggplot2::geom_point(size = 2.5) +
        ggplot2::facet_wrap(~ contrast, scales = "free_y") +
        ggplot2::scale_y_discrete(labels = labels) +
        ggplot2::scale_colour_manual(values = c("TRUE" = "#007782", "FALSE" = "#767676"),
                                     labels = c("TRUE" = "Differential", "FALSE" = "Other")) +
        ggplot2::labs(x = "Adjusted log fold change (natural log)", y = NULL, colour = NULL,
                      subtitle = paste("Reference group", input$reference_level),
                      caption = "Up to 10 estimates per contrast. Lines show approximate 95% Wald CIs.") +
        ggplot2::theme_bw(base_size = req(input$base_size)) +
        plot_legend_theme() +
        plot_axis_label_theme(req(input$base_size), 11)
    })

    contrast_heatmap_reactive <- reactive({
      res <- ancom_effect_data()
      top_taxa <- res %>%
        dplyr::filter(is.finite(lfc)) %>%
        dplyr::group_by(.taxon_id, taxon_label) %>%
        dplyr::summarise(differential = any(diff), effect = max(abs(lfc)), .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(differential), dplyr::desc(effect), .taxon_id) %>%
        dplyr::slice_head(n = 20)
      validate(need(nrow(top_taxa) > 0, "No finite log fold changes are available."))
      res <- res[res$.taxon_id %in% top_taxa$.taxon_id, , drop = FALSE]
      res$taxon_label <- factor(res$taxon_label, levels = rev(top_taxa$taxon_label))
      res$lfc[!is.finite(res$lfc)] <- NA_real_
      limit <- max(abs(res$lfc), na.rm = TRUE)
      if (limit == 0) limit <- 1
      ggplot2::ggplot(res, ggplot2::aes(contrast, taxon_label, fill = lfc)) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(data = res[res$diff & is.finite(res$lfc), , drop = FALSE],
                           label = "*", colour = "#202020", size = 4) +
        differential_heatmap_fill("Adjusted log fold change\n(natural log)", limits = c(-limit, limit)) +
        ggplot2::labs(x = NULL, y = NULL,
                      subtitle = paste("Reference group", input$reference_level),
                      caption = "* ANCOM-BC2 differential call. Grey indicates an unavailable estimate.") +
        ggplot2::theme_bw(base_size = req(input$base_size)) +
        plot_legend_theme() +
        plot_axis_label_theme(req(input$base_size), 11) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "right")
    })

    output$ancom_forest_ui <- fixed_size_plot_ui("ancom_forest", 700, 400,
                                                 plot_label = "ANCOM-BC2 forest plot")
    output$ancom_forest <- renderPlot(forest_plot_reactive(),
                                      width = function() req(input$plot_width),
                                      height = function() req(input$plot_height))
    output$ancom_contrast_heatmap_ui <- fixed_size_plot_ui("ancom_contrast_heatmap", 700, 400,
                                                           plot_label = "ANCOM-BC2 contrast heatmap")
    output$ancom_contrast_heatmap <- renderPlot(contrast_heatmap_reactive(),
                                                width = function() req(input$plot_width),
                                                height = function() req(input$plot_height))
    download_effect_plot <- function(name, plot) {
      downloadHandler(
        filename = function() paste0("ancombc2_", name, ".png"),
        content = function(file) {
          ggplot2::ggsave(file, plot = plot(), device = "png",
                          width = req(input$plot_width) / 100, height = req(input$plot_height) / 100,
                          dpi = 300)
        }
      )
    }
    output$download_forest <- download_effect_plot("forest", forest_plot_reactive)
    output$download_contrast_heatmap <- download_effect_plot("contrast_heatmap", contrast_heatmap_reactive)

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

      # Keep labels rank-focused: unresolved entries remain as a generic parent placeholder.
      fallback_feature <- rep("UnclassifiedParent", nrow(df))
      use_idx <- is.na(out) | !nzchar(out) | is_raw_placeholder_taxa(out)
      out[use_idx] <- fallback_feature[use_idx]
      out
    }

    volcano_plot_reactive <- reactive({
      req(ancom_processed(), input$volcano_y_axis, input$base_size)
      res <- ancom_processed()
      selected_levels <- group_selection_info()$selected_levels
      target_levels <- setdiff(selected_levels, input$reference_level)
      target_label <- if (length(target_levels) == 1) target_levels[1] else "selected comparison levels"

      threshold <- last_run_settings()$alpha
      y_col_name <- input$volcano_y_axis
      y_axis_label <- if (y_col_name == "q_val") expression("-log"[10] * "(Adjusted p-value)") else expression("-log"[10] * "(p-value)")
      y_data <- res[[y_col_name]]

      valid <- is.finite(res$lfc) & is.finite(y_data) & y_data >= 0 & y_data <= 1
      plot_df <- res[valid, , drop = FALSE]

      validate(
        need(nrow(plot_df) > 0, "No valid rows to plot. Check ANCOM results.")
      )

      effect_cutoff <- 0.5
      plot_df$y_metric <- -log10(y_data[valid])
      zero_metric <- y_data[valid] == 0
      zero_caption <- NULL
      if (any(zero_metric)) {
        peak <- max(-log10(threshold), plot_df$y_metric[!zero_metric])
        cap <- peak + max(1, peak * 0.05)
        plot_df$y_metric[zero_metric] <- cap
        zero_caption <- sprintf("Zero %s-values are shown at y = %.2f.", substr(y_col_name, 1, 1), cap)
      }
      is_significant <- !is.na(plot_df[[y_col_name]]) & is.finite(plot_df[[y_col_name]]) & (plot_df[[y_col_name]] < threshold)
      plot_df$diffexpressed <- dplyr::case_when(
        is_significant & !is.na(plot_df$lfc) & is.finite(plot_df$lfc) & (plot_df$lfc >= effect_cutoff) ~ "Increased",
        is_significant & !is.na(plot_df$lfc) & is.finite(plot_df$lfc) & (plot_df$lfc <= -effect_cutoff) ~ "Decreased",
        TRUE ~ "Not significant"
      )
      plot_df$diffexpressed <- factor(
        plot_df$diffexpressed,
        levels = c("Decreased", "Not significant", "Increased")
      )
      label_by_rank <- make.unique(resolve_current_taxa_labels(plot_df, input$tax_level))
      plot_df$delabel <- ifelse(plot_df$diffexpressed == "Not significant", "", label_by_rank)

      y_upper <- max(5, max(plot_df$y_metric) + 1)
      x_abs_max <- max(1, ceiling(max(abs(plot_df$lfc)) + 0.5))
      x_lim <- c(-x_abs_max, x_abs_max)
      x_step <- max(1, ceiling((2 * x_abs_max) / 10))
      x_breaks <- seq(from = -x_abs_max, to = x_abs_max, by = x_step)

      p <- ggplot(plot_df, aes(x = lfc, y = y_metric, col = diffexpressed, label = delabel)) +
        geom_vline(xintercept = c(-effect_cutoff, effect_cutoff), col = "gray", linetype = "dashed", linewidth = 0.4) +
        geom_hline(yintercept = -log10(threshold), col = "gray", linetype = "dashed", linewidth = 0.4) +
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
        labs(title = paste0(input$tax_level, "-Level ANCOM-BC2 Volcano plot (reference: ", input$reference_level, ")"),
             caption = zero_caption,
             x = expression("log"[2] * "FC"),
             y = y_axis_label,
             color = "Direction",
             subtitle = paste0("Positive log2FC = increased in ", target_label, " (vs ", input$reference_level, ")")) +
        theme_minimal(base_size = input$base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11) +
        plot_title_theme(input$base_size, subtitle = TRUE) +
        theme(
          plot.subtitle = element_text(size = 12),
          axis.title = element_text(size = 14)
        )

      if ("contrast" %in% colnames(plot_df)) {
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
      req(ancom_processed(), input$volcano_y_axis, input$base_size)
      res <- ancom_processed()
      selected_levels <- group_selection_info()$selected_levels
      target_levels <- setdiff(selected_levels, input$reference_level)
      target_label <- if (length(target_levels) == 1) target_levels[1] else "selected comparison levels"
      sig_col <- input$volcano_y_axis
      finite_lfc <- !is.na(res$lfc) & is.finite(res$lfc)
      plot_df <- res[res$diff & finite_lfc, , drop = FALSE]
      if (nrow(plot_df) == 0) {
        plot_df <- res[finite_lfc, , drop = FALSE]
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

      res_top$direction_flag <- res_top$lfc > 0
      y_abs_max <- max(abs(res_top$lfc), na.rm = TRUE)
      if (!is.finite(y_abs_max) || y_abs_max <= 0) {
        y_abs_max <- 1
      }
      label_offset <- y_abs_max * 0.08
      label_right <- max(0, max(res_top$lfc, na.rm = TRUE)) + label_offset
      res_top$label_y <- label_right
      res_top$label_hjust <- 0
      y_left <- min(0, min(res_top$lfc, na.rm = TRUE))
      y_limits <- c(y_left, label_right + (label_offset * 4))

      p <- ggplot(res_top, aes(x = reorder(taxa_label_current, lfc), y = lfc, fill = direction_flag)) +
        geom_col(color = "black") +
        geom_text(
          aes(y = label_y, label = stat_value_label, hjust = label_hjust),
          size = 3
        ) +
        coord_flip(clip = "off") +
        scale_y_continuous(limits = y_limits) +
        scale_fill_manual(
          values = c("TRUE" = "red", "FALSE" = "blue"),
          labels = c(
            "TRUE" = paste0("Increase in ", target_label),
            "FALSE" = paste0("Decrease in ", target_label)
          )
        ) +
        labs(title = paste0("Top ", top_n, " ", input$tax_level, "-Level Differential Taxa by LFC (reference: ", input$reference_level, ")"),
             x = input$tax_level,
             y = expression("log"[2] * "FC"),
             fill = "Direction") +
        theme_bw(base_size = input$base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(input$base_size, 11) +
        plot_title_theme(input$base_size) +
        theme(
          plot.margin = ggplot2::margin(6, 90, 6, 90)
        )

      if ("contrast" %in% colnames(res_top)) {
        p <- p + facet_wrap(~ contrast, scales = "free_y", drop = FALSE)
      }

      p
    })

    output$ancom_plot_ui <- fixed_size_plot_ui("ancom_plot", 700, 400,
                                               plot_label = "ANCOM-BC2 volcano plot")
    output$ancom_plot <- renderPlot(
      {
        if (is.null(input$run_ancom_btn) || input$run_ancom_btn < 1) {
          plot_status_stop("Click 'Run ANCOM-BC2' to start analysis.")
        }
        if (isTRUE(ancom_running())) {
          plot_status_stop(plot_loading_message("ANCOM-BC2 volcano plot"), "loading")
        }
        volcano_plot_reactive()
      },
      height = function() {
        if (is.null(input$run_ancom_btn) || input$run_ancom_btn < 1) {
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
    output$ancom_barplot_ui <- fixed_size_plot_ui("ancom_barplot", 700, 400,
                                                  plot_label = "ANCOM-BC2 LFC bar plot")
    output$ancom_barplot <- renderPlot(
      {
        if (is.null(input$run_ancom_btn) || input$run_ancom_btn < 1) {
          plot_status_stop("Click 'Run ANCOM-BC2' to start analysis.")
        }
        if (isTRUE(ancom_running())) {
          plot_status_stop(plot_loading_message("ANCOM-BC2 LFC bar plot"), "loading")
        }
        bar_plot_reactive()
      },
      height = function() {
        if (is.null(input$run_ancom_btn) || input$run_ancom_btn < 1) {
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
        group_tag <- gsub("[^A-Za-z0-9_]+", "_", group_selection_info()$group_var)
        ref_tag <- gsub("[^A-Za-z0-9_]+", "_", input$reference_level)
        paste0("ancombc2_volcano_", group_tag, "_ref_", ref_tag, ".png")
      },
      content = function(file) {
        req(input$plot_height, input$plot_width)
        ggplot2::ggsave(file, plot = volcano_plot_reactive(), device = "png",
                        width = input$plot_width / 100, height = input$plot_height / 100,
                        dpi = 300)
      }
    )

    output$download_barplot <- downloadHandler(
      filename = function() {
        group_tag <- gsub("[^A-Za-z0-9_]+", "_", group_selection_info()$group_var)
        ref_tag <- gsub("[^A-Za-z0-9_]+", "_", input$reference_level)
        paste0("ancombc2_barplot_", group_tag, "_ref_", ref_tag, ".png")
      },
      content = function(file) {
        req(input$plot_height, input$plot_width)
        ggplot2::ggsave(file, plot = bar_plot_reactive(), device = "png",
                        width = input$plot_width / 100, height = input$plot_height / 100,
                        dpi = 300)
      }
    )

    output$ancom_legend_box <- renderUI({
      req_plot_legend_tab(session, "ANCOM-BC2")
      active_tab <- if (is.null(input$ancom_active_tab) || !nzchar(input$ancom_active_tab)) "Summary Plot" else input$ancom_active_tab
      if (!active_tab %in% c("Volcano plot", "Bar plot")) {
        return(NULL)
      }
      tags$div(
        style = "clear: both; position: relative; z-index: 2;",
        tags$div(
          style = "color: #1f2937; font-size: 12.5px; line-height: 1.55;",
          ancom_figure_legend()
        )
      )
    })
    outputOptions(output, "ancom_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$ancom_status_box <- renderUI({
      tags$div(
        class = "app-result-card app-status-card",
        style = "position: relative; z-index: 2;",
        verbatimTextOutput(session$ns("group_sample_counts"))
      )
    })

    output$ancom_status_separator <- renderUI({
      tags$hr(class = "app-result-separator", style = "position: relative; z-index: 2;")
    })

    ancom_figure_legend <- function() {
      req(display_ancom_res())
      req(input$tax_level, input$reference_level)
      active_tab <- if (is.null(input$ancom_active_tab) || !nzchar(input$ancom_active_tab)) "Summary Plot" else input$ancom_active_tab
      y_metric_label <- if (identical(input$volcano_y_axis, "q_val")) {
        "Adjusted p-value (q-value)"
      } else {
        "raw p-value"
      }
      legend_title <- if (identical(active_tab, "Forest plot")) {
        "ANCOM-BC2 forest plot"
      } else if (identical(active_tab, "Summary Plot")) {
        "ANCOM-BC2 contrast heatmap"
      } else if (identical(active_tab, "Bar plot")) {
        "ANCOM-BC2 differential taxa bar plot"
      } else if (identical(active_tab, "Table")) {
        "ANCOM-BC2 results table"
      } else {
        "ANCOM-BC2 volcano plot"
      }
      legend_body <- if (identical(active_tab, "Forest plot")) {
        "Points show adjusted log fold changes relative to the reference group. Lines show approximate 95% confidence intervals (normal approximation). Teal marks taxa called differential by ANCOM-BC2."
      } else if (identical(active_tab, "Summary Plot")) {
        "Cell colors show adjusted log fold changes relative to the reference group. Red is positive, blue is negative, and gray indicates an unavailable estimate. An asterisk (*) marks a taxon called differential by ANCOM-BC2 for that contrast."
      } else if (identical(active_tab, "Bar plot")) {
        paste0(
          "Bars show the top 10 taxa ranked by absolute log2 fold-change (log2FC) from ANCOM-BC2 at ",
          tolower(input$tax_level),
          " level against reference group ",
          input$reference_level,
          ". Red indicates taxa increased in the comparison group and blue indicates taxa decreased. ",
          "After model terms are set, taxa are filtered by prevalence >= ",
          input$prevalence_filter_pct,
          "% and zero-variance taxa are removed."
        )
      } else if (identical(active_tab, "Table")) {
        paste0(
          "This table reports ANCOM-BC2 coefficient estimates, test statistics, and significance values for selected contrasts at ",
          tolower(input$tax_level),
          " level. Reference group is ",
          input$reference_level,
          ". After model terms are set, prevalence filtering (>= ",
          input$prevalence_filter_pct,
          "%) and zero-variance removal are applied."
        )
      } else {
        paste0(
          "Points represent taxa tested by ANCOM-BC2 at ",
          tolower(input$tax_level),
          " level. The x-axis is log2FC relative to reference group ",
          input$reference_level,
          ", and the y-axis is -log10(",
          y_metric_label,
          "). Dashed lines mark log2FC of -0.5 and 0.5 and a significance cutoff of ",
          last_run_settings()$alpha, " on the selected scale. ",
          "Red marks positive effects and teal marks negative effects with |log2FC| at least 0.5 ",
          "and a value below this cutoff. Gray marks other points."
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
      run <- display_ancom_res()
      tab <- ancom_processed()
      rank <- input$tax_level
      ps <- apply_disambiguated_taxrank(ps_obj(), rank)
      da_result(ps, rank, run$model_group, run$reference, phyloseq::sample_names(run$model_input),
                as(phyloseq::tax_table(run$model_input), "matrix"),
                da_rows(tab$.taxon_id, tab$contrast, tab$lfc, tab$p_val, tab$q_val), "LFC")
    })
  })
}
