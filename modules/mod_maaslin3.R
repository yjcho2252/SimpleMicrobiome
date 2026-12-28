# Count features separately for each primary contrast, before display filters.
maaslin3_test_counts <- function(run, metric = "q") {
  features <- names(run$filtered)
  tab <- run$table
  tab <- tab[tab$metadata %in% run$model$primary, , drop = FALSE]
  lines <- c(paste(if (isTRUE(run$settings$functional)) "Functions" else "Taxa", "after model filtering:", length(features)),
             sprintf("Primary variable tests (individual %s-values)", metric))
  if (!nrow(tab)) return(c(lines, "No primary variable results available."))
  for (term in unique(tab$value)) {
    rows <- tab[tab$value %in% term, , drop = FALSE]
    if (!is.na(term) && nzchar(term)) lines <- c(lines, paste("Term:", term))
    for (model in c("Abundance", "Prevalence")) {
      fit <- rows[tolower(rows$model) %in% tolower(model), , drop = FALSE]
      values <- fit[[paste0(metric, "val_individual")]]
      valid <- is.finite(values)
      tested <- length(unique(fit$feature[valid]))
      significant <- length(unique(fit$feature[valid & values <= run$settings$q]))
      lines <- c(lines, sprintf("  %s | Valid: %d | Unavailable: %d | Significant: %d",
                                model, tested, length(features) - tested, significant))
    }
  }
  lines
}

# Shared by both shotgun profile families. The title also identifies the tab.
maaslin3_title <- function(shotgun, functional) {
  if (functional) "Functional MaAsLin3" else if (shotgun) "Shotgun MaAsLin3" else "MaAsLin3"
}

# Functional tables have no taxonomic level (4) and profiles have no read depth (12).
# Later options move up accordingly.
maaslin3_option_label <- function(number, label, shotgun, functional) {
  paste0(number - (functional && number > 4) - (shotgun && number > 12), ". ", label)
}

mod_maaslin3_ui <- function(id, shotgun = FALSE, functional = FALSE) {
  ns <- NS(id)
  numbered <- function(number, label) maaslin3_option_label(number, label, shotgun, functional)
  plot_scroll_layout(
    sidebarPanel(
      width = 2,
      h4(icon("flask"), if (functional) maaslin3_title(shotgun, functional) else "MaAsLin3"),
      hr(),
      differential_group_selectors_ui(ns, primary_id = "primary", show_primary_type = TRUE),
      if (!functional) selectInput(ns("rank"), "4. Taxonomic Level", choices = NULL),
      selectInput(ns("metric"), numbered(5, "Statistical Metric"),
                  choices = c("Adjusted p-value (q)" = "q", "p-value" = "p"), selected = "q"),
      numericInput(ns("prevalence"), numbered(6, "Prevalence Filter (%)"), 10, min = 0, max = 100, step = 1),
      numericInput(ns("zero_threshold"), numbered(7, "Zero Threshold (%)"), 0, min = 0, max = 99.999, step = 0.001),
      numericInput(ns("q"), numbered(8, "Significance Threshold (q)"), 0.1, min = 0.001, max = 1, step = 0.01),
      tags$details(
        class = "maaslin3-model-options",
        style = "margin-bottom: 12px;",
        tags$summary(strong("Advanced Options")),
        br(),
        selectizeInput(ns("covariates"), numbered(9, "Additional Covariates (Optional)"), choices = NULL,
                       multiple = TRUE, options = list(plugins = list("remove_button"))),
        selectizeInput(ns("interactions"), numbered(10, "Interaction Terms (Optional)"), choices = NULL,
                       multiple = TRUE, options = list(plugins = list("remove_button"))),
        selectizeInput(ns("subject"), numbered(11, "Random Intercepts (Optional)"), choices = NULL,
                       multiple = TRUE, options = list(plugins = list("remove_button"))),
        if (shotgun) {
          helpText("Profiles do not contain read depth. If metadata has a sequencing depth column, consider adding it as a covariate.")
        } else {
          checkboxInput(ns("depth"), "12. Adjust for Input Read Depth", TRUE)
        },
        selectizeInput(ns("group"), numbered(13, "Group Tests (Optional)"), choices = NULL,
                       multiple = TRUE, options = list(plugins = list("remove_button"))),
        selectInput(ns("ordered"), numbered(14, "Ordered Contrasts (Optional)"), choices = c("None" = "")),
        uiOutput(ns("ordered_levels_ui")),
        selectInput(ns("strata"), numbered(15, "Matched Strata (Optional)"), choices = c("None" = "")),
        selectInput(ns("correction"), numbered(16, "Multiple Testing Correction"),
                    c("BH", "BY", "Holm" = "holm", "Bonferroni" = "bonferroni")),
        checkboxInput(ns("median_abundance"), "Median Comparison for Abundance", TRUE),
        checkboxInput(ns("median_prevalence"), "Median Comparison for Prevalence", FALSE),
        checkboxInput(ns("augment"), "Augment Prevalence Model", TRUE),
        uiOutput(ns("model"))
      ),
      hr(),
      h4(icon("up-right-and-down-left-from-center"), "Display Options"),
      plot_size_controls(
        numericInput(ns("summary_width"), "Plot Width (px)", if (functional) 1000 else 700, min = 400, max = 4000, step = 50),
        numericInput(ns("summary_height"), "Plot Height (px)", 1000, min = 400, max = 4000, step = 50)
      ),
      numericInput(ns("summary_font"), "Base Font Size (pt)", 10, min = 6, max = 30, step = 1),
      actionButton(ns("run"), "Run MaAsLin3", class = "btn-danger maaslin3-run-btn"),
      tags$script(HTML("
        (() => {
          function setDisabled(select, disabled) {
            if (select.disabled === disabled) return;
            if (select.selectize) {
              if (disabled) select.selectize.disable();
              else select.selectize.enable();
            } else {
              select.disabled = disabled;
            }
          }

          function syncModelOptions(options) {
            const subject = options.querySelector('select[id$=\"-subject\"]');
            const strata = options.querySelector('select[id$=\"-strata\"]');
            const hasSubject = subject.selectedOptions.length > 0;
            const hasStrata = strata.value !== '';
            // Keep both controls editable if a restored session contains conflicting values.
            setDisabled(subject, hasStrata && !hasSubject);
            setDisabled(strata, hasSubject && !hasStrata);
          }

          const selector = '.maaslin3-model-options select[id$=\"-subject\"], .maaslin3-model-options select[id$=\"-strata\"]';
          $(document).on('change.maaslin3Model shiny:bound.maaslin3Model', selector, function () {
            syncModelOptions(this.closest('.maaslin3-model-options'));
          });
          document.querySelectorAll('.maaslin3-model-options').forEach(syncModelOptions);
        })();

        function setMaaslin3RunButton(button, running) {
          button.disabled = running;
          button.textContent = running ? 'Running...' : 'Run MaAsLin3';
          if (running) {
            const spinner = document.createElement('span');
            spinner.className = 'spinner-border spinner-border-sm me-1';
            spinner.setAttribute('aria-hidden', 'true');
            button.prepend(spinner);
          }
        }
        Shiny.addCustomMessageHandler('toggle-maaslin3-run-btn', function(message) {
          const button = document.getElementById(message.id);
          if (button) setMaaslin3RunButton(button, message.running);
        });
        $(document).on('click.maaslin3', '.maaslin3-run-btn', function() {
          setMaaslin3RunButton(this, true);
        });
      ")),
      differential_download_section(
        ns, "run",
        conditionalPanel(
          "output.summary_download_state === 'ready'", ns = ns,
          differential_download_button(ns("summary_download"), "Summary plot (PNG)"),
          differential_download_button(ns("summary_pdf"), "Summary plot (PDF)")
        ),
        differential_download_button(ns("volcano_download"), "Volcano plot (PNG)"),
        differential_download_button(ns("tsv"), "Full results (TSV)")
      )
    ),
    mainPanel(
      width = 10,
      h4(maaslin3_title(shotgun, functional)),
      if (shotgun) uiOutput(ns("shotgun_info")),
      analysis_run_view(ns, "run", loading_label = "MaAsLin3 results",
        div(
          style = "width: var(--plot-area-width, 700px); max-width: 100%;",
          tabsetPanel(
            id = ns("result_tab"),
            tabPanel("Summary Plot", uiOutput(ns("summary"))),
            tabPanel("Volcano Plot",
              checkboxInput(ns("volcano_primary_only"), "Show only the primary variable", TRUE),
              div(style = "overflow-x: auto;", uiOutput(ns("volcano_ui")))
            ),
            tabPanel(
              "Results Table",
              div(
                style = "margin-top: 12px; margin-bottom: 18px;",
                p("Abundance effects are relative fold changes among detected samples. Prevalence effects are detection odds ratios. Individual tests apply to each model. Joint tests combine evidence across both models."),
                fluidRow(
                  column(6,
                    selectInput(ns("view"), "Model", c("Abundance", "Prevalence", "All results"), width = "100%"),
                    checkboxInput(ns("primary_only"), "Show only the primary variable", TRUE)
                  ),
                  column(6,
                    selectInput(ns("test"), "Significance test", c("Individual", "Joint"), width = "100%"),
                    checkboxInput(ns("significant"), "Significant results only", FALSE)
                  )
                ),
                p("Select a result row to inspect its abundance and prevalence."),
                DT::DTOutput(ns("results")),
                uiOutput(ns("association_detail"))
              )
            )
          ),
          plot_legend_output(
            ns, "figure_legend", c("summary_image", "volcano", "detail_abundance", "detail_prevalence")
          ),
          div(
            style = "clear: both; margin-top: 16px;",
            tags$hr(style = "margin: 14px 0 12px 0; border-top: 1px solid #d1d5db;"),
            h5(icon("circle-info"), "MaAsLin3 Status"),
            div(
              class = "app-result-card app-status-card",
              verbatimTextOutput(ns("status"))
            )
          )
        )
      )
    )
  )
}

mod_maaslin3_server <- function(id, ps_obj, plot_order = function() NULL, shotgun = FALSE,
                                functional = FALSE) {
  moduleServer(id, function(input, output, session) {
    title <- maaslin3_title(shotgun, functional)
    file_name <- function(suffix) paste0(if (functional) "functional-", "maaslin3-", suffix)
    if (shotgun) {
      # Sample metadata stays separate from abundance: changing the rank must
      # not reset the model variables selected from ps_obj().
      source <- ps_obj
      ps_obj <- shotgun_model_samples(source)
      model_data <- if (functional) {
        functional_model_input(source, output)
      } else {
        shotgun_model_input(source, input, output, session, "rank")
      }
    } else {
      model_data <- ps_obj
    }
    metric <- reactive(if (identical(input$metric, "p")) "p" else "q")
    observeEvent(metric(), {
      updateNumericInput(session, "q", label = maaslin3_option_label(
        8, sprintf("Significance Threshold (%s)", metric()), shotgun, functional))
    })

    result <- reactiveVal(NULL)
    status <- reactiveVal("")
    running <- reactiveVal(FALSE)
    next_run_at <- -Inf

    plot_status <- reactive({
      if (isTRUE(running())) {
        list(message = plot_loading_message("MaAsLin3 results"), state = "loading")
      } else if (isTruthy(input$run) && nzchar(status())) {
        list(message = status(), state = "error")
      } else {
        list(message = "Click 'Run MaAsLin3' to start analysis.", state = "waiting")
      }
    })

    metadata <- reactive({
      req(ps_obj())
      as(phyloseq::sample_data(ps_obj()), "data.frame")
    })

    observeEvent(ps_obj(), {
      variables <- setdiff(names(metadata()), "SampleID")
      if (!shotgun) {
        taxonomy <- phyloseq::tax_table(ps_obj(), errorIfNULL = FALSE)
        ranks <- if (!is.null(taxonomy)) colnames(taxonomy)
        rank_choices <- c("Feature level" = "__feature_level__", stats::setNames(ranks, ranks))
        current_rank <- isolate(input$rank)
        selected_rank <- if (isTruthy(current_rank) && current_rank %in% unname(rank_choices)) {
          current_rank
        } else if ("Genus" %in% ranks) {
          "Genus"
        } else {
          "__feature_level__"
        }
        updateSelectInput(session, "rank",
                          choices = rank_choices,
                          selected = selected_rank)
      }
      updateSelectizeInput(session, "covariates", choices = variables, server = TRUE)
      updateSelectizeInput(session, "subject", choices = variables, server = TRUE)
      updateSelectInput(session, "strata", choices = c("None" = "", variables))
    })

    groups <- register_differential_group_selectors(
      input, output, session, ps_obj,
      ids = c(primary = "primary", secondary = "secondary", levels = "comparison_groups", reference = "reference"),
      allow_continuous = TRUE,
      reference_available = function(group_var) !group_var %in% c(input$group, input$ordered)
    )
    output$run_prompt <- analysis_run_prompt("Run MaAsLin3", note = groups$run_note)
    register_analysis_run_width("run", 700, width_input = "summary_width")
    subgroup_active <- groups$subgroup_active

    analysis_primary <- reactive({
      if (subgroup_active() && isTruthy(input$secondary)) input$secondary else input$primary
    })

    analysis_numeric <- reactive({
      variable <- analysis_primary()
      isTruthy(variable) && variable %in% names(metadata()) && is.numeric(metadata()[[variable]])
    })

    analysis_categorical <- groups$categorical

    observe({
      req(ps_obj())
      excluded <- if (subgroup_active()) input$primary else character()
      choices <- setdiff(setdiff(names(metadata()), "SampleID"), excluded)
      updateSelectizeInput(session, "covariates", choices = choices,
                           selected = intersect(isolate(input$covariates), choices), server = TRUE)
      updateSelectizeInput(session, "subject", choices = choices,
                           selected = intersect(isolate(input$subject), choices), server = TRUE)
      current_strata <- isolate(input$strata)
      updateSelectInput(session, "strata", choices = c("None" = "", choices),
                        selected = if (isTruthy(current_strata) && current_strata %in% choices) current_strata else "")
    })

    special_effect_choices <- reactive({
      meta <- metadata()
      fixed <- intersect(names(meta), unique(c(analysis_primary(), input$covariates)))
      categorical <- !vapply(meta[fixed], is.numeric, logical(1))
      fixed[categorical | (fixed %in% analysis_primary() & analysis_categorical())]
    })

    observe({
      req(ps_obj())
      choices <- special_effect_choices()
      group <- intersect(isolate(input$group), choices)
      ordered <- intersect(isolate(input$ordered), choices)
      updateSelectizeInput(session, "group", choices = choices, selected = group, server = TRUE)
      updateSelectInput(session, "ordered", choices = c("None" = "", choices),
                        selected = if (length(ordered)) ordered else "")
    })

    output$ordered_levels_ui <- renderUI({
      req(input$ordered, input$ordered %in% special_effect_choices())
      available <- levels(factor(metadata()[[input$ordered]]))
      if (identical(input$ordered, analysis_primary())) {
        available <- intersect(available, groups$selection()$selected_levels)
      }
      selectizeInput(session$ns("ordered_levels"), "Select Levels from Lowest to Highest",
                     choices = available, selected = intersect(isolate(input$ordered_levels), available),
                     multiple = TRUE,
                     options = list(plugins = list("remove_button")))
    })

    interaction_pairs <- reactive({
      variables <- names(metadata())
      fixed <- intersect(variables, unique(c(analysis_primary(), input$covariates)))
      if (length(fixed) < 2L) return(list())
      pairs <- utils::combn(fixed, 2, simplify = FALSE)
      keys <- vapply(pairs, function(pair) paste(match(pair, variables), collapse = ":"), character(1))
      setNames(pairs, keys)
    })

    observe({
      pairs <- if (is.null(ps_obj())) list() else interaction_pairs()
      labels <- vapply(pairs, function(pair) paste(pair, collapse = " × "), character(1))
      updateSelectizeInput(session, "interactions",
                           choices = setNames(as.character(names(pairs)), labels),
                           selected = intersect(isolate(input$interactions), names(pairs)),
                           server = TRUE)
    })


    settings <- reactive({
      ps <- if (!is.null(ps_obj())) model_data()
      primary <- analysis_primary()
      use_subgroup <- subgroup_active()
      categorical <- analysis_categorical()
      selection <- if (!is.null(ps) && isTruthy(primary) && categorical) groups$selection()
      list(
        ps = ps, shotgun = shotgun, functional = functional,
        table = if (functional) functional_table_name(source$prep$data(), source$profile()),
        rank = if (functional) "__feature_level__" else input$rank, primary = primary,
        use_subgroup = use_subgroup,
        secondary = if (use_subgroup) input$secondary else "",
        filter_variable = if (use_subgroup) selection$primary_var else "",
        filter_level = if (use_subgroup) selection$primary_level else "",
        numeric_as_category = analysis_numeric() && categorical,
        comparison_groups = selection$selected_levels,
        comparison_ids = selection$selected_ids,
        reference = if (categorical) input$reference, covariates = input$covariates,
        interactions = if (!is.null(ps)) {
          pairs <- interaction_pairs()
          unname(pairs[intersect(input$interactions, names(pairs))])
        },
        subject = input$subject, depth = !shotgun && isTRUE(input$depth), q = input$q,
        group = input$group, ordered = input$ordered, ordered_levels = input$ordered_levels,
        strata = input$strata,
        prevalence = if (is.null(input$prevalence)) 10 else input$prevalence,
        zero_threshold = input$zero_threshold, correction = input$correction,
        median_abundance = isTRUE(input$median_abundance),
        median_prevalence = isTRUE(input$median_prevalence),
        augment = isTRUE(input$augment)
      )
    })

    prepare_model <- function(config) {
      ps <- config$ps
      if (is.null(ps) || !isTruthy(config$primary)) stop("Load data and select a primary variable.")
      if (isTRUE(config$use_subgroup) && !isTruthy(config$secondary)) {
        stop("Select a secondary grouping variable for the subgroup analysis.")
      }
      meta <- as(phyloseq::sample_data(ps), "data.frame")
      if (config$numeric_as_category) {
        meta[[config$primary]] <- as.character(meta[[config$primary]])
      }
      fixed <- unique(c(config$primary, config$covariates))
      subject <- unique(config$subject[nzchar(config$subject)])
      group <- unique(config$group)
      ordered <- if (isTruthy(config$ordered)) config$ordered else character()
      strata <- if (isTruthy(config$strata)) config$strata else character()
      special <- c(group, ordered)
      variables <- unique(c(fixed, subject, strata))
      if (!all(variables %in% names(meta))) stop("Select metadata variables from the current dataset.")
      if (any(subject %in% fixed)) stop("Choose a random intercept variable that is not a fixed effect.")
      if (length(strata) && length(subject)) stop("Matched strata and random intercepts cannot be used together.")
      if (any(strata %in% fixed)) stop("Choose a matched strata variable that is not a fixed effect.")
      if (anyDuplicated(special) || !all(special %in% fixed) ||
            any(vapply(meta[special], is.numeric, logical(1)))) {
        stop("Choose distinct categorical fixed effects for group tests and ordered contrasts.")
      }
      if (any(unlist(config$interactions, use.names = FALSE) %in% special)) {
        stop("Remove interaction terms involving variables used for group tests or ordered contrasts.")
      }

      ids <- phyloseq::sample_names(ps)
      depth <- phyloseq::sample_sums(ps)[ids]
      meta <- meta[ids, variables, drop = FALSE]
      in_comparison <- rep(TRUE, nrow(meta))
      if (!is.numeric(meta[[config$primary]])) {
        if (length(config$comparison_groups) < 2L) stop("Select at least two explanatory variable levels to compare.")
        in_comparison <- ids %in% config$comparison_ids
      }
      keep <- in_comparison & stats::complete.cases(meta) & is.finite(depth) & depth > 0
      if (sum(keep) < 3L) {
        stop("At least three samples with complete metadata and positive ",
             if (functional) "functional abundance" else if (shotgun) "classified abundance" else "read counts", " are required.")
      }
      meta <- meta[keep, , drop = FALSE]
      for (name in variables) {
        if (!is.numeric(meta[[name]]) || name %in% c(subject, strata)) {
          meta[[name]] <- factor(meta[[name]])
        }
        if (length(unique(meta[[name]])) < 2L) {
          stop(sprintf("'%s' has fewer than two values after sample filtering.", name))
        }
      }
      for (name in subject) {
        if (nlevels(meta[[name]]) >= nrow(meta)) {
          stop(sprintf("Random intercept '%s' requires repeated observations.", name))
        }
      }
      if (length(strata) && !anyDuplicated(meta[[strata]])) {
        stop("Matched strata require samples that share a stratum.")
      }
      if (length(strata)) {
        within_strata <- split(meta[[config$primary]], meta[[strata]])
        if (!any(vapply(within_strata, function(x) length(unique(x)) > 1L, logical(1)))) {
          stop("The primary variable must vary within at least one matched stratum.")
        }
      }
      if (length(ordered)) {
        present <- levels(meta[[ordered]])
        level_order <- config$ordered_levels
        if (anyDuplicated(level_order) || !all(present %in% level_order)) {
          stop("Select every observed level of the ordered variable from lowest to highest.")
        }
        meta[[ordered]] <- factor(meta[[ordered]], levels = intersect(level_order, present))
      }
      primary <- meta[[config$primary]]
      use_reference <- is.factor(primary) && !config$primary %in% special
      if (use_reference) {
        if (!isTruthy(config$reference) || !config$reference %in% levels(primary)) {
          stop("Select a reference level represented in the analysis samples.")
        }
        meta[[config$primary]] <- stats::relevel(primary, ref = config$reference)
      }

      safe_names <- setNames(make.names(variables, unique = TRUE), variables)
      names(meta) <- unname(safe_names)
      fixed_terms <- unname(safe_names[setdiff(fixed, special)])
      adjusted_depth <- isTRUE(config$depth) && length(unique(depth[keep])) > 1L
      if (adjusted_depth) {
        depth_name <- tail(make.unique(c(names(meta), "Input_read_depth")), 1)
        meta[[depth_name]] <- unname(depth[keep])
        fixed_terms <- c(fixed_terms, depth_name)
      }
      interaction_terms <- vapply(config$interactions, function(pair) {
        paste(safe_names[pair], collapse = ":")
      }, character(1))
      terms <- c(fixed_terms, interaction_terms,
                 if (length(group)) sprintf("group(%s)", safe_names[group]),
                 if (length(ordered)) sprintf("ordered(%s)", safe_names[ordered]),
                 if (length(strata)) sprintf("strata(%s)", safe_names[strata]),
                 if (length(subject)) sprintf("(1 | %s)", safe_names[subject]))
      list(metadata = meta, formula = paste("~", paste(terms, collapse = " + ")),
           primary = unname(safe_names[config$primary]), names = safe_names,
           special = unname(safe_names[special]),
           group = unname(safe_names[group]), ordered = unname(safe_names[ordered]),
           fixed_effects = setdiff(fixed, special), random_effects = subject, strata = strata,
           reference = if (use_reference) config$reference else "",
           filter_variable = config$filter_variable, filter_level = config$filter_level,
           excluded = sum(!keep), adjusted_depth = adjusted_depth)
    }

    model <- reactive(prepare_model(settings()))
    output$model <- renderUI({
      req(ps_obj(), input$primary)
      lines <- tryCatch({
        spec <- model()
        config <- settings()
        format_terms <- function(terms) {
          if (length(terms)) paste(terms, collapse = " + ") else "NULL"
        }
        c(
          if (isTruthy(spec$filter_variable)) {
            paste0("Primary explanatory variable filter: ", spec$filter_variable, " = ", spec$filter_level)
          },
          paste(if (isTruthy(spec$filter_variable)) "Secondary grouping variable:" else "Primary explanatory variable:",
                config$primary),
          paste("Applied fixed_effects:", format_terms(spec$fixed_effects)),
          if (length(config$comparison_groups)) {
            paste("Explanatory variable levels to compare:", paste(config$comparison_groups, collapse = ", "))
          },
          if (length(config$interactions)) {
            interactions <- vapply(config$interactions, paste, character(1), collapse = " × ")
            paste("Selected interactions:", paste(interactions, collapse = ", "))
          },
          paste("Applied random_effects:", format_terms(spec$random_effects)),
          if (length(config$group)) paste("Group tests:", format_terms(config$group)),
          if (length(spec$ordered)) {
            sprintf("Ordered contrasts: %s (%s)", config$ordered,
                    paste(levels(spec$metadata[[spec$ordered]]), collapse = " → "))
          },
          if (length(spec$strata)) paste("Matched strata:", spec$strata),
          if (!shotgun) paste("Read depth adjustment:", if (spec$adjusted_depth) "on" else "off"),
          sprintf("Samples: %d (%d excluded)", nrow(spec$metadata), spec$excluded)
        )
      }, error = conditionMessage)
      model_formula_box(lines)
    })

    run_request <- reactiveVal(NULL)
    observeEvent(input$run, {
      if (isTRUE(running())) {
        showNotification("MaAsLin3 is already running.", type = "message", duration = 3)
        return(invisible(NULL))
      }

      submitted <- FALSE
      on.exit({
        if (!submitted) {
          session$sendCustomMessage("toggle-maaslin3-run-btn", list(id = session$ns("run"), running = FALSE))
        }
      }, add = TRUE)
      now <- as.numeric(Sys.time())
      if (now < next_run_at) {
        showNotification(sprintf("Please wait %d second(s) before running again.",
                                 ceiling(next_run_at - now)), type = "message", duration = 3)
        return(invisible(NULL))
      }
      tryCatch({
        if (is.null(ps_obj())) stop("Load data and select samples first.")
        config <- settings()
        if (!isTruthy(config$rank)) stop("Select a taxonomic level.")
        spec <- model()
        if (length(config$q) != 1L || !is.finite(config$q) || config$q <= 0 || config$q > 1) {
          stop("Enter a significance threshold greater than 0 and at most 1.")
        }
        if (length(config$prevalence) != 1L || !is.finite(config$prevalence) ||
              config$prevalence < 0 || config$prevalence > 100) {
          stop("Enter a prevalence filter between 0% and 100%.")
        }
        if (length(config$zero_threshold) != 1L || !is.finite(config$zero_threshold) ||
            config$zero_threshold < 0 || config$zero_threshold >= 100) {
          stop("Enter a zero threshold from 0% to below 100%.")
        }
        if (!requireNamespace("maaslin3", quietly = TRUE)) {
          stop("The maaslin3 package is unavailable. Restore the project dependencies and restart the app.")
        }
        next_run_at <<- now + 10
        result(NULL)
        run_request(list(click = input$run, settings = config, model = spec))
        submitted <- TRUE
      }, error = function(e) {
        detail <- conditionMessage(e)
        status(paste("MaAsLin3:", detail))
        showNotification(detail, type = "error")
      })
    })

    maaslin3_job <- queued_analysis(if (functional) title else "MaAsLin3", run_request, function(request) {
      config <- request$settings
      spec <- request$model
      ps <- phyloseq::prune_samples(rownames(spec$metadata), config$ps)
      # Shotgun ranks are reported independently and already carry unique labels.
      aggregate <- !config$shotgun && !identical(config$rank, "__feature_level__")
      if (aggregate) {
        ps <- phyloseq::tax_glom(ps, taxrank = config$rank, NArm = FALSE)
      }
      counts <- as(phyloseq::otu_table(ps), "matrix")
      if (phyloseq::taxa_are_rows(ps)) counts <- t(counts)
      counts <- counts[rownames(spec$metadata), colSums(counts) > 0, drop = FALSE]
      model_taxonomy <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
      if (!is.null(model_taxonomy)) {
        model_taxonomy <- as(model_taxonomy, "matrix")[colnames(counts), , drop = FALSE]
      }
      if (!ncol(counts) || any(rowSums(counts) <= 0)) stop(if (config$functional) "No usable functional abundance." else "No usable count table at this rank.")
      if (aggregate) {
        labels <- model_taxonomy[, config$rank]
        missing <- is.na(labels) | !nzchar(labels)
        labels[missing] <- colnames(counts)[missing]
        colnames(counts) <- make.unique(labels)
      }

      # TSSnorm checks the input against zero_threshold before scaling.
      # Supply fractions so both this check and prevalence filtering use the same units.
      zero_threshold <- config$zero_threshold / 100
      if (!config$shotgun && zero_threshold > 0) counts <- sweep(counts, 1, rowSums(counts), "/")
      out <- tempfile("maaslin3-")
      on.exit(unlink(out, recursive = TRUE), add = TRUE)
      maaslin3::maaslin3(
        input_data = as.data.frame(counts, check.names = FALSE),
        input_metadata = spec$metadata, output = out, formula = spec$formula,
        # Shotgun input is already a fraction of the denominator chosen in Preprocessing.
        # TSS would silently drop the reported unclassified share from it.
        normalization = if (config$shotgun) "NONE" else "TSS", transform = "LOG", standardize = TRUE,
        median_comparison_abundance = config$median_abundance,
        median_comparison_prevalence = config$median_prevalence,
        correction = config$correction, augment = config$augment,
        zero_threshold = zero_threshold,
        min_prevalence = config$prevalence / 100,
        max_significance = config$q, plot_summary_plot = TRUE,
        plot_associations = FALSE, save_plots_rds = TRUE, cores = 1
      )
      tsv <- file.path(out, "all_results.tsv")
      summary_rds <- file.path(out, "figures", "summary_plot_gg.RDS")
      read_bytes <- function(path) readBin(path, "raw", n = file.size(path))
      read_features <- function(filename) {
        utils::read.delim(file.path(out, "features", filename), row.names = 1,
                          check.names = FALSE, comment.char = "")
      }
      list(
        settings = config, model = spec,
        taxonomy = model_taxonomy, features = colnames(counts),
        table = utils::read.delim(tsv, check.names = FALSE, comment.char = ""),
        filtered = read_features("filtered_data.tsv"),
        transformed = read_features("data_transformed.tsv"),
        tsv = read_bytes(tsv),
        summary_plot = if (file.exists(summary_rds)) readRDS(summary_rds)
      )
    }, trigger = run_request, report_errors = TRUE)

    register_queue_button(maaslin3_job, running, session, "toggle-maaslin3-run-btn", "run", "Run MaAsLin3")
    observe({
      outcome <- queued_analysis_outcome(maaslin3_job)
      if (outcome$ok) {
        result(outcome$value)
        status("Analysis complete.")
      } else {
        detail <- paste("MaAsLin3:", outcome$message)
        status(detail)
        showNotification(detail, type = "error")
      }
    })

    current <- reactive({
      run <- result()
      req(run, identical(run$settings, settings()))
      run
    })

    output$status <- renderText({
      run <- result()
      message <- status()
      if (isTRUE(running())) return(plot_loading_message("MaAsLin3 results"))
      if (startsWith(message, "MaAsLin3:")) return(message)
      if (is.null(ps_obj())) return("Load data to run MaAsLin3.")
      if (!is.null(run) && !identical(run$settings, settings())) {
        return("Data or model settings changed. Run MaAsLin3 again to see updated results.")
      }
      if (is.null(run)) {
        return(if (nzchar(message)) message else "Ready to run MaAsLin3.")
      }
      rank <- run$settings$rank
      if (identical(rank, "__feature_level__")) rank <- "Feature level"
      lines <- c(
        message,
        if (isTruthy(run$model$filter_variable)) {
          paste0("Primary explanatory variable filter: ", run$model$filter_variable,
                 " = ", run$model$filter_level)
        },
        paste(if (isTruthy(run$model$filter_variable)) "Secondary grouping variable:" else "Primary explanatory variable:",
              run$settings$primary),
        if (length(run$settings$comparison_groups)) {
          paste("Explanatory variable levels to compare:",
                paste(run$settings$comparison_groups, collapse = ", "))
        },
        paste("Samples used:", nrow(run$model$metadata)),
        if (functional) paste("Functional table:", run$settings$table) else paste("Taxonomic level:", rank),
        sprintf("Prevalence filter: > %g%% | Zero threshold: %g%%", run$settings$prevalence, run$settings$zero_threshold),
        paste("Multiple testing correction:", run$settings$correction),
        paste("Median comparison | Abundance:", run$settings$median_abundance,
              "| Prevalence:", run$settings$median_prevalence),
        paste("Augment prevalence model:", run$settings$augment),
        sprintf("Significance threshold (%s): %g", metric(), run$settings$q),
        maaslin3_test_counts(run, metric())
      )
      paste(lines, collapse = "\n")
    })

    output$figure_legend <- renderUI({
      req_plot_legend_tab(session, title)
      run <- current()
      tab <- if (is.null(input$result_tab)) "Summary Plot" else input$result_tab
      if (identical(tab, "Summary Plot")) {
        req(!is.null(run$summary_plot))
        plot_legend_box(
          "MaAsLin3 summary plot",
          paste(
            "The summary shows associations from the abundance and prevalence models.",
            "Coefficient panels show estimated effects. Where a heatmap is shown,",
            "color represents model coefficients.",
            sprintf(
              "One star marks an individual q-value below %g, and two stars mark a value below %g.",
              run$settings$q, run$settings$q / 10
            )
          )
        )
      } else if (identical(tab, "Volcano Plot")) {
        plot_legend_box(
          "MaAsLin3 volcano plot",
          sprintf(
            paste(
              "The panels separate abundance and prevalence models.",
              "Each point shows a model coefficient relative to its tested null value on the x-axis",
              "and −log10(individual %s-value) on the y-axis.",
              "The dashed line marks the run's %s-value cutoff (%g).",
              "Red and blue indicate positive and negative effects at or below that cutoff."
            ),
            metric(), metric(), run$settings$q
          )
        )
      } else if (identical(tab, "Results Table")) {
        detail <- selected_association()
        observations <- if (is.factor(detail$data$predictor)) {
          paste(
            "Abundance shows the distribution among detected samples in each group.",
            "Prevalence shows the fraction detected and the detected/total count for each group."
          )
        } else {
          paste(
            "Abundance plots detected samples against the continuous predictor.",
            "Prevalence compares predictor values by detection status.",
            "Adjusted model effects are reported per standard deviation of the predictor."
          )
        }
        plot_legend_box(
          "MaAsLin3 association detail",
          paste(observations, sprintf("Effect sizes and individual %s-values come from the adjusted model.", metric()))
        )
      }
    })
    outputOptions(output, "figure_legend", suspendWhenHidden = FALSE, priority = -10)

    styled_summary <- reactive({
      plot <- current()$summary_plot
      req(plot)
      width <- input$summary_width
      height <- input$summary_height
      font <- input$summary_font
      valid <- function(value, lower, upper) {
        length(value) == 1L && is.finite(value) && value >= lower && value <= upper
      }
      validate(
        need(valid(width, 400, 4000) && valid(height, 400, 4000) &&
               width == floor(width) && height == floor(height),
             "Enter whole-number dimensions between 400 and 4000 px."),
        need(valid(font, 6, 30), "Enter a font size between 6 and 30 pt.")
      )
      font_theme <- ggplot2::theme(
        text = ggplot2::element_text(size = font),
        axis.title = ggplot2::element_text(size = font + 2),
        axis.text = ggplot2::element_text(size = font, colour = "black"),
        axis.text.x = ggplot2::element_text(size = font, colour = "black"),
        strip.text = ggplot2::element_text(size = 1.1 * font, face = "bold")
      ) + plot_legend_theme()
      style_panel <- function(panel) {
        fill_scale <- panel$scales$get_scales("fill")
        if (!is.null(fill_scale) && identical(fill_scale$name, "Beta coefficient")) {
          panel$scales <- panel$scales$clone()
          fill_scale <- panel$scales$get_scales("fill")
          fill_scale$labels <- function(breaks) {
            # MaAsLin3 assigns boundary values to the interval starting at that boundary.
            labels <- sub("^\\((?!-Inf,)(?=[^,]+,)", "[", breaks, perl = TRUE)
            sub("\\]$", ")", labels)
          }
        }
        # The heatmap hides its y-axis labels when a coefficient panel is present.
        if (!inherits(panel$theme$axis.text.y, "element_blank")) {
          panel <- panel + ggplot2::theme(axis.text.y = ggplot2::element_text(size = font, colour = "black"))
        }
        panel + font_theme
      }
      if (inherits(plot, "patchwork")) {
        for (i in seq_len(length(plot))) {
          plot[[i]] <- style_panel(plot[[i]])
        }
      } else {
        plot <- style_panel(plot)
      }
      list(plot = plot, width = width, height = height)
    })

    display_dpi <- 96
    export_dpi <- 300
    render_summary_png <- function(dpi) {
      summary <- styled_summary()
      file <- tempfile(fileext = ".png")
      on.exit(unlink(file), add = TRUE)
      ggplot2::ggsave(file, plot = summary$plot, device = ragg::agg_png, units = "in",
                      width = summary$width / display_dpi, height = summary$height / display_dpi,
                      dpi = dpi, bg = "white")
      readBin(file, "raw", n = file.size(file))
    }
    summary_png <- reactive({
      render_summary_png(display_dpi)
    })
    output$summary_download_state <- renderText({
      run <- result()
      if (!is.null(run$summary_plot) && identical(run$settings, settings())) "ready" else "unavailable"
    })
    outputOptions(output, "summary_download_state", suspendWhenHidden = FALSE)
    output$summary <- renderUI({
      if (is.null(result())) {
        return(do.call(plot_status_ui, plot_status()))
      }
      run <- current()
      if (is.null(run$summary_plot)) {
        return(plot_status_ui(sprintf("No summary plot was produced at q ≤ %g. Check the results table and fit status.",
                                      run$settings$q)))
      }
      div(style = "overflow-x: auto;",
          imageOutput(session$ns("summary_image"), height = "auto"))
    })
    output$summary_image <- renderImage({
      png <- summary_png()
      file <- tempfile(fileext = ".png")
      writeBin(png, file)
      list(src = file, contentType = "image/png", alt = "MaAsLin3 summary plot")
    }, deleteFile = TRUE)
    output$summary_download <- downloadHandler(file_name("summary.png"), function(file) {
      writeBin(render_summary_png(export_dpi), file)
    }, contentType = "image/png")
    output$summary_pdf <- downloadHandler(file_name("summary.pdf"), function(file) {
      summary <- styled_summary()
      ggplot2::ggsave(file, plot = summary$plot, device = "pdf", units = "in",
                      width = summary$width / display_dpi, height = summary$height / display_dpi,
                      bg = "white")
    }, contentType = "application/pdf")
    output$tsv <- downloadHandler(file_name("all-results.tsv"), function(file) {
      writeBin(current()$tsv, file)
    }, contentType = "text/tab-separated-values")

    volcano_plot <- reactive({
      run <- current()
      tab <- run$table
      if (isTRUE(input$volcano_primary_only)) {
        tab <- tab[tab$metadata %in% run$model$primary, , drop = FALSE]
      }
      models <- c(abundance = "Abundance", prevalence = "Prevalence")
      tab$model_label <- factor(unname(models[tolower(tab$model)]), levels = unname(models))
      tab$effect <- tab$coef - tab$null_hypothesis
      tab$stat_value <- tab[[paste0(metric(), "val_individual")]]
      valid <- !is.na(tab$model_label) & !tab$metadata %in% run$model$group &
        is.finite(tab$effect) & is.finite(tab$stat_value) & tab$stat_value >= 0 & tab$stat_value <= 1
      tab <- tab[valid, , drop = FALSE]
      validate(need(nrow(tab) > 0L, "No results with finite effects and individual test values to plot."))

      threshold <- run$settings$q
      values <- tab$stat_value
      value_floor <- max(.Machine$double.xmin, min(c(values[values > 0], threshold)) / 10)
      tab$log_value <- -log10(ifelse(values == 0, value_floor, values))
      tab$significance <- factor(
        ifelse(values > threshold, "Above cutoff",
               ifelse(tab$effect >= 0, "Positive effect", "Negative effect")),
        levels = c("Positive effect", "Negative effect", "Above cutoff")
      )
      labels <- tab[which(values <= threshold), , drop = FALSE] %>%
        dplyr::group_by(model_label) %>%
        dplyr::arrange(stat_value, dplyr::desc(abs(effect)), .by_group = TRUE) %>%
        dplyr::slice_head(n = 5) %>%
        dplyr::ungroup()
      ggplot2::ggplot(tab, ggplot2::aes(effect, log_value, colour = significance)) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = "dotted") +
        ggplot2::geom_hline(yintercept = -log10(threshold), colour = "grey55", linetype = "dashed") +
        ggplot2::geom_point(alpha = 0.75, size = 2) +
        ggrepel::geom_text_repel(data = labels, ggplot2::aes(label = feature),
                                 size = 3, seed = 42, show.legend = FALSE) +
        ggplot2::facet_wrap(~ model_label, scales = "free_x", drop = FALSE) +
        ggplot2::scale_colour_manual(values = c("Positive effect" = "#B54443",
                                                "Negative effect" = "#3568A7",
                                                "Above cutoff" = "#808080")) +
        ggplot2::labs(
          x = "Model coefficient minus the tested null value",
          y = bquote(-log[10](.(paste0("individual ", metric(), "-value")))),
          colour = NULL,
          caption = paste0(
            sprintf("Dashed line marks the run's %s-value cutoff (%g).", metric(), threshold),
            if (any(values == 0)) " Zero values are shown above the smallest positive value or the cutoff."
          )
        ) +
        ggplot2::theme_bw(base_size = req(input$summary_font)) +
        plot_legend_theme() +
        plot_axis_label_theme(req(input$summary_font), 10) +
        ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"), legend.position = "bottom")
    })

    output$volcano_ui <- fixed_size_plot_ui("volcano", 700, 1000, "summary_width", "summary_height",
                                            plot_label = "MaAsLin3 volcano plot")
    output$volcano <- renderPlot({
      if (is.null(result())) do.call(plot_status_stop, plot_status())
      volcano_plot()
    }, width = function() volcano_dimensions()$width,
    height = function() if (is.null(result())) 200 else volcano_dimensions()$height)
    output$volcano_download <- downloadHandler(file_name("volcano.png"), function(file) {
      size <- volcano_dimensions()
      ggplot2::ggsave(file, plot = volcano_plot(), device = ragg::agg_png, units = "in",
                      width = size$width / display_dpi, height = size$height / display_dpi,
                      dpi = export_dpi, bg = "white")
    }, contentType = "image/png")

    visible_results <- reactive({
      run <- current()
      tab <- run$table
      if (isTRUE(input$primary_only)) tab <- tab[tab$metadata %in% run$model$primary, , drop = FALSE]
      abundance <- tolower(tab$model) == "abundance"
      tab$effect_size <- ifelse(abundance, 2^tab$coef, exp(tab$coef))
      tab$effect_unit <- ifelse(abundance, "Relative abundance fold change", "Detection odds ratio")
      tab$reference <- ifelse(tab$metadata %in% run$model$primary, run$model$reference, "")
      tab$model_variable <- tab$metadata
      tab$test_type <- ifelse(tab$metadata %in% run$model$group, "Group test",
                              ifelse(tab$metadata %in% run$model$ordered, "Ordered contrast", ""))
      labels <- names(run$model$names)[match(tab$metadata, unname(run$model$names))]
      tab$metadata[!is.na(labels)] <- labels[!is.na(labels)]
      if (!identical(input$view, "All results")) {
        tab <- tab[tolower(tab$model) %in% tolower(input$view), , drop = FALSE]
      }
      stat_col <- paste0(metric(), if (identical(input$test, "Joint")) "val_joint" else "val_individual")
      validate(need(stat_col %in% names(tab), paste("Missing result column:", stat_col)))
      if (isTRUE(input$significant)) tab <- tab[which(tab[[stat_col]] <= run$settings$q), , drop = FALSE]
      tab[order(tab[[stat_col]], na.last = TRUE), , drop = FALSE]
    })

    output$results <- DT::renderDT({
      tab <- visible_results()
      test_column <- if (any(nzchar(tab$test_type))) "test_type"
      columns <- c("feature", "metadata", "value", "reference", test_column, "model", "coef", "effect_size",
                   "effect_unit", "null_hypothesis", "pval_individual", "qval_individual",
                   "pval_joint", "qval_joint", "N", "N_not_zero", "error")
      table_data <- tab[, intersect(columns, names(tab)), drop = FALSE]
      widget <- DT::datatable(
        table_data, rownames = FALSE, selection = "single",
        class = "compact stripe hover cell-border", style = "bootstrap",
        options = list(scrollX = TRUE, pageLength = 10, ordering = TRUE, order = list())
      )
      numeric_columns <- names(table_data)[vapply(table_data, is.numeric, logical(1))]
      widget <- DT::formatRound(widget, columns = numeric_columns, digits = 2)
      DT::formatStyle(widget, columns = names(table_data), fontSize = "11px", padding = "4px")
    })

    selected_association <- reactive({
      run <- current()
      rows <- input$results_rows_selected
      tab <- visible_results()
      req(length(rows) == 1L, rows %in% seq_len(nrow(tab)))
      row <- tab[rows, , drop = FALSE]
      validate(need(!grepl(":", row$name, fixed = TRUE),
                    "Association Detail is available for main effects. Interaction estimates are shown in the results table."))
      validate(need(!row$model_variable %in% run$model$special,
                    "Group tests and ordered contrasts are summarized in the results table."))
      feature <- row$feature
      display_variable <- row$metadata
      variable <- row$model_variable
      ids <- rownames(run$model$metadata)
      validate(need(
        variable %in% names(run$model$metadata) &&
          feature %in% names(run$filtered) && feature %in% names(run$transformed) &&
          all(ids %in% rownames(run$filtered)) && all(ids %in% rownames(run$transformed)),
        "Sample-level values are unavailable for this association."
      ))
      # MaAsLin3 can represent non-detections as NA in the filtered output.
      filtered <- run$filtered[ids, feature]
      observations <- data.frame(
        predictor = run$model$metadata[[variable]],
        abundance = run$transformed[ids, feature],
        detected = !is.na(filtered) & filtered > 0
      )
      matches <- with(run$table, which(
        feature == row$feature & metadata == variable &
          (value == row$value | (is.na(value) & is.na(row$value)))
      ))
      list(rows = run$table[matches, , drop = FALSE], data = observations,
           feature = feature, variable = display_variable, contrast = row$value,
           reference = row$reference)
    })

    association_fit_label <- function(detail, model) {
      fit <- detail$rows[tolower(detail$rows$model) %in% model, , drop = FALSE]
      if (nrow(fit) != 1L || !is.finite(fit$coef)) return("Model estimate unavailable")
      abundance <- identical(model, "abundance")
      effect <- if (abundance) 2^fit$coef else exp(fit$coef)
      value <- fit[[paste0(metric(), "val_individual")]]
      value <- if (is.finite(value)) format(value, digits = 3) else "unavailable"
      warning <- if (!is.na(fit$error) && nzchar(fit$error)) paste0(" | ", fit$error) else ""
      sprintf("Adjusted %s: %s | Individual %s: %s%s",
              if (abundance) "fold change" else "odds ratio",
              format(effect, digits = 3), metric(), value, warning)
    }

    volcano_dimensions <- reactive({
      width <- input$summary_width
      height <- input$summary_height
      req(isTruthy(width), isTruthy(height), is.finite(width), is.finite(height),
          width >= 400, width <= 4000, height >= 400, height <= 4000)
      list(width = as.integer(width), height = as.integer(height))
    })

    detail_theme <- function() {
      req(isTruthy(input$summary_font), is.finite(input$summary_font))
      ggplot2::theme_minimal(base_size = input$summary_font) +
        plot_legend_theme() +
        plot_axis_label_theme(input$summary_font, 10) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                       panel.grid.major.x = ggplot2::element_blank(),
                       axis.title = ggplot2::element_text(face = "bold", colour = "#243746"))
    }

    output$association_detail <- renderUI({
      detail <- selected_association()
      heading <- paste(detail$feature, "—", detail$variable)
      if (!is.na(detail$contrast) && nzchar(detail$contrast) && is.factor(detail$data$predictor)) {
        reference <- if (nzchar(detail$reference)) detail$reference else levels(detail$data$predictor)[1]
        heading <- paste0(heading, " (", detail$contrast, " vs ", reference, ")")
      }
      div(
        style = "max-width: 100%; margin-top: 16px; padding: 16px; border: 1px solid #d9e2ec; border-radius: 8px;",
        h4("Association Detail"), h5(heading),
        div(
          style = "display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 300px), 1fr)); gap: 16px;",
          div(style = "min-width: 0;", h5("Abundance"), p(association_fit_label(detail, "abundance")),
              analysis_plot_loading(plotOutput(session$ns("detail_abundance"), height = "300px"),
                                        "abundance detail plot")),
          div(style = "min-width: 0;", h5("Prevalence"), p(association_fit_label(detail, "prevalence")),
              analysis_plot_loading(plotOutput(session$ns("detail_prevalence"), height = "300px"),
                                        "prevalence detail plot"))
        )
      )
    })

    output$detail_abundance <- renderPlot({
      detail <- selected_association()
      data <- detail$data[which(detail$data$detected), , drop = FALSE]
      validate(need(nrow(data) > 0L, "No detected samples."))
      plot <- ggplot2::ggplot(data, ggplot2::aes(predictor, abundance))
      if (is.factor(data$predictor)) {
        plot <- plot +
          ggplot2::geom_boxplot(ggplot2::aes(fill = predictor), width = 0.48, alpha = 0.6,
                                colour = "#264653", outlier.shape = NA, box.linewidth = 0.45, show.legend = FALSE) +
          ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42),
                              colour = "#264653", alpha = 0.55, size = 1.8) +
          ggplot2::scale_fill_viridis_d(begin = 0.25, end = 0.85) +
          ggplot2::scale_x_discrete(
            limits = function(values) levels(plot_order_factor(values, detail$variable, plot_order(), values)),
            labels = scales::label_wrap(16)
          )
      } else {
        plot <- plot + ggplot2::geom_point(colour = "#287a8b", alpha = 0.7, size = 2)
      }
      plot + ggplot2::labs(x = detail$variable, y = "Log-transformed relative abundance") +
        detail_theme()
    })

    output$detail_prevalence <- renderPlot({
      detail <- selected_association()
      data <- detail$data
      if (is.factor(data$predictor)) {
        grouped <- split(data$detected, data$predictor, drop = TRUE)
        summary <- data.frame(
          group = factor(names(grouped), levels = levels(data$predictor)),
          detected = vapply(grouped, sum, numeric(1)),
          total = lengths(grouped)
        )
        summary$fraction <- summary$detected / summary$total
        summary$label <- paste(summary$detected, summary$total, sep = " / ")
        plot <- ggplot2::ggplot(summary, ggplot2::aes(group, fraction)) +
          ggplot2::geom_col(ggplot2::aes(fill = group), width = 0.62,
                            alpha = 0.75, show.legend = FALSE) +
          ggplot2::geom_text(ggplot2::aes(label = label), vjust = -0.45, colour = "#243746",
                             fontface = "bold", size = input$summary_font / ggplot2::.pt) +
          ggplot2::scale_fill_viridis_d(begin = 0.25, end = 0.85) +
          ggplot2::scale_x_discrete(
            limits = function(values) levels(plot_order_factor(values, detail$variable, plot_order(), values)),
            labels = scales::label_wrap(16)
          ) +
          ggplot2::scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, 0.25),
                                      limits = c(0, 1.08)) +
          ggplot2::labs(x = detail$variable, y = "Samples with detection")
      } else {
        data$presence <- factor(data$detected, levels = c(FALSE, TRUE), labels = c("Not detected", "Detected"))
        plot <- ggplot2::ggplot(data, ggplot2::aes(presence, predictor)) +
          ggplot2::geom_boxplot(ggplot2::aes(fill = presence), width = 0.48, alpha = 0.55,
                                colour = "#264653", outlier.shape = NA, box.linewidth = 0.45, show.legend = FALSE) +
          ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42),
                              colour = "#264653", alpha = 0.55, size = 1.8) +
          ggplot2::scale_fill_manual(values = c("#a7b2bc", "#64b6ac")) +
          ggplot2::labs(x = "Detection status", y = detail$variable)
      }
      plot + detail_theme()
    })

    reactive({
      run <- current()
      cfg <- run$settings
      spec <- run$model
      req(nzchar(spec$reference), length(cfg$comparison_groups) >= 2L)
      tab <- run$table
      tab <- tab[tab$metadata %in% spec$primary, , drop = FALSE]
      req(nrow(tab))
      taxonomy <- run$taxonomy
      req(!is.null(taxonomy), nrow(taxonomy) == length(run$features))
      rownames(taxonomy) <- run$features
      rank <- if (cfg$rank == "__feature_level__") "ASV" else cfg$rank
      rows <- da_rows(tab$feature, tab$value, tab$coef - tab$null_hypothesis,
                      tab$pval_individual, tab$qval_individual, tolower(tab$model))
      rows$Joint <- tab$qval_joint
      da_result(cfg$ps, rank, cfg$primary, spec$reference, rownames(spec$metadata),
                taxonomy, rows, "Effect")
    })
  })
}
