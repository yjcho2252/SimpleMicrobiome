# A close (x) button for result cards. Bootstrap's .btn-close is not used because the Flatly
# theme draws its icon in white, which is invisible on a white card. .action-button makes it a
# Shiny action button.
heatmap_card_close_button <- function(id, label) {
  tags$button(
    id = id, type = "button", class = "app-card-close action-button",
    title = "Close", `aria-label` = label,
    icon("xmark")
  )
}

heatmap_bh_adjust <- function(p) {
  valid <- is.finite(p)
  p[!valid] <- NA_real_
  p[valid] <- stats::p.adjust(p[valid], method = "BH")
  p
}

heatmap_adjusted_pvalues <- function(plan) {
  values <- plan$values
  correlation_p <- function(x, y) {
    tryCatch(
      suppressWarnings(stats::cor.test(x, y, method = plan$method, exact = FALSE)$p.value),
      error = function(e) NA_real_
    )
  }
  if (identical(plan$type, "pairwise")) {
    q <- matrix(NA_real_, nrow(values), nrow(values), dimnames = rep(list(rownames(values)), 2L))
    pairs <- which(upper.tri(q), arr.ind = TRUE)
    p <- vapply(seq_len(nrow(pairs)), function(k) {
      correlation_p(values[pairs[k, 1L], ], values[pairs[k, 2L], ])
    }, numeric(1))
    q[pairs] <- heatmap_bh_adjust(p)
    q[lower.tri(q)] <- t(q)[lower.tri(q)]
    return(q)
  }
  if (identical(plan$type, "continuous")) {
    p <- apply(values, 1, correlation_p, y = plan$group)
    return(matrix(heatmap_bh_adjust(p), ncol = 1L, dimnames = list(rownames(values), plan$columns)))
  }
  p <- matrix(NA_real_, nrow(values), length(plan$columns),
              dimnames = list(rownames(values), plan$columns))
  for (j in seq_along(plan$groups)) {
    inside <- plan$groups[[j]]$inside
    outside <- plan$groups[[j]]$outside
    if (length(inside) < 2L || length(outside) < 2L) next
    p[, j] <- apply(values, 1, function(taxon) {
      tryCatch({
        if (plan$prevalence) {
          detected <- c(sum(taxon[inside] > 0, na.rm = TRUE), sum(taxon[outside] > 0, na.rm = TRUE))
          measured <- c(sum(is.finite(taxon[inside])), sum(is.finite(taxon[outside])))
          contingency <- cbind(detected, measured - detected)
          if (any(rowSums(contingency) == 0) || any(colSums(contingency) == 0)) return(NA_real_)
          stats::fisher.test(contingency)$p.value
        } else {
          stats::wilcox.test(taxon[inside], taxon[outside], exact = FALSE)$p.value
        }
      }, error = function(e) NA_real_)
    })
  }
  heatmap_bh_adjust(p)
}

heatmap_metadata_variable <- function(group) {
  if (is.numeric(group)) {
    group[!is.finite(group)] <- NA_real_
    if (length(unique(group[!is.na(group)])) <= 5L) return(factor(group))
    return(group)
  }
  level_order <- if (is.factor(group)) levels(group) else NULL
  group <- as.character(group)
  group[!is.na(group) & !nzchar(trimws(group))] <- NA_character_
  if (is.null(level_order)) factor(group) else droplevels(factor(group, levels = level_order))
}

# Explain missing results from the original observations without rerunning a test.
heatmap_test_reason <- function(values, group = NULL, prevalence = FALSE) {
  keep <- is.finite(values)
  if (!is.null(group)) {
    keep <- keep & !is.na(group)
    if (sum(keep) < 3L) return(sprintf("Valid observations: %d. At least 3 are required.", sum(keep)))
    if (length(unique(group[keep])) < 2L) return("The metadata variable has fewer than two distinct values.")
  }
  values <- values[keep]
  if (prevalence) {
    if (!any(values > 0)) return("The taxon was not detected in any sample.")
    if (all(values > 0)) return("The taxon was detected in every sample.")
  }
  if (length(unique(values)) < 2L) return("All observed values are identical.")
  "The test did not return a finite p-value."
}

heatmap_cell_test_reason <- function(plan, taxon, column) {
  values <- plan$values[taxon, ]
  if (identical(plan$type, "continuous")) return(heatmap_test_reason(values, plan$group))
  groups <- plan$groups[[match(column, plan$columns)]]
  a <- values[groups$inside]
  b <- values[groups$outside]
  if (min(length(a), length(b)) < 2L) {
    return(sprintf("Sample counts: %d vs %d. Each side needs at least 2 samples.", length(a), length(b)))
  }
  if (!any(is.finite(a)) || !any(is.finite(b))) return("One side has no valid observations.")
  heatmap_test_reason(c(a, b), prevalence = plan$prevalence)
}

heatmap_metadata_test <- function(taxon, group, prevalence, correlation_method) {
  keep <- is.finite(taxon) & !is.na(group)
  taxon <- taxon[keep]
  group <- group[keep]
  n <- length(taxon)
  level_count <- length(unique(group))
  result <- list(p = NA_real_, n = n, method = "Unavailable", effect = NA_real_, unit_effect = NA_real_)
  if (n < 3L || level_count < 2L || length(unique(taxon)) < 2L) return(result)

  if (is.factor(group)) {
    binary_variable <- nlevels(group) == 2L
    group <- droplevels(group)
    if (prevalence) {
      counts <- table(group, taxon)
      result$method <- "Fisher's exact test"
      result$p <- tryCatch(stats::fisher.test(counts)$p.value, error = function(e) NA_real_)
      if (!is.finite(result$p) && level_count > 2L) {
        result$method <- "Fisher test (Monte Carlo, 100,000 replicates)"
        result$p <- tryCatch(
          withr::with_seed(42L, stats::fisher.test(counts, simulate.p.value = TRUE, B = 100000L)$p.value),
          error = function(e) NA_real_
        )
      }
      if (binary_variable) {
        # Add a half-count to every cell when a zero would yield infinite odds.
        if (any(counts == 0L)) counts <- counts + 0.5
        log_odds <- log(counts[, 2L]) - log(counts[, 1L])
        result$effect <- unname(diff(log_odds))
      }
    } else if (level_count == 2L) {
      result$method <- "Wilcoxon rank-sum test"
      test <- stats::wilcox.test(taxon ~ group, exact = FALSE)
      result$p <- test$p.value
      if (binary_variable) {
        # Wilcoxon W uses the first level. Orient the effect as second minus first.
        result$effect <- 1 - 2 * unname(test$statistic) / prod(table(group))
      }
    } else {
      result$method <- "Kruskal-Wallis test"
      result$p <- stats::kruskal.test(taxon, group)$p.value
    }
  } else if (prevalence) {
    result$method <- "Logistic regression likelihood-ratio test"
    # Use the coefficient per standard deviation for color and retain the original-unit estimate.
    spread <- stats::sd(group)
    if (!is.finite(spread) || spread <= 0) return(result)
    fit <- suppressWarnings(stats::glm.fit(cbind(1, (group - mean(group)) / spread), taxon,
                                           family = stats::binomial()))
    if (isTRUE(fit$converged) && is.finite(fit$deviance) && fit$rank == 2L) {
      result$p <- stats::pchisq(max(0, fit$null.deviance - fit$deviance), df = 1L, lower.tail = FALSE)
      absent <- group[taxon == 0]
      present <- group[taxon == 1]
      if (min(absent) < max(present) && min(present) < max(absent)) {
        result$effect <- fit$coefficients[2L]
        result$unit_effect <- result$effect / spread
      }
    } else {
      result$reason <- "Logistic regression did not produce a valid converged fit."
    }
  } else {
    result$method <- paste(tools::toTitleCase(correlation_method), "correlation test")
    test <- stats::cor.test(taxon, group, method = correlation_method, exact = FALSE)
    result$p <- test$p.value
    result$effect <- unname(test$estimate)
  }
  result
}

heatmap_metadata_results <- function(values, metadata, prevalence, correlation_method) {
  groups <- lapply(metadata, heatmap_metadata_variable)
  tests <- lapply(groups, function(group) {
    lapply(seq_len(nrow(values)), function(i) {
      tryCatch(
        heatmap_metadata_test(values[i, ], group, prevalence, correlation_method),
        error = function(e) {
          list(p = NA_real_, n = sum(is.finite(values[i, ]) & !is.na(group)), method = "Unavailable",
               effect = NA_real_, unit_effect = NA_real_, reason = "The statistical test could not be completed.")
        }
      )
    })
  })
  test_matrix <- function(field) {
    matrix(
      unlist(lapply(tests, function(column) vapply(column, `[[`, numeric(1), field)), use.names = FALSE),
      nrow(values), dimnames = list(rownames(values), names(groups))
    )
  }
  list(tests = tests, groups = groups, q = heatmap_bh_adjust(test_matrix("p")),
       effects = test_matrix("effect"), values = values)
}

heatmap_log_color_scale <- function(values, palette) {
  zero_color <- "#F3E6D3"
  positive <- values[is.finite(values) & values > 0]
  if (!length(positive)) {
    return(list(cell_colors = circlize::colorRamp2(c(0, 1), rep(zero_color, 2L)),
                legend_colors = NULL, ticks = list(), zero_color = zero_color))
  }

  log_range <- range(log10(100 * positive))
  limits <- c(floor(log_range[1L]), ceiling(log_range[2L]))
  if (diff(limits) == 0) limits[1L] <- limits[1L] - 1
  legend_colors <- circlize::colorRamp2(seq(limits[1L], limits[2L], length.out = length(palette)), palette)
  at <- unique(c(seq(limits[1L], limits[2L], by = ceiling(diff(limits) / 5)), limits[2L]))
  cell_colors <- function(x) {
    fill <- rep(NA_character_, length(x))
    fill[which(x == 0)] <- zero_color
    present <- which(is.finite(x) & x > 0)
    fill[present] <- legend_colors(log10(100 * x[present]))
    fill
  }
  # ComplexHeatmap uses these breaks to initialize its mapping on the original scale.
  attr(cell_colors, "breaks") <- c(0, max(positive))
  list(cell_colors = cell_colors, legend_colors = legend_colors,
       ticks = list(at = at, labels = paste0(trimws(formatC(10 ^ at, digits = 3, format = "g")), "%")),
       zero_color = zero_color)
}

## UI
mod_heatmap_ui <- function(id, shotgun = FALSE, functional = FALSE) {
  ns <- NS(id)
  words <- if (functional) functional_words else identity
  tagList(
    # Shotgun pages contain two heatmaps that share this script.
    singleton(tags$script(src = "heatmap-loading.js", defer = NA)),
    tags$style(HTML("
      .heatmap-plot-stage { position: relative; max-width: 100%; min-width: 0; overflow-x: auto; }
      .heatmap-plot-stage[data-heatmap-loading=true] > .shiny-plot-output:empty {
        min-height: var(--plot-area-height, 700px);
      }
      /* Keep wait messages inside the heatmap's computed plot area (see register_plot_area_size()). */
      .heatmap-plot-stage .heatmap-wait-overlay {
        right: auto;
        bottom: auto;
        width: min(var(--plot-area-width, 100%), 100%);
        height: min(var(--plot-area-height, 100%), 100%);
      }
      .heatmap-wait-overlay {
        position: absolute;
        inset: 0;
        display: flex;
        align-items: center;
        justify-content: center;
        pointer-events: none;
        z-index: 1;
      }
      .heatmap-plot-stage[data-heatmap-loading=false] .heatmap-drawing-overlay,
      .heatmap-plot-stage:has(> .shiny-output-error) .heatmap-wait-overlay,
      .heatmap-plot-stage:has(> .shiny-plot-output img[src]) .heatmap-drawing-overlay {
        display: none;
      }
      .heatmap-comparison-stage { --taxa-plot-loading-height: 7rem; }
      .heatmap-comparison-stage > .taxa-plot-loading { align-items: flex-start; }
      .heatmap-comparison-stage:not(:has(.shiny-output-error, .shiny-plot-output img[src])) > .taxa-plot-loading,
      .heatmap-comparison-stage:has(.shiny-plot-output.recalculating:not(.shiny-output-error)) > .taxa-plot-loading {
        display: flex;
      }
    ")),
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("table-cells"), if (functional) "Functional Association Heatmap" else "Association Heatmap"),
        hr(),
        selectInput(
          ns("group_var"),
          "Primary Variable",
          choices = character(0),
          selected = NULL
        ),
        conditionalPanel("input.group_var === output.all_group_value", ns = ns,
          selectizeInput(ns("metadata_variables"), "Metadata Variables", choices = NULL, multiple = TRUE,
                         options = list(plugins = list("remove_button"), placeholder = "Select metadata variables"))
        ),
        conditionalPanel(
          "input.group_var !== output.all_group_value", ns = ns,
          selectInput(ns("secondary_var"), "Secondary Variable", choices = "None"),
          selectInput(ns("column_view"), "Column View", choices = c(
            "Group Summary" = "group", "Individual Samples" = "samples"
          )),
          conditionalPanel("input.column_view === 'samples'", ns = ns,
            selectInput(ns("group_display"), "Group Display",
                        choices = c("Facets" = "facets", "Group Color Bars" = "color_bars"))
          ),
          conditionalPanel("input.column_view !== 'samples'", ns = ns, selectInput(
            ns("group_type"),
            "Group Type",
            choices = c("Auto" = "auto", "Continuous" = "continuous", "Categorical" = "categorical"),
            selected = "auto"
          ))
        ),
        hr(),
        h4(icon("sliders"), "Module Settings"),
        if (!functional) selectInput(
          ns("tax_level"),
          words("Taxonomic Level"),
          choices = if (!shotgun) c("Genus", "Species", "Strain"),
          selected = if (!shotgun) "Genus"
        ),
        selectInput(
          ns("association_mode"),
          "Association Mode",
          choices = c("Abundance-based" = "abundance", "Prevalence-based (binary)" = "prevalence"),
          selected = "abundance"
        ),
        selectInput(
          ns("transform_method"),
          "Data Transform",
          choices = c("Relative abundance (TSS)" = "tss", "Centered log-ratio (CLR)" = "clr"),
          selected = "clr"
        ),
        conditionalPanel("input.group_var !== output.all_group_value", ns = ns, selectInput(
          ns("value_scale"),
          "Heatmap Value Scale",
          choices = words(c("Raw" = "raw", "Z-score (by taxa)" = "zscore")),
          selected = "raw"
        )),
        tags$details(
          tags$summary("Advanced Options"),
          conditionalPanel(
            "input.group_var !== output.all_group_value && input.column_view !== 'samples'", ns = ns,
            selectInput(
              ns("corr_method"),
              "Correlation Method",
              choices = c("Pearson" = "pearson", "Spearman" = "spearman"),
              selected = "pearson"
            )
          ),
          conditionalPanel(
            "input.group_var === output.all_group_value && input.association_mode === 'abundance'", ns = ns,
            selectInput(ns("metadata_corr_method"), "Correlation Method",
                        choices = c("Spearman" = "spearman", "Pearson" = "pearson"))
          ),
          numericInput(
            ns("prevalence_filter_pct"),
            "Prevalence Filter (%)",
            value = 10,
            min = 0,
            max = 100,
            step = 1
          ),
          numericInput(
            ns("max_taxa"),
            words("Max Taxa"),
            value = 30,
            min = 10,
            max = 300,
            step = 5
          ),
          selectizeInput(
            ns("selected_taxa"),
            words("Selected Taxa (Optional)"),
            choices = NULL,
            selected = NULL,
            multiple = TRUE,
            options = list(placeholder = words("If selected, only these taxa are shown"))
          ),
          conditionalPanel(
            "input.group_var === output.all_group_value || input.column_view !== 'samples' || !input.taxa_on_x_axis", ns = ns,
            checkboxInput(ns("show_row_dendrogram"), "Row Clustering", value = TRUE)
          ),
          conditionalPanel(
            "input.group_var !== output.all_group_value && input.column_view === 'samples'", ns = ns,
            checkboxInput(ns("cluster_sample_columns"), "Cluster Samples Within Groups", value = FALSE)
          ),
          conditionalPanel(
            "input.group_var === output.all_group_value || input.column_view !== 'samples' || input.taxa_on_x_axis", ns = ns,
            checkboxInput(ns("show_col_dendrogram"), "Column Clustering", value = TRUE)
          ),
          conditionalPanel(
            "input.group_var === output.all_group_value || input.column_view !== 'samples'", ns = ns,
            conditionalPanel("input.group_var === output.all_group_value", ns = ns,
              checkboxInput(ns("metadata_significance_marks"), "Significance Marks (*)", value = TRUE)
            ),
            conditionalPanel("input.group_var !== output.all_group_value", ns = ns,
              checkboxInput(ns("show_significance_marks"), "Significance Marks (*)", value = TRUE)
            ),
            checkboxInput(ns("apply_sig_filter"), "Mask Non-Significant Cells (FDR)", value = FALSE),
            numericInput(ns("q_cutoff"), "FDR Cutoff (q)", value = 0.05, min = 0.0001, max = 1, step = 0.01)
          )
        ),
        hr(),
        h4(icon("sliders"), "Display Options"),
        automatic_plot_size_inputs(
          ns,
          numericInput(ns("plot_width"), "Plot Width (px)", value = 900, min = 400, max = 2400, step = 50),
          numericInput(ns("plot_height"), "Plot Height (px)", value = 700, min = 300, max = 2400, step = 50)
        ),
        display_options_grid(
          numericInput(ns("base_size"), "Base Font Size", value = 10, min = 6, max = 30, step = 1),
          selectInput(ns("x_label_angle"), "X label angle",
                      choices = plot_x_label_angle_choices, selected = "0")
        ),
        conditionalPanel("input.group_var === output.all_group_value", ns = ns,
          selectInput(ns("metadata_cell_color"), "Cell Color", choices = c(
            "Effect direction and size" = "effect", "FDR-adjusted significance" = "fdr"
          ))
        ),
        conditionalPanel(
          "output.palette_mode === 'diverging'", ns = ns,
          selectInput(ns("color_palette"), "Color Palette", diverging_plot_palettes, selected = "blue_red")
        ),
        conditionalPanel(
          "output.palette_mode === 'sequential'", ns = ns,
          selectInput(ns("sequential_color_palette"), "Color Palette", sequential_plot_palettes, selected = "blues")
        ),
        display_options_end(
          display_options_grid(
            checkboxInput(ns("show_cell_values"), "Cell Values", value = FALSE),
            checkboxInput(ns("taxa_on_x_axis"), "Swap XY Axes", value = FALSE),
            columns = "minmax(0, 1fr) minmax(0, 1.25fr)"
          )
        ),
        h5(icon("download"), "Download"),
        tags$div(
          style = "display: flex; gap: 4px; align-items: center; flex-wrap: nowrap;",
          downloadButton(
            ns("download_heatmap_png"),
            "Plot (PNG)",
            class = "app-download-pair"
          ),
          downloadButton(
            ns("download_corr_tsv"),
            "Matrix (TSV)",
            class = "app-download-pair"
          )
        ),
        tags$script(HTML(
          "Shiny.addCustomMessageHandler('toggle-input-disabled', function(msg) {
             var el = document.getElementById(msg.id);
             if (!el) return;
             el.disabled = !!msg.disabled;
             if (el.selectize) {
               if (msg.disabled) {
                 el.selectize.disable();
               } else {
                 el.selectize.enable();
               }
             }
           });"
        ))
      ),
      mainPanel(
        width = 10,
        h4(if (functional) "Functional Association Heatmap" else if (shotgun) "Shotgun Association Heatmap" else "Association Heatmap"),
        if (shotgun) uiOutput(ns("shotgun_info")),
        automatic_analysis_view(ns,
          div(
            id = ns("corr_heatmap_stage"),
            class = "heatmap-plot-stage",
            `data-plot-area` = NA,
            `data-heatmap-viewport` = ns("heatmap_viewport"),
            `data-heatmap-loading` = "true",
            with_plot_loading_message(
              plotOutput(ns("corr_heatmap_plot"), height = "auto",
                         click = clickOpts(ns("heatmap_cell"), clip = FALSE)),
              "heatmap"
            ),
            conditionalPanel(
              "input.group_var !== output.all_group_value && input.column_view !== 'samples' && (input.show_significance_marks || input.apply_sig_filter) && (output.heatmap_test_state === 'off' || output.heatmap_test_state === 'waiting')",
              ns = ns,
              plot_status_ui("Calculating significance tests...", "loading", class = "heatmap-wait-overlay")
            ),
            conditionalPanel(
              "input.group_var === output.all_group_value || input.column_view === 'samples' || !(input.show_significance_marks || input.apply_sig_filter) || (output.heatmap_test_state !== 'off' && output.heatmap_test_state !== 'waiting')",
              ns = ns,
              plot_status_ui("Preparing the heatmap. Please wait...", "loading",
                             class = "heatmap-wait-overlay heatmap-drawing-overlay")
            )
          ),
          uiOutput(ns("taxon_comparison")),
          uiOutput(ns("metadata_cell_detail")),
          plot_legend_output(ns, "heatmap_legend_box", c("corr_heatmap_plot")),
          uiOutput(ns("heatmap_status_separator")),
          h5(icon("circle-info"), "Heatmap Status"),
          uiOutput(ns("heatmap_status_box"))
        )
      )
    )
  )
}

## Server
mod_heatmap_server <- function(id, ps_obj, meta_vars = NULL, plot_order = function() NULL, active = function() TRUE,
                               comparison_input = NULL, shotgun = FALSE, functional = FALSE) {
  moduleServer(id, function(input, output, session) {
    if (shotgun) {
      # Metadata stays separate so that a new rank keeps the selected variables.
      source <- ps_obj
      ps_obj <- shotgun_model_samples(source)
      model_data <- if (functional) functional_model_input(source, output, drop_empty = TRUE, note = clr_zero_note) else
        shotgun_model_input(source, input, output, session, "tax_level", drop_empty = TRUE,
                            note = paste("Classified taxa only.", clr_zero_note))
    } else {
      model_data <- ps_obj
    }
    words <- if (functional) functional_words else identity
    # Functional tables have one level at a time, chosen in Preprocessing.
    feature_level <- reactive(if (functional) functional_table_name(source$prep$data(), source$profile()) else input$tax_level)
    supported_taxonomic_ranks <- c("Genus", "Species", "Strain")
    tss_value_scales <- c("Square Root (Hellinger)" = "hellinger", "Log TSS (Log10(% + 1))" = "log_tss")
    tss_display_scales <- c(tss_value_scales, "Log color scale (%)" = "log_color")

    if (!shotgun) observeEvent(ps_obj(), {
      ps <- ps_obj()
      available_ranks <- tryCatch(phyloseq::rank_names(ps), error = function(e) character(0))
      rank_choices <- intersect(supported_taxonomic_ranks, available_ranks)
      current_rank <- isolate(input$tax_level)
      selected_rank <- if (!is.null(current_rank) && current_rank %in% rank_choices) {
        current_rank
      } else {
        head(rank_choices, 1L)
      }
      updateSelectInput(session, "tax_level", choices = rank_choices, selected = selected_rank)
    }, ignoreInit = FALSE)

    analysis_target <- reactive("taxa_group")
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

    observe({
      disable_prevalence_irrelevant <- identical(input$association_mode, "prevalence")
      session$sendCustomMessage(
        "toggle-input-disabled",
        list(id = session$ns("transform_method"), disabled = disable_prevalence_irrelevant)
      )
      session$sendCustomMessage(
        "toggle-input-disabled",
        list(id = session$ns("corr_method"), disabled = disable_prevalence_irrelevant)
      )
      session$sendCustomMessage(
        "toggle-input-disabled",
        list(id = session$ns("value_scale"), disabled = disable_prevalence_irrelevant)
      )
    })

    sanitize_taxa_names <- function(ps_data, rank_name) {
      tt <- phyloseq::tax_table(ps_data, errorIfNULL = FALSE)
      if (is.null(tt) || !rank_name %in% colnames(tt)) {
        return(ps_data)
      }
      tax_df <- as.data.frame(tt, stringsAsFactors = FALSE)
      rank_values <- as.character(tax_df[[rank_name]])
      rank_norm <- tolower(trimws(rank_values))
      rank_norm <- gsub("^[a-z]__", "", rank_norm)
      idx_placeholder <- !is.na(rank_norm) & grepl("(uncultured|unassigned)", rank_norm)

      if (any(idx_placeholder)) {
        tax_ranks <- phyloseq::rank_names(ps_data)
        rank_pos <- match(rank_name, tax_ranks)
        parent_candidates <- character(0)
        if (!is.na(rank_pos) && rank_pos > 1) {
          parent_candidates <- rev(tax_ranks[seq_len(rank_pos - 1)])
          parent_candidates <- parent_candidates[parent_candidates %in% colnames(tax_df)]
        }
        parent_val <- rep("UnclassifiedParent", nrow(tax_df))
        if (length(parent_candidates) > 0) {
          for (parent_rank in parent_candidates) {
            candidate_val <- as.character(tax_df[[parent_rank]])
            candidate_norm <- tolower(trimws(candidate_val))
            candidate_norm <- gsub("^[a-z]__", "", candidate_norm)
            candidate_is_placeholder <- is.na(candidate_norm) | !nzchar(candidate_norm) | grepl("(uncultured|unassigned)", candidate_norm)
            use_idx <- idx_placeholder & parent_val == "UnclassifiedParent" & !candidate_is_placeholder
            parent_val[use_idx] <- candidate_val[use_idx]
          }
        }
        rank_values[idx_placeholder] <- parent_val[idx_placeholder]
      }

      missing_idx <- is.na(rank_values) | !nzchar(rank_values)
      rank_values[missing_idx] <- phyloseq::taxa_names(ps_data)[missing_idx]
      phyloseq::taxa_names(ps_data) <- make.unique(rank_values)
      ps_data
    }

    metadata_df <- reactive({
      req(ps_obj())
      sd <- phyloseq::sample_data(ps_obj(), errorIfNULL = FALSE)
      if (is.null(sd)) {
        return(data.frame())
      }
      as(sd, "data.frame")
    })

    secondary_var_resolved <- reactive({
      if (all_metadata_view() || is.null(input$secondary_var) || identical(input$secondary_var, "None")) return(NULL)
      columns <- colnames(metadata_df())
      primary <- resolve_meta_colname(input$group_var, columns)
      secondary <- resolve_meta_colname(input$secondary_var, columns)
      if (secondary %in% setdiff(columns, primary)) secondary
    })

    group_columns <- reactive(setdiff(colnames(metadata_df()), "SampleID"))
    all_group_label <- "All Metadata Variables"
    all_group_value <- reactive(tail(make.unique(c(group_columns(), "__all_metadata_variables__")), 1L))
    all_metadata_view <- reactive(identical(input$group_var, all_group_value()))
    output$all_group_value <- renderText(all_group_value())
    outputOptions(output, "all_group_value", suspendWhenHidden = FALSE)
    metadata_choices <- reactiveVal(character())

    observeEvent(group_columns(), {
      columns <- group_columns()
      previous <- metadata_choices()
      if (!identical(columns, previous)) {
        selected_variables <- if (!length(previous) || setequal(input$metadata_variables, previous)) {
          columns
        } else {
          intersect(columns, input$metadata_variables)
        }
        updateSelectizeInput(session, "metadata_variables", choices = columns, selected = selected_variables)
        metadata_choices(columns)
      }
      choices <- if (length(columns)) c(columns, stats::setNames(all_group_value(), all_group_label)) else columns
      current <- isolate(input$group_var)
      selected <- if (isTruthy(current) && current %in% choices) current else head(columns, 1L)
      updateSelectInput(session, "group_var", choices = choices, selected = selected)
    })

    observeEvent(all_metadata_view(), {
      if (all_metadata_view()) updateSelectInput(session, "column_view", selected = "group")
    })

    observeEvent(list(group_columns(), input$group_var), {
      if (all_metadata_view()) return()
      columns <- group_columns()
      primary <- resolve_meta_colname(input$group_var, columns)
      valid_primary <- isTruthy(primary) && primary %in% columns

      secondary_choices <- if (valid_primary) setdiff(columns, primary) else columns
      current_secondary <- isolate(input$secondary_var)
      selected_secondary <- if (isTruthy(current_secondary) &&
                                  current_secondary %in% secondary_choices) current_secondary else "None"
      updateSelectInput(session, "secondary_var",
                        choices = c("None" = "None", secondary_choices), selected = selected_secondary)
    })

    heatmap_opened <- reactiveVal(FALSE)
    observeEvent(active(), {
      if (isTRUE(active())) heatmap_opened(TRUE)
    })

    heatmap_aggregate_taxa <- function(ps_data, rank) {
      validate(
        need(phyloseq::ntaxa(ps_data) >= 1, "No taxa available.")
      )
      if (!identical(rank, "ASV")) {
        tt <- phyloseq::tax_table(ps_data, errorIfNULL = FALSE)
        validate(
          need(!is.null(tt), "Taxonomy table is required for taxonomic aggregation.")
        )
        tax_cols <- colnames(tt)
        validate(
          need(rank %in% tax_cols, paste0("Taxonomic rank '", rank, "' is not available."))
        )
        ps_data <- phyloseq::tax_glom(ps_data, taxrank = rank, NArm = FALSE)
        ps_data <- sanitize_taxa_names(ps_data, rank)
      }
      ps_data
    }

    aggregation_helpers <- list(heatmap_aggregate_taxa = heatmap_aggregate_taxa, sanitize_taxa_names = sanitize_taxa_names)

    heatmap_matrices <- automatic_analysis("Association Heatmap / Taxonomic aggregation", active, function() {
      list(ps = req(if (!is.null(ps_obj())) model_data()), fractions = shotgun, rank = req(feature_level()),
           prevalence = as.numeric(input$prevalence_filter_pct), max_taxa = as.integer(input$max_taxa))
    }, function(request) {
      ps_data <- if (request$fractions) request$ps else heatmap_aggregate_taxa(request$ps, request$rank)
      otu_mat <- as(phyloseq::otu_table(ps_data), "matrix")
      if (!phyloseq::taxa_are_rows(phyloseq::otu_table(ps_data))) {
        otu_mat <- t(otu_mat)
      }
      sample_totals <- colSums(otu_mat, na.rm = TRUE)
      # Fractions keep their denominator. The CLR reference covers the whole rank.
      if (request$fractions) sample_totals[] <- 1
      clr <- if (request$fractions) compositional_clr(otu_mat)

      prevalence_cutoff <- request$prevalence
      if (length(prevalence_cutoff) != 1L || !is.finite(prevalence_cutoff)) prevalence_cutoff <- 10
      prevalence_cutoff <- max(0, min(100, prevalence_cutoff))
      prevalence <- rowMeans(otu_mat > 0, na.rm = TRUE) * 100
      keep_prev <- prevalence >= prevalence_cutoff & (!request$fractions | prevalence > 0)
      otu_mat <- otu_mat[keep_prev, , drop = FALSE]

      max_taxa <- request$max_taxa
      if (length(max_taxa) != 1L || is.na(max_taxa) || max_taxa < 3L) max_taxa <- 30
      if (nrow(otu_mat) > max_taxa) {
        otu_mat <- otu_mat[order(rowSums(otu_mat, na.rm = TRUE), decreasing = TRUE)[seq_len(max_taxa)], , drop = FALSE]
      }
      list(filtered = otu_mat, sample_totals = sample_totals, clr = clr[rownames(otu_mat), , drop = FALSE])
    }, helpers = aggregation_helpers)

    taxa_choices_preview <- reactive(rownames(heatmap_matrices()$filtered))

    observe({
      taxa_choices <- taxa_choices_preview()
      current_selected <- isolate(input$selected_taxa)
      selected_keep <- if (length(current_selected) > 0) intersect(current_selected, taxa_choices) else character(0)
      updateSelectizeInput(session, "selected_taxa", choices = taxa_choices, selected = selected_keep, server = TRUE)
    })


    group_bars <- reactive(identical(input$group_display, "color_bars"))
    observeEvent(list(group_bars(), secondary_var_resolved()), {
      updateCheckboxInput(session, "cluster_sample_columns",
        label = if (!group_bars()) "Cluster Samples Within Groups" else
          if (is.null(secondary_var_resolved())) "Cluster All Samples" else "Cluster Samples Within Primary Groups")
    })
    sample_bar_description <- function(payload) {
      variables <- c(payload$run_settings$group_var, payload$column_group)
      paste("Group colors show", paste0(paste(variables, collapse = " and "), "."),
            if (!isTRUE(input$cluster_sample_columns)) "Samples are ordered by group." else
              if (is.null(payload$column_group)) "Samples are clustered across all groups." else
                "Samples are clustered separately within each primary group.")
    }
    samples_view <- reactive(!all_metadata_view() && identical(input$column_view, "samples"))

    current_analysis_settings <- reactive({
      all_metadata <- all_metadata_view()
      list(
        target = analysis_target(),
        samples = samples_view(),
        all_metadata = all_metadata,
        group_var = input$group_var,
        metadata_variables = if (all_metadata) intersect(group_columns(), input$metadata_variables) else NULL,
        secondary_var = secondary_var_resolved(),
        group_type = if (!samples_view() && !all_metadata) input$group_type else NULL,
        tax_level = feature_level(),
        transform_method = input$transform_method,
        association_mode = input$association_mode,
        corr_method = if (all_metadata) {
          if (identical(input$metadata_corr_method, "pearson")) "pearson" else "spearman"
        } else if (!samples_view()) {
          input$corr_method
        } else {
          NULL
        },
        value_scale = if (all_metadata || input$value_scale %in% tss_display_scales) "raw" else input$value_scale,
        prevalence_filter_pct = as.numeric(input$prevalence_filter_pct),
        max_taxa = as.integer(input$max_taxa)
      )
    })

    analysis_inputs <- reactive({
      ps <- if (!is.null(ps_obj())) model_data()
      validate(need(!is.null(ps), "Load and preprocess data to view the heatmap."))
      settings <- current_analysis_settings()
      if (settings$all_metadata) {
        validate(need(length(settings$metadata_variables) > 0L, "Select at least one metadata variable."))
      }
      validate(need(
        all(vapply(list(feature_level(), input$transform_method, input$association_mode), isTruthy, logical(1))) &&
          (settings$all_metadata || (isTruthy(input$value_scale) && (settings$samples || isTruthy(input$corr_method)))),
        "Choose the required heatmap settings."
      ))
      list(functional = functional, n_samples = phyloseq::nsamples(ps), n_taxa = phyloseq::ntaxa(ps),
           config = settings, matrices = heatmap_matrices(),
           metadata = metadata_df())
    })

    corr_payload <- automatic_analysis("Association Heatmap", active, analysis_inputs, function(request) {
      config <- request$config
      words <- if (request$functional) functional_words else identity
      by_sample <- config$samples
      all_metadata <- config$all_metadata
      minimum <- if (by_sample) 1L else 3L
      validate(
        need(request$n_samples >= minimum, if (by_sample) "At least one sample is required." else "At least 3 samples are required."),
        need(request$n_taxa >= if (all_metadata) 1L else minimum,
             if (by_sample || all_metadata) words("At least one taxon is required.") else words("At least 3 taxa are required."))
      )

      otu_mat <- request$matrices$filtered
      column_panels <- NULL
      column_group <- NULL
      if (by_sample) {
        meta <- request$metadata
        primary <- resolve_meta_colname(config$group_var, names(meta))
        validate(need(isTruthy(primary) && primary %in% names(meta), "Select a primary grouping variable."))
        ids <- colnames(otu_mat)
        metadata_rows <- match(ids, rownames(meta))
        group_values <- function(column) {
          values <- as.character(meta[[column]][metadata_rows])
          values[is.na(values) | !nzchar(values)] <- "(Missing)"
          values
        }
        primary_values <- group_values(primary)
        column_group <- config$secondary_var
        secondary <- if (isTruthy(column_group) && column_group %in% names(meta) && column_group != primary) {
          group_values(column_group)
        } else {
          column_group <- NULL
          rep("", length(ids))
        }
        column_panels <- data.frame(
          primary = primary_values, secondary = secondary, sample = ids,
          row.names = ids, stringsAsFactors = FALSE
        )
      }

      validate(
        need(nrow(otu_mat) >= if (all_metadata) 1L else minimum, words("Too few taxa remain after prevalence filtering."))
      )

      transformed <- if (identical(config$transform_method, "clr") && !is.null(request$matrices$clr)) {
        request$matrices$clr
      } else if (identical(config$transform_method, "clr")) {
        log_mat <- log(otu_mat + 1)
        sweep(log_mat, 2, colMeans(log_mat, na.rm = TRUE), "-")
      } else {
        col_totals <- request$matrices$sample_totals
        col_totals[col_totals <= 0 | is.na(col_totals)] <- 1
        sweep(otu_mat, 2, col_totals, "/")
      }

      analysis_mat <- if (identical(config$association_mode, "prevalence")) {
        (otu_mat > 0) * 1
      } else {
        transformed
      }

      if (!by_sample && !all_metadata) {
        taxa_var <- apply(analysis_mat, 1, stats::var, na.rm = TRUE)
        keep_var <- is.finite(taxa_var) & taxa_var > 0
        analysis_mat <- analysis_mat[keep_var, , drop = FALSE]
        validate(need(nrow(analysis_mat) >= 3, words("Too few taxa remain after variance filtering.")))
      }

      meta_df <- request$metadata
      sample_ids <- colnames(analysis_mat)
      if (nrow(meta_df) > 0) {
        meta_df <- meta_df[sample_ids, , drop = FALSE]
      }

      sig_note <- "Not computed."
      test_plan <- NULL
      metadata_results <- NULL

      if (by_sample) {
        assoc_mat <- analysis_mat
        assoc_type <- if (identical(config$association_mode, "prevalence")) "Sample-level detection" else
          "Sample-level abundance"
      } else if (all_metadata) {
        metadata_results <- heatmap_metadata_results(
          analysis_mat, meta_df[config$metadata_variables], identical(config$association_mode, "prevalence"),
          config$corr_method
        )
        assoc_mat <- -log10(pmax(metadata_results$q, .Machine$double.xmin))
        assoc_type <- words("Taxa vs metadata variable tests")
        sig_note <- paste("Each variable is tested separately. Benjamini-Hochberg correction covers all valid",
                          words("tests across the selected variables and taxa in the analysis, including taxa hidden by the display selection."))
      } else if (identical(config$target, "taxa_taxa")) {
        corr_method_eff <- if (identical(config$association_mode, "prevalence")) "pearson" else config$corr_method
        assoc_mat <- stats::cor(t(analysis_mat), method = corr_method_eff, use = "pairwise.complete.obs")
        assoc_type <- if (identical(config$association_mode, "prevalence")) {
          words("Taxa vs Taxa prevalence association (phi)")
        } else {
          words("Taxa vs Taxa correlation")
        }
        sig_note <- if (identical(config$association_mode, "prevalence")) {
          "P-values come from pairwise phi (binary Pearson) tests."
        } else {
          "P-values come from pairwise correlation tests."
        }

        test_plan <- list(type = "pairwise", method = corr_method_eff)
      } else {
        validate(need(isTruthy(config$group_var), "Select a primary grouping variable."))
        validate(
          need(config$group_var %in% colnames(meta_df), "Selected group variable is not available in metadata.")
        )
        current_secondary_var <- config$secondary_var
        effective_group_var <- if (!is.null(current_secondary_var)) current_secondary_var else config$group_var
        validate(
          need(effective_group_var %in% colnames(meta_df), "Selected secondary/primary grouping variable is not available in metadata.")
        )
        group_vec <- meta_df[[effective_group_var]]
        names(group_vec) <- rownames(meta_df)
        group_vec <- group_vec[sample_ids]
        primary_vec <- NULL
        secondary_levels <- NULL
        if (!is.null(current_secondary_var)) {
          primary_vec <- meta_df[[config$group_var]]
          names(primary_vec) <- rownames(meta_df)
          primary_vec <- primary_vec[sample_ids]
          secondary_levels <- unique(as.character(group_vec[!is.na(primary_vec)]))
          secondary_levels[is.na(secondary_levels) | !nzchar(secondary_levels)] <- "(Missing)"
          secondary_levels <- unique(secondary_levels)
          keep_idx <- !is.na(primary_vec)
          group_vec <- group_vec[keep_idx]
          analysis_mat <- analysis_mat[, keep_idx, drop = FALSE]
          sample_ids <- sample_ids[keep_idx]
          primary_vec <- as.character(primary_vec[keep_idx])
        }

        group_type_selected <- config$group_type
        if (is.null(group_type_selected) || !group_type_selected %in% c("auto", "continuous", "categorical")) {
          group_type_selected <- "auto"
        }
        group_num_auto <- suppressWarnings(as.numeric(group_vec))
        auto_numeric_like <- sum(is.finite(group_num_auto)) >= 3
        n_unique_numeric <- length(unique(group_num_auto[is.finite(group_num_auto)]))
        force_categorical_numeric <- n_unique_numeric > 0 && n_unique_numeric <= 5
        is_numeric_group <- if (identical(group_type_selected, "continuous")) {
          TRUE
        } else if (identical(group_type_selected, "categorical")) {
          FALSE
        } else {
          (is.numeric(group_vec) || is.integer(group_vec) || auto_numeric_like)
        }
        if (isTRUE(force_categorical_numeric)) {
          is_numeric_group <- FALSE
        }

        if (is_numeric_group) {
          group_num <- suppressWarnings(as.numeric(group_vec))
          validate(
            need(sum(is.finite(group_num)) >= 3, "Continuous group requires at least 3 numeric values.")
          )
          corr_method_eff <- if (identical(config$association_mode, "prevalence")) "pearson" else config$corr_method
          assoc_vals <- apply(analysis_mat, 1, function(taxa_x) {
            suppressWarnings(stats::cor(taxa_x, group_num, method = corr_method_eff, use = "pairwise.complete.obs"))
          })
          assoc_mat <- matrix(as.numeric(assoc_vals), ncol = 1)
          rownames(assoc_mat) <- names(assoc_vals)
          colnames(assoc_mat) <- effective_group_var
          assoc_type <- if (identical(config$association_mode, "prevalence")) {
            words("Taxa prevalence vs continuous group association (point-biserial)")
          } else {
            words("Taxa vs continuous group correlation")
          }
          sig_note <- if (identical(config$association_mode, "prevalence")) {
            words("P-values come from point-biserial correlation tests of taxon presence against the continuous variable.")
          } else {
            words("P-values come from correlation tests of taxon abundance against the continuous variable.")
          }

          test_plan <- list(type = "continuous", method = corr_method_eff,
                            group = group_num, columns = effective_group_var)
        } else {
          group_chr <- as.character(group_vec)
          group_chr[is.na(group_chr) | !nzchar(group_chr)] <- "(Missing)"
          levels_keep <- if (is.null(primary_vec)) unique(group_chr) else secondary_levels
          column_group <- effective_group_var
          validate(
            need(length(levels_keep) >= 2, "Categorical group needs at least 2 levels.")
          )
          if (is.null(primary_vec)) {
            column_levels <- levels_keep
            column_ids <- column_levels
          } else {
            primary_levels <- unique(primary_vec)
            validate(need(length(primary_levels) > 0L, "No samples have a valid primary level."))
            column_panels <- unique(data.frame(secondary = group_chr, primary = primary_vec))
            column_panels <- column_panels[order(
              match(column_panels$primary, primary_levels),
              match(column_panels$secondary, levels_keep)
            ), , drop = FALSE]
            column_levels <- column_panels$secondary
            column_ids <- make.unique(paste(column_panels$primary, column_levels, sep = " / "))
            rownames(column_panels) <- column_ids
          }
          assoc_mat <- matrix(
            NA_real_, nrow = nrow(analysis_mat), ncol = length(column_ids),
            dimnames = list(rownames(analysis_mat), column_ids)
          )
          assoc_type <- if (identical(config$association_mode, "prevalence")) {
            words("Taxa prevalence difference by categorical group level (in-group minus out-group)")
          } else {
            words("Taxa vs categorical group level mean")
          }
          sig_note <- if (identical(config$association_mode, "prevalence")) {
            words("For each taxon, Fisher's exact test compares presence in the indicated group with presence in all other groups combined.")
          } else {
            words("For each taxon, a Wilcoxon rank-sum test compares the indicated group with all other groups combined.")
          }

          if (!is.null(column_panels)) {
            sig_note <- paste(sig_note, "Comparisons stay within each primary group, and BH adjustment covers all valid tests across the displayed panels.")
          }
          group_indices <- vector("list", length(column_levels))
          for (j in seq_along(column_levels)) {
            in_panel <- if (is.null(column_panels)) rep(TRUE, length(group_chr)) else
              primary_vec == column_panels$primary[j]
            in_group <- which(in_panel & group_chr == column_levels[j])
            out_group <- which(in_panel & group_chr != column_levels[j])
            group_indices[[j]] <- list(inside = in_group, outside = out_group)
            if (length(in_group)) {
              in_mean <- rowMeans(analysis_mat[, in_group, drop = FALSE], na.rm = TRUE)
              if (!identical(config$association_mode, "prevalence")) {
                assoc_mat[, j] <- in_mean
              } else if (length(out_group)) {
                assoc_mat[, j] <- in_mean - rowMeans(analysis_mat[, out_group, drop = FALSE], na.rm = TRUE)
              }
            }
          }
          test_plan <- list(type = "categorical", groups = group_indices, columns = column_ids,
                            prevalence = identical(config$association_mode, "prevalence"))
        }
      }

      if (!all_metadata) assoc_mat[!is.finite(assoc_mat)] <- if (is.null(column_panels)) 0 else NA_real_
      raw_assoc_mat <- assoc_mat

      if (identical(config$target, "taxa_taxa")) {
        assoc_mat <- pmax(-1, pmin(1, assoc_mat))
        if (is.null(dim(assoc_mat))) {
          assoc_mat <- matrix(
            assoc_mat,
            nrow = nrow(raw_assoc_mat),
            ncol = ncol(raw_assoc_mat),
            dimnames = dimnames(raw_assoc_mat)
          )
        }
        diag(assoc_mat) <- 1
      }

      if (!all_metadata && identical(config$value_scale, "zscore") && !identical(config$association_mode, "prevalence")) {
        z_by_row <- vapply(seq_len(nrow(assoc_mat)), function(i) {
          row_x <- assoc_mat[i, ]
          row_sd <- stats::sd(row_x, na.rm = TRUE)
          if (!is.finite(row_sd) || row_sd <= 0) {
            return(ifelse(is.finite(row_x), 0, NA_real_))
          }
          (row_x - mean(row_x, na.rm = TRUE)) / row_sd
        }, numeric(ncol(assoc_mat)))
        assoc_mat[] <- t(matrix(z_by_row, nrow = ncol(assoc_mat)))
      }


      raw_assoc_mat <- raw_assoc_mat[rownames(assoc_mat), colnames(assoc_mat), drop = FALSE]

      heat_df <- as.data.frame(as.table(assoc_mat), stringsAsFactors = FALSE)
      colnames(heat_df) <- c("AxisX", "AxisY", "Association")
      raw_df <- as.data.frame(as.table(raw_assoc_mat), stringsAsFactors = FALSE)
      colnames(raw_df) <- c("AxisX", "AxisY", "AssociationRaw")
      heat_df <- dplyr::left_join(heat_df, raw_df, by = c("AxisX", "AxisY"))
      if (!is.null(test_plan)) test_plan$values <- analysis_mat

      preview_data <- NULL
      if (!all_metadata && identical(config$target, "taxa_group")) {
        preview_group <- function(values) {
          values <- as.character(values)
          values[is.na(values) | !nzchar(values)] <- "(Missing)"
          factor(values)
        }
        primary <- preview_group(meta_df[sample_ids, config$group_var])
        secondary <- if (!is.null(config$secondary_var)) {
          preview_group(meta_df[sample_ids, config$secondary_var])
        }
        continuous_x <- if (identical(test_plan$type, "continuous")) test_plan$group
        preview_data <- list(
          values = analysis_mat,
          detected = otu_mat[rownames(analysis_mat), sample_ids, drop = FALSE] > 0,
          groups = data.frame(Sample = sample_ids, PrimaryGroup = primary,
                              Group = if (is.null(secondary)) primary else secondary),
          secondary = secondary,
          continuous_x = continuous_x
        )
      }

      list(
        assoc_mat = assoc_mat,
        preview_data = preview_data,
        column_group = column_group,
        column_panels = column_panels,
        heat_df = heat_df,
        n_samples = ncol(analysis_mat),
        n_taxa = nrow(analysis_mat),
        assoc_type = assoc_type,
        sig_note = sig_note,
        test_plan = test_plan,
        metadata_results = metadata_results,
        run_settings = request$config
      )
    }, helpers = list(
      resolve_meta_colname = resolve_meta_colname,
      heatmap_metadata_results = heatmap_metadata_results,
      heatmap_metadata_variable = heatmap_metadata_variable,
      heatmap_metadata_test = heatmap_metadata_test,
      heatmap_bh_adjust = heatmap_bh_adjust
    ))

    is_tss_abundance <- function(payload) {
      settings <- payload$run_settings
      (isTRUE(settings$samples) || !is.null(payload$column_group)) &&
        identical(settings$association_mode, "abundance") &&
        identical(settings$transform_method, "tss")
    }

    observe({
      req(heatmap_opened())
      if (all_metadata_view()) return()
      choices <- words(c("Raw" = "raw", "Z-score (by taxa)" = "zscore"))
      if (identical(input$association_mode, "abundance") && identical(input$transform_method, "tss") &&
            (samples_view() || is_tss_abundance(corr_payload()))) {
        choices <- c(choices, tss_display_scales)
      }
      selected <- isolate(input$value_scale)
      if (identical(input$association_mode, "prevalence") || !isTruthy(selected) || !selected %in% choices) selected <- "raw"
      updateSelectInput(session, "value_scale", choices = choices, selected = selected)
    })

    significance_requested <- reactive(
      !all_metadata_view() && !samples_view() && (isTRUE(input$show_significance_marks) || isTRUE(input$apply_sig_filter))
    )
    significance_enabled <- debounce(significance_requested, 150)
    group_significance_q <- automatic_analysis(
      "Association Heatmap / Significance tests",
      function() isTRUE(active()) && isTRUE(significance_enabled()),
      function() {
        req(isTRUE(significance_enabled()))
        req(corr_payload()$test_plan)
      },
      heatmap_adjusted_pvalues, helpers = list(heatmap_bh_adjust = heatmap_bh_adjust)
    )
    significance_q <- reactive({
      payload <- corr_payload()
      if (payload$run_settings$all_metadata) payload$metadata_results$q else group_significance_q()
    })

    output$heatmap_test_state <- renderText({
      req(heatmap_opened())
      if (!significance_requested()) return("off")
      if (!isTRUE(significance_enabled())) return("waiting")
      tryCatch({
        significance_q()
        "ready"
      }, `analysis-queue-pending` = function(e) "waiting", error = function(e) "unavailable")
    })
    outputOptions(output, "heatmap_test_state", suspendWhenHidden = FALSE)

    display_corr_payload <- reactive({
      payload <- corr_payload()
      scale <- input$value_scale
      if (is_tss_abundance(payload) && scale %in% tss_display_scales) {
        if (scale %in% tss_value_scales) {
          # Transform sample values or completed group means without changing the test inputs.
          transform <- if (identical(scale, "hellinger")) sqrt else function(x) log10(100 * x + 1)
          payload$assoc_mat <- transform(payload$assoc_mat)
          payload$heat_df$Association <- transform(payload$heat_df$Association)
        }
        payload$run_settings$value_scale <- scale
      }
      all_metadata <- payload$run_settings$all_metadata
      payload$metadata_effect_color <- all_metadata && !identical(input$metadata_cell_color, "fdr")
      payload$show_marks <- if (all_metadata) !identical(input$metadata_significance_marks, FALSE) else
        !payload$run_settings$samples && isTRUE(input$show_significance_marks)
      payload$sig_tested <- all_metadata || significance_requested()
      payload$heat_df$QValue <- NA_real_
      if (payload$sig_tested) {
        if (!all_metadata) req(isTRUE(significance_enabled()), cancelOutput = TRUE)
        q <- tryCatch(significance_q(),
          `analysis-queue-pending` = function(e) req(FALSE, cancelOutput = TRUE)
        )
        cell_indices <- cbind(
          match(as.character(payload$heat_df$AxisX), rownames(q)),
          match(as.character(payload$heat_df$AxisY), colnames(q))
        )
        payload$heat_df$QValue <- q[cell_indices]
        if (payload$metadata_effect_color) {
          payload$assoc_mat <- payload$metadata_results$effects
          payload$heat_df$Association <- payload$assoc_mat[cell_indices]
        }
      }
      cutoff <- as.numeric(input$q_cutoff)
      if (length(cutoff) != 1L || !is.finite(cutoff)) cutoff <- 0.05
      payload$q_cutoff <- max(0, min(1, cutoff))
      significant <- is.finite(payload$heat_df$QValue) & payload$heat_df$QValue <= payload$q_cutoff
      payload$heat_df$SigMark <- ifelse(significant, "*", "")
      payload$n_tests <- sum(is.finite(payload$heat_df$QValue))
      payload$n_sig <- sum(significant)
      if (isTRUE(input$apply_sig_filter) && payload$sig_tested) {
        payload$heat_df$Association[!significant] <- NA_real_
      }
      payload
    })
    register_automatic_analysis_status(output, active, corr_payload,
                                       "Choose data and a primary group to view the heatmap.",
                                       updating_message = "Preparing the heatmap. Please wait...")

    observeEvent(corr_payload(), {
      taxa_choices <- rownames(corr_payload()$assoc_mat)
      current_selected <- isolate(input$selected_taxa)
      selected_keep <- if (length(current_selected) > 0) intersect(current_selected, taxa_choices) else character(0)
      updateSelectizeInput(session, "selected_taxa", choices = taxa_choices, selected = selected_keep, server = TRUE)
    }, ignoreInit = FALSE)

    heatmap_display_dpi <- 110
    heatmap_max_auto_width <- 2400L
    sample_plot_bounds <- reactive({
      viewport <- input$heatmap_viewport
      pixel_limit <- function(value, fallback, minimum) {
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) return(fallback)
        as.integer(max(minimum, min(heatmap_max_auto_width, floor(value))))
      }
      list(width = pixel_limit(viewport$width, 900L, 400L),
           height = pixel_limit(viewport$height, 600L, 300L))
    })
    heatmap_base_size <- reactive({
      size <- as.numeric(input$base_size)
      if (!isTruthy(size) || !is.finite(size)) size <- 10
      max(6, min(30, size))
    })

    auto_cell_size <- function(n_cells) {
      max(14, min(26, floor((700 - 230) / max(1, n_cells))))
    }

    palette_mode <- reactive({
      payload <- display_corr_payload()
      req(payload)
      if (payload$run_settings$all_metadata) return(if (payload$metadata_effect_color) "diverging" else "sequential")
      if (isTRUE(payload$run_settings$samples) && identical(input$association_mode, "prevalence")) {
        return("detection")
      }
      if (cell_values_are_percent(payload) || length(tss_value_scale_label(payload)) > 0L) {
        return("sequential")
      }
      "diverging"
    })

    output$palette_mode <- renderText(palette_mode())
    outputOptions(output, "palette_mode", suspendWhenHidden = FALSE)

    heatmap_palette <- reactive({
      mode <- palette_mode()
      if (mode == "detection") {
        return(list(colors = c("#F7F7F7", "#B2182B"), label = "Fixed (Absent / Present)"))
      }
      if (mode == "sequential") {
        choices <- sequential_plot_palettes
        palette <- input$sequential_color_palette
        default <- "blues"
        color_function <- sequential_plot_colors
      } else {
        choices <- diverging_plot_palettes
        palette <- input$color_palette
        default <- "blue_red"
        color_function <- diverging_plot_colors
      }
      if (length(palette) != 1L || !palette %in% choices) palette <- default
      list(colors = color_function(palette), label = names(choices)[match(palette, choices)])
    })

    cell_values_are_percent <- function(payload) {
      is_tss_abundance(payload) && payload$run_settings$value_scale %in% c("raw", "log_color")
    }

    tss_value_scale_label <- function(payload) {
      names(tss_value_scales)[match(payload$run_settings$value_scale, tss_value_scales, nomatch = 0L)]
    }

    heatmap_legend_title <- function(payload) {
      settings <- payload$run_settings
      if (payload$metadata_effect_color) {
        if (identical(settings$association_mode, "prevalence")) "Log odds ratio" else "Correlation coefficient"
      } else if (settings$all_metadata) {
        "-log10(q-value)"
      } else if (cell_values_are_percent(payload)) {
        if (isTRUE(settings$samples)) "Relative\nabundance (%)" else "Mean relative\nabundance (%)"
      } else if (identical(settings$value_scale, "hellinger")) {
        if (isTRUE(settings$samples)) "Square root of\nrelative abundance" else "Square root of mean\nrelative abundance"
      } else if (identical(settings$value_scale, "log_tss")) {
        if (isTRUE(settings$samples)) "Log10(relative\nabundance % + 1)" else "Log10(mean relative\nabundance % + 1)"
      } else if (identical(settings$association_mode, "prevalence")) {
        if (isTRUE(settings$samples)) "Detection" else if (identical(analysis_target(), "taxa_group")) "Delta prevalence\n(in vs out)" else
          "Phi coefficient\n(binary association)"
      } else if (identical(settings$value_scale, "zscore")) {
        words("Z-score\n(by taxa)")
      } else if (identical(settings$transform_method, "clr")) {
        "CLR value"
      } else {
        "TSS\nvalue"
      }
    }

    # Reserve the same legend space across abundance transforms and display scales.
    layout_legend_titles <- function(payload) {
      settings <- payload$run_settings
      if (settings$all_metadata || !identical(settings$association_mode, "abundance")) {
        return(heatmap_legend_title(payload))
      }
      payload$run_settings$transform_method <- "clr"
      payload$run_settings$value_scale <- "raw"
      clr_title <- heatmap_legend_title(payload)
      payload$run_settings$transform_method <- "tss"
      scales <- c("raw", "zscore", if (is_tss_abundance(payload)) tss_value_scales)
      c(clr_title, vapply(scales, function(scale) {
        payload$run_settings$value_scale <- scale
        heatmap_legend_title(payload)
      }, character(1)))
    }

    sample_tree_height_pt <- function(base_size) max(36, base_size * 4)

    sample_clustering_cache <- NULL
    sample_column_clustering <- function(association, panel_groups) {
      if (!is.null(sample_clustering_cache) &&
            identical(sample_clustering_cache$association, association) &&
            identical(sample_clustering_cache$panel_groups, panel_groups)) {
        return(sample_clustering_cache$result)
      }

      groups <- split(seq_len(ncol(association)), panel_groups)
      column_order <- seq_len(ncol(association))
      column_trees <- list()
      for (columns in groups) {
        if (length(columns) < 2L) next
        tree <- tryCatch(
          stats::hclust(stats::dist(t(association[, columns, drop = FALSE])), method = "average"),
          error = function(e) NULL
        )
        if (is.null(tree)) next
        column_order[columns] <- columns[tree$order]
        column_trees[[length(column_trees) + 1L]] <- list(columns = columns, tree = tree)
      }
      result <- list(order = column_order, trees = column_trees)
      sample_clustering_cache <<- list(association = association, panel_groups = panel_groups, result = result)
      result
    }

    taxa_on_x_axis <- reactive(isTRUE(input$taxa_on_x_axis))

    group_bar_size <- grid::unit(2.5, "mm")
    group_bar_gap <- function(base_size) {
      max(grid::unit(1, "mm"), grid::unit(base_size * 1.2, "pt") - group_bar_size)
    }

    panel_label_width <- function(font_size) {
      grid::unit(font_size, "pt") + grid::unit(3, "mm")
    }

    draw_panel_label <- function(label, border_gp, text_gp) {
      grid::pushViewport(grid::viewport(clip = "on", gp = text_gp))
      on.exit(grid::popViewport(), add = TRUE)
      grid::grid.rect(gp = border_gp)
      label_width <- grid::convertWidth(grid::stringWidth(label), "inches", valueOnly = TRUE)
      available_height <- grid::convertHeight(grid::unit(0.9, "npc"), "inches", valueOnly = TRUE)
      if (label_width > available_height) text_gp$fontsize <- max(4, text_gp$fontsize * available_height / label_width)
      grid::grid.text(label, rot = 90, gp = text_gp)
    }

    heatmap_plot_spec <- reactive({
      payload <- display_corr_payload()
      heat_df <- payload$heat_df
      assoc_mat <- payload$assoc_mat
      panels <- payload$column_panels
      by_sample <- isTRUE(payload$run_settings$samples)
      transpose <- taxa_on_x_axis()
      show_row_dend_opt <- (!transpose || is.null(panels)) && isTRUE(input$show_row_dendrogram)
      show_col_dend_opt <- (transpose || is.null(panels)) && isTRUE(input$show_col_dendrogram)
      cluster_groups <- if (transpose) show_row_dend_opt else show_col_dend_opt
      bars <- by_sample && !is.null(panels) && group_bars()
      show_subfacets <- !bars && by_sample && !is.null(panels) && !is.null(payload$column_group)
      # Facets and group columns default to alphabetical order (with "(Missing)" last);
      # a plot order comes first.
      sort_facet_levels <- function(values) {
        values <- sort(unique(values))
        c(setdiff(values, "(Missing)"), intersect("(Missing)", values))
      }
      if (!is.null(panels)) {
        order_config <- plot_order()
        primary_levels <- sort_facet_levels(panels$primary)
        secondary_levels <- sort_facet_levels(panels$secondary)
        primary_order <- plot_order_factor(panels$primary, input$group_var, order_config, primary_levels)
        secondary_order <- plot_order_factor(panels$secondary, payload$column_group, order_config, secondary_levels)
        panel_order <- if (by_sample) {
          sample_order <- plot_order_factor(panels$sample, "SampleID", order_config, panels$sample)
          order(primary_order, secondary_order, sample_order)
        } else {
          order(primary_order, secondary_order)
        }
        panels <- panels[panel_order, , drop = FALSE]
        assoc_mat <- assoc_mat[, rownames(panels), drop = FALSE]
        panel_split <- droplevels(primary_order[panel_order])
      } else if (!is.null(payload$column_group) && !cluster_groups) {
        columns <- colnames(assoc_mat)
        ordered <- levels(plot_order_factor(columns, payload$column_group, plot_order(),
                                            sort_facet_levels(columns)))
        assoc_mat <- assoc_mat[, ordered, drop = FALSE]
      }
      if (length(input$selected_taxa) > 0) {
        taxa_keep <- intersect(input$selected_taxa, rownames(assoc_mat))
        validate(need(length(taxa_keep) > 0, words("None of the selected taxa are available in the current matrix.")))
        assoc_mat <- assoc_mat[taxa_keep, , drop = FALSE]
        heat_df <- heat_df[as.character(heat_df$AxisX) %in% taxa_keep, , drop = FALSE]
      }
      validate(
        need(nrow(heat_df) > 0, "No cells to plot with current options.")
      )
      validate(
        need(requireNamespace("ComplexHeatmap", quietly = TRUE), "Package 'ComplexHeatmap' is required."),
        need(requireNamespace("circlize", quietly = TRUE), "Package 'circlize' is required.")
      )

      sample_trees <- list()
      if (by_sample && !is.null(panels) && isTRUE(input$cluster_sample_columns)) {
        panel_groups <- if (bars && is.null(payload$column_group)) {
          rep.int(1L, ncol(assoc_mat))
        } else {
          previous <- seq_len(nrow(panels) - 1L)
          starts <- panels$primary[previous] != panels$primary[previous + 1L]
          if (!bars) starts <- starts | panels$secondary[previous] != panels$secondary[previous + 1L]
          cumsum(c(TRUE, starts))
        }
        clustering <- sample_column_clustering(assoc_mat, panel_groups)
        sample_trees <- clustering$trees
        assoc_mat <- assoc_mat[, clustering$order, drop = FALSE]
        panels <- panels[clustering$order, , drop = FALSE]
        panel_split <- panel_split[clustering$order]
      }

      raw_tss_mean <- cell_values_are_percent(payload)
      log_color <- identical(payload$run_settings$value_scale, "log_color")
      sequential_scale <- (payload$run_settings$all_metadata && !payload$metadata_effect_color) ||
        raw_tss_mean || length(tss_value_scale_label(payload)) > 0L
      sample_detection <- by_sample && identical(input$association_mode, "prevalence")
      finite_associations <- heat_df$Association[is.finite(heat_df$Association)]
      if (sample_detection) {
        fill_limit <- 1
      } else if (sequential_scale) {
        fill_limit <- max(c(0, finite_associations))
        if (fill_limit <= 0) fill_limit <- max(c(0, assoc_mat[is.finite(assoc_mat)]))
        if (fill_limit <= 0) fill_limit <- if (payload$run_settings$all_metadata) 1 else 0.01
      } else if (payload$metadata_effect_color) {
        fill_limit <- if (identical(payload$run_settings$association_mode, "prevalence")) {
          limit <- max(c(0, abs(finite_associations)))
          if (limit > 0) limit else 1
        } else {
          1
        }
      } else {
        absolute_values <- abs(finite_associations)
        fill_limit <- if (length(absolute_values)) {
          as.numeric(stats::quantile(absolute_values, probs = 0.98, names = FALSE, type = 8))
        } else {
          1
        }
        if (!is.finite(fill_limit) || fill_limit <= 0) fill_limit <- max(c(0, absolute_values))
        if (fill_limit <= 0) fill_limit <- 1
      }

      base_size <- heatmap_base_size()
      font_family <- "sans"
      sig_fontsize_pt <- max(9, base_size * 1.15)

      sig_mat <- matrix("", nrow = nrow(assoc_mat), ncol = ncol(assoc_mat), dimnames = dimnames(assoc_mat))
      if ("SigMark" %in% colnames(heat_df) && nrow(heat_df) > 0) {
        for (i in seq_len(nrow(heat_df))) {
          rx <- as.character(heat_df$AxisX[i])
          cy <- as.character(heat_df$AxisY[i])
          if (!is.na(rx) && !is.na(cy) && rx %in% rownames(sig_mat) && cy %in% colnames(sig_mat)) {
            sig_mat[rx, cy] <- heat_df$SigMark[i]
          }
        }
      }
      # Use the significance profiles for both metadata color views so the cell order stays stable.
      cluster_mat <- if (payload$metadata_effect_color) {
        corr_payload()$assoc_mat[rownames(assoc_mat), colnames(assoc_mat), drop = FALSE]
      } else {
        assoc_mat
      }
      if (transpose) {
        assoc_mat <- t(assoc_mat)
        sig_mat <- t(sig_mat)
        cluster_mat <- t(cluster_mat)
      }

      colors <- heatmap_palette()$colors
      legend_ticks <- list()
      log_scale <- if (log_color) heatmap_log_color_scale(finite_associations, colors)
      if (log_color) {
        col_fun <- log_scale$cell_colors
        legend_ticks <- log_scale$ticks
      } else if (sample_detection) {
        col_fun <- circlize::colorRamp2(c(0, 1), colors)
        legend_ticks <- list(at = c(0, 1), labels = c("Absent", "Present"))
      } else if (sequential_scale) {
        col_fun <- circlize::colorRamp2(seq(0, fill_limit, length.out = length(colors)), colors)
        breaks <- pretty(c(0, fill_limit), n = 4)
        breaks <- c(0, breaks[breaks > 0 & breaks < fill_limit * 0.95], fill_limit)
        legend_ticks <- list(at = breaks, labels = scales::label_number(scale = if (raw_tss_mean) 100 else 1)(breaks))
      } else {
        col_fun <- circlize::colorRamp2(c(-fill_limit, 0, fill_limit), colors)
      }

      legend_title <- heatmap_legend_title(payload)

      # Recompute clustering after taxa filtering
      # so dendrogram size always matches matrix dimensions.
      row_hc_current <- NULL
      if (show_row_dend_opt && nrow(assoc_mat) >= 3) {
        row_hc_current <- tryCatch(
          stats::hclust(stats::dist(cluster_mat, method = "euclidean"), method = "average"),
          error = function(e) NULL
        )
      }
      col_hc_current <- NULL
      if (show_col_dend_opt && ncol(assoc_mat) >= 3) {
        col_hc_current <- tryCatch(
          stats::hclust(stats::dist(t(cluster_mat), method = "euclidean"), method = "average"),
          error = function(e) NULL
        )
      }

      cluster_rows_opt <- if (show_row_dend_opt && !is.null(row_hc_current)) row_hc_current else FALSE
      cluster_cols_opt <- if (show_col_dend_opt && !is.null(col_hc_current)) col_hc_current else FALSE

      if (isTRUE(input$apply_sig_filter) && payload$sig_tested) {
        assoc_mat[sig_mat != "*"] <- NA_real_
      }

      show_values <- isTRUE(input$show_cell_values)
      show_marks <- payload$show_marks
      labels <- matrix("", nrow = nrow(assoc_mat), ncol = ncol(assoc_mat))
      if (show_values) {
        finite <- is.finite(assoc_mat)
        values <- assoc_mat[finite]
        labels[finite] <- if (log_color) {
          trimws(formatC(100 * values, digits = 3, format = "g"))
        } else if (raw_tss_mean) {
          sprintf("%.1f", 100 * values)
        } else {
          formatted <- sprintf("%.1f", values)
          replace(formatted, formatted == "-0.0", "0.0")
        }
      }
      if (show_marks) {
        marked <- sig_mat == "*" & (payload$metadata_effect_color | is.finite(assoc_mat))
        labels[marked] <- paste0(labels[marked], "*")
      }

      legend_fonts <- heatmap_legend_font_sizes()
      legend_params <- c(list(
        title = legend_title,
        title_position = if (identical(legend_title, "CLR value")) "topleft" else "topcenter",
        border = "black",
        tick_length = grid::unit(0, "mm"),
        legend_gp = grid::gpar(lineend = "butt"),
        title_gp = grid::gpar(fontfamily = font_family, fontsize = legend_fonts[["title"]]),
        labels_gp = grid::gpar(fontfamily = font_family, fontsize = legend_fonts[["labels"]])
      ), legend_ticks)
      group_keys <- list()
      panel_titles <- NULL
      secondary_breaks <- integer()
      if (!is.null(panels)) {
        sample_annotation <- function(size, fun, ...) {
          size_arg <- if (transpose) list(width = size) else list(height = size)
          do.call(ComplexHeatmap::AnnotationFunction, c(list(
            which = if (transpose) "row" else "column", n = nrow(panels), fun = fun, ...
          ), size_arg))
        }
        annotations <- list()
        if (length(sample_trees)) {
          annotations$trees <- sample_annotation(
            size = grid::unit(sample_tree_height_pt(base_size), "pt"),
            fun = function(index) {
              for (entry in sample_trees) {
                positions <- match(entry$columns, index)
                if (anyNA(positions)) next
                tree <- entry$tree
                leaf_x <- (positions[order(tree$order)] - 0.5) / length(index)
                node_x <- numeric(nrow(tree$merge))
                max_height <- max(tree$height)
                node_y <- if (max_height > 0) 0.92 * tree$height / max_height else rep(0.08, length(node_x))
                left_x <- right_x <- left_y <- right_y <- node_x
                for (k in seq_along(node_x)) {
                  left <- tree$merge[k, 1L]
                  right <- tree$merge[k, 2L]
                  left_x[k] <- if (left < 0L) leaf_x[-left] else node_x[left]
                  right_x[k] <- if (right < 0L) leaf_x[-right] else node_x[right]
                  left_y[k] <- if (left < 0L) 0 else node_y[left]
                  right_y[k] <- if (right < 0L) 0 else node_y[right]
                  node_x[k] <- (left_x[k] + right_x[k]) / 2
                }
                along_start <- c(left_x, right_x, left_x)
                along_end <- c(left_x, right_x, right_x)
                depth_start <- c(left_y, right_y, node_y)
                depth_end <- rep(node_y, 3L)
                gp <- grid::gpar(col = "#595959")
                if (transpose) {
                  grid::grid.segments(1 - depth_start, 1 - along_start, 1 - depth_end, 1 - along_end, gp = gp)
                } else {
                  grid::grid.segments(along_start, depth_start, along_end, depth_end, gp = gp)
                }
              }
            }
          )
        }
        if (bars) {
          variables <- c(payload$run_settings$group_var, payload$column_group)
          for (i in seq_along(variables)) {
            field <- c("primary", "secondary")[i]
            values <- panels[[field]]
            labels <- sort_facet_levels(values)
            colors <- c(group_plot_colors(sum(labels != "(Missing)"), c("dark2", "okabe_ito")[i]),
                        if ("(Missing)" %in% labels) "#BDBDBD")
            group_keys[[i]] <- list(title = variables[i], labels = labels, colors = colors)
            annotations[[field]] <- ComplexHeatmap::anno_simple(
              values, col = setNames(colors, labels), which = if (transpose) "row" else "column",
              simple_anno_size = group_bar_size
            )
          }
        } else {
          # Match the relative text size and vertical margins of the Taxa Summary facet strips.
          facet_labels <- levels(panel_split)
          facet_gp <- grid::gpar(fontfamily = font_family, fontsize = base_size * 0.8, fontface = "bold")
          facet_border <- grid::gpar(fill = "#F1F3F5", col = "#595959", lwd = 0.8)
          label_height <- max(grid::grobHeight(grid::textGrob(facet_labels, gp = facet_gp)))
          primary_strip <- if (transpose) {
            ComplexHeatmap::anno_block(which = "row",
              width = panel_label_width(facet_gp$fontsize),
              panel_fun = function(index, levels) draw_panel_label(panels$primary[index[1L]], facet_border, facet_gp)
            )
          } else {
            ComplexHeatmap::anno_block(
              labels = facet_labels,
              gp = facet_border,
              labels_gp = facet_gp,
              labels_offset = grid::unit(0.5, "npc"), labels_just = "center",
              height = label_height + grid::unit(base_size * 0.8, "pt")
            )
          }
          annotations$facet <- primary_strip
        }
        if (show_subfacets) {
          secondary_labels <- panels$secondary
          previous <- seq_len(nrow(panels) - 1L)
          secondary_breaks <- previous[
            panels$primary[previous] == panels$primary[previous + 1L] &
              secondary_labels[previous] != secondary_labels[previous + 1L]
          ] + 1L
          subgroup_gp <- grid::gpar(fontfamily = font_family, fontsize = base_size * 0.72)
          subgroup_border <- grid::gpar(fill = "#FAFBFC", col = "#8A8A8A", lwd = 0.6)
          annotations$subgroup <- sample_annotation(
            size = if (transpose) panel_label_width(subgroup_gp$fontsize) else grid::unit(base_size * 1.6, "pt"),
            var_import = list(secondary_labels = secondary_labels, transpose = transpose,
                              subgroup_gp = subgroup_gp, subgroup_border = subgroup_border,
                              draw_panel_label = draw_panel_label),
            fun = function(index) {
              blocks <- rle(secondary_labels[index])
              ends <- cumsum(blocks$lengths)
              for (k in seq_along(ends)) {
                span <- blocks$lengths[k] / length(index)
                center <- ends[k] / length(index) - span / 2
                if (transpose) {
                  grid::pushViewport(grid::viewport(y = 1 - center, height = span, clip = "on"))
                  draw_panel_label(blocks$values[k], subgroup_border, subgroup_gp)
                } else {
                  grid::pushViewport(grid::viewport(x = center, width = span, clip = "on"))
                  grid::grid.rect(gp = subgroup_border)
                  grid::grid.text(blocks$values[k], gp = subgroup_gp)
                }
                grid::popViewport()
              }
            }
          )
        }
        annotation_options <- list(which = if (transpose) "row" else "column", show_annotation_name = FALSE)
        if (bars) {
          # Keep the tree unnamed and use the metadata names for the color strips.
          annotation_options$show_annotation_name <- names(annotations) != "trees"
          annotation_options$annotation_label <- c(if (length(sample_trees)) "", variables)
          annotation_options$annotation_name_side <- if (transpose) "bottom" else "right"
          annotation_options$annotation_name_rot <- if (transpose) 90 else 0
          annotation_options$annotation_name_gp <- grid::gpar(
            fontfamily = font_family, fontsize = base_size, fontface = "bold", col = "#333333"
          )
          if (length(variables) > 1L) {
            gap <- group_bar_gap(base_size)
            annotation_options$gap <- if (length(sample_trees)) grid::unit.c(grid::unit(1, "mm"), gap) else gap
          }
        }
        panel_titles <- do.call(ComplexHeatmap::HeatmapAnnotation, c(annotations, annotation_options))
      }
      if (!is.null(panels)) {
        grouped_labels <- if (by_sample) sample_plot_labels(session)(panels$sample) else panels$secondary
      }
      row_gap <- grid::unit(1, "mm")
      if (transpose && by_sample && !is.null(panels)) {
        row_gap <- min(row_gap, grid::unit((sample_plot_bounds()$height * 0.05 / heatmap_display_dpi) /
                                             max(1L, nlevels(panel_split) - 1L), "inches"))
      }
      row_label_fraction <- if (transpose && !is.null(panels)) 0.25 else 0.35
      heatmap_args <- list(
        assoc_mat,
        name = legend_title,
        col = col_fun,
        na_col = "#D9D9D9",
        rect_gp = grid::gpar(col = "#FFFFFF", lwd = 0.4),
        border = TRUE,
        border_gp = grid::gpar(col = "#595959", lwd = 1.2),
        cluster_rows = cluster_rows_opt,
        cluster_columns = cluster_cols_opt,
        row_split = if (transpose && !bars && !is.null(panels)) panel_split,
        column_split = if (!transpose && !bars && !is.null(panels)) panel_split,
        cluster_row_slices = FALSE,
        cluster_column_slices = FALSE,
        row_gap = row_gap,
        row_labels = if (transpose && !is.null(panels)) grouped_labels else rownames(assoc_mat),
        column_labels = if (!transpose && !is.null(panels)) grouped_labels else colnames(assoc_mat),
        show_row_dend = show_row_dend_opt,
        show_column_dend = show_col_dend_opt,
        row_dend_side = "left",
        row_names_side = if (bars || transpose || show_row_dend_opt) "right" else "left",
        column_names_side = "bottom",
        row_names_gp = grid::gpar(fontfamily = font_family, fontsize = plot_axis_label_size(base_size, 10), col = "black"),
        column_names_gp = grid::gpar(fontfamily = font_family, fontsize = plot_axis_label_size(base_size, 10), col = "black"),
        left_annotation = if (transpose) panel_titles,
        top_annotation = if (!transpose) panel_titles,
        show_heatmap_legend = FALSE,
        row_title = NULL,
        column_title = NULL,
        layer_fun = if (show_values || show_marks || length(secondary_breaks)) function(j, i, x, y, width, height, fill) {
          panel_index <- if (transpose) i else j
          boundaries <- which(!duplicated(panel_index) & panel_index %in% secondary_breaks)
          if (length(boundaries)) {
            gp <- grid::gpar(col = "#595959", lwd = 1.2)
            if (transpose) {
              edge <- y[boundaries] + height[boundaries] / 2
              grid::grid.segments(x0 = 0, x1 = 1, y0 = edge, y1 = edge, gp = gp)
            } else {
              edge <- x[boundaries] - width[boundaries] / 2
              grid::grid.segments(x0 = edge, x1 = edge, y0 = 0, y1 = 1, gp = gp)
            }
          }
          text <- labels[cbind(i, j)]
          drawn <- which(nzchar(text))
          if (!length(drawn)) return(invisible(NULL))
          rgb <- grDevices::col2rgb(fill[drawn])
          light <- as.vector(crossprod(c(0.299, 0.587, 0.114), rgb)) >= 150
          fontsize <- if (show_values) {
            # Scale labels down for narrow or short cells.
            pmin(
              max(6, base_size - 2),
              grid::convertWidth(width[drawn], "pt", valueOnly = TRUE) / (0.65 * nchar(text[drawn])),
              grid::convertHeight(height[drawn], "pt", valueOnly = TRUE) * 0.85
            )
          } else {
            sig_fontsize_pt
          }
          grid::grid.text(
            text[drawn], x = x[drawn],
            y = if (show_values) y[drawn] else y[drawn] - grid::unit(2.5, "pt"),
            gp = grid::gpar(
              fontfamily = font_family, fontsize = fontsize,
              fontface = if (show_values) "plain" else "bold",
              col = ifelse(light, "#1F2937", "#FFFFFF")
            )
          )
        } else NULL
      )
      list(args = heatmap_args, row_label_fraction = row_label_fraction, by_sample = by_sample,
           colors = if (log_color) log_scale$legend_colors else col_fun,
           zero_color = log_scale$zero_color, legend = legend_params, group_keys = group_keys,
           cells = dimnames(assoc_mat),
           all_metadata = payload$run_settings$all_metadata,
           tax_level = payload$run_settings$tax_level,
           primary_group = payload$run_settings$group_var,
           secondary_group = payload$run_settings$secondary_var,
           taxa_on_x_axis = transpose)
    })

    heatmap_legend_font_sizes <- reactive({
      plot_legend_font_sizes(heatmap_base_size())
    })

    fit_heatmap_width <- function(width) {
      if (samples_view()) {
        return(min(width, sample_plot_bounds()$width))
      }
      panel_width <- session$clientData[[paste0("output_", session$ns("corr_heatmap_plot"), "_width")]]
      if (length(panel_width) == 1L && is.finite(panel_width) && panel_width > 0) {
        # Keep a usable drawing width on narrow screens, with overflow confined to the plot stage.
        return(min(width, max(400L, floor(panel_width)), heatmap_max_auto_width))
      }
      min(width, heatmap_max_auto_width)
    }

    heatmap_tree_space_px <- reactive({
      if (samples_view() && isTRUE(input$cluster_sample_columns)) {
        ceiling(sample_tree_height_pt(heatmap_base_size()) * heatmap_display_dpi / 72) + 4L
      } else {
        0L
      }
    })

    heatmap_axis_metrics <- reactive({
      payload <- tryCatch(display_corr_payload(), error = function(e) NULL)
      if (is.null(payload)) return(NULL)
      transpose <- taxa_on_x_axis()
      tree_space_px <- heatmap_tree_space_px()
      assoc_mat <- payload$assoc_mat
      if (length(input$selected_taxa) > 0) {
        taxa_keep <- intersect(input$selected_taxa, rownames(assoc_mat))
        if (length(taxa_keep) > 0) {
          assoc_mat <- assoc_mat[taxa_keep, , drop = FALSE]
        }
      }
      if (transpose) assoc_mat <- t(assoc_mat)
      n_cols <- ncol(assoc_mat)
      n_rows <- nrow(assoc_mat)
      base_size <- heatmap_base_size()
      label_size <- plot_axis_label_size(base_size, 10)
      panels <- payload$column_panels
      by_sample <- isTRUE(payload$run_settings$samples)
      column_labels <- if (transpose || by_sample || is.null(panels)) colnames(assoc_mat) else panels$secondary
      row_labels <- if (transpose && !is.null(panels) && !by_sample) panels$secondary else rownames(assoc_mat)

      # Measure label widths on a temporary device without creating a graphics file.
      ragg::agg_capture(width = 1, height = 1, units = "in", res = heatmap_display_dpi)
      on.exit(grDevices::dev.off(), add = TRUE)
      text_width_px <- function(labels, size) {
        grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = "sans", fontsize = size)))
        on.exit(grid::popViewport(), add = TRUE)
        max(grid::convertWidth(grid::stringWidth(labels), "inches", valueOnly = TRUE)) * heatmap_display_dpi
      }
      label_cap_px <- 60 / 25.4 * heatmap_display_dpi
      if (by_sample) {
        if (transpose) row_labels <- sample_plot_labels(session)(row_labels)
        else column_labels <- sample_plot_labels(session)(column_labels)
      }
      row_labels_px <- min(label_cap_px, text_width_px(row_labels, label_size))
      column_label_width <- text_width_px(column_labels, label_size)
      label_height <- label_size * heatmap_display_dpi / 72
      legend_fonts <- heatmap_legend_font_sizes()
      legend_px <- max(
        text_width_px(layout_legend_titles(payload), legend_fonts[["title"]]),
        text_width_px("-100.00", legend_fonts[["labels"]]) + 36
      )
      row_dendrogram <- (!transpose || is.null(panels)) && isTRUE(input$show_row_dendrogram)
      horizontal_space <- row_labels_px + legend_px + if (row_dendrogram) 170 else 100
      panel_gap_px <- if (is.null(panels) || (by_sample && group_bars())) 0 else 8 * (length(unique(panels$primary)) - 1L)
      row_gap_px <- 0
      if (transpose && !is.null(panels)) {
        strip_width <- panel_label_width(base_size * 0.8)
        if (by_sample) {
          horizontal_space <- horizontal_space + tree_space_px
          if (group_bars()) {
            strip_width <- group_bar_size
            if (!is.null(payload$column_group)) strip_width <- strip_width + group_bar_gap(base_size) + group_bar_size
          } else if (!is.null(payload$column_group)) {
            strip_width <- strip_width + panel_label_width(base_size * 0.72)
          }
          panel_gap_px <- min(panel_gap_px, sample_plot_bounds()$height * 0.05)
        }
        horizontal_space <- horizontal_space + grid::convertWidth(strip_width, "inches", valueOnly = TRUE) * heatmap_display_dpi
        row_gap_px <- panel_gap_px
        panel_gap_px <- 0
      }
      min_cell_width <- if (transpose) auto_cell_size(n_cols) else
        max(if (by_sample) 24 else 36, ceiling(base_size * 2.8))
      fixed_width <- horizontal_space + panel_gap_px
      list(n_cols = n_cols, n_rows = n_rows, base_size = base_size, label_height = label_height,
           label_cap_px = label_cap_px, column_label_width = column_label_width,
           fixed_width = fixed_width, min_cell_width = min_cell_width, row_gap_px = row_gap_px,
           by_sample = by_sample, has_subgroups = !is.null(payload$column_group))
    })

    size_overrides <- plot_size_overrides(
      input, session,
      reactive({
        settings <- current_analysis_settings()
        settings$transform_method <- settings$value_scale <- NULL
        list(ps_obj(), settings, input$selected_taxa, taxa_on_x_axis(),
             group_bars(), input$cluster_sample_columns, input$show_row_dendrogram, input$show_col_dendrogram,
             if (isTRUE(input$apply_sig_filter)) input$q_cutoff)
      }),
      function() {
        req(active(), heatmap_axis_metrics())
        dims <- plot_dims_px()
        list(width = dims$preferred_width_px, height = dims$height_px)
      },
      maximum = c(width = 2400, height = 2400)
    )
    heatmap_layout <- function(angle = NULL) {
      transpose <- taxa_on_x_axis()
      top_tree_px <- if (transpose) 0L else heatmap_tree_space_px()
      overrides <- size_overrides()
      metrics <- heatmap_axis_metrics()
      if (is.null(metrics)) {
        width <- overrides$width %||% 900L
        return(list(width_px = overrides$width %||% fit_heatmap_width(width),
                    preferred_width_px = width, height_px = overrides$height %||% 700L,
                    taxa_on_x_axis = transpose, x_label_angle = angle %||% 0))
      }
      n_cols <- metrics$n_cols
      n_rows <- metrics$n_rows
      label_height <- metrics$label_height
      column_label_width <- metrics$column_label_width
      fixed_width <- metrics$fixed_width
      min_cell_width <- metrics$min_cell_width
      choose_angle <- is.null(angle)
      if (choose_angle) {
        nominal_width <- overrides$width %||% fit_heatmap_width(max(500, n_cols * min_cell_width + fixed_width))
        spacing_px <- if (n_cols > 1L) max(1, nominal_width - fixed_width) / n_cols else Inf
        angle <- resolve_x_label_angle(spacing_px, column_label_width, label_height)
      }
      radians <- angle * pi / 180
      label_span_px <- column_label_width * cos(radians) + label_height * sin(radians)
      target_cell_width <- if (transpose) {
        # Rotated taxon names use vertical space. Only horizontal names need their full width per cell.
        label_spacing <- if (radians == 0) min(120, label_span_px + 8) else label_height / sin(radians) + 4
        max(min_cell_width, ceiling(label_spacing))
      } else {
        max(min_cell_width, min(120, label_span_px + 8))
      }
      preferred_width_px <- overrides$width %||% min(heatmap_max_auto_width,
                                                   ceiling(max(500, n_cols * target_cell_width + fixed_width)))
      width_px <- overrides$width %||% as.integer(fit_heatmap_width(preferred_width_px))
      if (metrics$by_sample) preferred_width_px <- width_px
      # The drawing may be narrower than the label-based width (panel or 2400 px cap).
      # Choose the label angle from the cell spacing that is actually drawn.
      if (choose_angle && n_cols > 1L) {
        angle <- resolve_x_label_angle(max(1, width_px - fixed_width) / n_cols,
                                       column_label_width, label_height)
        radians <- angle * pi / 180
      }
      column_labels_px <- min(metrics$label_cap_px, column_label_width * sin(radians) + label_height * cos(radians))
      vertical_space <- max(230, column_labels_px + if (isTRUE(input$show_col_dendrogram)) 120 else 80) + metrics$row_gap_px
      if (metrics$by_sample && !transpose && metrics$has_subgroups) {
        vertical_space <- vertical_space + ceiling(metrics$base_size * 1.6 * heatmap_display_dpi / 72)
      }
      height_px <- as.integer(ceiling(max(700, n_rows * auto_cell_size(n_rows) + vertical_space))) + top_tree_px
      sample_label_stride <- 1L
      if (metrics$by_sample) {
        height_px <- min(height_px, sample_plot_bounds()$height)
        if (transpose && is.null(overrides$height)) {
          available <- max(label_height, height_px - vertical_space)
          sample_label_stride <- ceiling(n_rows * label_height / available)
        } else if (!transpose && is.null(overrides$width)) {
          label_span_px <- column_label_width * cos(radians) + label_height * sin(radians)
          available <- max(1, label_span_px, width_px - fixed_width)
          sample_label_stride <- ceiling(n_cols * label_span_px / available)
        }
      }

      list(width_px = width_px, preferred_width_px = preferred_width_px, height_px = overrides$height %||% height_px,
           taxa_on_x_axis = transpose, x_label_angle = angle,
           sample_label_stride = sample_label_stride)
    }

    heatmap_label_angle <- plot_label_angle_control(input, session, heatmap_plot_spec, function() {
      heatmap_layout()$x_label_angle
    })

    plot_dims_px <- reactive({
      if (is.null(heatmap_axis_metrics())) return(heatmap_layout(0))
      heatmap_layout(heatmap_label_angle())
    })

    display_plot_width <- reactive(plot_dims_px()$width_px)

    heatmap_cell_bounds <- reactiveVal(NULL)
    selected_metadata_cell <- reactiveVal(NULL)
    selected_comparison <- reactiveVal(NULL)
    observeEvent(analysis_inputs(), {
      selected_metadata_cell(NULL)
      selected_comparison(NULL)
    }, ignoreInit = TRUE)

    observeEvent(input$selected_taxa, {
      taxon <- selected_comparison()$taxon
      if (length(input$selected_taxa) && !is.null(taxon) && !taxon %in% input$selected_taxa) selected_comparison(NULL)
    }, ignoreNULL = FALSE)

    draw_heatmap <- function(record_cells = FALSE) {
      grid::grid.newpage()
      canvas_width <- grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
      canvas_height <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
      spec <- heatmap_plot_spec()
      dims <- plot_dims_px()
      args <- spec$args
      args$column_names_rot <- dims$x_label_angle
      args$column_names_centered <- dims$x_label_angle == 0
      args$row_names_max_width <- grid::unit(min(60, canvas_width * spec$row_label_fraction), "mm")
      if (!spec$by_sample && is.null(size_overrides()$height)) {
        n_rows <- length(spec$cells[[1L]])
        args$height <- grid::unit(n_rows * auto_cell_size(n_rows) / heatmap_display_dpi, "inches")
      }
      if (spec$by_sample && isTRUE(dims$sample_label_stride > 1L)) {
        label_axis <- if (spec$taxa_on_x_axis) "row_labels" else "column_labels"
        labels <- args[[label_axis]]
        keep <- seq.int(1L, length(labels), by = dims$sample_label_stride)
        labels[-keep] <- ""
        args[[label_axis]] <- labels
      }
      heatmap <- do.call(ComplexHeatmap::Heatmap, args)
      title_lines <- strsplit(spec$legend$title, "\n", fixed = TRUE)[[1L]]
      title_width <- max(vapply(title_lines, function(line) {
        title <- grid::textGrob(line, gp = spec$legend$title_gp)
        grid::convertWidth(grid::grobWidth(title), "mm", valueOnly = TRUE)
      }, numeric(1)))
      build_scale_legend <- function(direction) {
        positive_legend <- NULL
        if (!is.null(spec$colors)) {
          size <- if (direction == "horizontal") {
            reserve_mm <- if (is.null(spec$zero_color)) 16 else 30
            list(legend_width = grid::unit(min(60, canvas_width - reserve_mm), "mm"))
          }
          positive_legend <- do.call(ComplexHeatmap::Legend, c(
            list(col_fun = spec$colors, direction = direction), size, spec$legend
          ))
        }
        if (is.null(spec$zero_color)) return(positive_legend)
        zero_legend <- ComplexHeatmap::Legend(
          title = if (is.null(positive_legend)) spec$legend$title else "",
          labels = "0%", legend_gp = grid::gpar(fill = spec$zero_color, col = "black"),
          title_gp = spec$legend$title_gp, labels_gp = spec$legend$labels_gp
        )
        if (is.null(positive_legend)) return(zero_legend)
        legends <- if (direction == "horizontal") list(zero_legend, positive_legend) else list(positive_legend, zero_legend)
        ComplexHeatmap::packLegend(list = legends, direction = direction)
      }
      build_legend <- function(direction) {
        scale <- build_scale_legend(direction)
        if (!length(spec$group_keys)) return(scale)
        keys <- lapply(spec$group_keys, function(key) {
          ComplexHeatmap::Legend(
            title = key$title, labels = key$labels, legend_gp = grid::gpar(fill = key$colors),
            title_gp = spec$legend$title_gp, labels_gp = spec$legend$labels_gp,
            ncol = if (direction == "horizontal") min(3L, length(key$labels)) else 1L
          )
        })
        ComplexHeatmap::packLegend(list = c(list(scale), keys), direction = direction,
                                   max_width = grid::unit(canvas_width - 10, "mm"))
      }
      legend <- build_legend("vertical")
      vertical_width <- grid::convertWidth(grid::grobWidth(legend@grob), "mm", valueOnly = TRUE)
      vertical_height <- grid::convertHeight(grid::grobHeight(legend@grob), "mm", valueOnly = TRUE)
      legend_width <- grid::unit(max(vertical_width, title_width) + 12, "mm")
      place_right <- canvas_width - grid::convertWidth(legend_width, "mm", valueOnly = TRUE) >= 72 &&
        vertical_height + 10 <= canvas_height
      if (place_right) {
        layout <- grid::grid.layout(1, 2, widths = grid::unit.c(grid::unit(1, "null"), legend_width))
      } else {
        legend <- build_legend("horizontal")
        legend_height <- grid::grobHeight(legend@grob) + grid::unit(12, "mm")
        layout <- grid::grid.layout(2, 1, heights = grid::unit.c(grid::unit(1, "null"), legend_height))
      }

      grid::pushViewport(grid::viewport(layout = layout, name = "association_heatmap_layout"))
      grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1,
                                        clip = "on", name = "association_heatmap_panel"))
      left_pad_mm <- if (isTRUE(input$show_row_dendrogram)) 16 else 10
      drawn <- ComplexHeatmap::draw(heatmap, newpage = FALSE, show_heatmap_legend = FALSE,
                                    padding = grid::unit(c(10, 4, 6, left_pad_mm), "mm"))
      if (record_cells) {
        row_orders <- ComplexHeatmap::row_order(drawn)
        column_orders <- ComplexHeatmap::column_order(drawn)
        # Wrap the order for an unsplit axis in one slice.
        if (!is.list(row_orders)) row_orders <- list(row_orders)
        if (!is.list(column_orders)) column_orders <- list(column_orders)
        size <- grDevices::dev.size("in")
        pixels_per_inch <- grDevices::dev.size("px") / size
        slices <- list()
        for (i in seq_along(row_orders)) {
          for (j in seq_along(column_orders)) {
            ComplexHeatmap::decorate_heatmap_body(spec$legend$title, {
              lower <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
              upper <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
              bounds <- list(x = c(lower$x, upper$x) * pixels_per_inch[1L],
                             y = (size[2L] - c(upper$y, lower$y)) * pixels_per_inch[2L])
            }, row_slice = i, column_slice = j, envir = environment())
            bounds$rows <- spec$cells[[1L]][row_orders[[i]]]
            bounds$columns <- spec$cells[[2L]][column_orders[[j]]]
            slices[[length(slices) + 1L]] <- bounds
          }
        }
        heatmap_cell_bounds(list(slices = slices, all_metadata = spec$all_metadata, tax_level = spec$tax_level,
                                 primary_group = spec$primary_group, secondary_group = spec$secondary_group,
                                 comparison_payload = if (!spec$all_metadata) display_corr_payload(),
                                 taxa_on_x_axis = spec$taxa_on_x_axis))
      }
      grid::seekViewport("association_heatmap_layout")
      grid::pushViewport(grid::viewport(layout.pos.row = if (place_right) 1 else 2,
                                        layout.pos.col = if (place_right) 2 else 1,
                                        clip = "on", name = "association_heatmap_legend"))
      legend_x <- grid::unit(0.5, "npc")
      if (place_right) legend_x <- legend_x - grid::unit(5, "mm")
      ComplexHeatmap::draw(legend, x = legend_x, y = grid::unit(0.5, "npc"),
                           just = c("center", "center"))
      grid::upViewport(0)
      invisible(NULL)
    }

    output$corr_heatmap_plot <- renderPlot(
      {
        heatmap_cell_bounds(NULL)
        draw_heatmap(record_cells = TRUE)
      },
      width = function() display_plot_width(),
      height = function() plot_dims_px()$height_px,
      res = heatmap_display_dpi,
      execOnResize = TRUE
    )
    register_plot_area_size("corr_heatmap_stage", function() {
      list(width = display_plot_width(), height = plot_dims_px()$height_px)
    }, active = active)
    # Draw while the result panel is still hidden so the "Preparing the heatmap"
    # prompt stays visible until the finished image is ready.
    outputOptions(output, "corr_heatmap_plot", suspendWhenHidden = FALSE)

    build_comparison_preview <- function(payload, taxon, column) {
      data <- payload$preview_data
      settings <- payload$run_settings
      req(taxon %in% rownames(data$values))
      mode <- if (identical(settings$association_mode, "prevalence")) {
        "prevalence"
      } else if (identical(settings$transform_method, "tss")) {
        "relative"
      } else {
        "clr"
      }
      values <- as.numeric(data$values[taxon, ])
      if (identical(mode, "relative")) values <- 100 * values
      points <- data$groups
      points$SecondaryGroup <- data$secondary
      points$Taxa <- factor(taxon)
      points$AbundancePlot <- values
      points$Detected <- data$detected[taxon, ] %in% TRUE
      points$PreviewX <- data$continuous_x
      keep <- is.finite(values)
      if (!is.null(data$continuous_x)) keep <- keep & is.finite(data$continuous_x)

      cell <- payload$heat_df[payload$heat_df$AxisX == taxon & payload$heat_df$AxisY == column, ]
      req(nrow(cell) == 1L)
      cell_comparison <- if (settings$samples) {
        column
      } else if (!is.null(data$continuous_x)) {
        paste("Association with", settings$group_var)
      } else if (!is.null(payload$column_panels)) {
        panel <- payload$column_panels[column, , drop = FALSE]
        sprintf("%s vs all other groups within %s", panel$secondary, panel$primary)
      } else {
        paste(column, "vs all other groups")
      }
      list(taxon = taxon, column = column, rank = settings$tax_level,
           primary_group = settings$group_var, secondary_group = settings$secondary_var,
           data = points[keep, , drop = FALSE], mode = mode, scale = settings$value_scale,
           by_sample = settings$samples, cell_value = cell$Association, cell_q = cell$QValue,
           cell_reason = if (payload$sig_tested && !is.finite(cell$QValue)) {
             words(heatmap_cell_test_reason(payload$test_plan, taxon, column))
           },
           cell_comparison = cell_comparison, q_cutoff = payload$q_cutoff,
           cell_mark = payload$show_marks && identical(cell$SigMark, "*"),
           cell_label = gsub("\n", " ", heatmap_legend_title(payload)),
           percent = cell_values_are_percent(payload), sig_tested = payload$sig_tested)
    }

    observeEvent(input$heatmap_cell, {
      hit_map <- heatmap_cell_bounds()
      req(hit_map, identical(hit_map$all_metadata, all_metadata_view()), identical(hit_map$tax_level, feature_level()))
      req(identical(hit_map$primary_group, input$group_var), identical(hit_map$secondary_group, secondary_var_resolved()))
      point <- input$heatmap_cell$coords_img
      req(length(point$x) == 1L, length(point$y) == 1L)
      for (bounds in hit_map$slices) {
        x <- (point$x - bounds$x[1L]) / diff(bounds$x)
        y <- (point$y - bounds$y[1L]) / diff(bounds$y)
        if (!all(is.finite(c(x, y))) || x < 0 || x >= 1 || y < 0 || y >= 1) next
        row <- bounds$rows[floor(y * length(bounds$rows)) + 1L]
        column <- bounds$columns[floor(x * length(bounds$columns)) + 1L]
        taxon <- if (hit_map$taxa_on_x_axis) column else row
        if (hit_map$all_metadata) {
          selected_metadata_cell(list(taxon = taxon, variable = if (hit_map$taxa_on_x_axis) row else column))
        } else {
          column <- if (hit_map$taxa_on_x_axis) row else column
          selected_comparison(build_comparison_preview(hit_map$comparison_payload, taxon, column))
        }
        break
      }
    })

    if (!is.null(comparison_input)) {
      mod_taxa_comparison_server(
        "taxon_comparison", model_data, meta_vars, plot_order = plot_order, functional = functional,
        preview = list(
          input = comparison_input,
          selection = reactive({
            req(!all_metadata_view())
            req(selected_comparison())
          })
        )
      )
    }

    output$taxon_comparison <- renderUI({
      if (all_metadata_view() || is.null(comparison_input)) return(NULL)
      comparison <- selected_comparison()
      if (is.null(comparison)) return(NULL)
      format_value <- function(value) if (is.finite(value)) format(value, digits = 4) else "Unavailable"
      value <- comparison$cell_value
      cell_value <- if (comparison$percent && is.finite(value)) {
        paste0(format_value(100 * value), "%")
      } else {
        format_value(value)
      }
      bracket_legend <- NULL
      if (isTRUE(comparison_input$show_p_val) && is.null(comparison$data$PreviewX)) {
        method <- comparison_input$p_adjust_method
        p_label <- switch(if (is.null(method)) "none" else method,
                          holm = "Holm-adjusted p", BH = "BH-adjusted p",
                          bonferroni = "Bonferroni-adjusted p", "Unadjusted p")
        bracket_legend <- tags$div(
          tags$strong("Preview brackets"), " · Pairwise tests · ",
          if (isTRUE(comparison_input$show_sig_as_marks)) {
            paste0(p_label, " · * < 0.05 · ** < 0.01 · *** < 0.001",
                   if (!isTRUE(comparison_input$show_sig_only)) " · ns ≥ 0.05")
          } else {
            paste("Numeric labels ·", p_label)
          },
          if (isTRUE(comparison_input$show_sig_only)) paste0(" · Only ", p_label, " < 0.05 is shown")
        )
      }
      cell_significance <- if (!comparison$sig_tested) {
        "Significance was not calculated."
      } else if (!is.finite(comparison$cell_q)) {
        paste(comparison$cell_comparison, "·", comparison$cell_reason)
      } else {
        meets_cutoff <- comparison$cell_q <= comparison$q_cutoff
        paste(comparison$cell_comparison, "· BH-adjusted q =", format_value(comparison$cell_q),
              "·", if (comparison$cell_mark) "* at FDR cutoff" else
                if (meets_cutoff) "Meets FDR cutoff" else "Above FDR cutoff",
              format_value(comparison$q_cutoff))
      }
      tags$div(
        class = "app-result-card heatmap-comparison-card",
        style = sprintf("width: %spx; max-width: 100%%; overflow-x: auto;", display_plot_width()),
        tags$div(
          class = "d-flex align-items-start justify-content-between gap-2",
          tags$h5(paste(words("Taxa Comparison"), comparison$taxon, sep = " \u2014 ")),
          heatmap_card_close_button(session$ns("close_taxon_comparison"), words("Close Taxa Comparison"))
        ),
        div(
          class = "taxa-plot-stage heatmap-comparison-stage",
          uiOutput(NS(session$ns("taxon_comparison"), "taxa_comparison_container"), class = "taxa-plot-container"),
          taxa_plot_loading(words("taxa comparison plot"))
        ),
        tags$div(
          class = "app-result-card",
          tags$h5("Significance legend"),
          bracket_legend,
          if (!comparison$by_sample) tags$div(tags$strong("Selected heatmap cell"), " · ", cell_significance),
          tags$div(sprintf("%s · %s = %s", comparison$column, comparison$cell_label, cell_value))
        ),
        uiOutput(NS(session$ns("taxon_comparison"), "taxa_detection_summary")),
        uiOutput(NS(session$ns("taxon_comparison"), "test_notices"))
      )
    })

    observeEvent(input$close_taxon_comparison, selected_comparison(NULL))
    observeEvent(input$close_metadata_cell_detail, selected_metadata_cell(NULL))

    output$metadata_cell_detail <- renderUI({
      if (!all_metadata_view()) return(NULL)
      payload <- corr_payload()
      cell <- selected_metadata_cell()
      if (is.null(cell)) return(tags$p("Click a cell to see its test and sample summary."))
      results <- payload$metadata_results
      row <- match(cell$taxon, rownames(results$values))
      test <- results$tests[[cell$variable]][[row]]
      group <- results$groups[[cell$variable]]
      prevalence <- identical(payload$run_settings$association_mode, "prevalence")
      format_stat <- function(value) if (is.finite(value)) format(value, digits = 4) else "Unavailable"
      summary <- if (is.factor(group)) {
        values <- results$values[row, ]
        keep <- is.finite(values) & !is.na(group)
        by_level <- split(values[keep], group[keep], drop = TRUE)
        percent <- prevalence || identical(payload$run_settings$transform_method, "tss")
        measure <- if (prevalence) "Detected (%)" else if (percent) "Mean relative abundance (%)" else "Mean CLR abundance"
        tagList(
          if (nlevels(group) == 2L) {
            effect_label <- if (prevalence) "Log odds ratio" else "Rank-biserial correlation"
            tags$p(sprintf("%s (%s vs %s): %s", effect_label, levels(group)[2L], levels(group)[1L], format_stat(test$effect)))
          },
          tags$table(class = "table table-condensed",
            tags$thead(tags$tr(tags$th("Level"), tags$th("Samples"), tags$th(measure))),
            tags$tbody(lapply(names(by_level), function(level) {
              measured <- by_level[[level]]
              tags$tr(tags$td(level), tags$td(length(measured)),
                      tags$td(format_stat(mean(measured) * if (percent) 100 else 1)))
            }))
          )
        )
      } else if (prevalence) {
        tagList(
          tags$p("Log odds ratio per standard deviation: ", format_stat(test$effect)),
          tags$p("Odds ratio per original unit: ", format_stat(exp(test$unit_effect)))
        )
      } else {
        tags$p("Correlation coefficient: ", format_stat(test$effect))
      }
      tags$div(class = "app-result-card",
        style = "overflow-x: auto;",
        tags$div(
          class = "d-flex align-items-start justify-content-between gap-2",
          tags$h5(paste(cell$taxon, "\u00d7", cell$variable)),
          heatmap_card_close_button(session$ns("close_metadata_cell_detail"), "Close cell details")
        ),
        tags$p(test$method, " \u00b7 Samples: ", test$n, " \u00b7 p: ", format_stat(test$p),
               " \u00b7 q: ", format_stat(results$q[cell$taxon, cell$variable])),
        if (!is.finite(test$p)) tags$p(
          tags$strong("Statistical Test Notice"), " ",
          if (!is.null(test$reason)) test$reason else words(heatmap_test_reason(results$values[row, ], group, prevalence))
        ),
        summary
      )
    })

    output$heatmap_status <- renderText({
      req(display_corr_payload())
      payload <- display_corr_payload()
      if (payload$run_settings$all_metadata) {
        settings <- payload$run_settings
        return(paste(c(
          paste0("Primary grouping variable: ", all_group_label),
          paste0("Metadata variables: ", ncol(payload$assoc_mat)),
          paste0(words("Taxonomic level: "), settings$tax_level),
          paste0("Mode: ", if (identical(settings$association_mode, "prevalence")) "Prevalence (detection)" else
                   paste(toupper(settings$transform_method), "abundance")),
          paste0("Heatmap scale: ", heatmap_legend_title(payload)),
          paste0("Valid tests: ", payload$n_tests),
          paste0("Cells with q \u2264 ", format(payload$q_cutoff), ": ", payload$n_sig),
          payload$sig_note
        ), collapse = "\n"))
      }
      by_sample <- isTRUE(payload$run_settings$samples)
      sample_detection <- by_sample && identical(input$association_mode, "prevalence")
      log_color <- identical(payload$run_settings$value_scale, "log_color")
      primary_group_label <- if (is.null(input$group_var) || !nzchar(input$group_var)) "(Not selected)" else input$group_var
      current_secondary_var <- secondary_var_resolved()
      secondary_group_label <- if (is.null(current_secondary_var)) "(None)" else current_secondary_var
      analysis_scope_label <- if (by_sample) {
        sample_axis <- if (taxa_on_x_axis()) "row" else "column"
        if (group_bars()) {
          paste("Each", sample_axis, "is one sample.", sample_bar_description(payload))
        } else if (is.null(payload$column_group)) {
          paste("Each", sample_axis, "is one sample. Primary groups define panels.")
        } else {
          paste("Each", sample_axis, "is one sample. Primary groups define panels with labeled secondary subpanels.")
        }
      } else if (is.null(current_secondary_var)) {
        "Primary groups are used directly."
      } else if (!is.null(payload$column_panels)) {
        "Secondary groups are analyzed separately within each displayed primary group."
      } else {
        "All primary levels are pooled for the continuous secondary variable."
      }
      analyzed_group_levels <- if (ncol(payload$assoc_mat) > 1) {
        paste(colnames(payload$assoc_mat), collapse = ", ")
      } else {
        colnames(payload$assoc_mat)[1]
      }
      test_method_label <- if (identical(input$group_type, "continuous")) {
        if (identical(input$association_mode, "prevalence")) {
          words("Point-biserial correlation test (binary taxa vs continuous group) + BH correction")
        } else {
          paste0("Correlation test (", tools::toTitleCase(input$corr_method), ") + BH correction")
        }
      } else if (identical(input$group_type, "categorical")) {
        if (identical(input$association_mode, "prevalence")) {
          words("One-vs-rest Fisher exact test (taxa presence x group) + BH correction")
        } else {
          words("One-vs-rest Wilcoxon rank-sum test (taxa x group) + BH correction")
        }
      } else {
        if (identical(input$association_mode, "prevalence")) {
          "Auto: continuous uses point-biserial test, categorical uses one-vs-rest Fisher exact + BH correction"
        } else {
          "Auto: continuous uses correlation test, categorical uses one-vs-rest Wilcoxon + BH correction"
        }
      }
      n_taxa_display <- if (length(input$selected_taxa) > 0) {
        length(intersect(input$selected_taxa, rownames(payload$assoc_mat)))
      } else {
        payload$n_taxa
      }
      paste(
        c(
          paste0("Column view: ", if (by_sample) "Individual Samples" else "Group Summary"),
          paste0("Association type: ", payload$assoc_type),
          paste0("Primary group variable: ", primary_group_label),
          paste0("Secondary group variable: ", secondary_group_label),
          paste0("Current analysis scope: ", analysis_scope_label),
          if (!by_sample) paste0("Analyzed group levels/axis: ", analyzed_group_levels) else NULL,
          paste0("Samples used: ", payload$n_samples),
          paste0(words("Taxa shown: "), n_taxa_display),
          paste0("Association mode: ", if (identical(input$association_mode, "prevalence")) "Prevalence-based (binary)" else "Abundance-based"),
          paste0("Transform: ", if (identical(input$association_mode, "prevalence")) "Not applied (binary prevalence)" else if (identical(input$transform_method, "clr")) "CLR" else "TSS"),
          if (!by_sample) paste0("Method: ", if (identical(input$association_mode, "prevalence")) "Pearson/phi for correlation context" else tools::toTitleCase(input$corr_method)) else NULL,
          paste0(
            "Heatmap scale: ",
            if (sample_detection) {
              "Binary detection (0 = absent, 1 = present)"
            } else if (identical(input$association_mode, "prevalence")) {
              "Raw (delta prevalence for categorical groups)"
            } else if (length(tss_value_scale_label(payload))) {
              tss_value_scale_label(payload)
            } else if (identical(input$value_scale, "zscore")) {
              words("Z-score (by taxa)")
            } else {
              "Raw"
            }
          ),
          paste0("Color palette: ", heatmap_palette()$label),
          if (sample_detection) {
            "Color scale: absent to present"
          } else if (log_color) {
            "Color scale: logarithmic relative abundance (%) with a separate color for 0%"
          } else if (cell_values_are_percent(payload)) {
            if (by_sample) "Color scale: zero to maximum relative abundance" else
              "Color scale: zero to maximum mean relative abundance"
          } else if (length(tss_value_scale_label(payload))) {
            "Color scale: zero to maximum transformed value"
          } else {
            "Color scale: symmetric around zero (automatic)"
          },
          paste0("Plot width (px): ", plot_dims_px()$preferred_width_px),
          paste0("Plot height (px): ", plot_dims_px()$height_px),
          if (!by_sample) paste0("Significance marks: ", if (isTRUE(input$show_significance_marks)) "Shown" else "Hidden") else NULL,
          paste0("Cell values: ", if (isTRUE(input$show_cell_values)) "Shown" else "Hidden"),
          if (!by_sample) paste0("Significance filter: ", if (isTRUE(input$apply_sig_filter)) "On" else "Off") else NULL,
          if (payload$sig_tested) paste0("Significance test method: ", test_method_label) else NULL,
          if (!by_sample) paste0("FDR cutoff (q): ", format(as.numeric(input$q_cutoff), digits = 3)) else NULL,
          if (payload$sig_tested) paste0("Significance note: ", payload$sig_note) else
            if (by_sample) "Significance tests do not apply to individual sample values." else "Significance tests not run.",
          if (payload$sig_tested) paste0("Significance tests: ", payload$n_tests) else NULL,
          if (payload$sig_tested) paste0("Significant cells: ", payload$n_sig) else NULL,
          paste0(words("Taxonomic level: "), feature_level()),
          if (!by_sample && identical(analysis_target(), "taxa_group")) paste0("Group type: ", tools::toTitleCase(input$group_type)) else NULL,
          if (identical(analysis_target(), "taxa_group")) {
            paste0(
              "Group variable: ",
              if (!is.null(current_secondary_var)) current_secondary_var else input$group_var
            )
          } else {
            NULL
          }
        ),
        collapse = "\n"
      )
    })

    output$heatmap_status_box <- renderUI({
      tags$div(
        class = "app-result-card app-status-card",
        verbatimTextOutput(session$ns("heatmap_status"))
      )
    })

    output$heatmap_legend_box <- renderUI({
      req_plot_legend_tab(session, if (functional) "Functional Association Heatmap" else if (shotgun) "Shotgun Association Heatmap" else "Association Heatmap")
      payload <- display_corr_payload()
      tags$div(
        style = "min-width: 0; height: auto;",
        tags$div(
          class = "app-legend-text", style = "white-space: normal; overflow-wrap: anywhere;",
          heatmap_figure_legend(payload)
        )
      )
    })
    outputOptions(output, "heatmap_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$heatmap_status_separator <- renderUI({
      tags$hr(class = "app-result-separator")
    })

    heatmap_figure_legend <- function(payload) {
      settings <- payload$run_settings
      by_sample <- isTRUE(settings$samples)
      assoc_type_label <- if (!is.null(payload) && "assoc_type" %in% names(payload)) payload$assoc_type else "N/A"
      significance_text <- NULL
      if (payload$sig_tested) {
        significance_text <- payload$sig_note
        if (payload$show_marks) {
          significance_text <- paste0(
            "An asterisk (*) marks a cell with a Benjamini-Hochberg (BH) adjusted p-value (q) at or below ",
            format(payload$q_cutoff), ". ", significance_text
          )
        }
      }
      if (payload$sig_tested && isTRUE(input$apply_sig_filter)) {
        significance_text <- paste0(
          significance_text,
          " Cells above the FDR cutoff (q = ", format(payload$q_cutoff),
          ") and cells without a valid q-value are masked."
        )
      }
      current_secondary_var <- secondary_var_resolved()
      group_label <- if (!is.null(current_secondary_var)) {
        current_secondary_var
      } else if (is.null(input$group_var) || !nzchar(input$group_var)) {
        "selected group variable"
      } else {
        input$group_var
      }
      title_text <- "Association heatmap"
      log_color <- identical(settings$value_scale, "log_color")
      transformed_tss <- length(tss_value_scale_label(payload)) > 0L
      tss_description <- if (transformed_tss) {
        quantity <- if (by_sample) "sample relative abundance" else "mean relative abundance within each group"
        if (identical(payload$run_settings$value_scale, "hellinger")) {
          paste0("Colors show the square root of ", quantity, " expressed as a proportion.")
        } else {
          paste0("Colors show log10(x + 1), where x is ", quantity, " expressed as a percentage.")
        }
      }
      body_text <- if (settings$all_metadata) {
        axis_text <- if (taxa_on_x_axis()) "Each row represents a metadata variable." else
          "Each column represents a metadata variable."
        if (payload$metadata_effect_color) {
          effect_text <- if (identical(settings$association_mode, "prevalence")) {
            "Colors show log odds ratios per standard deviation of a continuous variable or for a two-level comparison."
          } else {
            "Colors show correlations for continuous variables or rank-biserial correlations for two-level comparisons."
          }
          paste(axis_text, effect_text, "Cell details identify the reference level for each comparison.",
                "Gray marks unavailable effects, variables with three or more levels, or cells hidden by the FDR mask.")
        } else {
          paste(axis_text, "Darker colors indicate smaller adjusted p-values.",
                "Gray cells indicate unavailable results or results hidden by the FDR mask.")
        }
      } else if (by_sample) {
        measurement <- if (identical(settings$association_mode, "prevalence")) {
          words("Cell color shows whether the taxon was detected in that sample.")
        } else if (identical(settings$value_scale, "zscore")) {
          words("Cell color shows the abundance Z-score for each taxon across the included samples.")
        } else if (cell_values_are_percent(payload)) {
          "Cell color shows relative abundance in that sample."
        } else if (transformed_tss) {
          tss_description
        } else {
          "Cell color shows CLR-transformed abundance in that sample."
        }
        paste(
          paste("Each", if (taxa_on_x_axis()) "row" else "column", "is one sample."),
          if (isTRUE(plot_dims_px()$sample_label_stride > 1L)) {
            "Sample IDs are shown at intervals to fit the available space."
          } else {
            "Samples are labeled by SampleID."
          },
          if (group_bars()) sample_bar_description(payload) else paste0("Panels show ", settings$group_var, " groups."),
          if (!group_bars() && !is.null(payload$column_group)) paste0("Labeled subpanels show ", payload$column_group, " groups within each panel.") else "",
          measurement,
          if (group_bars()) "Gray cells mark unavailable values." else "Panels share the same color scale. Gray marks unavailable values."
        )
      } else if (!is.null(payload$column_panels)) {
        cell_summary <- if (identical(input$association_mode, "prevalence")) {
          "Each cell shows the difference in prevalence between the indicated secondary group and the other secondary groups in that panel."
        } else if (cell_values_are_percent(payload)) {
          "Each cell shows the mean relative abundance for that secondary group."
        } else if (transformed_tss) {
          tss_description
        } else {
          paste0(
            "Each cell summarizes the mean ", toupper(input$transform_method),
            "-transformed abundance for that secondary group.",
            if (identical(input$value_scale, "zscore")) words(" Values are standardized by taxon across the displayed panels.") else ""
          )
        }
        paste0(
          "Panels represent ", input$group_var, ", and ", if (taxa_on_x_axis()) "rows" else "columns",
          " within each panel represent ",
          group_label, ". ", cell_summary,
          " Panels share the same color scale. Gray marks unavailable or masked values."
        )
      } else if (cell_values_are_percent(payload)) {
        paste0("Cells show mean relative abundance by ", group_label,
               if (log_color) "." else ". The color scale starts at zero and ends at the highest displayed mean.")
      } else if (transformed_tss) {
        tss_description
      } else if (identical(input$association_mode, "prevalence")) {
        paste0(
          "Cells represent presence/absence-based association values at ",
          (if (functional) feature_level() else tolower(feature_level())),
          words(" level. Taxa abundance is binarized to prevalence (0/1). For categorical groups, cell values are delta prevalence (in-group minus out-group). Color indicates direction and magnitude, with value scale fixed to raw values"),
          ". Group variable is ",
          group_label,
          ". Association type: ",
          assoc_type_label,
          "."
        )
      } else {
        transform_desc <- if (identical(input$value_scale, "zscore")) {
          if (identical(input$transform_method, "clr")) {
            "CLR-transformed abundance with row-wise z-score scaling"
          } else {
            "TSS-transformed abundance with row-wise z-score scaling"
          }
        } else {
          paste0(toupper(input$transform_method), " transformed abundance")
        }
        paste0(
          words("Cells represent taxa-to-group association values at "),
          (if (functional) feature_level() else tolower(feature_level())),
          " level. The analysis uses ",
          transform_desc,
          " and ",
          tools::toTitleCase(input$corr_method),
          " statistics. Color indicates association direction and magnitude, with value scale set to ",
          if (identical(input$value_scale, "zscore")) "row-wise z-score" else "raw association value",
          ". Group variable is ",
          group_label,
          ". Association type: ",
          assoc_type_label,
          "."
        )
      }
      tags$div(
        tags$div(class = "app-legend-title", title_text),
        tags$div(
          style = "white-space: normal; overflow-wrap: anywhere;",
          tags$div(body_text),
          if (log_color) {
            tags$div("Positive relative abundances use a logarithmic color scale labeled in percentages. A separate swatch marks 0%.")
          },
          if (length(input$selected_taxa) == 0L) {
            tags$div(
              paste(words("If more taxa pass the prevalence filter than the Max Taxa limit, taxa are selected by highest total"),
                    if (shotgun) "abundance" else "count", "across all included samples before transformation.")
            )
          },
          if (isTRUE(input$show_cell_values)) {
            tags$div(
              if (log_color) {
                "Cell labels show relative abundance as percentages to three significant digits."
              } else if (cell_values_are_percent(payload)) {
                if (by_sample) "Cell labels show sample relative abundance as a percentage, rounded to one decimal place." else
                  "Cell labels show mean relative abundance as a percentage, rounded to one decimal place."
              } else {
                "Cell labels show the plotted values rounded to one decimal place."
              }
            )
          },
          if (!is.null(significance_text)) tags$div(style = "margin-top: 4px;", significance_text)
        )
      )
    }

    output$download_heatmap_png <- downloadHandler(
      filename = function() {
        if (all_metadata_view()) return(paste0(if (functional) "functional_", "association_heatmap_all_metadata_", Sys.Date(), ".png"))
        paste0(
          if (functional) "functional_",
          "association_heatmap_",
          if (functional) "group" else analysis_target(),
          "_",
          if (identical(input$transform_method, "clr")) "clr" else "tss",
          "_",
          input$corr_method,
          "_",
          Sys.Date(),
          ".png"
        )
      },
      content = function(file) {
        req(display_corr_payload())
        dims <- plot_dims_px()
        dpi_val <- 300
        grDevices::png(
          filename = file,
          width = dims$width_px / heatmap_display_dpi,
          height = dims$height_px / heatmap_display_dpi,
          units = "in",
          res = dpi_val,
          bg = "white"
        )
        on.exit(grDevices::dev.off(), add = TRUE)
        draw_heatmap()
      }
    )

    output$download_corr_tsv <- downloadHandler(
      filename = function() {
        paste0(if (functional) "functional_", "association_matrix_", if (all_metadata_view()) "all_metadata" else if (functional) "group" else analysis_target(),
               "_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        payload <- display_corr_payload()
        export_mat <- if (payload$run_settings$all_metadata) corr_payload()$assoc_mat else payload$assoc_mat
        mat_df <- as.data.frame(export_mat, stringsAsFactors = FALSE)
        mat_df <- cbind(Taxon = rownames(mat_df), mat_df, stringsAsFactors = FALSE)
        names(mat_df)[1L] <- words("Taxon")
        utils::write.table(mat_df, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
      }
    )

  })
}
