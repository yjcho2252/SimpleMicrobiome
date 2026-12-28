beta_display_defaults <- list(
  plot_width_px = 700, plot_height_px = 500, base_size = 14, dot_size = 5,
  primary_color_palette = "set2",
  show_dot_outline = TRUE, show_marginal_density = FALSE, density_group = "primary",
  show_ellipses = FALSE, show_group_hulls = FALSE, show_centroid_lines = FALSE,
  connect_subject_samples = FALSE, show_centroids = FALSE, show_sample_names = FALSE,
  sample_color_by = "none", sample_alpha_metric = "Shannon",
  x_min = NA_real_, x_max = NA_real_, y_min = NA_real_, y_max = NA_real_
)

beta_display_preset_1 <- list(
  base_size = 16, show_centroids = TRUE, dot_size = 1, show_dot_outline = FALSE,
  show_centroid_lines = TRUE, show_group_hulls = TRUE, show_marginal_density = TRUE
)

## UI
mod_beta_ui <- function(id, shotgun = FALSE) {
  ns <- NS(id)
  defaults <- beta_display_defaults
  tagList(
    plot_scroll_layout(
      sidebarPanel(
        width = 2,
        h4(icon("project-diagram"), "Beta Diversity"),
        hr(),
        
        selectInput(ns("primary_group_var"), "Primary Variable (Color)", choices = character(0), selected = NULL),
        selectInput(ns("secondary_group_var"), "Secondary Variable (Shape)", choices = c("None"), selected = "None"),
        hr(),
        h4(icon("sliders"), "Module Settings"),
        selectInput(ns("analysis_method"), "Analysis Method",
                    choices = c("PCoA", "NMDS", "Dissimilarity"), selected = "PCoA"),
        conditionalPanel(
          "input.analysis_method === 'Dissimilarity'", ns = ns,
          selectInput(ns("distance_display"), "Display",
                      c("Within & Between" = "both", "Within only" = "within", "Between only" = "between"))
        ),
        tags$script(HTML(sprintf("
          $(document).on('shiny:inputchanged', function(e) {
            if (e.name !== '%s') return;
            const distances = e.value === 'Dissimilarity';
            const sidebar = document.getElementById(e.name).closest('.well');
            sidebar.querySelectorAll('.beta-ordination-only').forEach(function(panel) {
              panel.inert = distances;
              panel.style.opacity = distances ? '0.5' : '';
            });
            $('#%s-label').text(distances ? 'Primary Variable (Groups)' : 'Primary Variable (Color)');
            $('#%s-label').text(distances ? 'Secondary Variable (Facets)' : 'Secondary Variable (Shape)');
          });
        ", ns("analysis_method"), ns("primary_group_var"), ns("secondary_group_var")))),
        selectInput(
          ns("distance_metric"),
          "Distance Metric",
          choices = profile_diversity_methods(shotgun)$beta,
          selected = "bray"
        ),
        selectInput(
          ns("beta_tax_level"),
          "Taxonomic Level",
          choices = if (shotgun) NULL else c("ASV" = "ASV", "Species" = "Species", "Genus" = "Genus"),
          selected = "ASV"
        ),
        uiOutput(ns("subject_id_selector")),
        hr(),
        h4(icon("flask"), "Advanced Analysis"),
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
          class = "beta-ordination-only",
          tags$summary(strong("EnvFit")),
          br(),
          uiOutput(ns("envfit_var_selector")),
          selectizeInput(
            ns("envfit_taxa_vars"),
            "Additional Taxa Abundance Variables (Optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = "Select taxa to include as EnvFit variables",
              plugins = list("remove_button")
            )
          ),
          checkboxInput(ns("envfit_only_sig"), "Show Only Significant Vectors", value = TRUE),
          numericInput(ns("envfit_p_cutoff"), "p-value Cutoff", value = 0.05, min = 0.001, max = 1, step = 0.01),
          checkboxInput(ns("show_envfit_vectors"), "Overlay EnvFit Vectors on Plots", value = TRUE),
          actionButton(ns("run_envfit"), "Run EnvFit", class = "btn-secondary btn-sm"),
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
          tags$summary(strong("BIOENV")),
          br(),
          selectizeInput(
            ns("bioenv_vars"), "Numeric Metadata Variables", choices = NULL, multiple = TRUE,
            options = list(
              maxItems = 10L,
              placeholder = "Select up to 10 variables",
              plugins = list("remove_button")
            )
          ),
          numericInput(ns("bioenv_max_size"), "Maximum Variables per Combination",
                       value = 4, min = 1, max = 10, step = 1),
          actionButton(ns("run_bioenv"), "Run BIOENV", class = "btn-secondary btn-sm")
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
            actionButton(ns("run_clustering"), "Run Clustering", class = "btn-secondary btn-sm"),
            actionButton(ns("apply_cluster_metadata"), "Add Clusters Metadata",
                         class = "btn-secondary btn-sm"),
            downloadButton(ns("download_updated_metadata"), "Download Metadata",
                           class = "btn-secondary btn-sm")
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
        display_options_grid(
          numericInput(ns("plot_width_px"), "Plot Width (px)", value = defaults$plot_width_px, min = 300, max = 1500, step = 50),
          numericInput(ns("plot_height_px"), "Plot Height (px)", value = defaults$plot_height_px, min = 300, max = 1500, step = 50)
        ),
        display_options_grid(
          numericInput(ns("base_size"), "Base Font Size", value = defaults$base_size, min = 6, max = 30, step = 1),
          tags$div(
            conditionalPanel("input.analysis_method !== 'Dissimilarity'", ns = ns,
              numericInput(ns("dot_size"), "Dot Size", value = defaults$dot_size, min = 0.5, max = 10, step = 0.5)),
            conditionalPanel("input.analysis_method === 'Dissimilarity'", ns = ns,
              numericInput(ns("distance_dot_size"), "Dot Size (0 = Auto)", value = 0, min = 0, max = 10, step = 0.5))
          )
        ),
        display_options_grid(
          selectInput(ns("primary_color_palette"), "Color Palette", group_plot_palettes,
                      selected = defaults$primary_color_palette),
          selectInput(ns("display_preset"), "Preset",
                      choices = c("Default" = "default", "Preset-1" = "preset-1", "Custom" = "custom"))
        ),
        display_options_end(
          tags$div(
            class = "display-options-stack",
            tags$details(
              class = "beta-ordination-only",
              tags$summary(strong("Plot Overlays & Annotations")),
              br(),
              checkboxInput(ns("show_dot_outline"), "Dot Outline", value = defaults$show_dot_outline),
              checkboxInput(ns("show_marginal_density"), "Marginal Density", value = defaults$show_marginal_density),
              conditionalPanel(
                "input.show_marginal_density", ns = ns,
                selectInput(ns("density_group"), "Density Group",
                            choices = c("Primary" = "primary", "Secondary" = "secondary"),
                            selected = defaults$density_group)
              ),
              display_options_grid(
                checkboxInput(ns("show_ellipses"), "Group Ellipses", value = defaults$show_ellipses),
                checkboxInput(ns("show_group_hulls"), "Group Hulls", value = defaults$show_group_hulls),
                columns = "minmax(0, 1.15fr) minmax(0, 1fr)"
              ),
              checkboxInput(ns("show_centroid_lines"), "Sample-to-Centroid Lines", value = defaults$show_centroid_lines),
              display_options_grid(
                checkboxInput(ns("show_centroids"), "Centroids", value = defaults$show_centroids),
                checkboxInput(ns("show_sample_names"), "Sample Names", value = defaults$show_sample_names),
                columns = "minmax(0, 1fr) minmax(0, 1.15fr)"
              ),
              checkboxInput(ns("connect_subject_samples"), "Within-Subject Lines", value = defaults$connect_subject_samples)
            ),
            tags$details(
              class = "beta-ordination-only",
              tags$summary(strong("Sample Color Overlay")),
              br(),
              selectInput(
                ns("sample_color_by"), "Color by",
                choices = c("None" = "none", "Alpha Diversity" = "alpha",
                            "Taxon Relative Abundance" = "taxon"),
                selected = defaults$sample_color_by
              ),
              conditionalPanel(
                condition = sprintf("input['%s'] == 'alpha'", ns("sample_color_by")),
                selectInput(
                  ns("sample_alpha_metric"), "Alpha Metric",
                  choices = c("Shannon", "Observed", if (!shotgun) "Chao1", "Simpson (1-D)" = "Simpson"),
                  selected = defaults$sample_alpha_metric
                )
              ),
              conditionalPanel(
                condition = sprintf("input['%s'] == 'taxon'", ns("sample_color_by")),
                uiOutput(ns("sample_color_tax_rank_ui")),
                selectizeInput(
                  ns("sample_color_taxon"), "Taxon", choices = NULL,
                  options = list(dropdownParent = "body", plugins = list("auto_position"))
                )
              )
            ),
            uiOutput(ns("primary_color_controls")),
            tags$details(
              class = "beta-ordination-only",
              tags$summary(strong("Axis Limits")),
              br(),
              display_options_grid(
                numericInput(ns("x_min"), "X-Axis Min", value = defaults$x_min),
                numericInput(ns("x_max"), "X-Axis Max", value = defaults$x_max)
              ),
              display_options_grid(
                numericInput(ns("y_min"), "Y-Axis Min", value = defaults$y_min),
                numericInput(ns("y_max"), "Y-Axis Max", value = defaults$y_max)
              )
            )
          )
        ),
        h5(icon("download"), "Download"),
        tags$div(
          style = "display: flex; gap: 4px; align-items: center; flex-wrap: nowrap;",
          downloadButton(
            ns("download_beta_plot"),
            "Plot (PNG)",
            class = "app-download-pair"
          )
        )
      ),
      
      mainPanel(
        width = 10,
        h4(if (shotgun) "Shotgun Beta Diversity" else "Beta Diversity"),
        if (shotgun) uiOutput(ns("shotgun_info")),
        plot_data_wait_view(ns,
          tags$div(
            id = ns("beta_tab_container"),
            style = "max-width: 100%;",
            conditionalPanel(
              "input.analysis_method === 'Dissimilarity'", ns = ns,
              diversity_plot_stage(ns, "distance_plot_stage", "distance_plot_ui", "Dissimilarity plot", 700, 500)
            ),
            conditionalPanel(
              "input.analysis_method === 'PCoA'", ns = ns,
              diversity_plot_stage(ns, "pcoa_plot_stage", "pcoa_plot_ui", "PCoA plot", 700, 500)
            ),
            conditionalPanel(
              "input.analysis_method === 'NMDS'", ns = ns,
              diversity_plot_stage(ns, "nmds_plot_stage", "nmds_plot_ui", "NMDS plot", 700, 500),
              tags$div(
                style = "margin-top: 12px; display: flex; gap: 10px; align-items: center;",
                actionButton(
                  ns("redraw_nmds"),
                  "Re-run NMDS",
                  style = "width: 150px; height: 32px; padding: 3px 8px;"
                )
              )
            )
          ),
          plot_legend_output(ns, "beta_legend_box", c("pcoa_plot_out", "nmds_plot_out", "distance_plot_out")),

          uiOutput(ns("beta_results_separator")),
          uiOutput(ns("beta_results_boxes")),
          with_plot_loading_message(uiOutput(ns("bioenv_results_ui")), "BIOENV results")
        )
      )
    )
  )
}

beta_sample_means <- function(distance, metadata, primary, secondary, subject, display, order_config) {
  ids <- attr(distance, "Labels")
  validate(need(length(ids) > 1 && all(ids %in% rownames(metadata)),
                "Sample IDs in the distance matrix must match the metadata."))
  meta <- metadata[ids, , drop = FALSE]
  group <- plot_order_factor(meta[[primary]], primary, order_config)
  strata <- if (is.null(secondary)) factor(rep("All", length(ids))) else
    plot_order_factor(meta[[secondary]], secondary, order_config)
  valid <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
  eligible <- valid(group) & valid(strata)
  # A dist object stores the lower triangle column by column, without the diagonal.
  n <- length(ids)
  i <- rep.int(seq_len(n - 1L), rev(seq_len(n - 1L)))
  j <- i + sequence(rev(seq_len(n - 1L)))
  keep <- eligible[i] & eligible[j] & strata[i] == strata[j] & is.finite(distance)
  if (!is.null(subject)) {
    matched <- as.character(meta[[subject]])
    keep <- keep & valid(matched)[i] & matched[i] == matched[j]
  }
  same <- group[i] == group[j]
  if (display == "within") keep <- keep & same
  if (display == "between") keep <- keep & !same
  k <- which(keep)
  validate(need(length(k) > 0L, "No eligible sample pairs. Check Display, groups, facets and matching IDs."))
  # Each eligible distance contributes once to each endpoint's mean.
  # Keep target groups separate so A vs B and A vs C have distinct means for A.
  endpoints <- data.frame(
    sample_index = c(i[k], j[k]),
    target = as.integer(group[c(j[k], i[k])]),
    value = rep(as.numeric(distance)[k], 2L)
  )
  means <- dplyr::summarise(
    dplyr::group_by(endpoints, sample_index, target),
    Distance = mean(value), .groups = "drop"
  )
  sample_index <- means$sample_index
  a <- as.integer(group[sample_index])
  b <- means$target
  left <- pmin(a, b)
  right <- pmax(a, b)
  keys <- paste(left, right)
  distinct <- !duplicated(keys)
  idx <- data.frame(left = left[distinct], right = right[distinct])
  idx <- idx[order(idx$left, idx$right), ]
  first <- levels(group)[idx$left]
  labels <- ifelse(idx$left == idx$right, first, paste(first, "vs", levels(group)[idx$right]))
  data.frame(
    SampleID = ids[sample_index],
    Distance = means$Distance,
    Panel = factor(ifelse(a == b, "Within-group", "Between-group"),
                   levels = c("Within-group", "Between-group")),
    Stratum = strata[sample_index],
    Comparison = factor(keys, levels = paste(idx$left, idx$right), labels = make.unique(labels)),
    GroupLeft = levels(group)[left],
    GroupRight = levels(group)[right]
  )
}

beta_mean_plot <- function(means, colors, metric, level, base_size, dot_size, faceted) {
  if (dot_size == 0) {
    largest <- max(dplyr::count(means, Stratum, Comparison)$n)
    dot_size <- max(0.5, min(4, 24 / sqrt(largest)))
  }
  pairs <- means[!duplicated(means$Comparison), ]
  left <- colors[pairs$GroupLeft]
  right <- colors[pairs$GroupRight]
  # Average RGB channels once per comparison, including identical within-group colors.
  channels <- (grDevices::col2rgb(left) + grDevices::col2rgb(right)) / 2
  fills <- grDevices::rgb(t(channels) / 255)
  names(fills) <- as.character(pairs$Comparison)
  ggplot2::ggplot(means, ggplot2::aes(Comparison, Distance, fill = Comparison)) +
    ggplot2::geom_boxplot(color = "black", outlier.shape = NA, alpha = 0.7, box.linewidth = 0.45) +
    ggplot2::geom_point(
      ggplot2::aes(fill = ggplot2::stage(start = Comparison, after_scale = colorspace::darken(fill, 0.25))),
      position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 42),
      shape = 21, colour = "white", stroke = 0.25, alpha = 0.8, size = dot_size
    ) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") +
    ggplot2::facet_grid(if (faceted) Stratum ~ Panel else . ~ Panel, scales = "free_x", space = "free_x") +
    ggplot2::labs(title = paste0("Dissimilarity (", level, " Level)"), x = NULL,
                  y = paste("Mean", metric, if (metric == "Bray-Curtis") "dissimilarity" else "distance")) +
    ggplot2::theme_bw(base_size = base_size) +
    plot_axis_label_theme(base_size, 14) + plot_title_theme(base_size) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1))
}

## Server
mod_beta_server <- function(id, ps_obj, meta_cols, plot_order = function() NULL,
                            full_metadata, apply_metadata_column, shotgun = FALSE) {
  moduleServer(id, function(input, output, session) {
    tab <- if (shotgun) "Shotgun Beta Diversity" else "Beta Diversity"
    if (shotgun) ps_obj <- shotgun_diversity_input(ps_obj, input, output, session, "beta_tax_level")
    register_plot_data_wait(output, ps_obj, "beta diversity plot")
    group_color_revision <- reactiveVal(0L)
    pending_display_preset <- reactiveVal(NULL)
    presets <- list(default = beta_display_defaults, `preset-1` = beta_display_preset_1)
    observeEvent(input$display_preset, {
      settings <- presets[[input$display_preset]]
      pending_display_preset(if (is.null(settings)) NULL else input$display_preset)
      req(!is.null(settings))
      for (id in names(settings)) {
        value <- settings[[id]]
        if (is.logical(value)) {
          updateCheckboxInput(session, id, value = value)
        } else if (is.numeric(value)) {
          updateNumericInput(session, id, value = if (is.na(value)) "" else value)
        } else {
          updateSelectInput(session, id, selected = value)
        }
      }
      if (identical(input$display_preset, "default")) {
        if (!shotgun) updateSelectInput(session, "sample_color_tax_rank", selected = "ASV")
        updateSelectizeInput(session, "sample_color_taxon", selected = character(0))
        group_color_revision(group_color_revision() + 1L)
      }
    }, ignoreInit = TRUE)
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
      prefix <- "primary_color_"
      if (group_color_revision() > 0L) {
        prefix <- paste0(prefix, group_color_revision(), "_")
      }
      if (length(palette) == 1L && palette %in% group_plot_palettes && palette != "set2") {
        return(paste0(prefix, palette, "_", index))
      }
      paste0(prefix, index)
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
          "Shiny.setInputValue('%s', this.value)",
          input_id_ns
        )
        
        tagList(
          tags$label(`for` = input_id_ns, paste0("Color - ", lvl)),
          tags$input(
            id = input_id_ns,
            type = "color",
            value = group_info$colors[[lvl]],
            style = "width: 100%; height: 40px; padding: 2px;",
            onchange = shiny_set_value_js
          )
        )
      })
      
      tags$details(
        tags$summary(strong("Primary Group Colors")),
        br(),
        tagList(controls)
      )
    })
    
    # The sidebar hides empty outputs until their controls have rendered.
    outputOptions(output, "primary_color_controls", suspendWhenHidden = FALSE)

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

    display_values <- reactive({
      keys <- names(beta_display_defaults)
      setNames(lapply(keys, function(id) input[[id]]), keys)
    })
    custom_group_colors <- reactive({
      tryCatch(
        !identical(tolower(primary_color_map()), tolower(default_group_colors()$colors)),
        shiny.silent.error = function(e) FALSE
      )
    })
    observeEvent(list(display_values(), custom_group_colors(), pending_display_preset()), {
      selected <- input$display_preset
      req(selected, selected != "custom")
      settings <- presets[[selected]]
      current <- display_values()
      matches <- vapply(names(settings), function(id) {
        expected <- settings[[id]]
        actual <- current[[id]]
        if (is.null(actual)) return(TRUE)
        isTRUE(all.equal(actual, expected))
      }, logical(1))
      matches_preset <- all(matches) && (selected != "default" || !custom_group_colors())
      # Input updates are sent to the browser before the new values return to Shiny.
      if (identical(pending_display_preset(), selected)) {
        if (matches_preset) pending_display_preset(NULL)
      } else if (!matches_preset) {
        updateSelectInput(session, "display_preset", selected = "custom")
      }
    }, ignoreInit = TRUE)
    
    plot_shape_var <- reactive({
      if (secondary_group_var() == "None") NULL else secondary_group_var()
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

    observe({
      ps <- tryCatch(ps_normalized_local(), shiny.silent.error = function(e) NULL)
      taxa_choices <- character(0)
      if (!is.null(ps)) {
        otu_mat <- as(phyloseq::otu_table(ps), "matrix")
        totals <- if (phyloseq::taxa_are_rows(ps)) {
          rowSums(otu_mat, na.rm = TRUE)
        } else {
          colSums(otu_mat, na.rm = TRUE)
        }
        taxa_choices <- names(totals)[order(totals, decreasing = TRUE)]
      }

      updateSelectizeInput(
        session,
        "envfit_taxa_vars",
        choices = taxa_choices,
        selected = character(0),
        server = TRUE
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
      ranks <- if (shotgun) input$beta_tax_level else c("ASV", intersect(c("Species", "Genus"), colnames(taxonomy)))
      selectInput(session$ns("sample_color_tax_rank"), "Taxonomic Level", choices = ranks)
    })

    sample_color_tax_counts <- queued_analysis("Beta Diversity / Taxon abundance", function() {
      require_analysis_queue_tab(session, tab)
      req(sample_color_mode() == "taxon", ps_obj(), input$sample_color_tax_rank)
      if (shotgun) req(input$sample_color_tax_rank == input$beta_tax_level)
      list(ps = ps_obj(), rank = input$sample_color_tax_rank, shotgun = shotgun)
    }, function(request) {
      ps <- request$ps
      counts <- as(phyloseq::otu_table(ps), "matrix")
      if (!phyloseq::taxa_are_rows(ps)) {
        counts <- t(counts)
      }
      rank <- request$rank
      if (isTRUE(request$shotgun)) {
        names_at_rank <- as(phyloseq::tax_table(ps), "matrix")[rownames(counts), rank]
        repeated <- duplicated(names_at_rank) | duplicated(names_at_rank, fromLast = TRUE)
        names_at_rank[repeated] <- rownames(counts)[repeated]
        rownames(counts) <- names_at_rank
        return(counts)
      }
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
    },
    helpers = list(apply_disambiguated_taxrank = apply_disambiguated_taxrank))

    observe({
      counts <- sample_color_tax_counts()
      choices <- sort(rownames(counts))
      updateSelectizeInput(session, "sample_color_taxon",
                           choices = c("Choose a taxon" = "", choices), selected = "", server = TRUE)
    })

    # Every metric is computed once, so switching the Alpha Metric does not rerun rarefaction.
    sample_color_richness <- if (shotgun) reactive({
      shotgun_alpha_metrics(ps_obj())
    }) else queued_analysis("Beta Diversity / Sample richness", function() {
      require_analysis_queue_tab(session, "Beta Diversity")
      list(ps = req(ps_obj()))
    }, function(request) {
      ps <- request$ps
      depth <- min(phyloseq::sample_sums(ps), 100000)
      if (!is.finite(depth) || depth <= 0) {
        return(NULL)
      }
      ps <- phyloseq::rarefy_even_depth(
        ps, sample.size = depth, rngseed = 42, replace = FALSE, verbose = FALSE
      )
      phyloseq::estimate_richness(ps, measures = c("Observed", "Chao1", "Shannon", "Simpson"))
    })

    sample_color_alpha <- reactive({
      metric <- req(input$sample_alpha_metric)
      richness <- sample_color_richness()
      if (is.null(richness)) return(NULL)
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

    beta_normalization_request <- reactive({
      req(ps_obj(), input$distance_metric, input$beta_tax_level)
      if (shotgun) req(input$distance_metric %in% profile_diversity_methods(shotgun)$beta)
      list(ps = ps_obj(), metric = input$distance_metric, tax_level = input$beta_tax_level,
           shotgun = shotgun,
           rarefaction = if (!shotgun && identical(input$distance_metric, "jaccard")) jaccard_rarefaction())
    })

    normalize_beta <- function(request) {
      ps_data <- request$ps
      validate(
        need(phyloseq::nsamples(ps_data) > 0, "No samples available for beta diversity."),
        need(phyloseq::ntaxa(ps_data) > 0, "No taxa available for beta diversity.")
      )

      if (isTRUE(request$shotgun)) {
        validate(need(phyloseq::nsamples(ps_data) >= 2L, "Choose at least two samples with classified taxa."))
        if (request$metric == "jaccard") {
          presence <- as(phyloseq::otu_table(ps_data), "matrix") > 0
          phyloseq::otu_table(ps_data) <- phyloseq::otu_table(1 * presence, taxa_are_rows = TRUE)
        } else if (request$metric == "aitchison") {
          clr <- compositional_clr(as(phyloseq::otu_table(ps_data), "matrix"))
          phyloseq::otu_table(ps_data) <- phyloseq::otu_table(clr, taxa_are_rows = TRUE)
        }
        return(ps_data)
      }

      if (identical(request$metric, "jaccard")) {
        info <- request$rarefaction
        if (info$subsample) {
          ps_data <- withr::with_preserve_seed(phyloseq::rarefy_even_depth(
            ps_data, sample.size = info$depth, rngseed = 42, replace = FALSE,
            trimOTUs = TRUE, verbose = FALSE
          ))
        }
      }

      tax_level <- request$tax_level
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

      if (identical(request$metric, "aitchison")) {
        phyloseq::transform_sample_counts(ps_data, function(x) {
          x_num <- as.numeric(x)
          names(x_num) <- names(x)
          log_x <- log(x_num + 1)
          clr_x <- log_x - mean(log_x)
          names(clr_x) <- names(x)
          clr_x
        })
      } else if (identical(request$metric, "jaccard")) {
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
    }

    ps_normalized_local <- queued_analysis("Beta Diversity / Normalization", function() {
      require_analysis_queue_tab(session, tab)
      beta_normalization_request()
    }, normalize_beta, helpers = list(apply_disambiguated_taxrank = apply_disambiguated_taxrank))


    beta_distance <- queued_analysis("Beta Diversity / Distance matrix", function() {
      list(ps = req(ps_normalized_local()), method = req(dist_method()))
    }, function(request) {
      phyloseq::distance(request$ps, method = request$method)
    })

    bioenv_metadata <- reactive({
      ps <- ps_obj()
      if (is.null(ps)) return(data.frame())
      metadata <- as(phyloseq::sample_data(ps), "data.frame")
      id_columns <- tolower(gsub("[^[:alnum:]]", "", names(metadata))) %in% c("sampleid", "subjectid")
      metadata[, vapply(metadata, is.numeric, logical(1)) & !id_columns, drop = FALSE]
    })

    observe({
      choices <- names(bioenv_metadata())
      updateSelectizeInput(
        session, "bioenv_vars", choices = choices,
        selected = intersect(as.character(isolate(input$bioenv_vars)), choices),
        server = TRUE
      )
    })

    current_bioenv_settings <- reactive({
      list(
        variables = sort(unique(as.character(input$bioenv_vars)), method = "radix"),
        max_size = input$bioenv_max_size,
        tax_level = input$beta_tax_level,
        distance_metric = input$distance_metric,
        within_subject_pairing = isTRUE(input$enable_within_subject_pairing),
        data = ps_obj()
      )
    })

    bioenv_result <- queued_analysis("Beta Diversity / BIOENV and Global BEST", function() {
      list(settings = current_bioenv_settings(), metadata = bioenv_metadata(),
           normalization = beta_normalization_request(), method = dist_method(), distance = distance_label())
    }, function(request) {
      settings <- request$settings
      metadata <- request$metadata
      variables <- settings$variables
      max_size <- settings$max_size
      validate(
        need(!is.null(settings$data), "Load data before running BIOENV."),
        need(length(variables) %in% 1:10 && all(variables %in% names(metadata)),
             "Select 1 to 10 numeric metadata variables."),
        need(length(max_size) == 1L && max_size %in% 1:10,
             "Enter a maximum combination size from 1 to 10.")
      )

      ps <- normalize_beta(request$normalization)
      ids <- phyloseq::sample_names(ps)
      validate(need(all(ids %in% rownames(metadata)), "BIOENV could not match samples to metadata."))
      env <- metadata[ids, variables, drop = FALSE]
      has_variation <- function(x) length(unique(x[is.finite(x)])) > 1L
      env <- env[, vapply(env, has_variation, logical(1)), drop = FALSE]
      keep <- rowSums(!is.finite(as.matrix(env))) == 0L
      env <- env[keep, , drop = FALSE]
      env <- env[, vapply(env, has_variation, logical(1)), drop = FALSE]
      validate(
        need(ncol(env) > 0L, "BIOENV requires at least one variable with varying finite values."),
        need(nrow(env) >= 3L, "BIOENV requires at least three samples with complete values.")
      )

      sizes <- seq_len(min(max_size, ncol(env)))
      combinations <- sum(choose(ncol(env), sizes))
      validate(need(
        combinations * choose(nrow(env), 2L) <= 2e7,
        "This BIOENV search is too large. Reduce the number of variables, the maximum combination size, or the number of samples."
      ))

      community <- phyloseq::distance(ps, method = request$method)
      distance_ids <- attr(community, "Labels")
      validate(need(
        length(distance_ids) == length(ids) && setequal(distance_ids, ids),
        "BIOENV could not match the distance matrix to the selected samples."
      ))
      retained_ids <- distance_ids[distance_ids %in% rownames(env)]
      if (length(retained_ids) != length(distance_ids)) {
        community <- stats::as.dist(as.matrix(community)[retained_ids, retained_ids, drop = FALSE])
      }
      validate(need(
        all(is.finite(community)) && diff(range(community)) > 0,
        "BIOENV requires finite community distances with variation."
      ))

      community_ranks <- rank(community)
      scaled_env <- scale(env[retained_ids, , drop = FALSE])
      validate(need(all(is.finite(scaled_env)), "BIOENV could not standardize the selected variables."))
      subsets_by_size <- lapply(sizes, function(size) {
        utils::combn(colnames(scaled_env), size, simplify = FALSE)
      })
      best_by_size <- lapply(sizes, function(size) {
        subsets <- subsets_by_size[[size]]
        scores <- vapply(subsets, function(columns) {
          ranks <- bioenv_metadata_ranks(scaled_env, columns)
          if (is.null(ranks)) return(NA_real_)
          stats::cor(community_ranks, ranks)
        }, numeric(1))
        best <- which.max(scores)
        data.frame(
          size = size,
          variables = if (length(best)) paste(subsets[[best]], collapse = " + ") else NA_character_,
          rho = if (length(best)) scores[best] else NA_real_
        )
      })
      results <- do.call(rbind, best_by_size)
      best <- which.max(results$rho)
      validate(need(length(best) == 1L, "No variable combination produced a defined rank correlation."))
      results$overall_best <- seq_len(nrow(results)) == best
      global_best <- NULL
      if (!settings$within_subject_pairing) {
        global_best <- bioenv_global_best(
          community_ranks, scaled_env, unlist(subsets_by_size, recursive = FALSE),
          results$rho[best], requested_permutations = 999L, progress = function(...) NULL
        )
      }
      list(
        settings = settings, results = results, best = best, combinations = combinations,
        distance = request$distance, included = nrow(env), excluded = sum(!keep),
        dropped = setdiff(variables, colnames(env)),
        candidates = colnames(scaled_env), global_best = global_best
      )
    },
    helpers = list(normalize_beta = normalize_beta, apply_disambiguated_taxrank = apply_disambiguated_taxrank), trigger = function() input$run_bioenv)

    display_bioenv_result <- reactive({
      result <- bioenv_result()
      validate(need(
        identical(current_bioenv_settings(), result$settings),
        "Data or BIOENV settings changed. Click 'Run BIOENV' to update the results."
      ))
      result
    })

    output$bioenv_results_ui <- renderUI({
      req(input$run_bioenv > 0)
      result <- display_bioenv_result()
      best <- result$results[result$best, ]
      test <- result$global_best
      tags$div(
        tags$h5("BIOENV Results"),
        tags$div(
          class = "app-result-card",
          tags$p(tags$strong("Best combination"), paste0(" ", best$variables, " (Spearman \u03c1 = ",
                                                         formatC(best$rho, digits = 4, format = "f"), ")")),
          tags$p(sprintf("%s level, %s distance. %d samples included, %d excluded. %d combinations evaluated.",
                         result$settings$tax_level, result$distance, result$included,
                         result$excluded, result$combinations)),
          if (length(result$dropped)) {
            tags$p("Variables without variation:", paste(result$dropped, collapse = ", "))
          },
          tags$p("Spearman \u03c1 measures agreement between the ranks of community and metadata distances."),
          uiOutput(session$ns("bioenv_table")),
          if (is.null(test)) {
            tags$p("Global BEST uses independent samples. Only the BIOENV search was run in within-subject pairing mode.")
          },
          with_plot_loading_message(plotOutput(session$ns("bioenv_plot"), height = "230px"),
                                    "BIOENV plot"),
          downloadButton(session$ns("download_bioenv"), "BIOENV TSV"),
          if (!is.null(test)) {
            tagList(
              tags$hr(),
              tags$h6("Global BEST Permutation Details"),
              tags$p(sprintf(
                "%d permutations requested, %d performed, %d fewer than requested.",
                test$requested_permutations, test$used_permutations,
                test$requested_permutations - test$used_permutations
              )),
              if (test$budgeted_permutations < test$requested_permutations) {
                tags$p(sprintf(
                  "The 3 billion comparison limit reduced the requested permutations by %d, to %d.",
                  test$requested_permutations - test$budgeted_permutations, test$budgeted_permutations
                ))
              },
              if (test$used_permutations < test$budgeted_permutations) {
                tags$p(sprintf("This sample count allows only %d non-observed permutations.",
                               test$used_permutations))
              },
              tags$p(sprintf(
                "%s comparisons. %d permuted maxima met or exceeded the observed maximum.",
                format(test$comparisons, big.mark = ",", scientific = FALSE), test$exceedances
              )),
              with_plot_loading_message(plotOutput(session$ns("bioenv_best_plot"), height = "230px"),
                                        "Global BEST plot"),
              downloadButton(session$ns("download_bioenv_best"), "Global BEST TSV")
            )
          }
        )
      )
    })

    output$bioenv_table <- renderUI({
      result <- display_bioenv_result()
      results <- result$results
      tags$table(
        class = "table table-sm",
        tags$thead(tags$tr(
          tags$th("Variable count", scope = "col"),
          tags$th("Best combination", scope = "col"),
          tags$th("Spearman rho", scope = "col"),
          tags$th("Overall best", scope = "col")
        )),
        tags$tbody(lapply(seq_len(nrow(results)), function(i) {
          tags$tr(
            tags$td(results$size[i]),
            tags$td(if (is.na(results$variables[i])) "" else results$variables[i]),
            tags$td(if (is.finite(results$rho[i])) sprintf("%.4f", results$rho[i]) else "Undefined"),
            tags$td(if (results$overall_best[i]) "Yes" else "")
          )
        })),
        if (!is.null(result$global_best)) {
          tags$tfoot(tags$tr(
            tags$th("Global BEST p-value (all combinations)", scope = "row", colspan = 3),
            tags$td(sprintf("%.4g", result$global_best$p_value))
          ))
        }
      )
    })

    output$bioenv_plot <- renderPlot({
      results <- display_bioenv_result()$results
      ggplot2::ggplot(results, ggplot2::aes(x = size, y = rho)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
        ggplot2::geom_point(ggplot2::aes(colour = overall_best), size = 3, na.rm = TRUE) +
        ggplot2::scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#176B54"), guide = "none") +
        ggplot2::scale_x_continuous(breaks = results$size) +
        ggplot2::labs(x = "Number of variables", y = "Best Spearman \u03c1") +
        ggplot2::theme_bw()
    }, alt = "Best Spearman correlation by number of BIOENV variables")

    output$download_bioenv <- downloadHandler(
      filename = function() paste0("beta_bioenv_", Sys.Date(), ".tsv"),
      content = function(file) {
        result <- display_bioenv_result()
        export <- transform(
          result$results,
          candidate_variables = paste(result$settings$variables, collapse = " + "),
          dropped_variables = paste(result$dropped, collapse = " + "),
          taxonomic_level = result$settings$tax_level,
          community_distance = result$distance,
          environmental_distance = "Euclidean (standardized)",
          max_combination_size = result$settings$max_size,
          combinations_evaluated = result$combinations,
          included_samples = result$included,
          excluded_samples = result$excluded
        )
        readr::write_tsv(export, file)
      }
    )

    output$bioenv_best_plot <- renderPlot({
      test <- req(display_bioenv_result()$global_best)
      ggplot2::ggplot(data.frame(rho = test$null_maxima), ggplot2::aes(x = rho)) +
        ggplot2::geom_histogram(bins = 30, fill = "#7194A7", colour = "white") +
        ggplot2::geom_vline(xintercept = test$observed_rho, colour = "#B3432B", linewidth = 0.9) +
        ggplot2::labs(x = "Maximum Spearman \u03c1 per permutation", y = "Permutations",
                      caption = "Vertical line indicates the observed maximum.") +
        ggplot2::theme_bw()
    }, alt = "Histogram of maximum permuted Spearman correlations and the observed maximum")

    output$download_bioenv_best <- downloadHandler(
      filename = function() paste0("beta_global_best_", Sys.Date(), ".tsv"),
      content = function(file) {
        bioenv <- display_bioenv_result()
        test <- req(bioenv$global_best)
        readr::write_tsv(data.frame(
          permutation = seq_along(test$null_maxima),
          permuted_max_rho = test$null_maxima,
          observed_max_rho = test$observed_rho,
          global_p_value = test$p_value,
          exceedances = test$exceedances,
          requested_permutations = test$requested_permutations,
          performed_permutations = test$used_permutations,
          reduced_by_comparison_limit = test$requested_permutations - test$budgeted_permutations,
          reduced_by_available_permutations = test$budgeted_permutations - test$used_permutations,
          comparisons = test$comparisons,
          comparison_limit = test$comparison_limit,
          included_samples = bioenv$included,
          combinations = bioenv$combinations,
          candidate_variables = paste(bioenv$candidates, collapse = " + "),
          max_combination_size = nrow(bioenv$results),
          taxonomic_level = bioenv$settings$tax_level,
          community_distance = bioenv$distance,
          seed = test$seed
        ), file)
      }
    )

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
      if (shotgun) {
        distance <- beta_distance()
        validate(need(any(distance > 1e-12), "All sample distances are zero. Choose another rank or metric."),
                 need(attr(distance, "Size") > nmds_dimensions, "Select more samples for NMDS."))
        return(distance)
      }
      if (identical(method, "jaccard")) beta_distance() else method
    })

    cluster_metadata_column <- "PAM_Cluster"

    phyloseq_signature <- function(ps, exclude_metadata = character()) {
      otu <- as(phyloseq::otu_table(ps), "matrix")
      if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
      values <- as.numeric(otu)
      metadata <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
      metadata <- metadata[, setdiff(names(metadata), exclude_metadata), drop = FALSE]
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
        data = phyloseq_signature(data_prepared()$ps, cluster_metadata_column),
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

    run_beta_nmds <- function(ps, distance, nmds_dimensions, nmds_trymax) {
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

    cluster_result_val <- reactiveVal(list(
      result = NULL,
      note = "Clustering has not been run yet."
    ))
    cluster_running <- reactiveVal(FALSE)
    cluster_next_allowed_at <- reactiveVal(as.POSIXct(NA))

    cluster_request <- reactiveVal(NULL)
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
      req(primary_group_var())
      normalization <- beta_normalization_request()
      cluster_next_allowed_at(now_ts + 10)
      cluster_request(list(run = input$run_clustering, normalization = normalization, method = dist_method(),
                           metadata_column = cluster_metadata_column,
                           primary = primary_group_var(), secondary = secondary_group_var(),
                           settings = list(
                             cluster_mode = input$cluster_mode,
                             cluster_k_min = input$cluster_k_min,
                             cluster_k_max = input$cluster_k_max,
                             cluster_k = input$cluster_k
                           )))
    }, ignoreInit = TRUE)

    clustering <- queued_analysis("Beta Diversity / Clustering", cluster_request, function(request) {
      ps <- normalize_beta(request$normalization)
      dmat <- as.matrix(phyloseq::distance(ps, method = request$method))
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

      result <- if (identical(request$settings$cluster_mode, "auto")) {
        k_min <- max(2, as.integer(request$settings$cluster_k_min))
        k_max <- max(k_min, as.integer(request$settings$cluster_k_max))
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
          silhouette_by_k = data.frame(k = candidate_k, mean_silhouette = sil_values),
          cluster = as.integer(best$fit$clustering),
          sample_ids = names(best$fit$clustering),
          k_min = k_min,
          k_max = k_max
        )
      } else {
        k_val <- max(2, min(as.integer(request$settings$cluster_k), n - 1))
        one <- run_pam(k_val)
        list(
          mode = "manual",
          k = k_val,
          silhouette = one$mean_sil,
          cluster = as.integer(one$fit$clustering),
          sample_ids = names(one$fit$clustering)
        )
      }
      grouped <- coerce_group_vars_to_factor(ps, request$primary, request$secondary)
      settings <- request$settings
      mode <- settings$cluster_mode
      settings$cluster_k <- if (identical(mode, "manual")) as.integer(settings$cluster_k) else NULL
      settings$cluster_k_min <- if (identical(mode, "auto")) as.integer(settings$cluster_k_min) else NULL
      settings$cluster_k_max <- if (identical(mode, "auto")) as.integer(settings$cluster_k_max) else NULL
      result$run_settings <- list(
        data = phyloseq_signature(grouped, request$metadata_column),
        distance_metric = request$normalization$metric,
        cluster_mode = mode, cluster_k = settings$cluster_k,
        cluster_k_min = settings$cluster_k_min, cluster_k_max = settings$cluster_k_max
      )
      result
    }, helpers = list(normalize_beta = normalize_beta, apply_disambiguated_taxrank = apply_disambiguated_taxrank,
                      phyloseq_signature = phyloseq_signature, coerce_group_vars_to_factor = coerce_group_vars_to_factor),
    trigger = cluster_request)
    register_queue_button(clustering, cluster_running, session, "toggle-cluster-run-btn",
                          "run_clustering", "Run Clustering")
    observe({
      outcome <- queued_analysis_outcome(clustering)
      cluster_result_val(list(result = outcome$value,
                              note = if (outcome$ok) "Clustering completed successfully." else outcome$message))
    })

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

    envfit_request <- reactiveVal(NULL)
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
      req(primary_group_var())
      normalization <- beta_normalization_request()
      vars_selected <- input$envfit_vars
      if (is.null(vars_selected)) vars_selected <- character(0)
      vars_selected <- vars_selected[nzchar(vars_selected)]
      taxa_selected <- input$envfit_taxa_vars
      if (is.null(taxa_selected)) taxa_selected <- character(0)
      taxa_selected <- taxa_selected[nzchar(taxa_selected)]

      if (length(vars_selected) == 0 && length(taxa_selected) == 0) {
        meta_df_default <- as(phyloseq::sample_data(normalization$ps), "data.frame")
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

      envfit_next_allowed_at(now_ts + 10)
      envfit_request(list(
        run = input$run_envfit, normalization = normalization, method = dist_method(),
        primary = primary_group_var(), secondary = secondary_group_var(),
        vars = vars_selected, taxa = taxa_selected, dimensions = nmds_dimensions, trymax = nmds_trymax,
        settings = list(envfit_only_sig = input$envfit_only_sig, envfit_p_cutoff = input$envfit_p_cutoff,
                        nmds_redraw = input$redraw_nmds)
      ))
    }, ignoreInit = TRUE)

    envfit <- queued_analysis("Beta Diversity / EnvFit", envfit_request, function(request) {
      ps <- normalize_beta(request$normalization)
      ps_for_envfit <- coerce_group_vars_to_factor(ps, request$primary, request$secondary)
      metadata <- as(phyloseq::sample_data(ps_for_envfit), "data.frame")
      vars_selected <- request$vars
      taxa_selected <- request$taxa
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

        meta_df <- metadata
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
          otu_mat <- as(phyloseq::otu_table(ps), "matrix")
          if (!phyloseq::taxa_are_rows(ps)) {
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

        primary_var <- request$primary
        secondary_var <- request$secondary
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

        if (isTRUE(request$settings$envfit_only_sig)) {
          cutoff <- as.numeric(request$settings$envfit_p_cutoff)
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

      distance <- phyloseq::distance(ps, method = request$method)
      pcoa_ord <- tryCatch(phyloseq::ordinate(ps, method = "PCoA", distance = distance),
                           error = function(e) NULL)
      nmds_ord <- tryCatch({
        redraw <- request$settings$nmds_redraw
        set.seed(42L + if (is.null(redraw)) 0L else as.integer(redraw))
        nmds_distance <- if (identical(request$method, "jaccard")) distance else request$method
        run_beta_nmds(ps, nmds_distance, request$dimensions, request$trymax)
      }, error = function(e) NULL)
      list(
        pcoa = build_envfit_df(pcoa_ord, "Axis.1", "Axis.2"),
        nmds = build_envfit_df(nmds_ord, "NMDS1", "NMDS2"),
        note = NULL,
        run_settings = list(
          data = phyloseq_signature(ps_for_envfit), distance_metric = request$normalization$metric,
          envfit_vars = as.character(vars_selected), envfit_taxa_vars = as.character(taxa_selected),
          envfit_only_sig = isTRUE(request$settings$envfit_only_sig),
          envfit_p_cutoff = as.numeric(request$settings$envfit_p_cutoff),
          nmds_redraw = request$settings$nmds_redraw
        )
      )
    }, helpers = list(normalize_beta = normalize_beta, apply_disambiguated_taxrank = apply_disambiguated_taxrank,
                      run_beta_nmds = run_beta_nmds, phyloseq_signature = phyloseq_signature,
                      coerce_group_vars_to_factor = coerce_group_vars_to_factor),
    trigger = envfit_request)
    register_queue_button(envfit, envfit_running, session, "toggle-envfit-run-btn",
                          "run_envfit", "Run EnvFit")
    observe({
      pending <- (isTRUE(input$show_cluster_labels) && cluster_running()) ||
        (isTRUE(input$show_envfit_vectors) && envfit_running())
      session$sendCustomMessage("analysis-queue-result-pending", list(
        id = session$ns("beta_tab_container"), pending = pending
      ))
    })
    observe({
      outcome <- queued_analysis_outcome(envfit)
      if (outcome$ok) {
        envfit_result_val(outcome$value)
      } else {
        envfit_result_val(list(pcoa = data.frame(), nmds = data.frame(), note = outcome$message))
      }
    })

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

    current_cluster_result <- function() {
      res <- cluster_result_val()$result
      if (is.null(res) || cluster_results_stale()) return(NULL)
      res
    }

    cluster_assignments <- function(res) {
      stats::setNames(paste0("C", res$cluster), res$sample_ids)
    }

    apply_cluster_result <- function(res) {
      apply_metadata_column(cluster_metadata_column, cluster_assignments(res))
      showNotification("PAM_Cluster is available as a metadata variable.", type = "message")
    }

    pending_cluster_metadata <- reactiveVal(NULL)
    observeEvent(input$apply_cluster_metadata, {
      res <- current_cluster_result()
      if (is.null(res)) {
        showNotification("Run Clustering with the current settings before applying metadata.", type = "warning")
        return()
      }
      if (!cluster_metadata_column %in% names(full_metadata())) {
        apply_cluster_result(res)
        return()
      }

      pending_cluster_metadata(list(result = res, metadata = full_metadata()))
      showModal(modalDialog(
        title = "Replace PAM_Cluster?",
        "The session metadata already contains PAM_Cluster. Replace it with the current cluster assignments?",
        footer = tagList(
          modalButton("Cancel"),
          actionButton(session$ns("confirm_cluster_metadata"), "Replace", class = "btn-primary")
        )
      ))
    })

    observeEvent(input$confirm_cluster_metadata, {
      pending <- pending_cluster_metadata()
      pending_cluster_metadata(NULL)
      removeModal()
      res <- current_cluster_result()
      if (is.null(res) || !identical(res, pending$result) ||
          !identical(full_metadata(), pending$metadata)) {
        showNotification("The clustering result or metadata changed. Apply the current result again.", type = "warning")
        return()
      }
      apply_cluster_result(res)
    })

    output$download_updated_metadata <- downloadHandler(
      filename = function() paste0("updated_metadata_", Sys.Date(), ".tsv"),
      content = function(file) {
        res <- current_cluster_result()
        validate(need(!is.null(res), "Run Clustering with the current settings before downloading metadata."))

        metadata <- full_metadata()
        sample_ids <- rownames(metadata)
        metadata$SampleID <- sample_ids
        metadata[[cluster_metadata_column]] <- unname(cluster_assignments(res)[sample_ids])
        metadata <- metadata[, c("SampleID", setdiff(names(metadata), "SampleID")), drop = FALSE]
        readr::write_tsv(metadata, file, na = "")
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

    ordination_group_breaks <- function(variable) {
      order_config <- plot_order()
      function(values) {
        ordered <- levels(plot_order_factor(values, variable, order_config, values))
        plot_order_levels(values, ordered)
      }
    }

    # Keep coordinate extraction independent of palette and styling changes.
    pcoa_plot_data <- reactive({
      ord <- pcoa_ordination_reactive()
      # Two classified taxa can give just one positive principal coordinate.
      if (shotgun && NCOL(ord$vectors) == 1L) {
        meta <- as(phyloseq::sample_data(ps_plot_obj()), "data.frame")
        ids <- if (is.null(dim(ord$vectors))) names(ord$vectors) else rownames(ord$vectors)
        return(data.frame(Axis.1 = as.numeric(ord$vectors), Axis.2 = 0,
                          meta[ids, , drop = FALSE], check.names = FALSE))
      }
      phyloseq::plot_ordination(ps_plot_obj(), ord, justDF = TRUE)
    })
    nmds_plot_data <- reactive({
      phyloseq::plot_ordination(ps_plot_obj(), nmds_ordination_reactive(), justDF = TRUE)
    })

    build_ordination_plot <- function(plot_data, group_var, shape_var) {
      x_col <- names(plot_data)[1L]
      y_col <- names(plot_data)[2L]
      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]], colour = .data[[group_var]])
      )
      if (!is.null(shape_var)) {
        p <- p + ggplot2::aes(shape = .data[[shape_var]])
      }
      add_sample_points(p, shape_var) +
        ggplot2::scale_colour_manual(values = primary_color_map(), breaks = ordination_group_breaks(group_var))
    }

    add_sample_points <- function(p, shape_var) {
      overlay <- sample_color_data()
      dot_size <- input$dot_size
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
          breaks = ordination_group_breaks(shape_var),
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
    
    beta_plot_size <- function() {
      list(width = input$plot_width_px, height = input$plot_height_px)
    }
    register_plot_area_size("pcoa_plot_stage", beta_plot_size)
    register_plot_area_size("nmds_plot_stage", beta_plot_size)
    register_plot_area_size("distance_plot_stage", beta_plot_size)

    output$distance_plot_ui <- renderUI({
      plotOutput(session$ns("distance_plot_out"),
                 height = paste0(req(input$plot_height_px), "px"),
                 width = paste0(req(input$plot_width_px), "px"))
    })

    distance_means <- reactive({
      req(identical(input$analysis_method, "Dissimilarity"))
      data <- data_prepared()
      subject <- NULL
      if (isTRUE(input$enable_within_subject_pairing)) {
        subject <- resolve_meta_colname(input$subject_id_var, names(data$metadata))
        validate(need(isTruthy(subject) && subject %in% names(data$metadata),
                      "Select a Subject ID Variable to match sample pairs."))
      }
      beta_sample_means(data$dist_mat, data$metadata, primary_group_var(), plot_shape_var(),
                        subject, req(input$distance_display), plot_order())
    })

    distance_plot <- reactive({
      size <- req(input$distance_dot_size)
      validate(need(is.finite(size) && size >= 0 && size <= 10, "Use a dot size from 0 to 10."))
      beta_mean_plot(distance_means(), primary_color_map(), distance_label(), input$beta_tax_level,
                     req(input$base_size), size, !is.null(plot_shape_var()))
    })
    output$distance_plot_out <- renderPlot({
      validate_taxa_plot_data(ps_obj(), "beta diversity plot")
      distance_plot()
    })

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
        if (all(is.na(c(min_val, max_val)))) NULL else c(min_val, max_val)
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

    add_centroid_labels <- function(p, centroids, group_var, label_size) {
      if (!isTRUE(input$show_centroids) || is.null(centroids) || nrow(centroids) == 0L) {
        return(p)
      }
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
      if (is.null(secondary)) primary_group_var() else secondary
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
    
    
    pcoa_ordination_reactive <- cached_analysis(function() {
      distance <- beta_distance()
      if (shotgun) validate(need(any(distance > 1e-12),
                                 "All sample distances are zero. Choose another rank or metric."))
      list(ps = req(ps_normalized_local()), distance = distance)
    }, function(request) {
      phyloseq::ordinate(request$ps, method = "PCoA", distance = request$distance)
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
      
      group_var <- primary_group_var()
      one_axis <- shotgun && NCOL(ord$vectors) == 1L
      if (one_axis) y_axis_label <- "No second positive axis"
      p <- build_ordination_plot(pcoa_plot_data(), group_var, plot_shape_var())
      plot_data <- p$data
      
      if (one_axis) p <- p + ggplot2::scale_y_continuous(breaks = NULL)
      if (!one_axis && input$show_ellipses) {
        p <- p + ggplot2::stat_ellipse(ggplot2::aes(group = .data[[group_var]], shape = NULL), level = 0.80)
      }
      
      p <- p + ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 14) +
        plot_title_theme(base_size) +
        ggplot2::labs(title = paste0("PCoA - ", distance_label(), " (", input$beta_tax_level, " Level)"),
                      color = primary_group_var(),
                      shape = if (is.null(plot_shape_var())) NULL else plot_shape_var(),
                      x = x_axis_label,
                      y = y_axis_label) +
        ggplot2::theme(
          panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          legend.title = ggplot2::element_text(face = "bold")
        )
      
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
            mapping = ggplot2::aes(x = Axis.1, y = Axis.2, group = .data[[group_var]], fill = I(HullFill)),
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
        plot_data$.sample_label <- if (shotgun) plot_data$SampleID else sample_plot_labels(session)(plot_data$SampleID)
        if (requireNamespace("ggrepel", quietly = TRUE)) {
          p <- p + ggrepel::geom_text_repel(
            data = plot_data,
            mapping = ggplot2::aes(x = Axis.1, y = Axis.2, label = .sample_label),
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
            mapping = ggplot2::aes(x = Axis.1, y = Axis.2, label = .sample_label),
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
      
      
      p <- add_centroid_labels(p, centroid_df, centroid_group, text_size_sample)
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
      validate_taxa_plot_data(ps_obj(), "beta diversity plot")
      plot <- add_marginal_density(pcoa_plot_reactive())
      if (inherits(plot, "gtable")) grid::grid.draw(plot) else plot
    })
    
    nmds_ordination_reactive <- cached_analysis(function() {
      ps <- req(ps_normalized_local())
      list(ps = ps, distance = ordination_distance(), redraw = input$redraw_nmds,
           dimensions = nmds_dimensions, trymax = nmds_trymax)
    }, function(request) {
      redraw_index <- if (is.null(request$redraw)) 0L else as.integer(request$redraw)
      # Seed locally so the app session's random stream is left untouched.
      withr::with_seed(42L + redraw_index,
                       run_beta_nmds(request$ps, request$distance, request$dimensions, request$trymax))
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
        tax_level = input$beta_tax_level,
        distance = distance_label(),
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
      
      group_var <- primary_group_var()
      p <- build_ordination_plot(nmds_plot_data(), group_var, plot_shape_var())
      plot_data <- p$data
      
      if (input$show_ellipses) {
        p <- p + ggplot2::stat_ellipse(ggplot2::aes(group = .data[[group_var]], shape = NULL), level = 0.80)
      }
      
      p <- p + ggplot2::theme_bw(base_size = base_size) +
        plot_legend_theme() +
        plot_axis_label_theme(base_size, 14) +
        plot_title_theme(base_size) +
        ggplot2::labs(title = paste0("NMDS - ", distance_label(), " (", input$beta_tax_level, " Level, Stress: ", round(ord$stress, 3), ")"),
                      color = primary_group_var(),
                      shape = if (is.null(plot_shape_var())) NULL else plot_shape_var()) +
        ggplot2::theme(
          panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1),
          axis.title.x = ggplot2::element_text(face = "bold", size = base_size + 1),
          axis.title.y = ggplot2::element_text(face = "bold", size = base_size + 1),
          legend.title = ggplot2::element_text(face = "bold")
        )
      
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
            mapping = ggplot2::aes(x = NMDS1, y = NMDS2, group = .data[[group_var]], fill = I(HullFill)),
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
        plot_data$.sample_label <- if (shotgun) plot_data$SampleID else sample_plot_labels(session)(plot_data$SampleID)
        if (requireNamespace("ggrepel", quietly = TRUE)) {
          p <- p + ggrepel::geom_text_repel(
            data = plot_data,
            mapping = ggplot2::aes(x = NMDS1, y = NMDS2, label = .sample_label),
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
            mapping = ggplot2::aes(x = NMDS1, y = NMDS2, label = .sample_label),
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
      
      
      p <- add_centroid_labels(p, centroid_df, centroid_group, text_size_sample)
      limits <- axis_limits()
      if (!is.null(limits$x) || !is.null(limits$y)) {
        p <- p + ggplot2::coord_cartesian(xlim = limits$x, ylim = limits$y)
      }
      
      return(p)
    })
    
    nmds_legend_info <- reactive({
      if (!identical(input$analysis_method, "NMDS")) return(NULL)
      tryCatch(nmds_run_info(), error = function(e) NULL)
    })

    output$nmds_plot_out <- renderPlot({
      validate_taxa_plot_data(ps_obj(), "beta diversity plot")
      plot <- add_marginal_density(nmds_plot_reactive())
      if (inherits(plot, "gtable")) grid::grid.draw(plot) else plot
    })
    
    output$download_beta_plot <- downloadHandler(
      filename = function() {
        paste0(req(input$analysis_method), "_", gsub("-", "", distance_label()),
               "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png")
      },
      content = function(file) {
        method <- req(input$analysis_method)
        plot <- switch(method, Dissimilarity = distance_plot(),
                       NMDS = add_marginal_density(nmds_plot_reactive()),
                       PCoA = add_marginal_density(pcoa_plot_reactive()))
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

    permanova_reactive <- queued_analysis("Beta Diversity / PERMANOVA", function() {
      req(primary_group_var())
      data <- data_prepared()
      metadata <- data$metadata
      adjusted <- isTRUE(input$permanova_adjust) && !isTRUE(input$enable_within_subject_pairing)
      covariates <- if (adjusted) intersect(input$permanova_covariates, permanova_covariate_choices())
      original <- if (adjusted) {
        sample_data <- phyloseq::sample_data(ps_obj())
        result <- as(sample_data, "data.frame")
        names(result) <- colnames(sample_data)
        result
      }
      subject <- if (isTRUE(input$enable_within_subject_pairing)) {
        resolve_meta_colname(input$subject_id_var, colnames(metadata))
      }
      if (shotgun) {
        group <- metadata[[beta_test_group_var()]]
        validate(need(!anyNA(group), "Remove missing group labels before PERMANOVA."),
                 need(length(unique(group)) < length(group), "PERMANOVA requires replication within groups."),
                 need(any(data$dist_mat > 1e-12), "PERMANOVA requires nonzero sample distances."))
      }
      list(dist = data$dist_mat, metadata = metadata, group = beta_test_group_var(),
           adjusted = adjusted, covariates = covariates, original = original,
           subject = subject, paired = isTRUE(paired_ready()))
    }, function(request) {
      data <- list(dist_mat = request$dist, metadata = request$metadata)
      
      if (!requireNamespace("vegan", quietly = TRUE)) {
        stop("The 'vegan' package is required for PERMANOVA. Please install it.")
      }

      metadata <- data$metadata
      x_axis_col <- request$group
      if (request$adjusted) {
        covariates <- request$covariates
        validate(need(length(covariates) > 0L, "Select at least one covariate for adjusted PERMANOVA."))
        return(adjusted_permanova(data$dist_mat, request$original, x_axis_col, covariates))
      }
      subject_col <- request$subject
      set.seed(42L)

      if (request$paired && !is.null(subject_col) && subject_col %in% colnames(metadata)) {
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
      
      r2 <- permanova_result$R2[[1]]
      p_value <- permanova_result$`Pr(>F)`[[1]]
      
      list(
        R2 = r2,
        Pval = p_value,
        n = nrow(metadata),
        paired = request$paired,
        pairing_var = if (request$paired && !is.null(subject_col)) subject_col else NULL,
        grouping_var = x_axis_col
      )
    },
    helpers = list(adjusted_permanova = adjusted_permanova))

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

    permdisp_reactive <- cached_analysis(function() {
      list(data = permdisp_data(), repeated = isTRUE(input$enable_within_subject_pairing))
    }, function(request) {
      data <- request$data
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
      repeated <- request$repeated
      list(
        group_var = data$group_var, group_sizes = group_sizes, repeated = repeated,
        points = data.frame(Group = data$group, Distance = unname(dispersion$distances)),
        dispersion = dispersion
      )
    })

    permdisp_test <- queued_analysis("Beta Diversity / PERMDISP permutations", function() {
      list(result = permdisp_reactive(), pairwise = isTRUE(input$run_pairwise_permdisp))
    }, function(request) {
      result <- request$result
      if (result$repeated || length(unique(result$dispersion$distances)) <= 1L) {
        return(NULL)
      }
      pairwise <- length(result$group_sizes) >= 3L && request$pairwise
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
        with_plot_loading_message(plotOutput(session$ns("permdisp_plot"), height = "300px"),
                                  "PERMDISP plot"),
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

    pairwise_permanova_results <- queued_analysis("Beta Diversity / Pairwise PERMANOVA", function() {
      req(isTRUE(input$run_pairwise_permanova), !isTRUE(input$enable_within_subject_pairing))
      data <- pairwise_permanova_data()
      groups <- levels(data$model_data$Group)
      req(length(groups) >= 3L, !isTRUE(input$permanova_adjust) || data$adjusted)
      list(data = data, groups = groups)
    }, function(request) {
      data <- request$data
      groups <- request$groups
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
      results
    })

    output$pairwise_permanova_results <- renderUI({
      results <- pairwise_permanova_results()
      data <- pairwise_permanova_data()
      tested <- is.finite(results$p)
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
      if (identical(input$analysis_method, "Dissimilarity") &&
          isTRUE(input$enable_within_subject_pairing) && !paired_ready()) {
        return(tags$p("Paired PERMANOVA unavailable.", paired_ready_reason(),
                      "Within-group replicate distances can still be displayed."))
      }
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
      req_plot_legend_tab(session, tab)
      req(input$analysis_method)
      legend <- tryCatch({
        switch(input$analysis_method, Dissimilarity = distance_plot(),
               NMDS = nmds_plot_reactive(), PCoA = pcoa_plot_reactive())
        beta_figure_legend()
      }, `analysis-queue-pending` = function(e) req(FALSE, cancelOutput = TRUE))
      tags$div(
        tags$div(
          class = "app-legend-text",
          legend
        )
      )
    })
    outputOptions(output, "beta_legend_box", suspendWhenHidden = FALSE, priority = -10)

    output$beta_results_separator <- renderUI({
      tags$hr(class = "app-result-separator")
    })

    beta_figure_legend <- function() {
      req(input$analysis_method, input$distance_metric, input$beta_tax_level)
      ord_label <- paste(input$analysis_method, "beta diversity ordination plot")
      metric_label <- distance_label()
      metric_phrase <- if (grepl("Aitchison", metric_label, fixed = TRUE)) metric_label else paste0(metric_label, " distance")
      tax_level_label <- tolower(input$beta_tax_level)
      rarefaction_sentence <- if (shotgun) {
        if (input$distance_metric == "jaccard") " Presence was defined by positive classified abundance without rarefaction." else
          if (input$distance_metric == "aitchison") {
            " Zeros were replaced with half the smallest positive classified share before CLR transformation."
          } else " Classified taxonomic proportions were normalized per sample without rarefaction."
      } else ""
      if (!shotgun && identical(input$distance_metric, "jaccard")) {
        info <- jaccard_rarefaction()
        rarefaction_sentence <- paste0(
          " Jaccard rarefaction depth: ", scales::comma(info$depth), " reads per sample.",
          if (!info$subsample) " Input samples were already at equal depth." else ""
        )
      }
      if (identical(input$analysis_method, "Dissimilarity")) {
        means <- distance_means()
        return(paste0(
          metric_phrase, " at the ", input$beta_tax_level, " level, grouped by ", primary_group_var(), ". ",
          if (!is.null(plot_shape_var())) paste0("Pairs share the same ", plot_shape_var(), ". "),
          if (isTRUE(input$enable_within_subject_pairing)) paste0("Pairs are matched by ", input$subject_id_var, ". "),
          "Each point shows one sample's mean distance to other eligible samples in its own group or to ",
          "the opposite group in each comparison (", sum(means$Panel == "Within-group"), " within-group points, ",
          sum(means$Panel == "Between-group"), " between-group points). Boxes show the median and interquartile range. ",
          "Sample means can share distances. PERMANOVA and PERMDISP use the sample distance matrix and test ",
          beta_test_group_var(), " separately from the displayed boxes.", rarefaction_sentence
        ))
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
          nmds_sentence <- paste0(" NMDS stress is ", stress_text, ".")
        }
      }
      primary <- primary_group_var()
      secondary <- plot_shape_var()
      overlay <- sample_color_data()
      cluster_colors_shown <- sample_color_mode() == "none" &&
        isTRUE(input$overlay_cluster_colors) &&
        !is.null(cluster_result_val()$result) && !cluster_results_stale()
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
          } else {
            ""
          },
          "A density curve requires at least two samples in its group."
        )
      }
      tags$div(
        tags$div(
          class = "app-legend-title",
          ord_label
        ),
        tags$div(
          paste0(
            "This figure shows beta diversity structure based on ",
            metric_phrase,
            " at ",
            tax_level_label,
            " level. Each point represents a sample. ",
            if (!is.null(overlay)) {
              paste0("Sample colors show ", overlay$label, ". ")
            } else if (cluster_colors_shown) {
              "Filled circles show PAM cluster membership. "
            } else {
              paste0("Sample colors represent ", primary, ". ")
            },
            if (!is.null(secondary)) paste0("Point shapes represent ", secondary, ". ") else "",
            if (isTRUE(input$show_sample_names)) "Sample labels follow the Preprocessing selection. " else "",
            if (isTRUE(input$show_cluster_labels) && !is.null(cluster_result_val()$result) &&
                  !cluster_results_stale()) "C labels identify PAM clusters. " else "",
            if (isTRUE(input$show_envfit_vectors) && isTRUE(input$run_envfit > 0) && !envfit_results_stale()) {
              "EnvFit overlays indicate the direction of association with fitted metadata or taxa. "
            } else {
              ""
            },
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
            } else {
              ""
            },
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
        "<strong>Taxonomic level:</strong> ", info$tax_level, "<br>",
        "<strong>Distance metric:</strong> ", info$distance, "<br>",
        "<strong>Dimensions:</strong> ", info$dimensions, "<br>",
        "<strong>Final stress:</strong> ", stress_text, "<br>",
        "<strong>Starts:</strong> ", tries_text, "<br>",
        "<strong>Trymax:</strong> ", info$trymax, "<br>",
        "<strong>Convergence:</strong> ", info$convergence
      ))
    })

    output$beta_results_boxes <- renderUI({
      tags$div(
        if (identical(input$analysis_method, "NMDS") && !is.null(nmds_legend_info())) {
          tagList(
            tags$h5(icon("project-diagram"), "NMDS Run Details"),
            tags$div(
              class = "app-result-card app-status-card",
              htmlOutput(session$ns("nmds_results_out"))
            )
          )
        },
        tags$h5(icon("flask"), "Statistical Test: PERMANOVA Results"),
        tags$div(
          class = "app-result-card app-status-card",
          style = if (isTRUE(input$run_pairwise_permanova) ||
                               (isTRUE(input$permanova_adjust) &&
                                  !isTRUE(input$enable_within_subject_pairing))) "height: auto;",
          htmlOutput(session$ns("permanova_results_out")),
          uiOutput(session$ns("pairwise_permanova_results"))
        ),
        if (isTRUE(input$show_permdisp)) {
          tagList(
            tags$h5(icon("flask"), "PERMDISP Results"),
            tags$div(
              class = "app-result-card app-status-card",
              style = "height: auto; margin-bottom: 8px;",
              uiOutput(session$ns("permdisp_results_out"))
            )
          )
        },
        if (isTRUE(input$run_clustering > 0)) {
          tagList(
            tags$h5(icon("object-group"), "Clustering Results"),
            tags$div(
              class = "app-result-card app-status-card",
              verbatimTextOutput(session$ns("clustering_results_out")),
              if (!cluster_results_stale() && identical(cluster_result_val()$result$mode, "auto")) {
                tags$div(
                  style = "max-width: 360px;",
                  plotOutput(session$ns("clustering_silhouette_plot"), height = "160px")
                )
              }
            )
          )
        },
        if (!identical(input$analysis_method, "Dissimilarity") && isTRUE(input$run_envfit > 0)) {
          tagList(
            tags$h5(icon("arrows-to-dot"), "EnvFit Results"),
            tags$div(
              class = "app-result-card app-status-card",
              verbatimTextOutput(session$ns("envfit_results_out"))
            )
          )
        }
      )
    })

    output$clustering_silhouette_plot <- renderPlot({
      res <- cluster_result_val()$result
      req(!cluster_results_stale(), identical(res$mode, "auto"))
      scores <- res$silhouette_by_k
      breaks <- scores$k[seq(1L, nrow(scores), by = ceiling(nrow(scores) / 8))]

      ggplot2::ggplot(scores, ggplot2::aes(x = k, y = mean_silhouette)) +
        (if (nrow(scores) > 1L) ggplot2::geom_line(colour = "grey55")) +
        ggplot2::geom_point(colour = "grey45", size = 1.8) +
        ggplot2::geom_point(data = scores[scores$k == res$k, , drop = FALSE],
                            colour = "#176B54", size = 3) +
        ggplot2::scale_x_continuous(breaks = breaks) +
        ggplot2::labs(x = "k", y = "Mean silhouette width") +
        ggplot2::theme_bw(base_size = 10)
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
      } else {
        data.frame()
      }
      nmds_taxa <- if (!is.null(env_obj$nmds) && nrow(env_obj$nmds) > 0) {
        env_obj$nmds[isTRUE(any(env_obj$nmds$is_taxa)) & env_obj$nmds$is_taxa,
                     c("variable_label", "r2", "p_value"), drop = FALSE]
      } else {
        data.frame()
      }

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
