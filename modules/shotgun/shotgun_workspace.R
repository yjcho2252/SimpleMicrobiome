# Existing plot modules retain their original tab IDs for queued work and legends.
shotgun_active_tab <- function(tab) {
  shared <- c("Taxa Bar Plot", "Taxa Bubble Plot", "Taxa Comparison", "Alpha Diversity", "Beta Diversity",
              "MaAsLin3", "Taxonomic Tree", "Constrained Ordination", "Random Forest",
              "Association Heatmap", "Taxa Correlogram", "mod_upset")
  if (isTRUE(tab %in% shared)) paste("Shotgun", tab) else tab
}

# Menus appear once the loaded profiles support them.
shotgun_menu_state <- function(dataset) {
  taxa <- !is.null(dataset$taxa)
  features <- !is.null(dataset$functional)
  # Apply parent dropdowns first. Showing a dropdown also shows its children.
  c("Taxa Profiles" = taxa, "Diversity" = taxa, "Functional Profiles" = features,
    "Differential Abundance" = taxa || features, "MaAsLin3" = taxa,
    "Functional MaAsLin3" = features, "Random Forest" = taxa, "Association" = taxa || features,
    "Association Heatmap" = taxa, "Taxa Correlogram" = taxa, "mod_upset" = taxa,
    "Functional Association Heatmap" = features, "Functional Correlogram" = features,
    "Function-Taxa Correlation" = taxa && features,
    "Functional Contribution" = features && shotgun_capabilities(dataset$functional)$contributions)
}

functional_menu <- function() {
  panel <- function(plot, content) {
    spec <- profile_plot_spec(plot, shotgun = TRUE, functional = TRUE)
    nav_panel(spec$title, content, value = spec$tab)
  }
  nav_menu(
    title = "Functional Profiles", icon = icon("diagram-project"),
    panel("bar", mod_barplot_ui("fn_bar", shotgun = TRUE, functional = TRUE)),
    panel("bubble", mod_taxa_summary_ui("fn_bubble", shotgun = TRUE, functional = TRUE)),
    panel("compare", mod_taxa_comparison_ui("fn_compare", shotgun = TRUE, functional = TRUE)),
    nav_panel("Functional Contribution", mod_contribution_ui("fn_contribution"))
  )
}

shotgun_server <- function(session, active_tab, app_ready) {
  dataset <- mod_shotgun_fileload_server("shotgun_load", function() {
    nav_select("tab_panel_main", "Preprocessing", session = session)
  }, app_ready = app_ready)
  shared <- mod_shotgun_preprocessing_server("shotgun_prep", dataset, function() {
    nav_select("tab_panel_main", "Data Loading", session = session)
  })
  menus <- reactive(shotgun_menu_state(dataset()))
  observeEvent(menus(), {
    visible <- menus()
    for (target in names(visible)) {
      if (visible[[target]]) shiny::showTab("tab_panel_main", target, select = FALSE, session = session)
      else shiny::hideTab("tab_panel_main", target, session = session)
    }
  })
  # Both plot families share the same sample state, but each retains its own
  # transformation settings regardless of the currently displayed preview.
  workspace <- function(family, prepared) {
    force(family)
    list(profile = reactive(dataset()[[family]]), prep = c(shared, list(data = prepared)),
         meta_cols = reactive(setdiff(names(shared$metadata()), "SampleID")))
  }
  functions <- workspace("functional", shared$fn_data)
  taxa <- workspace("taxa", shared$tax_data)
  mod_contribution_server("fn_contribution", functions$profile, functions$prep,
                          active = reactive(identical(active_tab(), "Functional Contribution")))
  features <- reactive({
    profile <- functions$profile()
    validate(need(!is.null(profile), "Load a table in Data Loading first."),
             need(length(functions$prep$selected_ids()) > 0L, "Select samples in Preprocessing."))
    pathway_plot_matrix(functions$prep$data(), profile)
  })
  function_comparison <- profile_plot_servers("functional", features, functions$meta_cols, active_tab, functions$prep$plot_order)
  taxa_comparison <- profile_plot_servers("taxonomic", taxa, taxa$meta_cols, active_tab, taxa$prep$plot_order)
  mod_alpha_server("sg_alpha", taxa, taxa$meta_cols, active_tab, taxa$prep$plot_order, shotgun = TRUE)
  mod_beta_server("sg_beta", taxa, taxa$meta_cols, taxa$prep$plot_order,
                  taxa$prep$metadata, taxa$prep$apply_metadata_column, shotgun = TRUE)
  maaslin3 <- mod_maaslin3_server("sg_maaslin3", taxa, taxa$prep$plot_order, shotgun = TRUE)
  is_active <- function(tab) {
    force(tab)
    reactive(identical(active_tab(), shotgun_active_tab(tab)))
  }
  mod_taxonomic_tree_server("sg_tree", taxa, active = is_active("Taxonomic Tree"),
                            da_sources = list("MaAsLin3" = maaslin3), shotgun = TRUE)
  mod_biplot_server("sg_biplot", taxa, taxa$meta_cols, shotgun = TRUE)
  mod_upset_server("sg_upset", taxa, taxa$prep$plot_order, active = is_active("mod_upset"), shotgun = TRUE)
  mod_randomforest_server("sg_randomforest", taxa, shotgun = TRUE)
  mod_heatmap_server("sg_heatmap", taxa, taxa$meta_cols, taxa$prep$plot_order,
                     active = is_active("Association Heatmap"), comparison_input = taxa_comparison, shotgun = TRUE)
  mod_taxa_correlogram_server("sg_correlogram", taxa, active = is_active("Taxa Correlogram"), shotgun = TRUE)
  mod_heatmap_server("fn_heatmap", functions, functions$meta_cols, functions$prep$plot_order,
                     active = is_active("Functional Association Heatmap"), comparison_input = function_comparison,
                     shotgun = TRUE, functional = TRUE)
  mod_taxa_correlogram_server("fn_correlogram", functions, active = is_active("Functional Correlogram"),
                              shotgun = TRUE, functional = TRUE)
  mod_function_taxa_server("function_taxa", taxa, functions, active = is_active("Function-Taxa Correlation"))
  mod_maaslin3_server("fn_maaslin3", functions, functions$prep$plot_order, shotgun = TRUE, functional = TRUE)
  list(data = dataset, taxa = taxa, functional = functions, features = features, menus = menus)
}
