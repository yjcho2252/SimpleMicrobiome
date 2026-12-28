library(shiny)
simplemicrobiome_version <- "v1.4.3"
library(phyloseq)
library(tidyverse)
library(DT)
library(bslib)
library(ggplot2)
library(ggiraph)
library(ggpubr)
library(shinyWidgets)
library(cluster)
library(vegan)
library(randomForest)
library(ComplexHeatmap)
library(igraph)
library(ggraph)
library(ggrepel)
library(shapr)
library(ggpattern)
library(httr2)
library(readr)
library(dplyr)
library(microDecon)
# ANCOMBC, Maaslin2, maaslin3, and NetCoMi are slow to load. Call them with `pkg::` so they load on first use.

app_script_path <- tryCatch({
  normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = FALSE)
}, error = function(e) {
  ""
})
app_root_dir <- if (nzchar(app_script_path)) dirname(app_script_path) else normalizePath(getwd(), winslash = "/", mustWork = FALSE)
options(simplemicrobiome_app_dir = app_root_dir)
# Hosted Sass caching needs a writable directory even when the app files are read-only.
sass_cache_path <- file.path(app_root_dir, "app_cache", "sass")
sass_cache_ancestors <- c(sass_cache_path, dirname(sass_cache_path), app_root_dir)
sass_cache_parent <- sass_cache_ancestors[dir.exists(sass_cache_ancestors)][1L]
if (is.null(getOption("sass.cache")) && !isTRUE(getOption("shiny.devmode")) &&
      file.access(sass_cache_parent, mode = 2L) != 0L) {
  options(sass.cache = file.path(tempdir(), "simplemicrobiome-sass"))
}
options(shiny.maxRequestSize = 100 * 1024^2) # 100MB upload limit
addResourcePath("docs", file.path(app_root_dir, "docs"))
addResourcePath("manual", file.path(app_root_dir, "docs", "manual_html"))
options(shiny.error = function(...) {
  args <- list(...)
  msg <- if (length(args) >= 1 && inherits(args[[1]], "condition")) {
    conditionMessage(args[[1]])
  } else if (length(args) >= 1) {
    as.character(args[[1]])
  } else {
    geterrmessage()
  }
  cat(
    sprintf(
      "[%s] [SHINY-ERROR] %s\n",
      format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      msg
    ),
    file = stderr()
  )
})

## Module Loading
mod_path <- file.path(app_root_dir, "modules")
shared_path <- file.path(mod_path, "shared")
list.files(shared_path, pattern = "\\.R$", full.names = TRUE) %>% walk(source)
list.files(mod_path, pattern = "^mod_.*\\.R$", full.names = TRUE) %>% walk(source)

shotgun_enabled <- identical(tolower(Sys.getenv("SIMPLEMICROBIOME_ENABLE_SHOTGUN")), "true")
if (shotgun_enabled) {
  addResourcePath("shotgun-examples", file.path(app_root_dir, "sample", "shotgun"))
  list.files(file.path(mod_path, "shotgun"), pattern = "\\.R$", full.names = TRUE) %>% walk(source)
}

# Each page load runs one analysis type, chosen by the "mode" query parameter.
# Building both would double the page size and the session start time.
analysis_mode <- function(query_string) {
  mode <- parseQueryString(if (is.null(query_string)) "" else query_string)$mode
  if (shotgun_enabled && identical(mode, "shotgun")) "shotgun" else "amplicon"
}

analysis_mode_selector <- function(mode) {
  if (!shotgun_enabled) return(NULL)
  tagList(
    tags$style(HTML("
      .tab-pane:has(> .analysis-mode) { row-gap: 0; padding-top: 4px; }
      .analysis-mode { margin: 0; }
      .analysis-mode ~ * .fileload-input-heading { margin-top: 4px; }
      .analysis-mode .form-group { margin: 0; width: 100%; }
      .analysis-mode .control-label { margin-right: 20px; }
      .analysis-mode .shiny-options-group { display: inline-flex; flex-wrap: wrap; gap: 4px 20px; }
      .analysis-mode .shiny-options-group > label { margin-inline: 0; }
    ")),
    div(class = "analysis-mode",
      radioButtons("analysis_type", "Analysis type", inline = TRUE, width = "100%",
                   choices = c("Amplicon" = "amplicon", "Shotgun Metagenomics" = "shotgun"),
                   selected = mode))
  )
}

analysis_queue <- analysis_queue_service(app_root_dir)

## App UI
build_ui <- function(mode, selected = NULL) {
  shotgun <- identical(mode, "shotgun")
  analysis_panel <- function(amplicon_ui, shotgun_ui) if (shotgun) shotgun_ui else amplicon_ui
  page_navbar(
    title = actionLink(
      "go_home",
      label = tagList(
        tags$img(
          src = "favicon.svg",
          alt = "",
          class = "navbar-brand-icon"
        ),
        tags$span("SimpleMicrobiome", class = "navbar-brand-name"),
        tags$span(simplemicrobiome_version, class = "navbar-app-version")
      ),
      style = "display: inline-flex; align-items: center; gap: 0.4rem; text-decoration: none; padding: 0;"
    ),
    window_title = "SimpleMicrobiome",
    id = "tab_panel_main",
    selected = selected,
    theme = bs_theme(
      version = 5,
      bootswatch = "flatly",
      primary = "#2c3e50"
    ),
    header = tagList(tags$head(
      tags$title("SimpleMicrobiome"),
      tags$link(rel = "icon", type = "image/svg+xml", href = "favicon.svg"),
      tags$link(rel = "icon", type = "image/png", sizes = "32x32", href = "261222_SimpleMicrobiome_icon_32.png"),
      tags$link(rel = "icon", type = "image/png", sizes = "64x64", href = "261222_SimpleMicrobiome_icon_64.png"),
      tags$link(rel = "apple-touch-icon", sizes = "180x180", href = "261222_SimpleMicrobiome_icon_180.png"),
      tags$script(src = "plot-scroll-layout.js", defer = NA),
      tags$script(src = "plot-size-controls.js", defer = NA),
      tags$script(src = "analysis-queue-display.js", defer = NA),
      tags$script(src = "plot-legend-readiness.js", defer = NA),
      tags$script(src = "profile-group-selectors.js", defer = NA),
      tags$link(rel = "stylesheet", href = "typography.css"),
      tags$style(HTML("
        .display-options-columns { container-type: inline-size; }
        .display-options-grid { display: grid; grid-template-columns: minmax(0, 1fr); gap: 0 8px; }
        .display-options-grid > .shiny-input-container:has(> label) { align-self: end; }
        @container (min-width: 160px) {
          .display-options-grid { grid-template-columns: var(--display-options-grid-columns, repeat(2, minmax(0, 1fr))); }
        }
        .plot-size-controls { position: relative; margin-bottom: 0.75rem; }
        .plot-size-controls[open] { margin-bottom: 0; }
        .plot-size-controls > summary { cursor: pointer; }
        .plot-size-controls[open] > summary { margin-bottom: 0.5rem; }
        .plot-size-controls[open] > summary .plot-size-status { display: none; }
        :root { --app-legend-width: 600px; }
        .app-plot-legend:not([data-legend-ready]) { display: none; }
        .app-plot-legend > div,
        .app-result-card,
        .app-result-separator,
        pre.shiny-text-output:not(.app-result-card *) {
          width: var(--app-legend-width);
          max-width: 100%;
          box-sizing: border-box;
        }
        .app-result-separator {
          margin: 14px 0 12px 0;
          border-top: 1px solid #d1d5db;
        }
        /* Leave room for the preview card's horizontal padding and borders. */
        .heatmap-comparison-card { min-width: min(100%, calc(var(--app-legend-width) + 33px)); }
        .app-card-close {
          flex: 0 0 auto;
          padding: 0.1rem 0.35rem;
          border: 0;
          border-radius: 0.25rem;
          background: transparent;
          color: #6b7280;
          font-size: 1rem;
          line-height: 1;
        }
        .app-card-close:hover { color: #111827; background: #f3f4f6; }
        .app-card-close:focus-visible { outline: 2px solid #2c3e50; outline-offset: 1px; }
        .app-result-card,
        .app-plot-legend > div {
          max-width: 100%;
          margin-top: 12px;
          padding: 12px 14px;
          border: 1px solid #e5e7eb;
          border-left: 4px solid #6b7280;
          border-radius: 8px;
          background: linear-gradient(180deg, #fcfcfd 0%, #f7f8fa 100%);
          box-shadow: 0 1px 2px rgba(0, 0, 0, 0.04);
          box-sizing: border-box;
          overflow-wrap: anywhere;
        }
        .app-status-card {
          height: 130px;
          overflow: auto;
          margin-bottom: 10px;
        }
        .app-status-card pre {
          margin: 0;
          padding: 0;
          border: 0;
          background: transparent;
          color: inherit;
          font-family: inherit;
          font-size: inherit;
          line-height: inherit;
          white-space: pre-wrap;
          overflow-wrap: anywhere;
        }
        .app-status-card p { margin-bottom: 0.4rem; }
        .profile-group-selectors[disabled] > .shiny-input-container { pointer-events: none; }
        .plot-status { display: grid; place-items: center; padding: 1rem; text-align: center; color: #334155; }
        .plot-status-message {
          display: inline-flex;
          align-items: center;
          gap: 0.5rem;
          max-width: 100%;
          padding: 8px 12px;
          border-radius: 6px;
          background: rgba(255, 255, 255, 0.94);
          overflow-wrap: anywhere;
        }
        .plot-status-message .spinner-border { flex: 0 0 auto; }
        .plot-refresh-overlay {
          position: fixed;
          z-index: 10;
          background: rgba(255, 255, 255, 0.58);
          pointer-events: none;
        }
        .plot-refresh-overlay[hidden] { display: none; }
        [data-plot-refresh-visible] { pointer-events: none; }
        .plot-status-note, .plot-status[data-plot-status=error] { color: #b91c1c; }
        .plot-status-full { max-width: 900px; }
        .plot-status-full > .plot-status { min-height: 700px; }
        .shiny-output-error > .plot-status { min-height: 12rem; }
        :root {
          --taxa-plot-loading-width: 900px;
          --taxa-plot-loading-height: 700px;
        }
        .taxa-comparison-result > .taxa-plot-stage:has(:is(.taxa-plot-container, .shiny-plot-output):is(:empty, .recalculating, .shiny-output-error)) + div,
        :is(.taxa-plot-stage, .taxa-barplot-view):has(.plotly.html-widget-output:is(.recalculating, .shiny-output-error, :not([data-taxa-ready]))) + .taxa-plot-details,
        :is(.taxa-plot-stage, .taxa-barplot-view):has(.taxa-plot-container:is(:empty, .recalculating, .shiny-output-error)) + .taxa-plot-details {
          display: none;
        }
        .taxa-plot-stage { position: relative; }
        .taxa-plot-stage .shiny-output-error-taxa-plot-wait {
          display: flex;
          align-items: center;
          justify-content: center;
          width: min(var(--taxa-plot-loading-width), 100%);
          min-height: var(--taxa-plot-loading-height);
          text-align: center;
          color: #334155;
        }
        .taxa-plot-stage:has(.plotly.html-widget-output:not(.shiny-output-error):not([data-taxa-ready])),
        .taxa-plot-stage:has(.shiny-plot-output:empty:not(.shiny-output-error)),
        .taxa-plot-stage:has(.taxa-plot-container:empty:not(.shiny-output-error)) {
          min-height: var(--taxa-plot-loading-height);
        }
        .taxa-plot-stage:has(.taxa-plot-container:empty:not(.shiny-output-error)) {
          width: min(var(--taxa-plot-loading-width), 100%);
        }
        .taxa-plot-loading {
          position: absolute;
          inset: 0;
          max-width: var(--taxa-plot-loading-width);
          display: none;
          align-items: center;
          justify-content: center;
          pointer-events: none;
          z-index: 1;
        }
        .taxa-plot-stage:has(.plotly.html-widget-output:not(.shiny-output-error, [data-taxa-ready], :has(.main-svg, .gl-container))) > .taxa-plot-loading,
        .taxa-plot-stage:has(.shiny-plot-output:empty:not(.shiny-output-error)) > .taxa-plot-loading,
        .taxa-plot-stage:has(.taxa-plot-container:empty:not(.shiny-output-error)) > .taxa-plot-loading {
          display: flex;
        }
        .analysis-queue-panel {
          position: sticky;
          top: 0;
          z-index: 1020;
          background: var(--bs-body-bg);
          border-bottom: 1px solid var(--bs-border-color);
        }
        .analysis-queue-panel summary {
          line-height: 1.5;
          padding-block: 0.375rem;
          cursor: pointer;
        }
        .analysis-queue-details {
          position: absolute;
          inset: 100% auto auto 0.75rem;
          width: min(42rem, calc(100% - 1.5rem));
          max-height: min(50vh, 22rem);
          overflow: auto;
          padding: 0.75rem 1rem;
          background: var(--bs-body-bg);
          border: 1px solid var(--bs-border-color);
          border-radius: 0.375rem;
          box-shadow: var(--bs-box-shadow-sm);
        }
        .analysis-run-queue-wait,
        .analysis-plot-wait { display: none; }
        .analysis-run-results > .analysis-run-queue-wait {
          width: min(var(--plot-area-width, 100%), 100%);
        }
        :is(.shiny-plot-output, .html-widget-output, .taxa-plot-stage .shiny-html-output,
            .shiny-html-output[data-loading-message]).shiny-output-error-analysis-queue-pending,
        .analysis-run-results[data-queue-pending] > .analysis-run-queue-wait {
          display: grid;
          place-content: center;
          min-height: 12rem;
          padding: 1rem;
          text-align: center;
          color: #334155;
        }
        .analysis-plot-stage { position: relative; max-width: 100%; }
        .analysis-plot-wait {
          position: absolute;
          inset: 0;
          pointer-events: none;
          z-index: 1;
        }
        .analysis-plot-stage:has(> :where(.shiny-plot-output:is(
          :empty:not(.shiny-output-error),
          .recalculating:not(.shiny-output-error),
          .shiny-output-error-analysis-queue-pending,
          .shiny-output-error-plot-status-loading
        ))) > .analysis-plot-wait { display: grid; }
        .analysis-plot-stage > .shiny-plot-output:is(
          .shiny-output-error-analysis-queue-pending, .shiny-output-error-plot-status-loading
        ),
        .analysis-run-results[data-queue-pending] :is(
          .shiny-output-error-analysis-queue-pending, .shiny-output-error-plot-status-loading
        ) { visibility: hidden; }
        .analysis-run-results[data-queue-pending] .analysis-plot-stage > .analysis-plot-wait {
          display: none;
        }
        [data-shiny-busy-spinners] :is(.analysis-plot-stage, .analysis-run-results[data-queue-pending])
          .recalculating::after { content: none; }
        /* Outputs that show the raw queue message (not the status template) get a spinner instead of Shiny's red 'Error:' prefix. */
        .shiny-output-error-analysis-queue-pending { color: #334155; }
        .shiny-output-error-analysis-queue-pending::before {
          content: '';
          display: inline-block;
          width: 1rem;
          height: 1rem;
          margin-right: 0.5rem;
          vertical-align: -0.125em;
          border: 0.2em solid currentColor;
          border-right-color: transparent;
          border-radius: 50%;
          animation: 0.75s linear infinite spinner-border;
        }
        .shiny-output-error-analysis-queue-pending:has(> .plot-status)::before { content: none; }
        /* In grid-centered plot outputs, keep the fallback spinner on the same line as the text. */
        .shiny-output-error-analysis-queue-pending:not(:has(> .plot-status)):is(.shiny-plot-output, .html-widget-output) {
          display: flex;
          align-items: center;
          justify-content: center;
        }
        .shiny-output-error-analysis-queue-pending:not(:has(> .plot-status))::before { flex: 0 0 auto; }
        .diversity-plot-stage {
          --taxa-plot-loading-width: var(--plot-area-width, var(--diversity-plot-width));
          --taxa-plot-loading-height: var(--plot-area-height, var(--diversity-plot-height));
          width: min(var(--taxa-plot-loading-width), 100%);
        }
        .diversity-plot-stage:has(> .taxa-plot-container.recalculating,
          .shiny-plot-output:is(.recalculating:not(.shiny-output-error), .shiny-output-error-plot-status-loading)) {
          min-height: var(--taxa-plot-loading-height);
        }
        .diversity-plot-stage:has(> .taxa-plot-container.recalculating,
          .shiny-plot-output:is(.recalculating:not(.shiny-output-error), .shiny-output-error-plot-status-loading))
          > .taxa-plot-loading {
          display: flex;
        }
        .diversity-plot-stage .shiny-plot-output.shiny-output-error-plot-status-loading {
          visibility: hidden;
        }
        [data-shiny-busy-spinners] .diversity-plot-stage .recalculating::after { content: none; }
        /* Taxa plots show one waiting message: while the analysis is queued or running,
           hide the queue message and show the same 'Preparing' overlay used while rendering. */
        /* Match the specificity of the generic queue-pending rule above so this plot-sized height wins. */
        .taxa-plot-stage :is(.shiny-plot-output, .html-widget-output, .shiny-html-output).shiny-output-error-analysis-queue-pending {
          visibility: hidden;
          width: min(var(--taxa-plot-loading-width), 100%);
          min-height: var(--taxa-plot-loading-height);
        }
        .taxa-plot-stage:has(.shiny-output-error-analysis-queue-pending) > .taxa-plot-loading {
          display: flex;
        }
        .taxa-plot-stage:has([data-plot-refresh-visible]) > .taxa-plot-loading,
        .heatmap-plot-stage:has([data-plot-refresh-visible]) .heatmap-wait-overlay,
        .analysis-plot-stage:has([data-plot-refresh-visible]) > .analysis-plot-wait,
        .analysis-run-results:has([data-plot-refresh-visible]) > .analysis-run-queue-wait {
          display: none;
        }
        [data-shiny-busy-spinners] [data-plot-refresh-visible].recalculating::after { content: none; }
        /* Keep status messages inside the plot area (sizes come from www/analysis-queue-display.js).
           Only the message box is sized: the output keeps its width, which some plots measure. */
        :is([data-plot-area] .shiny-plot-output, .shiny-plot-output[data-plot-area]).shiny-output-error {
          display: block;
          min-height: 0;
          padding: 0;
        }
        :is([data-plot-area] .shiny-plot-output, .shiny-plot-output[data-plot-area]).shiny-output-error > .plot-status {
          box-sizing: border-box;
          width: var(--plot-area-width, 100%);
          max-width: 100%;
          min-height: var(--plot-area-height, 12rem);
        }
        @media (min-width: 768px) and (min-height: 480px) {
          .plot-scroll-layout > div {
            max-height: var(--plot-scroll-height, calc(100vh - 5rem));
            overflow: auto;
            overscroll-behavior: contain;
            scrollbar-gutter: stable;
          }
        }
        .navbar { min-height: 40px; z-index: 1030; }
        .navbar-brand { padding-top: 6px; padding-bottom: 6px; line-height: 1.1; }
        .navbar-app-version { color: #fff; white-space: nowrap; }
        #go_home, #go_home .action-label { display: inline-flex; align-items: center; gap: 0.4rem; }
        .navbar-brand-icon { height: 26px; width: 26px; display: block; }
        .navbar-brand-name { color: #fff; letter-spacing: 0.01em; white-space: nowrap; }
        .navbar .container-fluid { gap: 0.2rem; }
        .navbar-brand { margin-right: 0.2rem !important; }
        .navbar-nav .nav-link { padding-top: 6px; padding-bottom: 6px; line-height: 1.1; }
        .navbar-nav .nav-link[data-value='Top'] { display: none !important; }
        .sidebar h4 { margin-bottom: 0.45rem; }
        .sidebar .shiny-input-container {
          margin-bottom: 5px;
        }
        .sidebar .control-label,
        .sidebar .form-label {
          margin-bottom: 2px;
        }
        .sidebar .form-group {
          margin-bottom: 5px;
        }
        .sidebar hr {
          margin-top: 6px;
          margin-bottom: 6px;
        }
        .sidebar details {
          margin-top: 2px !important;
        }
        .sidebar details:not(.plot-size-controls[open]) {
          margin-bottom: 2px !important;
        }
        .sidebar .help-block {
          margin-top: 1px;
          margin-bottom: 2px;
        }
        .display-options-end { display: flow-root; }
        .display-options-stack { display: grid; gap: 8px; }
        .display-options-stack > .shiny-html-output:empty { display: none; }
        .sidebar .display-options-end .display-options-stack > details,
        .sidebar .display-options-stack > .shiny-html-output > details {
          margin-block: 0 !important;
        }
        .display-options-end > .btn { display: block; width: fit-content; }
        .display-options-end > .shiny-input-container,
        .display-options-end > [data-display-if] > .shiny-input-container,
        .display-options-end .display-options-columns:last-child > .display-options-grid > .shiny-input-container,
        .display-options-end .selectize-control { margin-bottom: 0; }
        .display-options-end > details { margin-bottom: 0 !important; }
        .tabbable > .nav-tabs { flex-wrap: nowrap; overflow-x: auto; overflow-y: hidden; }
      .tabbable > .nav-tabs .nav-link { padding: 5px 8px; white-space: nowrap; }
      hr.display-options-divider { margin-top: 6px; }
        hr.display-options-divider.with-input-spacing { margin-top: 11px; }
      "))
    ), lapply(c("waiting", "loading", "error"), function(state) {
      tags$template(id = paste0("plot-status-template-", state), plot_status_ui("", state))
    }), tags$details(
      id = "analysis_queue_panel",
      class = "container-fluid analysis-queue-panel",
      tags$summary("Analysis queue", tags$span(" \u00b7 ", `aria-hidden` = "true"),
                   tags$span(role = "status", textOutput("analysis_queue_summary", inline = TRUE))),
      uiOutput("analysis_queue_status", class = "analysis-queue-details")
    )),
  
    nav_panel(
      title = "Top",
      icon = icon("house"),
      mod_top_ui("mod_top", shotgun = shotgun_enabled)
    ),
    nav_panel(
      title = "Data Loading",
      icon = icon("upload"),
      analysis_mode_selector(mode),
      # The wrapper keeps the loader a single item in the tab layout.
      div(analysis_panel(mod_fileload_ui("mod_fileload"), mod_shotgun_fileload_ui("shotgun_load")))
    ),
    nav_panel(
      title = "Preprocessing",
      icon = icon("sliders"),
      analysis_panel(mod_preprocessing_ui("mod_preprocessing"), mod_shotgun_preprocessing_ui("shotgun_prep"))
    ),
    
    nav_menu(
      title = "Taxa Profiles",
      icon = icon("chart-line"),
      nav_panel("Taxa Bar Plot", icon = icon("chart-bar"), analysis_panel(mod_barplot_ui("mod_barplot"),
        mod_barplot_ui("sg_bar", shotgun = TRUE))),
      nav_panel("Taxa Bubble Plot", icon = icon("circle"), analysis_panel(mod_taxa_summary_ui("mod_taxa_summary"),
        mod_taxa_summary_ui("sg_bubble", shotgun = TRUE))),
      nav_panel("Taxonomic Tree", icon = icon("sitemap"), analysis_panel(mod_taxonomic_tree_ui("mod_taxonomic_tree"),
        mod_taxonomic_tree_ui("sg_tree", shotgun = TRUE))),
      nav_panel("Taxa Comparison", icon = icon("square-poll-vertical"), analysis_panel(mod_taxa_comparison_ui("mod_taxa_comparison"),
        mod_taxa_comparison_ui("sg_compare", shotgun = TRUE)))
    ),
  
    nav_menu(
      title = "Diversity",
      icon = icon("dna"),
      nav_panel("Alpha Diversity", icon = icon("circle-nodes"), analysis_panel(mod_alpha_ui("mod_alpha"),
        mod_alpha_ui("sg_alpha", shotgun = TRUE))),
      nav_panel("Beta Diversity", icon = icon("project-diagram"), analysis_panel(mod_beta_ui("mod_beta"),
        mod_beta_ui("sg_beta", shotgun = TRUE))),
      nav_panel("Constrained Ordination", icon = icon("arrows-up-down-left-right"), analysis_panel(mod_biplot_ui("mod_biplot"),
        mod_biplot_ui("sg_biplot", shotgun = TRUE)))
    ),
  
    if (shotgun) functional_menu(),
    nav_menu(
      title = "Differential Abundance",
      icon = icon("vial-circle-check"),
      if (!shotgun) nav_panel("ANCOM-BC2", icon = icon("vial-circle-check"), mod_ancom_ui("mod_ancom")),
      if (!shotgun) nav_panel("MaAsLin2", icon = icon("flask"), mod_maaslin2_ui("mod_maaslin2")),
      nav_panel("MaAsLin3", icon = icon("flask"), analysis_panel(mod_maaslin3_ui("mod_maaslin3"),
        mod_maaslin3_ui("sg_maaslin3", shotgun = TRUE))),
      if (shotgun) nav_panel("Functional MaAsLin3", icon = icon("flask"),
        mod_maaslin3_ui("fn_maaslin3", shotgun = TRUE, functional = TRUE)),
      nav_panel("Random Forest", icon = icon("tree"), analysis_panel(mod_randomforest_ui("mod_randomforest"),
        mod_randomforest_ui("sg_randomforest", shotgun = TRUE)))
    ),
  
    if (!shotgun) nav_menu(
      title = "Network",
      icon = icon("diagram-project"),
      nav_panel("SparCC", icon = icon("share-nodes"), mod_sparcc_ui("mod_sparcc")),
      nav_panel("SPIEC-EASI", icon = icon("diagram-project"), mod_spieceasi_ui("mod_spieceasi"))
    ),
    nav_menu(
      title = "Association",
      icon = icon("diagram-next"),
      nav_panel("Association Heatmap", icon = icon("table-cells"), analysis_panel(mod_heatmap_ui("mod_heatmap"),
        mod_heatmap_ui("sg_heatmap", shotgun = TRUE))),
      nav_panel("Taxa Correlogram", icon = icon("braille"), analysis_panel(mod_taxa_correlogram_ui("mod_taxa_correlogram"),
        mod_taxa_correlogram_ui("sg_correlogram", shotgun = TRUE))),
      nav_panel("Core & Indicator Taxa", icon = icon("layer-group"), analysis_panel(mod_upset_ui("mod_upset"),
        mod_upset_ui("sg_upset", shotgun = TRUE)), value = "mod_upset"),
      if (shotgun) nav_panel("Functional Association Heatmap", icon = icon("table-cells"),
        mod_heatmap_ui("fn_heatmap", shotgun = TRUE, functional = TRUE)),
      if (shotgun) nav_panel("Functional Correlogram", icon = icon("braille"),
        mod_taxa_correlogram_ui("fn_correlogram", shotgun = TRUE, functional = TRUE)),
      if (shotgun) nav_panel("Function-Taxa Correlation", icon = icon("link"), mod_function_taxa_ui("function_taxa"))
    ),
    nav_panel(
      title = "Citation",
      icon = icon("book"),
      mod_citation_ui("mod_citation")
    )
  )
}

# Pages are static per analysis type, so build each one on first use and reuse it.
page_cache <- new.env(parent = emptyenv())
ui <- function(request) {
  # An explicit mode comes from the selector, which belongs to Data Loading.
  chosen <- shotgun_enabled && !is.null(parseQueryString(request$QUERY_STRING)$mode)
  mode <- analysis_mode(request$QUERY_STRING)
  key <- paste(mode, chosen)
  if (is.null(page_cache[[key]])) {
    page_cache[[key]] <- build_ui(mode, selected = if (chosen) "Data Loading")
  }
  page_cache[[key]]
}

## App Server
# Registers the 16S workflow. Returns the reactives that other code inspects.
amplicon_server <- function(input, session, active_tab, app_ready) {
  file_data <- mod_fileload_server("mod_fileload", app_ready = app_ready)
  ps_obj_initial <- file_data$ps_initial

  observeEvent(input[["mod_fileload-next_step"]], {
    req(file_data$load_completed(), !file_data$load_in_progress())
    nav_select("tab_panel_main", "Preprocessing", session = session)
  })

  session_metadata <- reactiveVal(NULL)
  observeEvent(ps_obj_initial(), session_metadata(NULL), ignoreNULL = FALSE, priority = 100)

  with_session_metadata <- function(ps) {
    metadata <- session_metadata()
    if (is.null(ps) || is.null(metadata)) return(ps)
    ids <- phyloseq::sample_names(ps)
    phyloseq::sample_data(ps) <- phyloseq::sample_data(metadata[ids, , drop = FALSE])
    ps
  }

  full_metadata <- reactive({
    ps <- req(ps_obj_initial())
    if (!is.null(session_metadata())) return(session_metadata())
    as(phyloseq::sample_data(ps), "data.frame")
  })
  meta_vars <- reactive(names(full_metadata()))
  preprocessing_data <- mod_preprocessing_server("mod_preprocessing", ps_obj_initial,
                                                active_tab,
                                                full_metadata, session_metadata)
  ps_obj_filtered_raw <- reactive(with_session_metadata(preprocessing_data$ps_filtered_raw()))
  
  plot_order <- preprocessing_data$plot_order

  taxa_comparison_input <- profile_plot_servers(
    "amplicon", ps_obj_filtered_raw, meta_vars, active_tab, plot_order
  )
  mod_alpha_server("mod_alpha", ps_obj_filtered_raw, meta_vars, active_tab, plot_order)
  mod_beta_server(
    "mod_beta", ps_obj_filtered_raw, meta_vars, plot_order,
    full_metadata = full_metadata,
    apply_metadata_column = function(column, values) {
      metadata <- full_metadata()
      metadata[[column]] <- unname(values[rownames(metadata)])
      session_metadata(metadata)
    }
  )
  da_sources <- list(
    "ANCOM-BC2" = mod_ancom_server("mod_ancom", ps_obj_filtered_raw, plot_order),
    "MaAsLin2" = mod_maaslin2_server("mod_maaslin2", ps_obj_filtered_raw, plot_order),
    "MaAsLin3" = mod_maaslin3_server("mod_maaslin3", ps_obj_filtered_raw, plot_order)
  )
  mod_taxonomic_tree_server("mod_taxonomic_tree", ps_obj_filtered_raw,
                            active = reactive(identical(active_tab(), "Taxonomic Tree")),
                            da_sources = da_sources)
  mod_randomforest_server("mod_randomforest", ps_obj_filtered_raw)
  mod_spieceasi_server("mod_spieceasi", ps_obj_filtered_raw)
  mod_sparcc_server("mod_sparcc", ps_obj_filtered_raw)
  mod_heatmap_server("mod_heatmap", ps_obj_filtered_raw, meta_vars, plot_order,
                     active = reactive(identical(active_tab(), "Association Heatmap")),
                     comparison_input = taxa_comparison_input)
  mod_taxa_correlogram_server("mod_taxa_correlogram", ps_obj_filtered_raw,
                              active = reactive(identical(active_tab(), "Taxa Correlogram")))
  mod_upset_server("mod_upset", ps_obj_filtered_raw, plot_order,
                   active = reactive(identical(active_tab(), "mod_upset")))
  mod_biplot_server("mod_biplot", ps_obj_filtered_raw, meta_vars)
  list(data = ps_obj_initial, taxa_comparison_input = taxa_comparison_input)
}

# Offer the other analysis type. Switching opens a new page, so confirm when data is loaded.
register_analysis_mode_switch <- function(input, session, mode, has_data) {
  open_mode <- function(target) {
    session$updateQueryString(paste0("?mode=", target), mode = "replace")
    session$reload()
  }
  observeEvent(input$analysis_type, {
    req(input$analysis_type %in% c("amplicon", "shotgun"), input$analysis_type != mode)
    if (!has_data()) return(open_mode(input$analysis_type))
    showModal(modalDialog(
      title = "Switch analysis type?",
      "The app restarts for the other analysis type. Loaded data, edits and results are cleared.",
      "Use Save Session first to keep the input tables in this browser.",
      footer = tagList(actionButton("cancel_mode_switch", "Cancel"),
                       actionButton("confirm_mode_switch", "Switch", class = "btn-primary"))
    ))
  })
  observeEvent(input$cancel_mode_switch, {
    updateRadioButtons(session, "analysis_type", selected = mode)
    removeModal()
  })
  observeEvent(input$confirm_mode_switch, open_mode(input$analysis_type))
}

app_server <- function(mode) function(input, output, session) {
  observeEvent(input$go_home, {
    updateTabsetPanel(session, inputId = "tab_panel_main", selected = "Top")
  })

  app_ready <- reactiveVal(FALSE)
  in_shotgun <- identical(mode, "shotgun")
  active_tab <- reactive({
    if (in_shotgun) shotgun_active_tab(input$tab_panel_main) else input$tab_panel_main
  })
  session$userData$active_plot_tab <- active_tab
  session$userData$analysis_queue <- analysis_queue_client(analysis_queue, session)
  queue_panel <- analysis_queue_panel(session$userData$analysis_queue)
  output$analysis_queue_summary <- queue_panel$summary
  output$analysis_queue_status <- queue_panel$details
  outputOptions(output, "analysis_queue_status", suspendWhenHidden = FALSE)

  workspace <- if (in_shotgun) {
    shotgun_server(session, active_tab, app_ready)
  } else {
    amplicon_server(input, session, active_tab, app_ready)
  }
  if (shotgun_enabled) {
    register_analysis_mode_switch(input, session, mode, function() !is.null(workspace$data()))
  }
  mod_citation_server("mod_citation", simplemicrobiome_version)
  mod_top_server("mod_top")

  observeEvent(input[[if (in_shotgun) "shotgun_load-reset_all_app" else "mod_fileload-reset_all_app"]],
               session$reload())
  session$onFlushed(function() app_ready(TRUE), once = TRUE)
}

server <- function(input, output, session) {
  app_server(analysis_mode(isolate(session$clientData$url_search)))(input, output, session)
}

start_periodic_gc <- function() {
  interval <- suppressWarnings(as.numeric(Sys.getenv("SIMPLEMICROBIOME_GC_INTERVAL_SECONDS", unset = "0")))
  if (!is.finite(interval) || interval < 0) {
    stop("SIMPLEMICROBIOME_GC_INTERVAL_SECONDS must be a non-negative number.", call. = FALSE)
  }
  if (interval == 0) return(invisible(NULL))

  collect <- function() {
    gc(full = TRUE)
    cancel <<- later::later(collect, delay = interval)
  }
  cancel <- later::later(collect, delay = interval)
  shiny::onStop(function() cancel(), session = NULL)
}

# Compiling the large module servers delays the first session by several seconds and
# the heavy calculations run elsewhere. Queue workers are separate processes and keep the JIT compiler.
disable_jit <- function() {
  previous <- compiler::enableJIT(0)
  shiny::onStop(function() compiler::enableJIT(previous), session = NULL)
}

shinyApp(ui, server, onStart = function() {
  disable_jit()
  start_periodic_gc()
})
