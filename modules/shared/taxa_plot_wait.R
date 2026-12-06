plot_status_ui <- function(message, state = "waiting", class = NULL, note = NULL) {
  shiny::tags$div(
    class = paste(c("plot-status", class), collapse = " "),
    role = if (state == "error") "alert" else "status",
    `data-plot-status` = state,
    shiny::tags$div(
      class = "plot-status-message",
      if (state == "loading") shiny::tags$span(class = "spinner-border spinner-border-sm", `aria-hidden` = "true"),
      shiny::tags$div(shiny::tags$span(class = "plot-status-text", message),
                      if (length(note)) shiny::tags$div(class = "plot-status-note", note))
    )
  )
}

plot_status_stop <- function(message, state = "waiting") {
  shiny::validate(shiny::need(FALSE, message), errorClass = paste0("plot-status-", state))
}

# The one wording used while an analysis is queued, running or being drawn.
plot_loading_message <- function(label = "results") {
  sprintf("Preparing the %s. Please wait...", label)
}

# Names the plot in the queue wait message (www/analysis-queue-display.js reads the attribute).
with_plot_loading_message <- function(tag, label) {
  htmltools::tagAppendAttributes(tag, `data-loading-message` = plot_loading_message(label))
}

# Renders plotOutput(id) at the size of the module's width/height inputs (use with uiOutput),
# so wait and error messages are centered in the plot area, as in Beta Diversity.
fixed_size_plot_ui <- function(id, default_width, default_height,
                               width_input = "plot_width", height_input = "plot_height", ...,
                               plot_label = NULL,
                               session = shiny::getDefaultReactiveDomain()) {
  px <- function(value, default) {
    value <- suppressWarnings(as.numeric(value))
    if (length(value) == 1L && is.finite(value) && value > 0) round(value) else default
  }
  shiny::renderUI({
    width <- paste0(px(session$input[[width_input]], default_width), "px")
    plot <- shiny::plotOutput(
      session$ns(id),
      width = width,
      height = paste0(px(session$input[[height_input]], default_height), "px"),
      ...
    )
    if (is.null(plot_label)) plot else analysis_plot_loading(plot, plot_label, width)
  })
}

# For plots whose size is computed on the server: sends the size to the element with this id
# (a plot output or a wrapper marked with data-plot-area) so its status messages match the plot.
register_plot_area_size <- function(id, size, active = function() TRUE,
                                    session = shiny::getDefaultReactiveDomain()) {
  px <- function(value) {
    value <- suppressWarnings(as.numeric(value))
    if (length(value) == 1L && is.finite(value) && value > 0) round(value) else NULL
  }
  shiny::observe({
    shiny::req(isTRUE(active()))
    dims <- tryCatch(size(), error = function(e) NULL)
    shiny::req(!is.null(dims))
    session$sendCustomMessage("plot-area-size", list(
      id = session$ns(id), width = px(dims$width), height = px(dims$height)
    ))
  })
}

plot_data_wait_view <- function(ns, ...) {
  shiny::tagList(
    shiny::conditionalPanel(
      "output.plot_data_ready !== 'ready'", ns = ns,
      shiny::uiOutput(ns("plot_data_wait"), class = "plot-status-full")
    ),
    shiny::conditionalPanel("output.plot_data_ready === 'ready'", ..., ns = ns)
  )
}

register_plot_data_wait <- function(output, ps_obj, plot_label) {
  output$plot_data_ready <- shiny::renderText({
    ps <- ps_obj()
    if (!is.null(ps) && phyloseq::nsamples(ps) >= 1L) "ready" else "waiting"
  })
  shiny::outputOptions(output, "plot_data_ready", suspendWhenHidden = FALSE)
  output$plot_data_wait <- shiny::renderUI({
    tryCatch({
      validate_taxa_plot_data(ps_obj(), plot_label)
      NULL
    }, shiny.silent.error = function(e) plot_status_ui(conditionMessage(e)))
  })
}

taxa_plot_loading <- function(plot_label) {
  plot_status_ui(plot_loading_message(plot_label), "loading", class = "taxa-plot-loading")
}

diversity_plot_stage <- function(ns, id, plot_ui_id, plot_label, default_width, default_height) {
  shiny::tags$div(
    id = ns(id),
    class = "taxa-plot-stage diversity-plot-stage",
    style = sprintf("--diversity-plot-width: %spx; --diversity-plot-height: %spx;",
                    default_width, default_height),
    `data-plot-area` = NA,
    shiny::uiOutput(ns(plot_ui_id), class = "taxa-plot-container",
                    `data-loading-message` = plot_loading_message(plot_label)),
    taxa_plot_loading(plot_label)
  )
}

validate_taxa_plot_data <- function(ps, plot_label) {
  shiny::validate(
    shiny::need(!is.null(ps), sprintf("Load and preprocess data to view the %s.", plot_label)),
    shiny::need(is.null(ps) || phyloseq::nsamples(ps) >= 1L, "At least one sample is required."),
    errorClass = "taxa-plot-wait"
  )
}
