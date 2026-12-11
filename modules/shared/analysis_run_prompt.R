analysis_plot_loading <- function(plot, label, width = "100%") {
  shiny::tags$div(
    class = "analysis-plot-stage",
    style = sprintf("width: %s;", width),
    with_plot_loading_message(plot, label),
    plot_status_ui(plot_loading_message(label), "loading", class = "analysis-plot-wait")
  )
}

analysis_run_view <- function(ns, run_id, ..., loading_label = "results") {
  started <- sprintf("input.%s > 0", run_id)
  shiny::tagList(
    shiny::conditionalPanel(
      paste0("!(", started, ")"), ns = ns,
      shiny::uiOutput(ns("run_prompt"), class = "plot-status-full")
    ),
    shiny::conditionalPanel(
      started, ns = ns, id = ns(paste0(run_id, "_queue_results")), class = "analysis-run-results",
      plot_status_ui(plot_loading_message(loading_label), "loading", class = "analysis-run-queue-wait"),
      ...
    )
  )
}

register_analysis_run_width <- function(run_id, default_width, width_input = "plot_width",
                                        session = shiny::getDefaultReactiveDomain()) {
  register_plot_area_size(paste0(run_id, "_queue_results"), function() {
    width <- suppressWarnings(as.numeric(session$input[[width_input]]))
    if (length(width) != 1L || !is.finite(width) || width <= 0) width <- default_width
    list(width = width)
  }, session = session)
}

analysis_run_prompt <- function(button_label, note = NULL) {
  force(button_label)
  force(note)
  shiny::renderUI({
    plot_status_ui(sprintf("Click '%s' to start analysis.", button_label), note = if (!is.null(note)) note())
  })
}

automatic_analysis_view <- function(ns, ...) {
  shiny::tagList(
    shiny::conditionalPanel(
      "output.result_visibility !== 'ready'", ns = ns,
      shiny::uiOutput(ns("run_prompt"), class = "plot-status-full")
    ),
    shiny::conditionalPanel("output.result_visibility === 'ready'", ..., ns = ns,
                            id = ns("automatic_analysis_results"))
  )
}

req_active_analysis <- function(active) {
  # Successful computations do not depend on tab visibility.
  if (!isTRUE(shiny::isolate(active()))) shiny::req(isTRUE(active()))
}

automatic_analysis <- function(label, active, inputs, compute, helpers = list()) {
  opened <- shiny::reactiveVal(FALSE)
  shiny::observeEvent(active(), {
    if (isTRUE(active())) opened(TRUE)
  })
  queued_analysis(label, function() {
    shiny::req(opened())
    inputs()
  }, compute, helpers = helpers, active = active)
}

register_automatic_analysis_status <- function(output, active, result, initial_message, # nolint: object_length_linter.
                                               updating_message = plot_loading_message()) {
  has_result <- shiny::reactiveVal(FALSE)
  state <- shiny::reactive({
    shiny::req(isTRUE(active()), cancelOutput = TRUE)
    tryCatch({
      result()
      has_result(TRUE)
      list(ready = TRUE)
    }, `analysis-queue-pending` = function(e) {
      list(ready = shiny::isolate(has_result()), detail = updating_message, state = "loading")
    }, shiny.silent.error = function(e) {
      has_result(FALSE)
      detail <- conditionMessage(e)
      list(ready = FALSE, detail = if (nzchar(detail)) detail else initial_message,
           state = if (inherits(e, c("plot-status-error", "analysis-failed"))) "error" else "waiting")
    }, error = function(e) {
      has_result(FALSE)
      message("Automatic analysis failed: ", conditionMessage(e))
      list(ready = FALSE, detail = "The analysis could not be generated. Check the analysis settings.", state = "error")
    })
  })
  session <- shiny::getDefaultReactiveDomain()
  shiny::observe({
    current <- state()
    session$sendCustomMessage("analysis-queue-result-pending", list(
      id = session$ns("automatic_analysis_results"),
      pending = isTRUE(current$ready) && identical(current$state, "loading")
    ))
  })
  output$result_visibility <- shiny::renderText(if (state()$ready) "ready" else "waiting")
  shiny::outputOptions(output, "result_visibility", suspendWhenHidden = FALSE)
  output$run_prompt <- shiny::renderUI({
    current <- state()
    shiny::req(!current$ready)
    plot_status_ui(current$detail, current$state)
  })
}
