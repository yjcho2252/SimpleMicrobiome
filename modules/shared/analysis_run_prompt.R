analysis_run_view <- function(ns, run_id, ...) {
  started <- sprintf("input.%s > 0", run_id)
  shiny::tagList(
    shiny::conditionalPanel(
      paste0("!(", started, ")"), ns = ns,
      shiny::tags$div(style = "max-width: 900px;", shiny::plotOutput(ns("run_prompt"), height = 700))
    ),
    shiny::conditionalPanel(
      started, ns = ns, id = ns(paste0(run_id, "_queue_results")), class = "analysis-run-results",
      shiny::tags$div(class = "analysis-run-queue-wait", role = "status", "Analysis queued or running."),
      ...
    )
  )
}

analysis_run_prompt <- function(button_label, note = NULL) {
  force(button_label)
  force(note)
  shiny::renderPlot({
    graphics::plot.new()
    graphics::text(0.5, 0.5, sprintf("Click '%s' to start analysis.", button_label), cex = 0.85)
    if (!is.null(note)) {
      message <- note()
      if (length(message)) graphics::text(0.5, 0.46, message, col = "#b91c1c", font = 2, cex = 0.85)
    }
  }, res = 110)
}

automatic_analysis_view <- function(ns, ..., prompt_overlay = NULL) {
  prompt <- shiny::plotOutput(ns("run_prompt"), height = 700)
  if (!is.null(prompt_overlay)) prompt <- prompt_overlay(prompt)
  shiny::tagList(
    shiny::conditionalPanel(
      "output.result_visibility !== 'ready'", ns = ns,
      shiny::tags$div(style = "max-width: 900px;", prompt)
    ),
    shiny::conditionalPanel("output.result_visibility === 'ready'", ..., ns = ns)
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

register_automatic_analysis_status <- function(output, active, result, initial_message,
                                               updating_message = "Updating analysis...") {
  has_result <- shiny::reactiveVal(FALSE)
  state <- shiny::reactive({
    shiny::req(isTRUE(active()), cancelOutput = TRUE)
    tryCatch({
      result()
      has_result(TRUE)
      list(ready = TRUE)
    }, `analysis-queue-pending` = function(e) {
      list(ready = shiny::isolate(has_result()), detail = updating_message)
    }, shiny.silent.error = function(e) {
      has_result(FALSE)
      detail <- conditionMessage(e)
      list(ready = FALSE, detail = if (nzchar(detail)) detail else initial_message)
    }, error = function(e) {
      has_result(FALSE)
      message("Automatic analysis failed: ", conditionMessage(e))
      list(ready = FALSE, detail = "The analysis could not be generated. Check the analysis settings.")
    })
  })
  output$result_visibility <- shiny::renderText(if (state()$ready) "ready" else "waiting")
  shiny::outputOptions(output, "result_visibility", suspendWhenHidden = FALSE)
  output$run_prompt <- shiny::renderPlot({
    current <- state()
    shiny::req(!current$ready)
    graphics::plot.new()
    graphics::text(0.5, 0.5, paste(strwrap(current$detail, width = 75), collapse = "\n"), cex = 0.85)
  }, res = 110)
}
