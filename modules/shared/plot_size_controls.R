display_options_grid <- function(..., columns = NULL) {
  shiny::tags$div(
    class = "display-options-columns",
    shiny::tags$div(
      class = "display-options-grid",
      style = if (!is.null(columns)) paste0("--display-options-grid-columns: ", columns),
      ...
    )
  )
}

display_options_end <- function(..., keep_input_spacing = FALSE) {
  divider_class <- if (keep_input_spacing) {
    "display-options-divider with-input-spacing"
  } else {
    "display-options-divider"
  }
  shiny::tagList(
    shiny::tags$div(class = "display-options-end", ...),
    shiny::tags$hr(class = divider_class)
  )
}

plot_size_controls <- function(width_input, height_input) {
  shiny::tags$details(
    class = "plot-size-controls",
    shiny::tags$summary(
      "Plot Size",
      shiny::tags$span(class = "plot-size-status", " · Manual")
    ),
    display_options_grid(width_input, height_input)
  )
}

automatic_plot_size_inputs <- function(ns, width_input, height_input) {
  shiny::tags$div(
    "data-plot-size-edit" = ns("plot_size_edit"),
    shiny::tags$div(
      hidden = NA,
      shiny::textInput(ns("plot_size_revision"), NULL, value = "")
    ),
    display_options_grid(width_input, height_input)
  )
}

plot_size_overrides <- function(input, session, context, dimensions,
                                maximum = c(width = Inf, height = Inf)) {
  axes <- c("width", "height")
  overrides <- shiny::reactiveVal(list())
  revision <- shiny::reactiveVal(0L)
  previous_context <- NULL
  displayed <- NULL

  # Discard edits from the previous plot before processing new input events.
  shiny::observeEvent(context(), {
    current_context <- context()
    if (!identical(current_context, previous_context)) {
      previous_context <<- current_context
      overrides(list())
      revision(revision() + 1L)
    }
  }, priority = 100)

  shiny::observeEvent(input$plot_size_edit, {
    edit <- input$plot_size_edit
    if (!is.list(edit) || !identical(edit$revision, as.character(revision())) ||
        !identical(displayed$revision, revision()) ||
        !is.character(edit$axis) || length(edit$axis) != 1L || !edit$axis %in% axes ||
        !is.numeric(edit$value) || length(edit$value) != 1L ||
        !is.finite(edit$value) || edit$value < 1 || edit$value != round(edit$value) ||
        edit$value > displayed$maximum[[edit$axis]]) return()
    values <- overrides()
    values[[edit$axis]] <- edit$value
    overrides(values)
  })

  shiny::observe({
    current_revision <- revision()
    shiny::req(current_revision > 0L)
    size <- dimensions()
    values <- vapply(axes, function(axis) round(size[[axis]]), numeric(1))
    shiny::req(all(is.finite(values) & values > 0))
    new_plot <- !identical(displayed$revision, current_revision)
    limits <- pmax(maximum, values)
    if (!new_plot) limits <- pmax(limits, displayed$maximum)
    for (axis in axes) {
      if (new_plot || !identical(displayed$values[[axis]], values[[axis]]) ||
          !identical(displayed$maximum[[axis]], limits[[axis]])) {
        shiny::updateNumericInput(
          session, paste0("plot_", axis), value = values[[axis]],
          max = if (is.finite(limits[[axis]])) limits[[axis]]
        )
      }
    }
    if (new_plot) {
      shiny::updateTextInput(session, "plot_size_revision", value = as.character(current_revision))
    }
    displayed <<- list(revision = current_revision, values = values, maximum = limits)
  })

  overrides
}
