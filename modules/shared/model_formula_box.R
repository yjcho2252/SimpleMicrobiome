model_formula_box <- function(lines, detail = NULL) {
  shiny::tags$div(
    class = "app-caption", style = "padding: 8px; background: #f8fafc; border: 1px solid #d9e2ec; border-radius: 6px; margin-bottom: 8px;",
    shiny::tags$strong("Model Formula"),
    lapply(lines, function(line) shiny::tags$div(line, style = "overflow-wrap: anywhere;")),
    if (!is.null(detail)) shiny::tags$div(detail, style = "margin-top: 4px; color: #4b5563;")
  )
}
