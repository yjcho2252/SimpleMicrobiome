differential_download_section <- function(ns, run_id, ...) {
  shiny::conditionalPanel(
    sprintf("input.%s > 0", run_id),
    ns = ns,
    class = "differential-download-section",
    shiny::hr(),
    shiny::h5(shiny::icon("download"), "Download"),
    ...
  )
}

differential_download_button <- function(output_id, label) {
  shiny::downloadButton(
    output_id,
    label,
    style = paste(
      "width: 144px; max-width: 100%; min-height: 34px; margin-bottom: 4px;",
      "display: flex; align-items: center; justify-content: center; gap: 4px;",
      "font-size: 11px; line-height: 1.2; padding: 3px 6px; white-space: normal;"
    )
  )
}
