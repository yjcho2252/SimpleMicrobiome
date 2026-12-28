# Normalize within the selected functional table before plot display filters.
functional_feature_name <- function(x) {
  if (!is.null(x$grouping)) return(x$grouping$level)
  if (identical(x$source, "Meteor2")) x$kind else "Pathway"
}
pathway_plot_values <- function(profile, metadata, module_type = "") {
  data <- pathway_data(profile, metadata, module_type = module_type)
  pathway_plot_matrix(data, profile)
}

pathway_labels <- function(profile, ids) {
  labels <- if (is.null(profile$display)) ids else unname(profile$display[ids])
  # Groups from a functional hierarchy already carry their names.
  labels[is.na(labels)] <- ids[is.na(labels)]
  labels[labels == "Others"] <- "Others (pathway)"
  labels
}

pathway_plot_matrix <- function(data, profile) {
  if (!data$renormalized) {
    data$abundance <- sample_proportions(data$abundance, 100)
    data$renormalized <- TRUE
  }
  labels <- pathway_labels(profile, rownames(data$abundance))
  plot <- shotgun_plot_matrix(data, labels, "No positive feature totals. Select other samples.")
  plot$kind <- profile$kind
  plot$module_type <- data$module_type
  plot$grouping <- data$grouping
  plot
}

pathway_plot_input <- function(source, output) {
  force(source)
  output$shotgun_info <- renderUI({
    x <- source()
    tags$p(class = "sg-info", x$source, " | ", ncol(x$values), " samples. ",
           if (x$source == "Meteor2") paste(x$kind, x$module_type, "| Share of the selected feature sum per sample.")
           else "Percent of community pathway abundance per sample. Stratified and special rows excluded.",
           function_grouping_note(x$grouping),
           if (length(x$excluded)) paste("Zero-total samples omitted:", length(x$excluded),
                                         paste(head(x$excluded, 5L), collapse = ", ")))
  })
  source
}
