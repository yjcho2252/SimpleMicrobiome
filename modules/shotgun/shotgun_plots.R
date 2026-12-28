# Both shotgun profile families expose the same plot matrix, labels and
# ordered metadata. Taxonomic plots can additionally carry unclassified shares.
shotgun_plot_matrix <- function(data, labels, empty_message) {
  keep <- is.finite(data$abundance[1L, ])
  validate(need(any(keep), empty_message))
  values <- data$abundance[, keep, drop = FALSE]
  ids <- colnames(values)
  list(source = data$source, values = values, labels = labels,
       metadata = data$metadata[ids, , drop = FALSE],
       excluded = colnames(data$abundance)[!keep],
       renormalized = data$renormalized,
       unclassified = if (!data$renormalized) data$unclassified[ids])
}

shotgun_plot_input <- function(source, input, output, session, rank_id, functional = FALSE) {
  force(source)
  if (functional) return(pathway_plot_input(source, output))
  taxonomic_plot_input(source, input, output, session, rank_id)
}

# Plot modules receive the selected samples and units from Shotgun Preprocessing.
# A local rank choice never changes another plot or the preprocessing export.
shotgun_rank_input <- function(source, input, session, rank_id) {
  force(source)
  observeEvent(list(source$profile(), source$prep$data()$rank), {
    ranks <- names(source$profile()$abundance)
    updateSelectInput(session, rank_id, choices = ranks, selected = source$prep$data()$rank)
  })
  reactive({
    validate(need(!is.null(source$profile()), "Load a taxonomic profile in Data Loading first."))
    validate(need(length(source$prep$selected_ids()) > 0, "Select samples in Preprocessing."))
    prepared <- source$prep$data()
    rank <- req(input[[rank_id]])
    req(rank %in% names(source$profile()$abundance))
    if (rank == prepared$rank) return(prepared)
    shotgun_rank_data(source$profile(), rank, prepared$metadata, prepared$renormalized)
  })
}

taxonomic_plot_input <- function(source, input, output, session, rank_id) {
  data <- shotgun_rank_input(source, input, session, rank_id)
  output$shotgun_info <- renderUI({
    x <- data()
    excluded <- sum(!is.finite(x$abundance[1, ]))
    tags$p(class = "sg-info", x$source, " | ", ncol(x$abundance) - excluded, " samples. ",
           if (x$renormalized) "Classified taxa rescaled to 100%." else if (x$source == "Meteor2") "Share of total MSP abundance." else "Original percentages.",
           if (excluded) paste("Samples with undefined shares:", excluded))
  })
  reactive(shotgun_plot_values(data()))
}

# Taxa sharing a name keep their full path so that labels stay unique.
shotgun_taxon_labels <- function(x) {
  labels <- x$taxonomy[[x$rank]]
  duplicates <- duplicated(labels) | duplicated(labels, fromLast = TRUE) | labels %in% c("Others", "UNCLASSIFIED")
  labels[duplicates] <- rownames(x$abundance)[duplicates]
  labels
}

shotgun_plot_values <- function(x) {
  shotgun_plot_matrix(x, shotgun_taxon_labels(x), "No classified abundance at this rank. Turn off rescaling or select other samples.")
}

shotgun_bar_data <- function(x) {
  paths <- rownames(x$values)
  list(abundance = x$values / 100, metadata = x$metadata, labels = x$labels,
       taxonomy = data.frame(Full_Taxa_Name = paths, row.names = paths),
       unknown = if (!is.null(x$unclassified)) x$unclassified / 100)
}

shotgun_comparison_data <- function(x, mode) {
  req(mode %in% c("relative", "log_tss", "clr"))
  if (mode == "clr") {
    keep <- rowSums(x$values > 0) > 0
    validate(need(any(keep), "No detected features for CLR in the selected samples."))
    x$values <- x$values[keep, , drop = FALSE]
    x$labels <- x$labels[keep]
  }
  # Samples without classified abundance have no CLR and drop out as NA.
  values <- switch(mode, relative = x$values, log_tss = log10(x$values + 1), clr = compositional_clr(x$values))
  list(values = values, abundance = if (mode == "clr") values else x$values / 100, detected = x$values > 0,
       labels = x$labels, metadata = x$metadata)
}
