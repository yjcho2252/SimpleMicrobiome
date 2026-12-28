# Diversity uses a single reported rank. Only classified, positive profiles
# define a composition. Keep sample IDs aligned when removing zero columns.
shotgun_diversity_object <- function(data) {
  values <- sample_proportions(data$abundance)
  keep <- is.finite(values[1L, ])
  validate(need(any(keep), "No classified abundance. Choose another rank or sample selection."))
  values <- values[, keep, drop = FALSE]
  values <- values[rowSums(values) > 0, , drop = FALSE]
  phyloseq::phyloseq(
    phyloseq::otu_table(values, taxa_are_rows = TRUE),
    phyloseq::sample_data(data$metadata[colnames(values), , drop = FALSE]),
    phyloseq::tax_table(as.matrix(data$taxonomy[rownames(values), , drop = FALSE]))
  )
}

shotgun_diversity_input <- function(source, input, output, session, rank_id) {
  data <- shotgun_rank_input(source, input, session, rank_id)
  ps <- reactive(shotgun_diversity_object(data()))
  output$shotgun_info <- renderUI({
    ids <- phyloseq::sample_names(ps())
    excluded <- setdiff(colnames(data()$abundance), ids)
    tags$p(class = "sg-info", data()$source, " | ", length(ids), " samples. ",
           "Classified taxa only, normalized within each sample. No rarefaction.",
           if (length(excluded)) paste("Excluded for zero classified abundance:", length(excluded),
                                      paste(head(excluded, 5L), collapse = ", ")))
  })
  ps
}

shotgun_alpha_metrics <- function(ps) {
  p <- as(phyloseq::otu_table(ps), "matrix")
  if (!phyloseq::taxa_are_rows(ps)) p <- t(p)
  log_p <- log(p)
  log_p[p == 0] <- 0
  data.frame(Observed = colSums(p > 0), Shannon = -colSums(p * log_p),
             Simpson = 1 - colSums(p^2), row.names = colnames(p))
}
