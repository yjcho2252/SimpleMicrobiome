# Adapters between the shotgun workspace and count-free association models.
# The selected samples, independent of rank, drive the model variable controls.
shotgun_model_samples <- function(source) {
  force(source)
  reactive({
    if (is.null(source$profile())) return(NULL)
    ids <- source$prep$selected_ids()
    if (!length(ids)) return(NULL)
    phyloseq::sample_data(source$prep$metadata()[ids, , drop = FALSE])
  })
}

# phyloseq() strips quotes from feature names, for example in 5'-phosphate.
# Restore the original labels so that results match the other views.
label_model_features <- function(ps, labels) {
  phyloseq::taxa_names(ps) <- labels
  ps
}

# Use fractions of the denominator chosen in Preprocessing. Samples without
# classified abundance get a zero total, which the model step excludes and reports.
shotgun_model_object <- function(data) {
  values <- data$abundance / 100
  values[!is.finite(values)] <- 0
  taxonomy <- as.matrix(data$taxonomy[rownames(values), , drop = FALSE])
  labels <- shotgun_taxon_labels(data)
  # Neutral names keep both tables aligned while phyloseq matches them.
  rownames(values) <- rownames(taxonomy) <- paste0("feature_", seq_along(labels))
  label_model_features(phyloseq::phyloseq(
    phyloseq::otu_table(values, taxa_are_rows = TRUE),
    phyloseq::sample_data(data$metadata[colnames(values), , drop = FALSE]),
    phyloseq::tax_table(taxonomy)
  ), labels)
}

# Most analyses need at least one classified taxon per sample. MaAsLin3 keeps
# empty samples because its model step excludes and reports them.
shotgun_model_input <- function(source, input, output, session, rank_id, drop_empty = FALSE,
                                note = "Classified taxa are tested without further normalization.") {
  data <- shotgun_rank_input(source, input, session, rank_id)
  output$shotgun_info <- renderUI({
    x <- data()
    empty <- sum(!is.finite(x$abundance[1L, ]) | colSums(x$abundance) <= 0)
    denominator <- if (x$renormalized) {
      "Classified taxa rescaled to 100%."
    } else if (identical(x$source, "Meteor2")) {
      "Share of total MSP abundance."
    } else {
      "Original percentages."
    }
    tags$p(class = "sg-info", x$source, " | ", ncol(x$abundance) - empty, " samples. ", denominator,
           " ", note,
           if (empty) paste(" Excluded for zero classified abundance:", empty))
  })
  reactive({
    ps <- shotgun_model_object(data())
    if (!drop_empty) return(ps)
    keep <- phyloseq::sample_sums(ps) > 0
    validate(need(any(keep), "No classified abundance. Choose another rank or sample selection."))
    phyloseq::prune_samples(keep, ps)
  })
}

functional_table_name <- function(data, profile) {
  name <- functional_feature_name(if (is.null(data$grouping)) profile else data)
  if (length(data$module_type) && nzchar(data$module_type)) paste0(name, " (", data$module_type, ")") else name
}

# Functions are always tested as shares of the selected table or module type,
# independently of the units shown in the preprocessing preview.
functional_model_object <- function(data, profile) {
  values <- if (data$renormalized) data$abundance / 100 else sample_proportions(data$abundance, 100) / 100
  values[!is.finite(values)] <- 0
  labels <- make.unique(pathway_labels(profile, rownames(values)))
  rownames(values) <- paste0("feature_", seq_along(labels))
  label_model_features(phyloseq::phyloseq(
    phyloseq::otu_table(values, taxa_are_rows = TRUE),
    phyloseq::sample_data(data$metadata[colnames(values), , drop = FALSE])
  ), labels)
}

functional_model_input <- function(source, output, drop_empty = FALSE, note = NULL) {
  force(source)
  model <- reactive({
    validate(need(!is.null(source$profile()), "Load a functional profile in Data Loading first."),
             need(length(source$prep$selected_ids()) > 0L, "Select samples in Preprocessing."))
    functional_model_object(source$prep$data(), source$profile())
  })
  output$shotgun_info <- renderUI({
    ps <- model()
    profile <- source$profile()
    empty <- sum(phyloseq::sample_sums(ps) <= 0)
    tags$p(class = "sg-info", profile$source, " | ", phyloseq::nsamples(ps) - empty, " samples. ",
           if (identical(profile$source, "Meteor2")) {
             paste(functional_table_name(source$prep$data(), profile), "| Share of the selected feature sum per sample.")
           } else {
             "Percent of community pathway abundance per sample. Stratified and special rows excluded."
           },
           function_grouping_note(source$prep$data()$grouping),
           if (!is.null(note)) paste0(" ", note),
           if (empty) paste(" Excluded for zero functional abundance:", empty))
  })
  if (!drop_empty) return(model)
  reactive({
    ps <- model()
    keep <- phyloseq::sample_sums(ps) > 0
    validate(need(any(keep), "No positive functional abundance. Select other samples."))
    phyloseq::prune_samples(keep, ps)
  })
}
