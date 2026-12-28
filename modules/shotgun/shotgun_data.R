# Columns are samples. Preserve zero-total samples as undefined for exports.
# Plotting drops them only after normalization. Raw zeros are valid observations.
sample_proportions <- function(values, scale = 1) {
  totals <- colSums(values)
  totals[!is.finite(totals) | totals <= 0] <- NA_real_
  fractions <- sweep(values, 2L, totals, "/")
  if (scale == 1) fractions else fractions * scale
}

selected_profile_ids <- function(profile, metadata) {
  ids <- metadata$SampleID
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% profile$metadata$SampleID)) {
    stop("Choose one or more valid, unique samples.", call. = FALSE)
  }
  ids
}

# The same selected matrix and metadata feed preview, exports and plotting.
pathway_data <- function(profile, metadata, percent = TRUE, module_type = "", level = "") {
  values <- profile$pathways[, selected_profile_ids(profile, metadata), drop = FALSE]
  if (length(module_type) && nzchar(module_type) && !is.null(profile$types)) {
    req(module_type %in% profile$types)
    values <- values[profile$types == module_type, , drop = FALSE]
  }
  if (percent) values <- sample_proportions(values, 100)
  # Grouping keeps the sample totals, so shares before and after it agree.
  grouping <- NULL
  if (length(level) && nzchar(level) && !is.null(profile$hierarchy)) {
    grouped <- group_functions(values, profile$hierarchy, level)
    values <- grouped$abundance
    grouping <- grouped$grouping
  }
  list(kind = "pathway", source = profile$source, feature_key = if (is.null(grouping)) profile$feature_key else grouping$level,
       grouping = grouping,
       module_type = module_type, abundance = values, metadata = metadata,
       unit = if (percent) "Feature share (%)" else "Original abundance", renormalized = percent)
}

# Keep rank selection independent of Shiny so downstream modules can request their own rank.
shotgun_rank_data <- function(profile, rank, metadata, renormalize = FALSE) {
  ids <- selected_profile_ids(profile, metadata)
  if (!rank %in% names(profile$abundance)) stop("Rank unavailable.", call. = FALSE)
  abundance <- profile$abundance[[rank]][, ids, drop = FALSE]
  if (renormalize) abundance <- sample_proportions(abundance, 100)
  ranks <- seq_len(match(rank, names(profile$taxonomy)))
  list(source = profile$source, database_version = profile$database_version,
       rank = rank, unit = profile$unit, renormalized = renormalize,
       abundance = abundance, metadata = metadata,
       taxonomy = profile$taxonomy[rownames(abundance), ranks, drop = FALSE],
       unclassified = if (!is.null(profile$rank_unknown)) profile$rank_unknown[[rank]][ids] else profile$unclassified[ids])
}

shotgun_abundance_table <- function(data, preview = FALSE) {
  values <- data$abundance
  if (preview) {
    # Slice before constructing a data frame, especially for wide feature tables.
    values <- values[seq_len(min(nrow(values), 10L)), seq_len(min(ncol(values), 8L)), drop = FALSE]
  }
  if (identical(data$kind, "pathway")) {
    result <- data.frame("# Pathway" = rownames(values), values, row.names = NULL, check.names = FALSE)
    if (!is.null(data$feature_key)) names(result)[1L] <- data$feature_key
    return(result)
  }
  if (!data$renormalized && !is.null(data$unclassified)) {
    values <- rbind(UNCLASSIFIED = data$unclassified[colnames(values)], values)
    if (preview) values <- head(values, 10L)
  }
  result <- data.frame(clade_name = rownames(values), values, row.names = NULL, check.names = FALSE)
  if (identical(data$rank, "MSP")) names(result)[1] <- "msp_name"
  result
}
