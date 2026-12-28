# Keep one row per reported pathway and stratum. Never expand all samples
# into a dense pathway-by-species cube or use the community estimate as a total.
contribution_data <- function(profile, metadata, percent = TRUE, include_unknown = TRUE) {
  raw <- profile$contributions
  validate(need(shotgun_capabilities(profile)$contributions, "No stratified rows. Load a HUMAnN table with pathway|species entries."))
  keys <- rownames(raw)
  pathways <- trimws(sub("\\|.*$", "", keys))
  species <- trimws(sub("^[^|]*\\|", "", keys))
  validate(need(all(nzchar(pathways) & nzchar(species)), "Empty pathway or species label."),
           need(!anyDuplicated(data.frame(pathways, species)), "Duplicate pathway and species combination."))
  keep <- include_unknown | tolower(species) != "unclassified"
  validate(need(any(keep), "Include unclassified to see the available strata."))
  pathways <- pathways[keep]
  species <- species[keep]
  values <- raw[keep, metadata$SampleID, drop = FALSE]
  if (percent) {
    totals <- rowsum(values, pathways, reorder = FALSE)
    totals[totals == 0] <- NA_real_
    # Limit temporary copies of the expanded denominators on wide tables.
    index <- match(pathways, rownames(totals))
    block <- max(1L, floor(500000 / nrow(values)))
    for (start in seq.int(1L, ncol(values), by = block)) {
      cols <- start:min(ncol(values), start + block - 1L)
      values[, cols] <- values[, cols, drop = FALSE] / totals[index, cols, drop = FALSE] * 100
    }
  }
  list(pathway = pathways, species = species, values = values, metadata = metadata,
       unit = if (percent) "Contribution (%)" else "Original abundance")
}

contribution_groups <- function(x, variable, order) {
  if (!nzchar(variable)) return(factor(colnames(x$values), levels = colnames(x$values)))
  req(variable %in% names(x$metadata))
  labels <- as.character(x$metadata[[variable]])
  labels[!nzchar(trimws(labels))] <- NA_character_
  validate(need(any(!is.na(labels)), "No samples with group labels."))
  droplevels(plot_order_factor(labels, variable, order))
}

# Calculate means after sample-level normalization. Undefined shares stay missing.
contribution_means <- function(values, groups) {
  if (is.null(groups)) return(values)
  result <- do.call(cbind, lapply(levels(groups), function(g) {
    rowMeans(values[, which(groups == g), drop = FALSE], na.rm = TRUE)
  }))
  colnames(result) <- levels(groups)
  result[is.nan(result)] <- NA_real_
  result
}

contribution_top <- function(values, n) {
  scores <- rowMeans(values, na.rm = TRUE)
  validate(need(any(is.finite(scores)), "No defined contributions. Try another selection or original abundance."))
  head(order(scores, decreasing = TRUE, na.last = NA), n)
}
