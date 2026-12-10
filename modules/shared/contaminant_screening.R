microdecon_counts <- function(counts, negative, settings) {
  control_ids <- colnames(counts)[negative]
  sample_ids <- colnames(counts)[!negative]
  original <- counts[, sample_ids, drop = FALSE]
  if (!any(rowSums(counts[, control_ids, drop = FALSE]) > 0 & rowSums(original) > 0)) {
    return(original)
  }
  feature_ids <- sprintf("Feature%d", seq_len(nrow(counts)))
  sample_keys <- sprintf("Sample%d", seq_along(sample_ids))
  blank_keys <- sprintf("Blank%d", seq_along(control_ids))
  input <- data.frame(OTU = feature_ids, counts[, c(control_ids, sample_ids), drop = FALSE])
  names(input) <- c("OTU", blank_keys, sample_keys)

  # Use the package's disabling values when the corresponding filter is off.
  zero_threshold <- if (is.null(settings$zero_threshold)) 1 else settings$zero_threshold
  abundance_threshold <- if (is.null(settings$abundance_threshold)) 0 else settings$abundance_threshold
  result <- microDecon::decon(input, numb.blanks = length(control_ids),
                            numb.ind = length(sample_ids), taxa = FALSE,
                            thresh = zero_threshold, prop.thresh = abundance_threshold)$decon.table
  rows <- match(result[[1L]], feature_ids)
  if (anyNA(rows) || anyDuplicated(rows) || !all(sample_keys %in% names(result))) {
    stop("microDecon returned unexpected feature or sample identifiers.", call. = FALSE)
  }
  corrected <- original
  corrected[] <- 0
  corrected[rows, ] <- as.matrix(result[, sample_keys, drop = FALSE])
  if (any(!is.finite(corrected)) ||
      any(corrected < 0 | corrected > original |
          corrected != round(corrected))) {
    stop("microDecon returned invalid corrected counts.", call. = FALSE)
  }
  corrected
}

screen_contaminants <- function(ps, negative, settings) {
  otu <- phyloseq::otu_table(ps)
  counts <- as(otu, "matrix")
  if (!phyloseq::taxa_are_rows(otu)) counts <- t(counts)
  negative <- negative[colnames(counts)]
  if (anyNA(negative) || !any(negative) || all(negative)) {
    stop("Choose at least one negative control and retain at least one biological sample.", call. = FALSE)
  }
  if (any(!is.finite(counts)) || any(counts < 0 | counts != round(counts)) ||
      any(colSums(counts) <= 0)) {
    stop("Screening requires nonnegative whole-number counts and nonempty samples.", call. = FALSE)
  }

  controls <- colnames(counts)[negative]
  original <- counts[, !negative, drop = FALSE]
  taxonomy <- as(phyloseq::tax_table(ps), "matrix")[rownames(counts), , drop = FALSE]
  table <- data.frame(
    FeatureID = rownames(counts),
    Taxonomy = apply(taxonomy, 1L, function(ranks) {
      paste(ranks[!is.na(ranks) & nzchar(ranks)], collapse = "; ")
    }),
    NegativeControlPrevalence = rowMeans(counts[, negative, drop = FALSE] > 0),
    BiologicalSamplePrevalence = rowMeans(original > 0),
    row.names = NULL
  )
  corrected <- original
  if (identical(settings$method, "microdecon")) {
    corrected <- microdecon_counts(counts, negative, settings)
  } else {
    if (identical(settings$method, "prevalence")) {
      scores <- decontam::isContaminant(t(counts), method = "prevalence",
                                       neg = unname(negative), threshold = settings$threshold)
      table$Score <- scores$p
      flagged <- scores$contaminant %in% TRUE
      table$Classification <- ifelse(is.na(scores$p), "Unclassified",
                                     ifelse(flagged, "Candidate", "Retained"))
    } else {
      relative <- sweep(counts, 2L, colSums(counts), "/")
      table$NegativeControlMeanAbundance <- rowMeans(relative[, negative, drop = FALSE])
      table$BiologicalSampleMeanAbundance <- rowMeans(relative[, !negative, drop = FALSE])
      table$AbundanceRatio <- table$NegativeControlMeanAbundance / table$BiologicalSampleMeanAbundance
      flagged <- !is.na(table$AbundanceRatio) & table$AbundanceRatio > settings$threshold &
        table$NegativeControlPrevalence >= settings$span
      table$Classification <- ifelse(flagged, "Candidate", "Retained")
    }
    corrected[flagged, ] <- 0
  }

  before <- rowSums(original)
  after <- rowSums(corrected)
  table$ReadsBefore <- before
  table$ReadsAfter <- after
  table$ReadsRemoved <- before - after
  table$ExcludedFromAnalysis <- after == 0
  if (identical(settings$method, "microdecon")) {
    table$Classification <- ifelse(after == 0, "Excluded",
                                   ifelse(table$ReadsRemoved > 0, "Corrected", "Retained"))
  }
  table <- table[order(-table$ReadsRemoved, !table$ExcludedFromAnalysis), , drop = FALSE]
  sample_summary <- data.frame(
    SampleID = colnames(original), ReadsBefore = colSums(original), ReadsAfter = colSums(corrected),
    row.names = NULL
  )
  sample_summary$ReadsRemoved <- sample_summary$ReadsBefore - sample_summary$ReadsAfter
  kept_taxa <- rownames(corrected)[after > 0]
  kept_samples <- sample_summary$SampleID[sample_summary$ReadsAfter > 0]
  screened <- NULL
  if (length(kept_taxa) && length(kept_samples)) {
    screened <- phyloseq::prune_samples(kept_samples, phyloseq::prune_taxa(kept_taxa, ps))
    phyloseq::otu_table(screened) <- phyloseq::otu_table(
      corrected[phyloseq::taxa_names(screened), phyloseq::sample_names(screened), drop = FALSE],
      taxa_are_rows = TRUE
    )
  }
  list(settings = settings, table = table, sample_summary = sample_summary, ps = screened,
       features = rownames(counts)[after == 0], controls = controls,
       excluded_samples = ncol(counts) - length(kept_samples))
}
