contribution_frame <- function(values) {
  data.frame(Feature = factor(rep(rownames(values), ncol(values)), levels = rownames(values)),
             Label = factor(rep(colnames(values), each = nrow(values)), levels = colnames(values)),
             Value = as.vector(values))
}

# Both bar views rank by the sample mean before computing optional group means.
contribution_bars <- function(x, key, by_pathway, n, groups = NULL) {
  rows <- if (by_pathway) x$pathway == key else x$species == key
  validate(need(any(rows), "Choose a reported pathway or species."))
  values <- x$values[rows, , drop = FALSE]
  rownames(values) <- if (by_pathway) x$species[rows] else x$pathway[rows]
  if (!is.null(groups)) values[, is.na(groups)] <- NA_real_
  top <- contribution_top(values, n)
  display <- values[top, , drop = FALSE]
  other <- setdiff(seq_len(nrow(values)), top)
  if (by_pathway && length(other)) {
    display <- rbind(display, colSums(values[other, , drop = FALSE]))
    rownames(display) <- make.unique(c(rownames(values)[top], "Others"))
  }
  means <- contribution_means(display, groups)
  means <- means[, colSums(is.finite(means)) > 0, drop = FALSE]
  contribution_frame(means)
}

contribution_theme <- function() {
  theme_minimal(base_size = 13) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(size = 14, face = "bold"),
          legend.position = "bottom", legend.box = "vertical")
}

contribution_bar_plot <- function(data, title, unit, by_pathway) {
  if (by_pathway) {
    p <- ggplot(data, aes(Label, Value, fill = Feature)) +
      geom_col(width = 0.78) + labs(fill = "Species") +
      guides(fill = guide_legend(ncol = 2))
  } else {
    # Shares for different pathways have different denominators. Never stack them.
    p <- ggplot(data, aes(Label, Value)) +
      geom_col(fill = "#147965", width = 0.78, na.rm = TRUE) +
      facet_wrap(~ Feature, ncol = 2, labeller = label_wrap_gen(38))
  }
  p + contribution_theme() + labs(title = title, x = NULL, y = unit)
}

contribution_heat <- function(x, paths, species, n, groups = NULL, cluster = FALSE) {
  keep <- rep(TRUE, length(x$pathway))
  if (length(paths)) keep <- keep & x$pathway %in% paths
  if (length(species)) keep <- keep & x$species %in% species
  validate(need(any(keep), "No reported pairs for these filters."))
  values <- x$values[keep, , drop = FALSE]
  if (!is.null(groups)) values[, is.na(groups)] <- NA_real_
  scores <- rowMeans(values, na.rm = TRUE)
  ranking <- order(scores, decreasing = TRUE, na.last = NA)
  validate(need(length(ranking) > 0L, "No defined contributions in this selection."))
  a <- x$pathway[keep]
  b <- x$species[keep]
  # Rank each axis by its strongest reported pair to retain a common grid across groups.
  rows <- head(unique(a[ranking]), n)
  cols <- head(unique(b[ranking]), n)
  grid <- function(v) {
    m <- matrix(NA_real_, length(rows), length(cols), dimnames = list(rows, cols))
    idx <- which(a %in% rows & b %in% cols)
    m[cbind(match(a[idx], rows), match(b[idx], cols))] <- v[idx]
    m
  }
  if (cluster) {
    m <- grid(scores)
    # Use zero only for ordering missing cells. Display and export them as NA.
    m[!is.finite(m)] <- 0
    reorder_axis <- function(z) {
      if (nrow(z) < 2L) return(rownames(z))
      rownames(z)[stats::hclust(stats::dist(z), method = "average")$order]
    }
    rows <- reorder_axis(m)
    cols <- reorder_axis(t(m))
  }
  if (is.null(groups)) groups <- factor(rep("All samples", ncol(values)))
  means <- contribution_means(values, groups)
  do.call(rbind, lapply(seq_along(levels(groups)), function(i) {
    frame <- contribution_frame(grid(means[, i]))
    names(frame) <- c("Pathway", "Species", "Value")
    frame$Group <- factor(levels(groups)[i], levels = levels(groups))
    frame
  }))
}

contribution_heat_plot <- function(data, unit, flip) {
  p <- ggplot(data, aes(Species, Pathway, fill = Value)) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_viridis_c(name = unit, na.value = "#dedede", option = "C") +
    facet_wrap(~Group, ncol = 1) + contribution_theme() +
    labs(x = NULL, y = NULL, caption = "Grey = unreported pair or undefined mean")
  if (flip) p + coord_flip() else p
}

contribution_comparison <- function(x, pathway, selected, groups, subject = NULL) {
  rows <- x$pathway == pathway & x$species %in% selected
  validate(need(any(rows), "Select species reported for this pathway."),
           need(nlevels(groups) >= 2L, "Choose metadata with at least two groups."))
  values <- x$values[rows, , drop = FALSE]
  rownames(values) <- x$species[rows]
  data <- contribution_frame(values)
  data$Group <- groups[match(data$Label, x$metadata$SampleID)]
  if (!is.null(subject)) {
    req(subject %in% names(x$metadata))
    ids <- as.character(x$metadata[[subject]])
    data$LongitudinalSubject <- trimws(ids[match(data$Label, x$metadata$SampleID)])
    data <- data[!is.na(data$LongitudinalSubject) & nzchar(data$LongitudinalSubject), , drop = FALSE]
  }
  data <- data[is.finite(data$Value) & !is.na(data$Group), , drop = FALSE]
  validate(need(nrow(data) > 0L, "No valid observations for comparison."))
  data
}

contribution_tests <- function(data, method, adjustment) {
  pairs <- combn(levels(data$Group), 2L, simplify = FALSE)
  data$AbundancePlot <- data$Value
  panels <- lapply(split(data, data$Feature), function(z) list(data = z, comparisons = pairs))
  results <- taxa_pairwise_results(list(data = panels, method = method, is_clr = FALSE,
                                         paired = "LongitudinalSubject" %in% names(data)))
  out <- do.call(rbind, lapply(names(results), function(feature) {
    result <- results[[feature]]
    z <- panels[[feature]]$data
    left <- vapply(pairs, "[", "", 1L)
    right <- vapply(pairs, "[", "", 2L)
    counts <- table(z$Group)
    matched <- if ("LongitudinalSubject" %in% names(z)) {
      ids <- split(z$LongitudinalSubject, z$Group)
      vapply(pairs, function(g) length(intersect(ids[[g[1]]], ids[[g[2]]])), integer(1))
    } else NA_integer_
    data.frame(Species = feature, Group1 = left, Group2 = right,
               Samples1 = as.integer(counts[left]), Samples2 = as.integer(counts[right]),
               MatchedSubjects = matched, P = result$p, Note = result$reason)
  }))
  out$Adjusted_P <- p.adjust(out$P, method = adjustment)
  out
}

contribution_comparison_plot <- function(data, type, unit) {
  p <- ggplot(data, aes(Group, Value, fill = Group))
  if (type == "violin") {
    enough <- ave(data$Value, data$Feature, data$Group, FUN = length) >= 2L
    if (any(enough)) p <- p + geom_violin(data = data[enough, ], alpha = 0.45, trim = TRUE)
  } else {
    p <- p + geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.5)
  }
  p + geom_point(position = position_jitter(width = 0.08, height = 0, seed = 12), size = 2) +
    facet_wrap(~Feature, ncol = 2) + guides(fill = "none") +
    labs(x = NULL, y = unit) + contribution_theme()
}
