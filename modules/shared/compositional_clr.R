# CLR for proportions with features in rows. A pseudocount of 1 suits read counts
# but dominates fractions, so zeros receive half the smallest positive share.
# Closing each sample first makes the result independent of its reported total.
compositional_clr <- function(values) {
  values <- sweep(values, 2L, colSums(values), "/")
  positive <- is.finite(values) & values > 0
  if (!any(positive)) return(values * NA_real_)
  detected <- rowSums(positive) > 0L
  values[is.finite(values) & values <= 0] <- min(values[positive]) / 2
  logged <- log(values)
  # Taxa absent from every sample do not contribute to the reference.
  sweep(logged, 2L, colMeans(logged[detected, , drop = FALSE]), "-")
}

clr_zero_note <- "CLR replaces zeros with half the smallest positive share."
compositional_clr_label <- "CLR (zeros replaced with half the smallest positive share)"
