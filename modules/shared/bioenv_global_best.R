bioenv_metadata_ranks <- function(scaled_metadata, columns) {
  dissimilarity <- stats::dist(scaled_metadata[, columns, drop = FALSE])
  if (diff(range(dissimilarity)) == 0) return(NULL)
  rank(dissimilarity)
}

bioenv_global_best <- function(community_ranks, scaled_metadata, combinations, observed_rho,
                               requested_permutations, progress) {
  comparison_limit <- 3e9
  seed <- 42L
  n <- nrow(scaled_metadata)
  pair_count <- length(community_ranks)
  comparisons_per_permutation <- as.double(pair_count) * length(combinations)
  budgeted_permutations <- min(requested_permutations, floor(comparison_limit / comparisons_per_permutation))
  if (budgeted_permutations < 1L) {
    stop("These BIOENV settings exceed the comparison limit for one Global BEST permutation.")
  }

  permutations <- withr::with_seed(seed, {
    orders <- permute::shuffleSet(n, nset = budgeted_permutations, quietly = TRUE)
    observed_order <- seq_len(n)
    for (i in which(apply(orders, 1L, function(order) all(order == observed_order)))) {
      repeat {
        order <- sample.int(n)
        if (any(order != observed_order)) break
      }
      orders[i, ] <- order
    }
    orders
  })

  unit_ranks <- function(ranks) {
    centered <- ranks - mean(ranks)
    centered / sqrt(sum(centered^2))
  }
  community_unit_ranks <- unit_ranks(community_ranks)
  offsets <- c(0L, cumsum(rev(seq_len(n - 1L))))
  null_maxima <- rep(-Inf, nrow(permutations))
  # Bound rank caches while keeping each correlation as a matrix product.
  combination_batch <- max(1L, floor(64 * 1024^2 / (8 * pair_count)))
  permutation_batch <- max(1L, min(32L, floor(32 * 1024^2 / (8 * pair_count))))
  pair_batch <- 1e6L

  for (start in seq.int(1L, length(combinations), by = combination_batch)) {
    columns <- seq.int(start, min(start + combination_batch - 1L, length(combinations)))
    metadata_ranks <- matrix(0, nrow = pair_count, ncol = length(columns))
    valid <- logical(length(columns))
    for (i in seq_along(columns)) {
      ranks <- bioenv_metadata_ranks(scaled_metadata, combinations[[columns[i]]])
      if (!is.null(ranks)) {
        metadata_ranks[, i] <- unit_ranks(ranks)
        valid[i] <- TRUE
      }
    }

    if (any(valid)) {
      for (first in seq.int(1L, nrow(permutations), by = permutation_batch)) {
        draws <- seq.int(first, min(first + permutation_batch - 1L, nrow(permutations)))
        permuted_ranks <- matrix(0, nrow = pair_count, ncol = length(draws))
        # Remap packed distance entries by relabeling both samples in each pair.
        for (pair_start in seq.int(1L, pair_count, by = pair_batch)) {
          pairs <- seq.int(pair_start, min(pair_start + pair_batch - 1L, pair_count))
          left <- findInterval(pairs - 1L, offsets)
          right <- left + pairs - offsets[left]
          for (i in seq_along(draws)) {
            order <- permutations[draws[i], ]
            low <- pmin(order[left], order[right])
            high <- pmax(order[left], order[right])
            permuted_ranks[pairs, i] <- community_unit_ranks[offsets[low] + high - low]
          }
        }
        correlations <- crossprod(metadata_ranks, permuted_ranks)
        correlations[!valid, ] <- -Inf
        null_maxima[draws] <- pmax(null_maxima[draws], apply(correlations, 2L, max))
      }
    }
    progress(length(columns) / length(combinations))
  }

  # Include numerically tied scores in the upper tail.
  exceedances <- sum(null_maxima >= observed_rho - 1e-12)
  list(
    observed_rho = observed_rho,
    null_maxima = null_maxima,
    exceedances = exceedances,
    p_value = (1 + exceedances) / (1 + length(null_maxima)),
    requested_permutations = requested_permutations,
    used_permutations = length(null_maxima),
    budgeted_permutations = budgeted_permutations,
    comparisons = comparisons_per_permutation * length(null_maxima),
    comparison_limit = comparison_limit,
    seed = seed
  )
}
