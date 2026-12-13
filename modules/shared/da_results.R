# Session-local adapters use unrounded model results, before plot filtering.
da_rows <- function(feature, contrast, effect, p, q, model = "main") {
  data.frame(feature = as.character(feature), contrast = as.character(contrast),
             effect = as.numeric(effect), p = as.numeric(p), q = as.numeric(q),
             model = model, stringsAsFactors = FALSE)
}

da_lineage <- function(paths) {
  do.call(paste, c(unname(lapply(paths, function(x) {
    x <- trimws(as.character(x))
    x[is.na(x) | !nzchar(x)] <- "Unclassified"
    x
  })), sep = "\034"))
}

da_result <- function(ps, rank, group, reference, ids, taxonomy, rows, effect_label) {
  req(length(ids), all(ids %in% phyloseq::sample_names(ps)), nzchar(reference))
  ps <- phyloseq::prune_samples(ids, ps)
  md <- as(phyloseq::sample_data(ps), "data.frame")
  groups <- as.character(md[phyloseq::sample_names(ps), group])
  choices <- intersect(unique(rows$contrast), setdiff(unique(groups), reference))
  req(length(choices), reference %in% groups)
  keys <- rownames(taxonomy)
  if (rank != "ASV") {
    end <- match(rank, colnames(taxonomy))
    req(!is.na(end))
    keys <- da_lineage(as.data.frame(taxonomy[, seq_len(end), drop = FALSE]))
  }
  # Some model writers sanitize feature labels. Only accept unique aliases.
  ids <- rownames(taxonomy)
  index <- match(rows$feature, ids)
  aliases <- make.names(ids)
  unique_alias <- !(duplicated(aliases) | duplicated(aliases, fromLast = TRUE))
  fallback <- match(rows$feature, aliases)
  use <- is.na(index) & !is.na(fallback) & unique_alias[fallback]
  index[use] <- fallback[use]
  rows$key <- keys[index]
  list(ps = ps, rank = rank, group = group, groups = groups, reference = reference,
       choices = choices, rows = rows, effect_label = effect_label)
}

da_contrast <- function(run, source, comparison, model) {
  req(comparison %in% run$choices)
  tab <- run$rows
  tab <- tab[tab$contrast %in% comparison & !is.na(tab$key), , drop = FALSE]
  if (source == "MaAsLin3") {
    source <- paste(source, model)
    if (model == "Joint") {
      tab$q <- tab$Joint
      tab$p <- tab$effect <- NA_real_
      tab <- tab[order(!is.finite(tab$q)), , drop = FALSE]
      tab <- tab[!duplicated(tab$key), , drop = FALSE]
    } else {
      tab <- tab[tab$model %in% tolower(model), , drop = FALSE]
    }
  }
  validate(need(nrow(tab) > 0, "No matching model features for this comparison."),
           need(!anyDuplicated(tab$key), "Ambiguous taxon identities in the model results."))
  list(source = source, table = tab, effect_label = run$effect_label,
       joint = identical(model, "Joint") && source == "MaAsLin3 Joint")
}

da_tests <- function(da, key, selected, alpha) {
  tab <- da$table[match(key, da$table$key), , drop = FALSE]
  tested <- is.finite(tab$q) & (da$joint | is.finite(tab$effect))
  direction <- ifelse(!tested, NA_character_, ifelse(da$joint | tab$effect == 0, "Undirected",
                      selected[1L + (tab$effect > 0)]))
  sig <- tested & tab$q < alpha
  out <- data.frame(Source = da$source, Status = ifelse(!tested, "Not tested",
                    ifelse(sig, "Significant", "Not significant")), Significant = sig,
                    Direction = direction, Q_value = tab$q)
  if (!da$joint) {
    out[[da$effect_label]] <- tab$effect
    out$P_value <- tab$p
  }
  out
}
