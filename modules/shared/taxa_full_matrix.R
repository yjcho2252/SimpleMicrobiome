taxa_full_matrix_ui <- function(ns) {
  tagList(
    hr(),
    h5(icon("table"), "Download Full Matrix"),
    div(
      style = "display: flex; gap: 4px; flex-wrap: nowrap;",
      downloadButton(
        ns("download_raw_matrix"),
        "Raw Counts (TSV)",
        style = "font-size: 11px; padding: 3px 6px; width: calc(50% - 2px); white-space: nowrap; overflow: hidden; text-overflow: ellipsis;"
      ),
      downloadButton(
        ns("download_rel_matrix"),
        "Relative Abundance (TSV)",
        style = "font-size: 11px; padding: 3px 6px; width: calc(50% - 2px); white-space: nowrap; overflow: hidden; text-overflow: ellipsis;"
      )
    )
  )
}

disambiguate_full_matrix_rank <- function(ps, tax_level) {
  if (is.null(ps) || tax_level == "ASV") {
    return(ps)
  }
  tt_obj <- phyloseq::tax_table(ps, errorIfNULL = FALSE)
  if (is.null(tt_obj)) {
    return(ps)
  }
  tt <- as.data.frame(tt_obj, stringsAsFactors = FALSE)
  tax_cols <- colnames(tt)
  if (!tax_level %in% tax_cols) {
    return(ps)
  }

  # If target rank is "uncultured" / "Unassigned", prepend parent-rank label
  # so these entries are not merged across different higher taxa.
  target_raw <- as.character(tt[[tax_level]])
  target_norm <- tolower(trimws(target_raw))
  # Handle variants such as "g__uncultured", "uncultured bacterium", "k__Unassigned", etc.
  target_norm <- gsub("^[a-z]__", "", target_norm)
  idx_placeholder <- !is.na(target_norm) & grepl("(uncultured|unassigned)", target_norm)
  if (!any(idx_placeholder)) {
    return(ps)
  }

  tax_ranks <- phyloseq::rank_names(ps)
  rank_pos <- match(tax_level, tax_ranks)
  parent_candidates <- character(0)
  if (!is.na(rank_pos) && rank_pos > 1) {
    parent_candidates <- rev(tax_ranks[seq_len(rank_pos - 1)])
    parent_candidates <- parent_candidates[parent_candidates %in% tax_cols]
  }
  parent_val <- rep("UnclassifiedParent", nrow(tt))
  if (length(parent_candidates) > 0) {
    for (parent_rank in parent_candidates) {
      candidate_val <- as.character(tt[[parent_rank]])
      candidate_norm <- tolower(trimws(candidate_val))
      candidate_norm <- gsub("^[a-z]__", "", candidate_norm)
      candidate_is_placeholder <- is.na(candidate_norm) | !nzchar(candidate_norm) | grepl("(uncultured|unassigned)", candidate_norm)
      use_idx <- idx_placeholder & parent_val == "UnclassifiedParent" & !candidate_is_placeholder
      parent_val[use_idx] <- candidate_val[use_idx]
    }
  }

  tt[[tax_level]][idx_placeholder] <- parent_val[idx_placeholder]
  phyloseq::tax_table(ps) <- phyloseq::tax_table(as.matrix(tt))
  ps
}

aggregate_full_matrix_rank <- function(request) {
  ps <- request$ps
  tax_level <- request$settings$tax_level

  if (tax_level != "ASV") {
    validate(
      need(!is.null(phyloseq::tax_table(ps)), "Taxonomy table is missing.")
    )
    tax_ranks <- phyloseq::rank_names(ps)
    validate(
      need(tax_level %in% tax_ranks, paste0("Taxonomic level '", tax_level, "' is not available in this dataset."))
    )
    ps <- disambiguate_full_matrix_rank(ps, tax_level)
    ps <- phyloseq::tax_glom(ps, taxrank = tax_level, NArm = FALSE)
  }
  ps
}

build_taxa_full_matrices <- function(request) {
  ps <- request$ps
  tax_level <- request$settings$tax_level

  otu_mat <- as(phyloseq::otu_table(ps), "matrix")
  if (!phyloseq::taxa_are_rows(ps)) {
    otu_mat <- t(otu_mat)
  }

  if (tax_level == "ASV") {
    taxa_labels <- rownames(otu_mat)
  } else {
    tax_tab <- as.data.frame(phyloseq::tax_table(ps), stringsAsFactors = FALSE)
    taxa_labels <- as.character(tax_tab[[tax_level]])
    missing_idx <- is.na(taxa_labels) | taxa_labels == ""
    taxa_labels[missing_idx] <- rownames(otu_mat)[missing_idx]
  }
  taxa_labels <- make.unique(as.character(taxa_labels))
  rownames(otu_mat) <- taxa_labels

  raw_df <- as.data.frame(t(otu_mat), stringsAsFactors = FALSE, check.names = FALSE)
  raw_df <- tibble::rownames_to_column(raw_df, var = "SampleID")

  sample_totals <- colSums(otu_mat, na.rm = TRUE)
  sample_totals[sample_totals == 0] <- 1
  rel_mat <- sweep(otu_mat, 2, sample_totals, "/") * 100

  rel_df <- as.data.frame(t(rel_mat), stringsAsFactors = FALSE, check.names = FALSE)
  rel_df <- tibble::rownames_to_column(rel_df, var = "SampleID")

  list(raw = raw_df, rel = rel_df)
}

register_taxa_full_matrix_downloads <- function(output, ps_obj, tax_level) {
  tax_matrices <- reactive({
    request <- list(ps = req(ps_obj()), settings = list(tax_level = req(tax_level())))
    request$ps <- aggregate_full_matrix_rank(request)
    build_taxa_full_matrices(request)
  })

  output$download_raw_matrix <- downloadHandler(
    filename = function() {
      paste0("taxa_raw_matrix_", tax_level(), "_", Sys.Date(), ".tsv")
    },
    content = function(file) {
      readr::write_tsv(tax_matrices()$raw, file)
    }
  )

  output$download_rel_matrix <- downloadHandler(
    filename = function() {
      paste0("taxa_relative_abundance_matrix_", tax_level(), "_", Sys.Date(), ".tsv")
    },
    content = function(file) {
      readr::write_tsv(tax_matrices()$rel, file)
    }
  )
}
