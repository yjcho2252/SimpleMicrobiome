# Each row represents one reported clade, not a feature to aggregate across ranks.
metaphlan_ranks <- c(k = "Kingdom", p = "Phylum", c = "Class", o = "Order",
                     f = "Family", g = "Genus", s = "Species", t = "SGB")

read_metaphlan_profile <- function(path) {
  header <- readLines(path, n = 64L, warn = FALSE, encoding = "UTF-8")
  header <- sub("^\ufeff", "", header)
  start <- grep("^#? *clade_name\t", header)[1L]
  if (is.na(start) || any(!grepl("^#|^\\s*$", header[seq_len(start - 1L)]))) {
    stop("Expected a merged MetaPhlAn table with a tab-separated clade_name header.", call. = FALSE)
  }
  columns <- strsplit(header[start], "\t", fixed = TRUE)[[1L]]
  ids <- columns[-1L]
  if (any(ids %in% c("relative_abundance", "NCBI_tax_id", "clade_taxid", "additional_species"))) {
    stop("This looks like a single-sample report. Upload the output of merge_metaphlan_tables.py.",
         call. = FALSE)
  }
  check_shotgun_ids(ids, "Profile header")
  if (endsWith(header[start], "\t") || any(ids != trimws(ids))) {
    stop("Remove empty sample columns or spaces around profile sample IDs.", call. = FALSE)
  }
  database <- grep("^#(mpa_|toy_)", header[seq_len(start - 1L)], value = TRUE)
  database <- sub("\t.*$", "", sub("^#", "", database[1L]))

  # Pass explicit names so neither comments nor punctuation in sample IDs are interpreted.
  tab <- suppressWarnings(readr::read_tsv(
    path, skip = start, col_names = c("clade_name", ids),
    col_types = paste0("c", strrep("d", length(ids))), name_repair = "minimal",
    quote = "", progress = FALSE, num_threads = 1L, lazy = FALSE
  ))
  if (!nrow(tab) || nrow(readr::problems(tab))) {
    stop("Check the merged table for missing rows, incorrect column counts or nonnumeric values.",
         call. = FALSE)
  }
  paths <- tab[[1L]]
  check_shotgun_ids(paths, "Clade column")
  values <- as.matrix(tab[-1L])
  if (any(!is.finite(values)) || any(values < 0 | values > 100)) {
    stop("Abundances must be finite percentages between 0 and 100.", call. = FALSE)
  }
  rownames(values) <- paths
  unknown <- paths == "UNCLASSIFIED"
  unclassified <- if (any(unknown)) setNames(as.numeric(values[unknown, ]), ids)
  paths <- paths[!unknown]
  if (!length(paths)) stop("No taxonomic ranks were found in this profile.", call. = FALSE)

  lineage <- strsplit(paths, "|", fixed = TRUE)
  taxonomy <- matrix(NA_character_, length(paths), length(metaphlan_ranks),
                     dimnames = list(paths, unname(metaphlan_ranks)))
  rank_index <- integer(length(paths))
  for (i in seq_along(paths)) {
    parts <- lineage[[i]]
    index <- match(substr(parts, 1L, 1L), names(metaphlan_ranks))
    if (anyNA(index) || any(!grepl("^.__.+", parts)) || endsWith(paths[i], "|") ||
        is.unsorted(index, strictly = TRUE)) {
      stop("Invalid or unsupported taxonomic path: ", paths[i], call. = FALSE)
    }
    taxonomy[i, index] <- substring(parts, 4L)
    rank_index[i] <- index[length(index)]
  }

  ranks <- sort(unique(rank_index))
  abundance <- lapply(ranks, function(rank) {
    x <- values[paths[rank_index == rank], , drop = FALSE]
    total <- colSums(x) + if (is.null(unclassified)) 0 else unclassified
    # Allow rounding of reported percentages, but reject overlapping clades.
    if (any(total > 100.01)) {
      stop(metaphlan_ranks[rank], " percentages exceed 100% for ", ids[which.max(total)], ".",
           call. = FALSE)
    }
    x
  })
  names(abundance) <- unname(metaphlan_ranks[ranks])
  list(source = "MetaPhlAn 4", database_version = database, unit = "percent",
       abundance = abundance, taxonomy = as.data.frame(taxonomy, stringsAsFactors = FALSE),
       unclassified = unclassified)
}

import_metaphlan <- function(profile_path, metadata_path, metadata_name = metadata_path) {
  profile <- read_metaphlan_profile(profile_path)
  metadata <- read_shotgun_metadata(metadata_path, metadata_name)
  profile$metadata <- align_shotgun_metadata(metadata, colnames(profile$abundance[[1L]]))
  profile
}
