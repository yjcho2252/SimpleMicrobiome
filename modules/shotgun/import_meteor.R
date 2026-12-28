# Meteor merge writes a wide table. Read IDs as text even when numeric.
read_meteor_table <- function(path, key) {
  tab <- utils::read.delim(path, check.names = FALSE, colClasses = "character",
    row.names = NULL, quote = "", comment.char = "", fill = FALSE, fileEncoding = "UTF-8")
  names(tab)[1] <- sub("^\ufeff", "", names(tab)[1])
  if (!nrow(tab) || ncol(tab) < 2L || !identical(names(tab)[1], key))
    stop("Expected a merged Meteor2 TSV starting with ", key, ".", call. = FALSE)
  check_shotgun_ids(names(tab), "Meteor2 header")
  if (key == "msp_name" && "mod_id" %in% names(tab))
    stop("Module completeness is not abundance. Choose the MSP or module abundance table.", call. = FALSE)
  check_shotgun_ids(tab[[1]], key)
  tab
}

meteor_matrix <- function(path, key, metadata) {
  fields <- shotgun_header(path)
  if (length(fields) < 2L || !identical(fields[1L], key))
    stop("Expected a merged Meteor2 TSV starting with ", key, ".", call. = FALSE)
  if (key == "msp_name" && "mod_id" %in% fields)
    stop("Module completeness is not abundance. Choose the MSP or module abundance table.", call. = FALSE)
  ids <- fields[-1L]
  metadata <- align_shotgun_metadata(metadata, ids)
  values <- shotgun_numeric_matrix(path, ids, key)
  list(values = values, metadata = metadata)
}

import_meteor_msp <- function(path, metadata_path, metadata_name = metadata_path, taxonomy_path = NULL) {
  input <- meteor_matrix(path, "msp_name", read_shotgun_metadata(metadata_path, metadata_name))
  raw <- input$values
  ids <- rownames(raw)
  pct <- sample_proportions(raw, 100)
  fields <- c(superkingdom = "Kingdom", phylum = "Phylum", class = "Class", order = "Order",
              family = "Family", genus = "Genus", species = "Species")
  lineage <- data.frame(row.names = ids)
  if (!is.null(taxonomy_path)) {
    tax <- read_meteor_table(taxonomy_path, "msp_name")
    if (!any(ids %in% tax$msp_name)) stop("No matching MSP IDs in taxonomy.", call. = FALSE)
    keys <- intersect(names(fields), names(tax))
    if (!length(keys)) stop("No recognized Meteor2 taxonomy columns.", call. = FALSE)
    for (key in keys) {
      labels <- trimws(tax[[key]][match(ids, tax$msp_name)])
      labels[is.na(labels) | tolower(labels) %in% c("", "unknown", "unclassified", "unassigned", "na", "none", "-")] <- NA_character_
      if (any(!is.na(labels))) lineage[[fields[[key]]]] <- labels
    }
  }
  # Group by full ancestry so homonyms in different lineages stay distinct.
  abundance <- unknown <- taxonomy <- list()
  lineage$MSP <- ids
  prefixes <- c(Kingdom = "k__", Phylum = "p__", Class = "c__", Order = "o__",
                Family = "f__", Genus = "g__", Species = "s__")
  paths <- rep("", length(ids))
  for (rank in setdiff(names(lineage), "MSP")) {
    labels <- lineage[[rank]]
    keep <- !is.na(labels)
    paths <- paste0(paths, prefixes[[rank]], ifelse(keep, labels, "unclassified"))
    abundance[[rank]] <- rowsum(pct[keep, , drop = FALSE], paths[keep], reorder = FALSE)
    unknown[[rank]] <- colSums(pct[!keep, , drop = FALSE])
    first <- match(rownames(abundance[[rank]]), paths)
    tax <- lineage[first, , drop = FALSE]
    tax[, (match(rank, names(tax)) + 1L):ncol(tax)] <- NA_character_
    rownames(tax) <- paths[first]
    taxonomy[[rank]] <- tax
    paths <- paste0(paths, "|")
  }
  abundance$MSP <- pct
  taxonomy$MSP <- lineage
  list(source = "Meteor2", database_version = NA_character_, unit = "percent",
       abundance = abundance, taxonomy = do.call(rbind, unname(taxonomy)),
       rank_unknown = unknown, original = raw, metadata = input$metadata)
}
