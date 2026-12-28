meteor_function_types <- c(
  "Modules (GMM, GBM, KEGG and other modules)" = "modules",
  "KEGG orthologs | gene sum" = "kegg_as_genes_sum",
  "KEGG orthologs | MSP sum" = "kegg_as_msp_sum",
  "dbCAN | gene sum" = "dbcan_as_genes_sum",
  "dbCAN | MSP sum" = "dbcan_as_msp_sum"
)

import_meteor_function <- function(path, metadata_path, metadata_name = metadata_path,
                                   kind = "modules", definition_path = NULL, filename = basename(path)) {
  if (!kind %in% meteor_function_types) stop("Unsupported Meteor2 function table.", call. = FALSE)
  stem <- sub("\\.(tsv|txt)(\\.xz)?$", "", tolower(filename))
  if (grepl("(_as_(genes|msp)_sum|_modules|_modules_completeness)$", stem) &&
      !endsWith(stem, paste0("_", kind)) && !identical(stem, kind))
    stop("Choose the Meteor2 table type matching the filename.", call. = FALSE)
  key <- if (kind == "modules") "mod_id" else "annotation"
  input <- meteor_matrix(path, key, read_shotgun_metadata(metadata_path, metadata_name))
  ids <- rownames(input$values)
  display <- ids
  types <- NULL
  if (kind == "modules" && !is.null(definition_path)) {
    defs <- read_meteor_table(definition_path, "id")
    if (!all(c("type", "name") %in% names(defs))) stop("Module definitions need id, type and name.", call. = FALSE)
    idx <- match(ids, defs$id)
    if (all(is.na(idx))) stop("No module IDs match the definitions.", call. = FALSE)
    types <- defs$type[idx]
    types[is.na(types) | !nzchar(types)] <- "Unannotated"
    labels <- defs$name[idx]
    named <- !is.na(labels) & nzchar(labels)
    display[named] <- paste(ids[named], labels[named], sep = ": ")
  }
  list(source = "Meteor2", kind = kind, feature_key = key, types = types,
       display = setNames(display, ids), pathways = input$values, metadata = input$metadata)
}
