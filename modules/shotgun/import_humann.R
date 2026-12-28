# Community estimates and species contributions are independent HUMAnN outputs.
import_humann <- function(profile_path, metadata_path, metadata_name = metadata_path) {
  metadata <- read_shotgun_metadata(metadata_path, metadata_name)
  fields <- shotgun_header(profile_path)
  if (length(fields) < 2L || !grepl("^#?\\s*Pathway$", fields[1], ignore.case = TRUE))
    stop("Use a merged HUMAnN abundance TSV beginning with # Pathway.", call. = FALSE)
  ids <- fields[-1L]
  if (any(grepl("_Coverage($|-)", ids, ignore.case = TRUE)))
    stop("Pathway coverage is unsupported. Use pathway abundance.", call. = FALSE)
  # Prefer exact IDs, including IDs that already end in a HUMAnN suffix.
  if (!setequal(ids, metadata$SampleID)) {
    unmatched <- !ids %in% metadata$SampleID
    ids[unmatched] <- sub("(_Abundance)?(-RPKs|-CPM|-RelAb)?$", "", ids[unmatched], ignore.case = TRUE)
    check_shotgun_ids(ids, "Sample names after suffix removal")
  }
  metadata <- align_shotgun_metadata(metadata, ids)
  values <- shotgun_numeric_matrix(profile_path, ids, "Pathway rows")
  keys <- rownames(values)
  if (any(grepl("^\\||\\|$|\\|.*\\|", keys))) stop("Invalid pathway stratification.", call. = FALSE)
  stratified <- grepl("|", keys, fixed = TRUE)
  special <- sub("\\|.*$", "", keys) %in% c("UNMAPPED", "READS_UNMAPPED", "UNINTEGRATED", "UNGROUPED")
  community <- values[!special & !stratified, , drop = FALSE]
  if (!nrow(community)) stop("No community-level pathway rows found.", call. = FALSE)
  check_shotgun_ids(sub(": .*", "", rownames(community)), "Community pathway IDs")
  list(source = "HUMAnN 3", metadata = metadata, pathways = community,
       contributions = values[stratified & !special, , drop = FALSE],
       special = values[special, , drop = FALSE])
}
