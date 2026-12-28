# Sample identity and ordering are shared by all shotgun importers.
check_shotgun_ids <- function(ids, label) {
  if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids)))) {
    stop(label, " must have nonempty IDs.", call. = FALSE)
  }
  if (anyDuplicated(ids)) {
    stop(label, " contains a duplicate ID: ", ids[anyDuplicated(ids)], call. = FALSE)
  }
}

# Validate the header against metadata before allocating the numeric matrix.
shotgun_header <- function(path) {
  header <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
  if (!length(header) || endsWith(header, "\t")) stop("Missing header or empty sample ID.", call. = FALSE)
  fields <- strsplit(sub("^\ufeff", "", header), "\t", fixed = TRUE)[[1L]]
  check_shotgun_ids(fields, "Abundance header")
  fields
}

# Parse numeric columns directly. Preserve feature IDs and sample order as text.
shotgun_numeric_matrix <- function(path, ids, label) {
  table <- suppressWarnings(readr::read_tsv(
    path, skip = 1L, col_names = c("feature", ids), name_repair = "minimal", quote = "",
    col_types = paste0("c", strrep("d", length(ids))), progress = FALSE, num_threads = 1L, lazy = FALSE
  ))
  if (!nrow(table) || nrow(readr::problems(table)))
    stop("Check ", label, " for missing rows, incorrect column counts or nonnumeric values.", call. = FALSE)
  check_shotgun_ids(table[[1L]], label)
  values <- as.matrix(table[-1L])
  if (any(!is.finite(colSums(values))) || min(values) < 0)
    stop(label, " must contain finite, nonnegative abundances.", call. = FALSE)
  dimnames(values) <- list(table[[1L]], ids)
  values
}

read_shotgun_metadata <- function(path, filename = path) {
  # The combined loader validates the uploaded metadata once before both imports.
  if (is.data.frame(path)) return(path)
  extension <- tolower(tools::file_ext(filename))
  if (extension %in% c("xls", "xlsx")) {
    reader <- if (extension == "xls") readxl::read_xls else readxl::read_xlsx
    data <- reader(path, col_types = "text", .name_repair = "minimal")
  } else {
    first <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
    delimiter <- if (length(first) && grepl("\t", first, fixed = TRUE)) "\t" else ","
    data <- suppressWarnings(readr::read_delim(
      path, delim = delimiter, col_types = readr::cols(.default = readr::col_character()),
      name_repair = "minimal", progress = FALSE, num_threads = 1L, lazy = FALSE
    ))
    if (nrow(readr::problems(data))) stop("Check the metadata column counts.", call. = FALSE)
  }
  if (!nrow(data) || !identical(names(data)[1L], "SampleID")) {
    stop("Metadata must start with SampleID and contain at least one sample.", call. = FALSE)
  }
  check_shotgun_ids(names(data), "Metadata header")
  check_shotgun_ids(data[[1L]], "Metadata SampleID")
  data <- as.data.frame(data)
  rownames(data) <- data[[1L]]
  if (ncol(data) == 1L) data$Group <- "All"
  # Preserve padded identifiers, logical-looking labels and distinct numeric codes.
  data[-1L] <- lapply(data[-1L], function(x) {
    present <- x[!is.na(x)]
    if (!length(present) || any(grepl("^[+-]?0[0-9]", present))) return(x)
    parsed <- utils::type.convert(x, as.is = TRUE, tryLogical = FALSE, numerals = "no.loss")
    if (!is.numeric(parsed) || length(unique(parsed)) != length(unique(x))) return(x)
    parsed
  })
  data
}

align_shotgun_metadata <- function(metadata, ids) {
  missing <- setdiff(ids, metadata$SampleID)
  extra <- setdiff(metadata$SampleID, ids)
  if (length(missing) || length(extra)) {
    describe <- function(x) paste(utils::head(x, 5L), collapse = ", ")
    stop(paste(c(
      if (length(missing)) paste("Missing from metadata:", describe(missing)),
      if (length(extra)) paste("Missing from profile:", describe(extra))
    ), collapse = ". "), call. = FALSE)
  }
  metadata[ids, , drop = FALSE]
}
