# Keep original uploads, including compressed tables and Excel metadata, as bytes.
# Never serialize R objects or use a path supplied by a saved session.
shotgun_session_files <- c("metadata_file", "tax_file", "fn_file", "tax_side", "fn_side", "fn_hierarchy")

write_shotgun_session <- function(inputs, path) {
  files <- lapply(inputs[shotgun_session_files], function(upload) {
    if (is.null(upload)) return(NULL)
    bytes <- readBin(upload$datapath, "raw", n = file.size(upload$datapath))
    list(name = basename(upload$name), data = jsonlite::base64_enc(bytes))
  })
  jsonlite::write_json(list(format = "SimpleMicrobiome-Shotgun", version = 1L,
                            tax_source = inputs$tax_source, fn_source = inputs$fn_source,
                            kind = inputs$kind, files = files),
                       path, auto_unbox = TRUE, null = "null")
}

read_shotgun_session <- function(path) {
  saved <- jsonlite::read_json(path, simplifyVector = FALSE)
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  source_ok <- function(x) scalar(x) && x %in% c("default", "meteor")
  if (!is.list(saved) || !identical(saved$format, "SimpleMicrobiome-Shotgun") ||
      !identical(saved$version, 1L) || !source_ok(saved$tax_source) || !source_ok(saved$fn_source) ||
      !scalar(saved$kind) || !saved$kind %in% meteor_function_types ||
      !is.list(saved$files) || !all(names(saved$files) %in% shotgun_session_files) ||
      # Sessions saved before the functional hierarchy was added have five files.
      !all(setdiff(shotgun_session_files, "fn_hierarchy") %in% names(saved$files))) {
    stop("Unsupported shotgun session.")
  }
  files <- saved$files
  paths <- setNames(vapply(shotgun_session_files, function(key) tempfile(), ""), shotgun_session_files)
  on.exit(unlink(paths), add = TRUE)
  for (key in shotgun_session_files) {
    entry <- files[[key]]
    if (is.null(entry)) next
    if (!is.list(entry) || !scalar(entry$name) || !scalar(entry$data)) stop("Invalid saved input.")
    writeBin(jsonlite::base64_dec(entry$data), paths[[key]])
    files[[key]] <- list(name = basename(entry$name), datapath = paths[[key]])
  }
  settings <- saved[c("tax_source", "fn_source", "kind")]
  # Apply the same sample, schema and value checks as a fresh upload.
  dataset <- do.call(load_shotgun_dataset, c(files, settings))
  list(dataset = dataset, settings = settings)
}
