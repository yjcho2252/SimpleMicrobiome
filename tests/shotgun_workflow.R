# Run from the project root with Rscript --vanilla tests/shotgun_workflow.R
library(shiny)
library(bslib)
library(DT)
source("modules/shared/plot_order.R", encoding = "UTF-8")
source("modules/mod_preprocessing.R", encoding = "UTF-8")
source("modules/mod_metadata_editor.R", encoding = "UTF-8")
for (file in list.files("modules/shotgun", "[.]R$", full.names = TRUE)) source(file, encoding = "UTF-8")

example_path <- "sample/shotgun/merged_abundance_table.tsv"
meta_path <- "sample/shotgun/metadata.tsv"
uploaded <- function(path) data.frame(name = basename(path), datapath = path)
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$flushReact()
  session$setInputs(use_taxa = TRUE, load = 1)
  files <- utils::unzip(output$download_example, list = TRUE)$Name
  stopifnot(setequal(files, c("metadata.tsv", "merged_abundance_table.tsv")))
  stopifnot(is.null(profile()), !is.null(error()))
  session$setInputs(example = 1)
  stopifnot(nrow(profile()$metadata) == 6L, is.null(error()))
  session$setInputs(tax_file = uploaded(example_path), metadata_file = uploaded(meta_path))
  stopifnot(is.null(profile()))
  session$setInputs(load = 2)
  stopifnot(identical(profile()$taxa$label, basename(example_path)))
  session$setInputs(metadata_file = uploaded(example_path))
  session$setInputs(load = 3)
  stopifnot(is.null(profile()), !is.null(error()))
})

testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$setInputs(use_taxa = TRUE, use_function = TRUE, tax_source = "meteor",
                    fn_source = "meteor", kind = "modules")
  files <- utils::unzip(output$download_example, list = TRUE)$Name
  stopifnot(setequal(files, c("metadata.tsv", "demo_msp.tsv", "demo_msp_taxonomy.tsv",
                             "demo_modules.tsv", "demo_modules_definition.tsv",
                             "demo_function_hierarchy.tsv")))
  session$setInputs(use_taxa = FALSE, fn_source = "default")
  files <- utils::unzip(output$download_example, list = TRUE)$Name
  stopifnot(setequal(files, c("metadata.tsv", "merged_pathabundance.tsv", "demo_function_hierarchy.tsv")))
})

source_data <- reactiveVal(NULL)
testServer(mod_shotgun_preprocessing_server, args = list(profile = source_data, on_back = function() NULL), {
  session$flushReact()
  stopifnot(is.null(metadata()))
  source_data(load_shotgun_dataset(uploaded(meta_path), tax_file = uploaded(example_path)))
  session$setInputs(rank = "Species", group_var = "Group", order_by = "", renormalize = FALSE)
  stopifnot(length(selected_ids()) == 6L, nrow(prepared()$abundance) == 3L,
            prepared()$unclassified["S06"] == 100, all(prepared()$abundance[, "S06"] == 0),
            shotgun_abundance_table(prepared())$clade_name[1L] == "UNCLASSIFIED")
  session$setInputs(renormalize = TRUE)
  stopifnot(all(is.na(prepared()$abundance[, "S06"])), nrow(shotgun_abundance_table(prepared())) == 3L,
            isTRUE(all.equal(unname(colSums(prepared()$abundance)[1:5]), rep(100, 5))))
  session$setInputs(renormalize = FALSE, rank = "SGB", samples_rows_selected = c(1L, 3L, 5L))
  stopifnot(identical(selected_ids(), c("S01", "S03", "S05")), nrow(prepared()$abundance) == 4L)
  session$setInputs(levels = "A", exclude = 1)
  stopifnot(identical(selected_ids(), "S05"), ncol(prepared()$abundance) == 1L)
  session$setInputs(include = 1)
  stopifnot(length(selected_ids()) == 4L)
  session$setInputs(none = 1)
  stopifnot(length(selected_ids()) == 0L)
  session$setInputs(all = 1, order_by = "Subject")
  stopifnot(identical(selected_ids(), c("S01", "S04", "S02", "S05", "S03", "S06")))
  session$setInputs(order_by = "Group")
  do.call(session$setInputs, setNames(list("B\nA"), order_input()))
  stopifnot(identical(selected_ids(), c("S04", "S05", "S06", "S01", "S02", "S03")))
  session$setInputs(reset_order = 1, order_by = "")
  session$setInputs(samples_rows_selected = c(1L, 4L))
  session$setInputs(edit_metadata = 1)
  stopifnot(!is.null(output$metadata_table))
  session$setInputs(metadata_cell = list(row = 1L, col = 1L))
  session$setInputs(edit_value = "Edited", save_draft = 1)
  session$setInputs(apply_metadata = 1)
  stopifnot(identical(prepared()$metadata$Group, c("Edited", "B")),
            identical(original()$Group[1], "A"))
  session$setInputs(edit_metadata = 2, reset_metadata = 1)
  session$setInputs(apply_metadata = 2)
  stopifnot(identical(metadata(), original()))
  session$setInputs(rank = "Genus")
  profile_file <- output$download_profile
  metadata_file <- output$download_samples
  reloaded <- import_metaphlan(profile_file, metadata_file)
  stopifnot(identical(colnames(reloaded$abundance$Genus), selected_ids()),
            identical(reloaded$abundance$Genus, prepared()$abundance),
            identical(reloaded$metadata$SampleID, prepared()$metadata$SampleID))
  source_data(NULL)
  session$flushReact()
  stopifnot(is.null(metadata()))
})
message("Shotgun loading and preprocessing tests passed.")

# The upload is atomic. A different column order is valid, but an ID mismatch
# in either selected profile must never leave a partially loaded workspace.
functional_path <- "sample/shotgun/merged_pathabundance.tsv"
fn_lines <- readLines(functional_path)
reordered <- tempfile(fileext = ".tsv")
writeLines(vapply(strsplit(fn_lines, "\t"), function(fields) {
  paste(fields[c(1, 7:2)], collapse = "\t")
}, character(1)), reordered)
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$setInputs(use_taxa = TRUE, use_function = TRUE, metadata_file = uploaded(meta_path),
                    tax_file = uploaded(example_path), fn_file = uploaded(reordered), load = 1)
  stopifnot(is.null(error()), identical(profile()$metadata$SampleID, paste0("S0", 1:6)))
  values <- pathway_data(profile()$functional, profile()$metadata, FALSE)$abundance
  stopifnot(values[1, "S01"] == 30, identical(colnames(values), profile()$metadata$SampleID))
  invalid <- tempfile(fileext = ".tsv")
  writeLines(sub("S01", "UNKNOWN", fn_lines), invalid)
  session$setInputs(fn_file = uploaded(invalid), load = 2)
  stopifnot(is.null(profile()), grepl("UNKNOWN", error()))
  session$setInputs(fn_file = NULL, load = 3)
  stopifnot(is.null(profile()), grepl("functional abundance", error()))
  session$setInputs(use_function = FALSE, use_taxa = FALSE, load = 4)
  stopifnot(is.null(profile()), grepl("at least one", error()))
})
message("Joint profile validation passed")

# Exercise the browser snapshot contract with both pipelines and single-profile loads.
source("modules/mod_fileload.R", encoding = "UTF-8")
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$flushReact()
  for (i in seq_len(4L)) {
    source_id <- if (i == 2L) "meteor" else "default"
    session$setInputs(use_taxa = i != 3L, use_function = i != 4L,
                      tax_source = source_id, fn_source = source_id, kind = "modules", example = i)
    expected <- profile()
    stopifnot(!is.null(expected))
    archive <- output$save_session
    session$setInputs(use_taxa = FALSE, use_function = FALSE)
    stopifnot(is.null(profile()))
    session$setInputs(session_file = uploaded(archive))
    stopifnot(identical(profile(), expected))
    session$setInputs(use_taxa = i != 3L, use_function = i != 4L)
    stopifnot(identical(profile(), expected),
              identical(read_shotgun_session(output$save_session)$dataset, expected))
    invalid <- tempfile(fileext = ".json")
    writeLines('{"format":"SimpleMicrobiome","version":1}', invalid)
    session$setInputs(session_file = uploaded(invalid))
    stopifnot(identical(profile(), expected))
  }
})
message("Shotgun session round trips passed")
