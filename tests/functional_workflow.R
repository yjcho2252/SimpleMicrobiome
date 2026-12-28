library(shiny)
library(bslib)
library(DT)
source("modules/shared/plot_order.R", encoding = "UTF-8")
source("modules/mod_preprocessing.R", encoding = "UTF-8")
source("modules/mod_metadata_editor.R", encoding = "UTF-8")
for (file in list.files("modules/shotgun", "[.]R$", full.names = TRUE)) source(file, encoding = "UTF-8")

path <- "sample/shotgun/merged_pathabundance.tsv"
meta <- "sample/shotgun/metadata.tsv"
x <- import_humann(path, meta)
stopifnot(nrow(x$pathways) == 4, nrow(x$contributions) == 11, nrow(x$special) == 3,
          identical(colnames(x$pathways), x$metadata$SampleID))
lines <- readLines(path)
check_invalid <- function(lines) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(lines, tmp)
  stopifnot(inherits(try(import_humann(tmp, meta), silent = TRUE), "try-error"))
}
for (value in c("-4", "Inf", "bad", "")) check_invalid(sub("30", value, lines))
check_invalid(sub("S01", "S02", lines))
check_invalid(sub("S01", "other", lines))
check_invalid(sub("_Abundance", "_Coverage", lines))
check_invalid(c(lines, lines[5]))
check_invalid(lines[1:4])
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$setInputs(use_function = TRUE, example = 1)
  stopifnot(identical(profile()$functional$pathways, x$pathways))
  session$setInputs(fn_file = data.frame(name = basename(path), datapath = path),
                    metadata_file = data.frame(name = basename(meta), datapath = meta))
  stopifnot(is.null(profile()))
  session$setInputs(load = 1)
  stopifnot(!is.null(profile()), is.null(error()))
})
testServer(mod_shotgun_preprocessing_server, args = list(profile = function() list(functional = x, metadata = x$metadata),
           on_back = function() NULL), {
  session$setInputs(group_var = "Group", order_by = "", fn_percent = FALSE)
  stopifnot(identical(prepared()$abundance, x$pathways))
  session$setInputs(fn_percent = TRUE)
  stopifnot(prepared()$abundance[1,1] == 60, all(is.na(prepared()$abundance[,6])))
  session$setInputs(levels = "B", exclude = 1)
  stopifnot(identical(names(shotgun_abundance_table(prepared())), c("# Pathway", "S01", "S02", "S03")))
})
message("Functional import and preprocessing passed")
