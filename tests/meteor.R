# Run from the project root with Rscript --vanilla tests/meteor.R
suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
  library(dplyr)
  library(ggplot2)
  library(shinyWidgets)
})
for (file in c(list.files("modules/shared", "[.]R$", full.names = TRUE),
               list.files("modules/shotgun", "[.]R$", full.names = TRUE),
               "modules/mod_metadata_editor.R", "modules/mod_preprocessing.R",
               "modules/mod_barplot.R", "modules/mod_taxa_comparison.R", "modules/mod_taxa_summary.R")) {
  source(file, encoding = "UTF-8")
}
sample_file <- function(name) file.path("sample/shotgun", name)
msp <- sample_file("demo_msp.tsv")
tax <- sample_file("demo_msp_taxonomy.tsv")
meta <- sample_file("metadata.tsv")
x <- import_meteor_msp(msp, meta, taxonomy_path = tax)
stopifnot(identical(names(import_meteor_msp(msp, meta)$abundance), "MSP"),
          x$original[1,1] == .001, nrow(x$abundance$Genus) == 2L,
          all(is.na(x$abundance$MSP[,6])))
genus <- shotgun_rank_data(x, "Genus", x$metadata)
stopifnot(abs(genus$abundance[1,1] - 30) < 1e-9, abs(genus$unclassified[1] - 10) < 1e-9,
          ncol(shotgun_plot_values(genus)$values) == 5L,
          phyloseq::ntaxa(shotgun_diversity_object(genus)) == 2L)
invalid <- function(lines) {
  path <- tempfile()
  on.exit(unlink(path))
  writeLines(lines, path)
  stopifnot(inherits(try(import_meteor_msp(path, meta), silent = TRUE), "try-error"))
}
lines <- readLines(msp)
invalid(sub("S01", "S07", lines))
invalid(sub("msp_0002", "msp_0001", lines))
invalid(sub("0.001", "-1", lines, fixed = TRUE))
invalid(c("msp_name\tmod_id\tS01", "msp_0001\tMF0001\t0.5"))
message("Meteor MSP checks passed")
uploaded <- function(path) data.frame(name = basename(path), datapath = path)
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$setInputs(use_taxa = TRUE, tax_source = "meteor", example = 1)
  stopifnot(identical(profile()$taxa$original, x$original))
  session$setInputs(tax_file = uploaded(msp), metadata_file = uploaded(meta), tax_side = uploaded(tax))
  session$setInputs(load = 1)
  stopifnot(is.null(error()), identical(profile()$taxa$abundance$Genus, x$abundance$Genus))
  session$setInputs(tax_source = "default")
  stopifnot(is.null(profile()))
})
testServer(mod_shotgun_preprocessing_server, args = list(profile = function() list(taxa = x, metadata = x$metadata), on_back = function() NULL), {
  session$setInputs(rank = "MSP", order_by = "", group_var = "Group")
  stopifnot(nrow(prepared()$abundance) == 4L, read.delim(output$raw_msp)[1,2] == .001)
})
sg <- list(profile = function() x, prep = list(selected_ids = function() x$metadata$SampleID,
          data = function() genus))
columns <- function() "Group"
testServer(mod_barplot_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE), {
  session$setInputs(tax_level = "Genus", group_var = "Group", secondary_var = "None",
    plot_mode = "Sample", taxa_display_mode = "top_n", top_n_taxa = 5, top_n_basis = "overall",
    name_display_mode = "current", sort_method = "taxa_top1", color_palette = "Paired", base_size = 12)
  stopifnot("UNCLASSIFIED" %in% barplot_data()$df_plot$Taxa_Group)
  session$setInputs(tax_level = "MSP")
  stopifnot(nrow(barplot_rank_data()$abundance) == 4L)
})
message("Meteor2 taxonomic workflow passed")
modules <- sample_file("demo_modules.tsv")
defs <- sample_file("demo_modules_definition.tsv")
y <- import_meteor_function(modules, meta, definition_path = defs)
fn <- function() pathway_plot_values(y, y$metadata, "GMM")
stopifnot(nrow(fn()$values) == 2, fn()$values[1,1] == 25, ncol(fn()$values) == 5)
for (kind in unname(meteor_function_types)) {
  p <- import_meteor_function(sample_file(paste0("demo_", kind, ".tsv")), meta, kind = kind)
  stopifnot(identical(p$kind, kind), ncol(pathway_plot_values(p, p$metadata)$values) == 5)
}
bad <- try(import_meteor_function(sample_file("demo_kegg_as_genes_sum.tsv"), meta, kind = "kegg_as_msp_sum"), silent = TRUE)
stopifnot(inherits(bad, "try-error"))
testServer(mod_shotgun_fileload_server, args = list(on_continue = function() NULL), {
  session$setInputs(use_function = TRUE, fn_source = "meteor", kind = "modules", example = 1)
  stopifnot(identical(profile()$functional$types, y$types))
  session$setInputs(fn_file = uploaded(modules), metadata_file = uploaded(meta), fn_side = uploaded(defs))
  session$setInputs(load = 1)
  stopifnot(is.null(error()), identical(profile()$functional$types, y$types))
  session$setInputs(kind = "dbcan_as_msp_sum")
  stopifnot(is.null(profile()))
  session$setInputs(example = 2)
  stopifnot(profile()$functional$kind == "dbcan_as_msp_sum")
})
testServer(mod_shotgun_preprocessing_server, args = list(profile = function() list(functional = y, metadata = y$metadata), on_back = function() NULL), {
  session$setInputs(module_type = "GBM", group_var = "Group", order_by = "")
  stopifnot(nrow(prepared()$abundance) == 2, names(shotgun_abundance_table(prepared()))[1] == "mod_id")
})
message("Meteor2 functional workflow passed")
compressed <- tempfile()
con <- xzfile(compressed, "wt")
writeLines(readLines(msp), con)
close(con)
stopifnot(identical(import_meteor_msp(compressed, meta)$original, x$original))
message("Compressed MSP passed")
grDevices::pdf(NULL)
testServer(mod_barplot_server, args = list(ps_obj = fn, meta_cols = columns, shotgun = TRUE, functional = TRUE), {
  session$setInputs(group_var = "Group", secondary_var = "None", plot_mode = "Sample",
                    taxa_display_mode = "top_n", top_n_taxa = 1, top_n_basis = "overall",
                    sort_method = "taxa_top1", color_palette = "Paired", base_size = 12)
  stopifnot("modules" %in% names(barplot_matrix_reactive()), inherits(ggplotGrob(build_barplot()), "gtable"))
})
testServer(mod_taxa_summary_server, args = list(ps_obj = fn, shotgun = TRUE, functional = TRUE), {
  session$setInputs(primary = "Group", secondary = "", top_n = 10L)
  stopifnot(nrow(taxa_summary()$cells) == 4, inherits(ggplotGrob(summary_plot_base()), "gtable"))
})
testServer(mod_taxa_comparison_server, args = list(ps_obj = fn, meta_cols = columns, shotgun = TRUE, functional = TRUE), {
  session$setInputs(group_var = "Group", secondary_group_var = "none", abundance_mode = "relative",
                    taxa_selected = fn()$labels[1], plot_type = "boxplot", stat_method = "wilcox.test",
                    color_palette = "set2", base_size = 12)
  stopifnot(nrow(taxa_plot_data()) == 5L, inherits(ggplotGrob(taxa_plot_base()$plot), "gtable"))
})
invisible(grDevices::dev.off())
message("Meteor2 functional plots passed")
