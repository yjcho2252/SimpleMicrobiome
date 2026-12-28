# Run from the project root with Rscript --vanilla tests/shotgun_plots.R
suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(DT)
  library(bslib)
  library(ggplot2)
  library(shinyWidgets)
})
for (file in c(list.files("modules/shared", "[.]R$", full.names = TRUE),
               list.files("modules/shotgun", "[.]R$", full.names = TRUE),
               "modules/mod_taxa_comparison.R", "modules/mod_taxa_summary.R",
               "modules/mod_barplot.R", "modules/mod_preprocessing.R")) {
  source(file, encoding = "UTF-8")
}

grDevices::pdf(NULL)
profile <- import_metaphlan("sample/shotgun/merged_abundance_table.tsv", "sample/shotgun/metadata.tsv")
scaled <- shotgun_plot_values(shotgun_rank_data(profile, "Genus", profile$metadata, TRUE))
stopifnot(ncol(scaled$values) == 5L, !"S06" %in% scaled$metadata$SampleID,
          is.null(scaled$unclassified), all(abs(colSums(scaled$values) - 100) < 1e-8))
# A partial profile must not be silently rescaled to 100%.
profile$abundance$Genus[1, "S01"] <- 20
sg <- list(profile = function() profile, prep = list(
  selected_ids = function() profile$metadata$SampleID,
  data = function() shotgun_rank_data(profile, "Genus", profile$metadata)))
columns <- function() c("Group", "Subject", "Visit")
testServer(mod_barplot_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE), {
  session$setInputs(tax_level = "Genus", group_var = "Group", secondary_var = "None",
                    plot_mode = "Sample", taxa_display_mode = "top_n", top_n_taxa = 1,
                    top_n_basis = "all", name_display_mode = "short", sort_method = "taxa_top1",
                    color_palette = "Paired", base_size = 12)
  rows <- barplot_data()$df_plot
  stopifnot(abs(sum(rows$Abundance[rows$Sample == "S01"]) - .83) < 1e-8,
            all(c("Others", "UNCLASSIFIED") %in% rows$Taxa_Group))
  stopifnot(inherits(ggplot2::ggplotGrob(build_barplot()), "gtable"))
  hover <- build_barplot(TRUE)$data
  stopifnot(inherits(barplot_widget(), "plotly"))
  stopifnot(nrow(hover) > 0, all(hover$Displayed_Abundance == hover$Abundance))
  session$setInputs(tax_level = "SGB", plot_mode = "Group_Mean")
  stopifnot(nrow(barplot_rank_data()$abundance) == 4L, nrow(barplot_data()$df_plot) > 0L)
})
message("Bar plot passed")
testServer(mod_taxa_summary_server, args = list(ps_obj = sg, shotgun = TRUE), {
  session$setInputs(rank = "Genus", primary = "Group", secondary = "", top_n = 10L)
  cells <- taxa_summary()$cells
  stopifnot(nrow(cells) == 4L, all(cells$samples == 3L),
            abs(cells$abundance[cells$x == "A" & cells$taxon == "Faecalibacterium"] - 23) < 1e-8,
            inherits(ggplot2::ggplotGrob(summary_plot_base()), "gtable"), inherits(interactive_plot(), "plotly"))
})
message("Bubble plot passed")
testServer(mod_taxa_comparison_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE), {
  session$setInputs(tax_level = "Genus", group_var = "Group", secondary_group_var = "none",
                    abundance_mode = "relative", taxa_selected = "Faecalibacterium", plot_type = "boxplot",
                    stat_method = "wilcox.test", color_palette = "set2", base_size = 12)
  values <- taxa_abundance_matrix()
  stopifnot(values$values[1, 1] == 20, nrow(taxa_plot_data()) == 6L)
  stopifnot(inherits(ggplot2::ggplotGrob(taxa_plot_base()$plot), "gtable"))
  session$setInputs(abundance_mode = "log_tss")
  stopifnot(taxa_abundance_matrix()$values[1,1] == log10(21))
})
message("Comparison passed")
invisible(grDevices::dev.off())
