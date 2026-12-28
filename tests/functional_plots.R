# Run from the project root with Rscript --vanilla tests/functional_plots.R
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
profile <- import_humann("sample/shotgun/merged_pathabundance.tsv", "sample/shotgun/metadata.tsv")
sg <- function() pathway_plot_values(profile, profile$metadata)
stopifnot(identical(sg()$excluded, "S06"), all(abs(colSums(sg()$values) - 100) < 1e-8))
stopifnot(inherits(try(pathway_plot_values(profile, profile$metadata[6, , drop = FALSE]), silent = TRUE), "try-error"))
columns <- function() c("Group", "Subject", "Visit")
testServer(mod_barplot_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE, functional = TRUE), {
  session$setInputs(group_var = "Group", secondary_var = "None",
                    plot_mode = "Sample", taxa_display_mode = "top_n", top_n_taxa = 1,
                    top_n_basis = "all", sort_method = "taxa_top1",
                    color_palette = "Paired", base_size = 12)
  rows <- barplot_data()$df_plot
  stopifnot(abs(sum(rows$Abundance[rows$Sample == "S01"]) - 1) < 1e-8,
            "Others" %in% rows$Taxa_Group, !"UNCLASSIFIED" %in% rows$Taxa_Group)
  stopifnot(inherits(ggplot2::ggplotGrob(build_barplot()), "gtable"))
  stopifnot(all(c("Pathway", "Pathway_share_percent") %in% names(barplot_matrix_reactive())))
  hover <- build_barplot(TRUE)$data
  stopifnot(inherits(barplot_widget(), "plotly"))
  stopifnot(nrow(hover) > 0, all(hover$Displayed_Abundance == hover$Abundance))
  session$setInputs(plot_mode = "Group_Mean")
  stopifnot(nrow(barplot_rank_data()$abundance) == 4L, nrow(barplot_data()$df_plot) > 0L)
})
message("Bar plot passed")
testServer(mod_taxa_summary_server, args = list(ps_obj = sg, shotgun = TRUE, functional = TRUE), {
  session$setInputs(primary = "Group", secondary = "", top_n = 10L)
  cells <- taxa_summary()$cells
  stopifnot(nrow(cells) == 8L, all(cells$samples[cells$x == "B"] == 2L),
            abs(cells$abundance[cells$x == "A" & cells$taxon == "DEMO-01: Carbohydrate metabolism"] - (60 + 40 + 16)/3) < 1e-8,
            inherits(ggplot2::ggplotGrob(summary_plot_base()), "gtable"), inherits(interactive_plot(), "plotly"))
})
message("Bubble plot passed")
testServer(mod_taxa_comparison_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE, functional = TRUE), {
  session$setInputs(group_var = "Group", secondary_group_var = "none",
                    abundance_mode = "relative", taxa_selected = "DEMO-01: Carbohydrate metabolism", plot_type = "boxplot",
                    stat_method = "wilcox.test", color_palette = "set2", base_size = 12)
  values <- taxa_abundance_matrix()
  stopifnot(values$values[1, 1] == 60, nrow(taxa_plot_data()) == 5L, nrow(taxa_stats()) == 4L)
  stopifnot(inherits(ggplot2::ggplotGrob(taxa_plot_base()$plot), "gtable"))
  session$setInputs(abundance_mode = "log_tss")
  stopifnot(taxa_abundance_matrix()$values[1,1] == log10(61))
})
message("Comparison passed")
invisible(grDevices::dev.off())
