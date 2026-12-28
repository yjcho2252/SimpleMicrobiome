# Offline check against the bioBakery stats_vis input_subset directory.
suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(ggplot2)
  library(bslib)
  library(DT)
  library(shinyWidgets)
})
sources <- c(list.files("modules/shared", "[.]R$", full.names = TRUE),
             list.files("modules/shotgun", "[.]R$", full.names = TRUE),
             "modules/mod_preprocessing.R", "modules/mod_taxa_summary.R",
             "modules/mod_barplot.R", "modules/mod_taxa_comparison.R")
for (p in sources) source(p, encoding = "UTF-8")

fixture <- commandArgs(trailingOnly = TRUE)[1L]
if (is.na(fixture)) stop("Supply the local bioBakery input_subset directory.")
# Only change the identifier headers and orient the metadata for this app.
upload <- function(name) {
  lines <- readLines(file.path(fixture, name), warn = FALSE, encoding = "UTF-8")
  header <- if (startsWith(name, "metaphlan")) "clade_name" else "# Pathway"
  stopifnot(startsWith(lines[1], "Sample\t"))
  lines[1] <- sub("^Sample", header, lines[1])
  path <- tempfile(fileext = ".tsv")
  writeLines(lines, path)
  list(name = name, datapath = path)
}
meta <- read.delim(file.path(fixture, "HMP2_metadata_subset_multivariable.tsv"),
                   row.names = 1, colClasses = "character", check.names = FALSE, quote = "")
metadata <- data.frame(SampleID = colnames(meta), t(meta), check.names = FALSE)
meta_file <- tempfile(fileext = ".tsv")
write.table(metadata, meta_file, sep = "\t", row.names = FALSE, quote = FALSE)
inputs <- load_shotgun_dataset(list(name = "metadata.tsv", datapath = meta_file),
                               upload("metaphlan_taxonomic_profiles.tsv"), upload("pathabundance_relab.tsv"))
stopifnot(nrow(inputs$metadata) == 129L, nrow(inputs$taxa$abundance$Species) == 171L,
          nrow(inputs$functional$pathways) == 51, nrow(inputs$functional$contributions) == 9309)
rank <- shotgun_rank_data(inputs$taxa, "Species", inputs$metadata)
phy <- shotgun_diversity_object(rank)
alpha <- shotgun_alpha_metrics(phy)
features <- pathway_plot_values(inputs$functional, inputs$metadata)
stopifnot(all(is.finite(alpha$Shannon)), all(is.finite(as.numeric(phyloseq::distance(phy, method = "bray")))),
          all(abs(colSums(features$values) - 100) < 1e-8))
x <- contribution_data(inputs$functional, inputs$metadata)
sums <- rowsum(x$values, x$pathway)
stopifnot(any(is.finite(sums)), all(abs(sums[is.finite(sums)] - 100) < 1e-8))
heat <- contribution_heat(x, NULL, NULL, 10L, cluster = TRUE)
grDevices::pdf(NULL)
stopifnot(inherits(ggplotGrob(contribution_heat_plot(heat, x$unit, FALSE)), "gtable"))
testServer(mod_taxa_summary_server, args = list(ps_obj = function() features, shotgun = TRUE, functional = TRUE), {
  session$setInputs(primary = "diagnosis", secondary = "", top_n = 10L)
  stopifnot(nrow(taxa_summary()$cells) > 0L, inherits(ggplotGrob(summary_plot_base()), "gtable"))
})
invisible(grDevices::dev.off())
message("HMP2 joined import, diversity, feature shares and contribution plots passed")
