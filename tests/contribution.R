# Run from the project root with Rscript --vanilla tests/contribution.R
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(bslib)
})
source("modules/shared/plot_order.R", encoding = "UTF-8")
source("modules/mod_taxa_comparison.R", encoding = "UTF-8")
for (file in list.files("modules/shotgun", "[.]R$", full.names = TRUE)) source(file, encoding = "UTF-8")
profile <- import_humann("sample/shotgun/merged_pathabundance.tsv", "sample/shotgun/metadata.tsv")
meta <- profile$metadata
x <- contribution_data(profile, meta)
stopifnot(x$values[1, 1] == 40, all(is.na(x$values[, 6])), nrow(x$values) == 11)
known <- contribution_data(profile, meta[2:1, ], include_unknown = FALSE)
stopifnot(identical(colnames(known$values), c("S02", "S01")),
          abs(known$values[1, 2] - 1000 / 17) < 1e-9)
raw <- contribution_data(profile, meta, FALSE)
stopifnot(raw$values[1, 1] == 10, all(raw$values[, 6] == 0))
groups <- contribution_groups(x, "Group", NULL)
stopifnot(abs(contribution_means(x$values, groups)[1,2] - mean(c(10/15, 4/17))*100) < 1e-9)
empty <- profile
empty$contributions <- profile$contributions[FALSE, ]
stopifnot(inherits(tryCatch(contribution_data(empty, meta), error = identity), "shiny.silent.error"))
message("Contribution preprocessing passed")
grDevices::pdf(NULL)
rendered <- function(p) inherits(ggplotGrob(p), "gtable")
path <- x$pathway[1]
species <- unique(x$species)
bars <- contribution_bars(x, path, TRUE, 2)
stopifnot(all(abs(tapply(bars$Value, bars$Label, sum) - 100) < 1e-8),
          "Others" %in% bars$Feature, !"S06" %in% bars$Label,
          rendered(contribution_bar_plot(bars, path, x$unit, TRUE)))
reverse <- contribution_bars(x, species[1], FALSE, 5, groups)
stopifnot(nrow(reverse) == 6L, rendered(contribution_bar_plot(reverse, species[1], x$unit, FALSE)))
heat <- contribution_heat(x, NULL, NULL, 10, groups, TRUE)
stopifnot(nrow(heat) == 32L, anyNA(heat$Value), rendered(contribution_heat_plot(heat, x$unit, TRUE)))
single <- contribution_heat(x, path, species[1], 10, cluster = TRUE)
stopifnot(nrow(single) == 1L, single$Value == mean(x$values[1, 1:5]))
paired <- contribution_comparison(x, path, species[1:2], groups, "Subject")
result <- contribution_tests(paired, "t.test", "BH")
expected <- t.test(x$values[1, 1:2], x$values[1, 4:5], paired = TRUE)$p.value
stopifnot(all(result$MatchedSubjects == 2L), nrow(result) == 2L, abs(expected - result$P[1]) < 1e-9,
          identical(result$Adjusted_P, p.adjust(result$P, "BH")),
          rendered(contribution_comparison_plot(paired, "box", x$unit)))
unpaired <- contribution_comparison(x, path, species[1], groups)
stopifnot(is.finite(contribution_tests(unpaired, "wilcox.test", "holm")$P),
          rendered(contribution_comparison_plot(unpaired, "violin", x$unit)))
few <- paired[paired$LongitudinalSubject != "P2", ]
skipped <- contribution_tests(few, "t.test", "BH")
stopifnot(all(skipped$MatchedSubjects == 1L), all(is.na(skipped$P)), all(nzchar(skipped$Note)))
message("Contribution plots and comparisons passed")

prep <- list(data = function() list(metadata = meta), selected_ids = function() meta$SampleID,
             plot_order = function() NULL)
testServer(mod_contribution_server, args = list(profile = function() profile, prep = prep), {
  session$setInputs(unit = "percent", unknown = TRUE, group = "Group", top = 3,
                    view = "path", pathway = path, species = species[1], means = FALSE)
  stopifnot(rendered(chart()), all(dimensions() > 0))
  session$setInputs(view = "species", means = TRUE)
  stopifnot(rendered(chart()), nrow(view_data()) == 6)
  session$setInputs(view = "heat", cluster = TRUE, flip = TRUE, paths = path)
  stopifnot(rendered(chart()), nrow(view_data()) == 6)
  session$setInputs(view = "compare", selected = species[1:2], paired = TRUE,
                    subject = "Subject", method = "t.test", adjust = "BH", style = "box")
  stopifnot(rendered(chart()), identical(results(), result))
  session$setInputs(view = "path", unit = "raw", unknown = FALSE, means = FALSE)
  stopifnot(nlevels(view_data()$Label) == 6, !"unclassified" %in% view_data()$Feature)
})
invisible(grDevices::dev.off())
message("Contribution module passed")
