# Run from the project root with Rscript --vanilla tests/shotgun_maaslin3.R.
options(sass.cache = file.path(tempdir(), "sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR = file.path(tempdir(), "queue"), SIMPLEMICROBIOME_ENABLE_SHOTGUN = "true")
suppressWarnings(suppressMessages(source("app.R", encoding = "UTF-8")))

# Forty samples, 40 species. The first three are enriched in group B, where the
# unclassified share is also higher. The last sample has no classified taxa.
set.seed(1)
n <- 40L
ids <- sprintf("S%02d", seq_len(n))
group <- rep(c("A", "B"), each = n / 2L)
species <- sprintf("Species_%02d", 1:40)
raw <- vapply(seq_len(n), function(i) {
  exp(rep(seq(-1, 1, length.out = 8), 5) + rnorm(40, sd = 0.7) + 2.5 * (1:40 <= 3) * (group[i] == "B")) *
    rbinom(40, 1, 0.85)
}, numeric(40))
unclassified <- ifelse(group == "B", 60, 20)
unclassified[n] <- 100
values <- sweep(raw, 2, (100 - unclassified) / colSums(raw), "*")
genus <- rep(sprintf("Genus_%d", 1:10), each = 4)
# Two species share a name in different genera.
species[40] <- species[39 - 4]
paths <- paste0("k__Bacteria|g__", genus, "|s__", species)
genera <- rowsum(values, paste0("k__Bacteria|g__", genus), reorder = FALSE)
dimnames(values) <- list(paths, ids)
colnames(genera) <- ids
table <- rbind(UNCLASSIFIED = unclassified, genera, values)
profile_path <- tempfile(fileext = ".tsv")
writeLines(c("#mpa_test", paste(c("clade_name", ids), collapse = "\t"),
             paste(rownames(table), apply(format(table, digits = 15, trim = TRUE), 1, paste, collapse = "\t"), sep = "\t")),
           profile_path)
metadata_path <- tempfile(fileext = ".tsv")
write.table(data.frame(SampleID = ids, Group = group, Age = round(rnorm(n, 50, 9))), metadata_path,
            sep = "\t", row.names = FALSE, quote = FALSE)
profile <- import_metaphlan(profile_path, metadata_path)

rescale <- reactiveVal(FALSE)
stopifnot(is.null(isolate(shotgun_model_samples(list(
  profile = function() profile, prep = list(selected_ids = function() character())))())))
source_data <- list(profile = function() profile, prep = list(
  selected_ids = function() ids, metadata = function() profile$metadata,
  data = function() shotgun_rank_data(profile, "Genus", profile$metadata, rescale())))

grDevices::pdf(NULL)
testServer(mod_maaslin3_server, args = list(ps_obj = source_data, shotgun = TRUE), {
  session$setInputs(rank = "Species", primary = "Group", comparison_groups = c("A", "B"), reference = "A",
                    covariates = "Age", metric = "q", prevalence = 10, zero_threshold = 0, q = 0.1, depth = TRUE,
                    correction = "BH", median_abundance = TRUE, median_prevalence = FALSE, augment = TRUE,
                    summary_width = 700, summary_height = 1000, summary_font = 10, volcano_primary_only = TRUE)
  config <- settings()
  spec <- model()
  # Read depth never enters a profile model, even if the input is set.
  stopifnot(!config$depth, !spec$adjusted_depth, spec$formula == "~ Group + Age",
            nrow(spec$metadata) == n - 1L, spec$excluded == 1L,
            grepl("Excluded for zero classified abundance: 1", output$shotgun_info$html))
  observed <- as(phyloseq::otu_table(config$ps), "matrix")
  stopifnot(nrow(observed) == 40L, !anyDuplicated(rownames(observed)),
            paths[35] %in% rownames(observed), paths[40] %in% rownames(observed),
            all.equal(unname(colSums(observed)), 1 - unclassified / 100, tolerance = 1e-6))

  session$setInputs(run = 1)
  session$flushReact()
  if (is.null(result())) stop(status())
  run <- current()
  # The fitted values retain the unclassified share in their denominator.
  fitted <- run$transformed["S21", "Species_01"]
  stopifnot(all.equal(fitted, log2(unname(values[1, 21]) / 100), tolerance = 1e-5))
  tab <- run$table
  hits <- tab$feature[tab$metadata == "Group" & tolower(tab$model) == "abundance" &
                        tab$qval_individual <= 0.1 & tab$coef > 0]
  stopifnot(all(species[1:3] %in% hits), inherits(ggplot2::ggplotGrob(volcano_plot()), "gtable"),
            grepl("Taxonomic level: Species", output$status, fixed = TRUE))
  message("Model fit passed")

  # Changing the rank keeps the model and marks the previous result as outdated.
  session$setInputs(rank = "Genus")
  stopifnot(phyloseq::ntaxa(settings()$ps) == 10L, identical(model()$formula, spec$formula),
            grepl("settings changed", output$status, fixed = TRUE))
  rescale(TRUE)
  session$flushReact()
  sums <- phyloseq::sample_sums(settings()$ps)
  stopifnot(all.equal(unname(sums[-n]), rep(1, n - 1L)), sums[[n]] == 0, model()$excluded == 1L)
})
invisible(grDevices::dev.off())

# Meteor2 profiles are tested at MSP level without a taxonomy table.
meteor <- import_meteor_msp("sample/shotgun/demo_msp.tsv", "sample/shotgun/metadata.tsv")
msp <- shotgun_model_object(shotgun_rank_data(meteor, "MSP", meteor$metadata))
stopifnot(identical(phyloseq::taxa_names(msp), rownames(meteor$original)))
DBI::dbDisconnect(analysis_queue$db)
message("Shotgun MaAsLin3 checks passed")
