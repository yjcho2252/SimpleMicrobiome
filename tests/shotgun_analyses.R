# Run from the project root with Rscript --vanilla tests/shotgun_analyses.R [group].
# Groups: ordination (tree, constrained ordination, core taxa), clr (CLR views, random forest).
options(sass.cache = file.path(tempdir(), "sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR = file.path(tempdir(), "queue"), SIMPLEMICROBIOME_ENABLE_SHOTGUN = "true")
group_arg <- commandArgs(TRUE)
suppressWarnings(suppressMessages(source("app.R", encoding = "UTF-8")))
run_group <- function(name) !length(group_arg) || name %in% group_arg

# Pseudocount and reference of the CLR for proportions.
x <- cbind(a = c(50, 30, 20, 0, 0), b = c(10, 0, 40, 50, 0))
rownames(x) <- letters[1:5]
clr <- compositional_clr(x)
filled <- c(.5, .3, .2, .05)
stopifnot(all.equal(unname(clr[1:4, "a"]), log(filled) - mean(log(filled))),
          all.equal(clr, compositional_clr(sweep(x, 2, c(.4, .01), "*"))),
          all(is.na(compositional_clr(cbind(x, c = 0))[, "c"])))

# Forty samples with 24 species in 8 genera. The first three species are enriched
# in B, where the unclassified share is higher. S40 has no classified taxa.
set.seed(3)
n <- 40L
ids <- rev(sprintf("S%02d", seq_len(n)))
group <- rep(c("B", "A"), each = n / 2L)
species <- sprintf("Species_%02d", 1:24)
species[24] <- species[20]
genus <- rep(sprintf("Genus_%d", 1:8), each = 3)
paths <- paste0("k__Bacteria|p__Phylum_", rep(1:2, each = 12), "|g__", genus, "|s__", species)
raw <- vapply(seq_len(n), function(i) {
  exp(rnorm(24, sd = 0.6) + 3 * (1:24 <= 3) * (group[i] == "B")) * rbinom(24, 1, 0.85)
}, numeric(24))
unclassified <- ifelse(group == "B", 60, 20)
unclassified[1] <- 100
values <- sweep(raw, 2, (100 - unclassified) / colSums(raw), "*")
dimnames(values) <- list(paths, ids)
genera <- rowsum(values, sub("\\|s__.*", "", paths), reorder = FALSE)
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
sg <- list(profile = function() profile, prep = list(
  selected_ids = function() ids, metadata = function() profile$metadata, plot_order = function() NULL,
  data = function() shotgun_rank_data(profile, "Genus", profile$metadata, rescale())))
columns <- function() c("Group", "Age")
enriched <- species[1:3]
# Dilution by the unclassified share hides the third species from tests on raw shares.
clear <- enriched[1:2]
kept <- setdiff(ids, "S40")
in_b <- ids[group == "B" & ids != "S40"]
species_clr <- compositional_clr(values[, kept])
grDevices::pdf(NULL)

if (run_group("ordination")) {
  # Order-dependent group lookup is covered by the reversed sample IDs.
  testServer(mod_upset_server, args = list(ps_obj = sg, shotgun = TRUE), {
    session$setInputs(rank = "Species", group = "Group", levels = c("A", "B"), analysis_mode = "core",
                      min_relative_abundance = 0, min_prevalence = 50, indval_max_pattern_size = "1",
                      pattern_size = "all", pattern_limit = "all", q_cutoff = 0.05, base_size = 11)
    core <- displayed_result()
    stopifnot(identical(as.integer(core$sample_counts), c(20L, 19L)),
              all.equal(unname(core$mean_relative_abundance[enriched[1], "B"]), mean(values[1, in_b])),
              paths[24] %in% rownames(core$prevalence))
    session$setInputs(analysis_mode = "indval")
    hits <- significant_indicators()
    stopifnot(all(clear %in% hits$Taxon[hits$Group == "B"]))
    session$setInputs(rank = "Genus")
    stopifnot(nrow(indicator_result()$indicators) == 8L, identical(input$levels, c("A", "B")))
  })
  message("Core and indicator taxa passed")

  testServer(mod_biplot_server, args = list(ps_obj = sg, shotgun = TRUE), {
    session$setInputs(group_var = "Group", tax_level = "Species", analysis_method = "dbrda", distance_metric = "bray",
                      prevalence_filter_pct = 10, max_taxa = 100, top_taxa_vectors = 15, standardize_continuous = TRUE,
                      base_size = 14, dot_size = 5, run_biplot = 0)
    for (metric in c("bray", "jaccard", "jsd", "aitchison")) {
      session$setInputs(distance_metric = metric)
      biplot_next_allowed_at(as.POSIXct(NA))
      session$setInputs(run_biplot = input$run_biplot + 1)
      fit <- display_biplot_payload()
      stopifnot(fit$n_samples == n - 1L, fit$n_taxa == 24L, !"S40" %in% fit$site_df$SampleID,
                !grepl("read|count", fit$transformation_label))
      if (metric != "jaccard") stopifnot(fit$model_p < 0.05)
    }
    stopifnot(inherits(ggplot2::ggplotGrob(biplot_plot()), "gtable"))
    biplot_next_allowed_at(as.POSIXct(NA))
    session$setInputs(analysis_method = "cca", run_biplot = input$run_biplot + 1)
    stopifnot(display_biplot_payload()$model_label == "CCA")
  })
  message("Constrained ordination passed")

  # Use a real MaAsLin3 result as the significance source for the tree.
  maaslin3 <- NULL
  testServer(mod_maaslin3_server, args = list(ps_obj = sg, shotgun = TRUE), {
    session$setInputs(rank = "Species", primary = "Group", comparison_groups = c("A", "B"), reference = "A",
                      metric = "q", prevalence = 10, zero_threshold = 0, q = 0.1, correction = "BH",
                      median_abundance = TRUE, median_prevalence = FALSE, augment = TRUE, run = 1)
    session$flushReact()
    maaslin3 <<- session$getReturned()()
  })
  testServer(mod_taxonomic_tree_server, args = list(ps_obj = sg, shotgun = TRUE,
                                                    da_sources = list(MaAsLin3 = function() maaslin3)), {
    session$setInputs(mode = "all", source = "internal", rank = "Species", outer = "Phylum", inner = "Genus",
                      top = 200, min_ra = 0, prev = 0, alpha = 0.05, layout = "fan", scale = "Log10", gap = 20,
                      base_size = 12, color_palette = "Paired", radius = 80, model = "Abundance", show_sig = FALSE,
                      highlight = FALSE, prevalence = FALSE, labels = TRUE)
    d <- result()
    stopifnot(nrow(d$paths) == 24L, d$sizes == n - 1L, !"ASV" %in% names(d$paths),
              all.equal(sum(d$values), mean(100 - unclassified[-1])),
              inherits(draw(), "ggplot"))
    session$setInputs(primary = "Group", secondary = "", ref = "A", cmp = "B", mode = "paired")
    d <- result()
    stopifnot(identical(unname(d$sizes), c(20L, 19L)),
              all(clear %in% d$paths$Species[d$tests$Significant & d$tests$Higher_mean == "B"]),
              all.equal(d$values[match(enriched[1], d$paths$Species), "B"], mean(values[1, in_b]), check.attributes = FALSE))
    session$setInputs(source = "MaAsLin3", contrast = "B")
    d <- result()
    stopifnot(all(d$tests$Status != "Not tested"), all(enriched %in% d$paths$Species[d$tests$Significant]))
  })
  message("Taxonomic tree passed")
}

if (run_group("clr")) {
  testServer(mod_taxa_correlogram_server, args = list(ps_obj = sg, shotgun = TRUE), {
    session$setInputs(rank = "Species", mode = "abundance", group_var = "Group", group_level = "", transform = "clr",
                      method = "pearson", min_prevalence = 10, max_taxa = 24, q_cutoff = 0.05, cluster = TRUE)
    fit <- displayed_result()
    stopifnot(fit$samples == n - 1L,
              all.equal(fit$correlation[enriched[1], enriched[2]], cor(species_clr[1, ], species_clr[2, ])),
              inherits(ggplot2::ggplotGrob(correlogram_base()), "gtable"))
    session$setInputs(transform = "tss")
    stopifnot(all.equal(displayed_result()$correlation[enriched[1], enriched[2]], cor(values[1, kept], values[2, kept])))
  })
  message("Correlogram passed")

  testServer(mod_heatmap_server, args = list(ps_obj = sg, meta_vars = columns, shotgun = TRUE), {
    session$setInputs(group_var = "Group", secondary_var = "None", column_view = "group", group_type = "auto",
                      tax_level = "Species", association_mode = "abundance", transform_method = "clr", value_scale = "raw",
                      corr_method = "pearson", prevalence_filter_pct = 10, max_taxa = 10)
    raw_matrix <- function() corr_payload()$assoc_mat
    first <- raw_matrix()
    stopifnot(nrow(first) == 10L, all.equal(unname(first[enriched[1], "B"]), mean(species_clr[1, in_b])))
    # Display limits do not change the CLR reference.
    session$setInputs(max_taxa = 24)
    stopifnot(all.equal(raw_matrix()[rownames(first), colnames(first)], first))
    session$setInputs(transform_method = "tss")
    stopifnot(all.equal(unname(raw_matrix()[enriched[1], "B"]), mean(values[1, in_b]) / 100))
    session$setInputs(column_view = "samples", transform_method = "clr")
    stopifnot(ncol(raw_matrix()) == n - 1L)
  })
  message("Heatmap passed")

  data <- shotgun_plot_values(shotgun_rank_data(profile, "Species", profile$metadata))
  clr <- shotgun_comparison_data(data, "clr")
  stopifnot(all(is.na(clr$values[, "S40"])), all.equal(clr$values[, kept], species_clr))
  testServer(mod_taxa_comparison_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE), {
    session$setInputs(tax_level = "Species", group_var = "Group", secondary_group_var = "none", abundance_mode = "clr",
                      stat_method = "wilcox.test", p_adjust_method = "BH", min_prevalence = 10, trend_group_type = "categorical",
                      taxa_selected = enriched, plot_type = "violin", base_size = 12)
    tests <- taxa_stats()
    stopifnot(all(tests$q_value[match(enriched, tests$Taxa)] < 0.01), !"S40" %in% taxa_plot_data()$Sample)
  })
  message("Taxa comparison passed")

  testServer(mod_beta_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE, plot_order = function() NULL,
                                          full_metadata = function() profile$metadata,
                                          apply_metadata_column = function(...) NULL), {
    do.call(session$setInputs, beta_display_defaults)
    session$setInputs(beta_tax_level = "Species", primary_group_var = "Group", secondary_group_var = "None",
                      distance_metric = "aitchison", analysis_method = "PCoA", show_permdisp = TRUE,
                      enable_within_subject_pairing = FALSE)
    d <- as.matrix(beta_distance())
    stopifnot(all.equal(d["S01", "S39"], sqrt(sum((species_clr[, "S01"] - species_clr[, "S39"])^2))),
              permanova_reactive()$Pval < 0.05, inherits(ggplot2::ggplotGrob(pcoa_plot_reactive()), "gtable"))
  })
  message("Aitchison passed")

  testServer(mod_randomforest_server, args = list(ps_obj_filtered_raw = sg, shotgun = TRUE), {
    session$setInputs(group_var = "Group", use_subgroup = FALSE, primary_level = "All", outcome_var = "None",
                      outcome_type = "Classification", outcome_levels = character(), shap_target_class = "B",
                      tax_level = "Species", transform_method = "CLR", prevalence_filter_pct = 5, train_ratio = 0.7,
                      top_n_features = 100, ntree = 200, mtry = 0, validation_mode = "Holdout split", cv_folds = 5,
                      seed = 1, plot_width = 1160, plot_height = 500, base_size = 11, run_rf = 0)
    for (method in c("CLR", "TSS", "log", "Presence/Absence")) {
      session$setInputs(transform_method = method)
      session$setInputs(run_rf = input$run_rf + 1)
      session$flushReact()
      if (is.null(model_result())) stop(status_text())
      importance <- display_model_result()$importance
      stopifnot(nrow(importance) == 24L)
      if (method == "CLR") stopifnot(setequal(head(importance$FeatureID, 3), enriched))
      # Relative abundance keeps the denominator selected in Preprocessing.
      if (method == "TSS") stopifnot(all.equal(importance$Mean_B[match(enriched[1], importance$FeatureID)], mean(values[1, in_b]) / 100))
    }
  })
  message("Random forest passed")
}
invisible(grDevices::dev.off())
DBI::dbDisconnect(analysis_queue$db)
message("Shotgun analysis checks passed")
