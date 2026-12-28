# Run from the project root with Rscript --vanilla tests/functional_associations.R.
options(sass.cache = file.path(tempdir(), "sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR = file.path(tempdir(), "queue"), SIMPLEMICROBIOME_ENABLE_SHOTGUN = "true")
suppressWarnings(suppressMessages(source("app.R", encoding = "UTF-8")))
write_lines <- function(lines, ext = ".tsv") {
  path <- tempfile(fileext = ext)
  writeLines(lines, path, useBytes = TRUE)
  path
}
fails <- function(expr, text) {
  message <- tryCatch({
    expr
    ""
  }, error = conditionMessage)
  stopifnot(grepl(text, message, fixed = TRUE))
}

# CLR can vary for an absent feature. Require detection within the selected group.
raw <- rbind(A = 1:6, B = 9:4, C = c(rep(0, 5), 1), D = rep(0, 6))
colnames(raw) <- letters[1:6]
selected <- function_taxa_features(phyloseq::otu_table(raw, taxa_are_rows = TRUE),
                                   letters[1:5], "clr", 0, 10)
stopifnot(setequal(rownames(selected), c("A", "B")))
comparison <- shotgun_comparison_data(list(values = raw, labels = rownames(raw)), "clr")
stopifnot(identical(comparison$labels, c("A", "B", "C")), nrow(comparison$values) == 3L)

# Functional hierarchy layouts and errors.
features <- c("P1: One", "P2: Two", "P3: Three", "P4: Four")
h <- import_function_hierarchy(write_lines(c("ID\tClass\tSub", "P1\tA\tOther", "P2\tB\tOther", "P2\tA\tX",
                                             "P3\tA\t", "zz\tQ\tQ")), features)
stopifnot(identical(h$levels, c("Class", "Sub")),
          identical(unname(h$groups[, "Sub"]), c("A > Other", "B > Other", "X", "A (unspecified)")))
values <- matrix(c(10, 20, 30, 40, 0, 0, 0, 0), 4, dimnames = list(features, c("s1", "s2")))
grouped <- group_functions(values, h, "Class")
stopifnot(identical(grouped$abundance[c("A", "B", "Unassigned"), "s1"], c(A = 50, B = 10, Unassigned = 40)),
          grouped$grouping$multiple == 1L, grouped$grouping$unassigned == 1L,
          all.equal(colSums(grouped$abundance), colSums(values)))
piped <- import_function_hierarchy(write_lines(c("P1\tTop|Mid|Low", "P2\tTop|Mid", "P3\tTop")), features)
stopifnot(identical(piped$levels, paste("Level", 1:3)),
          identical(unname(piped$groups[, 3]), c("Low", "Mid (unspecified)", "Top (unspecified)")))
titled <- import_function_hierarchy(write_lines(c("Pathway\tLineage", "P1\tTop|Mid", "P2\tTop|End")), features)
stopifnot(identical(unname(titled$groups[, 2]), c("Mid", "End")))
fails(import_function_hierarchy(write_lines(c("ID\tClass", "x\tA")), features), "No feature IDs match")
fails(import_function_hierarchy(write_lines(c("P1\tA", "P2\tB")), features), "Add a header row")
fails(import_function_hierarchy(write_lines(c("ID\tA\tA", "P1\tA\tB")), features), "unique names")
fails(import_function_hierarchy(write_lines("only"), features), "tab-separated")
message("Hierarchy import passed")

# Forty samples. Pathway 1 follows species 1, and pathways 2 and 3 are enriched in
# group B. The last sample has no pathways, and the one before has no classified taxa.
set.seed(5)
n <- 40L
ids <- sprintf("S%02d", n:1)
group <- rep(c("A", "B"), each = n / 2L)
metadata <- data.frame(SampleID = ids, Group = group, Age = round(rnorm(n, 50, 8)), row.names = ids)
driver <- rnorm(n)
pathways <- sprintf("PWY-%02d: 5'-phospho %d degradation", 1:20, 1:20)
species <- sprintf("Species_%02d", 1:15)
draw <- function(k) matrix(exp(rnorm(k * n, sd = 0.5)) * rbinom(k * n, 1, 0.9), k)
functions <- draw(20)
functions[1, ] <- exp(2 * driver)
functions[2:3, ] <- functions[2:3, ] * rep(exp(2.5 * (group == "B")), each = 2)
taxa <- draw(15)
taxa[1, ] <- exp(2 * driver + rnorm(n, sd = 0.2))
functions[, n] <- 0
taxa <- 80 * sweep(taxa, 2, colSums(taxa), "/")
taxa[, n - 1L] <- 0
dimnames(functions) <- list(pathways, ids)
paths <- paste0("k__Bacteria|s__", species)
dimnames(taxa) <- list(paths, ids)
number_row <- function(x) paste(format(x, digits = 15, trim = TRUE), collapse = "\t")
metadata_path <- tempfile(fileext = ".tsv")
write.table(metadata, metadata_path, sep = "\t", row.names = FALSE, quote = FALSE)
file <- function(path) list(name = basename(path), datapath = path)
classes <- c(rep("Energy", 8), rep("Signal", 8))
dataset <- load_shotgun_dataset(file(metadata_path),
  tax_file = file(write_lines(c("#mpa_test", paste(c("clade_name", ids), collapse = "\t"),
    paste("UNCLASSIFIED", number_row(100 - colSums(taxa)), sep = "\t"),
    paste(c("k__Bacteria", paths), c(number_row(colSums(taxa)), apply(taxa, 1, number_row)), sep = "\t")))),
  fn_file = file(write_lines(c(paste(c("# Pathway", ids), collapse = "\t"),
    paste(pathways, apply(functions, 1, number_row), sep = "\t")))),
  fn_hierarchy = file(write_lines(c("ID\tClass", sprintf("PWY-%02d\t%s", 1:16, classes)))))
level <- reactiveVal("")
percent <- reactiveVal(FALSE)
prep <- list(selected_ids = function() ids, metadata = function() dataset$metadata, plot_order = function() NULL)
fn <- list(profile = function() dataset$functional, prep = c(prep, list(
  data = function() pathway_data(dataset$functional, dataset$metadata, percent(), level = level()))))
tx <- list(profile = function() dataset$taxa, prep = c(prep, list(
  data = function() shotgun_rank_data(dataset$taxa, "Species", dataset$metadata))))
columns <- function() c("Group", "Age")
used <- ids[-n]
shares <- sweep(functions[, used], 2, colSums(functions[, used]), "/")
fn_clr <- compositional_clr(shares)
in_b <- used[group[-n] == "B"]
grDevices::pdf(NULL)

# Fixed text describes functions, and the 16S and taxonomic views keep theirs.
for (page in list(mod_heatmap_ui("x", TRUE, TRUE), mod_taxa_correlogram_ui("x", TRUE, TRUE))) {
  text <- gsub("(?s)<style.*?</style>|<script.*?</script>|<[^>]*>", " ", htmltools::renderTags(page)$html, perl = TRUE)
  stopifnot(!grepl("\\b[Tt]ax(a|on|onomic)\\b", text), grepl("Max Functions", text))
}
stopifnot(grepl("Max Taxa", htmltools::renderTags(mod_heatmap_ui("x"))$html))

testServer(mod_heatmap_server, args = list(ps_obj = fn, meta_vars = columns, shotgun = TRUE, functional = TRUE), {
  session$setInputs(group_var = "Group", secondary_var = "None", column_view = "group", group_type = "auto",
                    association_mode = "abundance", transform_method = "clr", value_scale = "raw", corr_method = "pearson",
                    prevalence_filter_pct = 10, max_taxa = 10, q_cutoff = 0.05, show_significance_marks = TRUE,
                    base_size = 10, x_label_angle = "0")
  m <- corr_payload()$assoc_mat
  stopifnot(nrow(m) == 10L, all.equal(unname(m[pathways[2], "B"]), mean(fn_clr[2, in_b])),
            grepl("each function", corr_payload()$sig_note),
            grepl("Excluded for zero functional abundance: 1", output$shotgun_info$html))
  session$elapse(500)
  stopifnot(all(significance_q()[pathways[2:3], "B"] < 0.05))
  # Function by sample view keeps the share of the complete table.
  session$setInputs(column_view = "samples", transform_method = "tss", max_taxa = 20)
  stopifnot(identical(dim(corr_payload()$assoc_mat), c(20L, n - 1L)),
            all.equal(corr_payload()$assoc_mat[pathways, used], shares))
  status <- output$heatmap_status
  stopifnot(grepl("Functional level: Pathway", status), grepl("Functions shown: 20", status))
  # The preprocessing units do not matter, and a group level follows immediately.
  percent(TRUE)
  stopifnot(all.equal(corr_payload()$assoc_mat[pathways, used], shares))
  level("Class")
  session$setInputs(max_taxa = 30)
  m <- corr_payload()$assoc_mat
  stopifnot(setequal(rownames(m), c("Energy", "Signal", "Unassigned")), all.equal(unname(colSums(m)), rep(1, n - 1L)),
            grepl("4 without a group", output$shotgun_info$html))
})
level("")
percent(FALSE)
message("Functional heatmap passed")

testServer(mod_taxa_correlogram_server, args = list(ps_obj = fn, shotgun = TRUE, functional = TRUE), {
  session$setInputs(mode = "abundance", group_var = "Group", group_level = "", transform = "clr", method = "pearson",
                    min_prevalence = 10, max_taxa = 20, q_cutoff = 0.05, cluster = TRUE, max_circle_size = 8)
  fit <- displayed_result()
  stopifnot(fit$samples == n - 1L,
            all.equal(fit$correlation[pathways[2], pathways[3]], cor(fn_clr[2, ], fn_clr[3, ])),
            inherits(ggplot2::ggplotGrob(correlogram_base()), "gtable"), grepl("Functional level: Pathway", output$status),
            identical(names(readr::read_tsv(output$download_matrix, show_col_types = FALSE))[1], "Function"))
})
message("Functional correlogram passed")

both <- setdiff(ids, ids[c(n - 1L, n)])
tax_clr <- compositional_clr(taxa[, -(n - 1L)])
testServer(mod_function_taxa_server, args = list(taxa = tx, functions = fn), {
  session$setInputs(group_var = "", group_level = "", rank = "Species", transform = "clr", method = "spearman",
                    min_prevalence = 10, max_functions = 30, max_taxa = 30, q_cutoff = 0.05, cluster = TRUE, marks = TRUE,
                    base_size = 11, mask = FALSE, significant_only = FALSE, x_label_angle = "0")
  x <- result()
  expected <- suppressWarnings(cor.test(fn_clr[1, both], tax_clr[1, both], method = "spearman", exact = FALSE))
  stopifnot(identical(dim(x$r), c(20L, 15L)), ncol(x$taxa) == n - 2L,
            all.equal(x$r[pathways[1], species[1]], unname(expected$estimate)),
            all.equal(x$p[pathways[1], species[1]], expected$p.value),
            all.equal(as.vector(x$q), p.adjust(as.vector(x$p), "BH")),
            which.min(x$q) == match(species[1], colnames(x$q)) * 20L - 20L + match(pathways[1], rownames(x$q)),
            inherits(ggplot2::ggplotGrob(chart()), "gtable"))
  session$setInputs(method = "pearson")
  expected <- cor.test(fn_clr[2, both], tax_clr[3, both])
  stopifnot(all.equal(result()$p[pathways[2], species[3]], expected$p.value))
  # Clicking the strongest cell opens its samples.
  cells <- view()
  best <- cells[which.min(cells$BH_adjusted_P), ]
  session$setInputs(cell = list(x = match(best$Taxon, unique(cells$Taxon)),
                                y = match(best$Function, rev(unique(cells$Function)))))
  stopifnot(pair()$Function == pathways[1], pair()$Taxon == species[1],
            inherits(ggplot2::ggplotGrob(scatter()), "gtable"))
  session$setInputs(significant_only = TRUE)
  table <- readr::read_tsv(output$download_table, show_col_types = FALSE)
  stopifnot(table$Function[1] == pathways[1], nrow(table) < 300L, table$Samples[1] == n - 2L)
  session$setInputs(significant_only = FALSE, group_var = "Group")
  session$setInputs(group_level = "B")
  stopifnot(setequal(colnames(result()$taxa), intersect(both, in_b)), grepl("Group = B", output$status))
  # The CLR reference does not move with the display limits or the group.
  stopifnot(all.equal(result()$functions[pathways[1], ], fn_clr[1, colnames(result()$functions)]))
  session$setInputs(group_level = "", max_functions = 5)
  stopifnot(all.equal(result()$functions[pathways[1], ], fn_clr[1, colnames(result()$functions)]))
  level("Class")
  stopifnot(setequal(rownames(result()$r), c("Energy", "Signal", "Unassigned")), result()$config$level == "Class")
})
level("")
message("Function-taxa correlation passed")

# The level reaches the plots, and the profile total stays the denominator.
level("Class")
grouped <- isolate(fn$prep$data())
plot <- pathway_plot_matrix(grouped, dataset$functional)
model <- functional_model_object(grouped, dataset$functional)
stopifnot(functional_feature_name(plot) == "Class", all.equal(unname(colSums(plot$values)), rep(100, n - 1L)),
          all.equal(plot$values["Energy", used], 100 * colSums(shares[1:8, ])),
          setequal(phyloseq::taxa_names(model), rownames(plot$values)),
          functional_table_name(grouped, dataset$functional) == "Class",
          identical(names(shotgun_abundance_table(grouped))[1], "Class"))

# Sessions keep the hierarchy, and older ones without it still open.
inputs <- list(metadata_file = file("sample/shotgun/metadata.tsv"), tax_file = NULL,
               fn_file = file("sample/shotgun/merged_pathabundance.tsv"), tax_side = NULL, fn_side = NULL,
               fn_hierarchy = file("sample/shotgun/demo_function_hierarchy.tsv"),
               tax_source = "default", fn_source = "default", kind = "modules")
archive <- tempfile(fileext = ".json")
write_shotgun_session(inputs, archive)
stopifnot(identical(read_shotgun_session(archive)$dataset$functional$hierarchy$levels, c("Class", "Process")))
old <- jsonlite::read_json(archive)
old$files$fn_hierarchy <- NULL
jsonlite::write_json(old, archive, auto_unbox = TRUE, null = "null")
stopifnot(is.null(read_shotgun_session(archive)$dataset$functional$hierarchy))
testServer(mod_shotgun_preprocessing_server, args = list(profile = function() dataset, on_back = function() NULL), {
  session$setInputs(group_var = "Group", order_by = "", fn_percent = FALSE, module_type = "", fn_level = "Class")
  stopifnot(nrow(fn_data()$abundance) == 3L)
  session$setInputs(fn_level = "Gone")
  stopifnot(nrow(fn_data()$abundance) == 20L)
})
message("Functional level and sessions passed")
invisible(grDevices::dev.off())
DBI::dbDisconnect(analysis_queue$db)
