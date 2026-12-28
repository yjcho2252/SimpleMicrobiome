# Run from the project root with Rscript --vanilla tests/functional_maaslin3.R.
options(sass.cache = file.path(tempdir(), "sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR = file.path(tempdir(), "queue"), SIMPLEMICROBIOME_ENABLE_SHOTGUN = "true")
suppressWarnings(suppressMessages(source("app.R", encoding = "UTF-8")))

# Forty samples, 30 pathways. The first three are enriched in group B, where the
# unmapped total is also higher. The last sample has no community pathways.
set.seed(2)
n <- 40L
ids <- sprintf("S%02d", seq_len(n))
group <- rep(c("A", "B"), each = n / 2L)
pathways <- sprintf("PWY-%02d: 5'-phospho (test, %d) degradation & use", 1:30, 1:30)
values <- vapply(seq_len(n), function(i) {
  1000 * exp(rnorm(30, sd = 0.7) + 2.5 * (1:30 <= 3) * (group[i] == "B")) * rbinom(30, 1, 0.85)
}, numeric(30))
values[, n] <- 0
dimnames(values) <- list(pathways, ids)
special <- rbind(UNMAPPED = ifelse(group == "B", 9e5, 1e4), UNINTEGRATED = 5e4)
strata <- values[1:2, ]
rownames(strata) <- paste0(pathways[1:2], "|g__Example.s__Example_A")
table <- rbind(special, values, strata)
profile_path <- tempfile(fileext = ".tsv")
writeLines(c(paste(c("# Pathway", paste0(ids, "_Abundance")), collapse = "\t"),
             paste(rownames(table), apply(format(table, digits = 15, trim = TRUE), 1, paste, collapse = "\t"), sep = "\t")),
           profile_path)
metadata_path <- tempfile(fileext = ".tsv")
write.table(data.frame(SampleID = ids, Group = group), metadata_path, sep = "\t", row.names = FALSE, quote = FALSE)
profile <- import_humann(profile_path, metadata_path)

percent <- reactiveVal(FALSE)
source_data <- list(profile = function() profile, prep = list(
  selected_ids = function() ids, metadata = function() profile$metadata,
  data = function() pathway_data(profile, profile$metadata, percent())))

page <- htmltools::renderTags(mod_maaslin3_ui("x", shotgun = TRUE, functional = TRUE))$html
numbers <- as.integer(regmatches(page, gregexpr("(?<=>)[0-9]+(?=\\. [A-Z])", page, perl = TRUE))[[1L]])
stopifnot(!grepl("Taxonomic Level", page), !grepl("Read Depth", page), identical(numbers, c(1L, 4:14)))

grDevices::pdf(NULL)
testServer(mod_maaslin3_server, args = list(ps_obj = source_data, shotgun = TRUE, functional = TRUE), {
  session$setInputs(primary = "Group", comparison_groups = c("A", "B"), reference = "A",
                    metric = "q", prevalence = 10, zero_threshold = 0, q = 0.1, correction = "BH",
                    median_abundance = TRUE, median_prevalence = FALSE, augment = TRUE,
                    summary_width = 1000, summary_height = 1000, summary_font = 10, volcano_primary_only = TRUE,
                    view = "Abundance", test = "Individual", primary_only = TRUE, significant = FALSE)
  shares <- as(phyloseq::otu_table(settings()$ps), "matrix")
  # Special and stratified rows enter neither the features nor the denominator.
  stopifnot(setequal(rownames(shares), pathways), all.equal(unname(colSums(shares)), c(rep(1, n - 1L), 0)),
            model()$excluded == 1L, model()$formula == "~ Group",
            grepl("Excluded for zero functional abundance: 1", output$shotgun_info$html))

  session$setInputs(run = 1)
  session$flushReact()
  if (is.null(result())) stop(status())
  run <- current()
  expected <- log2(values[1, 21] / sum(values[, 21]))
  stopifnot(all.equal(run$transformed["S21", pathways[1]], expected, tolerance = 1e-5))
  tab <- run$table
  hits <- tab$feature[tab$metadata == "Group" & tolower(tab$model) == "abundance" &
                        tab$qval_individual <= 0.1 & tab$coef > 0]
  stopifnot(all(pathways[1:3] %in% hits), inherits(ggplot2::ggplotGrob(volcano_plot()), "gtable"),
            length(summary_png()) > 0L,
            grepl("Functional table: Pathway", output$status, fixed = TRUE),
            grepl("Functions after model filtering: 30", output$status, fixed = TRUE),
            startsWith(basename(output$tsv), "functional-maaslin3"))
  session$setInputs(results_rows_selected = 1L)
  stopifnot(selected_association()$feature %in% pathways, nrow(selected_association()$data) == n - 1L)

  # Preview units do not affect the analysis or outdate its results.
  percent(TRUE)
  session$flushReact()
  stopifnot(identical(run$settings, settings()))
})
invisible(grDevices::dev.off())

# The module type defines both the tested modules and the denominator.
meteor <- import_meteor_function("sample/shotgun/demo_modules.tsv", "sample/shotgun/metadata.tsv",
                                 definition_path = "sample/shotgun/demo_modules_definition.tsv")
type <- meteor$types[1]
data <- pathway_data(meteor, meteor$metadata, percent = FALSE, module_type = type)
ps <- functional_model_object(data, meteor)
sums <- phyloseq::sample_sums(ps)
stopifnot(phyloseq::ntaxa(ps) == sum(meteor$types == type), all(abs(sums[sums > 0] - 1) < 1e-9),
          all(phyloseq::taxa_names(ps) %in% meteor$display),
          identical(functional_table_name(data, meteor), sprintf("modules (%s)", type)))
DBI::dbDisconnect(analysis_queue$db)
message("Functional MaAsLin3 checks passed")
