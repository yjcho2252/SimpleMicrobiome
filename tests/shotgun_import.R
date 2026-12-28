# Run from the project root with Rscript --vanilla tests/shotgun_import.R
source("modules/shotgun/shotgun_metadata.R", encoding = "UTF-8")
source("modules/shotgun/import_metaphlan.R", encoding = "UTF-8")

example <- import_metaphlan("sample/shotgun/merged_abundance_table.tsv", "sample/shotgun/metadata.tsv")
stopifnot(
  identical(example$unit, "percent"), identical(example$database_version, "toy_SimpleMicrobiome"),
  identical(names(example$abundance), unname(metaphlan_ranks)),
  nrow(example$abundance$Species) == 3L, nrow(example$abundance$SGB) == 4L,
  identical(example$metadata$SampleID, names(example$unclassified)),
  example$unclassified["S06"] == 100, example$abundance$Species[1, "S01"] == 37,
  all(vapply(example$abundance, function(x) all(colSums(x) + example$unclassified == 100), logical(1)))
)

fixture <- function(lines) {
  path <- tempfile(fileext = ".tsv")
  writeLines(lines, path)
  path
}

metadata <- read_shotgun_metadata(fixture(c(
  "SampleID\tSubject\tGroup\tVisit\tWeight\tCode",
  "a\t001\tT\t0\t0.5\t1.0",
  "b\t1\tF\t4\t1.5\t1"
)))
stopifnot(identical(metadata$Subject, c("001", "1")), identical(metadata$Group, c("T", "F")),
          identical(metadata$Visit, c(0L, 4L)), identical(metadata$Weight, c(0.5, 1.5)),
          identical(metadata$Code, c("1.0", "1")))

expect_error <- function(expr, message) {
  result <- tryCatch(expr, error = identity)
  stopifnot(inherits(result, "error"), grepl(message, conditionMessage(result), fixed = TRUE))
}

# Preserve identifiers, same names under different parents and partially reported ranks.
header <- "clade_name\t001\tS-2"
raw <- fixture(c("#mpa_test", "# extra note", header,
                 "k__Bacteria|p__A|g__X\t25.000002\t80",
                 "k__Bacteria|p__B|g__X\t75\t10"))
meta <- fixture(c("SampleID,Site", "S-2,B", "001,A"))
profile <- import_metaphlan(raw, meta)
stopifnot(identical(profile$metadata$SampleID, c("001", "S-2")),
          identical(profile$metadata$Site, c("A", "B")), is.null(profile$unclassified),
          identical(names(profile$abundance), "Genus"), nrow(profile$abundance$Genus) == 2L,
          profile$abundance$Genus[2, "S-2"] == 10, all(profile$taxonomy$Genus == "X"))
single <- read_metaphlan_profile(fixture(c("#clade_name\t001", "s__Example\t100")))
stopifnot(is.na(single$database_version), identical(dim(single$abundance$Species), c(1L, 1L)))
stopifnot(all(read_shotgun_metadata(fixture(c("SampleID", "001", "S-2")))$Group == "All"))

expect_error(import_metaphlan(raw, fixture(c("SampleID", "001", "S-3"))), "Missing from metadata: S-2")
expect_error(import_metaphlan(raw, fixture(c("SampleID", "001", "S-2", "X"))), "Missing from profile: X")
expect_error(import_metaphlan(raw, fixture(c("SampleID", "001", "001"))), "duplicate")
expect_error(import_metaphlan(raw, fixture(c("Subject", "001", "S-2"))), "SampleID")
expect_error(read_metaphlan_profile(fixture(c("#clade_name\tNCBI_tax_id\trelative_abundance",
                                             "k__Bacteria\t2\t100"))), "merge_metaphlan_tables.py")
expect_error(read_metaphlan_profile(fixture("clade_name\tS1\tS1")), "duplicate")
expect_error(read_metaphlan_profile(fixture(c(header, "g__X\t1\t2", "g__X\t1\t2"))), "duplicate")
expect_error(read_metaphlan_profile(fixture(c(header, "k__A|g__X|p__B\t1\t2"))), "Invalid")
expect_error(read_metaphlan_profile(fixture(c(header, "g__X\t1\t2", "UNCLASSIFIED\t100\t0"))), "exceed")
expect_error(read_metaphlan_profile(fixture(c(header, "g__X\t1\tbad"))), "nonnumeric")
expect_error(read_metaphlan_profile(fixture(c(header, "g__X\t1\t-1"))), "percentages")
expect_error(read_metaphlan_profile(fixture(c(header, "g__X\t1\tNA"))), "percentages")
message("MetaPhlAn import tests passed.")
