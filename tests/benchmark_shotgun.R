# Run from the project root with Rscript --vanilla.
for (p in list.files("modules/shotgun", "[.]R$", full.names = TRUE)) source(p, encoding = "UTF-8")
set.seed(83)
ids <- sprintf("S%03d", 1:160)
meta <- data.frame(SampleID = ids, row.names = ids)
vals <- matrix(round(runif(3200000), 6), ncol = length(ids))
tab <- data.frame("# Pathway" = paste0("P", seq_len(nrow(vals))), vals, check.names = FALSE)
names(tab)[-1] <- ids
path <- tempfile(fileext = ".tsv")
readr::write_tsv(tab, path)
rm(tab)
measure <- function(reader) {
  baseline <- gc(reset = TRUE)[2, 2]
  elapsed <- system.time(out <- reader(path, meta))["elapsed"]
  peak <- gc()[2, 6] - baseline
  stopifnot(identical(colnames(out$pathways), ids), isTRUE(all.equal(unname(out$pathways), vals)))
  preview <- shotgun_abundance_table(list(kind = "pathway", abundance = out$pathways), preview = TRUE)
  stopifnot(identical(dim(preview), c(10L, 9L)), identical(names(preview)[-1], ids[1:8]),
            isTRUE(all.equal(unname(as.matrix(preview[-1])), vals[1:10, 1:8])))
  cat(sprintf("20000 x 160, %.2f seconds, %.1f MiB additional R vector heap at peak\n", elapsed, peak))
}
measure(import_humann)
