options(sass.cache=file.path(tempdir(),"sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR=file.path(tempdir(),"queue"),SIMPLEMICROBIOME_ENABLE_SHOTGUN="true")
suppressWarnings(suppressMessages(source("app.R",encoding="UTF-8")))
page <- htmltools::renderTags(build_ui("shotgun"))$html
stopifnot(grepl("Shotgun Alpha Diversity", page), grepl("Shotgun Beta Diversity", page))

profile <- import_metaphlan("sample/shotgun/merged_abundance_table.tsv", "sample/shotgun/metadata.tsv")
sg <- list(profile = function() profile, prep = list(
  selected_ids = function() profile$metadata$SampleID,
  data = function() shotgun_rank_data(profile, "Genus", profile$metadata)))
columns <- function() c("Group", "Subject", "Visit")
grDevices::pdf(NULL)
testServer(mod_alpha_server, args = list(ps_obj = sg, meta_cols = columns, shotgun = TRUE), {
  session$setInputs(tax_level="Species", group_var="Group", secondary_group_var="none",
    alpha_methods=c("Shannon","Simpson","Observed"),stat_method="wilcox.test",show_p_val=TRUE,
    p_adjust_method="BH", plot_type="boxplot", plot_width=500, plot_height=700,base_size=14)
  a <- alpha_long_reactive()
  stopifnot(nrow(a)==15L, !"S06" %in% a$SampleID, !"Chao1" %in% a$Alpha_Index)
  probs <- c(37,45,13)/95
  stopifnot(abs(a$Value[a$SampleID=="S01" & a$Alpha_Index=="Shannon"] + sum(probs*log(probs))) < 1e-9)
  stopifnot(inherits(ggplot2::ggplotGrob(alpha_plot_reactive()),"gtable"))
  message("Alpha plot and tests passed")
})
testServer(mod_beta_server, args = list(ps_obj=sg,meta_cols=columns,shotgun=TRUE,
    full_metadata=function() profile$metadata,apply_metadata_column=function(...) NULL), {
  do.call(session$setInputs,beta_display_defaults)
  session$setInputs(beta_tax_level="Species", primary_group_var="Group",secondary_group_var="None",
    distance_metric="bray",analysis_method="PCoA",show_permdisp=TRUE,enable_within_subject_pairing=FALSE)
  d <- beta_distance()
  stopifnot(attr(d,"Size")==5, all(is.finite(d)), !"S06" %in% attr(d,"Labels"))
  stopifnot(abs(as.matrix(d)[1,2] - sum(abs(c(37,45,13)/95-c(33,47,20)/100))/2)<1e-8)
  message("Bray passed")
  stopifnot(is.finite(permanova_reactive()$Pval),!is.null(permdisp_test()))
  message("PERMANOVA and PERMDISP passed")
  stopifnot(inherits(ggplot2::ggplotGrob(pcoa_plot_reactive()),"gtable"))
  message("PCoA passed")
  session$setInputs(distance_metric="jsd")
  stopifnot(all(is.finite(beta_distance())))
  session$setInputs(analysis_method="NMDS")
  stopifnot(inherits(ggplot2::ggplotGrob(nmds_plot_reactive()), "gtable"))
  session$setInputs(analysis_method="PCoA")
  session$setInputs(distance_metric="jaccard",beta_tax_level="SGB")
  stopifnot(abs(as.matrix(beta_distance())[1,5] - .25)<1e-8)
  message("JSD and Jaccard passed")
  session$setInputs(beta_tax_level="Species")
  stopifnot(all(beta_distance() == 0),
            inherits(tryCatch(pcoa_ordination_reactive(), error = identity), "shiny.silent.error"))
  session$setInputs(distance_metric="bray",beta_tax_level="Genus")
  stopifnot(inherits(ggplot2::ggplotGrob(pcoa_plot_reactive()),"gtable"))
})
invisible(grDevices::dev.off())
message("Shotgun diversity checks passed")
