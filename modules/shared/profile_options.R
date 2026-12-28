# Visible functional titles changed in Phase 7. Preserve tab values used by
# navigation, lazy computation and plot legends independently of the titles.
profile_plot_spec <- function(plot, shotgun = FALSE, functional = FALSE) {
  suffix <- switch(plot, bar = "Bar Plot", bubble = "Bubble Plot", compare = "Comparison",
                   stop("Unknown profile plot.", call. = FALSE))
  if (functional) {
    return(list(title = paste("Functional", suffix), tab = paste("Pathway", suffix)))
  }
  title <- paste(if (shotgun) "Shotgun Taxa" else "Taxa", suffix)
  list(title = title, tab = title)
}

# The association modules describe either taxa or functions. Apply this to fixed
# interface text only, never to variable names or feature labels from the data.
functional_words <- function(x) {
  if (!is.null(names(x))) {
    names(x) <- functional_words(names(x))
    return(x)
  }
  words <- c(Taxonomic = "Functional", taxonomic = "functional", Taxa = "Functions", taxa = "functions",
             Taxon = "Function", taxon = "function")
  for (word in names(words)) x <- gsub(paste0("\\b", word, "\\b"), words[[word]], x)
  x
}

# Keep existing module IDs and return the comparison API used by 16S previews.
profile_plot_servers <- function(mode, data, meta_cols, active_tab, plot_order) {
  ids <- switch(mode,
    amplicon = c("mod_barplot", "mod_taxa_summary", "mod_taxa_comparison"),
    taxonomic = c("sg_bar", "sg_bubble", "sg_compare"),
    functional = c("fn_bar", "fn_bubble", "fn_compare"),
    stop("Unknown profile mode.", call. = FALSE))
  shotgun <- mode != "amplicon"
  functional <- mode == "functional"
  is_active <- function(plot) {
    tab <- profile_plot_spec(plot, shotgun, functional)$tab
    reactive(identical(active_tab(), tab))
  }
  mod_barplot_server(ids[1], data, meta_cols, plot_order, active = is_active("bar"),
                     shotgun = shotgun, functional = functional)
  mod_taxa_summary_server(ids[2], data, plot_order, active = is_active("bubble"),
                          shotgun = shotgun, functional = functional)
  mod_taxa_comparison_server(ids[3], data, meta_cols, active_tab, plot_order,
                             shotgun = shotgun, functional = functional)
}

# Both the input choices and the server use the same supported methods.
profile_diversity_methods <- function(shotgun = FALSE) {
  list(
    alpha = c("Observed" = "Observed", if (!shotgun) c("Chao1" = "Chao1"),
              "Shannon" = "Shannon", "Simpson (1-D)" = "Simpson"),
    beta = c("Bray-Curtis" = "bray", "Jaccard" = "jaccard", "Jensen-Shannon" = "jsd",
             "Aitchison" = "aitchison")
  )
}
