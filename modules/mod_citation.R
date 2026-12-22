## UI
simplemicrobiome_citation_ui <- function() {
  tagList(
    h4(icon("book"), "Cite SimpleMicrobiome"),
    p("If you use SimpleMicrobiome in your research, please cite the following article."),
    p(
      paste0(
        "Na, S.-I., Kim, J., Kim, S.-Y., Park, J., & Cho, Y.-J. (2026). ",
        "SimpleMicrobiome: An integrated web-based platform for streamlined ",
        "microbiome data analysis and visualization. "
      ),
      tags$em("Journal of Microbiology, 64"),
      "(9), e2606011.",
      tags$a(
        "View article (doi:10.71150/jm.2606011)",
        href = "https://www.jmicrobiol.or.kr/journal/view.php?number=3102",
        target = "_blank",
        rel = "noopener noreferrer"
      )
    )
  )
}

citation_package_versions <- function() {
  packages <- list(
    "Data Loading / Preprocessing" = c("phyloseq", "readr", "readxl", "vegan", "decontam", "microDecon"),
    "Metadata Editor" = "phyloseq",
    "Taxa Bar Plot" = c("phyloseq", "vegan", "plotly"),
    "Taxa Bubble Plot" = c("phyloseq", "plotly"),
    "Taxonomic Tree" = c("phyloseq", "ape", "ggtree", "ggtreeExtra", "ggiraph"),
    "Taxa Comparison" = c("phyloseq", "ggpubr", "ggpattern", "stats"),
    "Alpha Diversity" = c("phyloseq", "vegan", "ggpubr", "stats"),
    "Beta Diversity" = c("phyloseq", "vegan", "cluster", "permute"),
    "ANCOM-BC2" = c("ANCOMBC", "phyloseq"),
    "MaAsLin2" = c("Maaslin2", "phyloseq"),
    "MaAsLin3" = c("maaslin3", "phyloseq"),
    "Random Forest" = c("randomForest", "shapr", "ComplexHeatmap", "phyloseq"),
    "SPIEC-EASI" = c("SpiecEasi", "NetCoMi", "igraph", "phyloseq"),
    "SparCC" = c("NetCoMi", "igraph", "phyloseq"),
    "Association Heatmap" = c("ComplexHeatmap", "circlize", "phyloseq", "stats"),
    "Taxa Correlogram" = c("phyloseq", "stats", "ggplot2"),
    "Constrained Ordination (dbRDA / CCA)" = c("vegan", "phyloseq"),
    "Core & Indicator Taxa" = c("indicspecies", "permute", "ComplexHeatmap", "phyloseq"),
    "General Visualization / Reporting" = c("shiny", "ggplot2", "ggrepel", "DT")
  )
  rows <- utils::stack(packages)
  versions <- vapply(unique(rows$values), function(pkg) {
    tryCatch({
      version <- if (isNamespaceLoaded(pkg)) getNamespaceVersion(pkg) else utils::packageVersion(pkg)
      as.character(version)
    }, error = function(e) "Unavailable")
  }, character(1))
  data.frame(Module = as.character(rows$ind), Package = rows$values,
             Version = unname(versions[rows$values]))
}

mod_citation_ui <- function(id) {
  ns <- NS(id)
  tagList(
    fluidPage(
      simplemicrobiome_citation_ui(),
      p(
        "For each analysis module you used, see ",
        strong("Method References"),
        " below and cite the relevant references."
      ),
      hr(),
      h4("Software Versions"),
      textOutput(ns("runtime")),
      p("Versions reflect the current R environment. Each module lists key packages, including optional tools. ",
        "The list does not track which tools you used."),
      tags$details(
        tags$summary("Package Versions by Module"),
        div(class = "table-responsive", style = "max-height: 420px;",
            tableOutput(ns("versions")))
      ),
      br(),
      downloadButton(ns("session_info"), "Download Session Info (.txt)"),
      hr(),
      h4("Method References"),
      p("References are grouped by module (APA style)."),
      tags$style(HTML("
        .citation-section-title {
          margin-top: 16px;
          margin-bottom: 6px;
          font-weight: 700;
        }
        .citation-list {
          margin-top: 4px;
          padding-left: 1.25rem;
        }
        .citation-list li {
          margin-bottom: 10px;
          line-height: 1.45;
        }
      ")),
      uiOutput(ns("citation_list"))
    )
  )
}

## Server
mod_citation_server <- function(id, app_version) {
  moduleServer(id, function(input, output, session) {
    runtime <- paste("SimpleMicrobiome", app_version, "|", R.version.string)
    versions <- reactive(citation_package_versions())
    output$runtime <- renderText(runtime)
    output$versions <- renderTable(versions(), striped = TRUE, spacing = "xs")
    output$session_info <- downloadHandler(
      filename = function() paste0("SimpleMicrobiome-session-", Sys.Date(), ".txt"),
      contentType = "text/plain",
      content = function(file) {
        table <- utils::capture.output(utils::write.table(
          versions(), sep = "\t", row.names = FALSE, quote = FALSE
        ))
        writeLines(c(runtime, format(Sys.time(), tz = "UTC", usetz = TRUE), "",
                     "Key packages by module (includes optional tools, no usage tracking)",
                     table, "", "R session at download time",
                     utils::capture.output(utils::sessionInfo())), file)
      }
    )

    citations_by_module <- list(
      "Data Loading / Preprocessing" = c(
        "McMurdie, P. J., & Holmes, S. (2013). phyloseq: An R package for reproducible interactive analysis and graphics of microbiome census data. PLOS ONE, 8(4), e61217. https://doi.org/10.1371/journal.pone.0061217",
        "Davis, N. M., Proctor, D. M., Holmes, S. P., Relman, D. A., & Callahan, B. J. (2018). Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data. Microbiome, 6, Article 226. https://doi.org/10.1186/s40168-018-0605-2",
        "Hülpüsch, C., Rauer, L., Nussbaumer, T., Schwierzeck, V., Bhattacharyya, M., Erhart, V., Traidl-Hoffmann, C., Reiger, M., & Neumann, A. U. (2023). Benchmarking MicrobIEM – a user-friendly tool for decontamination of microbiome sequencing data. BMC Biology, 21, Article 269. https://doi.org/10.1186/s12915-023-01737-5",
        "McKnight, D. T., Huerlimann, R., Bower, D. S., Schwarzkopf, L., Alford, R. A., & Zenger, K. R. (2019). microDecon: A highly accurate read-subtraction tool for the post-sequencing removal of contamination in metabarcoding studies. Environmental DNA, 1(1), 14-25. https://doi.org/10.1002/edn3.11"
      ),
      "Taxa Bar Plot" = c(
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org"
      ),
      "Taxa Comparison" = c(
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org"
      ),
      "Alpha Diversity" = c(
        "Oksanen, J., Simpson, G. L., Blanchet, F. G., Kindt, R., Legendre, P., Minchin, P. R., O'Hara, R. B., Solymos, P., Stevens, M. H. H., Szoecs, E., & Wagner, H. (2024). vegan: Community Ecology Package (R package). https://CRAN.R-project.org/package=vegan",
        "Maechler, M., Rousseeuw, P., Struyf, A., Hubert, M., & Hornik, K. (2025). cluster: Cluster Analysis Basics and Extensions (R package). https://CRAN.R-project.org/package=cluster"
      ),
      "Beta Diversity" = c(
        "Clarke, K. R., & Ainsworth, M. (1993). A method of linking multivariate community structure to environmental variables. Marine Ecology Progress Series, 92, 205-219. https://doi.org/10.3354/meps092205",
        "Clarke, K. R., Somerfield, P. J., & Gorley, R. N. (2008). Testing of null hypotheses in exploratory community analyses: Similarity profiles and biota-environment linkage. Journal of Experimental Marine Biology and Ecology, 366(1-2), 56-69. https://doi.org/10.1016/j.jembe.2008.07.009",
        "Oksanen, J., Simpson, G. L., Blanchet, F. G., Kindt, R., Legendre, P., Minchin, P. R., O'Hara, R. B., Solymos, P., Stevens, M. H. H., Szoecs, E., & Wagner, H. (2024). vegan: Community Ecology Package (R package). https://CRAN.R-project.org/package=vegan",
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org",
        "McMurdie, P. J., & Holmes, S. (2013). phyloseq: An R package for reproducible interactive analysis and graphics of microbiome census data. PLOS ONE, 8(4), e61217. https://doi.org/10.1371/journal.pone.0061217"
      ),
      "ANCOM-BC2" = c(
        "Lin, H., & Peddada, S. D. (2020). Analysis of compositions of microbiomes with bias correction. Nature Communications, 11, Article 3514. https://doi.org/10.1038/s41467-020-17041-7"
      ),
      "MaAsLin2" = c(
        "Mallick, H., Rahnavard, A., McIver, L. J., Ma, S., Zhang, Y., Tickle, T. L., Weingart, G., Ren, B., Schwager, E. H., Thompson, K. N., Lu, Y., Waldron, L., Huttenhower, C., et al. (2021). Multivariable association discovery in population-scale meta-omics studies. PLOS Computational Biology, 17(11), e1009442. https://doi.org/10.1371/journal.pcbi.1009442"
      ),
      "MaAsLin3" = c(
        "Nickols, W. A., Kuntz, T., Shen, J., et al. (2026). MaAsLin 3: Refining and extending generalized multivariable linear models for meta-omic association discovery. Nature Methods, 23, 554–564. https://doi.org/10.1038/s41592-025-02923-9"
      ),
      "Random Forest" = c(
        "Breiman, L. (2001). Random forests. Machine Learning, 45(1), 5-32. https://doi.org/10.1023/A:1010933404324",
        "Liaw, A., & Wiener, M. (2002). randomForest: Breiman and Cutler's random forests for classification and regression (R package). https://CRAN.R-project.org/package=randomForest",
        "Moe, Y. M., Jullum, M., & Loland, A. (2021). Explaining predictive models with dependent features using Shapley values and conditional inference. Artificial Intelligence, 298, 103502. https://doi.org/10.1016/j.artint.2021.103502",
        "Moe, Y. M., Jullum, M., & Loland, A. (2024). shapr: Explaining machine learning models with dependence-aware Shapley values (R package). https://CRAN.R-project.org/package=shapr",
        "Gu, Z., Eils, R., & Schlesner, M. (2016). Complex heatmaps reveal patterns and correlations in multidimensional genomic data. Bioinformatics, 32(18), 2847-2849. https://doi.org/10.1093/bioinformatics/btw313"
      ),
      "SPIEC-EASI" = c(
        "Kurtz, Z. D., Muller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M. J., & Bonneau, R. A. (2015). Sparse and compositionally robust inference of microbial ecological networks. PLOS Computational Biology, 11(5), e1004226. https://doi.org/10.1371/journal.pcbi.1004226",
        "Peschel, S., Muller, C. L., von Mutius, E., Boulesteix, A.-L., Depner, M., & NetCoMi Development Team. (2021). NetCoMi: Network construction and comparison for microbiome data in R. Briefings in Bioinformatics, 22(4), bbaa290. https://doi.org/10.1093/bib/bbaa290"
      ),
      "SparCC" = c(
        "Friedman, J., & Alm, E. J. (2012). Inferring correlation networks from genomic survey data. PLOS Computational Biology, 8(9), e1002687. https://doi.org/10.1371/journal.pcbi.1002687",
        "Peschel, S., Muller, C. L., von Mutius, E., Boulesteix, A.-L., Depner, M., & NetCoMi Development Team. (2021). NetCoMi: Network construction and comparison for microbiome data in R. Briefings in Bioinformatics, 22(4), bbaa290. https://doi.org/10.1093/bib/bbaa290"
      ),
      "Association Heatmap" = c(
        "Aitchison, J. (1982). The statistical analysis of compositional data. Journal of the Royal Statistical Society: Series B (Methodological), 44(2), 139-177. https://doi.org/10.1111/j.2517-6161.1982.tb01195.x",
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org"
      ),
      "Constrained Ordination (dbRDA / CCA)" = c(
        "Legendre, P., & Anderson, M. J. (1999). Distance-based redundancy analysis: Testing multispecies responses in multifactorial ecological experiments. Ecological Monographs, 69(1), 1-24. https://doi.org/10.1890/0012-9615(1999)069[0001:DBRATM]2.0.CO;2",
        "Oksanen, J., Simpson, G. L., Blanchet, F. G., Kindt, R., Legendre, P., Minchin, P. R., O'Hara, R. B., Solymos, P., Stevens, M. H. H., Szoecs, E., & Wagner, H. (2024). vegan: Community Ecology Package (R package). https://CRAN.R-project.org/package=vegan",
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org"
      ),
      "Core & Indicator Taxa" = c(
        "Dufrêne, M., & Legendre, P. (1997). Species assemblages and indicator species: The need for a flexible asymmetrical approach. Ecological Monographs, 67(3), 345-366. https://doi.org/10.1890/0012-9615(1997)067%5B0345%3ASAAIST%5D2.0.CO%3B2",
        "De Cáceres, M., Legendre, P., & Moretti, M. (2010). Improving indicator species analysis by combining groups of sites. Oikos, 119(10), 1674-1684. https://doi.org/10.1111/j.1600-0706.2010.18334.x"
      ),
      "General Visualization / Reporting" = c(
        "Wickham, H. (2016). ggplot2: Elegant graphics for data analysis. Springer. https://ggplot2.tidyverse.org"
      )
    )

    citation_guides <- c(
      "Data Loading / Preprocessing" = "Data loading and preprocessing [1] · decontam (Prevalence) [2] · MicrobIEM (Ratio) [3] · microDecon (Read Subtraction) [4]",
      "Taxa Bar Plot" = "Bar plots [1]",
      "Taxa Comparison" = "Comparison plots [1]",
      "Alpha Diversity" = "Diversity metrics [1] · Clustering [2]",
      "Beta Diversity" = "PCoA [5] · NMDS [3] · BIOENV [1] · Global BEST [1, 2] · EnvFit [3] · Visualization [4]",
      "ANCOM-BC2" = "ANCOM-BC2 differential abundance analysis [1]",
      "MaAsLin2" = "MaAsLin2 association analysis [1]",
      "MaAsLin3" = "MaAsLin3 association analysis [1]",
      "Random Forest" = "Random Forest [1, 2] · SHAP [3, 4] · Heatmaps [5]",
      "SPIEC-EASI" = "SPIEC-EASI network inference [1] · NetCoMi [2]",
      "SparCC" = "SparCC correlation inference [1] · NetCoMi [2]",
      "Association Heatmap" = "Compositional data analysis [1] · Heatmap visualization [2]",
      "Constrained Ordination (dbRDA / CCA)" = "dbRDA [1, 2] · CCA [2] · Visualization [3]",
      "Core & Indicator Taxa" = "Indicator taxa analysis [1, 2]",
      "General Visualization / Reporting" = "Plotting [1]"
    )

    output$citation_list <- renderUI({
      tags$div(
        lapply(names(citations_by_module), function(module_name) {
          tags$div(
            tags$div(module_name, class = "citation-section-title"),
            tags$p(citation_guides[[module_name]]),
            tags$ol(
              class = "citation-list",
              lapply(citations_by_module[[module_name]], tags$li)
            )
          )
        })
      )
    })
  })
}
