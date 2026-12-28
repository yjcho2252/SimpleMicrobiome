## UI
mod_top_ui <- function(id, shotgun = FALSE) {
  ns <- NS(id)
  converter_url <- Sys.getenv("CONVERTER_APP_URL", "https://simplemicrobiome.mglab.org/convert/ui")

  recent_count <- 5L
  version_history <- c(
    "261227: v1.4.3 - Added MaAsLin2 forest plots and updated ANCOM-BC2 forest plots. Both show approximate 95% confidence intervals. Streamlined app startup.",
    "261223: v1.4.2 - Clarified paired tests in Alpha Diversity and Taxa Comparison. Added package versions and a session info download to Citation.",
    "261216: v1.4.1 - Added sample-wise dissimilarity plots in Beta Diversity. Reorder metadata columns, choose sample labels and see why statistical tests are unavailable.",
    "261213: v1.4.0 - Added Taxonomic Tree to explore abundance and highlight significant taxa across lineages. Added metadata editing and expanded differential abundance settings.",
    "261212: v1.3.8 - Added reusable Beta Diversity cluster assignments and clearer Global BEST results. Refined plot and analysis controls, and labeled method references by feature.",
    "261211: v1.3.7 - Added sample clustering and group color bars to Taxa Bar Plot. Improved startup and plot refresh messages, standardized plot widths, and refined UpSet plots.",
    "261210: v1.3.6 - Added contaminant screening, sample read-count plots, and a mock example with negative controls. Standardized module guides.",
    "261209: v1.3.5 - Added browser session storage, refined plot sizing, and expanded Alpha Diversity and taxa exports.",
    "261208: v1.3.4 - Standardized plot legends, added scientific notation for p-values, and clarified significance in Taxa Comparison and heatmap previews.",
    "261206: v1.3.3 - Added prevalence filtering to Taxa Comparison, aligned heatmap previews, and refined plot loading and resizing.",
    "261206: v1.3.2 - Added Taxa Comparison previews to Association Heatmap and refined plot labels and loading messages.",
    "261205: v1.3.1 - Clarified analysis queue status and improved plot loading and Taxa Comparison responsiveness.",
    "261201: v1.3.0 - Added a shared background analysis queue with live job status and wait estimates.",
    "261129: v1.2.4 - Expanded Association Heatmap, added pairwise PERMDISP and marginal density plots, and improved differential-abundance summaries.",
    "261129: v1.2.3 - Added Pairwise PERMANOVA, improved taxa plot and heatmap performance, and updated method references.",
    "261128: v1.2.2 - Added an optional read cap and Core Taxa abundance summaries, and refined analysis controls and guides.",
    "261127: v1.2.1 - Refined analysis controls, plot exports, and result panels, and updated the user guide.",
    "261126: v1.2.0 - Added Taxa Bubble Plot, Taxa Correlogram, and Upset Plot, with consistent plot settings and result panels.",
    "261126: v1.1.6 - Added subgroup heatmap panels and within-subject ordination lines, with clearer plot controls and legends.",
    "261124: v1.1.5 - Improved ordination overlays, EnvFit taxa results, differential-abundance workflows, and UI consistency.",
    "261123: v1.1.4 - Reorganized diversity analyses, expanded constrained ordination, and standardized PNG exports.",
    "261123: v1.1.3 - Shared plot ordering and improved association heatmap styling.",
    "261122: v1.1.2 - Expanded beta diversity tests, module-specific rarefaction, and clearer plots.",
    "261122: v1.1.1 - Automatic rarefaction, interactive Taxa Barplot, and new differential abundance plots.",
    "261121: v1.1 - MaAsLin3 added, with continuous predictors and expanded result visualizations in MaAsLin2.",
    "261120: v1.0 - Publication citation and optional read subsampling in Preprocessing.",
    "260731: v0.4.6 - More reliable Docker dependency restoration with renv caching and retry support.",
    "260728: v0.4.5 - Reproducible R 4.5.1 setup, dataset-aware taxonomic ranks, and run-consistent analysis outputs.",
    "260708: v0.4.4 - Beta diversity NMDS run details and Docker-based local usage documentation.",
    "260630: v0.4.3 - ANCOM-BC2/SparCC fixes, favicon fix, and manual documentation updates.",
    "260629: v0.4.2 - R 4.5 installer updates, selectable example datasets, and Random Forest report text fixes.",
    "260619: v0.4.1 - ANCOM-BC2 install compatibility and UI order updates.",
    "260608: v0.4.0 - PNG export bug fixes.",
    "260506: v0.3.0 - DA/Network/Association modules updated with new features and bug fixes.",
    "260310: v0.2.0 - Preprocessing functionality improved.",
    "251210: v0.1.0 - First version released."
  )

  tagList(
    tags$style(HTML(
      paste0(
        "#", ns("top_wrap"), " .top-hero {",
        "  background: linear-gradient(135deg, #f1f6fd 0%, #e5eefb 100%);",
        "  border: 1px solid #c8d8ef;",
        "  border-radius: 16px;",
        "  padding: 22px 24px;",
        "  margin-bottom: 16px;",
        "  max-width: 920px;",
        "  margin-left: 0;",
        "  margin-right: 0;",
        "  box-shadow: 0 4px 14px rgba(20, 56, 99, 0.08);",
        "}",
        "#", ns("top_wrap"), " .top-title {",
        "  display: inline-flex;",
        "  align-items: center;",
        "  gap: 12px;",
        "  margin-bottom: 14px;",
        "}",
        "#", ns("top_wrap"), " .top-title img {",
        "  height: 44px;",
        "  width: 44px;",
        "  display: block;",
        "}",
        "#", ns("top_wrap"), " .top-title-name {",
        "  letter-spacing: 0.01em;",
        "  line-height: 1;",
        "}",
        "#", ns("top_wrap"), " .top-subtitle {",
        "  margin-bottom: 6px;",
        "}",
        "#", ns("top_wrap"), " .top-grid { margin: 0 -6px; }",
        "#", ns("top_wrap"), " .top-col { padding: 0 6px; }",
        "#", ns("top_wrap"), " .top-card {",
        "  border: 1px solid #d0ddef;",
        "  border-radius: 14px;",
        "  background: #ffffff;",
        "  padding: 14px 16px 12px 16px;",
        "  margin-bottom: 12px;",
        "  box-shadow: 0 2px 8px rgba(20, 56, 99, 0.05);",
        "}",
        "#", ns("top_wrap"), " .top-card-readable {",
        "  max-width: 920px;",
        "  margin-left: 0;",
        "  margin-right: 0;",
        "}",
        "#", ns("top_wrap"), " .top-card h4 {",
        "  margin-top: 0;",
        "  margin-bottom: 8px;",
        "}",
        "#", ns("top_wrap"), " .top-workflow-img {",
        "  width: 100%;",
        "  height: auto;",
        "  display: block;",
        "  border: 1px solid #d7e4f5;",
        "  border-radius: 12px;",
        "  margin-bottom: 10px;",
        "  background: #f8fbff;",
        "}",
        "#", ns("top_wrap"), " .top-list { margin: 0; padding-left: 18px; }",
        "#", ns("top_wrap"), " .top-start {",
        "  background: #e8f1ff;",
        "  border: 1px solid #b8d1f2;",
        "  border-radius: 10px;",
        "  padding: 10px 12px;",
        "  color: #0f3568;",
        "  margin-top: 10px;",
        "}",
        "#", ns("top_wrap"), " .top-note {",
        "  background: #fff8ea;",
        "  border: 1px solid #f0d9a2;",
        "  border-radius: 10px;",
        "  padding: 10px 12px;",
        "  color: #6b4f00;",
        "}",
        "#", ns("top_wrap"), " details summary { cursor: pointer; color: #0f3568; }",
        "#", ns("top_wrap"), " a { color: #0f4c92; font-weight: var(--sm-semibold); text-decoration: none; }",
        "#", ns("top_wrap"), " a:hover { color: #0a3a70; text-decoration: underline; }",
        "#", ns("top_wrap"), " .top-footer {",
        "  display: flex;",
        "  align-items: center;",
        "  justify-content: center;",
        "  gap: 8px;",
        "  margin-top: 4px;",
        "  max-width: 920px;",
        "  width: 100%;",
        "}",
        "#", ns("top_wrap"), " .top-footer img {",
        "  height: 18px;",
        "  width: auto;",
        "  display: block;",
        "}"
      )
    )),
    div(
      id = ns("top_wrap"),
      div(
        class = "top-hero",
        div(
          class = "top-title",
          tags$img(src = "favicon.svg", alt = ""),
          tags$span("SimpleMicrobiome", class = "top-title-name")
        ),
        p(
          class = "top-subtitle",
          "SimpleMicrobiome enables key microbiome analyses and visualizations."
        ),
        div(
          class = "top-start",
          tagList(
            icon("play"),
            strong(" Start here: "),
            "Go to the ",
            tags$a(
              href = "#",
              onclick = "var el=document.querySelector('.navbar-nav .nav-link[data-value=\"Data Loading\"]'); if(el){el.click();} return false;",
              "Data Loading"
            ),
            " menu first."
          )
        ),
        div(
          class = "top-start",
          style = "margin-top: 8px;",
          tagList(
            icon("book-open"),
            strong(" Guide: "),
            "Open the user manual",
            tags$a(
              href = "/manual/README.html",
              target = "_blank",
              rel = "noopener noreferrer",
              "here"
            ),
            "."
          )
        ),
        div(
          class = "top-start",
          style = "margin-top: 8px;",
          icon("github"),
          tags$a(
            href = "https://github.com/yjcho2252/SimpleMicrobiome",
            target = "_blank",
            rel = "noopener noreferrer",
            "Source code on GitHub"
          )
        )
      ),
      div(
        class = "top-card top-card-readable",
        simplemicrobiome_citation_ui(),
        p(
          "For each analysis module you used, see ",
          strong("Method References"),
          " in the ",
          strong("Citation"),
          " tab and cite the relevant references."
        )
      ),
      fluidRow(
        class = "top-grid",
        column(
          width = 12,
          class = "top-col",
          div(
            class = "top-card top-card-readable",
            h4(icon("route"), " Quick Workflow"),
            if (shotgun) tagList(
              tags$ol(class = "top-list",
                tags$li("Choose Amplicon or Shotgun Metagenomics in Data Loading."),
                tags$li("For shotgun, load metadata with taxonomic or functional profiles, or both."),
                tags$li("Select samples in Preprocessing, then explore the available profile and diversity views.")
              ),
              tags$a(href = "/manual/shotgun.html", target = "_blank", rel = "noopener",
                     "Shotgun guide and example files")
            ) else tags$ol(
              class = "top-list",
              tags$li("Data Loading: Upload feature table, taxonomy, and metadata."),
              tags$li("Preprocessing: Filter data by read counts and user-selected options."),
              tags$li("Analysis: Run Taxa Profiles/Diversity/DA/Network/Association modules as needed.")
            )
          )
        )
      ),
      div(
        class = "top-card top-card-readable",
        h4(icon("clock-rotate-left"), " Version History"),
        tags$details(
          tags$summary("Show updates"),
          tags$ul(class = "top-list", lapply(utils::head(version_history, recent_count), tags$li)),
          if (length(version_history) > recent_count) {
            tags$details(
              style = "margin-top: 8px;",
              tags$summary("Show older updates"),
              tags$ul(class = "top-list", lapply(utils::tail(version_history, -recent_count), tags$li))
            )
          }
        )
      ),
      div(
        class = "top-footer",
        tags$img(
          src = "https://www.kangwon.ac.kr/assets/ko/images/sub/symbol1.webp",
          alt = "Kangwon National University"
        ),
        tags$span("\u00a9 2025-2026 SimpleMicrobiome | Microbial Genomics Lab"),
        tags$br(),
        tags$span("Contact: yongjoon (at) kangwon.ac.kr")
      )
    )
  )
}

## Server
mod_top_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    invisible(NULL)
  })
}
