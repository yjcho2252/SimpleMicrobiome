mod_contribution_ui <- function(id) {
  ns <- NS(id)
  div(class = "container-fluid shotgun-page",
    h3("Functional Contribution"),
    p(class = "sg-info", "HUMAnN 3 stratified pathways only | Sample selection and order follow Preprocessing."),
    uiOutput(ns("status"), role = "status"),
    fluidRow(
      column(3, wellPanel(
        h4("Contribution settings"),
        radioButtons(ns("unit"), "Values", c("Contribution (%)" = "percent", "Original abundance" = "raw")),
        checkboxInput(ns("unknown"), "Include unclassified", TRUE),
        selectInput(ns("group"), "Group by", choices = NULL),
        conditionalPanel("input.view !== 'compare'", ns = ns,
          checkboxInput(ns("means"), "Show group means", FALSE),
          numericInput(ns("top"), "Top N (per heatmap axis)", 10, min = 1, max = 40, step = 1)),
        conditionalPanel("input.view === 'path' || input.view === 'compare'", ns = ns,
          selectizeInput(ns("pathway"), "Pathway", choices = NULL)),
        conditionalPanel("input.view === 'species'", ns = ns,
          selectizeInput(ns("species"), "Species", choices = NULL)),
        conditionalPanel("input.view === 'heat'", ns = ns,
          selectizeInput(ns("paths"), "Pathway filter", choices = NULL, multiple = TRUE),
          selectizeInput(ns("taxa"), "Species filter", choices = NULL, multiple = TRUE),
          checkboxInput(ns("cluster"), "Cluster rows and columns", FALSE),
          checkboxInput(ns("flip"), "Swap axes", FALSE)),
        conditionalPanel("input.view === 'compare'", ns = ns,
          selectizeInput(ns("selected"), "Species to compare", choices = NULL, multiple = TRUE,
                         options = list(maxItems = 12)),
          selectInput(ns("style"), "Plot", c("Box plot" = "box", "Violin plot" = "violin")),
          selectInput(ns("method"), "Pairwise test", c("Wilcoxon" = "wilcox.test", "t-test" = "t.test")),
          checkboxInput(ns("paired"), "Paired by subject", FALSE),
          conditionalPanel("input.paired", ns = ns, selectInput(ns("subject"), "Subject ID", choices = NULL)),
          selectInput(ns("adjust"), "P-value adjustment", c("Benjamini-Hochberg" = "BH", "Holm" = "holm",
                                                           "Bonferroni" = "bonferroni", "None" = "none"))),
        div(class = "sg-actions", downloadButton(ns("image"), "PNG"), downloadButton(ns("table"), "Data TSV"))
      )),
      column(9,
        tabsetPanel(id = ns("view"),
          tabPanel("Pathway → Species", value = "path",
            p("Each bar shows one pathway. Others combines species outside the top N.")),
          tabPanel("Species → Pathway", value = "species",
            p("Each panel uses its own pathway total. Compare samples within a panel.")),
          tabPanel("Heatmap", value = "heat",
            p("Mean across samples or within groups. Top N uses the highest mean per axis. Filters retain the original denominator.")),
          tabPanel("Comparison", value = "compare",
            p("Each dot is a sample. Tests use individual samples or matched subject medians. Adjustment covers all selected species and group pairs."))),
        div(style = "overflow-x:auto", uiOutput(ns("canvas"))),
        conditionalPanel("input.view === 'compare'", ns = ns,
          div(class = "sg-title", h4("Pairwise comparisons"), downloadButton(ns("stats"), "Tests TSV")),
          DT::DTOutput(ns("results")))
      )
    )
  )
}

mod_contribution_server <- function(id, profile, prep, active = function() TRUE) {
  moduleServer(id, function(input, output, session) {
    dataset <- reactive({
      req(active(), input$unit)
      validate(need(!is.null(profile()), "Load a HUMAnN table in Data Loading first."),
               need(length(prep$selected_ids()) > 0L, "Select samples in Preprocessing."))
      validate(need(!is.null(profile()$contributions),
                    "Merged Meteor2 sums do not identify individual MSP contributions. Use the functional plots instead."))
      contribution_data(profile(), prep$data()$metadata, input$unit == "percent", isTRUE(input$unknown))
    })
    observeEvent(dataset(), {
      x <- dataset()
      update_choices <- function(id, choices, multiple = FALSE, default = head(choices, 1L)) {
        old <- intersect(input[[id]], choices)
        selected <- if (multiple || length(old)) old else default
        updateSelectizeInput(session, id, choices = choices, selected = selected, server = TRUE)
      }
      paths <- unique(x$pathway)
      species <- unique(x$species)
      update_choices("pathway", paths)
      update_choices("species", species)
      update_choices("paths", paths, TRUE)
      update_choices("taxa", species, TRUE)
      fields <- setdiff(names(x$metadata), "SampleID")
      update_choices("group", fields)
      update_choices("subject", fields, default = if ("Subject" %in% fields) "Subject" else head(fields, 1L))
    })
    observeEvent(list(dataset(), input$pathway), {
      x <- dataset()
      choices <- x$species[x$pathway == req(input$pathway)]
      selected <- intersect(input$selected, choices)
      updateSelectizeInput(session, "selected", choices = choices,
                           selected = if (length(selected)) selected else head(choices, 1L), server = TRUE)
    })
    groups <- reactive({
      g <- contribution_groups(dataset(), req(input$group), prep$plot_order())
      validate(need(nlevels(g) <= 30L, "Use a grouping field with at most 30 levels."))
      g
    })
    view_data <- reactive({
      x <- dataset()
      view <- req(input$view)
      if (view == "compare") {
        return(contribution_comparison(x, req(input$pathway), input$selected, groups(),
                                       if (isTRUE(input$paired)) req(input$subject)))
      }
      n <- req(input$top)
      validate(need(n >= 1 && n <= 40 && n == floor(n), "Choose a whole number from 1 to 40."))
      g <- if (isTRUE(input$means)) groups()
      switch(view,
        path = contribution_bars(x, req(input$pathway), TRUE, n, g),
        species = contribution_bars(x, req(input$species), FALSE, n, g),
        heat = contribution_heat(x, input$paths, input$taxa, n, g, isTRUE(input$cluster)))
    })
    results <- reactive({
      req(input$view == "compare")
      contribution_tests(view_data(), req(input$method), req(input$adjust))
    })
    output$status <- renderUI({
      x <- dataset()
      missing <- sum(colSums(is.finite(x$values)) == 0L)
      div(class = "sg-summary",
        strong(sprintf("%d samples | %d pathways | %d strata", ncol(x$values),
                       length(unique(x$pathway)), length(unique(x$species)))),
        p(if (input$unit == "percent") paste(
          "Shares use the sum of included strata within each pathway and sample.",
          "Zero totals are undefined and omitted from means and tests.",
          "Samples without any defined shares:", missing)
          else "Original stratified abundance, including zero values.",
          if (isTRUE(input$means) || identical(input$view, "compare")) " Missing group labels are omitted."),
        if (isTRUE(input$cluster) && input$view == "heat")
          p("Average linkage on Euclidean distances of pooled means. Missing cells count as zero only for clustering."))
    })
    output$results <- DT::renderDT({
      DT::datatable(results(), rownames = FALSE, options = list(scrollX = TRUE, pageLength = 10))
    })
    chart <- reactive({
      d <- view_data()
      unit <- dataset()$unit
      switch(input$view,
        path = contribution_bar_plot(d, input$pathway, unit, TRUE),
        species = contribution_bar_plot(d, input$species, unit, FALSE),
        heat = contribution_heat_plot(d, unit, isTRUE(input$flip)),
        compare = contribution_comparison_plot(d, req(input$style), unit) + labs(title = input$pathway))
    })
    dimensions <- reactive({
      d <- view_data()
      height <- switch(input$view,
        path = 450 + 25 * ceiling(nlevels(d$Feature) / 2),
        species = 300 * ceiling(nlevels(d$Feature) / 2),
        compare = 300 * ceiling(nlevels(d$Feature) / 2),
        heat = 260 + nlevels(d$Group) * (70 + 25 * if (isTRUE(input$flip)) nlevels(d$Species) else nlevels(d$Pathway)))
      labels <- switch(input$view, heat = if (isTRUE(input$flip)) nlevels(d$Pathway) else nlevels(d$Species),
                       compare = nlevels(d$Group), nlevels(d$Label))
      c(min(4200, max(800, 380 + labels * 34)), min(6000, max(450, height)))
    })
    output$canvas <- renderUI({
      size <- dimensions()
      plotOutput(session$ns("plot"), width = paste0(size[1], "px"), height = paste0(size[2], "px"))
    })
    output$plot <- renderPlot({ chart() })
    output$image <- downloadHandler(
      filename = function() paste0("contribution_", input$view, ".png"),
      content = function(file) {
        size <- dimensions()
        ggsave(file, chart(), device = "png", width = size[1], height = size[2],
               units = "px", dpi = 100, bg = "white", limitsize = FALSE)
      })
    output$table <- downloadHandler(
      filename = function() paste0("contribution_", input$view, ".tsv"),
      content = function(file) {
        d <- view_data()
        d$Unit <- dataset()$unit
        d$IncludeUnclassified <- isTRUE(input$unknown)
        if (input$view %in% c("path", "species", "compare")) {
          names(d)[1:2] <- c(if (input$view == "species") "Pathway" else "Species",
                            if (input$view != "compare" && isTRUE(input$means)) "Group" else "SampleID")
        }
        if (input$view == "species") d$Species <- input$species
        if (input$view %in% c("path", "compare")) d$Pathway <- input$pathway
        readr::write_tsv(d, file)
      })
    output$stats <- downloadHandler(
      filename = function() "contribution_tests.tsv",
      content = function(file) {
        d <- results()
        d$Pathway <- input$pathway
        d$Unit <- dataset()$unit
        d$IncludeUnclassified <- isTRUE(input$unknown)
        d$Grouping <- input$group
        if (isTRUE(input$paired)) d$SubjectField <- input$subject
        d$Method <- input$method
        d$Paired <- isTRUE(input$paired)
        d$Adjustment <- input$adjust
        readr::write_tsv(d, file)
      })
  })
}
