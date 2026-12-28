# Correlations between functions and taxa measured in the same samples.
# Pearson p-values use the t distribution, as do Spearman p-values with exact = FALSE.
function_taxa_correlation <- function(functions, taxa, method) {
  n <- ncol(functions)
  r <- stats::cor(t(functions), t(taxa), method = method)
  r <- pmax(pmin(r, 1), -1)
  p <- 2 * stats::pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2)
  list(r = r, p = p, q = matrix(stats::p.adjust(p, "BH"), nrow(p), dimnames = dimnames(p)))
}

# The CLR reference covers every feature and sample before any filter applies.
function_taxa_features <- function(ps, samples, transform, prevalence, limit) {
  shares <- as(phyloseq::otu_table(ps), "matrix")
  values <- if (transform == "clr") compositional_clr(shares) else 100 * shares
  shares <- shares[, samples, drop = FALSE]
  values <- values[, samples, drop = FALSE]
  spread <- apply(values, 1L, stats::var)
  detected <- rowMeans(shares > 0) * 100
  keep <- which(detected > 0 & detected >= prevalence & is.finite(spread) & spread > 1e-20)
  keep <- keep[order(rowMeans(shares)[keep], decreasing = TRUE)]
  values[head(keep, limit), , drop = FALSE]
}

mod_function_taxa_ui <- function(id) {
  ns <- NS(id)
  plot_scroll_layout(
    sidebarPanel(
      width = 2,
      h4(icon("link"), "Function-Taxa Correlation"),
      hr(),
      selectInput(ns("group_var"), "Primary Variable", choices = c("None" = "")),
      conditionalPanel("input.group_var", ns = ns,
        selectInput(ns("group_level"), "Group Level to Include", choices = c("All samples" = ""))),
      hr(),
      h4(icon("sliders"), "Module Settings"),
      selectInput(ns("rank"), "Taxonomic Level", choices = NULL),
      selectInput(ns("transform"), "Data Transform", choices = c("CLR" = "clr", "Relative abundance (%)" = "percent")),
      selectInput(ns("method"), "Correlation Method", choices = c("Spearman" = "spearman", "Pearson" = "pearson")),
      tags$details(
        tags$summary("Advanced Options"),
        numericInput(ns("min_prevalence"), "Prevalence Filter (%)", 10, min = 0, max = 100),
        numericInput(ns("max_functions"), "Max Functions", 30, min = 1, max = 100),
        numericInput(ns("max_taxa"), "Max Taxa", 30, min = 1, max = 100),
        numericInput(ns("q_cutoff"), "FDR Cutoff (q)", 0.05, min = 0.0001, max = 1, step = 0.01),
        checkboxInput(ns("significant_only"), "Only Rows and Columns with Significant Pairs", FALSE),
        selectizeInput(ns("selected_functions"), "Selected Functions (Optional)", choices = NULL, multiple = TRUE),
        selectizeInput(ns("selected_taxa"), "Selected Taxa (Optional)", choices = NULL, multiple = TRUE)
      ),
      hr(),
      h4(icon("sliders"), "Display Options"),
      automatic_plot_size_inputs(ns,
        numericInput(ns("plot_width"), "Plot Width (px)", 850, min = 400, max = 4000, step = 50),
        numericInput(ns("plot_height"), "Plot Height (px)", 750, min = 300, max = 4000, step = 50)),
      display_options_grid(
        numericInput(ns("base_size"), "Base Font Size", 11, min = 6, max = 30),
        selectInput(ns("x_label_angle"), "X label angle", choices = plot_x_label_angle_choices, selected = "0")),
      selectInput(ns("color_palette"), "Color Palette", diverging_plot_palettes, selected = "blue_red"),
      checkboxInput(ns("cluster"), "Cluster Rows and Columns", TRUE),
      checkboxInput(ns("marks"), "Significance Marks (*)", TRUE),
      display_options_end(checkboxInput(ns("mask"), "Mask Non-Significant Pairs (FDR)", FALSE)),
      h5(icon("download"), "Download"),
      div(style = "display: flex; gap: 4px;",
        downloadButton(ns("download_plot"), "Plot (PNG)", class = "app-download-pair"),
        downloadButton(ns("download_table"), "Pairs (TSV)", class = "app-download-pair"))
    ),
    mainPanel(
      width = 10,
      h4("Function-Taxa Correlation"),
      uiOutput(ns("shotgun_info")),
      uiOutput(ns("function_info")),
      automatic_analysis_view(ns,
        div(class = "taxa-plot-stage",
          uiOutput(ns("plot_container"), class = "taxa-plot-container", style = "overflow-x: auto;"),
          taxa_plot_loading("correlation heatmap")),
        plot_legend_output(ns, "figure_legend", "plot"),
        uiOutput(ns("pair")),
        hr(),
        div(class = "app-result-card app-status-card", verbatimTextOutput(ns("status")))
      )
    )
  )
}

mod_function_taxa_server <- function(id, taxa, functions, active = function() TRUE) {
  moduleServer(id, function(input, output, session) {
    samples <- shotgun_model_samples(taxa)
    taxa_data <- shotgun_model_input(taxa, input, output, session, "rank", drop_empty = TRUE,
                                     note = "Classified taxa only.")
    # The functional description uses its own output next to the taxonomic one.
    function_output <- new.env()
    function_data <- functional_model_input(functions, function_output, drop_empty = TRUE, note = clr_zero_note)
    output$function_info <- function_output$shotgun_info

    metadata <- reactive(data.frame(req(samples()), check.names = FALSE))
    observeEvent(metadata(), {
      columns <- setdiff(names(metadata()), "SampleID")
      selected <- if (isTRUE(input$group_var %in% columns)) input$group_var else ""
      updateSelectInput(session, "group_var", choices = c("None" = "", columns), selected = selected)
    })
    group_values <- reactive({
      if (!isTRUE(input$group_var %in% names(metadata()))) return(NULL)
      setNames(trimws(as.character(metadata()[[input$group_var]])), rownames(metadata()))
    })
    observeEvent(group_values(), {
      choices <- sort(unique(group_values()[nzchar(group_values())]))
      selected <- if (isTRUE(input$group_level %in% choices)) input$group_level else ""
      updateSelectInput(session, "group_level", choices = c("All samples" = "", choices), selected = selected)
    }, ignoreNULL = FALSE)

    number <- function(id, low, high, whole = FALSE) {
      value <- input[[id]]
      validate(need(is.numeric(value) && length(value) == 1L && is.finite(value) && value >= low && value <= high &&
                      (!whole || value == floor(value)),
                    paste0("Choose ", if (whole) "a whole number" else "a value", " from ", low, " to ", high, ".")))
      value
    }
    result <- automatic_analysis("Function-Taxa Correlation", active, function() {
      # A stale level can remain for a moment after the variable changes.
      scoped <- isTruthy(input$group_level) && isTRUE(input$group_level %in% group_values())
      list(taxa = taxa_data(), functions = function_data(), rank = req(input$rank),
           level = functional_table_name(functions$prep$data(), functions$profile()),
           transform = req(input$transform), method = req(input$method),
           prevalence = number("min_prevalence", 0, 100),
           max_functions = number("max_functions", 1, 100, TRUE), max_taxa = number("max_taxa", 1, 100, TRUE),
           groups = if (scoped) group_values(), group_var = if (scoped) input$group_var,
           group_level = if (scoped) input$group_level)
    }, function(request) {
      # Evaluate the inputs here. S4 dispatch would turn a pending input into an error.
      force(request)
      ids <- intersect(phyloseq::sample_names(request$taxa), phyloseq::sample_names(request$functions))
      if (!is.null(request$groups)) ids <- ids[request$groups[ids] %in% request$group_level]
      shiny::validate(shiny::need(length(ids) >= 5L,
        "At least five samples with both classified taxa and functional abundance are required."))
      functions <- function_taxa_features(request$functions, ids, request$transform, request$prevalence, request$max_functions)
      taxa <- function_taxa_features(request$taxa, ids, request$transform, request$prevalence, request$max_taxa)
      shiny::validate(shiny::need(nrow(functions) && nrow(taxa),
        "No variable functions or taxa passed the prevalence filter."))
      c(function_taxa_correlation(functions, taxa, request$method),
        list(functions = functions, taxa = taxa,
             config = request[c("rank", "level", "transform", "method", "group_var", "group_level")]))
    }, helpers = list(function_taxa_features = function_taxa_features,
                      function_taxa_correlation = function_taxa_correlation))

    observeEvent(result(), {
      for (axis in c("functions", "taxa")) {
        id <- paste0("selected_", axis)
        choices <- rownames(result()[[axis]])
        updateSelectizeInput(session, id, choices = choices, selected = intersect(input[[id]], choices), server = TRUE)
      }
    })
    cutoff <- reactive(number("q_cutoff", 0, 1))
    view <- reactive({
      x <- result()
      keep <- function(names, selected) if (length(intersect(selected, names))) intersect(names, selected) else names
      r <- x$r[keep(rownames(x$r), input$selected_functions), keep(colnames(x$r), input$selected_taxa), drop = FALSE]
      if (isTRUE(input$significant_only)) {
        hits <- x$q[rownames(r), colnames(r), drop = FALSE] <= cutoff()
        validate(need(any(hits), "No pairs meet the FDR cutoff. Clear the significant pairs option to view all correlations."))
        r <- r[rowSums(hits) > 0, colSums(hits) > 0, drop = FALSE]
      }
      if (isTRUE(input$cluster)) {
        order_rows <- function(m) {
          if (nrow(m) < 3L) return(seq_len(nrow(m)))
          stats::hclust(stats::dist(m), method = "average")$order
        }
        r <- r[order_rows(r), order_rows(t(r)), drop = FALSE]
      }
      cells <- expand.grid(Function = rownames(r), Taxon = colnames(r), stringsAsFactors = FALSE)
      at <- as.matrix(cells)
      cells$Correlation <- as.vector(r)
      cells$P_value <- x$p[at]
      cells$BH_adjusted_P <- x$q[at]
      cells
    })
    font <- reactive(if (isTruthy(input$base_size)) input$base_size else 11)
    base_plot <- reactive({
      cells <- view()
      colors <- diverging_plot_colors(input$color_palette)
      cells$Function <- factor(cells$Function, rev(unique(cells$Function)))
      cells$Taxon <- factor(cells$Taxon, unique(cells$Taxon))
      significant <- cells$BH_adjusted_P <= cutoff()
      if (isTRUE(input$mask)) cells$Correlation[!significant] <- NA
      p <- ggplot(cells, aes(Taxon, Function)) +
        geom_tile(aes(fill = Correlation), colour = "white", linewidth = 0.25) +
        scale_fill_gradient2(low = colors[1L], mid = colors[2L], high = colors[3L], limits = c(-1, 1),
                             na.value = "#E5E7EB", name = "Correlation", guide = plot_colourbar_guide()) +
        scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
        labs(x = NULL, y = NULL) + theme_minimal(base_size = font()) +
        plot_axis_label_theme(font(), 11) + plot_legend_theme() + theme(panel.grid = element_blank())
      if (isTRUE(input$marks)) {
        p <- p + geom_text(data = cells[significant, , drop = FALSE], label = "*", vjust = 0.75, size = font() / 2.8)
      }
      p
    })
    axes <- reactive({
      cells <- view()
      size <- plot_axis_label_size(font(), 11)
      list(columns = unique(cells$Taxon), rows = length(unique(cells$Function)), height = size * 96 / 72,
           column_width = plot_label_width_px(unique(cells$Taxon), size),
           inset = plot_label_width_px(unique(cells$Function), size) + 120)
    })
    size_overrides <- plot_size_overrides(input, session,
      reactive(list(result()$config, input$selected_functions, input$selected_taxa)),
      function() {
        req(active())
        dimensions()
      }, maximum = c(width = 4000, height = 4000))
    dimensions <- reactive({
      a <- axes()
      custom <- size_overrides()
      c(width = min(4000, custom$width %||% max(560, a$inset + 24 * length(a$columns))),
        height = min(4000, custom$height %||% max(360, a$column_width + 60 + 22 * a$rows)))
    })
    angle <- plot_label_angle_control(input, session, base_plot, function() {
      a <- axes()
      resolve_x_label_angle(max(1, dimensions()[["width"]] - a$inset) / length(a$columns), a$column_width, a$height)
    })
    chart <- reactive({
      base_plot() + theme(axis.text.x = element_text(angle = angle(), hjust = if (angle() == 0) 0.5 else 1,
                                                     vjust = if (angle() == 90) 0.5 else 1))
    })
    output$plot_container <- renderUI({
      size <- dimensions()
      plotOutput(session$ns("plot"), width = size[["width"]], height = size[["height"]],
                 click = clickOpts(session$ns("cell"), clip = TRUE))
    })
    output$plot <- renderPlot(chart(), res = 96)
    register_automatic_analysis_status(output, active, result,
      "Load taxonomic and functional profiles to view their correlations.",
      updating_message = "Preparing the correlations. Please wait...")

    # Keep the names rather than the position so that a redraw cannot change the pair.
    pair <- reactiveVal(NULL)
    observeEvent(input$cell, {
      cells <- view()
      rows <- rev(unique(cells$Function))
      columns <- unique(cells$Taxon)
      i <- round(input$cell$y)
      j <- round(input$cell$x)
      if (length(i) == 1L && length(j) == 1L && i >= 1 && i <= length(rows) && j >= 1 && j <= length(columns))
        pair(list(Function = rows[i], Taxon = columns[j]))
    })
    output$pair <- renderUI({
      x <- result()
      if (is.null(pair())) return(p(class = "sg-info", "Click a cell to see its samples."))
      if (!pair()$Function %in% rownames(x$r) || !pair()$Taxon %in% colnames(x$r)) return(NULL)
      at <- cbind(pair()$Function, pair()$Taxon)
      div(class = "app-result-card",
        h5(paste(pair()$Function, "\u00d7", pair()$Taxon)),
        p(sprintf("r = %.3f \u00b7 p = %s \u00b7 BH-adjusted p = %s \u00b7 %d samples", x$r[at],
                  format(x$p[at], digits = 3), format(x$q[at], digits = 3), ncol(x$taxa))),
        plotOutput(session$ns("scatter"), width = "620px", height = "420px"))
    })
    scatter <- reactive({
      x <- result()
      req(pair(), pair()$Function %in% rownames(x$r), pair()$Taxon %in% colnames(x$r))
      ids <- colnames(x$taxa)
      points <- data.frame(Taxon = x$taxa[pair()$Taxon, ], Function = x$functions[pair()$Function, ])
      groups <- group_values()
      unit <- if (x$config$transform == "clr") "CLR" else "%"
      wrap <- function(label) paste(strwrap(sprintf("%s (%s)", label, unit), 60), collapse = "\n")
      p <- ggplot(points, aes(Taxon, Function)) + theme_bw(base_size = 12) +
        labs(x = wrap(pair()$Taxon), y = wrap(pair()$Function))
      if (is.null(groups)) return(p + geom_point(size = 2.5, colour = "#2563A8"))
      points$Group <- groups[ids]
      p + geom_point(data = points, aes(colour = Group), size = 2.5) + labs(colour = input$group_var)
    })
    output$scatter <- renderPlot(scatter(), res = 96)

    description <- reactive({
      config <- result()$config
      paste(tools::toTitleCase(config$method), "correlation on",
            if (config$transform == "clr") "CLR abundance" else "relative abundance (%)")
    })
    scope <- reactive({
      config <- result()$config
      if (is.null(config$group_level)) "all included samples" else paste(config$group_var, "=", config$group_level)
    })
    output$figure_legend <- renderUI({
      req_plot_legend_tab(session, "Function-Taxa Correlation")
      plot_legend_box("Function-Taxa Correlation", paste(
        paste0("Colors show ", description(), " between each function and taxon across ", scope(), "."),
        if (isTRUE(input$marks)) paste0("An asterisk (*) marks a Benjamini-Hochberg (BH) adjusted p-value at or below ", format(cutoff()), "."),
        if (isTRUE(input$mask)) "Gray cells do not meet this cutoff.",
        "Adjustment covers all tested pairs, including hidden ones.",
        "A correlation can reflect group differences or a shared source of DNA. It does not show that a taxon carries the function."))
    })
    outputOptions(output, "figure_legend", suspendWhenHidden = FALSE, priority = -10)
    output$status <- renderText({
      x <- result()
      paste(paste("Analysis scope:", scope()), paste("Method:", description()),
            paste("Functional level:", x$config$level), paste("Taxonomic level:", x$config$rank),
            paste("Samples used:", ncol(x$taxa)),
            paste("Functions tested:", nrow(x$r)), paste("Taxa tested:", ncol(x$r)),
            paste("Pairs tested (BH-adjusted):", length(x$q)),
            paste0("Pairs meeting the FDR cutoff (q <= ", format(cutoff()), "): ", sum(x$q <= cutoff())), sep = "\n")
    })
    output$download_plot <- downloadHandler(
      filename = function() "function_taxa_correlation.png",
      content = function(file) {
        size <- dimensions() / 96
        ggsave(file, chart(), width = size[["width"]], height = size[["height"]], units = "in", dpi = 300,
               device = "png", bg = "white", limitsize = FALSE)
      })
    output$download_table <- downloadHandler(
      filename = function() "function_taxa_correlation.tsv",
      content = function(file) {
        table <- view()
        table$Samples <- ncol(result()$taxa)
        table$Method <- result()$config$method
        table$Transform <- result()$config$transform
        readr::write_tsv(table[order(table$BH_adjusted_P), ], file)
      })
  })
}
