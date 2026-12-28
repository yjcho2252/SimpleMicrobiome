mod_shotgun_preprocessing_ui <- function(id) {
  ns <- NS(id)
  div(class = "container-fluid shotgun-page",
    div(class = "sg-title",
      h3("Shotgun preprocessing"),
      actionButton(ns("back"), "Data Loading", icon = icon("arrow-left"), class = "btn-sm")
    ),
    conditionalPanel("!output.ready", ns = ns, p("Load a shotgun dataset in Data Loading first.")),
    conditionalPanel("output.ready", ns = ns,
      uiOutput(ns("summary"), role = "status"),
      fluidRow(
        column(3,
          wellPanel(
            h4(icon("sliders"), "Profile settings"),
            conditionalPanel("output.preview_function", ns = ns,
              conditionalPanel("output.has_types", ns = ns,
                selectInput(ns("module_type"), "Module type", choices = NULL, selectize = FALSE)),
              conditionalPanel("output.has_hierarchy", ns = ns,
                selectInput(ns("fn_level"), "Functional level", choices = NULL, selectize = FALSE),
                p(class = "sg-info", "Applies to all functional analyses except Functional Contribution. Features in several groups are divided equally between them.")),
              checkboxInput(ns("fn_percent"), "Preview and export feature shares (%)", value = FALSE),
              p(class = "sg-info", "Plots use percentages of the selected feature sum per sample. HUMAnN uses community pathways only. Zero totals have no defined share.")
            ),
            conditionalPanel("!output.preview_function", ns = ns,
            selectInput(ns("rank"), "Taxonomic rank", choices = NULL),
            checkboxInput(ns("renormalize"), "Rescale classified taxa to 100%", value = FALSE),
            p(class = "sg-info", "MetaPhlAn uses original percentages. Meteor2 uses shares of total MSP abundance, including any unassigned share. ",
              "Rescaling excludes that row. Samples with no classified signal at this rank then show NA.")),
            hr(),
            h4("Sample selection"),
            div(class = "sg-actions",
              actionButton(ns("all"), "Select all", class = "btn-sm"),
              actionButton(ns("none"), "Clear", class = "btn-sm")),
            selectInput(ns("group_var"), "Group by", choices = NULL),
            selectizeInput(ns("levels"), "Group values", choices = NULL, multiple = TRUE),
            div(class = "sg-actions",
              actionButton(ns("include"), "Include", icon = icon("plus"), class = "btn-sm"),
              actionButton(ns("exclude"), "Exclude", icon = icon("minus"), class = "btn-sm")),
            hr(),
            h4("Plot order"),
            selectInput(ns("order_by"), "Order samples by", choices = NULL, selectize = FALSE),
            tags$details(
              tags$summary("Group order"),
              uiOutput(ns("group_order_editor")),
              actionButton(ns("reset_order"), "Reset group order", class = "btn-sm")
            )
          )
        ),
        column(9,
          wellPanel(
            metadata_editor_ui(ns),
            conditionalPanel("!output.editing_metadata", ns = ns,
              div(class = "sg-title",
                h4("Samples"),
                actionButton(ns("edit_metadata"), "Edit Metadata", icon = icon("pen"), class = "btn-sm")),
              p(class = "sg-info", "Click rows to include or exclude samples. Selection and order update the preview and downloads immediately."),
              DTOutput(ns("samples"))
            )
          ),
          wellPanel(
            conditionalPanel("output.both", ns = ns,
              tabsetPanel(id = ns("preview_family"),
                tabPanel("Taxonomic", value = "taxa"), tabPanel("Functional", value = "functional"))),
            div(class = "sg-title",
              uiOutput(ns("preview_title")),
              conditionalPanel("output.has_samples", ns = ns,
                div(class = "sg-actions",
                  conditionalPanel("output.meteor && !output.preview_function", ns = ns,
                    downloadButton(ns("raw_msp"), "Original MSP TSV", class = "btn-sm")),
                  downloadButton(ns("download_profile"), "Abundance TSV", class = "btn-sm"),
                  downloadButton(ns("download_samples"), "Metadata TSV", class = "btn-sm"))
              )
            ),
            uiOutput(ns("preview_note")),
            DTOutput(ns("preview"))
          )
        )
      )
    )
  )
}

mod_shotgun_preprocessing_server <- function(id, profile, on_back) {
  moduleServer(id, function(input, output, session) {
    observeEvent(input$back, on_back())
    taxa <- reactive(profile()$taxa)
    functions <- reactive(profile()$functional)
    capabilities <- reactive(shotgun_capabilities(taxa()))
    both <- reactive(!is.null(taxa()) && !is.null(functions()))
    functional <- reactive(!is.null(functions()) &&
                             (is.null(taxa()) || identical(input$preview_family, "functional")))
    output$preview_title <- renderUI(h4(if (functional()) "Functional abundance preview" else "Abundance preview (%)"))
    output$both <- both
    output$preview_function <- functional
    output$has_types <- reactive(shotgun_capabilities(functions())$module_types)
    output$has_hierarchy <- reactive(!is.null(functions()$hierarchy))
    for (name in c("both", "preview_function", "has_types", "has_hierarchy")) {
      outputOptions(output, name, suspendWhenHidden = FALSE)
    }
    output$ready <- reactive(!is.null(profile()))
    outputOptions(output, "ready", suspendWhenHidden = FALSE)
    original <- reactive(profile()$metadata)
    edits <- reactiveVal(NULL)
    metadata <- reactive(if (is.null(edits())) original() else edits())
    metadata_editor_server(input, output, session, original, metadata, edits)

    selected <- reactiveVal(integer())
    group_orders <- reactiveVal(list())
    observeEvent(profile(), {
      edits(NULL)
      selected(seq_len(NROW(original())))
      group_orders(list())
      updateCheckboxInput(session, "renormalize", value = FALSE)
      updateCheckboxInput(session, "fn_percent", value = FALSE)
      updateSelectInput(session, "module_type", choices = c("All modules" = "", unique(functions()$types)), selected = "")
      updateSelectInput(session, "fn_level", choices = c("Original features" = "", functions()$hierarchy$levels), selected = "")
      updateTabsetPanel(session, "preview_family", selected = if (is.null(taxa())) "functional" else "taxa")
      if (is.null(taxa())) return()
      ranks <- capabilities()$ranks
      updateSelectInput(session, "rank", choices = ranks,
                        selected = if ("MSP" %in% ranks) "MSP" else if ("Genus" %in% ranks) "Genus" else head(ranks, 1L))
    }, ignoreNULL = FALSE, priority = 100)

    observeEvent(metadata(), {
      fields <- setdiff(names(metadata()), "SampleID")
      group <- if (!is.null(edits()) && isTRUE(input$group_var %in% fields)) input$group_var else head(fields, 1L)
      updateSelectInput(session, "group_var", choices = fields, selected = group)
      updateSelectInput(session, "order_by", choices = c("Profile order" = "", names(metadata())),
                        selected = if (!is.null(edits()) && isTRUE(input$order_by %in% names(metadata()))) input$order_by else "")
    })

    group_levels <- reactive({
      data <- req(metadata())
      req(input$group_var, input$group_var %in% names(data))
      levels(factor(data[[input$group_var]]))
    })
    observeEvent(group_levels(), {
      updateSelectizeInput(session, "levels", choices = group_levels(), selected = character(), server = TRUE)
    })

    # Use the shared group editor and keep distinct orders for different metadata columns.
    order_input <- reactive({
      req(group_levels())
      paste0("levels_", digest::digest(input$group_var, algo = "xxhash64"))
    })
    output$group_order_editor <- renderUI({
      values <- plot_order_levels(group_levels(), isolate(group_orders())[[input$group_var]])
      plot_order_editor(session$ns(order_input()), values)
    })
    observeEvent(input[[order_input()]], {
      draft <- parse_plot_order(input[[order_input()]], group_levels())
      if (length(draft$problems) || !setequal(draft$values, group_levels())) return()
      orders <- group_orders()
      orders[[input$group_var]] <- draft$values
      group_orders(orders)
    })
    observeEvent(input$reset_order, {
      orders <- group_orders()
      orders[[input$group_var]] <- NULL
      group_orders(orders)
      updateTextAreaInput(session, order_input(), value = paste(group_levels(), collapse = "\n"))
    })

    # Table indices refer to the original sample order, even after sorting or searching.
    register_sample_table(output, "samples", original, "38vh", function(widget) {
      data <- req(metadata())
      unknown <- taxa()$unclassified
      if (!is.null(unknown)) {
        data <- data.frame(SampleID = data$SampleID, "Unclassified (%)" = unknown[data$SampleID],
                           data[-1L], check.names = FALSE)
      }
      widget(data, selection = list(mode = "multiple", selected = isolate(selected()), target = "row"))
    })
    observeEvent(input$samples_rows_selected, {
      selected(intersect(seq_len(NROW(original())), as.integer(input$samples_rows_selected)))
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    proxy <- DT::dataTableProxy("samples", session = session)
    select_rows <- function(rows) {
      selected(sort(rows))
      DT::selectRows(proxy, selected())
    }
    observeEvent(input$all, select_rows(seq_len(nrow(req(metadata())))))
    observeEvent(input$none, select_rows(integer()))
    select_groups <- function(include) {
      if (!length(input$levels)) return(showNotification("Select one or more group values.", type = "warning"))
      values <- req(metadata())[[req(input$group_var)]]
      rows <- which(as.character(values) %in% input$levels)
      select_rows(if (include) union(selected(), rows) else setdiff(selected(), rows))
    }
    observeEvent(input$include, select_groups(TRUE))
    observeEvent(input$exclude, select_groups(FALSE))

    plot_order <- reactive({
      data <- req(metadata())
      spec <- if (isTRUE(input$order_by %in% names(data))) list(mode = "metadata", values = input$order_by)
      list(samples = resolve_sample_plot_order(data, spec, group_orders()), groups = group_orders())
    })
    selected_ids <- reactive({
      ids <- req(metadata())$SampleID[selected()]
      plot_order_levels(ids, plot_order()$samples)
    })
    selected_metadata <- reactive({
      ids <- selected_ids()
      req(length(ids) > 0L)
      metadata()[ids, , drop = FALSE]
    })
    tax_data <- reactive({
      data <- req(taxa())
      req(input$rank, input$rank %in% names(data$abundance))
      shotgun_rank_data(data, input$rank, selected_metadata(), isTRUE(input$renormalize))
    })
    fn_data <- reactive({
      pathway_data(req(functions()), selected_metadata(), isTRUE(input$fn_percent), input$module_type,
                   # Ignore a level of the previous dataset until the browser confirms the reset.
                   if (isTRUE(input$fn_level %in% functions()$hierarchy$levels)) input$fn_level else "")
    })
    prepared <- reactive(if (functional()) fn_data() else tax_data())
    output$has_samples <- reactive(length(selected_ids()) > 0L)
    outputOptions(output, "has_samples", suspendWhenHidden = FALSE)
    output$summary <- renderUI({
      req(profile())
      div(class = "sg-summary",
          strong(paste(c(taxa()$source, functions()$source), collapse = " + ")),
          " | ", length(selected_ids()), " of ", nrow(metadata()), " samples selected. ",
          if (both()) "Sample selection, metadata and order apply to both profiles.")
    })
    output$preview_note <- renderUI({
      if (!length(selected_ids())) return(p("Select samples to preview or download data."))
      data <- prepared()
      if (functional()) return(p(class = "sg-info", data$unit, " | ", nrow(data$abundance),
        " features. Showing up to 10 rows and 8 samples. Zero-total samples: ",
        sum(colSums(data$abundance, na.rm = TRUE) == 0), ".", function_grouping_note(data$grouping)))
      missing <- sum(is.na(data$abundance[1, ]))
      tagList(
        p(class = "sg-info", sprintf("%s  \u00b7  %d taxa. Preview limited to 10 rows and 8 samples. Downloads include all selected data.",
                                     data$rank, nrow(data$abundance))),
        if (missing) p(class = "sg-info", sprintf("Samples with no classified abundance at this rank (%d) are shown as NA.", missing))
      )
    })
    output$preview <- DT::renderDT({
      validate(need(length(selected_ids()) > 0L, ""))
      data <- prepared()
      preview <- shotgun_abundance_table(data, preview = TRUE)
      preview[[1L]] <- sub("^.*\\|", "", preview[[1L]])
      preview[-1L] <- lapply(preview[-1L], function(x) ifelse(is.na(x), "NA", sprintf("%.7g", x)))
      DT::datatable(preview, rownames = FALSE, selection = "none",
                    options = list(dom = "t", scrollX = TRUE, ordering = FALSE, paging = FALSE))
    }, server = FALSE)

    write_table <- function(data, file, quote = TRUE) {
      write.table(data, file, sep = "\t", quote = quote, row.names = FALSE, fileEncoding = "UTF-8", qmethod = "double")
    }
    output$meteor <- reactive(capabilities()$original_msp)
    outputOptions(output, "meteor", suspendWhenHidden = FALSE)
    output$raw_msp <- downloadHandler(
      filename = function() "original_msp.tsv",
      content = function(file) {
        m <- req(taxa()$original)[, selected_ids(), drop = FALSE]
        write_table(data.frame(msp_name = rownames(m), m, check.names = FALSE), file, quote = FALSE)
      })
    output$download_profile <- downloadHandler(
      filename = function() if (functional()) {
        prefix <- if (prepared()$source == "Meteor2") functions()$kind else "pathway"
        if (!is.null(prepared()$grouping)) prefix <- paste0(prefix, "_", prepared()$grouping$level)
        paste0(prefix, if (prepared()$renormalized) "_percent.tsv" else "_abundance.tsv")
      } else paste0(if (prepared()$source == "Meteor2") "meteor_percent_" else "metaphlan_", prepared()$rank, if (prepared()$renormalized) "_rescaled", ".tsv"),
      content = function(file) write_table(shotgun_abundance_table(prepared()), file, quote = FALSE)
    )
    output$download_samples <- downloadHandler(
      filename = function() "shotgun_metadata.tsv",
      content = function(file) write_table(selected_metadata(), file)
    )
    apply_metadata_column <- function(column, values) {
      updated <- req(metadata())
      updated[[column]] <- unname(values[updated$SampleID])
      edits(updated)
    }
    list(tax_data = tax_data, fn_data = fn_data, metadata = metadata,
         selected_ids = selected_ids, plot_order = plot_order, apply_metadata_column = apply_metadata_column)
  })
}
