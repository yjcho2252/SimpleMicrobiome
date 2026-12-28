mod_shotgun_fileload_ui <- function(id) {
  ns <- NS(id)
  # Reuse the 16S upload rows, including the label and control widths.
  input_row <- function(key, label, control) {
    div(class = "file-input-row",
        tags$label(`for` = ns(key), class = "file-input-label", label),
        div(class = "file-input-control", control))
  }
  upload <- function(key, label, accept = c(".tsv", ".txt", ".xz")) {
    input_row(key, label, fileInput(ns(key), NULL, accept = accept))
  }
  div(class = "shotgun-page sg-load",
    fileload_assets(),
    tags$head(tags$style(HTML("
      .shotgun-page { padding-block: 16px 32px; }
      .shotgun-page h3 { margin: 0 0 6px; }
      .shotgun-page:not(.sg-load) h4 { margin: 0 0 14px; }
      .shotgun-page .well { background: #f6f8fa; padding: 18px; border: 1px solid #dde4eb;
        border-radius: 8px; margin-bottom: 16px; }
      .shotgun-page .sg-actions { display: flex; align-items: center; gap: 8px; flex-wrap: wrap; }
      .shotgun-page .sg-info { overflow-wrap: anywhere; }
      .shotgun-page .sg-title { display: flex; align-items: center;
        justify-content: space-between; gap: 12px; flex-wrap: wrap; margin-bottom: 16px; }
      .shotgun-page .sg-summary { padding: 12px 16px; background: #edf8f5;
        border-left: 4px solid #15745f; margin-bottom: 16px; overflow-wrap: anywhere; }
      .shotgun-page .sg-summary strong { color: #115e50; }
      .shotgun-page .sg-summary p:last-child { margin-bottom: 0; }
      .shotgun-page .sg-steps { padding-left: 18px; margin-bottom: 0; }
      .shotgun-page .sg-steps li { margin-bottom: 8px; }
      .shotgun-page .form-group { max-width: 100%; }
      .shotgun-page details > summary { margin-bottom: 10px; }
      .sg-load.shotgun-page { padding-top: 0; max-width: 1170px; }
      .sg-load .sg-profiles { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 0 30px; }
      .sg-load .sg-section { container-type: inline-size; min-width: 0; }
      .sg-load .sg-profiles .sg-section { border-top: 1px solid #dde4eb; padding-top: 10px; }
      .sg-load .file-input-control { flex: 0 1 360px; min-width: 0; }
      .sg-load .btn-primary { padding: 3px 8px; }
      @container (max-width: 509px) {
        .sg-load .file-input-row { flex-direction: column; gap: 4px; }
        .sg-load .file-input-label { flex: none; height: auto; transform: none; width: 100%; }
        .sg-load .file-input-control { flex: none; width: min(100%, 360px); }
      }
      @media (max-width: 767px) { .sg-load .sg-profiles { grid-template-columns: minmax(0, 1fr); } }
    "))),
    fileload_heading(conditionalPanel("output.app_ready", ns = ns,
      fileload_session_controls(ns, mode = "shotgun"))),
    conditionalPanel("!output.app_ready", ns = ns, fileload_starting()),
    div(class = "sg-section",
      upload("metadata_file", "Metadata Table", c(".tsv", ".csv", ".txt", ".xlsx", ".xls"))
    ),
    div(class = "sg-profiles",
      div(class = "sg-section",
        checkboxInput(ns("use_taxa"), "Taxonomic profile", TRUE),
        conditionalPanel("input.use_taxa", ns = ns,
          input_row("tax_source", "Analysis tool", selectInput(ns("tax_source"), NULL, c("MetaPhlAn 4" = "default", "Meteor2" = "meteor"), width = "100%")),
          upload("tax_file", "Merged taxonomic abundance"),
          conditionalPanel("input.tax_source === 'meteor'", ns = ns,
            upload("tax_side", "MSP taxonomy (optional)"))
        )
      ),
      div(class = "sg-section",
        checkboxInput(ns("use_function"), "Functional profile", TRUE),
        conditionalPanel("input.use_function", ns = ns,
          input_row("fn_source", "Analysis tool", selectInput(ns("fn_source"), NULL, c("HUMAnN 3" = "default", "Meteor2" = "meteor"), width = "100%")),
          conditionalPanel("input.fn_source === 'meteor'", ns = ns,
            input_row("kind", "Merged table", selectInput(ns("kind"), NULL, choices = meteor_function_types, width = "100%"))),
          upload("fn_file", "Merged functional abundance"),
          conditionalPanel("input.fn_source === 'meteor' && input.kind === 'modules'", ns = ns,
            upload("fn_side", "Module definitions (optional)")),
          upload("fn_hierarchy", "Functional hierarchy (optional)", c(".tsv", ".txt", ".gz", ".xz"))
        )
      )
    ),
    conditionalPanel("output.app_ready && (input.use_taxa || input.use_function)", ns = ns,
      fileload_actions(ns, ready = TRUE, example_id = "example",
        actionButton(ns("load"), "Validate and load", icon = icon("check"), class = "btn-primary btn-sm")
      )
    ),
    fileload_requirements(
      tags$li("Select one or both profiles. Examples use the selected tools and table types."),
      tags$li("Metadata (.tsv, .csv, .txt, .xlsx or .xls) must start with SampleID. Match every sample exactly once. Excel uses the first sheet."),
      tags$li(
        conditionalPanel("input.use_taxa", ns = ns,
          conditionalPanel("input.tax_source !== 'meteor'", ns = ns,
            "MetaPhlAn requires a merged percentage table with clade_name, full clade paths and the database line."),
          conditionalPanel("input.tax_source === 'meteor'", ns = ns,
            "Use *_msp.tsv with msp_name first. Add *_msp_taxonomy.tsv for higher ranks.")),
        conditionalPanel("input.use_function", ns = ns,
          conditionalPanel("input.fn_source !== 'meteor'", ns = ns,
            "HUMAnN requires # Pathway abundance. Include pathway|species rows for contribution plots."),
          conditionalPanel("input.fn_source === 'meteor'", ns = ns,
            "Use mod_id for modules or annotation for KEGG and dbCAN. Match the sum type to the filename."),
          "A functional hierarchy lists feature IDs, then one column per higher level."),
        conditionalPanel("!input.use_taxa && !input.use_function", ns = ns,
          "Choose a profile before loading or downloading examples.")
      ),
      footer = p(style = "margin: 6px 0 0;", "Changing inputs clears shotgun edits. Reset All restarts the app.")
    ),
    uiOutput(ns("status"), role = "status")
  )
}

shotgun_summary <- function(data) {
  capabilities <- shotgun_capabilities(data)
  hierarchy <- if (!is.null(data$hierarchy)) p(sprintf("Functional hierarchy: %d of %d features matched. Levels: %s",
    length(unique(data$hierarchy$feature)), nrow(data$pathways), paste(data$hierarchy$levels, collapse = ", ")))
  if (identical(data$source, "Meteor2")) return(div(class = "sg-summary",
    p(strong(data$label), " | Meteor2 | ", nrow(data$metadata), " samples"),
    if (capabilities$taxonomic) p(nrow(data$original), " MSPs. Available ranks: ", paste(capabilities$ranks, collapse = ", "))
    else p(data$kind, " | ", nrow(data$pathways), " features. MSP contributions unavailable from aggregate tables."),
    hierarchy
  ))
  if (capabilities$functional) return(div(class = "sg-summary",
    p(strong(data$label), " | ", nrow(data$metadata), " samples"),
    p(nrow(data$pathways), " community pathways. Stored separately: ",
      nrow(data$contributions), " stratified rows and ", nrow(data$special), " special rows."),
    hierarchy
  ))
  counts <- vapply(data$abundance, nrow, integer(1))
  unknown <- data$unclassified
  div(class = "sg-summary",
    p(strong(sprintf("%s loaded  \u00b7  %d samples", data$label, nrow(data$metadata)))),
    p("Database  ", if (is.na(data$database_version)) "Not reported" else data$database_version),
    p(paste(names(counts), counts, collapse = "  \u00b7  ")),
    p("Unclassified  ", if (is.null(unknown)) "Not reported" else
        sprintf("%.2f%% to %.2f%%", min(unknown), max(unknown)))
  )
}

# Validate every selected table before publishing a new dataset to the session.
load_shotgun_dataset <- function(metadata_file, tax_file = NULL, fn_file = NULL,
                                 tax_source = "default", fn_source = "default",
                                 tax_side = NULL, fn_side = NULL, fn_hierarchy = NULL, kind = "modules") {
  if (is.null(tax_file) && is.null(fn_file)) stop("Select at least one profile.", call. = FALSE)
  if (is.null(metadata_file)) stop("Choose sample metadata.", call. = FALSE)
  metadata <- read_shotgun_metadata(metadata_file$datapath, metadata_file$name)
  taxa <- functional <- NULL
  if (!is.null(tax_file)) {
    taxa <- if (identical(tax_source, "meteor")) {
      import_meteor_msp(tax_file$datapath, metadata, taxonomy_path = tax_side$datapath)
    } else import_metaphlan(tax_file$datapath, metadata)
    taxa$label <- tax_file$name
  }
  if (!is.null(fn_file)) {
    functional <- if (identical(fn_source, "meteor")) {
      import_meteor_function(fn_file$datapath, metadata, kind = kind,
                             definition_path = fn_side$datapath, filename = fn_file$name)
    } else import_humann(fn_file$datapath, metadata)
    functional$label <- fn_file$name
    if (!is.null(fn_hierarchy)) {
      functional$hierarchy <- import_function_hierarchy(fn_hierarchy$datapath, rownames(functional$pathways))
    }
  }
  # Each importer has checked the full ID set. All downstream subsets use IDs.
  list(taxa = taxa, functional = functional,
       metadata = if (is.null(taxa)) functional$metadata else taxa$metadata)
}

mod_shotgun_fileload_server <- function(id, on_continue, app_ready = function() TRUE) {
  moduleServer(id, function(input, output, session) {
    profile <- reactiveVal(NULL)
    error <- reactiveVal(NULL)
    example_dir <- file.path(getOption("simplemicrobiome_app_dir", "."), "sample", "shotgun")
    example_file <- function(name) list(name = name, datapath = file.path(example_dir, name))
    tax_name <- reactive(if (identical(input$tax_source, "meteor")) "demo_msp.tsv" else "merged_abundance_table.tsv")
    fn_name <- reactive({
      if (!identical(input$fn_source, "meteor")) return("merged_pathabundance.tsv")
      req(input$kind, length(input$kind) == 1L, input$kind %in% unname(meteor_function_types))
      paste0("demo_", input$kind, ".tsv")
    })
    output$download_example <- downloadHandler(
      filename = "simplemicrobiome_shotgun_example.zip",
      content = function(file) {
        taxa <- isTRUE(input$use_taxa)
        functions <- isTRUE(input$use_function)
        req(taxa || functions)
        files <- c("metadata.tsv",
                   if (taxa) tax_name(),
                   if (taxa && identical(input$tax_source, "meteor")) "demo_msp_taxonomy.tsv",
                   if (functions) c(fn_name(), "demo_function_hierarchy.tsv"),
                   if (functions && identical(input$fn_source, "meteor") &&
                       identical(input$kind, "modules")) "demo_modules_definition.tsv")
        paths <- file.path(example_dir, files)
        if (!all(file.exists(paths)) || utils::zip(file, paths, flags = "-j9Xq") != 0L)
          stop("Could not create the example archive. Check the sample files and zip installation.")
      }
    )

    snapshot <- reactiveVal(NULL)
    selection <- reactive(list(use_taxa = isTRUE(input$use_taxa), use_function = isTRUE(input$use_function),
                               tax_source = if (is.null(input$tax_source)) "default" else input$tax_source,
                               fn_source = if (is.null(input$fn_source)) "default" else input$fn_source,
                               kind = if (is.null(input$kind)) "modules" else input$kind))
    clear_inputs <- function() {
      profile(NULL)
      snapshot(NULL)
      error(NULL)
    }
    observeEvent(list(input$metadata_file, input$tax_file, input$fn_file, input$tax_side, input$fn_side,
                      input$fn_hierarchy),
                 clear_inputs(), priority = 100, ignoreInit = TRUE)
    observeEvent(selection(), {
      # Restoring the tool selectors also sends a change event back from the browser.
      if (!identical(snapshot()$selection, selection())) clear_inputs()
    }, priority = 100, ignoreInit = TRUE)

    output$save_session_button <- renderUI(fileload_save_button(!is.null(profile())))
    output$save_session <- downloadHandler(
      filename = "SimpleMicrobiome-shotgun.json", contentType = "application/json",
      content = function(file) {
        state <- req(snapshot())
        if (is.null(state$archive)) write_shotgun_session(state$inputs, file)
        else if (!file.copy(state$archive, file, overwrite = TRUE)) stop("Cannot save session.")
      }
    )
    outputOptions(output, "save_session", suspendWhenHidden = FALSE)
    # Flush the shared progress message before parsing the input files.
    busy <- reactiveVal(FALSE)
    output$app_ready <- reactive(isTRUE(app_ready()))
    outputOptions(output, "app_ready", suspendWhenHidden = FALSE)
    prepare <- function(task) {
      req(isTRUE(app_ready()), !busy())
      busy(TRUE)
      session$onFlushed(function() {
        on.exit(busy(FALSE), add = TRUE)
        isolate(task())
      }, once = TRUE)
    }
    restore <- function() {
      archive <- input$session_file$datapath
      restored <- tryCatch(read_shotgun_session(archive), error = function(e) {
        showNotification(paste("Session load failed.", conditionMessage(e)), type = "error")
        NULL
      })
      if (is.null(restored)) return()
      dataset <- restored$dataset
      choices <- c(list(use_taxa = !is.null(dataset$taxa), use_function = !is.null(dataset$functional)),
                   restored$settings)
      snapshot(list(archive = archive, selection = choices))
      error(NULL)
      profile(dataset)
      updateCheckboxInput(session, "use_taxa", value = choices$use_taxa)
      updateCheckboxInput(session, "use_function", value = choices$use_function)
      for (key in names(restored$settings)) updateSelectInput(session, key, selected = choices[[key]])
      showNotification("Session loaded.", type = "message")
    }
    observeEvent(input$session_file, prepare(restore))

    load_tables <- function(example) {
      clear_inputs()
      result <- tryCatch({
        get_file <- function(file, name, description) {
          if (example) return(example_file(name))
          if (is.null(file)) stop("Choose the ", description, " file.", call. = FALSE)
          file
        }
        choices <- selection()
        inputs <- list(
          metadata_file = if (example) example_file("metadata.tsv") else input$metadata_file,
          tax_file = if (choices$use_taxa) get_file(input$tax_file, tax_name(), "taxonomic abundance"),
          fn_file = if (choices$use_function) get_file(input$fn_file, fn_name(), "functional abundance"),
          tax_source = choices$tax_source, fn_source = choices$fn_source, kind = choices$kind,
          tax_side = if (choices$use_taxa && choices$tax_source == "meteor") {
            if (example) example_file("demo_msp_taxonomy.tsv") else input$tax_side
          },
          fn_side = if (choices$use_function && choices$fn_source == "meteor" && choices$kind == "modules") {
            if (example) example_file("demo_modules_definition.tsv") else input$fn_side
          },
          fn_hierarchy = if (choices$use_function) {
            if (example) example_file("demo_function_hierarchy.tsv") else input$fn_hierarchy
          }
        )
        dataset <- do.call(load_shotgun_dataset, inputs)
        snapshot(list(inputs = inputs, selection = choices))
        dataset
      }, error = function(e) {
        error(conditionMessage(e))
        NULL
      })
      profile(result)
    }
    observeEvent(input$load, prepare(function() load_tables(FALSE)))
    observeEvent(input$example, prepare(function() load_tables(TRUE)))
    output$status <- renderUI({
      req(isTRUE(app_ready()))
      x <- profile()
      choices <- selection()
      waiting <- if (!choices$use_taxa && !choices$use_function) {
        "Select at least one profile."
      } else if (!is.null(input$metadata_file) && (!choices$use_taxa || !is.null(input$tax_file)) &&
                 (!choices$use_function || !is.null(input$fn_file))) {
        "Files selected. Choose Validate and load."
      }
      tagList(
        fileload_status(session$ns, busy(), !is.null(x), error(), waiting),
        if (!busy() && !is.null(x)) tags$details(
          tags$summary("Loaded profile details"),
          if (!is.null(x$taxa)) shotgun_summary(x$taxa),
          if (!is.null(x$functional)) shotgun_summary(x$functional)
        )
      )
    })
    observeEvent(input$next_step, {
      req(!busy(), profile())
      on_continue()
    })
    profile
  })
}
