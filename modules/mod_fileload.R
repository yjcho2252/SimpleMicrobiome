## UI
# Both loaders use the same session controls and upload rows.
fileload_assets <- function() {
  tagList(
    tags$script(src = "fileload-session.js", defer = NA),
    tags$style(HTML("
      .file-input-row {
        display: flex;
        align-items: flex-start;
        gap: 10px;
        margin-bottom: 6px;
        justify-content: flex-start;
      }
      .file-input-label {
        flex: 0 0 200px;
        width: 200px;
        height: 38px;
        display: flex;
        align-items: center;
        margin: 0;
        line-height: 1.25;
        transform: translateY(-3px);
      }
      .file-input-control {
        flex: 0 0 360px;
        width: 360px;
      }
      .file-input-control .shiny-input-container,
      .file-input-control .form-group,
      .file-input-control .input-group {
        margin-bottom: 0 !important;
      }
      .file-input-control .shiny-file-input-progress {
        display: none !important;
      }
      .shiny-file-input-progress {
        display: none !important;
      }
      .file-input-control .input-group-btn .btn,
      .file-input-control .input-group .form-control {
        height: 34px;
        line-height: 1.2;
      }
      .file-input-control .input-group-btn .btn {
        display: inline-flex;
        align-items: center;
      }
      .file-input-control .input-group .form-control {
        padding-top: 6px;
        padding-bottom: 6px;
      }
      .fileload-waiting {
        display: inline-flex;
        align-items: center;
        gap: 8px;
      }
      .fileload-input-heading,
      .fileload-session-actions {
        display: flex;
        align-items: center;
        flex-wrap: wrap;
        gap: 8px;
      }
      .fileload-input-heading {
        gap: 8px 16px;
        margin: 10px 0;
      }
      .fileload-input-heading h4 {
        margin: 0;
      }
      .fileload-controls { min-width: 0; }
      .shiny-html-output.fileload-controls-output.recalculating { opacity: 1; }
      .fileload-starting {
        display: inline-block;
        max-width: 100%;
        margin-bottom: 12px;
        padding: 8px 12px;
        border: 1px solid #64748b;
        border-radius: 4px;
        background: #fff;
        color: #172033;
      }
      .fileload-starting p { margin: 4px 0 0; }
      .fileload-controls .btn-file:has(input:disabled) {
        opacity: 0.65;
        pointer-events: none;
      }
      .fileload-spinner {
        display: inline-flex;
        align-items: center;
        justify-content: center;
        width: 14px;
        height: 14px;
        color: #c57f00;
        transform-origin: 50% 50%;
      }
      .fileload-spinner.is-running {
        animation: fileload-spin 0.9s linear infinite;
      }
      @keyframes fileload-spin {
        from {
          transform: rotate(0deg);
        }
        to {
          transform: rotate(360deg);
        }
      }
    "))
  )
}

mod_fileload_ui <- function(id) {
  ns <- NS(id)
  converter_url <- Sys.getenv("CONVERTER_APP_URL", "https://simplemicrobiome.mglab.org/convert/ui")
  tagList(
    fileload_assets(),
    htmltools::tagAppendChild(
      uiOutput(ns("loading_controls"), class = "fileload-controls-output"),
      fileload_controls_ui(ns)
    ),
    fileload_requirements(
      tags$li("ASV/OTU Abundance Matrix (.tsv, .csv, .txt, or table.qza)"),
      tags$li("Taxonomy table (.tsv, .csv, .txt, or taxonomy.qza)"),
      tags$li("Metadata table (.tsv, .csv, .txt, .xlsx, or .xls). For Excel, the first worksheet is used."),
      tags$li("In the metadata table, use SampleID as the first column header. Store IDs with leading zeros as text in Excel."),
      footer = tags$p(
        tagList(
          "Uploaded QZA files are sent to the configured Converter service. To convert them separately and upload TSV files instead, use the ",
          tags$a(
            href = converter_url,
            target = "_blank",
            rel = "noopener noreferrer",
            "QZA Converter"
          ),
          ""
        ),
        style = "margin: 6px 0 0 0;"
      )
    ),
    uiOutput(ns("load_status"), role = "status")
  )
}

fileload_starting <- function() {
  div(
    class = "fileload-starting", role = "status",
    span(
      class = "fileload-waiting",
      span(icon("circle-notch"), class = "fileload-spinner is-running", `aria-hidden` = "true"),
      strong("Starting SimpleMicrobiome...")
    ),
    p("Please wait. Data loading will be available when the app is ready.")
  )
}

fileload_status <- function(ns, busy, ready, error = NULL, waiting = NULL) {
  if (is.null(waiting)) waiting <- "Waiting for input files..."
  message <- if (busy || (!ready && is.null(error))) {
    span(
      class = "fileload-waiting",
      span(icon("circle-notch"), class = if (busy) "fileload-spinner is-running" else "fileload-spinner",
           `aria-hidden` = "true"),
      span(if (busy) "Preparing your data..." else waiting, style = "color: orange;")
    )
  } else if (ready) {
    return(div(
      style = "display: flex; flex-wrap: wrap; align-items: center; gap: 6px 12px; margin: 4px 0;",
      h5(span(icon("circle-check"), "Data loaded successfully.", style = "color: green; font-weight: bold;"),
         style = "margin: 0;"),
      actionButton(ns("next_step"), tagList("Continue to Preprocessing", icon("arrow-right")),
                   class = "btn-primary btn-sm")
    ))
  } else {
    span(error, style = "color: red; font-weight: bold; white-space: pre-line;")
  }
  h5(message, style = "margin-top: 2px; margin-bottom: 0;")
}

fileload_heading <- function(...) {
  div(class = "fileload-input-heading", style = "min-height: 30px;", h4(icon("upload"), "Data Input"), ...)
}

fileload_session_controls <- function(ns, ready = TRUE, mode = "amplicon") {
  div(
    class = "fileload-session-actions", `data-mode` = mode,
    `data-max-bytes` = sprintf("%.0f", getOption("shiny.maxRequestSize", 100 * 1024^2)),
    tags$button(type = "button", class = "btn btn-default btn-sm fileload-session-load",
                disabled = if (!ready) NA, icon("folder-open"), "Load Session"),
    uiOutput(ns("save_session_button"), inline = TRUE),
    tags$span(class = "fileload-session-status", role = "status"),
    tags$div(
      hidden = NA,
      downloadLink(ns("save_session"), "Session data", class = "fileload-session-data"),
      fileInput(ns("session_file"), "Session data", accept = ".json")
    )
  )
}

fileload_save_button <- function(ready) {
  tags$button(class = "btn btn-default btn-sm fileload-session-save", type = "button",
              disabled = if (!ready) NA, icon("save"), "Save Session")
}

fileload_requirements <- function(..., footer = NULL) {
  div(class = "input-requirements", style = "margin: 6px 0 8px;",
      tags$strong("Input file requirements"),
      tags$ul(style = "margin: 4px 0 0 18px; padding: 0;", ...), footer)
}

fileload_actions <- function(ns, ready, example_id = "load_example", ...) {
  example_download_style <- "padding: 3px 8px; min-width: 145px; white-space: nowrap; flex: 0 0 auto;"
  div(
    style = "display: flex; align-items: center; gap: 6px; flex-wrap: wrap; margin-bottom: 4px;",
    actionButton(
      ns(example_id),
      "Load Example",
      icon = icon("flask"),
      class = "btn btn-info btn-sm",
      disabled = !ready,
      style = "padding: 3px 8px; min-width: 115px; white-space: nowrap; flex: 0 0 auto;"
    ),
    if (ready) {
      downloadButton(ns("download_example"), "Download Example",
                     class = "btn btn-secondary btn-sm", style = example_download_style)
    } else {
      tags$button(type = "button", disabled = NA, class = "btn btn-secondary btn-sm",
                  style = example_download_style, icon("download"), "Download Example")
    },
    actionButton(
      ns("reset_all_app"),
      "Reset All",
      icon = icon("rotate-left"),
      class = "btn btn-warning btn-sm",
      disabled = !ready,
      title = "Restart the app and clear all unsaved work in this session.",
      style = "padding: 3px 8px; min-width: 115px; white-space: nowrap; flex: 0 0 auto;"
    ),
    ...
  )
}

fileload_controls_ui <- function(ns, ready = FALSE, selected_example = "HMPV3V5") {
  fileload_input <- function(id, label, accept) {
    input <- fileInput(ns(id), label, accept = accept)
    if (ready) return(input)
    htmltools::tagQuery(input)$find(paste0("#", ns(id)))$addAttrs(disabled = "disabled")$allTags()
  }
  div(
    class = "fileload-controls",
    fileload_heading(fileload_session_controls(ns, ready = ready)),
    if (!ready) fileload_starting(),
    div(
      class = "file-input-row",
      tags$p("1. ASV/OTU Abundance Matrix", class = "file-input-label"),
      div(
        class = "file-input-control",
        fileload_input("otu_file", NULL, accept = c(".csv", ".tsv", ".txt", ".qza"))
      )
    ),
    div(
      class = "file-input-row",
      tags$p("2. Taxonomy Table", class = "file-input-label"),
      div(
        class = "file-input-control",
        fileload_input("tax_file", NULL, accept = c(".csv", ".tsv", ".txt", ".qza"))
      )
    ),
    div(
      class = "file-input-row",
      tags$p("3. Metadata Table", class = "file-input-label"),
      div(
        class = "file-input-control",
        fileload_input("meta_file", NULL, accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls"))
      )
    ),
    div(
      class = "file-input-row",
      tags$p("Example dataset", class = "file-input-label"),
      div(
        class = "file-input-control",
        selectInput(
          ns("example_dataset"),
          NULL,
          choices = c(
            "HMP V3-V5 body-site cohort" = "HMPV3V5",
            "SprockettTH multi-age fecal cohort" = "SprockettTH_subset",
            "Mock Community with Negative Controls" = "mock"
          ),
          selected = selected_example,
          width = "100%"
        )
      )
    ),
    fileload_actions(ns, ready)
  )
}

## Server
mod_fileload_server <- function(id, app_ready = function() TRUE) {
  moduleServer(id, function(input, output, session) {
    
    load_completed <- reactiveVal(FALSE) 
    load_error <- reactiveVal(NULL)
    load_in_progress <- reactiveVal(FALSE)
    example_files <- reactiveVal(NULL)
    ps_initial_val <- reactiveVal(NULL)

    output$loading_controls <- renderUI({
      selected <- isolate(input$example_dataset)
      fileload_controls_ui(session$ns, ready = isTRUE(app_ready()),
                           selected_example = if (is.null(selected)) "HMPV3V5" else selected)
    })
    outputOptions(output, "loading_controls", suspendWhenHidden = FALSE)

    example_sets <- list(
      HMPV3V5 = list(
        label = "HMP V3-V5 body-site cohort",
        dir = file.path(getwd(), "sample", "HMPV3V5"),
        files = c("1_ASV_table.txt", "2_taxonomy_table.txt", "3_metadata.txt")
      ),
      SprockettTH_subset = list(
        label = "SprockettTH multi-age fecal cohort",
        dir = file.path(getwd(), "sample", "SprockettTH_subset"),
        files = c("1_ASV_table.txt", "2_taxonomy_table.txt", "3_metadata.txt")
      ),
      mock = list(
        label = "Mock Community with Negative Controls",
        dir = file.path(getwd(), "sample", "mock"),
        files = c("1_ASV_table_mock.tsv", "2_taxonomy_table_mock.tsv", "3_metadata_mock.tsv")
      )
    )

    selected_example_set <- function() {
      selected <- input$example_dataset
      if (is.null(selected) || !selected %in% names(example_sets)) {
        selected <- "HMPV3V5"
      }
      example_sets[[selected]]
    }

    selected_example_paths <- function() {
      example_set <- selected_example_set()
      list(
        label = example_set$label,
        dir = example_set$dir,
        files = example_set$files,
        paths = file.path(example_set$dir, example_set$files)
      )
    }

    observeEvent(input$load_example, {
      req(isTRUE(app_ready()))
      example <- selected_example_paths()
      if (!dir.exists(example$dir)) {
        showNotification(
          paste0("Example load failed: sample folder was not found for ", example$label, "."),
          type = "error",
          duration = 8
        )
        return(NULL)
      }

      if (!all(file.exists(example$paths))) {
        showNotification(
          paste0("Example load failed: required files are missing for ", example$label, "."),
          type = "error",
          duration = 8
        )
        return(NULL)
      }

      example_files(list(
        otu_file = list(datapath = example$paths[[1]], name = basename(example$paths[[1]])),
        tax_file = list(datapath = example$paths[[2]], name = basename(example$paths[[2]])),
        meta_file = list(datapath = example$paths[[3]], name = basename(example$paths[[3]]))
      ))

      showNotification(
        paste0(example$label, " example files loaded!"),
        type = "message",
        duration = 3
      )
    })

    output$download_example <- downloadHandler(
      filename = function() {
        selected <- input$example_dataset
        if (is.null(selected) || !selected %in% names(example_sets)) {
          selected <- "HMPV3V5"
        }
        paste0("simplemicrobiome_", selected, "_example.zip")
      },
      content = function(file) {
        example <- selected_example_paths()
        if (!dir.exists(example$dir)) {
          stop(paste0("Example download failed: sample folder was not found for ", example$label, "."))
        }

        if (!all(file.exists(example$paths))) {
          stop(paste0("Example download failed: required files are missing for ", example$label, "."))
        }

        temp_export_dir <- file.path(tempdir(), paste0("example_data_", as.integer(Sys.time())))
        dir.create(temp_export_dir, recursive = TRUE, showWarnings = FALSE)
        file.copy(example$paths, temp_export_dir, overwrite = TRUE)

        old_wd <- getwd()
        on.exit(setwd(old_wd), add = TRUE)
        setwd(temp_export_dir)

        utils::zip(
          zipfile = file,
          files = example$files,
          flags = "-r9Xq"
        )
      }
    )
    
    is_qza_upload <- function(file_input) {
      identical(tolower(tools::file_ext(file_input$name)), "qza")
    }

    convert_qza <- function(file_input, is_otu) {
      base_url <- sub("/+$", "", trimws(Sys.getenv(
        "QIIME_CONVERTER_URL", "https://simplemicrobiome.mglab.org/convert"
      )))
      if (!nzchar(base_url)) stop("The QZA Converter service URL is not configured.")

      endpoint <- if (is_otu) "/convert/feature-table" else "/convert/taxonomy"
      upload <- curl::form_file(file_input$datapath, name = basename(file_input$name))
      request <- httr2::request(paste0(base_url, endpoint))
      request <- if (is_otu) {
        httr2::req_body_multipart(request, feature_table_qza = upload)
      } else {
        httr2::req_body_multipart(request, taxonomy_qza = upload)
      }
      httr2::req_perform(httr2::req_timeout(request, 300))
    }

    read_microbiome_file <- function(file_input, is_meta = FALSE, is_otu = FALSE) {
      if (is.null(file_input)) return(NULL)
      
      file_path <- file_input$datapath
      extension <- tolower(tools::file_ext(file_input$name))
      is_excel_metadata <- is_meta && extension %in% c("xlsx", "xls")
      
      data <- tryCatch({
        if (is_excel_metadata) {
          read_workbook <- if (extension == "xlsx") readxl::read_xlsx else readxl::read_xls
          parsed <- read_workbook(file_path, sheet = 1, col_types = "text",
                                  na = c("", "NA"), .name_repair = "minimal")
          if (nrow(parsed) == 0L || ncol(parsed) == 0L) return(NULL)
        } else {
          if (!is_meta && is_qza_upload(file_input)) {
            converted_path <- tempfile("qza_upload_", fileext = ".tsv")
            on.exit(unlink(converted_path), add = TRUE)
            response <- convert_qza(file_input, is_otu)
            writeBin(httr2::resp_body_raw(response), converted_path)
            file_path <- converted_path
          }
          data_content <- readLines(file_path, n = 5)
          if (length(data_content) < 2L) return(NULL)
          sep_val <- if (grepl("\t", data_content[2])) "\t" else ","
          read_columns <- function(col_types, n_max = Inf) {
            readr::read_delim(
              file_path,
              delim = sep_val,
              col_types = col_types,
              n_max = n_max,
              na = "NA",
              name_repair = "minimal",
              num_threads = 1L,
              lazy = FALSE,
              progress = FALSE
            )
          }
          character_columns <- readr::cols(.default = readr::col_character())
          if (is_otu) {
            column_count <- ncol(read_columns(character_columns, n_max = 0))
            otu_types <- paste0("c", strrep("d", max(0L, column_count - 1L)))
            parsed <- read_columns(otu_types)
          } else {
            parsed <- read_columns(character_columns)
          }
          if (nrow(readr::problems(parsed)) > 0L) {
            stop("The file contains invalid values or rows that do not match the header.")
          }
        }

        data_frame <- as.data.frame(parsed)
        if (!is_meta) {
          ids <- data_frame[[1L]]
          data_frame <- data_frame[-1L]
          rownames(data_frame) <- ids
        }
        # Preserve identifier text and infer the other columns from all rows.
        if (!is_otu) {
          value_columns <- seq_along(data_frame)
          if (is_meta) value_columns <- value_columns[-1L]
          data_frame[value_columns] <- lapply(
            data_frame[value_columns], utils::type.convert, as.is = TRUE
          )
        }
        data_frame
      }, error = function(e) {
        message(paste("File read failed:", file_input$name, "Error:", conditionMessage(e)))
        NULL
      })
      return(data)
    }
    
    build_phyloseq <- function(otu_df, tax_df, meta_df) {
      colnames(meta_df)[1] <- "SampleID"
      if (ncol(meta_df) == 1) {
        meta_df$Group <- "All"
        showNotification(
          "Metadata contains only SampleID. A default 'Group' column with value 'All' was added.",
          type = "warning",
          duration = 8
        )
      }
      rownames(meta_df) <- meta_df$SampleID

      otu <- otu_table(as.matrix(otu_df), taxa_are_rows = TRUE)
      tax <- tax_table(as.matrix(tax_df))
      meta <- sample_data(meta_df)

      ps <- phyloseq(otu, tax, meta)

      sample_keep <- sample_names(otu) %in% sample_names(meta)
      if (length(sample_keep) != nsamples(ps)) {
        stop(sprintf(
          paste0(
            "Length mismatch before prune_samples: ",
            "length(sample_names(otu) %%in%% sample_names(meta)) = %d, ",
            "nsamples(ps) = %d, ",
            "length(sample_names(otu)) = %d, ",
            "length(sample_names(meta)) = %d"
          ),
          length(sample_keep),
          nsamples(ps),
          length(sample_names(otu)),
          length(sample_names(meta))
        ))
      }
      ps <- prune_samples(sample_keep, ps)

      taxa_keep <- taxa_names(otu) %in% taxa_names(tax)
      if (length(taxa_keep) != ntaxa(ps)) {
        stop(sprintf(
          paste0(
            "Length mismatch before prune_taxa: ",
            "length(taxa_names(otu) %%in%% taxa_names(tax)) = %d, ",
            "ntaxa(ps) = %d, ",
            "length(taxa_names(otu)) = %d, ",
            "length(taxa_names(tax)) = %d"
          ),
          length(taxa_keep),
          ntaxa(ps),
          length(taxa_names(otu)),
          length(taxa_names(tax))
        ))
      }
      ps <- prune_taxa(taxa_keep, ps)
      ps <- prune_taxa(taxa_sums(ps) > 0, ps)
      ps <- prune_samples(sample_sums(ps) > 0, ps)

      if (ntaxa(ps) == 0) {
        stop("No valid taxa found. Check ASV/Taxonomy ID matching. (0 taxa)")
      }
      if (nsamples(ps) == 0) {
        stop("No valid samples found. Check Sample ID matching. (0 samples)")
      }

      ps
    }

    session_table <- function(data) {
      list(
        rows = rownames(data), names = names(data),
        types = unname(vapply(data, typeof, character(1))),
        columns = unname(as.list(data))
      )
    }

    restore_table <- function(table, name) {
      valid <- is.list(table) &&
        is.character(table$rows) && length(table$rows) > 0L &&
        !anyNA(table$rows) && !anyDuplicated(table$rows) &&
        is.character(table$names) && length(table$names) > 0L &&
        !anyNA(table$names) &&
        length(table$types) == length(table$names) &&
        all(table$types %in% c("logical", "integer", "double", "character")) &&
        is.list(table$columns) && length(table$columns) == length(table$names) &&
        all(vapply(table$columns, function(column) {
          is.atomic(column) && !is.null(column) && length(column) == length(table$rows)
        }, logical(1)))
      if (!valid) stop("Invalid ", name, " table in the session file.", call. = FALSE)

      columns <- Map(function(column, type) as.vector(column, mode = type),
                     table$columns, table$types)
      structure(columns, names = table$names, row.names = table$rows, class = "data.frame")
    }

    output$save_session_button <- renderUI({
      fileload_save_button(load_completed())
    })

    output$save_session <- downloadHandler(
      filename = function() paste0("SimpleMicrobiome-session-", Sys.Date(), ".json"),
      contentType = "application/json",
      content = function(file) {
        ps <- req(ps_initial_val())
        jsonlite::write_json(
          list(
            format = "SimpleMicrobiome", version = 1L,
            otu = session_table(as.data.frame(as(otu_table(ps), "matrix"))),
            taxonomy = session_table(as.data.frame(as(tax_table(ps), "matrix"))),
            metadata = session_table(as(sample_data(ps), "data.frame"))
          ),
          path = file, digits = NA, na = "null"
        )
      }
    )

    outputOptions(output, "save_session", suspendWhenHidden = FALSE)

    observeEvent(input$session_file, {
      req(isTRUE(app_ready()))
      upload <- input$session_file
      load_in_progress(TRUE)
      session$onFlushed(function() {
        if (!isolate(load_in_progress())) return()
        on.exit(load_in_progress(FALSE), add = TRUE)
        ps <- tryCatch({
          saved <- jsonlite::read_json(upload$datapath, simplifyVector = TRUE,
                                       simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
          if (!is.list(saved) || !identical(saved$format, "SimpleMicrobiome") ||
              !identical(saved$version, 1L)) {
            stop("Unsupported SimpleMicrobiome session file.", call. = FALSE)
          }
          otu <- restore_table(saved$otu, "feature")
          taxonomy <- restore_table(saved$taxonomy, "taxonomy")
          metadata <- restore_table(saved$metadata, "metadata")
          if (!all(vapply(otu, is.numeric, logical(1))) || !identical(names(metadata)[1L], "SampleID")) {
            stop("The session contains invalid abundances or sample identifiers.", call. = FALSE)
          }
          build_phyloseq(otu, taxonomy, metadata)
        }, error = function(e) {
          showNotification(paste("Session load failed.", conditionMessage(e)),
                           type = "error", duration = 10)
          NULL
        })
        if (is.null(ps)) return()

        ps_initial_val(ps)
        load_completed(TRUE)
        load_error(NULL)
        showNotification("Session loaded.", type = "message")
      }, once = TRUE)
    })

    observeEvent(list(
      input$otu_file,
      input$tax_file,
      input$meta_file,
      example_files()
    ), {
      req(isTRUE(app_ready()))
      # Reset all downstream analyses immediately when any file selection changes.
      ps_initial_val(NULL)
      load_completed(FALSE)
      load_error(NULL)
      load_in_progress(FALSE)

      has_manual_input <- !is.null(input$otu_file) || !is.null(input$tax_file) || !is.null(input$meta_file)
      selected_files <- if (isTRUE(has_manual_input)) NULL else example_files()

      otu_input <- if (!is.null(input$otu_file)) input$otu_file else if (!is.null(selected_files)) selected_files$otu_file else NULL
      tax_input <- if (!is.null(input$tax_file)) input$tax_file else if (!is.null(selected_files)) selected_files$tax_file else NULL
      meta_input <- if (!is.null(input$meta_file)) input$meta_file else if (!is.null(selected_files)) selected_files$meta_file else NULL

      if (is.null(otu_input) || is.null(tax_input) || is.null(meta_input)) {
        return(NULL)
      }

      load_in_progress(TRUE)
      session$onFlushed(function() {
        if (!isolate(load_in_progress())) return()
        on.exit(load_in_progress(FALSE), add = TRUE)

        otu_df <- read_microbiome_file(otu_input, is_otu = TRUE)
        if (is.null(otu_df)) {
          error_message <- if (is_qza_upload(otu_input)) {
            "Feature table QZA could not be converted or read. Check that the file is a QIIME 2 feature table, or upload its TSV export."
          } else {
            "OTU file read error: Check the ASV/OTU abundance matrix format, delimiter, and row names. Please re-upload the OTU file."
          }
          load_error(error_message)
          showNotification(error_message, type = "error", duration = 10)
          return(NULL)
        }

        tax_df <- read_microbiome_file(tax_input)
        if (is.null(tax_df)) {
          error_message <- if (is_qza_upload(tax_input)) {
            "Taxonomy QZA could not be converted or read. Check that the file is a QIIME 2 taxonomy artifact, or upload its TSV export."
          } else {
            "Taxonomy file read error: Check the taxonomy table format, delimiter, and row names. Please re-upload the taxonomy file."
          }
          load_error(error_message)
          showNotification(error_message, type = "error", duration = 10)
          return(NULL)
        }

        meta_df <- read_microbiome_file(meta_input, is_meta = TRUE)
        if (is.null(meta_df)) {
          error_message <- "Metadata file read error: Upload a TSV, CSV, TXT, XLSX, or XLS table with a header and at least one sample. For Excel, put the metadata on the first worksheet."
          load_error(error_message)
          showNotification(error_message, type = "error", duration = 10)
          return(NULL)
        }

        ps <- tryCatch({
          build_phyloseq(otu_df, tax_df, meta_df)
        }, error = function(e) {
          error_message <- paste0(
            "Data construction error while building the phyloseq object: ",
            conditionMessage(e),
            "\nPlease correct the file contents and re-upload the files."
          )
          load_error(error_message)
          showNotification(
            error_message,
            type = "error",
            duration = 10
          )
          NULL
        })

        if (!is.null(ps)) {
          ps_initial_val(ps)
          load_completed(TRUE)
          load_error(NULL)
        }
      }, once = TRUE)
    }, ignoreInit = TRUE)

    ps_obj_initial <- reactive({
      ps_initial_val()
    })
    
    meta_vars <- reactive({
      req(ps_obj_initial())
      colnames(sample_data(ps_obj_initial()))
    })
    
    output$load_status <- renderUI({
      req(isTRUE(app_ready()))
      fileload_status(session$ns, load_in_progress(), load_completed(), load_error())
    })

    list(
      ps_initial = ps_obj_initial,
      meta_vars = meta_vars,
      load_completed = load_completed,
      load_in_progress = load_in_progress,
      load_error = load_error
    )
  })
}
