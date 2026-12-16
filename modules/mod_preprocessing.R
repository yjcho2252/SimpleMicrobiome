parse_plot_order <- function(text, available) {
  entries <- trimws(strsplit(if (is.null(text)) "" else text, "\n", fixed = TRUE)[[1L]])
  entries <- entries[nzchar(entries)]
  unknown <- setdiff(entries, available)
  duplicates <- unique(entries[duplicated(entries)])
  problems <- c(
    if (length(unknown)) paste("Unknown:", paste(unknown, collapse = ", ")),
    if (length(duplicates)) paste("Repeated:", paste(duplicates, collapse = ", "))
  )
  list(values = entries, problems = problems)
}

resolve_sample_plot_order <- function(metadata, specification, groups) {
  ids <- rownames(metadata)
  if (identical(specification$mode, "default") || is.null(specification)) return(NULL)
  keys <- lapply(specification$values, function(variable) {
    values <- metadata[[variable]]
    if (length(groups[[variable]]) || !is.numeric(values)) {
      plot_order_factor(values, variable, list(groups = groups))
    } else {
      values
    }
  })
  ids[do.call(order, c(keys, list(ids, na.last = TRUE)))]
}

## UI
plot_order_editor <- function(input_id, values) {
  div(
    class = "plot-order-editor",
    div(hidden = NA, textAreaInput(input_id, NULL, value = paste(values, collapse = "\n"))),
    helpText("Drag group levels or use the Up and Down keys on a focused item."),
    tags$ol(
      class = "plot-order-items",
      "aria-label" = "Group levels",
      lapply(values, function(value) tags$li(draggable = "true", tabindex = "0", value))
    )
  )
}

mod_preprocessing_ui <- function(id) {
  ns <- NS(id)
  tagList(
    singleton(tags$head(tags$script(src = "plot-order.js", defer = NA))),
    tags$style(HTML("
      .well h4 { font-size: 16px; }
      .well h5, .well .contaminant-screening-title { font-size: 13px; }
      .negative-control-count { font-size: 11px; margin-bottom: 6px; }
      .sample-read-plot { overflow-x: auto; }
      [data-shiny-busy-spinners] .sample-selection-live .recalculating::after { content: none; }
      .sample-read-key { display: inline-block; width: 0.75em; height: 0.75em;
        margin-right: 0.35em; background: var(--read-color); }
      .sample-read-legend { display: flex; flex-wrap: wrap; gap: 4px 16px; font-size: 12px; }
      .sample-read-threshold { display: inline-block; width: 1em; margin-right: 0.35em;
        vertical-align: middle; border-top: 1px dashed #4b5563; }
      .well .control-label { font-size: 12px; }
      .well .checkbox label { font-size: 12px; }
      .well .form-control { font-size: 12px; }
      .well .btn { font-size: 11px; }
      .contaminant-review > :not(summary) { font-size: 12px; }
      .contaminant-review table.dataTable th,
      .contaminant-review table.dataTable td { font-size: 11px; padding: 3px 6px; }
      .well .irs-grid-text { display: none !important; }
      .plot-order-settings { padding: 8px 12px; margin-bottom: 8px; }
      .plot-order-settings > summary { cursor: pointer; font-weight: 600; }
      .plot-order-settings[open] > summary { margin-bottom: 12px; }
      .plot-order-items { max-height: 12rem; overflow-y: auto; padding-left: 2rem; margin: 6px 0; }
      .plot-order-items li { border: 1px solid var(--bs-border-color, #ced4da); border-radius: 4px;
        margin-bottom: 3px; padding: 4px 8px; cursor: grab; overflow-wrap: anywhere; }
      .plot-order-items li[data-drop='before'] { box-shadow: inset 0 2px currentColor; }
      .plot-order-items li[data-drop='after'] { box-shadow: inset 0 -2px currentColor; }
      .plot-order-items:empty { display: none; }
    ")),
    fluidRow(
      column(
        width = 2,
        wellPanel(
          h4(icon("filter"), "Sample Selection"),
          hr(),
          h5(icon("filter"), "Read Counts Filtering"),
          uiOutput(ns("read_count_filter_ui")),
          checkboxInput(ns("cap_reads"), "Cap Reads per Sample", value = FALSE),
          conditionalPanel(
            condition = "input.cap_reads",
            ns = ns,
            numericInput(ns("max_read_count"), "Maximum reads per sample",
                         value = 100000, min = 1, step = 1),
            div(class = "sample-selection-live", textOutput(ns("read_cap_info")))
          ),
          div(class = "sample-selection-live", style = "background: #f8f9fa; padding: 10px; border-radius: 5px;",
            verbatimTextOutput(ns("sample_count_info"))
          ),
          hr(),
          tags$details(
            tags$summary(
              tags$span(class = "h5 contaminant-screening-title",
                        icon("magnifying-glass"), "Contaminant Screening")
            ),
            selectInput(ns("negative_control_column"), "Negative Control Column",
                        choices = c("Choose a column" = "")),
            selectizeInput(ns("negative_control_values"), "Negative Control Values",
                           choices = NULL, multiple = TRUE),
            selectInput(ns("screening_method"), "Method",
                        choices = c("decontam (Prevalence)" = "prevalence",
                                    "MicrobIEM (Ratio)" = "ratio",
                                    "microDecon (Read Subtraction)" = "microdecon")),
            conditionalPanel(
              "input.screening_method === 'prevalence'", ns = ns,
              numericInput(ns("decontam_threshold"), "Classification Threshold",
                           value = 0.1, min = 0, max = 1, step = 0.01)
            ),
            conditionalPanel(
              "input.screening_method === 'ratio'", ns = ns,
              numericInput(ns("screening_ratio"), "NC-to-Sample Abundance Ratio",
                           value = 1, min = 0, step = 0.1),
              numericInput(ns("screening_span"), "Minimum NC Detection (%)",
                           value = 0, min = 0, max = 100, step = 1)
            ),
            conditionalPanel(
              "input.screening_method === 'microdecon'", ns = ns,
              checkboxInput(ns("microdecon_use_prevalence"), "Filter by Detection", value = FALSE),
              conditionalPanel(
                "input.microdecon_use_prevalence", ns = ns,
                numericInput(ns("microdecon_zero_pct"), "Zero-Count Sample Threshold (%)",
                             value = 70, min = 1, max = 99, step = 1)
              ),
              checkboxInput(ns("microdecon_use_abundance"), "Filter by Relative Abundance", value = FALSE),
              conditionalPanel(
                "input.microdecon_use_abundance", ns = ns,
                numericInput(ns("microdecon_abundance_pct"), "Minimum Group Relative Abundance (%)",
                             value = 0.005, min = 0, max = 100, step = 0.001)
              )
            ),
            div(class = "negative-control-count", textOutput(ns("negative_control_count"))),
            actionButton(ns("run_decontam"), "Run Screening", class = "btn-sm")
          ),
          hr(),
          h5(icon("layer-group"), "Group-Based Toggle"),
          selectInput(ns("toggle_group_var"), "Group Variable", choices = NULL),
          selectizeInput(
            ns("toggle_group_levels"),
            "Group Level",
            choices = NULL,
            multiple = FALSE,
            options = list(
              placeholder = "Select one level",
              plugins = list("remove_button")
            )
          ),
          actionButton(
            ns("toggle_group_selection"),
            "Toggle Selected Group Rows",
            icon = icon("exchange-alt"),
            class = "btn-secondary btn-sm",
            style = "font-size: 12px;",
            width = "100%"
          ),
          hr(),
          actionButton(ns("reset_selection"), "Select All", 
                       icon = icon("sync"), class = "btn-secondary btn-sm", style = "font-size: 12px;", width = "100%"),
          div(style = "height: 4px;"),
          actionButton(
            ns("unselect_all"),
            "Unselect All",
            icon = icon("ban"),
            class = "btn-secondary btn-sm",
            style = "font-size: 12px;",
            width = "100%"
          )
        )
      ),
      column(
        width = 9,
        tags$details(
          class = "well plot-order-settings sample-selection-live",
          tags$summary(icon("list-ol"), "Plot Order"),
          fluidRow(
            column(
              width = 6,
              selectInput(ns("sample_order_mode"), "Sample Order",
                          c("Module default" = "default", "By metadata" = "metadata")),
              conditionalPanel(
                condition = "input.sample_order_mode === 'metadata'", ns = ns,
                selectInput(ns("sample_order_first"), "First sort column", choices = NULL),
                selectInput(ns("sample_order_second"), "Second sort column", choices = NULL, selectize = FALSE)
              ),
              verbatimTextOutput(ns("sample_order_preview")),
              actionButton(ns("apply_sample_order"), "Apply Sample Order")
            ),
            column(
              width = 6,
              selectInput(ns("group_order_var"), "Group Order", choices = NULL),
              uiOutput(ns("group_order_editor")),
              actionButton(ns("apply_group_order"), "Apply Group Order"),
              actionButton(ns("reset_group_order"), "Reset Group Order")
            )
          )
        ),
        uiOutput(ns("contaminant_review")),
        tags$details(
          class = "well plot-order-settings sample-selection-live",
          `data-quiet-plot-refresh` = "true",
          ontoggle = sprintf("Shiny.setInputValue('%s', this.open, {priority: 'event'});", ns("sample_reads_open")),
          tags$summary(icon("chart-column"), "Selected Sample Read Counts"),
          uiOutput(ns("sample_read_chart"))
        ),
        wellPanel(
          metadata_editor_ui(ns),
          conditionalPanel("!output.editing_metadata", ns = ns,
          div(style = "display:flex; align-items:center; flex-wrap:wrap; gap:8px 12px; margin-bottom:8px;",
              h4(style = "margin:0;", icon("list-check"), "Individual Sample Selection (Click to Toggle)"),
              actionButton(ns("edit_metadata"), "Edit Metadata", icon = icon("pen"), class = "btn-sm")),
          p("Click", tags$i(class = "fa fa-tag", style = "color: #075ba5;", role = "img", `aria-label` = "the tag icon"),
            "next to a column name to set sample labels for downstream plots.",
            "Drag metadata headers to reorder columns and variable lists across analyses.",
            style = "margin: 0 0 8px 0; color: #4b5563; font-size: 12px;"),
          div(
            class = "sample-selection-live", style = "width: 100%; overflow-x: auto;",
            DTOutput(ns("sample_table"))
          )
          )
        )
      )
    )
  )
}

## Server
# DT fixes the processing mode when renderDT is created. Rebind on a new dataset.
register_sample_table <- function(output, id, initial, height, build, small_server = FALSE) {
  observeEvent(initial(), {
    ps <- initial()
    n <- if (is.null(ps)) 0L else phyloseq::nsamples(ps)
    virtual <- n > 200L
    server <- n > 1000L || (!virtual && small_server)
    options <- list(dom = "fti", paging = virtual, scrollX = TRUE, scrollY = height)
    if (virtual) {
      # Client-side DT selection needs detached row nodes for offscreen samples.
      options$deferRender <- server
      options$scroller <- TRUE
    }
    widget <- function(data, ..., extra = list(), extensions = character()) {
      DT::datatable(data, ..., rownames = FALSE,
                    class = if (virtual) "display nowrap" else "display",
                    extensions = c(if (virtual) "Scroller", extensions),
                    options = c(options, extra))
    }
    output[[id]] <- DT::renderDT(build(widget), server = server)
  }, ignoreNULL = FALSE)
}

# Capture the mapping while building a plot, before ggplot evaluates its scales.
sample_plot_labels <- function(session) {
  mapping <- session$userData$sample_label_map
  labels <- if (!is.null(mapping)) mapping()
  function(ids) {
    ids <- as.character(ids)
    if (is.null(labels)) return(ids)
    values <- unname(labels[ids])
    missing <- is.na(values) | !nzchar(trimws(values))
    values[missing] <- ids[missing]
    values
  }
}

mod_preprocessing_server <- function(id, ps_obj_initial, active_tab, full_metadata, session_metadata) {
  moduleServer(id, function(input, output, session) {
    resolve_meta_colname <- function(requested, available) {
      if (is.null(requested) || is.null(available) || length(available) == 0) {
        return(requested)
      }
      if (requested %in% available) {
        return(requested)
      }
      matched <- available[make.names(available) == make.names(requested)]
      if (length(matched) > 0) {
        return(matched[1])
      }
      requested
    }
    
    ps_filtered <- reactiveVal(NULL)
    keep_detected_taxa <- function(ps) {
      if (is.null(ps)) return(NULL)
      detected <- phyloseq::taxa_sums(ps) > 0
      if (!any(detected)) return(NULL)
      if (all(detected)) return(ps)
      phyloseq::prune_taxa(detected, ps)
    }
    last_applied_selection <- reactiveVal(NULL)
    contaminant_result <- reactiveVal(NULL)
    applied_contaminant_filter <- reactiveVal(NULL)
    default_min_reads <- 2000

    order_metadata <- full_metadata
    label_column <- reactiveVal("SampleID")
    session$userData$sample_label_map <- reactive({
      column <- label_column()
      if (identical(column, "SampleID")) return(NULL)
      metadata <- full_metadata()
      if (!column %in% names(metadata)) return(NULL)
      setNames(as.character(metadata[[column]]), rownames(metadata))
    })

    # ColReorder and tag buttons use the original indexes of the rendered table.
    sample_table_source <- reactiveVal(NULL)
    dragged_columns <- NULL
    label_columns <- reactive(c("SampleID", NA_character_, setdiff(names(order_metadata()), "SampleID")))
    observeEvent(input$sample_label_index, {
      index <- input$sample_label_index
      columns <- req(sample_table_source())$columns
      if (index %in% which(!is.na(columns))) label_column(columns[index])
    })
    observeEvent(input$metadata_column_order, {
      source <- req(sample_table_source())
      positions <- input$metadata_column_order
      if (!is.numeric(positions) || length(positions) != length(source$columns) ||
          !setequal(positions, seq_along(source$columns))) return()
      if (any(positions[1:2] != 1:2)) return()
      columns <- source$columns[positions[-c(1, 2)]]
      metadata <- order_metadata()
      current <- setdiff(names(metadata), "SampleID")
      if (!setequal(columns, current) || identical(columns, current)) return()
      dragged_columns <<- columns
      session_metadata(metadata[c(intersect("SampleID", names(metadata)), columns)])
    })
    observeEvent(label_columns(), {
      if (!label_column() %in% label_columns()) label_column("SampleID")
    })
    metadata_editor_server(input, output, session, ps_obj_initial, full_metadata, session_metadata,
                           applied_contaminant_filter, contaminant_result)
    sample_order <- reactiveVal(NULL)
    group_orders <- reactiveVal(list())

    observeEvent(ps_obj_initial(), {
      sample_table_source(NULL)
      dragged_columns <<- NULL
      label_column("SampleID")
      sample_order(NULL)
      group_orders(list())
      updateSelectInput(session, "sample_order_mode", selected = "default")
      updateSelectInput(session, "sample_order_second", selected = "")
    }, ignoreNULL = FALSE, priority = 20)

    observeEvent(if (is.null(ps_obj_initial())) character() else names(order_metadata()), {
      columns <- if (is.null(ps_obj_initial())) character() else
        setdiff(names(order_metadata()), "SampleID")
      updateSelectInput(session, "sample_order_first", choices = columns,
                        selected = intersect(input$sample_order_first, columns))
      updateSelectInput(session, "sample_order_second", choices = c("None" = "", columns),
                        selected = intersect(input$sample_order_second, c("", columns)))
      updateSelectInput(session, "group_order_var", choices = columns,
                        selected = intersect(input$group_order_var, columns))
      updateSelectInput(session, "negative_control_column", choices = c("Choose a column" = "", columns),
                        selected = intersect(input$negative_control_column, c("", columns)))
    }, priority = 15)

    group_order_levels <- reactive({
      metadata <- order_metadata()
      req(input$group_order_var %in% names(metadata))
      levels(factor(metadata[[input$group_order_var]]))
    })

    group_order_input_id <- reactive({
      req(group_order_levels())
      paste0("group_order_text_", digest::digest(input$group_order_var, algo = "xxhash64"))
    })

    output$group_order_editor <- renderUI({
      available <- group_order_levels()
      plot_order_editor(
        session$ns(group_order_input_id()),
        plot_order_levels(available, group_orders()[[input$group_order_var]])
      )
    })

    group_order_draft <- reactive({
      parse_plot_order(input[[group_order_input_id()]], group_order_levels())
    })

    sample_order_draft <- reactive({
      metadata <- order_metadata()
      mode <- input$sample_order_mode
      req(mode)
      draft <- list(mode = mode, values = NULL, problems = NULL)
      if (identical(mode, "metadata")) {
        variables <- unique(c(input$sample_order_first, input$sample_order_second))
        draft$values <- variables[nzchar(variables)]
        if (!length(draft$values) || any(!draft$values %in% setdiff(names(metadata), "SampleID"))) {
          draft$problems <- "Select a metadata column."
        }
      }
      draft
    })

    plot_order <- reactive({
      groups <- group_orders()
      list(samples = resolve_sample_plot_order(order_metadata(), sample_order(), groups), groups = groups)
    })

    format_order_preview <- function(values) {
      shown <- paste(utils::head(values, 12L), collapse = " -> ")
      if (length(values) > 12L) {
        shown <- paste0(shown, " ... (", length(values), " total)")
      }
      shown
    }

    output$sample_order_preview <- renderText({
      draft <- sample_order_draft()
      if (length(draft$problems)) return(paste(draft$problems, collapse = "\n"))
      ids <- resolve_sample_plot_order(order_metadata(), draft, group_orders())
      if (is.null(ids)) return("Each plot uses its default sample sorting.")
      selected <- meta_df_for_dt()$SampleID[selected_indices_for_apply()]
      format_order_preview(intersect(ids, selected))
    })

    observeEvent(input$apply_sample_order, {
      draft <- sample_order_draft()
      if (length(draft$problems)) return(showNotification(paste(draft$problems, collapse = " "), type = "error"))
      sample_order(draft)
      showNotification("Sample order applied.")
    })

    observeEvent(input$apply_group_order, {
      draft <- group_order_draft()
      if (length(draft$problems)) return(showNotification(paste(draft$problems, collapse = " "), type = "error"))
      groups <- group_orders()
      groups[[input$group_order_var]] <- draft$values
      group_orders(groups)
      showNotification("Group order applied.")
    })

    observeEvent(input$reset_group_order, {
      req(group_order_levels())
      groups <- group_orders()
      groups[[input$group_order_var]] <- NULL
      group_orders(groups)
      updateTextAreaInput(session, group_order_input_id(), value = paste(group_order_levels(), collapse = "\n"))
      showNotification("Group order reset.")
    })
    
    meta_df_for_dt <- reactive({
      req(ps_obj_initial())
      ps <- ps_obj_initial()
      
      meta_df <- order_metadata()
      
      if ("SampleID" %in% colnames(meta_df)) {
        meta_df <- meta_df %>% dplyr::select(-SampleID)
      }
      
      read_counts <- phyloseq::sample_sums(ps)
      
      df_for_dt <- meta_df %>%
        tibble::rownames_to_column("SampleID") %>% 
        dplyr::mutate(`Read Count` = as.numeric(read_counts[SampleID])) %>%
        dplyr::rename_with(~gsub("_", " ", .x)) %>%
        dplyr::select(`SampleID`, `Read Count`, everything())
      
      return(df_for_dt)
    })
    
    # A drag already moved the DOM columns. Keep the widget (including search,
    # sort and selection) alive unless metadata values or the schema changed.
    observeEvent(meta_df_for_dt(), {
      df <- meta_df_for_dt()
      columns <- label_columns()
      previous <- sample_table_source()
      moved <- identical(dragged_columns, columns[-c(1, 2)])
      dragged_columns <<- NULL
      if (moved && !is.null(previous) && setequal(previous$columns, columns) &&
          identical(previous$data, df[match(previous$columns, columns)])) return()
      sample_table_source(list(data = df, columns = columns))
    }, priority = 10)

    rendered_sample_source <- NULL
    register_sample_table(output, "sample_table", ps_obj_initial, "65vh", function(widget) {
      ps <- ps_obj_initial()
      source <- req(sample_table_source())
      df <- source$data
      selected_rows <- if (identical(ps, rendered_sample_source)) isolate(input$sample_table_rows_selected)
      if (identical(ps, rendered_sample_source) && is.null(selected_rows)) {
        selected_rows <- integer()
      } else if (is.null(selected_rows)) {
        min_reads <- isolate(input$min_read_count)
        if (is.null(min_reads)) min_reads <- default_min_reads
        selected_rows <- which(df$`Read Count` >= min_reads)
      }
      rendered_sample_source <<- ps
      
      widget(
        df,
        selection = list(
          mode = "multiple",
          selected = selected_rows,
          target = "row"
        ), 
        extensions = "ColReorder",
        extra = list(processing = FALSE,
                     columnDefs = list(list(className = "dt-center", targets = "_all")),
                     colReorder = list(fixedColumnsLeft = 2L, realtime = FALSE)),
        callback = JS(
          sprintf(
            "var filterBox = $(table.table().container()).find('div.dataTables_filter');
             var headers = $(table.table().header()).find('th');
             var selected = %d;
             function markLabel(index) {
               headers.each(function(i) {
                 var active = i + 1 === index;
                 $(this).css('background-color', active ? '#e3f2ff' : '')
                   .find('.sample-label-tag').attr('aria-pressed', String(active))
                   .css('color', active ? '#075ba5' : '#697681');
               });
             }
             headers.each(function(i) {
               if (i === 1) return;
               var name = $(this).text().trim();
               $('<button type=\"button\" class=\"sample-label-tag\" title=\"Use as sample label\"><i class=\"fa fa-tag\" aria-hidden=\"true\"></i></button>')
                 .attr('aria-label', 'Use ' + name + ' as sample label')
                 .css({background:'transparent', border:0, padding:'2px 5px', cursor:'pointer'})
                 .on('mousedown touchstart keydown keypress keyup', function(e) { e.stopPropagation(); })
                 .on('click', function(e) {
                   e.stopPropagation();
                   markLabel(i + 1);
                   Shiny.setInputValue('%s', i + 1, {priority:'event'});
                 }).prependTo(this);
             });
             markLabel(selected);
             table.on('column-reorder.dt', function() {
               var order = table.colReorder.order().map(function(i) { return i + 1; });
               Shiny.setInputValue('%s', order, {priority:'event'});
             });
             table.columns.adjust();
             if (filterBox.find('.toggle-selection-btn').length === 0) {
               $('<button type=\"button\" class=\"btn btn-secondary btn-sm toggle-selection-btn\" style=\"margin-left:8px;\">Toggle Selection</button>')
                 .appendTo(filterBox)
                 .on('click', function() {
                   Shiny.setInputValue('%s', Date.now(), {priority: 'event'});
                 });
             }",
            match(isolate(label_column()), source$columns, nomatch = 1L),
            session$ns("sample_label_index"),
            session$ns("metadata_column_order"),
            session$ns("toggle_selection_all")
          )
        )
      ) 
    }, small_server = TRUE)
    
    proxy <- DT::dataTableProxy("sample_table")
    
    output$read_count_filter_ui <- renderUI({
      ps <- req(ps_obj_initial())
      max_reads <- max(phyloseq::sample_sums(ps), na.rm = TRUE)
      if (!is.finite(max_reads)) max_reads <- default_min_reads
      sliderInput(
        session$ns("min_read_count"),
        "",
        min = 0,
        max = ceiling(max_reads),
        value = min(default_min_reads, ceiling(max_reads)),
        step = 100
      )
    })

    observeEvent(ps_obj_initial(), {
      contaminant_result(NULL)
      applied_contaminant_filter(NULL)
      updateSelectInput(session, "negative_control_column", selected = "")
      last_applied_selection(NULL)
      ps_filtered(keep_detected_taxa(ps_obj_initial()))
    }, ignoreInit = FALSE, ignoreNULL = FALSE, priority = 10)

    control_column_values <- reactive({
      req(ps_obj_initial())
      column <- input$negative_control_column
      if (!isTruthy(column) || !column %in% names(order_metadata())) return(character())
      as.character(order_metadata()[[column]])
    })

    previous_control <- NULL
    observeEvent(control_column_values(), {
      values <- control_column_values()
      control <- list(column = input$negative_control_column, values = values)
      if (identical(control, previous_control)) return()
      previous_control <<- control
      choices <- sort(unique(values[!is.na(values) & nzchar(values)]))
      updateSelectizeInput(session, "negative_control_values", choices = choices,
                           selected = character())
    }, ignoreNULL = FALSE, priority = 5)

    screening_methods <- c(prevalence = "decontam (Prevalence)",
                           ratio = "MicrobIEM (Ratio)",
                           microdecon = "microDecon (Read Subtraction)")
    screening_settings <- reactive({
      method <- req(input$screening_method)
      req(method %in% names(screening_methods))
      list(method = method, column = input$negative_control_column,
           values = sort(input$negative_control_values),
           threshold = switch(method, prevalence = input$decontam_threshold,
                              ratio = input$screening_ratio),
           span = if (method == "ratio") input$screening_span / 100,
           zero_threshold = if (method == "microdecon" && isTRUE(input$microdecon_use_prevalence)) {
             req(input$microdecon_zero_pct) / 100
           },
           abundance_threshold = if (method == "microdecon" && isTRUE(input$microdecon_use_abundance)) {
             req(input$microdecon_abundance_pct) / 100
           })
    })

    negative_controls <- reactive(control_column_values() %in% input$negative_control_values)

    output$negative_control_count <- renderText({
      sprintf("Negative controls: %d samples", sum(negative_controls()))
    })

    observeEvent(input$run_decontam, {
      ps <- req(ps_obj_initial())
      settings <- screening_settings()
      negative <- setNames(negative_controls(), rownames(order_metadata()))
      result <- tryCatch({
        if (settings$method != "microdecon") {
          threshold <- settings$threshold
          upper <- if (settings$method == "prevalence") 1 else Inf
          if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0 || threshold > upper) {
            stop("Enter a valid threshold for the selected method.", call. = FALSE)
          }
        }
        if (settings$method == "ratio" &&
            (length(settings$span) != 1L || !is.finite(settings$span) || settings$span < 0 || settings$span > 1)) {
          stop("Enter a minimum detection percentage from 0 to 100.", call. = FALSE)
        }
        zero_threshold <- settings$zero_threshold
        if (!is.null(zero_threshold) &&
            (length(zero_threshold) != 1L || !is.finite(zero_threshold) ||
             zero_threshold < 0.01 || zero_threshold > 0.99)) {
          stop("Enter a zero-count sample threshold from 1 to 99%.", call. = FALSE)
        }
        abundance_threshold <- settings$abundance_threshold
        if (!is.null(abundance_threshold) &&
            (length(abundance_threshold) != 1L || !is.finite(abundance_threshold) ||
             abundance_threshold < 0 || abundance_threshold > 1)) {
          stop("Enter a minimum relative abundance from 0 to 100%.", call. = FALSE)
        }
        package <- switch(settings$method, prevalence = "decontam", microdecon = "microDecon")
        if (!is.null(package) && !requireNamespace(package, quietly = TRUE)) {
          stop(package, " is unavailable. Restore the project packages with install.R.", call. = FALSE)
        }
        screen_contaminants(ps, negative, settings)
      }, error = function(error) {
        showNotification(paste("Contaminant screening failed.", conditionMessage(error)),
                         type = "error", duration = 10)
        NULL
      })
      if (!is.null(result)) contaminant_result(result)
    })

    output$contaminant_review <- renderUI({
      result <- req(contaminant_result())
      settings <- result$settings
      active <- applied_contaminant_filter()
      current <- identical(settings, screening_settings())
      applied <- identical(active, result)
      total_reads <- sum(result$sample_summary$ReadsBefore)
      removed_reads <- sum(result$sample_summary$ReadsRemoved)
      method_settings <- switch(
        settings$method,
        prevalence = paste("Score threshold", format(settings$threshold)),
        ratio = sprintf("Ratio threshold %g · Minimum NC detection %g%%",
                        settings$threshold, 100 * settings$span),
        microdecon = paste(c(
          if (!is.null(settings$zero_threshold)) sprintf("Zero-count threshold %g%%", 100 * settings$zero_threshold),
          if (!is.null(settings$abundance_threshold)) sprintf("Minimum abundance %g%%", 100 * settings$abundance_threshold),
          if (is.null(settings$zero_threshold) && is.null(settings$abundance_threshold)) "Read subtraction only"
        ), collapse = " · ")
      )
      tags$details(
        class = "well plot-order-settings contaminant-review", open = NA,
        tags$summary("Contaminant Review"),
        p(sprintf("%s · %s · %s", if (applied) "Applied" else "Preview",
                  screening_methods[[settings$method]], method_settings)),
        p(sprintf("%d negative controls · %d features excluded · %s reads removed across all biological samples (%.1f%%)",
                  length(result$controls), length(result$features),
                  format(removed_reads, big.mark = ",", scientific = FALSE, trim = TRUE),
                  100 * removed_reads / total_reads)),
        if (!is.null(active) && !applied) p(sprintf(
          "Currently applied: %s. %d features excluded.",
          screening_methods[[active$settings$method]], length(active$features)
        )),
        if (!current) p("Screening settings changed. Run Screening again to apply a new filter."),
        if (is.null(result$ps)) p("This result leaves no biological samples with reads."),
        checkboxInput(session$ns("show_all_contaminant_features"), "Show all features",
                      value = isTRUE(isolate(input$show_all_contaminant_features))),
        DTOutput(session$ns("contaminant_table")),
        tags$details(
          tags$summary("Sample Read Counts"),
          p("Select a sample to see which features lost reads."),
          DTOutput(session$ns("contaminant_samples")),
          uiOutput(session$ns("contaminant_sample_detail"))
        ),
        downloadButton(session$ns("download_contaminants"), "Feature TSV", class = "btn-sm"),
        downloadButton(session$ns("download_contaminant_samples"), "Sample TSV", class = "btn-sm"),
        if (current && !is.null(result$ps) && !applied) {
          actionButton(session$ns("apply_contaminant_filter"), "Apply Filter", class = "btn-primary btn-sm")
        },
        if (!is.null(active)) {
          actionButton(session$ns("undo_contaminant_filter"), "Undo Filter", class = "btn-sm")
        }
      )
    })

    screening_taxon_label <- function(taxonomy) sub("^.*; ([^;]+; [^;]+)$", "\\1", taxonomy)

    output$contaminant_table <- renderDT({
      result <- req(contaminant_result())
      table <- result$table
      affected <- table$ExcludedFromAnalysis | table$ReadsRemoved > 0
      preview <- if (isTRUE(input$show_all_contaminant_features)) table else table[affected, , drop = FALSE]
      preview$RepresentativeTaxon <- screening_taxon_label(preview$Taxonomy)
      columns <- c(FeatureID = "Feature ID", ReadsRemoved = "Reads removed",
                   RepresentativeTaxon = "Taxon", Classification = "Status")
      method_columns <- switch(
        result$settings$method,
        prevalence = c(NegativeControlPrevalence = "NC detection", BiologicalSamplePrevalence = "Sample detection",
                       Score = "Score"),
        ratio = c(NegativeControlMeanAbundance = "NC mean abundance",
                  BiologicalSampleMeanAbundance = "Sample mean abundance", AbundanceRatio = "NC / sample ratio",
                  if (isTRUE(result$settings$span > 0)) c(NegativeControlPrevalence = "NC detection")),
        microdecon = c(ReadsBefore = "Reads before", ReadsAfter = "Reads after",
                       RemovalFraction = "Removal rate")
      )
      if (result$settings$method == "microdecon") {
        preview$RemovalFraction <- ifelse(preview$ReadsBefore > 0, preview$ReadsRemoved / preview$ReadsBefore,
                                          NA_real_)
      }
      columns <- c(columns, method_columns)
      preview <- preview[, names(columns), drop = FALSE]
      widget <- datatable(preview, rownames = FALSE, selection = "none", class = "compact stripe",
                          colnames = unname(columns),
                          options = list(pageLength = 5, dom = "tip", scrollX = TRUE, order = list(),
                                         language = list(emptyTable = "No features affected.")))
      percentages <- intersect(c("NegativeControlPrevalence", "BiologicalSamplePrevalence",
                                 "NegativeControlMeanAbundance", "BiologicalSampleMeanAbundance",
                                 "RemovalFraction"), names(preview))
      if (length(percentages)) widget <- DT::formatPercentage(widget, percentages, 2)
      numbers <- intersect(c("Score", "AbundanceRatio"), names(preview))
      if (length(numbers)) widget <- DT::formatSignif(widget, numbers, 3)
      DT::formatRound(widget, "ReadsRemoved", digits = 0)
    })

    contaminant_samples <- reactive({
      summary <- req(contaminant_result())$sample_summary
      summary[order(-summary$ReadsRemoved, summary$SampleID), , drop = FALSE]
    })

    output$contaminant_samples <- renderDT({
      columns <- c(SampleID = "Sample ID", ReadsRemoved = "Reads removed",
                   ReadsBefore = "Reads before", ReadsAfter = "Reads after")
      datatable(contaminant_samples()[, names(columns)], rownames = FALSE, selection = "single",
                class = "compact stripe",
                colnames = unname(columns),
                options = list(pageLength = 5, dom = "tip", scrollX = TRUE, order = list())) |>
        DT::formatRound(names(columns)[-1L], digits = 0)
    })

    screening_sample_counts <- function(ps, sample_id, features) {
      counts <- setNames(numeric(length(features)), features)
      if (is.null(ps) || !sample_id %in% phyloseq::sample_names(ps)) return(counts)
      otu <- phyloseq::otu_table(ps)
      matrix <- as(otu, "matrix")
      sample <- if (phyloseq::taxa_are_rows(otu)) matrix[, sample_id] else matrix[sample_id, ]
      counts[phyloseq::taxa_names(otu)] <- sample
      counts
    }

    contaminant_sample_detail <- reactive({
      result <- req(contaminant_result())
      rows <- input$contaminant_samples_rows_selected
      samples <- contaminant_samples()
      req(length(rows) == 1L, rows %in% seq_len(nrow(samples)))
      sample_id <- samples$SampleID[rows]
      features <- result$table$FeatureID
      before <- screening_sample_counts(req(ps_obj_initial()), sample_id, features)
      after <- screening_sample_counts(result$ps, sample_id, features)
      detail <- data.frame(
        SampleID = sample_id, FeatureID = features, Taxonomy = result$table$Taxonomy,
        ReadsBefore = unname(before), ReadsAfter = unname(after),
        ReadsRemoved = unname(before - after),
        Status = ifelse(after == 0, "Removed from sample", "Partially removed"),
        Method = screening_methods[[result$settings$method]],
        row.names = NULL
      )
      detail <- detail[detail$ReadsRemoved > 0, , drop = FALSE]
      list(sample_id = sample_id, table = detail[order(-detail$ReadsRemoved, detail$FeatureID), , drop = FALSE])
    })

    output$contaminant_sample_detail <- renderUI({
      detail <- contaminant_sample_detail()
      if (!nrow(detail$table)) return(p(sprintf("No reads removed from %s.", detail$sample_id)))
      tagList(
        h5(sprintf("Features affected in %s", detail$sample_id)),
        DTOutput(session$ns("contaminant_sample_features")),
        downloadButton(session$ns("download_contaminant_sample_detail"), "Sample Detail TSV",
                       class = "btn-sm")
      )
    })

    output$contaminant_sample_features <- renderDT({
      detail <- contaminant_sample_detail()$table
      detail$Taxon <- screening_taxon_label(detail$Taxonomy)
      columns <- c(FeatureID = "Feature ID", ReadsRemoved = "Reads removed", Taxon = "Taxon",
                   ReadsBefore = "Reads before", ReadsAfter = "Reads after", Status = "Status")
      datatable(detail[, names(columns)], rownames = FALSE, selection = "none", class = "compact stripe",
                colnames = unname(columns),
                options = list(pageLength = 5, dom = "tip", scrollX = TRUE, order = list())) |>
        DT::formatRound(c("ReadsRemoved", "ReadsBefore", "ReadsAfter"), digits = 0)
    })

    output$download_contaminant_sample_detail <- downloadHandler(
      filename = function() "contaminant_sample_detail.tsv",
      content = function(file) readr::write_tsv(contaminant_sample_detail()$table, file)
    )

    screening_download <- function(component, suffix) {
      downloadHandler(
        filename = function() paste0("contaminant_", req(contaminant_result())$settings$method, suffix),
        content = function(file) {
          result <- req(contaminant_result())
          table <- result[[component]]
          table$Method <- screening_methods[[result$settings$method]]
          table$Threshold <- if (is.null(result$settings$threshold)) NA_real_ else result$settings$threshold
          table$MinimumControlPrevalence <- if (is.null(result$settings$span)) NA_real_ else result$settings$span
          if (result$settings$method == "microdecon") {
            table$ZeroCountThresholdPercent <- if (is.null(result$settings$zero_threshold)) NA_real_ else
              100 * result$settings$zero_threshold
            table$MinimumRelativeAbundancePercent <- if (is.null(result$settings$abundance_threshold)) NA_real_ else
              100 * result$settings$abundance_threshold
          }
          table$NegativeControlColumn <- result$settings$column
          table$NegativeControlValues <- paste(result$settings$values, collapse = ", ")
          readr::write_tsv(table, file)
        }
      )
    }

    output$download_contaminants <- screening_download("table", "_features.tsv")
    output$download_contaminant_samples <- screening_download("sample_summary", "_samples.tsv")

    observeEvent(input$min_read_count, {
      req(meta_df_for_dt())
      df <- meta_df_for_dt()
      selected_rows <- which(df$`Read Count` >= input$min_read_count)
      DT::selectRows(proxy, selected_rows)
    }, ignoreInit = TRUE)
    
    observe({
      req(meta_df_for_dt())
      df <- meta_df_for_dt()
      group_vars <- setdiff(colnames(df), c("SampleID", "Read Count"))
      selected_var <- input$toggle_group_var
      if (is.null(selected_var) || !selected_var %in% group_vars) {
        selected_var <- if (length(group_vars) > 0) group_vars[1] else NULL
      }
      updateSelectInput(session, "toggle_group_var", choices = group_vars, selected = selected_var)
    })
    
    observeEvent(list(meta_df_for_dt(), input$toggle_group_var), {
      df <- meta_df_for_dt()
      toggle_group_var <- resolve_meta_colname(input$toggle_group_var, colnames(df))
      validate(need(toggle_group_var %in% colnames(df), "Selected group variable is not available."))
      
      level_choices <- sort(unique(as.character(df[[toggle_group_var]])))
      level_choices <- level_choices[!is.na(level_choices) & nzchar(level_choices)]
      selected_levels <- isolate(input$toggle_group_levels)
      if (is.null(selected_levels) || !nzchar(selected_levels)) selected_levels <- character(0)
      selected_level_safe <- NULL
      if (length(selected_levels) > 0 && selected_levels[1] %in% level_choices) {
        selected_level_safe <- selected_levels[1]
      }
      updateSelectizeInput(
        session,
        "toggle_group_levels",
        choices = level_choices,
        selected = selected_level_safe,
        server = TRUE
      )
    }, ignoreInit = FALSE)
    
    observeEvent(input$reset_selection, {
      req(meta_df_for_dt())
      DT::selectRows(proxy, seq_len(nrow(meta_df_for_dt())))
    })

    observeEvent(input$unselect_all, {
      req(meta_df_for_dt())
      DT::selectRows(proxy, integer(0))
    })
    
    observeEvent(input$toggle_selection_all, {
      req(meta_df_for_dt())
      target_rows <- input$sample_table_rows_all
      if (is.null(target_rows) || length(target_rows) == 0) {
        return()
      }
      current_selected <- input$sample_table_rows_selected
      if (is.null(current_selected)) {
        current_selected <- integer(0)
      }
      
      selected_in_target <- intersect(current_selected, target_rows)
      toggled_target <- setdiff(target_rows, selected_in_target)
      selected_outside_target <- setdiff(current_selected, target_rows)
      new_selected <- sort(unique(c(selected_outside_target, toggled_target)))
      
      DT::selectRows(proxy, new_selected)
    })
    
    observeEvent(input$toggle_group_selection, {
      req(meta_df_for_dt(), input$toggle_group_var)
      selected_level <- input$toggle_group_levels
      validate(need(!is.null(selected_level) && nzchar(selected_level),
                    "Select one group level to toggle."))
      
      df <- meta_df_for_dt()
      toggle_group_var <- resolve_meta_colname(input$toggle_group_var, colnames(df))
      validate(need(toggle_group_var %in% colnames(df), "Selected group variable is not available."))
      
      group_values <- as.character(df[[toggle_group_var]])
      target_rows <- which(group_values == selected_level)
      validate(need(length(target_rows) > 0, "No rows match the selected group level."))
      
      current_selected <- input$sample_table_rows_selected
      if (is.null(current_selected)) {
        current_selected <- integer(0)
      }
      
      selected_in_target <- intersect(current_selected, target_rows)
      toggled_target <- setdiff(target_rows, selected_in_target)
      selected_outside_target <- setdiff(current_selected, target_rows)
      new_selected <- sort(unique(c(selected_outside_target, toggled_target)))
      
      DT::selectRows(proxy, new_selected)
    })

    # Column moves do not change the sample IDs, read counts or row selection.
    sample_reads <- reactive(req(sample_table_source())$data[, c("SampleID", "Read Count"), drop = FALSE])
    selected_indices_for_apply <- reactive({
      req(sample_reads())
      selected_indices <- input$sample_table_rows_selected
      if (is.null(selected_indices)) {
        min_reads <- input$min_read_count
        if (is.null(min_reads)) {
          min_reads <- default_min_reads
        }
        selected_indices <- which(sample_reads()$`Read Count` >= min_reads)
      }
      sort(unique(as.integer(selected_indices)))
    })

    sample_read_data <- reactive({
      df <- sample_reads()
      rows <- intersect(selected_indices_for_apply(), seq_len(nrow(df)))
      df <- df[rows, , drop = FALSE]
      df <- df[order(df$`Read Count`, df$SampleID), , drop = FALSE]
      screening <- applied_contaminant_filter()
      df$Control <- df$SampleID %in% screening$controls
      df$Remaining <- df$`Read Count`
      if (!is.null(screening)) {
        sample_rows <- match(df$SampleID, screening$sample_summary$SampleID)
        matched <- !is.na(sample_rows)
        df$Remaining[matched] <- screening$sample_summary$ReadsAfter[sample_rows[matched]]
      }
      df$Removed <- df$`Read Count` - df$Remaining
      df
    })

    read_colors <- c(retained = "#22577a", removed = "#eea85c", control = "#88939e")
    sample_read_source <- session$ns("sample_read_plot")
    sample_read_bottom_margin <- reactive({
      max(64L, 24L + 11L * nchar(sample_read_data()$SampleID, type = "width"))
    })
    sample_read_legend_key <- function(label, color) {
      span(tags$span(class = "sample-read-key", style = paste0("--read-color: ", color),
                     `aria-hidden` = "true"), label)
    }

    output$sample_read_chart <- renderUI({
      if (!isTRUE(input$sample_reads_open)) return(NULL)
      df <- sample_read_data()
      if (!nrow(df)) return(p("No samples selected."))
      slots <- max(10L, nrow(df))
      screened <- !is.null(applied_contaminant_filter())
      tagList(
        div(
          class = "sample-read-legend",
          sample_read_legend_key(if (screened) "Reads after screening" else "Original reads",
                                 read_colors[["retained"]]),
          if (screened) sample_read_legend_key("Reads removed by screening", read_colors[["removed"]]),
          if (any(df$Control)) sample_read_legend_key("Excluded negative control", read_colors[["control"]]),
          span(tags$span(class = "sample-read-threshold", `aria-hidden` = "true"),
               "Minimum read count")
        ),
        div(
          class = "sample-read-plot",
          div(style = sprintf("width: 100%%; min-width: %dpx; max-width: %dpx;",
                              80 + 12 * slots, 80 + 24 * slots),
              plotly::plotlyOutput(session$ns("sample_read_plot"),
                                   height = sprintf("%dpx", max(340L, 220L + sample_read_bottom_margin()))))
        )
      )
    })

    # Let the wrapper unbind the old widget even after details becomes hidden.
    outputOptions(output, "sample_read_chart", suspendWhenHidden = FALSE)

    output$sample_read_plot <- plotly::renderPlotly({
      req(isTRUE(input$sample_reads_open))
      df <- sample_read_data()
      req(nrow(df) > 0L)
      threshold <- input$min_read_count
      if (is.null(threshold)) threshold <- min(default_min_reads, max(sample_reads()$`Read Count`))
      positions <- seq_len(nrow(df))
      sample_labels <- as.character(htmltools::htmlEscape(df$SampleID))
      format_reads <- function(reads) format(reads, big.mark = ",", scientific = FALSE, trim = TRUE)
      hover <- sprintf("<b>%s</b><br>Original reads: %s", sample_labels, format_reads(df$`Read Count`))
      if (!is.null(applied_contaminant_filter())) {
        hover <- ifelse(df$Control, paste0(hover, "<br>Excluded negative control"), paste0(
          hover, "<br>Reads after screening: ", format_reads(df$Remaining),
          "<br>Reads removed: ", format_reads(df$Removed),
          sprintf(" (%.1f%%)", 100 * df$Removed / pmax(1, df$`Read Count`))
        ))
      }
      slots <- max(10L, nrow(df))
      margins <- list(l = 65, r = 15, b = sample_read_bottom_margin(), t = 15)
      chart <- plotly::plot_ly(source = sample_read_source)
      add_reads <- function(chart, y, color) {
        plotly::add_bars(chart, x = positions, y = y, width = 1,
                         customdata = df$SampleID, hovertext = hover, hoverinfo = "text",
                         textposition = "none",
                         marker = list(color = color, line = list(color = "#ffffff", width = 0.5)))
      }
      chart <- add_reads(chart, ifelse(df$Control, 0, df$Remaining), read_colors[["retained"]])
      if (any(df$Removed > 0)) chart <- add_reads(chart, df$Removed, read_colors[["removed"]])
      if (any(df$Control)) {
        chart <- add_reads(chart, ifelse(df$Control, df$`Read Count`, 0), read_colors[["control"]])
      }
      plotly::layout(
        chart, barmode = "stack", bargap = 0, showlegend = FALSE, clickmode = "event",
        margin = margins,
        xaxis = list(title = "", range = c(0.5, slots + 0.5),
                     tickmode = "array", tickvals = positions, ticktext = sample_labels,
                     tickangle = -90, tickfont = list(size = 11),
                     fixedrange = TRUE),
        yaxis = list(title = "Read count", rangemode = "tozero", fixedrange = TRUE,
                     range = c(0, 1.05 * max(1, threshold, df$`Read Count`))),
        shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                           y0 = threshold, y1 = threshold,
                           line = list(color = "#4b5563", dash = "dash", width = 1)))
      ) |>
        plotly::config(displayModeBar = FALSE) |>
        htmlwidgets::onRender(
          "function(el, x, config) {
            if (el.sampleLabelObserver) el.sampleLabelObserver.disconnect();
            let lastStride;
            function updateLabels() {
              const width = el.clientWidth - config.horizontalMargin;
              if (width <= 0) return;
              const stride = Math.max(1, Math.ceil(15 * config.slots / width));
              if (stride === lastStride) return;
              lastStride = stride;
              const positions = [];
              const labels = [];
              for (let index = 0; index < config.labels.length; index += stride) {
                positions.push(index + 1);
                labels.push(config.labels[index]);
              }
              Plotly.relayout(el, {'xaxis.tickvals': positions, 'xaxis.ticktext': labels});
            }
            el.sampleLabelObserver = new ResizeObserver(updateLabels);
            el.sampleLabelObserver.observe(el);
            $(el).off('shiny:unbound.sampleReads').one('shiny:unbound.sampleReads', function() {
              el.sampleLabelObserver.disconnect();
            });
            updateLabels();
          }",
          data = list(slots = slots, horizontalMargin = margins$l + margins$r,
                      labels = as.list(sample_labels))
        )
    })

    observeEvent(session$rootScope()$input[[paste0("plotly_click-", sample_read_source)]], {
      click <- plotly::event_data("plotly_click", source = sample_read_source, priority = "event")
      row <- match(click$customdata[1L], meta_df_for_dt()$SampleID)
      req(!is.na(row))
      selected <- selected_indices_for_apply()
      DT::selectRows(proxy, if (row %in% selected) setdiff(selected, row) else c(selected, row))
    })
    
    read_cap <- reactive({
      if (!isTRUE(input$cap_reads)) return(Inf)
      cap <- input$max_read_count
      if (length(cap) != 1L || !is.finite(cap) || cap < 1 || cap != floor(cap)) {
        return(NA_real_)
      }
      cap
    })

    output$read_cap_info <- renderText({
      cap <- read_cap()
      if (is.na(cap)) return("Enter a positive whole number.")
      depths <- sample_reads()$`Read Count`[selected_indices_for_apply()]
      sprintf("Selected samples above the cap: %d", sum(depths > cap))
    })

    apply_current_selection <- function(selected_indices) {
      req(ps_obj_initial(), meta_df_for_dt())
      if (is.null(selected_indices)) {
        selected_indices <- integer(0)
      } else {
        selected_indices <- sort(unique(as.integer(selected_indices)))
      }
      
      cap <- read_cap()
      if (is.na(cap)) {
        showNotification("Enter a positive whole number for the read cap.",
                         type = "error", id = session$ns("invalid_read_cap"))
        return(invisible(NULL))
      }
      removeNotification(session$ns("invalid_read_cap"))
      screening <- applied_contaminant_filter()
      source_ps <- if (is.null(screening)) ps_obj_initial() else screening$ps
      selection <- list(indices = selected_indices, cap = cap, screening = screening$settings)
      if (identical(selection, last_applied_selection())) {
        return(invisible(NULL))
      }

      selected_samples <- intersect(meta_df_for_dt()$SampleID[selected_indices],
                                    phyloseq::sample_names(source_ps))
      if (length(selected_samples) == 0) {
        ps_new <- NULL
      } else {
        ps_new <- phyloseq::prune_samples(selected_samples, source_ps)
        depths <- phyloseq::sample_sums(ps_new)
        deep_samples <- names(depths)[depths > cap]
        if (length(deep_samples) > 0L) {
          otu <- phyloseq::otu_table(ps_new)
          taxa_rows <- phyloseq::taxa_are_rows(otu)
          counts <- as(otu, "matrix")
          if (taxa_rows) counts <- t(counts)
          counts[deep_samples, ] <- withr::with_seed(
            42, vegan::rrarefy(counts[deep_samples, , drop = FALSE], cap)
          )
          if (taxa_rows) counts <- t(counts)
          phyloseq::otu_table(ps_new) <- phyloseq::otu_table(counts, taxa_are_rows = taxa_rows)
        }
      }

      ps_filtered(keep_detected_taxa(ps_new))
      last_applied_selection(selection)
      invisible(NULL)
    }

    observeEvent(input$apply_contaminant_filter, {
      result <- req(contaminant_result())
      req(identical(result$settings, screening_settings()), !is.na(read_cap()))
      req(result$ps)
      applied_contaminant_filter(result)
      apply_current_selection(selected_indices_for_apply())
    })

    observeEvent(input$undo_contaminant_filter, {
      req(applied_contaminant_filter(), !is.na(read_cap()))
      applied_contaminant_filter(NULL)
      apply_current_selection(selected_indices_for_apply())
    })
    
    observeEvent(active_tab(), {
      current_tab <- active_tab()
      if (!is.null(current_tab) && !identical(current_tab, "Preprocessing")) {
        selected_indices <- selected_indices_for_apply()
        total_rows <- nrow(meta_df_for_dt())
        if (length(selected_indices) == 0 && total_rows > 0) {
          selected_indices <- seq_len(total_rows)
          DT::selectRows(proxy, selected_indices)
        }
        apply_current_selection(selected_indices)
      }
    }, ignoreInit = TRUE)
    
    output$sample_count_info <- renderText({
      total_samples <- nrow(sample_reads())
      selected_ids <- sample_reads()$SampleID[selected_indices_for_apply()]
      screening <- applied_contaminant_filter()
      selected_count <- if (is.null(screening)) length(selected_ids) else
        sum(selected_ids %in% phyloseq::sample_names(screening$ps))
      paste0(
        sprintf("Total: %d samples\n", total_samples),
        sprintf("Selected: %d samples", selected_count)
      )
    })

    list(
      ps_filtered_raw = ps_filtered,
      plot_order = plot_order
    )
  })
}
