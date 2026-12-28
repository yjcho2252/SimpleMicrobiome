metadata_editor_ui <- function(ns) {
  conditionalPanel("output.editing_metadata", ns = ns,
    div(style = "float:right",
        actionButton(ns("apply_metadata"), "Apply Changes", class = "btn-primary btn-sm"),
        actionButton(ns("cancel_metadata"), "Cancel", class = "btn-sm")),
    h4(icon("pen"), "Edit Metadata"),
    p("Double-click a value to edit it. Select rows for bulk edits without changing analysis samples."),
    div(style = "margin-bottom:10px",
        actionButton(ns("add_column"), "Add Column", icon = icon("plus"), class = "btn-sm"),
        actionButton(ns("bulk_edit"), "Bulk Edit", class = "btn-sm"),
        actionButton(ns("reset_metadata"), "Reset Metadata", class = "btn-sm", style = "color:#b42318;border-color:#b42318"),
        downloadButton(ns("download_metadata"), "Download Draft", class = "btn-sm")),
    DTOutput(ns("metadata_table"))
  )
}

metadata_value <- function(x, rows, value) {
  if (!nzchar(value)) {
    x[rows] <- NA
    return(x)
  }
  if (is.factor(x)) {
    if (!value %in% levels(x)) levels(x) <- c(levels(x), value)
  } else if (is.numeric(x)) {
    value <- suppressWarnings(as.numeric(value))
    if (!is.finite(value)) stop("Enter a finite number.")
    if (is.integer(x)) {
      if (value != trunc(value) || abs(value) > .Machine$integer.max) stop("Enter a valid integer.")
      value <- as.integer(value)
    }
  } else if (is.logical(x)) {
    value <- as.logical(value)
    if (is.na(value)) stop("Enter TRUE or FALSE.")
  } else if (!is.character(x)) stop("This column type cannot be edited.")
  x[rows] <- value
  x
}

metadata_editor_server <- function(input, output, session, initial, current, commit,
                                   screening = function() NULL, result = function() NULL) {
  ns <- session$ns
  draft <- reactiveVal(NULL)
  baseline <- reactiveVal(NULL)
  pending <- reactiveVal(NULL)
  close_editor <- function() {
    if (!is.null(pending())) removeModal()
    pending(NULL)
    draft(NULL)
    baseline(NULL)
  }
  output$editing_metadata <- reactive(!is.null(draft()))
  outputOptions(output, "editing_metadata", suspendWhenHidden = FALSE)
  observeEvent(initial(), close_editor(), ignoreNULL = FALSE, priority = 90)
  observeEvent(input$edit_metadata, {
    baseline(current())
    draft(current())
  })
  observeEvent(input$cancel_metadata, close_editor())
  observeEvent(input$reset_metadata, {
    req(draft())
    original <- initial()
    draft(if (is.data.frame(original)) original else as(phyloseq::sample_data(original), "data.frame"))
    showNotification("Draft restored to uploaded metadata, including removal of added columns. Apply to confirm.")
  })
  editable <- function(d) setdiff(names(d), "SampleID")
  register_sample_table(output, "metadata_table", initial, "60vh", function(widget) {
    d <- req(draft())
    cols <- editable(d)
    ids <- rownames(d)
    locked <- data.frame(SampleID = ids)
    if (!is.data.frame(initial())) locked[["Read Count"]] <- phyloseq::sample_sums(initial())[ids]
    table_data <- data.frame(locked, d[cols], check.names = FALSE)
    before <- baseline()
    changed <- lapply(cols, function(nm) {
      if (!nm %in% names(before)) return(jsonlite::unbox(TRUE))
      a <- as.character(d[[nm]])
      b <- as.character(before[[nm]])
      which(xor(is.na(a), is.na(b)) | a != b)
    })
    selected <- isolate(input$metadata_table_rows_selected)
    widget(table_data,
      selection = list(mode = "multiple", selected = selected),
      # DT's server-side row index is local to the current Ajax response.
      extra = list(
        rowCallback = JS(sprintf("function(row,data,num,display,index){
          var response = this.api().ajax.json();
          var sourceRow = response ? [].concat(response.DT_rows_current)[index] : index + 1;
          row.dataset.sourceRow = sourceRow;
          var changes = %s;
          changes.forEach(function(rows,j){
            if(rows === true || rows.includes(sourceRow)) $('td',row).eq(j+%d).css({'background-color':'#fff1ae','color':'#302800'});
          });
        }", jsonlite::toJSON(changed), ncol(locked)))),
      callback = JS(sprintf("table.on('dblclick','tbody td',function(){
        var pos=table.cell(this).index();
        var sourceRow=Number(this.parentNode.dataset.sourceRow);
        if(pos && pos.column>=%d && sourceRow>0) Shiny.setInputValue('%s',
          {row:sourceRow,col:pos.column-%d},{priority:'event'});
      });", ncol(locked), ns("metadata_cell"), ncol(locked) - 1L)))
  })

  dialog <- function(title, ...) {
    showModal(modalDialog(..., title = title, footer = tagList(
      modalButton("Cancel"), actionButton(ns("save_draft"), "Save to Draft", class = "btn-primary"))))
  }
  observeEvent(input$add_column, {
    req(draft())
    pending(list(add = TRUE))
    dialog("Add Column", textInput(ns("new_name"), "Column name"),
           selectInput(ns("new_type"), "Type", c("Text", "Numeric", "Logical")))
  })
  observeEvent(input$metadata_cell, {
    d <- req(draft())
    cell <- input$metadata_cell
    nm <- editable(d)[cell$col]
    req(length(nm) == 1, !is.na(nm), cell$row %in% seq_len(nrow(d)))
    pending(list(rows = cell$row, column = nm))
    value <- d[[nm]][cell$row]
    dialog(paste(rownames(d)[cell$row], nm, sep = " / "),
           textInput(ns("edit_value"), "Value (blank clears the value)",
                     if (is.na(value)) "" else as.character(value)))
  })
  observeEvent(input$bulk_edit, {
    d <- req(draft())
    rows <- intersect(input$metadata_table_rows_selected, seq_len(nrow(d)))
    if (!length(rows)) return(showNotification("Select rows in the editor first.", type = "warning"))
    pending(list(rows = rows))
    dialog(sprintf("Edit %d samples", length(rows)),
           selectInput(ns("edit_column"), "Column", editable(d)),
           textInput(ns("edit_value"), "Value (blank clears the values)"))
  })
  observeEvent(input$save_draft, {
    d <- req(draft())
    edit <- req(pending())
    if (isTRUE(edit$add)) {
      nm <- trimws(input$new_name)
      used <- c("SampleID", "Read Count", names(d))
      if (!nzchar(nm) || grepl("[[:cntrl:]]", nm) ||
          tolower(gsub("_", " ", nm)) %in% tolower(gsub("_", " ", used))) {
        return(showNotification("Enter a unique, nonempty column name.", type = "error"))
      }
      d[[nm]] <- switch(input$new_type, Text = NA_character_, Numeric = NA_real_, Logical = NA)
    } else {
      nm <- if (is.null(edit$column)) input$edit_column else edit$column
      req(nm %in% editable(d))
      updated <- tryCatch(metadata_value(d[[nm]], edit$rows, input$edit_value),
                          error = function(e) {
                            showNotification(conditionMessage(e), type = "error")
                            NULL
                          })
      if (is.null(updated)) return()
      d[[nm]] <- updated
    }
    pending(NULL)
    removeModal()
    draft(d)
  })
  observeEvent(input$apply_metadata, {
    d <- req(draft())
    if (!identical(current(), baseline())) {
      return(showNotification("Metadata changed elsewhere. Download your draft, cancel and reopen the editor.", type = "error"))
    }
    if (!identical(d, baseline())) {
      control_changed <- function(x) {
        nm <- x$settings$column
        isTruthy(nm) && !identical(d[[nm]], baseline()[[nm]])
      }
      if (control_changed(screening())) {
        return(showNotification("Undo the contaminant filter before changing its control column.", type = "warning"))
      }
      if (control_changed(result())) result(NULL)
      commit(d)
      showNotification("Metadata applied. Rerun analyses that depend on changed values.", duration = 8)
    }
    close_editor()
  })
  output$download_metadata <- downloadHandler(
    filename = function() "sample_metadata.tsv",
    content = function(file) {
      d <- req(draft())
      write.table(data.frame(SampleID = rownames(d), d[editable(d)], check.names = FALSE),
                  file, sep = "\t", row.names = FALSE, na = "", fileEncoding = "UTF-8", qmethod = "double")
    })
}
