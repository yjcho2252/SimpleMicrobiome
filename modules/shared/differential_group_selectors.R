differential_group_selectors_ui <- function(ns, primary_id = "group_var", show_primary_type = FALSE) { # nolint: object_length_linter.
  shiny::tagList(
    shiny::selectInput(ns(primary_id), "1. Primary Explanatory Variable", choices = NULL),
    if (show_primary_type) shiny::uiOutput(ns("primary_type_ui")),
    shiny::checkboxInput(ns("use_subgroup"), "Select Subgroup of Primary Explanatory Variable", value = FALSE),
    shiny::uiOutput(ns("subgroup_ui")),
    shiny::uiOutput(ns("comparison_ui")),
    shiny::uiOutput(ns("reference_ui"))
  )
}

register_differential_group_selectors <- function( # nolint: object_length_linter.
    input, output, session, ps_obj,
    ids = c(primary = "group_var", secondary = "secondary_var", levels = "group_levels", reference = "reference_level"),
    primary = function() input[[ids[["primary"]]]], allow_continuous = FALSE,
    reference_available = function(group_var) TRUE) {
  metadata <- shiny::reactive({
    shiny::req(ps_obj())
    as.data.frame(phyloseq::sample_data(ps_obj()), stringsAsFactors = FALSE)
  })
  ready <- shiny::reactive(!is.null(ps_obj()) && shiny::isTruthy(input[[ids[["primary"]]]]))
  numeric_primary <- shiny::reactive(ready() && is.numeric(metadata()[[primary()]]))
  categorical <- shiny::reactive(!allow_continuous || !numeric_primary() || identical(input$primary_type, "categorical"))
  subgroup_active <- shiny::reactive(isTRUE(input$use_subgroup) && categorical())

  observed_levels <- function(values) {
    values <- as.character(values)
    sort(unique(values[!is.na(values) & nzchar(values)]))
  }

  selected_or_first <- function(previous, choices) {
    if (shiny::isTruthy(previous) && previous %in% choices) previous else utils::head(choices, 1L)
  }

  shiny::observeEvent(ps_obj(), {
    choices <- setdiff(names(metadata()), "SampleID")
    shiny::updateSelectInput(session, ids[["primary"]], choices = choices, selected = utils::head(choices, 1L))
  })

  if (allow_continuous) {
    output$primary_type_ui <- shiny::renderUI({
      shiny::req(numeric_primary())
      shiny::selectInput(session$ns("primary_type"), "Treat as",
                         choices = c("Continuous" = "continuous", "Categorical" = "categorical"))
    })
  }

  subgroup_choices <- shiny::reactive({
    meta <- metadata()
    variable <- primary()
    shiny::req(variable, variable %in% names(meta))
    list(
      levels = observed_levels(meta[[variable]]),
      secondary = setdiff(names(meta)[!vapply(meta, is.numeric, logical(1))], c("SampleID", variable))
    )
  })

  output$subgroup_ui <- shiny::renderUI({
    shiny::req(ready(), isTRUE(input$use_subgroup))
    if (!categorical()) {
      return(shiny::helpText("Treat the primary explanatory variable as categorical to select a subgroup."))
    }
    choices <- subgroup_choices()
    shiny::tagList(
      shiny::selectInput(session$ns("primary_level"), "Primary Explanatory Level to Include",
                         choices = choices$levels,
                         selected = selected_or_first(shiny::isolate(input$primary_level), choices$levels)),
      shiny::selectInput(session$ns(ids[["secondary"]]), "Secondary Grouping Variable",
                         choices = choices$secondary,
                         selected = selected_or_first(shiny::isolate(input[[ids[["secondary"]]]]), choices$secondary))
    )
  })

  secondary <- shiny::reactive({
    if (!subgroup_active()) return(NULL)
    variable <- input[[ids[["secondary"]]]]
    shiny::req(variable, variable %in% subgroup_choices()$secondary)
    variable
  })

  scope <- shiny::reactive({
    shiny::req(ready())
    meta <- metadata()
    primary_var <- primary()
    shiny::validate(shiny::need(primary_var %in% names(meta), "Select a primary explanatory variable from the current dataset."))
    if (subgroup_active()) {
      choices <- subgroup_choices()
      shiny::validate(shiny::need(length(choices$secondary) > 0L, "Select a categorical secondary grouping variable to compare within a subgroup."))
      shiny::req(input$primary_level, input$primary_level %in% choices$levels)
      meta <- meta[as.character(meta[[primary_var]]) %in% input$primary_level, , drop = FALSE]
    }
    secondary_var <- secondary()
    group_var <- if (is.null(secondary_var)) primary_var else secondary_var
    values <- stats::setNames(as.character(meta[[group_var]]), rownames(meta))
    list(primary_var = primary_var, secondary_var = secondary_var, group_var = group_var,
         values = values, levels = observed_levels(values))
  })

  output$comparison_ui <- shiny::renderUI({
    available <- character()
    if (ready()) {
      shiny::req(categorical())
      available <- scope()$levels
      shiny::req(length(available))
    }
    shiny::tagList(
      shiny::selectizeInput(session$ns(ids[["levels"]]), "2. Explanatory Variable Levels to Compare",
                            choices = available, selected = available, multiple = TRUE,
                            options = list(placeholder = "Select two or more levels to compare",
                                           plugins = list("remove_button"))),
      if (length(available) > 10L) {
        shiny::p(class = "text-warning-emphasis", sprintf(
          "This variable has %d observed levels. Review sample counts and keep the groups relevant to your analysis.",
          length(available)
        ))
      }
    )
  })

  output$reference_ui <- shiny::renderUI({
    choices <- character()
    if (ready()) {
      shiny::req(categorical())
      current <- scope()
      if (reference_available(current$group_var)) {
        choices <- intersect(current$levels, input[[ids[["levels"]]]])
      }
    }
    shiny::selectInput(session$ns(ids[["reference"]]), "3. Reference Level", choices = choices,
                       selected = selected_or_first(shiny::isolate(input[[ids[["reference"]]]]), choices))
  })

  selection <- shiny::reactive({
    current <- scope()
    # Preserve the selection order for models that use ordered contrasts.
    selected_levels <- intersect(input[[ids[["levels"]]]], current$levels)
    list(
      primary_var = current$primary_var,
      primary_level = if (subgroup_active()) input$primary_level,
      group_var = current$group_var,
      using_secondary = !is.null(current$secondary_var),
      selected_levels = as.character(selected_levels),
      selected_ids = names(current$values)[current$values %in% selected_levels],
      counts_by_level = vapply(as.character(selected_levels), function(level) sum(current$values %in% level), numeric(1))
    )
  })

  run_note <- shiny::reactive({
    if (!ready() || !categorical()) return(NULL)
    levels <- tryCatch(selection()$selected_levels, shiny.silent.error = function(e) character())
    if (length(levels) >= 3L) "Selecting three or more levels can make the analysis take a very long time."
  })

  list(categorical = categorical, subgroup_active = subgroup_active, secondary = secondary,
       selection = selection, run_note = run_note)
}
