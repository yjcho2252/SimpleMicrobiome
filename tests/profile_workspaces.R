# Run from the project root with Rscript --vanilla tests/profile_workspaces.R.
# Keep the analysis queue and Sass cache separate from running app sessions.
options(sass.cache = file.path(tempdir(), "sass"))
Sys.setenv(SIMPLEMICROBIOME_QUEUE_DIR = file.path(tempdir(), "queue"))

check_workspaces <- function(enabled) {
  Sys.setenv(SIMPLEMICROBIOME_ENABLE_SHOTGUN = if (enabled) "true" else "false")
  suppressPackageStartupMessages(source("app.R", encoding = "UTF-8"))
  on.exit(DBI::dbDisconnect(analysis_queue$db))
  page_for <- function(query) htmltools::renderTags(ui(list(QUERY_STRING = query)))$html
  amplicon_page <- page_for("")
  shotgun_page <- page_for("?mode=shotgun")
  has <- function(page, text) grepl(text, page, fixed = TRUE)
  # The disabled preview ignores the mode parameter.
  stopifnot(identical(analysis_mode("?mode=shotgun"), if (enabled) "shotgun" else "amplicon"),
            identical(analysis_mode("?mode=other"), "amplicon"), identical(analysis_mode(NULL), "amplicon"),
            identical(has(shotgun_page, "Functional Profiles"), enabled),
            identical(has(shotgun_page, 'data-value="Functional MaAsLin3"'), enabled),
            identical(has(amplicon_page, "Shotgun Metagenomics"), enabled),
            !has(amplicon_page, "Functional Profiles"), has(amplicon_page, 'data-value="ANCOM-BC2"'),
            !has(shotgun_page, 'data-value="Shotgun"'),
            "Chao1" %in% profile_diversity_methods()$alpha,
            !"Chao1" %in% profile_diversity_methods(TRUE)$alpha,
            "aitchison" %in% profile_diversity_methods(TRUE)$beta)
  # Each page contains only its own modules and still loads the shared scripts once.
  count <- function(page, text) lengths(regmatches(page, gregexpr(text, page, fixed = TRUE)))
  stopifnot(has(amplicon_page, 'id="mod_fileload-'), !has(amplicon_page, 'id="sg_'), !has(amplicon_page, 'id="fn_'),
            count(amplicon_page, "fileload-session.js") == 1L, count(amplicon_page, "heatmap-loading.js") == 1L)
  if (enabled) {
    stopifnot(!has(shotgun_page, 'id="mod_fileload-'), !has(shotgun_page, 'id="mod_beta-'),
              !has(shotgun_page, 'data-value="ANCOM-BC2"'), !has(shotgun_page, "SPIEC-EASI</"),
              has(shotgun_page, ".file-input-row"), count(shotgun_page, "fileload-session.js") == 1L,
              count(shotgun_page, "heatmap-loading.js") == 1L)
  }

  testServer(app_server("amplicon"), {
    session$setInputs("mod_taxa_comparison-group_var" = "Control")
    stopifnot(identical(workspace$taxa_comparison_input$group_var, "Control"))
    # testServer does not populate browser defaults for hidden controls.
    session$setInputs(tab_panel_main = "Data Loading", "mod_heatmap-value_scale" = "raw",
                      "mod_fileload-example_dataset" = "mock", "mod_fileload-load_example" = 1)
    session$flushReact()
    stopifnot(phyloseq::nsamples(workspace$data()) == 27,
              grepl("mod_fileload-next_step", output[["mod_fileload-load_status"]]$html, fixed = TRUE),
              grepl("Data loaded successfully.", output[["mod_fileload-load_status"]]$html, fixed = TRUE))
  })

  if (enabled) testServer(app_server("shotgun"), {
    shotgun <- workspace
    menu <- function(name) shotgun$menus()[[name]]
    session$setInputs(tab_panel_main = "Data Loading", analysis_type = "shotgun")
    stopifnot(!any(shotgun$menus()))
    session$setInputs("sg_heatmap-value_scale" = "raw", "fn_heatmap-value_scale" = "raw",
                      "shotgun_load-use_taxa" = TRUE, "shotgun_load-use_function" = TRUE, "shotgun_load-example" = 1)
    session$flushReact()
    stopifnot(grepl("shotgun_load-next_step", output[["shotgun_load-status"]]$html, fixed = TRUE),
              grepl("Data loaded successfully.", output[["shotgun_load-status"]]$html, fixed = TRUE),
              grepl("Loaded profile details", output[["shotgun_load-status"]]$html, fixed = TRUE))
    stopifnot(all(shotgun$menus()))
    session$setInputs(tab_panel_main = "Preprocessing", "shotgun_prep-rank" = "Genus",
                      "shotgun_prep-group_var" = "Group", "shotgun_prep-order_by" = "Subject")
    prep <- shotgun$taxa$prep
    stopifnot(ncol(prep$data()$abundance) == 6L, identical(shotgun$features()$excluded, "S06"))
    session$setInputs("shotgun_prep-samples_rows_selected" = c(1L, 3L, 4L),
                      "shotgun_prep-preview_family" = "functional")
    ids <- c("S01", "S04", "S03")
    stopifnot(identical(ids, colnames(prep$data()$abundance)),
              identical(ids, colnames(shotgun$features()$values)))
    session$setInputs("shotgun_prep-edit_metadata" = 1)
    session$setInputs("shotgun_prep-metadata_cell" = list(row = 1L, col = 1L))
    session$setInputs("shotgun_prep-edit_value" = "Edited", "shotgun_prep-save_draft" = 1)
    session$setInputs("shotgun_prep-apply_metadata" = 1)
    stopifnot(identical(prep$data()$metadata, shotgun$features()$metadata),
              prep$data()$metadata$Group[1] == "Edited")
    before <- shotgun$features()
    session$setInputs("shotgun_prep-fn_percent" = TRUE)
    stopifnot(identical(before, shotgun$features()))
    session$setInputs(tab_panel_main = "Taxa Bar Plot", "sg_bar-tax_level" = "Genus")
    stopifnot(active_tab() == "Shotgun Taxa Bar Plot", grepl("MetaPhlAn", output[["sg_bar-shotgun_info"]]$html))
    session$setInputs("shotgun_load-use_taxa" = FALSE)
    stopifnot(grepl("Waiting for input files...", output[["shotgun_load-status"]]$html, fixed = TRUE),
              !grepl("shotgun_load-next_step", output[["shotgun_load-status"]]$html, fixed = TRUE))
    stopifnot(!shotgun$menus()[["Functional Profiles"]], !shotgun$menus()[["Diversity"]])
    session$setInputs("shotgun_load-fn_source" = "meteor", "shotgun_load-kind" = "modules",
                      "shotgun_load-example" = 2)
    session$setInputs(tab_panel_main = "Preprocessing", "shotgun_prep-module_type" = "GBM")
    stopifnot(!shotgun$menus()[["Taxa Profiles"]], !shotgun$menus()[["Functional Contribution"]],
              shotgun$menus()[["Differential Abundance"]], !shotgun$menus()[["MaAsLin3"]],
              shotgun$menus()[["Functional MaAsLin3"]], !shotgun$menus()[["Random Forest"]],
              shotgun$menus()[["Association"]], shotgun$menus()[["Functional Correlogram"]],
              !shotgun$menus()[["Taxa Correlogram"]], !shotgun$menus()[["Function-Taxa Correlation"]],
              shotgun$menus()[["Functional Profiles"]], nrow(shotgun$features()$values) == 2L)
    session$setInputs(tab_panel_main = "Pathway Bar Plot")
    stopifnot(grepl("Meteor2", output[["fn_bar-shotgun_info"]]$html))
    session$setInputs(tab_panel_main = "Data Loading", "shotgun_load-use_taxa" = TRUE,
                      "shotgun_load-use_function" = FALSE, "shotgun_load-example" = 3)
    stopifnot(shotgun$menus()[["Diversity"]], !shotgun$menus()[["Functional Profiles"]],
              shotgun$menus()[["MaAsLin3"]], !shotgun$menus()[["Functional MaAsLin3"]])
  })
  message(if (enabled) "Integrated shotgun workspace passed" else "Default workspace passed")
}

# Shotgun jobs often finish between two polls, so the panel names the last result.
check_queue_summary <- function() {
  jobs <- data.frame(id = 1:3, label = c("First", "Second", "Third"), state = c("done", "done", "running"),
                     submitted = 1, started = c(1, 2, 3), finished = c(1.05, 4.5, NA))
  last <- analysis_queue_last_result(jobs)
  stopifnot(identical(last, "Last completed: Second (2.5 s)"),
            identical(analysis_queue_last_result(jobs[1, ]), "Last completed: First (under 0.1 s)"),
            is.null(analysis_queue_last_result(jobs[3, ])), is.null(analysis_queue_last_result(jobs[0, ])),
            grepl("Second", analysis_queue_summary(jobs[0, ], jobs[0, ], 4L, last), fixed = TRUE))
  jobs$state[2] <- "failed"
  stopifnot(identical(analysis_queue_last_result(jobs), "Last analysis did not complete: Second"))
}

check_workspaces(FALSE)
check_queue_summary()
check_workspaces(TRUE)
