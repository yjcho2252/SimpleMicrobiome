analysis_queue_path <- function(app_dir) {
  directory <- Sys.getenv("SIMPLEMICROBIOME_QUEUE_DIR")
  if (!nzchar(directory)) {
    instance <- digest::digest(c(normalizePath(app_dir, winslash = "/"), Sys.info()[["user"]]))
    directory <- file.path(dirname(tempdir()), paste0("simplemicrobiome-", instance))
  }
  dir.create(directory, recursive = TRUE, mode = "0700", showWarnings = FALSE)
  file.path(normalizePath(directory, winslash = "/", mustWork = TRUE), "analysis.sqlite")
}

analysis_queue_connect <- function(path) {
  db <- DBI::dbConnect(RSQLite::SQLite(), path, synchronous = "normal")
  DBI::dbExecute(db, "PRAGMA busy_timeout = 2000")
  db
}

analysis_queue_try_db <- function(operation) {
  tryCatch(operation, error = function(e) {
    if (!grepl("database( table| schema)? is (locked|busy)|SQLITE_(BUSY|LOCKED)",
               conditionMessage(e), ignore.case = TRUE)) stop(e)
    NULL
  })
}

analysis_queue_init <- function(db) {
  DBI::dbGetQuery(db, "PRAGMA journal_mode = WAL")
  DBI::dbWithTransaction(db, {
    DBI::dbExecute(db, "
      CREATE TABLE IF NOT EXISTS analysis_jobs (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        owner TEXT NOT NULL, slot TEXT NOT NULL, label TEXT NOT NULL,
        state TEXT NOT NULL, submitted REAL NOT NULL, started REAL, finished REAL,
        request BLOB, response BLOB, worker INTEGER
      )")
    if (!"worker" %in% DBI::dbListFields(db, "analysis_jobs")) {
      DBI::dbExecute(db, "ALTER TABLE analysis_jobs ADD COLUMN worker INTEGER")
    }
    DBI::dbExecute(db, "CREATE INDEX IF NOT EXISTS analysis_jobs_state ON analysis_jobs(state, id)")
    DBI::dbExecute(db, "CREATE INDEX IF NOT EXISTS analysis_jobs_owner ON analysis_jobs(owner, id)")
    DBI::dbExecute(db, "
      CREATE TABLE IF NOT EXISTS analysis_timings (
        id INTEGER PRIMARY KEY, label TEXT NOT NULL, seconds REAL NOT NULL
      )")
  })
}

analysis_queue_submit <- function(db, owner, slot, label, request) {
  payload <- serialize(request, NULL)
  DBI::dbWithTransaction(db, {
    analysis_queue_cancel(db, owner, slot)
    DBI::dbExecute(db, "
      INSERT INTO analysis_jobs (owner, slot, label, state, submitted, request)
      VALUES (?, ?, ?, 'queued', ?, ?)",
                   params = list(owner, slot, label, as.numeric(Sys.time()), list(payload)))
    DBI::dbGetQuery(db, "SELECT last_insert_rowid() AS id")$id[[1L]]
  })
}

analysis_queue_cancel <- function(db, owner, slot) {
  DBI::dbExecute(db, "
    DELETE FROM analysis_jobs WHERE owner = ? AND slot = ? AND state = 'queued'",
                 params = list(owner, slot))
}

analysis_queue_worker_lock <- function(path, worker) {
  suffix <- if (worker == 1L) ".worker" else paste0(".worker-", worker)
  filelock::lock(paste0(path, suffix), timeout = 0)
}

analysis_queue_recover_worker <- function(db, worker) {
  interrupted <- serialize(list(ok = FALSE, message = "Analysis was interrupted. Please submit it again."), NULL)
  DBI::dbExecute(db, "
    UPDATE analysis_jobs SET state = 'failed', finished = ?, request = NULL, response = ?
    WHERE state = 'running' AND COALESCE(worker, 1) = ?",
                 params = list(as.numeric(Sys.time()), list(interrupted), worker))
}

analysis_queue_claim <- function(db, worker) {
  DBI::dbWithTransaction(db, {
    # Make the first statement a write so selection and assignment are atomic.
    claimed <- DBI::dbExecute(db, "
      UPDATE analysis_jobs SET state = 'running', worker = ?
      WHERE id = (SELECT id FROM analysis_jobs WHERE state = 'queued' ORDER BY id LIMIT 1)",
                              params = list(worker))
    if (claimed) {
      DBI::dbExecute(db, "
        UPDATE analysis_jobs SET started = ? WHERE state = 'running' AND worker = ?",
                     params = list(as.numeric(Sys.time()), worker))
      DBI::dbGetQuery(db, "
        SELECT id, label, started FROM analysis_jobs WHERE state = 'running' AND worker = ?",
                      params = list(worker))
    }
  })
}

analysis_queue_worker <- function(path, app_dir, worker = 1L) {
  lock <- analysis_queue_worker_lock(path, worker)
  if (is.null(lock)) return(invisible(NULL))
  on.exit(filelock::unlock(lock), add = TRUE, after = TRUE)
  db <- analysis_queue_connect(path)
  on.exit(DBI::dbDisconnect(db), add = TRUE, after = FALSE)
  analysis_queue_recover_worker(db, worker)
  cutoff <- as.numeric(Sys.time()) - 24 * 3600
  DBI::dbExecute(db, "
    DELETE FROM analysis_jobs WHERE state != 'running'
      AND (owner = '' OR COALESCE(finished, submitted) < ?)",
                 params = list(cutoff))

  suppressPackageStartupMessages({
    library(shiny)
    library(phyloseq)
    library(dplyr)
    library(vegan)
  })
  for (file in list.files(file.path(app_dir, "modules", "shared"), "\\.R$", full.names = TRUE)) {
    sys.source(file, envir = globalenv())
  }

  idle_since <- Sys.time()
  repeat {
    # Check without a write lock when the queue is idle.
    waiting <- DBI::dbGetQuery(db, "SELECT 1 FROM analysis_jobs WHERE state = 'queued' LIMIT 1")
    job <- if (nrow(waiting)) analysis_queue_try_db(analysis_queue_claim(db, worker))
    if (is.null(job) || !nrow(job)) {
      if (difftime(Sys.time(), idle_since, units = "secs") >= 15) break
      Sys.sleep(0.2)
      next
    }

    id <- job$id[[1L]]
    request <- NULL
    response <- tryCatch({
      input <- DBI::dbGetQuery(db, "SELECT request FROM analysis_jobs WHERE id = ?", params = list(id))
      request <- unserialize(input$request[[1L]])
      list(ok = TRUE, value = request$compute(request$inputs))
    }, shiny.silent.error = function(e) {
      detail <- conditionMessage(e)
      list(ok = FALSE, message = if (nzchar(detail)) detail else "Analysis inputs are incomplete.")
    }, error = function(e) {
      message(job$label[[1L]], " failed: ", conditionMessage(e))
      detail <- if (isTRUE(request$report_errors)) conditionMessage(e) else
        "Analysis failed. Check the data and settings before submitting again."
      list(ok = FALSE, message = detail)
    })
    finished <- as.numeric(Sys.time())
    payload <- serialize(response, NULL)
    DBI::dbWithTransaction(db, {
      DBI::dbExecute(db, "
        UPDATE analysis_jobs SET state = ?, finished = ?, request = NULL, response = ?
        WHERE id = ? AND state = 'running' AND worker = ?",
                     params = list(if (response$ok) "done" else "failed", finished,
                                   list(payload), id, worker))
      if (response$ok && is.finite(job$started[[1L]])) {
        DBI::dbExecute(db, "INSERT INTO analysis_timings VALUES (?, ?, ?)",
                       params = list(id, job$label[[1L]], max(0, finished - job$started[[1L]])))
        DBI::dbExecute(db, "DELETE FROM analysis_timings WHERE id NOT IN
          (SELECT id FROM analysis_timings WHERE label = ? ORDER BY id DESC LIMIT 100) AND label = ?",
                       params = rep(list(job$label[[1L]]), 2L))
      }
      DBI::dbExecute(db, "DELETE FROM analysis_jobs WHERE finished IS NOT NULL AND owner = ''")
    })
    idle_since <- Sys.time()
  }
  invisible(NULL)
}

analysis_queue_service <- function(app_dir) {
  configured <- Sys.getenv("SIMPLEMICROBIOME_QUEUE_WORKERS", unset = "4")
  worker_count <- suppressWarnings(as.integer(configured))
  if (is.na(worker_count) || !grepl("^[1-9][0-9]*$", configured)) {
    stop("SIMPLEMICROBIOME_QUEUE_WORKERS must be a positive integer.", call. = FALSE)
  }
  path <- analysis_queue_path(app_dir)
  db <- analysis_queue_connect(path)
  analysis_queue_init(db)
  processes <- vector("list", worker_count)
  worker_logs <- character(worker_count)
  checked_at <- 0
  ensure_worker <- function(new_request = FALSE) {
    now <- as.numeric(Sys.time())
    if (!new_request && now - checked_at < 2) return(invisible(NULL))
    checked_at <<- now
    workload <- DBI::dbGetQuery(db, "
      SELECT state, COALESCE(worker, 1) AS worker, COUNT(*) AS jobs
      FROM analysis_jobs WHERE state IN ('queued', 'running') GROUP BY state, worker")
    assigned <- workload$worker[workload$state == "running"]
    pending <- sum(workload$jobs)
    live <- 0L
    vacant <- integer()
    for (worker in union(seq_len(worker_count), assigned)) {
      if (worker <= worker_count) {
        process <- processes[[worker]]
        if (!is.null(process)) {
          if (process$is_alive()) {
            live <- live + 1L
            next
          }
          log_file <- worker_logs[[worker]]
          tryCatch(process$get_result(), error = function(e) {
            details <- if (file.exists(log_file)) tail(readLines(log_file, warn = FALSE), 12L)
            message("Analysis queue worker ", worker, " exited: ", conditionMessage(e),
                    if (length(details)) paste0("\n", paste(details, collapse = "\n")))
          })
          unlink(log_file)
          processes[worker] <<- list(NULL)
        }
      }
      lock <- analysis_queue_worker_lock(path, worker)
      if (is.null(lock)) {
        live <- live + 1L
        next
      }
      tryCatch({
        if (worker %in% assigned) pending <- pending - analysis_queue_recover_worker(db, worker)
      }, finally = filelock::unlock(lock))
      if (worker <= worker_count) vacant <- c(vacant, worker)
    }
    # Start only as many workers as there are active requests.
    needed <- max(0L, min(worker_count, pending) - live)
    for (worker in head(vacant, needed)) {
      log_file <- tempfile("analysis-queue-worker-", fileext = ".log")
      process <- tryCatch(callr::r_bg(function(path, app_dir, worker) {
        source(file.path(app_dir, "modules", "shared", "analysis_queue.R"), encoding = "UTF-8")
        analysis_queue_worker(path, app_dir, worker)
      }, args = list(path, app_dir, worker), stdout = NULL, stderr = log_file,
      user_profile = FALSE, supervise = TRUE), error = function(e) {
        message("Could not start analysis queue worker ", worker, ": ", conditionMessage(e))
        unlink(log_file)
        NULL
      })
      processes[worker] <<- list(process)
      worker_logs[[worker]] <<- log_file
    }
    invisible(NULL)
  }
  list(db = db, worker_count = worker_count, ensure_worker = ensure_worker)
}

analysis_queue_client <- function(service, session) {
  db <- service$db
  owner <- session$token
  session$onSessionEnded(function() {
    DBI::dbWithTransaction(db, {
      DBI::dbExecute(db, "DELETE FROM analysis_jobs WHERE owner = ? AND state != 'running'",
                     params = list(owner))
      DBI::dbExecute(db, "UPDATE analysis_jobs SET owner = '' WHERE owner = ? AND state = 'running'",
                     params = list(owner))
    })
  })
  poll <- shiny::reactive({
    shiny::invalidateLater(750, session)
    as.numeric(Sys.time())
  })
  list(
    worker_count = service$worker_count,
    submit = function(slot, label, request) {
      id <- analysis_queue_submit(db, owner, slot, label, request)
      analysis_queue_try_db(service$ensure_worker(new_request = TRUE))
      id
    },
    cancel = function(slot) analysis_queue_cancel(db, owner, slot),
    find = function(id) {
      DBI::dbGetQuery(db, "
      SELECT state, response FROM analysis_jobs WHERE id = ? AND owner = ?",
                      params = list(id, owner))
    },
    snapshot = function() {
      poll()
      DBI::dbWithTransaction(db, {
        # Both lists must describe the same queue state.
        own <- DBI::dbGetQuery(db, "
          SELECT id, label, state, submitted, started, finished FROM analysis_jobs WHERE owner = ? ORDER BY id",
                               params = list(owner))
        active <- DBI::dbGetQuery(db, "
          SELECT id, label, state, started FROM analysis_jobs
          WHERE state IN ('queued', 'running') ORDER BY id")
        list(own = own, active = active)
      })
    },
    timings = function() DBI::dbGetQuery(db, "SELECT label, seconds FROM analysis_timings"),
    ensure_worker = service$ensure_worker
  )
}

queued_analysis <- function(label, prepare, compute, helpers = list(), trigger = NULL,
                            session = shiny::getDefaultReactiveDomain(), active = NULL,
                            report_errors = FALSE) {
  client <- session$userData$analysis_queue
  if (is.null(client)) {
    result <- shiny::reactive({
      if (!is.null(active)) req_active_analysis(active)
      compute(prepare())
    })
    return(if (is.null(trigger)) result else shiny::bindEvent(result, trigger()))
  }
  slot <- session$ns(label)
  requested <- shiny::reactive(prepare())
  manual <- !is.null(trigger)
  request <- if (manual) shiny::bindEvent(requested, trigger()) else shiny::debounce(requested, 350)
  last_inputs <- NULL
  last_id <- NULL
  cancel_previous <- function() {
    if (is.null(last_id)) return(invisible(NULL))
    client$cancel(slot)
    last_id <<- NULL
  }
  busy <- shiny::reactiveVal(FALSE)
  job <- shiny::reactive({
    if (!manual) {
      current <- tryCatch(requested(), shiny.silent.error = function(e) {
        cancel_previous()
        stop(e)
      })
      if (!is.null(last_id) && identical(current, last_inputs)) return(last_id)
      if (!is.null(active)) req_active_analysis(active)
      if (!identical(current, request())) {
        cancel_previous()
        analysis_queue_pending(plot_loading_message())
      }
    }
    inputs <- request()
    if (manual || is.null(last_id) || !identical(last_inputs, inputs)) {
      worker_env <- list2env(helpers, parent = globalenv())
      for (name in names(helpers)) {
        if (is.function(helpers[[name]])) {
          helper <- helpers[[name]]
          environment(helper) <- worker_env
          worker_env[[name]] <- helper
        }
      }
      worker_compute <- compute
      environment(worker_compute) <- worker_env
      last_id <<- client$submit(slot, label,
                                list(inputs = inputs, compute = worker_compute, report_errors = report_errors))
      last_inputs <<- inputs
    }
    last_id
  })
  watched_id <- shiny::reactiveVal(NULL)
  completed <- shiny::reactiveVal(NULL)
  # Keep timer invalidations local so pending jobs do not redraw their outputs.
  shiny::observe({
    id <- watched_id()
    shiny::req(!is.null(id))
    row <- analysis_queue_try_db({
      current <- client$find(id)
      if (nrow(current) && current$state %in% c("queued", "running")) client$ensure_worker()
      current
    })
    if (is.null(row) || (nrow(row) && row$state %in% c("queued", "running"))) {
      shiny::invalidateLater(500, session)
      return(invisible(NULL))
    }
    outcome <- if (nrow(row)) {
      unserialize(row$response[[1L]])
    } else {
      list(ok = FALSE, message = "This analysis request expired. Submit it again.")
    }
    completed(list(id = id, outcome = outcome))
    busy(FALSE)
    watched_id(NULL)
  })
  response <- shiny::reactive({
    id <- job()
    current <- completed()
    if (identical(current$id, id)) return(current$outcome)
    watched_id(id)
    busy(TRUE)
    analysis_queue_pending(plot_loading_message())
  })
  result <- shiny::reactive({
    outcome <- response()
    shiny::validate(shiny::need(outcome$ok, outcome$message), errorClass = "analysis-failed")
    outcome$value
  })
  if (manual) {
    shiny::observe(tryCatch(response(), shiny.silent.error = function(e) NULL))
  }
  attr(result, "busy") <- busy
  attr(result, "outcome") <- response
  result
}

# Computes in the app process instead of the analysis queue, for quick steps where a queue
# round trip costs more than the work. Like queued_analysis(), it reuses the last result
# while prepare() returns identical inputs, so upstream invalidations do not recompute it.
cached_analysis <- function(prepare, compute) {
  last_inputs <- NULL
  last_value <- NULL
  has_value <- FALSE
  shiny::reactive({
    inputs <- prepare()
    if (has_value && identical(inputs, last_inputs)) return(last_value)
    value <- compute(inputs)
    last_inputs <<- inputs
    last_value <<- value
    has_value <<- TRUE
    value
  })
}

analysis_queue_pending <- function(message) {
  shiny::validate(shiny::need(FALSE, message), errorClass = "analysis-queue-pending")
}

queued_analysis_outcome <- function(result) {
  outcome <- attr(result, "outcome")
  if (is.null(outcome)) list(ok = TRUE, value = result()) else outcome()
}

queued_calculation <- function(label, compute) {
  inputs <- shiny::reactiveVal(NULL)
  result <- queued_analysis(label, function() shiny::req(inputs()), compute)
  function(request) {
    inputs(request)
    result()
  }
}

require_analysis_queue_tab <- function(session, tab) {
  active <- session$userData$active_plot_tab
  if (!is.null(active)) req_active_analysis(function() identical(active(), tab))
}

register_queue_button <- function(result, running, session, message, id, label) {
  busy <- attr(result, "busy")
  if (is.null(busy)) return(invisible(NULL))
  shiny::observeEvent(busy(), {
    pending <- busy()
    running(pending)
    session$sendCustomMessage("analysis-queue-result-pending", list(
      id = session$ns(paste0(id, "_queue_results")), pending = pending
    ))
    session$sendCustomMessage(message, list(
      id = session$ns(id), disabled = pending, running = pending,
      label = if (pending) "Running..." else label
    ))
  })
}

analysis_queue_start_bounds <- function(queued, running, worker_count, timings, now) {
  estimate <- function(label, spent = NULL) {
    samples <- timings[[label]]
    if (length(samples) < 5L) return(c(0, Inf))
    bounds <- stats::quantile(samples, c(0.25, 0.9), names = FALSE)
    if (is.null(spent)) return(bounds)
    if (!is.finite(spent)) return(c(0, Inf))
    spent <- max(0, spent)
    if (spent >= bounds[[2L]]) return(c(0, Inf))
    pmax(0, bounds - spent)
  }
  available <- matrix(0, nrow = max(worker_count, nrow(running)), ncol = 2L)
  for (i in seq_len(nrow(running))) {
    available[i, ] <- estimate(running$label[[i]], now - running$started[[i]])
  }
  starts <- matrix(0, nrow = nrow(queued), ncol = 2L)
  # Simulate FIFO dispatch for the lower and upper duration estimates.
  for (i in seq_len(nrow(queued))) {
    duration <- estimate(queued$label[[i]])
    for (bound in 1:2) {
      next_worker <- which.min(available[, bound])
      starts[i, bound] <- available[next_worker, bound]
      available[next_worker, bound] <- starts[i, bound] + duration[[bound]]
    }
  }
  starts
}

# Short jobs can start and finish between two polls. Naming the last one shows that it ran.
analysis_queue_last_result <- function(jobs) {
  jobs <- jobs[jobs$state %in% c("done", "failed") & is.finite(jobs$finished), , drop = FALSE]
  if (!nrow(jobs)) return(NULL)
  job <- jobs[which.max(jobs$finished), , drop = FALSE]
  if (job$state == "failed") return(sprintf("Last analysis did not complete: %s", job$label))
  seconds <- job$finished - job$started
  if (!is.finite(seconds)) return(sprintf("Last completed: %s", job$label))
  sprintf("Last completed: %s (%s)", job$label,
          if (seconds < 0.1) "under 0.1 s" else sprintf("%.1f s", seconds))
}

analysis_queue_summary <- function(own, active, worker_count, last = NULL) {
  if (!nrow(own)) {
    return(paste(c("No analyses in progress or waiting to start", last), collapse = " \u00b7 "))
  }

  job <- own[which.max(own$id), , drop = FALSE]
  analysis <- sub(" / .*", "", job$label)
  plot <- switch(analysis,
    "Association Heatmap" = "heatmap",
    "Taxa Bar Plot" = "bar plot",
    "Taxa Bubble Plot" = "bubble plot",
    "Taxa Correlogram" = "correlogram",
    NULL
  )

  if (job$state == "running") {
    result <- if (is.null(plot)) paste(analysis, "results") else plot
    status <- sprintf("We\u2019re preparing your %s.", result)
  } else {
    name <- if (is.null(plot)) paste(analysis, "analysis") else plot
    queued <- active[active$state == "queued", , drop = FALSE]
    position <- match(job$id, queued$id)
    available <- worker_count - sum(active$state == "running")
    if (position <= max(1L, available)) {
      status <- sprintf("Your %s is next in line.", name)
    } else {
      ahead <- position - 1L
      status <- sprintf(ngettext(ahead,
                          "Your %s will start after %d other analysis starts.",
                          "Your %s will start after %d other analyses start."
                        ), name, ahead)
    }
  }

  others <- nrow(own) - 1L
  if (!others) return(status)
  paste(status, sprintf(ngettext(others, "%d other active job", "%d other active jobs"), others),
        sep = " \u00b7 ")
}

analysis_queue_panel <- function(client) {
  state <- shiny::reactive({
    snapshot <- analysis_queue_try_db({
      current <- client$snapshot()
      if (nrow(current$active)) client$ensure_worker()
      current
    })
    shiny::req(!is.null(snapshot), cancelOutput = TRUE)
    active <- snapshot$active
    own <- snapshot$own[snapshot$own$id %in% active$id, , drop = FALSE]
    list(active = active, own = own, last = analysis_queue_last_result(snapshot$own))
  })
  list(summary = shiny::renderText({
    current <- state()
    analysis_queue_summary(current$own, current$active, client$worker_count, current$last)
  }), details = shiny::renderUI({
    current <- state()
    active <- current$active
    own <- current$own
    if (!nrow(own)) {
      return(shiny::tags$p(class = "mb-0", "No active analyses in this session.", current$last))
    }
    queued <- active[active$state == "queued", , drop = FALSE]
    running <- active[active$state == "running", , drop = FALSE]

    now <- as.numeric(Sys.time())
    elapsed <- function(s) {
      seconds <- as.integer(max(0, s))
      if (seconds < 60) sprintf("%ds", seconds) else sprintf("%dm %02ds", seconds %/% 60, seconds %% 60)
    }
    worker_count <- client$worker_count
    starts <- if (any(own$state == "queued")) {
      history <- analysis_queue_try_db(client$timings())
      timings <- if (is.null(history)) list() else split(history$seconds, history$label)
      analysis_queue_start_bounds(queued, running, worker_count, timings, now)
    }
    describe <- function(i) {
      mine <- own[i, , drop = FALSE]
      if (mine$state == "running") {
        detail <- if (is.finite(mine$started)) {
          paste("Running for", elapsed(now - mine$started))
        } else {
          "Running"
        }
        return(paste(mine$label, detail, sep = " \u00b7 "))
      }
      position <- match(mine$id, queued$id)
      if (is.na(position)) return(NULL)
      bounds <- starts[position, ]
      eta <- if (position <= worker_count - nrow(running)) {
        " \u00b7 Next to start"
      } else if (all(is.finite(bounds))) {
        sprintf(" \u00b7 Estimated start in %s\u2013%s", elapsed(floor(bounds[1L])), elapsed(ceiling(bounds[2L])))
      } else {
        " \u00b7 Start time unavailable"
      }
      sprintf("%s \u00b7 Position %d \u00b7 Waiting %s%s", mine$label, position,
              elapsed(now - mine$submitted), eta)
    }
    shiny::tags$ul(class = "mb-0", lapply(seq_len(nrow(own)), function(i) {
      shiny::tags$li(describe(i))
    }))
  }))
}
