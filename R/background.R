# Portable background analyses. Only explicit data/parameter snapshots cross
# into the worker; never serialize a Shiny session, reactiveValues, or API key.
vm_worker_dispatch <- function(task, args, progress) {
  report <- function(label) {
    fraction <- NULL
    if (task == "preprocess") fraction <- if (grepl("Run PCA", label)) .8 else
      if (grepl("Scale", label)) .55 else if (grepl("Select", label)) .35 else .1
    if (task == "cluster") fraction <- if (grepl("Publish", label)) .95 else
      if (grepl("Run UMAP", label)) .7 else if (grepl("Find", label)) .4 else .1
    progress(fraction, label)
  }
  switch(task,
    preprocess = do.call(vm_preprocess, c(args, list(progress = report))),
    qc = { progress(.1, "Evaluate QC thresholds and subset retained cells"); do.call(vm_filter_qc, args) },
    save_object = {
      progress(.1, "Serialize current Seurat object")
      saveRDS(args$obj, args$path, compress = FALSE)
      progress(.95, "Verify saved object")
      if (!file.exists(args$path) || file.info(args$path)$size <= 0) stop("Object serialization failed.")
      args$path
    },
    load_upload = do.call(vm_load_uploaded_data, args),
    cluster = do.call(vm_cluster, c(args, list(progress = report))),
    enrichment = do.call(vm_enrichment_run, c(args, list(progress = progress))),
    moran = do.call(vm_moran, c(args, list(progress = progress))),
    neighborhood = do.call(vm_neighborhood_enrichment, c(args, list(progress = progress))),
    annotation_markers = do.call(vm_annotation_find_markers, args),
    singler = do.call(vm_annotate_singler, c(args, list(progress = progress))),
    markers = do.call(vm_find_markers, args),
    gene_analysis = do.call(vm_gene_analysis, c(args, list(progress = progress))),
    condition = do.call(vm_condition_de, args),
    pseudobulk = do.call(vm_pseudobulk_de, c(args, list(progress = progress))),
    niches = do.call(vm_build_niches, c(args, list(progress = progress))),
    lr = do.call(vm_lr_screen, c(args, list(progress = progress))),
    cellchat = do.call(vm_cellchat_run, c(args, list(progress = progress))),
    cellchat_overview = do.call(vm_cellchat_overview_results, c(args, list(progress = progress))),
    cellchat_pathway = do.call(vm_cellchat_pathway_results, c(args, list(progress = progress))),
    network = do.call(vm_gene_network, args),
    bulk = do.call(vm_bulk_worker, c(args, list(progress = progress))),
    trajectory_learn = do.call(vm_trajectory_learn_graph, c(args, list(progress = progress))),
    trajectory_order = do.call(vm_trajectory_order_cells, c(args, list(progress = progress))),
    trajectory_genes = do.call(vm_trajectory_test_genes, c(args, list(progress = progress))),
    trajectory_geneplots = do.call(vm_trajectory_geneplots, c(args, list(progress = progress))),
    doublets = do.call(vm_call_doublets, c(args, list(progress = progress))),
    rebuild_singlets = do.call(vm_rebuild_singlets, c(args, list(progress = progress))),
    examples = do.call(vm_install_example_bundle, c(args, list(progress = progress))),
    load_example = if (identical(args$source, "image_example")) vm_load_example() else vm_load_condition_example(),
    stop("Unknown background analysis: ", task))
}

vm_load_uploaded_data <- function(counts, metadata, mapping, images = NULL, transform = NULL,
                                  molecules = NULL, boundaries = NULL, z = 2L, max_molecules = 250000L) {
  if (length(counts) > 1L) return(vm_load_multiple_datasets(counts, metadata, mapping))
  ds <- vm_load_dataset(counts, metadata, images, transform, molecules, boundaries,
    z = z, max_molecules = max_molecules, dataset_name = paste("Uploaded MERSCOPE:", mapping$sample[1]))
  vm_attach_sample_metadata(ds, mapping)
}

vm_worker_entry <- function(app_dir, task, args, event_file) {
  options(cli.num_colors = 1L, crayon.enabled = FALSE)
  Sys.setenv(NO_COLOR = "1", R_CLI_NUM_COLORS = "1", CLICOLOR = "0")
  setwd(app_dir)
  source("global.R", local = globalenv())
  emit <- function(fraction = NULL, label = "", level = "INFO") {
    if (identical(level, "INFO") && startsWith(trimws(label), ">")) level <- "COMMAND"
    event <- jsonlite::toJSON(list(fraction = fraction, label = vm_console_text(label),
      level = level, time = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      auto_unbox = TRUE, null = "null")
    cat(event, "\n", file = event_file, append = TRUE, sep = "")
  }
  # Seurat sometimes emits one '*' per message. Preserve that output as a
  # combined line instead of flooding the live console with dozens of rows.
  progress_chars <- ""
  flush_progress <- function() {
    if (nzchar(progress_chars)) emit(NULL, paste("Package progress:", progress_chars), "MESSAGE")
    progress_chars <<- ""
  }
  on.exit(flush_progress(), add = TRUE)
  report <- function(fraction = NULL, label = "", level = "INFO") {
    flush_progress(); emit(fraction, label, level)
  }
  emit(0.01, "Worker ready; analysis is running")
  emit(NULL, '> source("global.R")', "COMMAND")
  emit(NULL, paste0("> ", vm_worker_command(task, args)), "COMMAND")
  result <- withCallingHandlers(vm_worker_dispatch(task, args, report),
    message = function(m) {
      line <- trimws(vm_console_text(conditionMessage(m)))
      if (nzchar(line) && grepl("^[*#=|. -]+$", line)) {
        progress_chars <<- paste0(progress_chars, line)
        if (nchar(progress_chars) >= 80L) flush_progress()
      } else if (nzchar(line)) {
        flush_progress(); emit(NULL, line, "MESSAGE")
      }
      invokeRestart("muffleMessage")
    },
    warning = function(w) { flush_progress(); emit(NULL, trimws(conditionMessage(w)), "WARNING"); invokeRestart("muffleWarning") })
  flush_progress()
  emit(0.99, "Analysis finished; returning results")
  result
}

vm_background_runner <- function(shared, session, session_dir) {
  active <- NULL
  cancel_active <- NULL
  close_active_progress <- NULL
  busy <- shiny::reactiveVal(FALSE)
  cancellable <- shiny::reactiveVal(FALSE)
  alive <- TRUE
  start <- function(task, args, id, title, on_success, on_error = NULL) {
    if (isTRUE(shiny::isolate(busy()))) {
      shiny::showNotification("An analysis is already running. Wait for it to finish.", type = "warning")
      return(invisible(FALSE))
    }
    if (!requireNamespace("callr", quietly = TRUE)) stop("Install callr to run background analyses.")
    # Protect the API-key promise: no secret-bearing parameter is permitted.
    if (any(grepl("api.?key|password|secret|token", names(args), ignore.case = TRUE)))
      stop("Secret-bearing arguments cannot be passed to a disk-backed worker.")
    event_file <- tempfile("vm_events_", tmpdir = session_dir, fileext = ".jsonl")
    seen <- 0L
    current_fraction <- 0.01
    last_output <- Sys.time()
    started_at <- last_output
    last_native_update <- 0
    last_phase <- "Starting background analysis"
    progress <- shiny::Progress$new(session, min = 0, max = 1, style = "notification")
    progress_closed <- FALSE
    close_progress <- function() {
      if (!progress_closed) {
        progress_closed <<- TRUE
        try(progress$close(), silent = TRUE)
      }
      if (identical(close_active_progress, close_progress)) close_active_progress <<- NULL
    }
    close_active_progress <<- close_progress
    update_progress <- function(force = FALSE) {
      now <- as.numeric(Sys.time())
      if (progress_closed || (!force && now - last_native_update < 1)) return(invisible(NULL))
      seconds <- max(0L, floor(as.numeric(difftime(Sys.time(), started_at, units = "secs"))))
      elapsed <- paste0(seconds %/% 60L, "m ", seconds %% 60L, "s")
      progress$set(value = current_fraction, message = paste(vm_run_section(id), title, sep = " - "),
        detail = paste0(last_phase, " (", elapsed, ")"))
      last_native_update <<- now
    }
    update_progress(TRUE)
    busy(TRUE)
    vm_run_begin(shared, session, id, title, args)
    vm_log(shared, session, paste("Analysis task:", task), "ACTION")
    vm_log(shared, session, vm_run_parameters(args), "PARAMETERS")
    vm_stage_set(shared, id, 0, "Starting background analysis", "running", session)
    vm_log(shared, session, paste(title, "started in a background R worker"))
    cancellable(!identical(task, "examples"))
    session$sendCustomMessage("vm-task-state", list(busy = TRUE, can_cancel = cancellable(), title = title))
    proc <- tryCatch(callr::r_bg(vm_worker_entry,
      args = list(app_dir = VM_APP_DIR, task = task, args = args, event_file = event_file),
      stdout = "|", stderr = "|", supervise = TRUE), error = function(e) {
        close_progress()
        busy(FALSE); cancellable(FALSE)
        session$sendCustomMessage("vm-task-state", list(busy = FALSE))
        vm_stage_set(shared, id, 1, vm_error_message(e), "failed", session)
        stop(e)
      })
    active <<- proc
    private_outputs <- if (task == "bulk") args$out_file else if (task == "save_object") args$path else character()
    cancel_active <<- function() {
      if (!identical(active, proc)) return(invisible(FALSE))
      if (identical(task, "examples")) {
        shiny::showNotification("Example installation cannot be interrupted while publishing files. Analysis workers can be cancelled.", type = "warning")
        return(invisible(FALSE))
      }
      # Exiting naturally between is_alive() and kill_tree() is harmless.
      # A failed stop must not tear down the visitor's Shiny session.
      stop_error <- tryCatch({
        if (proc$is_alive()) {
          proc$kill_tree()
          proc$wait(timeout = 1000)
        }
        NULL
      }, error = identity)
      if (proc$is_alive()) {
        shiny::showNotification("The worker has not stopped yet; please retry cancellation.", type = "warning")
        if (inherits(stop_error, "error")) vm_log(shared, session,
          paste("Cancellation could not stop the worker:", vm_error_message(stop_error)), "WARNING")
        return(invisible(FALSE))
      }
      # Detach ownership before releasing the UI: an old poll must not publish
      # results or clear the busy state of a newly started job.
      active <<- NULL; cancel_active <<- NULL; busy(FALSE); cancellable(FALSE)
      close_progress()
      unlink(event_file)
      for (path in private_outputs) if (file.exists(path) &&
        identical(normalizePath(dirname(path)), normalizePath(session_dir))) unlink(path)
      session$sendCustomMessage("vm-task-state", list(busy = FALSE))
      vm_stage_set(shared, id, current_fraction, "Cancelled by user; unfinished results discarded", "cancelled", session)
      vm_log(shared, session, paste(title, "cancelled; input dataset preserved; unfinished results discarded"), "WARNING")
      invisible(TRUE)
    }
    # Do not retain a second copy of large arguments in the polling closure.
    args <- NULL
    drain <- function() {
      if (file.exists(event_file)) {
        lines <- readLines(event_file, warn = FALSE)
        if (length(lines) > seen) for (j in seq.int(seen + 1L, length(lines))) {
          event <- tryCatch(jsonlite::fromJSON(lines[[j]]), error = function(e) NULL)
          if (is.null(event)) break # partial write; retry on next poll
          seen <<- j
          last_output <<- Sys.time()
          if (length(event$fraction) == 1L && is.finite(event$fraction)) {
            current_fraction <<- max(current_fraction, min(0.99, event$fraction))
            last_phase <<- trimws(event$label)
            vm_stage_set(shared, id, current_fraction, last_phase, "running", session)
            update_progress(TRUE)
          }
          vm_log(shared, session, paste0("[worker ", event$time, "] ", event$label), event$level)
        }
      }
      for (line in c(proc$read_output_lines(), proc$read_error_lines()))
        if (nzchar(trimws(line))) {
          last_output <<- Sys.time()
          vm_log(shared, session, line, "CONSOLE")
        }
    }
    poll <- function() {
      if (!alive || session$isClosed() || !identical(active, proc)) return(invisible(NULL))
      shiny::withReactiveDomain(session, shiny::isolate({
        drain()
        if (proc$is_alive()) {
          update_progress()
          if (as.numeric(difftime(Sys.time(), last_output, units = "secs")) >= 15) {
            # A heartbeat confirms liveness, not extra scientific progress.
            vm_log(shared, session, paste("Worker is still running; no new package output. Last reported phase:", last_phase), "HEARTBEAT")
            last_output <<- Sys.time()
          }
          later::later(poll, 0.3)
        } else {
          active <<- NULL
          cancel_active <<- NULL
          busy(FALSE); cancellable(FALSE)
          session$sendCustomMessage("vm-task-state", list(busy = FALSE))
          on.exit(unlink(event_file), add = TRUE)
          on.exit(close_progress(), add = TRUE)
          tryCatch({
            answer <- proc$get_result()
            drain()
            close_progress()
            vm_stage_set(shared, id, 1, "Complete", "complete", session)
            vm_log(shared, session, paste(title, "completed"), "DONE")
            on_success(answer)
          }, error = function(e) {
            close_progress()
            vm_stage_set(shared, id, 1, vm_error_message(e), "failed", session)
            vm_log(shared, session, paste(title, "failed:", vm_error_message(e)), "ERROR")
            if (is.function(on_error)) on_error(e) else
              shiny::showNotification(vm_error_message(e), type = "error", duration = NULL)
          })
        }
      }))
    }
    later::later(poll, 0.1)
    invisible(TRUE)
  }
  session$onSessionEnded(function() {
    alive <<- FALSE
    if (is.function(close_active_progress)) close_active_progress()
    if (!is.null(active) && active$is_alive()) active$kill_tree()
  })
  list(start = start, busy = busy, can_cancel = cancellable,
    is_running = function() !is.null(active) && active$is_alive(),
    cancel = function() if (is.function(cancel_active)) cancel_active() else invisible(FALSE))
}
