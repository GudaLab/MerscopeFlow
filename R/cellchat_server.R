vm_cellchat_server <- function(input, output, session, rv, registry, shared, background) {
  dataset_signature <- NULL
  observe({
    req(rv$dataset)
    obj <- rv$dataset$object; md <- obj[[]]
    group <- input$cc_group %||% "seurat_clusters"
    signature <- list(source = rv$dataset$source, loaded_at = rv$dataset$loaded_at,
      cells = colnames(obj), samples = md$sample, identities = md[[group]])
    if (!identical(signature, dataset_signature)) {
      rv$cellchat <- NULL; rv$cellchat_overview <- NULL; rv$cellchat_pathway <- NULL
      dataset_signature <<- signature
    }
  })
  parameters <- shiny::reactive({
    p <- vm_cellchat_defaults()
    for (key in names(p)) p[[key]] <- input[[paste0("cc_", key)]] %||% p[[key]]
    for (key in c("distance", "contact")) p[[key]] <- tolower(as.character(p[[key]])) %in% c("true", "1")
    for (key in c("pct", "fc", "p", "trim", "scale", "range", "contact_range", "min_cells", "k", "nboot", "seed"))
      p[[key]] <- suppressWarnings(as.numeric(p[[key]]))
    p
  })
  observeEvent(list(parameters(), input$cc_group), {
    rv$cellchat <- NULL; rv$cellchat_overview <- NULL; rv$cellchat_pathway <- NULL
  }, ignoreInit = TRUE, priority = 10)
  observeEvent(input$run_cellchat, {
    req(rv$dataset, input$cc_group, !background$busy())
    rv$cellchat <- NULL; rv$cellchat_overview <- NULL; rv$cellchat_pathway <- NULL
    tryCatch(background$start("cellchat", list(obj = rv$dataset$object, group_by = input$cc_group,
      parameters = parameters()), "communication", "Cell-Cell communication analysis", function(z) {
        rv$cellchat <- z; rv$cellchat_overview <- z$overview
        if (!length(z$models)) {
          vm_stage_set(shared, "communication", 1, "No sample produced a CellChat network — see sample status", "failed", session)
          showNotification("No sample produced a CellChat network. Review sample status and measured-panel coverage.", type = "warning", duration = NULL)
        }
      }), error = function(e) showNotification(vm_error_message(e), type = "error", duration = NULL))
  })
  observeEvent(rv$cellchat, {
    choices <- names(rv$cellchat$models)
    updateSelectInput(session, "cc_sample", choices = choices, selected = head(choices, 1))
  }, ignoreNULL = FALSE)
  observeEvent(list(rv$cellchat, input$cc_sample), {
    cc <- rv$cellchat$models[[input$cc_sample %||% ""]]
    paths <- if (is.null(cc)) character() else cc@netP$pathways
    groups <- if (is.null(cc)) character() else levels(cc@idents)
    previous <- isolate(input$cc_pathway)
    updateSelectInput(session, "cc_pathway", choices = paths,
      selected = if (length(previous) && previous %in% paths) previous else head(paths, 1))
    updateSelectizeInput(session, "cc_receivers", choices = groups, selected = head(groups, 1), server = TRUE)
  }, ignoreNULL = FALSE)
  observeEvent(input$run_cellchat_overview, {
    req(rv$cellchat, input$cc_sample, !background$busy())
    selection <- list(sample = input$cc_sample, labels = identical(input$cc_labels %||% "TRUE", "TRUE"))
    tryCatch(background$start("cellchat_overview", list(result = rv$cellchat, selection = selection),
      "communication", "Update CellChat interaction overview", function(z) rv$cellchat_overview <- z),
      error = function(e) showNotification(vm_error_message(e), type = "error", duration = NULL))
  })
  observeEvent(input$run_cellchat_pathway, {
    req(rv$cellchat, input$cc_sample, input$cc_pathway, !background$busy())
    selection <- list(sample = input$cc_sample, pathway = input$cc_pathway,
      labels = identical(input$cc_path_labels %||% "TRUE", "TRUE"), receivers = input$cc_receivers %||% character(),
      expression_points = isTRUE(input$cc_expression_points))
    tryCatch(background$start("cellchat_pathway", list(result = rv$cellchat, selection = selection),
      "communication", "Visualize selected CellChat pathway", function(z) rv$cellchat_pathway <- z),
      error = function(e) showNotification(vm_error_message(e), type = "error", duration = NULL))
  })
  output$cc_overview_status <- renderText({
    z <- rv$cellchat_overview
    if (is.null(z)) "Run Cell-Cell communication analysis first." else
      paste("Showing", z$selection$sample, "— update overview after changing sample or labels.")
  })
  output$cc_path_status <- renderText({
    z <- rv$cellchat_pathway
    if (is.null(z)) "Select a sample and pathway, then click Visualize selected pathway." else
      paste("Showing", z$selection$sample, "—", z$selection$pathway)
  })
  for (style in c(VM_CELLCHAT_OVERVIEW_STYLES, VM_CELLCHAT_PATH_STYLES)) local({
    st <- style
    vm_plot_box_server(paste0("cc_", st), function() {
      z <- if (st %in% VM_CELLCHAT_PATH_STYLES) rv$cellchat_pathway else rv$cellchat_overview
      z$plots[[st]]
    }, registry, paste0("CellChat_", st), "Cell_Communication", 11, 9)
  })
  vm_table_box_server("cc_diagnostics", function() rv$cellchat$diagnostics, registry, "CellChat_sample_status", "Cell_Communication")
  vm_table_box_server("cc_interactions", function() rv$cellchat$table, registry, "CellChat_all_interactions", "Cell_Communication")
  vm_table_box_server("cc_path_interactions", function() rv$cellchat_pathway$table, registry, "CellChat_pathway_interactions", "Cell_Communication")
  vm_table_box_server("cc_parameters", function() vm_cellchat_parameters_table(rv$cellchat), registry, "CellChat_parameters", "Cell_Communication")
}
