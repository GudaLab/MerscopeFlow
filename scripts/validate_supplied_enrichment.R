#!/usr/bin/env Rscript
# Read-only validation of the supplied object; outputs use a separate directory.
source("global.R")
obj <- readRDS("VM-DAVis_object_20261015.rds")
dir.create("validation_20261019", showWarnings = FALSE)
for (analysis in c("go_ora", "gsea", "kegg_ora")) {
  message("Testing ", analysis, " on the supplied mouse object (bounded DE verification: 1000 cells/identity).")
  result <- vm_enrichment_run(obj, identities = c("0", "1"), analysis = analysis,
    species = "mouse", ontology = "ALL", min_gs_size = 5L, max_cells_per_ident = 1000L,
    progress = function(fraction, label) message(round(100 * fraction), "% ", label))
  print(result$diagnostics)
  utils::write.csv(result$diagnostics, file.path("validation_20261019", paste0(analysis, "_diagnostics.csv")), row.names = FALSE)
  utils::write.csv(result$table, file.path("validation_20261019", paste0(analysis, "_passing.csv")), row.names = FALSE)
  utils::write.csv(result$all_terms, file.path("validation_20261019", paste0(analysis, "_all_tested.csv")), row.names = FALSE)
  styles <- c("dot", "bar", "lollipop", "enrichment_map", "cnet", "expression_box",
    if (analysis == "gsea") c("ridge", "running"))
  plots <- lapply(styles, function(style) {
    error <- tryCatch({
      p <- vm_bulk_functional_plot(result, obj, style, identity = "0", show_all = TRUE)
      vm_save_plot(p, file.path("validation_20261019", paste0(analysis, "_", style, ".jpg")), "jpg", 10, 8, 100)
      ""
    }, error = conditionMessage)
    data.frame(style = style, status = if (nzchar(error)) "unavailable" else "rendered", detail = error)
  })
  utils::write.csv(do.call(rbind, plots), file.path("validation_20261019", paste0(analysis, "_plots.csv")), row.names = FALSE)
}
