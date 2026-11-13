#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)

cran <- c(
  "shiny", "shinydashboard", "shinyjs", "shinyWidgets", "shinycssloaders",
  "DT", "ggplot2", "Matrix", "Seurat", "SeuratObject", "data.table",
  "magick", "tiff", "png", "jpeg", "sf", "arrow", "zip", "svglite",
  "ragg", "FNN", "igraph", "leidenbase", "filelock", "ggnewscale", "later", "statmod",
  "jsonlite", "httr", "BiocManager", "remotes", "msigdbr", "ggridges", "ggrepel", "callr", "digest"
)
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

bioc <- c("clusterProfiler", "enrichplot", "fgsea", "org.Hs.eg.db", "org.Mm.eg.db",
          "AnnotationDbi", "edgeR", "SingleR", "celldex", "scDblFinder",
          "SingleCellExperiment", "SummarizedExperiment")
# Monocle 3 is distributed on GitHub, not Bioconductor. Install its
# Bioconductor dependencies first; remotes resolves its CRAN/GitHub imports.
# https://cole-trapnell-lab.github.io/monocle3/docs/installation/
if (!requireNamespace("monocle3", quietly = TRUE)) {
  bioc <- unique(c(bioc, "Biobase", "BiocGenerics", "BiocParallel",
                   "DelayedArray", "DelayedMatrixStats", "limma", "S4Vectors",
                   "batchelor", "HDF5Array"))
}
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
if (!requireNamespace("monocle3", quietly = TRUE)) {
  remotes::install_github("cole-trapnell-lab/monocle3", upgrade = "never",
                          dependencies = NA, build_vignettes = FALSE)
}

# Fetch both default SingleR references during setup. This one-time online step
# leaves the ExperimentHub resources in celldex's local cache for later offline
# browser sessions.
if (all(vapply(c("SingleR", "celldex"), requireNamespace, logical(1), quietly = TRUE))) {
  for (getter in c("MouseRNAseqData", "ImmGenData",
                   "HumanPrimaryCellAtlasData", "BlueprintEncodeData")) {
    tryCatch(get(getter, asNamespace("celldex"))(),
             error = function(e) warning("Could not pre-cache ", getter, ": ", conditionMessage(e)))
  }
}

# Refresh versioned Hallmark and KEGG TERM2GENE caches in the configured/user
# directory during online setup. Shiny sessions only read cache files; a
# versioned copy under data/enrichment_cache remains the offline fallback.
cache_script <- file.path("scripts", "cache_enrichment_gene_sets.R")
if (requireNamespace("msigdbr", quietly = TRUE) && file.exists(cache_script)) {
  cache_dir <- Sys.getenv("VM_DAVIS_CACHE_DIR", unset = "")
  if (!nzchar(cache_dir)) cache_dir <- tools::R_user_dir("VM-DAVis", which = "cache")
  expected <- file.path(cache_dir, paste0("msigdb_",
    rep(c("human", "mouse"), each = 2L), "_", rep(c("hallmark", "kegg"), 2L), ".rds"))
  if (any(!file.exists(expected))) {
    status_cache <- tryCatch(system2(file.path(R.home("bin"), "Rscript"), cache_script),
      error = function(e) { warning("Could not build offline enrichment cache: ",
                                    conditionMessage(e)); 1L })
    if (!identical(as.integer(status_cache), 0L)) {
      bundled <- file.path("data", "enrichment_cache", basename(expected))
      if (all(file.exists(bundled)))
        message("Could not refresh the user enrichment cache; MerscopeFlow will use its bundled offline caches.")
      else
        warning("Offline enrichment cache setup did not complete. Run Rscript ",
                cache_script, " once with internet access.")
    }
  }
}

all <- unique(c(cran, bioc, "monocle3"))
status <- data.frame(
  package = all,
  installed = vapply(all, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(all, function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(packageVersion(p)) else NA_character_, character(1))
)
print(status, row.names = FALSE)
if (!all(status$installed)) quit(status = 1)
