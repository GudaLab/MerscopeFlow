# MerscopeFlow global configuration -------------------------------------------------

# Required and optional R packages are checked first; missing ones are
# installed automatically (R/davis_packages.R). Set DAVIS_SKIP_DEPCHECK=1 (or
# VMDAVIS_SKIP_DEPCHECK=1) to skip the check, e.g. on a locked-down server.
source(file.path("R", "davis_packages.R"), local = FALSE)
VM_PACKAGES_CORE <- c(
  shiny = "CRAN", shinydashboard = "CRAN", shinyjs = "CRAN", shinyWidgets = "CRAN",
  shinycssloaders = "CRAN", DT = "CRAN", ggplot2 = "CRAN", Matrix = "CRAN", Seurat = "CRAN",
  SeuratObject = "CRAN", data.table = "CRAN", magick = "CRAN", tiff = "CRAN", png = "CRAN",
  jpeg = "CRAN", sf = "CRAN", arrow = "CRAN", zip = "CRAN", svglite = "CRAN", ragg = "CRAN",
  FNN = "CRAN", igraph = "CRAN", filelock = "CRAN", ggnewscale = "CRAN", later = "CRAN",
  statmod = "CRAN", jsonlite = "CRAN", httr = "CRAN", plotly = "CRAN", patchwork = "CRAN",
  base64enc = "CRAN", hdf5r = "CRAN", R.utils = "CRAN", RhpcBLASctl = "CRAN", msigdbr = "CRAN",
  callr = "CRAN", curl = "CRAN", xml2 = "CRAN", digest = "CRAN", ggrepel = "CRAN",
  clusterProfiler = "Bioc", enrichplot = "Bioc", org.Hs.eg.db = "Bioc", org.Mm.eg.db = "Bioc",
  AnnotationDbi = "Bioc", edgeR = "Bioc", SingleR = "Bioc", celldex = "Bioc")
VM_PACKAGES_OPTIONAL <- c(
  harmony = "CRAN", leidenbase = "CRAN", irlba = "CRAN", scDblFinder = "Bioc", MAST = "Bioc",
  SingleCellExperiment = "Bioc", SummarizedExperiment = "Bioc", SpatialExperiment = "Bioc",
  Banksy = "Bioc", decoupleR = "Bioc", progeny = "Bioc", dorothea = "Bioc", UCell = "Bioc",
  ComplexHeatmap = "Bioc", NMF = "CRAN", circlize = "CRAN", ggalluvial = "CRAN",
  presto = "github:immunogenomics/presto", monocle3 = "github:cole-trapnell-lab/monocle3",
  CellChat = "github:jinworks/CellChat")
davis_check_packages("MerscopeFlow", VM_PACKAGES_CORE, VM_PACKAGES_OPTIONAL)

VM_THREADS <- suppressWarnings(as.integer(Sys.getenv("VM_DAVIS_THREADS", "4")))
if (is.na(VM_THREADS) || VM_THREADS < 1L) VM_THREADS <- 4L
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(VM_THREADS)
  RhpcBLASctl::omp_set_num_threads(VM_THREADS)
}
Sys.setenv(OMP_NUM_THREADS = VM_THREADS, OPENBLAS_NUM_THREADS = VM_THREADS,
           MKL_NUM_THREADS = VM_THREADS, MAGICK_THREAD_LIMIT = VM_THREADS)

options(
  shiny.maxRequestSize = 50 * 1024^3,
  future.globals.maxSize = 12 * 1024^3,
  warn = 1
)

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(shinyjs)
  library(shinyWidgets)
  library(DT)
  library(ggplot2)
  library(Matrix)
  library(Seurat)
})

VM_APP_DIR <- normalizePath(".", mustWork = TRUE)
VM_VERSION <- "0.9.0"
VM_IMAGE_FORMATS <- c("jpg", "png", "pdf", "svg", "tiff", "bmp", "eps", "ps")

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x
vm_help <- function(text) shiny::tags$p(class = "vm-help", text)

# Theme, colours, enrichment plots and analyses shared by the six SpatioProfiler apps.
source(file.path(VM_APP_DIR, "R", "davis_common.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "davis_methods.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "davis_manual_imaging.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "manual_config.R"), local = FALSE)
ggplot2::theme_set(davis_theme())

# Data folder: data/ in the app folder, or the R user data folder when the app
# folder is read-only (VM_DAVIS_DATA_DIR sets another location). The examples
# and the enrichment caches are installed here on first use (R/examples.R).
VM_DATA_DIR <- Sys.getenv("VM_DAVIS_DATA_DIR", unset = "")
if (!nzchar(VM_DATA_DIR)) {
  VM_DATA_DIR <- file.path(VM_APP_DIR, "data")
  if (file.access(VM_DATA_DIR, 2) != 0 && file.access(VM_APP_DIR, 2) != 0 &&
      !file.exists(file.path(VM_DATA_DIR, "example_condition", "cell_by_gene.csv.gz")))
    VM_DATA_DIR <- tools::R_user_dir("VM-DAVis", which = "data")
}
VM_EXAMPLE_DIR <- file.path(VM_DATA_DIR, "example")
VM_CONDITION_DIR <- file.path(VM_DATA_DIR, "example_condition")
if (!nzchar(Sys.getenv("VM_DAVIS_CACHE_DIR")))
  Sys.setenv(VM_DAVIS_CACHE_DIR = file.path(VM_DATA_DIR, "enrichment_cache"))

source(file.path(VM_APP_DIR, "R", "core.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "dashboard.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "run_log.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "merscope.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "analysis.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "gene_plots.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "annotation.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "advanced_analysis.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "trajectory.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "enrichment.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "export_helpers.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "spatial_workbench.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "home_manual.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "review_helpers.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "jobs.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "communication_views.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "cellchat.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "export_variants.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "doublet_review.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "vm_ports.R"), local = FALSE)
source(file.path(VM_APP_DIR, "R", "examples.R"), local = FALSE)
VM_SITE_CONTENT <- vm_read_site_content()
