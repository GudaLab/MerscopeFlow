# Home and manual content. Keep module IDs aligned with ui.R sidebar tabs.

vm_module_catalogue <- function() {
  module <- function(id, title, icon, summary, steps, outputs, note = NULL) {
    list(id = id, title = title, icon = icon, summary = summary,
         steps = steps, outputs = outputs, note = note)
  }
  entries <- list(
    module("data", "Data Upload & Groups", "upload",
      "Load examples or multiple MERSCOPE samples, assign groups, and preview spatial images.",
      c("Choose a built-in example or upload matching cell-by-gene and metadata files.",
        "For multiple samples, review the sample/condition mapping; provide unique biological replicate IDs and the organism.",
        "Load data, review sample assignments and image previews, then open Quality Control."),
      "Cell summaries, sample/condition mapping, and image previews without cell overlays.",
      "The complete GEO example has 312,014 cells before QC: 150,779 control and 161,235 treatment. Filters are your choice; the example is not capped at 2,500 cells per sample."),
    module("qc", "Quality Control", "clipboard-check",
      "Review Seurat-style QC and spatial metrics before choosing cell filters.",
      c("Load your data in Data Upload & Groups.",
        "Inspect violin, scatter, distribution and spatial QC plots; optionally hide dots or cell overlays.",
        "Set thresholds and explicitly apply QC before normalization."),
      "QC plots, per-cell metrics and retained cells, with full image backgrounds preserved.",
      "QC thresholds are user-controlled. Raw counts and source image data are retained."),
    module("preprocess", "Preprocessing", "sliders",
      "Normalize expression, select variable genes, scale data, and calculate PCA.",
      c("Load data and review QC first.",
        "Choose LogNormalize or SCTransform, the variable-gene count, and the number of PCs.",
        "Run preprocessing and inspect PCA before choosing clustering dimensions."),
      "PCA views, variance summaries, and preprocessing settings.",
      "Rerunning preprocessing invalidates downstream clustering and results based on it."),
    module("cluster", "Clustering & UMAP", "braille",
      "Louvain, refined Louvain, SLM, or Leiden clustering with Group by and Split by views.",
      c("Complete preprocessing first.",
        "Choose PCs, neighbors, resolution, algorithm, and seed; run clustering.",
        "Use Group by for colors and Split by for separate sample, condition, cluster, or annotated views."),
      "UMAP, cluster summaries, and grouping/splitting views.",
      "Seurat clusters are the default display after clustering. Optional post-clustering screening has its own Doublet Detection & Review menu."),
    module("doublets", "Doublet Detection & Review", "filter",
      "Screen clustered cells with scDblFinder, inspect flags, and explicitly confirm removal.",
      c("Complete clustering, then select the technical sample/capture field.",
        "Enter a reviewed expected fraction between 0.001 and 0.5 (0.05 means 5%), then screen cells.",
        "Review scores and flags. Confirm removal only if justified; normalization, PCA, clustering and UMAP are rebuilt with saved settings."),
      "Doublet scores, flagged UMAP, per-cell flags, partition diagnostics and old/new cluster mapping.",
      "Exploratory for MERSCOPE, not validated segmentation correction. No droplet-derived default rate is assumed. Raw counts and exclusion flags are retained, untested cells are kept, and cluster numbers can change after removal."),
    module("spatial", "Spatial Images", "image",
      "Explore images, cell centroids, segmentation boundaries, transcripts, and cropped regions.",
      c("Load a dataset with coordinates and any available image/transform/boundary files.",
        "Select the image, grouping, genes, overlays, and opacity.",
        "Render the spatial view; use micron-based crop bounds to inspect a region."),
      "Spatial image overlays, image registration details, and a cell table.",
      "The GEO example contains DAPI-intensity context rasters, not raw microscopy mosaics. The 928-cell Zenodo ROI includes a real DAPI image. Multi-sample uploads currently retain centroids; image/boundary attachments are supported for single-pair uploads."),
    module("markers", "Markers & DE", "chart-line",
      "Find cluster marker genes and inspect volcano plots and marker heatmaps.",
      c("Run preprocessing and clustering.",
        "Choose Seurat clusters or assigned cell types, expression fraction, fold-change, positive-only, and cells-per-group limits.",
        "Find markers, then select a cluster for the volcano view."),
      "Marker volcano, top-marker heatmap, and differential-expression table.",
      "The cells-per-cluster setting limits marker testing, not the cells stored in your dataset."),
    module("geneplots", "Gene Plots", "chart-area",
      "Dot, ridge, feature, violin, and volcano plots with automatic or manual gene selection.",
      c("Choose the plot type and grouping after normalization.",
        "Use automatic selection (up to five increased and five decreased genes) or choose genes manually.",
        "For comparisons, select numerator and reference levels; for violins, choose whether to show cell dots."),
      "Gene-expression plots and fresh two-level differential-expression results.",
      "Automatic selection and volcano plots use exploratory cell-level comparisons; up to ten genes are shown when enough pass the criteria."),
    module("condition", "Condition Comparison", "scale-balanced",
      "Compare conditions with exploratory cell-level tests or replicated edgeR pseudobulk.",
      c("Choose the condition column, numerator/treatment, reference/control, and cell population.",
        "Choose cell-level testing or pseudobulk; for pseudobulk select independent replicate IDs and optional donor/batch adjustment.",
        "Run the comparison and inspect design diagnostics before interpreting results."),
      "Volcano, spatial condition view, DE table, sample counts, and (for valid pseudobulk designs) replicate PCA/counts/design tables.",
      "The built-in GEO example has one biological sample per group. It supports exploratory cell-level comparison, not replicated pseudobulk inference. At least two independent replicates per group are required for pseudobulk."),
    module("annotation", "Cell Annotation", "tags",
      "SingleR by default, GPTCelltype-compatible annotation, custom signatures, or manual labels.",
      c("Cluster cells and select the annotation method and organism/reference.",
        "Run annotation; for GPT annotation first supply marker results, tissue context, an API key, and explicit consent.",
        "Review assignments; use Split by and the label/marker/heatmap visibility controls."),
      "Cell-type UMAP/spatial views, assignment tables, and optional marker tables/heatmaps.",
      "SingleR needs a previously cached reference for offline use. GPT annotation requires internet and sends marker names plus species/tissue context to OpenAI; MerscopeFlow does not save the supplied API key to disk or exports."),
    module("spstats", "Spatial Statistics", "map",
      "Identify spatially variable genes using Moran's I and permutations.",
      c("Load spatial coordinates and normalize expression.",
        "Choose genes and spatial-neighbor/permutation settings.",
        "Run the analysis and inspect effect sizes and adjusted significance."),
      "Moran's I ranking plots and spatial-statistics results.",
      "Spatial structure is not evidence of a treatment effect; interpret results within each sample and tissue context."),
    module("niches", "Neighborhoods & Niches", "people-group",
      "Discover local cell-composition niches and test neighborhood enrichment/depletion.",
      c("Select a cluster or annotated grouping and the spatial neighbor count.",
        "Run niche discovery to summarize local compositions.",
        "Run neighborhood permutations separately to compare observed and expected label contacts."),
      "Spatial niches, composition summaries, and neighborhood enrichment/depletion tables and plots.",
      "Neighbor graphs are sample-specific. These tests describe within-sample organization, not replicated condition differences."),
    module("trajectory", "Trajectory", "route",
      "Learn a Monocle 3 graph, order cells, test trajectory-associated genes and plot selected genes.",
      c("Complete preprocessing/clustering and learn the trajectory graph.",
        "Select a numbered root cluster or annotated identity and inspect its separate preview.",
        "Build pseudotime, run Find genes, then plot top genes or choose a gene list."),
      "Learned graph, root preview, ordered identity boxplots, pseudotime/spatial maps, graph-test table and gene feature/trend plots.",
      "Pseudotime is an inferred ordering, not measured time. Root choice changes interpretation."),
    module("communication", "Cell-cell Communication", "comments",
      "Infer cell-cell communication with CellChat using the VisiumFlow workflow and result types.",
      c("Select Seurat or annotated identities, Human/Mouse, thresholds, averaging and spatial parameters.",
        "Run Cell-Cell communication analysis, review sample status and select a sample overview.",
        "Select a detected pathway and click Visualize selected pathway to create its network, expression and interaction results."),
      "Counts/strengths, interaction heatmaps, signaling roles/patterns, spatial/circle/chord/hierarchy/bubble/contribution/expression figures and CSV tables.",
      "Install the optional CellChat packages once for offline use. Each physical sample is fitted independently and complex subunits must be measured. The older descriptive expression × adjacency screen remains an optional analysis."),
    module("network", "Gene Network", "diagram-project",
      "Build targeted-gene co-expression networks from normalized expression.",
      c("Complete normalization.",
        "Choose the number of variable genes and absolute Spearman-correlation threshold.",
        "Build the graph and review connected genes and edge strengths."),
      "Co-expression network and edge table.",
      "Correlation does not establish a regulatory or causal relationship."),
    module("enrichment", "GO Enrichment", "flask",
      "Human or Mouse GO enrichment for multiple clusters or annotated identities.",
      c("Choose Seurat clusters or annotated identities and select one or more groups.",
        "Confirm Human/Mouse and choose BP, MF, CC, or All.",
        "Run enrichment and select an applicable plot style."),
      "GO result tables with dot, bar, lollipop, network/cnet, and other applicable views.",
      "The example organism is selected automatically. Interpret enrichment against the measured gene panel, not as a whole-transcriptome assay."),
    module("gsea", "GSEA", "ranking-star",
      "Ranked enrichment with Hallmark, GO, or KEGG gene sets.",
      c("Choose the organism, identity source, and one or more clusters/cell types.",
        "Select the gene-set collection and ranking parameters; run GSEA.",
        "Choose a pathway/term and a supported result or running-score plot."),
      "Ranked gene-set statistics, enrichment views, and running-score plots where available.",
      "Human/Mouse Hallmark and KEGG sets use local versioned caches. Small targeted panels may yield few or no eligible gene sets."),
    module("pathway", "KEGG Pathways", "sitemap",
      "KEGG pathway over-representation for Human or Mouse identities.",
      c("Select Human/Mouse, Seurat or annotated identities, and one or more groups.",
        "Set enrichment thresholds and run pathway analysis.",
        "Review pathway gene membership and select the plot style."),
      "KEGG enrichment tables and applicable dot/bar/lollipop/network/cnet views.",
      "Uses cached KEGG gene sets; this is pathway enrichment, not a mechanistic pathway activity measurement."),
    module("downloads", "Bulk Downloads", "file-zipper",
      "Save individual figures/tables, a complete result ZIP, or the current Seurat object.",
      c("Generate the results you want to export.",
        "Use Download plot to open the format/size dialog; use Download as CSV above a table. Or choose bulk formats, width, height, and DPI in Bulk Downloads.",
        "Prepare the archive/object and download it before your session ends."),
      "JPG (default), PNG, TIFF, BMP, PDF, SVG, EPS, PS; CSV tables; result ZIP; Seurat RDS.",
      "Bulk export can fit sizes automatically and include all applicable plot styles, Seurat/annotated groupings, condition/sample splits, and label on/off variants. Review EXPORT_LOG.txt and FIGURE_MANIFEST.csv for skips and actual sizes."),
    module("console", "Run Log", "terminal",
      "Follow timestamped analysis steps, package messages, and warnings.",
      c("Open Run Log to review the current run, elapsed time, progress and safe selected parameters.",
        "Filter messages, toggle auto-scroll/wrapping, or clear the screen without deleting the saved log. Select a history row for its parameters and status.",
        "Use Cancel running analysis to stop your background worker; download the log when reporting an issue."),
      "Live application log, downloadable text log and run-history CSV.",
      "Some long package calls report phase-level progress rather than internal percentages. This is the analysis log, not arbitrary RStudio console output."),
    module("session", "Session Info", "circle-info",
      "Inspect R, Seurat, installed package versions, and session details.",
      c("Open Session Info to inspect the current runtime.",
        "Download the session report with your analysis logs for reproducibility."),
      "Package-version table and a full sessionInfo() report.")
  )
  entries <- stats::setNames(entries, vapply(entries, `[[`, character(1), "id"))
  entries[intersect(VM_TAB_MAP$tab, names(entries))]
}

vm_site_info <- function() {
  # Deployment settings, not browser inputs. Never guess a public repository or
  # attribute MerscopeFlow authorship from the credits of another application.
  repo <- trimws(Sys.getenv("VM_DAVIS_GITHUB_URL", ""))
  repo <- sub("/$", "", repo)
  repo <- sub("[.]git$", "", repo)
  valid <- grepl("^https://github[.]com/[A-Za-z0-9][A-Za-z0-9_.-]*/[A-Za-z0-9][A-Za-z0-9_.-]*$", repo)
  developers <- trimws(Sys.getenv("VM_DAVIS_DEVELOPERS", ""))
  list(repo = if (valid) repo else "", developers = developers,
       repo_pending = !valid, developers_pending = !nzchar(developers))
}

vm_doc_link <- function(url, label) {
  tags$a(href = url, target = "_blank", rel = "noopener noreferrer", label)
}

vm_home_modules_ui <- function() {
  div(class = "vm-module-grid", lapply(vm_module_catalogue(), function(m) {
    div(class = "vm-module-card",
      tags$h4(icon(m$icon), " ", m$title), tags$p(m$summary),
      actionLink(paste0("home_module_", m$id), paste("Open", m$title),
                 icon = icon("arrow-right")))
  }))
}

vm_developer_ui <- function() {
  site <- vm_site_info()
  tagList(
    tags$p(class = "vm-credit-name", if (site$developers_pending)
      "Developer names awaiting confirmation." else site$developers),
    tags$p("MerscopeFlow brings MERSCOPE data analysis and spatial visualization into a browser-based R Shiny workflow."),
    tags$p("Home-page organization and dashboard styling follow VisiumFlow and GeomxFlow."),
    tags$p(tags$b("Application version: "), VM_VERSION),
    if (site$repo_pending) tags$p(class = "vm-help", "Official GitHub repository awaiting confirmation.")
    else vm_doc_link(site$repo, "MerscopeFlow source code on GitHub")
  )
}

vm_install_ui <- function() {
  site <- vm_site_info()
  clone <- paste0("git clone \"", if (site$repo_pending)
    "https://github.com/YOUR-ACCOUNT/MerscopeFlow" else site$repo, ".git\" MerscopeFlow")
  tagList(
    if (site$repo_pending) div(class = "callout callout-warning",
      tags$b("Repository URL pending. "),
      "YOUR-ACCOUNT is a placeholder, not a published download link. Replace it with the confirmed MerscopeFlow GitHub owner before running these commands.")
    else tags$p("Download the source from ", vm_doc_link(site$repo, site$repo),
                " using Git, or choose Code > Download ZIP and extract it to a writable folder."),
    tags$p("First-time setup needs internet access, R, and compatible R/Bioconductor packages. RStudio is optional. Run commands from the extracted/cloned app folder, not from inside a ZIP."),
    tabsetPanel(id = "home_install_platform",
      tabPanel("Windows", value = "windows",
        tags$ol(
          tags$li("Install ", vm_doc_link("https://cran.r-project.org/bin/windows/base/", "R for Windows"),
            "; optionally install ", vm_doc_link("https://posit.co/download/rstudio-desktop/", "RStudio Desktop"), "."),
          tags$li("Install ", vm_doc_link("https://cran.r-project.org/bin/windows/Rtools/", "Rtools matching your R version"),
            " for source packages. Install Git if using the clone command; Download ZIP does not need Git."),
          tags$li("In PowerShell, clone the source, install packages once, and start the app:")),
        tags$pre(class = "vm-install-code", tags$code(paste(clone,
          "Set-Location .\\MerscopeFlow", "Rscript .\\setup\\install_packages.R",
          "Rscript .\\run_app.R", sep = "\n"))),
        tags$p(class = "vm-help", "If Rscript is not on PATH, use the RStudio instructions below or the full path to Rscript.exe. Native Windows execution has not been verified in this development environment.")),
      tabPanel("Linux", value = "linux",
        tags$p("Install R using the ", vm_doc_link("https://cran.r-project.org/bin/linux/", "instructions for your Linux distribution"),
          ". For Debian/Ubuntu, the following development libraries support source-package installation; other distributions use different package names. Administrator permission is needed only for system packages."),
        tags$pre(class = "vm-install-code", tags$code(paste(
          "sudo apt-get update",
          "sudo apt-get install -y git build-essential gfortran cmake pkg-config \\",
          "  libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev \\",
          "  libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev \\",
          "  libtiff-dev libjpeg-dev libmagick++-dev libudunits2-dev \\",
          "  libgdal-dev libgeos-dev libproj-dev libsqlite3-dev libhdf5-dev",
          clone, "cd MerscopeFlow", "Rscript setup/install_packages.R", "Rscript run_app.R", sep = "\n"))),
        tags$p(class = "vm-help", "Use a compatible R development toolchain (r-base-dev on Debian/Ubuntu). On managed clusters, ask the administrator for system libraries and use the supplied Slurm launcher for large jobs; do not run large analyses on a login node."),
        tags$pre(class = "vm-install-code", tags$code("sbatch scripts/run_vmdavis.slurm")),
        tags$p("The Slurm job log contains the SSH tunnel instructions; see SLURM_DEPLOYMENT.md in the source folder.")),
      tabPanel("RStudio / ZIP", value = "rstudio",
        tags$p("After downloading and extracting the GitHub ZIP, open RStudio and set the working directory to the folder containing app.R. Use forward slashes in Windows paths:"),
        tags$pre(class = "vm-install-code", tags$code(paste(
          "# Replace with your extracted application folder:",
          "setwd(\"C:/Users/YOUR-NAME/Documents/MerscopeFlow\")",
          "# Linux example: setwd(\"/path/to/MerscopeFlow\")",
          "source(\"setup/install_packages.R\") # first-time online setup",
          "shiny::runApp(\".\", host = \"127.0.0.1\", port = 3838, launch.browser = TRUE)", sep = "\n"))))),
    tags$h4("Open the browser and keep R running"),
    tags$p("Visit ", tags$code("http://127.0.0.1:3838"),
      ". This is a local R application, not a standalone HTML page. Stop it with Ctrl+C in the terminal or Stop in RStudio. To change the port, set VM_DAVIS_PORT before starting run_app.R."),
    tags$h4("Example data and offline use"),
    tags$p("If example files are missing, first launch downloads a separate verified ZIP from https://www.gudalab-rtools.net/MerscopeFlow/. Wait for the download to complete before loading. Hosting publication is pending; if unavailable, use Retry later or upload your own files. Installed examples work offline."),
    tags$p("See EXAMPLE_DATA_DEPLOYMENT.md for hosting, offline transfer and VM_DAVIS_DATA_DIR storage settings."),
    tags$p("The full control/treatment example contains 312,014 cells. For a smaller image tutorial, choose the 928-cell image-complete ROI; this is a separate example, not a reduction of the full comparison dataset."),
    tags$p("For offline use, install packages and cache SingleR references in advance. Hallmark/KEGG use local gene-set caches. GPT annotation still requires internet access and an API key. Verify reference-cache setup before disconnecting."),
    tags$p(class = "vm-help", "Installation references: ",
      vm_doc_link("https://cran.r-project.org/bin/windows/Rtools/", "Rtools"), " · ",
      vm_doc_link("https://r-spatial.github.io/sf/#installing", "sf system libraries"), " · ",
      vm_doc_link("https://cole-trapnell-lab.github.io/monocle3/docs/installation/", "Monocle 3 installation"))
  )
}

vm_manual_screenshot_ui <- function(module_id, kind, root = VM_APP_DIR) {
  stopifnot(module_id %in% names(vm_module_catalogue()), kind %in% c("menu", "result"))
  label <- if (kind == "menu") "Menu and parameter screenshot" else "Result screenshot"
  paths <- paste0("manual/", module_id, "_", kind, c(".png", ".jpg", ".jpeg", ".webp"))
  exists <- file.exists(file.path(root, "www", paths))
  div(class = "vm-manual-image",
    tags$h4(label),
    if (any(exists)) tags$figure(
      tags$a(href = paths[which(exists)[1]], target = "_blank", rel = "noopener noreferrer",
        tags$img(src = paths[which(exists)[1]], alt = paste(vm_module_catalogue()[[module_id]]$title, label),
                 loading = "lazy", class = "img-responsive")),
      tags$figcaption("Select the image to view it at full size."))
    else div(class = "vm-screenshot-placeholder", icon("image"),
      tags$p("Screenshot will be added when supplied."),
      tags$small(paste0("Reserved asset: ", module_id, "_", kind, ".png")))
  )
}

vm_manual_module_ui <- function(id) {
  m <- vm_module_catalogue()[[id]]
  if (is.null(m)) return(tags$p("Choose a module from the manual menu."))
  tagList(tags$h3(icon(m$icon), " ", m$title), tags$p(m$summary),
    tags$h4("How to use this module"), tags$ol(lapply(m$steps, tags$li)),
    tags$h4("Results to expect"), tags$p(m$outputs),
    if (!is.null(m$note)) div(class = "callout callout-info", m$note),
    div(class = "vm-manual-image-grid", vm_manual_screenshot_ui(id, "menu"),
        vm_manual_screenshot_ui(id, "result")))
}

vm_manual_ui <- function() {
  tagList(
    tags$h2("MerscopeFlow user manual"),
    tags$p("A module-by-module guide to inputs, analysis steps, and expected results. Menu and result screenshots will be added when supplied."),
    fluidRow(box(width = 12, status = "primary", solidHeader = TRUE, title = "Start here",
      tags$ol(
        tags$li("Load an example or upload samples in Data Upload & Groups; confirm sample names, conditions, and organism, then open Quality Control."),
        tags$li("Review QC, preprocess, and run Clustering & UMAP."),
        tags$li("Inspect Spatial Images and markers; annotate cell types if needed."),
        tags$li("Choose the relevant comparison, spatial, trajectory, network, or enrichment analysis."),
        tags$li("Download plots, tables, the Seurat object, logs, and session information before closing.")),
      actionLink("manual_install", "Windows/Linux installation instructions are on Home", icon = icon("house")))),
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE, title = "Choose a module",
        selectInput("manual_module", "Module", choices = stats::setNames(
          names(vm_module_catalogue()), vapply(vm_module_catalogue(), `[[`, character(1), "title")),
          selected = "data"),
        actionButton("manual_open_module", "Open selected analysis tab", icon = icon("arrow-right"),
                     class = "btn-accent btn-block"),
        tags$p(class = "vm-help", "Opening a tab does not run an analysis or change your current results.")),
      box(width = 8, status = "primary", solidHeader = TRUE, title = "Module guide",
          uiOutput("manual_module_content"))),
    fluidRow(box(width = 12, status = "primary", solidHeader = TRUE, title = "Troubleshooting and session safety",
      tags$ul(
        tags$li("Empty output: run its prerequisite analysis and inspect Run Log for messages. Some plots appear only for a compatible method or design."),
        tags$li("Sample/group confusion: sample is an independent specimen or replicate; condition is its experimental group. Review the upload mapping before loading."),
        tags$li("Offline SingleR failure: cache the selected reference under the same operating-system user before disconnecting."),
        tags$li("Large jobs: allocate enough RAM and use Slurm on managed clusters; a 312,014-cell dataset may not fit a small laptop."),
        tags$li("Sessions close after 24 hours of inactivity. Temporary uploads and prepared downloads are removed at session end; save your results first.")),
      tags$p("For help, provide the downloaded analysis log and Session Info, without API keys or private data."))))
}
