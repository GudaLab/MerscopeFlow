# Home and Manual content are separate from the analysis workflow.
# Edit config/site_content.json for credits, links, manual topics and screenshots.
# The page list itself (labels, groups, icons) lives in VM_TAB_MAP (R/dashboard.R).

# Analysis and support modules (every sidebar page except Home, Manual and About).
vm_module_catalog <- function() {
  z <- VM_TAB_MAP[!VM_TAB_MAP$tab %in% c("home", "manual", "about"), , drop = FALSE]
  out <- data.frame(id = z$tab, title = z$label, icon = z$icon,
    group = ifelse(nzchar(z$group), z$group, "Run Log, downloads and session"),
    description = z$description, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

vm_content_string <- function(x, label, empty = TRUE) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || (!empty && !nzchar(trimws(x))))
    stop("Site content: ", label, " must be ", if (!empty) "a non-empty" else "a", " text value.")
  invisible(x)
}

vm_validate_site_content <- function(content, modules = vm_module_catalog()) {
  if (!is.list(content) || !is.list(content$credits) || !is.list(content$manual))
    stop("Site content must contain credits and manual objects.")
  for (field in c("developed_by", "maintained_by", "affiliation", "contact_email",
                  "website_url", "github_url", "deployment_url", "citation"))
    vm_content_string(content$credits[[field]], paste0("credits.", field))
  cr <- content$credits
  for (field in c("website_url", "deployment_url"))
    if (nzchar(cr[[field]]) && !grepl("^https://[^[:space:]]+$", cr[[field]]))
      stop("Site content: ", field, " must be an HTTPS URL or empty.")
  if (nzchar(cr$github_url) &&
      !grepl("^https://github[.]com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/?$", cr$github_url))
    stop("Site content: github_url must be an HTTPS GitHub repository URL or empty.")
  if (nzchar(cr$contact_email) &&
      !grepl("^[A-Za-z0-9.!#$%&'*+/=?^_{}|~-]+@[A-Za-z0-9.-]+[.][A-Za-z]{2,}$", cr$contact_email))
    stop("Site content: contact_email must be an email address or empty.")
  vm_content_string(content$manual$status, "manual.status", empty = FALSE)
  vm_content_string(content$manual$intro, "manual.intro", empty = FALSE)
  sections <- content$manual$sections
  if (!is.list(sections) || !length(sections))
    stop("Site content: manual.sections must contain at least one topic.")
  ids <- character()
  for (section in sections) {
    if (!is.list(section)) stop("Site content: each manual topic must be an object.")
    for (field in c("id", "title", "module"))
      vm_content_string(section[[field]], paste0("manual section ", field), empty = FALSE)
    if (!grepl("^[a-z][a-z0-9-]*$", section$id))
      stop("Site content: topic IDs must use lowercase letters, numbers and hyphens.")
    if (!section$module %in% modules$id)
      stop("Site content: unknown module in topic ", section$id, ".")
    ids <- c(ids, section$id)
    for (field in c("paragraphs", "steps")) {
      if (!is.list(section[[field]])) stop("Site content: ", field, " must be an array of text.")
      for (value in section[[field]]) vm_content_string(value, field, empty = FALSE)
    }
    if (!is.list(section$images)) stop("Site content: images must be an array.")
    for (im in section$images) {
      if (!is.list(im)) stop("Site content: each image must be an object.")
      for (field in c("src", "alt", "caption"))
        vm_content_string(im[[field]], paste0("image.", field), empty = field == "caption")
      if (!grepl("^manual/[A-Za-z0-9_./-]+[.](png|jpg|jpeg|webp)$", im$src, ignore.case = TRUE) ||
          grepl("(^|/)[.][.](/|$)", im$src))
        stop("Site content: images must be PNG/JPG/WebP files under www/manual, without parent paths.")
    }
  }
  if (anyDuplicated(ids)) stop("Site content: manual topic IDs must be unique.")
  content
}

vm_read_site_content <- function(path = file.path(VM_APP_DIR, "config", "site_content.json")) {
  content <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  vm_validate_site_content(content)
}

vm_external_link <- function(url, label) {
  tags$a(href = url, target = "_blank", rel = "noopener noreferrer", label)
}

vm_code_block <- function(label, code) {
  tagList(tags$p(class = "vm-code-label", label), tags$pre(class = "vm-install-code", tags$code(code)))
}

vm_install_commands <- function(github_url = "") {
  repo <- if (nzchar(github_url)) sub("/+$", "", github_url) else "HTTPS_REPOSITORY_URL"
  parts <- if (nzchar(github_url))
    strsplit(sub("^https://github[.]com/", "", sub("[.]git$", "", repo)), "/", fixed = TRUE)[[1]]
    else c("GITHUB_OWNER", "REPOSITORY_NAME")
  list(
    windows = paste(
      '# In R or RStudio: replace this path with the extracted project folder.',
      'setwd("C:/path/to/MerscopeFlow")',
      'vm_lib <- Sys.getenv("R_LIBS_USER")',
      'stopifnot(nzchar(vm_lib))',
      'dir.create(vm_lib, recursive = TRUE, showWarnings = FALSE)',
      '.libPaths(c(vm_lib, .libPaths()))',
      'source("setup/install_packages.R")',
      'shiny::runApp(".", host = "127.0.0.1", port = 3838, launch.browser = TRUE)',
      sep = "\n"),
    linux_system = paste(
      '# Ubuntu/Debian only. Configure a current R repository first (links below).',
      'sudo apt update',
      'sudo apt install r-base r-base-dev build-essential gfortran cmake pkg-config git \\',
      '  libcurl4-openssl-dev libssl-dev libxml2-dev libmagick++-dev \\',
      '  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \\',
      '  libpng-dev libtiff-dev libjpeg-dev libgdal-dev libgeos-dev libproj-dev \\',
      '  libudunits2-dev libsqlite3-dev libhdf5-dev libglpk-dev \\',
      '  python3 python3-venv',
      sep = "\n"),
    linux = paste(
      'cd /path/to/MerscopeFlow',
      'Rscript -e \'vm_lib <- Sys.getenv("R_LIBS_USER"); stopifnot(nzchar(vm_lib)); dir.create(vm_lib, recursive = TRUE, showWarnings = FALSE)\'',
      'Rscript setup/install_packages.R',
      'Rscript run_app.R',
      sep = "\n"),
    github = paste(
      if (!nzchar(github_url)) '# Replace HTTPS_REPOSITORY_URL with the confirmed MerscopeFlow clone URL.' else '# Clone the configured MerscopeFlow repository.',
      paste0('git clone "', repo, '" MerscopeFlow'),
      'cd MerscopeFlow',
      '# Complete the Windows or Linux setup above, then launch:',
      'Rscript run_app.R',
      sep = "\n"),
    run_github = paste(
      if (!nzchar(github_url)) '# Replace GITHUB_OWNER and REPOSITORY_NAME after the repository is published.'
      else '# Complete local dependency setup before using this shortcut.',
      '# Keep visitor counts outside the downloaded temporary application folder.',
      'Sys.setenv(VM_DAVIS_VISITOR_FILE = file.path(',
      '  tools::R_user_dir("VM-DAVis", "data"), "visitor_count.txt"))',
      paste0('shiny::runGitHub(repo = "', parts[2], '", username = "', parts[1], '",'),
      '  host = "127.0.0.1", port = 3838, launch.browser = TRUE)',
      sep = "\n"),
    python_windows = paste(
      '# PowerShell, from the project folder; Python 3 must be installed.',
      'py -m venv .venv',
      '.\\.venv\\Scripts\\python.exe -m pip install numpy Pillow',
      '.\\.venv\\Scripts\\python.exe -c "from PIL import features; assert features.check(\'jpg_2000\'), \'JPEG-2000 support is missing\'"',
      '$env:VM_DAVIS_PYTHON = (Resolve-Path ".venv\\Scripts\\python.exe").Path',
      'Rscript run_app.R',
      sep = "\n"),
    python_linux = paste(
      '# Terminal, from the project folder.',
      'python3 -m venv .venv',
      '.venv/bin/python -m pip install numpy Pillow',
      '.venv/bin/python -c "from PIL import features; assert features.check(\'jpg_2000\'), \'JPEG-2000 support is missing\'"',
      'export VM_DAVIS_PYTHON="$PWD/.venv/bin/python"',
      'Rscript run_app.R',
      sep = "\n"),
    example = "Rscript scripts/download_public_example.R\nRscript scripts/prepare_example.R\nRscript scripts/prepare_condition_example.R",
    cache = "Rscript scripts/cache_enrichment_gene_sets.R"
  )
}

vm_install_ui <- function(content = VM_SITE_CONTENT) {
  cmd <- vm_install_commands(content$credits$github_url)
  div(id = "vm-manual-install", class = "vm-install-section",
    tags$h5("Launch MerscopeFlow locally or from GitHub"),
    tags$p("Use a current 64-bit R release and a writable project folder. RStudio is optional. ",
      "Dependency setup needs internet access and can take time; nothing is installed merely by opening this page."),
    tags$p(class = "vm-help",
      "Existing validation: Linux with R 4.6.1. Fresh Windows installation has not yet been validated. ",
      "Memory requirements depend on cell count, panel size, images and analysis choices."),
    tabsetPanel(id = "manual_install_tabs", type = "pills",
      tabPanel("Windows", value = "windows",
        tags$h3("Install and run on Windows"),
        tags$ol(
          tags$li("Install ", vm_external_link("https://cran.r-project.org/bin/windows/base/", "R for Windows"),
            ". For packages compiled from source, install the matching ",
            vm_external_link("https://cran.r-project.org/bin/windows/Rtools/", "Rtools"), "."),
          tags$li("Download/extract the complete MerscopeFlow project or clone the confirmed repository. ",
            "Keep global.R, ui.R, server.R, R/, config/, setup/, scripts/, www/ and any supplied data together."),
          tags$li("Open R or RStudio and run the following commands, changing the example folder path.")),
        vm_code_block("R console", cmd$windows),
        tags$p("For later sessions, rerun only setwd() and shiny::runApp(). ",
          "Alternatively use Rscript run_app.R in a terminal where Rscript is on PATH.")),
      tabPanel("Linux", value = "linux",
        tags$h3("Install and run on Linux"),
        tags$p("First install a current R release using the ",
          vm_external_link("https://cran.r-project.org/bin/linux/", "CRAN instructions for your distribution"),
          " (", vm_external_link("https://cran.r-project.org/bin/linux/ubuntu/", "Ubuntu instructions"),
          "). Default distribution repositories may provide an older R version."),
        vm_code_block("Ubuntu/Debian system dependencies — requires administrator rights", cmd$linux_system),
        tags$p("Other distributions use different package names and package managers; do not run apt commands on them. ",
          "On a managed server, ask the administrator to provide these libraries."),
        vm_code_block("Terminal — replace the project path", cmd$linux),
        tags$p("Open ", tags$code("http://127.0.0.1:3838"),
          " in your browser. For later sessions, only the launch command is needed. ",
          "A remote cluster needs an allocation and SSH tunnel; scripts/run_vmdavis.slurm is the supplied cluster example."),
        tags$p(class = "vm-help", "Dependency troubleshooting: ",
          vm_external_link("https://r-spatial.github.io/sf/#installing", "sf / GDAL"),
          " · ", vm_external_link("https://docs.ropensci.org/magick/articles/intro.html#installing-magick", "magick"),
          " · ", vm_external_link("https://arrow.apache.org/docs/r/articles/install.html", "Arrow on Linux"))),
      tabPanel("GitHub", value = "github",
        tags$h3("Get the source from GitHub"),
        if (nzchar(content$credits$github_url))
          tags$p("Configured repository: ", vm_external_link(content$credits$github_url, content$credits$github_url))
        else div(class = "vm-content-note", role = "note",
          "The MerscopeFlow GitHub URL is pending. The commands below are a template, not a published repository link."),
        tags$p("Install Git and use the repository's HTTPS clone URL, or choose Code → Download ZIP on GitHub and extract it. ",
          "Complete the operating-system setup above before launching. MerscopeFlow is an application folder, not an R package."),
        vm_code_block("PowerShell or Linux terminal — Rscript must be on PATH", cmd$github),
        tags$p("We recommend a persistent local clone for writable visitor counts, caches and example files. ",
          "Do not assume that a source checkout includes the large public-data files."),
        tags$h4("Launch directly from R"),
        tags$p("After installing the dependencies, this ScRDAVis-style shortcut downloads a copy of the repository and runs it. ",
          "It does not install missing packages. The example data are not in the repository; they are downloaded automatically from the MerscopeFlow website the first time the example is loaded. Use a persistent clone to retain downloaded files."),
        vm_code_block("R console — confirmed repository required", cmd$run_github),
        tags$p(vm_external_link("https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository",
          "GitHub cloning instructions"))),
      tabPanel("Optional features & checks", value = "optional",
        tags$h3("Native OME-TIFF previews"),
        tags$p("The JPEG-2000 pyramid preview helper uses Python 3, NumPy and Pillow with JPEG-2000 support. ",
          "This is not needed to view the already prepared example rasters. Set VM_DAVIS_PYTHON for each launch session, ",
          "or persist its absolute path in your R startup configuration."),
        vm_code_block("Windows PowerShell", cmd$python_windows),
        vm_code_block("Linux terminal", cmd$python_linux),
        tags$h3("Trajectory, references and enrichment"),
        tags$p("Monocle3 is optional. Follow its ",
          vm_external_link("https://cole-trapnell-lab.github.io/monocle3/docs/installation/", "upstream installation instructions"),
          " for Bioconductor and BPCells prerequisites, then use ",
          tags$code("Rscript setup/install_packages.R --with-monocle3"),
          ". Confirm library(monocle3) works before using Trajectory."),
        tags$p("The main installer attempts to cache SingleR references; review warnings if a download fails. ",
          "To prepare the enrichment caches when they are not supplied:"),
        vm_code_block("Terminal", cmd$cache),
        tags$h3("Built-in example files"),
        tags$p("The built-in examples are the upload example: Brain_control.zip, Brain_4T1Br4_Day17.zip and sample_manifest.csv (the ROI: single_sample/ROI.zip and its sample_manifest.csv) in the dist folder of the app (the same files as SpatioProfiler_upload_examples/MerscopeFlow). Load dataset reads them exactly like an upload with 'One ZIP per sample', so the built-in and the uploaded example give the same dataset, and nothing is downloaded. Keep the dist folder with the app on the server; VM_DAVIS_EXAMPLE_ZIP_DIR sets another folder."),
        tags$p("The control/treatment ZIPs hold all 312,014 cells of GEO GSE307719 (no downsampling), with images drawn from per-cell DAPI intensity; the image-complete ROI (Zenodo 21358431) has 928 cells with the DAPI mosaic preview, cell polygons and molecules."),
        tags$h3("Optional rebuild from the original public sources"),
        tags$p("Not needed for the built-in example. To rebuild the prepared dataset (data/example) from the original public sources, the following ",
          "downloads about 927 MiB of compressed source data, requires additional working disk space and the Python helper above, ",
          "and prepares both examples without a cell cap."),
        vm_code_block("Terminal — run in the project folder", cmd$example),
        tags$h3("Check your installation"),
        tags$ol(
          tags$li("Open Home and Manual, then launch the example or upload a small known dataset."),
          tags$li("Check Data Upload, Quality Control, a spatial image, a JPG download and a CSV download."),
          tags$li("Inspect Run Log and Session Info. Automated checks can be run with Rscript scripts/run_tests.R after preparing their example/cache dependencies.")),
        tags$p(class = "vm-help", "If port 3838 is busy, set VM_DAVIS_PORT before running run_app.R. ",
          "Keep the loopback host for local use; public hosting requires administrator-managed authentication and resource limits."))
    ))
}

vm_credits_ui <- function(content = VM_SITE_CONTENT) {
  cr <- content$credits
  pending <- function(x) if (nzchar(trimws(x))) x else "Details to be provided"
  tagList(
    tags$dl(class = "vm-credits",
      tags$dt("Developed by"), tags$dd(pending(cr$developed_by)),
      tags$dt("Maintained by"), tags$dd(pending(cr$maintained_by)),
      tags$dt("Affiliation"), tags$dd(pending(cr$affiliation)),
      tags$dt("Contact"), tags$dd(if (nzchar(cr$contact_email))
        tags$a(href = paste0("mailto:", cr$contact_email), cr$contact_email) else "Contact details to be provided")),
    if (nzchar(cr$website_url)) tags$p(vm_external_link(cr$website_url, "Developer / laboratory website"))
  )
}

vm_manual_image_ui <- function(im, www_dir = file.path(VM_APP_DIR, "www")) {
  root <- normalizePath(file.path(www_dir, "manual"), winslash = "/", mustWork = FALSE)
  candidate <- file.path(www_dir, im$src)
  resolved <- normalizePath(candidate, winslash = "/", mustWork = FALSE)
  if (!file.exists(candidate) || dir.exists(candidate) || !startsWith(resolved, paste0(root, "/")))
    return(div(class = "vm-manual-placeholder", role = "note",
      icon("image"), tags$p("Screenshot pending: ", tags$code(im$src)),
      if (nzchar(im$caption)) tags$p(im$caption)))
  tags$figure(class = "vm-manual-figure",
    tags$img(src = im$src, alt = im$alt, loading = "lazy"),
    if (nzchar(im$caption)) tags$figcaption(im$caption))
}

# Manual page: one box with numbered sections (GeomxFlow / VisiumFlow style).
# Topics come from config/site_content.json; the example-data, download,
# Run Log and installation sections are built in.
vm_manual_ui <- function(content = VM_SITE_CONTENT) {
  # The ScMDAVis-style manual (R/davis_manual_imaging.R); the reference run's
  # settings, times, screenshots and figures are in R/manual_config.R
  shinydashboard::tabItem(tabName = "manual",
    vm_page_header("manual"),
    davis_man_page("MerscopeFlow",
      intro = paste("One section per page of the sidebar, in the same order. The values, figures and times are those of the",
                    "reference run described in the first box."),
      tabs = stats::setNames(list(davis_imaging_manual(VM_MANUAL_CFG, app_dir = VM_APP_DIR)), paste("MerscopeFlow", "manual"))))
}

vm_home_navigation_targets <- function(content = VM_SITE_CONTENT, modules = vm_module_catalog()) {
  topics <- content$manual$sections
  c(setNames(vapply(topics, function(x) x$module, character(1)),
      paste0("manual_open_", vapply(topics, function(x) x$id, character(1)))),
    home_manual = "manual", home_upload = "data")
}

vm_home_manual_server <- function(input, session, content = VM_SITE_CONTENT) {
  targets <- vm_home_navigation_targets(content)
  for (button in names(targets)) local({
    id <- button; target <- unname(targets[[id]])
    observeEvent(input[[id]], {
      updateTabItems(session, "tabs", selected = target)
    })
  })
}
