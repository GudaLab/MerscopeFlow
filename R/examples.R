# First-run examples: a separate downloadable data bundle, never a GitHub blob.
vm_example_required_files <- function() c(
  paste0("example/", c("cell_by_gene.csv", "cell_metadata.csv",
    "micron_to_preview_pixel_transform.csv", "detected_transcripts_subset.csv.gz",
    "cell_boundaries_z2.rds", "mosaic_DAPI_z2_preview.jpg")),
  paste0("example_condition/", c("cell_by_gene.csv.gz", "cell_metadata.csv.gz",
    "sample_manifest.csv", "preparation_summary.csv", "spatial_context.rds",
    "Brain_control_DAPI_context.jpg", "Brain_4T1Br4_Day17_DAPI_context.jpg")),
  paste0("enrichment_cache/msigdb_", rep(c("human", "mouse"), each = 2), "_",
    rep(c("hallmark", "kegg"), 2), ".rds"))

vm_examples_ready <- function(data_dir = VM_DATA_DIR) {
  paths <- file.path(data_dir, vm_example_required_files())
  all(file.exists(paths) & !is.na(file.info(paths)$size) & file.info(paths)$size > 0)
}

vm_validate_example_archive <- function(archive) {
  listing <- utils::unzip(archive, list = TRUE)
  if (any(grepl("\\\\", listing$Name))) stop("Archive paths must use forward slashes.")
  names <- gsub("\\\\", "/", listing$Name)
  if (any(grepl("(^/|^[A-Za-z]:|(^|/)\\.\\.(/|$))", names)) || anyDuplicated(tolower(names)))
    stop("The example archive contains unsafe or duplicate paths.")
  files <- names[!grepl("/$", names)]
  allowed <- vm_example_required_files()
  if (!setequal(files, allowed)) stop("The example ZIP does not contain exactly the expected data files.")
  if (any(!is.finite(listing$Length)) || sum(listing$Length) > 10 * 1024^3)
    stop("Example archive exceeds the 10 GiB extracted-size safety limit.")
  allowed
}

vm_install_example_bundle <- function(data_dir = VM_DATA_DIR,
                                      base_url = Sys.getenv("VM_DAVIS_EXAMPLE_URL", "https://www.gudalab-rtools.net/MerscopeFlow"),
                                      progress = NULL, download = utils::download.file) {
  report <- function(f, label) if (is.function(progress)) progress(f, label)
  if (vm_examples_ready(data_dir)) return(list(path = data_dir, downloaded = FALSE, backups = character()))
  if (!grepl("^https://[^[:space:]]+$", base_url)) stop("Example downloads require an HTTPS base URL.")
  base_url <- sub("/+$", "", base_url)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- filelock::lock(file.path(data_dir, ".example-download.lock"), timeout = 0)
  if (is.null(lock)) stop("Another session is downloading the examples. Please wait and retry.")
  on.exit(filelock::unlock(lock), add = TRUE)
  if (vm_examples_ready(data_dir)) return(list(path = data_dir, downloaded = FALSE, backups = character()))
  stage <- tempfile("vm_example_install_", tmpdir = data_dir)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  previous_options <- options(timeout = 30)
  on.exit(options(previous_options), add = TRUE)
  manifest_path <- file.path(stage, "manifest.json")
  report(0.02, "Example data is downloading. Please wait until it completes: checking the data manifest.")
  tryCatch(download(paste0(base_url, "/example_data_manifest.json"),
    manifest_path, mode = "wb", quiet = TRUE), error = function(e)
      stop("The example bundle is not available on the hosting site yet. You can upload your own data or retry after the files have been published. ", conditionMessage(e)))
  manifest <- jsonlite::fromJSON(manifest_path)
  if (!identical(as.integer(manifest$schema_version), 1L) ||
      !identical(manifest$archive, "VM-DAVis-example-data.zip") ||
      length(manifest$sha256) != 1L || !grepl("^[a-fA-F0-9]{64}$", manifest$sha256))
    stop("Invalid example-data manifest.")
  archive <- file.path(stage, manifest$archive)
  options(timeout = max(3600, previous_options$timeout))
  report(0.10, "Downloading the full example ZIP; this may take several minutes.")
  download(paste0(base_url, "/", manifest$archive), archive, mode = "wb", quiet = FALSE)
  report(0.65, "Verifying downloaded example archive")
  if (!identical(tolower(digest::digest(file = archive, algo = "sha256")), tolower(manifest$sha256)))
    stop("The example ZIP checksum does not match. Retry the download; existing data was not changed.")
  files <- vm_validate_example_archive(archive)
  extract <- file.path(stage, "extracted")
  dir.create(extract)
  report(0.75, "Extracting example data; please keep the application open")
  # Extract only allowlisted files, never archive-supplied directory entries.
  utils::unzip(archive, files = files, exdir = extract)
  paths <- file.path(extract, files)
  links <- Sys.readlink(paths)
  if (any(!is.na(links) & nzchar(links)) || !vm_examples_ready(extract))
    stop("Extracted example files are missing, empty, or unsafe.")
  backups <- character()
  for (folder in c("example", "example_condition", "enrichment_cache")) {
    destination <- file.path(data_dir, folder)
    if (dir.exists(destination)) {
      backup <- tempfile(paste0(folder, "_backup_"), tmpdir = data_dir)
      if (!file.rename(destination, backup)) stop("Could not preserve the existing ", folder, " directory.")
      backups <- c(backups, backup)
    } else backup <- NULL
    if (!file.rename(file.path(extract, folder), destination)) {
      if (!is.null(backup)) file.rename(backup, destination)
      stop("Could not install ", folder, "; any previous directory has been restored.")
    }
  }
  report(1, "Example data download complete. Both examples are ready to load.")
  list(path = data_dir, downloaded = TRUE, backups = backups)
}

# Where the examples will come from when Load dataset is clicked (Data Upload).
VM_EXAMPLE_BASE_URL <- "https://www.gudalab-rtools.net/MerscopeFlow"
vm_example_config <- function() {
  list(file = "VM-DAVis-example-data.zip", size_mb = 200,
       base_url = sub("/+$", "", Sys.getenv("VM_DAVIS_EXAMPLE_URL", VM_EXAMPLE_BASE_URL)))
}
vm_example_status_text <- function() {
  if (vm_examples_ready())
    return("The example files are on this computer; the analysis starts as soon as you click Load dataset.")
  cfg <- vm_example_config()
  paste0("The example files are not on this computer yet. When you click Load dataset, ", cfg$file,
         " is downloaded once from ", cfg$base_url, "/ into ", VM_DATA_DIR,
         ", its SHA-256 checksum is checked and it is extracted, then the data are loaded.")
}
# Same name as the other SpatioProfiler apps: makes sure both examples are installed.
vm_download_example_bundle <- function(progress = NULL) {
  vm_install_example_bundle(progress = progress)
  VM_DATA_DIR
}
