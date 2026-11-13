#!/usr/bin/env Rscript

# Portable public-data downloader for Windows, Linux, and macOS.
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script_arg))
  normalizePath(file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
                mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
dst <- file.path(root, "data", "public_source")
dir.create(dst, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(3600, getOption("timeout")))

zenodo <- "https://zenodo.org/records/21358431/files"
geo <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9229nnn"
sources <- c(
  zenodo_merscope_cell_by_gene.csv = paste0(zenodo, "/merscope_cell_by_gene.csv?download=1"),
  zenodo_merscope_cell_metadata.csv = paste0(zenodo, "/merscope_cell_metadata.csv?download=1"),
  zenodo_micron_to_mosaic_pixel_transform.csv = paste0(zenodo, "/merscope_micron_to_mosaic_pixel_transform.csv?download=1"),
  zenodo_cell_boundaries.parquet = paste0(zenodo, "/merscope_cellpose2_micron_space.parquet?download=1"),
  zenodo_mosaic_DAPI_z2.tif = paste0(zenodo, "/mosaic_DAPI_z2.tif?download=1"),
  zenodo_detected_transcripts.csv = paste0(zenodo, "/merscope_detected_transcripts.csv?download=1"),
  GSM9229872_cell_by_gene.csv.gz = paste0(geo, "/GSM9229872/suppl/GSM9229872_MERFISH_brain_control_cell_by_gene.csv.gz"),
  GSM9229872_cell_metadata.csv.gz = paste0(geo, "/GSM9229872/suppl/GSM9229872_MERFISH_brain_control_cell_metadata.csv.gz"),
  GSM9229873_cell_by_gene.csv.gz = paste0(geo, "/GSM9229873/suppl/GSM9229873_MERFISH_brain_4T1Br4_Day17_cell_by_gene.csv.gz"),
  GSM9229873_cell_metadata.csv.gz = paste0(geo, "/GSM9229873/suppl/GSM9229873_MERFISH_brain_4T1Br4_Day17_cell_metadata.csv.gz")
)

download_one <- function(name, url) {
  target <- file.path(dst, name)
  if (file.exists(target) && is.finite(file.info(target)$size) &&
      file.info(target)$size > 0) {
    message("Using existing file: ", name)
    return(invisible(target))
  }
  partial <- tempfile("vmdavis_download_", tmpdir = dst)
  on.exit(unlink(partial), add = TRUE)
  for (attempt in seq_len(3L)) {
    message("Downloading ", name, " (attempt ", attempt, "/3)")
    result <- tryCatch(utils::download.file(url, partial, mode = "wb", quiet = FALSE),
                       error = function(e) e)
    if (!inherits(result, "error") && isTRUE(result == 0L) &&
        file.exists(partial) && file.info(partial)$size > 0) {
      if (!isTRUE(file.copy(partial, target, overwrite = TRUE)))
        stop("Could not save downloaded file: ", target)
      return(invisible(target))
    }
    if (inherits(result, "error")) message(conditionMessage(result))
  }
  stop("Could not download ", name, " from ", url)
}

if ("--verify-only" %in% commandArgs(trailingOnly = TRUE)) {
  missing <- names(sources)[!vapply(names(sources), function(name) {
    p <- file.path(dst, name)
    file.exists(p) && is.finite(file.info(p)$size) && file.info(p)$size > 0
  }, logical(1))]
  if (length(missing)) stop("Missing public source files: ", paste(missing, collapse = ", "))
  message("All public source files are present in ", dst)
} else {
  for (name in names(sources)) download_one(name, sources[[name]])
  source(file.path(root, "scripts", "prepare_example.R"), local = new.env(parent = globalenv()))
  source(file.path(root, "scripts", "prepare_condition_example.R"),
         local = new.env(parent = globalenv()))
}
