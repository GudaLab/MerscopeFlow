#!/usr/bin/env Rscript
# Run from the app root; does not upload anything or modify the example data.
source("R/examples.R")
required <- vm_example_required_files()
stopifnot(vm_examples_ready("data"))
dir.create("dist", showWarnings = FALSE)
archive <- file.path(normalizePath("dist", mustWork = TRUE), "VM-DAVis-example-data.zip")
if (file.exists(archive)) stop("The archive already exists. Preserve/move it before rebuilding.")
zip::zipr(archive, files = required, root = "data", mode = "mirror")
vm_validate_example_archive(archive)
manifest <- list(schema_version = 1L, archive = basename(archive),
  sha256 = digest::digest(file = archive, algo = "sha256"),
  bytes = unname(file.info(archive)$size),
  generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  files = required, condition_cells = 312014L)
jsonlite::write_json(manifest, "dist/example_data_manifest.json", auto_unbox = TRUE, pretty = TRUE)
cat("Upload both dist files to https://www.gudalab-rtools.net/MerscopeFlow/\n")
