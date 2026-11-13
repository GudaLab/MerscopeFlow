#!/usr/bin/env Rscript

# Build MerscopeFlow's small, deployment-friendly example from the public
# MERSCOPE files archived at Zenodo record 21358431.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script_arg))
  normalizePath(file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
                mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
src <- file.path(root, "data", "public_source")
dst <- file.path(root, "data", "example")
if (!dir.exists(src)) stop("Public source files are missing. Run scripts/download_public_example.R first.")
dir.create(dst, recursive = TRUE, showWarnings = FALSE)

file.copy(file.path(src, "zenodo_merscope_cell_by_gene.csv"),
          file.path(dst, "cell_by_gene.csv"), overwrite = TRUE)
file.copy(file.path(src, "zenodo_merscope_cell_metadata.csv"),
          file.path(dst, "cell_metadata.csv"), overwrite = TRUE)

img_path <- file.path(src, "zenodo_mosaic_DAPI_z2.tif")
tr_path <- file.path(src, "zenodo_micron_to_mosaic_pixel_transform.csv")
if (file.exists(img_path)) {
  im <- magick::image_read(img_path)[1]
  old <- magick::image_info(im)
  im <- magick::image_resize(im, "1400x1400>")
  new <- magick::image_info(im)
  magick::image_write(im, file.path(dst, "mosaic_DAPI_z2_preview.jpg"),
                      format = "jpg", quality = 90)
  tr <- as.matrix(utils::read.table(tr_path, header = FALSE))
  scale <- diag(c(new$width / old$width, new$height / old$height, 1))
  preview_tr <- scale %*% tr
  utils::write.table(preview_tr,
                     file.path(dst, "micron_to_preview_pixel_transform.csv"),
                     row.names = FALSE, col.names = FALSE, quote = FALSE)
}

bpath <- file.path(src, "zenodo_cell_boundaries.parquet")
if (file.exists(bpath) && requireNamespace("arrow", quietly = TRUE) &&
    requireNamespace("sf", quietly = TRUE)) {
  x <- arrow::read_parquet(bpath)
  x <- x[as.numeric(x$ZIndex) == 2, , drop = FALSE]
  geom <- sf::st_as_sfc(x$Geometry, EWKB = TRUE)
  b <- sf::st_sf(cell = as.character(x$EntityID), geometry = geom)
  saveRDS(b, file.path(dst, "cell_boundaries_z2.rds"), compress = "xz")
}

mpath <- file.path(src, "zenodo_detected_transcripts.csv")
if (file.exists(mpath)) {
  # The public test file is already a small ROI. Retain at most 200k molecules
  # for a responsive built-in overlay while preserving all represented genes.
  x <- data.table::fread(mpath, nrows = 200000L, showProgress = FALSE)
  data.table::fwrite(x, file.path(dst, "detected_transcripts_subset.csv.gz"))
}

message("Prepared MerscopeFlow example in ", dst)
