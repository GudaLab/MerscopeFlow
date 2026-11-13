#!/usr/bin/env Rscript

# Create the complete two-condition example from matched public mouse-brain
# MERSCOPE samples in GEO series GSE307719. Every row in each public count
# matrix is retained; QC thresholds remain an interactive analysis choice.
#   GSM9229872: non-tumour-bearing control
#   GSM9229873: day-17 post-4T1Br4 inoculation

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(script_arg))
  normalizePath(file.path(dirname(sub("^--file=", "", script_arg[[1]])), ".."),
                mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
src <- file.path(root, "data", "public_source")
dst <- file.path(root, "data", "example_condition")
if (!dir.exists(src)) stop("Public source files are missing. Run scripts/download_public_example.R first.")
dir.create(dst, recursive = TRUE, showWarnings = FALSE)
stage <- tempfile("example_condition_build_", tmpdir = dirname(dst))
if (!dir.create(stage)) stop("Could not create a temporary example-build directory.")
stage_path <- function(name) file.path(stage, name)

spec <- data.frame(
  accession = c("GSM9229872", "GSM9229873"),
  sample = c("Brain_control", "Brain_4T1Br4_Day17"),
  condition = c("Control", "Treatment"),
  count_file = c("GSM9229872_cell_by_gene.csv.gz",
                 "GSM9229873_cell_by_gene.csv.gz"),
  meta_file = c("GSM9229872_cell_metadata.csv.gz",
                "GSM9229873_cell_metadata.csv.gz"),
  stringsAsFactors = FALSE
)

make_context <- function(md, sample_name, value_col = "DAPI_raw", bins = 180L) {
  if (!all(c("center_x", "center_y", value_col) %in% names(md))) return(NULL)
  d <- data.table::data.table(
    x = as.numeric(md$center_x), y = as.numeric(md$center_y),
    intensity = suppressWarnings(as.numeric(md[[value_col]]))
  )
  d <- d[is.finite(x) & is.finite(y) & is.finite(intensity)]
  xr <- range(d$x); yr <- range(d$y)
  d[, ix := pmin(bins, pmax(1L, floor((x - xr[1]) / diff(xr) * bins) + 1L))]
  d[, iy := pmin(bins, pmax(1L, floor((y - yr[1]) / diff(yr) * bins) + 1L))]
  a <- d[, .(value = stats::median(log1p(intensity))), by = .(ix, iy)]
  lim <- stats::quantile(a$value, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
  a[, value := pmin(1, pmax(0, (value - lim[1]) / diff(lim)))]
  a[, x := xr[1] + (ix - 0.5) * diff(xr) / bins]
  a[, y := yr[1] + (iy - 0.5) * diff(yr) / bins]
  a[, tile_width := diff(xr) / bins]
  a[, tile_height := diff(yr) / bins]
  a[, sample := sample_name]
  as.data.frame(a[, .(sample, x, y, value, tile_width, tile_height)])
}

take_sample <- function(s) {
  message("Reading metadata: ", s$accession)
  md <- data.table::fread(file.path(src, s$meta_file), showProgress = FALSE)
  source_metadata_cells <- nrow(md)
  idcol <- names(md)[1]
  md[[idcol]] <- as.character(md[[idcol]])
  if (anyNA(md[[idcol]]) || any(!nzchar(md[[idcol]])) || anyDuplicated(md[[idcol]]))
    stop(s$accession, " metadata cell IDs must be non-empty and unique.")
  if (!"transcript_count" %in% names(md))
    stop(s$accession, " metadata is missing transcript_count.")
  qc_pass_cells <- sum(is.finite(md$transcript_count) & md$transcript_count >= 20)
  context <- make_context(md, s$sample)
  chosen <- md[[idcol]]

  message("Reading count matrix: ", s$accession)
  cbg <- data.table::fread(file.path(src, s$count_file), showProgress = FALSE)
  cbg[[1]] <- as.character(cbg[[1]])
  if (anyNA(cbg[[1]]) || any(!nzchar(cbg[[1]])) || anyDuplicated(cbg[[1]]))
    stop(s$accession, " count-matrix cell IDs must be non-empty and unique.")
  if (nrow(cbg) != length(chosen) || !setequal(cbg[[1]], chosen))
    stop(s$accession, " count matrix and metadata do not contain the same complete cell set.")
  count_index <- match(chosen, cbg[[1]])
  if (anyNA(count_index))
    stop(s$accession, " count matrix is missing ", sum(is.na(count_index)),
         " selected cell ID(s).")
  cbg <- cbg[count_index, ]
  prefix <- paste0(s$accession, "_")
  cbg[[1]] <- paste0(prefix, cbg[[1]])
  md[[idcol]] <- paste0(prefix, md[[idcol]])
  md$sample <- s$sample
  md$condition <- s$condition
  md$accession <- s$accession
  list(
    counts = cbg, metadata = md, context = context,
    summary = data.frame(
      accession = s$accession, sample = s$sample,
      source_metadata_cells = source_metadata_cells,
      qc_pass_cells = qc_pass_cells, included_cells = nrow(md),
      selection = "All public cells (no preparation-stage filtering or downsampling)",
      stringsAsFactors = FALSE
    )
  )
}

parts <- lapply(seq_len(nrow(spec)), function(i) take_sample(spec[i, ]))
genes <- Reduce(intersect, lapply(parts, function(z) names(z$counts)[-1]))
counts <- data.table::rbindlist(lapply(parts, function(z)
  z$counts[, c(names(z$counts)[1], genes), with = FALSE]), use.names = TRUE)
metadata <- data.table::rbindlist(lapply(parts, `[[`, "metadata"), fill = TRUE)
context <- do.call(rbind, lapply(parts, `[[`, "context"))

if (nrow(counts) != sum(vapply(parts, function(z) nrow(z$counts), integer(1L))) ||
    nrow(metadata) != nrow(counts))
  stop("The combined complete example lost cells before export.")
data.table::fwrite(counts, stage_path("cell_by_gene.csv.gz"))
data.table::fwrite(metadata, stage_path("cell_metadata.csv.gz"))
utils::write.csv(spec[, c("accession", "sample", "condition")],
                 stage_path("sample_manifest.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, lapply(parts, `[[`, "summary")),
                 stage_path("preparation_summary.csv"), row.names = FALSE)
saveRDS(context, stage_path("spatial_context.rds"), compress = "xz")
for (sample_name in unique(context$sample)) {
  d <- context[context$sample == sample_name, , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = value,
                                       width = tile_width, height = tile_height)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_viridis_c(option = "magma", limits = c(0, 1), guide = "none") +
    ggplot2::coord_fixed(expand = FALSE) + ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "#07111f", color = NA))
  ggplot2::ggsave(stage_path(paste0(sample_name, "_DAPI_context.jpg")), p,
                  width = 7, height = 7, dpi = 180, bg = "#07111f")
}
products <- list.files(stage, full.names = TRUE)
if (!length(products) || any(!is.finite(file.info(products)$size)) ||
    any(file.info(products)$size <= 0))
  stop("One or more complete-example build products are empty.")
for (product in products) {
  target <- file.path(dst, basename(product))
  if (!isTRUE(file.copy(product, target, overwrite = TRUE, copy.mode = TRUE,
                        copy.date = TRUE)))
    stop("Could not publish complete-example file: ", basename(product))
}
unlink(stage, recursive = TRUE, force = TRUE)
message("Prepared ", nrow(counts), " cells x ", length(genes),
        " genes and ", length(unique(context$sample)),
        " matched DAPI-derived context images in ", dst)
