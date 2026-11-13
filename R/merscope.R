# =============================================================================
# merscope.R (MerscopeFlow) - Vizgen MERSCOPE readers and the built-in examples
# The analysis code is shared with XeniumFlow and CosmxFlow; only reading the
# MERSCOPE outputs (cell_by_gene, cell_metadata, mosaic images and their
# micron-to-pixel transform, cell boundaries and detected transcripts) and the
# examples are specific to MerscopeFlow.
# =============================================================================

vm_read_image_preview <- function(path, max_dim = 1600L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (!requireNamespace("magick", quietly = TRUE))
    stop("Package 'magick' is required to preview spatial images.")
  im <- magick::image_read(path)
  im <- im[1]
  info0 <- magick::image_info(im)
  # Keep the file's pixel orientation: the supplied affine transform refers to it.
  im <- magick::image_resize(im, paste0(max_dim, "x", max_dim, ">"))
  info <- magick::image_info(im)
  raster <- as.raster(im)
  # MERSCOPE pixel-y increases from the image top. ggplot y increases upward,
  # so reverse image rows before placing it in micron coordinates.
  raster <- raster[nrow(raster):1L, , drop = FALSE]
  list(
    raster = raster,
    original_width = as.numeric(info0$width),
    original_height = as.numeric(info0$height),
    width = as.numeric(info$width),
    height = as.numeric(info$height),
    name = basename(path)
  )
}

vm_read_boundaries <- function(path, z = NULL, max_cells = 50000L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  label <- names(path)[1] %||% path
  if (grepl("\\.parquet(\\.gz)?$", label, ignore.case = TRUE)) {
    if (!requireNamespace("arrow", quietly = TRUE) ||
        !requireNamespace("sf", quietly = TRUE))
      stop("Parquet boundaries require the 'arrow' and 'sf' packages.")
    if (grepl("\\.gz$", label, ignore.case = TRUE)) {
      unpacked <- tempfile("vmdavis_boundaries_", fileext = ".parquet")
      on.exit(unlink(unpacked), add = TRUE)
      input <- gzfile(path, open = "rb")
      output <- file(unpacked, open = "wb")
      tryCatch({
        repeat {
          bytes <- readBin(input, what = "raw", n = 1024L * 1024L)
          if (!length(bytes)) break
          writeBin(bytes, output)
        }
      }, finally = {
        close(input)
        close(output)
      })
      path <- unpacked
    }
    x <- arrow::read_parquet(path)
    id <- vm_pick_col(names(x), c("EntityID", "cell", "cell_id", "ID"))
    geom <- vm_pick_col(names(x), c("Geometry", "geometry"))
    zcol <- vm_pick_col(names(x), c("ZIndex", "z", "global_z"), FALSE)
    if (!is.null(zcol)) {
      use_z <- z %||% stats::median(as.numeric(x[[zcol]]), na.rm = TRUE)
      avail <- unique(as.numeric(x[[zcol]]))
      use_z <- avail[which.min(abs(avail - use_z))]
      x <- x[as.numeric(x[[zcol]]) == use_z, , drop = FALSE]
    }
    if (nrow(x) > max_cells) x <- x[seq_len(max_cells), , drop = FALSE]
    g <- sf::st_as_sfc(x[[geom]], EWKB = TRUE)
    return(sf::st_sf(cell = as.character(x[[id]]), geometry = g))
  }
  if (grepl("\\.csv(\\.gz)?$", label, ignore.case = TRUE)) {
    # 19-digit MERSCOPE EntityIDs are read as text, as in the cell metadata
    hdr <- names(data.table::fread(path, nrows = 0L, data.table = FALSE, showProgress = FALSE))
    id <- vm_pick_col(hdr, c("cell", "EntityID", "cell_id"))
    x <- data.table::fread(path, data.table = FALSE, check.names = FALSE, showProgress = FALSE,
                           colClasses = list(character = id))
    xc <- vm_pick_col(names(x), c("x", "global_x", "vertex_x"))
    yc <- vm_pick_col(names(x), c("y", "global_y", "vertex_y"))
    return(data.frame(cell = as.character(x[[id]]), x = x[[xc]], y = x[[yc]]))
  }
  stop("Boundary file must be .parquet, .parquet.gz, .csv, or .csv.gz.")
}

vm_read_molecules <- function(path, max_rows = 250000L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  x <- vm_read_table(path, nrows = max_rows)
  gene <- vm_pick_col(names(x), c("gene", "target", "feature_name"))
  xc <- vm_pick_col(names(x), c("global_x", "x", "x_location"))
  yc <- vm_pick_col(names(x), c("global_y", "y", "y_location"))
  zc <- vm_pick_col(names(x), c("global_z", "z", "z_location"), FALSE)
  cell <- vm_pick_col(names(x), c("cell_id", "cell", "EntityID"), FALSE)
  data.frame(
    gene = as.character(x[[gene]]),
    x = as.numeric(x[[xc]]), y = as.numeric(x[[yc]]),
    z = if (is.null(zc)) NA_real_ else as.numeric(x[[zc]]),
    cell = if (is.null(cell)) NA_character_ else as.character(x[[cell]]),
    stringsAsFactors = FALSE
  )
}

vm_attach_sample_metadata <- function(ds, sample_info) {
  info <- vm_validate_sample_info(sample_info, nrow(sample_info))
  fields <- intersect(c("sample", "condition", "accession", "batch", "donor"), names(info))
  for (object_field in c("object", "raw_object")) {
    obj <- ds[[object_field]]
    if (is.null(obj)) next
    md <- obj[[]]
    if (nrow(info) == 1L) {
      for (field in fields) obj[[field]] <- rep(as.character(info[[field]][1]), ncol(obj))
    } else {
      if (!"sample" %in% names(md))
        stop("Multi-row provenance requires a sample column in cell metadata.")
      index <- match(as.character(md$sample), info$sample)
      if (anyNA(index))
        stop("Cell metadata contains samples that are missing from the sample mapping.")
      for (field in setdiff(fields, "sample")) obj[[field]] <- as.character(info[[field]][index])
    }
    obj$vm_sample_group <- factor(paste(obj$condition, obj$sample, sep = " — "))
    # Seurat initializes orig.ident from the project title.  Project titles are
    # useful provenance, but they are poor cell labels (and can be very long).
    # Keep the title in misc/source and make both orig.ident and the active
    # identity reflect the explicit sample mapping supplied by the user/data.
    sample_levels <- unique(as.character(obj$sample))
    obj$orig.ident <- factor(as.character(obj$sample), levels = sample_levels)
    Seurat::Idents(obj) <- "sample"
    obj@misc$vm_species <- info$species[[1]]
    obj@misc$vm_sample_manifest <- info
    ds[[object_field]] <- obj
  }
  ds$species <- info$species[[1]]
  ds$sample_manifest <- info
  ds
}

vm_load_dataset <- function(count_path, metadata_path, image_paths = NULL,
                            transform_path = NULL, molecule_path = NULL,
                            boundary_path = NULL, z = 2L,
                            max_molecules = 250000L,
                            dataset_name = "MERSCOPE dataset") {
  message("Read cell-by-gene count matrix")
  counts_df <- vm_read_table(count_path, first_column_character = TRUE)
  message("Read cell metadata and match identifiers")
  meta <- vm_read_table(metadata_path, first_column_character = TRUE)
  if (is.null(counts_df) || ncol(counts_df) < 2L || !nrow(counts_df))
    stop("The cell-by-gene file is empty or invalid.")
  if (is.null(meta) || ncol(meta) < 3L || !nrow(meta))
    stop("The cell metadata file is empty or invalid.")

  count_ids <- as.character(counts_df[[1]])
  meta_ids <- as.character(meta[[1]])
  if (anyNA(count_ids) || any(!nzchar(count_ids)) || anyDuplicated(count_ids))
    stop("Cell IDs in the count file must be present and unique.")
  if (anyNA(meta_ids) || any(!nzchar(meta_ids)) || anyDuplicated(meta_ids))
    stop("Cell IDs in the metadata file must be present and unique.")
  gene_names <- names(counts_df)[-1]
  if (anyNA(gene_names) || any(!nzchar(gene_names)) || anyDuplicated(gene_names))
    stop("Gene column names in the count file must be present and unique.")
  common <- intersect(count_ids, meta_ids)
  if (!length(common)) stop("No cell IDs match between counts and metadata.")
  if (length(common) < length(count_ids) || length(common) < length(meta_ids))
    warning(sprintf("Matched %d cells; excluded %d count rows and %d metadata rows without matching IDs.",
      length(common), length(count_ids) - length(common), length(meta_ids) - length(common)),
      call. = FALSE)
  message("Validate counts and construct sparse matrix for ", length(common), " matched cells")
  mat <- vm_count_table_to_sparse(counts_df, rows = match(common, count_ids))
  counts_df <- NULL
  rownames(meta) <- meta_ids
  meta <- meta[, -1, drop = FALSE]
  integer64 <- vapply(meta, inherits, logical(1), what = "integer64")
  if (any(integer64)) meta[integer64] <- lapply(meta[integer64], as.numeric)
  meta <- meta[common, , drop = FALSE]

  xcol <- vm_pick_col(names(meta), c("center_x", "x", "global_x", "x_centroid"))
  ycol <- vm_pick_col(names(meta), c("center_y", "y", "global_y", "y_centroid"))
  meta$center_x <- as.numeric(meta[[xcol]])
  meta$center_y <- as.numeric(meta[[ycol]])
  if (any(!is.finite(meta$center_x)) || any(!is.finite(meta$center_y)))
    stop("Matched cells must have finite numeric center_x and center_y coordinates.")
  meta <- vm_panel_qc_metadata(mat, meta)

  message("Create Seurat object and cell QC metadata")
  obj <- Seurat::CreateSeuratObject(
    counts = mat, assay = "Vizgen", meta.data = meta,
    project = vm_safe_name(dataset_name), min.cells = 0, min.features = 0
  )
  obj$cell_id <- colnames(obj)
  obj@misc$vm_dataset_name <- dataset_name
  obj@misc$vm_source_cells <- ncol(obj)

  message("Read spatial images and registration transform")
  transform <- vm_read_transform(transform_path)
  images <- list()
  if (length(image_paths)) {
    paths <- image_paths[file.exists(image_paths)]
    for (i in seq_along(paths)) {
      p <- unname(paths[[i]])
      label <- names(paths)[i] %||% ""
      if (!nzchar(label)) label <- basename(p)
      nm <- tools::file_path_sans_ext(label)
      images[[make.unique(c(names(images), nm))[length(images) + 1L]]] <-
        vm_read_image_preview(p)
      images[[length(images)]]$name <- label
    }
  }
  extents <- lapply(images, vm_image_extent, transform = transform, meta = meta)
  message("Read segmentation and molecule overlays")
  boundaries <- vm_read_boundaries(boundary_path, z = z)
  molecules <- vm_read_molecules(molecule_path, max_molecules)
  list(object = obj, raw_object = obj, images = images, extents = extents,
       context_images = list(),
       transform = transform, boundaries = boundaries, molecules = molecules,
       source = dataset_name, loaded_at = Sys.time())
}

vm_example_paths <- function() {
  list(
    counts = file.path(VM_EXAMPLE_DIR, "cell_by_gene.csv"),
    metadata = file.path(VM_EXAMPLE_DIR, "cell_metadata.csv"),
    image = file.path(VM_EXAMPLE_DIR, "mosaic_DAPI_z2_preview.jpg"),
    transform = file.path(VM_EXAMPLE_DIR, "micron_to_preview_pixel_transform.csv"),
    boundaries = file.path(VM_EXAMPLE_DIR, "cell_boundaries_z2.rds"),
    molecules = file.path(VM_EXAMPLE_DIR, "detected_transcripts_subset.csv.gz")
  )
}

vm_load_example <- function() {
  p <- vm_example_paths()
  ds <- vm_load_dataset(
    p$counts, p$metadata, p$image, p$transform,
    if (file.exists(p$molecules)) p$molecules else NULL,
    NULL, z = 2L, max_molecules = 250000L,
    dataset_name = "Built-in public MERSCOPE example (Zenodo 21358431)"
  )
  if (file.exists(p$boundaries)) ds$boundaries <- readRDS(p$boundaries)
  vm_attach_sample_metadata(ds, data.frame(
    sample = "Zenodo_21358431_ROI", condition = "Example", species = "human",
    accession = "Zenodo_21358431", stringsAsFactors = FALSE
  ))
}

vm_load_condition_example <- function() {
  ds <- vm_load_dataset(
    file.path(VM_CONDITION_DIR, "cell_by_gene.csv.gz"),
    file.path(VM_CONDITION_DIR, "cell_metadata.csv.gz"),
    dataset_name = paste0(
      "Built-in control/treatment MERSCOPE example ",
      "(GSE307719: GSM9229872 vs GSM9229873)"
    )
  )
  context_path <- file.path(VM_CONDITION_DIR, "spatial_context.rds")
  context <- if (file.exists(context_path)) readRDS(context_path) else
    vm_build_context_raster(ds$object[[]], "DAPI_raw")
  if (!is.null(context) && nrow(context)) {
    ds$context_images$DAPI_intensity <- list(
      data = context,
      name = "DAPI cell-intensity context",
      source_field = "DAPI_raw",
      background = "#07111f", # Same background as the distributed context JPGs.
      kind = "Data-derived image-intensity raster (not a raw microscopy mosaic)"
    )
  }
  manifest_path <- file.path(VM_CONDITION_DIR, "sample_manifest.csv")
  manifest <- if (file.exists(manifest_path))
    utils::read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE) else
      unique(ds$object[[]][, c("sample", "condition"), drop = FALSE])
  manifest$species <- "mouse"
  ds <- vm_attach_sample_metadata(ds, manifest)
  preparation_path <- file.path(VM_CONDITION_DIR, "preparation_summary.csv")
  if (file.exists(preparation_path)) {
    preparation <- utils::read.csv(preparation_path, stringsAsFactors = FALSE,
                                   check.names = FALSE)
    required <- c("accession", "sample", "source_metadata_cells",
                  "qc_pass_cells", "included_cells")
    if (all(required %in% names(preparation))) {
      keep <- c(required, intersect("selection", names(preparation)))
      ds$example_sampling <- preparation[, keep, drop = FALSE]
      for (object_field in c("object", "raw_object"))
        ds[[object_field]]@misc$vm_example_sampling <- ds$example_sampling
    }
  }
  sampling_note <- if (!is.null(ds$example_sampling) && nrow(ds$example_sampling)) {
    complete <- all(ds$example_sampling$included_cells ==
                    ds$example_sampling$source_metadata_cells)
    detail <- paste(vapply(seq_len(nrow(ds$example_sampling)), function(i) {
      z <- ds$example_sampling[i, , drop = FALSE]
      if (complete) {
        paste0(z$accession, " includes all ",
          format(z$included_cells, big.mark = ","), " cells (",
          format(z$qc_pass_cells, big.mark = ","),
          " have at least 20 transcripts)")
      } else {
        paste0(z$accession, " includes ",
          format(z$included_cells, big.mark = ","), " of ",
          format(z$source_metadata_cells, big.mark = ","), " source cells")
      }
    }, character(1L)), collapse = "; ")
    paste0(if (complete) "Complete public cell matrices: " else
      "Demonstration subset: ", detail, ".")
  } else {
    "Complete public control and treatment cell matrices are included."
  }
  ds$example_note <- paste(sampling_note,
    "No preparation-stage QC filtering or cell downsampling is applied; use the Quality Control tab to choose analysis filters.")
  ds
}

vm_load_multiple_datasets <- function(count_paths, metadata_paths,
                                      sample_info = NULL,
                                      dataset_name = "Uploaded multi-sample MERSCOPE") {
  if (length(count_paths) != length(metadata_paths))
    stop("Upload the same number of cell-by-gene and cell-metadata files, in matching order.")
  n <- length(count_paths)
  if (n < 2L) stop("Multi-sample loading needs at least two file pairs.")
  if (is.null(sample_info)) sample_info <- data.frame(
    sample = paste0("sample_", seq_len(n)),
    condition = paste0("condition_", seq_len(n)), species = "mouse",
    stringsAsFactors = FALSE
  )
  sample_info <- vm_validate_sample_info(sample_info, n)
  sample_names <- as.character(sample_info$sample)
  sample_keys <- vm_safe_name(sample_names)
  if (anyNA(sample_names) || any(!nzchar(sample_names)) ||
      any(!nzchar(sample_keys)) || anyDuplicated(sample_keys))
    stop("Sample names must be present and unique after filename-safe formatting.")
  parts <- lapply(seq_len(n), function(i) {
    ds <- vm_load_dataset(count_paths[i], metadata_paths[i],
                          dataset_name = as.character(sample_info$sample[i]))
    mat <- SeuratObject::LayerData(ds$object, assay = "Vizgen", layer = "counts")
    prefix <- paste0(vm_safe_name(as.character(sample_info$sample[i])), "_")
    colnames(mat) <- paste0(prefix, colnames(mat))
    md <- ds$object[[]]
    rownames(md) <- colnames(mat)
    md$nCount_Vizgen <- NULL; md$nFeature_Vizgen <- NULL
    md$sample <- as.character(sample_info$sample[i])
    md$condition <- as.character(sample_info$condition[i])
    if ("accession" %in% names(sample_info))
      md$accession <- as.character(sample_info$accession[i])
    for (field in intersect(c("batch", "donor"), names(sample_info)))
      md[[field]] <- as.character(sample_info[[field]][i])
    list(mat = mat, meta = md)
  })
  genes <- Reduce(intersect, lapply(parts, function(z) rownames(z$mat)))
  if (length(genes) < 3L) stop("Uploaded samples have fewer than three shared genes.")
  dropped <- vapply(parts, function(z) nrow(z$mat) - length(genes), integer(1))
  if (any(dropped > 0L))
    warning(paste0("Samples use different gene panels. Keeping ", length(genes),
      " shared genes; omitted genes per sample: ",
      paste(paste0(sample_names, "=", dropped), collapse = ", "),
      ". QC values are recalculated from the shared panel."), call. = FALSE)
  mat <- do.call(cbind, lapply(parts, function(z) z$mat[genes, , drop = FALSE]))
  md <- as.data.frame(data.table::rbindlist(lapply(parts, `[[`, "meta"),
                                             fill = TRUE, use.names = TRUE))
  rownames(md) <- colnames(mat)
  md <- vm_panel_qc_metadata(mat, md)
  obj <- Seurat::CreateSeuratObject(mat, assay = "Vizgen", meta.data = md,
                                    project = vm_safe_name(dataset_name),
                                    min.cells = 0, min.features = 0)
  obj$cell_id <- colnames(obj)
  obj$vm_sample_group <- factor(paste(obj$condition, obj$sample, sep = " — "))
  sample_levels <- unique(as.character(obj$sample))
  obj$orig.ident <- factor(as.character(obj$sample), levels = sample_levels)
  Seurat::Idents(obj) <- "sample"
  obj@misc$vm_dataset_name <- dataset_name
  obj@misc$vm_source_cells <- ncol(obj)
  obj@misc$vm_species <- sample_info$species[[1]]
  obj@misc$vm_sample_manifest <- sample_info
  list(object = obj, raw_object = obj, images = list(), extents = list(),
       context_images = list(),
       transform = NULL, boundaries = NULL, molecules = NULL,
       source = dataset_name, loaded_at = Sys.time(),
       species = sample_info$species[[1]], sample_manifest = sample_info)
}


vm_combine_datasets <- function(parts, manifest, dataset_name = "Multiple MERSCOPE samples") {
  manifest <- vm_validate_sample_info(manifest, length(parts))
  genes <- Reduce(intersect, lapply(parts, function(ds) rownames(ds$object[["Vizgen"]])))
  if (length(genes) < 3L) stop("Samples share fewer than three measured genes.")
  if (any(vapply(parts, function(ds) nrow(ds$object[["Vizgen"]]), numeric(1)) != length(genes)))
    warning("Different panels: retaining shared genes and recalculating QC. See import provenance.", call. = FALSE)
  matrices <- metadata <- images <- extents <- boundaries <- molecules <- list()
  for (i in seq_along(parts)) {
    ds <- parts[[i]]; sample <- manifest$sample[i]; prefix <- paste0(vm_safe_name(sample), "_")
    m <- SeuratObject::LayerData(ds$object, assay = "Vizgen", layer = "counts")[genes, , drop = FALSE]
    md <- ds$object[[]]; md$source_cell_id <- colnames(m)
    colnames(m) <- paste0(prefix, colnames(m)); rownames(md) <- colnames(m); md$cell_id <- colnames(m)
    for (field in intersect(c("sample", "condition", "accession", "batch", "donor", "species"), names(manifest)))
      md[[field]] <- manifest[[field]][i]
    md$nCount_Vizgen <- NULL; md$nFeature_Vizgen <- NULL
    matrices[[i]] <- m; metadata[[i]] <- md
    for (key in names(ds$images)) {
      nm <- paste(sample, key, sep = " / "); im <- ds$images[[key]]; im$sample <- sample
      images[[nm]] <- im; extents[[nm]] <- ds$extents[[key]]
    }
    if (!is.null(ds$boundaries)) {
      b <- ds$boundaries; b$cell <- paste0(prefix, b$cell); b$sample <- sample; boundaries[[i]] <- b
    }
    if (!is.null(ds$molecules)) {
      m <- ds$molecules; m$cell <- paste0(prefix, m$cell); m$sample <- sample; molecules[[i]] <- m
    }
  }
  counts <- do.call(cbind, matrices)
  md <- as.data.frame(data.table::rbindlist(metadata, fill = TRUE))
  rownames(md) <- colnames(counts); md <- vm_panel_qc_metadata(counts, md)
  obj <- Seurat::CreateSeuratObject(counts, assay = "Vizgen", meta.data = md, project = vm_safe_name(dataset_name))
  obj@misc$vm_sample_manifest <- manifest; obj@misc$vm_species <- manifest$species[1]
  obj@misc$vm_source_cells <- ncol(obj); obj@misc$vm_dataset_name <- dataset_name
  obj@misc$vm_import <- list(shared_panel = genes, samples = manifest, source_panels = lapply(parts, function(d) rownames(d$object)))
  list(object = obj, raw_object = obj, images = images, extents = extents, context_images = list(),
    transform = NULL, boundaries = if (length(boundaries)) do.call(rbind, boundaries) else NULL,
    molecules = if (length(molecules)) do.call(rbind, molecules) else NULL,
    sample_manifest = manifest, species = manifest$species[1], source = dataset_name, loaded_at = Sys.time())
}


# Native MERSCOPE output folders listed in a sample manifest CSV on the server
# (columns sample, condition, species, directory; optional donor, batch, z,
# image, transform, boundaries, transcripts). Each folder holds the standard
# MERSCOPE region outputs: cell_by_gene.csv, cell_metadata.csv,
# images/mosaic_DAPI_z<z>.tif with images/micron_to_mosaic_pixel_transform.csv,
# cell_boundaries.parquet and detected_transcripts.csv.
vm_load_manifest <- function(path, max_molecules = 250000L) {
  manifest <- vm_validate_sample_info(vm_read_table(path, first_column_character = TRUE))
  if (!"directory" %in% names(manifest)) stop("A native manifest needs a directory column.")
  parts <- lapply(seq_len(nrow(manifest)), function(i) {
    root <- path.expand(manifest$directory[i])
    if (!grepl("^(/|[A-Za-z]:)", root)) root <- file.path(dirname(path), root)
    if (!dir.exists(root)) stop("Sample directory not found: ", root)
    find <- function(names) {
      paths <- file.path(root, names); hit <- paths[file.exists(paths)]
      if (length(hit)) hit[1] else NULL
    }
    z <- if ("z" %in% names(manifest)) suppressWarnings(as.integer(manifest$z[i])) else NA_integer_
    if (is.na(z)) z <- 2L
    counts <- find(c("cell_by_gene.csv.gz", "cell_by_gene.csv"))
    cells <- find(c("cell_metadata.csv.gz", "cell_metadata.csv"))
    if (is.null(counts) || is.null(cells)) stop("Missing cell_by_gene or cell_metadata in ", root)
    optional <- function(field, defaults) {
      if (field %in% names(manifest) && !is.na(manifest[[field]][i]) && nzchar(manifest[[field]][i])) {
        p <- manifest[[field]][i]
        if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
        if (!file.exists(p)) stop("Missing ", field, ": ", p)
        p
      } else find(defaults)
    }
    image <- optional("image", c(sprintf("images/mosaic_DAPI_z%d.tif", z), "images/mosaic_DAPI_z3.tif"))
    vm_load_dataset(counts, cells,
      image_paths = if (!is.null(image)) stats::setNames(image, paste0("DAPI z", z)) else NULL,
      transform_path = optional("transform", "images/micron_to_mosaic_pixel_transform.csv"),
      boundary_path = optional("boundaries", c("cell_boundaries.parquet", sprintf("cell_boundaries_z%d.parquet", z))),
      molecule_path = optional("transcripts", c("detected_transcripts.csv.gz", "detected_transcripts.csv")),
      z = z, max_molecules = max_molecules, dataset_name = manifest$sample[i])
  })
  vm_combine_datasets(parts, manifest)
}

vm_subset_dataset <- function(ds, sample = NULL, cells = NULL) {
  if (!is.null(sample)) cells <- rownames(ds$object[[]])[as.character(ds$object$sample) %in% sample]
  # cells missing from an object (removed by QC or doublet review, or a
  # selection made before reclustering) are left out instead of failing
  cells <- intersect(as.character(cells), colnames(ds$object))
  if (!length(cells)) stop("The selected region contains no cells.")
  ds$object <- subset(ds$object, cells = cells)
  if (!is.null(ds$raw_object)) {
    raw_cells <- intersect(cells, colnames(ds$raw_object))
    ds$raw_object <- if (length(raw_cells)) subset(ds$raw_object, cells = raw_cells) else NULL
  }
  samples <- unique(as.character(ds$object$sample))
  keep <- vapply(ds$images, function(im) is.null(im$sample) || im$sample %in% samples, logical(1))
  ds$images <- ds$images[keep]; ds$extents <- ds$extents[keep]
  if (!is.null(ds$boundaries)) {
    # polygons stored as sf: sf's own subsetting keeps them valid, and it is
    # only used when the sf package is loaded (otherwise the geometry column
    # loses its class: "sf_column does not point to a geometry column")
    if (inherits(ds$boundaries, "sf")) loadNamespace("sf")
    ds$boundaries <- ds$boundaries[ds$boundaries$cell %in% cells, , drop = FALSE]
  }
  if (!is.null(ds$molecules) && "sample" %in% names(ds$molecules))
    ds$molecules <- ds$molecules[ds$molecules$sample %in% samples, , drop = FALSE]
  ds
}

