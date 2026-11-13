# Optional imaging-panel doublet screening; flags precede explicit removal.
vm_doublet_rate <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0.001 || value > 0.5)
    stop("Enter a reviewed expected doublet fraction from 0.001 to 0.5 (0.1% to 50%). For example, 0.05 means 5%, not 5. No default is assumed for MERSCOPE; choose a rate justified by your sample review.", call. = FALSE)
  value
}

vm_doublet_partitions <- function(labels, max_cells = 10000L, seed = 1234L) {
  max_cells <- vm_analysis_number(max_cells, "Cells per doublet partition", 100, whole = TRUE)
  labels <- as.character(labels)
  if (anyNA(labels) || any(!nzchar(trimws(labels)))) stop("Every cell needs a technical sample/partition label.")
  set.seed(seed)
  parts <- character(length(labels))
  for (i in seq_along(vm_natural_levels(labels))) {
    label <- vm_natural_levels(labels)[i]
    ix <- which(labels == label)
    # Balanced randomized chunks avoid tiny tail partitions and spatial order bias.
    parts[ix[sample.int(length(ix))]] <- paste0("partition_", i, "_chunk_",
      rep(seq_len(ceiling(length(ix) / max_cells)), length.out = length(ix)))
  }
  parts
}

vm_call_doublets <- function(obj, partition = "sample", expected_rate,
                             max_cells = 10000L, seed = 1234L, progress = NULL) {
  if (!requireNamespace("scDblFinder", quietly = TRUE)) stop("Install Bioconductor scDblFinder; no alternative caller is substituted.")
  expected_rate <- vm_doublet_rate(expected_rate)
  seed <- vm_analysis_number(seed, "Doublet seed", 1, whole = TRUE)
  md <- obj[[]]
  if (!all(c(partition, "seurat_clusters") %in% names(md)))
    stop("Run clustering first and choose an available technical sample/partition field.")
  counts <- SeuratObject::LayerData(obj, assay = "Vizgen", layer = "counts")
  labels <- as.character(md[[partition]])
  if (partition != "sample" && "sample" %in% names(md)) {
    if (anyNA(md$sample)) stop("Every cell needs a sample label for sample-aware doublet screening.")
    labels <- interaction(as.character(md$sample), labels, drop = TRUE, lex.order = TRUE)
  }
  parts <- vm_doublet_partitions(labels, max_cells, seed)
  calls <- data.frame(cell = rownames(md), sample = as.character(md[[partition]]),
    vm_doublet_partition = parts, vm_doublet_score = NA_real_,
    vm_doublet_class = "not_tested", stringsAsFactors = FALSE, row.names = rownames(md))
  diagnostics <- list(); all_parts <- unique(parts)
  for (i in seq_along(all_parts)) {
    part <- all_parts[i]; ix <- which(parts == part)
    if (is.function(progress)) progress((i - 1) / length(all_parts),
      paste("scDblFinder:", unique(calls$sample[ix]), part, length(ix), "cells"))
    failure <- NULL
    if (length(ix) < 30L) failure <- "Fewer than 30 cells: not tested; retained." else {
      tryCatch({
        x <- counts[, ix, drop = FALSE]
        x <- x[Matrix::rowSums(x) > 0, , drop = FALSE]
        sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = x))
        clusters <- as.character(md$seurat_clusters[ix])
        sce <- scDblFinder::scDblFinder(sce,
          clusters = if (length(unique(clusters)) > 1L) clusters else FALSE,
          dbr = expected_rate, dbr.sd = 1,
          BPPARAM = BiocParallel::SerialParam(RNGseed = seed + i), verbose = TRUE)
        score <- SummarizedExperiment::colData(sce)
        calls$vm_doublet_score[ix] <- score$scDblFinder.score
        calls$vm_doublet_class[ix] <- as.character(score$scDblFinder.class)
      }, error = function(e) failure <<- conditionMessage(e))
    }
    diagnostics[[part]] <- data.frame(partition = part, sample = unique(calls$sample[ix]),
      cells = length(ix), doublets = sum(calls$vm_doublet_class[ix] == "doublet"),
      status = if (is.null(failure)) "tested" else "not_tested",
      detail = failure %||% "", stringsAsFactors = FALSE)
    if (!is.null(failure)) warning(part, ": ", failure, call. = FALSE)
  }
  if (all(calls$vm_doublet_class == "not_tested")) stop("No partition could be tested. Check the scDblFinder messages and sample sizes; no cells were removed.")
  list(calls = calls, diagnostics = do.call(rbind, diagnostics), provenance = list(
    method = "scDblFinder", version = as.character(utils::packageVersion("scDblFinder")),
    partition_field = partition, expected_rate = expected_rate, dbr_sd = 1,
    max_cells = max_cells, seed = seed, date = as.character(Sys.time()),
    warning = "Exploratory on imaging-based targeted panels; not validated segmentation correction. Review scores and markers before removal."))
}

vm_attach_doublet_calls <- function(ds, result) {
  fields <- c("vm_doublet_partition", "vm_doublet_score", "vm_doublet_class")
  for (slot in c("object", "raw_object")) {
    obj <- ds[[slot]]; ix <- match(colnames(obj), result$calls$cell)
    for (field in fields) obj[[field]] <- result$calls[[field]][ix]
    obj@misc$vm_doublets <- result$provenance
    ds[[slot]] <- obj
  }
  ds$doublets <- result
  ds
}

vm_rebuild_singlets <- function(ds, progress = NULL) {
  old <- ds$object; md <- old[[]]
  if (!"vm_doublet_class" %in% names(md)) stop("Run doublet screening first.")
  remove <- rownames(md)[md$vm_doublet_class %in% "doublet"]
  if (!length(remove)) stop("No cells are flagged as doublets; nothing to remove.")
  keep <- setdiff(colnames(old), remove)
  if (length(keep) < 20L) stop("Removal would leave fewer than 20 cells; no changes were made.")
  pp <- old@misc$vm_preprocessing; cc <- old@misc$vm_clustering
  if (is.null(pp) || is.null(cc)) stop("This object has no complete saved preprocessing/clustering settings. Run normalization and clustering once in this version before rebuilding.")
  report <- function(label) if (is.function(progress)) progress(NULL, label)
  report(paste("Removing", length(remove), "flagged cells from the working object; raw counts are preserved"))
  base <- subset(ds$raw_object, cells = keep)
  base <- vm_clear_generated_labels(base)
  base@reductions <- list(); base@graphs <- list(); base@neighbors <- list()
  for (field in c("seurat_clusters", grep("_snn_res[.]", names(base[[]]), value = TRUE)))
    if (field %in% names(base[[]])) base[[field]] <- NULL
  base <- do.call(vm_preprocess, c(list(obj = base, progress = report), pp))
  base <- vm_cluster(base, dims = length(cc$dims), resolution = cc$resolution,
    k = cc$k, min_dist = cc$min_dist, seed = cc$seed, algorithm = cc$algorithm,
    n.start = cc$n_start, n.iter = cc$n_iter, group.singletons = cc$group_singletons,
    progress = report)
  mapping <- as.data.frame(table(previous = as.character(md[keep, "seurat_clusters"]),
    rebuilt = as.character(base$seurat_clusters)), stringsAsFactors = FALSE)
  names(mapping)[3] <- "cells"; mapping <- mapping[mapping$cells > 0, , drop = FALSE]
  ds$object <- base
  excluded <- ds$raw_object[[]]$vm_doublet_excluded %||% rep(FALSE, ncol(ds$raw_object))
  ds$raw_object$vm_doublet_excluded <- excluded %in% TRUE | colnames(ds$raw_object) %in% remove
  ds$doublet_rebuild <- list(mapping = mapping, removed = data.frame(cell = remove),
    preprocessing = pp, clustering = cc, timestamp = as.character(Sys.time()))
  ds$object@misc$vm_doublet_rebuild <- ds$doublet_rebuild
  ds
}

vm_doublet_score_plot <- function(result) {
  if (is.null(result)) return(NULL)
  ggplot2::ggplot(result$calls, ggplot2::aes(vm_doublet_score, fill = vm_doublet_class)) +
    ggplot2::geom_histogram(bins = 40, position = "identity", alpha = 0.6, na.rm = TRUE) +
    ggplot2::facet_wrap(~sample, scales = "free_y") + ggplot2::theme_classic() +
    ggplot2::labs(x = "scDblFinder score", y = "Cells", fill = "Flag",
      title = "Exploratory imaging-panel doublet screening")
}
