# Shared label placement, dimension-reduction, and alternate result views.
vm_empty_result_plot <- function(title, message) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
    label = paste(strwrap(message, width = 85), collapse = "\n"), size = 4, color = "#425766") +
    ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) + ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", color = NA)) +
    ggplot2::labs(title = title)
}

vm_add_group_labels <- function(plot, data, x, y, group, facets = character(), color = "#17212b") {
  keys <- unique(c(group, facets))
  keep <- is.finite(data[[x]]) & is.finite(data[[y]]) & !is.na(data[[group]])
  if (!any(keep)) return(plot)
  centers <- stats::aggregate(data[keep, c(x, y), drop = FALSE],
    data[keep, keys, drop = FALSE], stats::median)
  plot + ggplot2::geom_label(data = centers,
    ggplot2::aes(x = .data[[x]], y = .data[[y]], label = .data[[group]]),
    inherit.aes = FALSE, size = 3, color = color, fill = "white", alpha = 0.85,
    linewidth = 0.15, show.legend = FALSE)
}

vm_lr_extended_plot <- function(result, style = "roles", sources = NULL, targets = NULL, pathway = NULL) {
  z <- vm_lr_require_plot_data(result, sources, targets, pathway)
  if (is.null(z)) return(NULL)
  subtitle <- "Expression × adjacency screening; not CellChat probabilities or significance"
  if (style == "roles") {
    groups <- vm_natural_levels(c(z$source, z$target))
    d <- data.frame(group = groups,
      outgoing = vapply(groups, function(g) sum(z$score[z$source == g]), numeric(1)),
      incoming = vapply(groups, function(g) sum(z$score[z$target == g]), numeric(1)))
    return(ggplot2::ggplot(d, ggplot2::aes(outgoing, incoming, label = group, color = group)) +
      ggplot2::geom_point(size = 4) + ggrepel::geom_text_repel(max.overlaps = Inf) +
      ggplot2::theme_classic() + ggplot2::guides(color = "none") +
      ggplot2::labs(title = "Sending versus receiving roles", subtitle = subtitle,
        x = "Outgoing score", y = "Incoming score"))
  }
  if (style == "counts") {
    d <- stats::aggregate(rep(1L, nrow(z)), list(source = z$source, target = z$target), sum)
    names(d)[3] <- "pairs"
    d$source <- factor(d$source, levels = vm_natural_levels(d$source))
    d$target <- factor(d$target, levels = rev(vm_natural_levels(d$target)))
    return(ggplot2::ggplot(d, ggplot2::aes(source, target, fill = pairs)) +
      ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label = pairs), size = 3) +
      ggplot2::scale_fill_viridis_c() + ggplot2::theme_minimal() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(title = "Number of positive ligand–receptor pairs", subtitle = subtitle))
  }
  if (!style %in% c("outgoing", "incoming")) stop("Unknown signaling visualization.")
  d <- stats::aggregate(z$score, list(group = if (style == "outgoing") z$source else z$target,
    pathway = z$pathway), sum)
  names(d)[3] <- "score"
  d$group <- factor(d$group, levels = vm_natural_levels(d$group))
  ggplot2::ggplot(d, ggplot2::aes(group, pathway, fill = score)) +
    ggplot2::geom_tile(color = "white") + ggplot2::scale_fill_viridis_c(option = "magma") +
    ggplot2::theme_minimal() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(title = paste(tools::toTitleCase(style), "pathway activity"), subtitle = subtitle)
}

vm_cluster_marker_heatmap <- function(obj, markers) {
  if (is.null(markers) || !nrow(markers) || is.null(obj)) return(NULL)
  z <- markers[order(markers$cluster, -markers$avg_log2FC), ]
  gs <- intersect(unique(unlist(lapply(split(z, z$cluster), function(x) head(x$gene, 5)))), rownames(obj))
  if (!length(gs)) return(NULL)
  scaled <- rownames(SeuratObject::LayerData(obj, layer = "scale.data"))
  if (!all(gs %in% scaled)) obj <- Seurat::ScaleData(obj, features = gs, verbose = FALSE)
  identity_source <- attr(markers, "vm_identity_source") %||% "seurat_clusters"
  Seurat::DoHeatmap(obj, features = gs, group.by = identity_source, raster = TRUE) +
    Seurat::NoLegend() + ggplot2::ggtitle("Top markers per cluster")
}

vm_pca_plot <- function(obj, group_by = "sample", split_by = NULL, dims = c(1L, 2L)) {
  if (!"pca" %in% names(obj@reductions)) return(NULL)
  emb <- Seurat::Embeddings(obj, "pca")
  if (length(dims) != 2L || anyNA(dims) || any(dims < 1 | dims > ncol(emb)) ||
      any(dims != floor(dims)) || dims[1] == dims[2]) stop("Choose two different available PCs.")
  md <- obj[[]][rownames(emb), , drop = FALSE]
  if (!group_by %in% names(md)) stop("PCA grouping field is unavailable.")
  d <- data.frame(x = emb[, dims[1]], y = emb[, dims[2]],
    group = factor(md[[group_by]], levels = vm_natural_levels(md[[group_by]])))
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y, color = group)) +
    ggplot2::geom_point(size = 0.6, alpha = 0.7) +
    ggplot2::scale_color_manual(values = vm_palette(nlevels(d$group))) +
    ggplot2::theme_classic() + ggplot2::labs(title = "PCA cell embeddings", color = group_by,
      x = colnames(emb)[dims[1]], y = colnames(emb)[dims[2]])
  if (length(split_by) == 1L && nzchar(split_by)) {
    if (!split_by %in% names(md)) stop("PCA split field is unavailable.")
    p$data$split <- factor(md[[split_by]], levels = vm_natural_levels(md[[split_by]]))
    p <- p + ggplot2::facet_wrap(~split)
  }
  p
}

vm_moran_plot <- function(result, style = "bar", top_n = 30L, ds = NULL, gene = NULL) {
  if (is.null(result)) return(NULL)
  if (length(style) != 1L || is.na(style) || !style %in% c("bar", "lollipop", "significance", "expression", "spatial"))
    stop("Choose a supported spatial-statistics visualization.", call. = FALSE)
  z <- head(result[is.finite(result$moran_i), , drop = FALSE], as.integer(top_n))
  if (!nrow(z)) return(vm_empty_result_plot("Spatial statistics", "No genes have finite spatial autocorrelation."))
  if (style == "spatial") {
    if (is.null(ds)) stop("A spatial dataset is required.")
    if (length(gene) != 1L || !gene %in% result$gene) gene <- z$gene[1]
    return(vm_spatial_plot(ds, feature = gene, title = paste("Spatially variable gene:", gene)))
  }
  z$gene <- factor(z$gene, levels = rev(z$gene))
  z$significance <- -log10(pmax(z$fdr, .Machine$double.xmin))
  if (style == "significance") {
    if (!any(is.finite(z$significance))) return(vm_empty_result_plot("Spatial significance", "Run permutations to calculate P values and FDR."))
    return(ggplot2::ggplot(z, ggplot2::aes(moran_i, significance, label = gene)) +
      ggplot2::geom_point(color = "#128887") + ggrepel::geom_text_repel(max.overlaps = 30) +
      ggplot2::theme_classic() + ggplot2::labs(title = "Spatial autocorrelation vs significance", x = "Moran's I", y = "-log10 FDR"))
  }
  if (style == "expression") return(ggplot2::ggplot(z, ggplot2::aes(mean_expression, moran_i, label = gene)) +
    ggplot2::geom_point(color = "#128887") + ggrepel::geom_text_repel(max.overlaps = 30) +
    ggplot2::theme_classic() + ggplot2::labs(title = "Expression vs spatial autocorrelation", x = "Mean normalized expression", y = "Moran's I"))
  p <- ggplot2::ggplot(z, ggplot2::aes(gene, moran_i))
  if (style == "lollipop") p <- p + ggplot2::geom_segment(ggplot2::aes(xend = gene, yend = 0), color = "#98b9c4") +
    ggplot2::geom_point(ggplot2::aes(color = significance), size = 3) + ggplot2::scale_color_viridis_c(na.value = "#128887")
  else p <- p + ggplot2::geom_col(ggplot2::aes(fill = significance)) + ggplot2::scale_fill_viridis_c(na.value = "#128887")
  p <- p + ggplot2::coord_flip() + ggplot2::theme_classic() +
    ggplot2::labs(title = paste("Top spatially autocorrelated genes —", if (style == "lollipop") "lollipop" else "bar"), x = NULL, y = "Moran's I")
  if (style == "lollipop") p + ggplot2::labs(color = "-log10 FDR") else p + ggplot2::labs(fill = "-log10 FDR")
}
