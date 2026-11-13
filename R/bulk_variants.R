# Workers receive explicit data + allowlisted display settings, never the Shiny
# input object, API keys, reactive closures, or session environments.
VM_BULK_INPUTS <- c("qc_violin_points", "qc_spatial_metric", "qc_show_cells", "spatial_show_cells", "pca_group_by", "pca_split_by", "pca_x", "pca_y",
  "cluster_group_by", "cluster_split_by", "cluster_show_labels", "spatial_group", "spatial_feature",
  "doublet_group_by", "doublet_split_by", "doublet_show_labels",
  "spatial_channel", "show_image", "image_opacity", "spatial_point_size", "show_boundaries",
  "crop_xmin", "crop_xmax", "crop_ymin", "crop_ymax", "molecule_genes", "spatial_dark", "spatial_show_labels",
  "marker_cluster", "gene_group_by", "gene_plot_type", "gene_violin_points", "condition_column",
  "annotation_split_by", "annotation_show_celltype_labels", "annotation_marker_genes",
  "annotation_markers_per_type", "annotation_show_marker_names", "moran_plot_style", "moran_top_n", "moran_plot_gene",
  "trajectory_root_source", "trajectory_root", "trajectory_gene", "trajectory_gene_points",
  "trajectory_gene_qcut", "communication_method",
  paste0("trajectory_", rep(c("graph", "order"), each = 4), "_label_", rep(c("groups", "branches", "roots", "leaves"), 2)),
  "lr_sources", "lr_targets", "lr_pathway", "lr_top_n", "lr_extended_style",
  unlist(lapply(c("enrich", "gsea", "pathway"), function(p) paste0(p, "_",
    c("plot_style", "result_identity", "term", "max_terms", "show_all")))))

vm_bulk_functional_plot <- function(result, obj, style = "dot", identity = NULL,
                                    term = NULL, max_terms = 12L, show_all = FALSE) {
  if (is.null(result)) return(NULL)
  result <- vm_enrichment_display_result(result, show_all)
  if (!nrow(result$table)) return(vm_empty_result_plot(paste(result$analysis, "results"),
    if (length(result$errors)) paste("Analysis diagnostics:", paste(unlist(result$errors), collapse = "\n")) else
      "No terms pass the selected cutoffs. See the diagnostic and all-tested-terms CSV files."))
  p <- vm_enrichment_plot(result, style, identity, term, obj = obj, max_terms = max_terms)
  if (show_all && inherits(p, "ggplot")) p <- p + ggplot2::labs(caption = "Exploratory view includes nonsignificant tested terms.")
  p
}

vm_bulk_base_plot <- function(key, s) {
  ds <- s$dataset; obj <- ds$object; r <- s$results; v <- s$settings
  getv <- function(name, default = NULL) v[[name]] %||% default
  lrargs <- list(result = r$lr, sources = getv("lr_sources"), targets = getv("lr_targets"),
    pathway = getv("lr_pathway", "All"))
  spatial <- function(...) vm_spatial_plot(ds, ...)
  if (startsWith(key, "CellChat_")) {
    style <- sub("^CellChat_", "", key)
    shown <- if (style %in% VM_CELLCHAT_PATH_STYLES) r$cellchat_pathway else r$cellchat_overview
    return(shown$plots[[style]])
  }
  if (key %in% c("GO_enrichment", "GSEA", "KEGG_pathways")) {
    prefix <- switch(key, GO_enrichment = "enrich", GSEA = "gsea", KEGG_pathways = "pathway")
    result <- r[[switch(prefix, enrich = "enrichment", prefix)]]
    return(vm_bulk_functional_plot(result, obj, getv(paste0(prefix, "_plot_style"), "dot"),
      getv(paste0(prefix, "_result_identity")), getv(paste0(prefix, "_term")),
      getv(paste0(prefix, "_max_terms"), 12L), isTRUE(getv(paste0(prefix, "_show_all")))))
  }
  switch(key,
    Data_spatial_images = if (length(ds$images) || length(ds$context_images))
      spatial(show_cells = FALSE, title = "Spatial images / contexts without cell overlays"),
    QC_Seurat_violins = vm_qc_violin_plot(obj, isTRUE(getv("qc_violin_points"))),
    QC_transcript_distribution = vm_qc_hist_plot(obj),
    QC_relationships = vm_qc_scatter_plot(obj),
    QC_spatial_metric = if (length(getv("qc_spatial_metric"))) spatial(feature = getv("qc_spatial_metric"), show_boundaries = FALSE,
      show_cells = isTRUE(getv("qc_show_cells", TRUE))),
    PCA_elbow = if ("pca" %in% names(obj@reductions)) {
      sd <- Seurat::Stdev(obj, "pca")
      ggplot2::ggplot(data.frame(PC = seq_along(sd), SD = sd), ggplot2::aes(PC, SD)) +
        ggplot2::geom_line(color = "#18a6a6") + ggplot2::geom_point() + ggplot2::theme_classic()
    },
    PCA_loadings = if ("pca" %in% names(obj@reductions)) {
      ld <- Seurat::Loadings(obj, "pca")[, 1]; gs <- names(head(sort(abs(ld), decreasing = TRUE), 25))
      ggplot2::ggplot(data.frame(gene = factor(gs, levels = rev(gs)), loading = ld[gs]), ggplot2::aes(gene, loading)) +
        ggplot2::geom_col(fill = "#18a6a6") + ggplot2::coord_flip() + ggplot2::theme_classic()
    },
    PCA_cell_embeddings = vm_pca_plot(obj, getv("pca_group_by", "sample"), getv("pca_split_by"), c(getv("pca_x", 1L), getv("pca_y", 2L))),
    UMAP_grouped_split = vm_umap_plot(obj, getv("cluster_group_by", "seurat_clusters"), split_by = getv("cluster_split_by"), show_labels = isTRUE(getv("cluster_show_labels"))),
    Spatial_grouped_cells = spatial(group_by = getv("cluster_group_by", "seurat_clusters"), split_by = getv("cluster_split_by"), show_labels = isTRUE(getv("cluster_show_labels"))),
    Spatial_explorer = if (s$spatial_ready) spatial(group_by = getv("spatial_group", "seurat_clusters"),
      feature = if (nzchar(getv("spatial_feature", ""))) getv("spatial_feature") else NULL,
      channel = getv("spatial_channel"), show_image = isTRUE(getv("show_image", TRUE)),
      image_opacity = getv("image_opacity", 1), point_size = getv("spatial_point_size", .8),
      show_cells = isTRUE(getv("spatial_show_cells", TRUE)),
      show_boundaries = isTRUE(getv("show_boundaries")), crop = unlist(v[c("crop_xmin", "crop_xmax", "crop_ymin", "crop_ymax")]),
      molecule_genes = getv("molecule_genes"), dark = isTRUE(getv("spatial_dark")), show_labels = isTRUE(getv("spatial_show_labels"))),
    Marker_volcano = vm_marker_volcano(r$markers, getv("marker_cluster")),
    Marker_heatmap = vm_cluster_marker_heatmap(obj, r$markers),
    Gene_expression_plot = if (length(r$gene_plot_genes_used)) {
      if (getv("gene_plot_type", "dot") == "volcano") vm_gene_volcano_plot(r$gene_de, r$gene_plot_genes_used) else
        vm_gene_expression_plot(obj, r$gene_plot_genes_used, getv("gene_plot_type", "dot"), getv("gene_group_by", "seurat_clusters"), isTRUE(getv("gene_violin_points")))
    },
    Condition_DE_volcano = vm_marker_volcano(r$condition_de),
    Condition_spatial_map = if (getv("condition_column", "condition") %in% names(obj[[]])) spatial(group_by = getv("condition_column", "condition")),
    Pseudobulk_replicate_PCA = vm_pseudobulk_pca_plot(r$pseudobulk),
    Annotated_UMAP = if ("vm_cell_type" %in% names(obj[[]])) vm_annotation_umap_plot(obj, split_by = getv("annotation_split_by"), show_celltype_labels = isTRUE(getv("annotation_show_celltype_labels"))),
    Annotated_spatial_map = if ("vm_cell_type" %in% names(obj[[]])) vm_annotation_spatial_plot(ds, split_by = getv("annotation_split_by"), show_labels = isTRUE(getv("annotation_show_celltype_labels"))),
    Assigned_cell_type_marker_heatmap = if (!is.null(r$annotation_markers)) vm_annotation_marker_heatmap(obj, markers = r$annotation_markers,
      genes = getv("annotation_marker_genes"), top_n = getv("annotation_markers_per_type", 5L), show_gene_names = isTRUE(getv("annotation_show_marker_names"))),
    Spatially_variable_genes = vm_moran_plot(r$moran, getv("moran_plot_style", "bar"), getv("moran_top_n", 30L), ds, getv("moran_plot_gene")),
    Spatial_niches = if (!is.null(r$niches)) spatial(group_by = "vm_niche"),
    Niche_composition = vm_niche_heatmap(r$niches),
    Neighborhood_enrichment_heatmap = vm_neighborhood_enrichment_plot(r$neighborhood),
    Trajectory_learned_graph = if (!is.null(r$trajectory_model)) vm_trajectory_graph_plot(r$trajectory_model,
      color_by = getv("trajectory_root_source"),
      label_groups = isTRUE(getv("trajectory_graph_label_groups", TRUE)),
      label_branches = isTRUE(getv("trajectory_graph_label_branches", TRUE)),
      label_roots = isTRUE(getv("trajectory_graph_label_roots", TRUE)),
      label_leaves = isTRUE(getv("trajectory_graph_label_leaves", FALSE))),
    Trajectory_selected_root = if (!is.null(r$trajectory_model) && length(getv("trajectory_root"))) vm_trajectory_root_plot(r$trajectory_model, getv("trajectory_root_source", "seurat_clusters"), getv("trajectory_root")),
    Trajectory_UMAP = if (isTRUE(r$trajectory_ordered)) vm_trajectory_pseudotime_plot(r$trajectory_model,
      group_by = getv("trajectory_root_source", "seurat_clusters"),
      label_groups = isTRUE(getv("trajectory_order_label_groups", TRUE)),
      label_branches = isTRUE(getv("trajectory_order_label_branches", TRUE)),
      label_roots = isTRUE(getv("trajectory_order_label_roots", FALSE)),
      label_leaves = isTRUE(getv("trajectory_order_label_leaves", FALSE))),
    Trajectory_group_order = if (isTRUE(r$trajectory_ordered)) vm_trajectory_group_order_plot(r$trajectory_model, getv("trajectory_root_source", "seurat_clusters")),
    Trajectory_gene_ranking = vm_trajectory_gene_ranking(r$trajectory_genes, getv("trajectory_gene_qcut", .05)),
    Trajectory_gene_features = r$trajectory_geneplots$features,
    Trajectory_gene_spatial = r$trajectory_geneplots$spatial,
    Trajectory_gene_trends = r$trajectory_geneplots$trends,
    Trajectory_spatial = if (isTRUE(r$trajectory_ordered)) spatial(feature = "vm_pseudotime"),
    Trajectory_gene_trend = if (isTRUE(r$trajectory_ordered) && length(getv("trajectory_gene"))) vm_trajectory_gene_plot(obj, r$trajectory_model, getv("trajectory_gene"), show_points = isTRUE(getv("trajectory_gene_points"))),
    Ligand_receptor_scores = do.call(vm_lr_ranked_plot, c(lrargs, list(top_n = getv("lr_top_n", 30L)))),
    Ligand_receptor_bubble = do.call(vm_lr_bubble_plot, c(lrargs, list(top_n = getv("lr_top_n", 30L)))),
    Ligand_receptor_heatmap = do.call(vm_lr_heatmap_plot, lrargs),
    Ligand_receptor_circle_network = do.call(vm_lr_circle_plot, c(lrargs, list(top_n = getv("lr_top_n", 30L)))),
    Ligand_receptor_contributions = do.call(vm_lr_contribution_plot, c(lrargs, list(top_n = getv("lr_top_n", 30L)))),
    Ligand_receptor_roles = do.call(vm_lr_extended_plot, c(lrargs, list(style = getv("lr_extended_style", "roles")))),
    Gene_network = vm_network_plot(r$network, "Gene co-expression network"),
    Doublet_scores = vm_doublet_score_plot(ds$doublets),
    Doublet_flags_UMAP = if (!is.null(ds$doublets)) vm_umap_plot(obj, "vm_doublet_class", split_by = "sample"),
    Doublet_rebuilt_UMAP = if (!is.null(ds$doublet_rebuild)) vm_umap_plot(obj,
      getv("doublet_group_by", "seurat_clusters"), split_by = getv("doublet_split_by"),
      show_labels = isTRUE(getv("doublet_show_labels", TRUE))),
    stop("No portable export factory for registered plot: ", key))
}

vm_bulk_registry <- function(snapshot, variants = TRUE) {
  registry <- vm_new_registry(); s <- snapshot; obj <- s$dataset$object
  add <- function(key, page, fun, width = 10, height = 8) {
    registry$plots[[key]] <- list(key = key, page = page, fun = fun, width = width, height = height)
  }
  for (key in names(s$plots)) local({
    k <- key; spec <- s$plots[[k]]
    add(k, spec$page, function() vm_bulk_base_plot(k, s), spec$width, spec$height)
  })
  for (key in names(s$tables)) local({
    k <- key; x <- s$tables[[k]]
    registry$tables[[k]] <- list(page = x$page, fun = function() {
      if (!is.null(x$error)) stop(x$error)
      x$data
    })
  })
  if (!isTRUE(variants) || is.null(obj)) return(registry)
  for (group in intersect(c("seurat_clusters", "vm_cell_type"), names(obj[[]])))
    for (split in c("", intersect(c("condition", "sample"), names(obj[[]]))))
      for (labels in c(FALSE, TRUE)) for (kind in c("UMAP", "Spatial")) local({
        g <- group; sp <- split; lab <- labels; type <- kind
        key <- paste(type, g, if (nzchar(sp)) paste0("split_", sp) else "unsplit",
          if (lab) "with_labels" else "without_labels", sep = "_")
        add(key, if (g == "vm_cell_type") "Cell_Annotation" else "Clustering", function() {
          if (type == "UMAP") vm_umap_plot(obj, group_by = g, split_by = sp, show_labels = lab) else
            vm_spatial_plot(s$dataset, group_by = g, split_by = sp, show_labels = lab,
              channel = s$settings$spatial_channel, show_image = TRUE, show_boundaries = FALSE)
        })
      })
  if (length(s$results$gene_plot_genes_used)) {
    for (group in intersect(unique(c(s$settings$gene_group_by, "seurat_clusters", "condition", "vm_cell_type")), names(obj[[]])))
      for (style in c("dot", "ridge", "feature", "violin")) local({
        g <- group; st <- style
        add(paste("Genes", st, g, sep = "_"), "Gene_Expression", function()
          vm_gene_expression_plot(obj, s$results$gene_plot_genes_used, st, g, isTRUE(s$settings$gene_violin_points)))
      })
    if (!is.null(s$results$gene_de)) add("Genes_volcano_computed_contrast", "Gene_Expression",
      function() vm_gene_volcano_plot(s$results$gene_de, s$results$gene_plot_genes_used))
  }
  for (field in c("enrichment", "gsea", "pathway")) {
    result <- s$results[[field]]
    if (is.null(result)) next
    prefix <- if (field == "enrichment") "enrich" else field
    styles <- c("dot", "bar", "lollipop", "enrichment_map", "cnet", "expression_box",
      if (field == "gsea") c("ridge", "running"))
    for (identity in result$identities) for (style in styles) local({
      res <- result; id <- identity; st <- style; pre <- prefix
      add(paste(field, "identity", match(id, res$identities), vm_safe_name(id), st, sep = "_"), toupper(field), function() {
        shown <- vm_enrichment_display_result(res, isTRUE(s$settings[[paste0(pre, "_show_all")]]))
        terms <- tryCatch(unname(vm_enrichment_term_choices(shown, id)), error = function(e) character())
        selected <- s$settings[[paste0(pre, "_term")]]
        term <- if (length(selected) && selected %in% terms) selected else if (length(terms)) terms[1] else NULL
        vm_bulk_functional_plot(res, obj, st, id, term,
          s$settings[[paste0(pre, "_max_terms")]] %||% 12L, isTRUE(s$settings[[paste0(pre, "_show_all")]]))
      })
    })
  }
  if (!is.null(s$results$moran)) for (style in c("bar", "lollipop", "significance", "expression", "spatial")) local({
    st <- style
    add(paste0("Spatial_variable_genes_", st), "Spatial_Statistics", function()
      vm_moran_plot(s$results$moran, st, s$settings$moran_top_n %||% 30L, s$dataset, s$settings$moran_plot_gene))
  })
  if (!is.null(s$results$lr)) for (style in c("roles", "counts", "outgoing", "incoming")) local({
    st <- style
    add(paste0("Ligand_receptor_", st), "Ligand_Receptor", function()
      vm_lr_extended_plot(s$results$lr, st, s$settings$lr_sources, s$settings$lr_targets, s$settings$lr_pathway))
  })
  registry
}

vm_bulk_worker <- function(snapshot, variants = TRUE, ..., progress = NULL) {
  if (is.function(progress)) progress(0, "Building export inventory and plot variants")
  registry <- vm_bulk_registry(snapshot, variants)
  vm_build_bulk_zip(registry, ..., progress = progress)
}
