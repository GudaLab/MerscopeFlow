vm_trajectory_test_genes <- function(model, neighbor_graph = "principal_graph", cores = 1L,
                                      seed = 1234L, progress = NULL) {
  vm_trajectory_validate_model(model, ordered = TRUE)
  neighbor_graph <- match.arg(neighbor_graph, c("principal_graph", "knn"))
  cores <- vm_analysis_number(cores, "Gene-testing cores", 1, 64, whole = TRUE)
  allocation <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  if (!is.finite(allocation) || allocation < 1L) allocation <- 1L
  used <- if (.Platform$OS.type == "windows") 1L else min(cores, allocation)
  vm_trajectory_report(progress, .05, paste("Prepare Monocle3 graph_test on", neighbor_graph, "using", used, "core(s)"))
  cds <- monocle3::estimate_size_factors(model$cds)
  set.seed(seed)
  vm_trajectory_report(progress, .2, "> monocle3::graph_test(cds, neighbor_graph, cores)")
  table <- as.data.frame(monocle3::graph_test(cds, neighbor_graph = neighbor_graph,
    cores = used, verbose = TRUE), stringsAsFactors = FALSE)
  table$gene <- rownames(table)
  if (!"gene_short_name" %in% names(table)) table$gene_short_name <- table$gene
  if (!all(c("status", "q_value") %in% names(table))) stop("Monocle3 returned an unsupported graph_test result.")
  table <- table[order(table$q_value, na.last = TRUE), , drop = FALSE]
  vm_trajectory_report(progress, 1, paste("Tested", nrow(table), "genes; inspect q-values and status"))
  structure(list(table = table, parameters = list(neighbor_graph = neighbor_graph,
    cores_requested = cores, cores_used = used, seed = seed,
    Monocle3_version = as.character(utils::packageVersion("monocle3")))), class = "vm_trajectory_gene_result")
}

vm_trajectory_gene_table <- function(result, cutoff = .05) {
  if (is.null(result)) return(NULL)
  cutoff <- vm_analysis_number(cutoff, "Gene q-value cutoff", 0, 1)
  z <- result$table
  z$significant <- z$status == "OK" & is.finite(z$q_value) & z$q_value <= cutoff
  z
}

vm_trajectory_gene_ranking <- function(result, cutoff = .05, top_n = 20L) {
  z <- vm_trajectory_gene_table(result, cutoff)
  if (is.null(z)) return(NULL)
  z <- head(z[z$status == "OK" & is.finite(z$q_value), , drop = FALSE], top_n)
  if (!nrow(z)) return(vm_empty_result_plot("Trajectory genes", "No genes have a valid graph_test result. Inspect the status table."))
  z$gene <- factor(z$gene, levels = rev(z$gene))
  ggplot2::ggplot(z, ggplot2::aes(gene, -log10(pmax(q_value, .Machine$double.xmin)), fill = significant)) +
    ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::theme_classic() +
    ggplot2::scale_fill_manual(values = c("FALSE" = "#b7c8ce", "TRUE" = "#168b91")) +
    ggplot2::labs(title = "Genes associated with the trajectory graph", x = NULL, y = "-log10 q-value")
}

vm_trajectory_group_order_plot <- function(model, group_by = "seurat_clusters") {
  vm_trajectory_validate_model(model, ordered = TRUE)
  md <- as.data.frame(SummarizedExperiment::colData(model$cds))
  if (!group_by %in% names(md)) stop("The chosen identity is absent from the learned model. Learn the trajectory again.")
  time <- as.numeric(monocle3::pseudotime(model$cds))
  z <- data.frame(identity = as.character(md[[group_by]]), pseudotime = time)
  z <- z[is.finite(z$pseudotime), , drop = FALSE]
  if (!nrow(z)) return(vm_empty_result_plot("Pseudotime by identity", "No rooted cells have finite pseudotime."))
  natural <- vm_natural_levels(z$identity)
  median_order <- names(sort(tapply(z$pseudotime, z$identity, stats::median)))
  make <- function(order, title) {
    z$identity <- factor(z$identity, levels = order)
    ggplot2::ggplot(z, ggplot2::aes(pseudotime, identity, fill = identity)) +
      ggplot2::geom_boxplot(outlier.shape = NA, show.legend = FALSE) + ggplot2::theme_classic() +
      ggplot2::labs(title = title, x = "Monocle3 pseudotime", y = "Cell identity")
  }
  patchwork::wrap_plots(make(natural, "Cluster / cell-type order"), make(median_order, "Median pseudotime order"), ncol = 2)
}

vm_trajectory_selected_genes <- function(obj, result, mode = "5", genes = NULL, cutoff = .05) {
  if (identical(mode, "manual")) return(vm_validate_genes(obj, genes))
  number <- suppressWarnings(as.integer(mode))
  if (length(number) != 1L || is.na(number) || number < 1L || number > 10L) stop("Choose 1–10 top genes or List of gene names.")
  table <- vm_trajectory_gene_table(result, cutoff)
  if (is.null(table)) stop("Run Find genes first, or select List of gene names.")
  genes <- head(table$gene[table$significant %in% TRUE], number)
  if (!length(genes)) stop("No tested genes pass the q-value cutoff. Review the table or select your own genes.")
  vm_validate_genes(obj, genes)
}

vm_trajectory_geneplots <- function(ds, model, genes, show_points = TRUE, progress = NULL) {
  vm_trajectory_validate_model(model, ordered = TRUE)
  genes <- vm_validate_genes(ds$object, genes)
  if (length(genes) > 12L) stop("Select up to 12 genes for one figure set.")
  vm_trajectory_report(progress, .1, "Build selected-gene UMAP feature plots")
  features <- Seurat::FeaturePlot(vm_ensure_normalized(ds$object), features = genes,
    order = TRUE, ncol = min(3L, length(genes))) & ggplot2::theme_classic(base_size = 11)
  vm_trajectory_report(progress, .4, "Build selected-gene spatial image plots")
  spatial <- patchwork::wrap_plots(lapply(genes, function(gene)
    vm_spatial_plot(ds, feature = gene, show_image = TRUE, show_boundaries = FALSE)), ncol = min(2L, length(genes)))
  vm_trajectory_report(progress, .7, "Build gene-expression trends along pseudotime")
  trends <- patchwork::wrap_plots(lapply(genes, function(gene)
    vm_trajectory_gene_plot(ds$object, model, gene, show_points = show_points)), ncol = min(2L, length(genes)))
  vm_trajectory_report(progress, 1, "Selected gene figures ready")
  list(genes = genes, features = features, spatial = spatial, trends = trends)
}
