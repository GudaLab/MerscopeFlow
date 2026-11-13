# Database-backed screening, not the CellChat inference model. All database
# access is local; missing packages never trigger installation or downloads.
VM_LR_CATEGORIES <- c("All protein interactions", "Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact")

vm_lr_catalog <- function(source = "builtin", species = "mouse",
                          category = "All protein interactions", pairs = NULL) {
  source <- match.arg(source, c("cellchatdb", "builtin", "custom"))
  species <- match.arg(species, c("human", "mouse"))
  complexes <- list()
  version <- "MerscopeFlow curated list"
  if (source == "cellchatdb") {
    if (!requireNamespace("CellChat", quietly = TRUE))
      stop("CellChatDB requires the optional CellChat package. Install CellChat using its official instructions, restart MerscopeFlow, or select Built-in curated pairs / Custom CSV. No download was attempted.", call. = FALSE)
    if (!category %in% VM_LR_CATEGORIES) stop("Choose a supported CellChatDB interaction category.")
    env <- new.env(parent = emptyenv())
    name <- paste0("CellChatDB.", species)
    utils::data(list = name, package = "CellChat", envir = env)
    db <- env[[name]]
    required <- c("interaction_name", "ligand", "receptor", "pathway_name", "annotation")
    if (is.null(db) || !all(required %in% names(db$interaction)) || is.null(db$complex))
      stop("This installed CellChatDB has an unsupported schema. Use a supported CellChat release or custom pairs.")
    raw <- db$interaction
    # Non-protein signaling may encode metabolite/enzyme proxies; this simple
    # transcript-based screen must not score these as ordinary ligand genes.
    keep <- if (category == "All protein interactions") raw$annotation %in% VM_LR_CATEGORIES[-1] else
      raw$annotation %in% category
    pairs <- data.frame(interaction = raw$interaction_name[keep], ligand = raw$ligand[keep],
      receptor = raw$receptor[keep], pathway = raw$pathway_name[keep],
      category = raw$annotation[keep], stringsAsFactors = FALSE)
    subunits <- grep("^subunit", names(db$complex), value = TRUE)
    if (!length(subunits)) stop("CellChatDB complex subunit columns are missing.")
    complexes <- setNames(lapply(seq_len(nrow(db$complex)), function(i) {
      z <- as.character(unlist(db$complex[i, subunits, drop = FALSE], use.names = FALSE))
      unique(trimws(z[!is.na(z) & nzchar(trimws(z))]))
    }), rownames(db$complex))
    version <- as.character(utils::packageVersion("CellChat"))
  } else if (source == "builtin") {
    pairs <- VM_LR_PAIRS
    category <- "Curated pairs"
  } else {
    if (is.null(pairs)) stop("Select a custom ligand–receptor CSV first.")
    version <- "User-provided CSV"
    category <- "Custom pairs"
  }
  if (!is.data.frame(pairs) || !nrow(pairs) || !all(c("ligand", "receptor") %in% names(pairs)))
    stop("The pair table must have at least one row and ligand and receptor columns.")
  for (field in c("ligand", "receptor")) {
    pairs[[field]] <- trimws(as.character(pairs[[field]]))
    if (anyNA(pairs[[field]]) || any(!nzchar(pairs[[field]]))) stop("Ligand and receptor names must not be empty.")
  }
  if (!"pathway" %in% names(pairs)) pairs$pathway <- "Custom"
  pairs$pathway <- as.character(pairs$pathway)
  pairs$pathway[is.na(pairs$pathway) | !nzchar(trimws(pairs$pathway))] <- "Unspecified"
  if (!"interaction" %in% names(pairs)) pairs$interaction <- paste(pairs$ligand, pairs$receptor, sep = "_")
  if (!"category" %in% names(pairs)) pairs$category <- category
  pairs <- unique(pairs[, c("interaction", "ligand", "receptor", "pathway", "category")])
  list(pairs = pairs, complexes = complexes, source = source, species = species,
    version = version, category = category)
}

vm_lr_score_catalog <- function(obj, group_by, catalog, k = 12L, min_cells = 10L, progress = NULL) {
  report <- function(value, label) if (is.function(progress)) progress(value, label)
  min_cells <- vm_analysis_number(min_cells, "Minimum cells per group", 1, whole = TRUE)
  k <- vm_analysis_number(k, "Spatial neighbors", 1, whole = TRUE)
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("Grouping column is not available.")
  gr <- vm_valid_groups(md[[group_by]])
  groups <- data.frame(group = levels(gr), cells = as.integer(table(gr)))
  groups$eligible <- groups$cells >= min_cells
  lev <- groups$group[groups$eligible]
  if (!length(lev)) stop("No cell groups meet the minimum cell count.")
  report(.1, "Match ligand, receptor and complex subunits to the measured panel")
  mat <- vm_get_data(vm_ensure_normalized(obj))
  pairs <- catalog$pairs
  entities <- unique(c(pairs$ligand, pairs$receptor))
  required <- setNames(lapply(entities, function(entity) {
    if (entity %in% names(catalog$complexes)) catalog$complexes[[entity]] else entity
  }), entities)
  # Species-specific CellChat symbols are exact. Case-only aliases are limited
  # to the legacy curated/custom lists; no orthology inference is performed.
  mapped <- lapply(required, function(z) if (catalog$source == "cellchatdb")
    rownames(mat)[match(z, rownames(mat))] else vm_match_panel_symbols(z, rownames(mat)))
  complete <- vapply(mapped, function(z) length(z) > 0L && !anyNA(z), logical(1))
  missing <- vapply(entities, function(entity) {
    z <- required[[entity]]
    if (!length(z)) return("<empty complex definition>")
    paste(z[is.na(mapped[[entity]])], collapse = "; ")
  }, character(1))
  audit <- pairs
  audit$ligand_genes <- vapply(pairs$ligand, function(z) paste(required[[z]], collapse = "; "), character(1))
  audit$receptor_genes <- vapply(pairs$receptor, function(z) paste(required[[z]], collapse = "; "), character(1))
  audit$missing_ligand_genes <- unname(missing[pairs$ligand])
  audit$missing_receptor_genes <- unname(missing[pairs$receptor])
  audit$panel_supported <- unname(complete[pairs$ligand] & complete[pairs$receptor])
  supported <- audit[audit$panel_supported, , drop = FALSE]
  provenance <- data.frame(database = catalog$source, database_version = catalog$version,
    organism = catalog$species, category = catalog$category, grouping = group_by,
    minimum_cells = min_cells, neighbors_requested = k, neighbors_used = NA_integer_, selected_pairs = nrow(pairs),
    supported_pairs = nrow(supported), excluded_pairs = sum(!audit$panel_supported),
    eligible_groups = length(lev), excluded_groups = sum(!groups$eligible),
    interpretation = "MerscopeFlow screening only; no CellChat probabilities, cofactor adjustment or significance test")
  finish <- function(result) {
    attr(result, "database_diagnostics") <- provenance
    attr(result, "pair_coverage") <- audit
    attr(result, "group_diagnostics") <- groups
    result
  }
  report(.25, sprintf("Panel supports %d of %d pairs; %d groups meet minimum cells", nrow(supported), nrow(pairs), length(lev)))
  if (!nrow(supported)) return(finish(data.frame(note =
    "No complete ligand–receptor pairs overlap the measured panel. Review the database coverage table and organism.")))
  used <- unique(c(supported$ligand, supported$receptor))
  measured <- unique(unlist(mapped[used], use.names = FALSE))
  mat <- mat[measured, , drop = FALSE]
  avg <- matrix(vapply(lev, function(z) Matrix::rowMeans(mat[, gr == z, drop = FALSE]),
    numeric(nrow(mat))), nrow = nrow(mat), dimnames = list(rownames(mat), lev))
  entity_avg <- setNames(lapply(used, function(z) {
    x <- avg[mapped[[z]], , drop = FALSE]
    # Geometric mean of group-mean normalized subunit expression. A zero
    # subunit makes the complex score zero. This is not computeCommunProb().
    if (nrow(x) == 1L) as.numeric(x[1, ]) else exp(colMeans(log(x)))
  }), used)
  report(.4, "Build within-sample spatial adjacency for eligible cell groups")
  idx <- vm_knn_index(cbind(md$center_x, md$center_y), k, if ("sample" %in% names(md)) md$sample else NULL)
  provenance$neighbors_used <- ncol(idx)
  alllev <- levels(gr)
  adj <- matrix(0, length(alllev), length(alllev), dimnames = list(alllev, alllev))
  for (i in seq_len(nrow(idx))) {
    a <- as.integer(gr[i]); b <- as.integer(gr[idx[i, ]])
    adj[a, ] <- adj[a, ] + tabulate(b, nbins = length(alllev))
  }
  adj <- adj / pmax(rowSums(adj), 1)
  grid <- expand.grid(source = lev, target = lev, stringsAsFactors = FALSE)
  ai <- adj[cbind(match(grid$source, alllev), match(grid$target, alllev))]
  report(.65, sprintf("Score %d panel-supported interactions", nrow(supported)))
  ans <- lapply(seq_len(nrow(supported)), function(i) {
    if (i %% 250L == 0L) report(.65 + .3 * i / nrow(supported), sprintf("Scored %d / %d interactions", i, nrow(supported)))
    pair <- supported[i, ]
    li <- entity_avg[[pair$ligand]][match(grid$source, lev)]
    re <- entity_avg[[pair$receptor]][match(grid$target, lev)]
    data.frame(grid, interaction = pair$interaction, ligand = pair$ligand, receptor = pair$receptor,
      pathway = pair$pathway, category = pair$category, ligand_mean = li,
      receptor_mean = re, spatial_adjacency = ai, score = li * re * ai)
  })
  ans <- do.call(rbind, ans)
  finish(ans[order(ans$score, decreasing = TRUE), , drop = FALSE])
}

vm_lr_screen <- function(obj, group_by = "seurat_clusters", pairs = NULL, k = 12L,
                          source = if (is.null(pairs)) "builtin" else "custom", species = "mouse",
                          category = "All protein interactions", min_cells = 10L, progress = NULL) {
  if (is.function(progress)) progress(.02, paste("Load local ligand–receptor database:", source, species))
  catalog <- vm_lr_catalog(source, species, category, pairs)
  vm_lr_score_catalog(obj, group_by, catalog, k, min_cells, progress)
}
