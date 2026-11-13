#!/usr/bin/env Rscript
# Read-only diagnostic; run inside Slurm for the large supplied object.
source("global.R")
obj <- readRDS("VM-DAVis_object_20261015.rds")
cat("Class:", class(obj), "\nCells:", ncol(obj), "Genes:", nrow(obj), "\n")
cat("Assays:", names(obj@assays), "\nReductions:", names(obj@reductions), "\n")
cat("Metadata fields:", names(obj[[]]), "\n")
cat("Organism:", obj@misc$vm_species, "\n")
for (field in intersect(c("sample", "condition", "seurat_clusters", "vm_cell_type"), names(obj[[]]))) {
  cat("\n", field, "\n"); print(table(obj[[field, drop = TRUE]]))
}
cat("\nSaved normalization/clustering settings\n")
print(obj@misc$vm_normalization); print(obj@misc$vm_clustering)
cat("\nRaw panel gene examples\n"); print(head(rownames(obj[["Vizgen"]]), 20))
cat("\nDiagnostic complete; original RDS was not modified.\n")
