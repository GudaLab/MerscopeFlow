#!/usr/bin/env Rscript
# Optional online setup only; application analyses read locally installed data.
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)
cran <- c("remotes", "BiocManager", "ggplotify", "ggalluvial", "NMF", "circlize")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
bioc <- c("ComplexHeatmap", "BiocNeighbors")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
if (!requireNamespace("CellChat", quietly = TRUE))
  remotes::install_github("jinworks/CellChat", upgrade = "never", build_vignettes = FALSE)
stopifnot(requireNamespace("CellChat", quietly = TRUE), requireNamespace("ggplotify", quietly = TRUE))
message("Local CellChatDB Human/Mouse and CellChat ", as.character(utils::packageVersion("CellChat")), " are available.")
