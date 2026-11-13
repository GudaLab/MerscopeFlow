# Manual screenshots

The Manual tab already includes module instructions, expected outputs, and
interpretation notes. Menu and result screenshots are deliberately pending;
no simulated analysis results are used as screenshots.

Add supplied, reviewed images to this directory using:

- `<module>_menu.png` — menu and parameter controls.
- `<module>_result.png` — result image, or a combined panel of results.

PNG, JPG, JPEG, and WebP are supported, in that priority order. Use lowercase
filenames/extensions. For example, `cluster_menu.png` and `cluster_result.jpg`.
Select a different manual module and return (or reload the app) to see newly
added files. Images scale to the panel width and open full-size when selected.
Do not place private sample identifiers, API keys, or unpublished data here:
all files under `www` are public to anyone who can access this deployment.

Module IDs:

| Menu | Module ID |
| --- | --- |
| Data & QC | `data` |
| Preprocessing | `preprocess` |
| Clustering & UMAP | `cluster` |
| Doublet Detection & Review | `doublets` |
| Spatial Images | `spatial` |
| Markers & DE | `markers` |
| Gene Plots | `geneplots` |
| Condition Comparison | `condition` |
| Cell Annotation | `annotation` |
| Spatial Statistics | `spstats` |
| Neighborhoods & Niches | `niches` |
| Trajectory | `trajectory` |
| Ligand–Receptor | `communication` |
| Gene Network | `network` |
| GO Enrichment | `enrichment` |
| GSEA | `gsea` |
| KEGG Pathways | `pathway` |
| Downloads | `downloads` |
| Run Log | `console` |
| Session Info | `session` |

Edit descriptions/captions/steps in `R/help_pages.R`. The same module catalogue
drives Home cards and Manual choices, so keep IDs aligned with sidebar tabs.
