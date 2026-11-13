# Bundled offline enrichment gene sets

These read-only RDS files let MerscopeFlow run Hallmark GSEA and KEGG analysis
without downloading gene sets during a Shiny session. They were generated on
2026-10-07 with `msigdbr` 26.1.1 from MSigDB 2026.1.Hs by
`scripts/cache_enrichment_gene_sets.R`.

| File | Species requested | Collection | Mappings | Terms | Bytes | SHA-256 |
|---|---|---:|---:|---:|---:|---|
| `msigdb_human_hallmark.rds` | Homo sapiens | H | 7,322 | 50 | 27,836 | `6aab423813bb7932c6adeb7a4b995b0c9bd370ab9214d7bb55675735d7ecd104` |
| `msigdb_human_kegg.rds` | Homo sapiens | CP:KEGG_LEGACY | 12,801 | 186 | 36,822 | `71d5b728e4eef262ecb947898a16936b84abc3c56cf1f81b47cf77574442944a` |
| `msigdb_mouse_hallmark.rds` | Mus musculus | H | 7,348 | 50 | 28,579 | `a804224c6a0fc8898583ba368d93ae5f40e06b7eeca958764853e7e83d4e70bf` |
| `msigdb_mouse_kegg.rds` | Mus musculus | CP:KEGG_LEGACY | 12,349 | 186 | 36,780 | `91ec8b7511abdbba8cf15c701129b65f850aae110f9babbce8bc3118b60d45a1` |

Mouse symbols are the ortholog mapping supplied by `msigdbr`; each RDS payload
records `source_species = "Homo sapiens"`, `requested_species = "Mus musculus"`,
and `ortholog_mapping = TRUE`. Runtime cache resolution prefers an explicit
directory or `VM_DAVIS_CACHE_DIR`, then the platform user cache, and finally
this bundled directory. The selected path and tier are retained in analysis
provenance as `path` and `resolved_from`.

Do not edit these files by hand. Run the cache script to create refreshed files
in the user or configured cache; application updates should replace all four
bundled files and this manifest together.
