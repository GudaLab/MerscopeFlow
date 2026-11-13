#!/usr/bin/env Rscript
# Run with filesystem approval from the MerscopeFlow workspace after staged tests.
target <- "/storage1/jsankarasubramani/subu/XeniumFlow"
followup <- "--followup" %in% commandArgs(trailingOnly = TRUE)
helpers <- "--helpers" %in% commandArgs(trailingOnly = TRUE)
ui_only <- "--ui" %in% commandArgs(trailingOnly = TRUE)
manifest <- read.csv(if (ui_only) "rollout/XS-DAVis_ui_manifest.csv" else if (helpers) "rollout/XS-DAVis_helpers_manifest.csv" else if (followup) "rollout/XS-DAVis_followup_manifest.csv" else "rollout/XS-DAVis_manifest.csv", stringsAsFactors = FALSE)
stopifnot(nrow(manifest) == if (ui_only) 1L else if (followup || helpers) 2L else 10L, all(startsWith(manifest$path, paste0(target, "/"))))
existing <- manifest$md5 != "NEW"
if (any(!file.exists(manifest$path[existing]))) stop("An original source file is missing; stop and regenerate the update.")
actual <- unname(tools::md5sum(manifest$path[existing]))
if (!identical(actual, manifest$md5[existing])) stop("XeniumFlow changed since preparation; stop and regenerate the update to preserve newer edits.")
if (any(file.exists(manifest$path[!existing]))) stop("A new-file destination already exists; stop and inspect it before applying.")
patch <- normalizePath(if (ui_only) "rollout/XS-DAVis_cellchat_ui.patch" else if (helpers) "rollout/XS-DAVis_cellchat_helpers.patch" else if (followup) "rollout/XS-DAVis_cellchat_followup.patch" else "rollout/XS-DAVis_cellchat.patch", mustWork = TRUE)
utility <- Sys.which("apply_patch")
if (!nzchar(utility)) stop("Run this prepared update in the Codex environment with apply_patch available.")
status <- system2(utility, stdin = patch)
if (!identical(as.integer(status), 0L)) stop("The patch utility did not apply the prepared update.")
message("Applied the reviewed CellChat page update to ", target, "; restart this project copy to load it.")
