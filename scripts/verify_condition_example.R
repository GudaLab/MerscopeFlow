#!/usr/bin/env Rscript

source("global.R")

message("Loading the complete control/treatment example")
ds <- vm_load_condition_example()
md <- ds$object[[]]
expected <- c(Brain_control = 150779L, Brain_4T1Br4_Day17 = 161235L)
observed <- table(as.character(md$sample))

stopifnot(
  ncol(ds$object) == sum(expected),
  nrow(ds$object) == 550L,
  identical(as.integer(observed[names(expected)]), unname(expected)),
  all(c("sample", "condition", "accession", "vm_sample_group") %in% names(md)),
  setequal(unique(as.character(md$condition)), c("Control", "Treatment")),
  nrow(ds$example_sampling) == 2L,
  all(ds$example_sampling$included_cells ==
      ds$example_sampling$source_metadata_cells),
  sum(ds$example_sampling$included_cells) == sum(expected),
  all(c("Brain_control", "Brain_4T1Br4_Day17") %in%
      unique(ds$context_images[[1L]]$data$sample)),
  grepl("Complete public cell matrices", ds$example_note, ignore.case = TRUE)
)

message("Verified complete example: ", format(ncol(ds$object), big.mark = ","),
        " cells x ", format(nrow(ds$object), big.mark = ","), " genes")
