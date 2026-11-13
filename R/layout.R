# Settings-left / results-right sections, following TetonFlow's page layout.
# Transform tags, not rendered HTML: input IDs, conditionals and dependencies
# remain intact. Explicit result boxes keep their download controls on the right.
vm_tag_classes <- function(x) {
  if (!inherits(x, "shiny.tag")) return(character())
  unlist(strsplit(paste(unlist(x$attribs[names(x$attribs) == "class"]), collapse = " "), "\\s+"))
}
vm_flat_tags <- function(x) {
  out <- list()
  for (it in x) {
    if (is.null(it)) next
    if (is.list(it) && !inherits(it, c("shiny.tag", "html_dependency")))
      out <- c(out, vm_flat_tags(it)) else out[[length(out) + 1L]] <- it
  }
  out
}
vm_tag_some <- function(x, predicate) {
  if (inherits(x, "shiny.tag")) {
    if (isTRUE(predicate(x))) return(TRUE)
    x <- x$children
  }
  if (is.list(x) && !inherits(x, "html_dependency"))
    for (it in x) if (vm_tag_some(it, predicate)) return(TRUE)
  FALSE
}
vm_layout_kind <- function(x) {
  any_class <- function(t, classes) any(vm_tag_classes(t) %in% classes)
  if (vm_tag_some(x, function(t) any_class(t, c("vm-box-figure", "vm-box-table")))) return("result")
  if (vm_tag_some(x, function(t) any_class(t, c("shiny-input-container", "action-button")) ||
    t$name %in% c("input", "select", "textarea"))) return("settings")
  if (vm_tag_some(x, function(t) any_class(t, c("shiny-html-output", "shiny-text-output",
    "shiny-plot-output", "shiny-image-output", "shiny-html-output", "datatables", "html-widget-output")))) return("result")
  "note"
}
vm_layout_width <- function(x, width = 12L, nested = FALSE) {
  if (!inherits(x, "shiny.tag")) return(x)
  for (i in which(names(x$attribs) == "class"))
    x$attribs[[i]] <- gsub("col-sm-[0-9]+", paste0("col-sm-", width), x$attribs[[i]])
  if (nested) x$children <- lapply(x$children, function(k) {
    if (inherits(k, "shiny.tag")) vm_layout_width(k, width, TRUE) else
      if (is.list(k) && !inherits(k, "html_dependency")) lapply(k, vm_layout_width, width, TRUE) else k
  })
  x
}
vm_page_layout <- function(children) {
  sections <- list(); left <- list(); right <- list()
  finish <- function() {
    if (!length(left) && !length(right)) return()
    sections[[length(sections) + 1L]] <<- if (!length(left)) tagList(right) else
      fluidRow(class = "vm-page-section",
        column(3, class = "vm-settings-col", tagList(left)),
        column(9, class = "vm-results-col", tagList(right)))
    left <<- list(); right <<- list()
  }
  for (item in vm_flat_tags(children)) {
    is_row <- "row" %in% vm_tag_classes(item)
    items <- if (is_row) vm_flat_tags(item$children) else list(item)
    kinds <- vapply(items, vm_layout_kind, character(1))
    has_settings <- any(kinds == "settings")
    # Keep headers/stage outputs above the first settings section.
    if (has_settings && length(right)) finish()
    for (i in seq_along(items)) {
      target_left <- kinds[i] == "settings" || (kinds[i] == "note" && has_settings)
      it <- vm_layout_width(items[[i]], nested = target_left)
      if (target_left) left[[length(left) + 1L]] <- it else
        right[[length(right) + 1L]] <- if (is_row) fluidRow(it) else it
    }
  }
  finish()
  sections
}
