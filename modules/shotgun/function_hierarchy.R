# Optional grouping of functions into higher levels, supplied by the user.
# Two layouts are accepted:
# 1. A header row with the feature ID first and one column per level, highest first.
# 2. Feature ID and a lineage separated by pipes. The header row is optional.
# A feature on several rows belongs to several groups.
unassigned_function <- "Unassigned"

import_function_hierarchy <- function(path, features) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(lines)) lines[1L] <- sub("^\ufeff", "", lines[1L])
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) stop("The functional hierarchy is empty.", call. = FALSE)
  fields <- lapply(strsplit(lines, "\t", fixed = TRUE), trimws)
  width <- max(lengths(fields))
  if (width < 2L) stop("The functional hierarchy needs tab-separated feature IDs and levels.", call. = FALSE)
  # strsplit() drops trailing empty fields.
  cells <- t(vapply(fields, function(x) c(x, rep("", width - length(x))), character(width)))
  ids <- sub(": .*", "", cells[, 1L])
  keys <- sub(": .*", "", features)
  piped <- width == 2L && any(grepl("|", cells[, 2L], fixed = TRUE))
  header <- !ids[1L] %in% keys && !(piped && grepl("|", cells[1L, 2L], fixed = TRUE))
  if (!piped && !header) stop("Add a header row that names each level of the functional hierarchy.", call. = FALSE)
  names <- cells[1L, -1L]
  if (header) {
    cells <- cells[-1L, , drop = FALSE]
    ids <- ids[-1L]
  }
  keep <- ids %in% keys
  if (!any(keep)) stop("No feature IDs match the functional hierarchy.", call. = FALSE)
  levels <- cells[keep, -1L, drop = FALSE]
  if (piped) {
    lineage <- lapply(strsplit(levels[, 1L], "|", fixed = TRUE), trimws)
    depth <- max(1L, lengths(lineage))
    levels <- t(vapply(lineage, function(x) c(x, rep("", depth - length(x))), character(depth)))
    if (depth == 1L) levels <- t(levels)
    names <- paste("Level", seq_len(depth))
  }
  # Level names appear in menus and download names.
  names <- gsub("[/\\\\:*?\"<>|]", "-", names)
  if (any(!nzchar(names)) || anyDuplicated(names)) {
    stop("Functional hierarchy levels need unique names.", call. = FALSE)
  }
  levels[is.na(levels)] <- ""
  # A shorter lineage stays under its last known group instead of being lost.
  for (j in seq_len(ncol(levels))[-1L]) {
    empty <- !nzchar(levels[, j]) & nzchar(levels[, j - 1L])
    parent <- sub(" \\(unspecified\\)$", "", levels[empty, j - 1L])
    levels[empty, j] <- paste(parent, "(unspecified)")
  }
  levels[!nzchar(levels)] <- unassigned_function
  # Name groups by their path when the same name occurs under different parents.
  labels <- levels
  for (j in seq_len(ncol(levels))[-1L]) {
    path <- apply(levels[, seq_len(j), drop = FALSE], 1L, paste, collapse = " > ")
    parents <- tapply(path, levels[, j], function(x) length(unique(x)))
    shared <- levels[, j] %in% names(parents)[parents > 1L] & levels[, j] != unassigned_function
    labels[shared, j] <- path[shared]
  }
  dimnames(labels) <- list(NULL, names)
  # Refer to complete row names because HUMAnN IDs carry a description.
  list(levels = names, feature = features[match(ids[keep], keys)], groups = labels)
}

# A feature in several groups is divided equally between them, so that the sample
# total and therefore every share keeps its meaning.
group_functions <- function(values, hierarchy, level) {
  if (!level %in% hierarchy$levels) stop("Functional level unavailable.", call. = FALSE)
  map <- unique(data.frame(feature = hierarchy$feature, group = unname(hierarchy$groups[, level])))
  map <- map[map$feature %in% rownames(values), , drop = FALSE]
  # Unassigned adds no information for a feature that also has a named group.
  named <- map$feature[map$group != unassigned_function]
  map <- map[map$group != unassigned_function | !map$feature %in% named, , drop = FALSE]
  missing <- setdiff(rownames(values), map$feature)
  if (length(missing)) map <- rbind(map, data.frame(feature = missing, group = unassigned_function))
  memberships <- table(map$feature)
  weights <- 1 / as.numeric(memberships[map$feature])
  list(abundance = rowsum(values[map$feature, , drop = FALSE] * weights, map$group, reorder = FALSE),
       grouping = list(level = level, features = nrow(values),
                       unassigned = sum(map$group == unassigned_function), multiple = sum(memberships > 1L)))
}

function_grouping_note <- function(grouping) {
  if (is.null(grouping)) return(NULL)
  paste0(" ", grouping$features, " features grouped by ", grouping$level, ".",
         if (grouping$multiple) paste0(" ", grouping$multiple, " with several groups were divided equally between them."),
         if (grouping$unassigned) paste0(" ", grouping$unassigned, " without a group are shown as Unassigned."))
}
