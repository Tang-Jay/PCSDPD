# Refresh only the marked table bodies, preserving captions and surrounding prose.
write_table_rows <- function(blocks, manuscript_dir, export = FALSE) {
  if (export) {
    folder <- file.path(manuscript_dir, "tables")
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    for (id in names(blocks)) writeLines(blocks[[id]], file.path(folder, paste0(id, ".tex")))
    return(invisible(NULL))
  }

  path <- file.path(manuscript_dir, "PCSDPD.tex")
  if (!file.exists(path)) stop("Missing manuscript: ", path)
  lock <- paste0(path, ".tables-lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Another table update may be active: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  original <- readLines(path, encoding = "UTF-8", warn = FALSE)
  updated <- original
  for (id in names(blocks)) {
    first <- which(updated == paste("% BEGIN TABLE DATA", id))
    last <- which(updated == paste("% END TABLE DATA", id))
    if (length(first) != 1 || length(last) != 1 || first >= last) stop("Invalid table markers: ", id)
    updated <- c(head(updated, first), blocks[[id]], updated[last:length(updated)])
  }
  if (!identical(original, updated)) {
    tmp <- tempfile(tmpdir = manuscript_dir)
    on.exit(unlink(tmp), add = TRUE)
    writeLines(enc2utf8(updated), tmp, useBytes = TRUE)
    if (!file.rename(tmp, path)) stop("Could not update ", path)
  }
  invisible(NULL)
}
