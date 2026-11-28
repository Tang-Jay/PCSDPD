# Resolve the manuscript location for both the bundled and sibling layouts.
manuscript_figure_dir <- function(project_dir) {
  parent <- dirname(dirname(project_dir))
  if (file.exists(file.path(parent, "PCSDPD.tex"))) {
    return(file.path(parent, "figures"))
  }
  file.path(parent, "手稿", "figures")
}

open_eps <- function(path, width, height, pointsize = 12) {
  grDevices::postscript(path, width = width, height = height, pointsize = pointsize,
                        paper = "special", horizontal = FALSE, onefile = FALSE,
                        pagecentre = FALSE, fonts = "sans")
}
