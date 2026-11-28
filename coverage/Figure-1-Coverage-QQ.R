# Compute QQ quantiles for the main figure and the full QQ atlas.
# Run from RStudio or use Rscript from any directory.
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "figure-output.R"), local = TRUE)
source(file.path(dirname(project_dir), "common", "model1-design.R"), local = TRUE)

# Read the four endpoint designs for each distribution and parameter pair.
read_qq <- function(data_dir, nsim) {
  cases <- which(design$pair %in% reported_pairs & design$n %in% range(sizes) & design$index %in% range(indices))
  prob <- (1:99) / 100
  blocks <- lapply(cases, function(i) {
    cell <- read_model1_cell(data_dir, i, nsim)
    a <- cell$design
    dfs <- c(a$p + a$q + 3, 1)
    do.call(rbind, lapply(1:2, function(j)
      data.frame(a[rep(1L, length(prob)), ], method = methods[j], probability = prob,
                 reference = qchisq(prob, dfs[j]),
                 empirical = sort(cell$truth[,j])[ceiling((1:99) * nsim / 100)])))
  })
  do.call(rbind, blocks)
}

# Use common axis limits and an identity line in each panel.
draw_panel <- function(pts, method) {
  stopifnot(nrow(pts) == 99, all(is.finite(pts$empirical)))
  df <- if (method == "EL") pts$p[1] + pts$q[1] + 3 else 1
  limits <- c(0, max(pts$reference, pts$empirical) * 1.02)
  plot(pts$reference, pts$empirical, type = "n", xlim = limits, ylim = limits,
       xaxs = "i", yaxs = "i", yaxt = "n", ann = FALSE)
  axis(2, las = 1)
  abline(0, 1, col = "black", lwd = 0.9)
  points(pts$reference, pts$empirical, pch = 20, cex = 0.65, col = "blue1")
  title(main = sprintf("n = %d   p = %d   q = %d", pts$n[1], pts$p[1], pts$q[1]),
        xlab = bquote(chi[.(df)]^2 ~ "quantile"), ylab = paste(method, "quantile"))
}

draw_page <- function(sheet) {
  cases <- expand.grid(index = range(indices), n = range(sizes))
  previous <- par(mfrow = c(2, 4), pty = "s", mar = c(3.5, 3.6, 2.0, 0.55),
                  oma = c(0, 0, 1.6, 0), mgp = c(2.1, 0.55, 0),
                  tcl = -0.28, family = "sans")
  on.exit(par(previous))
  par(cex = 0.91, cex.main = 1.03)
  for (method in methods[1:2]) {
    for (j in seq_len(nrow(cases))) {
      selected <- sheet$method == method & sheet$n == cases$n[j] & sheet$index == cases$index[j]
      draw_panel(sheet[selected, ], method)
    }
  }
  mtext(sprintf("%s     rho = %.1f, lambda = %.1f",
                law_label[sheet$innovation[1]], sheet$rho[1], sheet$lambda[1]),
        side = 3, outer = TRUE, line = 0.2, cex = 1.05)
}

draw_atlas <- function(qq) {
  for (law in laws) for (k in reported_pairs) {
    draw_page(qq[qq$innovation == law & qq$pair == k, ])
  }
}

save_qq_eps <- function(path, draw) {
  open_eps(path, width = 10.8, height = 6.1)
  on.exit(dev.off())
  force(draw)
}

# Defaults for RStudio and optional command-line arguments.
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
data_dir <- file.path(project_dir, "data")
output_dir <- project_dir
nsim <- 1000L
if (length(args) >= 1) data_dir <- args[1]
if (length(args) >= 2) output_dir <- args[2]
if (length(args) >= 3) nsim <- as.integer(args[3])
figure_dir <- if (length(args) >= 2) file.path(output_dir, "figures") else manuscript_figure_dir(project_dir)
save_plot <- TRUE
qq <- read_qq(data_dir, nsim)
if (save_plot) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(qq, file.path(output_dir, "model1-qq.csv"), row.names = FALSE)
  save_qq_eps(file.path(figure_dir, "model1-qq-baseline.eps"),
              draw_page(subset(qq, innovation == "normal" & pair == reported_pairs[1])))
  save_qq_eps(file.path(figure_dir, "model1-qq-all-%02d.eps"), draw_atlas(qq))
}
if (interactive()) draw_atlas(qq)
