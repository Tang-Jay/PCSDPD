# Plot rejection rates for spatial and temporal offsets (Tables 4 and 5).
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "figure-output.R"), local = TRUE)

read_rates <- function(direction, offsets, styles) {
  rates <- read.csv(file.path(project_dir, paste0("model1-rejection-", direction, ".csv")))
  observed <- as.matrix(rates[styles$method])
  stopifnot(all(is.finite(observed)), all(observed >= 0 & observed <= 1),
            all(rates$shifted == direction), all(rates$n == 49 & rates$innovation == "normal"),
            all(rates$p == rates$q), setequal(rates$p, c(1, 7)),
            all((rates$rho == 0.2 & rates$lambda == -0.1) |
                  (rates$rho == -0.8 & rates$lambda == -0.7)))
  counts <- table(rates$rho, rates$p, factor(rates$offset, levels = offsets))
  stopifnot(nrow(rates) == 4 * length(offsets), all(counts == 1))
  rates[order(rates$p, -rates$rho, rates$offset), ]
}

draw_rejection <- function(rates, direction, offsets, styles) {
  line_lwd <- 2.2
  point_lwd <- 2.0
  settings <- unique(rates[c("rho", "lambda", "p")])
  old <- par(mfrow = c(1, 4), pty = "s", mar = c(3.5, 3.6, 2.0, 0.55),
             oma = c(1.7, 0, 1.6, 0), mgp = c(2.1, 0.55, 0), tcl = -0.28, family = "sans")
  on.exit(par(old))
  par(cex = 0.91, cex.main = 1.03)
  xlab <- if (direction == "lambda") expression(delta == lambda - lambda[0]) else
    expression(delta == rho - rho[0])
  for (j in seq_len(nrow(settings))) {
    a <- settings[j, ]
    panel <- rates[rates$rho == a$rho & rates$lambda == a$lambda & rates$p == a$p, ]
    plot(range(offsets), c(0, 100), type = "n", xlim = c(-0.016, max(offsets) + 0.016),
         ylim = c(0, 105), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
    axis(1, at = seq(0, max(offsets), by = 0.1))
    axis(2, at = seq(0, 100, 20), las = 1)
    box(lwd = 2.0)
    for (k in seq_len(nrow(styles))) {
      lines(panel$offset, 100 * panel[[styles$method[k]]], col = styles$color[k],
            lty = styles$lty[k], lwd = line_lwd)
    }
    # Overlay coincident markers from largest to smallest.
    for (k in seq_len(nrow(styles))) {
      points(panel$offset, 100 * panel[[styles$method[k]]], col = styles$color[k],
             pch = styles$pch[k], cex = styles$cex[k], lwd = point_lwd)
    }
    title(main = sprintf("n = %d   p = %d   q = %d", panel$n[1], a$p, panel$q[1]),
          xlab = xlab, ylab = "Rejection rate (%)")
    mtext(bquote(group("(",list(rho[0],lambda[0]),")") ==
                   group("(",list(.(a$rho),.(a$lambda)),")")), 3, line = 2.15, cex = 0.82)
  }
  par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4), oma = rep(0, 4), pty = "m")
  plot.new()
  legend("bottom", legend = expression(EL, PCEL[1], PCEL[2]), horiz = TRUE, bty = "n",
         col = styles$color, pch = styles$pch, pt.cex = styles$cex, pt.lwd = point_lwd,
         lty = styles$lty, lwd = line_lwd)
}

save_rejection <- function(path, rates, direction, offsets, styles) {
  open_eps(path, width = 10.8, height = 3.6)
  on.exit(dev.off())
  draw_rejection(rates, direction, offsets, styles)
}

offsets <- c(0, 0.05, 0.10, 0.20, 0.30, 0.40)
styles <- data.frame(method = c("EL", "PCEL1", "PCEL2"), color = c("black", "blue1", "#D55E00"),
                     lty = c("dotted", "dashed", "dashed"), pch = c(0, 2, 20), cex = c(1.45, 1.08, 0.9))
figure_dir <- manuscript_figure_dir(project_dir)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
for (direction in c("lambda", "rho")) {
  rates <- read_rates(direction, offsets, styles)
  path <- file.path(figure_dir, paste0("model1-rejection-", direction, ".eps"))
  save_rejection(path, rates, direction, offsets, styles)
  if (interactive()) draw_rejection(rates, direction, offsets, styles)
}
