# 碎石图。在各自的 PCEL 拟合值处计算六个得分主成分的贡献率。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(project_dir, "fit-state-panel.R"), local = TRUE)

score_spectrum <- function(panel, fits, rank) {
  estimate <- method_parameters(fits, rank, panel)
  omega <- panel$score_at(estimate)
  # 与检验使用相同的原始得分，不减列均值。分母包含六个特征值。
  second_moment <- crossprod(omega) / nrow(omega)
  values <- eigen(second_moment, symmetric = TRUE, only.values = TRUE)$values
  share <- 100 * values / sum(values)
  data.frame(rank = rank, component = seq_along(values), eigenvalue = values,
             share = share, cumulative = cumsum(share))
}

draw_scree <- function(spectrum) {
  previous <- par(no.readonly = TRUE)
  on.exit(par(previous))
  par(mfrow = c(1, 3), mar = c(3.2, 3.4, 2.2, 0.7), oma = c(1.8, 0, 0, 0),
      mgp = c(1.9, 0.55, 0), tcl = -0.3)
  for (s in unique(spectrum$rank)) {
    z <- spectrum[spectrum$rank == s, ]
    plot(z$component, z$share, type = "n", ylim = c(0, 105), axes = FALSE,
         main = bquote(bold(PCEL)[.(s)]), xlab = "Principal component", ylab = "Share (%)")
    axis(1, at = z$component)
    axis(2, at = seq(0, 100, 25), las = 1)
    box()
    abline(h = 75, col = "grey55", lty = 3)
    lines(z$component, z$share, type = "o", pch = 1, lwd = 1.5)
    lines(z$component, z$cumulative, type = "o", lty = 2, pch = 1,
          col = "#176686", lwd = 1.5)
    retained <- z[z$component == s, ]
    points(s, retained$cumulative, pch = 19, cex = 1.4, col = "#176686")
    text(s, retained$cumulative, sprintf("%.1f%%", retained$cumulative),
         pos = if (s == 1) 4 else if (s == 2) 3 else 1, offset = 0.55, cex = 0.85, col = "#105069")
    if (s == unique(spectrum$rank)[ceiling(length(unique(spectrum$rank)) / 2)]) {
      legend("bottom", inset = c(0, -0.26), xpd = NA, horiz = TRUE, bty = "n",
             legend = c("Individual share", "Cumulative share", "75% reference"),
             col = c("black", "#176686", "grey55"), lty = c(1, 2, 3),
             pch = c(1, 1, NA), lwd = c(1.5, 1.5, 1), cex = 0.85)
    }
  }
}

save_scree_eps <- function(path, spectrum) {
  grDevices::postscript(path, width = 8.4, height = 3.05, pointsize = 10,
                        paper = "special", horizontal = FALSE, onefile = FALSE)
  on.exit(grDevices::dev.off())
  draw_scree(spectrum)
}

# 参数与执行。Source 时在 Plots 中显示，打开保存开关可在脚本目录导出 EPS。
ranks <- c(1, 2, 4)
save_plot <- FALSE
panel <- fit_state_panel(file.path(project_dir, "data"))
fits <- fit_methods(panel)
spectrum <- do.call(rbind, lapply(ranks, function(s) score_spectrum(panel, fits, s)))
print(spectrum[c("rank", "component", "share", "cumulative")], digits = 4, row.names = FALSE)
if (save_plot) save_scree_eps(file.path(project_dir, "score-scree.eps"), spectrum)
if (interactive()) draw_scree(spectrum)
