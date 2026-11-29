# 图 6。根据原始州面板计算拟合截面，在 Plots 中预览并导出 EPS，诊断量保存在内存中。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript 在部分 R 版本中会将 --file 路径内的空格编码为 ~+~。
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()

source(file.path(project_dir, "fit-state-panel.R"), local = TRUE)

draw_slices <- function(slices, rvals, lvals, ranks, rho, lambda) {
  previous <- par(no.readonly = TRUE)
  on.exit(par(previous))
  par(mfrow = c(1, 4), pty = "s", mar = c(2.5, 2.7, 1.5, 0.4),
      mgp = c(1.6, 0.45, 0), tcl = -0.25, cex = 0.94)
  for (s in ranks) {
    accepted <- slices$accepted[slices$rank == s]
    image(rvals, lvals, matrix(as.numeric(accepted), length(rvals)), zlim = c(0, 1),
          breaks = c(-0.5, 0.5, 1.5), col = c("white", "#82b7c5"),
          xlab = expression(rho), ylab = expression(lambda),
          main = if (s == 6) "Full EL" else paste("Rank", s))
    abline(h = 0, v = 0, col = "grey65", lty = 3)
    points(rho, lambda, pch = 3, cex = 1.4)
  }
}

save_slices_eps <- function(path, slices, rvals, lvals, ranks, rho, lambda) {
  grDevices::postscript(path, width = 8.5, height = 2.45, pointsize = 11,
                        paper = "special", horizontal = FALSE, onefile = FALSE,
                        pagecentre = FALSE, fonts = "sans")
  on.exit(grDevices::dev.off())
  draw_slices(slices, rvals, lvals, ranks, rho, lambda)
}

data_dir <- file.path(project_dir, "data")
panel <- fit_state_panel(data_dir)
theta <- panel$theta
rho <- unname(theta["rho"])
lambda <- unname(theta["lambda"])

omega0 <- panel$score_at(theta)
stopifnot(max(abs(colMeans(omega0))) < 1e-4)
axes <- eigen(crossprod(omega0) / nrow(omega0), symmetric = TRUE)
loadings <- t(axes$vectors)
colnames(loadings) <- c("private", "employment", "constant", "variance", "time", "space")
spectrum <- data.frame(component = seq_along(theta), eigenvalue = axes$values,
                       share = axes$values / sum(axes$values), loadings)

ranks <- c(1,2,4,6)
# Two-dimensional slices at the unrestricted QML values of the four nuisance coordinates.
rvals <- sort(unique(c(seq(-.9,.9,by=.04),rho,0)))
lvals <- sort(unique(c(seq(-.9,.9,by=.04),lambda,0)))
slices <- lapply(lvals,function(l) {
  spatial <- spatial_filter(panel$W,l)
  do.call(rbind,lapply(rvals,function(r) {
    candidate <- theta
    candidate[c("rho", "lambda")] <- c(r, l)
    omega <- panel$score_at(candidate, spatial)
    val <- test_scores(omega,ranks)
    data.frame(rho=r,lambda=l,rank=ranks,stat=val,accepted=val<=qchisq(.95,ranks))
  }))
})
slices <- do.call(rbind,slices)

raw <- panel$response - rho * panel$lagged - matrix(panel$design %*% theta[1:3], nrow(panel$W))
filtered <- (diag(nrow(panel$W)) - lambda * panel$W) %*% raw
moran <- function(u) {
  centered <- u-mean(u)
  sum(centered*(panel$W %*% centered))/sum(centered^2)
}
diagnostics <- data.frame(year = 1980:1986, raw_moran = apply(raw, 2, moran),
                          filtered_moran = apply(filtered, 2, moran))
periods <- ncol(filtered)
serial_correlation <- cor(as.vector(filtered[, -1]), as.vector(filtered[, -periods]))

# 导出和预览使用同一份已计算的截面。
figure_dir <- project_dir  # 默认保存到当前绘图脚本所在目录。
save_plot <- FALSE  # 需要导出 EPS 时改为 TRUE。
show_plot <- interactive()
if (save_plot) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  slice_eps <- file.path(figure_dir, "Fig-6-empirical-slices.eps")
  save_slices_eps(slice_eps, slices, rvals, lvals, ranks, rho, lambda)
  message("EPS 已保存到 ", normalizePath(slice_eps, mustWork = TRUE))
}
if (show_plot) draw_slices(slices, rvals, lvals, ranks, rho, lambda)
