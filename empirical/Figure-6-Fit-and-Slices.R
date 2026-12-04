# 图 6。根据原始州面板计算拟合截面，在 Plots 中预览并导出 EPS，诊断量保存在内存中。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript 在部分 R 版本中会将 --file 路径内的空格编码为 ~+~。
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()

source(file.path(project_dir, "fit-state-panel.R"), local = TRUE)

draw_slices <- function(slices, fits) {
  previous <- par(no.readonly = TRUE)
  on.exit(par(previous))
  par(mfrow = c(1, 4), pty = "s", mar = c(2.5, 2.7, 1.5, 0.4),
      mgp = c(1.6, 0.45, 0), tcl = -0.25, cex = 0.94)
  for (s in c(1, 2, 4, 6)) {
    cell <- slices[slices$rank == s, ]
    rvals <- unique(cell$rho)
    lvals <- unique(cell$lambda)
    fit <- fits[fits$rank == s, ]
    accepted <- cell$accepted
    image(rvals, lvals, matrix(as.numeric(accepted), length(rvals)), zlim = c(0, 1),
          breaks = c(-0.5, 0.5, 1.5), col = c("white", "#82b7c5"),
          xlab = expression(rho), ylab = expression(lambda),
          main = if (s == 6) "EL" else bquote(bold(PCEL)[.(s)]))
    abline(h = 0, v = 0, col = "grey65", lty = 3)
    points(fit$rho, fit$lambda, pch = 3, cex = 1.4)
  }
}

save_slices_eps <- function(path, slices, fits) {
  grDevices::postscript(path, width = 8.5, height = 2.45, pointsize = 11,
                        paper = "special", horizontal = FALSE, onefile = FALSE,
                        pagecentre = FALSE, fonts = "sans")
  on.exit(grDevices::dev.off())
  draw_slices(slices, fits)
}

data_dir <- file.path(project_dir, "data")
panel <- fit_state_panel(data_dir)
theta <- panel$theta
rho <- unname(theta["rho"])
lambda <- unname(theta["lambda"])

fits <- fit_methods(panel)
grid <- sort(unique(c(seq(-0.9, 0.9, by = 0.04), 0)))
slices <- lapply(c(1, 2, 4, 6), function(rank) {
  estimate <- method_parameters(fits, rank, panel)
  rvals <- sort(unique(c(grid, estimate["rho"])))
  lvals <- sort(unique(c(grid, estimate["lambda"])))
  rows <- lapply(lvals, function(l) {
    spatial <- spatial_filter(panel$W, l)
    statistics <- vapply(rvals, function(r) {
      candidate <- estimate
      candidate[c("rho", "lambda")] <- c(r, l)
      test_scores(panel$score_at(candidate, spatial), rank)
    }, numeric(1))
    data.frame(rho = rvals, lambda = l, rank = rank, stat = statistics,
               accepted = statistics <= qchisq(0.95, rank))
  })
  do.call(rbind, rows)
})
slices <- do.call(rbind, slices)

# Moran's I is a separate diagnostic for the EL residuals.
raw <- panel$response - rho * panel$lagged - matrix(panel$design %*% theta[1:3], nrow(panel$W))
filtered <- (diag(nrow(panel$W)) - lambda * panel$W) %*% raw
moran <- function(u) {
  centered <- u-mean(u)
  sum(centered*(panel$W %*% centered))/sum(centered^2)
}
diagnostics <- data.frame(year = 1980:1986, raw_moran = apply(raw, 2, moran),
                          filtered_moran = apply(filtered, 2, moran))
# 单侧 Moran 置换检验：每次把完整的七年残差序列重新分配到州，邻接矩阵保持固定。
# 逐年统计量的平均值越大，越支持正向空间聚集。过滤前后共用同一批置换。
set.seed(20261129)
n_permutations <- 9999L
observed_I <- c(raw = mean(diagnostics$raw_moran), filtered = mean(diagnostics$filtered_moran))
permuted_I <- replicate(n_permutations, {
  state_order <- sample.int(nrow(raw))
  c(raw = mean(apply(raw[state_order, , drop = FALSE], 2, moran)),
    filtered = mean(apply(filtered[state_order, , drop = FALSE], 2, moran)))
})
exceedances <- rowSums(sweep(permuted_I, 1, observed_I, FUN = ">="))
moran_test <- data.frame(mean_I = observed_I,
                         p_positive = (1 + exceedances) / (1 + n_permutations))
print(moran_test)
periods <- ncol(filtered)
serial_correlation <- cor(as.vector(filtered[, -1]), as.vector(filtered[, -periods]))

# 导出和预览使用同一份已计算的截面。
figure_dir <- project_dir  # 默认保存到当前绘图脚本所在目录。
save_plot <- FALSE  # 需要导出 EPS 时改为 TRUE。
show_plot <- interactive()
if (save_plot) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  slice_eps <- file.path(figure_dir, "Fig-6-empirical-slices.eps")
  save_slices_eps(slice_eps, slices, fits)
  message("EPS 已保存到 ", normalizePath(slice_eps, mustWork = TRUE))
}
if (show_plot) draw_slices(slices, fits)
