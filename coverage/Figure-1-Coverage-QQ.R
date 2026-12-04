# 图 1　覆盖率实验的 Q–Q 图。打开对应的 RStudio 项目，在末尾设置参数后点击 Source。

# ============================================================================
# 读取逐次模拟统计量
# ============================================================================

read_model1_cell <- function(data_dir, i, nsim, a, methods) {
  path <- file.path(data_dir, sprintf("cell-%03d.csv", i))
  if (!file.exists(path)) stop("Missing simulation data: ", path)
  stat_names <- methods
  rows <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                   colClasses = setNames(rep("numeric", length(stat_names)), stat_names))
  stopifnot(all(c(names(a), "replication", stat_names) %in% names(rows)),
            !anyDuplicated(names(rows)), nrow(rows) == nsim,
            identical(rows$replication, seq_len(nsim)))
  for (key in names(a)) stopifnot(all(rows[[key]] == a[[key]]))
  stats <- as.matrix(rows[stat_names])
  stopifnot(!anyNA(stats), !any(stats == -Inf))
  list(design = a, truth = stats)
}

read_qq <- function(data_dir, nsim, design, reported_pairs, methods) {
  cases <- which(design$pair %in% reported_pairs & design$n %in% range(design$n) & design$index %in% range(design$index))
  prob <- (1:99) / 100
  blocks <- lapply(cases, function(i) {
    cell <- read_model1_cell(data_dir, i, nsim, design[i, ], methods)
    a <- cell$design
    dfs <- c(a$p + a$q + 3, 1)
    do.call(rbind, lapply(1:2, function(j)
      data.frame(a[rep(1L, length(prob)), ], method = methods[j], probability = prob,
                 reference = qchisq(prob, dfs[j]),
                 empirical = sort(cell$truth[,j])[ceiling((1:99) * nsim / 100)])))
  })
  do.call(rbind, blocks)
}

# ============================================================================
# 绘制并导出 Q–Q 图
# ============================================================================

open_eps <- function(path, width, height, pointsize = 12) {
  grDevices::postscript(path, width = width, height = height, pointsize = pointsize,
                        paper = "special", horizontal = FALSE, onefile = FALSE,
                        pagecentre = FALSE, fonts = "sans")
}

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
        xlab = bquote(chi[.(df)]^2 ~ "quantile"), ylab = if (method == "EL") "EL quantile" else expression(PCEL[1] ~ quantile))
}

draw_page <- function(sheet) {
  cases <- expand.grid(index = range(sheet$index), n = range(sheet$n))
  previous <- par(mfrow = c(2, 4), pty = "s", mar = c(3.5, 3.6, 2.0, 0.55),
                  oma = c(0, 0, 0, 0), mgp = c(2.1, 0.55, 0),
                  tcl = -0.28, family = "sans")
  on.exit(par(previous))
  par(cex = 0.91, cex.main = 1.03)
  for (method in unique(sheet$method)) {
    for (j in seq_len(nrow(cases))) {
      selected <- sheet$method == method & sheet$n == cases$n[j] & sheet$index == cases$index[j]
      draw_panel(sheet[selected, ], method)
    }
  }
}

save_qq_eps <- function(path, width, height, sheet) {
  open_eps(path, width, height)
  on.exit(dev.off())
  draw_page(sheet)
}

# ============================================================================
# 绘制正文图与完整图集
# ============================================================================

plot_coverage_qq <- function(qq, laws, reported_pairs, output_dir, figure_dir,
                             save_plot, show_plot, plot_width, plot_height) {
  sheets <- list()
  for (law in unique(laws)) {
    for (pair in unique(reported_pairs)) {
      sheet <- qq[qq$innovation == law & qq$pair == pair, ]
      params <- unique(sheet[c("rho", "lambda")])
      stopifnot(nrow(params) == 1L)
      filename <- sprintf("Fig-1-%s-rho%s-lambda%s.eps", law, params$rho, params$lambda)
      sheets[[filename]] <- sheet
    }
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(qq, file.path(output_dir, "model1-qq.csv"), row.names = FALSE)
  if (save_plot) {
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    for (filename in names(sheets)) {
      path <- file.path(figure_dir, filename)
      save_qq_eps(path, plot_width, plot_height, sheets[[filename]])
      message("EPS 已保存到 ", normalizePath(path))
    }
  }

  # 全部 EPS 设备关闭后，再在同一预览设备连续绘制六页。
  if (show_plot) {
    for (sheet in sheets) draw_page(sheet)
  }
}

# ============================================================================
# 参数与执行：修改以下设置后点击 Source
# ============================================================================

project_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  script <- if (length(files)) tail(files, 1)[[1]] else
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  if (length(script)) dirname(normalizePath(script)) else getwd()
})

data_dir <- file.path(project_dir, "data")
output_dir <- project_dir
nsim <- 1000L

# 与生成脚本使用相同的完整网格，按原配置编号读取 CSV。
sizes <- c(49L, 100L, 169L, 256L, 400L)
indices <- c(0, 0.25, 0.50)
laws <- c("normal", "t5", "chisq4")
parameters <- data.frame(rho    = c(-0.8, -0.2, 0.2, 0.8, -0.8,  0.2),
                         lambda = c(-0.7, -0.1, 0.1, 0.7,  0.7, -0.1))
reported_pairs <- c(6L, 1L)  # (0.2, -0.1) 与 (-0.8, -0.7)

design <- expand.grid(n = sizes, index = indices, pair = seq_len(nrow(parameters)),
                      innovation = laws, stringsAsFactors = FALSE)
design$p <- design$q <- as.integer(floor(design$n^design$index))
design <- cbind(design, parameters[design$pair, ])

methods <- c("EL", paste0("PCEL", 1:4))
save_plot <- FALSE  # 需要导出 EPS 时改为 TRUE。
show_plot <- interactive()
plot_width <- 10.8  # EPS 宽、高均以英寸计。
plot_height <- 6.1

# Rscript 依次接受输入目录、输出目录和每组重复次数。
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) data_dir <- args[1]
if (length(args) >= 2) output_dir <- args[2]
if (length(args) >= 3) nsim <- as.integer(args[3])
figure_dir <- if (length(args) >= 2) file.path(output_dir, "figures") else project_dir

qq <- read_qq(data_dir, nsim, design, reported_pairs, methods)
plot_coverage_qq(qq, laws, reported_pairs, output_dir, figure_dir,
                 save_plot, show_plot, plot_width, plot_height)
