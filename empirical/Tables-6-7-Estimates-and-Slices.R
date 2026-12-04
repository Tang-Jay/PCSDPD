# 表 6–7。打开实证工程后点击 Source，直接从原始数据计算并在 Console 展示。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript 在部分 R 版本中会将 --file 路径内的空格编码为 ~+~。
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()

source(file.path(project_dir, "fit-state-panel.R"), local = TRUE)

slice_table <- function(panel, fits) {
  ranks <- c(1, 2, 4, 6)
  values <- vapply(ranks, function(rank) {
    theta <- method_parameters(fits, rank, panel)
    candidates <- rbind(c(theta["rho"], 0), c(0, theta["lambda"]), c(0, 0))
    ratios <- apply(candidates, 1, function(pair) {
      candidate <- theta
      candidate[c("rho", "lambda")] <- pair
      test_scores(panel$score_at(candidate), rank)
    })
    c(ratios, qchisq(0.95, rank))
  }, numeric(4))
  colnames(values) <- fits$method[match(ranks, fits$rank)]
  data.frame(candidate = c("(rho_hat, 0)", "(0, lambda_hat)", "(0, 0)", "95% threshold"),
             values, check.names = FALSE)
}

# 参数与执行。格式化只作用于打印副本，保留数值对象可供核查。
panel <- fit_state_panel(file.path(project_dir, "data"))
fits <- fit_methods(panel)
table6 <- fits[c("method", "constant", "private", "employment", "rho", "lambda", "variance")]
table7 <- slice_table(panel, fits)
cat("\nTable 6. Parameter estimates\n")
display <- table6
display[-1] <- lapply(table6[-1], sprintf, fmt = "%.4f")
print(display, row.names = FALSE, right = TRUE)
cat("\nTable 7. Empirical log likelihood ratios\n")
display <- table7
display[-1] <- lapply(table7[-1], sprintf, fmt = "%.2f")
print(display, row.names = FALSE, right = TRUE)
