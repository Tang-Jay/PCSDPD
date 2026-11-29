# 表 6–7。打开实证工程后点击 Source，直接从原始数据计算并在 Console 展示。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript 在部分 R 版本中会将 --file 路径内的空格编码为 ~+~。
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()

source(file.path(project_dir, "fit-state-panel.R"), local = TRUE)

estimate_table <- function(panel) {
  theta <- panel$theta
  # 给定空间系数，滤后最小二乘和残差二阶矩使前五个样本得分均值为零。
  profile_space_score <- function(l) {
    f <- panel$fit_at(l)
    omega <- panel$score_at(c(f$coef, f$variance, l))
    mean(omega[, "space"])
  }
  el_lambda <- uniroot(profile_space_score, c(-.98, .98), tol = 1e-13)$root
  el_fit <- panel$fit_at(el_lambda)
  el_theta <- setNames(c(el_fit$coef, el_fit$variance, el_lambda), names(theta))
  el_omega <- panel$score_at(el_theta)
  # 按秩分别最小化投影 EL 统计量，每次求值均使用当前候选参数（含方差）。
  pcel_stat <- function(par, rank) {
    omega <- panel$score_at(par)
    value <- test_scores(omega, rank)
    if (is.finite(value)) value else Inf
  }

  # 共同起点为无空间误差模型的滤后回归解，含两个依赖系数的搜索区间均在 (-1,1) 内。
  initial_fit <- panel$fit_at(0)
  initial <- setNames(c(initial_fit$coef, initial_fit$variance, 0), names(theta))
  lower <- c(rep(-Inf, 3), -.98, 1e-8, -.98)
  upper <- c(rep(Inf, 3), .98, Inf, .98)
  el_ratio <- el_stat(el_omega)
  stopifnot(max(abs(colMeans(el_omega))) < 1e-9, abs(el_ratio) < 1e-8)
  el_estimates <- data.frame(method = "EL", rank = ncol(el_omega), statistic = el_ratio,
                             as.list(el_theta))
  for (rank in c(1, 2, 4)) {
    optimum <- nlminb(initial, pcel_stat, rank = rank, lower = lower, upper = upper,
                      control = list(abs.tol = 1e-9, rel.tol = 1e-12))
    statistic <- pcel_stat(optimum$par, rank)
    if (optimum$convergence != 0 || !is.finite(statistic) || abs(statistic) >= 1e-8) {
      stop("PCEL rank ", rank, ": ", optimum$message, ", statistic = ", statistic)
    }
    el_estimates <- rbind(el_estimates,
                          data.frame(method = paste0("PCEL", rank), rank = rank,
                                     statistic = statistic, as.list(optimum$par)))
  }
  columns <- c("constant", "private", "employment", "rho", "lambda", "variance")
  qml <- data.frame(method = "Gaussian QML", as.list(theta[columns]))
  rbind(qml, el_estimates[c("method", columns)])
}

slice_table <- function(panel) {
  theta <- panel$theta
  ranks <- c(1, 2, 4, 6)
  candidates <- data.frame(rho = c(theta["rho"], 0, 0),
                           lambda = c(0, theta["lambda"], 0))
  ratios <- t(vapply(seq_len(nrow(candidates)), function(i) {
    candidate <- theta
    candidate[c("rho", "lambda")] <- unlist(candidates[i, ], use.names = FALSE)
    test_scores(panel$score_at(candidate), ranks)
  }, numeric(length(ranks))))
  values <- rbind(ratios, qchisq(0.95, ranks))
  colnames(values) <- c("Rank 1", "Rank 2", "Rank 4", "Full (6)")
  data.frame(candidate = c("(rho_hat, 0)", "(0, lambda_hat)", "(0, 0)", "95% threshold"),
             values, check.names = FALSE)
}

# 参数与执行。格式化只作用于打印副本，保留数值对象可供核查。
panel <- fit_state_panel(file.path(project_dir, "data"))
table6 <- estimate_table(panel)
table7 <- slice_table(panel)
cat("\nTable 6. Parameter estimates\n")
display <- table6
display[-1] <- lapply(table6[-1], sprintf, fmt = "%.4f")
print(display, row.names = FALSE, right = TRUE)
cat("\nTable 7. Empirical log likelihood ratios\n")
display <- table7
display[-1] <- lapply(table7[-1], sprintf, fmt = "%.2f")
print(display, row.names = FALSE, right = TRUE)
