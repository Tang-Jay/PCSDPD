# PCSDPD 拒绝率模拟。打开对应的 RStudio 项目，在文件末尾设置参数并运行。

# ============================================================================
# 保存每个配置的逐次统计量
# ============================================================================

offset_columns <- function(methods, rejection_offsets) {
  keys <- expand.grid(method = methods, delta = rejection_offsets,
                      parameter = c("rho", "lambda"), stringsAsFactors = FALSE)
  sprintf("%s_plus_%.2f_%s", keys$parameter, keys$delta, keys$method)
}

write_model1_cell <- function(output_dir, i, config, truth, grid, methods, rejection_offsets) {
  nsim <- nrow(truth)
  stopifnot(nsim > 0, identical(colnames(truth), methods),
            dim(grid)[1] == nsim,
            identical(dimnames(grid), list(NULL, methods, as.character(rejection_offsets),
                                           c("rho", "lambda"))))
  shifted <- matrix(grid, nrow = nsim, dimnames = list(NULL, offset_columns(methods, rejection_offsets)))
  stats <- cbind(truth, shifted)
  stopifnot(!anyNA(stats), !any(stats == -Inf))
  rows <- data.frame(config[rep(1L, nsim), , drop = FALSE], replication = seq_len(nsim))
  # 保留双精度统计量；约束不可行时保留 Inf。
  rows[colnames(stats)] <- lapply(as.data.frame(stats), function(x) sprintf("%.17g", x))
  path <- file.path(output_dir, sprintf("cell-%03d.csv", i))
  tmp <- tempfile(tmpdir = output_dir)
  on.exit(unlink(tmp))
  write.csv(rows, tmp, row.names = FALSE, quote = FALSE)
  stopifnot(file.rename(tmp, path))
}

# ============================================================================
# Model 1 面板生成、得分计算与经验似然
# ============================================================================

generate_model1_panel <- function(n, p, q, rho, innovation, inv) {
  T <- 3L
  x <- matrix(rnorm(n * T * p, sd = 2), n * T, p)
  z <- matrix(rbinom(n * q, 1, 0.5), n, q)
  D <- cbind(x, z[rep(seq_len(n), T), , drop = FALSE])
  v <- matrix(switch(innovation,
                     normal = rnorm(n * T),
                     t5 = rt(n * T, 5) * sqrt(3 / 5),
                     chisq4 = (rchisq(n * T, 4) - 4) / sqrt(8)), n, T)

  # 初值为零，各回归系数为 1；对同一时期的冲击施加空间滤波。
  signal <- matrix(rowSums(D), n, T) + inv %*% v
  y <- signal
  lagged <- matrix(0, n, T)
  for (t in 2:T) {
    lagged[, t] <- y[, t - 1L]
    y[, t] <- signal[, t] + rho * lagged[, t]
  }
  list(y = y, lagged = lagged, D = D, v = v)
}

queen <- function(n) {
  grid <- expand.grid(row=seq_len(sqrt(n)), col=seq_len(sqrt(n)))
  w <- as.matrix(dist(grid, method="maximum")) == 1
  w/rowSums(w)
}

# W 按行标准化；面板按时期堆叠，每期内按地区排列。
spatial_filter <- function(W, lambda) {
  B <- diag(nrow(W)) - lambda * W
  G <- W %*% solve(B)
  H <- G + t(G)
  list(B=B, H=H, lower=H * lower.tri(H), diagonal=diag(H))
}

scores <- function(response, lagged, design, coef, rho, variance, spatial) {
  n <- nrow(response)
  periods <- ncol(response)
  residual <- response - rho * lagged - matrix(design %*% coef, n, periods)
  innovation <- spatial$B %*% residual
  # 用同一个 B 对各回归变量做空间滤波。
  filtered <- matrix(spatial$B %*% matrix(design, n), n * periods)
  delta <- innovation^2 - variance
  space <- spatial$diagonal * delta + 2 * innovation * (spatial$lower %*% innovation)
  cbind(filtered * as.vector(innovation), variance=as.vector(delta),
        time=as.vector((spatial$B %*% lagged) * innovation), space=as.vector(space))
}

# 求解 EL 对偶问题。分离时返回 Inf，数值上无法确定时返回 NA。
el_stat <- function(g) {
  g <- as.matrix(g)
  scale <- sqrt(colMeans(g^2))
  if (any(scale < 1e-12)) return(NA_real_)
  g <- sweep(g, 2, scale, "/")
  if (any(apply(g, 2, min) > 0 | apply(g, 2, max) < 0)) return(Inf)
  a <- numeric(ncol(g))
  den <- rep(1, nrow(g))
  for (iter in seq_len(80)) {
    tilted <- g / den
    gradient <- colMeans(tilted)
    if (max(abs(gradient)) < 1e-10 &&
        abs(mean(1/den)-1) < 1e-8) return(2 * sum(log(den)))
    step <- tryCatch(solve(crossprod(tilted)/nrow(g), gradient), error=function(e) NULL)
    if (is.null(step)) return(NA_real_)
    movement <- drop(g %*% step)
    if (min(movement) > 0) return(Inf)
    fraction <- if (any(movement < 0)) min(1, 0.99 * min(-den[movement < 0]/movement[movement < 0])) else 1
    while (fraction > 1e-12 && sum(log1p(fraction * movement / den)) < -1e-12) fraction <- fraction/2
    if (fraction <= 1e-12) return(NA_real_)
    a <- a + fraction * step
    direction <- drop(g %*% a)
    if (min(direction) > 0) return(Inf)
    den <- 1 + direction
  }
  NA_real_
}

test_scores <- function(omega, ranks) {
  d <- ncol(omega)
  axis <- eigen(crossprod(omega)/nrow(omega), symmetric=TRUE)$vectors
  vapply(ranks, function(s) el_stat(if (s == d) omega else omega %*% axis[,seq_len(s),drop=FALSE]), numeric(1))
}

# ============================================================================
# 拒绝率模拟
# ============================================================================

run_rejection_simulation <- function(design, cells, nsim, workers, seed, output_dir, rejection_offsets) {
  stopifnot(nsim >= 1L, workers >= 1L, length(cells) > 0L)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  methods <- c("EL", paste0("PCEL", 1:2))

  run_cell <- function(i) {
    a <- design[i, ]
    W <- queen(a$n)
    spatial <- spatial_filter(W, a$lambda)
    inv <- solve(spatial$B)
    ranks <- c(a$p + a$q + 3, 1, 2)
    filters <- lapply(a$lambda + rejection_offsets, function(l) spatial_filter(W, l))
    grid <- array(NA_real_, c(nsim, length(methods), length(rejection_offsets), 2),
                  dimnames = list(NULL, methods, as.character(rejection_offsets), c("rho", "lambda")))
    values <- matrix(NA_real_, nsim, length(ranks), dimnames = list(NULL, methods))
    coef <- rep(1, a$p + a$q)
    # 同一配置在两项实验中使用相同的面板序列。
    set.seed(seed + i)
    for (b in seq_len(nsim)) {
      panel <- generate_model1_panel(a$n, a$p, a$q, a$rho, a$innovation, inv)
      omega <- scores(panel$y, panel$lagged, panel$D, coef, a$rho, 1, spatial)
      if (b == 1) stopifnot(max(abs(omega[, "variance"] - as.vector(panel$v^2 - 1))) < 1e-8)
      values[b, ] <- test_scores(omega, ranks)
      for (j in seq_along(rejection_offsets)) {
        temporal <- scores(panel$y, panel$lagged, panel$D, coef, a$rho + rejection_offsets[j], 1, spatial)
        local_spatial <- scores(panel$y, panel$lagged, panel$D, coef, a$rho, 1, filters[[j]])
        grid[b, , j, "rho"] <- test_scores(temporal, ranks)
        grid[b, , j, "lambda"] <- test_scores(local_spatial, ranks)
      }
    }
    write_model1_cell(output_dir, i, a, values, grid, methods, rejection_offsets)
    TRUE
  }

  # 每个进程处理一个完整配置，种子由原始配置编号决定。
  status <- parallel::mclapply(cells, run_cell, mc.cores = workers,
                               mc.preschedule = FALSE, mc.set.seed = FALSE)
  stopifnot(all(vapply(status, identical, logical(1), TRUE)))
  invisible(file.path(output_dir, sprintf("cell-%03d.csv", cells)))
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

nsim <- 1000L
seed <- 5126000L
workers <- if (.Platform$OS.type == "windows") 1L else 4L
output_dir <- file.path(project_dir, "data")

# 完整网格的顺序决定 cell 编号、CSV 文件名及种子；在建好网格后选择要运行的配置。
sizes <- c(49L, 100L, 169L, 256L, 400L)
indices <- c(0, 0.25, 0.50)
laws <- c("normal", "t5", "chisq4")
parameters <- data.frame(rho    = c(-0.8, -0.2, 0.2, 0.8, -0.8,  0.2),
                         lambda = c(-0.7, -0.1, 0.1, 0.7,  0.7, -0.1))
reported_pairs <- c(6L, 1L)  # (0.2, -0.1) 与 (-0.8, -0.7)
rejection_offsets <- c(0.05, 0.10, 0.20, 0.30, 0.40)

design <- expand.grid(n = sizes, index = indices, pair = seq_len(nrow(parameters)),
                      innovation = laws, stringsAsFactors = FALSE)
design$p <- design$q <- as.integer(floor(design$n^design$index))
design <- cbind(design, parameters[design$pair, ])
cells <- which(design$pair %in% reported_pairs & design$innovation == "normal" &
               design$n == min(sizes) & design$index %in% range(indices))

# Rscript 的三个可选参数依次覆盖重复次数、进程数和输出目录。
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 3)
if (length(args) >= 1) nsim <- as.integer(args[1])
if (length(args) >= 2) workers <- as.integer(args[2])
if (length(args) >= 3) output_dir <- args[3]

run_rejection_simulation(design = design, cells = cells, nsim = nsim, workers = workers,
                         seed = seed, output_dir = output_dir, rejection_offsets = rejection_offsets)
