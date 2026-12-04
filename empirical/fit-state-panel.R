# 美国各州产出增长模型。图 6 和表 6–7 在内存中共用以下拟合与得分函数。

# Rows are stacked by time, then region. W is row standardized.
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
  # Filter all spatial blocks of the design with the same B.
  filtered <- matrix(spatial$B %*% matrix(design, n), n * periods)
  delta <- innovation^2 - variance
  space <- spatial$diagonal * delta + 2 * innovation * (spatial$lower %*% innovation)
  cbind(filtered * as.vector(innovation), variance=as.vector(delta),
        time=as.vector((spatial$B %*% lagged) * innovation), space=as.vector(space))
}

# Convex dual with a separation certificate and explicit unresolved status.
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

fit_state_panel <- function(data_dir) {
  load(file.path(data_dir, "Produc.rda"))
  load(file.path(data_dir, "usaww.rda"))
  states <- rownames(usaww)
  stopifnot(identical(states,colnames(usaww)),setequal(states,as.character(Produc$state)),
            !anyDuplicated(Produc[c("state","year")]),all(diag(usaww)==0),
            max(abs(rowSums(usaww)-1))<1e-12)
  years <- 1978:1986
  keys <- as.vector(outer(states,years,paste))
  order_id <- match(keys,paste(Produc$state,Produc$year))
  stopifnot(!anyNA(order_id))
  pct <- function(field) {
    level <- matrix(Produc[[field]][order_id],length(states))
    stopifnot(all(is.finite(level)),all(level>0))
    100*(log(level[,-1])-log(level[,-ncol(level)]))
  }
  growth <- pct("gsp")
  response <- growth[,-1]
  lagged <- growth[,-ncol(growth)]
  design <- cbind(private=as.vector(pct("pc")[,-1]),employment=as.vector(pct("emp")[,-1]),constant=1)
  n <- nrow(response); T <- ncol(response); N <- n*T
  fit_at <- function(lambda) {
    B <- diag(n)-lambda*usaww
    xf <- matrix(B %*% matrix(design,n),N)
    ols <- lm.fit(cbind(xf,as.vector(B %*% lagged)),as.vector(B %*% response))
    variance <- mean(ols$residuals^2)
    list(coef = unname(ols$coefficients), variance = variance)
  }
  score_at <- function(par, spatial = spatial_filter(usaww, par[6])) {
    scores(response, lagged, design, par[1:3], par[4], par[5], spatial)
  }
  # Solve the last EL equation after profiling out the other five parameters.
  mean_spatial_score <- function(lambda) {
    fit <- fit_at(lambda)
    mean(score_at(c(fit$coef, fit$variance, lambda))[, "space"])
  }
  lambda <- uniroot(mean_spatial_score, c(-.98, .98), tol = 1e-13)$root
  fit <- fit_at(lambda)
  theta <- setNames(c(fit$coef, fit$variance, lambda),
                    c("private", "employment", "constant", "rho", "variance", "lambda"))
  stopifnot(abs(theta["rho"]) < 1, max(abs(colMeans(score_at(theta)))) < 1e-9)
  list(theta = theta, W = usaww, response = response, lagged = lagged,
       design = design, fit_at = fit_at, score_at = score_at)
}

fit_methods <- function(panel) {
  theta <- panel$theta
  el_omega <- panel$score_at(theta)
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
                             as.list(theta))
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
  el_estimates
}

# 提取表 6 对应行的未舍入参数，保持面板得分所用的分量顺序。
method_parameters <- function(fits, rank, panel) {
  row <- fits[fits$rank == rank, names(panel$theta), drop = FALSE]
  stopifnot(nrow(row) == 1L)
  unlist(row, use.names = TRUE)
}
