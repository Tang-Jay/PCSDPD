queen <- function(n) {
  grid <- expand.grid(row=seq_len(sqrt(n)), col=seq_len(sqrt(n)))
  w <- as.matrix(dist(grid, method="maximum")) == 1
  w/rowSums(w)
}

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
