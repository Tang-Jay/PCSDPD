# Model 1 uses the same dimension index for both regressor blocks.
parameters <- data.frame(rho = c(-.8,-.2,.2,.8,-.8,.2), lambda = c(-.7,-.1,.1,.7,.7,-.1))
# Preserve the cell IDs used to seed the original experiments.
reported_pairs <- c(6L, 1L)  # (0.2, -0.1), (-0.8, -0.7)
laws <- c("normal","t5","chisq4")
sizes <- c(49L,100L,169L,256L,400L)
indices <- c(0,.25,.5)
design <- expand.grid(n = sizes, index = indices, pair = seq_len(nrow(parameters)),
                      innovation = laws, stringsAsFactors = FALSE)
design$p <- design$q <- as.integer(floor(design$n^design$index))
design <- cbind(design, parameters[design$pair, ])
methods <- c("EL",paste0("PCEL",1:4))

# Evaluate each positive offset on the same panel as the true candidate.
rejection_offsets <- c(0.05, 0.10, 0.20, 0.30, 0.40)
rejection_cells <- which(design$pair %in% reported_pairs & design$innovation == "normal" &
                         design$n == min(sizes) & design$index %in% range(indices))

law_label <- c(normal="Gaussian",t5="Standardized Student t (5 df)",chisq4="Standardized centered chi-square (4 df)")

# Store one row per replication, with offsets grouped by parameter and magnitude.
offset_columns <- function() {
  keys <- expand.grid(method = methods[1:3], delta = rejection_offsets,
                      parameter = c("rho", "lambda"), stringsAsFactors = FALSE)
  sprintf("%s_plus_%.2f_%s", keys$parameter, keys$delta, keys$method)
}

write_model1_cell <- function(data_dir, i, truth, grid = NULL) {
  nsim <- nrow(truth)
  stopifnot(nsim > 0, identical(colnames(truth), if (is.null(grid)) methods else methods[1:3]),
            is.null(grid) || i %in% rejection_cells)
  stats <- truth
  if (!is.null(grid)) {
    stopifnot(dim(grid)[1] == nsim,
              identical(dimnames(grid), list(NULL, methods[1:3], as.character(rejection_offsets),
                                            c("rho", "lambda"))))
    shifted <- matrix(grid, nrow = nsim, dimnames = list(NULL, offset_columns()))
    stats <- cbind(truth, shifted)
  }
  stopifnot(!anyNA(stats), !any(stats == -Inf))
  rows <- data.frame(design[rep(i, nsim), ], replication = seq_len(nsim))
  # Preserve double precision and retain Inf for certified infeasibility.
  rows[colnames(stats)] <- lapply(as.data.frame(stats), function(x) sprintf("%.17g", x))
  path <- file.path(data_dir, sprintf("cell-%03d.csv", i))
  tmp <- tempfile(tmpdir = data_dir)
  on.exit(unlink(tmp))
  write.csv(rows, tmp, row.names = FALSE, quote = FALSE)
  stopifnot(file.rename(tmp, path))
}

read_model1_cell <- function(data_dir, i, nsim, has_offsets = FALSE) {
  path <- file.path(data_dir, sprintf("cell-%03d.csv", i))
  if (!file.exists(path)) stop("Missing simulation data: ", path)
  a <- design[i, ]
  truth_names <- if (has_offsets) methods[1:3] else methods
  stat_names <- c(truth_names, if (has_offsets) offset_columns())
  rows <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                   colClasses = setNames(rep("numeric", length(stat_names)), stat_names))
  stopifnot(all(c(names(a), "replication", stat_names) %in% names(rows)),
            !anyDuplicated(names(rows)), nrow(rows) == nsim,
            identical(rows$replication, seq_len(nsim)))
  for (key in names(a)) stopifnot(all(rows[[key]] == a[[key]]))
  stats <- as.matrix(rows[stat_names])
  stopifnot(!anyNA(stats), !any(stats == -Inf))
  grid <- NULL
  if (has_offsets) {
    grid <- array(stats[, offset_columns(), drop = FALSE],
                  c(nsim, 3, length(rejection_offsets), 2),
                  dimnames = list(NULL, methods[1:3], as.character(rejection_offsets), c("rho", "lambda")))
  }
  list(design = a, truth = stats[, truth_names, drop = FALSE], rejection_grid = grid)
}

generate_model1_panel <- function(n, p, q, rho, innovation, inv) {
  T <- 3L
  x <- matrix(rnorm(n*T*p, sd=2), n*T, p)
  z <- matrix(rbinom(n*q,1,.5), n, q)
  D <- cbind(x,z[rep(seq_len(n),T),,drop=FALSE])
  v <- matrix(switch(innovation, normal=rnorm(n*T), t5=rt(n*T,5)*sqrt(3/5),
                     chisq4=(rchisq(n*T,4)-4)/sqrt(8)), n,T)
  signal <- matrix(rowSums(D),n,T) + inv %*% v
  y <- signal
  lagged <- matrix(0,n,T)
  for (t in 2:T) {
    lagged[,t] <- y[,t-1L]
    y[,t] <- signal[,t] + rho*lagged[,t]
  }
  list(y = y, lagged = lagged, D = D, v = v)
}

run_model1_cells <- function(cells, run_cell, nsim, workers, data_dir) {
  stopifnot(nsim >= 1, workers >= 1)
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  status <- parallel::mclapply(cells, run_cell, R = nsim, output = data_dir,
                               mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
  stopifnot(all(vapply(status, identical, logical(1), TRUE)))
}
