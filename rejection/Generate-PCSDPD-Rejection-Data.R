# Generate the rejection experiment from its R project.
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "model1-design.R"), local = TRUE)
source(file.path(dirname(project_dir), "common", "panel.R"), local = TRUE)

run_cell <- function(i, R, output) {
  a <- design[i, ]
  W <- queen(a$n)
  spatial <- spatial_filter(W, a$lambda)
  inv <- solve(spatial$B)
  ranks <- c(a$p + a$q + 3, 1, 2)
  selected <- methods[1:3]
  filters <- lapply(a$lambda + rejection_offsets, function(l) spatial_filter(W, l))
  grid <- array(NA_real_, c(R, 3, length(rejection_offsets), 2),
                dimnames = list(NULL, selected, as.character(rejection_offsets), c("rho", "lambda")))
  values <- matrix(NA_real_, R, length(ranks), dimnames = list(NULL, selected))
  coef <- rep(1, a$p + a$q)
  set.seed(5126000L + i)
  for (b in seq_len(R)) {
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
  write_model1_cell(output, i, values, grid)
  TRUE
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 3)
nsim <- 1000L
workers <- if (.Platform$OS.type == "windows") 1L else 4L
data_dir <- file.path(project_dir, "data")
if (length(args) >= 1) nsim <- as.integer(args[1])
if (length(args) >= 2) workers <- as.integer(args[2])
if (length(args) >= 3) data_dir <- args[3]
run_model1_cells(rejection_cells, run_cell, nsim, workers, data_dir)
