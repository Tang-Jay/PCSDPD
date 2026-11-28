# Rejection rates at the true and displaced candidates.
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "model1-design.R"), local = TRUE)
source(file.path(dirname(project_dir), "common", "write-table-rows.R"), local = TRUE)

read_rejection_rates <- function(data_dir, nsim) {
  offset_tables <- list()
  for (i in rejection_cells) {
    cell <- read_model1_cell(data_dir, i, nsim, has_offsets = TRUE)
    a <- cell$design
    critical <- qchisq(.95, c(a$p + a$q + 3, 1, 2))
    accepted <- sweep(cell$truth, 2, critical, "<=")
    grid <- cell$rejection_grid
    for (direction in c("lambda", "rho")) {
      rates <- matrix(NA_real_, length(rejection_offsets) + 1, 3, dimnames = list(NULL, methods[1:3]))
      rates[1, ] <- colMeans(!accepted[, 1:3, drop = FALSE])
      for (j in seq_along(rejection_offsets)) {
        stat <- matrix(grid[, , j, direction], ncol = 3)
        rates[j + 1, ] <- colMeans(sweep(stat, 2, critical[1:3], ">"))
      }
      offset_tables[[length(offset_tables) + 1]] <- data.frame(
        a[rep(1, nrow(rates)), ], shifted = direction, offset = c(0, rejection_offsets), rates)
    }
  }
  do.call(rbind, offset_tables)
}

fmt <- function(x) sprintf("%.3f", x)
save_offset_tables <- function(rates, output_dir, manuscript_dir, export = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  blocks <- list()
  for (direction in c("lambda", "rho")) {
    rows <- rates[rates$shifted == direction, ]
    rows <- rows[order(match(rows$pair, reported_pairs), rows$offset, rows$p), ]
    stem <- file.path(output_dir, paste0("model1-rejection-", direction))
    write.csv(rows, paste0(stem, ".csv"), row.names = FALSE)
    lines <- character()
    for (pair in reported_pairs) {
      group <- rows[rows$pair == pair, ]
      for (delta in c(0, rejection_offsets)) {
        block <- group[group$offset == delta, ]
        stopifnot(identical(block$p, c(1L, 7L)), all(block$p == block$q))
        label <- if (delta == 0) sprintf("$(%.1f,%.1f)$", block$rho[1], block$lambda[1]) else ""
        entries <- fmt(as.vector(t(as.matrix(block[methods[1:3]]))))
        line <- paste(c(label, sprintf("%.2f", delta), entries), collapse = " & ")
        lines <- c(lines, paste0(line, " \\\\"))
      }
      if (pair != tail(reported_pairs, 1)) lines <- c(lines, "\\midrule")
    }
    blocks[[basename(stem)]] <- lines
  }
  write_table_rows(blocks, manuscript_dir, export)
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
data_dir <- file.path(project_dir, "data")
output_dir <- project_dir
nsim <- 1000L
if (length(args) >= 1) data_dir <- args[1]
if (length(args) >= 2) output_dir <- args[2]
if (length(args) >= 3) nsim <- as.integer(args[3])
manuscript_dir <- if (length(args) >= 2) output_dir else file.path(dirname(dirname(project_dir)), "手稿")
save_data <- TRUE
rates <- read_rejection_rates(data_dir, nsim)
if (interactive()) print(rates, row.names = FALSE)
if (save_data) save_offset_tables(rates, output_dir, manuscript_dir, export = length(args) >= 2)
