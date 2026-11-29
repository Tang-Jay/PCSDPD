# 表 4–5　空间和时间系数偏移下的拒绝率。打开对应的 RStudio 项目，在末尾设置参数后点击 Source。

# ============================================================================
# 读取逐次模拟统计量
# ============================================================================

offset_columns <- function(methods, rejection_offsets) {
  keys <- expand.grid(method = methods, delta = rejection_offsets,
                      parameter = c("rho", "lambda"), stringsAsFactors = FALSE)
  sprintf("%s_plus_%.2f_%s", keys$parameter, keys$delta, keys$method)
}

read_model1_cell <- function(data_dir, i, nsim, a, methods, rejection_offsets) {
  path <- file.path(data_dir, sprintf("cell-%03d.csv", i))
  if (!file.exists(path)) stop("Missing simulation data: ", path)
  truth_names <- methods
  offset_names <- offset_columns(methods, rejection_offsets)
  stat_names <- c(truth_names, offset_names)
  rows <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                   colClasses = setNames(rep("numeric", length(stat_names)), stat_names))
  stopifnot(all(c(names(a), "replication", stat_names) %in% names(rows)),
            !anyDuplicated(names(rows)), nrow(rows) == nsim,
            identical(rows$replication, seq_len(nsim)))
  for (key in names(a)) stopifnot(all(rows[[key]] == a[[key]]))
  stats <- as.matrix(rows[stat_names])
  stopifnot(!anyNA(stats), !any(stats == -Inf))
  grid <- array(stats[, offset_names, drop = FALSE],
                c(nsim, 3, length(rejection_offsets), 2),
                dimnames = list(NULL, truth_names, as.character(rejection_offsets), c("rho", "lambda")))
  list(design = a, truth = stats[, truth_names, drop = FALSE], rejection_grid = grid)
}

read_rejection_rates <- function(data_dir, nsim, design, cells, methods, rejection_offsets, alpha) {
  offset_tables <- list()
  for (i in cells) {
    cell <- read_model1_cell(data_dir, i, nsim, design[i, ], methods, rejection_offsets)
    a <- cell$design
    critical <- qchisq(1 - alpha, c(a$p + a$q + 3, 1, 2))
    accepted <- sweep(cell$truth, 2, critical, "<=")
    grid <- cell$rejection_grid
    for (direction in c("lambda", "rho")) {
      rates <- matrix(NA_real_, length(rejection_offsets) + 1, 3, dimnames = list(NULL, methods))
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

# ============================================================================
# 在控制台展示表格，保存 CSV 和手稿表身
# ============================================================================

show_rejection_tables <- function(rates, reported_pairs, methods) {
  for (direction in c("lambda", "rho")) {
    for (pair in reported_pairs) {
      group <- rates[rates$shifted == direction & rates$pair == pair, ]
      for (p in sort(unique(group$p))) {
        block <- group[group$p == p, ]
        block <- block[order(block$offset), ]
        cat(sprintf("\n%s shift   (rho, lambda) = (%.1f, %.1f)   p = q = %d\n",
                    direction, block$rho[1], block$lambda[1], p))
        display <- t(as.matrix(block[methods]))
        colnames(display) <- sprintf("%.2f", block$offset)
        print(formatC(display, format = "f", digits = 4), quote = FALSE)
      }
    }
  }
  invisible(rates)
}

write_table_rows <- function(blocks, manuscript_dir, export = FALSE) {
  if (export) {
    folder <- file.path(manuscript_dir, "tables")
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    for (id in names(blocks)) writeLines(blocks[[id]], file.path(folder, paste0(id, ".tex")))
    return(invisible(NULL))
  }

  path <- file.path(manuscript_dir, "PCSDPD.tex")
  if (!file.exists(path)) stop("Missing manuscript: ", path)
  lock <- paste0(path, ".tables-lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Another table update may be active: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  original <- readLines(path, encoding = "UTF-8", warn = FALSE)
  updated <- original
  for (id in names(blocks)) {
    first <- which(updated == paste("% BEGIN TABLE DATA", id))
    last <- which(updated == paste("% END TABLE DATA", id))
    if (length(first) != 1 || length(last) != 1 || first >= last) stop("Invalid table markers: ", id)
    updated <- c(head(updated, first), blocks[[id]], updated[last:length(updated)])
  }
  if (!identical(original, updated)) {
    tmp <- tempfile(tmpdir = manuscript_dir)
    on.exit(unlink(tmp), add = TRUE)
    writeLines(enc2utf8(updated), tmp, useBytes = TRUE)
    if (!file.rename(tmp, path)) stop("Could not update ", path)
  }
  invisible(NULL)
}

fmt <- function(x) sprintf("%.3f", x)
save_offset_tables <- function(rates, output_dir, manuscript_dir, reported_pairs, rejection_offsets, methods, export = FALSE) {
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
        entries <- fmt(as.vector(t(as.matrix(block[methods]))))
        line <- paste(c(label, sprintf("%.2f", delta), entries), collapse = " & ")
        lines <- c(lines, paste0(line, " \\\\"))
      }
      if (pair != tail(reported_pairs, 1)) lines <- c(lines, "\\midrule")
    }
    blocks[[basename(stem)]] <- lines
  }
  write_table_rows(blocks, manuscript_dir, export)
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
alpha <- 0.05
save_data <- TRUE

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

methods <- c("EL", "PCEL1", "PCEL2")
rejection_offsets <- c(0.05, 0.10, 0.20, 0.30, 0.40)
cells <- which(design$pair %in% reported_pairs & design$innovation == "normal" &
               design$n == min(sizes) & design$index %in% range(indices))

# Rscript 依次接受输入目录、输出目录和每组重复次数。
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) data_dir <- args[1]
if (length(args) >= 2) output_dir <- args[2]
if (length(args) >= 3) nsim <- as.integer(args[3])
parent_dir <- dirname(dirname(project_dir))
manuscript_dir <- if (file.exists(file.path(parent_dir, "PCSDPD.tex"))) parent_dir else file.path(parent_dir, "手稿")
export <- length(args) >= 2
if (export) manuscript_dir <- output_dir

rates <- read_rejection_rates(data_dir, nsim, design, cells, methods, rejection_offsets, alpha)
table_results <- show_rejection_tables(rates, reported_pairs, methods)
if (save_data) {
  save_offset_tables(table_results, output_dir, manuscript_dir, reported_pairs, rejection_offsets, methods, export)
}
