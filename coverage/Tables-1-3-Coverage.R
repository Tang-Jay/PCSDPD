# 表 1–3　三种创新分布下的覆盖率。打开对应的 RStudio 项目，在末尾设置参数后点击 Source。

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

read_coverage <- function(data_dir, nsim, design, reported_pairs, laws, methods, alpha) {
  cov <- list()
  for (i in which(design$pair %in% reported_pairs)) {
    cell <- read_model1_cell(data_dir, i, nsim, design[i, ], methods)
    a <- cell$design
    x <- cell$truth
    dfs <- c(a$p + a$q + 3L, 1:4)
    critical <- qchisq(1 - alpha, dfs)
    accepted <- sweep(x,2,critical,"<=")
    cov[[length(cov)+1L]] <- cbind(a,as.data.frame(as.list(colMeans(accepted))))
  }
  coverage <- do.call(rbind, cov)
  coverage <- coverage[order(match(coverage$pair, reported_pairs), match(coverage$innovation, laws), coverage$n, coverage$index), ]
  coverage
}

# ============================================================================
# 在控制台展示表格，保存 CSV 和手稿表身
# ============================================================================

show_coverage_tables <- function(coverage, laws, methods) {
  for (law in laws) {
    cat("\nCoverage under", law, "innovations\n")
    display <- coverage[coverage$innovation == law, c("rho", "lambda", "n", "index", "p", "q", methods)]
    display[methods] <- lapply(display[methods], sprintf, fmt = "%.4f")
    print(display, row.names = FALSE)
  }
  invisible(coverage)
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

fmt <- function(x) sprintf("%.3f",x)
table_rows <- function(rows, columns, methods) {
  rows[methods] <- lapply(rows[methods],fmt)
  rows$index <- sprintf("%.2f",rows$index)
  rows$pair <- sprintf("$(%.1f,%.1f)$",rows$rho,rows$lambda)
  group <- rows[[columns[1]]]
  first <- !duplicated(group)
  rows[[columns[1]]][!first] <- NA
  rows[[columns[1]]] <- ifelse(first,as.character(rows[[columns[1]]]),"")
  values <- rows[columns]
  pair <- rep("", nrow(rows))
  pair[1] <- rows$pair[1]
  values <- cbind(pair, values)
  line <- paste0(do.call(paste,c(unname(values),sep=" & "))," \\\\")
  ifelse(first & seq_along(first)>1L,paste0("\\addlinespace[2pt]\n",line),line)
}

# 同一样本量下的三个维数设置在同一页展示。
coverage_panels <- function(rows, design_cols, pair_order, methods) {
  stopifnot(setequal(rows$pair, pair_order))
  lines <- character()
  for (j in seq_along(pair_order)) {
    group <- rows[rows$pair == pair_order[j], ]
    stopifnot(nrow(group) == length(unique(rows$n)) * length(unique(rows$index)),
              !anyDuplicated(group[c("n", "index")]))
    body <- table_rows(group, design_cols, methods)
    same_n_next <- duplicated(group$n, fromLast = TRUE)
    body[same_n_next] <- paste0(body[same_n_next], "*")
    lines <- c(lines, if (j > 1) "\\midrule", body)
  }
  lines
}

save_tables <- function(coverage, output_dir, manuscript_dir, laws, reported_pairs, methods, export = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  blocks <- list()
  dest <- function(name) file.path(output_dir, name)
  cols <- c("innovation","rho","lambda","n","index","p","q",methods)
  write.csv(coverage[cols],dest("model1-coverage.csv"),row.names=FALSE)
  design_cols <- c("n","index","p","q",methods)
  # 每种创新分布对应一张表。
  for (law in laws) {
    rows <- coverage[coverage$innovation == law, ]
    stem <- paste0("model1-coverage-", law)
    write.csv(rows[c("rho", "lambda", design_cols)], dest(paste0(stem, ".csv")), row.names = FALSE)
    blocks[[stem]] <- coverage_panels(rows, design_cols, reported_pairs, methods)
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

methods <- c("EL", paste0("PCEL", 1:4))

# Rscript 依次接受输入目录、输出目录和每组重复次数。
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) data_dir <- args[1]
if (length(args) >= 2) output_dir <- args[2]
if (length(args) >= 3) nsim <- as.integer(args[3])
parent_dir <- dirname(dirname(project_dir))
manuscript_dir <- if (file.exists(file.path(parent_dir, "PCSDPD.tex"))) parent_dir else file.path(parent_dir, "手稿")
export <- length(args) >= 2
if (export) manuscript_dir <- output_dir

coverage <- read_coverage(data_dir, nsim, design, reported_pairs, laws, methods, alpha)
table_results <- show_coverage_tables(coverage, laws, methods)
if (save_data) save_tables(table_results, output_dir, manuscript_dir, laws, reported_pairs, methods, export)
