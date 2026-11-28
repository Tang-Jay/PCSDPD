# Coverage probabilities for Tables 1–3.
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "model1-design.R"), local = TRUE)
source(file.path(dirname(project_dir), "common", "write-table-rows.R"), local = TRUE)

read_tables <- function(data_dir, nsim) {
  cov <- list()
  for (i in which(design$pair %in% reported_pairs)) {
    cell <- read_model1_cell(data_dir, i, nsim)
    a <- cell$design
    x <- cell$truth
    dfs <- c(a$p + a$q + 3L, 1:4)
    critical <- qchisq(.95,dfs)
    accepted <- sweep(x,2,critical,"<=")
    cov[[length(cov)+1L]] <- cbind(a,as.data.frame(as.list(colMeans(accepted))))
  }
  coverage <- do.call(rbind, cov)
  coverage <- coverage[order(match(coverage$pair, reported_pairs), match(coverage$innovation, laws), coverage$n, coverage$index), ]
  coverage
}

fmt <- function(x) sprintf("%.3f",x)
table_rows <- function(rows, columns) {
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

# Keep the three dimensions for each sample size on one page.
coverage_panels <- function(rows, design_cols) {
  pair_order <- reported_pairs
  stopifnot(setequal(rows$pair, pair_order))
  lines <- character()
  for (j in seq_along(pair_order)) {
    group <- rows[rows$pair == pair_order[j], ]
    stopifnot(nrow(group) == length(sizes) * length(indices),
              !anyDuplicated(group[c("n", "index")]))
    body <- table_rows(group, design_cols)
    same_n_next <- duplicated(group$n, fromLast = TRUE)
    body[same_n_next] <- paste0(body[same_n_next], "*")
    lines <- c(lines, if (j > 1) "\\midrule", body)
  }
  lines
}

save_tables <- function(coverage, output_dir, manuscript_dir, export = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  blocks <- list()
  dest <- function(name) file.path(output_dir, name)
  cols <- c("innovation","rho","lambda","n","index","p","q",methods)
  write.csv(coverage[cols],dest("model1-coverage.csv"),row.names=FALSE)
  design_cols <- c("n","index","p","q",methods)
  # One table per innovation distribution, with two dependence settings.
  for (law in laws) {
    rows <- coverage[coverage$innovation == law, ]
    stem <- paste0("model1-coverage-", law)
    write.csv(rows[c("rho", "lambda", design_cols)], dest(paste0(stem, ".csv")), row.names = FALSE)
    blocks[[stem]] <- coverage_panels(rows, design_cols)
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
coverage <- read_tables(data_dir, nsim)
if (interactive()) print(coverage, row.names = FALSE)
if (save_data) save_tables(coverage, output_dir, manuscript_dir, export = length(args) >= 2)
