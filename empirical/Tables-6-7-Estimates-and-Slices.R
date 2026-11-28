files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
results_dir <- file.path(project_dir, "results")
manuscript_dir <- file.path(dirname(dirname(project_dir)), "手稿")

source(file.path(dirname(project_dir), "common", "write-table-rows.R"), local = TRUE)
ep <- read.csv(file.path(results_dir, "estimates.csv"))
slices <- read.csv(file.path(results_dir, "empirical-slices.csv"))
column_order <- c("constant", "private", "employment", "rho", "lambda", "variance")
stopifnot(!anyDuplicated(ep$parameter), setequal(ep$parameter, column_order), all(is.finite(ep$estimate)))
estimates <- setNames(ep$estimate, ep$parameter)
settings <- list(c(estimates["rho"], 0), c(0, estimates["lambda"]), c(0, 0))
slice_rows <- vapply(seq_along(settings),function(k) {
  pair <- settings[[k]]
  v <- slices[abs(slices$rho-pair[1])<1e-8 & abs(slices$lambda-pair[2])<1e-8,]
  stopifnot(nrow(v)==4)
  paste(c(c("$(\\widehat\\rho,0)$","$(0,\\widehat\\lambda)$","$(0,0)$")[k],sprintf("%.2f",v$stat)),collapse=" & ")
},character(1))
estimate_row <- paste(c("Gaussian QML", sprintf("%.4f", estimates[column_order])), collapse = " & ")
el <- read.csv(file.path(results_dir, "empirical-el-estimates.csv"))
stopifnot(identical(el$method, c("EL", "PCEL1", "PCEL2", "PCEL4")),
          all(is.finite(as.matrix(el[column_order]))), all(abs(el$statistic) < 1e-8))
labels <- c("EL", sprintf("PCEL ($s=%d$)", el$rank[-1]))
el_rows <- vapply(seq_len(nrow(el)), function(i) {
  paste(c(labels[i], sprintf("%.4f", as.numeric(el[i, column_order]))), collapse = " & ")
}, character(1))
write_table_rows(list(
  "state-estimates" = paste0(c(estimate_row, el_rows), " \\\\"),
  "slice-tests" = paste0(slice_rows," \\\\")
), manuscript_dir)
