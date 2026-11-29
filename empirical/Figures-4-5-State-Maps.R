# 图 4–5。打开实证工程并点击 Source，在 Plots 窗格查看两幅州地图。
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript 在部分 R 版本中会将 --file 路径内的空格编码为 ~+~。
if (length(script) && !file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()

save_map_eps <- function(path, width, height, draw) {
  grDevices::postscript(path, width = width, height = height, pointsize = 12,
                        paper = "special", horizontal = FALSE, onefile = FALSE,
                        pagecentre = FALSE, fonts = "sans")
  on.exit(grDevices::dev.off())
  draw()
}

data_dir <- file.path(project_dir, "data")

library(sf)
load(file.path(data_dir, "Produc.rda"))
load(file.path(data_dir, "usaww.rda"))
states <- rownames(usaww)
boundaries <- spData::us_states
boundaries <- boundaries[boundaries$NAME != "District of Columbia", ]
keys <- toupper(gsub(" ", "_", boundaries$NAME))
# Produc 和 usaww 都把 Tennessee 拼为 TENNESSE。
keys[keys == "TENNESSEE"] <- "TENNESSE"
stopifnot(length(states) == 48, identical(states, colnames(usaww)),
          !anyDuplicated(keys), setequal(states, keys), setequal(states, as.character(Produc$state)),
          all(diag(usaww) == 0), all(usaww >= 0), all(abs(rowSums(usaww) - 1) < 1e-10))
geom <- sf::st_geometry(sf::st_transform(boundaries[match(states, keys), ], 5070))
nodes <- sf::st_coordinates(sf::st_point_on_surface(geom))
links <- usaww > 0
stopifnot(identical(links, t(links)))
edges <- which(links & upper.tri(links), arr.ind = TRUE)

# 首个被分析的增长率为 1980 相对 1979；逐州计算七个年度对数增长率的均值。
years <- 1979:1986
observed <- paste(Produc$state, Produc$year)
idx <- match(as.vector(outer(states, years, paste)), observed)
stopifnot(!anyDuplicated(observed), !anyNA(idx))
fields <- c("gsp", "pc", "emp")
growth <- sapply(fields, function(field) {
  levels <- matrix(Produc[[field]][idx], nrow = length(states))
  stopifnot(all(is.finite(levels)), all(levels > 0))
  rowMeans(100 * (log(levels[, -1]) - log(levels[, -length(years)])))
})
rownames(growth) <- states

draw_network <- function() {
  previous <- par(no.readonly = TRUE)
  on.exit(par(previous))
  par(mfrow = c(1, 2), mar = c(0.25, 0.3, 1.6, 0.3))
  plot(geom, col = "white", border = "grey25", lwd = 0.65)
  title("(a) State boundaries", line = 0.25, cex.main = 1)
  plot(geom, col = "grey98", border = "grey86", lwd = 0.45)
  segments(nodes[edges[, 1], 1], nodes[edges[, 1], 2],
           nodes[edges[, 2], 1], nodes[edges[, 2], 2], col = "grey25", lwd = 0.85)
  points(nodes, pch = 21, bg = "white", cex = 0.57, lwd = 0.85)
  title("(b) Spatial weights network", line = 0.25, cex.main = 1)
}

draw_growth <- function() {
  previous <- par(no.readonly = TRUE)
  on.exit(par(previous))
  layout(rbind(1:3, rep(4, 3)), heights = c(4.8, 1))
  par(mar = c(0.05, 0.2, 1.65, 0.2), cex = 0.9)
  breaks <- c(-Inf, 0, 1, 2, 3, 4, Inf)
  colors <- c("#5596b3", "#fff2d0", "#fbd49b", "#f5a663", "#d4693b", "#99391e")
  titles <- c("(a) State output", "(b) Private capital", "(c) Employment")
  for (j in seq_along(fields)) {
    bins <- cut(growth[, j], breaks = breaks, right = FALSE, labels = FALSE)
    plot(geom, col = colors[bins], border = "grey35", lwd = 0.4)
    title(titles[j], line = 0.25, cex.main = 1)
  }
  par(mar = rep(0, 4))
  plot.new()
  legend("center", title = "Mean annual growth (%)", horiz = TRUE, bty = "n", cex = 0.94,
         fill = colors, border = "grey45", legend = c("< 0", "[0, 1)", "[1, 2)", "[2, 3)", "[3, 4)", "4 or more"))
}

# 参数与执行。EPS 导出与交互预览分别控制。
figure_dir <- project_dir  # 默认保存到当前绘图脚本所在目录。
save_plot <- FALSE  # 需要导出 EPS 时改为 TRUE。
show_plot <- interactive()

if (save_plot) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  network_eps <- file.path(figure_dir, "Fig-4-state-weights-map.eps")
  save_map_eps(network_eps, 8.4, 3.15, draw_network)
  message("EPS 已保存到 ", normalizePath(network_eps, mustWork = TRUE))
  growth_eps <- file.path(figure_dir, "Fig-5-state-growth-maps.eps")
  save_map_eps(growth_eps, 9.2, 2.95, draw_growth)
  message("EPS 已保存到 ", normalizePath(growth_eps, mustWork = TRUE))
}
if (show_plot) {
  draw_network()
  draw_growth()
}
