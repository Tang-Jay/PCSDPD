# Independent finite-difference check of every working-score block.
files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "panel.R"), local = TRUE)
set.seed(42011)
n <- 6; periods <- 3
adj <- as.matrix(dist(cbind(1:n,0)))<=1
diag(adj) <- FALSE
W <- adj/rowSums(adj)
design <- cbind(rnorm(n*periods),rep(rbinom(n,1,.5),periods))
response <- matrix(rnorm(n*periods),n)
lagged <- cbind(rnorm(n),response[,1:(periods-1)])
theta <- c(.7,.4,.2,1.3,-.25)
objective <- function(v) {
  B <- diag(n)-v[5]*W
  e <- B %*% (response - v[3]*lagged - matrix(design %*% v[1:2],n))
  periods*as.numeric(determinant(B,logarithm=TRUE)$modulus)-
    n*periods/2*log(v[4])-sum(e^2)/(2*v[4])
}
derivative <- vapply(1:5,function(j) {
  shift <- diag(5)[,j]*1e-5
  (objective(theta+shift)-objective(theta-shift))/(2e-5)
},numeric(1))
omega <- scores(response,lagged,design,theta[1:2],theta[3],theta[4],spatial_filter(W,theta[5]))
score <- colSums(omega)[c(1,2,4,3,5)] / c(rep(theta[4],3),2*theta[4]^2,2*theta[4])
stopifnot(max(abs(score-derivative)) < 1e-7)
print(max(abs(score-derivative)))
