files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
script <- if (length(files)) tail(files, 1)[[1]] else sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
project_dir <- if (length(script)) dirname(normalizePath(script)) else getwd()
source(file.path(dirname(project_dir), "common", "figure-output.R"), local = TRUE)
data_dir <- file.path(project_dir, "data")
results_dir <- file.path(project_dir, "results")
figure_dir <- manuscript_figure_dir(project_dir)

source(file.path(dirname(project_dir), "common", "panel.R"), local = TRUE)
load(file.path(data_dir, "Produc.rda"))
load(file.path(data_dir, "usaww.rda"))
states <- rownames(usaww)
stopifnot(identical(states,colnames(usaww)),setequal(states,as.character(Produc$state)),
          !anyDuplicated(Produc[c("state","year")]),all(diag(usaww)==0),
          max(abs(rowSums(usaww)-1))<1e-12)
years <- 1978:1986
keys <- as.vector(outer(states,years,paste))
order_id <- match(keys,paste(Produc$state,Produc$year))
stopifnot(!anyNA(order_id))
pct <- function(field) {
  level <- matrix(Produc[[field]][order_id],length(states))
  stopifnot(all(is.finite(level)),all(level>0))
  100*(log(level[,-1])-log(level[,-ncol(level)]))
}
growth <- pct("gsp")
response <- growth[,-1]
lagged <- growth[,-ncol(growth)]
design <- cbind(private=as.vector(pct("pc")[,-1]),employment=as.vector(pct("emp")[,-1]),constant=1)
n <- nrow(response); T <- ncol(response); N <- n*T
fit_at <- function(lambda) {
  B <- diag(n)-lambda*usaww
  xf <- matrix(B %*% matrix(design,n),N)
  ols <- lm.fit(cbind(xf,as.vector(B %*% lagged)),as.vector(B %*% response))
  variance <- mean(ols$residuals^2)
  list(coef=unname(ols$coefficients), variance=variance,
       objective=N/2*log(variance)-T*as.numeric(determinant(B,logarithm=TRUE)$modulus))
}
lambda <- optimize(function(l) fit_at(l)$objective,c(-.98,.98),tol=1e-10)$minimum
fit <- fit_at(lambda)
rho <- fit$coef[4]
stopifnot(abs(rho)<1, abs(lambda)<.9799)
theta <- c(fit$coef[1:3],rho,fit$variance,lambda)
names(theta) <- c("private","employment","constant","rho","variance","lambda")
dir.create(results_dir, showWarnings = FALSE)
write.csv(data.frame(parameter=names(theta),estimate=theta),file.path(results_dir, "estimates.csv"),row.names=FALSE)
# 给定空间系数，滤后最小二乘和残差二阶矩使前五个样本得分均值为零。
profile_space_score <- function(l) {
  f <- fit_at(l)
  omega <- scores(response, lagged, design, f$coef[1:3], f$coef[4],
                  f$variance, spatial_filter(usaww, l))
  mean(omega[, "space"])
}
el_lambda <- uniroot(profile_space_score, c(-.98, .98), tol = 1e-13)$root
el_fit <- fit_at(el_lambda)
el_theta <- setNames(c(el_fit$coef, el_fit$variance, el_lambda), names(theta))
el_omega <- scores(response, lagged, design, el_fit$coef[1:3], el_fit$coef[4],
                   el_fit$variance, spatial_filter(usaww, el_lambda))
# 完整得分根也是各投影的一个最大点，分别核验每个经验似然比。
el_ranks <- c(ncol(el_omega), 1, 2, 4)
el_ratios <- test_scores(el_omega, el_ranks)
stopifnot(max(abs(colMeans(el_omega))) < 1e-9, all(abs(el_ratios) < 1e-8))
el_estimates <- data.frame(method = c("EL", "PCEL1", "PCEL2", "PCEL4"),
                           rank = el_ranks, statistic = el_ratios)
for (parameter in names(el_theta)) el_estimates[[parameter]] <- el_theta[[parameter]]
write.csv(el_estimates, file.path(results_dir, "empirical-el-estimates.csv"), row.names = FALSE)

get_omega <- function(r,l) scores(response,lagged,design,theta[1:3],r,theta[5],spatial_filter(usaww,l))
omega0 <- get_omega(rho,lambda)
stopifnot(max(abs(colMeans(omega0)))<1e-4)
axes <- eigen(crossprod(omega0)/N,symmetric=TRUE)
loadings <- t(axes$vectors)
colnames(loadings) <- c("private","employment","constant","variance","time","space")
write.csv(data.frame(component=seq_along(theta),eigenvalue=axes$values,
                     share=axes$values/sum(axes$values),loadings),
          file.path(results_dir, "empirical-spectrum.csv"),row.names=FALSE)
ranks <- c(1,2,4,6)
# Two-dimensional slices at the unrestricted QML values of the four nuisance coordinates.
rvals <- sort(unique(c(seq(-.9,.9,by=.04),rho,0)))
lvals <- sort(unique(c(seq(-.9,.9,by=.04),lambda,0)))
slices <- lapply(lvals,function(l) {
  spatial <- spatial_filter(usaww,l)
  do.call(rbind,lapply(rvals,function(r) {
    omega <- scores(response,lagged,design,theta[1:3],r,theta[5],spatial)
    val <- test_scores(omega,ranks)
    data.frame(rho=r,lambda=l,rank=ranks,stat=val,accepted=val<=qchisq(.95,ranks))
  }))
})
slices <- do.call(rbind,slices)
write.csv(slices,file.path(results_dir, "empirical-slices.csv"),row.names=FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
open_eps(file.path(figure_dir, "empirical-slices.eps"), width = 8.5, height = 2.45, pointsize = 11)
par(mfrow=c(1,4), pty="s", mar=c(2.5,2.7,1.5,.4), mgp=c(1.6,.45,0),
    tcl=-.25, cex=.94)
for(s in ranks) {
  a <- slices[slices$rank==s,]
  image(rvals,lvals,matrix(as.numeric(a$accepted),length(rvals)),zlim=c(0,1),
        breaks=c(-.5,.5,1.5),col=c("white","#82b7c5"),xlab=expression(rho),ylab=expression(lambda),
        main=if(s==6) "Full EL" else paste("Rank",s))
  abline(h=0,v=0,col="grey65",lty=3); points(rho,lambda,pch=3,cex=1.4)
}
dev.off()

raw <- response - rho*lagged - matrix(design %*% theta[1:3], n)
filtered <- (diag(n)-lambda*usaww) %*% raw
moran <- function(u) {
  centered <- u-mean(u)
  sum(centered*(usaww %*% centered))/sum(centered^2)
}
write.csv(data.frame(year=1980:1986,raw_moran=apply(raw,2,moran),
                     filtered_moran=apply(filtered,2,moran)),
          file.path(results_dir, "empirical-diagnostics.csv"),row.names=FALSE)
write.csv(data.frame(adjacent_year_filtered_correlation=cor(as.vector(filtered[,-1]),as.vector(filtered[,-T]))),
          file.path(results_dir, "empirical-serial.csv"),row.names=FALSE)
