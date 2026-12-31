library(IntegrativeITR)
if (requireNamespace("jsonlite", quietly=TRUE)) {
  d <- simulate_itr(c(70,80))[[1]]
  fit <- fit_single_itr(d,method="Q",lambda=.05)
  path <- tempfile(fileext=".html")
  explore_itr(fit,d,path,n=11)
  html <- readLines(path)
  data <- jsonlite::fromJSON(html[grep("application/json",html)+1])
  stopifnot(identical(dim(data$scores),c(1L,121L)),length(data$labels)==1)
  ref <- d[1,,drop=FALSE]
  ref[fit$spec$covariates] <- lapply(d[fit$spec$covariates],median)
  ref$X1 <- min(d$X1)
  ref$X2 <- min(d$X2)
  stopifnot(abs(predict(fit,ref,type="score")-data$scores[1,1])<1e-9)
}
