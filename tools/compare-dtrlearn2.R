# Run from the source root with the local release and DTRlearn2 installed.
# No external model is fitted by the IntegrativeITR package itself.
library(IntegrativeITR)
print(sapply(c("IntegrativeITR","DTRlearn2","WeightSVM","kernlab","glmnet"),
             function(pkg) as.character(packageVersion(pkg))))
check <- function(seed, q, kernel) {
  set.seed(seed)
  n <- 110L
  draw <- function(size) matrix(runif(size * 4L,-1,1),size,4L,
                                dimnames=list(NULL,paste0("X",1:4)))
  H <- draw(n)
  A <- ifelse(runif(n) < q, 1, -1)
  p <- ifelse(A == 1,q,1-q)
  Y <- 4 + H[,3] + A*(H[,1]-.5*H[,2]) + runif(n,-1,1)
  test <- draw(100000L)
  # All fits for one seed and allocation use the same Gaussian kernel and
  # training profiles, possibly in a different order. Compute its test matrix
  # once in blocks so intermediate distances are limited to 5,000 rows.
  if (kernel == "rbf") {
    K <- matrix(0, nrow(test), n)
    for (start in seq(1L, nrow(test), by=5000L)) {
      i <- start:min(start+4999L, nrow(test))
      K[i,] <- kernlab::kernelMatrix(kernlab::rbfdot(sigma=.5),test[i,],H)
    }
    probe <- c(1L,101L,201L,501L,nrow(test))
    project <- function(intercept, weights, centers, ord, reference) {
      stopifnot(all(centers == H[ord,,drop=FALSE]), length(weights)==n)
      scores <- as.numeric(intercept + K %*% weights[order(ord)])
      stopifnot(all(is.finite(scores)), max(abs(scores[probe]-reference)) < 1e-8)
      scores
    }
  }
  data <- data.frame(H,A,Y,p)
  r <- residuals(lm(Y ~ H))
  L <- A * sign(r)
  # Fit both orders for the same problem. Only swap two rows.
  order_for <- function(label) {
    j <- which(L==label)[1L]
    ord <- seq_len(n)
    ord[c(1L,j)] <- c(j,1L)
    ord
  }
  first <- order_for(1)
  second <- order_for(-1)
  external <- function(ord, solver, reward=Y, lasso=FALSE) {
    set.seed(99)
    ref <- DTRlearn2::owl(H=H[ord,,drop=FALSE], AA=A[ord], RR=reward[ord],
                         pi=p[ord], K=1L, n=n, res.lasso=lasso, loss="hinge",
                         c=4, sigma=.5, kernel=kernel, solver=solver, m=4)
    if (kernel == "linear") {
      scores <- as.numeric(predict(ref,H=test,K=1L)$fit[[1L]])
    } else {
      # Check the expansion against the public predict method on every fit.
      m <- ref[[1L]]
      stopifnot(m$sigma == .5)
      refscore <- as.numeric(predict(ref,H=test[probe,],K=1L)$fit[[1L]])
      scores <- project(m$beta0, m$alpha1, m$H, ord, refscore)
    }
    stopifnot(length(scores)==nrow(test), all(is.finite(scores)))
    scores
  }
  native <- function(method, frame=data, ord=seq_len(n)) {
    f <- fit_single_itr(frame, method=method, probability="p", loss="hinge",
                        lambda=1/8, kernel=kernel,
                        bandwidth=if(kernel=="rbf") sqrt(2))
    if (kernel == "linear") return(predict(f,as.data.frame(test),type="score"))
    beta <- coef(f)[[1L]]
    refscore <- predict(f,as.data.frame(test[probe,]),type="score")
    stopifnot(f$bandwidth[[1L]] == sqrt(2))
    project(beta[1L], beta[-1L], f$centers[[1L]], ord, refscore)
  }
  agree <- function(a,b) mean((a>0)==(b>0))
  ip <- external(first,"ipop")
  # Change only the baseline to DTRlearn2's default four-fold CV lasso.
  ip_lasso <- external(first,"ipop",lasso=TRUE)
  im <- external(second,"ipop")
  sp <- external(first,"svm")
  sm <- external(second,"svm")
  raw <- native("OWL")
  residual <- native("RWL",data[first,],first)
  shifted <- transform(data,Y=Y+5)
  # Isolate ONLY the optimizer. This pseudo-classification data set
  # supplies DTRlearn2's OLS labels and original observation weights.
  # It is never treated as an evaluation cohort or used for tuning.
  ols <- native("OWL", transform(data,A=L,Y=abs(r)))
  # Every rule is evaluated on the same new patients. The simulation
  # gives the conditional mean under either treatment, so no test outcomes
  # or inverse-probability estimates are needed for this comparison.
  baseline <- 4 + test[, 3]
  effect <- test[, 1] - 0.5 * test[, 2]
  value <- function(score) mean(baseline + ifelse(score > 0, 1, -1) * effect)
  data.frame(seed,allocation=q,kernel,
      ipop_vs_ols=agree(ip,ols), ipop_vs_rwl=agree(ip,residual),
      ipop_vs_raw=agree(ip,raw), ipop_order=agree(ip,im), svm_order=agree(sp,sm),
      svm_positive=agree(sp,ip),svm_negative=agree(sm,im),
      svm_negative_correlation=cor(sm,im),
      rwl_order=agree(residual,native("RWL",data[second,],second)),
      ipop_shift=agree(ip,external(first,"ipop",Y+5)),
      rwl_shift=agree(residual,native("RWL",shifted[first,],first)),
      raw_shift=agree(raw,native("OWL",shifted)),
      ols_score_mae=mean(abs(ip-ols)), rwl_score_mae=mean(abs(ip-residual)),
      lasso_vs_ols=agree(ip_lasso,ip), lasso_vs_rwl=agree(ip_lasso,residual),
      lasso_vs_raw=agree(ip_lasso,raw),
      value_plus=value(rep(1, nrow(test))), value_minus=value(rep(-1, nrow(test))),
      value_optimal=mean(baseline + abs(effect)),
      value_raw=value(raw), value_rwl=value(residual),
      value_ols=value(ip), value_lasso=value(ip_lasso))
}
design <- expand.grid(seed=101:300, q=c(.5,.7), kernel=c("linear","rbf"),
                      stringsAsFactors=FALSE)
# Set MC_CORES on macOS or Linux to parallelize independent repetitions.
workers <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("MC_CORES","1"))
stopifnot(workers >= 1L)
results <- parallel::mclapply(seq_len(nrow(design)),function(i) {
  if (i %% 10 == 0) message("Problem ", i, " of ", nrow(design))
  do.call(check, as.list(design[i,]))
}, mc.cores=workers, mc.set.seed=FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
out <- do.call(rbind, results)
stopifnot(nrow(out) == 4L * 200L)
estimates <- out[paste0("value_", c("plus", "minus", "raw", "rwl", "ols", "lasso"))]
stopifnot(all(is.finite(as.matrix(estimates))),
          all(as.matrix(estimates) <= out$value_optimal + 1e-12))
write.csv(out,"inst/extdata/dtrlearn2-matched.csv",row.names=FALSE)
print(aggregate(. ~ allocation + kernel, out[-1], mean))
