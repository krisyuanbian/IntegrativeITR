# From the source directory, run Rscript --vanilla tools/benchmark-expanded.R.
# On macOS or Linux, set MC_CORES to run repetitions in parallel.
library(IntegrativeITR)
workers <- if (.Platform$OS.type == "windows") 1L else as.integer(Sys.getenv("MC_CORES", "1"))
stopifnot(workers >= 1L)
batch <- 5000L
n_test <- 100000L
stopifnot(n_test %% batch == 0L)
run <- function(scenario, seed) {
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  wide <- scenario == "wide"
  curve <- scenario == "curved"
  p <- if (wide) 120 else 6
  draw <- function(n) matrix(runif(n*p,-1,1),n,dimnames=list(NULL,paste0("X",1:p)))
  effect <- function(x) {
    if (curve) 1.5*(x[,1]^2+x[,2]^2-.6) else x[,1]-.5*x[,2]
  }

  # Keep the same training covariates and errors across allocation ratios.
  n <- if (wide) 90 else 180
  x <- draw(n)
  u <- runif(n)
  noise <- runif(n,-1,1)
  methods <- if (wide) c("OWL","Q") else c("SepL","OWL","RWL","AOL","Q")
  settings <- expand.grid(method=methods,kernel=if(curve) c("linear","rbf") else "linear",
                          allocation=c(.5,.7),stringsAsFactors=FALSE)
  fits <- lapply(seq_len(nrow(settings)),function(i) {
    q <- settings$allocation[i]
    a <- ifelse(u<q,1,-1)
    y <- 5 + x[,3] + a*effect(x) + noise
    train <- data.frame(x,A=a,Y=y,p=ifelse(a==1,q,1-q))
    fit_single_itr(train,method=settings$method[i],kernel=settings$kernel[i],
                   probability="p",lambda=c(.005,.05,.5),loss="l2",seed=seed)
  })

  # Use the same independent test patients as benchmark-robust.R. Within
  # each kernel, reuse the feature map across methods and allocations.
  features <- getFromNamespace(".features", "IntegrativeITR")
  groups <- split(seq_along(fits),settings$kernel)
  beta <- lapply(groups,function(idx) {
    do.call(cbind,lapply(fits[idx],function(f) f$models[[1L]][[f$method]]$beta))
  })
  correct <- regret <- numeric(length(fits))
  set.seed(10000L + seed)
  for (j in seq_len(n_test %/% batch)) {
    z <- draw(batch)
    tau <- effect(z)
    for (k in names(groups)) {
      idx <- groups[[k]]
      ref <- fits[[idx[1L]]]
      rule <- 2 * (features(ref,cbind(1,z),1L) %*% beta[[k]] > 0) - 1
      if (j == 1L) {
        probe <- as.data.frame(z[1:20,])
        expected <- vapply(fits[idx],predict,numeric(20),newdata=probe,type="rule")
        stopifnot(all(rule[1:20,] == expected))
      }
      correct[idx] <- correct[idx] + colSums(rule == sign(tau))
      regret[idx] <- regret[idx] + colSums(abs(tau) - rule*tau)
    }
  }
  data.frame(scenario,allocation=settings$allocation,seed,method=settings$method,
             kernel=settings$kernel,accuracy=correct/n_test,regret=regret/n_test)
}
design <- expand.grid(scenario=c("linear","curved","wide"),seed=101:300,stringsAsFactors=FALSE)
pieces <- parallel::mclapply(seq_len(nrow(design)),function(i) {
  if (i %% 30L == 1L) message("Starting seed ", design$seed[i])
  do.call(run,as.list(design[i,]))
},mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(pieces,is.data.frame,logical(1))))
out <- do.call(rbind,pieces)
stopifnot(nrow(out)==6800L,all(is.finite(out$accuracy)),all(is.finite(out$regret)))
write.csv(out,"tools/expanded-results.csv",row.names=FALSE)
print(aggregate(cbind(accuracy,regret)~scenario+allocation+method+kernel,out,mean))
