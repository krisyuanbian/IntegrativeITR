# From the source directory, run Rscript --vanilla tools/benchmark-robust.R.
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
  p <- if (wide) 120 else 6
  draw <- function(n) matrix(runif(n*p,-1,1),n,dimnames=list(NULL,paste0("X",1:p)))
  effect <- function(x) {
    if (scenario=="curved") 1.5*(x[,1]^2+x[,2]^2-.6) else x[,1]-.5*x[,2]
  }
  n <- if (wide) 90 else 180
  x <- draw(n)
  a <- ifelse(runif(n)<.7,1,-1)
  y <- x[,3] + a*effect(x) + runif(n,-1,1)
  d <- data.frame(x,A=a,Y=y,p=ifelse(a==1,.7,.3))
  kernel <- if (scenario=="curved") "rbf" else "linear"
  fits <- list()
  for (m in c("SepL","RWL","AOL","Q")) {
    for (k in if(m=="Q") 1L else c(1L,3L)) {
      label <- if(m=="Q") m else paste0(m,"-",k)
      fits[[label]] <- fit_single_itr(d,probability="p",method=m,lambda=c(.005,.05,.5),
                            loss="l2",seed=seed,kernel=kernel,crossfit=k,
                            nuisance_lambda=if(m=="Q") 0 else .1,crossfit_seed=seed+1000L)
    }
  }
  if (!wide) q <- DTRlearn2::ql(x,list(d$A),list(d$Y),K=1,pi=list(d$p),lasso=FALSE)
  forest <- grf::causal_forest(x,d$Y,as.numeric(d$A==1),W.hat=.7,
                               num.trees=300,num.threads=1,seed=seed)
  score <- grf::get_scores(forest)
  tree <- policytree::policy_tree(x,cbind(-score,score),depth=2,split.step=5)

  # All these fits share a feature map. Apply it once per batch and check
  # the resulting decisions against predict() for every fit in every run.
  ref <- fits[[1L]]
  features <- getFromNamespace(".features", "IntegrativeITR")
  beta <- do.call(cbind, lapply(fits, function(f) f$models[[1L]][[f$method]]$beta))
  set.seed(10000L + seed)
  correct <- regret <- 0
  for (j in seq_len(n_test %/% batch)) {
    z <- draw(batch)
    tau <- effect(z)
    rule <- 2 * (features(ref,cbind(1,z),1L) %*% beta > 0) - 1
    if (j == 1L) {
      probe <- as.data.frame(z[1:20,])
      expected <- vapply(fits,predict,numeric(20),newdata=probe,type="rule")
      stopifnot(all(rule[1:20,] == expected))
    }
    if (!wide) rule <- cbind(rule,DTRlearn2=as.numeric(predict(q,z,K=1)$treatment[[1]]))
    rule <- cbind(rule,forest=2*(predict(forest,z,num.threads=1)$predictions>0)-1,
                  tree=2*predict(tree,z)-3)
    stopifnot(nrow(rule)==batch,all(rule %in% c(-1,1)))
    correct <- correct + colSums(rule == sign(tau))
    regret <- regret + colSums(abs(tau) - rule*tau)
  }
  data.frame(scenario,seed,method=names(correct),accuracy=correct/n_test,
             regret=regret/n_test,row.names=NULL)
}
design <- expand.grid(scenario=c("linear","curved","wide"),seed=101:300,stringsAsFactors=FALSE)
pieces <- parallel::mclapply(seq_len(nrow(design)),function(i) {
  if (i %% 30L == 1L) message("Starting seed ", design$seed[i])
  do.call(run,as.list(design[i,]))
},mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(pieces,is.data.frame,logical(1))))
out <- do.call(rbind,pieces)
stopifnot(nrow(out)==5800L,all(is.finite(out$accuracy)),all(is.finite(out$regret)))
write.csv(out,"tools/robust-results.csv",row.names=FALSE)
print(aggregate(cbind(accuracy,regret)~scenario+method,out,mean))
