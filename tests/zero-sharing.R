library(IntegrativeITR)
d <- simulate_itr(c(83, 103), p=4, seed=148)
t <- simulate_itr(125, p=4, seed=35)
for (kernel in c("linear","rbf")) for (k in c(0,.2)) {
  fit <- fit_itr(d,protocol="enhanced",lambda=.03,kappa=k,kappa2=0,kernel=kernel,standardize=TRUE)
  for (j in 1:2) {
    models <- fit$models[[j]]
    for (i in if (k==0) 2:3 else 3L) {
      a <- models[[i]]
      b <- models[[i-1L]]
      stopifnot(identical(a$beta,b$beta),identical(a$objective,b$objective),
                a$evaluations==0L, a$solver=="reuse")
    }
  }
  tab <- gain_itr(fit,t,reference="previous")
  stopifnot(all(tab$changed[tab$method=="IntLF"]==0))
}
# Tuning deliberately ties on the same decision set.
fixed <- fit_itr(d,protocol="enhanced",lambda=.03,kappa=c(0,1e-14),kappa2=c(0,1e-14))
for (models in fixed$models) for (stage in models[c("IntLS","IntLF")])
  stopifnot(stage$penalty==0, identical(stage$beta,models$SepL$beta),
            identical(dim(stage$fold_values),c(3L,2L)))
