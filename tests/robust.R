library(IntegrativeITR)
ns <- asNamespace("IntegrativeITR")
set.seed(415)
d <- simulate_itr(c(96,105), p=4, seed=37)
x <- model.matrix(~ X1 + X2, d[[1]])
y <- d[[1]]$Y
w <- runif(length(y), .5, 1.5)
train <- seq_along(y) <= 76
mu <- apply(x[train,-1],2,weighted.mean,w=w[train])
Z <- sweep(x[,-1],2,mu)
scale <- sqrt(apply(Z[train,]^2,2,weighted.mean,w=w[train]))
Z <- cbind(1,sweep(Z,2,scale,"/"))
W <- diag(w[train]/sum(w[train]))
X <- Z[train,]
b <- solve(t(X)%*%W%*%X + diag(c(0,.2,.2)),t(X)%*%W%*%y[train])
pred <- ns$.nuisance_mean(x,y,w,train,!train,.2)
stopifnot(max(abs(pred-Z[!train,]%*%b))<1e-10)
# Modifying held-out outcomes cannot change their own baseline predictions.
z <- list(raw=x,a=d[[1]]$A,group=seq_along(y))
ctrl <- list(crossfit=3L,crossfit_seed=10L,nuisance_lambda=.1)
ids <- ns$.nuisance_folds(z,ctrl)
f <- function(y) ns$.nuisance_predict(z,y,w,ctrl)
stopifnot(identical(f(y)[ids==1],f(y+100*(ids==1))[ids==1]))
dup <- ns$.nuisance_folds(list(a=rep(z$a,2),group=rep(z$group,2)),ctrl)
stopifnot(identical(dup,rep(ids,2)))
state <- .Random.seed
fit <- fit_itr(d,lambda=c(.02,.05),kappa=c(0,.1),nuisance_lambda=.1,crossfit=3)
stopifnot(identical(state,.Random.seed),bootstrap_itr(fit,d,B=3)$successful==3)
cv <- cv_itr(d,candidates=list(ridge=list(method="SepL",nuisance_lambda=.1,crossfit=2)),
             outer=2,inner=2,folds=2,lambda=.05)
stopifnot(cv$final$fits$ridge$nuisance$crossfit==2)
wide <- data.frame(d[[1]],matrix(rnorm(96*100),96))
for(m in c("RWL","AOL","SepL")) {
  g <- fit_single_itr(wide,method=m,loss="l2",lambda=.1,crossfit=3,nuisance_lambda=.1)
  stopifnot(all(is.finite(coef(g))))
}
# Reconstruct the held-out ratio and its influence-function standard error.
t <- simulate_itr(c(140,140),p=4,seed=55)[[1]]
t$p <- ifelse(t$A==1,.7,.3)
d1 <- d[[1]]
d1$p <- ifelse(d1$A==1,.7,.3)
r <- fit_single_itr(d1,probability="p",method="AOL",crossfit=2,lambda=.05)
v <- evaluate_itr(r,t,conf_level=.9)
u <- (predict(r,t)==t$A)/t$p
est <- sum(t$Y*u)/sum(u)
se <- sqrt(sum((u*(t$Y-est))^2)*nrow(t)/(nrow(t)-1))/sum(u)
stopifnot(abs(v$value_se-se)<1e-10,abs(v$value_lower-est+qnorm(.95)*se)<1e-10,
          abs(v$effective_n-sum(u)^2/sum(u^2))<1e-10)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
stopifnot(bad(fit_single_itr(d1,method="Q",crossfit=3)),bad(evaluate_itr(r,t,conf_level=1)),
          bad(fit_single_itr(d1,nuisance_lambda=-1)))
