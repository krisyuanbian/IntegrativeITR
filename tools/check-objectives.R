# Numerical audit only. Run from the repository root with IntegrativeITR
# and kernlab installed. No changes to the package or historical functions.
library(IntegrativeITR)
stopifnot(requireNamespace("kernlab", quietly = TRUE))
phi <- function(t) ifelse(t <= -1, -t, ifelse(t >= 1, 0, (1-t)^2/4))

# For w >= 0, w phi(t) = max_{0 <= v <= w} v(1-t) - v^2/w.
# For unpenalized intercept b and slope theta in the training feature space
# t = a*b + Z theta. For fixed penalties and donor the dual is a box QP
# with a'v=0. Its feasible objective lower-bounds the optimum.
audit <- function(a, Z, w, lambda, bfgs) {
  keep <- w > 0
  a <- a[keep]
  Z <- Z[keep, , drop=FALSE]
  w <- w[keep]
  stopifnot(lambda > 0, any(a>0), any(a<0))
  # Change variable to v = sqrt(w) * u for a well-scaled diagonal.
  q <- sqrt(w)
  H <- diag(2, length(w)) + tcrossprod(Z * q)/(2*lambda)
  fit <- kernlab::ipop(c = -q, H = H, A = t(a*q), b = 0,
                      l = numeric(length(w)), u = q, r = 0,
                      sigf = 10, maxiter = 120)
  stopifnot(kernlab::how(fit) == "converged")
  v <- pmax(0, pmin(w, q * as.numeric(kernlab::primal(fit))))
  # Round inwards to retain feasibility on both sides of the equality.
  positive <- sum(v[a>0]*a[a>0])
  negative <- -sum(v[a<0]*a[a<0])
  stopifnot(min(positive,negative)>0)
  if (positive > negative) v[a>0] <- v[a>0]*negative/positive
  if (positive < negative) v[a<0] <- v[a<0]*positive/negative
  stopifnot(abs(sum(a*v)) < 1e-12, all(v>=0), all(v <= w))
  theta <- drop(crossprod(Z,v))/(2*lambda)
  lb <- sum(v - v^2/w) - lambda * sum(theta^2)
  eta <- drop(Z %*% theta)
  loss <- function(b) sum(w * phi(a*b + eta)) + lambda*sum(theta^2)
  # Bracket the 1D minimum using the breakpoints of every nonconstant term.
  limits <- range(c((-1-eta[a!=0])/a[a!=0], (1-eta[a!=0])/a[a!=0]))
  ub <- optimize(loss, limits, tol=1e-10)$objective
  stopifnot(ub - lb >= -1e-10, ub - lb < 1e-7, bfgs - lb > -1e-9)
  c(lower = lb, upper = ub, bfgs = bfgs, qp_gap = ub - lb,
    excess_lower = max(0,bfgs - ub), excess_upper = max(0,bfgs - lb))
}

check <- function(seed, kernel) {
  linear <- kernel == "linear"
  d <- simulate_itr(100L, seed=seed, scenario=if (linear) "linear" else "nonlinear",
                    distribution = "normal")
  test <- simulate_itr(1000L, seed=seed+5678L, scenario=if (linear) "linear" else "nonlinear",
                       distribution = "normal")
  fit <- withCallingHandlers(fit_itr(d, seed=seed, kernel=kernel),
    warning=function(w) if (grepl("reached maxit",conditionMessage(w))) invokeRestart("muffleWarning"))
  trials <- lapply(d, function(data) as.matrix(data[,1:10]))
  do.call(rbind,lapply(1:2, function(j) {
    X <- trials[[j]]
    X2 <- trials[[3-j]]
    F <- X
    G <- X2
    Htest <- as.matrix(test[[j]][,1:10])
    if (!linear) {
      ker <- kernlab::rbfdot(sigma=1/fit$bandwidth[j]^2)
      K <- as.matrix(kernlab::kernelMatrix(ker,X))
      Htest <- as.matrix(kernlab::kernelMatrix(ker,Htest,X))
      J <- as.matrix(kernlab::kernelMatrix(ker,X2,X))
      U <- chol(K)
      F <- U |> t()
      G <- J %*% backsolve(U,diag(nrow(U)))
      stopifnot(max(abs(tcrossprod(F)-K)) < 1e-11, max(abs(tcrossprod(G,F)-J)) < 1e-11)
    }
    z <- d[[j]]
    A <- z$A
    donor <- function(rows) predict(fit,rows,3-j,type="score",method="SepL")
    s <- donor(d[[j]])
    s2 <- donor(d[[3-j]])
    m <- fit$models[[j]]
    do.call(rbind,lapply(names(m), function(stage) {
      y <- z$Y
      if(stage!="SepL") y <- y + .5*m$IntLS$penalty*sign(A*s)
      r <- residuals(lm(y ~ X))
      a <- A*sign(r)
      Z <- F*a
      w <- 2*abs(r)/nrow(F)
      if (stage=="IntLF" && m$IntLF$penalty>0) {
        a <- c(a, s2)
        Z <- rbind(Z, G*s2)
        w <- c(w,rep(m$IntLF$penalty/nrow(G),nrow(G)))
      }
      b <- m[[stage]]$beta
      theta <- if (linear) b[-1] else drop(U %*% b[-1])
      value <- sum(w * phi(a*b[1] + drop(Z %*% theta))) + m$SepL$penalty * sum(theta^2)
      stopifnot(abs(value - m[[stage]]$objective) < 1e-9)
      bounds <- audit(a,Z,w,m$SepL$penalty,value)
      # Restart BFGS in the original coordinates. The target penalties and
      # donor scores stay fixed. This is distinct from retuning both trials.
      P <- if (linear) diag(ncol(Z)) else U
      D <- cbind(a, Z %*% P)
      objective <- function(coef) {
        sum(w * phi(drop(D %*% coef))) + m$SepL$penalty * sum((P %*% coef[-1])^2)
      }
      gradient <- function(coef) {
        margin <- drop(D %*% coef)
        der <- pmax(-1, pmin(0,(margin-1)/2))
        drop(crossprod(D,w*der)) + c(0, 2*m$SepL$penalty*crossprod(P,P %*% coef[-1]))
      }
      positive <- function(coef) drop(cbind(1,Htest) %*% coef) > 0
      stopifnot(abs(objective(b)-value) < 1e-9,
                abs(max(abs(gradient(b))) - m[[stage]]$gradient_max) < 1e-8,
                all(positive(b) == (predict(fit,test[[j]],j,type="rule",method=stage)>0)))
      cont <- optim(b,objective,gradient,method="BFGS",control=list(maxit=1000L))
      stopifnot(cont$convergence %in% 0:1, cont$value <= value + 1e-10,
                cont$value >= bounds["lower"] - 1e-9)
      data.frame(seed,kernel,trial=j,stage,hit_cap=m[[stage]]$convergence==1,
                 gradient=m[[stage]]$gradient_max,as.list(bounds),
                 continued_cap=cont$convergence==1,continued_objective=cont$value,
                 continued_excess_upper=max(0,cont$value-bounds["lower"]),
                 continued_changes=sum(positive(b)!=positive(cont$par)))
    }))
  }))
}
results <- do.call(rbind,lapply(c("linear","rbf"),function(k)
  do.call(rbind,lapply(1235:1239,check,kernel=k))))
path <- commandArgs(trailingOnly = TRUE)
if (length(path)) write.csv(results, path[[1L]], row.names = FALSE)
print(aggregate(cbind(qp_gap,excess_upper,gradient)~kernel+hit_cap,results,max))
print(with(results,table(kernel,hit_cap)))
print(aggregate(cbind(excess_upper,gradient)~kernel+stage,results,median))
print(aggregate(cbind(excess_upper,continued_excess_upper)~kernel+hit_cap,results,max))
print(aggregate(cbind(continued_cap,continued_changes)~kernel+hit_cap,results,sum))
print(sessionInfo())
