library(IntegrativeITR)
# Reconstruct the normal equations from observed arms, outcomes, known
# probabilities and design columns. No internal package helpers are used.
set.seed(126)
trial <- function(n,q) {
  x <- runif(n,-1,1)
  u <- runif(n,-1,1)
  a <- ifelse(runif(n)<q,1,-1)
  data.frame(A=a,Y=4+x+a*(x-u/2)+runif(n,-1,1),
             x,u,p=ifelse(a==1,q,1-q))
}
studies <- list(first=trial(130,.67),second=trial(151,.42))
lambda <- .07
kappa <- .3
kappa2 <- .15
X <- lapply(studies,function(d) model.matrix(~x+u,d))
normal <- function(d, m, source=NULL, beta=NULL) {
  D <- model.matrix(~x+u,d)
  n <- nrow(D)
  y <- d$Y
  if (m %in% c("IntLS","IntLF"))
    y <- y + kappa * d$p * sign(d$A * drop(D %*% beta))
  if (m!="OWL") {
    w <- if (m=="RWL") 1/d$p else (1-d$p)/d$p
    y <- y - drop(D %*% solve(crossprod(D,w*D),crossprod(D,w*y)))
  }
  lhs <- crossprod(D,abs(y)/d$p*D)/n + diag(c(0,lambda,lambda))
  rhs <- crossprod(D,d$A*y/d$p)/n
  if (m=="IntLF") {
    M <- source * drop(source %*% beta)
    lhs <- lhs + kappa2 * crossprod(M)/nrow(M)
    rhs <- rhs + kappa2 * colMeans(M)
  }
  drop(solve(lhs,rhs))
}
pair <- fit_itr(studies,probability="p",loss="l2",lambda=lambda,
                kappa=kappa,kappa2=kappa2)
for (j in 1:2) {
  d <- studies[[j]]
  donor <- normal(studies[[3-j]],"SepL")
  for (m in c("SepL","IntLS","IntLF","RWL","OWL")) {
    actual <- if (m %in% pair$methods) coef(pair,m)[,j] else
      coef(fit_itr(d,probability="p",method=m,loss="l2",lambda=lambda))[,1]
    stopifnot(max(abs(normal(d,m,X[[3-j]],donor)-actual))<1e-9)
  }
}
# Conditions for a weighted hinge optimum. The box multipliers of
# observations on the margin are determined by stationarity.
d <- studies[[1]]
Z <- X[[1]]
for (m in c("RWL","OWL")) {
  r <- if(m=="OWL") d$Y else residuals(lm(Y~x+u,d,weights=1/p))
  L <- d$A*sign(r)
  cap <- abs(r)/d$p/nrow(d)
  fit <- function(data) fit_itr(data,method=m,probability="p",loss="hinge",lambda=lambda)
  b <- coef(fit(d))[,1]
  margins <- drop(Z %*% b)*L
  on <- abs(margins-1) < 1e-5
  G <- Z*L
  alpha <- cap * (margins < 1 & !on)
  target <- 2*lambda*c(0,b[-1])
  if(any(on)) {
    M <- t(G[on,,drop=FALSE])
    goal <- target-crossprod(G,alpha)
    # A constant classifier can put a whole arm exactly on the margin.
    # In that case many feasible vectors satisfy the stationarity equation.
    alpha[on] <- optim(cap[on]/2, function(a) sum((M%*%a-goal)^2),
                       function(a) drop(2*crossprod(M,M%*%a-goal)),
                       method="L-BFGS-B", lower=0, upper=cap[on],
                       control=list(factr=1,pgtol=1e-11))$par
  }
  stopifnot(min(alpha)> -1e-6,max(alpha-cap)<1e-6,
            max(abs(crossprod(G,alpha)-target))<1e-6,
            max(abs(b-coef(fit(d[nrow(d):1,]))[,1]))<1e-5)
}
# A trial can now take a plain fold vector. Existing list form is equivalent.
folds <- rep(1:3,length.out=nrow(d))
a <- fit_itr(d,method="RWL",probability="p",folds=folds)
b <- fit_single_itr(d,method="RWL",probability="p",folds=list(folds))
stopifnot(identical(a,b))
for (m in c("OWL","RWL")) {
  getb <- function(data) coef(fit_itr(data,method=m,probability="p",
                                     loss="l2",lambda=.05))
  delta <- max(abs(getb(d)-getb(transform(d,Y=Y+5))))
  stopifnot(if(m=="OWL") delta > .001 else delta < 1e-9)
}
