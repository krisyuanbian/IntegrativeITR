library(IntegrativeITR)
# The treatment contrast is 2*X. The two equally likely X values let us
# integrate each fitted rule exactly without using the evaluation outcomes.
simulate <- function(n, allocation) {
  X <- sample(c(-1,1),n,replace=TRUE)
  A <- ifelse(runif(n)<allocation,1,-1)
  data.frame(X,A,Y=.5*X+A*X+rnorm(n),p=ifelse(A==1,allocation,1-allocation))
}
run <- function(allocation) {
  fit <- fit_single_itr(simulate(120,allocation),method="Q",lambda=.02,probability="p")
  x <- data.frame(X=c(-1,1))
  truth <- mean(x$X*predict(fit,x,type="rule"))
  do.call(rbind,lapply(1:1000,function(i) {
    t <- evaluate_itr(fit,simulate(500,allocation),conf_level=.95)
    data.frame(allocation,i,truth,value=t$value,se=t$value_se,
               value_covered=t$value_lower<=truth && truth<=t$value_upper,
               benefit_covered=t$benefit_lower<=2*truth && 2*truth<=t$benefit_upper)
  }))
}
set.seed(125)
out <- rbind(run(.5),run(.7))
write.csv(out,"tools/coverage-results.csv",row.names=FALSE)
print(aggregate(cbind(value,se,value_covered,benefit_covered)~allocation,out,mean))
