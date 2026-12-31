library(IntegrativeITR)
bad <- function(x) inherits(try(x, silent = TRUE), "try-error")
# Keep the original fixture with a different selected method in each trial.
d <- simulate_itr(c(100, 120), p = 4, seed = 19, distribution = "normal")
test <- simulate_itr(c(500, 550), p = 4, seed = 21, distribution = "normal")
names(d) <- names(test) <- c("North", "South")
# Use genuinely different SepL comparators. A winner's internal SepL
# need not equal the prespecified independent procedure.
candidates <- list(local = list(method="SepL", loss="l2", lambda=.5),
                   both = list(method="IntLF", standardize=TRUE))
run <- function(x, margin, refit=TRUE, options=candidates)
  cv_itr(x, options, outer=3, inner=2, folds=2, lambda=.05, kappa=.8,
         kappa2=.3, min_gain=margin, refit=refit)
set.seed(613)
before <- .Random.seed
margin <- c(South=100, North=0)
fit <- run(d, margin)
stopifnot(identical(.Random.seed, before), inherits(fit, "itr_cv"),
          identical(fit$final$choice, c(North="both", South="local")))
for (i in seq_len(3)) {
  m <- fit$inner_value[[i]]
  expected <- ifelse(m["both",]-m["local",] > margin[colnames(m)], "both", "local")
  r <- subset(fit$selections, fold==i)
  stopifnot(all(r$candidate == expected[r$study]))
}
# Exact equality to the threshold keeps separate learning.
delta <- diff(fit$final$inner_value[,1])
equal <- run(d, unname(delta))
stopifnot(equal$final$choice["North"] == "local")
changed <- d
for (j in 1:2) {
  nm <- names(d)[j]
  r <- subset(fit$predictions, study==nm)
  held <- r$fold == 1
  changed[[j]]$Y[held] <- changed[[j]]$Y[held] + 100
  for (i in 1:3) {
    other <- lapply(names(d), function(k) {
      drop <- subset(fit$predictions, study==k)$fold == i
      d[[k]][!drop,]
    })
    local <- fit_itr(other, method="SepL", loss="l2", lambda=.5)
    stopifnot(identical(r$separate[r$fold==i],
                        predict(local,d[[j]][r$fold==i,], j, "score")))
  }
}
retry <- run(changed, margin)
held <- fit$predictions$fold == 1
stopifnot(identical(fit$predictions[held,], retry$predictions[held,]),
          identical(fit$inner_value[[1]], retry$inner_value[[1]]))
# Detached evaluation on new participants, allowing reversed trial order.
g <- gain_itr(fit, rev(test))
v <- evaluate_itr(fit, test, conf_level=.9)
ref <- fit$final$fits$local
b <- evaluate_itr(ref,test)
stopifnot(all(g$comparisons==1L), identical(g$separate_value,b$value),
          identical(g$value,v$value), identical(g$changed,v$changed_from_SepL),
          g$status[2]=="no_borrowing", g$gain[2]==0)
for (j in 1:2) {
  winner <- fit$final$fits[[fit$final$choice[j]]]
  for (what in c("rule","score","treatment"))
    stopifnot(identical(predict(fit,test[[j]],names(test)[j],type=what),
                        predict(winner,test[[j]],j,type=what)))
}
only <- run(d,100)
stopifnot(all(gain_itr(only,test)$comparisons==0L))
none <- run(d, .1, FALSE)
stopifnot(bad(predict(none, test[[1]], 1)), bad(gain_itr(none,test)),
          bad(evaluate_itr(none,test)), bad(gain_itr(fit,d)),
          bad(evaluate_itr(fit,d)), bad(predict(fit,test[[1]])),
          bad(gain_itr(fit,test,reference="all")), bad(run(d,c(0,.2))),
          bad(run(d, c(North=.1,West=.2))), bad(run(d, -1)), bad(run(d, Inf)),
          bad(run(d,.1,options=candidates[2])),
          bad(run(d,.1,options=c(candidates,list(extra=list(method="SepL"))))))
# Default mode retains the winner's own separate stage.
ordinary <- run(d, NULL)
o <- gain_itr(ordinary, test)
for (j in 1:2) {
  f <- ordinary$final$fits[[ordinary$final$choice[j]]]
  stopifnot(o$separate_value[j] == evaluate_itr(f,test,"SepL")$value[j])
}
