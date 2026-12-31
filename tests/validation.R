library(IntegrativeITR)
set.seed(712)
before <- .Random.seed
d <- simulate_itr(c(102, 114), p = 4, seed = 10)
d <- lapply(d, function(x) transform(x, p = ifelse(A == 1, .65, .35)))
models <- list(full = list(), sparse = list(loss = "logit.lasso", method = "IntLS"),
               curved = list(kernel = "rbf", method = "SepL"))
run <- function(data) cv_itr(data, candidates = models, formula = Y ~ X1 + X2 + X3,
   probability = "p", outer = 3, inner = 2, folds = 2, lambda = c(.03, .1),
   kappa = c(0, .2), seed = 432, standardize = TRUE)
a <- run(d)
stopifnot(identical(.Random.seed, before), nrow(a$selections) == 6,
          all(a$final$choice %in% names(a$final$fits)))
other <- d
for (j in 1:2) {
  r <- a$predictions[a$predictions$study == names(d)[j], ]
  stopifnot(identical(r$row, seq_len(nrow(d[[j]]))))
  good <- (r$score > 0) == (d[[j]]$A == 1)
  value <- weighted.mean(d[[j]]$Y[good], 1 / d[[j]]$p[good])
  stopifnot(abs(a$performance$value[j] - value) < 1e-10)
  held <- r$fold == 1
  other[[j]]$Y[held] <- -3 * d[[j]]$Y[held] + 10
}
# Change both held-out trials. The models and predictions for fold 1
# must not respond, even when selection and borrowing are enabled.
b <- run(other)
rows <- a$predictions$fold == 1
stopifnot(identical(a$predictions[rows, ], b$predictions[rows, ]),
          identical(a$inner_value[[1]], b$inner_value[[1]]))
h <- fit_itr(d, Y ~ X1 + X2 + X3, probability = "p", kappa = 1, kappa2 = .2)
te <- simulate_itr(200, p = 4, seed = 813)
te <- lapply(te, function(x) transform(x, p = ifelse(A == 1, .65, .35)))
g <- borrowing_itr(h, te)
v <- evaluate_itr(h, te)
stopifnot(identical(g$value, v$value), all(g$gain[g$method == "SepL"] == 0),
          all(g$effective_n <= g$matches + 1e-9),
          max(abs(g$changed - g$to_shared - g$from_shared)) < 1e-10,
          identical(g$changed, v$changed_from_SepL))
stopifnot(inherits(try(cv_itr(d, outcome = "Y", formula = X4 ~ X1 + X2),
                         silent = TRUE), "try-error"))
tie <- cv_itr(d, list(first = list(), second = list()), outer = 2, inner = 2,
              lambda = .05, kappa = 0, folds = 2, refit = FALSE)
stopifnot(all(tie$selections$candidate == "first"), is.null(tie$final))
