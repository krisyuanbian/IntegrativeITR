# Smoothed hinge loss, including the linear tail below -1.
.phi <- function(x) {
  out <- (1 - x)^2 / 4
  out[x >= 1] <- 0
  left <- x < -1
  out[left] <- -x[left]
  out
}

.dphi <- function(x) {
  out <- (x - 1) / 2
  out[x >= 1] <- 0
  out[x < -1] <- -1
  out
}

# The weighted residual operator is linear in the outcome. Project the
# observed outcome and donor adjustment together with one QR factorization,
# then recombine residuals for every kappa using only vector operations.
.prepare <- function(z, donor = NULL, donor_score = NULL, design = z$X, controls = NULL) {
  y <- z$y
  if (!is.null(donor)) donor_score <- drop(z$X %*% donor)
  if (!is.null(donor_score)) {
    support <- sign(z$a * donor_score)
    # A column per direct donor. Opposing votes cancel, ties contribute zero.
    if (is.matrix(support)) support <- rowMeans(support)
    y <- cbind(y, z$p * support)
  }
  w <- (1 - z$p) / z$p
  res <- .baseline_residuals(z, y, w, controls)
  function(kappa = 0) {
    residual <- if (is.null(donor_score)) res else res[, 1L] + kappa * res[, 2L]
    list(X = design, label = z$a * sign(residual), weight = abs(residual) / z$p)
  }
}

.risk <- function(beta, prepared, lambda, external, kappa2, inverse = 1) {
  margin <- prepared$label * drop(prepared$X %*% beta)
  loss <- if (is.null(prepared$prob)) prepared$weight * .phi(margin) else
    prepared$magnitude * .phi(margin) / prepared$prob
  value <- mean(loss) + lambda * sum((inverse * beta[-1L])^2)
  if (kappa2 != 0) {
    joint <- drop(external$X %*% beta) * external$score
    value <- value + kappa2 * mean(.phi(joint))
  }
  value
}

.gradient <- function(beta, prepared, lambda, external, kappa2, inverse = 1) {
  margin <- prepared$label * drop(prepared$X %*% beta)
  original <- !is.null(prepared$prob)
  if (original) {
    w <- prepared$magnitude * .dphi(margin) * prepared$label / prepared$prob
    g <- colMeans(prepared$X * w)
  } else {
    w <- prepared$weight * .dphi(margin) * prepared$label
    g <- drop(crossprod(prepared$X, w)) / nrow(prepared$X)
  }
  g[-1L] <- g[-1L] + 2 * lambda * inverse^2 * beta[-1L]
  if (kappa2 != 0) {
    joint <- drop(external$X %*% beta) * external$score
    v <- .dphi(joint) * external$score
    if (original) g <- g + kappa2 * colMeans(external$X * v)
    else g <- g + kappa2 * drop(crossprod(external$X, v)) / nrow(external$X)
  }
  g
}

.solve <- function(prepared, initial, lambda, external, kappa2, maxit, inverse = 1) {
  ans <- stats::optim(initial, .risk, .gradient, method = "BFGS",
                      prepared = prepared, lambda = lambda,
                      external = external, kappa2 = kappa2, inverse = inverse,
                      control = list(maxit = maxit))
  if (ans$convergence != 0L || any(!is.finite(ans$par)) || !is.finite(ans$value))
    stop("BFGS failed to converge. Check covariate scales or increase maxit.", call. = FALSE)
  ans
}

.value <- function(z, match) {
  if (!any(match)) return(NA_real_)
  y <- z$y[match]
  if (all(y == y[1L])) return(unname(y[1L]))
  sum(z$y[match] / z$p[match]) / sum(1 / z$p[match])
}

.grid <- function(x, name, published = FALSE) {
  if (!.numeric_vector(x) || !length(x) || any(x < 0))
    stop(name, " must be a nonempty vector of nonnegative finite values.")
  if (published) unique(as.numeric(x)) else sort(unique(as.numeric(x)))
}

.make_folds <- function(z, folds) {
  if (length(folds) == 1L) {
    k <- .count(folds, "folds", 2L)
    if (min(table(z$a)) < k)
      stop("Each arm needs at least 'folds' observations. Reduce folds or use fixed penalties.")
    f <- integer(length(z$a))
    for (arm in c(-1, 1)) {
      i <- which(z$a == arm)
      f[i] <- sample(rep_len(seq_len(k), length(i)))
    }
    return(f)
  }
  if (!.numeric_vector(folds) || length(folds) != nrow(z$X) ||
      any(folds != floor(folds)) || length(unique(folds)) < 2L ||
      !all(sort(unique(folds)) == seq_along(unique(folds))))
    stop("Fold labels must be consecutive integers from 1 to K, one per row.")
  if (any(vapply(unique(folds), function(i) length(unique(z$a[folds != i])) < 2L,
                 logical(1)))) stop("Each training split must contain both arms.")
  as.integer(folds)
}

# Avoid perturbing the optimizer path for well-scaled data. The optional
# user-facing standardization is handled before this numerical step.
.precondition <- function(block) {
  if (!is.null(block$rotation) || !is.null(block$scaling) || ncol(block$train) < 2L)
    return(NULL)
  m <- .scaling(block$train)
  if (any(abs(m$center) > 3 * m$scale | m$scale > 5 | m$scale < 0.2)) m
}

# Only one hyperparameter changes per stage. Other-study fits never
# use outcomes from the target study. Scores used for tuning are internal.

.stage <- function(z, id, basis, initial, stage, grid, opt, maxit,
                   lambda = 0, kappa = 0, donor_score = NULL, other_score = NULL,
                   previous = NULL) {
  published <- !is.null(opt$protocol) && opt$protocol != "enhanced"
  limits <- 0L
  path <- function(block, candidates, cv = FALSE) {
    idx <- block$index
    training <- if (cv) .rows(z, idx) else z
    if (!is.null(block$train_p)) training$p <- block$train_p
    if (stage == "Q") return(.q_path(block$train, training, candidates))
    # Nuisance regression is linear even for a Gaussian treatment score.
    if (!is.null(opt$controls)) {
      training$raw <- training$X
      training$group <- z$group[idx]
    }
    training$X <- block$nuisance
    # The previous full-trial fit used the validation outcomes. Exclude
    # those coefficients from enhanced tuning, even on the original scale.
    start <- if (cv && !published)
      numeric(ncol(block$train)) else if (!is.null(block$active))
        initial[block$active] else initial

    # In linear models change coordinates only when scales or offsets
    # are large. Penalties always act on slopes in the requested units.
    if (isTRUE(block$published_kernel)) start <- initial[c(1L, idx + 1L)]
    mapping <- if (!published) .precondition(block)
    design <- .transform_x(block$train, mapping)
    if (!is.null(mapping)) {
      training$X <- design
      start[1L] <- start[1L] + sum(mapping$center * start[-1L])
      start[-1L] <- mapping$scale * start[-1L]
    }
    if (stage %in% c("OWL", "RWL", "AOL")) {
      fixed <- .weighted_rule(training, design, stage, opt$controls)
    } else {
      scores <- if (is.matrix(donor_score)) donor_score[idx, , drop = FALSE] else donor_score[idx]
      prepare <- if (published) .published_residuals(training, scores, design) else
        .prepare(training, donor_score = scores, design = design, controls = opt$controls)
      fixed <- if (stage != "IntLS") prepare(kappa)
    }
    external <- if (stage == "IntLF")
      list(X = .transform_x(block$cross, mapping), score = other_score)
    lapply(candidates, function(h) {
      pr <- if (stage == "IntLS") prepare(h) else fixed
      penalty <- if (stage %in% c("IntLS", "IntLF")) lambda else h
      agreement <- if (stage == "IntLF") h else 0
      if (isTRUE(block$published_kernel)) {
        fit <- .published_kernel_fit(pr, start, penalty, external, agreement, maxit)
        if (fit$convergence != 0L) limits <<- limits + 1L
      } else {
        fit <- .fit_margin(pr, start, penalty, external, agreement, maxit, opt, mapping)
      }
      if (!cv && published && !isTRUE(block$published_kernel))
        fit$gradient_max <- max(abs(.gradient(fit$par, pr, penalty, external, agreement)))
      fit$par <- .original(fit$par, mapping)
      fit
    })
  }
  scores <- NULL
  selected <- 1L
  if (length(grid) > 1L) {
    scores <- matrix(NA_real_, max(id), length(grid),
                     dimnames = list(NULL, as.character(grid)))
    for (i in seq_len(max(id))) {
      valid <- .rows(z, id == i)
      block <- basis$folds[[i]]
      if (!is.null(block$valid_p)) valid$p <- block$valid_p
      models <- path(block, grid, cv = TRUE)
      scores[i, ] <- vapply(models, function(m) {
        score <- drop(block$valid %*% m$par)
        if (published) {
          matched <- sign(score) == valid$a
          if (!any(matched)) return(NA_real_)
          return(sum(valid$y * matched / valid$p) / sum(matched / valid$p))
        }
        .value(valid, (score > 0) == (valid$a == 1))
      }, numeric(1))
    }
    values <- colMeans(scores)
    selected <- which.max(values)
    if (!published && length(selected)) {
      peak <- values[selected]
      selected <- which(values >= peak - 1e-12 * max(1, abs(peak)))
    }
    if (!length(selected))
      stop("No ", stage, " candidate has observed matches in every validation fold. ",
           "Use fewer folds, larger samples or fixed penalties.", call. = FALSE)
  }
  best <- grid[selected[1L]]
  # A zero incremental penalty leaves the full-data objective unchanged.
  # Only the enhanced protocol reuses its solution. Tuning still fits from
  # that fold's data, including the zero candidate.
  if (!published && !is.null(previous) && best == 0 && stage %in% c("IntLS", "IntLF")) {
    return(list(beta = previous$beta, penalty = best, objective = previous$objective,
                evaluations = 0L, solver = "reuse", dc_steps = NULL,
                grid = grid, fold_values = scores))
  }
  fit <- path(basis$full, best)[[1L]]
  beta <- stats::setNames(fit$par, colnames(basis$full$train))
  if (length(basis$full$active) && !all(basis$full$active)) {
    beta <- stats::setNames(numeric(ncol(z$X)), colnames(z$X))
    beta[basis$full$active] <- fit$par
  }
  list(beta = beta, penalty = best,
       iteration_limits = limits, convergence = fit$convergence,
       gradient_max = fit$gradient_max,
       objective = fit$value, evaluations = unname(fit$counts[1L]),
       solver = fit$solver, dc_steps = fit$dc_steps,
       grid = grid, fold_values = scores)
}
