# Inputs include the intercept as the first column. Center on a common
# reference before forming distances to reduce cancellation for large offsets.
.gaussian <- function(x, centers, width) {
  x <- x[, -1L, drop = FALSE]
  center <- centers[1L, ]
  x <- sweep(x, 2L, center, "-") / width
  y <- sweep(centers, 2L, center, "-") / width
  d2 <- outer(rowSums(x^2), rowSums(y^2), "+") - 2 * tcrossprod(x, y)
  if (any(!is.finite(d2))) stop("Nonfinite distances. Check scaling and bandwidth.")
  exp(-pmax(d2, 0))
}

# Use the positive eigenspace of the training Gram matrix. If K = U D U',
# kernel weights U D^(-1/2) beta give a squared RKHS norm of beta' beta.
.basis <- function(X, other, training, valid, kernel, bandwidth, standardize = FALSE) {
  raw <- X[training, , drop = FALSE]
  test <- X[valid, , drop = FALSE]
  mapping <- if (standardize) .scaling(raw)
  raw <- .transform_x(raw, mapping)
  if (nrow(test)) test <- .transform_x(test, mapping)
  if (nrow(other)) other <- .transform_x(other, mapping)
  # An absent level must have no influence, including on profiles from
  # the other study in the agreement term. Preserve full coefficient names.
  active <- c(TRUE, apply(raw[, -1L, drop = FALSE], 2L, function(x) any(x != x[1L])))
  names(active) <- colnames(raw)
  if (kernel == "linear") {
    train <- raw[, active, drop = FALSE]
    return(list(index = training, train = train, valid = test[, active, drop = FALSE],
                cross = other[, active, drop = FALSE], active = active,
                scaling = mapping, nuisance = train))
  }
  inactive <- which(!active)
  if (length(inactive)) {
    raw[, inactive] <- 0
    if (nrow(test)) test[, inactive] <- 0
    if (nrow(other)) other[, inactive] <- 0
  }
  centers <- unname(raw[, -1L, drop = FALSE])
  if (is.null(bandwidth)) {
    distances <- as.numeric(stats::dist(centers))
    bandwidth <- stats::median(distances)
    if (bandwidth == 0) {
      positive <- distances[distances > 0]
      bandwidth <- if (length(positive)) stats::median(positive) else 1
    }
    if (!is.finite(bandwidth) || bandwidth <= 0)
      stop("The median training distance is zero. Set a positive bandwidth.")
  }
  K <- .gaussian(raw, centers, bandwidth)
  eig <- eigen(K, symmetric = TRUE)
  keep <- eig$values > max(eig$values) * 1e-12
  rotation <- sweep(eig$vectors[, keep, drop = FALSE], 2L,
                    sqrt(eig$values[keep]), "/")
  project <- function(x) {
    if (!nrow(x)) return(NULL)
    cbind(1, .gaussian(x, centers, bandwidth) %*% rotation)
  }
  list(index = training, train = cbind(1, K %*% rotation),
       valid = project(test), cross = project(other), rotation = rotation,
       centers = centers, width = bandwidth, scaling = mapping, inactive = inactive,
       nuisance = raw[, active, drop = FALSE])
}

.bases <- function(z, other, id, kernel, bandwidth, standardize = FALSE,
                   published = FALSE) {
  if (published && kernel == "rbf")
    return(.published_bases(z$X, other$X, id, bandwidth))
  make <- function(i) .basis(z$X, other$X, which(id != i), which(id == i),
                             kernel, bandwidth, standardize)
  list(full = .basis(z$X, other$X, seq_len(nrow(z$X)), integer(), kernel, bandwidth, standardize),
       folds = if (length(id)) lapply(seq_len(max(id)), make))
}

# Coefficients returned for RBF fits use one expansion weight per training
# row, even for repeated profiles. Rotation matrices need not be retained.
.expand_rbf <- function(stage, basis) {
  weights <- drop(basis$rotation %*% stage$beta[-1L])
  stage$beta <- stats::setNames(c(stage$beta[1L], weights),
                               c("(Intercept)", paste0("center", seq_along(weights))))
  stage
}

.features <- function(object, X, j) {
  X <- .transform_x(X, object$scaling[[j]])
  if (is.null(object$centers)) return(X)
  if (length(object$inactive[[j]])) X[, object$inactive[[j]]] <- 0
  if (identical(object$protocol, "biometrics"))
    return(cbind(1, .published_gram(X[, -1L, drop = FALSE], object$bandwidth[[j]],
                                    object$centers[[j]])))
  cbind(1, .gaussian(X, object$centers[[j]], object$bandwidth[[j]]))
}
