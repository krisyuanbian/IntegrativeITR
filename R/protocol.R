# Preserve the order of operations in the supplied solvers. A shared QR
# projection is algebraically equivalent, but can alter validation ties.
.published_residuals <- function(z, donor_score, design) {
  function(kappa = 0) {
    y <- z$y
    if (length(donor_score)) y <- y + kappa * z$p * sign(z$a * donor_score)
    r <- .baseline_residuals(z, y, (1 - z$p) / z$p, NULL)
    list(X = design, label = z$a * sign(r), weight = abs(r) / z$p,
         magnitude = abs(r), prob = z$p)
  }
}

# Simulation/run.R restarts the stream separately for each trial. In
# Application/run.R the SepL fits draw successively and sharing restarts
# the first stream for each target. No global seed changes escape a call.
.protocol_folds <- function(z, folds, seed, protocol) {
  wrap <- function(x) stats::setNames(x, names(z))
  validate <- function(ids) {
    if (length(z) == 1L && is.numeric(ids)) ids <- list(ids)
    if (!is.list(ids) || length(ids) != length(z))
      stop("Provide one fold vector for each study.")
    if (!is.null(names(ids))) {
      if (anyDuplicated(names(ids)) || !setequal(names(ids), names(z)))
        stop("Fold names must match study names.")
      ids <- ids[names(z)]
    }
    if (!all(lengths(ids) == vapply(z, function(s) nrow(s$X), integer(1))))
      stop("Provide a fold label for each row.")
    wrap(Map(.make_folds, z, ids))
  }
  app <- protocol == "application"
  if (app && is.list(folds) && length(folds) == 2L &&
      setequal(names(folds), c("separate", "sharing")) && all(vapply(folds, is.list, logical(1))))
    return(list(separate = validate(folds$separate), sharing = validate(folds$sharing)))
  if (is.list(folds) || (length(z) == 1L && length(folds) > 1L)) {
    ids <- validate(folds)
    return(list(separate = ids, sharing = ids))
  }
  k <- .count(folds, "folds", 2L)
  if (protocol == "enhanced") {
    ids <- .with_seed(seed, lapply(z, .make_folds, folds = k))
    return(list(separate = ids, sharing = ids))
  }
  if (any(vapply(z, function(s) nrow(s$X) < k, logical(1))))
    stop("Too many folds for the number of training rows.")
  draw <- function(s) {
    id <- sample.int(k, nrow(s$X), replace = TRUE)
    if (length(unique(id)) != k)
      stop("A published random fold was empty. Change seed, specify folds or use protocol = 'enhanced'.")
    .make_folds(s, id)
  }
  if (!is.null(seed)) seed <- .count(seed, "seed", 0L)
  offset <- function(n) if (!is.null(seed)) (as.double(seed) + n) %% (2^31)
  if (app) {
    if (is.null(seed)) stop("Application tuning requires a seed or explicit fold vectors.")
    ids <- .with_seed(offset(666), lapply(z, draw))
    sharing <- lapply(z, function(s) .with_seed(offset(666), draw(s)))
  } else {
    ids <- wrap(lapply(seq_along(z), function(j)
      .with_seed(offset(c(666, 6666)[j]), draw(z[[j]]))))
    sharing <- ids
  }
  list(separate = ids, sharing = sharing)
}
