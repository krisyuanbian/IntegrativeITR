# Draw bootstrap indices and outer-fold seeds in the caller. Workers use
# the same RNG kind and fold-specific seeds regardless of scheduling.
.map_jobs <- function(jobs, fun, workers, ...) {
  workers <- min(.count(workers, "workers"), length(jobs))
  if (workers < 2L) return(lapply(jobs, fun, ...))
  workers <- min(workers, .core_limit())
  if (workers < 2L) return(lapply(jobs, fun, ...))
  cl <- tryCatch(parallel::makePSOCKcluster(workers), error = function(e) {
    warning("Cannot start local workers, using serial execution: ", conditionMessage(e))
    NULL
  })
  if (is.null(cl)) return(lapply(jobs, fun, ...))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, do.call, ".libPaths", list(.libPaths()))
  parallel::clusterCall(cl, do.call, RNGkind, as.list(RNGkind()))
  parallel::parLapply(cl, jobs, fun, ...)
}

.core_limit <- function() {
  request <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (request %in% c("TRUE", "true", "warn", "warn-only")) return(2L)
  .Machine$integer.max
}

# Only internal splits of already checked trials may lose covariate levels.
.refit_itr <- function(studies, ...) {
  fit_itr(structure(studies, class = "itr_resample"), ...)
}

.bootstrap_job <- function(job, studies, profiles, ids, args) {
  tryCatch({
    i <- job$index
    tr <- Map(function(d, k) d[k, , drop = FALSE], studies, i)
    attr(tr, "bootstrap_groups") <- i
    te <- Map(function(d, k) d[-unique(k), , drop = FALSE], studies, i)
    subset_ids <- function(x) Map(function(id, k) id[k], x, i)
    folds <- if (identical(args$protocol, "application")) lapply(ids, subset_ids) else subset_ids(ids)
    fit <- do.call(.refit_itr, c(list(studies = tr, folds = folds), args))
    scores <- lapply(seq_along(profiles), function(j)
      stats::predict(fit, profiles[[j]], j, type = "score"))
    out <- if (all(vapply(te, nrow, integer(1)) > 0L))
      data.frame(replicate = job$b, .evaluate(fit, te, fit$methods, args$outcome, check_probability = FALSE))
    list(coef = if (is.null(fit$centers)) stats::coef(fit), scores = scores, oob = out,
         iteration_limits = fit$iteration_limits)
  }, error = function(e) list(error = conditionMessage(e)))
}
