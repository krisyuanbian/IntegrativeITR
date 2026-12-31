explore_itr <- function(fits, newdata, file, vars = NULL, study = 1L, n = 81L) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite to write HTML.")
  if (inherits(fits, "itr_fit")) fits <- stats::setNames(list(fits), fits$method)
  if (!is.list(fits) || !length(fits) || is.null(names(fits)) ||
      anyNA(names(fits)) || any(!nzchar(names(fits))) || anyDuplicated(names(fits)) ||
      !all(vapply(fits, inherits, logical(1), what = "itr_fit")))
    stop("Supply a fit or a uniquely named list of fits.")
  first <- fits[[1L]]
  name <- first$studies[.study(first, study)]
  arms <- c(first$spec$shared, first$alternatives[[name]])
  grids <- lapply(fits, function(f) {
    j <- .study(f, name)
    if (!identical(c(f$spec$shared, f$alternatives[[j]]), arms) ||
        !identical(f$spec$covariates, first$spec$covariates) ||
        !identical(f$spec$levels, first$spec$levels))
      stop("Use matching arms, covariate order and factor levels.")
    .boundary_grid(f, j, f$method, newdata, vars, n)
  })
  g <- grids[[1L]]
  data <- list(x = g$x, y = g$y, vars = g$vars, arms = arms, labels = names(fits),
               scores = unname(lapply(grids, function(z) as.vector(z$score))))
  json <- jsonlite::toJSON(data, digits = NA)
  json <- gsub("<", "\\u003c", json, fixed = TRUE)
  template <- readLines(system.file("boundary.html", package = "IntegrativeITR"))
  template[template == "DATA"] <- json
  writeLines(enc2utf8(template), file, useBytes = TRUE)
  invisible(file)
}
