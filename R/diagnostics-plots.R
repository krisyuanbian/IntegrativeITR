plot_itr <- function(object, type = c("boundary", "tuning", "coefficients", "stability", "gain"),
                     study = 1L, method = object$method, newdata = NULL,
                     vars = NULL, n = 61L,
                     reference = c("separate", "previous", "all"),
                     conf_level = .95, adjust = c("bonferroni", "none")) {
  type <- match.arg(type)
  ink <- "#195771"
  accent <- "#B45123"
  if (type == "gain") {
    if (is.null(newdata)) stop("Supply independent evaluation trials in newdata.")
    tab <- gain_itr(object, newdata, conf_level = conf_level,
                    adjust = match.arg(adjust), reference = match.arg(reference))
    .gain_plot(tab, ink, accent)
    return(invisible(tab))
  }
  if (type == "stability") {
    s <- object$stability
    if (!length(s) || is.null(names(s)))
      stop("Supply a bootstrap_itr result fitted with profiles.")
    j <- .study(list(studies = names(s)), study)
    y <- s[[j]]$shared_frequency
    graphics::plot(seq_along(y), y, ylim = c(0, 1), xlab = "Profile (input order)",
                   ylab = "Fraction selecting shared treatment", pch = 16, col = ink,
                   main = paste(names(s)[j], object$method, sep = " / "))
    graphics::abline(h = 0.5, col = accent, lty = 2)
    return(invisible(s[[j]]))
  }
  if (!inherits(object, "itr_fit")) stop("Supply a fitted treatment rule.")
  j <- .study(object, study)
  stages <- object$models[[j]]
  title <- object$studies[j]
  if (type == "coefficients") {
    if (!is.null(object$centers)) stop("Coefficient plots require linear rules.")
    b <- do.call(cbind, lapply(stages, function(z) z$beta))
    cols <- c(ink, accent, "#387C58")[seq_len(ncol(b))]
    label <- if (isTRUE(object$standardize)) "Coefficient (standardized covariates)" else
      "Coefficient (original covariates)"
    i <- rev(seq_len(nrow(b)))
    graphics::plot(range(0, b), c(0.5, nrow(b) + 1.6), type = "n", yaxt = "n",
                   xlab = label, ylab = "", main = title)
    graphics::axis(2, at = i, labels = abbreviate(rownames(b), minlength = 6),
                   las = 1, cex.axis = 0.75)
    graphics::abline(v = 0, col = "grey65", lty = 2)
    for (k in seq_len(ncol(b)))
      graphics::points(b[, k], i + (k - (ncol(b) + 1) / 2) * 0.2,
                       col = cols[k], pch = 14 + k)
    graphics::legend("top", names(stages), horiz = TRUE, bty = "n", cex = 0.8,
                     pch = 14 + seq_along(stages), col = cols)
    return(invisible(b))
  }
  m <- .method(object, method)
  title <- paste(title, m, sep = " / ")
  if (type == "tuning") {
    z <- stages[[m]]
    if (is.null(z$fold_values)) stop("This stage used a fixed penalty.")
    d <- data.frame(penalty = z$grid, value = colMeans(z$fold_values),
                    selected = z$grid == z$penalty)
    d <- d[order(d$penalty), ]
    label <- switch(m, IntLS = "kappa", IntLF = "kappa2", "lambda")
    graphics::plot(d$penalty, d$value, type = "o", col = ink, pch = 16,
                   xlab = label, ylab = "Mean validation value", main = title)
    graphics::points(z$penalty, d$value[d$selected], pch = 21, bg = accent,
                     col = accent, cex = 1.5)
    return(invisible(d))
  }
  slice <- .boundary_grid(object, j, m, newdata, vars, n)
  a <- slice$x
  b <- slice$y
  score <- slice$score
  vars <- slice$vars
  ref <- slice$reference
  graphics::image(a, b, 1 * (score > 0), breaks = c(-0.5, 0.5, 1.5),
                  col = c("#FAE5D9", "#CEE5EE"), xlab = vars[1L],
                  ylab = vars[2L], main = title)
  if (min(score) < 0 && max(score) > 0)
    graphics::contour(a, b, score, levels = 0, drawlabels = FALSE,
                      add = TRUE, lwd = 2, col = ink)
  graphics::legend("topright", c(object$spec$shared, object$alternatives[j]),
                   fill = c("#CEE5EE", "#FAE5D9"), bg = "white", cex = 0.82)
  invisible(list(x = a, y = b, score = score, reference = ref))
}

.gain_plot <- function(tab, ink, accent) {
  old <- graphics::par(mar = c(3.1, .6, 3.1, .6))
  on.exit(graphics::par(old))
  # Use one line per contrast, with an additional heading for each target.
  first <- !duplicated(tab$study)
  y <- rev(seq_len(nrow(tab))) + sum(first) - cumsum(first)
  headers <- y[first] + 1
  ref <- if ("reference" %in% names(tab)) tab$reference else "SepL"
  label <- ifelse(tab$method == "SepL", "SepL only", paste(tab$method, "vs", ref))
  interval <- is.finite(tab$gain_lower) & is.finite(tab$gain_upper)
  notes <- c(no_borrowing = "No borrowing", no_changes = "No changes",
             insufficient_support = "Too few matches", zero_variance = "Zero variance")
  detail <- notes[tab$status]
  fmt <- function(x) {
    text <- sprintf("%.3f", x)
    tiny <- x != 0 & abs(x) < 0.0005
    if (any(tiny)) text[tiny] <- formatC(x[tiny], digits = 2, format = "g", width = 1)
    text
  }
  detail[interval] <- paste0(fmt(tab$gain[interval]), "  [", fmt(tab$gain_lower[interval]),
                             ", ", fmt(tab$gain_upper[interval]), "]")
  col <- ifelse(interval, ifelse(tab$status == "negative_transfer", accent, ink),
                "#667584")

  # Reserve space for the labels on each side of the common numerical axis.
  extent <- range(c(0, tab$gain, tab$gain_lower, tab$gain_upper), finite = TRUE)
  ticks <- if (diff(extent)) pretty(extent, n = 4L) else 0
  span <- if (diff(extent)) range(ticks) else c(-1, 1)
  graphics::plot.new()
  size <- min(.8, graphics::par("pin")[1L] / 8, graphics::par("pin")[2L] * 3 / max(headers))
  left <- max(graphics::strwidth(label, units = "inches", cex = size))
  right <- max(graphics::strwidth(detail, units = "inches", cex = size))
  scale <- diff(span) / max(.5, graphics::par("pin")[1L] - left - right - .6)
  limits <- span + c(-left - .3, right + .3) * scale
  graphics::plot.window(limits, c(.35, max(headers) + .55), xaxs = "i", yaxs = "i")
  graphics::segments(ticks, .5, ticks, max(headers), col = "#E2E9EE")
  graphics::segments(0, .5, 0, max(headers), lty = 2, col = "#65798A")
  half <- min(.42, graphics::strheight("M", cex = size) * 1.7)
  graphics::rect(limits[1], headers - half, limits[2], headers + half,
                 col = "#EAF1F5", border = NA)
  graphics::text(limits[1] + .08 * scale, headers, tab$study[first], adj = 0,
                 cex = size * 1.05, font = 2, col = ink)
  graphics::text(limits[1] + .08 * scale, y, label, adj = 0, cex = size)
  graphics::text(span[2] + .22 * scale, y, detail, adj = 0, cex = size, col = col)
  graphics::segments(tab$gain_lower, y, tab$gain_upper, y, col = col, lwd = 1.8)
  graphics::points(tab$gain, y, pch = ifelse(interval, 19, 1), col = col, cex = size * 1.25)
  graphics::axis(1, at = ticks, cex.axis = size, tck = -.02, mgp = c(2, .45, 0))
  graphics::mtext("Value difference (method minus reference)", 1, line = 1.8,
                  at = mean(span), cex = size)
  graphics::mtext("Gain from borrowing", 3, line = 1.55, adj = 0, font = 2,
                  cex = size * 1.4, col = ink)
  kind <- if (tab$adjust[1] == "none") "pointwise" else "Bonferroni"
  title <- if (any(interval))
    paste0(100 * tab$conf_level[1], "% ", kind, " intervals on independent participants") else
      "No paired interval available on these evaluation samples"
  graphics::mtext(title, 3, line = .35, adj = 0, cex = size, col = "#465C6D")
}

.boundary_grid <- function(object, j, m, newdata, vars, n) {
  predictors <- object$spec$covariates
  numeric_vars <- setdiff(predictors, names(object$spec$levels))
  if (is.null(vars)) vars <- numeric_vars[1:2]
  if (!is.character(vars) || length(vars) != 2L || anyDuplicated(vars) ||
      !all(vars %in% numeric_vars) || is.null(newdata))
    stop("Supply newdata and two distinct numeric covariates for the slice.")
  n <- .count(n, "n", 2L)
  x <- .encode(newdata, object$spec)
  axis_grid <- function(v) {
    r <- range(x[, v])
    if (r[1L] == r[2L]) stop("Both plotted covariates must vary in newdata.")
    seq(r[1L], r[2L], length.out = n)
  }
  a <- axis_grid(vars[1L])
  b <- axis_grid(vars[2L])
  ref <- lapply(predictors, function(v) {
    lev <- object$spec$levels[[v]]
    if (is.null(lev)) return(stats::median(x[, v]))
    lev[which.max(tabulate(match(as.character(newdata[[v]]), lev), nbins = length(lev)))]
  })
  names(ref) <- predictors
  grid <- as.data.frame(lapply(ref, rep, times = n * n), check.names = FALSE,
                        stringsAsFactors = FALSE)
  grid[[vars[1L]]] <- rep(a, times = n)
  grid[[vars[2L]]] <- rep(b, each = n)
  score <- matrix(stats::predict(object, grid, j, type = "score", method = m), n)
  list(x = a, y = b, score = score, reference = ref, vars = vars)
}
