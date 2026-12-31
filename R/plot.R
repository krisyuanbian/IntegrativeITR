plot.itr_fit <- function(x, newdata = NULL, study = 1L, method = x$method, ...) {
  method <- .method(x, method)
  draw <- function(fun, data, defaults) {
    extra <- list(...)
    if (length(extra)) {
      if (is.null(names(extra)) || any(!nzchar(names(extra))) ||
          anyDuplicated(names(extra)) || any(names(extra) %in% names(data)))
        stop("Use distinct named graphical parameters.")
      defaults[names(extra)] <- extra
    }
    do.call(fun, c(data, defaults))
  }
  ink <- "#195771"
  accent <- "#B45123"
  if (is.null(newdata)) {
    if (!is.null(x$centers))
      stop("Supply newdata to compare RBF decision scores.")
    b <- stats::coef(x, method = method)
    draw(graphics::dotchart, list(x = b),
         list(labels = rownames(b), gcolor = ink, color = ink,
              xlab = "Linear decision coefficient", main = method))
    return(invisible(b))
  }
  j <- .study(x, study)
  if (length(x$studies) == 1L && !method %in% c("IntLS", "IntLF")) {
    s <- stats::predict(x, newdata, study = j, type = "score", method = method)
    draw(graphics::plot, list(x = seq_along(s), y = s),
         list(pch = 16, col = ifelse(s > 0, ink, accent), xlab = "Participant index",
              ylab = "Decision score", main = paste("Positive scores favor", x$spec$shared)))
    graphics::abline(h = 0, col = "grey60", lty = 2)
    return(invisible(data.frame(score = s, treatment = ifelse(
      s > 0, x$spec$shared, x$alternatives[[j]]))))
  }
  s <- stats::predict(x, newdata, study = j, type = "score", method = "SepL")
  y <- stats::predict(x, newdata, study = j, type = "score", method = method)
  changed <- (s > 0) != (y > 0)
  limits <- range(c(0, s, y))
  draw(graphics::plot, list(x = s, y = y),
       list(xlim = limits, ylim = limits, pch = ifelse(changed, 17, 16),
            col = ifelse(changed, accent, ink), xlab = "SepL score",
            ylab = paste(method, "score"), main = x$studies[j]))
  graphics::abline(h = 0, v = 0, col = "grey60", lty = 2)
  graphics::abline(0, 1, col = "grey60", lty = 3)
  if (!any(names(list(...)) %in% c("pch", "col")))
    graphics::legend("topleft", c("Same arm", "Changed arm"), col = c(ink, accent),
                     pch = c(16, 17), bty = "n", cex = 0.82)
  invisible(data.frame(separate = s, selected = y, changed = changed))
}
