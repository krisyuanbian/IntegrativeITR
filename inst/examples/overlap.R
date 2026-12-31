# Compare the estimated probability of B within each treatment arm.
# Equal-width bins, a common vertical scale, and percentages within arm
# allow comparisons across studies with unequal assignment ratios.
overlap_chart <- function(fit, studies) {
  breaks <- (0:10) / 10
  binned <- lapply(names(studies), function(id) {
    d <- studies[[id]]
    q <- propensity_scores(fit, d, study = id)$shared_probability
    count <- table(cut(q, breaks, include.lowest = TRUE, right = FALSE),
                   factor(d$arm, levels = c("B", setdiff(unique(d$arm), "B"))))
    stopifnot(sum(count) == nrow(d), ncol(count) == 2)
    100 * prop.table(count, 2)
  })
  ymax <- 10 * ceiling(max(unlist(binned)) / 10)
  palette <- c("#007975", "#637ab3")
  cat('
```{=html}
<div class="ps-comparison" style="display:flex;flex-wrap:wrap;gap:12px;margin:1.3rem 0">
')
  for (i in seq_along(binned)) {
    m <- binned[[i]]
    arms <- colnames(m)
    cat(sprintf('<svg class="ps-panel" viewBox="0 0 370 268" role="img" aria-label="Study %d. Distribution of estimated probabilities of B for treatments B and %s." xmlns="http://www.w3.org/2000/svg" style="flex:1 1 300px;min-width:0;width:100%%;font:13px system-ui,sans-serif;fill:#244260">',
                i, arms[2]))
    cat('<rect x="1" y="1" width="368" height="266" rx="11" fill="#f4f8fb"/>')
    cat(sprintf('<text x="19" y="30" font-size="16" font-weight="650">Study %d</text>', i))
    for (k in 1:2) {
      x <- 228 + (k - 1) * 64
      cat(sprintf('<rect x="%d" y="19" width="12" height="12" rx="2" fill="%s"/><text x="%d" y="30" font-weight="600">%s</text>',
                  x, palette[k], x + 18, arms[k]))
    }
    for (tick in seq(0, ymax, by = 10)) {
      y <- 205 - tick * 148 / ymax
      cat(sprintf('<path d="M 49 %.2f h 302" stroke="#ccdbe5"/><text x="42" y="%.2f" text-anchor="end">%d%%</text>', y, y + 4, tick))
    }
    for (j in 1:10) for (k in 1:2) {
      h <- 148 * m[j,k] / ymax
      x <- 49 + (j - 1) * 30.2 + 3 + (k - 1) * 12.7
      cat(sprintf('<rect x="%.2f" y="%.2f" width="11.5" height="%.2f" rx="1.5" fill="%s"><title>Treatment %s, %.1f to %.1f: %.1f%%</title></rect>',
                  x, 205 - h, h, palette[k], arms[k], breaks[j], breaks[j+1], m[j,k]))
    }
    for (j in 0:5)
      cat(sprintf('<text x="%.2f" y="224" text-anchor="middle">%.1f</text>', 49 + 302 * j / 5, j / 5))
    cat('<text x="200" y="250" text-anchor="middle" font-weight="500">Estimated probability of B</text></svg>')
  }
  cat('</div>
```\n\n')
}
