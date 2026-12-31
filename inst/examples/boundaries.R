# Exact optimal decision regions under the linear model in simulate_itr().
# B is optimal below each study's boundary. Integrate areas under uniform X1, X2.
boundary_chart <- function() {
  panel <- function(r) {
    # Split at the crossing and where Study 2 leaves the square on either side.
    x <- sort(unique(c(-1, max(-1, 0.2 - 2 * r), 0.2, min(1, 0.2 + 2 * r), 1)))
    y1 <- 0.1 - 0.5 * x
    y2 <- pmax(-1, pmin(1, y1 / r))
    widths <- abs(y1 - y2)
    fraction <- sum(diff(x) * (widths[-1] + widths[-length(x)]) / 2) / 4
    # Coordinates in the drawing frame, excluding the labels.
    pts <- function(x, y) paste(sprintf("%.3f,%.3f", 132 + 98*x, 131 - 98*y), collapse = " ")
    fill <- function(x, lower, upper, color) {
      cat(sprintf('<polygon points="%s" fill="%s"/>', pts(c(x, rev(x)), c(lower, rev(upper))), color))
    }
    cat(sprintf('<svg class="itr-plane" data-rho="%.1f" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 250 302" role="img" aria-label="At rho %.1f the optimal rules disagree about B for %.1f percent of patients.">', r, r, 100*fraction))
    cat(sprintf('<text x="132" y="20" font-weight="600" font-size="16">&#961; = %.1f</text>', r))
    fill(x, rep(-1, length(x)), pmin(y1, y2), "#cfefe7")
    fill(x, pmax(y1, y2), rep(1, length(x)), "#edf1f8")
    a <- x <= 0.2
    b <- x >= 0.2
    fill(x[a], y1[a], y2[a], "#ffbc7c")
    fill(x[b], y2[b], y1[b], "#92beef")
    cat('<rect x="34" y="33" width="196" height="196" fill="none" stroke="#bfd0dd"/>')
    cat(sprintf('<polyline points="%s" fill="none" stroke="#245b85" stroke-width="2"/>', pts(x,y1)))
    keep <- (abs(y1 / r) <= 1 + 1e-12)
    cat(sprintf('<polyline points="%s" fill="none" stroke="#9f4b17" stroke-width="2.1" stroke-dasharray="6 4"/>', pts(x[keep], y2[keep])))
    cat('<text x="169" y="66">A in Study 1</text><text x="169" y="82">C in Study 2</text>
         <text x="100" y="192" fill="#126c61" font-weight="600">B in both</text>
         <text x="132" y="264">X&#8321;</text><text x="12" y="114">X&#8322;</text>')
    for (tick in -1:1) {
      lab <- if (tick < 0) "&#8722;1" else as.character(tick)
      cat(sprintf('<text x="%d" y="246">%s</text><text x="19" y="%d">%s</text>', 132+98*tick, lab, 135-98*tick, lab))
    }
    cat(sprintf('<text x="132" y="287" font-weight="600">Disagreement on B: %.1f%%</text></svg>\n', 100*fraction))
  }
  cat('
```{=html}
<div class="itr-regions">
<style>
.itr-regions{margin:1rem auto 1.5rem;background:white;color:#1a3854}
.itr-region-key,.itr-panel-row{display:flex;align-items:center;justify-content:center;flex-wrap:wrap}
.itr-region-key{gap:.25rem 1.1rem;font:500 .87rem/1.6 system-ui,sans-serif}
.itr-region-key span{display:inline-flex;align-items:center;gap:.35rem}
.itr-plane{width:33.33%;height:auto;overflow:visible;fill:#24425f;font:13px system-ui,sans-serif;text-anchor:middle}
.itr-panel-row{margin:.6rem 0;container-type:inline-size}
@media (max-width:700px){.itr-plane{width:100%;max-width:295px}.itr-panel-row{flex-direction:column}}
</style>
<div class="itr-region-key">
<span><svg width="26" height="8" aria-hidden="true"><path d="M0 4 H26" stroke="#245b85" stroke-width="2"/></svg>Study 1 boundary</span>
<span><svg width="26" height="8" aria-hidden="true"><path d="M0 4 H26" stroke="#9f4b17" stroke-width="2" stroke-dasharray="6 4"/></svg>Study 2 boundary</span>
</div><div class="itr-panel-row">
')
  for (rho in c(.9, .7, .5)) panel(rho)
  cat('</div><div class="itr-region-key">
<span><svg width="14" height="14" aria-hidden="true"><rect width="14" height="14" rx="2" fill="#92beef"/></svg>Only Study 1 favors B</span>
<span><svg width="14" height="14" aria-hidden="true"><rect width="14" height="14" rx="2" fill="#ffbc7c"/></svg>Only Study 2 favors B</span>
</div></div>
```\n\n')
}
