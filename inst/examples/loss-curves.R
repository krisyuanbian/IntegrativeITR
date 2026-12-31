# The SVG and its legend also work offline, including in the R vignette.
loss_chart <- function() {
  ids <- c("huber", "hinge", "squared_hinge", "l2", "logit",
           "exponential", "dwd", "ramp", "smooth_ramp")
  labels <- c("Huberized hinge", "Hinge", "Squared hinge", "Squared",
              "Logistic", "Exponential", "DWD", "Ramp", "Smoothed ramp")
  ink <- c("#119e91", "#6388d8", "#db6591", "#966dce", "#cd8325",
           "#e26850", "#538da6", "#78a144", "#3599cf")
  pattern <- c("none", "9 5", "6 6", "none", "1 5",
               "10 5 2 5", "none", "8 5", "2 5")
  fmt <- function(x) formatC(x, format = "f", digits = 2, decimal.mark = ".")
  x <- function(u) fmt(43 + (u + 1.25) * 208)
  y <- function(v) fmt(336 - 56 * v)
  margin <- seq(-1.25, 2, by = 0.025)
  svg <- function(...) cat(sprintf(...), "\n", sep = "")
  cat('
```{=html}
<div id="itr-loss-chart">
<style>
#itr-loss-chart{margin:1.3rem auto 1.6rem;max-width:48rem;color:#29435b;background:white;border:1px solid #dce7ed;border-radius:14px;overflow:hidden;container-type:inline-size}
#itr-loss-chart .itr-presets{display:flex;flex-wrap:wrap;align-items:center;gap:.35rem;padding:.85rem 1rem 0}
#itr-loss-chart .itr-presets[hidden]{display:none}
#itr-loss-chart button{border:1px solid #dce7ed;background:#fff;color:#415a70;font:500 .84rem/1.4 system-ui,sans-serif;padding:.32rem .72rem;border-radius:2rem;cursor:pointer}
#itr-loss-chart button[aria-pressed=true]{border-color:#b1e3dc;background:#e4f7f4;color:#096e66}
#itr-loss-chart button:hover{border-color:#5db3aa}
#itr-loss-chart .itr-axes{width:100%;height:auto;display:block;margin:.6rem auto .25rem}
#itr-loss-chart text{font:14px system-ui,sans-serif;fill:#546c80;font-variant-numeric:tabular-nums}
#itr-loss-chart .itr-axis-label{font-weight:600;fill:#2c475f}
#itr-loss-chart .itr-guide-label{font-weight:500;fill:#526f82}
#itr-loss-chart .itr-keys{display:grid;grid-template-columns:repeat(3,1fr);gap:.14rem .42rem;padding:.65rem .82rem;background:#f8fbfd;border-top:1px solid #e1ebf0}
#itr-loss-chart label{display:flex;align-items:center;cursor:pointer;gap:.46rem;font:500 .875rem/1.3 system-ui,sans-serif;padding:.41rem .28rem;margin:0;border-radius:6px}
#itr-loss-chart label svg{flex:none}
#itr-loss-chart input{width:1em;height:1em;cursor:pointer;accent-color:var(--ink);margin:0;flex:none}
#itr-loss-chart :focus-visible{outline:2px solid #147975;outline-offset:3px}
#itr-loss-chart label:has(input:not(:checked)){color:#61798b}
#itr-loss-chart label:has(input:not(:checked)) svg{opacity:.32}
#itr-loss-chart .trace{stroke-width:2.8;stroke-linecap:round;stroke-linejoin:round;fill:none}
@container (max-width:570px){
 #itr-loss-chart .itr-keys{grid-template-columns:1fr 1fr;padding:.52rem;gap:.08rem .15rem}
 #itr-loss-chart label{font-size:.8rem;gap:.33rem;padding:.5rem .12rem}
 #itr-loss-chart label svg{width:21px}
 #itr-loss-chart text{font-size:22px}
 #itr-loss-chart .trace{stroke-width:4}
 #itr-loss-chart .itr-presets:not([hidden]){display:grid;grid-template-columns:1fr 1fr;padding:.54rem .54rem 0;gap:.34rem}
 #itr-loss-chart button{font-size:.8rem;padding:.46rem .35rem}
}
@media (hover:hover){
 #itr-loss-chart label:hover{background:#eaf1f6}
 #itr-loss-chart:has(label:hover input:checked) .trace{opacity:.13}
}
#itr-loss-chart:has(input:checked:focus-visible) .trace{opacity:.13}
')
  for (i in ids) {
    svg('#itr-loss-chart:has(#pick-%s:not(:checked)) .curve-%s{display:none}', i, i)
    svg('#itr-loss-chart:has(.key-%s:hover,input#pick-%s:focus-visible) .curve-%s{opacity:1;stroke-width:4.5}', i, i, i)
  }
  cat('</style>
<div class="itr-presets" role="group" aria-label="Show a group of losses" hidden>
<button type="button" data-curves="all" aria-pressed="true">All nine</button>
<button type="button" data-curves="l2 squared_hinge" aria-pressed="false">Squared losses</button>
<button type="button" data-curves="huber hinge squared_hinge" aria-pressed="false">Hinge losses</button>
<button type="button" data-curves="ramp smooth_ramp" aria-pressed="false">Ramp losses</button>
</div>
<svg class="itr-axes" role="img" aria-label="Loss by margin. The decision boundary is zero. Squared and squared hinge losses coincide up to a margin of one, then only squared loss rises." viewBox="0 0 750 404" xmlns="http://www.w3.org/2000/svg">
<rect x="43" y="44" width="260" height="292" fill="#f6f9fc"/>
<text class="itr-axis-label" x="14" y="27">Loss</text>
<text class="itr-guide-label" x="303" y="27" text-anchor="middle">Decision boundary</text>
<text class="itr-axis-label" x="381" y="394" text-anchor="middle">Margin</text>
')
  for (tick in 0:5) {
    svg('<path d="M43 %s h676" stroke="%s"/>', y(tick), if (tick == 0) "#b6cada" else "#e0eaf0")
    svg('<text x="28" y="%s" dy=".32em" text-anchor="end">%d</text>', y(tick), tick)
  }
  svg('<path d="M%s 37 V336" stroke="#829cae" stroke-width="1.4" stroke-dasharray="3 5"/>', x(0))
  for (tick in seq(-1, 2, by = 0.5))
    svg('<text x="%s" y="363" text-anchor="middle">%s</text>', x(tick),
        sub("-", "&#8722;", as.character(tick), fixed = TRUE))
  # The dashed squared hinge sits on top of the solid squared curve.
  for (i in c(4, 7, 6, 2, 5, 8, 1, 9, 3)) {
    values <- IntegrativeITR::itr_loss(margin, ids[i])
    points <- paste(x(margin), y(values), sep = ",", collapse = " ")
    svg('<polyline class="trace curve-%s" stroke="%s" stroke-dasharray="%s" points="%s"/>',
        ids[i], ink[i], pattern[i], points)
  }
  cat('</svg>\n<div class="itr-keys" role="group" aria-label="Show or hide each loss">\n')
  for (i in seq_along(ids)) {
    svg('<label class="key-%s" style="--ink:%s"><input type="checkbox" checked id="pick-%s"/>', ids[i], ink[i], ids[i])
    svg('<svg width="29" height="12" viewBox="0 0 29 12" aria-hidden="true"><path d="M2 6 H27" stroke="%s" stroke-width="3" stroke-linecap="round" stroke-dasharray="%s"/></svg>%s</label>',
        ink[i], pattern[i], labels[i])
  }
  cat('</div>
<script>
(function(){
  const root = document.getElementById("itr-loss-chart");
  if (!root) return;
  const bar = root.querySelector(".itr-presets");
  const boxes = Array.from(root.querySelectorAll("input"));
  const buttons = Array.from(bar.querySelectorAll("button"));
  const includes = (btn,box) => btn.dataset.curves === "all" ||
    btn.dataset.curves.split(" ").includes(box.id.slice(5));
  function refresh(){
    for (const b of buttons)
      b.setAttribute("aria-pressed",String(boxes.every(box => box.checked === includes(b,box))));
    for (const box of boxes)
      root.querySelector(".curve-"+box.id.slice(5)).style.display = box.checked ? "" : "none";
  }
  for (const b of buttons) b.addEventListener("click",function(){
    for (const box of boxes) box.checked = includes(b,box);
    refresh();
  });
  root.addEventListener("change", refresh);
  refresh();
  bar.hidden = false;
})();
</script>
</div>
```\n\n')
}
