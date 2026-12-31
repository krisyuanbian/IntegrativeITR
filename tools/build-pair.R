# Embed only aggregate simulation results so the explorer also works offline.
sim <- read.csv("tools/pair-results.csv")
groups <- split(sim, sim[c("study", "rho", "method", "reference")], drop=TRUE)
compute <- function(x) {
  g <- x$gain
  stopifnot(length(g) == 200L, !anyDuplicated(x$seed), abs(mean(g)) < .04)
  data.frame(x[1, c("study","rho","method","reference")],
             gain=mean(g), changed=mean(x$changed),
             higher=sum(g>0), lower=sum(g<0), same=sum(g==0))
}
agg <- do.call(rbind, lapply(groups,compute))
rownames(agg) <- NULL
stopifnot(nrow(agg)==24L)
html <- readLines("tools/pair-explorer.html", encoding="UTF-8")
html <- sub("__PAIR_DATA__", jsonlite::toJSON(agg, digits=10), html, fixed=TRUE)
writeLines(html, "pkgdown/assets/pair.html", useBytes=TRUE)
