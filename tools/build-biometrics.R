# The package comparison uses uniform inputs with correlated X1 and X3 in both samples.
# The historical paper replication has its own results file.
linear <- read.csv("inst/extdata/uniform-linear.csv")
design <- expand.grid(trial = 1:2, n2 = c(100, 200, 300), rho = c(.9, .7, .5, .3))
design <- subset(design, rho != .3 | n2 == 100)
methods <- c("SepL", "IntLS", "IntLF")
errors <- as.matrix(linear[methods])
values <- as.matrix(linear[paste0("value_", methods)])
stopifnot(nrow(linear) == nrow(design),
          all(linear$n1 == 100), all(linear$replicates == 200),
          !anyDuplicated(linear[names(design)]),
          nrow(merge(design, linear)) == nrow(design),
          all(is.finite(errors)), all(errors > 0),
          all(is.finite(values)))
# Render both views from the same simulation results. The homepage shows
# only RMSE. The tutorial also lets readers compare mean value and gain.
template <- readLines("tools/biometrics-explorer.html", encoding = "UTF-8")
write_comparison <- function(file, n2, tutorial = FALSE) {
  html <- template
  if (!tutorial) {
    start <- grep('^<div class="switch"', html)
    end <- grep('^</div>', html)
    stopifnot(length(start) == 1L)
    html <- html[-seq.int(start, min(end[end > start]))]
  }
  options <- sprintf('<option%s>%d</option>', ifelse(c(100, 200, 300) == n2, " selected", ""),
                     c(100, 200, 300))
  default <- errors[linear$trial == 1 & linear$n2 == n2 & linear$rho == .9, ]
  change <- 100 * (default / default[1] - 1)
  stopifnot(all(change[-1] < 0))
  rows <- sprintf('<tr><th scope="row">%s</th><td>%.3f</td><td>%s</td></tr>',
                  methods, default, c("Reference", sprintf("%.1f%% lower", -change[-1])))
  summary_text <- sprintf(paste("In Study 1, IntLS and IntLF reduced RMSE by %.1f%%",
                                "and %.1f%%, respectively, compared with SepL."),
                          -change[2], -change[3])
  replacements <- list(
    STUDY_SIZE = as.character(n2), SIZE_OPTIONS = paste(options, collapse = ""),
    DEFAULT_ROWS = paste(rows, collapse = "\n"), DEFAULT_SUMMARY = summary_text,
    UNIFORM_DATA = jsonlite::toJSON(linear, digits = 9)
  )
  for (key in names(replacements)) {
    tag <- paste0("__", key, "__")
    stopifnot(sum(grepl(tag, html, fixed = TRUE)) == 1L)
    html <- sub(tag, replacements[[key]], html, fixed = TRUE)
  }
  writeLines(html, file.path("pkgdown/assets", file), useBytes = TRUE)
}
write_comparison("biometrics.html", 200)
write_comparison("trial-comparison.html", 100, tutorial = TRUE)
