library(IntegrativeITR)
release <- read.dcf("DESCRIPTION", fields = "Version")[1, 1]
if (release != as.character(packageVersion("IntegrativeITR")))
  stop("Install the package version in this checkout before building the website.")
archive <- paste0("IntegrativeITR_", release, ".tar.gz")
if (!file.exists(archive)) archive <- file.path("..",archive)
if (!file.exists(archive)) stop("Build the source archive before building the website.")
dir.create("pkgdown/assets", recursive = TRUE, showWarnings = FALSE)
set.seed(44)
n <- 240
X1 <- runif(n,-1,1)
X2 <- runif(n,-1,1)
A <- sample(c("B","A"),n,TRUE)
Y <- 4 + X1 + ifelse(A=="B",1,-1)*1.5*(X1^2+X2^2-.6) + runif(n,-1,1)
d <- data.frame(X1,X2,A,Y)
rule <- function(method,kernel) fit_single_itr(d,method=method,kernel=kernel,
  positive_treatment="B",lambda=c(.005,.05,.5),loss="l2")
fits <- list("Q · Gaussian"=rule("Q","rbf"),"Q · Linear"=rule("Q","linear"),
             "RWL · Gaussian"=rule("RWL","rbf"),"AOL · Gaussian"=rule("AOL","rbf"))
explore_itr(fits,d,"pkgdown/assets/explorer.html")
source("tools/build-pair.R", local = TRUE)
source("tools/build-biometrics.R", local = TRUE)
# pkgdown renders all top-level Markdown by default. Build from an explicit
# list so that adding local review notes cannot add pages to the website.
stage <- tempfile("itr-site-")
dir.create(stage)
inputs <- c("DESCRIPTION", "LICENSE", "NAMESPACE", "R", "man", "inst",
            "vignettes", "pkgdown", "_pkgdown.yml", "index.md", "README.md",
            "VALIDATION.md", "DEVELOPMENT.md", "OPTIMIZATION.md", "NEWS.md", "CITATION.cff")
stopifnot(all(file.copy(inputs, stage, recursive = TRUE)))
# The repository version of the validation report uses relative source paths.
validation <- file.path(stage, "VALIDATION.md")
lines <- readLines(validation, encoding = "UTF-8")
stopifnot("## Two-trial study with enhanced settings" %in% lines)
lines <- append(lines, c("", "[Explore the separate stress test](pair.html)"),
                after = match("## Two-trial study with enhanced settings", lines))
lines <- gsub("(inst/extdata/", "(extdata/", lines, fixed = TRUE)
lines <- gsub("(vignettes/single-trial.Rmd", "(articles/single-trial.html", lines, fixed = TRUE)
lines <- gsub("(vignettes/related.Rmd", "(articles/related.html", lines, fixed = TRUE)
writeLines(lines, validation)
dev <- file.path(stage, "DEVELOPMENT.md")
lines <- gsub("(inst/extdata/", "(extdata/", readLines(dev), fixed = TRUE)
lines <- gsub("(VALIDATION.md#", "(VALIDATION.html#", lines, fixed = TRUE)
writeLines(lines, dev)
# Link the installed guide to the online benchmark only in the site build.
single <- file.path(stage, "vignettes", "single-trial.Rmd")
lines <- readLines(single, encoding = "UTF-8")
writeLines(sub("The validation report compares these methods with other R packages.",
               "The [validation report](../VALIDATION.html#benchmark-against-other-learning-procedures) compares these methods with other R packages.",
               lines, fixed = TRUE), single)
related <- file.path(stage, "vignettes", "related.Rmd")
lines <- readLines(related, encoding = "UTF-8")
writeLines(sub("The validation report",
               "The [validation report](../VALIDATION.html#related-integrative-methods)",
               lines, fixed = TRUE), related)
# Installed guides and script-free readers get the two-study table.
# The site shows the controls only once the live comparison has loaded.
borrow <- file.path(stage, "vignettes", "borrowing.Rmd")
lines <- readLines(borrow, encoding = "UTF-8")
anchor <- which(lines == '<div class="tutorial-static">')
stopifnot(length(anchor) == 1L)
demo <- paste('<iframe class="paper-demo tutorial-demo" hidden',
              'title="Compare value RMSE and mean value across trials"',
              'src="../trial-comparison.html"></iframe>')
writeLines(append(lines, c(demo, ""), after = anchor - 1L), borrow)
pkgdown::build_site(pkg = stage, preview = FALSE, install = FALSE, new_process = FALSE,
                    override = list(destination = file.path(getwd(), "docs")))
# Keep navigation on the host where the reader opened the site. pkgdown uses
# the public URL for search, package links and aliases even in local previews.
base <- sub("^url: +", "", grep("^url: ", readLines("_pkgdown.yml"), value = TRUE))
stopifnot(length(base) == 1L, endsWith(base, "/"))
for (file in setdiff(list.files("docs", pattern = "\\.html$", recursive = TRUE), "404.html")) {
  path <- file.path("docs", file)
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl(base, lines, fixed = TRUE))) next
  prefix <- if (dirname(file) == ".") "" else "../"
  lines <- gsub(paste0('<a href="', base, '">'), paste0('<a href="', prefix, 'index.html">'),
                lines, fixed = TRUE)
  lines <- gsub(paste0('<a href="', base), paste0('<a href="', prefix), lines, fixed = TRUE)
  lines <- gsub(paste0('0;URL=', base), paste0('0;URL=', prefix), lines, fixed = TRUE)
  writeLines(lines, path, useBytes = TRUE)
}
# Resolve search results relative to the index, including in a subdirectory.
index <- jsonlite::read_json("docs/search.json")
# pkgdown can also emit placeholders with an empty array for the path.
index <- Filter(function(x) is.character(x$path) && length(x$path) == 1L && nzchar(x$path), index)
stopifnot(length(index) > 0L)
for (i in seq_along(index)) {
  url <- index[[i]]$path
  if (startsWith(url, base)) url <- substring(url, nchar(base) + 1L)
  url <- sub("^/", "", url)
  stopifnot(file.exists(file.path("docs", url)))
  index[[i]]$path <- paste0("/", url)
}
jsonlite::write_json(index, "docs/search.json", auto_unbox = TRUE, null = "null")
js <- readLines("docs/pkgdown.js", warn = FALSE, encoding = "UTF-8")
where <- which(trimws(js) == "var data = await response.json();")
stopifnot(length(where) == 1L)
if (!any(grepl('item.path.slice(1), response.url', js, fixed = TRUE))) js <- append(js, c(
  '      if (typeof response !== "undefined") data.forEach(function (item) {',
  '        if (item.id == null) item.id = "main";',
  '        if (typeof item.path === "string" && item.path.startsWith("/"))',
  '          item.path = new URL(item.path.slice(1), response.url).href;',
  '      });'), after = where)
writeLines(js, "docs/pkgdown.js", useBytes = TRUE)
stopifnot(file.copy(archive,"docs",overwrite=TRUE),
          file.copy("CITATION.cff", "docs", overwrite=TRUE))
dir.create("docs/replication", showWarnings=FALSE)
stopifnot(all(file.copy(file.path("replication", c("quickstart.R", "gao.R", "qiu.R", "summary-sharing.R", "biometrics.R", "compare-methods.R", "convergence.R")),
                        "docs/replication", overwrite=TRUE)))
dir.create("docs/tools",showWarnings=FALSE)
resources <- c("summarize-linear.R",
               "check-objectives.R", "benchmark-pair.R", "pair-results.csv",
               "benchmark-single.R", "single-results.csv", "benchmark-robust.R",
               "benchmark-expanded.R", "expanded-results.csv", "robust-results.csv",
               "coverage-results.csv",
               "check-dtrlearn2-order.R", "compare-dtrlearn2.R")
stopifnot(all(file.copy(file.path("tools",resources),"docs/tools",overwrite=TRUE)))
dir.create("docs/extdata", showWarnings = FALSE)
stopifnot(all(file.copy(file.path("inst/extdata", c("gao-comparison.csv", "qiu-comparison.csv",
                                                    "uniform-linear.csv", "biometrics-linear.csv", "dtrlearn2-matched.csv")),
                        "docs/extdata", overwrite = TRUE)))
# A relative redirect keeps the old comparison URL working in local previews
# and in the offline ZIP, without publishing a second copy of the tutorial.
writeLines(c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
             '<meta http-equiv="refresh" content="0; url=borrowing.html">',
             '<title>IntegrativeITR tutorial</title></head>',
             '<body><a href="borrowing.html">Read the tutorial</a></body></html>'),
           "docs/articles/methods.html")
# Preserve the former DTRlearn2 tutorial link after moving its benchmark.
writeLines(c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
             '<meta http-equiv="refresh" content="0; url=../VALIDATION.html#dtrlearn2-comparison">',
             '<title>DTRlearn2 comparison</title></head>',
             '<body><a href="../VALIDATION.html#dtrlearn2-comparison">Read the comparison</a></body></html>'),
           "docs/articles/weighting.html")
# Keep previously shared bookmarks usable without duplicating the comparison.
for (old in c("RELATED", "REFERENCES")) {
  dest <- if (old == "REFERENCES") "articles/related.html#references" else "articles/related.html"
  writeLines(c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
               sprintf('<meta http-equiv="refresh" content="0; url=%s">', dest),
               '<title>Related integrative methods</title></head>',
               sprintf('<body><a href="%s">Open the comparison and references</a></body></html>', dest)),
             paste0("docs/", old, ".html"))
}
dir.create("docs/examples", showWarnings = FALSE)
stopifnot(all(file.copy(file.path("inst/examples", c("gao.R", "qiu.R", "populations.R")),
                        "docs/examples", overwrite = TRUE)))

# Format the printed output of help examples only. Keep column widths where
# possible and preserve small nonzero results and scientific notation.
for (page in list.files("docs/reference", pattern = "\\.(html|md)$", full.names = TRUE)) {
  lines <- readLines(page, warn = FALSE, encoding = "UTF-8")
  output <- grepl('^<span class="r-out co">|^#> ', lines)
  if (!any(output)) next
  rows <- lines[output]
  positions <- gregexpr("(?<!\\S) *-?[0-9]+\\.[0-9]+(?=\\s|<|$)", rows, perl = TRUE)
  matches <- regmatches(rows, positions)
  regmatches(rows, positions) <- lapply(matches, function(tokens) {
    x <- as.numeric(tokens)
    keep <- x != 0 & abs(x) < 0.0005
    width <- nchar(tokens)
    labels <- sprintf("%*.3f", width, x)
    labels[keep] <- tokens[keep]
    labels
  })
  lines[output] <- rows
  writeLines(lines, page, useBytes = TRUE)
}

# Every installed guide must be one click away in the Tutorials menu.
guides <- sub("\\.Rmd$", ".html", list.files("vignettes", pattern = "\\.Rmd$"))
for (name in c("index.html", file.path("articles", guides))) {
  page <- paste(readLines(file.path("docs", name), warn = FALSE), collapse = "\n")
  items <- regmatches(page, gregexpr('class="dropdown-item" href="[^"]+"', page))[[1L]]
  targets <- basename(sub('"$', '', sub('^.*href="', '', items)))
  if (!identical(sort(targets), sort(guides)))
    stop("Tutorial links are incomplete or duplicated on ", name)
}
