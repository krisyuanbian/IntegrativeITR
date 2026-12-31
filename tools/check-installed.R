# Run from the repository root after installing the built source archive.
library(IntegrativeITR)
pkg <- "IntegrativeITR"
version <- unname(read.dcf("DESCRIPTION", fields = "Version")[1L, 1L])
stopifnot(as.character(packageVersion(pkg)) == version)
message(pkg, " ", version, " loaded from ", find.package(pkg))

refs <- citation(pkg)
stopifnot(length(refs) == 2L,
          identical(refs[[1L]]$bibtype, "Article"),
          identical(refs[[1L]]$year, "2026"),
          identical(refs[[1L]]$journal, "Biometrics"),
          identical(refs[[1L]]$doi, "10.1093/biomtc/ujag083"),
          identical(refs[[1L]]$pages, "ujag083"),
          identical(refs[[1L]]$volume, "82"),
          identical(refs[[1L]]$number, "2"),
          identical(refs[[2L]]$bibtype, "Manual"),
          identical(refs[[2L]]$year, "2026"),
          identical(refs[[2L]]$title, paste0(pkg, ": ", packageDescription(pkg)$Title)),
          identical(refs[[2L]]$note, paste("R package version", version)),
          !any(grepl("-private", toBibtex(refs), fixed = TRUE)),
          !any(grepl("network", getNamespaceExports(pkg), fixed = TRUE)))

# The package authors are a subset of the original Biometrics authors.
software <- c("Yuan Bian", "Donglin Zeng", "Yuanjia Wang")
article <- c("Yuan Bian", "Donglin Zeng", "Hyun-Joon Yang",
             "Leanne M. Williams", "Yuanjia Wang")
full_names <- function(x) format(x, include = c("given", "family"))
info <- packageDescription(pkg)
authors <- as.person(info$Author)
stopifnot(identical(full_names(authors), software),
          identical(authors$role, list(c("aut", "cre"), "aut", "aut")),
          identical(full_names(as.person(info$Maintainer)), software[1L]),
          identical(full_names(refs[[1L]]$author), article),
          identical(full_names(refs[[2L]]$author), software))

# R Markdown installs yaml. Check the GitHub citation when available.
if (file.exists("CITATION.cff") && requireNamespace("yaml", quietly = TRUE)) {
  cff <- yaml::read_yaml("CITATION.cff")
  cff_names <- function(x) vapply(x, function(person)
    paste(person[["given-names"]], person[["family-names"]]), character(1))
  stopifnot(identical(cff$type, "software"),
            identical(cff$title, pkg),
            identical(cff$version, version),
            identical(cff$url, refs[[2L]]$url),
            grepl(cff$url, info$URL, fixed = TRUE),
            identical(paste0(cff[["repository-code"]], "/issues"), info$BugReports),
            identical(cff$message, attr(refs, "mheader")),
            identical(cff_names(cff$authors), software),
            identical(cff_names(cff$contact), software[1L]),
            identical(cff_names(cff[["preferred-citation"]]$authors), article),
            identical(cff[["preferred-citation"]]$type, "article"),
            identical(cff[["preferred-citation"]]$title, refs[[1L]]$title),
            identical(cff[["preferred-citation"]]$doi, refs[[1L]]$doi))
}

overview <- as.character(help("IntegrativeITR-package", package = "IntegrativeITR"))
stopifnot(length(overview) == 1L,
          identical(overview, as.character(help("IntegrativeITR", package = "IntegrativeITR"))),
          length(help("fit_itr", package = "IntegrativeITR")) == 1L,
          length(help("fit_gao_itr", package = "IntegrativeITR")) == 1L,
          length(help("fit_qiu_itr", package = "IntegrativeITR")) == 1L,
          length(help("propensity_model", package = "IntegrativeITR")) == 1L,
          length(help("propensity_scores", package = "IntegrativeITR")) == 1L,
          length(help("agreement_itr", package = "IntegrativeITR")) == 1L,
          length(help("predict.itr_rule", package = "IntegrativeITR")) == 1L)

# Check both discoverability via vignette() and the installed HTML files.
guides <- c("borrowing", "assignment", "tuning", "evaluation",
            "single-trial", "related")
for (name in guides) {
  guide <- vignette(name, package = pkg)
  html <- paste0(name, ".html")
  file <- system.file("doc", html, package = pkg, mustWork = TRUE)
  stopifnot(identical(guide$PDF, html), file.size(file) > 0)
}
# Confirm the tutorial, homepage and installed results use the same values.
linear <- read.csv(system.file("extdata", "uniform-linear.csv", package = pkg, mustWork = TRUE))
lead <- subset(linear, rho == .9 & (trial == 1 | n2 == 100))
limit <- subset(linear, trial == 1 & rho == .3 & n2 == 100)
stopifnot(nrow(linear) == 20L, nrow(lead) == 4L, nrow(limit) == 1L,
          all(linear$n1 == 100), all(linear$replicates == 200),
          lead$value_SepL < lead$value_IntLS, lead$value_IntLS < lead$value_IntLF,
          lead$SepL > lead$IntLS, lead$IntLS > lead$IntLF,
          limit$value_IntLF < limit$value_SepL)
if (file.exists("inst/extdata/uniform-linear.csv")) {
  stopifnot(identical(linear, read.csv("inst/extdata/uniform-linear.csv")))
}
# The two related-methods tables must include every simulated setting.
for (filename in c("gao-comparison.csv", "qiu-comparison.csv")) {
  x <- read.csv(system.file("extdata", filename, package = pkg, mustWork = TRUE))
  stopifnot(all(is.finite(x$value)), all(x$accuracy >= 0 & x$accuracy <= 1),
            all(c("replicates", "n_test") %in% names(x)),
            all(x$replicates == 200L), all(x$n_test == 100000L))
  if (filename == "gao-comparison.csv") {
    stopifnot(nrow(x) == 14L, all(x$rmse > 0),
              all(table(x$rho, x$method) == 1L))
  } else {
    stopifnot(nrow(x) == 24L,
              all(table(x$direction, x$setting, x$method) == 1L))
  }
  local_file <- file.path("inst", "extdata", filename)
  if (file.exists(local_file)) stopifnot(identical(x, read.csv(local_file)))
}
dtr <- read.csv(system.file("extdata", "dtrlearn2-matched.csv", package = pkg, mustWork = TRUE))
stopifnot(nrow(dtr) == 800L, setequal(dtr$seed, 101:300),
          all(table(dtr$seed, dtr$allocation, dtr$kernel) == 1L),
          all(is.finite(dtr$value_rwl)), all(is.finite(dtr$value_ols)))
for (name in c("README.md", "TUTORIALS.md")) {
  stopifnot(file.size(system.file(name, package = pkg, mustWork = TRUE)) > 0)
}
message("Verified both citations, software authorship, package help, installed walkthroughs and all six vignettes.")
for (file in c("gao.R", "qiu.R", "populations.R", "loss-curves.R", "overlap.R", "boundaries.R"))
  stopifnot(file.size(system.file("examples", file, package = pkg, mustWork = TRUE)) > 0)
