# Run from the repository root to recreate the README figure.
# Reuse the quickstart so that the figure and its numerical checks agree.
local({
  source("replication/quickstart.R", local = TRUE)
  dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
  grDevices::png("man/figures/paired-gain.png",
                 width = 1640, height = 850, res = 180, bg = "white")
  tryCatch(plot_itr(fit, "gain", newdata = test, reference = "all"),
           finally = grDevices::dev.off())
})
