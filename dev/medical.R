# Run with Rscript --vanilla dev/medical.R after installing the package.
# Optionally pass the location of a separate library as the first argument.
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) .libPaths(c(args[1L], .libPaths()))
library(dimcontrast)
cat("dimcontrast", as.character(packageVersion("dimcontrast")), "\n")
ci <- read.csv(system.file("extdata", "medical-contrasts.csv", package = "dimcontrast"))
models <- c("R", "B", "A", "D", "P", "AD", "AP", "DP", "ADP")
sites <- c("BRFSS", "NHANES")
analyse <- function(grouped = FALSE) {
  z <- subset(ci, task == "Diabetes" & panel %in% sites)
  if (grouped) {
    z$lower <- z$group_lower
    z$upper <- z$group_upper
  }
  fs <- lapply(split(z, z$panel), function(x) width_frontier(models, x))
  print(lapply(fs, function(f) f$intervals))
  out <- common_expansion(fs, margin = 0.001)
  print(out$fixed)
  print(out$supported)
  stopifnot(!length(common_expansion(fs, margin = 0.01)$supported))
  out$supported
}
stopifnot(nrow(ci) == 315L)
cat("Record independence, exploratory margin 0.001\n")
stopifnot(identical(analyse(), "AD"))
cat("Sampling groups, exploratory margin 0.001\n")
stopifnot(!length(analyse(TRUE)))
cat("Neither design supports a common expansion at 0.01.\n")
