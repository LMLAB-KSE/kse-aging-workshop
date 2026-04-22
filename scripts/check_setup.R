suppressPackageStartupMessages({
  ok <- requireNamespace("renv", quietly = TRUE)
})

if (!ok) {
  stop("Package 'renv' is not available. Run: bash scripts/setup.sh")
}

cat("R setup check passed.\n")
cat("R version: ", as.character(getRversion()), "\n", sep = "")
cat("Platform: ", R.version$platform, "\n", sep = "")
cat("renv version: ", as.character(utils::packageVersion("renv")), "\n", sep = "")

if (file.exists("renv.lock")) {
  cat("renv.lock: found\n")
} else {
  cat("renv.lock: missing (expected only before instructor snapshots dependencies)\n")
}
