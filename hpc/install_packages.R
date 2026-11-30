# Packages needed to run simulation_scripts/GrOU/cGrOU_main.R.
# Run once on the cluster, after `module load ... R/...` (the same modules as in the job scripts):
#
#   Rscript hpc/install_packages.R
#
# The packages go into your personal library (R_LIBS_USER, created if missing), because the
# R installation of the cluster is not writable. Run it again after changing the R module:
# packages built for one R version are not used by another.
#
# ADMM, CVXR, tsDyn, fastmatrix and float are NOT needed by the GrOU scripts (the function
# files attach them only if they are installed).

pkgs <- c("here", "magrittr", "pracma", "Matrix", "MASS",          # functions
          "psych", "dplyr", "tidyr", "tibble", "reshape2",
          "matrixcalc", "abind",
          "future", "future.apply", "progressr",                   # parallel + progress
          "ggplot2", "ggnewscale", "scales")                       # plots

lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(lib)) {
  lib <- path.expand(strsplit(lib, .Platform$path.sep)[[1]][1])
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
} else {
  lib <- .libPaths()[1]
}
cat("R", as.character(getRversion()), "- personal library:", lib, "\n")

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0) {
  cat("Installing:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, lib = lib, repos = "https://stat.ethz.ch/CRAN/",
                   Ncpus = max(1L, parallel::detectCores() - 1L))
}

# check that everything loads
still_missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing) > 0) {
  stop("Could not install: ", paste(still_missing, collapse = ", "),
       ". Look for the compilation error above (a missing system library is usually",
       " fixed by loading its module before R).")
}
cat("All packages are installed.\n")
