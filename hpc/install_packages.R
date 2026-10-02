# Packages needed to run simulation_scripts/GrOU/cGrOU_main.R.
# Run once on the cluster, after `module load ... R/...`:
#
#   Rscript hpc/install_packages.R
#
# ADMM, CVXR, tsDyn, fastmatrix and float are NOT needed by the GrOU scripts (the function
# files attach them only if they are installed).

pkgs <- c("here", "magrittr", "pracma", "Matrix", "MASS",          # functions
          "psych", "dplyr", "tidyr", "tibble", "reshape2",
          "matrixcalc", "abind",
          "future", "future.apply", "progressr",                   # parallel + progress
          "ggplot2", "ggnewscale")                                 # plots

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) == 0) {
  cat("All packages are installed.\n")
} else {
  cat("Installing:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, repos = "https://stat.ethz.ch/CRAN/")
}
