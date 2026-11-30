
# MAIN FOR MC SIMULATIONS FOR GrOU MODEL
#
# Graph Ornstein-Uhlenbeck process with unknown graph topology.
# This script holds ALL the settings and calls, in order:
#
#   cGrOU_sim.R    simulate B paths on the fine grid and sample them
#   cGrOU_fit.R    fit the model on each replicate (see `fit_method` below)
#   cGrOU_plot.R   summary tables and plots
#
# The three scripts read their settings from the global environment. Each one has
# defaults, so it can also be run on its own once setting_info.RData exists.
#
# Batch use (e.g. on a cluster, see hpc/run_cGrOU.sh). The settings of the sections
# WHAT TO RUN and FIT can be overridden on the command line as name=value:
#
#   Rscript simulation_scripts/GrOU/cGrOU_main.R n.obs.stima.grid=5000 fit_method=cal_grid
#
# A value is read as R code (5000, "c(1000,5000)", TRUE); a plain word is taken as text.
# The model and simulation settings (Tsec, d, B, ...) cannot be overridden this way: they
# define which data set is used.

library(here)
library(magrittr)

source(here::here("functions/CAL_LS_functions.R"))            # build_basis_nemo()
source(here::here("functions/GrOU_functions_reorganized.R"))

scripts_path <- here::here("simulation_scripts", "GrOU")


# COMMAND LINE ---------------------------------------------------------------
# (nothing to set here; empty when the script is sourced from RStudio)

cli <- list()
for (a in commandArgs(trailingOnly = TRUE)) {
  if (!grepl("^[A-Za-z][A-Za-z0-9._]*=", a))
    stop("Command line argument not of the form name=value: ", a)
  val <- sub("^[^=]*=", "", a)
  parsed <- tryCatch(eval(parse(text = val), envir = baseenv()), error = function(e) val)
  cli[[sub("=.*$", "", a)]] <- if (is.atomic(parsed)) parsed else val
}

cli_run_settings <- c("run_sim", "run_fit", "run_plot", "results_dir")
cli_fit_settings <- c("fit_method", "adapt_weights", "scale_by_n", "lambda_grid", "rho_adapt_grid",
                      "Bstima", "n.obs.stima.grid",
                      "maxiter.mef", "step_control", "curvature", "maxiter.cal", "rho_admm", "abstol.cal", "reltol.cal",
                      "cv_min_train", "cv_k", "cv_window",
                      "parallel", "n_workers", "restart_fit", "save_full_fits",
                      "plots_per_grid_point")

if (length(setdiff(names(cli), c(cli_run_settings, cli_fit_settings))) > 0)
  stop("Unknown setting(s) on the command line, or setting(s) that cannot be overridden: ",
       paste(setdiff(names(cli), c(cli_run_settings, cli_fit_settings)), collapse = ", "))

apply_cli <- function(settings) {
  # overwrite the settings named in `settings` with the values given on the command line
  for (nm in intersect(names(cli), settings)) {
    assign(nm, cli[[nm]], envir = globalenv())
    cat(sprintf(" command line: %s <- %s\n", nm, paste(deparse(cli[[nm]]), collapse = "")))
  }
}


# WHAT TO RUN ----------------------------------------------------------------
# set to FALSE to skip a step (e.g. to refit with another method on the same
# simulated data, or to redo the plots only)

run_sim  <- FALSE    # TRUE: the 50 paths of the s88 network (B = 50) are not simulated yet;
                    # it takes a few seconds. The seeds are fixed per replicate, so running it
                    # again gives the same paths, and replicates 1-10 are the paths of the
                    # 10-replicate data set. Set it to FALSE after the first run to skip it.
                    # Already in results/:
                    #   s88 network (graph_tag = "s88"): Tsec = 10000, D10000, 10 replicates
                    #   s70 network (graph_tag = "s70"): Tsec = 10000, D10000 (Delta = 1)
                    #                                    and Tsec = 1000, D1000 (Delta = 0.1)
run_fit  <- TRUE
run_plot <- TRUE

results_dir <- "results"  # top folder of all outputs (relative to the repository root).
                          # hpc/test_cGrOU.sh sets "results_test", so a test run never
                          # touches the real results.

apply_cli(cli_run_settings)


# SETTING --------------------------------------------------------------------

## time  ---------------------------------------------------------------------
Tsec  <- 10000                                    # length of time interval in sec
# Tsec  <- 1000                                   # data set with Delta = 0.1 (see below)
delta <- 1 / 1e4                                  # step of the simulation grid
nT    <- round(Tsec / delta)                      # number of simulated time points


## graph  --------------------------------------------------------------------
d <- 20                                           # number of nodes
graph_tag <- "s88"                                # which network with d nodes (graph_sim.R),
                                                  # named by its sparsity (% of zero entries of W):
#   "s70"  nodes20_s70_W.csv   120 non-zero entries, 2 to 9 neighbours per node;
#                              off-diagonal entries of Q: 0.056 to 0.25
#   "s88"  nodes20_s88_W.csv    50 non-zero entries, 1 to 4 neighbours per node;
#                              off-diagonal entries of Q: 0.125 to 0.5
# Each network has its own results folder: results/GrOU/nodes20_s70/ and results/GrOU/nodes20_s88/
graph_name <- paste0("nodes", d, "_", graph_tag)  # e.g. "nodes20_s88"
W <- read.csv2(here::here("simulation_scripts", "graph", paste0(graph_name, "_W.csv")),
               sep = ",", dec = ".")
W <- as.matrix(W)

Wbar <- (rowSums(W)^(-1) %>% diag()) %*% W

theta0 <- c(0.5, 0.9)                             # (network effect, momentum effect)
Q <- theta0[2] * diag(d) + theta0[1] * Wbar

# NOTE: expm() below (and inside the GrOU functions) resolves to Matrix::expm,
# because Matrix is attached after pracma.
max_eigen_dyn_mat <- eigen(expm(-0.1 * Q), only.values = TRUE)$values %>%
  Mod() %>%
  max()


## constraints matrix --------------------------------------------------------
# unknown graph: vec(Q) = R gamma, constant diagonal and constant row sums

R <- build_basis_nemo(d) %>% as.matrix()
gamma0 <- solve(t(R) %*% R) %*% t(R) %*% c(Q)
gamma0 <- ifelse(abs(gamma0) <= 1e-12, 0, gamma0)

# known graph (2 parameters):
#R = build_basis_nemo(d, graph_known = TRUE, Sg = W) %>% as.matrix()
#gamma0 = c(theta0[2], theta0[1])   # momentum effect, network effect

q <- ncol(R)


## innovation ----------------------------------------------------------------
sigmaeps <- 1


## output path ---------------------------------------------------------------
out_path <- here::here(results_dir, "GrOU", graph_name, paste0("Tsec", Tsec))
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)


## save info setting ---------------------------------------------------------
# (written under a temporary name first: several jobs sharing out_path can start at the
#  same time without one of them reading a half-written file)
setting_to_save <- file.path(out_path, "setting_info.RData")
setting_tmp     <- paste0(setting_to_save, ".", Sys.getpid(), ".tmp")
save(Tsec, delta, nT,
     W, d, graph_tag,
     theta0, Q, R, gamma0, q,
     sigmaeps,
     file = setting_tmp)
if (!file.rename(setting_tmp, setting_to_save)) {
  file.copy(setting_tmp, setting_to_save, overwrite = TRUE)
  unlink(setting_tmp)
}

#load(setting_to_save)


# SIMULATION and SAMPLE ------------------------------------------------------

B <- 100                           # number of replicates (data file: D.._rep<B>_ysampled.rds)
sampling_freq_on_sim <- 1/10000   # sampling frequency on the simulation grid:
                                  # observed Delta = delta / sampling_freq_on_sim
sim_method <- "sampled"           # "fine_grid": simulate the whole fine grid, then sample it
                                  # "sampled"  : simulate directly at the sampling interval; same
                                  #              distribution, no fine path in memory. Use it when
                                  #              nT is too large (Tsec = 10000: nT = 1e8, 16 GB per path)
# The two data sets in results/ (10 replicates x 10000 observations each):
#   Delta = 1   : Tsec <- 10000, sampling_freq_on_sim <- 1/10000, sim_method <- "sampled"
#   Delta = 0.1 : Tsec <- 1000,  sampling_freq_on_sim <- 1/1000,  sim_method <- "fine_grid"
save_ysim <- FALSE                # TRUE: also save the paths on the fine grid
                                  # (d x nT doubles per replicate: 1.6 GB each with
                                  #  d = 20, nT = 1e7). Seeds are fixed per replicate,
                                  #  so the paths can always be regenerated.

if (run_sim) {
  cat("\n SIMULATION and SAMPLE STARTED. \n")
  source(file.path(scripts_path, "cGrOU_sim.R"))
  cat("\n SIMULATION and SAMPLE FINISHED. \n")
}


# FIT ------------------------------------------------------------------------

## estimator -----------------------------------------------------------------

fit_method <- "mef"
#   "mef"       (a) unpenalised estimator, mef_gauss_newton()
#   "cal_grid"  (b) penalised estimator, cal_mef_admm() on the full sample for every
#                   (lambda, rho_adapt) in lambda_grid x rho_adapt_grid.
#                   One lambda and one rho_adapt = a single fixed-penalty fit.
#   "cal_cv"    (c) penalised estimator with (lambda, rho_adapt) selected by
#                   cross-validation, cv_cal_mef(), then refit on the full sample.
#                   A grid of length 1 is held fixed; if both have length 1 there
#                   is nothing to select and CV is skipped.
#   "cal_bic"   (d) penalised estimator with (lambda, rho_adapt) selected by BIC,
#                   bic_cal_mef(): each pair is fitted once on the full sample and the
#                   one with the smallest  N log(RSS/N) + df log(N)  is kept.
#                   About 5 times cheaper than "cal_cv" (no folds, no refit).

adapt_weights <- "mef"            # used by (b), (c) and (d)
#   "mef"     adaptive weights from a first-stage unpenalised fit   -> CAL
#   "gamma0"  adaptive weights from the true parameter              -> oracle CAL
#   "none"    no adaptive weights (fit_adapt = FALSE)               -> plain lasso;
#             rho_adapt_grid is ignored

scale_by_n <- TRUE                # scale on which lambda_grid is given, used by (b), (c) and (d)
#   TRUE   lambda is the penalty on the AVERAGED criterion. The fit multiplies it by
#          (n.obs.stima - 1)^2 (criterion 0.5 ||G_n||^2; before 2026-11-30, step_control = TRUE
#          used the least-squares criterion S and n.obs.stima - 1), which gives
#          exactly the same estimator as before; only the labelling of lambda changes, so that
#          one grid means the same thing for every n.obs.stima (and in every CV fold).
#   FALSE  lambda is the penalty on the summed estimating function (as in the first runs):
#          the same lambda is a weaker penalty in a longer sample.

lambda_grid    <- 10^(seq(-6, -1, length.out = 6)) # Delta = 1, step_control = TRUE, scale_by_n = TRUE -- tuned for the OLD step control on S (lambda * (n - 1)): re-tune for 0.5 ||G_n||^2
# 1e-6, 3.2e-6, 1e-5, 3.2e-5, 1e-4, 3.2e-4, 1e-3, 3.2e-3, 1e-2, 3.2e-2 (half a decade apart).
# This grid was tuned on the s70 network (graph_tag = "s70"); it is kept for the s88 one,
# where it has not been tuned: check in *_selected.csv that the selected lambda is not at an
# end of the grid.
# s70 network: the last two values are for n.obs.stima = 1000; with the 8-value grid below,
# CV selected its largest lambda (3.2e-3) in 7 of 10 replicates. At n.obs.stima = 5000 and
# 10000 the 8-value grid was enough (selected lambda between 3.2e-6 and 1e-3):
# lambda_grid    <- 10^(seq(-6, -2.5, length.out = 8))
#
# How the first 8 values were chosen:
# Empirical choice, from replicate 1 only:
#   - the fit goes from almost all edges kept (1e-5) to an empty graph (1e-2) at
#     n.obs.stima = 1000 and 10000;
#   - lower end: the BIC selection at n.obs.stima = 10000 stopped at 1e-5, the smallest value
#     of 10^seq(-5, -3), so 1e-6 and 3.2e-6 are added;
#   - upper end: in a test at n.obs.stima = 1000 with rho_adapt = 1 and 2 the CV error was
#     smallest at 1e-3, so 3.2e-3 was added (not enough for rho_adapt = 0.5, see above).
# The same grid is used for every n.obs.stima: check in *_selected.csv that the selected
# lambda is not at an end of the grid.
#
# grids of the earlier runs (step_control = FALSE, Delta = 0.1):
# lambda_grid    <- 10^(seq(-7, -5, length.out = 5))  # scale_by_n = TRUE; on the summed scale
#                                                     # 0.1 ... 10 at n.obs.stima = 1000,
#                                                     # 2.5 ... 250 at 5000, 10 ... 1000 at 10000
# lambda_grid    <- 10^(seq(-1, 1, length.out = 5))   # grid of the first runs, with scale_by_n = FALSE
# lambda_grid    <- 1e-6                               # single value

rho_adapt_grid <- c(0.5, 1, 2)
# rho_adapt_grid <- c(2, 4, 10)
# rho_adapt_grid <- 1                                  # single value


## sample used in the fit ----------------------------------------------------

Bstima <- 100                      # number of replicates to fit (<= B)

#n.obs.stima.grid <- 1000
n.obs.stima.grid <- c(1000, 5000, 10000)  # number of observations used in the fit;
                                          # the fit (and plots) are repeated for each value


## algorithm -----------------------------------------------------------------

maxiter.mef <- 100                # Gauss-Newton iterations (unpenalised / first stage)
step_control <- TRUE              # how the gamma-step is taken, in all four methods
#   The criterion is always 0.5 ||G_n||^2 (+ lambda * penalty); every step comes from gamma_update().
#   FALSE  full step at every iteration. Fine at Delta = 0.1, may diverge at larger Delta.
#   TRUE   Armijo backtracking on 0.5 ||G_n||^2 (+ the ADMM term), quadratic refinement and
#          Levenberg-Marquardt retries (cgrou_gamma_step()). Same estimator as FALSE.
#          Files end in "_ctrlG".
#          (Before 2026-11-30, TRUE minimised the least-squares criterion S instead, with lambda
#           scaled by n - 1; those files end in "_stepctrl" and their lambda grids are not
#           comparable with the current ones.)
curvature <- "exact"               # matrix K of the gamma-update (K'K + rho R'R) p = -(K'G_n + ...)
#   "exact"  Jacobian of G_n (compute_jac_mat()).
#   "H"      its approximation without the residual term (first order in Delta): much cheaper,
#            same unpenalised estimator, but with lambda > 0 a slightly different estimate.
#            Files end in "_curvH".
maxiter.cal <- 1000               # ADMM iterations
rho_admm    <- "auto"             # initial ADMM penalty parameter: a number, or "auto" =
                                  # trace(K'K) / trace(R'R) at the starting value (K = J or H,
                                  # see curvature). It only affects the
                                  # speed of the ADMM, not the estimate.
abstol.cal  <- 1e-6               # ADMM tolerances, used in CV fits and final fits
reltol.cal  <- 1e-6


## cross-validation (only "cal_cv") ------------------------------------------
# leave-k-out future splits, see leave_k_out_future_splits()

cv_min_train <- NULL              # width of the first training block
cv_k         <- NULL              # size of each test block
cv_window    <- "expanding"       # or "sliding"
# NULL = same proportions for every n.obs.stima (5 folds), set in cGrOU_fit.R:
#   min_train = n.obs.stima / 2,  k = n.obs.stima / 10
#   e.g. 1000 -> 500, 100;  5000 -> 2500, 500;  10000 -> 5000, 1000


## computation ---------------------------------------------------------------

parallel         <- TRUE          # fit the replicates in parallel (future::multisession)
n_workers        <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "10"))
                                  # in a Slurm job: the CPUs given to the job (--cpus-per-task);
                                  # otherwise 10. Never more workers than replicates are started.
restart_fit      <- TRUE         # FALSE: if a run with the same settings was interrupted, continue
                                  #        it (each replicate is saved as soon as it is done);
                                  # TRUE : always start from scratch
save_full_fits   <- FALSE         # TRUE: keep gamma.hist, resids and J of every ADMM fit
                                  # (large: 2 x q x maxiter doubles per fit)


## plots ---------------------------------------------------------------------

plots_per_grid_point <- TRUE      # "cal_grid": one set of plots per (lambda, rho_adapt)


## command line overrides ----------------------------------------------------

apply_cli(cli_fit_settings)


## run -----------------------------------------------------------------------

t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(t0, "%Y-%m-%d %H:%M:%S")))

for (ns in n.obs.stima.grid) {
  cat(paste0("\n ================ n.obs.stima = ", ns, "  ================\n"))

  n.obs.stima <- ns

  if (run_fit) {
    cat("\n FIT STARTED. \n")
    source(file.path(scripts_path, "cGrOU_fit.R"))
    cat("\n FIT FINISHED. \n")
  }

  if (run_plot)
    source(file.path(scripts_path, "cGrOU_plot.R"))
}

if (parallel) future::plan(future::sequential)    # release the workers

t1 <- Sys.time()
cat(sprintf("\n Finished: %s\n", format(t1, "%Y-%m-%d %H:%M:%S")))


# To compare several settings in one go, wrap the loop above, e.g.
#
# for (f in c(1/100, 1/1000)) {            # sampling frequencies (needs run_sim per f)
#   sampling_freq_on_sim <- f
#   source(file.path(scripts_path, "cGrOU_sim.R"))
#   for (ns in n.obs.stima.grid) { ... }
# }