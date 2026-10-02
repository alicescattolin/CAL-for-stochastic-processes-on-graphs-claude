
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

library(here)
library(magrittr)

source(here::here("functions/CAL_LS_functions.R"))            # build_basis_nemo()
source(here::here("functions/GrOU_functions_reorganized.R"))

scripts_path <- here::here("simulation_scripts", "GrOU")


# WHAT TO RUN ----------------------------------------------------------------
# set to FALSE to skip a step (e.g. to refit with another method on the same
# simulated data, or to redo the plots only)

run_sim  <- FALSE   # the sampled paths for d = 20, Tsec = 1000, D1000 are already in results/
run_fit  <- TRUE
run_plot <- TRUE


# SETTING --------------------------------------------------------------------

## time  ---------------------------------------------------------------------
Tsec  <- 1000                                     # length of time interval in sec
delta <- 1 / 1e4                                  # step of the simulation grid
nT    <- round(Tsec / delta)                      # number of simulated time points


## graph  --------------------------------------------------------------------
d <- 20                                           # number of nodes
W <- read.csv2(here::here("simulation_scripts", "graph", paste0("W_", d, "nodes.csv")),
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
out_path <- here::here("results", "GrOU", paste0("W", d), paste0("Tsec", Tsec))
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)


## save info setting ---------------------------------------------------------
setting_to_save <- file.path(out_path, "setting_info.RData")
save(Tsec, delta, nT,
     W, d,
     theta0, Q, R, gamma0, q,
     sigmaeps,
     file = setting_to_save)

#load(setting_to_save)


# SIMULATION and SAMPLE ------------------------------------------------------

B <- 10                           # number of replicates
sampling_freq_on_sim <- 1/1000    # sampling frequency on the simulation grid:
                                  # observed Delta = delta / sampling_freq_on_sim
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

fit_method <- "cal_cv"
#   "mef"       (a) unpenalised estimator, mef_gauss_newton()
#   "cal_grid"  (b) penalised estimator, cal_mef_admm() on the full sample for every
#                   (lambda, rho_adapt) in lambda_grid x rho_adapt_grid.
#                   One lambda and one rho_adapt = a single fixed-penalty fit.
#   "cal_cv"    (c) penalised estimator with (lambda, rho_adapt) selected by
#                   cross-validation, cv_cal_mef(), then refit on the full sample.
#                   A grid of length 1 is held fixed; if both have length 1 there
#                   is nothing to select and CV is skipped.

adapt_weights <- "mef"            # used by (b) and (c)
#   "mef"     adaptive weights from a first-stage unpenalised fit   -> CAL
#   "gamma0"  adaptive weights from the true parameter              -> oracle CAL
#   "none"    no adaptive weights (fit_adapt = FALSE)               -> plain lasso;
#             rho_adapt_grid is ignored

lambda_grid    <- 10^(seq(-1, 1, length.out = 5))
# lambda_grid    <- c(0.001, 0.005, 0.01, 0.05, 0.1)
# lambda_grid    <- 1                                  # single value

rho_adapt_grid <- c(0.5, 1, 2)
# rho_adapt_grid <- c(2, 4, 10)
# rho_adapt_grid <- 1                                  # single value


## sample used in the fit ----------------------------------------------------

Bstima <- 10                      # number of replicates to fit (<= B)

n.obs.stima.grid <- c(1000, 5000, 10000)  # number of observations used in the fit;
                                          # the fit (and plots) are repeated for each value


## algorithm -----------------------------------------------------------------

maxiter.mef <- 100                # Gauss-Newton iterations (unpenalised / first stage)
maxiter.cal <- 1000               # ADMM iterations
rho_admm    <- 1                  # initial ADMM penalty parameter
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
n_workers        <- 10
checkpoint_every <- 10            # save a checkpoint every this many replicates
restart_fit      <- TRUE          # TRUE: start from scratch; FALSE: resume from checkpoint
save_full_fits   <- FALSE         # TRUE: keep gamma.hist, resids and J of every ADMM fit
                                  # (large: 2 x q x maxiter doubles per fit)


## plots ---------------------------------------------------------------------

plots_per_grid_point <- TRUE      # "cal_grid": one set of plots per (lambda, rho_adapt)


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


## VAR -----------------------------------------------------------------------

