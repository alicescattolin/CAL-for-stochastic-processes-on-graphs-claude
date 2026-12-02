
# MAIN FOR MC SIMULATIONS FOR GVAR MODEL
#
# Graph Vector Autoregressive process with unknown graph topology.
# This script holds ALL the settings and calls, in order:
#
#   GVAR_sim.R    simulate B paths of the VAR(1)
#   GVAR_fit.R    fit the model on each replicate with the estimators switched on in FIT below
#   GVAR_plots.R  summary tables and plots
#
# The three scripts read their settings from the global environment. Each one has
# defaults, so it can also be run on its own once setting_info.RData exists.
#
# Batch use (e.g. on a cluster). The settings of the sections WHAT TO RUN and FIT can be
# overridden on the command line as name=value:
#
#   Rscript simulation_scripts/GVAR/GVAR_main.R n.obs.stima.grid=5000 run_fit=TRUE
#
# A value is read as R code (5000, "c(1000,5000)", TRUE); a plain word is taken as text.
# The model and simulation settings (nT, d, Q, B, ...) cannot be overridden this way: they
# define which data set is used.

library(here)
library(magrittr)

source(here::here("functions/CAL_LS_functions.R"))            # build_basis_nemo()
source(here::here("functions/GVAR_functions.R"))

scripts_path <- here::here("simulation_scripts", "GVAR")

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
cli_fit_settings <- c("run_fit_ls", "run_fit_cls", "run_fit_lasso", "run_fit_classo",
                      "lambda_grid_lasso", "lasso_nfolds",
                      "log10_lambda_grid", "rho_adapt_grid", "adapt_weights", "sign_constraint",
                      "weight_eps", "Bstima", "n.obs.stima.grid",
                      "maxiter.cal", "rho_admm", "admm_solver", "abstol.cal", "reltol.cal",
                      "cv_min_train", "cv_k", "cv_window",
                      "parallel", "n_workers", "restart_fit", "save_full_fits",
                      "plot_estimators")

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
# set to FALSE to skip a step (e.g. to refit with other estimators on the same
# simulated data, or to redo the plots only)

run_sim  <- TRUE    # TRUE: simulate the B paths (a few seconds). The seeds are fixed per
                    # replicate, so running it again gives the same paths. Set it to FALSE
                    # after the first run to skip it.
run_fit  <- TRUE
run_plot <- TRUE

results_dir <- "results"  # top folder of all outputs (relative to the repository root);
                          # e.g. results_dir=results_test on the command line for test runs

apply_cli(cli_run_settings)


# SETTING --------------------------------------------------------------------

## time  ---------------------------------------------------------------------
nT    <- 10000                                     # number of simulated time points


## graph  --------------------------------------------------------------------
d <- 20                                           # number of nodes
graph_tag <- "s88"                                # which network with d nodes (graph_sim.R),
# named by its sparsity (% of zero entries of W):
#   "s70"  nodes20_s70_W.csv   120 non-zero entries, 2 to 9 neighbours per node;
#                              off-diagonal entries of Q: 0.056 to 0.25
#   "s88"  nodes20_s88_W.csv    50 non-zero entries, 1 to 4 neighbours per node;
#                              off-diagonal entries of Q: 0.125 to 0.5
# Each network and nT has its own results folder: results/GVAR/nodes20_s88/nT10000/
graph_name <- paste0("nodes", d, "_", graph_tag)  # e.g. "nodes20_s88"
W <- read.csv2(here::here("simulation_scripts", "graph", paste0(graph_name, "_W.csv")),
               sep = ",", dec = ".")
W <- as.matrix(W)

Wbar <- (rowSums(W)^(-1) %>% diag()) %*% W

theta0 <- c(0.3, 0.6)                             # (network effect, momentum effect)
Q <- theta0[2] * diag(d) + theta0[1] * Wbar


max_eigen_dyn_mat <- eigen(Q, only.values = TRUE)$values %>%
  Mod() %>%
  max()                                           # < 1: stationary VAR(1)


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
out_path <- here::here(results_dir, "GVAR", graph_name, paste0("nT", nT))
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)



## save info setting ---------------------------------------------------------
# (written under a temporary name first: several jobs sharing out_path can start at the
#  same time without one of them reading a half-written file)
setting_to_save <- file.path(out_path, "setting_info.RData")
setting_tmp     <- paste0(setting_to_save, ".", Sys.getpid(), ".tmp")
save(nT, d,
     W, graph_tag, theta0, Q,
     R, gamma0, q,
     sigmaeps,
     file = setting_tmp)
if (!file.rename(setting_tmp, setting_to_save)) {
  file.copy(setting_tmp, setting_to_save, overwrite = TRUE)
  unlink(setting_tmp)
}

#load(setting_to_save)


# SIMULATION -----------------------------------------------------------------

B <- 3                           # number of replicates (data file: rep<B>_ysim.rds)

save_ysim <- TRUE                 # TRUE: save the paths (d x nT doubles per replicate:
                                  # 1.6 MB each with d = 20, nT = 1e4). Needed by GVAR_fit.R.

if (run_sim) {
  source(file.path(scripts_path, "GVAR_sim.R"))
}


# FIT ------------------------------------------------------------------------

## estimators ----------------------------------------------------------------
# see GVAR_fit.R; each one is saved in its own file <out_path>/rep<Bstima>_nobs<n>_<estimator>....rds

run_fit_ls     <- TRUE            # (a) unconstrained least squares                MTS::VAR()
run_fit_cls    <- TRUE            # (b) constrained least squares, vec(Q) = R gamma VAR_linfit2()
run_fit_lasso  <- TRUE            # (c) unconstrained lasso, blocked CV             glmnet::cv.glmnet()
run_fit_classo <- TRUE            # (d) constrained adaptive lasso, future CV + refit
                                  #                                 cv_VAR_CAL_LS() + fit_VAR_CAL_LS()


## (c) lasso -----------------------------------------------------------------

lambda_grid_lasso <- NULL         # NULL: glmnet's own lambda path (100 values, on glmnet's scale
                                  # 1/(2N) RSS + lambda ||vec(Q)||_1). Or a vector of lambdas.
lasso_nfolds      <- 10           # blocked CV: contiguous blocks of time points


## (d) constrained adaptive lasso ----------------------------------------------

log10_lambda_grid <- seq(-5, 4, length.out = 3)
# LOG10 scale: the penalties are 10^log10_lambda_grid, on the scale of the criterion
# 1/2 ||ybold - Xcov R gamma||^2 + lambda ||W R gamma||_1 (summed over the d (n.obs.stima - 1)
# equations, NOT averaged), so the same lambda is a weaker penalty in a longer sample.
# 0.1 ... 1e4, half a decade apart. Range chosen from the test run (d = 20, s88, n.obs.stima = 1000,
# 2 replicates: CV selected lambda = 3.16 with rho_adapt = 1); not tuned for larger n.obs.stima,
# where the same penalty needs a larger lambda. GVAR_fit.R warns if the selected lambda is at
# an end of the grid.

rho_adapt_grid <- c(0.5, 1, 2)
# rho_adapt_grid <- 1                                  # single value

adapt_weights <- "ls"
#   "ls"      adaptive weights from the constrained LS fit on the same sample  -> CAL
#   "gamma0"  adaptive weights from the true parameter                         -> oracle CAL
#   "none"    no adaptive weights (rho_adapt = 0)                              -> plain constrained lasso;
#             rho_adapt_grid is ignored

sign_constraint <- "none"
#   "none"    no sign constraint                     (ADMM::admm.genlasso)
#   "nonneg"  every entry of Q = R gamma is >= 0     (admm_genlasso_pos(); exact zeros in Qhat)

weight_eps <- 1e-6                # floor added to |weights| before the power -rho_adapt


## sample used in the fit ----------------------------------------------------

Bstima <- B                       # number of replicates to fit (<= B)

n.obs.stima.grid <- c(1000, 5000, 10000)  # number of observations used in the fit;
                                          # the fit (and plots) are repeated for each value


## algorithm (d) ---------------------------------------------------------------

admm_solver <- "weighted"         # ADMM splitting (same estimator, see cv_cal_ls_admm()):
#   "weighted"  z = R gamma, weights in the threshold (admm_genlasso_w()): converges for any weights
#   "WD"        penalty matrix W %*% R in ADMM::admm.genlasso() / admm_genlasso_pos(): with
#               least-squares weights and rho_adapt >= 1 it did not converge in 1000 iterations
#               in the test run (weights spanning up to 12 orders of magnitude). Files end in "_WD".
maxiter.cal <- 1000               # ADMM iterations
rho_admm    <- "auto"             # ADMM penalty parameter: a number, or "auto" =
                                  # sum(Xtilde^2) / sum(R^2), Xtilde = (Z' x I_d) R, on each
                                  # training set / sample. It only affects the speed of the
                                  # ADMM, not the estimate.
abstol.cal  <- 1e-6               # ADMM tolerances, used in CV fits and final fits
reltol.cal  <- 1e-6


## cross-validation (d) ------------------------------------------------------
# leave-k-out future splits, see leave_k_out_future_splits()

cv_min_train <- NULL              # width of the first training block (time points)
cv_k         <- NULL              # size of each test block (time points)
cv_window    <- "expanding"       # or "sliding"
# NULL = same proportions for every n.obs.stima (5 folds), set in GVAR_fit.R:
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
save_full_fits   <- FALSE         # TRUE: keep the ADMM residual histories r_norm, s_norm
                                  # of every CV and final fit (d)


# PLOTS ----------------------------------------------------------------------
# GVAR_plots.R reads the results of the settings above (same Bstima, n.obs.stima and CAL
# settings); estimators without a results file are skipped

plot_estimators <- c("LS", "CLS", "lasso", "CALcv")   # which estimators to summarise and compare


## command line overrides ----------------------------------------------------

apply_cli(cli_fit_settings)


## run -----------------------------------------------------------------------

t0 <- Sys.time()
cat(sprintf("\n FIT STARTED:  %s\n", format(t0, "%Y-%m-%d %H:%M:%S")))

for (ns in n.obs.stima.grid) {
  cat(paste0("\n ================ n.obs.stima = ", ns, "  ================\n"))

  n.obs.stima <- ns

  if (run_fit) {
    
    cat("\n FIT STARTED. \n")
    source(file.path(scripts_path, "GVAR_fit.R"))
    cat("\n FIT FINISHED. \n")
  }

  if (run_plot) {
    cat("\n PLOTS STARTED. \n")
    source(file.path(scripts_path, "GVAR_plots.R"))
    cat("\n PLOTS FINISHED. \n")
  }
}

if (run_fit && parallel) future::plan(future::sequential)    # release the workers

t1 <- Sys.time()
cat(sprintf("\n Finished: %s (%.2f minutes)\n", format(t1, "%Y-%m-%d %H:%M:%S"),
            as.numeric(difftime(t1, t0, units = "mins"))))
