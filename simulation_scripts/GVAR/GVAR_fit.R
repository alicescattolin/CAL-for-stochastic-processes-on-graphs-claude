# fit of GVAR model --- Monte Carlo replicates
#
# Model (see GVAR_sim.R):  Y_t = Q Y_{t-1} + u_t,  kappa = vec(Q) = R gamma
#
# Four estimators, each switched on with `run_fit_<estimator> = TRUE/FALSE` (set in GVAR_main.R):
#
#   "LS"     (a) unconstrained least squares, d^2 free entries           MTS::VAR()
#   "CLS"    (b) constrained least squares, kappa = R gamma              VAR_linfit2()
#   "lasso"  (c) unconstrained lasso on the d^2 entries, lambda chosen
#                by blocked K-fold CV, glmnet's own lambda path            glmnet::cv.glmnet()
#   "CALcv"  (d) constrained adaptive lasso, (lambda, rho_adapt) chosen
#                by leave-k-out future CV, then refit on the full sample   cv_VAR_CAL_LS() + fit_VAR_CAL_LS()
#
# For (d), `adapt_weights` sets the penalty weights:
#   "ls"      constrained LS fit on the same sample (on each CV training block)  -> CAL
#   "gamma0"  true parameter R gamma0                                           -> oracle CAL
#   "none"    no weights: rho_adapt_grid is set to 0                            -> plain constrained lasso
# and `sign_constraint` ("none" or "nonneg") whether kappa = R gamma >= 0 is imposed.
#
# Output: one file <out_path>/<fit_tag>.rds per estimator, see `fit_res` in run_estimator().
# Every file holds kappahat (d^2 x Bstima), gammahat (q x Bstima, constrained estimators only),
# the elapsed time of every replicate and, for (c) and (d), the selected hyperparameters.
#
# Elapsed time: run_mc_fits() times every replicate (`times`, sec), i.e. one full fit
# (for (c) and (d): CV + final fit). (d) also stores the CV and the final fit separately
# (`elapsed_cv`, `elapsed_fit`). With parallel = TRUE these are the times of each replicate on its
# worker; `meta$elapsed_total` is the wall-clock time of the whole estimator.

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# packages ----------------------------------------------------------------
library(here)
library(future)
library(future.apply)
library(progressr)

source(here::here("functions/CAL_LS_functions.R"))              # cv_cal_ls_admm(), admm_genlasso_pos()
source(here::here("functions/GVAR_functions.R"))                # cv_VAR_CAL_LS(), fit_VAR_CAL_LS()
source(here::here("functions/GrOU_functions_reorganized.R"))    # run_mc_fits(), leave_k_out_future_splits()


# setting -----------------------------------------------------------------

if (!exists("nT"))   nT <- 100
if (!exists("d"))    d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- "s88"
if (!exists("out_path"))
  out_path <- here::here("results", "GVAR",
                         paste0("nodes", d, "_", graph_tag),
                         paste0("nT", nT))

## load setting info (saved by GVAR_main.R): nT, d, W, graph_tag, theta0, Q, R, gamma0, q, sigmaeps
load(file.path(out_path, "setting_info.RData"))

## load simulated paths (GVAR_sim.R): list of B matrices [ nT x d ] (time in rows)
if (!exists("B"))  B <- 2

ysim <- readRDS(file.path(out_path, paste0("rep", B, "_ysim.rds")))$y_sim


## sample used in the fit
if (!exists("n.obs.stima")) n.obs.stima <- nT
if (n.obs.stima > nrow(ysim[[1]]))
  stop("n.obs.stima = ", n.obs.stima, " is larger than the number of simulated observations (",
       nrow(ysim[[1]]), ").")

if (!exists("Bstima")) Bstima <- B
if (Bstima > length(ysim))
  stop("Bstima = ", Bstima, " is larger than the number of simulated replicates (",
       length(ysim), ").")

## estimators
if (!exists("run_fit_ls"))      run_fit_ls      <- TRUE
if (!exists("run_fit_cls"))     run_fit_cls     <- TRUE
if (!exists("run_fit_lasso"))   run_fit_lasso   <- TRUE
if (!exists("run_fit_classo"))  run_fit_classo  <- TRUE

## lasso (c)
if (!exists("lambda_grid_lasso")) lambda_grid_lasso <- NULL   # NULL: glmnet's own path
if (!exists("lasso_nfolds"))      lasso_nfolds      <- 10

## constrained adaptive lasso (d)
if (!exists("log10_lambda_grid")) log10_lambda_grid <- seq(-1, 4, length.out = 11)
if (!exists("rho_adapt_grid"))    rho_adapt_grid    <- c(0.5, 1, 2)
if (!exists("adapt_weights"))     adapt_weights     <- "ls"       # "ls", "gamma0", "none"
if (!exists("sign_constraint"))   sign_constraint   <- "none"     # "none", "nonneg"
if (!exists("weight_eps"))        weight_eps        <- 1e-6

adapt_weights   <- match.arg(adapt_weights,   c("ls", "gamma0", "none"))
sign_constraint <- match.arg(sign_constraint, c("none", "nonneg"))

## algorithm (d)
if (!exists("maxiter.cal")) maxiter.cal <- 1000
if (!exists("rho_admm"))    rho_admm    <- "auto"   # number, or "auto" (see cv_cal_ls_admm())
if (!exists("admm_solver")) admm_solver <- "weighted"   # "weighted" or "WD" (see cv_cal_ls_admm())
admm_solver <- match.arg(admm_solver, c("weighted", "WD"))
if (!exists("abstol.cal"))  abstol.cal  <- 1e-6
if (!exists("reltol.cal"))  reltol.cal  <- 1e-6

## cross-validation (d)
if (!exists("cv_min_train")) cv_min_train <- NULL
if (!exists("cv_k"))         cv_k         <- NULL
if (!exists("cv_window"))    cv_window    <- "expanding"

## computation
if (!exists("parallel"))         parallel         <- TRUE
if (!exists("n_workers"))        n_workers        <- 10
if (!exists("restart_fit"))      restart_fit      <- FALSE
if (!exists("save_full_fits"))   save_full_fits   <- FALSE


# preparation -------------------------------------------------------------

## grid of (lambda, rho_adapt) used by (d)
# (named *.fit so that the grids set in GVAR_main.R are never modified)
log10_lambda_grid.fit <- sort(unique(log10_lambda_grid))
rho_adapt_grid.fit    <- sort(unique(rho_adapt_grid))
if (adapt_weights == "none") {
  if (any(rho_adapt_grid.fit != 0))
    cat("\n adapt_weights = 'none': plain constrained lasso, rho_adapt_grid is set to 0. \n")
  rho_adapt_grid.fit <- 0
}
G <- length(log10_lambda_grid.fit) * length(rho_adapt_grid.fit)

## what is passed to cv_VAR_CAL_LS() / fit_VAR_CAL_LS() as `weights`
weights_arg <- switch(adapt_weights,
                      ls     = NULL,                       # constrained LS, computed from the data
                      gamma0 = as.numeric(R %*% gamma0),   # true parameter (oracle)
                      none   = NULL)                       # irrelevant: rho_adapt = 0

## cross-validation folds of (d), in time points:
# same proportions for every sample size, so that the results are comparable across
# n.obs.stima: first training block = half of the sample, test block = one tenth (5 folds)
cv_defaults <- c(floor(n.obs.stima / 2), floor(n.obs.stima / 10))
min_train <- if (is.null(cv_min_train)) cv_defaults[1] else cv_min_train
k_step    <- if (is.null(cv_k))         cv_defaults[2] else cv_k

## replicate i as used by the fits
Y_rep <- function(i) ysim[[i]][1:n.obs.stima, , drop = FALSE]    # [ n.obs.stima x d ], time in rows

## helpers
failed_fit <- function(e)
  # placeholder with the same fields as a fit, so that one failure does not stop the MC run
  list(gamma = rep(NA_real_, q), kappa = rep(NA_real_, d^2), niter = NA_real_,
       error = conditionMessage(e))

slim_fit <- function(fit) {
  # drop the per-iteration ADMM residuals of a fit_VAR_CAL_LS() / cv_VAR_CAL_LS() result
  if (!save_full_fits) fit[c("r_norm", "s_norm")] <- NULL
  fit
}

# progress: a bar in an interactive session; in a batch job one line per finished
# replicate, so that the log shows how far the run is (as in cGrOU_fit.R)
progress_handler <- if (interactive()) {
  progressr::handler_txtprogressbar()
} else {
  progressr::make_progression_handler("log", reporter = list(
    update = function(config, state, progression, ...) {
      msg <- paste(state$message, collapse = "")
      if (nzchar(msg))
        message(sprintf("[%s] %s  (%d/%d)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                        msg, state$step, config$max_steps))
    }), intrusiveness = 1, target = "void", enable = TRUE)
}

# workers are started once and reused by later calls of this script;
# GVAR_main.R releases them at the end with plan(sequential)
if (parallel && !inherits(plan(), "multisession"))
  plan(multisession, workers = min(n_workers, Bstima))

run_estimator <- function(estimator, fit_fun, extract_fun, signature = list(), meta_extra = list()) {
  # runs fit_fun over the Bstima replicates (in parallel if requested, with checkpointing as in
  # cGrOU_fit.R: an interrupted run is resumed if restart_fit = FALSE) and saves <fit_tag>.rds
  est_t0  <- Sys.time()
  fit_tag <- gvar_fit_tag(estimator, Bstima, n.obs.stima,
                          adapt_weights, log10_lambda_grid.fit, rho_adapt_grid.fit, sign_constraint,
                          admm_solver)

  checkpoint_file  <- file.path(out_path, paste0(fit_tag, "_checkpoint.rds"))
  checkpoint_parts <- paste0(sub("\\.rds$", "", checkpoint_file), "_parts")
  resumed <- !restart_fit &&
    (file.exists(checkpoint_file) ||
       length(list.files(checkpoint_parts, pattern = "^rep_[0-9]+\\.rds$")) > 0)

  # settings stored with the checkpoint: resumed only if they are unchanged
  signature <- c(list(estimator = estimator, n.obs.stima = n.obs.stima,
                      save_full_fits = save_full_fits), signature)

  res <- progressr::with_progress(
    run_mc_fits(fit_fun, extract_fun,
                B = Bstima,
                parallel = parallel,
                checkpoint_file = checkpoint_file,
                verbose = TRUE,
                restart = restart_fit,
                signature = signature),
    handlers = progress_handler, enable = TRUE)

  n_failed <- sum(is.na(res$params$kappa[1, ]))
  if (n_failed > 0)
    warning(estimator, ": ", n_failed, " fit(s) failed and were stored as NA -- see the `error` field in fit_res$fits.")

  meta <- c(list(
    estimator      = estimator,
    fit_tag        = fit_tag,
    d              = d,
    nT             = nT,
    n.obs.stima    = n.obs.stima,
    Bstima         = Bstima,
    parallel       = parallel,                      # replicates fitted in parallel
    n_workers      = if (parallel) as.integer(future::nbrOfWorkers()) else 1L,
    resumed        = resumed,                       # TRUE: continued from a checkpoint
    elapsed_total  = as.numeric(difftime(Sys.time(), est_t0, units = "secs")),
                                                    # wall-clock time of this estimator (sec);
                                                    # if resumed, of this last call only
    date           = Sys.time(),
    session        = sessionInfo()),                # captures package versions
    meta_extra)

  params <- res$params
  fit_res <- list(
    fits     = res$fits,                    # list of length Bstima -- fit object of each replicate
    kappahat = params$kappa,                # d^2 x Bstima -- estimate of vec(Q)
    gammahat = params$gamma,                # q   x Bstima -- constrained estimators only (else NULL)
    time_avg = res$time_summary[["mean"]],  # per-replicate average elapsed time (sec)
    times    = res$time,                    # per-replicate elapsed time (sec)
    meta     = meta)
  # estimator-specific quantities, one value per replicate (selected hyperparameters, niter, ...)
  for (nm in setdiff(names(params), c("kappa", "gamma")))
    fit_res[[nm]] <- as.vector(params[[nm]])
  fit_res <- Filter(Negate(is.null), fit_res)     # no gammahat for the unconstrained estimators

  saveRDS(fit_res, file.path(out_path, paste0(fit_tag, ".rds")))
  unlink(checkpoint_file)     # the run is complete: the checkpoint is not needed any more

  cat(sprintf("\n %s: %d replicate(s), %.2f sec per replicate on average, %.2f sec in total\n Fit saved in: %s\n",
              estimator, Bstima, fit_res$time_avg, meta$elapsed_total,
              file.path(out_path, paste0(fit_tag, ".rds"))))
  invisible(fit_res)
}


# FIT ---------------------------------------------------------------------
# each block defines
#   fit_fun(i)      : fit of replicate i
#   extract_fun(fit): quantities that run_mc_fits() stacks across replicates
# and calls run_estimator().
#
# Elapsed time per replicate (test runs of 2026-12-02, 20 nodes, s88 network, one CPU per replicate,
# cloud test machine; CALcv with 11 lambda x 3 rho_adapt, 5 folds, admm_solver = "weighted"):
#
#   n.obs.stima     LS       CLS      lasso     CALcv (CV + final fit)
#   1000            0.6 s    1.9 s     7 s       23 s  (CV 18 s, final fit 5 s)
#   5000            0.6 s    6.4 s    57 s       98 s
#
# CALcv with admm_solver = "WD" (9 lambda x 3 rho_adapt) took 458 s at n.obs.stima = 1000, most
# ADMM fits stopping at maxiter.cal. Memory: Xcov is dense, d (n.obs.stima - 1) x d^2 doubles
# (320 MB at n.obs.stima = 5000, 640 MB at 10000, plus copies inside the CV) -- per worker.

## (a) LS ------------------------------------------------------------------
# unconstrained least squares, VAR(1) without intercept (the paths are demeaned in GVAR_sim.R)

if (run_fit_ls) {
  cat("\n Begin to fit the unconstrained LS estimator \n")

  fit_fun <- function(i)
    tryCatch({
      f <- MTS::VAR(Y_rep(i), p = 1, output = FALSE, include.mean = FALSE)
      list(Q = f$Phi, kappa = as.numeric(f$Phi), Sigma = f$Sigma)
    }, error = failed_fit)

  extract_fun <- function(fit) list(kappa = as.numeric(fit$kappa))

  fit_res_ls <- run_estimator("LS", fit_fun, extract_fun)
}


## (b) CLS -----------------------------------------------------------------
# constrained least squares, kappa = R gamma (GLS with Sigma_u = I_d, i.e. OLS)

if (run_fit_cls) {
  cat("\n Begin to fit the constrained LS estimator \n")

  fit_fun <- function(i)
    tryCatch({
      f <- VAR_linfit2(Y_rep(i), R, p = 1, Sigma_u_inv = diag(d), output = FALSE, version = 2)
      list(gamma = as.numeric(f$gamma), kappa = as.numeric(f$beta))
    }, error = failed_fit)

  extract_fun <- function(fit) list(gamma = as.numeric(fit$gamma), kappa = as.numeric(fit$kappa))

  fit_res_cls <- run_estimator("CLS", fit_fun, extract_fun)
}


## (c) lasso ---------------------------------------------------------------
# unconstrained lasso on the d^2 entries of Q (glmnet: 1/(2N) RSS + lambda ||kappa||_1, no
# intercept, glmnet's default standardisation of the regressors). lambda is chosen by blocked
# K-fold CV: the d equations of one time point are kept together and the folds are contiguous
# blocks of time. Final fit: the full-sample glmnet path at lambda.min (no extra refit).

if (run_fit_lasso) {
  cat(sprintf("\n Begin to fit the unconstrained lasso - blocked %d-fold CV over %s \n",
              lasso_nfolds,
              if (is.null(lambda_grid_lasso)) "glmnet's lambda path"
              else paste(length(lambda_grid_lasso), "lambda values")))

  fit_fun <- function(i)
    tryCatch({
      Yt    <- t(Y_rep(i))                                   # [ d x n ]
      n     <- ncol(Yt)
      ybold <- c(Yt[, -1])
      Xcov  <- fastmatrix::kronecker.prod(t(Yt[, 1:(n - 1), drop = FALSE]), diag(d))
      foldid <- rep(ceiling(seq_len(n - 1) * lasso_nfolds / (n - 1)), each = d)   # time blocks
      cvfit <- glmnet::cv.glmnet(Xcov, ybold, alpha = 1, lambda = lambda_grid_lasso,
                                 intercept = FALSE, foldid = foldid)
      kappa <- as.numeric(as.matrix(coef(cvfit, s = "lambda.min")))[-1]   # drop the (zero) intercept
      list(kappa = kappa, lambda = cvfit$lambda, cvm = cvfit$cvm, cvsd = cvfit$cvsd,
           best_lambda = cvfit$lambda.min, lambda_1se = cvfit$lambda.1se)
    }, error = function(e) c(failed_fit(e), list(best_lambda = NA_real_, lambda_1se = NA_real_)))

  extract_fun <- function(fit) list(kappa = as.numeric(fit$kappa),
                                    best_lambda = fit$best_lambda,
                                    lambda_1se  = fit$lambda_1se)

  lasso_settings <- list(lambda_grid_lasso = lambda_grid_lasso, lasso_nfolds = lasso_nfolds)
  fit_res_lasso <- run_estimator("lasso", fit_fun, extract_fun,
                                 signature = lasso_settings, meta_extra = lasso_settings)
}


## (d) CAL, cv over (lambda, rho_adapt) --------------------------------------
# Constrained adaptive lasso, hyperparameters selected by leave-k-out future CV
# (cv_VAR_CAL_LS()), then refit on the whole replicate at the selected pair (fit_VAR_CAL_LS()).
# If G = 1 there is nothing to select: the CV is skipped.

if (run_fit_classo) {

  if (G > 1)
    cat(sprintf("\n Begin to fit the constrained adaptive lasso - CV over %d lambda x %d rho_adapt (min_train = %d, k = %d, %s), weights: %s, sign constraint: %s, ADMM: %s, rho_admm: %s \n",
                length(log10_lambda_grid.fit), length(rho_adapt_grid.fit), min_train, k_step, cv_window,
                adapt_weights, sign_constraint, admm_solver, as.character(rho_admm)))
  else
    cat(sprintf("\n Begin to fit the constrained adaptive lasso - one (lambda, rho_adapt) only: CV skipped, weights: %s, sign constraint: %s \n",
                adapt_weights, sign_constraint))

  fit_fun <- function(i) {
    Yt <- t(Y_rep(i))                                       # [ d x n ], as cv_VAR_CAL_LS() wants

    tryCatch({
      t_cv <- Sys.time()
      if (G > 1) {
        cv_res <- cv_VAR_CAL_LS(Yt, R, log10_lambda_grid.fit, rho_adapt_grid.fit,
                                weights = weights_arg, weight_eps = weight_eps,
                                rho_admm = rho_admm,
                                min_train = min_train, k = k_step, window = cv_window,
                                sign_constraint = sign_constraint, solver = admm_solver,
                                abstol = abstol.cal, reltol = reltol.cal, maxiter = maxiter.cal)
      } else {
        cv_res <- list(best_lambda = 10^log10_lambda_grid.fit[1],
                       best_rho_adapt = rho_adapt_grid.fit[1], cv_skipped = TRUE)
      }
      elapsed_cv <- as.numeric(difftime(Sys.time(), t_cv, units = "secs"))

      # refit on the WHOLE replicate's data at the selected (lambda, rho_adapt);
      # best_lambda is already on the natural scale
      final_fit <- fit_VAR_CAL_LS(Yt, R, lambda = cv_res$best_lambda, rho_adapt = cv_res$best_rho_adapt,
                                  weights = weights_arg, weight_eps = weight_eps,
                                  rho_admm = rho_admm, sign_constraint = sign_constraint,
                                  solver = admm_solver,
                                  abstol = abstol.cal, reltol = reltol.cal, maxiter = maxiter.cal)

      list(cv = slim_fit(cv_res), fit = slim_fit(final_fit), rho_admm = final_fit$rho_admm,
           elapsed_cv = elapsed_cv, elapsed_fit = final_fit$elapsed)
    },
    error = function(e)
      list(cv = list(best_lambda = NA_real_, best_rho_adapt = NA_real_), fit = failed_fit(e),
           rho_admm = NA_real_, elapsed_cv = NA_real_, elapsed_fit = NA_real_))
  }

  extract_fun <- function(fit_obj) {
    list(best_lambda    = fit_obj$cv$best_lambda,
         best_rho_adapt = fit_obj$cv$best_rho_adapt,
         gamma          = as.numeric(fit_obj$fit$gamma),
         kappa          = as.numeric(fit_obj$fit$kappa),
         niter          = as.numeric(fit_obj$fit$niter),
         converged      = if (is.null(fit_obj$fit$converged)) NA else fit_obj$fit$converged,
         rho_admm       = fit_obj$rho_admm,         # ADMM penalty of the final fit
         elapsed_cv     = fit_obj$elapsed_cv,
         elapsed_fit    = fit_obj$elapsed_fit)
  }

  cal_settings <- list(log10_lambda_grid = log10_lambda_grid.fit, rho_adapt_grid = rho_adapt_grid.fit,
                       adapt_weights = adapt_weights, sign_constraint = sign_constraint,
                       weight_eps = weight_eps, rho_admm = rho_admm, admm_solver = admm_solver,
                       maxiter.cal = maxiter.cal,
                       abstol.cal = abstol.cal, reltol.cal = reltol.cal,
                       cv_min_train = min_train, cv_k_step = k_step, cv_window = cv_window)

  fit_res_cal <- run_estimator("CALcv", fit_fun, extract_fun,
                               signature = cal_settings, meta_extra = cal_settings)

  n_noconv <- sum(!fit_res_cal$converged, na.rm = TRUE)
  if (n_noconv > 0)
    warning("CALcv: the final ADMM fit reached maxiter.cal = ", maxiter.cal, " without converging in ",
            n_noconv, " replicate(s); consider a larger maxiter.cal or another rho_admm.")
  edge <- fit_res_cal$best_lambda %in% range(10^log10_lambda_grid.fit)
  if (G > 1 && any(edge, na.rm = TRUE))
    warning("CALcv: the selected lambda is at an end of log10_lambda_grid in ", sum(edge, na.rm = TRUE),
            " replicate(s); consider widening the grid.")
}


script_elapsed <- difftime(Sys.time(), script_t0, units = "mins")
cat(sprintf("\n=== GVAR_fit finished: %.2f minutes ===\n",
            as.numeric(script_elapsed)))
