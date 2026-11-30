# fit of constrained GrOU --- Monte Carlo replicates
#
# Four estimators, chosen with `fit_method` (set in cGrOU_main.R):
#
#   "mef"       (a) unpenalised constrained MEF estimator       mef_gauss_newton()
#   "cal_grid"  (b) penalised estimator on the full sample for every
#                   (lambda, rho_adapt) of the grid             cal_mef_admm()
#   "cal_cv"    (c) penalised estimator, (lambda, rho_adapt) chosen by
#                   cross-validation, then refit on the full sample
#                                                               cv_cal_mef() + cal_mef_admm()
#   "cal_bic"   (d) penalised estimator, (lambda, rho_adapt) chosen by BIC
#                   on the full sample                          bic_cal_mef()
#
# For (b), (c) and (d), `adapt_weights` sets the penalty weights:
#   "mef"     first-stage unpenalised fit   (constrained adaptive lasso, CAL)
#   "gamma0"  true parameter                (oracle CAL)
#   "none"    no weights, fit_adapt = FALSE (plain constrained lasso)
#
# Output: <out_path>/<fit_tag>.rds, see the list `fit_res` at the end.

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# packages ----------------------------------------------------------------
library(here)
library(future)
library(future.apply)

source(here::here("functions/GrOU_functions_reorganized.R"))


# setting -----------------------------------------------------------------

if (!exists("Tsec")) Tsec <- 100
if (!exists("d"))    d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- "s70" # which network with d nodes (its sparsity), see cGrOU_main.R
if (!exists("out_path"))
  out_path <- here::here("results", "GrOU",
                         paste0("nodes", d, "_", graph_tag),
                         paste0("Tsec", Tsec))

## load setting info: Tsec, delta, nT, W, d, theta0, Q, R, gamma0, q, sigmaeps
load(file.path(out_path, "setting_info.RData"))

## load sample
if (!exists("sampling_freq_on_sim")) sampling_freq_on_sim <- 1/1000
D_tag <- paste0("D", round(1 / sampling_freq_on_sim))

sampling_info    <- readRDS(file.path(out_path, paste0(D_tag, "_sampling_info.rds")))
sampled_interval <- sampling_info$sampled_interval
n.obs            <- sampling_info$n.obs
if (!exists("B")) B <- sampling_info$B

y_sampled <- readRDS(file.path(out_path, paste0(D_tag, "_rep", B, "_ysampled.rds")))

## sample used in the fit
if (!exists("n.obs.stima")) n.obs.stima <- n.obs
if (n.obs.stima > ncol(y_sampled[[1]]))
  stop("n.obs.stima = ", n.obs.stima, " is larger than the number of sampled observations (",
       ncol(y_sampled[[1]]), ").")

if (!exists("Bstima")) Bstima <- B
if (Bstima > length(y_sampled))
  stop("Bstima = ", Bstima, " is larger than the number of simulated replicates (",
       length(y_sampled), ").")

## estimator
if (!exists("fit_method"))     fit_method     <- "cal_cv"   # "mef", "cal_grid", "cal_cv", "cal_bic"
if (!exists("adapt_weights"))  adapt_weights  <- "mef"      # "mef", "gamma0", "none"
if (!exists("lambda_grid"))    lambda_grid    <- 10^(seq(-1, 1, length.out = 5))
if (!exists("rho_adapt_grid")) rho_adapt_grid <- c(0.5, 1, 2)

fit_method    <- match.arg(fit_method,    c("mef", "cal_grid", "cal_cv", "cal_bic"))
adapt_weights <- match.arg(adapt_weights, c("mef", "gamma0", "none"))

## algorithm
if (!exists("maxiter.mef")) maxiter.mef <- 100
if (!exists("step_control")) step_control <- FALSE   # step control (Armijo + Levenberg-Marquardt) on 0.5 ||G_n||^2
if (!exists("curvature"))    curvature    <- "exact" # "exact" Jacobian of G_n or its approximation "H" (see cal_mef_admm())
if (!exists("maxiter.cal")) maxiter.cal <- 1000
if (!exists("rho_admm"))    rho_admm    <- 1      # number, or "auto"
if (!exists("scale_by_n"))  scale_by_n  <- FALSE  # TRUE: lambda on the scale of the averaged estimating function
if (!exists("abstol.cal"))  abstol.cal  <- 1e-6
if (!exists("reltol.cal"))  reltol.cal  <- 1e-6

## cross-validation
if (!exists("cv_min_train")) cv_min_train <- NULL
if (!exists("cv_k"))         cv_k         <- NULL
if (!exists("cv_window"))    cv_window    <- "expanding"

## computation
if (!exists("parallel"))         parallel         <- TRUE
if (!exists("n_workers"))        n_workers        <- 10
if (!exists("restart_fit"))      restart_fit      <- FALSE
if (!exists("save_full_fits"))   save_full_fits   <- FALSE


# preparation -------------------------------------------------------------

## quantities that do not depend on the replicate
RtR      <- crossprod(R)
R_sparse <- if (mean(R != 0) < 0.1) Matrix::Matrix(R, sparse = TRUE) else NULL

## grid of (lambda, rho_adapt) used by this fit
# (named *.fit so that the grids set in cGrOU_main.R are never modified)
lambda_grid.fit    <- sort(unique(lambda_grid))
rho_adapt_grid.fit <- sort(unique(rho_adapt_grid))

if (fit_method != "mef" && adapt_weights == "none" && length(rho_adapt_grid.fit) > 1) {
  cat("\n adapt_weights = 'none': rho_adapt has no effect, rho_adapt_grid is ignored. \n")
  rho_adapt_grid.fit <- 1
}

grid <- expand.grid(lambda = lambda_grid.fit, rho_adapt = rho_adapt_grid.fit,
                    KEEP.OUT.ATTRS = FALSE)
G <- nrow(grid)

## what is passed to cal_mef_admm() / cv_cal_mef() as `fit_adapt`
fit_adapt_arg <- switch(adapt_weights,
                        mef    = TRUE,                # first-stage fit computed from the data
                        gamma0 = as.numeric(gamma0),  # true parameter (oracle)
                        none   = FALSE)               # plain lasso

## cross-validation folds
if (fit_method == "cal_cv") {
  # same proportions for every sample size, so that the results are comparable across
  # n.obs.stima: first training block = half of the sample, test block = one tenth (5 folds)
  cv_defaults <- c(floor(n.obs.stima / 2), floor(n.obs.stima / 10))
  min_train <- if (is.null(cv_min_train)) cv_defaults[1] else cv_min_train
  k_step    <- if (is.null(cv_k))         cv_defaults[2] else cv_k
}

## name of this fit (also used by cGrOU_plot.R)
fit_tag <- grou_fit_tag(fit_method, adapt_weights, lambda_grid.fit, rho_adapt_grid.fit,
                        sampling_freq = sampling_freq_on_sim, B = Bstima, n.obs = n.obs.stima,
                        scale_by_n = (fit_method != "mef") && scale_by_n,
                        step_control = step_control, curvature = curvature)

if (fit_method != "mef")
  cat(sprintf("\n criterion: %s; lambda is on its %s scale%s; initial rho_admm: %s \n",
              paste0("squared norm of the estimating function (curvature ", curvature,
                     if (step_control) ", step control" else "", ")"),
              if (scale_by_n) "AVERAGED" else "summed",
              if (scale_by_n) sprintf(" (multiplied by %.4g inside the fit)",
                                      (n.obs.stima - 1)^2) else "",
              as.character(rho_admm)))

## helpers
slim_fit <- function(fit) {
  # drop the large per-iteration objects of a cal_mef_admm() fit
  if (!save_full_fits)
    fit[c("gamma.hist", "resids", "J", "lhs_eig_val", "Jk_eig_val")] <- NULL
  fit
}

failed_fit <- function(e)
  # placeholder with the same fields as a fit, so that one failure does not stop the MC run
  list(gamma = rep(NA_real_, q), z = rep(NA_real_, d^2), niter = NA_integer_,
       error = conditionMessage(e))


# fit ---------------------------------------------------------------------
# each block defines
#   fit_fun(i)      : fit of replicate i
#   extract_fun(fit): quantities that run_mc_fits() stacks across replicates

## (a) cMEF ----------------------------------------------------------------
# Constrained Martingale Estimating Functions, unpenalised

# 1 sim -- 3 nodes -- D50 -- 4000  obs -- 13 sec
# 1 sim -- 3 nodes -- D50 -- 10000 obs -- 15 sec

# 1 sim -- 5 nodes -- D10   -- 10000 obs -- 55min
# 1 sim -- 5 nodes -- D100  -- 300   obs -- 130 sec
# 1 sim -- 5 nodes -- D100  -- 1000  obs -- 450 sec
# 1 sim -- 5 nodes -- D1000 -- 100   obs -- 55sec

# 1 sim -- 10 nodes -- D1000 -- 1000 obs -- 30 sec

# 1 sim -- 20 nodes -- D100  -- 1000 obs -- 60 sec

if (fit_method == "mef") {

  cat(sprintf("\n Begin to fit the unpenalised cMEF estimator%s \n",
              paste0(" - Gauss-Newton on 0.5 ||G_n||^2, curvature ", curvature,
                     if (step_control) ", with step control" else "")))

  fit_fun <- function(i) {
    Y_i <- y_sampled[[i]][, 1:n.obs.stima, drop = FALSE]

    tryCatch(
      mef_gauss_newton(Y_i, R, RtR = RtR, R_sparse = R_sparse,
                       Delta = sampled_interval, maxiter = maxiter.mef,
                       step_control = step_control, curvature = curvature),
      error = failed_fit)
  }

  extract_fun <- function(fit) {
    gamma <- as.numeric(fit$gamma)
    list(gamma = gamma,
         kappa = as.numeric(R %*% gamma),
         niter = fit$niter)
  }
}


## (b) CAL on a grid, full sample -------------------------------------------
# Constrained (Adaptive) LASSO for every (lambda, rho_adapt) of the grid.
# G = 1 is the fixed (lambda, rho_adapt) fit.

if (fit_method == "cal_grid") {

  cat(sprintf("\n Begin to fit the penalised estimator on the full sample - %d (lambda, rho_adapt) value%s, weights: %s \n",
              G, if (G > 1) "s" else "", adapt_weights))

  fit_fun <- function(i) {
    Y_i <- y_sampled[[i]][, 1:n.obs.stima, drop = FALSE]

    # the first-stage fit does not depend on (lambda, rho_adapt):
    # compute it once per replicate and reuse it over the whole grid
    fit_adapt_i <- fit_adapt_arg
    gamma_first_stage <- NULL
    if (isTRUE(fit_adapt_i)) {
      gamma_first_stage <- tryCatch(
        as.numeric(mef_gauss_newton(Y_i, R, RtR = RtR, R_sparse = R_sparse,
                                    Delta = sampled_interval, maxiter = maxiter.mef,
                                    step_control = step_control, curvature = curvature)$gamma),
        error = function(e) e)
      if (inherits(gamma_first_stage, "error"))
        return(list(fits = rep(list(failed_fit(gamma_first_stage)), G), gamma_first_stage = NULL))
      fit_adapt_i <- gamma_first_stage
    }

    fits <- lapply(seq_len(G), function(g) {
      tryCatch(
        slim_fit(cal_mef_admm(Y_i, R, RtR = RtR, R_sparse = R_sparse, Delta = sampled_interval,
                              lambda = grid$lambda[g],
                              fit_adapt = fit_adapt_i, rho_adapt = grid$rho_adapt[g],
                              rho = rho_admm,
                              damping = 0, maxiter = maxiter.cal,
                              abstol = abstol.cal, reltol = reltol.cal, scale_by_n = scale_by_n,
                              step_control = step_control, curvature = curvature)),
        error = failed_fit)
    })

    list(fits = fits, gamma_first_stage = gamma_first_stage)
  }

  extract_fun <- function(fit_obj) {
    list(gamma = unlist(lapply(fit_obj$fits, function(f) as.numeric(f$gamma))),   # q * G
         z     = unlist(lapply(fit_obj$fits, function(f) as.numeric(f$z))),       # d^2 * G
         niter = vapply(fit_obj$fits, function(f) as.numeric(f$niter), numeric(1)) # G
    )
  }
}


## (c) CAL, cv over (lambda, rho_adapt) --------------------------------------
# Constrained (Adaptive) LASSO, hyperparameters selected by leave-k-out future CV.
# A grid of length 1 is simply held fixed; if G = 1 there is nothing to select.

if (fit_method == "cal_cv") {

  if (G > 1)
    cat(sprintf("\n Begin to fit the penalised estimator - cross validation over %d lambda x %d rho_adapt (min_train = %d, k = %d, %s), weights: %s \n",
                length(lambda_grid.fit), length(rho_adapt_grid.fit), min_train, k_step, cv_window, adapt_weights))
  else
    cat(sprintf("\n Begin to fit the penalised estimator - one (lambda, rho_adapt) only: cross validation skipped, weights: %s \n",
                adapt_weights))

  fit_fun <- function(i) {
    Y_i <- y_sampled[[i]][, 1:n.obs.stima, drop = FALSE]

    tryCatch({
      if (G > 1) {
        cv_res <- cv_cal_mef(Y_i, R, lambda_grid.fit, rho_adapt_grid.fit,
                             Delta = sampled_interval, fit_adapt = fit_adapt_arg,
                             rho = rho_admm,
                             min_train = min_train, k = k_step, window = cv_window,
                             damping = 0, maxiter = maxiter.cal,
                             abstol = abstol.cal, reltol = reltol.cal, scale_by_n = scale_by_n,
                              step_control = step_control, curvature = curvature,
                             verbose = FALSE)
      } else {
        cv_res <- list(best_lambda = grid$lambda[1], best_rho_adapt = grid$rho_adapt[1],
                       cv_skipped = TRUE)
      }

      # refit on the WHOLE replicate's data at the selected (lambda, rho_adapt)
      final_fit <- cal_mef_admm(Y_i, R, RtR = RtR, R_sparse = R_sparse, Delta = sampled_interval,
                                lambda = cv_res$best_lambda,
                                fit_adapt = fit_adapt_arg, rho_adapt = cv_res$best_rho_adapt,
                                rho = rho_admm,
                                damping = 0, maxiter = maxiter.cal, maxiter.mef = maxiter.mef,
                                abstol = abstol.cal, reltol = reltol.cal, scale_by_n = scale_by_n,
                              step_control = step_control, curvature = curvature)

      list(cv = cv_res, fit = slim_fit(final_fit))
    },
    error = function(e)
      list(cv = list(best_lambda = NA_real_, best_rho_adapt = NA_real_), fit = failed_fit(e)))
  }

  extract_fun <- function(fit_obj) {
    list(best_lambda    = fit_obj$cv$best_lambda,
         best_rho_adapt = fit_obj$cv$best_rho_adapt,
         gamma          = as.numeric(fit_obj$fit$gamma),
         z              = as.numeric(fit_obj$fit$z),
         niter          = as.numeric(fit_obj$fit$niter))
  }
}


## (d) CAL, (lambda, rho_adapt) selected by BIC --------------------------------
# Constrained (Adaptive) LASSO. Every (lambda, rho_adapt) of the grid is fitted once on the
# full sample and the pair with the smallest BIC is kept (see bic_cal_mef() / cgrou_bic()):
#   BIC = N log(RSS / N) + df log(N),   N = d (n.obs.stima - 1),
#   RSS = sum of squared one-step-ahead prediction errors,
#   df  = free parameters left by the zero pattern of the estimate, cal_df().
# No refit: the selected fit is the one that was scored. If G = 1 there is nothing to select.

if (fit_method == "cal_bic") {

  if (G > 1)
    cat(sprintf("\n Begin to fit the penalised estimator - BIC over %d lambda x %d rho_adapt, weights: %s \n",
                length(lambda_grid.fit), length(rho_adapt_grid.fit), adapt_weights))
  else
    cat(sprintf("\n Begin to fit the penalised estimator - one (lambda, rho_adapt) only: BIC selection skipped, weights: %s \n",
                adapt_weights))

  fit_fun <- function(i) {
    Y_i <- y_sampled[[i]][, 1:n.obs.stima, drop = FALSE]

    tryCatch({
      if (G > 1) {
        bic_res <- bic_cal_mef(Y_i, R, lambda_grid.fit, rho_adapt_grid.fit,
                               Delta = sampled_interval, fit_adapt = fit_adapt_arg,
                               rho = rho_admm,
                               damping = 0, maxiter = maxiter.cal, maxiter.mef = maxiter.mef,
                               abstol = abstol.cal, reltol = reltol.cal, scale_by_n = scale_by_n,
                              step_control = step_control, curvature = curvature,
                               verbose = FALSE)
        final_fit <- bic_res$best_fit
        bic_res$best_fit <- NULL          # stored once, as `fit`
      } else {
        final_fit <- cal_mef_admm(Y_i, R, RtR = RtR, R_sparse = R_sparse, Delta = sampled_interval,
                                  lambda = grid$lambda[1],
                                  fit_adapt = fit_adapt_arg, rho_adapt = grid$rho_adapt[1],
                                  rho = rho_admm,
                                  damping = 0, maxiter = maxiter.cal, maxiter.mef = maxiter.mef,
                                  abstol = abstol.cal, reltol = reltol.cal, scale_by_n = scale_by_n,
                              step_control = step_control, curvature = curvature)
        bic_res <- list(best_lambda = grid$lambda[1], best_rho_adapt = grid$rho_adapt[1],
                        selection_skipped = TRUE)
      }

      list(bic = bic_res, fit = slim_fit(final_fit))
    },
    error = function(e)
      list(bic = list(best_lambda = NA_real_, best_rho_adapt = NA_real_), fit = failed_fit(e)))
  }

  extract_fun <- function(fit_obj) {
    list(best_lambda    = fit_obj$bic$best_lambda,
         best_rho_adapt = fit_obj$bic$best_rho_adapt,
         gamma          = as.numeric(fit_obj$fit$gamma),
         z              = as.numeric(fit_obj$fit$z),
         niter          = as.numeric(fit_obj$fit$niter))
  }
}


## run over the replicates ---------------------------------------------------

# progress: a bar in an interactive session; in a batch job one line per finished
# replicate, so that the log shows how far the run is
progress_handler <- if (interactive()) {
  progressr::handler_txtprogressbar()   # or handler_progress() for a nicer bar (needs the `progress` package),
                                        # or handler_rstudio() for RStudio's own progress UI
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
# cGrOU_main.R releases them at the end with plan(sequential)
if (parallel && !inherits(plan(), "multisession"))
  plan(multisession, workers = min(n_workers, Bstima))

# settings stored with the checkpoint: an interrupted run is resumed (restart_fit = FALSE)
# only if they are unchanged
fit_signature <- list(
  fit_method = fit_method, adapt_weights = adapt_weights,
  n.obs.stima = n.obs.stima, sampled_interval = sampled_interval,
  lambda_grid = if (fit_method != "mef") lambda_grid.fit,
  rho_adapt_grid = if (fit_method != "mef") rho_adapt_grid.fit,
  maxiter.mef = maxiter.mef, maxiter.cal = maxiter.cal, rho_admm = rho_admm,
  scale_by_n = if (fit_method != "mef") scale_by_n,
  step_control = step_control, curvature = curvature,
  abstol.cal = abstol.cal, reltol.cal = reltol.cal,
  cv = if (fit_method == "cal_cv") list(min_train, k_step, cv_window),
  save_full_fits = save_full_fits
)

checkpoint_file <- file.path(out_path, paste0(fit_tag, "_checkpoint.rds"))

# does this call continue an interrupted run? Then its elapsed time is not the time of the
# whole fit (see `elapsed_total` in `meta` below)
checkpoint_parts <- paste0(sub("\\.rds$", "", checkpoint_file), "_parts")
resumed <- !restart_fit &&
  (file.exists(checkpoint_file) ||
     length(list.files(checkpoint_parts, pattern = "^rep_[0-9]+\\.rds$")) > 0)

res <- progressr::with_progress(
  run_mc_fits(fit_fun, extract_fun,
              B = Bstima,
              parallel = parallel,
              checkpoint_file = checkpoint_file,
              verbose = TRUE,
              restart = restart_fit,
              signature = fit_signature),
  handlers = progress_handler, enable = TRUE)

n_failed <- sum(is.na(res$params$niter))
if (n_failed > 0)
  warning(n_failed, " fit(s) failed and were stored as NA -- see the `error` field in fit_res$fits.")


# results -----------------------------------------------------------------

meta <- list(
  fit_method     = fit_method,
  adapt_weights  = adapt_weights,
  fit_tag        = fit_tag,
  d              = d,
  n.obs.stima    = n.obs.stima,
  Bstima         = Bstima,
  sampled_interval     = sampled_interval,
  sampling_freq_on_sim = sampling_freq_on_sim,
  maxiter.mef    = maxiter.mef,
  step_control   = step_control, curvature = curvature,
  parallel       = parallel,                      # replicates fitted in parallel
  n_workers      = if (parallel) as.integer(future::nbrOfWorkers()) else 1L,
  resumed        = resumed,                       # TRUE: continued from a checkpoint
  elapsed_total  = as.numeric(difftime(Sys.time(), script_t0, units = "secs")),
                                                  # wall-clock time of this script up to here (sec);
                                                  # if resumed, of this last call only
  date           = Sys.time(),
  session        = sessionInfo()                  # captures package versions
)
if (fit_method != "mef")
  meta <- c(meta, list(lambda_grid = lambda_grid.fit, rho_adapt_grid = rho_adapt_grid.fit,
                       scale_by_n = scale_by_n,
                       rho_admm = rho_admm, maxiter.cal = maxiter.cal,
                       abstol.cal = abstol.cal, reltol.cal = reltol.cal))
if (fit_method == "cal_cv")
  meta <- c(meta, list(cv_min_train = min_train, cv_k_step = k_step, cv_window = cv_window))

fit_res <- list(
  fits      = res$fits,                  # list of length Bstima -- fit object(s) of each replicate
  time_avg  = res$time_summary["mean"],  # per-replicate average elapsed time (sec)
  times     = res$time,                  # per-replicate elapsed time (sec)
  meta      = meta
)

if (fit_method == "mef") {
  fit_res$gammahat <- res$params$gamma           # q   x Bstima
  fit_res$kappahat <- res$params$kappa           # d^2 x Bstima
  fit_res$niter    <- as.numeric(res$params$niter)
}

if (fit_method == "cal_grid") {
  # run_mc_fits() stacks the grid inside each column: reshape to [ . x Bstima x G ],
  # the layout expected by box_gammahat_lambda()
  fit_res$grid     <- grid                                                       # G x 2
  fit_res$gammahat <- aperm(array(res$params$gamma, dim = c(q,   G, Bstima)), c(1, 3, 2))
  fit_res$kappahat <- aperm(array(res$params$z,     dim = c(d^2, G, Bstima)), c(1, 3, 2))
  fit_res$niter    <- t(matrix(res$params$niter, nrow = G, ncol = Bstima))       # Bstima x G
}

if (fit_method %in% c("cal_cv", "cal_bic")) {
  fit_res$grid           <- grid
  fit_res$best_lambda    <- as.numeric(res$params$best_lambda)     # Bstima -- selected lambda per replicate
  fit_res$best_rho_adapt <- as.numeric(res$params$best_rho_adapt)  # Bstima -- selected rho_adapt per replicate
  fit_res$gammahat       <- res$params$gamma                       # q   x Bstima
  fit_res$kappahat       <- res$params$z                           # d^2 x Bstima
  fit_res$niter          <- as.numeric(res$params$niter)
}

saveRDS(fit_res, file.path(out_path, paste0(fit_tag, ".rds")))
cat("\n Fit saved in: ", file.path(out_path, paste0(fit_tag, ".rds")), "\n")

# the run is complete: the checkpoint is not needed any more. A checkpoint left in out_path
# therefore always belongs to an interrupted run.
unlink(checkpoint_file)

# ## to look at the replicates of an interrupted run
# parts <- list.files(file.path(out_path, paste0(fit_tag, "_checkpoint_parts")),
#                     pattern = "^rep_", full.names = TRUE)
# gammahat <- sapply(parts, function(f) readRDS(f)$params$gamma)   # q x (replicates done so far)


script_elapsed <- difftime(Sys.time(), script_t0, units = "mins")
cat(sprintf("\n=== cGrOU_fit finished: %.2f minutes ===\n",
            as.numeric(script_elapsed)))
