# fit of constrained GrOU --- Monte Carlo replicates

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# packages ----------------------------------------------------------------
library(here)
library(pracma)
library(future)
library(future.apply)

source(here::here("functions/GrOU_functions_reorganized.R"))
#source(here::here("GrOU/code/GrOU_plots.R"))
#source(here::here("VARMA/GVARMA/Gvar-theta/GVAR_functions.R"))
#source(here::here("cLASSO/calasso_functions.R"))


# setting -----------------------------------------------------------------

if (!exists("Tsec")) Tsec = 100
if (!exists("d"))    d = 20

## outputs path
if (!exists("out_path"))
    out_path = here::here(paste0("simulation_studies/GrOU/W",d,"/Tsec", Tsec))

## load setting info
if (!exists("R"))
  load(here::here(out_path, "setting_info.RData"))

## load sample
if (!exists("sampling_freq_on_sim")) sampling_freq_on_sim <- 1/1000
sampling_info    <- readRDS(here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_sampling_info.rds")))
sampled_interval <- sampling_info$sampled_interval
n.obs            <- sampling_info$n.obs

# .RData
# load(here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_rep", B,"_ysampled.RData")))

# .rds
y_sampled <- readRDS(here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_rep", B,"_ysampled.rds")))

if( !exists("n.obs.stima") ) {
  if(sampling_freq_on_sim == 1/100){
    n.obs.stima = 5000
  } else if(sampling_freq_on_sim == 1/1000)
    n.obs.stima = n.obs
}

if(n.obs.stima > ncol(y_sampled[[1]]))
  cat("Number of observations too large.")

# fit ---------------------------------------------------------------------

if (!exists("Bstima"))
  Bstima <- B

## 1. cMEF -------------------------------------------------------------------
# Constrained Martingale Estimating Functions
#start_gamma = rep(0,q)

#maxiter.cmef = 1000


### *for* loop ----------------------------------------------------------------
# fit.cmef = list()
# gammahat.cmef = matrix(NA, ncol=Bstima, nrow=q)
# kappahat.cmef = matrix(NA, ncol=Bstima, nrow=d^2)
# 
# for(i in 1:Bstima){
#   cat("\n replicate:", i)
# 
#   tic()
#   fit.cmef[[i]] = mef_gauss_newton(y_sampled[[i]][,1:n.obs.stima],
#                                    R,
#                                    Delta = sampled_interval,
#                                    maxiter = maxiter.cmef)
#   toc()
#   gammahat.cmef[,i] = fit.cmef[[i]]$gamma
#   kappahat.cmef[,i] = R %*% gammahat.cmef[,i]
#   
# }
# 1 sim -- 3 nodes -- D50 -- 4000  obs -- 13 sec
# 1 sim -- 3 nodes -- D50 -- 10000 obs -- 15 sec

# 1 sim -- 5 nodes -- D10   -- 10000 obs -- 55min
# 1 sim -- 5 nodes -- D100  -- 300   obs -- 130 sec
# 1 sim -- 5 nodes -- D100  -- 1000  obs -- 450 sec
# 1 sim -- 5 nodes -- D1000 -- 100   obs -- 55sec

# 1 sim -- 10 nodes -- D1000 -- 1000 obs -- 30 sec

# 1 sim -- 20 nodes -- D100  -- 1000 obs -- 60 sec




### *parallel* ----------------------------------------------------------------

# plan(multisession, workers = 8)
# 
# cmef_res <- run_mc_fits(
#   fit_fun = function(i) {
#     mef_gauss_newton(y_sampled[[i]][,1:n.obs.stima],
#                      R,
#                      Delta = sampled_interval,
#                      maxiter = maxiter.cmef)
#   },
#   extract_fun = function(fit) {
#     gamma <- fit$gamma
#     list(gamma = gamma, kappa = R %*% gamma)
#   },
#   B = Bstima,
#   parallel = TRUE
# )
# 
# fit.cmef      <- cmef_res$fits
# gammahat.cmef <- cmef_res$params$gamma      # q x Bstima
# kappahat.cmef <- cmef_res$params$kappa      # d^2 x Bstima
# time.cmef     <- cmef_res$time              # per-fit seconds
# time.cmef_avg <- cmef_res$time_summary["mean"]
# 
# plan(sequential)
# 
# 
# fit_to_save = here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_rep", Bstima, "_cMEF_fit.RData"))
# save(Bstima, sampled_interval, n.obs.stima, fit.cmef, gammahat.cmef, kappahat.cmef, time.cmef, time.cmef_avg,
#      file = fit_to_save)
# 



## 2. CAL ----------------------------------------------------------------------
# Constrained Adaptive LASSO

rho_admm <- 1
maxiter.cal <- 1000
 
 
# no cv: fixed (lambda, rho_adapt, rho_admm) -------------------------------

# if (!exists("lam_fixed")) lam_fixed = 0.01
# 
# if (!exists("rho_adapt_fixed")) rho_adapt_fixed = 1
# 
# if (!exists("fit_adapt_type")){
#   # Compute adaptive weights
#   fit_type = TRUE
#   
#   # Input true parameters as adaptive weights
#   #fit_adapt = gamma0
#   #fit_adapt_type = "gamma0"
# }
# 
# 
# fit_fun <- function(i) {
#   Y_i <- y_sampled[[i]][,1:n.obs.stima]
# 
#   final_fit <- cal_mef_admm(Y_i, R, Delta = sampled_interval,
#                             lambda = lam_fixed,
#                             fit_adapt = fit_adapt, rho_adapt = rho_adapt_fixed,
#                             rho = rho_admm,
#                             damping = 0, maxiter = maxiter.cal,
#                             verbose = TRUE)
# 
#   list(fit = final_fit)
# }
# 
# 
# extract_fun <- function(fit_obj) {
#   list(gamma          = fit_obj$fit$gamma,
#        z              = fit_obj$fit$z
#   )
# }
# 
# 
# cat("\n Begin to fit the CAL estimator - no cross validation")
# 
# plan(multisession, workers = 10)
# 
# #progressr::handlers("progress")
# #progressr::with_progress({
# #p <- progressr::progressor(along = seq_along(1:Bstima))
# res <- run_mc_fits(fit_fun, extract_fun,
#                    B = Bstima,
#                    parallel = FALSE,
#                    checkpoint_file = (here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_cal_cv_checkpoint.rds"))),
#                    checkpoint_every = 10,
#                    verbose = TRUE,
#                    restart = TRUE
# )
# #})
# plan(sequential)
# 
# 
# cal_cv_summary <- list(
#   fits              = res$fits,                  # list of length Bstima -- fit object for each replicate
#   gammahat          = res$params$gamma,          # q x Bstima
#   kappahat          = res$params$z,              # d^2 x Bstima
#   time_avg          = res$time_summary["mean"],  # per-replicate average elapsed time
#   times             = res$time,                  # per-replicate elapsed time (sec) covers CV + refit_best + refit_1se
#   meta              = list(
#     Bstima       = Bstima,
#     lambda_fixed = lam_fixed,
#     rho_adapt_fixed = rho_adapt_fixed,
#     rho_admm    = rho_admm,
#     date        = Sys.time(),
#     session     = sessionInfo()                  # captures package versions
#   )
# )
# 
# saveRDS(cal_cv_summary,
#         here::here(out_path, paste0("D", 1/sampling_freq_on_sim,"_rep",Bstima,
#                                     "_CAL", ifelse(isTRUE(fit_adapt), "", paste0("_", fit_adapt_type)),
#                                     "_fixed_lam",format_dec_for_filename(lam_fixed),
#                                     "_rho",format_dec_for_filename(rho_adapt_fixed),".rds")))


# ### cv over lambda ---------------------------------------------
# rho_adapt <- 1
# lambda_grid = 10^(seq(-3,3))
# 
# 
# # cv_res <- list()
# # best_lambdas <- numeric()
# # lambdas_1se <- numeric()
# # best_fits <- list()
# # gammahat <- matrix(NA, nrow = q, ncol = Bstima)   
# # z        <- matrix(NA, nrow = d^2, ncol = Bstima) 
# # r_norm <- list()
# # s_norm <- list()
# # times <- numeric()
# # 
# # 
# # # parallel
# # plan(multisession, workers = 8)
# # 
# # #progressr::handlers("progress")
# # 
# # #progressr::with_progress({
# # #p <- progressr::progressor(along = seq_along(1:Bstima))
# # 
# # 
# # 
# # results <- future_lapply(
# #   seq_along(1:B),
# #   function(b) {
# #     
# #     iter_t0 <- Sys.time()
# #     
# #     # cross-validation
# #     cv_res[[b]] <- cv_lambda_cal_mef_admm(
# #       y_sampled[[b]][,1:n.obs.stima], lambda_grid,
# #       R, vec.r = NULL, sampled_interval,
# #       rho = rho_admm,
# #       weights = TRUE, weight_eps = 1e-6, rho_adapt = rho_adapt,
# #       damping = 0, maxiter = maxiter.cal,
# #       abstol = 1e-8, reltol = 1e-8,
# #       min_train = 500, k = 100, step = NULL,
# #       window = "expanding", gap = 0,
# #       loss_fn = NULL, verbose = FALSE   # quiet -- run_mc_fits already prints "replicate: b"
# #     )
# #     
# #     best_lambdas[b] <- cv_res[[b]]$best_lambda
# #     lambdas_1se[b]  <- cv_res[[b]]$lambda_1se
# #          
# #     
# #     # best fit on the whole sample 
# #     best_fits[[b]] <- cal_mef_admm(
# #       y_sampled[[b]][,1:n.obs.stima], R, vec.r = NULL, Delta = sampled_interval,
# #       lambda = cv_res[[b]]$best_lambda,
# #       rho = rho_admm,
# #       weights = TRUE, weight_eps = 1e-6, rho_adapt = rho_adapt,
# #       damping = 0, maxiter = maxiter.cal,
# #       abstol = 1e-8, reltol = 1e-8
# #     )
# #     
# #     gammahat[, b] <- best_fits[[b]]$gamma
# #     z[, b]        <- best_fits[[b]]$z
# #     r_norm[[b]]   <- best_fits[[b]]$r_norm
# #     s_norm_l[[b]]   <- best_fits[[b]]$s_norm
# #     
# #     cat(sprintf("\n ==== replicate %.4g done ===== \n", b))
# #     
# #     iter_elapsed <- difftime(Sys.time(), iter_t0, units = "sec")
# #     times[b] <- iter_elapsed
# #     cat(sprintf("\n cv + fit finished: %.2f seconds ===\n",
# #                 as.numeric(iter_elapsed)))
# #     
# #     list(cv_res = cv_res, best_lambdas = best_lambdas, lambdas_1se = lambdas_1se,
# #          best_fits = best_fits, gammahat = gammahat, z = z, r_norm = r_norm, s_norm = s_norm,
# #          times = times)
# #   },
# #   future.seed = TRUE
# # )
# # #})
# # plan(sequential)
# 
# 
# plan(multisession, workers = 8)
# 
# progressr::handlers("progress")
# 
# progressr::with_progress({
# p <- progressr::progressor(along = seq_along(1:Bstima))
# cal_cv_res <- run_mc_fits(
#   fit_fun = function(b) {
#     cv_res <- cv_lambda_cal_mef_admm(
#       y_sampled[[b]][,1:n.obs.stima], lambda_grid,
#       R, vec.r = NULL, sampled_interval,
#       rho = rho_admm,
#       weights = TRUE, weight_eps = 1e-6, rho_adapt = rho_adapt,
#       damping = 0, maxiter = maxiter.cal,
#       abstol = 1e-8, reltol = 1e-8,
#       min_train = 1000, k = 500, step = NULL,
#       window = "expanding", gap = 0,
#       loss_fn = NULL, verbose = FALSE   # quiet -- run_mc_fits already prints "replicate: b"
#     )
#     
#     fit_best_lam <- cal_mef_admm(
#       y_sampled[[b]][,1:n.obs.stima], R, vec.r = NULL, Delta = sampled_interval,
#       lambda = cv_res$best_lambda,
#       rho = rho_admm,
#       weights = TRUE, weight_eps = 1e-6, rho_adapt = rho_adapt,
#       damping = 0, maxiter = maxiter.cal,
#       abstol = 1e-8, reltol = 1e-8
#       )
#     
#     if(cv_res$best_lambda == cv_res$lambda_1se)
#       fit_lam_1se = fit_best_lam
#     else
#       fit_lam_1se <- cal_mef_admm(
#         y_sampled[[b]][,1:n.obs.stima], R, vec.r = NULL, Delta = sampled_interval,
#         lambda = cv_res$lambda_1se,
#         rho = rho_admm,
#         weights = TRUE, weight_eps = 1e-6, rho_adapt = rho_adapt,
#         damping = 0, maxiter = maxiter.cal,
#         abstol = 1e-8, reltol = 1e-8
#       )
#     
#     list(cv = cv_res, fit_best_lam = fit_best_lam, fit_lam_1se = fit_lam_1se)
#   },
#   extract_fun = function(fit_obj) {
#     list(
#       best_lambda     = fit_obj$cv$best_lambda,
#       lambda_1se      = fit_obj$cv$lambda_1se,
#       gamma_best_lam  = fit_obj$fit_best_lam$gamma,
#       z_best_lam      = fit_obj$fit_best_lam$z,
#       gamma_lam_1se   = fit_obj$fit_lam_1se$gamma,
#       z_lam_1se       = fit_obj$fit_lam_1se$z
#     )
#   },
#   B = Bstima,
#   parallel = TRUE,
#   checkpoint_file = (here::here(out_path, "cal_cv_checkpoint.rds")),
#   checkpoint_every = 5,
#   verbose = TRUE,
#   restart = TRUE
# )
# })
# plan(sequential)
# 
# 
# 
# cal_cv_summary <- list(
#   cv_results        = cal_cv_res$fits$cv,               # list of length Bstima
#   best_lambda       = cal_cv_res$params$best_lambda,    # Bstima x 1 -- the minimum lambda selected per replicate
#   lambda_1se        = cal_cv_res$params$lambda_1se,     # Bstima x 1 -- the 1se lambda selected per replicate
#   fit_best_lam      = cal_cv_res$fits$fit_best_lam,
#   gammahat_best_lam = cal_cv_res$params$gamma_best_lam, # q x Bstima
#   z_best_lam        = cal_cv_res$params$z_best_lam,     # d^2 x Bstima
#   fit_lam_1se       = cal_cv_res$fits$fit_lam_1se,
#   gammahat_lam_1se  = cal_cv_res$params$gamma_lam_1se,  # q x Bstima
#   z_lam_1se         = cal_cv_res$params$z_lam_1se,      # d^2 x Bstima
#   time_avg          = cal_cv_res$time_summary["mean"],  # per-replicate average elapsed time
#   times             = cal_cv_res$time,                  # per-replicate elapsed time (sec) covers CV + refit_best + refit_1se
#   meta              = list(
#     Bstima      = Bstima,
#     lambda_grid = lambda_grid,
#     date        = Sys.time(),
#     session     = sessionInfo()   # captures package versions -- useful months later when you forget what you ran
#   )
# )
# 
# saveRDS(cal_cv_summary,
#         here::here(out_path, paste0("D", 1/sampling_freq_on_sim,"_rep",Bstima,"_CAL_cv.rds")))
# 



## cv over (lambda, rho_adapt) ---------------------------------------------

lambda_grid = 10^(seq(-1, 1, length.out = 5))
# lambda_grid    = c(0.001, 0.005, 0.01, 0.05, 0.1)
# lambda_grid    = seq(0.01, 0.05, length.out = 5)


rho_adapt_grid = c(0.5, 1, 2)
# rho_adapt_grid = c(2,4,10)

if(n.obs.stima == 1000){
  min_train = 500
  k_step = 100
} else if(n.obs.stima == 5000){
  min_train = 1000
  k_step = 1000

  #min_train = 3000
  #k_step = 1000
} else if(n.obs.stima == 10000){
  min_train = 5000
  k_step = 1000
}

fit_fun <- function(i) {
  Y_i <- y_sampled[[i]][,1:n.obs.stima]

  cv_res <- cv_cal_mef(Y_i, R, lambda_grid, rho_adapt_grid,
                       Delta = sampled_interval, fit_adapt = gamma0,
                       rho = rho_admm,
                       min_train = min_train, k = k_step, window = "expanding",
                       damping = 0, maxiter = maxiter.cal,
                       verbose = FALSE)

  # refit on the WHOLE replicate's data at the CV-selected (lambda, rho_adapt)
  final_fit <- cal_mef_admm(Y_i, R, Delta = sampled_interval,
                            lambda = cv_res$best_lambda,
                            fit_adapt = gamma0, rho_adapt = cv_res$best_rho_adapt,
                            rho = rho_admm,
                            damping = 0, maxiter = maxiter.cal)

  list(cv = cv_res, fit = final_fit)
}


extract_fun <- function(fit_obj) {
  list(best_lambda    = fit_obj$cv$best_lambda,
       best_rho_adapt = fit_obj$cv$best_rho_adapt,
       gamma          = fit_obj$fit$gamma,
       z              = fit_obj$fit$z
  )
}


cat("\n Begin to fit the CAL estimator - cross validation over (lambda, rho)")

handlers(global = TRUE)
handlers("txtprogressbar")   # or "progress" for a nicer bar (needs the `progress` package),
# or "rstudio" if you want it in RStudio's own progress UI

plan(multisession, workers = 10)

#progressr::handlers("progress")
#progressr::with_progress({
#p <- progressr::progressor(along = seq_along(1:Bstima))
res <- run_mc_fits(fit_fun, extract_fun,
                   B = Bstima,
                   parallel = TRUE,
                   checkpoint_file = (here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_cal_cv_checkpoint.rds"))),
                   checkpoint_every = 10,
                   verbose = TRUE,
                   restart = TRUE
)
#})
#plan(sequential)
#
#
cal_cv_summary <- list(
  cv_fits           = res$fits,                  # list of length Bstima -- for each replicate, cv_res + fit
  best_lambda       = res$params$best_lambda,    # Bstima x 1 -- the minimum lambda selected per replicate
  best_rho_adapt    = res$params$best_rho_adapt, # Bstima x 1 -- the 1se lambda selected per replicate
  gammahat          = res$params$gamma,          # q x Bstima
  kappahat          = res$params$z,              # d^2 x Bstima
  time_avg          = res$time_summary["mean"],  # per-replicate average elapsed time
  times             = res$time,                  # per-replicate elapsed time (sec) covers CV + refit_best + refit_1se
  meta              = list(
    n.obs.stima = n.obs.stima,
    Bstima      = Bstima,
    lambda_grid = lambda_grid,
    rho_adapt_grid = rho_adapt_grid,
    rho_admm    = rho_admm,
    maxiter.cal = maxiter.cal,
    cv_min_train= min_train,
    cv_k_step   = k_step,
    date        = Sys.time(),
    session     = sessionInfo()                  # captures package versions
  )
)

 
# ## to recover from checkpoint
# cal_cv_summary <- list(
#   cv_fits           = lapply(res, function(r) list(cv = r$fit$cv, fit = r$fit$fit)),# list of length Bstima -- for each replicate, cv_res + fit
#   best_lambda       = sapply(res, function(x) x$fit$cv$best_lambda),                # Bstima x 1 -- the minimum lambda selected per replicate
#   best_rho_adapt    = sapply(res, function(x) x$fit$cv$best_rho_adapt),             # Bstima x 1 -- the 1se lambda selected per replicate
#   gammahat          = sapply(res, function(r) r$params$gamma),                      # q x Bstima
#   kappahat          = sapply(res, function(r) r$params$z),                          # d^2 x Bstima
#   times             = sapply(res, function(r) r$time),                              # per-replicate elapsed time (sec) covers CV + refit_best + refit_1se
#   time_avg          = mean(sapply(res, function(r) r$time)),                                                  # per-replicate average elapsed time
#   meta              = list(
#     n.obs.stima = n.obs.stima,
#     Bstima      = Bstima,
#     lambda_grid = lambda_grid,
#     rho_adapt_grid = rho_adapt_grid,
#     rho_admm    = rho_admm,
#     maxiter.cal = maxiter.cal,
#     date        = Sys.time(),
#     session     = sessionInfo()                  # captures package versions
#   )
# )

fit_type = paste0("D", 1/sampling_freq_on_sim,
                  "_rep", Bstima,
                  "_CAL_cv_gamma0_lam",format_dec_for_filename(min(lambda_grid)),
                  "_lam",format_dec_for_filename(max(lambda_grid)),
                  "_rho",format_dec_for_filename(min(rho_adapt_grid)),
                  "_rho",format_dec_for_filename(max(rho_adapt_grid)),
                  "_nobs",format_dec_for_filename(n.obs.stima))


saveRDS(cal_cv_summary,
        here::here(out_path, paste0(fit_type, ".rds")))


script_elapsed <- difftime(Sys.time(), script_t0, units = "min")
cat(sprintf("\n=== cGrOU_mc_fit finished: %.2f minutes ===\n",
            as.numeric(script_elapsed)))
