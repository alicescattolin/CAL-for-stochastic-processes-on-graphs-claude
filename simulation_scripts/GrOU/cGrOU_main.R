
# MAIN FOR MC SIMULATIONS FOR GrOU MODEL

library(here)
library(magrittr)
#library(expm)

#source(here::here("cLASSO/calasso_functions.R"))
source(here::here("functions/CAL_LS_functions.R"))
source(here::here("functions/GrOU_functions_reorganized.R"))

# SETTING -----------------------------------------------------

## time  ----------------------------------------------------------------                                   
Tsec <- 1000                                        # length of time interval to in sec
delta = 1 / 1e4
nT = Tsec / delta                                 # number of time points


## graph  ----------------------------------------------------------------
d <- 20                                           # number of electrods
W <- read.csv2(here("simulation_studies/graph", paste0("W_",d,"nodes.csv")), sep=",", dec = ".")
W <- as.matrix(W)


Wbar <- (rowSums(W)^(-1) %>% diag()) %*% W

theta0 = c(0.5, 0.9)
Q <- theta0[2]*diag(d) + theta0[1]*Wbar

max_eigen_dyn_mat <- eigen(expm(-0.1*Q), only.values = TRUE)$values %>%
  Mod() %>%
  max()


## contraints matrix ---------------------------------------------------------

R = build_basis_nemo(d) %>% as.matrix()
gamma0 = solve(t(R)%*%R) %*% t(R) %*% c(Q)
gamma0 = ifelse(abs(gamma0) <= 1e-12, 0, gamma0)

#R = build_basis_nemo(n, graph_known = TRUE, Sg = W) %>% as.matrix()
#gamma0 = c(theta0[2], theta0[1])   # momentum effect, network effect

q = ncol(R)


## innovation ----------------------------------------------------------------

sigmaeps = 1

                                        

## output path ---------------------------------------------------------------
out_path = here::here(paste0("simulation_studies/GrOU/W",d,"/Tsec", Tsec))

## save info setting ---------------------------------------------------------
setting_to_save = here::here(out_path, "setting_info.RData")
save(Tsec, delta, nT, 
     W, d,
     theta0, Q, R, gamma0, q,
     sigmaeps,
     file = setting_to_save)

#load(setting_to_save)


# SIMULATION  and SAMPLE -----------------------------------------------------

cat("\n SIMULATION and SAMPLE STARTED. \n")

B = 10                           # number of replicates
sampling_freq_on_sim = 1/1000     # sampling frequency

source(here("simulation_studies/GrOU/cGrOU_mc_sim.R"))

rm(y_sim)

cat("\n SIMULATION and SAMPLE FINISHED. \n")

# FIT -----------------------------------------------------

Bstima = 10



## cMEF -----------------------------------------------------

# # Constrained Martingale Estimating Functions
# plan(multisession, workers = 8)
# cmef_res <- run_mc_fits(
#   fit_fun = function(i) {
#     mef_gauss_newton(y_sampled[[i]][,1:5000], R, Delta = sampled_interval, maxiter = maxiter.cmef)
#   },
#   extract_fun = function(fit) {
#     gamma <- fit$gamma
#     list(gamma = gamma, kappa = R %*% gamma)
#   },
#   B = Bstima,
#   parallel = TRUE,
#   checkpoint_file = (here::here(out_path, "mef_checkpoint.rds")),
#   checkpoint_every = 10,
#   verbose = TRUE,
#   restart = TRUE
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
# saveRDS(list(Bstima = Bstima,
#              sampled_interval = sampled_interval, 
#              n.obs = n.obs,
#              fit.cmef = fit.cmef,
#              gammahat.cmef = gammahat.cmef,
#              kappahat.cmef = kappahat.cmef,
#              time.cmef = time.cmef,
#              time.cmef_avg = time.cmef_avg),
#      file = fit_to_save)



## CAL -----------------------------------------------------

cat("\n FIT STARTED. \n")


# One call of the script
# t0 <- Sys.time()
# cat(sprintf("Started:  %s\n", format(t0, "%Y-%m-%d %H:%M:%S")))
# 
# source(here("simulation_studies/GrOU/cGrOU_mc_fit.R"))
# 
# t1 <- Sys.time()
# cat(sprintf("Finished: %s\n", format(t1, "%Y-%m-%d %H:%M:%S")))


# Multiple calls of the script in different settings:

# freqs <- c(1/100, 1/1000)
# freqs <- 1/1000

# lambda_grid <- c(2)

# rho_grid <- c(1)



n.obs.stima.grid <- c(5000, 10000)

t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(t0, "%Y-%m-%d %H:%M:%S")))
#for (f in freqs) {
#  cat(sprintf("\n\n================ sampling_freq_on_sim = %s ================\n\n", f))
  #for(l in lambda_grid){
  #  for(r in rho_grid){
      #cat(paste0("\n ================ lambda = ", l, " rho = ", r, "  ================\n"))
      
      for(ns in n.obs.stima.grid){
        cat(paste0("\n ================ n.obs.stima = ", ns, "  ================\n"))
  
        #sampling_freq_on_sim <- f
        #lam_fixed <- l
        #rho_adapt_fixed <- r
        n.obs.stima <- ns
        
        source(here("simulation_studies/GrOU/cGrOU_mc_fit.R"))
      }
#    }
#  }
#}
t1 <- Sys.time()
cat(sprintf("Finished: %s\n", format(t1, "%Y-%m-%d %H:%M:%S")))

cat("\n FIT FINISHED. \n")

## VAR -----------------------------------------------------



## PLOTS -----------------------------------------------------

# freqs <- 1/1000
# 
# lambda_grid <- c(0.01, 1, 100)
# rho_grid <- c(1,2,4,10)
# 
# for(l in lambda_grid){
#   for(r in rho_grid){
#     for (f in freqs) {
#       
#       t0 <- Sys.time()
#       cat(sprintf("\n\n================ sampling_freq_on_sim = %s ================\n\n", f))
#       cat(sprintf("Started:  %s\n", format(t0, "%Y-%m-%d %H:%M:%S")))
#       
#       cat(paste0("\n ================ lambda = ", l, " rho = ", r, "  ================\n"))
#       
#       sampling_freq_on_sim <- f
#       lam_fixed <- l
#       rho_adapt_fixed <- r
#       source(here("simulation_studies/GrOU/cGrOU_plot_cv.R"))
#       
#       t1 <- Sys.time()
#       cat(sprintf("Finished: %s\n", format(t1, "%Y-%m-%d %H:%M:%S")))
#     }
#   }
# }