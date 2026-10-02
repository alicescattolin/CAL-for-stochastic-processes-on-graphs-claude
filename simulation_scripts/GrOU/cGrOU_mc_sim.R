# simulation of constrained GrOU --- Monte Carlo replicates

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# model definition --------------------------------------------------------

# continuous model
# dYt = - Q Y_t dt + dL_t
# such that vec(Q) = R gamma + r

# exact discrete model
# Yt = exp( - Delta Q) Y_t-1 + Zt

# # packages ----------------------------------------------------------------
library(here)
# #library(igraph)
# library(pracma)
# library(future)
# library(future.apply)

# source(here::here("cLASSO/calasso_functions.R"))
#source(here::here("GrOU/code/GrOU_functions.R"))
source(here::here("functions/GrOU_functions_reorganized.R"))
#source(here::here("GrOU/code/GrOU_plots.R"))
#source(here::here("VARMA/GVARMA/Gvar-theta/GVAR_functions.R"))


# setting -----------------------------------------------------------------

# time
if (!exists("Tsec"))   Tsec = 100

## graph
if (!exists("d"))      d = 20


## outputs path
out_path = here::here(paste0("simulation_studies/GrOU/W",d,"/Tsec", Tsec))

# ## save setting info
load(here::here(out_path, "setting_info.RData"))


# simulation --------------------------------------------------------------

## MC replicates
if (!exists("B")) B = 100                   # number of simulations

y_sim <- list()
chunck_t0 <- Sys.time()
for(i in 1:B){
  cat("\n replicate: ", i)
  set.seed(i*2)
  y_sim[[i]] = c_grou_sim(nT, delta, R = R, gamma = gamma0,
                          rand.gen=rnorm, sd=sigmaeps,
                          method = "exact")
}
chunck_elapsed <- difftime(Sys.time(), chunck_t0, units = "sec")
cat(sprintf("\n=== c_grou_sim finished: %.2f minutes ===\n",
            as.numeric(chunck_elapsed)))
# 1 sim  --  5 nodes  --  Tsec 10   -- 0.2 sec
# 1 sim  --  5 nodes  --  Tsec 80   -- 1.16 sec
# 1 sim  --  5 nodes  --  Tsec 200  -- 2.50 sec

# 1 sim  -- 10 nodes  --  Tsec 500  -- 12 sec
# 1 sim  -- 20 nodes  --  Tsec 100  -- 5 sec
# 1 sim  -- 70 nodes  --  Tsec 20   -- 1.92 sec
# 1 sim  -- 70 nodes  --  Tsec 50   -- 4.5 sec

## save simulations
ysim_to_save = here::here(out_path, paste0("rep",B,"_ysim.rds"))
#save(B, y_sim, file = ysim_to_save)
saveRDS(list(y_sim = y_sim, B = B, time_elapsed = chunck_elapsed),
        file = ysim_to_save)


# sampled dataset ---------------------------------------------------------

if (!exists("sampling_freq_on_sim"))    sampling_freq_on_sim = 1/100      # options: 1/10, 1/100, 1/1000
sampled_interval = 1/sampling_freq_on_sim * delta
sampled_index = (1:(Tsec/sampled_interval)) / sampling_freq_on_sim

n.obs = length(sampled_index) # for fixed nT or fixed Delta
# n.obs = length(min(sampled_index)) # for fixed Tsec (min n.obs corresponds to the max Delta)

sampling_info = list(
  sampling_freq_on_sim = sampling_freq_on_sim,
  sampled_interval = sampled_interval,
  sampled_index = sampled_index,
  n.obs = n.obs
)
saveRDS(sampling_info,
        here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_sampling_info.rds")))



y_sampled <- sapply(1:B, function(i) y_sim[[i]][,sampled_index],
                    simplify = FALSE)

sample_to_save = here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_rep", B,"_ysampled.rds"))
saveRDS(y_sampled, file = sample_to_save)


script_elapsed <- difftime(Sys.time(), script_t0, units = "min")
cat(sprintf("\n=== cGrOU_mc_sim finished: %.2f minutes ===\n",
            as.numeric(script_elapsed)))

