# simulation of constrained GrOU --- Monte Carlo replicates

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# model definition --------------------------------------------------------

# continuous model
# dYt = - Q Y_t dt + dL_t
# such that vec(Q) = R gamma + r

# exact discrete model
# Yt = exp( - Delta Q) Y_t-1 + Zt

# packages ----------------------------------------------------------------
library(here)

source(here::here("functions/GrOU_functions_reorganized.R"))


# setting -----------------------------------------------------------------

# time
if (!exists("Tsec"))   Tsec <- 100

## graph
if (!exists("d"))      d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- ""    # which network with d nodes, see cGrOU_main.R
if (!exists("out_path"))
  out_path <- here::here("results", "GrOU",
                         paste0("W", d, if (nzchar(graph_tag)) paste0("_", graph_tag)),
                         paste0("Tsec", Tsec))

## load setting info (saved by cGrOU_main.R)
load(file.path(out_path, "setting_info.RData"))

## MC replicates
if (!exists("B")) B <- 100                   # number of simulations

## sampling
if (!exists("sampling_freq_on_sim"))    sampling_freq_on_sim <- 1/100      # options: 1/10, 1/100, 1/1000

## how the sampled paths are generated
##   "fine_grid" : simulate every point of the fine grid (step delta), then keep one point
##                 every 1/sampling_freq_on_sim
##   "sampled"   : simulate directly at the sampling interval, c_grou_sim_sampled(). Same
##                 distribution as "fine_grid" (Gaussian innovations), but no fine path is built:
##                 needed when nT is too large for memory (e.g. Tsec = 10000: nT = 1e8)
if (!exists("sim_method")) sim_method <- "fine_grid"
sim_method <- match.arg(sim_method, c("fine_grid", "sampled"))

## keep and save the paths on the fine grid? (d x nT doubles per replicate; "fine_grid" only)
if (!exists("save_ysim")) save_ysim <- FALSE
if (sim_method == "sampled") save_ysim <- FALSE


# sampling scheme ---------------------------------------------------------

# one observation every `sampling_step` points of the simulation grid
# (round() protects the column indices from floating point error)
sampling_step    <- round(1 / sampling_freq_on_sim)
sampled_interval <- sampling_step * delta
sampled_index    <- seq(sampling_step, nT, by = sampling_step)

n.obs <- length(sampled_index) # for fixed nT or fixed Delta
# n.obs = length(min(sampled_index)) # for fixed Tsec (min n.obs corresponds to the max Delta)

D_tag <- paste0("D", sampling_step)

sampling_info <- list(
  sampling_freq_on_sim = sampling_freq_on_sim,
  sampled_interval = sampled_interval,
  sampled_index = sampled_index,
  n.obs = n.obs,
  B = B,
  sim_method = sim_method
)
saveRDS(sampling_info,
        file.path(out_path, paste0(D_tag, "_sampling_info.rds")))


# simulation --------------------------------------------------------------

y_sampled <- vector("list", B)
if (save_ysim) y_sim <- vector("list", B)

chunck_t0 <- Sys.time()
for(i in 1:B){
  cat("\n replicate: ", i)
  set.seed(i*2)

  if (sim_method == "sampled") {
    # directly at the sampling interval
    y_sampled[[i]] <- c_grou_sim_sampled(n.obs, delta, step = sampling_step,
                                         R = R, gamma = gamma0, sd = sigmaeps)
  } else {
    y_i <- c_grou_sim(nT, delta, R = R, gamma = gamma0,
                      rand.gen = rnorm, sd = sigmaeps,
                      method = "exact")

    # sampled dataset
    y_sampled[[i]] <- y_i[, sampled_index, drop = FALSE]

    if (save_ysim) y_sim[[i]] <- y_i
    rm(y_i)
  }
}
chunck_elapsed <- difftime(Sys.time(), chunck_t0, units = "secs")
cat(sprintf("\n=== c_grou_sim finished: %.2f seconds ===\n",
            as.numeric(chunck_elapsed)))
# 1 sim  --  5 nodes  --  Tsec 10   -- 0.2 sec
# 1 sim  --  5 nodes  --  Tsec 80   -- 1.16 sec
# 1 sim  --  5 nodes  --  Tsec 200  -- 2.50 sec

# 1 sim  -- 10 nodes  --  Tsec 500  -- 12 sec
# 1 sim  -- 20 nodes  --  Tsec 100  -- 5 sec
# 1 sim  -- 70 nodes  --  Tsec 20   -- 1.92 sec
# 1 sim  -- 70 nodes  --  Tsec 50   -- 4.5 sec


# save ---------------------------------------------------------------------

## simulations on the fine grid (optional)
if (save_ysim) {
  ysim_to_save <- file.path(out_path, paste0("rep", B, "_ysim.rds"))
  saveRDS(list(y_sim = y_sim, B = B, time_elapsed = chunck_elapsed),
          file = ysim_to_save)
  rm(y_sim)
}

## sampled dataset
sample_to_save <- file.path(out_path, paste0(D_tag, "_rep", B, "_ysampled.rds"))
saveRDS(y_sampled, file = sample_to_save)


script_elapsed <- difftime(Sys.time(), script_t0, units = "mins")
cat(sprintf("\n=== cGrOU_sim finished: %.2f minutes ===\n",
            as.numeric(script_elapsed)))
