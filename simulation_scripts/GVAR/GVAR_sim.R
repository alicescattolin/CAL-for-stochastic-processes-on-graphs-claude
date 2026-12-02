# simulation of constrained GVAR --- Monte Carlo replicates

script_t0 <- Sys.time()
cat(sprintf("\n Started:  %s\n", format(script_t0, "%Y-%m-%d %H:%M:%S")))

# model definition --------------------------------------------------------

# discrete model
# Yt = Q Y_{t-1}  + Zt
# such that vec(Q) = R gamma + r

# packages ----------------------------------------------------------------
library(here)
library(tsDyn)


# setting -----------------------------------------------------------------

# time
if (!exists("nT"))   nT <- 100

## graph
if (!exists("d"))    d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- "s88"
if (!exists("out_path"))
  out_path <- here::here("results", "GVAR",
                         paste0("nodes", d, "_", graph_tag),
                         paste0("nT", nT))

## load setting info (saved by GVAR_main.R)
load(file.path(out_path, "setting_info.RData"))

## MC replicates
if (!exists("B"))  B <- 2                   # number of simulations


## keep and save the paths?
if (!exists("save_ysim")) save_ysim <- TRUE



# simulation --------------------------------------------------------------
dat = list()

chunck_t0 <- Sys.time()
for(i in 1:B){
  set.seed(i*2)
  dat[[i]] = VAR.sim(Q, n = nT, lag = 1, 
                     include = "none",
                     varcov = diag(sigmaeps^2,d))
}

dat = lapply( 1:B,
              function(i)
                dat[[i]] - matrix(rep(colMeans(dat[[i]]), nT), ncol = d, byrow = TRUE) )

chunck_elapsed <- difftime(Sys.time(), chunck_t0, units = "secs")
cat(sprintf("\n=== GVAR paths simulation finished: %.2f seconds ===\n",
            as.numeric(chunck_elapsed)))

# save ---------------------------------------------------------------------

if (save_ysim) {
  ysim_to_save <- file.path(out_path, paste0("rep", B, "_ysim.rds"))
  saveRDS(list(y_sim = dat, B = B, time_elapsed = chunck_elapsed),
          file = ysim_to_save)
}



script_elapsed <- difftime(Sys.time(), script_t0, units = "secs")
cat(sprintf("\n=== GVAR_sim.R finished: %.2f seconds ===\n",
            as.numeric(script_elapsed)))
