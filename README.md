# CAL for stochastic processes on graphs

Simulation studies for processes on graphs with unknown graph topology, estimated with the
constrained adaptive lasso (CAL):

- **GrOU**: Graph Ornstein-Uhlenbeck process, CAL on martingale estimating functions.
- **GVAR**: graph VAR(1), `Y_t = Q Y_{t-1} + u_t` with `vec(Q) = R gamma`, CAL on the
  least-squares loss, compared with unconstrained / constrained least squares and the lasso.

## Layout

| Folder | Content |
|---|---|
| `functions/` | R functions: GrOU model, CAL/ADMM, CV, plots (`GrOU_*.R`); CAL for a least-squares loss (`CAL_LS_functions.R`); GVAR model (`GVAR_functions.R`) |
| `simulation_scripts/GrOU/` | Monte Carlo study: `cGrOU_main.R` calls `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`; `cGrOU_compare.R` (run on its own) builds one table across the saved fits |
| `simulation_scripts/GVAR/` | Monte Carlo study: `GVAR_main.R` calls `GVAR_sim.R`, `GVAR_fit.R` (LS, constrained LS, lasso, CAL with CV), `GVAR_plots.R` |
| `simulation_scripts/graph/` | Graph generation (`graph_sim.R`) and adjacency matrices `W_*.csv` |
| `results/` | Outputs (not tracked by git) |
| `notes/` | Working notes |
| `profiling/` | Profiling output (not tracked by git) |
| `hpc/` | Slurm job script and package installer for running on a cluster |

## Run

Open the folder as the working directory (paths use `here::here()`, anchored at the
repository root) and run `simulation_scripts/GrOU/cGrOU_main.R` or
`simulation_scripts/GVAR/GVAR_main.R`. All settings are in that file; the sim / fit / plot
scripts read them and are not run on their own.

### GVAR study

`GVAR_main.R` simulates `B` paths of the VAR(1) (`run_sim`), fits them (`run_fit`) and writes
the tables and plots (`run_plot`), for each sample size in `n.obs.stima.grid`. Results go to
`results/GVAR/<graph>/nT<nT>/`, plots to its `plots/` subfolder.

- Estimators: switch them on with `run_fit_ls`, `run_fit_cls`, `run_fit_lasso`,
  `run_fit_classo`. Each one is saved in its own file `rep<B>_nobs<n>_<estimator>[...].rds`
  with `kappahat` (estimate of `vec(Q)`), `gammahat`, the selected hyperparameters and the
  elapsed time of every replicate.
- CAL (`run_fit_classo`): `log10_lambda_grid` is on the **log10** scale; `rho_adapt_grid`,
  `adapt_weights` (`"ls"`, `"gamma0"` oracle, `"none"`), `sign_constraint` (`"none"`,
  `"nonneg"`) and `admm_solver` (`"weighted"`, default; `"WD"` converges badly with adaptive
  weights, see CHANGELOG entry 25). Check in `*_cv.csv` / `*_cv_curve.pdf` that the selected
  lambda is not at an end of the grid.
- The same `name=value` command-line overrides as for cGrOU, e.g. a quick test:

```sh
Rscript simulation_scripts/GVAR/GVAR_main.R results_dir=results_test run_fit=TRUE run_plot=TRUE \
  n.obs.stima.grid=500 Bstima=2 n_workers=2
```

Extra packages for the GVAR study, not yet in `hpc/install_packages.R`: `tsDyn`, `MTS`,
`glmnet`, `fastmatrix` (and `ADMM` for `admm_solver = "WD"`). Memory: the design matrix is
dense, `d (n - 1) x d^2` doubles (640 MB at d = 20, n = 10000) per worker.

## Running on a cluster (Slurm)

The job scripts below are for the GrOU study. The GVAR study runs the same way with
`Rscript simulation_scripts/GVAR/GVAR_main.R ...` (no job script yet).

The study runs non-interactively on one node, with one R worker per CPU. Files in `hpc/`:

| File | Use |
|---|---|
| `env.sh` | modules and thread settings, sourced by the job scripts (`ADAPT` the R module) |
| `install_packages.R` | installs the R packages in your personal library, once |
| `test_cGrOU.sh` | small test of simulation + fit + plots (2 replicates, 2 CPUs), writes to `results_test/` |
| `run_cGrOU.sh` | the real job; settings as in `cGrOU_main.R`, overridable as `name=value` |

1. **Get the code** on the cluster: `git clone <repository url>` and `cd` into it (or `git pull` to update).
2. **Install the R packages** once: `source hpc/env.sh && Rscript hpc/install_packages.R`
   (check first with `module spider R` that the R module in `hpc/env.sh` exists).
3. **Run the test** and check that the last line of its log is `TEST PASSED`:

```sh
mkdir -p logs
sbatch hpc/test_cGrOU.sh
tail -f logs/cGrOU_test_<jobid>.out
rm -rf results_test            # when done
```

4. **Input data** for the real runs, because `results/` is not in git. For the s88 network,
   `Tsec = 10000`, copy into `results/GrOU/nodes20_s88/Tsec10000/`:
   `D10000_sampling_info.rds` and `D10000_rep50_ysampled.rds` (75 MB; `setting_info.RData` is rewritten by every run).
   Or simulate them there once (seconds; same seeds, so the same paths):
   `sbatch hpc/run_cGrOU.sh run_sim=TRUE run_fit=FALSE run_plot=FALSE`.
   Do not use `run_sim=TRUE` in several jobs running at the same time: they would write the same file.
5. **Check the lines marked `ADAPT`** in `hpc/run_cGrOU.sh` (partition, time limit) and **submit** from the root of the repository:

```sh
sbatch hpc/run_cGrOU.sh                                  # settings as in cGrOU_main.R
sbatch hpc/run_cGrOU.sh n.obs.stima.grid=5000            # override a setting
for n in 1000 5000 10000; do sbatch hpc/run_cGrOU.sh n.obs.stima.grid=$n; done   # one job per sample size
```

6. **Follow the job**: `squeue -u $USER`, and `tail -f logs/cGrOU_<jobid>.out` prints one line per finished replicate.
7. **Get the results back**: e.g. `rsync -av <user>@<cluster>:<path>/results/GrOU/ results/GrOU/` from your computer.

Notes:

- Settings of the sections WHAT TO RUN and FIT of `cGrOU_main.R` (and `results_dir`) can be given as `name=value`. Model and simulation settings (`Tsec`, `d`, `B`, ...) cannot.
- The number of workers is the number of CPUs of the job (`--cpus-per-task`), at most one per replicate.
- Each replicate is saved as soon as it finishes. If a job is killed at the time limit, submit it again with the same arguments plus `restart_fit=FALSE`: it continues with the missing replicates. Resuming with different settings stops with an error.

Changes are logged in [CHANGELOG.md](CHANGELOG.md).
