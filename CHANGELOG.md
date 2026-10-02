# Changelog

Log of code changes for the GrOU / CAL simulation study. Newest entry first.
Each entry corresponds to one git commit (the title is the commit message).

---

## 2026-10-02

### 7. Ready for non-interactive runs on a cluster

Files: `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `functions/GrOU_functions_reorganized.R`, `functions/CAL_LS_functions.R`, `functions/GVAR_functions.R`, new `hpc/run_cGrOU.sh`, `hpc/install_packages.R`, `logs/`

- **Workers from the scheduler**: `n_workers` is the number of CPUs of the Slurm job (`SLURM_CPUS_PER_TASK`), 10 outside Slurm. Never more workers than replicates.
- **Checkpoint per replicate** (`run_mc_fits`): each replicate is saved by its worker as soon as it finishes, in `<fit_tag>_checkpoint_parts/rep_<i>.rds`. A killed job loses only the replicates being fitted.
  - Replicates are no longer split into batches of `checkpoint_every`, which limited the parallelism to the batch size. That argument is now ignored and was removed from main.
  - `restart_fit` now defaults to `FALSE`: an interrupted run is continued. The checkpoint is deleted when the run completes, so a checkpoint on disk always means an interrupted run.
  - The settings of the run are stored with the checkpoint; resuming with different settings stops with an error.
- **Progress in the log**: one line per finished replicate when not interactive (`[time] replicate 3 done (512.4s) (3/10)`); a progress bar in RStudio.
  - This also repairs the progress bar in RStudio: since entry 3 it was silently disabled, because `handlers(global = TRUE)` was wrapped in `try()`, where it always fails.
- **Command line**: settings of the sections WHAT TO RUN and FIT can be overridden as `name=value`, e.g. `Rscript simulation_scripts/GrOU/cGrOU_main.R n.obs.stima.grid=5000 fit_method=cal_grid`. Unknown names stop the script immediately.
- **Optional packages**: `ADMM`, `CVXR`, `tsDyn`, `fastmatrix`, `float` are attached only if installed. The GrOU scripts do not use them. On your PC nothing changes.
- **`setting_info.RData`** is written under a temporary name and then renamed, so several jobs can start at the same time.
- **Job script** `hpc/run_cGrOU.sh` (Slurm, one node, BLAS threads set to 1) and `hpc/install_packages.R`. `.gitattributes` keeps `*.sh` with LF line endings. Instructions in `README.md`.

**Tested** with `Rscript` on Linux, R 4.3.3, without the five optional packages: progress lines, command-line overrides, a run killed midway and resubmitted (result identical to the uninterrupted run), resume with changed settings (stops with an error), `restart_fit=TRUE`.

**Not tested**: the job script on a real Slurm cluster. The `module load` line is the example from the UNIGE HPC documentation and may need a newer R version.

### 6. CV folds with the same proportions for every sample size; settings for the first full run

Files: `simulation_scripts/GrOU/cGrOU_fit.R`, `cGrOU_main.R`

- **CV folds**: the defaults no longer depend on a table of sample sizes. For every `n.obs.stima`: `min_train = n/2`, `k = n/10`, i.e. 5 folds (1000 → 500/100, 5000 → 2500/500, 10000 → 5000/1000). Only `n = 5000` changes (was 1000/1000, 4 folds). `cv_min_train` and `cv_k` in main still override the defaults.
- **Main**: `n.obs.stima.grid <- c(1000, 5000, 10000)` and `run_sim <- FALSE`, because the sampled paths for 20 nodes, `Tsec = 1000`, `D1000` are already in `results/`.

**Planned run 1** (not run yet: started in Claude's workspace on 2026-10-02 17:29 and stopped after about 2 minutes at Alice's request, no results produced): 20 nodes, `Tsec = 1000`, sampling 1/1000 (`Delta = 0.1`), 10 replicates, `fit_method = "cal_cv"`, `adapt_weights = "mef"`, `lambda_grid = 10^seq(-1, 1, length.out = 5)`, `rho_adapt_grid = c(0.5, 1, 2)`, `rho_admm = 1`, `maxiter.cal = 1000`, tolerances `1e-6`, `n.obs.stima` = 1000, 5000, 10000. These are the settings now in `cGrOU_main.R`.

### 5. `cal_mef_admm` returns `rho_admm_history`

File: `functions/GrOU_functions_reorganized.R`

- New element in the returned list: `rho_admm_history`, the ADMM penalty `rho` used at each iteration (length `niter`; the first value is the input `rho`). Estimates are unchanged.
- Purpose: check that `rho` stops changing after a few iterations, which is the condition under which the fixed-`rho` convergence theory applies.
- `cGrOU_fit.R` keeps it in the saved fits, also with `save_full_fits = FALSE`.

How to check one fit:

```r
h <- fit$rho_admm_history
rle(h)                              # values of rho and how many iterations each was used
max(which(diff(h) != 0)) + 1        # last iteration that started with a new rho
```

On the 48 test fits of entry 4: 2 to 8 changes per fit; the last change is at iteration 19 in the median (range 8 to 127), i.e. at 12% of the run in the median and 86% at most.

### 4. `cal_mef_admm`: rescale the scaled dual `u` when `rho` changes

File: `functions/GrOU_functions_reorganized.R`

**Why.** The code uses the scaled form of ADMM, where `u = y / rho` and `y` is the Lagrange multiplier of the constraint `R gamma = z`. The rule that doubles or halves `rho` left `u` unchanged, so the implied multiplier `y = rho * u` was doubled or halved at every change. To keep `y` the same, `u` must be multiplied by `rho_old / rho_new`.

**Change.**

```r
if (r_norm[k]/eps_pri > 10*s_norm[k]/eps_dual) {
  rho <- 2*rho
  u   <- u/2
} else if (s_norm[k]/eps_dual > 10*r_norm[k]/eps_pri) {
  rho <- rho/2
  u   <- 2*u
}
```

**Reference.** Boyd, Parikh, Chu, Peleato, Eckstein (2011), *Distributed Optimization and Statistical Learning via the Alternating Direction Method of Multipliers*, Foundations and Trends in Machine Learning 3(1), 1-122, Section 3.4.1.

**Effect, checked on 48 fits** (5 nodes; 4 replicates x 1000/2000 obs x lambda 0.1/1/10 x weights MEF/none; `maxiter = 3000`, tolerances `1e-6`):

| | before | after |
|---|---|---|
| fits converged before `maxiter` | 15 / 48 | 48 / 48 |
| iterations (converged fits) | | median 167, range 87 to 341 |
| final primal residual `‖R gamma - z‖` | median 0.08 | at most 7e-6 |

- The estimates change: before, `z` was returned from a non-converged run and had more zeros (e.g. 14 instead of 3 of 25 entries in one fit).
- Also converges with 20 nodes (2 replicates, 1000 obs, lambda 0.1 and 1: 170 and 296 iterations on average).
- **Any CAL result computed before this commit should be recomputed.**

**Not done.** No option to keep `rho` fixed was added: with the rescaling all test fits converged, so there was no evidence that it is needed.

### 3. GrOU Monte Carlo scripts: three fit methods selectable from the main script

Files: `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`

**`cGrOU_main.R`** now holds all the settings.

| Setting | Values | Meaning |
|---|---|---|
| `run_sim`, `run_fit`, `run_plot` | `TRUE` / `FALSE` | skip a step, e.g. refit other methods on the same data |
| `fit_method` | `"mef"` | (a) unpenalised estimator, `mef_gauss_newton()` |
| | `"cal_grid"` | (b) `cal_mef_admm()` on the full sample for every (`lambda`, `rho_adapt`) of the grid |
| | `"cal_cv"` | (c) (`lambda`, `rho_adapt`) chosen by `cv_cal_mef()`, then refit on the full sample |
| `adapt_weights` | `"mef"` | weights from a first-stage unpenalised fit (CAL), **default** |
| | `"gamma0"` | weights from the true parameter (oracle CAL) |
| | `"none"` | `fit_adapt = FALSE`, plain constrained lasso; `rho_adapt_grid` is ignored |
| `lambda_grid`, `rho_adapt_grid` | vectors | a single value is allowed in both |

Special cases:

- (b) with one `lambda` and one `rho_adapt` = single fixed-penalty fit.
- (c) with one grid of length 1: that hyperparameter is held fixed and CV runs over the other.
- (c) with both of length 1: nothing to select, CV is skipped and the model is fitted directly (identical to (b), checked).

Other settings moved to main: `maxiter.mef`, `maxiter.cal`, `rho_admm`, `abstol.cal`, `reltol.cal`, `cv_min_train`, `cv_k`, `cv_window`, `parallel`, `n_workers`, `checkpoint_every`, `restart_fit`, `save_full_fits`, `save_ysim`, `plots_per_grid_point`.

**Bugs fixed**

- Paths pointed to `simulation_studies/` (folder does not exist) → now `simulation_scripts/` for inputs and `results/GrOU/W<d>/Tsec<Tsec>/` for outputs; the output folder is created if missing.
- `cGrOU_plot.R`: `results = cal_cv_summary` overwrote the file just loaded, `n.obs.stima = 1000` was hard-coded, and the file name did not match what the fit script saved. The name now comes from `grou_fit_tag()` in both scripts.
- Boxplot subtitles showed the sampling frequency as `Delta`; they now show the sampled interval.
- `plan(multisession)` was called again at every `n.obs.stima` and `plan(sequential)` was commented out: workers are now started once, reused across `n.obs.stima`, and released at the end of main.
- `n.obs.stima` larger than the sample now stops with an error (was only a message).
- CV fold sizes were defined only for `n.obs.stima` = 1000, 5000, 10000; other values now default to `min_train = n/2`, `k = n/10`.
- Sampling indices are computed with `round()`/`seq()` (same values, safe against floating point).
- Simulation timing message said minutes but printed seconds.

**Behaviour changes to be aware of**

- Default adaptive weights are now the first-stage fit (`"mef"`); the previous active code used the true `gamma0`.
- In (b) and (c) the first-stage fit is computed once per replicate (or per fold) and reused over the grid.
- `abstol`/`reltol` = `1e-6` for all ADMM fits. Before, CV fits used `1e-8` and the final fit `1e-6`.
- Fine-grid paths are not kept unless `save_ysim = TRUE` (20 nodes, `nT = 1e7`: 1.6 GB per replicate). Seeds are unchanged (`set.seed(i*2)`), so paths are reproducible.
- ADMM fits are stored without `gamma.hist`, `resids`, `J` unless `save_full_fits = TRUE`.
- A fit that throws an error is stored as `NA` (with the message in `fit_res$fits`) and the run continues; the plot script drops those replicates and reports how many.
- Superseded commented code was removed from the fit script (still in git history, commit `eb6e1c7`). Timing notes and the commented network-plot block are kept.

**Outputs** (in `results/GrOU/W<d>/Tsec<Tsec>/`)

- `<fit_tag>.rds`: list with `gammahat`, `kappahat`, `niter`, `fits`, `times`, `meta`; plus `grid` for (b), and `best_lambda`, `best_rho_adapt` for (c). For (b), `gammahat` is `[q x Bstima x G]` and `kappahat` is `[d^2 x Bstima x G]`, with `G` = number of grid points.
- `<fit_tag>_summary.csv`: one row per fit configuration with bias/MSE of theta, MSE of gamma and kappa, support recovery, mean number of iterations, share of fits stopped by `maxiter`.
- `<fit_tag>_selected.csv`: (c) only, how often each (`lambda`, `rho_adapt`) was selected.
- `plots/<fit_tag>_*.pdf`: boxplots of gammahat and thetahat, zero pattern; for (b) with several grid points also boxplots across the grid.

**Tested** in R 4.3.3 on small settings (5 nodes, 4 replicates; 20 nodes, 2 replicates): all three methods, the three weight options, single-value grids, parallel and sequential, resume from checkpoint, plot-only run. The full default setting (20 nodes, `Tsec = 1000`) was not run.

**Noticed, not changed**

- [x] `cal_mef_admm`: `rho` is doubled/halved during the iterations but the scaled dual `u` is not rescaled, and the ADMM does not converge. **Fixed in entry 4.**
- [ ] `mat_to_par` (`GVAR_functions.R`): when the matrix is not exactly "star", `theta1` is computed from the first row only (`rowSums(mat)[1] - theta2`).
- [ ] `cv_cal_mef`: if the first-stage fit fails in a fold, the comment says "fall back to no adaptive weighting", but `fit_adapt = NULL` is passed and the fold ends up as `NA`.
- [ ] `cv_lambda_cal_mef_admm` and `d_loss_mef_constrained` call other functions with outdated arguments (`weights =`, `vec.r` passed in the place of `R_sparse`). Not used by the scripts.

### 2. Fix plain-lasso fit in `cal_mef_admm`, add `grou_fit_tag()`

File: `functions/GrOU_functions_reorganized.R`

- **`cal_mef_admm`, `fit_adapt = FALSE`**: failed with `non-numeric argument to binary operator`, because `weights` was only defined in the adaptive branches. Now set to unit weights, so the plain constrained lasso runs.
- **`cal_mef_admm`, initial value**: `exists("gamma_adapt")` → `exists("gamma_adapt", inherits = FALSE)`, so a variable called `gamma_adapt` in the global environment can no longer be picked up by mistake.
- **`cv_cal_mef`**: the warning "fit_adapt is FALSE, every rho_adapt gives identical results" is now raised only when `rho_adapt_grid` has more than one value.
- **New `grou_fit_tag()`**: builds the file name of a fit configuration (e.g. `D1000_rep10_nobs5000_CALcv_wMEF_lam0p1-10_rho0p5-2`). Used by both the fit and the plot script, so they always agree.

### 1. Reorganise repository for git

**What changed**

- Renamed the GrOU scripts to match how they are called:
  `cGrOU_mc_main.R` → `cGrOU_main.R`, `cGrOU_mc_sim.R` → `cGrOU_sim.R`,
  `cGrOU_mc_fit.R` → `cGrOU_fit.R` (`cGrOU_plot.R` unchanged).
- New `results/` folder for all simulation outputs (ignored by git, only its `README.md` is tracked).
- New `notes/` folder: moved `notes about code efficiency and modifications.md` and its pasted image out of `functions/`.
- Moved `functions/profiling/` → `profiling/` and stopped tracking it (9 `.Rprofvis` files, ~8 MB). Files are still on disk.
- Added `.gitignore` (results, profiling, `.rds`/`.RData`, R session files, OS files, `.obsidian/`).
- Added `.gitattributes` (`* text=auto`): line endings are normalised, so the "LF will be replaced by CRLF" warning goes away.
- Added `README.md` and this `CHANGELOG.md`.
- `simulation_scripts/graph/graph_sim.R`: fixed paths only (`functions/graph_functions.R`, outputs to `simulation_scripts/graph/`).

**Folder layout**

```
code_claude/
├── README.md, CHANGELOG.md, .gitignore, .gitattributes
├── functions/              R functions
├── simulation_scripts/
│   ├── graph/              graph_sim.R, W_*.csv, network pdfs
│   └── GrOU/               cGrOU_main.R, cGrOU_sim.R, cGrOU_fit.R, cGrOU_plot.R
├── results/                outputs (not tracked)
├── notes/                  working notes
└── profiling/              .Rprofvis (not tracked)
```
