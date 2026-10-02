# Changelog

Log of code changes for the GrOU / CAL simulation study. Newest entry first.
Each entry corresponds to one git commit (the title is the commit message).

---

## 2026-10-02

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
