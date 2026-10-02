# Changelog

Log of code changes for the GrOU / CAL simulation study. Newest entry first.
Each entry corresponds to one git commit (the title is the commit message).

---

## 2026-10-02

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
