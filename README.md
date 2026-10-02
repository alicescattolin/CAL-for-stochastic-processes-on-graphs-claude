# CAL for stochastic processes on graphs

Simulation study for the Graph Ornstein-Uhlenbeck (GrOU) process with unknown graph
topology, estimated with the constrained adaptive lasso (CAL) on martingale estimating
functions.

## Layout

| Folder | Content |
|---|---|
| `functions/` | R functions: GrOU model, CAL/ADMM, CV, plots |
| `simulation_scripts/GrOU/` | Monte Carlo study: `cGrOU_main.R` calls `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R` |
| `simulation_scripts/graph/` | Graph generation (`graph_sim.R`) and adjacency matrices `W_*.csv` |
| `results/` | Outputs (not tracked by git) |
| `notes/` | Working notes |
| `profiling/` | Profiling output (not tracked by git) |

## Run

Open the folder as the working directory (paths use `here::here()`, anchored at the
repository root) and run `simulation_scripts/GrOU/cGrOU_main.R`. All settings are at the top
of that file.

Changes are logged in [CHANGELOG.md](CHANGELOG.md).
