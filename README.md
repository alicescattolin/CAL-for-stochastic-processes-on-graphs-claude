# CAL for stochastic processes on graphs

Simulation study for the Graph Ornstein-Uhlenbeck (GrOU) process with unknown graph
topology, estimated with the constrained adaptive lasso (CAL) on martingale estimating
functions.

## Layout

| Folder | Content |
|---|---|
| `functions/` | R functions: GrOU model, CAL/ADMM, CV, plots |
| `simulation_scripts/GrOU/` | Monte Carlo study: `cGrOU_main.R` calls `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`; `cGrOU_compare.R` (run on its own) builds one table across the saved fits |
| `simulation_scripts/graph/` | Graph generation (`graph_sim.R`) and adjacency matrices `W_*.csv` |
| `results/` | Outputs (not tracked by git) |
| `notes/` | Working notes |
| `profiling/` | Profiling output (not tracked by git) |
| `hpc/` | Slurm job script and package installer for running on a cluster |

## Run

Open the folder as the working directory (paths use `here::here()`, anchored at the
repository root) and run `simulation_scripts/GrOU/cGrOU_main.R`. All settings are at the top
of that file.

## Running on a cluster (Slurm)

The study runs non-interactively on one node, with one R worker per CPU.

1. **Get the code** on the cluster: `git clone <repository url>` and `cd` into it.
2. **Copy the input data**, because `results/` is not in git. For 20 nodes and `Tsec = 1000`, copy into `results/GrOU/nodes20_s70/Tsec1000/`:
   `setting_info.RData`, `D1000_sampling_info.rds`, `D1000_rep10_ysampled.rds`.
   Alternatively set `run_sim=TRUE` to simulate there (about 5 GB of memory per replicate).
3. **Install the R packages** once: load R (`module spider R` lists the versions), then `Rscript hpc/install_packages.R`.
4. **Check the lines marked `ADAPT`** in `hpc/run_cGrOU.sh` (partition, time limit, R module).
5. **Submit** from the root of the repository:

```sh
mkdir -p logs
sbatch hpc/run_cGrOU.sh                                  # settings as in cGrOU_main.R
sbatch hpc/run_cGrOU.sh n.obs.stima.grid=5000            # override a setting
for n in 1000 5000 10000; do sbatch hpc/run_cGrOU.sh n.obs.stima.grid=$n; done   # one job per sample size
```

6. **Follow the job**: `squeue -u $USER`, and `tail -f logs/cGrOU_<jobid>.out` prints one line per finished replicate.

Notes:

- Settings of the sections WHAT TO RUN and FIT of `cGrOU_main.R` can be given as `name=value`. Model and simulation settings (`Tsec`, `d`, `B`, ...) cannot.
- The number of workers is the number of CPUs of the job (`--cpus-per-task`), at most one per replicate.
- Each replicate is saved as soon as it finishes. If a job is killed at the time limit, submit it again with the same arguments: it continues with the missing replicates. Resuming with different settings stops with an error; use `restart_fit=TRUE` to start from scratch.

Changes are logged in [CHANGELOG.md](CHANGELOG.md).
