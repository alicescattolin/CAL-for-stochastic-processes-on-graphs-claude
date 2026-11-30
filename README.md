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
