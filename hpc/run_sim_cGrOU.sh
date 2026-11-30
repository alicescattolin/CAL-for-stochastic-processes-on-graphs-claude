#!/bin/sh
#
# Slurm job: simulate the GrOU paths only (no fit, no plots).
# The number of paths is B in cGrOU_main.R (it cannot be set on the command line).
# Run it once, before hpc/run_fit_cGrOU.sh. Submit from the root of the repository:
#
#   sbatch hpc/run_sim_cGrOU.sh
#
#   # simulation, then the fits as soon as it has finished (see hpc/run_fit_cGrOU.sh):
#   jid=$(sbatch --parsable hpc/run_sim_cGrOU.sh)
#   for n in 1000 5000 10000; do
#     sbatch --dependency=afterok:$jid hpc/run_fit_cGrOU.sh n.obs.stima.grid=$n
#   done
#
# Extra arguments are passed on to cGrOU_main.R (e.g. results_dir=results_test).
# Do not run several simulation jobs on the same results folder at the same time:
# they all write the same data file.

#SBATCH --job-name=cGrOU_sim
#SBATCH --partition=shared-cpu          # ADAPT: same partition as hpc/run_cGrOU.sh
#SBATCH --time=00:30:00                 # 50 paths take a few seconds
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1               # the simulation is sequential
#SBATCH --mem-per-cpu=6000              # MB: all the sampled paths are held in memory
#SBATCH --output=logs/%x_%j.out         # the logs/ folder must exist before sbatch

cd "$SLURM_SUBMIT_DIR" || exit 1
. hpc/env.sh

echo "Job $SLURM_JOB_ID on $(hostname), $SLURM_CPUS_PER_TASK CPUs, started $(date)"
echo "Code version: $(git rev-parse --short HEAD 2>/dev/null)"
echo "Arguments: $*"

# arguments given to sbatch come last, so they override these
Rscript simulation_scripts/GrOU/cGrOU_main.R \
  run_sim=TRUE run_fit=FALSE run_plot=FALSE "$@"
status=$?

echo "Finished $(date), exit status $status"
exit $status
