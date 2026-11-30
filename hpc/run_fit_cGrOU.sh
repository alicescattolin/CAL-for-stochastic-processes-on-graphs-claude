#!/bin/sh
#
# Slurm job: fit and plots on paths already simulated (hpc/run_sim_cGrOU.sh), no simulation.
# Submit from the root of the repository:
#
#   sbatch hpc/run_fit_cGrOU.sh                                # settings as in cGrOU_main.R
#   sbatch hpc/run_fit_cGrOU.sh fit_method=mef Bstima=100 n.obs.stima.grid=5000
#
#   # one job per sample size, running at the same time:
#   for n in 1000 5000 10000; do
#     sbatch hpc/run_fit_cGrOU.sh fit_method=mef Bstima=100 n.obs.stima.grid=$n
#   done
#
# To start right after the simulation, add  --dependency=afterok:<jobid of run_sim_cGrOU.sh>
# to sbatch (see hpc/run_sim_cGrOU.sh).
#
# If a job is killed at the time limit, submit it again with the same arguments and
# restart_fit=FALSE: it continues from the replicates already saved.

#SBATCH --job-name=cGrOU_fit
#SBATCH --partition=shared-cpu          # ADAPT: shared-cpu (max 12 h) or public-cpu (max 4 days)
#SBATCH --time=06:00:00                 # ADAPT: wall-time limit
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10              # one worker per replicate fitted in parallel
#SBATCH --mem-per-cpu=3000              # MB per CPU
#SBATCH --output=logs/%x_%j.out         # the logs/ folder must exist before sbatch

cd "$SLURM_SUBMIT_DIR" || exit 1
. hpc/env.sh

echo "Job $SLURM_JOB_ID on $(hostname), $SLURM_CPUS_PER_TASK CPUs, started $(date)"
echo "Code version: $(git rev-parse --short HEAD 2>/dev/null)"
echo "Arguments: $*"

# Rscript is started directly (not with srun): since Slurm 22.05 srun does not inherit
# --cpus-per-task, and all the R workers would share a single CPU.
# Arguments given to sbatch come last, so they override these.
Rscript simulation_scripts/GrOU/cGrOU_main.R \
  run_sim=FALSE run_fit=TRUE run_plot=TRUE "$@"
status=$?

echo "Finished $(date), exit status $status"
exit $status
