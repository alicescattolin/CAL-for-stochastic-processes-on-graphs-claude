#!/bin/sh
#
# Slurm job for the GrOU Monte Carlo study (single node, one R worker per CPU).
# Run hpc/test_cGrOU.sh first, to check that everything works on the cluster.
#
# Submit from the root of the repository:
#
#   sbatch hpc/run_cGrOU.sh                               # settings as in cGrOU_main.R
#   sbatch hpc/run_cGrOU.sh n.obs.stima.grid=5000         # override settings (see cGrOU_main.R)
#
#   # one job per sample size, running at the same time:
#   for n in 1000 5000 10000; do sbatch hpc/run_cGrOU.sh n.obs.stima.grid=$n; done
#
# If a job is killed at the time limit, submit it again with the same arguments and
# restart_fit=FALSE: it continues from the replicates already saved.
#
# Before the first run (see README.md, section "Running on a cluster"):
#   - the input data must be in results/GrOU/nodes<d>_<graph_tag>/Tsec<Tsec>/ (results/ is not
#     in git): copy it, or simulate it once with  sbatch hpc/run_cGrOU.sh run_sim=TRUE run_fit=FALSE run_plot=FALSE
#   - install the R packages in your personal library
#   - check the lines marked ADAPT below and in hpc/env.sh

#SBATCH --job-name=cGrOU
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
# --cpus-per-task, and all the R workers would share a single CPU
Rscript simulation_scripts/GrOU/cGrOU_main.R "$@"
status=$?

echo "Finished $(date), exit status $status"
exit $status
