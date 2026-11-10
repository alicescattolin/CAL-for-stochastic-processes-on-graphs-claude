#!/bin/sh
#
# Slurm job for the GrOU Monte Carlo study (single node, one R worker per CPU).
#
# Submit from the root of the repository:
#
#   mkdir -p logs
#   sbatch hpc/run_cGrOU.sh                               # settings as in cGrOU_main.R
#   sbatch hpc/run_cGrOU.sh n.obs.stima.grid=5000         # override settings (see cGrOU_main.R)
#
#   # one job per sample size, running at the same time:
#   for n in 1000 5000 10000; do sbatch hpc/run_cGrOU.sh n.obs.stima.grid=$n; done
#
# If a job is killed at the time limit, submit it again with the same arguments: it
# continues from the replicates already saved (restart_fit = FALSE in cGrOU_main.R).
#
# Before the first run (see README.md, section "Running on a cluster"):
#   - copy the input data to results/GrOU/nodes<d>_<graph_tag>/Tsec<Tsec>/ (results/ is not in git)
#   - install the R packages in your personal library
#   - check the three lines marked ADAPT below

#SBATCH --job-name=cGrOU
#SBATCH --partition=shared-cpu          # ADAPT: shared-cpu (max 12 h) or public-cpu (max 4 days)
#SBATCH --time=06:00:00                 # ADAPT: wall-time limit
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10              # one worker per replicate fitted in parallel
#SBATCH --mem-per-cpu=3000              # MB per CPU
#SBATCH --output=logs/%x_%j.out         # the logs/ folder must exist before sbatch

# ADAPT: R version available on the cluster (`module spider R` lists them)
module load GCC/11.3.0 OpenMPI/4.1.4 R/4.2.1

# one thread per R worker: the parallelism is over replicates, not inside the linear algebra
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"

echo "Job $SLURM_JOB_ID on $(hostname), $SLURM_CPUS_PER_TASK CPUs, started $(date)"
echo "Code version: $(git rev-parse --short HEAD 2>/dev/null)"

srun Rscript simulation_scripts/GrOU/cGrOU_main.R "$@"

echo "Finished $(date)"
