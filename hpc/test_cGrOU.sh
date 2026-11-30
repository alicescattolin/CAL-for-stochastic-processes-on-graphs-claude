#!/bin/sh
#
# Small test of the whole GrOU pipeline on the cluster: simulation, fit and plots.
# Run it once before the real jobs (hpc/run_cGrOU.sh). Submit from the root of the repository:
#
#   mkdir -p logs
#   sbatch hpc/test_cGrOU.sh
#   tail -f logs/cGrOU_test_<jobid>.out
#
# Design (everything else as in cGrOU_main.R):
#   - simulates the 50 paths of the s88 network (Delta = 1; a few seconds) -> needs no input data
#   - fits 2 replicates in parallel on 2 CPUs: CAL with cross-validation over 2 lambda values,
#     rho_adapt = 1, n.obs.stima = 1000, no step control (step_control = FALSE)
#   - summary tables and plots
# Everything is written to results_test/, never to results/. Delete it when done:
#   rm -rf results_test
#
# The last line of the log says TEST PASSED or TEST FAILED.

#SBATCH --job-name=cGrOU_test
#SBATCH --partition=shared-cpu          # ADAPT: same partition as hpc/run_cGrOU.sh
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2               # 2 workers: also tests the parallel fit
#SBATCH --mem-per-cpu=3000              # MB per CPU
#SBATCH --output=logs/%x_%j.out         # the logs/ folder must exist before sbatch
#SBATCH --mail-user=alice.scattolin@unige.ch

cd "$SLURM_SUBMIT_DIR" || exit 1
. hpc/env.sh

echo "Job $SLURM_JOB_ID on $(hostname), $SLURM_CPUS_PER_TASK CPUs, started $(date)"
echo "Code version: $(git rev-parse --short HEAD 2>/dev/null)"
echo "R: $(Rscript --version 2>&1)"

out=results_test/GrOU/nodes20_s88/Tsec10000
rm -rf results_test                     # start from a clean folder every time

Rscript simulation_scripts/GrOU/cGrOU_main.R \
  results_dir=results_test \
  run_sim=TRUE run_fit=TRUE run_plot=TRUE \
  fit_method=cal_cv adapt_weights=mef \
  "lambda_grid=c(1e-4,1e-3)" rho_adapt_grid=1 \
  step_control=FALSE \
  Bstima=2 n.obs.stima.grid=1000 \
  parallel=TRUE restart_fit=TRUE
status=$?

# ---- check the outputs -------------------------------------------------------
echo
echo "R exit status: $status"
echo "Files written:"
ls -l "$out" "$out/plots" 2>/dev/null

n_fit=$(ls "$out"/*_CALcv_*.rds 2>/dev/null | wc -l)
n_csv=$(ls "$out"/*_summary.csv "$out"/*_selected.csv 2>/dev/null | wc -l)
n_pdf=$(ls "$out"/plots/*.pdf 2>/dev/null | wc -l)
n_ckp=$(ls -d "$out"/*_checkpoint* 2>/dev/null | wc -l)

# fits that failed are stored as NA and reported by cGrOU_plot.R
n_failed=$(grep -o "Failed fits (stored as NA): *[0-9]*" logs/cGrOU_test_"$SLURM_JOB_ID".out 2>/dev/null \
           | grep -o "[0-9]*$" | tail -1)
n_failed=${n_failed:-0}

echo "fit files: $n_fit (expected 1), tables: $n_csv (expected 2), plots: $n_pdf (expected 3)," \
     "leftover checkpoints: $n_ckp (expected 0), failed fits: $n_failed (expected 0)"
[ "$n_failed" -gt 0 ] && \
  echo "Error message of the failed fits:" && \
  Rscript -e 'f <- readRDS(Sys.glob("'"$out"'/*_CALcv_*.rds")[1]); for (x in f$fits) if (!is.null(x$fit$error)) cat(" ", x$fit$error, "\n")'

echo "Finished $(date)"
if [ "$status" -eq 0 ] && [ "$n_fit" -eq 1 ] && [ "$n_csv" -eq 2 ] && [ "$n_pdf" -ge 3 ] && [ "$n_ckp" -eq 0 ] \
   && [ "$n_failed" -eq 0 ]; then
  echo "TEST PASSED"
else
  echo "TEST FAILED"
  exit 1
fi
