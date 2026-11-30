# Environment shared by all the job scripts in hpc/ (sourced, not submitted).
# Also source it by hand before installing the packages:
#
#   source hpc/env.sh && Rscript hpc/install_packages.R

# ADAPT: R version available on the cluster (`module spider R` lists them, and the line to
# load one). Use the same R module for the package installation and for the jobs.
module load GCC/11.3.0 OpenMPI/4.1.4 R/4.2.1

# one thread per R worker: the parallelism is over replicates, not inside the linear algebra
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
