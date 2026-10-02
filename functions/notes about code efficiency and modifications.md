In this notebook, I will keep track of the code modifications and the efficiency of the functions.
More details on the simulation results can be found in [[notes about simulations results]].

# tips to run long simulations

- if use multiple computers:
	- set a different seed number for each computer
	- save the results every 10 replicates
	- check exit number : if the `optim()` does not find a solution, make sure it keeps running the loop
- if use HCP, I should send the each replicate to different courses
	 (a) set it up in the R script ([https://cran.r-project.org/web/views/HighPerformanceComputing.html](https://cran.r-project.org/web/views/HighPerformanceComputing.html));
	 (b) send different scripts

# GrOU functions
## profiling `constrained_mef`

**Date**: 29/09/2026

![[Pasted image 20260629113119.png]]

-  improve algebra:
- add stopping criteria

#### profiling `cal_mef_admm`
- `cal_mef_admm_profile_30092026_111700`
- add stopping criteria in `mef_gauss_newton` + start gamma from `gamma_adapt`
  `cal_mef_admm_profile_30092026_122600`
- use sparse Matrix for `crossprod(R, IC + DI)`
  `cal_mef_admm_profile_30092026_123100`

## profiling `cv_cal_mef`

- [ ]  **why does `cv_cal_mef` work so slow?!?** understand how the cv execution time varies increasing the grid and number of folds
