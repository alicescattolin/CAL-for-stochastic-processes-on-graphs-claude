# Changelog

Log of code changes for the GrOU / GVAR / CAL simulation studies. Newest entry first.
Each entry corresponds to one git commit (the title is the commit message).

---

## 2026-12-02

### 27. GVAR Monte Carlo study: `GVAR_fit.R` and `GVAR_plots.R`, `GVAR_main.R` completed

Files: `simulation_scripts/GVAR/GVAR_fit.R` (new), `GVAR_plots.R` (new), `GVAR_main.R`, `GVAR_sim.R`.

Same structure as the cGrOU study: `GVAR_main.R` holds all the settings and calls `GVAR_sim.R`, `GVAR_fit.R`, `GVAR_plots.R` for each value of `n.obs.stima.grid`. Model: `Y_t = Q Y_{t-1} + u_t`, `kappa = vec(Q) = R gamma`.

**`GVAR_fit.R`.** Four estimators, each switched on with `run_fit_ls`, `run_fit_cls`, `run_fit_lasso`, `run_fit_classo`, each saved in its own file `<out_path>/rep<Bstima>_nobs<n>_<estimator>[...].rds` (`gvar_fit_tag()`):
- `"LS"`: unconstrained least squares, `MTS::VAR(p = 1, include.mean = FALSE)` (the paths are demeaned).
- `"CLS"`: constrained least squares, `VAR_linfit2(..., Sigma_u_inv = diag(d), version = 2)`.
- `"lasso"`: unconstrained lasso on the `d^2` entries, `glmnet::cv.glmnet()` with glmnet's own lambda path, `intercept = FALSE`, blocked CV (`lasso_nfolds` contiguous blocks of time, the `d` equations of one time point in the same fold); final fit = full-sample path at `lambda.min`.
- `"CALcv"`: `cv_VAR_CAL_LS()` over (`log10_lambda_grid`, `rho_adapt_grid`), then `fit_VAR_CAL_LS()` on the whole replicate at the selected pair. `adapt_weights`: `"ls"` (constrained LS weights), `"gamma0"` (oracle), `"none"` (`rho_adapt = 0`). `sign_constraint`, `admm_solver`, `rho_admm` (`"auto"` by default), `maxiter.cal`, `abstol.cal`, `reltol.cal`. CV folds as in cGrOU: `min_train = n / 2`, `k = n / 10` (5 folds) unless `cv_min_train`, `cv_k` are set. With a single (lambda, rho_adapt) the CV is skipped.
- Every file: `kappahat` (d^2 x Bstima), `gammahat` (q x Bstima, constrained estimators), `fits`, per-replicate `times`, `time_avg`, `meta` (settings, workers, `elapsed_total`, `sessionInfo()`). `lasso` adds `best_lambda`, `lambda_1se`; `CALcv` adds `best_lambda`, `best_rho_adapt`, `niter`, `converged`, `rho_admm`, `elapsed_cv`, `elapsed_fit`. ADMM residual histories only with `save_full_fits = TRUE`.
- Replicates run through `run_mc_fits()` (from `GrOU_functions_reorganized.R`): `future::multisession` with `n_workers` (Slurm CPUs if set), per-replicate checkpoints and `restart_fit` as in `cGrOU_fit.R`, progress line per replicate in batch runs. A failed replicate is stored as NA. Warnings if a final CAL fit reaches `maxiter.cal` or the selected lambda is at an end of the grid.

**`GVAR_plots.R`.** Same plots and aesthetics as `cGrOU_plot.R` (`box_gammahat()`, `box_gammahat_lambda()`, `pmat2_zeroes()`, `grou_summary()`, `support_recovery_rates()`), with the estimators in place of the grid points. Reads the files of the current settings and skips the estimators without one (`plot_estimators` chooses which).
- Per estimator: boxplots of gammahat and thetahat (network, momentum), and the zero-pattern plot for `lasso` and `CALcv`. For `LS` and `lasso`, gammahat is the projection of kappahat on span(R); thetahat comes from `mat_to_par()`. The subtitle is `n.obs`, `n.rep` (the "Delta" of the GrOU plots is dropped).
- Across estimators: thetahat, squared error `||kappahat - kappa0||^2` per replicate, and gammahat if `q <= 30`.
- Tables: `<summary_tag>_summary.csv` (one row per estimator: bias / MSE of theta, MSE of gamma and kappa, support recovery, ADMM iterations and share at `maxiter`, time), `<summary_tag>_time.csv` (mean / median / max time per replicate, CV and final fit apart for CAL), `<CAL tag>_selected.csv`, `<CAL tag>_cv.csv` and `_cv_curve.pdf` (mean CV error over the grid, how often each pair was selected), `<lasso tag>_selected.csv`.

**`GVAR_main.R`.**
- Calls `GVAR_fit.R` and `GVAR_plots.R` (was `cGrOU_fit.R`, `cGrOU_plot.R`); command-line overrides `name=value` for the sections WHAT TO RUN and FIT (unknown names stop with an error), new `results_dir`.
- Output folder `results/GVAR/<graph>/nT<nT>/`, as the default of `GVAR_sim.R`.
- New settings: `lambda_grid_lasso`, `lasso_nfolds`, `log10_lambda_grid` (log10 scale, `seq(-1, 4, length.out = 11)`), `adapt_weights`, `sign_constraint`, `admm_solver`, `weight_eps`, `plot_estimators`, computation settings as in `cGrOU_main.R`. Removed the cGrOU-specific settings and comments (`step_control`, `scale_by_n`, MEF).
- Bugs fixed: `fit_fit_cls` (typo of `run_fit_cls`); `Bstima = 50` with `B = 10` replicates (now `Bstima <- B`); two conflicting `lambda_grid` definitions; `GVAR_fit.R` read the list of paths instead of its `$y_sim` element.

**`GVAR_sim.R`.** `byrow = nT` replaced by `byrow = TRUE` in the demeaning (same result).

**Checks** (d = 20, s88 network, nT = 10000; cloud test machine)
- Full runs of `GVAR_main.R` (simulation, all four fits, plots): `n.obs.stima.grid = c(300, 500)`, 3 replicates, 2 parallel workers, 1 min 49 s; `n.obs.stima = 500` with 4 replicates; plots only; CAL only with `adapt_weights = "none"`, `sign_constraint = "nonneg"`, sequential; a single (lambda, rho_adapt) (CV skipped). All tables and 13 plots per sample size written, no errors.
- Squared error of Qhat, n.obs.stima = 500, 4 replicates: LS 0.55, CLS 0.50, lasso 0.19, CALcv 0.13. n.obs.stima = 1000: true zeros set exactly to 0 by CALcv ~296 / 330, lasso ~237 / 330.
- Time per replicate (one CPU): n.obs.stima = 1000: LS 0.6 s, CLS 1.9 s, lasso 7 s, CALcv 23 s; 5000: 0.6 s, 6.4 s, 57 s, 98 s.
- At n.obs.stima = 5000 the CV curve is flat and selected lambda = 0.1 (lower end of the grid) with rho_adapt = 2: the grid is not tuned for the larger samples.

**Requirements.** `MTS`, `glmnet`, `tsDyn`, `fastmatrix` (and `ADMM` for `admm_solver = "WD"`) are not in `hpc/install_packages.R`. `Xcov` is dense, `d (n - 1) x d^2` (640 MB at n = 10000, per worker, plus copies in the CV).

---

### 26. `GVAR_functions.R`: `cv_VAR_CAL_LS()` and `fit_VAR_CAL_LS()`, adaptive constrained lasso for a VAR(1)

Files: `functions/GVAR_functions.R`.

VAR(1) in regression form: `ybold = Xcov kappa`, `ybold = vec(Y_2, ..., Y_nT)`, `Xcov = Z' (x) I_d`, `Z = (Y_1, ..., Y_{nT-1})`, `kappa = vec(Q) = R gamma`. `Y` is `d x nT`.

- `cv_VAR_CAL_LS(Y, R, lambda_grid, rho_adapt_grid, weights, weight_eps, rho_admm, min_train, k, step, window, gap, sign_constraint, solver, ...)` (written as `fit_VAR_CAL_LS()`, renamed): leave-k-out future CV (`leave_k_out_future_splits()`), done by `cv_cal_ls_admm()`. The splits are in time points; equation `t` is rows `((t-2) d + 1):((t-1) d)`. Training uses the equations whose response and lag are both in the training block (matters for `window = "sliding"`); testing predicts every test time point one step ahead from the observed `Y_{t-1}`. Output: that of `cv_cal_ls_admm()` plus `time_splits`.
  Fixed in the first version: duplicated argument `loss_fn` (the whole file did not parse); `Z = Y[1:(nT-1), ]` took rows instead of time points; `R` applied twice (`A = Xcov %*% R` with `D = R`); `cal_ls_admm` and `weights_eps` typos; the `weights == 0` check (fails on `NULL` and on vectors in R >= 4.3); time splits passed as row indices. New: `Y <- as.matrix(Y)`, `min_train >= 2` check, header.
- `fit_VAR_CAL_LS(Y, R, lambda, rho_adapt, weights, weight_eps, rho_admm, sign_constraint, solver, abstol, reltol, maxiter)` (new): the same problem at one (lambda, rho_adapt) on the whole sample, for the final fit. `lambda` on the natural scale (`best_lambda` of the CV). `weights = NULL`: constrained LS estimate on the same sample. Returns `gamma`, `kappa` (the ADMM copy of `R gamma`, exact zeros), `Q`, `weights`, `w`, `niter`, `converged`, `r_norm`, `s_norm`, `rho_admm`, `elapsed`.
- `gvar_fit_tag()` (new): file tag of a GVAR fit, e.g. `rep10_nobs1000_CALcv_wLS_loglamm1-4_rho0p5-2` (+ `_nonneg`, + `_WD`).
- Removed `g()` and `g_prox()`: they clashed with the functions of the same name in `CAL_LS_functions.R` (whichever file was sourced last won) and `g_prox()` used an undefined `thres_L1`.

**Checks** (5-node network, `nT = 400`; 20-node s88 network)
- `fit_VAR_CAL_LS()` with lambda ~ 0, `rho_adapt = 0` = constrained LS of `VAR_linfit2()` (max abs difference 1e-6).
- Fit on the training block of a fold reproduces the CV error of that fold (`"weighted"`: relative difference <= 1e-7; `"nonneg"`: equal).
- Row mapping: test rows = `Y[, test times]`, lags = `Y[, test times - 1]`; expanding and sliding windows with gap.
- With the selected (lambda, rho_adapt): exact zero pattern recovered (14 / 14 zeros, 5 nodes), `max |Qhat - Q|` 0.03.

---

### 25. `cv_cal_ls_admm()`: CV of the constrained adaptive lasso over (lambda, rho_adapt); new ADMM solver `admm_genlasso_w()`

Files: `functions/CAL_LS_functions.R`.

**`admm.genlasso.cv()` rewritten and renamed `cv_cal_ls_admm()`.** Problem `1/2 ||b - A D gamma||^2 + lambda ||W D gamma||_1` (optionally `D gamma >= 0`), `W = diag((|weights| + weight_eps)^(-rho_adapt))`; (lambda, rho_adapt) selected jointly. Structure and output as `cv_cal_mef()`.
- Arguments: `lambda_grid` (log10 scale), `rho_adapt_grid`, `weights` (NULL: constrained LS on each training set; if it fails, the fold has no weighting, with a warning), `weight_eps`, `rho_admm` (number or `"auto"` = `sum((A D)_train^2) / sum(D^2)` per fold), `nfolds` or `splits` (list of `train_idx` / `test_idx`, e.g. from `leave_k_out_future_splits()`), `sign_constraint` (`"none"` default / `"nonneg"`, checked), `solver`, `abstol`, `reltol` (default 1e-4), `maxiter`, `loss_fn` (default `my.mse`), `verbose`. `foldid` and `alpha` removed. Messages if `nfolds > n`; stops if every fit fails.
- Output: `lambda_grid`, `rho_adapt_grid`, `param_grid`, `errors` (fold, lambda, rho_adapt, error), `summary` (mean_error, se_error, n_valid), `best_lambda`, `best_rho_adapt` (natural scale), `splits`, `sign_constraint`, `solver`, `rho_admm` (per fold), `r_norm` / `s_norm` (`[[fold]][[rho_adapt]][[lambda]]`). No refit.
- Fixed with respect to `admm.genlasso.cv()`: the returned coefficients were those of the last fold and the largest lambda, not of the selected lambda; a sparse `D` (`build_basis_nemo()`) failed in `ADMM::admm.genlasso` (`is.matrix` check); `foldid` with a number of folds different from `nfolds` gave `NaN` CV errors or ignored folds; the non-negative fit computed the CV loss from `x` instead of the feasible `z`.
- `solver = "weighted"` (default): `admm_genlasso_w()`; `A'A`, `A'b` and the Cholesky factor computed once per fold and reused over the grid. `solver = "WD"`: the penalty matrix `W %*% D` in `ADMM::admm.genlasso()` / `admm_genlasso_pos()`, as before.

**`admm_genlasso_w()` (new).** ADMM for `1/2 ||b - A x||^2 + lambda sum_i w_i |(D x)_i|` (optionally `D x >= 0`) with the splitting `z = D x`: the weights enter only the z-update as a threshold `lambda w_i / rho`, so the x-update matrix `A'A + rho D'D` does not depend on them. Same estimator as `W %*% D`, but with least-squares weights the entries of `W` span up to 12 orders of magnitude (rho_adapt = 2), the `W %*% D` splitting is ill conditioned and no single `rho` makes it converge. Returns `x`, `z` (exact zeros), `u`, `niter`, `converged`, `r_norm`, `s_norm`; optional precomputed `AtA`, `Atb`, `Qchol`.

**`admm_genlasso_pos()`.** Output `converged` and a warning at `maxiter`; `D %*% x` computed once per iteration; `x_old` and `alpha` removed; stopping tolerances with the right dimensions (`eps_pri` with `sqrt(nrow(D))`, `eps_dual` with `sqrt(ncol(D))`, were swapped).

`my.mse()` moved up with the other loss functions; file header.

**Effect on existing results.** Calls of `admm.genlasso.cv()` must be renamed and adapted (none in the repository). The CAL estimates themselves do not depend on the solver.

**Checks**
- `admm_genlasso_pos()`: KKT conditions at convergence (stationarity <= 7e-5, `Dx = z` <= 3e-4, dual = lambda on the support); `D = I`: equal to a non-negative lasso by coordinate descent (5e-7).
- `admm_genlasso_w()` vs the `W %*% D` splitting run to convergence (60000 iterations), 20-node VAR, n = 1000: max abs difference <= 7e-5, rho_adapt 0.5 to 2, with 38 to 335 iterations at one automatic `rho`; the `W %*% D` splitting at rho_adapt >= 1 did not converge in 1000 iterations for any `rho` in 0.16 to 2000.
- `cv_cal_ls_admm()`: hand-recomputed CV cells equal the stored errors (both solvers, both sign constraints, random folds and future splits); `rho_adapt_grid = 0` reproduces the non-adaptive CV; invalid `splits`, `solver`, `rho_admm`, `sign_constraint`, `weights` stop with an error.
- CV of a 20-node VAR, n = 1000, 11 lambda x 3 rho_adapt: 458 s with `"WD"` (most fits at `maxiter`), 22 s with `"weighted"`.

---

## 2026-11-30

### 24. `step_control` on the MEF criterion; `cgrou_mef_tools()`, `curvature = "exact" / "H"`

Files: `functions/GrOU_functions_reorganized.R` (`gamma_update()` rewritten, new `cgrou_mef_tools()` replacing `cgrou_ls_tools()`, `mef_gauss_newton()`, `cal_mef_admm()`, `cv_cal_mef()`, `bic_cal_mef()`, `grou_fit_tag()`), `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `cGrOU_plot.R`, `cGrOU_compare.R`.

**Problem.** `step_control = TRUE` minimised a different criterion (least squares `S`, lambda scaled by `n - 1`) with a separate code path, while `step_control = FALSE` minimised `0.5 ||G_n||^2` through `gamma_update()`. The two were different estimators, and `mef_gauss_newton()` and `cal_mef_admm()` did not use the same curvature with `step_control = TRUE`.

**Now.** The criterion is always `0.5 ||G_n||^2` (+ penalty); `step_control` only decides how the step is taken. Every gamma-step comes from `gamma_update()`.
- `cgrou_mef_tools(Y, R, R_sparse, vec.r, Delta, jacobian)`: `Q`, `Phi`, `G` (estimating function, exact or first-order according to `jacobian`), `J` (its Jacobian, `compute_jac_mat(compute = jacobian)`), `H` (approximation without the residual term), `crit` = `0.5 ||G||^2`, `S` (monitoring only), `state(gamma)`, `curv(state, curvature)`. All include `vec.r` and `R_sparse`.
- New argument `curvature = c("exact", "H")` in `mef_gauss_newton()`, `cal_mef_admm()`, `cv_cal_mef()`, `bic_cal_mef()`: the matrix `K` of `(K'K + rho R'R) p = -(K'G_n + rho R'(R gamma - z + u))`. `"H"` is used in both sides (J is never computed): same unpenalised estimator (`G_n = 0`), but with `lambda > 0` the fixed point solves `H'G_n + rho R'u = 0`, so the penalised estimate differs from `"exact"`, and the direction need not decrease `||G_n||^2`.
- `gamma_update(st, K, tools, R, RtR, z_k, u_k, rho, damping, step_control, ...)`: the one function that updates gamma, in both `mef_gauss_newton()` and `cal_mef_admm()`. New signature: it takes the current state (`tools$state(gamma_k)`), the curvature `K` and the tools, and returns the state at the new gamma (`$state`, `$gamma`, `$t`, `$mu`, `$ok`, `$lhs_eig_val`).
  - Direction: `(K'K + rho R'R + mu I) p = -(K'G_k + rho R'(R gamma_k - z_k + u_k))`, Cholesky. The damping `mu` is now a proper Levenberg-Marquardt term (the step is shrunk towards `gamma_k`; before, gamma was shrunk towards 0). With `damping = 0`, a failed Cholesky now raises the damping to `1e-10 * mean(diag)` instead of staying at 0. Pseudo-inverse fallback now on `p` instead of on `gamma`.
  - `step_control = FALSE`: full step. `TRUE`: Armijo backtracking on `A = 0.5 ||G_n||^2 + rho/2 ||R gamma - z + u||^2` (trials only need `G_n`), one quadratic refinement, and Levenberg-Marquardt retries (`mu = max(damping, 1e-4 s)`, then `x lm_growth`, `lm_tries` times) before keeping gamma (`ok = FALSE`).
- `mef_gauss_newton()`: `gamma_init` for both settings; new outputs `stop_reason` (`"step"`, `"gain"`, `"no_descent"`, `"maxiter"`), `criterion` (`0.5 ||G_n||^2`), `S`, `G_norm` (was `grad_norm`), `lm_damping`. Warns when no step decreases `||G_n||^2` without `G_n` being (close to) 0, and when `S` at the end exceeds `S` at the start (possible spurious root: step control on `||G_n||^2` does not prevent it).
- `cal_mef_admm()`: `scale_by_n = TRUE` always uses `lambda * (nT - 1)^2`; `rho = "auto"` = `trace(K'K) / trace(R'R)`; `rho_range` relative to that (step control only). New outputs `curvature`, `S`, `lm_damping`.
- `grou_fit_tag()`: new argument `curvature`; suffixes `"_ctrlG"` (step control) and `"_curvH"`. `"_stepctrl"` files are the old least-squares fits; `cGrOU_compare.R` keeps scaling their lambda by `n - 1`.

**Effect on existing results.** `step_control = FALSE` with `curvature = "exact"` reproduces the previous fits (checked below). `step_control = TRUE` is a different estimator from the old one: the lambda grids tuned for it (`cGrOU_main.R`, `GVAR_main.R`, `fMRI_compare_one_session.R`) are on the old scale and need re-tuning.

**Checks** (4-node ring, shared diagonal + 8 free edges, 2000 observations from `c_grou_sim_sampled()`, `Delta` = 0.1 and 1, `vec.r` = 0 and 0.5 I; max abs difference)
- `mef_gauss_newton(FALSE, "exact")` vs previous code: <= 5e-10. `cal_mef_admm(FALSE, "exact")` vs previous code (lambda = 1e-3 and 1e-6, scale_by_n): <= 6e-11, same zero pattern.
- `step_control = TRUE, "exact"` vs `FALSE`: same estimates (<= 1.4e-9 in ADMM), fewer ADMM iterations at `Delta = 1` (51 vs 94, 35 vs 42).
- `curvature = "H"`, unpenalised: same root, but the step rule stops it at `||G_n||` ~ 1e-2 (Delta = 1), 7e-5 from the exact root. Penalised: differs by 6e-3 (Delta 0.1) to 3e-2 (Delta 1), as expected; with `vec.r != 0`, `Delta = 1` the full-step version did not converge in 3000 iterations, and the controlled one needed 437 iterations (11 s) with failed steps.
- `Delta = 3`: `step_control = FALSE, "H"` breaks down (non-finite `expm`), `TRUE, "H"` converges; `"exact"` converges with both.
- `cv_cal_mef()` and `bic_cal_mef()` run with `step_control = TRUE, curvature = "H"`.

---

## 2026-11-20

### 23. `constrained_mef()`, `compute_jac_mat()`: exact derivative of the matrix exponential

Files: `functions/GrOU_functions_reorganized.R` (`constrained_mef()`, `compute_jac_mat()`, `d_loss_mef_constrained()`; `expm_frechet()` and the new `expm_frechet2()` moved to the top of the estimation section).

**Problem.** `constrained_mef()` and `compute_jac_mat()` used the first-order rule `dPhi/dgamma_i ~ -Delta M_i Phi` (`M_i = matrix(R[, i])`, `Phi = expm(-Delta Q)`) for the derivative of the matrix exponential. The exact derivative is `-Delta L(-Delta Q; M_i)` (`L` = Frechet derivative, `expm_frechet()`). The two agree to first order in `Delta` and are equal only when `M_i` commutes with `Q`. At `Delta = 1`, the old estimating function was 25% off the gradient of the least-squares criterion `S(gamma) = 0.5 * sum_t ||Y_t - Phi Y_{t-1}||^2` (4-node ring, see Checks).

**`constrained_mef()`: new argument `frechet` (default `TRUE`).**
- `TRUE`: `G_n = Delta * R' vec(L(-Delta Q'; N))`, `N = sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}'`. This is exactly `grad S`, the same as `cgrou_ls_tools()$grad`. `fast` is ignored.
- `FALSE`: the original `G_n = Delta * R' vec(N Phi')`. `fast` keeps its meaning (matrix form or loop over t, same result).

**`compute_jac_mat()`: new option `compute = "exact"` (default); `"fast"` and `"base"` renamed `"commute_fast"` and `"commute_base"`.**
- `"exact"`: Jacobian of the exact `G_n`, written in the notation of the notes (`Sigma_{L,Delta} = I`). With `X = -Delta Q`, `R_i = matrix(R[, i])`, `dPhi/dgamma_i = -Delta M_i`, `M_i = L(X; R_i)`, and `d^2 Phi/dgamma_k dgamma_i = Delta^2 M_ki`, `M_ki = L2(X; R_i, R_k)` (`expm_frechet2()`):
  `J_n = Delta^2 { (I_q x vec(D_n))' B_2 - B_1' (C_n' x I_d) B_1 }`,
  `B_1 = [vec(M_1), ..., vec(M_q)]` (d^2 x q), `B_2` with block (i, k) = `vec(M_ik)` (q d^2 x q), `D_n = sum_t res_t Y_{t-1}'`, `C_n = sum_t Y_{t-1} Y_{t-1}'`.
  The function returns `-J_n`: `J_n` is the Jacobian of the score `-grad S`, while `constrained_mef()` is `+grad S`, so the returned matrix is the Hessian of `S` (symmetric).
  `B_2` is not built: the first term is computed through `<M_ik, D_n> = <R_k, L2(X'; D_n, R_i')>`, one `expm_frechet2()` (a 4d x 4d exponential) and one `expm_frechet()` (2d x 2d) per column of `R`, instead of q^2 / 2 second derivatives. The result is symmetrised.
- `"exact_B2"`: the same matrix with `B_2` built explicitly, as in the formula. Slow and memory-hungry (q d^2 x q); for checking `"exact"` on small examples.
- `"commute_fast"`, `"commute_base"`: the original Jacobian (first-order rule), unchanged. The old names `"fast"` and `"base"` now stop with an error (`match.arg()`).
- `d_loss_mef_constrained()`: default `compute.jac = "commute_fast"` (was `"fast"`).

**Effect on existing results.** The defaults are now the exact versions, so every call that does not set `frechet` / `compute` changes: `loss_cmef()`, `d_loss_mef_constrained()` (still with the old Jacobian, see above), `mef_gauss_newton()` and `cal_mef_admm()` with `step_control = FALSE`. The estimator (root of `G_n`) changes slightly, by `O(Delta)`; the Jacobian only changes the Newton steps. To reproduce fits computed before this entry: `frechet = FALSE` and `compute = "commute_fast"`. Fits with `step_control = TRUE` do not use either function and are unchanged.

**Speed.** `"exact"` is much slower than `"commute_fast"`: 0.84 s against 0.005 s per call with 20 nodes and q = 57; a few seconds per call is expected with q around 360. With `step_control = FALSE` the Jacobian is computed at every iteration of `mef_gauss_newton()` and `cal_mef_admm()`.

**Checks done** (R 4.5.x in Claude's workspace, functions taken from this file; 4-node ring, constant diagonal + free edges, 500 observations simulated with `c_grou_sim_sampled()`; relative max error)

| | `Delta = 0.1` | `Delta = 1` |
|---|---|---|
| `constrained_mef(frechet = TRUE)` vs numerical gradient of `S` | 4e-10 | 7e-10 |
| `constrained_mef(frechet = FALSE)` vs numerical gradient of `S` | 1.6e-2 | 0.25 |
| `constrained_mef(frechet = TRUE)` vs `cgrou_ls_tools()$grad` | 1e-14 | 4e-15 |
| `compute_jac_mat("exact")` vs numerical Jacobian of `constrained_mef()` | 1e-10 | 1e-10 |
| `compute_jac_mat("exact_B2")` vs the same | 1e-10 | 1e-10 |
| `compute_jac_mat("commute_fast")` vs the same | 4e-2 | 0.38 |

`"exact"` and `"exact_B2"` agree to 1e-16; `"exact"` with sparse `R` (`R_sparse`) gives the same matrix as with dense `R`. Not run inside `mef_gauss_newton()` / `cal_mef_admm()` or on the simulation study.

**Open points (not changed)**
- `"commute_fast"` and `"commute_base"` do not return the same matrix, contrary to their documentation. They differ in the residual term: `"commute_base"` has `-<M_i M_k Phi y, res>` (the derivative under the first-order rule), `"commute_fast"` has `+<M_i M_k' Phi y, res>`. Against a numerical Jacobian of `constrained_mef(frechet = FALSE)`: 6.5e-3 / 3.7e-2 (`"commute_fast"`) and 7.3e-4 / 5.4e-3 (`"commute_base"`) at `Delta = 0.01` / `0.1`. Already there before this entry.
- The documentation of `mef_gauss_newton()` still says that `constrained_mef()` uses `N Phi'`.
- `cal_mef_admm()` calls `compute_jac_mat()` without `vec.r`; `d_loss_mef_constrained()` passes `vec.r` by position, so it is taken as `R_sparse`.

---

## 2026-11-10

### 22. `fMRI_functions.R`: brain plot of one value per Yeo-17 network

Files: `functions/fMRI_functions.R` (new).

Surface plot of the Schaefer 2018 400-parcel / 17-network atlas (ggsegSchaefer, ggsegverse release), each parcel coloured by the value of its network, network borders outlined, layout rows = hemisphere, columns = view, with view and hemisphere titles.

- `brain_yeo_template(atlas = NULL, hemi_order, view_order, gap, eps_rel)`: geometry, computed once and reused. Reads the atlas as sf (`ggseg.formats::atlas_sf()`), takes the network from the parcel label, keeps the views that contain network parcels, merges the parcels of each network (per hemisphere and view) into one outline, and moves each hemisphere x view block into a grid cell. Before the union the parcels are enlarged by `eps_rel` x (atlas width) and the result shrunk back by the same amount: without this the small gaps between neighbouring parcels show as dots inside the network outlines.
- `plot_brain_yeo(y, net.names, template, ...)`: `y[i]` is the value of network `net.names[i]`. Numeric `y`: colour scale `"diverging"` (blue - white - red with white at `midpoint`, as `heatmap_Wbar()`), `"sequential"` or `"viridis"`, optional common `limits`. Character / factor `y`: one colour per level, optional `colours` (e.g. network membership with the Yeo colours). Networks not in `net.names` and non-network geometry are drawn in `na_col`.
- Internal helpers `.yeo_grid_offsets()`, `.yeo_shift()`.

Needs ggplot2 >= 3.5 (`legend.title.position`), sf, ggsegSchaefer, ggseg.formats.

**Checks done**

- Not run as a function. Built from the step-by-step code run interactively on the Schaefer 17 / 400 atlas (network membership plot, 2 x 4 grid, network outlines without dots, view / hemisphere titles).

---

## 2026-10-08

### 21. `cv_cal_mef()`: argument `sign_constraint`

Files: `functions/GrOU_functions_reorganized.R`; `functions/CAL_LS_functions.R` (one blank line removed at the top of `build_basis_mom_effect()`, no effect on the code).

- New argument `sign_constraint` of `cv_cal_mef()` (default `"nonneg"`), the same as in `cal_mef_admm()` (entry 20): `"nonneg"`, `"none"`, or a vector of length d^2 with entries 1, 0, -1. Passed to `cal_mef_admm()` on every (fold, lambda, rho_adapt) job. Before, it could only be given through `...`; giving it both ways is now an error (duplicate argument).
- The value is checked once, before the folds are fitted: an invalid value stops at once instead of making every job fail (each job's error is caught and becomes an NA in the CV table).
- The output has a new element `sign_constraint`, the sign vector used.
- The first-stage fit of each fold (`mef_gauss_newton()`) is unpenalised and has no sign constraint, whatever the setting.
- New helper `resolve_sign_constraint(sign_constraint, d)`, which turns the argument into the sign vector; `cal_mef_admm()` now uses it too (same result as before).
- `bic_cal_mef()` is unchanged: it still passes `sign_constraint` on through `...`.

**Checks done** (R 4.3.3; 17-node fMRI-like simulated data, `build_basis_nemo()`, `Delta = 1/0.75`, step control, `scale_by_n = TRUE`, 2 folds, `lambda_grid = c(1e-4, 1e-3)`)

- Default: output identical (`identical()`) to the previous version.
- `sign_constraint = "none"` as the new argument: output identical to the previous version with `"none"` given through `...`.
- Sign vector (diagonal >= 0, off-diagonal free): runs, and the returned `sign_constraint` equals the vector given.
- Invalid values (`"nonpos"`, a vector of the wrong length, entries other than 1, 0, -1) stop before any fit.
- `cal_mef_admm()` after the change: output identical to the previous version with `"nonneg"`, `"none"` and a sign vector.
- `parallel = TRUE` (2 PSOCK workers, `functions_files` given): output identical to the serial run.

### 20. `cal_mef_admm()`: option `sign_constraint` to remove the non-negativity constraint

Files: `functions/GrOU_functions_reorganized.R`.

**Why.** The z-update `pmax(R gamma + u - lambda / rho * w, 0)` forces every entry of z = R gamma (= vec(Q) - vec.r) to be >= 0. With `build_basis_nemo()` the off-diagonal rows of Q all have the same sum, the network effect theta1, so the constraint forces theta1 >= 0, and when the data want theta1 < 0 the off-diagonal part is set to 0. On the fMRI data (17 network averages of Schaefer 100, 1200 time points) the unpenalised fit with step control gives theta2 = 0.040, theta1 = -0.015; the penalised fits give theta2 = 0 and theta1 = 0.071, 0.070, 0.054, 0 for lambda = 1e-7, 1e-5, 1e-3, 1.

**New argument `sign_constraint`** (default `"nonneg"`). The problem solved is

    min f(gamma) + lambda * sum_j w_j |z_j|   s.t.  R gamma = z,  s_j z_j >= 0,

with f = 0.5 ||G_n||^2 (`step_control = FALSE`) or the least-squares criterion S (`step_control = TRUE`), and s the sign vector:

| `sign_constraint` | s | z-update, v = R gamma + u, k_j = lambda w_j / rho |
|---|---|---|
| `"nonneg"` (default) | all 1 | max(v_j - k_j, 0): the original algorithm, identical results |
| `"none"` | all 0 | sign(v_j) max(\|v_j\| - k_j, 0): soft-thresholding |
| vector of length d^2 with entries 1, 0, -1 (a scalar is recycled) | as given | per entry: max(v_j - k_j, 0) / soft-thresholding / min(v_j + k_j, 0) |

E.g. `ifelse(c(diag(d)) == 1, 1, 0)`: diagonal >= 0, off-diagonal free; `ifelse(c(diag(d)) == 1, 1, -1)`: diagonal >= 0, off-diagonal <= 0.

Only the z-update changes (the proximal operator of the penalty plus the sign constraint); the gamma-update, the u-update, the stopping rule and the rho rule are those of the original algorithm. New helper `prox_signed_weighted_l1(v, kappa, sgn)`; new output `sign_constraint` (the sign vector used). `cv_cal_mef()` and `bic_cal_mef()` pass the option on through `...`.

**Checks done** (R 4.3.3)

- Default: output identical (`identical()`) to the previous version in three settings (17-node fMRI-like simulated data with `build_basis_nemo()`, step control; GrOU data on a 10-node ring, `Delta = 0.1`, original iteration, `rho = 1` and `"auto"`). `sign_constraint = 1` and `rep(1, d^2)` give the default.
- `prox_signed_weighted_l1()` against a numerical 1-D minimisation, 3000 random entries with random signs: max difference 4.5e-8, no sign violation.
- KKT conditions at the solution, all four sign settings, lambda = 1e-6, 1e-4, 1e-3 (fMRI-like data, step control, multiplier y = rho u): grad S + R'y = 0 to a relative 3e-3 or better; y_j = lambda w_j sign(z_j) on the non-zero entries; y_j in the subdifferential on the zero entries; primal residual < 1e-5.
- fMRI-like simulated data (unpenalised theta2 = 0.184, theta1 = -0.148): `"nonneg"` gives theta1 = 0 and no edge at every lambda (RSS 4805 vs 4562 unpenalised); `"none"` gives theta1 = -0.148 / -0.139 / -0.075 with 261 / 165 / 61 of 272 edges (RSS 4562 / 4571 / 4653) for lambda = 1e-6 / 1e-4 / 1e-3.
- GrOU data on a 10-node ring (theta2 = 0.9, `Delta = 0.1`, n = 5000, original iteration, lambda = 1e-8 / 1e-7): with theta1 = -0.5, `"nonneg"` gives theta1 = +0.18 / +0.11, theta2 = 0.71, 7 of 20 true edges; `"none"` gives theta1 = -0.42 / -0.40, theta2 = 0.90 / 0.88, 20 of 20 true edges. With theta1 = +0.5, `"none"` gives theta1 = 0.54 / 0.48 against 0.76 / 0.59 with `"nonneg"` (the false positives are all positive under the constraint and raise the row sum; without it they have both signs).
- `bic_cal_mef(..., sign_constraint = "none")` runs and the selected fit has the free sign vector.

**Not done.** The simulation scripts (`cGrOU_main.R`, `cGrOU_fit.R`) and `grou_fit_tag()` do not know the option: fits with `sign_constraint != "nonneg"` would get the same file names as the constrained ones. Stationarity of Q (all eigenvalues with positive real part) is not imposed by any setting; with `build_basis_nemo()`, Q 1 = (theta2 + theta1) 1, so theta2 + theta1 > 0 is necessary.

### 19. New function `build_basis_mom_effect()`: constraint basis with a common momentum effect only

Files: `functions/CAL_LS_functions.R` (function written by Alice; this entry documents it).

**What it returns (`graph_known = FALSE`)**

The n^2 x (n^2 - n + 1) matrix R such that vec(Q) = R gamma gives every Q with a constant diagonal; the off-diagonal entries are free.

- Column 1 = vec(I): `gamma[1]` is the common diagonal (momentum effect theta2).
- Columns 2 to n^2 - n + 1: one unit vector per off-diagonal entry, in the order of vec(Q) (column by column), so `gamma[-1]` are the off-diagonal entries of Q.
- Construction: as in `build_basis_nemo()`, but the only constraints are `diff_mat(n)` applied to the diagonal (n - 1 equations q[i+1, i+1] - q[i, i] = 0). No echelon decomposition is needed: the first n - 1 diagonal entries are written in terms of the n-th.

**Comparison with `build_basis_nemo()` (the basis used in the study)**

| | `build_basis_nemo()` | `build_basis_mom_effect()` |
|---|---|---|
| constraints on Q | constant diagonal and constant row sums of the off-diagonal part | constant diagonal |
| number of constraints | 2n - 2 | n - 1 |
| columns (parameters), n = 20 | 362 | 381 |
| network effect theta1 | common to all rows (off-diagonal row sum) | not defined: each row has its own off-diagonal sum |

The span of `build_basis_nemo()` is contained in the span of `build_basis_mom_effect()`: the nemo model is the new one with the extra constraint of constant row sums.

**`graph_known = TRUE`**

- Returns `c(diag(n))`, i.e. Q = theta2 I: one parameter, the momentum effect.
- `Sbar` is computed but not used, and `Sg` must still be given (with `Sg = NULL`: error in `diag()`).
- The result is a vector, not a one-column matrix (`build_basis_nemo()` returns a matrix with `cbind()`).

**Not used yet** by the simulation scripts (`cGrOU_main.R` builds R with `build_basis_nemo()`). Points to check before using it:

- `mat_to_par()` takes theta1 from the first row of Q; in this model the off-diagonal row sums differ from row to row.
- The support recovery and the positivity constraint z = R gamma >= 0 apply as before (z = vec(Q)).

**Checks done** (R 4.3.3, n = 3, 5, 20)

- Dimension n^2 x (n^2 - n + 1) and full column rank.
- For random gamma, Q = matrix(R gamma) has a constant diagonal and non-constant row sums.
- Column 1 equals vec(I); the other columns are the unit vectors of the off-diagonal entries; `gamma[-1]` equals the off-diagonal of Q.
- Every column of `build_basis_nemo(n)` lies in the span of `build_basis_mom_effect(n)`.

## 2026-10-07

### 18. `cGrOU_compare.R`: plots of the estimation error of theta against n; fits with different numbers of replicates kept apart

Files: `simulation_scripts/GrOU/cGrOU_compare.R`, `results/README.md`.

**New plots**

One figure for the network effect (theta1) and one for the momentum effect (theta2); one panel per fit, the sample sizes side by side on the same scale.

| File | Content |
|---|---|
| `<fit tag>_violin_thetahat_error_<network\|momentum>.pdf` | violin + boxplot of `thetahat - theta0` |
| `<fit tag>_violin_thetahat_sqrt_n_error_<network\|momentum>.pdf` | violin + boxplot of `sqrt(n) * (thetahat - theta0)` |
| `<fit tag>_density_thetahat_std_error_<network\|momentum>.pdf` | kernel density of `sqrt(n) * (thetahat - theta0) / sd` for each n, with the N(0, 1) density |

**Where the plots are saved (all the plots of the script, those of the selected lambda included)**

- In the results folder of the fit, subfolder `plots_comparative` (new setting `plots_folder`), next to `plots`: `results/GrOU/W<d>/Tsec<Tsec>/plots_comparative/`.
- Named like the plots of `cGrOU_plot.R`, `<fit tag>_<plot>.pdf`, with the fit tag without `_nobs<n>`, e.g. `D10000_rep50_CALcv_wMEF_lam1em06-0p0316_rho0p5-2_nscaled_stepctrl_sqrt_n_lambda_mode.pdf`.
- One set of files per fit: a figure no longer shows several fits in panels. A fit with one sample size only gets no plot (a line says so in the console).
- The plots of the selected lambda are now `<fit tag>_sqrt_n_lambda_<mean|mode>.pdf` and `<fit tag>_n_rho_lambda_<mean|mode>.pdf` (before: `results/GrOU/plots/fit_comparison_*`). The ten existing files were moved; `results/GrOU/plots/` is now empty.
- The table and the csv files stay in `results/GrOU/`. The two kinds of csv behind the plots (`fit_comparison_lambda_rate_<mean|mode>.csv`, `fit_comparison_theta_error.csv`) now contain all the fits of the table, not only the fits of the plots: changing `plot_graphs` / `plot_pattern` no longer changes them.
- Plots made so far: `W20_sparse/Tsec10000` (50 replicates, `cal_cv`), and `W20/Tsec10000` (10 replicates: `MEF`, `MEF_stepctrl`, `CALbic`, `CALcv` with the grid up to 0.0032; 32 files). The settings in the script are now those of the second set, `plot_graphs <- "W20"`, `plot_pattern <- "^D10000_rep10_"`.
- `W20/Tsec10000`, notes: `CALcv` with the grid up to 0.0316 has n = 1000 only, so no plot. `CALbic` has n = 1000 and 10000 only. `MEF` is the fit without step control, which diverged at `Delta = 1` (4, 5 and 6 valid replicates of 10); at n = 1000 its momentum effect is the same in all valid replicates (sd = 0), so that sample size is left out of its density plot.

- `n = n.obs.stima`. `sd` is the standard deviation over the replicates of `sqrt(n) * thetahat`, for each fit and sample size, so `sqrt(n)` cancels: the density is that of `(thetahat - theta0) / sd(thetahat)`.
- The error is centred on the true value, not on the mean of the estimates: a bias shifts the density away from zero.
- Kernel density: `density()` with its defaults (Gaussian kernel, bandwidth `bw.nrd0`).
- Style of `box_gammahat()` (`functions/GrOU_plots.R`): `theme_bw()`, violins and boxes in `cadetblue4` with `cadetblue3` fill (alpha 0.2), true value (zero error) as a `deeppink4` square, mean over the replicates as a `darkgoldenrod3` circle, legend "Legend", subtitle `Delta = ...     n.rep = ...`. In the density plots the sample sizes are shades of cadet blue, light to dark, and N(0, 1) is dashed in `deeppink4`.
- Violins are drawn with the same maximum width for every n.
- The description of the fit (network, `Delta`, replicates, fit name) is in the subtitle.
- New file `results/GrOU/fit_comparison_theta_error.csv`: bias, sd, `sqrt(n)` times each, and bias / sd, for each fit, parameter and n.

**Which fits are plotted**

- New settings `plot_graphs` (networks) and `plot_pattern` (regular expression on the file name of the fit), used by all the plots of the script. Now `"W20_sparse"` and `"rep50_"`.
- `rate_graphs` (entry 16) is replaced by `plot_graphs`.
- `rate_stat` can now hold both values, `c("mean", "mode")` (now set): the plots of the selected lambda and their csv are then made for the mean and for the most selected value in one run.
- The four plots of the selected lambda and the two `fit_comparison_lambda_rate_*.csv` in `results/GrOU/` are now those of the 50-replicate fits (before: 10 replicates).
- The table still contains every fit.

**Fits that differ only in the number of replicates**

- With the 50-replicate fits next to the 10-replicate ones, two fits had the same network, `Delta`, fit name and n. In the plots of the selected lambda they would have been drawn as one line.
- The name of a fit in the plots now ends with the number of replicates, e.g. `(50 replicates)`, and the rows of the table are ordered by it.
- Table: 24 rows (the 21 earlier rows are unchanged, 3 new ones for the 50-replicate fits, which have `parallel` and `total elapsed time` filled).

**Result on `W20_sparse`, 50 replicates (`cal_cv`, `Delta = 1`)**

| Parameter | n | bias | sd | sqrt(n) * bias | sqrt(n) * sd | bias / sd |
|---|---|---|---|---|---|---|
| network | 1000 | -0.0905 | 0.0537 | -2.86 | 1.70 | -1.69 |
| network | 5000 | -0.0204 | 0.0153 | -1.44 | 1.09 | -1.33 |
| network | 10000 | -0.0120 | 0.0159 | -1.20 | 1.59 | -0.76 |
| momentum | 1000 | -0.0845 | 0.0262 | -2.67 | 0.83 | -3.22 |
| momentum | 5000 | -0.0165 | 0.0101 | -1.17 | 0.72 | -1.63 |
| momentum | 10000 | -0.0085 | 0.0081 | -0.85 | 0.81 | -1.05 |

**Checks done**

- The bias of both parameters equals `bias.theta1` / `bias.theta2` of the three `*_summary.csv` files.
- The 21 earlier rows of the table are identical to the previous version; with `plot_pattern = "rep10_"` and `rate_stat = "mean"` the csv of the selected lambda is identical to the one of entry 16.
- Run with all the fits in the plots (plots written in the three results folders, the fit with one sample size skipped), with a `cal_grid` fit built for the test (one set of files per grid point), and with a pattern that matches no fit (warning, no plot).
- Selected lambda, 50 replicates: the mean on the summed scale equals the mean of `lambda_used` saved in the fit (n = 1000); the most selected values agree with the table. `rate_stat` with one value and with both gives the same files.

## 2026-10-06

### 17. Main set for 50 replicates on the sparse network

Files: `simulation_scripts/GrOU/cGrOU_main.R` (settings and comments only).

| Setting | Value | Before |
|---|---|---|
| `B` | `50` | `10` |
| `Bstima` | `50` | `10` |
| `run_sim` | `TRUE` (the 50 paths must be simulated once; a few seconds) | same |

- All other settings are unchanged: `graph_tag = "sparse"`, `Delta = 1`, `fit_method = "cal_cv"`, `step_control = TRUE`, `scale_by_n = TRUE`, `lambda_grid = 10^(seq(-6, -1.5, length.out = 10))`, `rho_adapt_grid = c(0.5, 1, 2)`, `n.obs.stima.grid = c(1000, 5000, 10000)`, 10 workers.
- New files in `results/GrOU/W20_sparse/Tsec10000/`: data `D10000_rep50_ysampled.rds`, fits `D10000_rep50_nobs<n>_CALcv_wMEF_lam1em06-0p0316_rho0p5-2_nscaled_stepctrl.*`. The 10-replicate files (`rep10`) are not overwritten; `D10000_sampling_info.rds` and `setting_info.RData` are rewritten.
- The seeds are fixed per replicate, so replicates 1-10 of the new data set are the paths of the 10-replicate one. They are fitted again, because the file names differ.

**Expected duration on the PC (10 workers)**

Times of the 10-replicate run on this network, per replicate, all 10 fitted at the same time:

| n | mean time per replicate |
|---|---|
| 1000 | 49 min |
| 5000 | 48 min |
| 10000 | 59 min |

The whole 10-replicate run took about 2 h 45 min. With 50 replicates and 10 workers there are 5 such rounds per sample size: about 14 hours in total (about 4.3 h, 4.3 h and 5.1 h). If the run is interrupted, sourcing main again continues from the replicates already done (`restart_fit = FALSE`).

### 16. Comparison table across fits and plots of the selected lambda against n (`cGrOU_compare.R`); fits now store `parallel`, workers and total elapsed time

Files: new `simulation_scripts/GrOU/cGrOU_compare.R`, `simulation_scripts/GrOU/cGrOU_fit.R`, `README.md`, `results/README.md`.

**New script `cGrOU_compare.R`**

Reads the saved fits `<fit_tag>.rds` (any method, network, `Delta`, sample size) and writes one table with one row per fit, in `results/GrOU/fit_comparison.csv` (numbers not rounded) and `fit_comparison.md` (rounded, Markdown).

| Column | Content |
|---|---|
| `graph`, `Delta`, `fit`, `n.rep` | results folder, sampling interval, fit tag without the `D.._rep.._nobs..` prefix, replicates with a valid fit |
| `n.obs.stima` | observations used in the fit |
| `min_train`, `k step`, `n folds` | cross-validation (`cal_cv` only; empty when CV is skipped) |
| `lambda`, `rho_adapt` | table of the values selected across the replicates, as `value (number of replicates)`; `cal_grid`: the fixed value, one row per pair |
| `bias theta1 (scaled)`, `bias theta2 (scaled)` | `sqrt(n.obs.stima) * mean(thetahat - theta0)`; theta1 = network effect, theta2 = momentum effect |
| `prop.true.zeroes`, `prop.true.supp` | average share of the true zeros of Q estimated as zero, and of the true non-zeros estimated as non-zero (`prop.zeros.found`, `prop.support.kept` of `*_summary.csv`) |
| `n.iter.avg` | average number of iterations |
| `n.time.avg` | average elapsed time per replicate, in seconds |
| `parallel` | replicates fitted in parallel, with the number of workers |
| `total elapsed time` | wall-clock time of `cGrOU_fit.R`, in minutes |

- Settings at the top of the script: `compare_paths` (folders; `NULL` = every `results/GrOU/W*/Tsec*`), `compare_pattern` and `compare_exclude` (regular expressions on the file name), `compare_out`, `compare_name`.
- Only files named `D.._rep.._nobs.._*.rds` are read, so the sampled series and the fine-grid paths (15 GB) are never opened.
- The numbers are computed with the functions used by `cGrOU_plot.R` (`mat_to_par()`, `support_recovery_rates()`), on the replicates with a valid fit.

**Plots of the selected lambda against the sample size (same script)**

For the `cal_cv` and `cal_bic` fits, one line per fit, x axis = `n.obs.stima`, one panel per (network, `Delta`):

| File | y axis |
|---|---|
| `results/GrOU/plots/fit_comparison_sqrt_n_lambda_<rate_stat>.pdf` | `sqrt(n) * lambda` |
| `results/GrOU/plots/fit_comparison_n_rho_lambda_<rate_stat>.pdf` | `n^((1 + rho_adapt) / 2) * lambda` |
| `results/GrOU/fit_comparison_lambda_rate_<rate_stat>.csv` | the plotted numbers |

- `n = n.obs.stima`; `lambda` and `rho_adapt` are one value per fit, chosen with the new setting `rate_stat`:
  - `"mean"`: mean over the replicates of the selected values.
  - `"mode"` (now set): the value selected in most replicates, for `lambda` and `rho_adapt` separately. If several values are selected equally often, their mean is used; these fits are listed in the console and in the columns `lambda.n.tied`, `rho_adapt.n.tied` of the csv.
  - The file names end in `_mean` or `_mode`, so the two versions do not overwrite each other.
- New setting `lambda_scale`:
  - `"summed"` (default): lambda on the unnormalised criterion. A lambda selected with `scale_by_n = TRUE` is multiplied by the factor that `cal_mef_admm()` applies to it: `(n.obs.stima - 1)` with `step_control = TRUE`, `(n.obs.stima - 1)^2` with `step_control = FALSE`.
  - `"averaged"`: lambda on the averaged criterion. A lambda selected with `scale_by_n = FALSE` is divided by the same factor.
- New setting `rate_log_axes` (default `TRUE`): log10 scale on both axes, so that a power of n is a straight line.
- New setting `rate_graphs`: networks shown in the plots (`NULL` = all). Now set to `"W20_sparse"`; the table still contains every network.
- The table (`fit_comparison.csv`, `.md`) is unchanged: it shows lambda as it was selected.
- TO DO: decide which scale of lambda the conditions on `sqrt(n) * lambda` and `n^((1 + rho_adapt) / 2) * lambda` refer to. If they are stated for the averaged criterion, use `lambda_scale <- "averaged"`.

**`cGrOU_fit.R`: four new fields in `meta`**

- `parallel`, `n_workers` (1 if not parallel), `elapsed_total` (seconds, from the start of `cGrOU_fit.R` to the end of the fits), `resumed` (`TRUE` if the call continued from a checkpoint).
- Nothing else in the fit changes.
- Fits saved before this entry do not have these fields: `parallel` and `total elapsed time` are empty for them in the table.
- For a resumed fit `elapsed_total` covers the last call only, so the table leaves `total elapsed time` empty.

**Checks done**

- On the 21 fits in `results/` (R 4.3.3): scaled bias, `prop.true.zeroes`, `prop.true.supp` and `n.iter.avg` agree with the `*_summary.csv` files, and the selected values with `*_selected.csv`.
- Plots: the mean lambda on the summed scale equals the mean of `lambda_used` saved in the fits (the 9 fits with `scale_by_n = TRUE`). Both values of `lambda_scale` and of `rate_stat`, linear axes, and a selection without `cal_cv` / `cal_bic` fits (no plot) were run.
- `rate_stat = "mode"` on `W20_sparse`: the most selected values agree with the table. One tie: n = 10000, `lambda` 1e-05 and 3.2e-05 are both selected in 4 replicates of 10.
- New `meta` fields on a small setting (5 nodes, 4 replicates): `cal_cv`, `cal_bic`, `cal_grid`, `mef`, plain lasso, single (lambda, rho_adapt), parallel and sequential, and a run interrupted and resumed.
- The full study (20 nodes) was not run again with the modified `cGrOU_fit.R`.

### 15. Second network with 20 nodes, sparser (`graph_tag = "sparse"`); main set for the CV run on it

Files: `functions/graph_functions.R` (`rW()`), `simulation_scripts/graph/graph_sim.R`, new `simulation_scripts/graph/W_20nodes_sparse.csv` and `network_20nodes_sparse.pdf`, `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`.

**The new network**

Generated by a new block in `graph_sim.R`: `rW(n = 20, adj = TRUE, sparsity = round(20^2 * 0.875), seed = 2)`.

| | `W_20nodes.csv` | `W_20nodes_sparse.csv` |
|---|---|---|
| zeros in W (diagonal included) | 280 (70%) | 350 (87.5%) |
| non-zero off-diagonal entries of Q | 120 | 50 (25 undirected edges) |
| true zeros of Q | 260 | 330 |
| neighbours per node | 2 to 9 | 1 to 4 |
| size of the non-zero off-diagonal entries of Q | 0.056 to 0.25 | 0.125 to 0.5 |

- Same seed as the first network, so its edges are a subset of the edges of the first one.
- No isolated node, and the graph is connected.
- `theta0 = (0.5, 0.9)` is unchanged: each row of the off-diagonal part of Q still sums to 0.5, now spread over fewer entries.

**`rW()` in `graph_functions.R` corrected**

- `graph_sim.R` sources `graph_functions.R`, whose `rW()` was wrong: with `adj = TRUE` it turned W into a one-column matrix.
- It is now the `rW()` of `GVAR_functions.R`. Checked: it reproduces the saved `W_3nodes.csv`, `W_5nodes.csv` and `W_20nodes.csv` exactly.
- Not reproduced: `W_10nodes.csv` with `rW(10, adj = TRUE, sparsity = 80, seed = 1)` (left as a TO DO in `graph_sim.R`).
- The argument `p` of the old version is gone (it was not used by `graph_sim.R`).

**Scripts**

- Main: new setting `graph_tag` (`""` = first network, `"sparse"` = new one). It selects the file `W_<d>nodes[_<graph_tag>].csv` and the results folder `results/GrOU/W<d>[_<graph_tag>]/Tsec<Tsec>/`, so the two networks never share files. `graph_tag` is saved in `setting_info.RData`.
- `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`: the default results folder (used only when a script is run on its own) follows `graph_tag`.

**Settings now in main**

| Setting | Value | Before |
|---|---|---|
| `graph_tag` | `"sparse"` | (first network) |
| `run_sim` | `TRUE` (new data are needed; the simulation takes about 1 second) | `FALSE` |
| `n.obs.stima.grid` | `c(1000, 5000, 10000)` | `1000` |
| `lambda_grid` | `10^(seq(-6, -1.5, length.out = 10))` | same |

All other settings are unchanged (`Delta = 1`, 10 replicates, `fit_method = "cal_cv"`, `step_control = TRUE`, `scale_by_n = TRUE`, `rho_adapt_grid = c(0.5, 1, 2)`, `rho_admm = "auto"`).
Results will be in `results/GrOU/W20_sparse/Tsec10000/`. After the first run set `run_sim <- FALSE` (the seeds are fixed, so simulating again gives the same paths).

**Checks done (replicate 1 only; the study itself has not been run)**

- Whole pipeline through main: simulation of the 10 paths, CV with 2 values of `lambda` at n = 1000, final fit, summary, plots: no error.
- Scan of the full-sample fit over the grid (true edges kept of 50 / true zeros found of 330):

| `lambda` | n = 1000, `rho_adapt` 0.5 | n = 1000, `rho_adapt` 1 | n = 1000, `rho_adapt` 2 | n = 10000, `rho_adapt` 0.5 | n = 10000, `rho_adapt` 1 | n = 10000, `rho_adapt` 2 |
|---|---|---|---|---|---|---|
| `1e-6` | 50 / 28 | 49 / 51 | 48 / 159 | 50 / 97 | 50 / 123 | 50 / 293 |
| `1e-5` | 49 / 38 | 48 / 97 | 47 / 244 | 50 / 109 | 50 / 209 | 50 / 323 |
| `1e-4` | 48 / 108 | 48 / 204 | 44 / 299 | 50 / 214 | 50 / 307 | 49 / 330 |
| `1e-3` | 48 / 240 | 45 / 300 | 25 / 325 | 50 / 320 | 50 / 330 | 30 / 330 |
| `1e-2` | 32 / 320 | 22 / 329 | 5 / 330 | 44 / 330 | 8 / 330 | 5 / 330 |
| `3.2e-2` | 6 / 330 | 5 / 330 | 0 / 330 | 5 / 330 | 4 / 330 | 0 / 330 |

- The grid covers the whole range, from few zeros to an empty graph, at both sample sizes.
- At n = 10000 some grid points recover the support exactly (50 / 330), for each `rho_adapt`. For comparison, the first network at n = 1000 kept 24% of the true edges after CV.
- Two of the 60 fits reached `maxiter.cal = 1000` (`lambda = 3.2e-3`, `rho_adapt = 2`).

### 14. Cross-validation at `Delta = 1`: results of the first run; wider `lambda` grid for n = 1000

Files: `simulation_scripts/GrOU/cGrOU_main.R` (settings and comments only).

**Change in main**

| Setting | Value | Before |
|---|---|---|
| `lambda_grid` | `10^(seq(-6, -1.5, length.out = 10))` (adds `1e-2`, `3.2e-2`) | `10^(seq(-6, -2.5, length.out = 8))` |
| `n.obs.stima.grid` | `1000` | `c(1000, 5000, 10000)` |

The previous values are kept as comments. Result files of the rerun:
`results/GrOU/W20/Tsec10000/D10000_rep10_nobs1000_CALcv_wMEF_lam1em06-0p0316_rho0p5-2_nscaled_stepctrl.*`

**Why: results of the run with the 8-value grid** (10 replicates, `Delta = 1`, `step_control = TRUE`, `scale_by_n = TRUE`)

Selected (`lambda`, `rho_adapt`), number of replicates:

| n | selected pairs |
|---|---|
| 1000 | (3.2e-3, 0.5): 3; (3.2e-3, 1): 4; (3.2e-4, 2): 2; (1e-3, 2): 1 |
| 5000 | (3.2e-4, 0.5): 5; (1e-4, 1): 4; (1e-3, 0.5): 1 |
| 10000 | (3.2e-4, 0.5): 9; (3.2e-6, 2): 1 |

Averages over the 10 replicates:

| n | true edges kept (of 120) | true zeros found (of 260) | bias `theta1` | MSE gamma, CAL-CV | MSE gamma, unpenalised |
|---|---|---|---|---|---|
| 1000 | 24% | 96% | -0.41 | 0.82 | 1.96 |
| 5000 | 93% | 81% | -0.03 | 0.18 | 0.35 |
| 10000 | 98% | 85% | -0.05 | 0.09 | 0.18 |

- n = 5000 and 10000: `lambda` is inside the grid in every replicate.
- n = 1000: 7 of 10 replicates selected `3.2e-3`, the largest value of the grid; for `rho_adapt = 0.5` the CV error is still decreasing there. Hence the two extra values.
- The three `rho_adapt` values reach almost the same best CV error, each at a different `lambda`. Gain in prediction error relative to the weakest penalty of the grid, best point per `rho_adapt` (0.5 / 1 / 2): n = 1000: -1.13% / -1.12% / -1.12%; n = 5000: -0.10% / -0.10% / -0.08%; n = 10000: -0.041% / -0.037% / -0.036%. CV therefore hardly identifies `rho_adapt`, while the sparsity of the selected fit depends on it.
- `rho_adapt = 0.5`, the smallest value of the grid, is selected most often at n = 5000 and 10000.

**Result of the rerun at n = 1000 with the 10-value grid**

- The selected pairs are exactly the same as with the 8-value grid: (3.2e-3, 0.5): 3; (3.2e-3, 1): 4; (3.2e-4, 2): 2; (1e-3, 2): 1. The summary (bias, MSE, support) is identical.
- `3.2e-3` is now inside the grid (largest value `3.2e-2`): the CV error increases at `1e-2` and `3.2e-2` for every `rho_adapt`, in every replicate. The selection at n = 1000 is therefore not an effect of the grid.

Gain in prediction error relative to the weakest penalty of the grid (average over replicates and folds):

| `lambda` | `rho_adapt = 0.5` | `rho_adapt = 1` | `rho_adapt = 2` |
|---|---|---|---|
| `3.2e-4` | -0.62% | -0.87% | -1.12% |
| `1e-3` | -0.91% | -1.09% | -1.09% |
| `3.2e-3` | -1.13% | -1.12% | -1.07% |
| `1e-2` | -1.01% | -1.00% | -0.98% |
| `3.2e-2` | -0.46% | -0.42% | -0.33% |

## 2026-10-05

### 13. Settings for the cross-validation run at `Delta = 1` (step control, wider `lambda` grid)

Files: `simulation_scripts/GrOU/cGrOU_main.R` (settings and comments only, no change in the functions).

**Settings now in main**

| Setting | Value | Before |
|---|---|---|
| `Tsec` | `10000` | `1000` |
| `sampling_freq_on_sim` | `1/10000` (`Delta = 1`) | `1/1000` (`Delta = 0.1`) |
| `sim_method` | `"sampled"` | `"fine_grid"` |
| `fit_method` | `"cal_cv"` | same |
| `step_control` | `TRUE` | `FALSE` |
| `scale_by_n` | `TRUE` | same |
| `lambda_grid` | `10^(seq(-6, -2.5, length.out = 8))` | `10^(seq(-7, -5, length.out = 5))` |
| `rho_adapt_grid` | `c(0.5, 1, 2)` | same |
| `rho_admm` | `"auto"` | same |
| `n.obs.stima.grid` | `c(1000, 5000, 10000)` | same |
| `Bstima` | `10` | same |

- `run_sim` stays `FALSE`: the data set `results/GrOU/W20/Tsec10000/D10000_rep10_ysampled.rds` is used.
- CV folds are unchanged: first training block n/2, test block n/10, expanding window (5 folds).
- The settings of the `Delta = 0.1` data set are kept as comments in main.

**Why this `lambda` grid**

The grid is `1e-6, 3.2e-6, 1e-5, 3.2e-5, 1e-4, 3.2e-4, 1e-3, 3.2e-3`. It is empirical, from replicate 1 only.

- Range: with `rho_adapt = 1` the fit goes from almost all edges kept (`1e-5`) to an empty graph (`1e-2`) at n = 1000 and n = 10000.
- Lower end: the BIC selection at n = 10000 (entry 12) chose `1e-5` in all 10 replicates, the smallest value of the grid used there, so `1e-6` and `3.2e-6` are added.
- Upper end: a test CV at n = 1000 (replicate 1) gave the smallest error at `1e-3`, so `3.2e-3` is added to keep `1e-3` inside the grid.

Test CV at n = 1000, replicate 1 (mean prediction error over the 5 folds, standard error about 0.05):

| `lambda` | `rho_adapt = 1` | `rho_adapt = 2` |
|---|---|---|
| `1e-4` | 31.364 | not run |
| `1e-3` | 31.247 | 31.286 |
| `3.2e-3` | 31.267 | 31.293 |
| `1e-2` | 31.311 | 31.313 |

The differences are of the size of one to two standard errors: the CV criterion is flat at n = 1000.

**To check after the run**

- In `*_selected.csv`: the selected `lambda` should not be at an end of the grid (`1e-6` or `3.2e-3`).
- Result files: `results/GrOU/W20/Tsec10000/D10000_rep10_nobs<n>_CALcv_wMEF_lam1em06-0p0032_rho0p5-2_nscaled_stepctrl.*`

**Checks done**

- Main run end to end on 1 replicate, n = 1000, 2 values of `lambda` (CV, final fit, summary, plots): no error, 5 valid folds per grid point.
- Time in that test: about 5 s per fit; about 7 s per fit with the larger `lambda` values. The full run has 121 fits per replicate (5 folds x 24 grid points + the final fit).

### 12. `cal_mef_admm()`: step-controlled gamma update on the least-squares criterion (`step_control = TRUE`)

Files: `functions/GrOU_functions_reorganized.R` (`cal_mef_admm()`, new `cgrou_ls_tools()`, `cv_cal_mef()`, `bic_cal_mef()`, `mef_gauss_newton()`, `grou_fit_tag()`), `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `cGrOU_plot.R`

**Option `step_control`** of `cal_mef_admm()`, default `FALSE` = the original algorithm (identical results, checked).

With `TRUE` the penalised problem is

```
min  S(gamma) + lambda * sum(w * z)    subject to  R gamma = z,  z >= 0
S(gamma) = 0.5 * sum_t || Y_t - expm(-Delta Q(gamma)) Y_{t-1} ||^2
```

and each ADMM iteration updates gamma with one Gauss-Newton step with step control on `A(gamma) = S(gamma) + rho/2 ||R gamma - z + u||^2`:

1. direction from `(H + rho R'R) p = -grad A`, with the exact gradient of `S` and `H` the positive semidefinite D-term (shared helper `cgrou_ls_tools()`);
2. step length 1, halved until `A` decreases enough (Armijo), then one quadratic-interpolation refinement;
3. `z` and `u` updates, residuals and stopping rule as before.

Also with `step_control = TRUE`:

- the first-stage fit uses `mef_gauss_newton(step_control = TRUE)`;
- **`rho` is kept within a range**: between 1/4 and 1e4 times `trace(H)/trace(R'R)` (new argument `rho_range`). Without the lower limit, small `lambda` made the doubling/halving rule shrink `rho` until gamma was hardly tied to `z`, and 3 of 11 test fits at `Delta = 1` wandered off;
- `scale_by_n = TRUE` multiplies `lambda` by `(nT - 1)`, not `(nT - 1)^2`, because `S` is a sum, not a squared sum;
- new outputs `criterion` (S per iteration) and `step_length`.

**This is a different estimator** from the original one (`0.5 ||G_n||^2 + penalty`): the two criteria weigh the parameters differently, and `lambda` has another scale. Results with and without `step_control` are not comparable at equal `lambda`.

**Scripts.** The setting is now called `step_control` (it replaces `mef_step_control` of entry 11) and applies to all four fit methods; `cv_cal_mef()` and `bic_cal_mef()` pass it on. File names end in `_stepctrl`. Suggested grids with `scale_by_n = TRUE`: `10^seq(-5.5, -3.5, length.out = 5)` at `Delta = 0.1`, `10^seq(-5, -3, length.out = 5)` at `Delta = 1`.

**Checks**

- `step_control = FALSE`: `z`, `gamma` and number of iterations identical to the previous version; the refactored `mef_gauss_newton()` reproduces the saved fits.
- Optimality of the converged fits (44 fits, replicate 1, `Delta` 0.1 and 1, n 1000 and 10000, `lambda` from 1e-6 to 1e-1): stationarity `||grad S + R'y|| / ||grad S||` at most 6e-6, `y = lambda w` where `z > 0`, `y <= lambda w` where `z = 0`, `|R gamma - z|` at most 1e-5.
- 43 of the 44 fits converged within 1000 iterations (7 to 654); the other one was at 1000 with the same accuracy.
- All four fit methods run through the pipeline on 5 nodes.

**What the path can achieve** (replicate 1, `rho_adapt = 1`, best compromise on the `lambda` scan; true edges kept / true zeros found)

| | n = 1000 | n = 10000 |
|---|---|---|
| `Delta = 0.1` | 51% / 69% | 82% / 82% |
| `Delta = 1` | 74% / 68% | 95% / 95% |

**First run with BIC at `Delta = 1`** (`fit_method = "cal_bic"`, `step_control = TRUE`, `scale_by_n = TRUE`, `lambda_grid = 10^seq(-5, -3, length.out = 5)`, `rho_adapt_grid = c(0.5, 1, 2)`, 10 replicates; files `Tsec10000/D10000_rep10_nobs<n>_CALbic_..._nscaled_stepctrl*`)

| `n.obs.stima` | selected | mean df (true 102) | true edges kept | true zeros found | bias `theta1` |
|---|---|---|---|---|---|
| 10000 | lambda 1e-5, rho_adapt 2, in all 10 | 91.5 | 89% | 98% | -0.114 |
| 1000 | lambda 1e-3 (9) or 3.2e-4 (1), rho_adapt 2 | 1 to 16 | 21% | 100% | -0.497 |

- At n = 10000 BIC now selects a model close to the true one (at `Delta = 0.1` it selected df 7). The selected pair is at a corner of the grid (smallest `lambda`, largest `rho_adapt`), so the grid should be extended in that direction before reading too much into it.
- At n = 1000 BIC still selects an almost empty graph, and 30% of the fits at the selected corner stopped at `maxiter.cal`.
- "True edges kept" in the two run rows is `prop.support.kept` of the summary, which also counts the 20 diagonal entries.

### 11. `mef_gauss_newton()`: Gauss-Newton with step control (`step_control = TRUE`)

Files: `functions/GrOU_functions_reorganized.R` (`mef_gauss_newton()`, new `expm_frechet()`, `grou_fit_tag()`), `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `cGrOU_plot.R`

**Problem.** The original iteration takes a full Newton step on `constrained_mef() = 0` at every iteration. At `Delta = 1` its Jacobian is inaccurate and indefinite away from the solution, nothing limits the step, and the iterates run off to the spurious solution with very large mean reversion (`Phi ~ 0`), where the estimating function vanishes. On the `Delta = 1` data none of 30 fits was usable (entry 10).

**New option `step_control = TRUE`** (default `FALSE`: the original iteration, reproduces the saved fits exactly).

It minimises the least-squares criterion `S(gamma) = 0.5 * sum_t ||Y_t - Phi(gamma) Y_{t-1}||^2`, `Phi = expm(-Delta Q)`:

1. **Gradient**, exact: `grad S = Delta * R' vec(L(-Delta Q'; N))`, `N = sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}'`, with `L` the derivative of the matrix exponential (`expm_frechet()`, one 2d x 2d exponential).
2. **Direction** `p` from `H p = -grad S`, `H = Delta^2 R'(D' x I)R`, `D = sum_t (Phi Y_{t-1})(Phi Y_{t-1})'`. This is the D-term of `compute_jac_mat()`; it is positive semidefinite, so `p` always points downhill.
3. **Step length**: start at 1 and halve until `S(gamma + t p) <= S(gamma) + 1e-4 * t * grad' p` (Armijo rule).
4. **Refinement**: the minimiser of the parabola through `S(gamma)`, its slope and `S(gamma + t p)` is tried and kept if it lowers `S`. Without it, a few fits oscillated for hundreds of iterations with steps of size 3e-4.
5. **Stop** when the step is small (same rule as before) or `S` decreases by less than `1e-12 * S`.

`S` can only decrease, and at the spurious solution `S` is large, so the iteration cannot go there.

**The estimator changes slightly.** `constrained_mef()` uses `N Phi'` where the exact gradient has `L(-Delta Q'; N)`; the two agree to first order in `Delta`. With `step_control = TRUE` the estimator is exactly the least-squares estimator.

**New outputs** with `step_control = TRUE`: `converged`, `criterion` (S per iteration), `step_length`, `grad_norm`. New argument `gamma_init` (starting value).

**Main**: `mef_step_control <- FALSE` (new setting; renamed `step_control` in entry 12). It applies to `fit_method = "mef"` only; file names end in `_MEF_stepctrl`. The first-stage fit inside the penalised methods, and the penalised fit itself (`cal_mef_admm()`), still use the original iteration, so **the penalised estimators still cannot be used at `Delta = 1`**.

**Results, 20 nodes, 10 replicates** (mean distance of `gammahat` from the truth)

| `n.obs.stima` | `Delta = 0.1`, original | `Delta = 0.1`, step control | `Delta = 1`, original | `Delta = 1`, step control |
|---|---|---|---|---|
| 1000 | 3.220 | 3.221 | not usable | 1.398 |
| 5000 | 1.189 | 1.189 | not usable | 0.591 |
| 10000 | 0.821 | 0.821 | not usable | 0.427 |

- All 60 step-controlled fits converged: 4 to 6 iterations at `Delta = 0.1`, 9 to 22 at `Delta = 1`, under 0.5 s each.
- At `Delta = 0.1` the two estimates of the same replicate differ by 0.03 to 0.06 (n = 1000) and 0.003 to 0.005 (n = 10000), i.e. about 1% of the estimation error.
- At `Delta = 1`: bias of `theta1` +0.040 / +0.004 / -0.009, of `theta2` +0.019 / +0.005 / +0.003.
- Fits saved in `results/GrOU/W20/Tsec10000/` as `D10000_rep10_nobs<n>_MEF_stepctrl*` (computed in Claude's workspace, R 4.3.3).

### 10. Simulation directly at the sampling interval (`sim_method = "sampled"`); unpenalised fits at `Delta = 0.1` and `Delta = 1`

Files: `functions/GrOU_functions_reorganized.R` (new `c_grou_sim_sampled()`), `simulation_scripts/GrOU/cGrOU_sim.R`, `cGrOU_main.R`

**Why.** To have 10000 observations at `Delta = 1` the process must run for `Tsec = 10000`. On the fine grid (`delta = 1e-4`) that is `nT = 1e8` points per path, 16 GB per replicate, which the existing simulator cannot hold in memory.

**`c_grou_sim_sampled()`** simulates only the sampled points and has exactly the same distribution as the fine-grid simulator followed by sampling (Gaussian innovations):

- the fine scheme is `y_t = phi y_{t-1} + sqrt(delta) e_t` with `phi = expm(-delta Q)`;
- over `step` fine steps it is a Gaussian AR(1) with coefficient `Phi = expm(-step delta Q)` and innovation covariance `V = delta sd^2 sum_{j < step} phi^j phi^j'`;
- `V` is obtained from `V - phi V phi' = delta sd^2 (I - Phi Phi')`.

Checks: `V` equals the brute-force sum to 1e-12 (step 1000 and 10000); at `Delta = 0.1` the new simulator reproduces the variance (0.586 vs 0.587) and lag-1 autocorrelation (0.9184 vs 0.9186) of the existing fine-grid data.

**New setting** in main: `sim_method <- "fine_grid"` (default, unchanged behaviour) or `"sampled"`.

**Data set `Delta = 1`** (in `results/GrOU/W20/Tsec10000/`, files `D10000_*`): main with `Tsec <- 10000`, `sampling_freq_on_sim <- 1/10000`, `sim_method <- "sampled"`, `run_sim <- TRUE`; 10 replicates, 20 x 10000, seeds `set.seed(i*2)` as before. Same number of observations as the `Delta = 0.1` data, ten times the time span.

**Unpenalised fits, current `mef_gauss_newton()` unchanged** (`fit_method <- "mef"`, 10 replicates, computed in Claude's workspace, R 4.3.3)

| `n.obs.stima` | `Delta = 0.1` (`Tsec1000/D1000_*_MEF`) | `Delta = 1` (`Tsec10000/D10000_*_MEF`) |
|---|---|---|
| 1000 | all converged, mean distance from the truth 3.22 | 6 failed with an error, 4 stopped at 100 iterations |
| 5000 | all converged, 1.19 | 5 failed, 5 stopped at 100 iterations |
| 10000 | all converged, 0.82 | 4 failed, 6 stopped at 100 iterations |

- At `Delta = 0.1`: bias of `theta1` -0.011 / -0.018 / -0.014, of `theta2` +0.202 / +0.039 / +0.020.
- At `Delta = 1` **none of the 30 fits is usable**: the Gauss-Newton iteration diverges (distances from the truth mostly between 30 and 220). The summaries and plots of these fits are in the folder but are not meaningful.
- For comparison, a step-controlled Gauss-Newton on the least-squares criterion (prototype, not in the repository) converges on the same `Delta = 1` data with mean distance 1.40 / 0.59 / 0.43.

### 9. `lambda` on the scale of the averaged estimating function (`scale_by_n`); automatic initial `rho_admm`

Files: `functions/GrOU_functions_reorganized.R` (`cal_mef_admm()`, `grou_fit_tag()`, `format_dec_for_filename()`), `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `cGrOU_plot.R`

**`scale_by_n`** (new argument of `cal_mef_admm()`, default `FALSE`; set to `TRUE` in main)

- The estimating function `G_n` is a sum over the `n - 1` transitions, so in `0.5 ||G_n||^2 + lambda * penalty` the same `lambda` is a weaker penalty in a longer sample.
- With `scale_by_n = TRUE`, `lambda` refers to the averaged function `G_n / (n - 1)`. Since `0.5 ||G_n/(n-1)||^2 + lambda * penalty` times `(n-1)^2` is the original criterion with `lambda * (n-1)^2`, the function simply uses `lambda * (n-1)^2`. **Same estimator, only `lambda` is relabelled** (checked: identical `z` and number of iterations).
- Effect: one grid means the same for every `n.obs.stima`, and inside `cv_cal_mef()` for every fold. Before, CV chose `lambda` on training blocks of 50 to 90% of the sample and applied it to the full sample, where it was up to 4 times weaker.
- The value actually used is returned as `lambda_used`.

**Main settings changed**

| Setting | Before | Now |
|---|---|---|
| `scale_by_n` | (did not exist) | `TRUE` |
| `lambda_grid` | `10^seq(-1, 1, length.out = 5)` | `10^seq(-7, -5, length.out = 5)` |
| `rho_admm` | `1` | `"auto"` |

The new grid equals the old one at `n.obs.stima = 1000` (0.1 to 10 on the summed scale) and moves up with n: 2.5 to 250 at 5000, 10 to 1000 at 10000. To reproduce the first runs: `scale_by_n <- FALSE`, the old grid, `rho_admm <- 1`.

**File names**: fits with `scale_by_n = TRUE` end in `_nscaled`, e.g. `D1000_rep10_nobs1000_CALcv_wMEF_lam1em07-1em05_rho0p5-2_nscaled`. Very small numbers are written in scientific form (`1e-07` → `1em07`); before they would all have been written as `0`.

**`rho_admm = "auto"`** (new option of `cal_mef_admm()`)

- `rho` does not change the solution, only the speed. `"auto"` starts from `trace(J'J) / trace(R'R)` at the starting value, which puts the two terms of the gamma-update system `J'J + rho R'R` on the same scale whatever n, `Delta` and d. The doubling/halving rule then continues as before.
- Why: the value where `rho` settles grows roughly like n^2 (about 30 to 130 at n = 1000, 5 000 to 70 000 at n = 10000), so a fixed start of 1 needs more and more doublings.
- Measured on replicate 1, n = 1000, the 15 fits of the grid: 179 s with `"auto"`, 256 s with `rho_admm = 1`, same sparsity patterns up to 1 or 2 entries in the slowest fits.
- The automatic start is 10 to 60 times above where `rho` settles; it is not tuned further.

**Timings with the new settings** (replicate 1, 15 fits of the grid on the full sample, one core of Claude's workspace): 179 s at n = 1000, 363 s at 5000, 511 s at 10000. Five of the 45 fits stop at `maxiter.cal = 1000`, all with strong penalties (near-empty graphs), and in some of the slow fits `rho` still changes after iteration 400.

### 8. New fit method `"cal_bic"`: (lambda, rho_adapt) selected by BIC

Files: `functions/GrOU_functions_reorganized.R` (new `cal_df()`, `cgrou_bic()`, `bic_cal_mef()`; `grou_fit_tag()`), `simulation_scripts/GrOU/cGrOU_fit.R`, `cGrOU_main.R`, `cGrOU_plot.R`

**How it works.** For each replicate, every (`lambda`, `rho_adapt`) of the grid is fitted once on the full sample with `cal_mef_admm()` (first-stage fit computed once). Each fit gets

```
BIC = N * log(RSS / N) + df * log(N)
```

and the pair with the smallest BIC is kept. There is no data splitting and no refit: the fit that is scored is the fit that is returned. About 5 times cheaper than `"cal_cv"`.

| Term | Definition | Why |
|---|---|---|
| `RSS` | sum over t and nodes of `(Y_t - expm(-Delta * Qhat) Y_{t-1})^2`, with `Qhat` built from the sparse estimate `z` | in-sample one-step-ahead prediction error; the same loss CV uses, but on the data the model was fitted to |
| `N` | `d * (n.obs.stima - 1)` | number of scalar observations entering `RSS` |
| `N * log(RSS/N)` | | -2 x maximised Gaussian log-likelihood of the transitions with innovation covariance `sigma^2 * I`, constants dropped |
| `df` | `q - rank(R[zero rows of z, ])` | number of free parameters left once the zeros of `z` are imposed |

- **Degrees of freedom** (`cal_df()`). The d^2 entries of vec(Q) are not free: they are tied by the constraints in `R` (constant diagonal, constant row sums), so only `q` are. Counting the non-zero entries of `z` (what `effective_dof()` does) overstates the number of parameters. `cal_df()` returns the dimension of the set of `gamma` compatible with the zero pattern. Check on the true 20-node Q: 1 common diagonal + 120 off-diagonal non-zeros - 19 row-sum constraints = 102, and `cal_df(c(Q), R)` = 102 (the non-zero count is 140).
- **Sample size in the penalty**: `log(N)` with `N = d (n - 1)`, as in the existing `grou_sigma2_bic(sigma_method = "trace")`; `cgrou_bic()` gives the same value as that function (checked). Using `log(n - 1)` instead would lower the price per parameter by `log(d)`.
- **Working assumption**: innovations with covariance `sigma^2 * I`. This is what the simulation uses on the fine grid; after sampling at `Delta = 0.1` it holds only approximately.

**References.** Schwarz (1978), *Ann. Statist.* 6, 461-464 (BIC). Zou, Hastie, Tibshirani (2007), *Ann. Statist.* 35, 2173-2192 (df of the lasso = number of non-zeros). Tibshirani, Taylor (2012), *Ann. Statist.* 40, 1198-1232 (df of the generalized lasso = dimension of the null space of the inactive constraints). Wang, Li, Tsai (2007), *Biometrika* 94, 553-568 (BIC to select the tuning parameter of a penalised estimator). The references are cited from memory; check volume and pages before quoting them.

**Usage.** `fit_method <- "cal_bic"` in main, or `fit_method=cal_bic` on the command line. Works with the three `adapt_weights` options and with single-value grids (nothing to select: fitted directly).

**Outputs.** As for `"cal_cv"` (`<fit_tag>.rds` with `best_lambda`, `best_rho_adapt`, `gammahat`, `kappahat`; `_summary.csv`; `_selected.csv`), plus `<fit_tag>_bic.csv`: per grid point, averaged over replicates, the BIC distance from the selected model, `df`, number of zeros, `sigma2hat`, how often it was selected. The full table per replicate (with `rss` and `df`) is in `fit_res$fits[[i]]$bic$summary`, so other criteria (AIC, Hannan-Quinn) can be computed afterwards without refitting.

**Tested** on 5 nodes (adaptive, plain lasso, single pair, command line) and on replicate 1 of the 20-node data.

**Finding on the 20-node data (replicate 1, grid `10^seq(-1, 1, length.out = 5)` x `c(0.5, 1, 2)`): BIC selects almost empty graphs.**

| `n.obs.stima` | BIC selects | df selected | zeros selected | true df / zeros |
|---|---|---|---|---|
| 1000 | lambda 1, rho_adapt 2 | 1 | 367 | 102 / 260 |
| 10000 | lambda 10, rho_adapt 2 | 7 | 355 | 102 / 260 |

- This is not a grid problem. Evaluated at the **true Q**, the BIC is higher (worse) than at the selected near-empty model, by 953 (n = 1000) and 762 (n = 10000).
- Reason: the network adds very little to one-step prediction at `Delta = 0.1`. Going from the selected model to the true one improves `N log(RSS/N)` by 0.5 per extra parameter at n = 1000 and 4.2 at n = 10000, while BIC charges `log(N)` = 9.9 and 12.2 per parameter.
- On the same fits, lighter criteria select: Hannan-Quinn (`2 log log N` = 5.0 per parameter) df 26 at n = 10000; AIC (2 per parameter) df 121, zeros 241 at n = 10000 and df 25 at n = 1000.
- The gain per parameter grows about linearly in n, so BIC should start to recover the graph only for n well above 10000 at this `Delta` (rough extrapolation: around 30000).

---

## 2026-10-02

### 7. Ready for non-interactive runs on a cluster

Files: `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_fit.R`, `functions/GrOU_functions_reorganized.R`, `functions/CAL_LS_functions.R`, `functions/GVAR_functions.R`, new `hpc/run_cGrOU.sh`, `hpc/install_packages.R`, `logs/`

- **Workers from the scheduler**: `n_workers` is the number of CPUs of the Slurm job (`SLURM_CPUS_PER_TASK`), 10 outside Slurm. Never more workers than replicates.
- **Checkpoint per replicate** (`run_mc_fits`): each replicate is saved by its worker as soon as it finishes, in `<fit_tag>_checkpoint_parts/rep_<i>.rds`. A killed job loses only the replicates being fitted.
  - Replicates are no longer split into batches of `checkpoint_every`, which limited the parallelism to the batch size. That argument is now ignored and was removed from main.
  - `restart_fit` now defaults to `FALSE`: an interrupted run is continued. The checkpoint is deleted when the run completes, so a checkpoint on disk always means an interrupted run.
  - The settings of the run are stored with the checkpoint; resuming with different settings stops with an error.
- **Progress in the log**: one line per finished replicate when not interactive (`[time] replicate 3 done (512.4s) (3/10)`); a progress bar in RStudio.
  - This also repairs the progress bar in RStudio: since entry 3 it was silently disabled, because `handlers(global = TRUE)` was wrapped in `try()`, where it always fails.
- **Command line**: settings of the sections WHAT TO RUN and FIT can be overridden as `name=value`, e.g. `Rscript simulation_scripts/GrOU/cGrOU_main.R n.obs.stima.grid=5000 fit_method=cal_grid`. Unknown names stop the script immediately.
- **Optional packages**: `ADMM`, `CVXR`, `tsDyn`, `fastmatrix`, `float` are attached only if installed. The GrOU scripts do not use them. On your PC nothing changes.
- **`setting_info.RData`** is written under a temporary name and then renamed, so several jobs can start at the same time.
- **Job script** `hpc/run_cGrOU.sh` (Slurm, one node, BLAS threads set to 1) and `hpc/install_packages.R`. `.gitattributes` keeps `*.sh` with LF line endings. Instructions in `README.md`.

**Tested** with `Rscript` on Linux, R 4.3.3, without the five optional packages: progress lines, command-line overrides, a run killed midway and resubmitted (result identical to the uninterrupted run), resume with changed settings (stops with an error), `restart_fit=TRUE`.

**Not tested**: the job script on a real Slurm cluster. The `module load` line is the example from the UNIGE HPC documentation and may need a newer R version.

### 6. CV folds with the same proportions for every sample size; settings for the first full run

Files: `simulation_scripts/GrOU/cGrOU_fit.R`, `cGrOU_main.R`

- **CV folds**: the defaults no longer depend on a table of sample sizes. For every `n.obs.stima`: `min_train = n/2`, `k = n/10`, i.e. 5 folds (1000 → 500/100, 5000 → 2500/500, 10000 → 5000/1000). Only `n = 5000` changes (was 1000/1000, 4 folds). `cv_min_train` and `cv_k` in main still override the defaults.
- **Main**: `n.obs.stima.grid <- c(1000, 5000, 10000)` and `run_sim <- FALSE`, because the sampled paths for 20 nodes, `Tsec = 1000`, `D1000` are already in `results/`.

**Planned run 1** (not run yet: started in Claude's workspace on 2026-10-02 17:29 and stopped after about 2 minutes at Alice's request, no results produced): 20 nodes, `Tsec = 1000`, sampling 1/1000 (`Delta = 0.1`), 10 replicates, `fit_method = "cal_cv"`, `adapt_weights = "mef"`, `lambda_grid = 10^seq(-1, 1, length.out = 5)`, `rho_adapt_grid = c(0.5, 1, 2)`, `rho_admm = 1`, `maxiter.cal = 1000`, tolerances `1e-6`, `n.obs.stima` = 1000, 5000, 10000. These are the settings now in `cGrOU_main.R`.

### 5. `cal_mef_admm` returns `rho_admm_history`

File: `functions/GrOU_functions_reorganized.R`

- New element in the returned list: `rho_admm_history`, the ADMM penalty `rho` used at each iteration (length `niter`; the first value is the input `rho`). Estimates are unchanged.
- Purpose: check that `rho` stops changing after a few iterations, which is the condition under which the fixed-`rho` convergence theory applies.
- `cGrOU_fit.R` keeps it in the saved fits, also with `save_full_fits = FALSE`.

How to check one fit:

```r
h <- fit$rho_admm_history
rle(h)                              # values of rho and how many iterations each was used
max(which(diff(h) != 0)) + 1        # last iteration that started with a new rho
```

On the 48 test fits of entry 4: 2 to 8 changes per fit; the last change is at iteration 19 in the median (range 8 to 127), i.e. at 12% of the run in the median and 86% at most.

### 4. `cal_mef_admm`: rescale the scaled dual `u` when `rho` changes

File: `functions/GrOU_functions_reorganized.R`

**Why.** The code uses the scaled form of ADMM, where `u = y / rho` and `y` is the Lagrange multiplier of the constraint `R gamma = z`. The rule that doubles or halves `rho` left `u` unchanged, so the implied multiplier `y = rho * u` was doubled or halved at every change. To keep `y` the same, `u` must be multiplied by `rho_old / rho_new`.

**Change.**

```r
if (r_norm[k]/eps_pri > 10*s_norm[k]/eps_dual) {
  rho <- 2*rho
  u   <- u/2
} else if (s_norm[k]/eps_dual > 10*r_norm[k]/eps_pri) {
  rho <- rho/2
  u   <- 2*u
}
```

**Reference.** Boyd, Parikh, Chu, Peleato, Eckstein (2011), *Distributed Optimization and Statistical Learning via the Alternating Direction Method of Multipliers*, Foundations and Trends in Machine Learning 3(1), 1-122, Section 3.4.1.

**Effect, checked on 48 fits** (5 nodes; 4 replicates x 1000/2000 obs x lambda 0.1/1/10 x weights MEF/none; `maxiter = 3000`, tolerances `1e-6`):

| | before | after |
|---|---|---|
| fits converged before `maxiter` | 15 / 48 | 48 / 48 |
| iterations (converged fits) | | median 167, range 87 to 341 |
| final primal residual `‖R gamma - z‖` | median 0.08 | at most 7e-6 |

- The estimates change: before, `z` was returned from a non-converged run and had more zeros (e.g. 14 instead of 3 of 25 entries in one fit).
- Also converges with 20 nodes (2 replicates, 1000 obs, lambda 0.1 and 1: 170 and 296 iterations on average).
- **Any CAL result computed before this commit should be recomputed.**

**Not done.** No option to keep `rho` fixed was added: with the rescaling all test fits converged, so there was no evidence that it is needed.

### 3. GrOU Monte Carlo scripts: three fit methods selectable from the main script

Files: `simulation_scripts/GrOU/cGrOU_main.R`, `cGrOU_sim.R`, `cGrOU_fit.R`, `cGrOU_plot.R`

**`cGrOU_main.R`** now holds all the settings.

| Setting | Values | Meaning |
|---|---|---|
| `run_sim`, `run_fit`, `run_plot` | `TRUE` / `FALSE` | skip a step, e.g. refit other methods on the same data |
| `fit_method` | `"mef"` | (a) unpenalised estimator, `mef_gauss_newton()` |
| | `"cal_grid"` | (b) `cal_mef_admm()` on the full sample for every (`lambda`, `rho_adapt`) of the grid |
| | `"cal_cv"` | (c) (`lambda`, `rho_adapt`) chosen by `cv_cal_mef()`, then refit on the full sample |
| `adapt_weights` | `"mef"` | weights from a first-stage unpenalised fit (CAL), **default** |
| | `"gamma0"` | weights from the true parameter (oracle CAL) |
| | `"none"` | `fit_adapt = FALSE`, plain constrained lasso; `rho_adapt_grid` is ignored |
| `lambda_grid`, `rho_adapt_grid` | vectors | a single value is allowed in both |

Special cases:

- (b) with one `lambda` and one `rho_adapt` = single fixed-penalty fit.
- (c) with one grid of length 1: that hyperparameter is held fixed and CV runs over the other.
- (c) with both of length 1: nothing to select, CV is skipped and the model is fitted directly (identical to (b), checked).

Other settings moved to main: `maxiter.mef`, `maxiter.cal`, `rho_admm`, `abstol.cal`, `reltol.cal`, `cv_min_train`, `cv_k`, `cv_window`, `parallel`, `n_workers`, `checkpoint_every`, `restart_fit`, `save_full_fits`, `save_ysim`, `plots_per_grid_point`.

**Bugs fixed**

- Paths pointed to `simulation_studies/` (folder does not exist) → now `simulation_scripts/` for inputs and `results/GrOU/W<d>/Tsec<Tsec>/` for outputs; the output folder is created if missing.
- `cGrOU_plot.R`: `results = cal_cv_summary` overwrote the file just loaded, `n.obs.stima = 1000` was hard-coded, and the file name did not match what the fit script saved. The name now comes from `grou_fit_tag()` in both scripts.
- Boxplot subtitles showed the sampling frequency as `Delta`; they now show the sampled interval.
- `plan(multisession)` was called again at every `n.obs.stima` and `plan(sequential)` was commented out: workers are now started once, reused across `n.obs.stima`, and released at the end of main.
- `n.obs.stima` larger than the sample now stops with an error (was only a message).
- CV fold sizes were defined only for `n.obs.stima` = 1000, 5000, 10000; other values now default to `min_train = n/2`, `k = n/10`.
- Sampling indices are computed with `round()`/`seq()` (same values, safe against floating point).
- Simulation timing message said minutes but printed seconds.

**Behaviour changes to be aware of**

- Default adaptive weights are now the first-stage fit (`"mef"`); the previous active code used the true `gamma0`.
- In (b) and (c) the first-stage fit is computed once per replicate (or per fold) and reused over the grid.
- `abstol`/`reltol` = `1e-6` for all ADMM fits. Before, CV fits used `1e-8` and the final fit `1e-6`.
- Fine-grid paths are not kept unless `save_ysim = TRUE` (20 nodes, `nT = 1e7`: 1.6 GB per replicate). Seeds are unchanged (`set.seed(i*2)`), so paths are reproducible.
- ADMM fits are stored without `gamma.hist`, `resids`, `J` unless `save_full_fits = TRUE`.
- A fit that throws an error is stored as `NA` (with the message in `fit_res$fits`) and the run continues; the plot script drops those replicates and reports how many.
- Superseded commented code was removed from the fit script (still in git history, commit `eb6e1c7`). Timing notes and the commented network-plot block are kept.

**Outputs** (in `results/GrOU/W<d>/Tsec<Tsec>/`)

- `<fit_tag>.rds`: list with `gammahat`, `kappahat`, `niter`, `fits`, `times`, `meta`; plus `grid` for (b), and `best_lambda`, `best_rho_adapt` for (c). For (b), `gammahat` is `[q x Bstima x G]` and `kappahat` is `[d^2 x Bstima x G]`, with `G` = number of grid points.
- `<fit_tag>_summary.csv`: one row per fit configuration with bias/MSE of theta, MSE of gamma and kappa, support recovery, mean number of iterations, share of fits stopped by `maxiter`.
- `<fit_tag>_selected.csv`: (c) only, how often each (`lambda`, `rho_adapt`) was selected.
- `plots/<fit_tag>_*.pdf`: boxplots of gammahat and thetahat, zero pattern; for (b) with several grid points also boxplots across the grid.

**Tested** in R 4.3.3 on small settings (5 nodes, 4 replicates; 20 nodes, 2 replicates): all three methods, the three weight options, single-value grids, parallel and sequential, resume from checkpoint, plot-only run. The full default setting (20 nodes, `Tsec = 1000`) was not run.

**Noticed, not changed**

- [x] `cal_mef_admm`: `rho` is doubled/halved during the iterations but the scaled dual `u` is not rescaled, and the ADMM does not converge. **Fixed in entry 4.**
- [ ] `mat_to_par` (`GVAR_functions.R`): when the matrix is not exactly "star", `theta1` is computed from the first row only (`rowSums(mat)[1] - theta2`).
- [ ] `cv_cal_mef`: if the first-stage fit fails in a fold, the comment says "fall back to no adaptive weighting", but `fit_adapt = NULL` is passed and the fold ends up as `NA`.
- [ ] `cv_lambda_cal_mef_admm` and `d_loss_mef_constrained` call other functions with outdated arguments (`weights =`, `vec.r` passed in the place of `R_sparse`). Not used by the scripts.

### 2. Fix plain-lasso fit in `cal_mef_admm`, add `grou_fit_tag()`

File: `functions/GrOU_functions_reorganized.R`

- **`cal_mef_admm`, `fit_adapt = FALSE`**: failed with `non-numeric argument to binary operator`, because `weights` was only defined in the adaptive branches. Now set to unit weights, so the plain constrained lasso runs.
- **`cal_mef_admm`, initial value**: `exists("gamma_adapt")` → `exists("gamma_adapt", inherits = FALSE)`, so a variable called `gamma_adapt` in the global environment can no longer be picked up by mistake.
- **`cv_cal_mef`**: the warning "fit_adapt is FALSE, every rho_adapt gives identical results" is now raised only when `rho_adapt_grid` has more than one value.
- **New `grou_fit_tag()`**: builds the file name of a fit configuration (e.g. `D1000_rep10_nobs5000_CALcv_wMEF_lam0p1-10_rho0p5-2`). Used by both the fit and the plot script, so they always agree.

### 1. Reorganise repository for git

**What changed**

- Renamed the GrOU scripts to match how they are called:
  `cGrOU_mc_main.R` → `cGrOU_main.R`, `cGrOU_mc_sim.R` → `cGrOU_sim.R`,
  `cGrOU_mc_fit.R` → `cGrOU_fit.R` (`cGrOU_plot.R` unchanged).
- New `results/` folder for all simulation outputs (ignored by git, only its `README.md` is tracked).
- New `notes/` folder: moved `notes about code efficiency and modifications.md` and its pasted image out of `functions/`.
- Moved `functions/profiling/` → `profiling/` and stopped tracking it (9 `.Rprofvis` files, ~8 MB). Files are still on disk.
- Added `.gitignore` (results, profiling, `.rds`/`.RData`, R session files, OS files, `.obsidian/`).
- Added `.gitattributes` (`* text=auto`): line endings are normalised, so the "LF will be replaced by CRLF" warning goes away.
- Added `README.md` and this `CHANGELOG.md`.
- `simulation_scripts/graph/graph_sim.R`: fixed paths only (`functions/graph_functions.R`, outputs to `simulation_scripts/graph/`).

**Folder layout**

```
code_claude/
├── README.md, CHANGELOG.md, .gitignore, .gitattributes
├── functions/              R functions
├── simulation_scripts/
│   ├── graph/              graph_sim.R, W_*.csv, network pdfs
│   └── GrOU/               cGrOU_main.R, cGrOU_sim.R, cGrOU_fit.R, cGrOU_plot.R
├── results/                outputs (not tracked)
├── notes/                  working notes
└── profiling/              .Rprofvis (not tracked)
```
