# FUNCTIONS GrOU model


# packages ----------------------------------------------------------------

library(Matrix)
# optional: tsDyn is only needed by c_grou_sim()/grou_sim() with method = "var".
# Attached if installed, skipped otherwise (e.g. on a cluster).
if (requireNamespace("tsDyn", quietly = TRUE)) library(tsDyn)
library(psych)                                   # for trace of a matrix
library(dplyr)
library(future.apply)
library(progressr)




format_dec_for_filename <- function(x, digits = 4) {
  # values too small for `digits` decimals (e.g. lambda = 1e-7 on the scale of the averaged
  # estimating function) are written in scientific notation: 3.16e-07 -> "3p16em07"
  if (x != 0 && abs(x) < 10^(-digits)) {
    s <- format(signif(x, 3), scientific = TRUE)
    return(gsub("-", "m", gsub("\\.", "p", s)))
  }
  s <- sprintf(paste0("%.", digits, "f"), x)   # fixed decimal places -- consistent every time
  s <- sub("0+$", "", s)                       # strip trailing zeros
  s <- sub("\\.$", "", s)                      # strip a now-trailing "."
  gsub("\\.", "p", s)                          # "." -> "p"
}

grou_fit_tag <- function(method, adapt_weights = "mef",
                         lambda_grid = NULL, rho_adapt_grid = NULL,
                         sampling_freq, B, n.obs, scale_by_n = FALSE,
                         step_control = FALSE, curvature = "exact") {
  # File-name tag of one fit configuration of the MC study. Shared by cGrOU_fit.R (which saves
  # <tag>.rds) and cGrOU_plot.R (which loads it), so the two can never disagree on the name.
  #
  #   *method*         : "mef", "cal_grid", "cal_cv" or "cal_bic"
  #   *adapt_weights*  : "mef", "gamma0" or "none" (ignored when method == "mef")
  #   *lambda_grid*, *rho_adapt_grid* : grids; only their range enters the tag
  #   *sampling_freq*  : sampling frequency on the simulation grid (e.g. 1/1000)
  #   *B*              : number of replicates fitted
  #   *n.obs*          : number of observations used in each fit
  #   *step_control*   : TRUE if the fit used step_control = TRUE (mef_gauss_newton() or
  #                      cal_mef_admm()); adds "_ctrlG" (step control on 0.5 ||G_n||^2).
  #                      Files ending in "_stepctrl" come from the code before 2026-11-30, where
  #                      step_control = TRUE minimised the least-squares criterion S instead.
  #   *curvature*      : "exact" (no suffix) or "H" (adds "_curvH"), see cal_mef_admm()
  #   *scale_by_n*     : TRUE if lambda is on the scale of the averaged estimating function
  #                      (see cal_mef_admm()); adds "_nscaled", so that such fits are never
  #                      mixed up with fits where lambda is on the original scale
  #
  # e.g. "D1000_rep10_nobs5000_CALcv_wMEF_lam0p1-10_rho0p5-2"

  rng <- function(x) {
    x <- range(x)
    if (x[1] == x[2]) format_dec_for_filename(x[1])
    else paste0(format_dec_for_filename(x[1]), "-", format_dec_for_filename(x[2]))
  }

  base <- paste0("D", round(1 / sampling_freq), "_rep", B, "_nobs", n.obs)
  sfx  <- paste0(if (isTRUE(step_control)) "_ctrlG", if (identical(curvature, "H")) "_curvH")
  if (method == "mef") return(paste0(base, "_MEF", sfx))

  m <- switch(method, cal_grid = "CALgrid", cal_cv = "CALcv", cal_bic = "CALbic",
              stop("unknown method: ", method))
  w <- switch(adapt_weights, mef = "wMEF", gamma0 = "wGamma0", none = "lasso",
              stop("unknown adapt_weights: ", adapt_weights))

  tag <- paste0(base, "_", m, "_", w, "_lam", rng(lambda_grid))
  if (adapt_weights != "none") tag <- paste0(tag, "_rho", rng(rho_adapt_grid))
  if (isTRUE(scale_by_n)) tag <- paste0(tag, "_nscaled")
  paste0(tag, sfx)
}


# ---- 0. MODEL DEFINITION ----------------------------------------------

# continuous model
# dYt = - ( theta_2 I - theta_1 Abar ) Y_t dt + dL_t

# exact discrete model
# Yt = exp( - Delta Q) Y_t-1 + Zt

# Euler's discretization
# Yt = [ ( 1- theta_2 Delta)I - theta_1 Delta Abar ] Y_t-1 + Lt - L_t-1


# ---- 1. SIMULATION ----------------------------------------------

grou_sim <- function(nT, Delta, theta, W, rand.gen, y0 = NULL, method, ...){
  
  #   *nT*          : scalar               number of time points to sim
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *theta*       : [ 2 x 1 ]            parameter (theta_1, theta_2)
  #   *W*           : [ n x n ]            graph adjacency matrix
  #                                         n = number of nodes
  #   *rand.gen*    : function             random generator for the innovation term, called as
  #                                        rand.gen(n*nT, ...); e.g. rand.gen = rnorm
  #                                        (doc FIXED: previously listed a stale *sigmaeps* arg
  #                                        that isn't in the signature)
  #   *y0*          : NULL or [ n x 1 ]    initial point of the process
  #                                        if null, initialized randomly (normal)
  #   *method*      : character            discretization type; either "exact" or "euler" or "var"
  
  
  # build Q
  n <- nrow(W)
  Abar <- (rowSums(W)^(-1) %>% diag()) %*% W
  Q = theta[2] * diag(1, n) + theta[1] * Abar
  
  
  # initilization
  eps = rand.gen(n*nT,...) %>% matrix(nrow = n, ncol = nT, byrow = TRUE)
  y <- matrix(NA, nrow = n, ncol = nT)
  if(is.null(y0))
    y0 = rnorm(n)   # FIXED: was rnorm(nt) -- `nt` is undefined, `n` is nrow(W)
    
  
  # exact simulation
  if(method == "exact"){
    phi <- expm(- Delta * Q) %>% as.matrix()
   
    y[,1] = phi %*% y0 + sqrt(Delta)*eps[,1]
    for(t in 2:nT)
        y[,t] = phi %*% y[,(t-1)] + sqrt(Delta)*eps[,t]
    
  }
  
  # euler simulation
  if(method == "euler"){
    
    y[,1] = y0 - Delta * Q %*% y0 + sqrt(Delta)*eps[,1]
    for(t in 2:nT)
      y[,t] = y[,(t-1)] - Delta * Q %*% y[,(t-1)] + sqrt(Delta)*eps[,t]
  }
  
  # NOTE: method == "var" ignores `rand.gen` entirely -- VAR.sim() draws its own Gaussian
  # innovations from `varcov` below, so the innovation distribution silently differs from
  # the "exact"/"euler" branches whenever rand.gen != rnorm. The `eps` computed above is also
  # unused in this branch.
  # VAR simulation
  if(method == "var"){
    phi <- expm(- Delta * Q) %>% as.matrix()
    
    y = VAR.sim(phi, n = nT, lag = 1, include = "none", starting = y0,
                varcov = diag(rep(Delta,n)))
    y = t(y)
  }
  
  return(y)
}

c_grou_sim <- function(nT, Delta, R, vec.r=NULL, gamma, rand.gen, y0 = NULL, method, ...){

  #   *nT*          : scalar               number of time points to sim
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *R*           : [ n^2 x q ]          matrix of parameter constraints, q is the number of free parameters
  #   *vec.r*       : [ n^2 x 1 ]          vector of parameter shift ; if NULL, it's set to zero
  #                                        (doc FIXED: was labeled *r*, doesn't match the vec.r arg)
  #   *gamma*       : [ q x 1 ]            unconstrained parameters
  #   *rand.gen*    : function             random generator for the innovation term
  #   *y0*          : [ n x 1 ]            initial point of the process; if NULL, it's set to zero
  #   *method*      : character            discretization type; either "exact" or "euler" or "var"
  

  # build Q
  n <- sqrt(nrow(R))
  if(is.null(vec.r)){
    vec.r = rep(0,n^2)
  }
  kappa = R %*% gamma + vec.r
  Q = matrix(kappa, nrow = n)
  
  
  # initilization
  eps = rand.gen(n*nT,...) %>% matrix(nrow = n, ncol = nT, byrow = TRUE)
  y <- matrix(NA, nrow = n, ncol = nT)
  if(is.null(y0))
    y0 = rep(0, n)
  
  
  # exact simulation
  if(method == "exact"){
    phi <- expm(- Delta * Q) %>% as.matrix()
    
    y[,1] = phi %*% y0 + sqrt(Delta)*eps[,1]
    for(t in 2:nT)
      y[,t] = phi %*% y[,(t-1)] + sqrt(Delta)*eps[,t]
    
  }
  
  # euler simulation
  if(method == "euler"){
    
    y[,1] = y0 - Delta * Q %*% y0 + sqrt(Delta)*eps[,1]
    for(t in 2:nT)
      y[,t] = y[,(t-1)] - Delta * Q %*% y[,(t-1)] + sqrt(Delta)*eps[,t]
  }
  
  # NOTE: method == "var" ignores `rand.gen` entirely -- VAR.sim() draws its own Gaussian
  # innovations from `varcov` below, so the innovation distribution silently differs from
  # the "exact"/"euler" branches whenever rand.gen != rnorm. The `eps` computed above is also
  # unused in this branch.
  # VAR simulation
  if(method == "var"){
    phi <- expm(- Delta * Q) %>% as.matrix()
    
    y = VAR.sim(phi, n = nT, lag = 1, include = "none", starting = y0,
                varcov = diag(rep(Delta,n)))
    y = t(y)
  }
  
  return(y)
}

c_grou_sim_sampled <- function(n.obs, delta, step, R, vec.r = NULL, gamma, sd = 1, y0 = NULL){

  # Simulate the constrained GrOU process directly at the sampling interval Delta = step * delta,
  # WITHOUT building the path on the fine grid.
  #
  # The result has exactly the same distribution as
  #     y <- c_grou_sim(n.obs * step, delta, R, vec.r, gamma, rand.gen = rnorm, sd = sd, method = "exact")
  #     y[, seq(step, n.obs * step, by = step)]
  # but costs n.obs steps instead of n.obs * step, and needs no memory for the fine path
  # (with step = 10000 and n.obs = 10000 the fine path would have 1e8 columns).
  #
  # Why it is the same: the fine scheme is  y_t = phi y_{t-1} + sqrt(delta) e_t,  e_t ~ N(0, sd^2 I),
  # phi = expm(-delta Q). Iterating it `step` times gives
  #     y_{t+step} = phi^step y_t + sqrt(delta) * sum_{j=0}^{step-1} phi^j e_{t+step-j},
  # a Gaussian AR(1) with coefficient  Phi = phi^step = expm(-step delta Q)  and innovation covariance
  #     V = delta sd^2 sum_{j=0}^{step-1} phi^j phi^j',
  # which is the solution of  V - phi V phi' = delta sd^2 (I - Phi Phi').
  # Only Gaussian innovations are covered (rand.gen = rnorm in c_grou_sim()).
  #
  #   *n.obs*   : scalar               number of sampled observations to simulate
  #   *delta*   : scalar               step of the fine grid
  #   *step*    : integer              number of fine steps between two observations
  #   *R*       : [ n^2 x q ]          matrix of parameter constraints
  #   *vec.r*   : [ n^2 x 1 ]          vector of parameter shift ; if NULL, it's set to zero
  #   *gamma*   : [ q x 1 ]            unconstrained parameters
  #   *sd*      : scalar               standard deviation of the innovations e_t
  #   *y0*      : [ n x 1 ]            value of the process at time 0; if NULL, it's set to zero
  #
  # OUTPUT
  #   [ n x n.obs ] matrix; column k is the process at time k * step * delta.

  n <- sqrt(nrow(R))
  if(is.null(vec.r)) vec.r = rep(0, n^2)
  Q = matrix(R %*% gamma + vec.r, nrow = n)

  phi <- expm(- delta * Q) %>% as.matrix()            # one fine step
  Phi <- expm(- step * delta * Q) %>% as.matrix()     # `step` fine steps

  # innovation covariance over `step` fine steps (discrete Lyapunov equation, solved in vec form)
  V <- solve(diag(n^2) - kronecker(phi, phi),
             as.numeric(delta * sd^2 * (diag(n) - Phi %*% t(Phi))))
  V <- matrix(V, nrow = n)
  L <- t(chol((V + t(V)) / 2))                        # V = L L'

  eps <- L %*% matrix(rnorm(n * n.obs), nrow = n, ncol = n.obs)

  y <- matrix(NA, nrow = n, ncol = n.obs)
  if(is.null(y0)) y0 = rep(0, n)

  y[,1] = Phi %*% y0 + eps[,1]
  if (n.obs > 1)
    for(k in 2:n.obs)
      y[,k] = Phi %*% y[,(k-1)] + eps[,k]

  return(y)
}

conditional_expectation <- function(M, theta, Delta, nT, W, sigmaeps, method, y0){
  
  #   *M*           : scalar               number of indep trajectories
  #   *theta*       : [ 2 x 1 ] vector     (theta1, theta2)
  #   *Delta*       : scalar               time interval
  #   *nT*          : scalar               number of time points to use
  #   *W*           : [ n x n ] matrix     adjacency matrix
  #   *sigmaeps*    : scalar               variance of the error term (diag matrix)
  #   *y0*          : NULL or [ n x 1 ]    initial point of the process
  #                                        if null, initialized randomly (normal)
  #   *method*      : character            discretization type; either "exact" or "euler"
  
  # NOTE (3 things worth checking before trusting this function):
  #  1. grou_sim()'s 5th positional argument is `rand.gen`, a *function* (see grou_sim()'s doc) --
  #     but `sigmaeps` here is documented as a *scalar* variance. As written this passes a scalar
  #     where grou_sim() expects something it can call as rand.gen(n*nT, ...), which will error.
  #     If you want to keep a scalar-variance interface here, wrap it first, e.g.
  #     rand.gen <- function(n, ...) rnorm(n, sd = sqrt(sigmaeps)), and pass that instead.
  #  2. This function's own `method` argument is never used -- the call below hardcodes
  #     method = "exact" regardless of what's passed in.
  #  3. This function's own `y0` argument is never used either -- it's always overridden to
  #     rep(0,n) in the call below.
  n = nrow(W)
  
  # smaller step to simulate the trajectories
  delta = Delta / nT
  
  # simulate M trajectories
  y_sim = list()
  for(i in 1:M)
    y_sim[[i]] = grou_sim(nT, delta, theta, W, sigmaeps, method = "exact",
                          y0 = rep(0,n))
  
  # compute the approximated conditional expectation
  last_columns = sapply(y_sim, function(mat) mat[,ncol(mat)])
  return(last_columns %>% rowMeans())
}


# ---- 2. ESTIMATION -- theta = (theta1, theta2)  ----------------------------------------------

GrOU_ls <- function(theta, datas, Delta, Abar){
  
  #   *theta*       : [ 2 x 1 ]  vector    theta = c(theta_1, theta_2)
  #   *datas*       : [ n x nT ] matrix    observed time series
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *Abar*        : [ n x n ]  matrix    row normalized adjacency matrix
  #
  # OUTPUT
  #   scalar: least-squares objective sum_t (Y_t - phi Y_{t-1})'(Y_t - phi Y_{t-1}); minimize
  #   this over theta (e.g. with optim()) to get the unconstrained LS estimator.
  
  
  n = nrow(Abar)
  nT = dim(datas)[2]
  
  # build phi
  Q = theta[2] * diag(1, n) + theta[1] * Abar
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  vec <- c(0, rep(NA, nT-1))
  
  for(i in 2:nT)
    vec[i] = t(datas[,i] - phi %*% datas[,i-1]) %*% (datas[,i] - phi %*% datas[,i-1])
  
  return(sum(vec))
}

fn <- function(theta, datas, Delta, Abar, norm = TRUE, log_norm = FALSE){
  
  #   *theta*       : [ 2 x 1 ]  vector    theta = c(theta_1, theta_2)
  #   *datas*       : [ k x nT ] matrix    observed time series
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *Abar*        : [ k x k ]  matrix    row normalized adjacency matrix
  #   *norm*        : logical              if TRUE, return the norm of (theta1, theta2)
  
  k = dim(datas)[1]
  nT = dim(datas)[2]
  
  # build phi
  Q = theta[2] * diag(1, k) + theta[1] * Abar
  phi <- expm(- Delta * Q) %>% as.matrix()

  f1 = c(0, rep(NA, nT-1))
  f2 = c(0, rep(NA, nT-1))
  
  Abar.phi = Abar %*% phi
  for(i in 2:nT){
    f1[i] = - t(Delta * Abar.phi %*% datas[,(i-1)]) %*% (datas[,i] - phi %*% datas[,(i-1)])
    f2[i] = - t(Delta * phi %*% datas[,(i-1)]) %*% (datas[,i] - phi %*% datas[,(i-1)])
  }

  fn_vec = c(sum(f1), sum(f2))
  
  if(norm){
    if(log_norm) return(log(t(fn_vec) %*% fn_vec))
    else return(t(fn_vec) %*% fn_vec)
  } else
    return(fn_vec)
  
}

fn_2 = function(theta1, theta2, datas, Delta, Abar, norm = TRUE){
  # Convenience wrapper around fn() taking theta1/theta2 separately (e.g. for outer()/optimizers
  # that want scalar arguments rather than a length-2 vector). See fn() for full parameter docs.
  # NOTE: doesn't expose log_norm, so this always calls fn() with its default log_norm = FALSE.
  #
  # OUTPUT: scalar (norm = TRUE) or [ 2 x 1 ] vector (norm = FALSE) -- see fn().
  
  theta = c(theta1, theta2)
  
  out = fn(theta, datas, Delta, Abar, norm)
  
  return(out %>% as.numeric())
}




# ---- 3. ESTIMATION -- cMEF / CL / CAL  -----------------------------------

#    mef_gauss_newton() : constrained/unpenalized estimator
#    also used internally to get the initial
#    fit that adaptive weights are derived from.
#
#    cal_mef_admm() : constrained+penalized and constrained+adaptive (when weights = TRUE).


expm_frechet <- function(X, E) {
  #   *X*, *E* : [ d x d ] matrices
  #
  # OUTPUT
  #   [ d x d ] matrix L(X; E): the derivative of the matrix exponential at X in the direction E,
  #   i.e. expm(X + h E) = expm(X) + h L(X; E) + o(h). It is the upper-right block of
  #   expm( [ X  E ; 0  X ] ). When X and E commute it reduces to E %*% expm(X).
  
  d <- nrow(X)
  Z <- matrix(0, d, d)
  
  B <- rbind(cbind(X, E), cbind(Z, X))
  as.matrix(expm(B))[1:d, (d + 1):(2 * d), drop = FALSE]
}


# second Frechet derivative  L2(X; E, F) = d/dt L(X + tF, E) |_{t=0}
expm_frechet2 <- function(X, E, F) {
  d <- nrow(X)
  Z <- matrix(0, d, d)
  
  B  <- rbind(cbind(X, E), cbind(Z, X))      # exp(B) has L(X, E) in its upper-right block
  BF <- rbind(cbind(F, Z), cbind(Z, F))      # X -> X + tF  moves  B -> B + t BF
  expm_frechet(B, BF)[1:d, (d + 1):(2 * d), drop = FALSE]
}


constrained_mef <- function(gamma, datas, Delta, R, vec.r=0, fast = TRUE, frechet = TRUE){
  
  # INPUTS
  #   *gamma*       : [ q x 1 ]    vector    unconstrained parameters
  #   *datas*       : [ k x nT ]   matrix    observed time series
  #   *Delta*       : scalar                 time step size = 1 / sampling freq
  #   *R*           : [ k^2 x q ]  matrix    matrix of parameter constraints
  #   *vec.r*       : [ k^2 x 1 ]  vector    vector of parameter shift ; default is zero
  #   *frechet*     : logical                derivative of Phi = expm(-Delta Q) used in the weights.
  #                                          TRUE (default): exact derivative (Frechet derivative
  #                                          of the matrix exponential),
  #                                            G_n = Delta * R' vec( L(-Delta Q'; N) ),
  #                                          N = sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}', L = expm_frechet().
  #                                          G_n is then exactly the gradient of the least-squares
  #                                          criterion
  #                                            S(gamma) = 0.5 * sum_t || Y_t - Phi(gamma) Y_{t-1} ||^2,
  #                                          the same as cgrou_mef_tools()$G.
  #                                          FALSE: first-order approximation dPhi/dgamma_j ~
  #                                          -Delta R_j Phi (R_j = matrix(R[, j])), i.e.
  #                                            G_n = Delta * R' vec( N Phi' ).
  #                                          This is the original estimating function: use it to
  #                                          reproduce fits computed before 2026-11-20. The two agree
  #                                          to first order in Delta,
  #                                            L(-Delta Q'; N) = N Phi' + O(Delta),
  #                                          exactly when every R_j commutes with Q.
  #   *fast*        : logical                frechet = FALSE only. TRUE (default): matrix form;
  #                                          FALSE: the original loop over t (same result, slower).
  #                                          Ignored when frechet = TRUE.
  #
  # NOTE: the Jacobian of the default (exact) G_n is compute_jac_mat(..., compute = "exact")
  #   (its default); compute = "commute_fast" / "commute_base" give the original first-order
  #   Jacobian, which goes with frechet = FALSE.
  #
  # OUTPUT
  #   [ q x 1 ] vector: the martingale estimating function G_n evaluated at gamma (its root in
  #   gamma is the unconstrained MEF estimator; cal_mef_admm()/mef_gauss_newton() solve a
  #   penalized / constrained version of the same equation).
    
  k = dim(datas)[1]
  nT = dim(datas)[2]
  q = length(gamma)
  
  if(is.null(vec.r)) vec.r <- rep(0, k^2)
  
  # build phi
  kappa = R %*% gamma + vec.r
  Q = matrix(kappa, nrow = k)
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  
  cond.exp = phi %*% datas[,1:(nT-1)]
  cond.res = datas[,(2:nT)] - cond.exp
  
  if(frechet){
    # exact derivative of Phi = expm(-Delta Q):  dPhi = -Delta * L(-Delta Q; dQ)
    N <- tcrossprod(cond.res, datas[, 1:(nT-1), drop = FALSE])   # k x k, sum_t res_t Y_{t-1}'
    M <- expm_frechet(- Delta * t(Q), N)                         # k x k, replaces N Phi'
    fn_vec <- Delta * crossprod(R, as.vector(M))
  } else if(!fast){
    # exact if mat(R_j) and Q commute for all j = 1,...,q.
    cond.res = cbind(rep(0, k), cond.res)
    
    # compute the weights
    R.mat <- do.call(rbind, lapply(1:q, function(j) matrix(R[,j], nrow = k)))  # (q*k x k)
    R.mat.weights = Delta * R.mat %*% cond.exp
    
    # compute f
    f <- sapply(2:nT, function(t) {
      matrix(R.mat.weights[, t-1], nrow = q, ncol = k, byrow=TRUE) %*% cond.res[, t]
    })
    fn_vec = rowSums(f)
  } else {
    # exact if mat(R_j) and Q commute for all j = 1,...,q.
    M <- tcrossprod(cond.res, cond.exp)         # k x k, replaces R.mat + the sapply loop
    fn_vec <- Delta * crossprod(R, as.vector(M))
  }
  
  return(as.numeric(fn_vec))
  
}



loss_cmef <- function(gamma, Y, Delta, R, vec.r = NULL, norm = TRUE, log_norm = FALSE){
  
  #   *gamma*       : [ q x 1 ]  vector        unconstrained parameters
  #   *Y*           : [ k x nT ] matrix        observed time series
  #   *Delta*       : scalar                   time step size = 1 / sampling freq
  #   *R*           : [ k^2 x q ] matrix        matrix of parameter constraints
  #   *vec.r*       : NULL or [ k^2 x 1 ]       vector of parameter shift; if NULL, set to zero
  #   *norm*        : logical                   if TRUE, return the (squared) L2 norm of constrained_mef(...)
  #   *log_norm*    : logical                   if TRUE (and norm == TRUE), return its log instead
  #
  # OUTPUT
  #   scalar: sum(constrained_mef(gamma, Y, Delta, R, vec.r)^2), or its log if log_norm = TRUE.
  #   This is the objective cal_mef_admm() minimizes (via optim/Gauss-Newton) to get the initial
  #   unconstrained fit used for adaptive weights.
  

  f <- constrained_mef(gamma, Y, Delta, R, vec.r)
  
  fn_l2norm = sum(f^2)
  
  # NOTE: rewritten from ifelse(log_norm, return(...), return(...)) -- see the comment in fn()
  if(log_norm) return(log(fn_l2norm))
  else return(fn_l2norm)
}



apply_IC <- function(Rmat, C, d) {
  #   *Rmat*   : [ d^2 x N ] matrix   N columns, each the column-major vectorization of a d x d matrix
  #   *C*      : [ d x d ]   matrix   left-multiplier
  #   *d*      : scalar               number of nodes
  #
  # OUTPUT
  #   [ d^2 x N ] matrix whose i-th column is vec(C %*% Ri), Ri = matrix(Rmat[,i], nrow = d).
  #   Implements the action of (I_N %x% C) on each column of Rmat without forming the Kronecker
  #   product explicitly.
  N <- ncol(Rmat)
  flat <- matrix(Rmat, nrow = d, ncol = d * N)
  CR   <- C %*% flat
  matrix(CR, nrow = d^2, ncol = N)
}

apply_DI <- function(Rmat, D, d) {
  #   *Rmat*   : [ d^2 x N ] matrix   N columns, each the column-major vectorization of a d x d matrix
  #   *D*      : [ d x d ]   matrix   right-multiplier
  #   *d*      : scalar               number of nodes
  #
  # OUTPUT
  #   [ d^2 x N ] matrix whose i-th column is vec(Ri %*% D), Ri = matrix(Rmat[,i], nrow = d).
  #   Implements the action of (D' %x% I_d) on each column of Rmat without forming the Kronecker
  #   product explicitly.
  N <- ncol(Rmat)
  Rarr  <- array(Rmat, dim = c(d, d, N))
  Rperm <- aperm(Rarr, c(1, 3, 2))
  flat  <- matrix(Rperm, nrow = d * N, ncol = d)
  RD    <- flat %*% D
  RDarr <- aperm(array(RD, dim = c(d, N, d)), c(1, 3, 2))
  matrix(RDarr, nrow = d^2, ncol = N)
}

# ---------------------------------------------------------------------------------------------
# Exact Jacobian of constrained_mef() via the eigendecomposition of X = -Delta Q.
#
# If X = V diag(lam) V^{-1}, the Frechet derivatives of expm have closed forms (Daleckii-Krein):
#   L (X; E)    = V ( F1 o (V^{-1} E V) ) V^{-1},           F1[a,b]   = exp[lam_a, lam_b]
#   L2(X; E, F) = V G V^{-1},  G[a,b] = sum_c F2[a,c,b] ( Et[a,c] Ft[c,b] + Ft[a,c] Et[c,b] ),
#                                                            F2[a,c,b] = exp[lam_a, lam_c, lam_b]
# (exp[.] = divided differences of exp, Et = V^{-1} E V). All q directions are handled at once with
# a few matrix products, so no 2d x 2d or 4d x 4d expm is needed.
# When V is ill-conditioned (X close to defective) it falls back to compute_jac_mat(compute = "exact_block").
# Called by compute_jac_mat(compute = "exact"), the default.
# ---------------------------------------------------------------------------------------------

# first divided difference of exp, stable for close / equal points:
#   exp[a,b] = exp((a+b)/2) * sinh(h)/h,  h = (a-b)/2
dd1_exp <- function(a, b) {
  h <- (a - b) / 2
  s <- ifelse(Mod(h) < 1e-4, 1 + h^2 / 6 + h^4 / 120, sinh(h) / h)
  exp((a + b) / 2) * s
}

# second divided difference of exp, vectorised over triples (x, y, z); symmetric in its arguments.
# Recursion on the most separated pair; Taylor expansion around the mean when all three are close.
dd2_exp <- function(x, y, z, tol = 1e-2) {
  dxy <- Mod(x - y); dyz <- Mod(y - z); dxz <- Mod(x - z)
  # (p, r) = most separated pair, m = remaining point:  exp[p,m,r] = (exp[p,m] - exp[m,r]) / (p - r)
  use_xz <- dxz >= dxy & dxz >= dyz
  use_xy <- !use_xz & dxy >= dyz
  p <- ifelse(use_xz, x, ifelse(use_xy, x, y))
  r <- ifelse(use_xz, z, ifelse(use_xy, y, z))
  m <- ifelse(use_xz, y, ifelse(use_xy, z, x))
  sep <- pmax(dxy, dyz, dxz)
  out <- complex(length(x))
  far <- sep >= tol
  if (any(far))
    out[far] <- (dd1_exp(p[far], m[far]) - dd1_exp(m[far], r[far])) / (p[far] - r[far])
  if (any(!far)) {
    # exp[mu + d1, mu + d2, mu + d3] = exp(mu) * sum_k h_k(d) / (k+2)!,  sum(d) = 0
    mu <- (x + y + z)[!far] / 3
    d1 <- x[!far] - mu; d2 <- y[!far] - mu; d3 <- z[!far] - mu
    p2 <- d1^2 + d2^2 + d3^2; p3 <- d1^3 + d2^3 + d3^3
    p4 <- d1^4 + d2^4 + d3^4; p5 <- d1^5 + d2^5 + d3^5
    h2 <- p2 / 2; h3 <- p3 / 3; h4 <- (3 * p2^2 + 6 * p4) / 24; h5 <- (20 * p2 * p3 + 24 * p5) / 120
    out[!far] <- exp(mu) * (1/2 + h2 / 24 + h3 / 120 + h4 / 720 + h5 / 5040)
  }
  out
}

compute_jac_mat_eig <- function(gamma, Y, Delta, R, R_sparse = NULL, vec.r = 0,
                                kappa_max = 1e5, Y0 = NULL, C_n = NULL, return_info = FALSE) {
  # Same output as compute_jac_mat(gamma, Y, Delta, R, R_sparse, vec.r, compute = "exact_block").
  #   kappa_max : if (an estimate of) the condition number of the eigenvector matrix exceeds it, fall
  #               back to the block-expm implementation (X close to defective). The error grows
  #               roughly like kappa * 1e-16 (kappa ~ 4e4 gave a relative error ~ 1e-9).
  #   return_info : TRUE returns list(J, fallback, kappa) instead of J.
  #   Y0, C_n   : optional, Y[, -nT] and tcrossprod(Y0); they do not depend on gamma, so they can
  #               be computed once per fit and passed in.
  d  <- nrow(Y); nT <- ncol(Y); q <- ncol(R)
  if (is.null(Y0))  Y0  <- Y[, -nT, drop = FALSE]
  if (is.null(C_n)) C_n <- tcrossprod(Y0)

  Q   <- matrix(as.numeric(R %*% gamma) + vec.r, nrow = d)
  X   <- - Delta * Q
  ev  <- eigen(X)
  V   <- ev$vectors; lam <- ev$values
  Vi  <- tryCatch(solve(V), error = function(e) NULL)
  kap <- if (is.null(Vi)) Inf else max(Mod(V)) * max(Mod(Vi)) * d       # cheap bound-ish estimate
  if (!is.finite(kap) || kap > kappa_max) {
    J <- compute_jac_mat(gamma, Y, Delta, R, R_sparse = R_sparse, vec.r = vec.r, compute = "exact_block")
    return(if (return_info) list(J = J, fallback = TRUE, kappa = kap) else J)
  }

  # Phi = expm(X) and the residual cross-moment D_n
  Phi <- Re(V %*% (exp(lam) * Vi))
  D_n <- tcrossprod(Y[, -1, drop = FALSE], Y0) - Phi %*% C_n           # sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}'

  # all directions in the eigenbasis: Rt_i = V^{-1} R_i V   (d x d x q, complex)
  Rt <- Vi %*% matrix(R, nrow = d)                                      # V^{-1} R_i, side by side
  Rt <- aperm(array(Rt, c(d, d, q)), c(1, 3, 2))                        # [a, i, c]
  Rt <- matrix(Rt, nrow = d * q) %*% V                                   # (V^{-1} R_i) V
  Rt <- aperm(array(Rt, c(d, q, d)), c(1, 3, 2))                        # [a, b, i]

  # divided differences
  F1 <- outer(lam, lam, dd1_exp)                                        # [a, b]
  g  <- expand.grid(a = 1:d, c = 1:d, b = 1:d)
  F2 <- array(dd2_exp(lam[g$a], lam[g$c], lam[g$b]), c(d, d, d))        # [a, c, b]

  # term2[i, k] = < M_i, M_k C_n >,  M_i = L(X; R_i) = V (F1 o Rt_i) V^{-1}
  #   B_1 = [vec(M_1) ... vec(M_q)],  B_1C = [vec(M_1 C_n) ... vec(M_q C_n)]
  Mt  <- V %*% matrix(Rt * as.vector(F1), nrow = d)                    # V (F1 o Rt_i), side by side
  Mt  <- matrix(aperm(array(Mt, c(d, d, q)), c(1, 3, 2)), nrow = d * q)
  back <- function(Z) matrix(aperm(array(Re(Z), c(d, q, d)), c(1, 3, 2)), nrow = d^2)
  B_1  <- back(Mt %*% Vi)
  B_1C <- back(Mt %*% (Vi %*% C_n))
  term2 <- crossprod(B_1, B_1C)

  # term1[i, k] = < L2(X; R_i, R_k), D_n > = P[i, k] + P[k, i], with
  #   P[i, k] = sum_{a,c,b} F2[a,c,b] Dt[a,b] Rt_i[a,c] Rt_k[c,b] = < U_i, Rt_k > = < A_i, R_k >,
  #   Dt = V' D_n V^{-T},  U_i[c,b] = sum_a F2[a,c,b] Dt[a,b] Rt_i[a,c],  A_i = V^{-T} U_i V'
  # (A_i is the L2(X'; D_n, R_i') of compute_jac_mat(); P = A' R uses the sparse R)
  Dt <- crossprod(V, D_n) %*% t(Vi)
  Tt <- F2 * aperm(array(Dt, c(d, d, d)), c(1, 3, 2))                   # T[a,c,b] = F2[a,c,b] Dt[a,b]
  U  <- array(0i, c(d, d, q))                                           # [c, b, i]
  for (cc in 1:d) U[cc, , ] <- crossprod(Tt[, cc, ], Rt[, cc, ])
  A  <- t(Vi) %*% matrix(U, nrow = d)                                   # V^{-T} U_i
  A  <- matrix(aperm(array(A, c(d, d, q)), c(1, 3, 2)), nrow = d * q) %*% t(V)
  A  <- back(A)                                                         # [d^2 x q], real
  P  <- if (is.null(R_sparse)) crossprod(A, R) else as.matrix(crossprod(A, R_sparse))
  term1 <- P + t(P)

  J_n <- Delta^2 * (term1 - term2)
  J_n <- (J_n + t(J_n)) / 2
  if (return_info) list(J = - J_n, fallback = FALSE, kappa = kap) else - J_n
}


compute_jac_mat <- function(gamma, Y, Delta, R, R_sparse = NULL, vec.r = 0,
                            compute = c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base")){
  #   *gamma*    : [ q x 1 ]    vector    unconstrained parameters
  #   *Y*        : [ d x nT ]   matrix    observed time series
  #   *Delta*    : scalar                 time step size = 1 / sampling freq
  #   *R*        : [ d^2 x q ]  matrix    matrix of parameter constraints
  #   *R_sparse* : sparse matrix; if NULL, the dense matrix is used
  #   *vec.r*    : NULL or [ d^2 x 1 ]     vector of parameter shift; default is zero
  #   *compute*  : "exact" (default), "exact_block", "exact_B2", "commute_fast" or "commute_base".
  #                "exact" (since 2026-11-25): the matrix of "exact_block" below, computed by
  #                  compute_jac_mat_eig() from the eigendecomposition of X = -Delta Q (closed-form
  #                  Frechet derivatives, no 2d x 2d / 4d x 4d expm). d = 20, q = 362: ~0.13 s instead
  #                  of ~2.6 s per call, same result to ~1e-15 (relative). Falls back to "exact_block"
  #                  when the eigenvectors of X are ill-conditioned (X close to defective).
  #                "exact_block" (called "exact" from 2026-11-20 to 2026-11-25): Jacobian of
  #                  constrained_mef(..., frechet = TRUE), with the exact first
  #                  and second derivatives of Phi = expm(-Delta Q). Notation of the notes, with
  #                  Sigma_{L,Delta} = I:
  #                    dPhi / dgamma_i              = - Delta   M_i,    M_i  = L (X; R_i),
  #                    d^2 Phi / dgamma_k dgamma_i  =   Delta^2 M_ki,   M_ki = L2(X; R_i, R_k) = M_ik,
  #                  X = -Delta Q, R_i = matrix(R[, i]), L = expm_frechet(), L2 = expm_frechet2();
  #                    J_n = Delta^2 { (I_q x vec(D_n))' B_2  -  B_1' (C_n' x I_d) B_1 },
  #                    B_1 = [ vec(M_1), ..., vec(M_q) ]          [ d^2 x q ]
  #                    B_2 = blocks vec(M_ik), block (i, k)       [ q d^2 x q ]
  #                    D_n = sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}',  C_n = sum_t Y_{t-1} Y_{t-1}'.
  #                  Entry (i, k): Delta^2 { < M_ik, D_n > - < M_i, M_k C_n > },  <A, B> = sum(A * B).
  #                  The function returns -J_n: J_n is the Jacobian of the score -grad S, while
  #                  constrained_mef() = +grad S, S(gamma) = 0.5 sum_t ||Y_t - Phi Y_{t-1}||^2, so the
  #                  returned matrix is the Hessian of S (symmetric).
  #                  B_2 (q^2 second derivatives) is not built: (I_q x vec(D_n))' B_2 is computed
  #                  row by row through  < M_ik, D_n > = < R_k, A_i >,  A_i = L2(X'; D_n, R_i'),
  #                  so one expm_frechet2() (4d x 4d exponential) and one expm_frechet() (2d x 2d)
  #                  per column of R.
  #                "exact_B2": the same matrix, with B_2 built explicitly as in the formula
  #                  (q^2 / 2 calls of expm_frechet2(), memory q d^2 x q): small examples only, to
  #                  check "exact".
  #                "commute_fast", "commute_base": the original Jacobian (called "fast" and "base"
  #                  before 2026-11-20), first-order rule dPhi / dgamma_i ~ - Delta M_i Phi, exact
  #                  when M_i commutes with Q (hence the name); Jacobian of
  #                  constrained_mef(..., frechet = FALSE) under that rule. Both return the same
  #                  matrix: "commute_base" is the direct double loop (slower, useful to
  #                  sanity-check "commute_fast" on a small example), "commute_fast" avoids explicit
  #                  Kronecker products via apply_IC/apply_DI. Use them to reproduce fits computed
  #                  before 2026-11-20.
  #
  # OUTPUT
  #   [ q x q ] matrix: the Jacobian of constrained_mef(gamma, Y, Delta, R, vec.r) with respect to gamma.

  d = nrow(Y)
  nT = ncol(Y)
  q = length(gamma)
  compute <- match.arg(compute)

  # "exact": closed-form Frechet derivatives from the eigendecomposition of X (compute_jac_mat_eig()),
  # same matrix as "exact_block", about 20x faster; falls back to "exact_block" if X is close to defective
  if(compute == "exact")
    return(compute_jac_mat_eig(gamma, Y, Delta, R, R_sparse = R_sparse, vec.r = vec.r))
  
  # build phi
  kappa = (R %*% gamma)[,,drop = TRUE] + vec.r
  Q = matrix(kappa, nrow = d)
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  
  # compute cond.expectation and residuals
  cond.exp = phi %*% Y[,1:(nT-1)]
  cond.res = Y[,(2:nT)] - cond.exp

  if(compute %in% c("exact_block", "exact_B2")){
    X   <- - Delta * Q
    Y0  <- Y[, 1:(nT-1), drop = FALSE]
    D_n <- tcrossprod(cond.res, Y0)                      # sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}'
    C_n <- tcrossprod(Y0)                                # sum_t Y_{t-1} Y_{t-1}'
    R_mat <- function(i) matrix(R[, i], nrow = d)        # R_i

    # B_1 = [ vec(M_1), ..., vec(M_q) ],  M_i = L(X; R_i) = - dPhi/dgamma_i / Delta
    B_1 <- matrix(0, d^2, q)
    for(i in 1:q)
      B_1[, i] <- as.numeric(expm_frechet(X, R_mat(i)))

    # second term: B_1' (C_n' x I_d) B_1,  entry (i, k) = < M_i, M_k C_n >
    # ((C_n' x I_d) vec(M_k) = vec(M_k C_n) = apply_DI(B_1, C_n, d)[, k])
    term2 <- crossprod(B_1, apply_DI(B_1, C_n, d))

    # first term: (I_q x vec(D_n))' B_2,  entry (i, k) = < M_ik, D_n >
    if(compute == "exact_B2"){
      # B_2 built explicitly: block (i, k) = vec(M_ik), M_ik = L2(X; R_i, R_k) = M_ki
      B_2 <- matrix(0, q * d^2, q)
      for(i in 1:q){
        for(k in i:q){
          M_ik <- as.numeric(expm_frechet2(X, R_mat(i), R_mat(k)))
          B_2[(i - 1) * d^2 + 1:d^2, k] <- M_ik
          B_2[(k - 1) * d^2 + 1:d^2, i] <- M_ik
        }
      }
      term1 <- as.matrix(crossprod(Matrix::kronecker(Matrix::Diagonal(q), Matrix::Matrix(as.numeric(D_n))), B_2))
    } else {
      # without B_2: < M_ik, D_n > = < R_k, A_i >,  A_i = L2(X'; D_n, R_i')
      # (Hessian-vector product of gamma -> < expm(X), D_n >; one L2 per i instead of q)
      A <- matrix(0, d^2, q)
      for(i in 1:q)
        A[, i] <- as.numeric(expm_frechet2(t(X), D_n, t(R_mat(i))))
      term1 <- if(is.null(R_sparse)) crossprod(A, R) else as.matrix(crossprod(A, R_sparse))
    }

    J_n <- Delta^2 * (term1 - term2)
    J_n <- (J_n + t(J_n)) / 2                            # symmetric up to rounding
    return(- J_n)                                        # Jacobian of constrained_mef() = + grad S
  }

  
  if(compute == "commute_base"){
  Jac = matrix(NA, nrow = q, ncol = q)
  
  for(i in 1:q){
    for(j in 1:q){
      
      add.t = numeric()
      add.t[1] = 0
      
      Ri = matrix(R[,i], nrow = d)
      Rj = matrix(R[,j], nrow = d)
      
      for(t in 2:nT)
        add.t[t] = - t(Ri %*% Rj %*% cond.exp[,t-1]) %*% cond.res[,t-1] + t(Ri %*% cond.exp[,t-1]) %*% Rj %*% cond.exp[,(t-1)]
      
      Jac[i,j] = sum(add.t)
    }
  }
  }
  
  
  if(compute == "commute_fast"){
    C <- cond.res %*% t(cond.exp)
    D <- cond.exp %*% t(cond.exp)
    
    IC <- apply_IC(R, C, d)
    DI <- apply_DI(R, D, d)
    
    if(is.null(R_sparse))
      Jac  <- crossprod(R, IC + DI)
    else{
      Jac  <- crossprod(R_sparse, IC + DI)
      Jac <- as.matrix(Jac)
    }
  }
  
  return(Delta^2 * as.matrix(Jac))
}

d_loss_mef_constrained <- function(gamma, Y, Delta, R, vec.r=0,
                                   return.grad = TRUE, log_norm = FALSE,
                                   compute.jac = "commute_fast"){
  
  
  
  k = dim(Y)[1]
  nT = dim(Y)[2]
  q = length(gamma)
  
  # evaluate mef
  f <- constrained_mef(gamma, Y, Delta, R, vec.r)
  
  
  # evaluate jacobian
  Jac = compute_jac_mat(gamma, Y, Delta, R, vec.r, compute = compute.jac)   # faster but a bit imprecise

  # compute gradient
  if(log_norm)
    grad = 2*t(Jac)%*%f / (sum(f^2))
  else
    grad = 2*t(Jac)%*%f
  
  
  # return
  if(return.grad) return(grad)
  else return(list(grad = 2*t(Jac)%*%f, Jac = Jac))
  
}

cgrou_mef_tools <- function(Y, R, R_sparse = NULL, vec.r = 0, Delta,
                            jacobian = c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base")) {
  # Building blocks of the MEF criterion
  #     F(gamma) = 0.5 * || G_n(gamma) ||^2 ,
  # shared by mef_gauss_newton() and cal_mef_admm(). The data enter only through cross-moments,
  # which are computed once here.
  #
  # *jacobian* chooses the pair (G_n, J):
  #   "exact" (default), "exact_block", "exact_B2": G_n with the exact derivative of the matrix
  #     exponential (= constrained_mef(frechet = TRUE) = gradient of the least-squares criterion S)
  #     and its exact Jacobian (compute_jac_mat(compute = jacobian));
  #   "commute_fast", "commute_base": first-order G_n (constrained_mef(frechet = FALSE)) and the
  #     first-order Jacobian (code before 2026-11-20).
  #
  # OUTPUT: list of functions
  #   Q(gamma)       [ d x d ]  Q = matrix(R gamma + vec.r)
  #   Phi(Q)         [ d x d ]  expm(-Delta Q)
  #   G(Q, Phi)      [ q ]      estimating function G_n = Delta R' vec( L(-Delta Q'; N) )  (exact)
  #                             or Delta R' vec( N Phi' ) (commute_*),  N = sum_t (Y_t - Phi Y_{t-1}) Y_{t-1}'
  #   J(gamma)       [ q x q ]  Jacobian of G_n (compute_jac_mat(compute = jacobian)); with the exact
  #                             G_n this is the Hessian of S, residual (D_n) term included
  #   H(Phi)         [ q x q ]  Delta^2 R' (D' x I) R,  D = sum_t (Phi Y_{t-1})(Phi Y_{t-1})': the
  #                             part of J without the residual term, with dPhi/dgamma_i ~ -Delta R_i Phi
  #                             (first order in Delta). Symmetric, positive semidefinite, cheap (no
  #                             second derivatives of expm).
  #   crit(G)        scalar     0.5 * sum(G^2), the criterion
  #   S(Phi)         scalar     least-squares criterion 0.5 * sum_t ||Y_t - Phi Y_{t-1}||^2 (monitoring only)
  #   state(gamma)   list(gamma, Q, Phi, G, crit, S) at gamma
  #   curv(state, curvature)  J(state$gamma) if curvature == "exact", H(state$Phi) if "H"

  jacobian <- match.arg(jacobian)
  frechet  <- jacobian %in% c("exact", "exact_block", "exact_B2")
  if (is.null(vec.r)) vec.r <- 0

  d  <- nrow(Y)
  nT <- ncol(Y)
  Rt <- if (is.null(R_sparse)) R else R_sparse            # only used in crossprod(Rt, .)

  Y1 <- Y[, -1, drop = FALSE]
  Y0 <- Y[, -nT, drop = FALSE]
  C0 <- tcrossprod(Y1, Y0)                                # sum_t Y_t Y_{t-1}'
  D0 <- tcrossprod(Y0)                                    # sum_t Y_{t-1} Y_{t-1}'
  S0 <- sum(Y1^2)

  Q_of   <- function(g) matrix(as.numeric(R %*% g) + vec.r, nrow = d)
  Phi_of <- function(Qm) expm(- Delta * Qm) %>% as.matrix()
  G_of   <- function(Qm, Phi) {
    N <- C0 - Phi %*% D0
    M <- if (frechet) expm_frechet(- Delta * t(Qm), N) else N %*% t(Phi)
    Delta * as.numeric(crossprod(Rt, as.numeric(M)))
  }
  J_of   <- function(g) {
    if (jacobian == "exact")
      compute_jac_mat_eig(g, Y, Delta, R, R_sparse = R_sparse, vec.r = vec.r, Y0 = Y0, C_n = D0)
    else
      compute_jac_mat(g, Y, Delta, R, R_sparse = R_sparse, vec.r = vec.r, compute = jacobian)
  }
  H_of   <- function(Phi) {
    H <- Delta^2 * as.matrix(crossprod(Rt, apply_DI(R, Phi %*% D0 %*% t(Phi), d)))
    (H + t(H)) / 2
  }
  crit_of <- function(G) 0.5 * sum(G^2)
  S_of    <- function(Phi) 0.5 * (S0 - 2 * sum(Phi * C0) + sum((Phi %*% D0) * Phi))

  list(
    Q = Q_of, Phi = Phi_of, G = G_of, J = J_of, H = H_of, crit = crit_of, S = S_of,
    state = function(g) {
      g   <- as.numeric(g)
      Qm  <- Q_of(g)
      Phi <- Phi_of(Qm)
      G   <- G_of(Qm, Phi)
      list(gamma = g, Q = Qm, Phi = Phi, G = G, crit = crit_of(G), S = S_of(Phi))
    },
    curv = function(st, curvature) {
      if (curvature == "exact") J_of(st$gamma) else H_of(st$Phi)
    },
    jacobian = jacobian, frechet = frechet
  )
}



gamma_update <- function(st, K, tools, R, RtR = NULL,
                         z_k, u_k, rho,
                         damping = 0, step_control = FALSE,
                         armijo = 1e-4, min_step = 1e-10,
                         lm_tries = 5, lm_growth = 10,
                         max_damping_tries = 3, damping_growth = 10,
                         eigen_lhs = FALSE, info = FALSE) {

  # The gamma-update of mef_gauss_newton() (rho = 0, z_k = u_k = 0) and cal_mef_admm():
  # one Gauss-Newton step, with or without step control, on
  #     A(gamma) = 0.5 * ||G_n(gamma)||^2 + rho/2 * ||R gamma - c_k||^2 ,   c_k = z_k - u_k .
  #
  # DIRECTION. G_n is linearised at gamma_k, G_n(gamma) ~ G_k + K (gamma - gamma_k), and the
  # linearised A is minimised:
  #     (K'K + rho R'R + mu I) p = - g ,     g = K'G_k + rho R'(R gamma_k - c_k) ,
  # solved by Cholesky. mu is a Levenberg-Marquardt damping: it shortens p and turns it towards -g.
  # If the matrix is not positive definite, mu is multiplied by damping_growth (or, if mu = 0, set
  # to 1e-10 * its mean diagonal) up to max_damping_tries times; then the pseudo-inverse is used.
  # With K = J (exact Jacobian), g is the exact gradient of A; with K = H it is its approximation
  # H'G_k + ... (see cal_mef_admm(), curvature).
  # (Before 2026-11-30 the damping shrank gamma towards 0 instead of towards gamma_k; with the
  #  default mu = 1e-8 of mef_gauss_newton() the difference is negligible.)
  #
  # STEP. step_control = FALSE: the full step gamma_k + p.
  #   step_control = TRUE:
  #   1. slope = g'p (< 0 whenever the matrix is positive definite);
  #   2. backtracking: t = 1, halved until A(gamma_k + t p) <= A(gamma_k) + armijo * t * slope,
  #      or t < min_step. Every trial only needs G_n at the trial point (no Jacobian);
  #   3. one refinement of t: the minimiser of the parabola through A(gamma_k), the slope and
  #      A(gamma_k + t p), kept if it gives a smaller A;
  #   4. if step 2 fails: Levenberg-Marquardt retry with mu = max(damping, 1e-4 * s), then
  #      mu * lm_growth, up to lm_tries times (s = mean diagonal of K'K + rho R'R). If all
  #      retries fail, gamma is not moved (ok = FALSE).
  #
  # INPUTS
  #   *st*         : list        tools$state(gamma_k): gamma, Q, Phi, G, crit, S at the current iterate
  #   *K*          : [ q x q ]   curvature at gamma_k: tools$J(gamma_k) or tools$H(Phi_k)
  #                              (tools$curv(st, curvature))
  #   *tools*      : list        cgrou_mef_tools() output (needed to evaluate G_n at new points)
  #   *R*          : [ d^2 x q ] constraints matrix;  *RtR* : [ q x q ] R'R
  #   *z_k*, *u_k* : [ d^2 x 1 ] current ADMM auxiliary/dual variables (zero in mef_gauss_newton())
  #   *rho*        : scalar      ADMM penalty parameter (0 in mef_gauss_newton())
  #   *damping*    : scalar      Levenberg-Marquardt damping mu (>= 0) of the first solve
  #   *step_control*, *armijo*, *min_step*, *lm_tries*, *lm_growth* : see STEP above
  #   *max_damping_tries*, *damping_growth* : see DIRECTION above
  #   *eigen_lhs*  : logical     TRUE: also return the eigenvalues of the matrix
  #   *info*       : logical     print messages on damping / eigenvalues / LM retries
  #
  # OUTPUT
  #   list(state = tools$state() at the new gamma (= st if ok is FALSE),
  #        gamma = state$gamma,
  #        t     = accepted step length (1 with step_control = FALSE, 0 if no step),
  #        mu    = damping of the accepted step,
  #        ok    = FALSE if no step decreased A (step_control = TRUE only),
  #        lhs_eig_val = eigenvalues of the matrix (eigen_lhs = TRUE) or NULL)

  q       <- ncol(R)
  gamma_k <- st$gamma
  if (is.null(RtR)) RtR <- crossprod(R)

  c_k  <- as.numeric(z_k) - as.numeric(u_k)
  Rg   <- as.numeric(R %*% gamma_k)
  base <- crossprod(K) + rho * RtR
  g    <- as.numeric(crossprod(K, st$G)) + rho * as.numeric(crossprod(R, Rg - c_k))

  # solve (base + mu I) p = -g, increasing mu if the matrix is not positive definite
  solve_dir <- function(mu, info) {
    mu0 <- mu
    for (try in seq_len(max_damping_tries)) {
      lhs <- base + mu * diag(q)
      lhs.chol <- tryCatch(chol(lhs), error = function(e) NULL)
      if (!is.null(lhs.chol)) {
        if (try > 1 && info)
          cat(sprintf("\n gamma_update: lhs not PD at damping = %.2e; recovered after increasing damping to %.2e (try %d/%d)",
                      mu0, mu, try, max_damping_tries))
        break
      }
      mu <- if (mu > 0) mu * damping_growth else 1e-10 * mean(abs(diag(base)))
    }
    eig <- NULL
    if (eigen_lhs) {
      eig <- eigen(lhs, only.values = TRUE)$values
      if (info) cat("\n the minimum eigenvalue of the lhs is: ", min(eig))
    }
    if (is.null(lhs.chol)) {
      if (info)
        cat(sprintf("\n gamma_update: lhs still not PD after %d damping increases (up to %.2e) -- falling back to pseudo-inverse solve",
                    max_damping_tries, mu))
      p <- - as.numeric(MASS::ginv(lhs) %*% g)
      eig <- NULL
    } else {
      p <- - as.numeric(backsolve(lhs.chol, forwardsolve(t(lhs.chol), g)))
    }
    list(p = p, mu = mu, eig = eig)
  }

  dir <- solve_dir(damping, info)

  # ---- full step ----
  if (!step_control) {
    new <- tools$state(gamma_k + dir$p)
    return(list(state = new, gamma = new$gamma, t = 1, mu = dir$mu, ok = TRUE, lhs_eig_val = dir$eig))
  }

  # ---- step control ----
  A0 <- st$crit + rho / 2 * sum((Rg - c_k)^2)
  s  <- mean(diag(base))
  mu <- dir$mu

  for (attempt in 0:lm_tries) {
    if (attempt > 0) {
      mu  <- if (attempt == 1) max(damping, 1e-4 * s) else mu * lm_growth
      dir <- solve_dir(mu, FALSE)
      mu  <- dir$mu
    }
    p     <- dir$p
    Rp    <- as.numeric(R %*% p)
    slope <- sum(g * p)
    if (!is.finite(slope) || slope >= 0) next

    try_step <- function(t) {
      new <- tools$state(gamma_k + t * p)
      new$A <- new$crit + rho / 2 * sum((Rg + t * Rp - c_k)^2)
      new
    }

    # backtracking on A
    t_k <- 1
    repeat {
      new <- try_step(t_k)
      if (is.finite(new$A) && new$A <= A0 + armijo * t_k * slope) break
      t_k <- t_k / 2
      if (t_k < min_step) break
    }
    if (t_k < min_step) next

    # refinement of the step length by quadratic interpolation
    # curv <- new$A - A0 - slope * t_k                    # = 0.5 * t_k^2 * curvature of A along p
    # if (is.finite(curv) && curv > 0) {
    #   t_q <- - slope * t_k^2 / (2 * curv)
    #   if (t_q > 0.1 * t_k && t_q < 0.95 * t_k) {
    #     new_q <- try_step(t_q)
    #     if (is.finite(new_q$A) && new_q$A < new$A) { new <- new_q; t_k <- t_q }
    #   }
    # }
    if (info && attempt > 0)
      cat(sprintf("\n gamma_update: step accepted after %d Levenberg-Marquardt retries (mu = %.2e)", attempt, mu))
    new$A <- NULL
    return(list(state = new, gamma = new$gamma, t = t_k, mu = mu, ok = TRUE, lhs_eig_val = dir$eig))
  }

  list(state = st, gamma = gamma_k, t = 0, mu = mu, ok = FALSE, lhs_eig_val = dir$eig)
}



mef_gauss_newton <- function(Y, R, RtR = NULL, R_sparse = NULL, vec.r=0, Delta, maxiter=100,
                             eps_rel = 1e-8, eps_abs = 1e-8,
                             step_control = FALSE,
                             curvature = c("exact", "H"),
                             gamma_init = NULL,
                             armijo = 1e-4, min_step = 1e-10, eps_crit = 1e-12,
                             lm_tries = 5, lm_growth = 10, damping = 1e-8,
                             jacobian = c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base"),
                             verbose = FALSE){

  # Solves the (constrained, unpenalized) martingale estimating equations G_n(gamma) = 0 by
  # Gauss-Newton on F(gamma) = 0.5 * ||G_n(gamma)||^2 -- equivalent to cal_mef_admm() with
  # lambda = 0 (no penalty terms). Every step is computed by gamma_update() (with rho = 0);
  # the building blocks come from cgrou_mef_tools().
  #
  #   *Y*        : [ d x nT ]   matrix    observed time series
  #   *R*        : [ d^2 x q ]  matrix    matrix of parameter constraints
  #   *RtR*      : [ q x q ]    matrix    R'R
  #   *R_sparse* : R as sparse matrix     if NULL, the dense matrix is used
  #   *vec.r*    : NULL or [ d^2 x 1 ]    vector of parameter shift; if NULL, set to zero
  #   *Delta*    : scalar                 time step size = 1 / sampling freq
  #   *maxiter*  : scalar                 maximum number of iterations
  #   *eps_rel*, *eps_abs* : scalars      stop when sum((gamma - gamma_prev)^2) < eps_rel * sum(gamma_prev^2) + eps_abs
  #                                       (squared norms: 1e-8 means steps of about 1e-4)
  #   *curvature* : "exact" or "H"        matrix K in gamma_update():
  #                                       "exact" (default): the Jacobian J of G_n (compute_jac_mat(),
  #                                         method `jacobian`). With rho = 0 the step is the Newton
  #                                         step p = -J^{-1} G_n.
  #                                       "H": the approximation H of cgrou_mef_tools() (no residual
  #                                         term, first order in Delta): p = -H^{-1} G_n. Much cheaper
  #                                         (J is never computed), same roots G_n = 0, slower
  #                                         (linear) convergence.
  #   *step_control* : logical            FALSE (default): full step at every iteration. Fine for small
  #                                       Delta (0.1); may diverge for large Delta (1).
  #                                       TRUE: Armijo backtracking on F, quadratic refinement and
  #                                       Levenberg-Marquardt retries, see gamma_update().
  #   *gamma_init* : [ q x 1 ] or NULL    starting value; NULL = zero
  #   *armijo*, *min_step*, *lm_tries*, *lm_growth* : constants of the step control (step_control = TRUE)
  #   *eps_crit* : scalar                 step_control = TRUE only: also stop when an iteration
  #                                       lowers F by less than eps_crit * F
  #   *damping*  : scalar                 Levenberg-Marquardt damping of gamma_update() (default 1e-8)
  #   *jacobian* : character              pair (G_n, J) of cgrou_mef_tools(): "exact" (default),
  #                                       "exact_block", "exact_B2" (exact G_n = constrained_mef(frechet = TRUE)),
  #                                       "commute_fast", "commute_base" (first-order G_n and J =
  #                                       the code before 2026-11-20). With curvature = "H" it only
  #                                       chooses G_n.
  #
  # NOTE (step control and the spurious root). Step control makes F decrease at every iteration, so
  #   the iterations cannot diverge or oscillate. It does NOT keep them away from other roots of
  #   G_n: the spurious solution with very large mean reversion also has G_n = 0, i.e. F = 0. As a
  #   check, the least-squares criterion S is recorded ($S) and a warning is given if S at the end is
  #   larger than at the start. Also, F can have stationary points that are not roots (J'G_n = 0,
  #   G_n != 0, J singular): there no step decreases F, and the fit ends with converged = FALSE
  #   and stop_reason = "no_descent".
  #
  # OUTPUT
  #   list(gamma = [ q x 1 ] final estimate,
  #        gamma.hist = [ q x niter ] history of iterates,
  #        r_norm = [ niter ] vector, sum((gamma - gamma_prev)^2) at each iteration,
  #        niter = number of iterations,
  #        converged   = TRUE if a stopping rule was met before maxiter (see stop_reason),
  #        stop_reason = "step" (small step), "gain" (small decrease of F), "no_descent" (no step
  #                      decreases F), "maxiter",
  #        criterion   = [ niter + 1 ] vector, F = 0.5 ||G_n||^2 at the start and after each iteration,
  #        S           = [ niter + 1 ] vector, least-squares criterion S at the same points,
  #        G_norm      = [ niter ] vector, ||G_n|| at the start of each iteration,
  #        step_length = [ niter ] vector, accepted step length (1 with step_control = FALSE),
  #        lm_damping  = [ niter ] vector, damping mu of the accepted step,
  #        step_control, curvature, jacobian)

  d  <- nrow(Y)
  nT <- dim(Y)[2]
  q  <- ncol(R)

  jacobian  <- match.arg(jacobian)
  curvature <- match.arg(curvature)

  if(is.null(RtR)) RtR <- crossprod(R)

  if(is.null(R_sparse) && mean(R!=0) < 0.1)
    R_sparse <- Matrix::Matrix(R, sparse = TRUE)

  tools <- cgrou_mef_tools(Y, R, R_sparse = R_sparse, vec.r = vec.r, Delta = Delta, jacobian = jacobian)
  zero  <- rep(0, d^2)

  gamma <- if (is.null(gamma_init)) rep(0, q) else as.numeric(gamma_init)
  st    <- tools$state(gamma)

  gamma.hist  <- matrix(0, nrow = q, ncol = maxiter)
  r_norm      <- numeric()
  step_length <- numeric()
  lm_damping  <- numeric()
  G_norm      <- numeric()
  criterion   <- st$crit
  S_hist      <- st$S
  converged   <- FALSE
  stop_reason <- "maxiter"

  for (k in 1:maxiter) {
    gamma.hist[,k] <- st$gamma
    G_norm[k] <- sqrt(sum(st$G^2))

    K    <- tools$curv(st, curvature)
    step <- gamma_update(st, K, tools, R, RtR, zero, zero, rho = 0,
                         damping = damping, step_control = step_control,
                         armijo = armijo, min_step = min_step,
                         lm_tries = lm_tries, lm_growth = lm_growth, info = verbose)

    if (!step$ok) {
      # no step decreases F: gamma is a stationary point of F (to rounding error)
      r_norm[k] <- 0; step_length[k] <- 0; lm_damping[k] <- step$mu
      criterion[k + 1] <- st$crit; S_hist[k + 1] <- st$S
      stop_reason <- "no_descent"
      # a root if ||G_n|| has fallen by a factor 1e6 (F by 1e12) -- otherwise a stationary point
      # of F that is not a root, or (curvature = "H") a direction that is not a descent direction
      converged <- st$crit <= 1e-12 * criterion[1]
      break
    }

    new <- step$state
    r_norm[k]        <- sum((new$gamma - st$gamma)^2)
    step_length[k]   <- step$t
    lm_damping[k]    <- step$mu
    criterion[k + 1] <- new$crit
    S_hist[k + 1]    <- new$S

    small_step <- r_norm[k] < eps_rel * sum(st$gamma^2) + eps_abs
    small_gain <- step_control && (st$crit - new$crit) < eps_crit * abs(st$crit)

    st <- new

    if (small_step) { converged <- TRUE; stop_reason <- "step"; break }
    if (small_gain) { converged <- TRUE; stop_reason <- "gain"; break }
  }

  if (stop_reason == "no_descent" && !converged)
    warning(sprintf("mef_gauss_newton: no step decreases 0.5 ||G_n||^2, but ||G_n|| has only fallen from %.3g to %.3g: stationary point of ||G_n||^2 that is not a root%s",
                    sqrt(2 * criterion[1]), sqrt(2 * st$crit),
                    if (curvature == "H") ", or H is a poor approximation of J here (try curvature = \"exact\")" else ""))
  if (is.finite(st$S) && st$S > S_hist[1])
    warning(sprintf("mef_gauss_newton: the least-squares criterion S increased from %.6g (start) to %.6g: the fit may have converged to a spurious root of G_n",
                    S_hist[1], st$S))

  return(list(gamma = st$gamma, gamma.hist = gamma.hist[, 1:k, drop = FALSE], r_norm = r_norm, niter = k,
              converged = converged, stop_reason = stop_reason,
              criterion = criterion, S = S_hist, G_norm = G_norm,
              step_length = step_length, lm_damping = lm_damping,
              step_control = step_control, curvature = curvature, jacobian = jacobian))
}



compute_adaptive_weights <- function(kappahat,
                                     weight_eps = 1e-6, rho_adapt = 1){
  
  weights <- as.numeric((abs(kappahat) + weight_eps)^(-rho_adapt))
  
  return(weights)
  
}

resolve_sign_constraint <- function(sign_constraint, d){

  # Sign vector s of the z-update of cal_mef_admm() (see its argument sign_constraint).
  #   *sign_constraint* : "nonneg", "none", a scalar (1, 0 or -1), or a vector of length d^2
  #                       with entries 1, 0, -1
  #   *d*               : number of nodes
  #
  # OUTPUT
  #   [ d^2 x 1 ] vector with entries in {1, 0, -1}; stops with an error for any other input.

  if (is.character(sign_constraint)) {
    sgn <- switch(match.arg(sign_constraint, c("nonneg", "none")),
                  nonneg = rep(1, d^2),
                  none   = rep(0, d^2))
  } else {
    sgn <- as.numeric(sign_constraint)
    if (length(sgn) == 1) sgn <- rep(sgn, d^2)
    if (length(sgn) != d^2 || !all(sgn %in% c(-1, 0, 1)))
      stop("sign_constraint must be \"nonneg\", \"none\", or a vector of length nrow(Y)^2 ",
           "(or a scalar) with entries 1, 0, -1")
  }
  sgn
}

prox_signed_weighted_l1 <- function(v, kappa, sgn){

  # Proximal operator of the weighted L1 norm with sign constraints, i.e. the z-update of
  # cal_mef_admm():
  #     argmin_z  0.5 * ||z - v||^2 + sum_j kappa_j |z_j|   s.t.  z_j >= 0 where sgn_j = 1,
  #                                                                z_j <= 0 where sgn_j = -1.
  # The problem is separable, so it is solved entry by entry:
  #     sgn_j =  1 :  z_j = max(v_j - kappa_j, 0)
  #     sgn_j =  0 :  z_j = sign(v_j) * max(|v_j| - kappa_j, 0)      (soft-thresholding)
  #     sgn_j = -1 :  z_j = min(v_j + kappa_j, 0)
  #
  #   *v*      : [ m x 1 ]            point at which the operator is evaluated
  #   *kappa*  : [ m x 1 ] or scalar  thresholds, >= 0 (lambda * w_j / rho in cal_mef_admm())
  #   *sgn*    : [ m x 1 ]            entries in {1, 0, -1}
  #
  # OUTPUT
  #   [ m x 1 ] vector z.

  kappa <- rep_len(kappa, length(v))
  z   <- sign(v) * pmax(abs(v) - kappa, 0)
  pos <- sgn > 0
  neg <- sgn < 0
  z[pos] <- pmax(v[pos] - kappa[pos], 0)
  z[neg] <- pmin(v[neg] + kappa[neg], 0)
  z
}

cal_mef_admm <- function(Y, R, RtR = NULL, R_sparse = NULL, vec.r = 0, Delta = 0.1,
                         lambda = 1, rho = 1,
                         fit_adapt = FALSE,
                         rho_adapt = 1,
                         weight_eps = 1e-6,
                         maxiter.mef = 100,
                         damping = 0,
                         gamma_update_eigen_lhs = FALSE, Jk_eigen = FALSE,
                         maxiter = 100,
                         verbose = FALSE,
                         abstol = 1e-6, reltol = 1e-6,
                         scale_by_n = FALSE,
                         step_control = FALSE,
                         curvature = c("exact", "H"),
                         jacobian = c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base"),
                         armijo = 1e-4, min_step = 1e-10,
                         lm_tries = 5, lm_growth = 10,
                         rho_range = c(1/4, 1e4),
                         sign_constraint = "nonneg",
                         br = FALSE){

  if(br) browser()

  # Penalised MEF estimator by ADMM:
  #     min_{gamma, z}  0.5 * ||G_n(gamma)||^2 + lambda * sum(w * |z|)
  #     s.t.  R gamma = z,  s_j z_j >= 0 (sign_constraint),
  # G_n = estimating function of cgrou_mef_tools() (= constrained_mef()).
  # Each iteration: gamma-update (one step of gamma_update() on
  #     A(gamma) = 0.5 ||G_n(gamma)||^2 + rho/2 ||R gamma - z + u||^2),
  # z-update (prox_signed_weighted_l1()), u-update.
  #
  # INPUTS
  #  * Y *         [ n.nodes x n.obs ]   observed time series
  #  * R *         [ n.nodes^2 x q ]     matrix of parameter constraints, q = number of free parameters
  #  * RtR *       [ q x q ]             R'R
  #  * R_sparse *  R as sparse matrix    if NULL, the dense matrix is used
  #  * vec.r *     [ n.nodes^2 x 1 ]     vector of parameter shift; default is zero
  #  * Delta *     scalar                time step size = 1 / sampling freq
  #  * lambda *    scalar                L1 penalty strength on R %*% gamma (>= 0)
  #  * scale_by_n * logical              scale on which lambda is given.
  #                                      FALSE (default): the criterion is
  #                                        0.5 * ||G_n(gamma)||^2 + lambda * sum(w * |R gamma|),
  #                                      with G_n a SUM over the nT - 1 transitions, so the same
  #                                      lambda is a weaker penalty in a longer sample.
  #                                      TRUE: lambda refers to the AVERAGED estimating function:
  #                                        0.5 * ||G_n(gamma) / (nT - 1)||^2 + lambda * sum(w * |R gamma|),
  #                                      i.e. the algorithm uses lambda * (nT - 1)^2.
  #                                      (Before 2026-11-30, step_control = TRUE minimised the
  #                                      least-squares criterion S and used lambda * (nT - 1).)
  #  * curvature * "exact" or "H"        matrix K of the gamma-update system
  #                                        (K'K + rho R'R) p = -(K'G_n + rho R'(R gamma - z + u)):
  #                                      "exact" (default): the Jacobian J of G_n (method `jacobian`).
  #                                        K'G_n is the exact gradient of 0.5 ||G_n||^2.
  #                                      "H": the approximation H of cgrou_mef_tools() (no residual
  #                                        term, first order in Delta), in the lhs AND in the rhs.
  #                                        Much cheaper (J is never computed). With lambda > 0 the
  #                                        fixed point solves H'G_n + rho R'u = 0 instead of
  #                                        J'G_n + rho R'u = 0, so the estimate is NOT the same as
  #                                        with "exact" (it is with lambda = 0: G_n = 0); and the
  #                                        direction need not decrease 0.5 ||G_n||^2.
  #  * step_control * logical            FALSE (default): each ADMM iteration takes the full step of
  #                                      gamma_update(). Diverges for large Delta.
  #                                      TRUE: the step is controlled on A (Armijo backtracking,
  #                                      quadratic refinement, Levenberg-Marquardt retries; see
  #                                      gamma_update()); if no step decreases A, gamma is kept
  #                                      and z, u are still updated. The first-stage fit then also
  #                                      uses step control. Same estimator as FALSE.
  #  * jacobian *  character             pair (G_n, J) of cgrou_mef_tools(), used in every ADMM
  #                                      iteration, for rho = "auto", and in the first-stage fit:
  #                                      "exact" (default): exact Jacobian from the eigendecomposition
  #                                        of -Delta Q (compute_jac_mat_eig()), G_n with the exact
  #                                        derivative (constrained_mef(frechet = TRUE)).
  #                                      "exact_block": the same, with block-matrix exponentials (~20x slower).
  #                                      "exact_B2": as "exact_block", B_2 built explicitly (small examples only).
  #                                      "commute_fast" / "commute_base": first-order Jacobian and
  #                                        first-order G_n (constrained_mef(frechet = FALSE)), i.e. the
  #                                        algorithm before 2026-11-20.
  #                                      With curvature = "H" it only chooses G_n.
  #  * armijo, min_step, lm_tries, lm_growth * constants of the step control (step_control = TRUE)
  #  * rho_range * [ 2 x 1 ]             step_control = TRUE only: the doubling/halving rule keeps
  #                                      rho between rho_range[1] and rho_range[2] times
  #                                      trace(K'K) / trace(R'R) at the starting value.
  #  * rho *       scalar or "auto"      initial ADMM penalty parameter. It does not change
  #                                      the solution, only how fast the iterations reach it.
  #                                      "auto": trace(K'K) / trace(R'R) at the starting value,
  #                                      which puts the two terms of K'K + rho * R'R on the same scale.
  #  * fit_adapt * FALSE, TRUE, or       FALSE: no adaptive weighting (w_diag = I).
  #                [ n.nodes^2 x 1 ]     TRUE: adaptive weights are estimated from Y via an
  #                vector                unconstrained fit (mef_gauss_newton(), same step_control,
  #                                      curvature and jacobian), then rho_adapt is applied
  #                                      (adaptive lasso). Fixed vector: first-step fit (not weights).
  #  * rho_adapt *  scalar               adaptive-lasso exponent
  #  * weight_eps * scalar               floor added before the adaptive weight's negative power,
  #                                      weights = (abs(R %*% gamma.mef) + weight_eps)^(-rho_adapt)
  #                                      (R often has structural zeros, which would give Inf weights)
  #  * damping *   scalar                Levenberg-Marquardt damping of gamma_update()
  #  * maxiter *   scalar                maximum number of ADMM iterations
  #  * abstol, reltol * scalars          absolute/relative tolerances for the primal/dual
  #                                      residual stopping rule
  #  * sign_constraint * "nonneg",       sign constraint on z = R gamma (= vec(Q) - vec.r), imposed
  #                      "none", or      in the z-update, s_j z_j >= 0:
  #                      [ n.nodes^2 x 1 ]   "nonneg" (default): s = 1;  "none": s = 0;
  #                      vector in {1,0,-1}  vector s: z_j >= 0 where s_j = 1, <= 0 where s_j = -1,
  #                                          free where s_j = 0. A scalar is recycled.
  #                                      With build_basis_nemo() all off-diagonal rows of Q share one
  #                                      sum (the network effect), so "nonneg" forces it to be >= 0.

  # OUTPUTS
  #  * gamma * [ q x 1 ];  * z *, * u * [ n.nodes^2 x 1 ]
  #  * rho_admm_history * [ niter x 1 ]  ADMM penalty rho used at each iteration
  #  * sign_constraint * [ n.nodes^2 x 1 ]  sign vector s used in the z-update
  #  * J *         curvature K at the last iteration;  * resids * [ q x niter ] G_n at each iteration
  #  * criterion * [ niter + 1 ] 0.5 ||G_n||^2;  * S * [ niter + 1 ] least-squares criterion (monitoring)
  #  * step_length *, * lm_damping * [ niter ] accepted step length (0 = no step) and LM damping

  R <- as.matrix(R)

  d  <- nrow(Y)
  nT <- dim(Y)[2]
  q  <- ncol(R)

  jacobian  <- match.arg(jacobian)
  curvature <- match.arg(curvature)

  # sign vector of the z-update (see sign_constraint above)
  sgn <- resolve_sign_constraint(sign_constraint, d)

  if(is.null(RtR))
    RtR <- crossprod(R)

  if(is.null(R_sparse) && mean(R!=0) < 0.1)
    R_sparse <- Matrix::Matrix(R, sparse = TRUE)


  # COMPUTE ADAPTIVE WEIGHTS
  if(!isFALSE(fit_adapt)){
    if(isTRUE(fit_adapt)){
      gamma_adapt  <- mef_gauss_newton(Y,
                                       R, RtR = RtR, R_sparse = R_sparse, vec.r = vec.r,
                                       Delta = Delta,
                                       maxiter = maxiter.mef,
                                       step_control = step_control,
                                       curvature = curvature,
                                       jacobian = jacobian)$gamma
      kappa_adapt <- R %*% gamma_adapt + vec.r
      weights <- compute_adaptive_weights(kappa_adapt,
                                          weight_eps = weight_eps,
                                          rho_adapt = rho_adapt)
      w_diag = diag(as.numeric(weights))
      if(verbose)
        cat("\n Adaptive weights have been computed. \n")
    } else {
      if(length(fit_adapt) == q){
        gamma_adapt <- fit_adapt
        kappa_adapt <- R %*% gamma_adapt + vec.r
      } else if(length(fit_adapt) == d^2)
        kappa_adapt <- fit_adapt

      weights <- compute_adaptive_weights(kappa_adapt,
                                          weight_eps = weight_eps,
                                          rho_adapt = rho_adapt)
      w_diag = diag(weights)
      if(verbose)
        cat("\n Adaptive weights have been computed from a given estimator. \n")
    }
  } else{
    weights <- rep(1, d^2)
    w_diag = diag(d^2)
  }



  # INITIALIZE
  gamma       <- if (exists("gamma_adapt", inherits = FALSE)) as.numeric(gamma_adapt) else rep(0, q)
  gamma.hist  <- matrix(NA, nrow = q, ncol = maxiter)
  resids      <- matrix(NA, nrow = q, ncol = maxiter)
  z           <- rep(0, d^2)
  u           <- rep(0, d^2)

  tools <- cgrou_mef_tools(Y, R, R_sparse = R_sparse, vec.r = vec.r, Delta = Delta, jacobian = jacobian)
  st    <- tools$state(gamma)
  K_k   <- tools$curv(st, curvature)                   # curvature at the starting value

  criterion   <- st$crit
  S_hist      <- st$S
  step_length <- numeric()
  lm_damping  <- numeric()

  # lambda on the scale the algorithm works on (see scale_by_n above)
  lambda_used <- if (!isTRUE(scale_by_n)) lambda else lambda * (nT - 1)^2

  # scale of K'K relative to R'R: initial rho ("auto") and reference for rho_range (step_control)
  rho_scale <- sum(K_k^2) / sum(R^2)
  if (!is.finite(rho_scale) || rho_scale <= 0) rho_scale <- 1
  rho_ref <- if (step_control) rho_scale else NULL

  if (identical(rho, "auto")) rho <- rho_scale

  if(gamma_update_eigen_lhs)
    lhs_eig_val <- matrix(NA, nrow = q, ncol = maxiter)
  else
    lhs_eig_val <- NULL

  if(Jk_eigen)
    Jk_eig_val  <- matrix(NA, nrow = q, ncol = maxiter)
  else
    Jk_eig_val <- NULL

  r_norm <- s_norm <- numeric()
  rho_admm_history <- numeric()



  # ITERATIVE ALGORITHM
  for (k in 1:maxiter) {

    if( verbose && (k%%100)==0 )
      cat("\n ===== iter : ", k, "  ===== \n")
    gamma_k <- st$gamma
    gamma.hist[,k] <- gamma_k
    z_k <- z
    u_k <- u
    rho_admm_history[k] <- rho   # rho used in this iteration

    # gamma-update
    if (k > 1) K_k <- tools$curv(st, curvature)
    resids[,k] <- st$G
    if(Jk_eigen){
      Jk_vals <- tryCatch(
        eigen(K_k, only.values = TRUE)$values,
        error = function(e){
          cat(sprintf("\n eigenvalues of Jk failed iter %d: %s", k, conditionMessage(e)))
          NULL
        }
      )
      if(is.null(Jk_vals))
        break
      Jk_eig_val[,k] = Jk_vals
    }

    step <- tryCatch(
      gamma_update(st, K_k, tools, R, RtR, z_k, u_k, rho,
                       damping = damping, step_control = step_control,
                       armijo = armijo, min_step = min_step,
                       lm_tries = lm_tries, lm_growth = lm_growth,
                       info = (verbose && (k%%100)==0), eigen_lhs = gamma_update_eigen_lhs),
      error = function(e) {
        cat(sprintf("\n gamma_update failed at iter %d: %s", k, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(step)) break                          # keep the last valid gamma

    if(gamma_update_eigen_lhs){
      if(is.null(step$lhs_eig_val))
        break
      lhs_eig_val[,k] <- step$lhs_eig_val
    }

    st    <- step$state                               # = st if no step decreased A (step_control)
    gamma <- st$gamma
    step_length[k]   <- step$t
    lm_damping[k]    <- step$mu
    criterion[k + 1] <- st$crit
    S_hist[k + 1]    <- st$S

    # z-update: proximal step of lambda * sum(w * |z|) + sign constraint (prox_signed_weighted_l1());
    # with sign_constraint = "nonneg" this is pmax(R gamma + u - lambda / rho * w, 0)
    z <- matrix(prox_signed_weighted_l1(as.numeric(R %*% gamma + u_k), lambda_used / rho * weights, sgn),
                ncol = 1)

    # u-update (dual)
    u <- u_k + R %*% gamma - z

    # Residuals
    r_norm[k] <- sqrt(sum(((R %*% gamma) - z)^2))
    s_norm[k] <- rho * sqrt(sum((crossprod(R, z - z_k))^2))


    # Convergence check
    eps_pri  <- sqrt(d^2) * abstol + reltol * max(sqrt(sum((R %*% gamma)^2)), sqrt(sum(z^2)))
    eps_dual <- sqrt(q) * abstol + reltol * rho * sqrt(sum(crossprod(R, u)^2))

    cond = (r_norm[k] < eps_pri && s_norm[k] < eps_dual)

    if (cond) break


    # Updating rule for rho_admm (Zhu, 2017, An Augmented ADMM Algorithm...)
    # u is the SCALED dual variable, u = y/rho: when rho changes, u is rescaled by rho_old/rho_new
    # so that the multiplier y stays the same (Boyd et al., 2011, Section 3.4.1).
    # (step_control = TRUE: rho stays within rho_range * rho_ref; rho_ref is NULL otherwise)
    if(r_norm[k]/eps_pri > 10*s_norm[k]/eps_dual){
      if (is.null(rho_ref) || 2*rho <= rho_range[2] * rho_ref) {
        rho <- 2*rho
        u   <- u/2
      }
    } else if(s_norm[k]/eps_dual> 10*r_norm[k]/eps_pri){
      if (is.null(rho_ref) || rho/2 >= rho_range[1] * rho_ref) {
        rho <- rho/2
        u   <- 2*u
      }
    }

  }

  return(list(gamma=gamma, z=z, u=u, niter=k,
              gamma.hist = gamma.hist, lhs_eig_val = lhs_eig_val,
              J = K_k, Jk_eig_val = Jk_eig_val, resids = resids,
              r_norm = r_norm, s_norm = s_norm,
              rho_admm_history = rho_admm_history,
              lambda_used = lambda_used, sign_constraint = sgn,
              step_control = step_control, curvature = curvature, jacobian = jacobian,
              criterion = criterion, S = S_hist,
              step_length = step_length, lm_damping = lm_damping))
}



compute_rmse_mae <- function(cl_res_by_lambda, gamma0, lambda_seq, by_component = FALSE) {
  
  stopifnot(length(cl_res_by_lambda) == length(lambda_seq))
  
  per_lambda <- lapply(seq_along(lambda_seq), function(l) {
    gammahat <- cl_res_by_lambda[[l]]$params$gamma   # q x Bstima
    err <- gammahat - gamma0                          # gamma0 (length q) recycled over columns
    
    if (by_component) {
      data.frame(
        lambda    = lambda_seq[l],
        component = seq_len(nrow(err)),
        rmse      = sqrt(rowMeans(err^2)),   # per-component, averaged across replicates
        mae       = rowMeans(abs(err))
      )
    } else {
      data.frame(
        lambda = lambda_seq[l],
        rmse   = sqrt(mean(err^2)),          # pooled across components + replicates
        mae    = mean(abs(err))
      )
    }
  })
  
  do.call(rbind, per_lambda)
}


# ---- 4. CROSS-VALIDATION  -----------------------------------
#    leave-k-out "future" splits: rolling-origin CV; never
#    trains on data from after the point being validated
#     fold j:  train on Y[, 1:t]            (or a fixed-size window ending at t)
#              test  on Y[, (t+1):(t+k)]    <- always strictly in the future
#

leave_k_out_future_splits <- function(nT, min_train, k, step = NULL,
                                      window = c("expanding", "sliding"),
                                      gap = 0) {
  # Build (train_idx, test_idx) column-index pairs for leave-k-out
  # future CV.
  #
  # nT        : total number of time-ordered columns in Y.
  # min_train : width of the first training block (burn-in). Must be
  #             large enough for cal_mef_admm() to run.
  # k         : number of consecutive future columns held out per fold.
  # step      : how far the origin advances between folds. Defaults to
  #             k (non-overlapping test blocks tiling the data). Use
  #             step < k for more, overlapping folds; step > k to skip
  #             data.
  # window    : "expanding" -- training block always starts at column 1
  #             and grows.
  #             "sliding"   -- training block has fixed width min_train
  #             and rolls forward with the origin.
  # gap       : number of columns to skip between the end of training
  #             and the start of the test block (0 by default).
  #
  # Returns a list of list(train_idx = <int vector>, test_idx = <int vector>),
  # in chronological order.
  
  window <- match.arg(window)
  if (is.null(step)) step <- k
  stopifnot(k > 0, step > 0, min_train > 0)
  
  splits <- list()
  train_end <- min_train  # last included training column (1-based, inclusive)
  fold <- 0L
  repeat {
    test_start <- train_end + gap + 1L
    test_end   <- test_start + k - 1L
    if (test_end > nT) break
    train_start <- if (window == "expanding") 1L else (train_end - min_train + 1L)
    fold <- fold + 1L
    splits[[fold]] <- list(train_idx = train_start:train_end,
                           test_idx  = test_start:test_end)
    train_end <- train_end + step
  }
  splits
}



cv_lambda_cal_mef_admm <- function(Y, lambda_grid,
                                   R, vec.r = 0, Delta = 0.1,
                                   rho = 1, weights = NULL, weight_eps = 1e-6, rho_adapt = 1,
                                   damping = 0, maxiter = 100,
                                   abstol = 1e-8, reltol = 1e-8,
                                   min_train, k, step = NULL,
                                   window = c("expanding", "sliding"), gap = 0,
                                   loss_fn = NULL,
                                   verbose = TRUE) {

  #browser()
  #   -  Y, R, vec.r, Delta, rho, weights, rho_adapt, damping, maxiter,
  #   abstol, reltol : passed straight through to cal_mef_admm() on every
  #   fold/lambda combination (lambda itself is swept over lambda_grid).
  #   -  min_train, k, step, window, gap : see leave_k_out_future_splits().
  #   -  loss_fn : function(gamma_hat, Y_test, Delta, R, vec.r) -> scalar.
  #                Defaults as l2-norm of 1-step ahead prediction
  #   -  verbose : print progress per fold.
  #
  # Returns a list with:
  #   lambda_grid, errors (n_lambda x n_folds matrix), mean_error,
  #   se_error, best_lambda (minimizes mean_error), lambda_1se
  #   (glmnet-style: largest lambda within 1 SE of the best -- assumes
  #   lambda_grid represents increasing regularization strength),
  #   splits.
  
  
  nT <- ncol(Y)
  q <- ncol(R)
  lambda_grid <- sort(lambda_grid)
  window <- match.arg(window)
  
  if (is.null(loss_fn)) {
    loss_fn <- cGrOU_residuals
  }
  
  splits <- leave_k_out_future_splits(nT, min_train, k, step = step,
                                      window = window, gap = gap)
  if (length(splits) == 0)
    stop("No folds produced -- min_train + k (+ gap) is too large relative ",
         "to ncol(Y). Reduce min_train/k/gap or provide more data.")
  
  n_lambda <- length(lambda_grid)
  n_folds  <- length(splits)
  errors <- matrix(NA_real_, nrow = n_lambda, ncol = n_folds)
  
  for (j in seq_along(splits)) {
    tr <- splits[[j]]$train_idx
    te <- splits[[j]]$test_idx
    Y_train <- Y[, tr, drop = FALSE]
    Y_test  <- Y[, te, drop = FALSE]
    
    Y_eval <- cbind(Y_train[, ncol(Y_train), drop = FALSE], Y_test) # as input to loss_fn
    
    # If weights == TRUE, cal_mef_admm() recomputes adaptive weights
    # via its own optim() call every single time it's invoked, even
    # though those weights don't depend on lambda. Since they only
    # depend on Y_train, you can compute them once per fold and reuse
    # across the whole lambda grid:
    
    # if(isTRUE(weights)){
    #   gamma.mef  <- tryCatch(
    #     mef_gauss_newton(Y_train, R = R, vec.r = vec.r, Delta = Delta, maxiter = 100)$gamma,
    #     error = function(e) {
    #       warning(sprintf("\nfold %d: mef_gauss_newton() failed (%s); trying with rho_adaptive = 0 \n",
    #                       j, conditionMessage(e)))
    #     }
    #   )
    #   fold_weights <- (abs(R %*% gamma.mef) + weight_eps)^(-rho_adapt)
    # } else
    #   fold_weights = weights
    
    fold_weights <- weights
    if(isTRUE(weights)){
      fold_weights <- tryCatch({
        gamma.mef <- mef_gauss_newton(Y_train, R, vec.r = vec.r, Delta = Delta, maxiter = 100)$gamma
        as.numeric((abs(R %*% gamma.mef) + weight_eps)^(-rho_adapt))
      },
      error = function(e) {
        warning(sprintf("\nfold %d: mef_gauss_newton() failed (%s); falling back to weights = NULL (no adaptive weighting) for this fold",
                        j, conditionMessage(e)))
        NULL
      })
    }
    
    
    for (i in seq_along(lambda_grid)) {
      lam <- lambda_grid[i]
      fit <- tryCatch(
        cal_mef_admm(as.matrix(Y_train), R, vec.r = vec.r, Delta = Delta,
                     lambda = lam, rho = rho, weights = fold_weights, weight_eps = weight_eps,
                     rho_adapt = rho_adapt, damping = damping,
                     maxiter = maxiter, abstol = abstol, reltol = reltol),
        error = function(e) {
          warning(sprintf("fold %d, lambda %.4g: cal_mef_admm() failed (%s)",
                          j, lam, conditionMessage(e)))
          NULL
        }
      )
      if (!is.null(fit)) {
        errors[i, j] <- loss_fn(fit$gamma, Y_eval, Delta, R, vec.r)
      }
    }
    
    if (verbose) {
      cat(sprintf(
        "fold %d/%d: train cols [%d:%d] (%d obs), test cols [%d:%d]\n",
        j, n_folds, min(tr), max(tr), length(tr), min(te), max(te)
      ))
    }
  }
  
  mean_error <- rowMeans(errors, na.rm = TRUE)
  n_valid    <- rowSums(!is.na(errors))
  se_error   <- apply(errors, 1, function(r) sd(r, na.rm = TRUE)) / sqrt(n_valid)
  
  best_idx <- which.min(mean_error)
  best_lambda <- lambda_grid[best_idx]
  
  threshold  <- mean_error[best_idx] + se_error[best_idx]
  within_1se <- which(mean_error <= threshold)
  lambda_1se <- lambda_grid[max(within_1se)]  # largest lambda = most regularized
    
  
  list(
    lambda_grid = lambda_grid,
    errors      = errors,
    mean_error  = mean_error,
    se_error    = se_error,
    best_lambda = best_lambda,
    lambda_1se  = lambda_1se,
    splits      = splits
  )
}



cv_cal_mef <- function(Y, R, lambda_grid, rho_adapt_grid,
                       vec.r = 0, Delta = 0.1,
                       rho = 1, fit_adapt = TRUE, weight_eps = 1e-6,
                       damping = 0, maxiter = 100,
                       abstol = 1e-8, reltol = 1e-8,
                       min_train, k, step = NULL,
                       window = c("expanding", "sliding"), gap = 0,
                       loss_fn = NULL,
                       parallel = FALSE, n_workers = NULL, functions_files = NULL,
                       step_control = FALSE, curvature = "exact",
                       jacobian = "exact",
                       sign_constraint = "nonneg",
                       verbose = TRUE, ...) {
  # Select (lambda, rho_adapt) jointly for cal_mef_admm() by leave-k-out future CV -- the
  # 2-hyperparameter extension of cv_lambda_cal_mef_admm(). Same CV splitting, same default loss,
  # same tryCatch-per-fit robustness; the differences are: a 2-D grid instead of a 1-D one, an
  # optional parallel backend, and a long-format (not matrix) errors table, since a 3-way
  # (fold x lambda x rho_adapt) result doesn't fit a single matrix as naturally as the 1-D case did.
  #
  # Targets the cal_mef_admm()/gamma_update()/mef_gauss_newton() version where R*gamma = z is the
  # constraint throughout (plain R everywhere, adaptive weight only in the z-update's per-
  # coordinate threshold)
  #
  # jacobian : passed to cal_mef_admm() on every job AND to the first-stage mef_gauss_newton() of
  #   each fold, so both stages use the same Jacobian / estimating function (see cal_mef_admm()).
  # ... : forwarded to cal_mef_admm() on every job, for any argument not already named above
  #   (e.g. gamma_update_eigen_lhs, Jk_eigen, verbose [cal_mef_admm's own, distinct from this
  #   function's verbose], br) -- let this function stay compatible with new cal_mef_admm()
  #   arguments without needing an update every time one is added.
  #
  # Y, R, vec.r, Delta, rho, damping, maxiter, abstol, reltol : passed straight through to
  #   cal_mef_admm() on every fold/lambda/rho_adapt combination.
  # weights : should be TRUE (the default) for this function to do anything meaningful --
  #   with weights = NULL or a fixed vector, every rho_adapt gives an identical
  #   fit, so cv_cal_mef() warns (but still runs) if weights isn't TRUE.
  # step_control, curvature : passed to cal_mef_admm() and to the first-stage mef_gauss_newton() of each fold.
  # sign_constraint : "nonneg" (default), "none", or a vector of length nrow(Y)^2 with entries 1, 0, -1;
  #   passed to cal_mef_admm() on every job, see there. Checked once before the folds are fitted, so
  #   an invalid value stops here instead of making every job fail. The first-stage fit of each
  #   fold (mef_gauss_newton()) is unpenalised and has no sign constraint, whatever this setting.
  # weight_eps : see cal_mef_admm() -- floor before the negative power in the adaptive weight
  #   formula; held fixed across the grid (not swept).
  # min_train, k, step, window, gap : see leave_k_out_future_splits().
  # loss_fn : function(gamma_hat, Y_eval, Delta, R, vec.r) -> scalar. Defaults to
  #   loss_l2_cGrOU_pred(), exactly as in cv_lambda_cal_mef_admm().
  # parallel : if TRUE, runs the (fold, lambda, rho_adapt) grid across a PSOCK cluster via the
  #   `parallel` package (base R, no extra install, works on Windows too -- not fork-based).
  # n_workers : cluster size when parallel = TRUE; defaults to parallel::detectCores() - 1.
  # functions_files : optional character vector of script paths to source() on each worker (e.g.
  #   c("GrOU_functions_reorganized.R")). If NULL (default), the current global environment is
  #   exported to the workers instead -- convenient for interactive use, but can be slow to set up
  #   if your global environment holds large objects; pass functions_files for a leaner cluster
  #   setup if you already keep your functions in sourced scripts.
  # verbose : print progress per fold (Phase 1) and per fold when Phase 2 finishes it.
  #
  # Returns a list with:
  #   lambda_grid, rho_adapt_grid, param_grid (every (lambda, rho_adapt) pair),
  #   errors (long data.frame: fold, lambda, rho_adapt, error),
  #   summary (data.frame: lambda, rho_adapt, mean_error, se_error, n_valid -- one row per
  #     combination, aggregated across folds),
  #   best_lambda, best_rho_adapt (jointly minimizing mean_error over the full grid),
  #   splits,
  #   sign_constraint ([ nrow(Y)^2 x 1 ] sign vector used by every fit, entries 1, 0, -1).

  window <- match.arg(window)
  nT <- ncol(Y)
  sgn <- resolve_sign_constraint(sign_constraint, nrow(Y))   # check the input before any fit
  lambda_grid <- sort(unique(lambda_grid))
  rho_adapt_grid <- sort(unique(rho_adapt_grid))
  
  if (is.null(loss_fn)) {
    loss_fn <- cGrOU_residuals
  }
  
  extra_args <- list(...)   # forwarded to cal_mef_admm() on every job
  jacobian <- match.arg(jacobian, c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base"))
  
  if (isFALSE(fit_adapt) && length(rho_adapt_grid) > 1)
    warning("fit_adapt is FALSE -- rho_adapt has no effect on cal_mef_admm() in that case, ",
            "so every rho_adapt in rho_adapt_grid will give identical results for a given lambda.")
  
  splits <- leave_k_out_future_splits(nT, min_train, k, step = step, window = window, gap = gap)
  if (length(splits) == 0)
    stop("No folds produced -- min_train + k (+ gap) is too large relative ",
         "to ncol(Y). Reduce min_train/k/gap or provide more data.")
  n_folds <- length(splits)
  
  # R never changes across folds/lambdas/rho_adapt values -- compute RtR once
  RtR <- crossprod(R)
  
  if(mean(R!=0) < 0.1)
    R_sparse <- Matrix::Matrix(R, sparse = TRUE)
  else
    R_sparse <- NULL
  
  # ---- Phase 1 (serial): per fold, build Y_train/Y_eval and precompute the k_tilde (mef_gauss_newton)
  fold_data <- vector("list", n_folds)
  
  for (j in seq_along(splits)) {
    tr <- splits[[j]]$train_idx
    te <- splits[[j]]$test_idx
    Y_train <- Y[, tr, drop = FALSE]
    Y_test  <- Y[, te, drop = FALSE]
    Y_eval  <- cbind(Y_train[, ncol(Y_train), drop = FALSE], Y_test)
    
    
    gamma_adapt <- NULL
    # adaptive, but weights are not given, hence they have to be computed on each fold
    if (isTRUE(fit_adapt)) {
      gamma_adapt <- tryCatch(
        mef_gauss_newton(Y_train, R = R, RtR = RtR, R_sparse = R_sparse, vec.r = vec.r, Delta = Delta, maxiter = 100,
                         step_control = step_control, curvature = curvature, jacobian = jacobian)$gamma,
        error = function(e) {
          warning(sprintf("fold %d: mef_gauss_newton() failed (%s); falling back to fit_adapt = FALSE (no adaptive weighting, all rho_adapt identical) for this fold",
                          j, conditionMessage(e)))
          NULL
        }
      )
    }
    
    fold_data[[j]] <- list(j = j, Y_train = Y_train, Y_eval = Y_eval, gamma_adapt = gamma_adapt,
                           tr = tr, te = te)
    # in fold_data[[j]], gamma_adapt is NULL if:
    # fit_adapt = NULL
    # fit_adapt is [ q x 1 ]
    # fit_adapt is [ d^2 x 1 ]
    # fit_adapt is TRUE and the computation of mef_gauss_newton fails
    
    if (verbose)
      cat(sprintf("fold %d/%d prepared: train cols [%d:%d] (%d obs), test cols [%d:%d]%s\n",
                  j, n_folds, min(tr), max(tr), length(tr), min(te), max(te),
                  if (isTRUE(fit_adapt) && is.null(gamma_adapt)) " -- adaptive weighting unavailable" else ""))
  }
  
  # ---- Phase 2: the flat (fold, lambda, rho_adapt) job grid
  jobs <- expand.grid(fold_idx = seq_len(n_folds),
                      rho_adapt = rho_adapt_grid,
                      lambda = lambda_grid,
                      KEEP.OUT.ATTRS = FALSE)
  
  run_one_job <- function(i) {
    fd  <- fold_data[[jobs$fold_idx[i]]]
    lam <- jobs$lambda[i]
    ra  <- jobs$rho_adapt[i]
    
    job_fit_adapt <- fit_adapt
    if (isTRUE(fit_adapt) && !is.null(fd$gamma_adapt))
      job_fit_adapt <- fd$gamma_adapt
    else if (isTRUE(fit_adapt))
      job_fit_adapt <- NULL   # gamma_adapt failed for this fold -- fall back to no adaptive weighting
    
    fit <- tryCatch(
      do.call(cal_mef_admm, c(list(fd$Y_train, R, RtR, R_sparse, vec.r = vec.r, Delta = Delta, lambda = lam, rho = rho,
                                   fit_adapt = job_fit_adapt, rho_adapt = ra, weight_eps = weight_eps,
                                   damping = damping, maxiter = maxiter, abstol = abstol, reltol = reltol,
                                   step_control = step_control, curvature = curvature, jacobian = jacobian,
                                   sign_constraint = sgn),
                              extra_args)),
      error = function(e) {
        warning(sprintf("fold %d, lambda %.4g, rho_adapt %.4g: cal_mef_admm() failed (%s)",
                        fd$j, lam, ra, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(fit)) return(NA_real_)
    loss_fn(fit$gamma, fd$Y_eval, Delta, R, vec.r)
  }
  
  n_jobs <- nrow(jobs)
  if (verbose) cat(sprintf("\nrunning %d (fold x lambda x rho_adapt) fits%s...\n",
                           n_jobs, if (parallel) " in parallel" else ""))
  
  if (parallel) {
    if (!requireNamespace("parallel", quietly = TRUE))
      stop("parallel = TRUE requires the 'parallel' package (part of base R).")
    if (is.null(n_workers)) n_workers <- max(1, parallel::detectCores() - 1)
    
    cl <- parallel::makeCluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    
    if (!is.null(functions_files)) {
      parallel::clusterExport(cl, "functions_files", envir = environment())
      parallel::clusterEvalQ(cl, for (f in functions_files) source(f))
    } else {
      parallel::clusterExport(cl, ls(envir = .GlobalEnv), envir = .GlobalEnv)
    }
    parallel::clusterEvalQ(cl, { suppressMessages({library(Matrix); library(dplyr)}) })
    parallel::clusterExport(cl, c("R", "vec.r", "Delta", "rho", "weights", "weight_eps",
                                  "damping", "maxiter", "abstol", "reltol", "loss_fn",
                                  "fold_data", "jobs", "extra_args"),
                            envir = environment())
    
    job_errors <- unlist(parallel::parLapply(cl, seq_len(n_jobs), run_one_job))
  } else {
    job_errors <- vapply(seq_len(n_jobs), run_one_job, numeric(1))
  }
  
  errors <- data.frame(fold = jobs$fold_idx, lambda = jobs$lambda,
                       rho_adapt = jobs$rho_adapt, error = job_errors)
  
  # ---- Aggregate across folds, one row per (lambda, rho_adapt) ----
  summary_df <- do.call(rbind, lapply(split(errors, list(errors$lambda, errors$rho_adapt), drop = TRUE),
                                      function(sub) data.frame(lambda = sub$lambda[1], rho_adapt = sub$rho_adapt[1],
                                                               mean_error = mean(sub$error, na.rm = TRUE),
                                                               se_error   = sd(sub$error, na.rm = TRUE) / sqrt(sum(!is.na(sub$error))),
                                                               n_valid    = sum(!is.na(sub$error)))))
  rownames(summary_df) <- NULL
  summary_df <- summary_df[order(summary_df$lambda, summary_df$rho_adapt), ]
  
  best_idx <- which.min(summary_df$mean_error)
  best_lambda    <- summary_df$lambda[best_idx]
  best_rho_adapt <- summary_df$rho_adapt[best_idx]
  
  if (verbose)
    cat(sprintf("\nbest: lambda = %.4g, rho_adapt = %.4g (mean CV error = %.4g)\n",
                best_lambda, best_rho_adapt, summary_df$mean_error[best_idx]))
  
  list(
    lambda_grid    = lambda_grid,
    rho_adapt_grid = rho_adapt_grid,
    param_grid     = expand.grid(lambda = lambda_grid, rho_adapt = rho_adapt_grid, KEEP.OUT.ATTRS = FALSE),
    errors         = errors,
    summary        = summary_df,
    best_lambda    = best_lambda,
    best_rho_adapt = best_rho_adapt,
    splits         = splits,
    sign_constraint = sgn
  )
}         


# ---- 4b. BIC SELECTION  -----------------------------------
#    alternative to cross-validation for choosing (lambda, rho_adapt):
#    every candidate is fitted ONCE on the full sample and scored by
#
#        BIC = N * log(RSS / N) + df * log(N)
#
#    RSS : residual sum of squares of the one-step-ahead predictions
#          Y_t - expm(-Delta * Qhat) Y_{t-1}, with Qhat built from the sparse estimate z
#    N   : d * (nT - 1), number of scalar observations entering RSS
#    df  : number of free parameters left once the zeros of z are imposed, see cal_df()
#
#    The first term is -2 x the maximised Gaussian log-likelihood of the transitions with
#    innovation covariance sigma^2 * I (sigma^2 profiled out, constants dropped).

cal_df <- function(z, R, tol = 1e-8) {
  #   *z*    : [ d^2 x 1 ]  vector    sparse estimate of vec(Q) (the `z` of cal_mef_admm())
  #   *R*    : [ d^2 x q ]  matrix    matrix of parameter constraints, vec(Q) = R gamma
  #   *tol*  : scalar                 an entry with abs(z) <= tol counts as zero
  #
  # OUTPUT
  #   scalar: degrees of freedom of the fit = dimension of the set of gamma that satisfy the
  #   zero pattern of z, { gamma : (R gamma)_j = 0 for every j with z_j = 0 }
  #                      = q - rank(R[zero rows, ]).
  #
  #   This is the degrees of freedom of the generalized lasso (Tibshirani & Taylor, 2012,
  #   "Degrees of freedom in lasso problems", Ann. Statist.), which for an ordinary lasso
  #   reduces to the number of non-zero coefficients (Zou, Hastie & Tibshirani, 2007).
  #   It differs from effective_dof(), which counts the non-zero entries of z: the d^2
  #   entries of vec(Q) are tied by the constraints in R (only q of them are free), so the
  #   number of non-zero entries overstates the number of free parameters.

  zero <- abs(as.numeric(z)) <= tol
  q <- ncol(R)
  if (!any(zero)) return(q)
  q - qr(R[zero, , drop = FALSE])$rank
}


cgrou_bic <- function(z, Y, Delta, R, vec.r = 0, tol = 1e-8) {
  #   *z*      : [ d^2 x 1 ]  vector    sparse estimate (the `z` of cal_mef_admm())
  #   *Y*      : [ d x nT ]   matrix    observed time series the model was fitted on
  #   *Delta*  : scalar                 time step size = 1 / sampling freq
  #   *R*      : [ d^2 x q ]  matrix    matrix of parameter constraints
  #   *vec.r*  : 0 or [ d^2 x 1 ]       vector of parameter shift
  #   *tol*    : scalar                 threshold for a zero entry of z
  #
  # OUTPUT
  #   list(bic, rss, sigma2hat, df, N, n_zero) -- in-sample BIC of the fit, see the header of
  #   this section. Same formula as grou_sigma2_bic(..., sigma_method = "trace"), with the
  #   prediction computed from z (not gamma) and df from cal_df().

  d  <- nrow(Y)
  nT <- ncol(Y)

  Q   <- matrix(as.numeric(z) + vec.r, nrow = d)
  phi <- expm(- Delta * Q) %>% as.matrix()

  resid <- Y[, -1, drop = FALSE] - phi %*% Y[, -nT, drop = FALSE]
  rss   <- sum(resid^2)

  N  <- d * (nT - 1)
  df <- cal_df(z, R, tol = tol)
  sigma2hat <- rss / N

  list(bic = N * log(sigma2hat) + df * log(N),
       rss = rss, sigma2hat = sigma2hat, df = df, N = N,
       n_zero = sum(abs(as.numeric(z)) <= tol))
}


bic_cal_mef <- function(Y, R, lambda_grid, rho_adapt_grid,
                        vec.r = 0, Delta = 0.1,
                        rho = 1, fit_adapt = TRUE, weight_eps = 1e-6,
                        damping = 0, maxiter = 100, maxiter.mef = 100,
                        abstol = 1e-6, reltol = 1e-6,
                        tol_zero = 1e-8,
                        step_control = FALSE, curvature = "exact",
                        jacobian = "exact",
                        verbose = TRUE, ...) {
  # Select (lambda, rho_adapt) for cal_mef_admm() by BIC -- the counterpart of cv_cal_mef().
  # Every (lambda, rho_adapt) of the grid is fitted once on the WHOLE sample Y; the pair with
  # the smallest BIC (see cgrou_bic()) is selected. No data splitting and no refit: the fit
  # that was scored is the fit that is returned.
  #
  # Y, R, vec.r, Delta, rho, damping, maxiter, abstol, reltol, ... : passed to cal_mef_admm().
  # fit_adapt : as in cal_mef_admm(). If TRUE, the first-stage unpenalised fit is computed
  #   once here and reused for the whole grid.
  # tol_zero  : threshold below which an entry of z counts as zero (for df).
  # step_control, curvature : passed to cal_mef_admm() and to the first-stage mef_gauss_newton().
  # jacobian  : passed to cal_mef_admm() and to the first-stage mef_gauss_newton() (see cal_mef_admm()).
  #
  # Returns a list with:
  #   lambda_grid, rho_adapt_grid,
  #   summary (data.frame, one row per (lambda, rho_adapt): bic, rss, sigma2hat, df, n_zero,
  #     niter, converged),
  #   best_lambda, best_rho_adapt (minimising bic),
  #   best_fit (the cal_mef_admm() output at the selected pair),
  #   gamma_first_stage (if fit_adapt = TRUE), N.

  lambda_grid    <- sort(unique(lambda_grid))
  rho_adapt_grid <- sort(unique(rho_adapt_grid))
  jacobian <- match.arg(jacobian, c("exact", "exact_block", "exact_B2", "commute_fast", "commute_base"))

  if (isFALSE(fit_adapt) && length(rho_adapt_grid) > 1)
    warning("fit_adapt is FALSE -- rho_adapt has no effect on cal_mef_admm() in that case, ",
            "so every rho_adapt in rho_adapt_grid will give identical results for a given lambda.")

  RtR <- crossprod(R)
  R_sparse <- if (mean(R != 0) < 0.1) Matrix::Matrix(R, sparse = TRUE) else NULL

  # first-stage fit: does not depend on (lambda, rho_adapt)
  gamma_first_stage <- NULL
  if (isTRUE(fit_adapt)) {
    gamma_first_stage <- as.numeric(mef_gauss_newton(Y, R, RtR = RtR, R_sparse = R_sparse,
                                                     vec.r = vec.r, Delta = Delta,
                                                     maxiter = maxiter.mef,
                                                     step_control = step_control, curvature = curvature,
                                                     jacobian = jacobian)$gamma)
    fit_adapt <- gamma_first_stage
  }

  grid <- expand.grid(lambda = lambda_grid, rho_adapt = rho_adapt_grid, KEEP.OUT.ATTRS = FALSE)
  fits <- vector("list", nrow(grid))
  rows <- vector("list", nrow(grid))

  for (g in seq_len(nrow(grid))) {
    fit <- tryCatch(
      cal_mef_admm(Y, R, RtR = RtR, R_sparse = R_sparse, vec.r = vec.r, Delta = Delta,
                   lambda = grid$lambda[g], rho = rho,
                   fit_adapt = fit_adapt, rho_adapt = grid$rho_adapt[g], weight_eps = weight_eps,
                   damping = damping, maxiter = maxiter, abstol = abstol, reltol = reltol,
                   step_control = step_control, curvature = curvature, jacobian = jacobian, ...),
      error = function(e) {
        warning(sprintf("lambda %.4g, rho_adapt %.4g: cal_mef_admm() failed (%s)",
                        grid$lambda[g], grid$rho_adapt[g], conditionMessage(e)))
        NULL
      }
    )

    if (is.null(fit)) {
      rows[[g]] <- data.frame(lambda = grid$lambda[g], rho_adapt = grid$rho_adapt[g],
                              bic = NA_real_, rss = NA_real_, sigma2hat = NA_real_,
                              df = NA_real_, n_zero = NA_real_, niter = NA_real_, converged = NA)
    } else {
      b <- cgrou_bic(fit$z, Y, Delta, R, vec.r = vec.r, tol = tol_zero)
      fits[[g]] <- fit
      rows[[g]] <- data.frame(lambda = grid$lambda[g], rho_adapt = grid$rho_adapt[g],
                              bic = b$bic, rss = b$rss, sigma2hat = b$sigma2hat,
                              df = b$df, n_zero = b$n_zero,
                              niter = fit$niter, converged = fit$niter < maxiter)
    }
  }

  summary_df <- do.call(rbind, rows)
  if (all(is.na(summary_df$bic)))
    stop("cal_mef_admm() failed for every (lambda, rho_adapt) of the grid.")

  best_idx <- which.min(summary_df$bic)

  if (verbose)
    cat(sprintf("\nbest: lambda = %.4g, rho_adapt = %.4g (BIC = %.6g, df = %d)\n",
                summary_df$lambda[best_idx], summary_df$rho_adapt[best_idx],
                summary_df$bic[best_idx], summary_df$df[best_idx]))

  list(
    lambda_grid       = lambda_grid,
    rho_adapt_grid    = rho_adapt_grid,
    summary           = summary_df,
    best_lambda       = summary_df$lambda[best_idx],
    best_rho_adapt    = summary_df$rho_adapt[best_idx],
    best_fit          = fits[[best_idx]],
    gamma_first_stage = gamma_first_stage,
    N                 = nrow(Y) * (ncol(Y) - 1)
  )
}


# ---- 5. GENERIC MC-fit RUNNER ----------------------------------------------
# fit_fun    : function(i) that fits replicate i and returns the fitted object
#              (so it can close over y_sampled, R, Delta, etc.)
# extract_fun: function(fit_obj) -> named list of parameters to store as columns
#              e.g. list(gamma = fit_obj$gamma)
# B          : number of MC replicates
#
# Returns a list with:
#   $fits    : list of length B with the raw fit objects
#   $params  : named list of matrices, one row-block per extracted parameter
#   $time    : numeric vector of length B, seconds per fit
#   $time_summary : mean/sd/total elapsed
# run_mc_fits <- function(fit_fun, extract_fun, B, parallel = FALSE, verbose = TRUE) {
#   
#   one_rep <- function(i) {
#     if (verbose) cat("\n replicate:", i)
#     
#     t0 <- Sys.time()
#     fit_obj <- fit_fun(i)
#     elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
#     
#     list(fit = fit_obj, time = elapsed, params = extract_fun(fit_obj))
#   }
#   
#   results <- if (parallel) {
#     future_lapply(seq_len(B), one_rep, future.seed = TRUE)
#   } else {
#     lapply(seq_len(B), one_rep)
#   }
#   
#   fits  <- lapply(results, `[[`, "fit")
#   times <- vapply(results, `[[`, "time", FUN.VALUE = numeric(1))
#   
#   # stack each named parameter across replicates into a matrix (params x B)
#   param_names <- names(results[[1]]$params)
#   params <- setNames(
#     lapply(param_names, function(nm) {
#       do.call(cbind, lapply(results, function(r) r$params[[nm]]))
#     }),
#     param_names
#   )
#   
#   list(
#     fits = fits,
#     params = params,
#     time = times,
#     time_summary = c(mean = mean(times), sd = sd(times), total = sum(times))
#   )
# }

run_mc_fits <- function(fit_fun, extract_fun, B,
                        parallel = FALSE,
                        verbose = TRUE,
                        checkpoint_file = NULL,
                        checkpoint_every = NULL,
                        restart = TRUE,
                        signature = NULL) {

  # CHECKPOINTING (when checkpoint_file is given)
  #   Every replicate is saved by the worker as soon as it finishes, in the folder
  #   <checkpoint_file without .rds>_parts/rep_<i>.rds. An interrupted run (e.g. a cluster job
  #   killed at its time limit) loses at most the replicates that were being fitted.
  #   restart = FALSE : read what is already saved and fit only the missing replicates.
  #   restart = TRUE  : delete what is saved and start from scratch.
  #   When all replicates are done they are written to checkpoint_file and the _parts folder
  #   is removed.
  #
  #   *checkpoint_every* : no longer used (kept so that existing calls still work). The
  #                        replicates are not split into batches any more, so all the workers
  #                        are busy all the time.
  #   *signature*        : optional list of the settings of this run. It is saved with the
  #                        checkpoint; resuming with a different signature stops with an
  #                        error instead of silently mixing results of different settings.

  done <- list()
  parts_dir <- NULL

  if (!is.null(checkpoint_file)) {
    parts_dir <- paste0(sub("\\.rds$", "", checkpoint_file), "_parts")
    sig_file  <- file.path(parts_dir, "signature.rds")

    if (restart) {
      if (file.exists(checkpoint_file) || dir.exists(parts_dir)) {
        if (verbose)
          cat(sprintf("\nrestart = TRUE: deleting existing checkpoint (%s) and starting from scratch\n",
                      checkpoint_file))
        unlink(checkpoint_file)
        unlink(parts_dir, recursive = TRUE)
      }
    } else {
      # settings of the interrupted run
      if (!is.null(signature) && file.exists(sig_file) &&
          !isTRUE(all.equal(readRDS(sig_file), signature)))
        stop("The checkpoint in ", parts_dir, " was created with different settings. ",
             "Use restart = TRUE (restart_fit <- TRUE) to start from scratch, or delete that folder.")

      # consolidated checkpoint (all replicates of a completed call)
      if (file.exists(checkpoint_file)) {
        ckpt <- readRDS(checkpoint_file)
        if (!is.null(ckpt$B) && ckpt$B != B)
          warning(sprintf("checkpoint was saved for B = %d, but B = %d was requested -- resuming anyway, but double-check this is intentional",
                          ckpt$B, B))
        done <- ckpt$results
      }

      # replicates saved one by one
      for (f in list.files(parts_dir, pattern = "^rep_[0-9]+\\.rds$", full.names = TRUE)) {
        r <- tryCatch(readRDS(f), error = function(e) NULL)
        if (!is.null(r))
          done[[as.character(as.integer(sub("^rep_([0-9]+)\\.rds$", "\\1", basename(f))))]] <- r
      }

      done <- done[names(done) %in% as.character(seq_len(B))]
      if (verbose && length(done) > 0)
        cat(sprintf("\nResuming from checkpoint: %d/%d replicates already done (%s)\n",
                    length(done), B, checkpoint_file))
    }

    dir.create(parts_dir, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(signature)) saveRDS(signature, sig_file)
  }

  remaining <- setdiff(seq_len(B), as.integer(names(done)))

  if (length(remaining) == 0) {
    if (verbose) cat("\nAll replicates already completed per checkpoint file.\n")
  } else {

    p <- progressor(along = remaining)

    one_rep <- function(i) {
      t0 <- Sys.time()
      fit_obj <- fit_fun(i)
      elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      res <- list(fit = fit_obj, time = elapsed, params = extract_fun(fit_obj))

      # save this replicate now (written to a temporary name first, so that a job killed
      # while writing never leaves a half-written rep_<i>.rds)
      if (!is.null(parts_dir)) {
        part <- file.path(parts_dir, sprintf("rep_%05d.rds", i))
        saveRDS(res, paste0(part, ".tmp"))
        file.rename(paste0(part, ".tmp"), part)
      }

      p(sprintf("replicate %d done (%.1fs)", i, elapsed))   # <- reports progress live, from inside the worker
      res
    }

    # future.chunk.size = 1: one replicate per task, handed to the first free worker
    new_results <- if (parallel) {
      future_lapply(remaining, one_rep, future.seed = TRUE, future.chunk.size = 1)
    } else {
      lapply(remaining, one_rep)
    }
    names(new_results) <- as.character(remaining)
    done[names(new_results)] <- new_results

    if (!is.null(checkpoint_file)) {
      saveRDS(list(results = done, B = B, timestamp = Sys.time()), checkpoint_file)
      unlink(parts_dir, recursive = TRUE)
    }
  }

  # put results back in order 1..B
  results <- done[as.character(seq_len(B))]

  fits  <- lapply(results, `[[`, "fit")
  times <- vapply(results, `[[`, "time", FUN.VALUE = numeric(1))

  param_names <- names(results[[1]]$params)
  params <- setNames(
    lapply(param_names, function(nm) {
      do.call(cbind, lapply(results, function(r) r$params[[nm]]))
    }),
    param_names
  )

  list(
    fits = fits,
    params = params,
    time = times,
    time_summary = c(mean = mean(times), sd = sd(times), total = sum(times))
  )
}


# ---- 6. PREDICTION, RESIDUALS, VARIANCE OF THETAHAT / GAMMAHAT ---------------

#    GrOU_pred/GrOU_P/GrOU_C/GrOU_sigma_mm are for the unconstrained (theta) model;
#    cGrOU_pred is the equivalent for the constrained/constrained+adaptive (gamma)
#    model. GrOU_residuals/GrOU_sigma are shared by both, since they only operate on
#    (datas, pred) regardless of which model produced pred.


GrOU_P = function(datas, Abar, theta, Delta){
  
  #   *datas*       : [ n x nT ] matrix    observed time series
  #   *theta*       : [ 2 x 1 ]  vector    theta = c(theta_1, theta_2)
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *Abar*        : [ n x n ]  matrix    row normalized adjacency matrix
  #
  # OUTPUT
  #   [ 2 x 2 ] matrix: conditional variance of the estimating function / sqrt(nT) normalization
  #   (see cited reference), used together with GrOU_C() for the asymptotic variance of thetahat.
  
  n = dim(datas)[1]
  nT = dim(datas)[2]
  
  # build phi
  Q = theta[2] * diag(1, n) + theta[1] * Abar
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  p11 <- p12 <- p21 <- p22 <- rep(NA, nT)
  for (i in 2:nT){
    phiX <- phi %*% datas[,i-1]
    p11[i] <- t(Abar %*% phiX) %*% Abar %*% phiX
    p12[i] <- t(phiX) %*% t(Abar) %*% phiX
    p21[i] <- t(p12[i])
    p22[i] <- t(phiX) %*% phiX
  }
  
  return(matrix(c(sum(p11[-1]), sum(p21[-1]), sum(p12[-1]), sum(p22[-1])), ncol = 2))
}

GrOU_C = function(Abar, theta, Delta){
  
  #   *theta*       : [ 2 x 1 ]  vector    theta = c(theta_1, theta_2)
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *Abar*        : [ n x n ]  matrix    row normalized adjacency matrix
  #
  # OUTPUT
  #   [ 2 x 2 ] matrix: unconditional (asymptotic) variance matrix for thetahat.
  
  n = dim(Abar)[1]

  # build phi
  Q = theta[2] * diag(1, n) + theta[1] * Abar
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  Ae = phi %*% Abar
  G0 = (diag(n) - phi %*% phi) %>% solve()
  
  C11 <- t(Ae) %*% Ae %*% G0 %>% tr()
  C12 <- t(Ae) %*% phi %*% G0 %>% tr()                   # C is symmetric
  C22 <- t(phi) %*% phi %*% G0 %>% tr()
  
  return(matrix(c(C11, C12, C12, C22), ncol = 2))
}

GrOU_pred <- function(datas, thetahat, Delta, Abar){
  
  #   *datas*       : [ n x nT ] matrix    observed time series
  #   *thetahat*    : [ 2 x 1 ]  vector    estimated coefficients
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #   *Abar*        : [ n x n ]  matrix    row normalized adjacency matrix
  #
  # OUTPUT
  #   [ n x nT ] matrix of one-step-ahead predictions. pred[,1] is just seeded with datas[,1] (there's
  #   no previous value to predict it from) -- it is NOT a genuine forecast, so drop column 1 before
  #   computing any error metric on the result (GrOU_residuals() already forces that column to 0 for
  #   exactly this reason; see also grou_oos_forecast_error()/grou_sigma2_bic() below, which handle
  #   this automatically).
  
  n = dim(datas)[1]
  nT = dim(datas)[2]
  
  # build phi
  Q = thetahat[2] * diag(1, n) + thetahat[1] * Abar
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  pred <- matrix(NA, nrow = n, ncol = nT)
  pred[,1] = datas[,1]   # seed only, not a real prediction -- see note above
  for(t in 2:nT)
    pred[,t] <- phi %*% datas[,(t-1)]
  
  return(pred)
  
}

cGrOU_pred <- function(datas, gamma, Delta, R, vec.r = NULL){

  #   *datas*   : [ d x nT ]   matrix    time series to predict one step ahead (see note below on
  #                                      what to pass for out-of-sample forecasting)
  #   *gamma*   : [ q x 1 ]    vector    estimated free parameters (constrained or constrained+adaptive
  #                                      fit, e.g. cal_mef_admm(...)$gamma)
  #   *Delta*   : scalar                 time step size = 1 / sampling freq
  #   *R*       : [ d^2 x q ]  matrix    matrix of parameter constraints
  #   *vec.r*   : NULL or [ d^2 x 1 ]     vector of parameter shift; if NULL, set to zero
  #
  # OUTPUT
  #   [ d x nT ] matrix of one-step-ahead predictions, phi = expm(-Delta * Q), Q built from
  #   (gamma, R, vec.r) the same way constrained_mef()/compute_jac_mat() build it. pred[,1] is just
  #   seeded with datas[,1] (not a real forecast) -- see the same note on GrOU_pred() above.
  #
  #   This is the constrained-model analog of GrOU_pred() (which only handles the 2-parameter
  #   theta = c(theta1, theta2) model); use whichever matches how you fit gamma vs. theta.

  d  <- nrow(datas)
  nT <- ncol(datas)

  if(is.null(vec.r)) vec.r <- rep(0, d^2)
  kappa <- R %*% gamma + vec.r
  Q <- matrix(kappa, nrow = d)
  phi <- expm(- Delta * Q) %>% as.matrix()

  pred <- matrix(NA, nrow = d, ncol = nT)
  pred[,1] <- datas[,1]   # seed only, not a real prediction
  for(t in 2:nT)
    pred[,t] <- phi %*% datas[,(t-1)]

  return(pred)
}



mOU_pred <- function(datas, Q, Delta, h = 1){
  
  #   *datas*   : [ d x nT ]   matrix    time series to predict one step ahead (see note below on
  #                                      what to pass for out-of-sample forecasting)
  #   *Q*       : [ q x q ]    matrix    dynamics matrix
  #   *Delta*   : scalar                 time step size = 1 / sampling freq

  # OUTPUT
  #   [ d x (nT-1) ] matrix of one-step-ahead predictions, phi = expm(-Delta * Q)

  
  d  <- nrow(datas)
  nT <- ncol(datas)
  
  phi <- expm(- Delta*h * Q) %>% as.matrix()
  
  pred <- matrix(NA, nrow = d, ncol = nT)
  for(t in (h+1):nT)
    pred[,t] <- phi %*% datas[,(t-h)]
  
  return(pred[,-(1:h)])
}


GrOU_residuals <- function(datas, pred) {
  
  #   *datas*       : [ n x nT ] matrix    observed time series
  #   *pred*        : [ n x nT ] matrix    predicted values - first col == observed ts
  #
  # OUTPUT
  #   [ n x nT ] matrix of residuals; e[,1] is *forced* to 0 by construction (there is no
  #   genuine prediction for the first time point), not an actual zero residual -- drop that
  #   column before averaging/summing for any error metric (MAD, RMSE, sigma2hat, ...).
  
  n = dim(datas)[1]
  nT = dim(datas)[2]
  
  e = matrix(NA, nrow = n, ncol = nT)
  e[,1] = 0
  for(t in 2:nT)
    e[,t] = datas[,t] - pred[,t]
  return(e)
}


cGrOU_residuals <- function(gamma, datas, Delta, R, vec.r = NULL, l2norm = TRUE) {
  
  #   *datas*   : [ d x nT ]   matrix    observed time series (same block passed to cGrOU_pred())
  #   *gamma*   : [ q x 1 ]    vector    estimated free parameters
  #   *Delta*   : scalar                 time step size = 1 / sampling freq
  #   *R*       : [ d^2 x q ]  matrix    matrix of parameter constraints
  #   *vec.r*   : NULL or [ d^2 x 1 ]     vector of parameter shift; if NULL, set to zero
  #   *l2norm*  : logical                if TRUE, return the scalar L2 norm of the residuals
  #                                      instead of the residual matrix itself (default FALSE)
  #
  # OUTPUT
  #   If l2norm = FALSE (default): [ d x (nT-1) ] matrix of one-step-ahead residuals,
  #   datas[,-1] - cGrOU_pred(...)[,-1] -- column 1 is DROPPED, not zeroed (unlike
  #   GrOU_residuals(), which keeps datas' full width and forces column 1 to exactly 0 instead --
  #   both are fine, just make sure you know which convention whatever you're calling expects).
  #   If l2norm = TRUE: scalar, sqrt(sum(residuals^2)) -- this is what loss_l2_cGrOU_pred() below
  #   uses as the default out-of-sample CV loss.
  
  pred  <- cGrOU_pred(datas, gamma, Delta, R, vec.r)
  resid <- datas[, -1, drop = FALSE] - pred[, -1, drop = FALSE]
  
  if(l2norm)
    out = sqrt(sum(resid^2))
  else
    out = resid
  
  return(out)
}

GrOU_sigma <- function(residuals, one.node = TRUE, r = 0) {
  
  #   *residuals*   : [ n x nT ] matrix    matrix of residuals - first col == 0
  #   *one.node*    : logical              TRUE: the estimation is done considering the residuals of one node, i.e. res_i ^2 / nT
  #                                        FALSE : the estimation is done by tr(res t(res)) / (n*nT)
  #   *r*           : scalar               adjustment for degrees of freedom
  #
  # NOTE: if `residuals` is the direct output of GrOU_residuals() (i.e. still has its forced-zero
  # first column), that column still counts toward `nT` here, understating sigma2hat slightly.
  # Either pass `r = 1`, or drop that column before calling this (which is what
  # grou_sigma2_bic() below does).
  #
  # OUTPUT
  #   scalar sigma2hat.
  
  n = dim(residuals)[1]
  nT = dim(residuals)[2]
  
  # e = matrix(NA, nrow = n, ncol = nT)
  # e[,1] = 0
  # for(t in 2:nT)
  #   e[,t] = datas[,t] - pred[,t]
  
  e = residuals
  
  if(one.node)
    return(sum(e[1,]^2)/(nT - r))
  else
    return( tr(e %*% t(e)) / (nT - r) / n)


}

GrOU_sigma_mm = function(datas, Abar, theta, Delta){
  
  # Estimation of sigma2hat by the method of moments.
  
  #   *datas*       : [ n x nT ] matrix    observed time series
  #   *Abar*        : [ n x n ]  matrix    row normalized adjacency matrix
  #   *theta*       : [ 2 x 1 ]  vector    theta = c(theta_1, theta_2)
  #   *Delta*       : scalar               time step size = 1 / sampling freq
  #
  # OUTPUT
  #   [ n x n ] matrix sigma2hat (method-of-moments estimate; not necessarily symmetric/PSD).
  
  
  n = nrow(datas)
  nT = ncol(datas)
  
  # build phi
  Q = theta[2] * diag(1, n) + theta[1] * Abar   # FIXED: was thetahat[..], but the argument is named theta
  phi <- expm(- Delta * Q) %>% as.matrix()
  
  M2 = datas %*% t(datas) / (nT - 1)
  
  sigma2hat = (diag(1, n) - phi) %*% M2
  
  return(sigma2hat)
}


# ---- 6. OUT-OF-SAMPLE EVALUATION METRICS ---------------------------------

#    MAD, RMSE, BIC, parameter RMSE
#    MAD/RMSE are computed OUT-OF-SAMPLE (forecast accuracy on a held-out future
#    block); BIC is computed IN-SAMPLE (fit-vs-complexity on the training block --
#    that's what BIC means; recomputing it on held-out data wouldn't be a BIC
#    anymore, just a penalized RSS on new data). Parameter RMSE only makes sense in
#    simulations, where the true theta/gamma is known.


effective_dof <- function(fit, tol = 1e-8){

  #   *fit*   : list      output of cal_mef_admm() (needs a $z element)
  #   *tol*   : scalar    threshold below which a z-component counts as zero
  #
  # OUTPUT
  #   scalar: sum(abs(fit$z) > tol), the number of *active* (nonzero) constrained parameters.
  #
  #   Use this instead of the raw q = ncol(R) as the parameter count in BIC whenever lambda > 0:
  #   with a fixed q, BIC's penalty term wouldn't respond to lambda at all, largely defeating the
  #   point of using BIC to select lambda for a lasso-type fit. mef_gauss_newton()'s output has no
  #   `z` (it's the unconstrained/unpenalized solve, where q *is* the right count) -- use ncol(R)
  #   there instead.

  sum(abs(fit$z) > tol)
}


grou_oos_forecast_error <- function(Y_train, Y_test, pred_fn){

  #   *Y_train*  : [ d x nT_train ] matrix   training block; only its LAST column is used, as the
  #                                          seed the model conditions its first held-out forecast on
  #   *Y_test*   : [ d x k ]        matrix   held-out future block being forecast
  #   *pred_fn*  : function(datas) -> pred   one-step-ahead predictor with fitted parameters already
  #                                          baked in, e.g.
  #                                          function(datas) GrOU_pred(datas, thetahat, Delta, Abar)
  #                                          function(datas) cGrOU_pred(datas, gammahat, Delta, R, vec.r)
  #
  # OUTPUT
  #   list(mad = ..., rmse = ...): out-of-sample forecast MAD/RMSE, pooled across all d nodes and all
  #   k held-out time points. Each of the k forecasts is one-step-ahead from the true previous value
  #   (i.e. this evaluates the transition model's one-step accuracy over the test window, not a
  #   k-step-ahead compounding forecast).

  Y_context <- cbind(Y_train[, ncol(Y_train), drop = FALSE], Y_test)
  pred      <- pred_fn(Y_context)
  e         <- GrOU_residuals(Y_context, pred)[, -1, drop = FALSE]   # drop the forced-zero seed column

  list(mad = mean(abs(e)), rmse = sqrt(mean(e^2)))
}


grou_sigma2_bic <- function(Y_train, pred_fn, k_params, sigma_method = c("one.node", "trace")){

  #   *Y_train*      : [ d x nT_train ] matrix   training block the model was fit on
  #   *pred_fn*      : function(datas) -> pred   same one-step-ahead predictor as above, with the
  #                                              training fit's parameters baked in
  #   *k_params*     : scalar                     number of free parameters to charge in the BIC
  #                                              penalty (e.g. effective_dof(fit) for a lasso-type
  #                                              fit with lambda > 0, or ncol(R)/2 for an unpenalized
  #                                              constrained/unconstrained fit)
  #   *sigma_method* : "one.node" or "trace"       passed to GrOU_sigma() for sigma2hat
  #
  # OUTPUT
  #   list(sigma2hat = ..., N = ..., bic = ...). This is an IN-SAMPLE criterion (computed on the same
  #   Y_train the model was fit on, as BIC is meant to be -- unlike MAD/RMSE above, which are
  #   deliberately out-of-sample). BIC = N*log(sigma2hat) + k_params*log(N), dropping the additive
  #   Gaussian constants that don't depend on the model (fine for comparing fits on the same Y_train,
  #   e.g. across a lambda grid or across model families).

  sigma_method <- match.arg(sigma_method)
  d    <- nrow(Y_train)
  pred <- pred_fn(Y_train)
  e    <- GrOU_residuals(Y_train, pred)[, -1, drop = FALSE]   # drop the forced-zero seed column

  sigma2hat <- GrOU_sigma(e, one.node = (sigma_method == "one.node"))
  N <- if (sigma_method == "one.node") ncol(e) else d * ncol(e)

  bic <- N * log(sigma2hat) + k_params * log(N)
  list(sigma2hat = sigma2hat, N = N, bic = bic)
}


param_rmse <- function(param_hat, param_true){

  #   *param_hat*   : numeric vector   estimated parameters (thetahat or gammahat)
  #   *param_true*  : numeric vector   true parameters used to simulate the data -- simulation
  #                                    studies only, there's no ground truth to compare to otherwise
  #
  # OUTPUT
  #   scalar: sqrt(mean((param_hat - param_true)^2))

  stopifnot(length(param_hat) == length(param_true))
  sqrt(mean((param_hat - param_true)^2))
}


evaluate_grou_fit <- function(Y_train, Y_test, pred_fn, k_params,
                               sigma_method = c("one.node", "trace"),
                               param_hat = NULL, param_true = NULL){

  #   *Y_train*, *Y_test*, *pred_fn*, *k_params*, *sigma_method* : see grou_oos_forecast_error() /
  #     grou_sigma2_bic() above -- this just calls both and packages the result.
  #   *param_hat*    : NULL or numeric vector   estimated parameters; only used for param_rmse
  #   *param_true*   : NULL or numeric vector   true parameters (simulations only); only used for
  #                                             param_rmse
  #
  # OUTPUT
  #   one-row data.frame: mad, rmse (out-of-sample, on Y_test), bic, sigma2hat (in-sample, on
  #   Y_train), and param_rmse (NA unless both param_hat and param_true are supplied).

  sigma_method <- match.arg(sigma_method)

  oos  <- grou_oos_forecast_error(Y_train, Y_test, pred_fn)
  in_s <- grou_sigma2_bic(Y_train, pred_fn, k_params, sigma_method)

  p_rmse <- if(!is.null(param_hat) && !is.null(param_true))
    param_rmse(param_hat, param_true)
  else NA_real_

  data.frame(mad = oos$mad, rmse = oos$rmse, bic = in_s$bic,
             sigma2hat = in_s$sigma2hat, param_rmse = p_rmse)
}


