# functions related to computing the constrained adaptive lasso estimator
# for a Least Squares loss

# optimizazion problem:
# 1/2 ¦¦ Y - X kappa ¦¦_2^2 + lambda ¦weights * kappa¦_1
# where beta = R gamma

# packages
library(here)
library(pracma)
library(Matrix)
library(magrittr)
# optional: ADMM and CVXR are only needed by cv_cal_ls_admm() (solver = "WD") and constrained_lasso() below,
# not by the GrOU scripts. Attached if installed, skipped otherwise (e.g. on a cluster).
if (requireNamespace("ADMM", quietly = TRUE)) library(ADMM)
if (requireNamespace("CVXR", quietly = TRUE)) library(CVXR)

# here("CLASSO/FISTA","FISTA.R") %>% source()
# from https://github.com/chenx26/FISTA/blob/master/FISTA.R

# loss function ----------------------------------------------------------------
loss_function = function(y, X, beta, lambda=0, B){
  
  # y      : [ n x 1 ] response variable
  # X      : [ n x p ] covariates
  # beta   : [ p x 1 ] parameter vector
  # lambda : scalar    lasso penalty; if LS, set to zero
  # B      : [ m x p ] paramter constraints matrix ; if no constraints, set to diag(p)
  
  n = length(y)
  
  e = y - X %*% beta
  Bb = B %*% beta
  
  loss = 0.5 * t(e) %*% e + lambda * sum(abs(Bb))
  
  return(loss)
}



my.mse = function(psi, X, y){
  n = length(y)
  return(sum((y - X %*% psi)^2) / n)
}



# basis of the constrained space ------------------------------------------

# basis
diff_mat <- function(n) {
  D <- diag(n)[-1,] - diag(n)[-n,]
  return(Matrix(D, sparse = TRUE))
}

echstar = function(ech.mat, output = F){
  
  # INPUT
  # *ech.mat*           [ n x m ] matrix         matrix in the echelon form of rank n
  # *output*            logical                  whether to print the output when calling the function
  
  # OUTPUT
  # *ech.star*          [ n x m ] matrix         matrix such that the dominant columns are the first n columns
  # *dcol*              [ n x 1 ] vector         indexes of the dominant columns in the original matrix
  
  n = dim(ech.mat)[1]
  m = dim(ech.mat)[2]
  
  dcol = sapply(1:n, function(i) which(ech.mat[i,]==1)[1])
  if(output){
    cat("\n Dominant columns : \n")
    print(dcol)
  }
  
  
  ech.star = cbind(ech.mat[,dcol], ech.mat[,(1:m)[-dcol]])
  if(output){
    cat("\n Ordered Echelon form \n")
    print(ech.star)
  }
  
  return(list(ech.star = ech.star, dcol = dcol))
}


build_basis_nemo = function(n, graph_known = FALSE, Sg = NULL){
  
  # function that builds the basis for network+momentum structure
  # n = number of nodes
  # graph_known = logical
  # graph structure if graph_known == TRUE
  
  
  if(!graph_known){
    D_delta = diff_mat(n)
    E1 = bdiag(lapply(1:n, FUN = function(i) t(diag(n)[i, ])))
    E2 = bdiag(lapply(1:n, FUN = function(i) 1-t(diag(n)[i, ])))
    K = do.call(rbind, lapply(1:n, function(i) kronecker(diag(n), bdiag(t(diag(n)[i,])))))
    
    Phi = do.call(rbind, list(D_delta %*% E1, D_delta %*% E2 %*% K)) # dim(Phi) # N^2 - 2N
    
    
    tic("echelon decomposition")
    U_phi = rref(as.matrix(Phi)) %>% Matrix(sparse = TRUE)  # not good for large matrices
    toc()
    # 10 nodes : 0.010000 seconds
    # 30 nodes : 0.06 seconds
    # 100 nodes : 3.910000 seconds
    # 300 nodes : 203.040000 seconds
    
    U_star = echstar(U_phi, output = F)
    U_phi_ord = U_star$ech.star
    idx = c(U_star$dcol, (1:ncol(U_phi))[-U_star$dcol])
    
    r_phi = 2*n-2    # rank of phi
    dk = n^2 - r_phi # dimension of the kernel of phi
    
    A1 = U_phi_ord[,1:r_phi]
    A2 = U_phi_ord[,(r_phi+1):n^2]
    
    basis = Matrix(0, nrow = n^2, ncol = dk, sparse = T)
    basis[(r_phi+1):n^2,] = Diagonal(dk)
    tic("basis sapply+solve")
    basis[1:r_phi,] = sapply(1:dk, function(i)
      solve(A1, - A2[,i]) %>% as.numeric() )
    toc()
    # 10 nodes : 0.01 seconds
    # 30 nodes : 0.17 seconds
    # 100 nodes : 2.060000 seconds
    # 300 nodes : 41.450000 seconds
    
    basis = Matrix(basis, sparse = TRUE)[order(idx),]
  } else if(graph_known){
    
    Sbar = diag(rowSums(Sg)^(-1)) %*% Sg
    basis = cbind(c(diag(n)), c(Sbar))
     
  }
  
  return(basis)
  
}


build_basis_mom_effect <- function(n, graph_known = FALSE, Sg = NULL){
  
  if(!graph_known){
    
    r_phi = n-1                         # rank of phi
    dk = n^2 - r_phi                    # dimension of the kernel of phi
    
    idx_diag <- n * (1:n) - n + (1:n)
    idx      <- c(idx_diag, setdiff(1:n^2, idx_diag))
    
    A1 <- diff_mat(n)[,1:r_phi]
    A2 <- matrix(0, nrow = r_phi, ncol = dk)
    A2[r_phi,1] <- 1
    
    
    basis = Matrix(0, nrow = n^2, ncol = dk, sparse = T)
    basis[(r_phi+1):n^2,] = Diagonal(dk)
    tic("basis sapply+solve")
    basis[1:r_phi,] = sapply(1:dk, function(i)
      solve(A1, - A2[,i]) %>% as.numeric() )
    toc()
    # 10 nodes : 0.01 seconds
    # 30 nodes : 0.17 seconds
    # 100 nodes : 2.060000 seconds
    # 300 nodes : 41.450000 seconds
    
    basis = Matrix(basis, sparse = TRUE)[order(idx),]
  } else if(graph_known){
    
    Sbar = diag(rowSums(Sg)^(-1)) %*% Sg
    basis = c(diag(n))
    
  }
  
  return(basis)
}




# ADMM algorithm ----------------------------------------------------------

admm_genlasso_pos <- function(A, b, D, lambda=1, rho=1, 
                              abstol=1e-04, reltol=1e-04, maxiter=1000L) {
  n <- ncol(A)
  m <- nrow(D)
  p <- ncol(D)
  
  # Precompute for speed
  AtA <- crossprod(A)
  DtD <- crossprod(D)
  Atb <- crossprod(A, b)
  
  # Initialize
  x <- rep(0, n)
  z <- rep(0, m)
  u <- rep(0, m)
  
  # Cholesky for beta updates
  Q <- AtA + rho * DtD
  Qchol <- chol(Q)
  
  # initialize r_norm and s_norm
  r_norm <- s_norm <- numeric()
  converged <- FALSE
  
  for (k in 1:maxiter) {
    z_old <- z
    
    # x-update (beta)
    rhs <- Atb + rho * crossprod(D, z - u)
    x <- backsolve(Qchol, backsolve(Qchol, rhs, transpose=TRUE))
    
    
    # z-update: inducing D x >= 0
    Dx = D %*% x
    v <- Dx + u
    z <- pmax(v - lambda / rho, 0)  # positivity constrained (prox of lambda*||z||_1 + indicator(z >= 0) )
    
    # u-update (dual)
    u <- u + Dx - z
    
    # Residuals
    r_norm[k] <- sqrt(sum((Dx - z)^2))
    s_norm[k] <- rho * sqrt(sum((crossprod(D, z - z_old))^2))
    
    # Convergence check
    #if (r_norm[k] < abstol || r_norm[k] / max(1, sqrt(sum(z^2))) < reltol) break
    eps_pri  <- sqrt(m) * abstol + reltol * max(sqrt(sum((Dx)^2)), sqrt(sum(z^2)))
    eps_dual <- sqrt(p) * abstol + reltol * rho * sqrt(sum(crossprod(D, u)^2))
    
    if (r_norm[k] < eps_pri && s_norm[k] < eps_dual) { converged <- TRUE; break }
  }
  if (!converged)
    warning(sprintf("admm_genlasso_pos: maxiter = %d reached without convergence (lambda = %.4g)",
                    maxiter, lambda))
  
  return(list(x=x, z=z, u=u, niter=k, converged = converged, r_norm = r_norm, s_norm = s_norm))
}


admm_genlasso_w <- function(A, b, D, w = 1, lambda = 1, rho = 1,
                            sign_constraint = "none",
                            abstol = 1e-04, reltol = 1e-04, maxiter = 1000L,
                            AtA = NULL, Atb = NULL, Qchol = NULL) {

  # ADMM for the weighted generalised lasso
  #   minimise 1/2 ||b - A x||^2 + lambda * sum_i w_i |(D x)_i|     (optionally s.t. D x >= 0)
  # with the splitting z = D x: the weights enter only the z-update, as a per-coordinate
  # threshold lambda * w_i / rho. Same problem as admm.genlasso() / admm_genlasso_pos() with the
  # penalty matrix W %*% D, but the x-update matrix A'A + rho D'D does not depend on the weights,
  # so the ADMM stays well conditioned when the adaptive weights span many orders of magnitude
  # (with W %*% D, rho_adapt >= 1 and least-squares weights did not converge in 1000 iterations).
  #
  # INPUT
  #   *A* [ n x p ], *b* [ n x 1 ], *D* [ m x p ]
  #   *w*               [ m x 1 ] (or scalar) positive penalty weights
  #   *lambda*, *rho*   penalty and ADMM penalty parameter
  #   *sign_constraint* "none" (soft threshold) or "nonneg" (D x >= 0: one-sided threshold)
  #   *abstol*, *reltol*, *maxiter*  stopping rule of Boyd et al. (2011, sec. 3.3.1)
  #   *AtA*, *Atb*, *Qchol* optional precomputed crossprod(A), crossprod(A, b) and
  #                     chol(AtA + rho * crossprod(D)), to reuse over a grid of (lambda, w)
  #
  # OUTPUT
  #   x, z (= D x up to the tolerance, with exact zeros), u (scaled dual), niter, converged,
  #   r_norm, s_norm (primal / dual residual norm per iteration)

  if (!(sign_constraint %in% c("none", "nonneg")))
    stop("sign_constraint must be \"none\" or \"nonneg\"")
  m <- nrow(D)
  p <- ncol(D)
  if (is.null(AtA))   AtA <- crossprod(A)
  if (is.null(Atb))   Atb <- crossprod(A, b)
  if (is.null(Qchol)) Qchol <- chol(AtA + rho * crossprod(D))
  thr <- lambda * w / rho

  x <- rep(0, p)
  z <- rep(0, m)
  u <- rep(0, m)
  r_norm <- s_norm <- numeric()
  converged <- FALSE

  for (k in 1:maxiter) {
    z_old <- z

    # x-update
    x  <- backsolve(Qchol, backsolve(Qchol, Atb + rho * crossprod(D, z - u), transpose = TRUE))
    Dx <- as.numeric(D %*% x)

    # z-update: weighted soft threshold (one-sided if D x >= 0)
    v <- Dx + u
    z <- if (sign_constraint == "nonneg") pmax(v - thr, 0) else sign(v) * pmax(abs(v) - thr, 0)

    # u-update (scaled dual)
    u <- u + Dx - z

    # residuals and stopping rule
    r_norm[k] <- sqrt(sum((Dx - z)^2))
    s_norm[k] <- rho * sqrt(sum(crossprod(D, z - z_old)^2))
    eps_pri  <- sqrt(m) * abstol + reltol * max(sqrt(sum(Dx^2)), sqrt(sum(z^2)))
    eps_dual <- sqrt(p) * abstol + reltol * rho * sqrt(sum(crossprod(D, u)^2))
    if (r_norm[k] < eps_pri && s_norm[k] < eps_dual) { converged <- TRUE; break }
  }

  list(x = as.numeric(x), z = z, u = u, niter = k, converged = converged,
       r_norm = r_norm, s_norm = s_norm)
}


cv_cal_ls_admm <- function(A, b, D, lambda_grid,
                        rho_adapt_grid = 1, weights = NULL, weight_eps = 1e-6,
                        rho_admm = 1,
                        nfolds = 5,
                        splits = NULL,
                        sign_constraint = "none",
                        solver = "weighted",
                        abstol = 1e-04,
                        reltol = 1e-04,
                        maxiter = 1000,
                        loss_fn = NULL,
                        verbose = FALSE){
  
  # INPUT
  #   *A*               [ n x p ] covariates
  #   *b*               [ n x 1 ] response
  #   *D*               [ p x q ] basis of the constrained space (dense or sparse Matrix)
  #   *lambda_grid*     grid of penalties; on the log10 scale
  #   *rho_adapt_grid*  grid of exponents of the adaptive weights (0 = plain lasso)
  #   *weights*         [ p x 1 ] initial estimate of beta used for the adaptive weights.
  #                     If NULL, it is fitted by least squares on the training set of each fold
  #                     (beta_ls = D gamma_ls); if that fails, the fold falls back to no weighting
  #   *weight_eps*      floor added to |weights| before the negative power (avoids Inf)
  #   *rho_admm*        ADMM penalty of the augmented lagrangian: a number, or "auto" =
  #                     sum((A D)_train^2) / sum(D^2) on each training set (puts rho on the scale of
  #                     the least-squares term; only affects the speed of the ADMM)
  #   *nfolds*          number of folds for random K-fold CV (iid data); ignored if splits is given
  #   *splits*          list of folds, each list(train_idx, test_idx) with row indices of A and b
  #   *sign_constraint* "none" or "nonneg" (D gamma >= 0)
  #   *solver*          "weighted" (default): admm_genlasso_w(), splitting z = D gamma with the weights
  #                     in the threshold; well conditioned for any weights, exact zeros in beta_hat.
  #                     "WD": the penalty matrix W %*% D in ADMM::admm.genlasso() ("none") or
  #                     admm_genlasso_pos() ("nonneg"). Same estimator, but the ADMM converges
  #                     badly when the weights span many orders of magnitude (rho_adapt >= 1)
  #   *loss_fn*         function(beta_hat, A_test, b_test) -> scalar; default: MSE
  #
  # OUTPUT (lambdas on the natural scale, i.e. after 10^)
  #   lambda_grid, rho_adapt_grid
  #   param_grid      every (lambda, rho_adapt) pair
  #   errors          long data.frame: fold, lambda, rho_adapt, error
  #   summary         data.frame: lambda, rho_adapt, mean_error, se_error, n_valid
  #                   (one row per (lambda, rho_adapt), aggregated across folds)
  #   best_lambda, best_rho_adapt   jointly minimising mean_error
  #   splits          list of folds, each list(train_idx, test_idx)
  #   sign_constraint, solver  the input strings
  #   rho_admm        [ n_folds x 1 ] ADMM penalty used in each fold
  #   r_norm, s_norm  ADMM residual histories: r_norm[[k]][[a]][[j]] is fold k,
  #                   rho_adapt_grid[a], lambda_grid[j] (NULL if that fit failed)
  #
  # No refit on the full sample is done here.


  if (!is.character(sign_constraint) || length(sign_constraint) != 1 ||
      !(sign_constraint %in% c("none", "nonneg")))
    stop("sign_constraint must be \"none\" or \"nonneg\"")
  if (!(identical(solver, "weighted") || identical(solver, "WD")))
    stop("solver must be \"weighted\" or \"WD\"")
  if (!(identical(rho_admm, "auto") || (is.numeric(rho_admm) && length(rho_admm) == 1 && rho_admm > 0)))
    stop("rho_admm must be a positive number or \"auto\"")
  
  
  A <- as.matrix(A); D <- as.matrix(D); b <- as.numeric(b)
  if (nrow(A) != length(b))   stop("nrow(A) must equal length(b)")
  if (ncol(A) != nrow(D))     stop("ncol(A) must equal nrow(D)")
  if (!is.null(weights) && length(weights) != nrow(D))
    stop("weights must have length nrow(D) (one per entry of beta)")
  
  n = length(b)
  
  
  lambda_grid <- sort(unique(10^lambda_grid))
  rho_adapt_grid <- sort(unique(rho_adapt_grid))
  
  if (is.null(loss_fn))
    loss_fn <- my.mse
  
  Atilde = A %*% D
  
  # ---- folds: given as splits, or random K-fold (iid data)
  if (!is.null(splits)) {
    valid_split <- function(s) is.list(s) && all(c("train_idx", "test_idx") %in% names(s)) &&
      length(s$train_idx) > 0 && length(s$test_idx) > 0 &&
      all(c(s$train_idx, s$test_idx) %in% seq_len(n))
    if (!is.list(splits) || length(splits) == 0 || !all(vapply(splits, valid_split, logical(1))))
      stop("splits must be a non-empty list of list(train_idx, test_idx), with non-empty index vectors in 1:length(b)")
  } else {
    foldid = sample(rep(seq(nfolds), length = n))
    splits <- lapply(sort(unique(foldid)), function(f) list(train_idx = which(foldid != f),
                                                            test_idx  = which(foldid == f)))
    if (length(splits) != nfolds)
      message(sprintf("nfolds = %d is larger than the number of observations n = %d: using %d folds (one observation each).",
                      nfolds, n, length(splits)))
  }
  n_folds <- length(splits)
  
  
  # ---- Phase 1: per fold, the initial estimate |beta| for the adaptive weights
  #      (does not depend on lambda or rho_adapt, so computed once per fold)
  fold_weights <- vector("list", n_folds)
  for (k in seq_len(n_folds)) {
    tr <- splits[[k]]$train_idx
    if (!is.null(weights)) {
      fold_weights[k] <- list(abs(as.numeric(weights)))
    } else {
      fold_weights[k] <- list(tryCatch({
        X_tr <- Atilde[tr, , drop = FALSE]
        gamma_ls <- solve(crossprod(X_tr), crossprod(X_tr, b[tr]))
        abs(as.numeric(D %*% gamma_ls))
      },
      error = function(e) {
        warning(sprintf("fold %d: least-squares fit for the adaptive weights failed (%s); no adaptive weighting in this fold (all rho_adapt identical)",
                        k, conditionMessage(e)))
        NULL
      }))
    }
  }
  
  # ADMM penalty per fold ("auto": scale of the least-squares term of the training set)
  fold_rho <- vapply(seq_len(n_folds), function(k)
    if (identical(rho_admm, "auto")) sum(Atilde[splits[[k]]$train_idx, ]^2) / sum(D^2)
    else as.numeric(rho_admm), numeric(1))
  
  # "weighted" solver: A'A, A'b and the Cholesky factor do not depend on (lambda, rho_adapt),
  # computed once per fold and reused over the whole grid
  fold_fact <- vector("list", n_folds)
  if (solver == "weighted") {
    DtD <- crossprod(D)
    for (k in seq_len(n_folds)) {
      tr  <- splits[[k]]$train_idx
      AtA <- crossprod(Atilde[tr, , drop = FALSE])
      fold_fact[[k]] <- list(AtA = AtA, Atb = crossprod(Atilde[tr, , drop = FALSE], b[tr]),
                             Qchol = chol(AtA + fold_rho[k] * DtD))
    }
  }
  
  
  # ---- one fit -> beta_hat = D gamma (with exact zeros, except solver "WD" + "none"),
  #      plus the primal / dual residual histories
  fit_beta <- function(X, y, lam, w, k){
    if (solver == "weighted") {
      ff <- fold_fact[[k]]
      f <- admm_genlasso_w(X, y, D = D, w = w, lambda = lam, rho = fold_rho[k],
                           sign_constraint = sign_constraint,
                           abstol = abstol, reltol = reltol, maxiter = maxiter,
                           AtA = ff$AtA, Atb = ff$Atb, Qchol = ff$Qchol)
      return(list(beta = f$z, r_norm = f$r_norm, s_norm = f$s_norm))
    }
    Dw <- w * D                      
    if (sign_constraint == "nonneg") {
      f <- admm_genlasso_pos(X, y, D = Dw, lambda = lam, rho = fold_rho[k],
                             abstol = abstol, reltol = reltol, maxiter = maxiter)
      list(beta = as.numeric(f$z) / w, r_norm = f$r_norm, s_norm = f$s_norm)
    } else {
      f <- admm.genlasso(X, y, D = Dw, lambda = lam, rho = fold_rho[k],
                         abstol = abstol, reltol = reltol, maxiter = maxiter)
      list(beta = as.numeric(D %*% f$x),
           r_norm = f$history$r_norm, s_norm = f$history$s_norm)
    }
  }
  
  # ---- (fold x rho_adapt x lambda) grid
  jobs <- expand.grid(fold_idx = seq_len(n_folds),
                      rho_adapt = rho_adapt_grid,
                      lambda = lambda_grid,
                      KEEP.OUT.ATTRS = FALSE)
  job_errors <- rep(NA_real_, nrow(jobs))
  
  # residual histories: r_norm[[fold]][[rho_adapt]][[lambda]]
  r_norm <- s_norm <- lapply(seq_len(n_folds), function(k)
    lapply(seq_along(rho_adapt_grid), function(a) vector("list", length(lambda_grid))))
  
  for (i in seq_len(nrow(jobs))) {
    k   <- jobs$fold_idx[i]
    sp  <- splits[[k]]
    ra  <- jobs$rho_adapt[i]
    lam <- jobs$lambda[i]
    a   <- match(ra, rho_adapt_grid)
    j   <- match(lam, lambda_grid)
    
    w <- if (is.null(fold_weights[[k]])) rep(1, nrow(D))
      else (fold_weights[[k]] + weight_eps)^(-ra)
    
    fit <- tryCatch(
      fit_beta(Atilde[sp$train_idx, , drop = FALSE], b[sp$train_idx], lam, w, k),
      error = function(e) {
        warning(sprintf("fold %d, lambda %.4g, rho_adapt %.4g: fit failed (%s)",
                        k, lam, ra, conditionMessage(e)))
        NULL
      })
    if (!is.null(fit)) {
      job_errors[i] <- loss_fn(fit$beta, A[sp$test_idx, , drop = FALSE], b[sp$test_idx])
      if (!is.null(fit$r_norm)) r_norm[[k]][[a]][[j]] <- fit$r_norm
      if (!is.null(fit$s_norm)) s_norm[[k]][[a]][[j]] <- fit$s_norm
    }
  }
  
  errors <- data.frame(fold = jobs$fold_idx, lambda = jobs$lambda,
                       rho_adapt = jobs$rho_adapt, error = job_errors)
  
  # ---- aggregate across folds, one row per (lambda, rho_adapt)
  summary_df <- do.call(rbind, lapply(split(errors, list(errors$lambda, errors$rho_adapt), drop = TRUE),
                                      function(sub) data.frame(lambda     = sub$lambda[1],
                                                               rho_adapt  = sub$rho_adapt[1],
                                                               mean_error = mean(sub$error, na.rm = TRUE),
                                                               se_error   = sd(sub$error, na.rm = TRUE) / sqrt(sum(!is.na(sub$error))),
                                                               n_valid    = sum(!is.na(sub$error)))))
  if (all(is.na(errors$error))) stop("all fits failed")
  
  rownames(summary_df) <- NULL
  summary_df <- summary_df[order(summary_df$lambda, summary_df$rho_adapt), ]
  
  best_idx       <- which.min(summary_df$mean_error)
  best_lambda    <- summary_df$lambda[best_idx]
  best_rho_adapt <- summary_df$rho_adapt[best_idx]
  
  if (verbose)
    cat(sprintf("best: lambda = %.4g, rho_adapt = %.4g (mean CV error = %.4g)\n",
                best_lambda, best_rho_adapt, summary_df$mean_error[best_idx]))
  
  list(
    lambda_grid     = lambda_grid,
    rho_adapt_grid  = rho_adapt_grid,
    param_grid      = expand.grid(lambda = lambda_grid, rho_adapt = rho_adapt_grid, KEEP.OUT.ATTRS = FALSE),
    errors          = errors,
    summary         = summary_df,
    best_lambda     = best_lambda,
    best_rho_adapt  = best_rho_adapt,
    splits          = splits,
    sign_constraint = sign_constraint,
    solver          = solver,
    rho_admm        = fold_rho,
    r_norm          = r_norm,
    s_norm          = s_norm
  )
}


# FISTA algorithm ---------------------------------------------------------
## objective function and gradient
f = function(x, A, b){
  mse(x, A, b)/length(b)
}

f_grad = function(x, A, b){
  mse_grad(x, A, b)/length(b)
}

g = function(x){
  0.001*sum(abs(x))
}

g_prox = function(x, threshold=0.0001){
  prox_L1(x, threshold = threshold)
}

## fit
fista.genlasso.fit <- function(X, y, R, lambda, thresh_L1, ABSTOL, maxiter){
  
  # INPUTS :
  # X       covariate matrix
  # y       response vector
  # R       constraints matrix

  Xtilde = X %*% R
  q = ncol(R)
    
  fit = FISTA(runif(q),
              f = f, g = g, f_grad = f_grad, g_prox = g_prox,
              ABSTOL = ABSTOL, maxiter = maxiter,
              A = Xtilde, b = y)
  return(fit)
}


# CVXR --------------------------------------------------------------------
constrained_lasso <- function(X, y, lambda, A, b) {
  p <- ncol(X)
  beta <- Variable(p)
  
  objective <- Minimize(0.5 * sum_squares(y - X %*% beta) + lambda * p_norm(beta, 1))
  constraints <- list(A %*% beta == b)
  
  problem <- Problem(objective, constraints)
  result <- solve(problem, quiet = TRUE)
  
  return(result$getValue(beta))
}


cv_constrained_lasso <- function(X, y, lambda_grid, K = 5, A, b) {
  n <- nrow(X)
  folds <- sample(rep(1:K, length.out = n))
  
  cv_errors <- numeric(length(lambda_grid))
  
  for (l in seq_along(lambda_grid)) {
    lambda <- lambda_grid[l]
    fold_errors <- numeric(K)
    
    for (k in 1:K) {
      test_idx <- which(folds == k)
      train_idx <- setdiff(1:n, test_idx)
      
      X_train <- X[train_idx, , drop = FALSE]
      y_train <- y[train_idx]
      X_test  <- X[test_idx, , drop = FALSE]
      y_test  <- y[test_idx]
      
      beta_hat <- constrained_lasso(X_train, y_train, lambda, A, b)
      
      preds <- X_test %*% beta_hat
      fold_errors[k] <- mean((y_test - preds)^2)
    }
    
    cv_errors[l] <- mean(fold_errors)
  }
  
  best_lambda <- lambda_grid[which.min(cv_errors)]
  
  return(list(best_lambda = best_lambda, cv_errors = cv_errors))
}


# plots -------------------------------------------------------------------

nzeros_thr = function(fitted_vec, thresh_grid){
  
  # for every value of thresh_grid, it returns the number of zeroes
  
  return( sapply(1:length(thresh_grid), function(t)
    (fitted_vec <= thresh_grid[t]) %>% sum())
  )
}

fpfn_ratios <- function(X, true_vec, thresh_grid){
  
  # INPUTS :
  # X           [ n x m ] matrix; n = number of entries, m = number fo replicates
  # true_vec    [ n x 1 ] vector ; true vector
  # thresh_grid [ q x 1 ] vector ; thresholds values to be considered zero

  m = ncol(X)
  
  true_zero = (true_vec == 0)
  
  fp = matrix(NA, nrow=length(thresh_grid), ncol = m)
  fn = matrix(NA, nrow=length(thresh_grid), ncol = m)
  for(t in 1:length(thresh_grid)){
    Xthresh = ifelse(X <= thresh_grid[t], 0, X)
    fp[t,] = sapply(1:M, function(i) (Xthresh[true_zero,i] != 0) %>% mean )
    fn[t,] = sapply(1:M, function(i) (Xthresh[!true_zero,i] == 0) %>% mean )
  }
  return(list(fp = fp, fn = fn))
  
}
  
