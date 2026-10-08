# functions related to computing the constrained adaptive lasso estimator

# packages
library(here)
library(pracma)
library(Matrix)
library(magrittr)
# optional: ADMM and CVXR are only needed by admm.genlasso.cv() and constrained_lasso() below,
# not by the GrOU scripts. Attached if installed, skipped otherwise (e.g. on a cluster).
if (requireNamespace("ADMM", quietly = TRUE)) library(ADMM)
if (requireNamespace("CVXR", quietly = TRUE)) library(CVXR)

# here("CLASSO/FISTA","FISTA.R") %>% source()
# from https://github.com/chenx26/FISTA/blob/master/FISTA.R

# loss function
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


my.mse = function(psi, X, y){
  n = length(y)
  return(sum((y - X %*% psi)^2) / n)
}


# ADMM
admm_genlasso_pos <- function(A, b, D, lambda=1, rho=1, alpha=1.0, 
                              abstol=1e-04, reltol=0.01, maxiter=1000L) {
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
  
  for (k in 1:maxiter) {
    x_old <- x
    z_old <- z
    
    # x-update (beta)
    rhs <- Atb + rho * crossprod(D, z - u)
    #x <- backsolve(Qchol, forwardsolve(Qchol, rhs, upper.tri=TRUE))
    x <- backsolve(Qchol, backsolve(Qchol, rhs, transpose=TRUE))
    
    
    # z-update: MODIFIED for D x >= 0 constraint
    v <- D %*% x + u
    z <- pmax(v - lambda / rho, 0)  # <--- YOUR POSITIVITY CONSTRAINT
    
    # u-update (dual)
    u <- u + D %*% x - z
    
    # Residuals
    r_norm[k] <- sqrt(sum(((D %*% x) - z)^2))
    #s_norm[k] <- rho * sqrt(sum((D %*% x - (D %*% x_old))^2))
    s_norm[k] <- rho * sqrt(sum((crossprod(D, z - z_old))^2))
    
    # Convergence check (simplified)
    #if (r_norm[k] < abstol || r_norm[k] / max(1, sqrt(sum(z^2))) < reltol) break
    eps_pri  <- sqrt(p) * abstol + reltol * max(sqrt(sum((D %*% x)^2)), sqrt(sum(z^2)))
    eps_dual <- sqrt(m) * abstol + reltol * rho * sqrt(sum(crossprod(D, u)^2))
    if (r_norm[k] < eps_pri && s_norm[k] < eps_dual) break
  }
  
  return(list(x=x, z=z, u=u, niter=k, r_norm = r_norm, s_norm = s_norm))
}


admm.genlasso.cv <- function(A, b, D, lambda_grid, rho = 1,
                             nfolds = 5, # number of folds,
                             foldid = NULL,
                             alpha = 1,
                             abstol = 1e-04,
                             reltol = 0.01,
                             maxiter = 1000){
  # lambda_grid # in log scale

  n = length(b)
  p = ncol(A)
  q = ncol(D)
  n.lam = length(lambda_grid)
  
  Atilde = A %*% D
  
  # initialize the outputs
  loss = matrix(NA, nrow = n.lam, ncol = nfolds)
  r_norm = s_norm = vector(mode = "list", length = nfolds) # [[k]][[j]]
  
  # create the folds
  if(is.null(foldid))
    foldid = sample(rep(seq(nfolds), length = n))
  
  # for each fold number
  for(k in 1:nfolds){
    
    ## select the training and validation set
    training_set = which(foldid != k)
    validation_set = which(foldid == k)
    
    
    ## for each value of the lambda.rho grid
    for (j in 1:n.lam) {
      
      ## select the lambda
      lam.j = lambda_grid[j]
      
      ## fit the admm.genlasso using the training set
      fit = admm.genlasso(Atilde[training_set,], b[training_set],
                          D = D,
                          lambda = 10^lam.j,
                          rho = rho,
                          alpha = alpha,
                          abstol = abstol,
                          reltol = reltol,
                          maxiter = maxiter)
      
      ## save coefficients
      gamma_coef = fit$x
      beta_coef = D %*% gamma_coef
      
      ## save residuals
      r_norm[[k]][[j]] = fit$history$r_norm
      s_norm[[k]][[j]] = fit$history$s_norm
      
      ## evaluate the loss function using the validation set
      # loss[j,k] = loss_function(b[validation_set],
      #                           Atilde[validation_set,],
      #                           gamma_coef,
      #                           lambda = 10^lam.j,
      #                           B = D)
      ## evaluate the MSE using the validation set
      loss[j,k] = my.mse(gamma_coef,
                           Atilde[validation_set,],
                           b[validation_set]
                      )
      }
  }
  
  best.index = which.min(rowMeans(loss))
  best.lam = 10^lambda_grid[best.index]
  
  return(list(
    gamma_coef = gamma_coef,
    beta_coef = beta_coef,
    loss = loss,
    best.lam.index = best.index,
    best.lam = best.lam,
    r_norm = r_norm,
    s_norm = s_norm
  ))
}

# FISTA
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


# CVXR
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
  
