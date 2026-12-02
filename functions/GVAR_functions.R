library(Matrix)       # for sparse matrices
# optional: fastmatrix and float are only needed by the VAR fitting functions, not by the GrOU
# scripts. Attached if installed, skipped otherwise (e.g. on a cluster).
if (requireNamespace("fastmatrix", quietly = TRUE)) library(fastmatrix)   # for kronecker prod
library(psych)
library(matrixcalc)
library(abind)
if (requireNamespace("float", quietly = TRUE)) library(float)             # to reduce matrix memory
library(tibble)
library(reshape2)
library(dplyr)
library(ggplot2)



# model -------------------------------------------------------------------
# The objective is to have a set of functions useful for simulating, fitting and evaluating the fit of the GVAR model:

# Y_t = - sum_{p=1}^P sum_{l=0}^L psi_l,p L_G^l Y_{t-p} + eps_t


# basic functions ---------------------------------------------------------

all_equal_tol <- function(vec, tol = 1e-8) {
  # https://chatgpt.com/share/67fe486c-fe84-8000-8b2a-eee60a0cc0a8
  if (length(vec) <= 1) return(TRUE)
  all(abs(vec - vec[1]) <= tol)
}



# generate W --------------------------------------------------------------

rW <- function(n, directed = FALSE, adj = TRUE, sparsity = 0,
               seed = 1){
  # sparsity should be a number between 0 and n^2 that indicates the number of zeros in the matrix
  
  set.seed(seed)
  vec_edges = runif(n^2)
  
  W = matrix(vec_edges, nrow = n, ncol=n)
  diag(W) <- 0
  
  if(directed == FALSE)
    W[lower.tri(W)] = t(W)[lower.tri(W)]
  
  if(sparsity > 0){
    #s_max = max(sort(W[which(W!= 0)])[1:sparsity])
    s_max = max(sort(W)[1:sparsity])
    if(adj == TRUE){
      W = ifelse(W > s_max, 1, 0)
    } else
      W = ifelse(W > s_max, W, 0)
  }
  
  
  
  return(W)
}

# GVAR simulate -----------------------------------------------------------

GVAR_sim = function(nT, psi, lap, sigmaeps, slag, tlag, seed){
  
  #   *psi0*        : [ (slag*tlag) x 1 ]  vector    initial values
  #   *lap*         : [ n x n ]            matrix    laplacian matrix of the graph
  #   *slag*        : scalar                         maximum spatial lag (L)
  #   *tlag*        : scalar                         maximum time lag (P)
  
  n = nrow(lap)

  # check if psi is of the right dimension
  if(length(psi) != ((slag+1)*tlag))
    return("psi (initial values) is not of the right length.")
  
  psi = matrix(psi, nrow = (slag+1), ncol = tlag)
  
  # generate error term
  set.seed(seed)
  eps = rnorm(n*nT, sd = sigmaeps) %>% matrix(nrow = n, ncol = nT)
  
  # for loop
  datas = matrix(NA, nrow = n, ncol = nT)
  datas[,(1:tlag)] = eps[,(1:tlag)]
  lap.powers = mapply(function(l) matrixcalc::matrix.power(lap,l), c(0:slag)) %>% 
    array(dim = c(n,n,(slag+1)))
  
  coef.array = sapply(1:tlag, 
                      function(p) sapply(0:slag, 
                                         function(l) lap.powers[,,(l+1)] * psi[(l+1),p]) %>% rowSums()) %>%
    array(dim=c(n,n, tlag))
  
  for(t in (tlag+1):nT)
    datas[,t] = ( (sapply(1:tlag, function(p) coef.array[,,p] %*% datas[,(t-p)]) ) %>% rowSums() ) + eps[,t]
  
  return(datas)
  
  
}


# loss --------------------------------------------------------------------

least.sq = function(psi, X, y){
  sum((y - X %*% psi)^2)
}

least.sq_grad = function(x, A, b){
  2*(t(X) %*% y - t(X) %*% X %*% psi)
}


# proximal of L1 norm
prox_L1 = function(y, threshold) {
  return(sapply(y, function(x)
    sign(x) * max(abs(x) - threshold, 0)))
}


# GVAR fitting -- known graph structure ----------------------------------------------------------

gVAR_sampleR <- function(datas, tlag){

  #   *datas*       : [ n x nT ]           matrix    observed time series, *n* nodes and *nT* time points
  #   *tlag*           : scalar                         maximum time lag (P)
  
  #   OUTPUT
  #   *sampleR*     : [ n x n x (tlag+1) ] array     sample autocorrelation matrices; the matrix [,,i] is the sample autocorrelation at lag tlag-1
  
  nT = ncol(datas)
  n = nrow(datas)
  datas = as.matrix(datas)
  
  sampleR <- sapply(1:tlag, function(p) {
      x = datas[,-(1:p)] %>% matrix(nrow = n)
      y = datas[,-((nT-p+1):nT)] %>% matrix(nrow = n)
      (x %*% t(y) ) / (nT-p)},
    simplify = "array")
  sampleR <- array(sampleR, dim=c(n,n,tlag))
  sampleR = abind(cov(t(datas)), sampleR, along = 3)  # add covariance at lag 0
  
  dimnames(sampleR)[[3]] = paste0("R",0:tlag)
  
  return(sampleR)
}

gVAR_MSE = function(psi, sampleR, lap){
  #browser()

  #   *psi0*           : [ (slag*tlag) x 1 ]  vector    initial values
  #   *sampleR*        : [ n x n x (tlag+1)]  array     sample autocovariances
  #   *lap*            : [ n x n ]            matrix    laplacian matrix of the graph
  #   *slag*           : scalar                         maximum spatial lag (L)
  #   *tlag*           : scalar                         maximum time lag (P)
  
  lap = as.matrix(lap)
  n = dim(sampleR)[1]
  tlag = dim(sampleR)[3] - 1
  slag = (length(psi) / tlag) - 1
  
  psi = matrix(psi, ncol = tlag)
  
  # compute coefficients matrices
  psi_bold <- array(0, dim = c(n, n, tlag))
  for(p in 1:tlag)
    psi_bold[,,p] = sapply(0:slag,
                           function(l) psi[(l+1),p]*(matrixcalc::matrix.power(lap, l)), simplify = "array") %>%   # [ n x n x (slag+1) ] of matrices psi_(l,p)*Lg^l
                    rowSums(dims = 2)                                                                             # sum the matrices along l
  
  # compute argument of the trace
  mat = sampleR[,,1] +
    ( sapply( 1:tlag,
            function(p) psi_bold[,,p] %*% sampleR[,,(p+1)], simplify = "array" ) %>% apply(c(1,2), sum) ) +
    ( sapply( 1:tlag,
            function(p) sampleR[,,(p+1)] %*% t(psi_bold[,,p]), simplify = "array" ) %>% apply(c(1,2), sum) ) +
    ( apply(  expand.grid(1:tlag, 1:tlag), 1,
                     function(p) psi_bold[,,p[1]] %*% sampleR[,,abs(p[2] - p[1])+1] %*% t(psi_bold[,,p[2]]), simplify = FALSE ) %>%
               simplify2array() %>% apply(c(1,2), sum) )                                                                                                      
  
  return(tr(mat))
  
}


gVAR_MSE2 = function(psi, datas, lap, slag, tlag){
  
  #   *psi0*           : [ (slag*tlag) x 1 ]  vector    initial values
  #   *datas*       : [ n x nT ]           matrix    observed time series, *n* nodes and *nT* time points
  #   *lap*            : [ n x n ]            matrix    laplacian matrix of the graph
  #   *slag*           : scalar                         maximum spatial lag (L)
  #   *tlag*           : scalar                         maximum time lag (P)
  
  datas = as.matrix(datas)
  lap = as.matrix(lap)
  n = dim(lap)[1]

  pred = GVAR_pred(datas, psi, lap, slag=slag, tlag=tlag)
  res = datas - pred
  
  return(mean(res^2))
  
}

gVAR_MSE_l1_p2 = function(psi, R0, R1, R2, lap){
  #--- equivalent to gVAR_MSE with L = 1 and P = 2
  
  n = nrow(lap)
  
  # compute coefficients matrices
  m1 = psi[1] * diag(1,n) + psi[2] * lap
  m2 = psi[3] * diag(1,n) + psi[4] * lap
  
  # compute argument of the trace
  mat = R0 +
    m1 %*% R1 + m2 %*% R2 +
    R1 %*% t(m1) + R2 %*% t(m2) +
    m1 %*% R0 %*% t(m1) +
    m1 %*% R1 %*% t(m2) +
    m2 %*% R1 %*% t(m1) +
    m2 %*% R0 %*% t(m2)
  mat = as.matrix(mat)
  
  return(tr(mat))
}


gVAR_fit = function(datas, psi0, lap, slag, tlag, type = "eq20"){

  #   *datas*       : [ n x nT ]           matrix    observed time series, *n* nodes and *nT* time points
  #   *psi0*        : [ (slag*tlag) x 1 ]  vector    initial values
  #   *lap*         : [ n x n ]            matrix    laplacian matrix of the graph
  #   *slag*        : scalar                         maximum spatial lag (L)
  #   *tlag*        : scalar                         maximum time lag (P)
  
  n = nrow(datas)
  nT = ncol(datas)
  lap = as.matrix(lap)
  
  # check if psi is of the right dimension
  if(length(psi0) != ((slag+1)*tlag))
    return("psi (initial values) is not of the right length.")
  
  # compute sample correlations
  # R0 = cov(t(datas))
  # R1 = ( datas[,-1] %*% t(datas[,-nT]) ) / (nT-1)
  # R2 = ( datas[,-(1:2)] %*% t(datas[,-((nT-1):nT)]) ) / (nT-2)
  
  if(type == "eq20"){
    sampleRs = gVAR_sampleR(datas, tlag)
    
    # optimize MSE
    psi.hat = optim(psi0, gVAR_MSE, sampleR = sampleRs, lap = lap)$par
  }
  if(type == "squared")
     psi.hat = optim(psi0, gVAR_MSE2, datas = db0, lap = lap, slag = slag, tlag = tlag)$par
  
  
  
  return(psi.hat)
  
  
}





VAR_Sigma_fit <- function(res, tlag){
  
  #   *res*       : [ n x nT ]           matrix    estimated residuals, *n* nodes and *nT* time points
  #   *tlag*        : scalar                         maximum time lag (P)
  
  n = nrow(res)
  nT = ncol(res)
  
  return( (res %*% t(res)) / (nT - tlag) )
}



# Constrained VAR fitting (including unknown graph strcuture) ---------------------------------------------------------------

GVAR_Xmat = function(x, R, p = 1) {
  
  # INPUT
  # *x*                 [ k x T ]                T-by-k matrix of k-dimensional time series
  # *R*                 [ p*k^2 x M ]            matrix of known restrictions
  # *p*                 scalar                   order of VAR model. Default is 1.

  k = nrow(x)
  nT = ncol(x)
  Z = x[,p:nT]
  
  X = fastmatrix::kronecker.prod(t(Z), diag(k)) %*% R
  
  return(X)
}

VAR_MTS = function (x, p = 1, output = T, include.mean = T, fixed = NULL) 
{
  if (!is.matrix(x)) 
    x = as.matrix(x)
  Tn = dim(x)[1]
  k = dim(x)[2]
  if (p < 1) 
    p = 1
  idm = k * p
  ne = Tn - p
  ist = p + 1
  y = x[ist:Tn, ]
  if (include.mean) {
    idm = idm + 1
    xmtx = cbind(rep(1, ne), x[p:(Tn - 1), ])
  }
  else {
    xmtx = x[p:(Tn - 1), ]
  }
  if (p > 1) {
    for (i in 2:p) {
      xmtx = cbind(xmtx, x[(ist - i):(Tn - i), ])
    }
  }
  ndim = ncol(xmtx)
  if (length(fixed) == 0) {
    paridx = matrix(1, ndim, k)
  }
  else {
    paridx = fixed
  }
  res = NULL
  beta = matrix(0, ndim, k)
  sdbeta = matrix(0, ndim, k)
  npar = 0
  for (i in 1:k) {
    idx = c(1:ndim)[paridx[, i] == 1]
    resi = y[, i]
    if (length(idx) > 0) {
      xm = as.matrix(xmtx[, idx])
      npar = npar + dim(xm)[2]
      xpx = t(xm) %*% xm
      xpxinv = solve(xpx)
      xpy = t(xm) %*% as.matrix(y[, i], ne, 1)
      betai = xpxinv %*% xpy
      beta[idx, i] = betai
      resi = y[, i] - xm %*% betai
      nee = dim(xm)[2]
      sse = sum(resi * resi)/(Tn - p - nee)
      dd = diag(xpxinv)
      sdbeta[idx, i] = sqrt(dd * sse)
    }
    res = cbind(res, resi)
  }
  sse = t(res) %*% res/(Tn - p)
  aic = 0
  bic = 0
  hq = 0
  Phi = NULL
  Ph0 = NULL
  jst = 0
  if (include.mean) {
    Ph0 = beta[1, ]
    se = sdbeta[1, ]
    if (output) {
      cat("Constant term:", "\n")
      cat("Estimates: ", Ph0, "\n")
      cat("Std.Error: ", se, "\n")
    }
    jst = 1
  }
  if (include.mean) {
    for (i in 1:k) {
      if (abs(Ph0[i]) > 1e-08) 
        npar = npar - 1
    }
  }
  if (output) 
    cat("AR coefficient matrix", "\n")
  for (i in 1:p) {
    phi = t(beta[(jst + 1):(jst + k), ])
    se = t(sdbeta[(jst + 1):(jst + k), ])
    if (output) {
      cat("AR(", i, ")-matrix", "\n")
      print(phi, digits = 3)
      cat("standard error", "\n")
      print(se, digits = 3)
    }
    jst = jst + k
    Phi = cbind(Phi, phi)
  }
  if (output) {
    cat(" ", "\n")
    cat("Residuals cov-mtx:", "\n")
    print(sse)
    cat(" ", "\n")
  }
  dd = det(sse)
  d1 = log(dd)
  aic = d1 + (2 * npar)/Tn
  bic = d1 + log(Tn) * npar/Tn
  hq = d1 + 2 * log(log(Tn)) * npar/Tn
  if (output) {
    cat("det(SSE) = ", dd, "\n")
    cat("AIC = ", aic, "\n")
    cat("BIC = ", bic, "\n")
    cat("HQ  = ", hq, "\n")
  }
  VAR <- list(data = x, cnst = include.mean, order = p, coef = beta, 
              aic = aic, bic = bic, hq = hq, residuals = res, secoef = sdbeta, 
              Sigma = sse, Phi = Phi, Ph0 = Ph0, fixed = fixed)
}








VAR_linfit = function(x, R, p = 1, Sigma_u_inv,
                      idx = NULL,
                      output = T){
  # browser()
  # adapted from MTS::VAR
  
  # INPUT
  # *x*                 [ T x k ]                T-by-k matrix of k-dimensional time series
  # *R*                 [ p*k^2 x M ]            matrix of known restrictions
  # *p*                 scalar                   Order of VAR model. Default is 1.
  # *Sigma_u_inv*       [ k x k ]               covariance matrix of the innovation term
  # *idx*               [ k x 1 ]                order of the R columns
  # *output*            logical                  A logical switch to control output. Default is with output.
  
  
  if (!is.matrix(x)) 
    x = as.matrix(x)
  if (!is.matrix(R)) 
    R = as.matrix(R)
  
  Tn = dim(x)[1]                                 # number of time points
  k = dim(x)[2]                                  # number of ts (number of nodes)
  if (p < 1) 
    p = 1
  if(is.null(idx))
    idx = 1:(k^2*p)
  
  idm = k * p                                    # parameters to estimate per equation
  ne = Tn - p                                    # number of time points for estimation
  ist = p + 1                                    # first time point for estimation
  y = x[ist:Tn, ]                                # values for estimation
  
  xmtx = x[p:(Tn - 1), ]                         # covariates related to first lag
  
  if (p > 1) {
    for (i in 2:p) {
      xmtx = cbind(xmtx, x[(ist - i):(Tn - i), ])
    }
  }                                              # [ ne x (k*p) ] matrix of covariates = Z'
  # ndim = ncol(xmtx)                            # = idm = k * p
  
  #paridx = matrix(1, ndim, k)
  
  #  res = NULL
  #  beta = matrix(0, ndim, k)
  #  sdbeta = matrix(0, ndim, k)
  #  npar = 0
  
  zzt = t(xmtx) %*% xmtx
  k1 = fastmatrix::kronecker.prod(zzt, Sigma_u_inv)
  sr = t(R[idx,]) %*% k1 %*% R[idx,]
  gamma_hat = solve(sr) %*% t(R[idx,]) %*% fastmatrix::kronecker.prod(t(xmtx), Sigma_u_inv) %*% c(t(y))
  
  # for (i in 1:k) {
  #   # idx = c(1:ndim)[paridx[, i] == 1]
  #   resi = y[, i]
  #   # if (length(idx) > 0) {
  #     #xm = as.matrix(xmtx[, idx])
  #     xm = xmtx
  #     npar = npar + dim(xm)[2]
  #     xpx = t(xm) %*% xm
  #     xpxinv = solve(xpx)
  #     xpy = t(xm) %*% as.matrix(y[, i], ne, 1)
  #     betai = xpxinv %*% xpy
  #     beta[idx, i] = betai
  #     resi = y[, i] - xm %*% betai
  #     nee = dim(xm)[2]
  #     sse = sum(resi * resi)/(Tn - p - nee)
  #     dd = diag(xpxinv)
  #     sdbeta[idx, i] = sqrt(dd * sse)
  #   # }
  #   res = cbind(res, resi)
  # }
  # sse = t(res) %*% res/(Tn - p)
  # aic = 0
  # bic = 0
  # hq = 0
  # Phi = NULL
  
  beta = (R %*% gamma_hat)[idx]
  
  if (output){
    cat("unconstrained coefficients", "\n")
    print(as.numeric(gamma_hat), digits = 3)
    cat("\n AR coefficients", "\n")
  }
  
  jst = 0
  B = NULL
  for (i in 1:p) {
    Bi = matrix((beta[(jst + 1):(jst + k^2)]), ncol = k)
    B = cbind(B, Bi)
    #se = t(sdbeta[(jst + 1):(jst + k), ])
    if (output) {
      cat("AR(", i, ")-matrix", "\n")
      print(Bi, digits = 3)
      #cat("standard error", "\n")
      #print(se, digits = 3)
    }
    jst = jst + k^2
    #Phi = cbind(Phi, phi)
  }
  
  
  
  #  if (output) {
  #    cat(" ", "\n")
  #    cat("Residuals cov-mtx:", "\n")
  #    print(sse)
  #    cat(" ", "\n")
  #  }
  #  dd = det(sse)
  #  d1 = log(dd)
  #  aic = d1 + (2 * npar)/Tn
  #  bic = d1 + log(Tn) * npar/Tn
  #  hq = d1 + 2 * log(log(Tn)) * npar/Tn
  #  if (output) {
  #    cat("det(SSE) = ", dd, "\n")
  #    cat("AIC = ", aic, "\n")
  #    cat("BIC = ", bic, "\n")
  #    cat("HQ  = ", hq, "\n")
  #  }
  #  VAR <- list(data = x, cnst = include.mean, order = p, coef = beta, 
  #              aic = aic, bic = bic, hq = hq, residuals = res, secoef = sdbeta, 
  #              Sigma = sse, Phi = Phi, Ph0 = Ph0, fixed = fixed)
  
  VAR <- list(data = x, order = p, gamma = gamma_hat, beta = beta, coef = B)
}


VAR_linfit2 = function(x, R, p = 1, Sigma_u_inv,
                       idx = NULL,
                       output = T, version = 2){
  #browser()
  # adapted from MTS::VAR
  
  # INPUT
  # *x*                 [ T x k ]                T-by-k matrix of k-dimensional time series
  # *R*                 [ p*k^2 x M ]            matrix of known restrictions
  # *p*                 scalar                   order of VAR model. Default is 1.
  # *Sigma_u_inv*       [ k x k ]                covariance matrix of the innovation term
  # *idx*               [ k x 1 ]                order of the R columns
  # *output*            logical                  logical switch to control output. Default is with output.
  
  
  if (!is.matrix(x))
    x = as.matrix(x)
  if(version >= 4){
    if (!is(R, "sparseMatrix")) 
      R = Matrix(R, sparse = T)                  # sparseMatrix doesn't work with split in version3
  } else
    R = as.matrix(R)
  
  Tn = dim(x)[1]                                 # number of time points
  k = dim(x)[2]                                  # number of ts (number of nodes)
  if (p < 1) 
    p = 1
  if(is.null(idx))
    idx = 1:(k^2*p)
  
  idm = k * p                                    # parameters to estimate per equation
  ne = Tn - p                                    # number of time points for estimation
  ist = p + 1                                    # first time point for estimation
  y = x[ist:Tn, ]                                # values for estimation
  
  if(version >= 4)
    xmtx = x[p:(Tn - 1), ] %>% fl()                # covariates related to first lag
  else
    xmtx = x[p:(Tn - 1), ]
  
  if (p > 1) {
    for (i in 2:p) {
      xmtx = cbind(xmtx, x[(ist - i):(Tn - i), ])
    }
  }                                              # [ ne x (k*p) ] matrix of covariates = Z'
  # ndim = ncol(xmtx)                            # = idm = k * p
  
  #paridx = matrix(1, ndim, k)
  
  #  res = NULL
  #  beta = matrix(0, ndim, k)
  #  sdbeta = matrix(0, ndim, k)
  #  npar = 0
  
  if(version==1){
    zzt = t(xmtx) %*% xmtx
    k1 = fastmatrix::kronecker.prod(zzt, Sigma_u_inv)
    sr = t(R[idx,]) %*% k1 %*% R[idx,]
    gamma_hat = solve(sr) %*% t(R[idx,]) %*% fastmatrix::kronecker.prod(t(xmtx), Sigma_u_inv) %*% c(t(y))
  }
  
  if(version==2){
    zzt = crossprod(xmtx)                                    # [ k*p x k*p ]
    k1 = fastmatrix::kronecker.prod(zzt, Sigma_u_inv)        # [ (k^2)*p x (k^2)*p ]
    k2 = fastmatrix::kronecker.prod(t(xmtx), Sigma_u_inv)    # 
    A = t(R[idx,]) %*% k1 %*% R[idx,]
    b = t(R[idx,]) %*% k2 %*% c(t(y))
    gamma_hat = solve(A, b)
  }
  
  if(version==3){
    zzt = crossprod(xmtx)                                     # [ k*p x k*p ]
    
    R_blocks <- split(R, rep(1:(nrow(R) / k), each = k))
    SigR = lapply(R_blocks,
                  function(block) crossprod(Sigma_u_inv, matrix(block, nrow = k)))
    zSigR = sapply(1:(nrow(R) / k), function(i) as.numeric(zzt[1,i]) * SigR[[i]]) %>% rowSums() %>% Matrix(ncol=ncol(R))
    for(j in 2:k){
      zSigR = rbind(zSigR, sapply(1:(nrow(R) / k), function(i) zzt[j,i] * SigR[[i]]) %>% rowSums() %>% matrix(ncol=ncol(R)))
    }
    
    A = crossprod(R[idx,] , zSigR)
    bvec = crossprod(y %*% Sigma_u_inv, xmtx)
    b = crossprod(R[idx,], c(bvec)) # [ (k^2)*p x 1 ]
    gamma_hat = solve(A, b)
  }
  
  if(version==4){l
    zzt = crossprod(xmtx) %>% fl()                            # [ k*p x k*p ]
    
    R_blocks <- vector("list", n)
    for (i in 1:n) {
      # Extract a chunk of k rows as a sparse matrix and store it in the list
      # generated with ChatGPT
      start_row <- (i - 1) * n + 1
      end_row <- i * n
      R_blocks[[i]] <- R[start_row:end_row, ]
    }
    SigR = lapply(R_blocks,
                  function(block) crossprod(Sigma_u_inv, block))
    A = list()
    for(j in 2:n)
      A = append(A, sapply(1:(nrow(R) / k), function(i) as.numeric(zzt[j,i]) * crossprod(R_blocks[[j]], SigR[[i]])))
    

    bvec = crossprod(y %*% Sigma_u_inv, xmtx)
    b = crossprod(R[idx,], c(bvec)) # [ (k^2)*p x 1 ]
    gamma_hat = solve(A, b)
    
  }
  
  # for (i in 1:k) {
  #   # idx = c(1:ndim)[paridx[, i] == 1]
  #   resi = y[, i]
  #   # if (length(idx) > 0) {
  #     #xm = as.matrix(xmtx[, idx])
  #     xm = xmtx
  #     npar = npar + dim(xm)[2]
  #     xpx = t(xm) %*% xm
  #     xpxinv = solve(xpx)
  #     xpy = t(xm) %*% as.matrix(y[, i], ne, 1)
  #     betai = xpxinv %*% xpy
  #     beta[idx, i] = betai
  #     resi = y[, i] - xm %*% betai
  #     nee = dim(xm)[2]
  #     sse = sum(resi * resi)/(Tn - p - nee)
  #     dd = diag(xpxinv)
  #     sdbeta[idx, i] = sqrt(dd * sse)
  #   # }
  #   res = cbind(res, resi)
  # }
  # sse = t(res) %*% res/(Tn - p)
  # aic = 0
  # bic = 0
  # hq = 0
  # Phi = NULL
  
  beta = (R %*% gamma_hat)[idx]
  
  if (output){
    cat("unconstrained coefficients", "\n")
    print(as.numeric(gamma_hat), digits = 3)
    cat("\n AR coefficients", "\n")
  }
  
  jst = 0
  B = NULL
  for (i in 1:p) {
    Bi = matrix((beta[(jst + 1):(jst + k^2)]), ncol = k)
    B = cbind(B, Bi)
    #se = t(sdbeta[(jst + 1):(jst + k), ])
    if (output) {
      cat("AR(", i, ")-matrix", "\n")
      print(Bi, digits = 3)
      #cat("standard error", "\n")
      #print(se, digits = 3)
    }
    jst = jst + k^2
    #Phi = cbind(Phi, phi)
  }
  
  
  
  #  if (output) {
  #    cat(" ", "\n")
  #    cat("Residuals cov-mtx:", "\n")
  #    print(sse)
  #    cat(" ", "\n")
  #  }
  #  dd = det(sse)
  #  d1 = log(dd)
  #  aic = d1 + (2 * npar)/Tn
  #  bic = d1 + log(Tn) * npar/Tn
  #  hq = d1 + 2 * log(log(Tn)) * npar/Tn
  #  if (output) {
  #    cat("det(SSE) = ", dd, "\n")
  #    cat("AIC = ", aic, "\n")
  #    cat("BIC = ", bic, "\n")
  #    cat("HQ  = ", hq, "\n")
  #  }
  #  VAR <- list(data = x, cnst = include.mean, order = p, coef = beta, 
  #              aic = aic, bic = bic, hq = hq, residuals = res, secoef = sdbeta, 
  #              Sigma = sse, Phi = Phi, Ph0 = Ph0, fixed = fixed)
  
  VAR <- list(data = x, order = p, gamma = gamma_hat, beta = beta, coef = B)
}



cv_VAR_CAL_LS <- function(Y, R, lambda_grid, rho_adapt_grid,
                        weights = NULL, weight_eps = 1e-6,
                        rho_admm = 1,
                        min_train, k, step = NULL,
                        window = c("expanding", "sliding"), gap = 0,
                        sign_constraint = "none",
                        solver = "weighted",
                        abstol = 1e-04,
                        reltol = 1e-04,
                        maxiter = 1000,
                        loss_fn = NULL,
                        verbose = FALSE){
  
  # Cross-validation of the constrained adaptive lasso (CAL) for a VAR(1) fitted by least squares:
  #   Y_t = Q Y_{t-1} + u_t ,  kappa = vec(Q) = R gamma
  # in regression form  ybold = Xcov kappa,  ybold = vec(Y_2, ..., Y_nT),  Xcov = Z' (x) I_d,
  # Z = (Y_1, ..., Y_{nT-1}). Folds are leave-k-out future splits over time; the CV itself is
  # done by cv_cal_ls_admm() (CAL_LS_functions.R). No refit on the full sample: see fit_VAR_CAL_LS().
  #
  # INPUT
  #   *Y*               [ d x nT ] d-dimensional time series observed over nT time points
  #   *R*               [ d^2 x q ] basis of the constrained space, vec(Q) = R gamma
  #   *lambda_grid*     grid of penalties; on the log10 scale
  #   *rho_adapt_grid*  grid of exponents of the adaptive weights (0 = plain lasso)
  #   *weights*         [ d^2 x 1 ] initial estimate of vec(Q) used for the adaptive weights.
  #                     If NULL, it is fitted by least squares on the training set of each fold
  #                     (vec(Q)_ls = R gamma_ls); if that fails, the fold falls back to no weighting
  #   *weight_eps*      floor added to |weights| before the negative power (avoids Inf)
  #   *rho_admm*        ADMM penalty of the augmented lagrangian: a number, or "auto" (see cv_cal_ls_admm())
  #   *min_train*, *k*, *step*, *window*, *gap* inputs for leave_k_out_future_splits(), in time points
  #   *sign_constraint* "none" or "nonneg" (every entry of Q = R gamma >= 0)
  #   *solver*          "weighted" (default, admm_genlasso_w()) or "WD" (W %*% R in ADMM::admm.genlasso()
  #                     / admm_genlasso_pos()), see cv_cal_ls_admm()
  #   *loss_fn*         function(beta_hat, A_test, b_test) -> scalar; default: MSE
  #
  # OUTPUT
  #   the output of cv_cal_ls_admm() (best_lambda on the natural scale, i.e. after 10^), where
  #   splits are row indices of (Xcov, ybold); in addition time_splits, the same splits in time points

  Y <- as.matrix(Y)
  R <- as.matrix(R)
  
  d  = nrow(Y)
  nT = ncol(Y)
  
  if (nrow(R) != d^2) stop("nrow(R) must equal nrow(Y)^2")
  if (min_train < 2) stop("min_train must be at least 2 (one VAR equation needs two time points)")
  
  # build the response and regressors
  ybold = c(Y[,-1])
  Z = Y[,1:(nT - 1), drop = FALSE]
  Xcov = fastmatrix::kronecker.prod(t(Z), diag(d))
  
  
  # create folds
  time_splits <- leave_k_out_future_splits(nT, min_train, k, step = step, window = window, gap = gap)
  if (length(time_splits) == 0)
    stop("No folds produced -- min_train + k (+ gap) is too large relative ",
         "to ncol(Y). Reduce min_train/k/gap or provide more data.")
  
  # time points -> rows of (Xcov, ybold): equation t (response Y_t, covariate Y_{t-1})
  # occupies rows ((t-2)*d + 1):((t-1)*d).
  # Training uses the equations whose response and lag are both in the training block;
  # testing uses every test time point, predicted one step ahead from the observed Y_{t-1}.
  rows_of <- function(tt) as.integer(unlist(lapply(tt, function(t) ((t - 2) * d + 1):((t - 1) * d))))
  splits <- lapply(time_splits, function(s) {
    tr <- s$train_idx
    list(train_idx = rows_of(tr[(tr - 1) %in% tr]),
         test_idx  = rows_of(s$test_idx[s$test_idx >= 2]))
  })
  
  
  ## compute the cv by calling cv_cal_ls_admm() in CAL_LS_functions.R
  
  cv_res = cv_cal_ls_admm(A = Xcov, b = ybold, D = R,
                   lambda_grid = lambda_grid, rho_adapt_grid = rho_adapt_grid,
                   weights = weights, weight_eps = weight_eps,
                   rho_admm = rho_admm,
                   splits = splits,
                   sign_constraint = sign_constraint,
                   solver = solver,
                   abstol = abstol,
                   reltol = reltol,
                   maxiter = maxiter,
                   loss_fn = loss_fn,
                   verbose = verbose)
  cv_res$time_splits <- time_splits
  return(cv_res)
  
}



fit_VAR_CAL_LS <- function(Y, R, lambda, rho_adapt = 1,
                           weights = NULL, weight_eps = 1e-6,
                           rho_admm = 1,
                           sign_constraint = "none",
                           solver = "weighted",
                           abstol = 1e-04,
                           reltol = 1e-04,
                           maxiter = 1000){

  # Constrained adaptive lasso (CAL) for a VAR(1) fitted by least squares, at ONE
  # (lambda, rho_adapt), on the whole sample (the counterpart of cv_VAR_CAL_LS() for the final fit):
  #   Y_t = Q Y_{t-1} + u_t ,  kappa = vec(Q) = R gamma
  #   minimise 1/2 || ybold - Xcov R gamma ||^2 + lambda || W R gamma ||_1   (optionally s.t. R gamma >= 0)
  #   W = diag( (|weights| + weight_eps)^(-rho_adapt) ),
  #   ybold = vec(Y_2, ..., Y_nT),  Xcov = Z' (x) I_d,  Z = (Y_1, ..., Y_{nT-1})
  # The same problem and the same solvers as one fold of cv_cal_ls_admm(), so that the lambda
  # selected by cv_VAR_CAL_LS() can be passed as it is.
  #
  # INPUT
  #   *Y*               [ d x nT ] d-dimensional time series observed over nT time points
  #   *R*               [ d^2 x q ] basis of the constrained space, vec(Q) = R gamma
  #   *lambda*          penalty, on the NATURAL scale (e.g. best_lambda of cv_VAR_CAL_LS(), which
  #                     is already after 10^; NOT the log10 scale of lambda_grid)
  #   *rho_adapt*       exponent of the adaptive weights (0 = plain constrained lasso)
  #   *weights*         [ d^2 x 1 ] initial estimate of vec(Q) for the adaptive weights.
  #                     If NULL, the constrained least-squares estimate R gamma_ls on the same sample
  #   *weight_eps*      floor added to |weights| before the negative power (avoids Inf)
  #   *rho_admm*        ADMM penalty of the augmented lagrangian: a number, or "auto" =
  #                     sum(Xtilde^2) / sum(R^2), Xtilde = Xcov R (only affects the speed of the ADMM)
  #   *sign_constraint* "none" or "nonneg" (every entry of Q = R gamma >= 0)
  #   *solver*          "weighted" (default): admm_genlasso_w(), splitting z = R gamma with the weights
  #                     in the threshold; well conditioned for any weights.
  #                     "WD": penalty matrix W %*% R in ADMM::admm.genlasso() ("none") or
  #                     admm_genlasso_pos() ("nonneg"); same estimator, but slow / no convergence
  #                     when the weights span many orders of magnitude (rho_adapt >= 1)
  #   *abstol*, *reltol*, *maxiter*  ADMM stopping rule
  #
  # OUTPUT
  #   gamma            [ q x 1 ]   estimate of gamma (ADMM x-variable)
  #   kappa            [ d^2 x 1 ] estimate of vec(Q): the ADMM copy z of R gamma, with exact zeros
  #                                ("weighted", or "WD" + "nonneg": z / w); for "WD" + "none" R gamma,
  #                                as ADMM::admm.genlasso returns only x (zeros only approximate)
  #   Q                [ d x d ]   matrix(kappa, d)
  #   weights          [ d^2 x 1 ] |initial estimate| used for the adaptive weights
  #   w                [ d^2 x 1 ] adaptive weights (|weights| + weight_eps)^(-rho_adapt)
  #   lambda, rho_adapt, sign_constraint, solver   the inputs
  #   rho_admm         ADMM penalty used (the number, also when "auto")
  #   niter, converged number of ADMM iterations; FALSE if maxiter was reached
  #   r_norm, s_norm   primal / dual residual norm per ADMM iteration
  #   elapsed          elapsed time of this fit (sec), weights included

  t0 <- Sys.time()

  if (!is.character(sign_constraint) || length(sign_constraint) != 1 ||
      !(sign_constraint %in% c("none", "nonneg")))
    stop("sign_constraint must be \"none\" or \"nonneg\"")
  if (length(lambda) != 1 || length(rho_adapt) != 1)
    stop("lambda and rho_adapt must be single values (use cv_VAR_CAL_LS() for a grid)")
  if (!(identical(solver, "weighted") || identical(solver, "WD")))
    stop("solver must be \"weighted\" or \"WD\"")
  if (!(identical(rho_admm, "auto") || (is.numeric(rho_admm) && length(rho_admm) == 1 && rho_admm > 0)))
    stop("rho_admm must be a positive number or \"auto\"")

  Y <- as.matrix(Y)
  R <- as.matrix(R)

  d  = nrow(Y)
  nT = ncol(Y)

  if (nrow(R) != d^2) stop("nrow(R) must equal nrow(Y)^2")
  if (nT < 2) stop("Y must have at least two time points")
  if (!is.null(weights) && length(weights) != d^2)
    stop("weights must have length nrow(Y)^2 (one per entry of vec(Q))")

  # build the response and regressors (as in cv_VAR_CAL_LS())
  ybold  = c(Y[,-1])
  Z      = Y[,1:(nT - 1), drop = FALSE]
  Xcov   = fastmatrix::kronecker.prod(t(Z), diag(d))
  Xtilde = Xcov %*% R

  # initial estimate for the adaptive weights
  if (is.null(weights)) {
    gamma_ls <- tryCatch(solve(crossprod(Xtilde), crossprod(Xtilde, ybold)),
                         error = function(e)
                           stop("constrained least-squares fit for the adaptive weights failed (",
                                conditionMessage(e), "); give `weights` or use rho_adapt = 0"))
    weights <- as.numeric(R %*% gamma_ls)
  }
  weights <- abs(as.numeric(weights))
  w  <- (weights + weight_eps)^(-rho_adapt)
  if (identical(rho_admm, "auto")) rho_admm <- sum(Xtilde^2) / sum(R^2)

  if (solver == "weighted") {
    f <- admm_genlasso_w(Xtilde, ybold, D = R, w = w, lambda = lambda, rho = rho_admm,
                         sign_constraint = sign_constraint,
                         abstol = abstol, reltol = reltol, maxiter = maxiter)
    gamma <- f$x
    kappa <- f$z                                 # copy of R gamma with exact zeros
    niter <- f$niter; converged <- f$converged
    r_norm <- f$r_norm; s_norm <- f$s_norm
  } else if (sign_constraint == "nonneg") {
    Dw <- w * R                                  # = W %*% R, without building W
    f <- admm_genlasso_pos(Xtilde, ybold, D = Dw, lambda = lambda, rho = rho_admm,
                           abstol = abstol, reltol = reltol, maxiter = maxiter)
    gamma <- as.numeric(f$x)
    kappa <- as.numeric(f$z) / w                 # z is the copy of W R gamma >= 0
    niter <- f$niter; converged <- f$converged
    r_norm <- f$r_norm; s_norm <- f$s_norm
  } else {
    Dw <- w * R
    f <- admm.genlasso(Xtilde, ybold, D = Dw, lambda = lambda, rho = rho_admm,
                       abstol = abstol, reltol = reltol, maxiter = maxiter)
    gamma <- as.numeric(f$x)
    kappa <- as.numeric(R %*% gamma)
    niter <- if (is.null(f$history)) 0L else nrow(f$history)   # no history: lambda ~ 0, LS solution
    converged <- niter < maxiter
    r_norm <- f$history$r_norm; s_norm <- f$history$s_norm
  }

  list(gamma = gamma, kappa = kappa, Q = matrix(kappa, d),
       weights = weights, w = w,
       lambda = lambda, rho_adapt = rho_adapt, sign_constraint = sign_constraint, solver = solver,
       rho_admm = rho_admm,
       niter = niter, converged = converged, r_norm = r_norm, s_norm = s_norm,
       elapsed = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}


gvar_fit_tag <- function(estimator, B, n.obs,
                         adapt_weights = NULL, log10_lambda_grid = NULL, rho_adapt_grid = NULL,
                         sign_constraint = "none", solver = "weighted") {
  # File-name tag of one fit configuration of the GVAR MC study (used by GVAR_fit.R).
  #   *estimator*      "LS", "CLS", "lasso" or "CALcv"
  #   *B*, *n.obs*     number of replicates fitted, number of observations per fit
  #   *adapt_weights*, *log10_lambda_grid*, *rho_adapt_grid*, *sign_constraint*, *solver*  only for "CALcv";
  #                    only the range of the grids enters the tag
  # e.g. "rep10_nobs1000_CALcv_wLS_loglam0-4_rho0p5-2" (+ "_nonneg", + "_WD")
  rng <- function(x) {
    x <- range(x)
    f <- function(v) gsub("-", "m", gsub("\\.", "p", format(signif(v, 3))))
    if (x[1] == x[2]) f(x[1]) else paste0(f(x[1]), "-", f(x[2]))
  }
  tag <- paste0("rep", B, "_nobs", n.obs, "_", estimator)
  if (estimator == "CALcv")
    tag <- paste0(tag, "_w", switch(adapt_weights, ls = "LS", gamma0 = "Gamma0", none = "None"),
                  "_loglam", rng(log10_lambda_grid), "_rho", rng(rho_adapt_grid),
                  if (sign_constraint == "nonneg") "_nonneg" else "",
                  if (solver == "WD") "_WD" else "")
  tag
}



mat_to_par <- function(mat,
                       common.mom = TRUE, common.net = TRUE,
                       proj = FALSE, basis = NULL){
  
  # input
  # *mat*  :  [ k x k ]  squared matrix s.t. constant diag + constant rowSums
  #browser()
  k = nrow(mat)
  
  if(isTRUE(common.mom) & isTRUE(common.net))
    is.star = ((diag(mat) %>% all_equal_tol) & (rowSums(mat) %>% all_equal_tol) )
  else if(isTRUE(common.mom))
    is.star = (diag(mat) %>% all_equal_tol)
  
  if(proj){
    gamma_proj = (solve(t(basis)%*%basis) %*% t(basis) %*% c(mat))
    mat = (basis %*% gamma_proj) %>% matrix(ncol = k)
    is.star = TRUE
  }
  
  if(isTRUE(common.mom) & isTRUE(common.net)){
    if(is.star){
      theta2 = mat[1,1]
      theta1 = rowSums(mat)[1] - theta2
    } else {
      theta2 = mean(diag(mat))
      theta1 = (rowSums(mat) - theta2) %>% mean()
    }
  } else if(isTRUE(common.mom)){
    if(is.star){
      theta2 = mat[1,1]
      theta1 = rowSums(mat) - theta2
    } else {
      theta2 = mean(diag(mat))
      theta1 = (rowSums(mat) - theta2) %>% mean()
    }
  }
  
  
  
  Wbar = diag(1/theta1, k) %*% (mat - theta2*diag(k))
  
  if(prod(!is.na(Wbar)) == 1)
    W.eig = eigen(Wbar)
  else
    W.eig = NA
  
  param = list(theta1 = theta1, theta2 = theta2, Wbar = Wbar,
               W.tr = tr(Wbar), W.eig = W.eig,
               W.range = range(Wbar))
}


# information criteria ----------------------------------------------------

gvar.ic = function(res, slag, tlag, type){
 
  #   *res*        : [ n x nT ]           matrix    estimated residuals, *n* nodes and *nT* time points
  
  n = nrow(res)
  nT = ncol(res)
  
  k = slag * tlag
  
  sigma = res %*% t(res) / (nT - tlag)
  
  if(type == "aic")
    ic = log(det(sigma)) + 2*k / nT
  
  if(type == "bic")
    ic = log(det(sigma)) + log(nT)*k / nT
  
  if(type == "HQ")
    ic = log(det(sigma)) + 2*log(log(nT))*k/T
  
  return(ic)
  

}
  
  
# predictions -------------------------------------------------------------

GVAR_pred = function(datas, psi, lap, slag, tlag){

  #  INPUTS
  #   *datas*       : [ n x nT ]           matrix    observed time series, *n* nodes and *nT* time points
  #   *psi*         : [ (slag*tlag) x 1 ]  vector    fitted coefficients
  #   *lap*         : [ n x n ]            matrix    laplacian matrix of the graph
  #   *slag*        : scalar                         maximum spatial lag (L)
  #   *tlag*        : scalar                         maximum time lag (P)
  
  ## OUTPUT
  #   *pred*        : [ n x nT ]           matrix    predictions; the first tlag columns equal the data
  
  n = dim(datas)[1]
  nT = dim(datas)[2]
  lap = as.matrix(lap)
  
  # build matrix coef
  psi = matrix(psi, nrow = (slag+1), ncol = tlag)
  
  lap.powers = mapply(function(l) matrixcalc::matrix.power(lap,l), c(0:slag)) %>% 
    array(dim = c(n,n,(slag+1)))
  
  coef.array = sapply(1:tlag, 
                      function(p) sapply(0:slag, 
                                         function(l) lap.powers[,,(l+1)] * psi[(l+1),p]) %>% as.matrix() %>% rowSums) %>%
    array(dim=c(n,n, tlag))
  
  pred <- matrix(NA, nrow = n, ncol = nT)
  pred[,(1:tlag)] = 0
  for(t in (tlag+1):nT)
    pred[,t] = (sapply(1:tlag, function(p) coef.array[,,p] %*% datas[,(t-p)]) ) %>% as.matrix() %>% rowSums
  
  return(pred)
}



VAR_pred = function(datas, Q, tlag = 1){

  #  INPUTS
  #   *datas*       : [ d x nT ]           matrix    observed time series, *d* nodes and *nT* time points
  #   *psi*         : [ d x d x tlag ]     array     coefficient matrices    
  #   *tlag*        : scalar                         maximum time lag (P)

  
  ## OUTPUT
  #   *pred*        : [ d x (nT - tlag) ]  matrix    predictions
  
  d = dim(datas)[1]
  nT = dim(datas)[2]

  # build matrix coef
  A = matrix(Q, nrow = d, ncol = tlag*d)
  
  
  pred <- matrix(NA, nrow = d, ncol = nT)
  for(t in (tlag+1):nT)
    pred[,t] = A %*% c(datas[,(t-1):(t-tlag)])
  
  return(pred[,-(1:tlag)])
}


VAR_t_forecast <- function(datas_last_observed, Q, h = 1, tlag = 1){
  
  #  compute the h-step ahead forecast from a specific time point
  
  #  INPUTS
  #   *datas_last_observed*       : [ d x tlag ]           matrix    last tlag timepoints of the observed time series
  #   *Q*                         : [ d x d x tlag ]       array     coefficient matrices    
  #   *tlag*                      : scalar                           maximum time lag (P)
  
  d = dim(datas_last_observed)[1]
  
  # build matrix coef
  A = matrix(Q, nrow = d, ncol = tlag*d)
  
  
  forecast <- matrix(NA, nrow = d, ncol = (h+tlag))
  forecast[,1:tlag] <- datas_last_observed
  for(t in (tlag+1):(tlag+h))
    forecast[,t] = A %*% c(forecast[,(t-1):(t-tlag)])
  
  return(forecast[,-(1:tlag), drop = FALSE])
  
}


VAR_forecast <- function(datas, Q, h = 1, tlag = 1){

  #  INPUTS
  #   *datas*       : [ d x nT ]           matrix    observed time series, *d* nodes and *nT* time points
  #   *Q*                         : [ d x d x tlag ]       array     coefficient matrices    
  #   *tlag*                      : scalar                           maximum time lag (P)
  
  
  d = dim(datas)[1]
  nT = dim(datas)[2]
  forecast <- matrix(NA, nrow = d, ncol = nT)
  for(t in (tlag+h):nT){
    
    f_t <- VAR_t_forecast(datas[,(t-h):(t-h-tlag+1), drop = FALSE],
                                   Q = Q, h = h, tlag = tlag)
    forecast[,t] <- f_t[,h]
  }
  
  return(forecast[,-(1:(tlag+h-1))])
}



# MSE - general -----------------------------------------------------------

mse.row <- function(true, fitted, root.norm = FALSE){
  mse = mean( (fitted - true)^2 )
  if(root.norm)
    return(sqrt(mse / mean(true^2)))
  else
    return(mse)
}



# plots -------------------------------------------------------------------

pmat_heat = function(mat, diag=TRUE, zeroes = FALSE, thres = 0){
  
  # plot the heatmap of the matrix *mat*
  
  if(diag)
    df <- melt(mat)
  else
    df <- melt(mat - diag(diag(mat)))
  colnames(df) <- c("Row", "Col", "Value")

  mat.title = paste0(deparse(substitute(mat)), " - Heatmap")
  
  p = ggplot(data = df, aes(x = Col, y = Row, fill = Value)) +
    geom_tile() +
    scale_fill_gradient2(low = "midnightblue", mid = "white", high = "darkred", midpoint = 0) +
    theme_minimal() +
    scale_y_reverse(breaks = 1:n) +
    scale_x_continuous(breaks = 1:n) +
    coord_fixed() +
    labs(title = mat.title,
         x = "",
         y = "",
         fill = "Value")
  
  return(p)
}


pmat_zeroes = function(mat, thres = 0){
  
  # plot color if the entry is zero;
  # x is considered zero if abs(x) <= thres
  
  df <- melt(mat)
  colnames(df) <- c("Row", "Col", "Value")
  df = df %>% add_column("Zeroes" = abs(df$Value) <= thres)
  
  mat.title = paste0(deparse(substitute(mat)), " Heatmap - zeroes at ", thres)
  
  p = ggplot(data = df, aes(x = Col, y = Row, fill = Zeroes)) +
    geom_tile(color = "grey80", size = 0.1) +
    scale_fill_manual(values = c("TRUE" = "lightblue4", "FALSE" = "white")) +
    theme_minimal() +
    scale_y_reverse(breaks = 1:n) +
    scale_x_continuous(breaks = 1:n) +
    coord_fixed() +
    labs(title = mat.title,
         x = "",
         y = "",
         fill = "Value")
  
  return(p)
}


pmat2_zeroes = function(mat.sim, mat0, thres = 0, main = NULL, print = FALSE){
  
  #browser()
  # color if the entry of *mat0* is zero,
  # square if the entry of *mat* is zero;
  # x is considered zero if abs(x) <= thres
  
  n = dim(mat.sim)[1]
  
  # mean array
  #mean_mat = apply(mat.sim, c(1,2), mean)
  prop0 = apply(mat.sim, c(1,2), function(x) mean( abs(x) <= thres ))
  
  # Convert matrices to data frames for plotting
  colnames(mat0) <- 1:ncol(mat0)
  df0 <- melt(mat0)
  colnames(df0) <- c("Row", "Col", "Value")
  #df1 <- melt(mean_mat)
  #colnames(df1) <- c("Row", "Col", "Value")
  
  # Merge data frames by row and column to align matrices
  # merged_df <- df0 %>%
  #   rename(Value_A = Value) %>%
  #   left_join(df1 %>% rename(Value_B = Value), by = c("Row", "Col"))
  
  merged_df = df0 %>% add_column(prop = c(prop0))
  
  if(!is.null(main))
    mat.title = main
  else
    mat.title = paste0(deparse(substitute(mat.sim)), " - zeroes at ", thres)
  
  # Create the plot
  
  # Build diamond polygons that exactly touch tile edges when prop = 1
  diamond_df <- merged_df %>%
    filter(prop > 0) %>%
    mutate(half = prop * 0.5) %>%  # half-width of diamond
    rowwise() %>%
    reframe(
      x = c(Col,        Col + half, Col,        Col - half),
      y = c(Row - half, Row,        Row + half, Row       ),
      prop = prop,
      group = paste(Row, Col, sep = "_")
    )
  
  label_df <- merged_df %>% filter(prop > 0)
  
  p = ggplot(merged_df, aes(x = Col, y = Row)) +
    geom_tile(aes(fill = Value == 0), color = "white") +
    scale_fill_manual(
      values = c("TRUE" = "#D4E6F5", "FALSE" = "gray98"),
      labels = c("TRUE" = "true zero", "FALSE" = "true non-zero"),
      name = NULL,
      guide = guide_legend(
        override.aes = list(size = 5),
        order = 1)
      ) +
    scale_y_reverse(breaks = 1:n) +
    scale_x_continuous(breaks = 1:n) +
    ggnewscale::new_scale_fill() +
    geom_polygon(
      data = diamond_df,
      aes(x = x, y = y, group = group, fill = prop),
      color = NA
    ) +
    scale_fill_gradient(
      low = "#D4EED4",
      high = "#7AB87A",
      limits = c(0, 1),
      name = "Prop. estimated\nas zero",
      guide = guide_colorbar(order = 2)
    ) +
    geom_text(
      data = label_df,
      aes(x = Col, y = Row, label = sprintf("%.2f", prop)),
      size = 4,
      color = "black",
      fontface = "bold"
    ) +
    coord_fixed() +
    labs(x = "Column", y = "Row", title = mat.title) +
    theme_minimal() +
    theme(
      legend.position = "right",
      legend.key = element_rect(fill = "white", color = NA),
      legend.spacing.y = unit(0.3, "cm"),
      legend.text = element_text(size = 11)
    )
  
  
  if(print)
    print(p)
  
  return(p)
}


# functional boxplots
fboxplots = function(mat.sim, mat0,
                     main_title = "Functional Boxplot",
                     subtitle = " ",
                     xlab = "X-axis",
                     ylab = "Y-axis",
                     sim_line_col = "lightblue1",
                     true_line_col = "red4",
                     show_legend = TRUE,
                     in.abs = TRUE) {
  #browser()
  
  n = dim(mat0)[1]
  
  if(in.abs){
    mat.sim = abs(mat.sim)
    mat0 = abs(mat0)
  }
  
  vec.sim = sapply(1:M, function(i) c(mat.sim[,,i]))
  
  x_grid = seq(min(mat.sim), max(mat.sim), length.out = n^2/2)
  dens.y = apply(vec.sim, 2, function(j){
    dd <- density(j, from = min(x_grid), to = max(x_grid), n = length(x_grid))
    approx(dd$x, dd$y, xout = x_grid)$y})
  
  fbplot(dens.y,
         x = x_grid,
         color = sim_line_col,
         sub = subtitle,
         xlim = c(min(min(x_grid), 0), max(x_grid)),
         ylim = c(0,max(dens.y)),
         xlab = xlab,
         ylab = ylab)
  lines(x_grid,
        density(c(mat0), from = min(x_grid), to = max(x_grid), n = length(x_grid))$y,
        col = true_line_col, lwd = 2.5)
  title(main_title)

  
  # Add legend if specified
  if (show_legend) {
    legend(x = "topright",
           legend = c("True", "Functional Quantiles"), col = c("red4", 4),
           lwd = 2.5,
           bty = "n")
  }
}

