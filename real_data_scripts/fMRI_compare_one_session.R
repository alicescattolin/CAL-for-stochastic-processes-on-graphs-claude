
# fMRI APPLICATION: ONE SUBJECT, ONE SESSION
#
# Network-level resting-state series (e.g. the 17 Yeo networks, averages of the Schaefer 100
# parcels) of one subject and one session (e.g. REST1_LR, 1200 volumes, TR = 0.72 s).
#
# (1) Comparison of five estimators, fitted on the first `train_frac` of the session and
#     evaluated on the rest:
#       CAL         constrained adaptive lasso, cal_mef_admm() with build_basis_nemo(); the
#                   (lambda, rho_adapt) pair is chosen by an information criterion of the
#                   unpenalised refit on the selected support (see the bias diagnostics of
#                   2026-10-06: CAL-CV shrinks the edges; the refit chosen by HQ had the
#                   smallest bias). Reported as "CAL" (penalised fit) and "CAL-refit".
#       VAR         VAR(1) by least squares, no constraint, no penalty
#       VAR-lasso   lasso VAR(1), one lasso per equation with a common lambda (own lag not
#                   penalised), lambda chosen by the same criterion of the least-squares refit
#                   on the selected support. Reported as "VAR-lasso" and "VAR-lasso-refit".
#       FC          static functional connectivity: correlation matrix of the training block
#       GLASSO      graphical lasso (partial correlations), penalty chosen by EBIC
#     Held-out measures:
#       lpd   mean Gaussian log predictive density of one held-out volume (nats per volume):
#             conditional on the previous volume for CAL and VAR (one-step-ahead, innovation
#             covariance = covariance of the training residuals), marginal for FC and GLASSO
#             (iid N(0, Sigma)). The one measure that applies to all the estimators.
#       rmse  one-step-ahead RMSE (for FC and GLASSO: predicting the mean, i.e. the sd)
#
# (2) Delta-invariance check. The whole session is fitted three times:
#       "Delta"     all volumes                    (Delta = TR,     n volumes)
#       "2Delta.a"  volumes 1, 3, 5, ...            (Delta = 2 TR,   n/2 volumes)
#       "2Delta.b"  volumes 2, 4, 6, ...            (Delta = 2 TR,   n/2 volumes)
#     Q of the continuous-time model does not depend on Delta; Phi of a VAR(1) does
#     (Phi(2 Delta) = Phi(Delta)^2). Two pairs of fits are compared for each estimator:
#       Delta vs 2Delta.a      different sampling interval
#       2Delta.a vs 2Delta.b   same sampling interval, other half of the volumes: the
#                              difference due to sampling variability alone (baseline)
#     For an estimator of a Delta-invariant quantity the first difference should be of the size
#     of the baseline. Also compared: the generator implied by the VAR, Q_VAR = -logm(Phi) / Delta
#     (continuous-time, but dense and unconstrained), and Phi(2Delta.a) against Phi(Delta)^2.
#
# Outputs in out_dir (listed at the end of the run):
#   <tag>_1_comparison.csv       table of (1)
#   <tag>_1_matrices.pdf         estimated matrices of (1), one panel per estimator
#   <tag>_1_matrices.rds         the matrices of (1) and the selection tables
#   <tag>_2_invariance.csv       table of (2)
#   <tag>_2_invariance_theta.csv network and momentum effects of CAL in each fit of (2)
#   <tag>_2_invariance.pdf       off-diagonal entries at Delta against 2 Delta
#   <tag>_2_fits.rds             the fits of (2)
#
# Sign convention. dY = -Q Y dt + dL, so Q[i, j] < 0 means that node j pushes node i up.
# The plots show -Q (off-diagonal), which has the sign of Phi[i, j] ~ -Delta Q[i, j]:
# positive = j increases i, for every estimator.

library(here)
library(ggplot2)

source(here("functions", "CAL_LS_functions.R"))           # build_basis_nemo()
source(here("functions", "GrOU_functions_reorganized.R"))  # cal_mef_admm(), mef_gauss_newton()

for (p in c("glmnet", "glasso", "expm"))
  if (!requireNamespace(p, quietly = TRUE))
    stop("package '", p, "' is needed: install.packages(\"", p, "\")")
# expm is used only through expm::logm(); it is not attached, so expm() inside the GrOU
# functions is still Matrix::expm.


# ---- SETTINGS ----------------------------------------------------------

## data  ------------------------------------------------------------------
ts_file   <- here("real_data", "fMRI", "data", "sub1_REST1_LR_schaefer100_17net.csv")  # ADAPT
# .csv / .txt / .tsv (one column per node, a header with the node names) or .rds (a matrix);
# either orientation, see time_in_rows
ts_header    <- TRUE      # the text file has a header line with the node names
time_in_rows <- NULL      # TRUE: rows = volumes, FALSE: rows = nodes, NULL: the longer dimension
                          # is taken to be time
subject   <- "1"          # used in the file names of the outputs only
session   <- "REST1_LR"

TR        <- 0.72         # sampling interval in seconds (HCP resting state: TR = 720 ms).
                          # Delta = TR, so Q is in 1/s. (fMRI_summary.R uses Delta = 1/0.75 = 1.33:
                          # check which one your previous fits used.)
standardise <- TRUE       # centre and scale every node. In (1) with the mean and sd of the
                          # training block (the test block is not used), in (2) with those of the
                          # whole session. Centring is needed: none of the models has an intercept.
                          # Scaling changes Q to D Q D^-1, i.e. the off-diagonal entries and the
                          # row sums (state it in the paper).

## (1) split  -------------------------------------------------------------
train_frac <- 0.7         # first 70% of the volumes to fit, last 30% to evaluate

## CAL  -------------------------------------------------------------------
sign_constraint <- "none"            # "none": off-diagonal entries of either sign. "nonneg"
                                     # (default of cal_mef_admm()) forces the network effect >= 0;
                                     # on these data the unpenalised fit has theta1 < 0, and
                                     # "nonneg" then removes every edge (CHANGELOG, entry 20).
lambda_grid    <- 10^seq(-7, -1, by = 0.5)    # scale_by_n = TRUE, step_control = TRUE: lambda on
                                              # the scale of S / (n - 1). CHECK in the output that
                                              # the selected lambda is not at an end of the grid.
rho_adapt_grid <- c(0.5, 1, 2)
ic_select      <- "hq"            # criterion of the refit used to choose (lambda, rho_adapt) for
                                  # CAL and lambda for VAR-lasso: "hq", "bic" or "aic";
                                  # N log(RSS / N) + c df, N = d (n - 1),
                                  # c = 2 log log N (hq), log N (bic), 2 (aic)
maxiter.mef  <- 100
maxiter.cal  <- 1000
abstol.cal   <- 1e-6
reltol.cal   <- 1e-6
tol_zero     <- 1e-8              # an entry with |value| <= tol_zero is not an edge

## VAR-lasso  -------------------------------------------------------------
n_lambda_var <- 40                # length of the common lambda path (log-spaced, from the
                                  # smallest lambda that removes every edge to 1e-3 times it)

## GLASSO  ----------------------------------------------------------------
glasso_rho_grid <- 10^seq(-3, 0, length.out = 25)
ebic_gamma      <- 0.5            # EBIC (Foygel and Drton, 2010); 0 = BIC.
                                  # NOTE: n is the number of volumes; the volumes are
                                  # autocorrelated, so the effective n is smaller.

## computation  -----------------------------------------------------------
n_workers <- 1                    # > 1: the (lambda, rho_adapt) grid of CAL is fitted in parallel
                                  # (future.apply, multisession; works on Windows)

## output  ----------------------------------------------------------------
out_dir <- here("results", "fMRI", "compare")
tag     <- paste0("sub", subject, "_", session)


# ---- HELPERS -----------------------------------------------------------

read_ts <- function(file, header = TRUE, time_in_rows = NULL) {
  # OUTPUT: [ d x nT ] numeric matrix, rownames = node names
  ext <- tolower(tools::file_ext(file))
  X <- switch(ext,
              rds = readRDS(file),
              csv = read.csv(file, header = header, check.names = FALSE),
              txt = , tsv = read.table(file, header = header, check.names = FALSE),
              stop("unknown file type: ", ext))
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (is.null(time_in_rows)) time_in_rows <- nrow(X) > ncol(X)
  Y <- if (time_in_rows) t(X) else X
  if (is.null(rownames(Y))) rownames(Y) <- paste0("N", seq_len(nrow(Y)))
  colnames(Y) <- NULL
  if (anyNA(Y)) stop("the series has missing values")
  Y
}

standardise_by <- function(Y, ref, scale = TRUE) {
  # centre (and scale) the rows of Y with the mean (and sd) of the rows of ref
  m <- rowMeans(ref)
  s <- if (scale) apply(ref, 1, sd) else rep(1, nrow(ref))
  (Y - m) / s
}

offd <- function(A) A[row(A) != col(A)]

ic_value <- function(rss, N, df, type = ic_select) {
  c_pen <- switch(type, hq = 2 * log(log(N)), bic = log(N), aic = 2, stop("unknown ic: ", type))
  N * log(rss / N) + c_pen * df
}

rss_phi <- function(Y, Phi) {
  n <- ncol(Y)
  sum((Y[, -1, drop = FALSE] - Phi %*% Y[, -n, drop = FALSE])^2)
}

phi_of_Q <- function(Q, Delta) as.matrix(expm(-Delta * Q))   # Matrix::expm, as in the GrOU functions

theta_of_Q <- function(Q) {
  # momentum effect theta2 = common diagonal, network effect theta1 = common off-diagonal
  # row sum (build_basis_nemo()); averages, in case the constraints hold only to rounding error
  d <- nrow(Q)
  c(theta1 = mean(rowSums(Q) - diag(Q)), theta2 = mean(diag(Q)))
}

jaccard_offd <- function(A, B, tol = tol_zero, symmetric = FALSE) {
  # Jaccard index of the off-diagonal supports (upper triangle only if symmetric)
  keep <- if (symmetric) upper.tri(A) else row(A) != col(A)
  a <- abs(A[keep]) > tol
  b <- abs(B[keep]) > tol
  if (!any(a | b)) return(NA_real_)
  sum(a & b) / sum(a | b)
}

n_edges <- function(A, tol = tol_zero, symmetric = FALSE) {
  keep <- if (symmetric) upper.tri(A) else row(A) != col(A)
  sum(abs(A[keep]) > tol)
}

gauss_lpd <- function(E, Sigma) {
  # mean log density of the columns of E under N(0, Sigma)
  d  <- nrow(E)
  C  <- chol(Sigma)                                   # Sigma = C'C
  Z  <- backsolve(C, E, transpose = TRUE)             # C' Z = E
  mean(-0.5 * (d * log(2 * pi) + 2 * sum(log(diag(C)))) - 0.5 * colSums(Z^2))
}

eval_dynamic <- function(Phi, Y_train, Y_test) {
  # held-out lpd and RMSE of the one-step-ahead prediction Phi Y_{t-1}; the innovation covariance
  # is the covariance of the training residuals; the first test volume is predicted from the
  # last training volume
  nt  <- ncol(Y_train)
  E_tr  <- Y_train[, -1, drop = FALSE] - Phi %*% Y_train[, -nt, drop = FALSE]
  Sigma <- tcrossprod(E_tr) / ncol(E_tr)
  Yc    <- cbind(Y_train[, nt], Y_test)
  E_te  <- Yc[, -1, drop = FALSE] - Phi %*% Yc[, -ncol(Yc), drop = FALSE]
  c(lpd = gauss_lpd(E_te, Sigma), rmse = sqrt(mean(E_te^2)))
}

eval_static <- function(Sigma, Y_test) {
  c(lpd = gauss_lpd(Y_test, Sigma), rmse = sqrt(mean(Y_test^2)))
}


## CAL  -------------------------------------------------------------------

refit_on_support <- function(Y, z, Delta, R) {
  # unpenalised least-squares fit (mef_gauss_newton(), step control) with the entries of vec(Q)
  # that are zero in z fixed at zero and the constraints of R kept: gamma = N eta, N a basis of
  # { gamma : (R gamma)_j = 0 for every zero entry j of z }. No sign constraint.
  # OUTPUT: list(Q, df); df = ncol(N) = cal_df(z, R)
  d    <- nrow(Y)
  zero <- abs(as.numeric(z)) <= tol_zero
  N <- if (any(zero)) pracma::null(R[zero, , drop = FALSE]) else diag(ncol(R))
  if (is.null(N) || ncol(N) == 0)
    return(list(Q = matrix(0, d, d), df = 0))
  R_sub <- R %*% N
  R_sub[abs(R_sub) < 1e-12] <- 0
  eta <- mef_gauss_newton(Y, R_sub, Delta = Delta, maxiter = maxiter.mef, step_control = TRUE)$gamma
  Q   <- matrix(R_sub %*% eta, d, d)
  Q[zero] <- 0
  list(Q = Q, df = ncol(N))
}

fit_cal <- function(Y, Delta, R, label = "") {
  # CAL on the whole (lambda, rho_adapt) grid, refit on each support, selection by ic_select
  # of the refit.
  # OUTPUT: list(Q_cal, Q_refit, sel = selected row of table, table, gamma_first_stage)
  d   <- nrow(Y)
  RtR <- crossprod(R)
  R_sparse <- if (mean(R != 0) < 0.1) Matrix::Matrix(R, sparse = TRUE) else NULL
  N   <- d * (ncol(Y) - 1)

  t0 <- Sys.time()
  gamma_fs <- as.numeric(mef_gauss_newton(Y, R, RtR = RtR, R_sparse = R_sparse, Delta = Delta,
                                          maxiter = maxiter.mef, step_control = TRUE)$gamma)
  grid <- expand.grid(lambda = lambda_grid, rho_adapt = rho_adapt_grid, KEEP.OUT.ATTRS = FALSE)

  one <- function(g) {
    fit <- tryCatch(
      cal_mef_admm(Y, R, RtR = RtR, R_sparse = R_sparse, vec.r = 0, Delta = Delta,
                   lambda = grid$lambda[g], rho = "auto",
                   fit_adapt = gamma_fs, rho_adapt = grid$rho_adapt[g],
                   maxiter = maxiter.cal, abstol = abstol.cal, reltol = reltol.cal,
                   scale_by_n = TRUE, step_control = TRUE, sign_constraint = sign_constraint),
      error = function(e) { warning(label, " lambda ", grid$lambda[g], ": ", conditionMessage(e)); NULL })
    if (is.null(fit)) return(list(Q = NULL, Q_refit = NULL, row = NULL))
    Q   <- matrix(as.numeric(fit$z), d, d)
    ref <- refit_on_support(Y, fit$z, Delta, R)
    rss_pen <- rss_phi(Y, phi_of_Q(Q, Delta))
    rss_ref <- rss_phi(Y, phi_of_Q(ref$Q, Delta))
    list(Q = Q, Q_refit = ref$Q,
         row = data.frame(lambda = grid$lambda[g], rho_adapt = grid$rho_adapt[g],
                          edges = n_edges(Q), df = ref$df,
                          rss_cal = rss_pen, rss_refit = rss_ref,
                          ic_refit = ic_value(rss_ref, N, ref$df),
                          niter = fit$niter, converged = fit$niter < maxiter.cal))
  }

  res <- if (n_workers > 1)
    future.apply::future_lapply(seq_len(nrow(grid)), one, future.seed = TRUE,
                                future.packages = c("pracma", "Matrix", "magrittr", "dplyr", "psych"))
  else lapply(seq_len(nrow(grid)), one)

  ok  <- !vapply(res, function(r) is.null(r$row), logical(1))
  if (!any(ok)) stop(label, ": cal_mef_admm() failed on the whole grid")
  tab <- do.call(rbind, lapply(res[ok], `[[`, "row"))
  b   <- which.min(tab$ic_refit)
  sel <- tab[b, ]

  at_end <- c(lambda = sel$lambda %in% range(lambda_grid),
              rho_adapt = length(rho_adapt_grid) > 1 && sel$rho_adapt %in% range(rho_adapt_grid))
  cat(sprintf("  CAL %-9s lambda = %.3g, rho_adapt = %.3g, %d edges, df = %d  (%.0f s)%s\n",
              label, sel$lambda, sel$rho_adapt, sel$edges, sel$df,
              as.numeric(difftime(Sys.time(), t0, units = "secs")),
              if (any(at_end)) paste0("  <-- selected ", paste(names(at_end)[at_end], collapse = " and "),
                                      " at an END of its grid") else ""))
  if (!all(tab$converged))
    cat(sprintf("    %d of %d fits reached maxiter.cal\n", sum(!tab$converged), nrow(tab)))

  list(Q_cal = res[ok][[b]]$Q, Q_refit = res[ok][[b]]$Q_refit, sel = sel, table = tab,
       gamma_first_stage = gamma_fs)
}


## VAR  -------------------------------------------------------------------

fit_var_ols <- function(Y) {
  n  <- ncol(Y)
  Y1 <- Y[, -1, drop = FALSE]; Y0 <- Y[, -n, drop = FALSE]
  tcrossprod(Y1, Y0) %*% solve(tcrossprod(Y0))
}

fit_var_lasso <- function(Y, label = "") {
  # one lasso per equation (glmnet, no intercept, data already centred), own lag not penalised,
  # common lambda path; each lambda: least-squares refit of every equation on its support;
  # lambda chosen by ic_select of the refit (df = number of non-zero entries of Phi).
  # OUTPUT: list(Phi_lasso, Phi_refit, sel, table)
  d  <- nrow(Y); n <- ncol(Y)
  X  <- t(Y[, -n, drop = FALSE])                        # (n-1) x d
  Yr <- Y[, -1, drop = FALSE]
  N  <- d * (n - 1)

  lam_max <- max(sapply(1:d, function(i) max(abs(crossprod(X[, -i], Yr[i, ] - X[, i] *
                 sum(X[, i] * Yr[i, ]) / sum(X[, i]^2)))) / (n - 1)))
  lam <- exp(seq(log(lam_max), log(lam_max * 1e-3), length.out = n_lambda_var))

  B <- array(0, c(d, d, length(lam)))                   # B[i, , k] = row i of Phi at lam[k]
  for (i in 1:d) {
    pf <- rep(1, d); pf[i] <- 0
    f  <- glmnet::glmnet(X, Yr[i, ], intercept = FALSE, standardize = FALSE,
                         lambda = lam, penalty.factor = pf)
    # glmnet rescales penalty.factor to sum to d; lam is used as given, the path is the same
    # up to that factor for every equation
    cf <- as.matrix(f$beta)
    if (ncol(cf) < length(lam)) cf <- cbind(cf, cf[, rep(ncol(cf), length(lam) - ncol(cf))])
    B[i, , ] <- cf
  }

  refit <- function(Phi) {
    out <- matrix(0, d, d)
    for (i in 1:d) {
      s <- which(abs(Phi[i, ]) > tol_zero)
      if (length(s)) out[i, s] <- qr.solve(X[, s, drop = FALSE], Yr[i, ])
    }
    out
  }

  tab <- data.frame(lambda = lam, edges = NA_integer_, df = NA_integer_, ic_refit = NA_real_)
  refits <- vector("list", length(lam))
  for (k in seq_along(lam)) {
    refits[[k]] <- refit(B[, , k])
    tab$edges[k] <- n_edges(B[, , k])
    tab$df[k]    <- sum(abs(B[, , k]) > tol_zero)
    tab$ic_refit[k] <- ic_value(rss_phi(Y, refits[[k]]), N, tab$df[k])
  }
  b <- which.min(tab$ic_refit)
  cat(sprintf("  VAR-lasso %-9s lambda = %.3g, %d edges%s\n", label, lam[b], tab$edges[b],
              if (b %in% c(1, length(lam))) "  <-- selected lambda at an END of the path" else ""))
  list(Phi_lasso = B[, , b], Phi_refit = refits[[b]], sel = tab[b, ], table = tab)
}

var_generator <- function(Phi, Delta) {
  # continuous-time generator implied by a VAR(1): Q = -logm(Phi) / Delta (NA if Phi has a
  # negative real eigenvalue, i.e. no real logarithm)
  ev <- eigen(Phi, only.values = TRUE)$values
  if (any(abs(Im(ev)) < 1e-10 & Re(ev) <= 0)) return(matrix(NA_real_, nrow(Phi), ncol(Phi)))
  L <- tryCatch(expm::logm(Phi), error = function(e) NULL)
  if (is.null(L)) return(matrix(NA_real_, nrow(Phi), ncol(Phi)))
  -Re(L) / Delta
}


## static  ----------------------------------------------------------------

fit_glasso <- function(Y, label = "") {
  # graphical lasso on the sample covariance, penalty by EBIC; diagonal not penalised
  # OUTPUT: list(Theta, Sigma, pcor, sel, table)
  d <- nrow(Y); n <- ncol(Y)
  S <- tcrossprod(Y) / n
  fits <- lapply(glasso_rho_grid, function(r) glasso::glasso(S, rho = r, penalize.diagonal = FALSE))
  tab <- do.call(rbind, lapply(seq_along(fits), function(k) {
    Th <- fits[[k]]$wi
    df <- sum(abs(Th[upper.tri(Th)]) > tol_zero)
    ll <- n / 2 * (as.numeric(determinant(Th, logarithm = TRUE)$modulus) - sum(S * Th))
    data.frame(rho = glasso_rho_grid[k], edges = df,
               ebic = -2 * ll + df * log(n) + 4 * ebic_gamma * df * log(d))
  }))
  b  <- which.min(tab$ebic)
  Th <- fits[[b]]$wi
  Th <- (Th + t(Th)) / 2
  P  <- -cov2cor(Th); diag(P) <- 1
  cat(sprintf("  GLASSO %-9s rho = %.3g, %d edges%s\n", label, tab$rho[b], tab$edges[b],
              if (b %in% c(1, nrow(tab))) "  <-- selected rho at an END of the grid" else ""))
  list(Theta = Th, Sigma = fits[[b]]$w, pcor = P, sel = tab[b, ], table = tab)
}


## plots  -----------------------------------------------------------------

mat_long <- function(M, name, nodes) {
  M <- as.matrix(M)
  data.frame(NODE_I = factor(nodes[row(M)], levels = nodes),
             NODE_J = factor(nodes[col(M)], levels = nodes),
             value  = as.vector(M), estimator = name)
}


# ---- DATA --------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- function(x) file.path(out_dir, paste0(tag, "_", x))

Y_raw <- read_ts(ts_file, header = ts_header, time_in_rows = time_in_rows)
d     <- nrow(Y_raw)
nT    <- ncol(Y_raw)
nodes <- rownames(Y_raw)
Delta <- TR
cat(sprintf("\n %s: %d nodes, %d volumes, Delta = %.3g s\n", basename(ts_file), d, nT, Delta))

R <- as.matrix(build_basis_nemo(d))     # constant diagonal, constant off-diagonal row sums
cat(sprintf(" build_basis_nemo(%d): q = %d free parameters (of %d)\n", d, ncol(R), d^2))

if (n_workers > 1) future::plan(future::multisession, workers = n_workers)


# ---- (1) COMPARISON ----------------------------------------------------

cat("\n (1) COMPARISON OF THE ESTIMATORS\n")

n_train <- floor(train_frac * nT)
Y_tr <- Y_raw[, 1:n_train, drop = FALSE]
Y_te <- Y_raw[, (n_train + 1):nT, drop = FALSE]
Y_te <- standardise_by(Y_te, Y_tr, scale = standardise)   # centred always (no intercept),
Y_tr <- standardise_by(Y_tr, Y_tr, scale = standardise)   # scaled if standardise = TRUE
cat(sprintf(" training volumes 1-%d, test volumes %d-%d\n", n_train, n_train + 1, nT))

cal1  <- fit_cal(Y_tr, Delta, R, label = "(train)")
var1  <- fit_var_ols(Y_tr)
vl1   <- fit_var_lasso(Y_tr, label = "(train)")
S1    <- tcrossprod(Y_tr) / ncol(Y_tr)
gl1   <- fit_glasso(Y_tr, label = "(train)")

Phi_list <- list("CAL"             = phi_of_Q(cal1$Q_cal, Delta),
                 "CAL-refit"       = phi_of_Q(cal1$Q_refit, Delta),
                 "VAR"             = var1,
                 "VAR-lasso"       = vl1$Phi_lasso,
                 "VAR-lasso-refit" = vl1$Phi_refit)

asym <- function(A) { diag(A) <- 0; sqrt(sum((A - t(A))^2)) / sqrt(sum((A + t(A))^2)) }

rows <- lapply(names(Phi_list), function(m) {
  A <- switch(m, "CAL" = cal1$Q_cal, "CAL-refit" = cal1$Q_refit, Phi_list[[m]])
  ev <- eval_dynamic(Phi_list[[m]], Y_tr, Y_te)
  th <- if (grepl("^CAL", m)) theta_of_Q(A) else c(theta1 = NA, theta2 = NA)
  data.frame(estimator = m, type = "dynamic, directed",
             parameters = switch(m, "CAL" = cal1$sel$df, "CAL-refit" = cal1$sel$df,
                                 "VAR" = d^2, vl1$sel$df),
             edges = n_edges(A), possible_edges = d * (d - 1),
             asymmetry = asym(A),
             theta1 = th[["theta1"]], theta2 = th[["theta2"]],
             lpd = ev[["lpd"]], rmse = ev[["rmse"]])
})
rows <- c(rows, list(
  data.frame(estimator = "FC", type = "static, undirected", parameters = d * (d + 1) / 2,
             edges = n_edges(cov2cor(S1), symmetric = TRUE), possible_edges = d * (d - 1) / 2,
             asymmetry = 0, theta1 = NA, theta2 = NA,
             lpd = eval_static(S1, Y_te)[["lpd"]], rmse = eval_static(S1, Y_te)[["rmse"]]),
  data.frame(estimator = "GLASSO", type = "static, undirected", parameters = d + gl1$sel$edges,
             edges = gl1$sel$edges, possible_edges = d * (d - 1) / 2,
             asymmetry = 0, theta1 = NA, theta2 = NA,
             lpd = eval_static(gl1$Sigma, Y_te)[["lpd"]], rmse = eval_static(gl1$Sigma, Y_te)[["rmse"]])))
tab1 <- do.call(rbind, rows)
tab1$lpd_vs_FC <- tab1$lpd - tab1$lpd[tab1$estimator == "FC"]
# parameters: free parameters of the mean / covariance model (CAL: df of the refit, i.e. q minus
#   the constraints set by the zeros; VAR-lasso: non-zero entries of Phi; GLASSO: diagonal +
#   edges). The innovation covariance of the dynamic models is not counted.
# asymmetry: ||A - A'|| / ||A + A'|| on the off-diagonal (0 = symmetric); A = Q or Phi.

write.csv(tab1, out_file("1_comparison.csv"), row.names = FALSE)
cat("\n"); print(format(tab1, digits = 3), row.names = FALSE)

## figure: one panel per estimator, each scaled by its largest |off-diagonal entry|
mats <- list("CAL-refit: -Q (1/s)"        = -cal1$Q_refit,
             "VAR: Phi"                   = var1,
             "VAR-lasso-refit: Phi"       = vl1$Phi_refit,
             "FC: correlation"            = cov2cor(S1),
             "GLASSO: partial correlation" = gl1$pcor)
df1 <- do.call(rbind, lapply(names(mats), function(m) {
  M <- mats[[m]]
  diag(M) <- NA
  M[!is.na(M) & abs(M) <= tol_zero] <- NA          # not an edge: grey
  M <- M / max(abs(M), na.rm = TRUE)
  ne <- if (isSymmetric(unname(M))) sum(!is.na(M[upper.tri(M)])) else sum(!is.na(M))
  mat_long(M, sprintf("%s\n%d edges", m, ne), nodes)
}))
df1$estimator <- factor(df1$estimator, levels = unique(df1$estimator))

p1 <- ggplot(df1, aes(NODE_J, NODE_I, fill = value)) +
  geom_tile() +
  facet_wrap(~ estimator, nrow = 1) +
  scale_y_discrete(limits = rev(nodes)) +
  scale_fill_gradient2(name = "entry / max|entry|", low = "blue", mid = "white", high = "red",
                       midpoint = 0, limits = c(-1, 1), na.value = "grey85") +
  coord_fixed() +
  labs(title = sprintf("Subject %s, %s: training volumes 1-%d, Delta = %.2f s", subject, session, n_train, Delta),
       subtitle = "Entry (i, j): effect of node j on node i (FC, GLASSO: symmetric). Grey: diagonal or no edge.",
       x = "j", y = "i") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
        axis.text.y = element_text(size = 5),
        strip.text = element_text(size = 7),
        legend.position = "bottom")
ggsave(out_file("1_matrices.pdf"), p1, width = 16, height = 5.2)

saveRDS(list(nodes = nodes, Delta = Delta, n_train = n_train,
             Q_cal = cal1$Q_cal, Q_cal_refit = cal1$Q_refit, cal_selection = cal1$table,
             Phi_var = var1, Phi_var_lasso = vl1$Phi_lasso, Phi_var_lasso_refit = vl1$Phi_refit,
             var_lasso_selection = vl1$table,
             fc = cov2cor(S1), glasso_pcor = gl1$pcor, glasso_selection = gl1$table,
             table = tab1),
        out_file("1_matrices.rds"))


# ---- (2) DELTA-INVARIANCE ----------------------------------------------

cat("\n (2) DELTA-INVARIANCE CHECK\n")

Y_all <- standardise_by(Y_raw, Y_raw, scale = standardise)
series <- list("Delta"    = list(Y = Y_all,                            Delta = Delta),
               "2Delta.a" = list(Y = Y_all[, seq(1, nT, by = 2)],      Delta = 2 * Delta),
               "2Delta.b" = list(Y = Y_all[, seq(2, nT, by = 2)],      Delta = 2 * Delta))

fits2 <- lapply(names(series), function(s) {
  Ys <- series[[s]]$Y; Ds <- series[[s]]$Delta
  cal <- fit_cal(Ys, Ds, R, label = s)
  var <- fit_var_ols(Ys)
  vl  <- fit_var_lasso(Ys, label = s)
  gl  <- fit_glasso(Ys, label = s)
  list(Delta = Ds, n = ncol(Ys),
       "CAL: Q"                 = cal$Q_cal,
       "CAL-refit: Q"           = cal$Q_refit,
       "VAR: Phi"               = var,
       "VAR: -logm(Phi)/Delta"  = var_generator(var, Ds),
       "VAR-lasso-refit: Phi"   = vl$Phi_refit,
       "GLASSO: partial corr."  = gl$pcor,
       cal_sel = cal$sel, var_lasso_sel = vl$sel, glasso_sel = gl$sel)
})
names(fits2) <- names(series)

est2 <- c("CAL: Q", "CAL-refit: Q", "VAR: Phi", "VAR: -logm(Phi)/Delta",
          "VAR-lasso-refit: Phi", "GLASSO: partial corr.")
sparse2 <- c("CAL: Q", "CAL-refit: Q", "VAR-lasso-refit: Phi", "GLASSO: partial corr.")

compare_pair <- function(A, B, sparse, symmetric) {
  keep <- if (symmetric) upper.tri(A) else row(A) != col(A)
  a <- A[keep]; b <- B[keep]
  c(jaccard   = if (sparse) jaccard_offd(A, B, symmetric = symmetric) else NA_real_,
    cor_offd  = if (any(is.na(c(a, b))) || sd(a) == 0 || sd(b) == 0) NA_real_ else cor(a, b),
    reldiff_offd = sqrt(sum((a - b)^2)) / sqrt((sum(a^2) + sum(b^2)) / 2),
    mean_diag_1 = mean(diag(A)), mean_diag_2 = mean(diag(B)))
}

pairs2 <- list(c("Delta", "2Delta.a"), c("2Delta.a", "2Delta.b"))
tab2 <- do.call(rbind, lapply(est2, function(m) do.call(rbind, lapply(pairs2, function(pp) {
  A <- fits2[[pp[1]]][[m]]; B <- fits2[[pp[2]]][[m]]
  sym <- grepl("^GLASSO", m)
  cp <- compare_pair(A, B, sparse = m %in% sparse2, symmetric = sym)
  data.frame(estimator = m, pair = paste(pp, collapse = " vs "),
             edges_1 = if (m %in% sparse2) n_edges(A, symmetric = sym) else NA,
             edges_2 = if (m %in% sparse2) n_edges(B, symmetric = sym) else NA,
             t(cp), check.names = FALSE)
}))))
# VAR: Phi(2 Delta) against Phi(Delta)^2 (what a VAR(1) at Delta implies for 2 Delta)
P1 <- fits2[["Delta"]][["VAR: Phi"]]
cp <- compare_pair(P1 %*% P1, fits2[["2Delta.a"]][["VAR: Phi"]], sparse = FALSE, symmetric = FALSE)
tab2 <- rbind(tab2, data.frame(estimator = "VAR: Phi(Delta)^2", pair = "Delta vs 2Delta.a",
                               edges_1 = NA, edges_2 = NA, t(cp), check.names = FALSE))
# jaccard: off-diagonal support (upper triangle for GLASSO); cor_offd, reldiff_offd: correlation
# and relative difference ||A - B|| / rms(||A||, ||B||) of the off-diagonal entries;
# mean_diag_1/2: mean diagonal entry of each fit (CAL: momentum effect theta2; VAR: mean of
# diag(Phi), which depends on Delta).

write.csv(tab2, out_file("2_invariance.csv"), row.names = FALSE)
cat("\n"); print(format(tab2, digits = 3), row.names = FALSE)

theta2_tab <- do.call(rbind, lapply(names(fits2), function(s) {
  data.frame(series = s, Delta = fits2[[s]]$Delta, n = fits2[[s]]$n,
             estimator = c("CAL", "CAL-refit"),
             rbind(theta_of_Q(fits2[[s]][["CAL: Q"]]), theta_of_Q(fits2[[s]][["CAL-refit: Q"]])),
             lambda = fits2[[s]]$cal_sel$lambda, rho_adapt = fits2[[s]]$cal_sel$rho_adapt,
             edges = fits2[[s]]$cal_sel$edges)
}))
write.csv(theta2_tab, out_file("2_invariance_theta.csv"), row.names = FALSE)
cat("\n network (theta1) and momentum (theta2) effects of CAL, in 1/s\n")
print(format(theta2_tab, digits = 3), row.names = FALSE)

## figure: off-diagonal entries, Delta (x) against 2 Delta (y), and the baseline 2Delta.a vs 2Delta.b
# drawn with the sign of Phi (positive = j increases i): -Q for CAL, logm(Phi)/Delta for the VAR generator
fig_est  <- c("CAL-refit: Q" = "CAL-refit: -Q (1/s)",
              "VAR: Phi" = "VAR: Phi",
              "VAR: -logm(Phi)/Delta" = "VAR: logm(Phi)/Delta (1/s)")
fig_sign <- c("CAL-refit: Q" = -1, "VAR: Phi" = 1, "VAR: -logm(Phi)/Delta" = -1)
df2 <- do.call(rbind, lapply(names(fig_est), function(m) do.call(rbind, lapply(pairs2, function(pp) {
  A <- fig_sign[[m]] * fits2[[pp[1]]][[m]]
  B <- fig_sign[[m]] * fits2[[pp[2]]][[m]]
  sel <- if (m == "CAL-refit: Q")
    factor(1 + (abs(offd(A)) > tol_zero) + (abs(offd(B)) > tol_zero),
           levels = 1:3, labels = c("in neither", "in one", "in both")) else factor("in both")
  data.frame(estimator = fig_est[[m]], pair = paste(pp, collapse = " vs "),
             x = offd(A), y = offd(B), support = sel)
}))))
df2$estimator <- factor(df2$estimator, levels = fig_est)
df2$pair <- factor(df2$pair, levels = sapply(pairs2, paste, collapse = " vs "),
                   labels = c("x: Delta, y: 2 Delta (odd volumes)",
                              "x: 2 Delta (odd), y: 2 Delta (even): baseline"))

p2 <- ggplot(df2, aes(x, y)) +
  geom_blank(data = transform(df2, x = y, y = x)) +       # same range on both axes of a panel
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = 2) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(aes(colour = support), size = 1.1, alpha = 0.8) +
  facet_grid(pair ~ estimator, scales = "free") +
  scale_colour_manual(values = c("in neither" = "grey70", "in one" = "darkgoldenrod3",
                                 "in both" = "cadetblue4"), name = "edge") +
  labs(title = sprintf("Subject %s, %s: off-diagonal entries fitted at two sampling intervals", subject, session),
       subtitle = sprintf("Delta = %.2f s. A Delta-invariant estimator lies on the dashed line in both rows.", Delta),
       x = NULL, y = NULL) +
  theme_bw() + theme(strip.text = element_text(size = 8))
ggsave(out_file("2_invariance.pdf"), p2, width = 11, height = 7)

saveRDS(fits2, out_file("2_fits.rds"))

if (n_workers > 1) future::plan(future::sequential)

cat("\n Outputs in", out_dir, ":\n")
cat(paste0("   ", basename(list.files(out_dir, pattern = paste0("^", tag, "_"))), collapse = "\n"), "\n")
