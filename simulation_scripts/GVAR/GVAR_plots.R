# summary tables and plots of constrained GVAR fits --- Monte Carlo replicates
#
# Reads the files <out_path>/<fit_tag>.rds written by GVAR_fit.R, one per estimator
#   "LS"     unconstrained least squares
#   "CLS"    constrained least squares
#   "lasso"  unconstrained lasso (glmnet, blocked CV)
#   "CALcv"  constrained adaptive lasso (future CV + refit)
# for the current n.obs.stima and Bstima (and, for "CALcv", the current CAL settings);
# estimators without a results file are skipped. Same layout and plots as cGrOU_plot.R, with
# the estimators in place of the grid points. Writes
#   <out_path>/<summary_tag>_summary.csv     one row per estimator
#   <out_path>/<summary_tag>_time.csv        elapsed time per replicate, per estimator
#   <out_path>/<cal_tag>_selected.csv        "CALcv": selected (lambda, rho_adapt)
#   <out_path>/<cal_tag>_cv.csv              "CALcv": CV error over the grid, averaged over replicates
#   <out_path>/<lasso_tag>_selected.csv      "lasso": selected lambda (summary over replicates)
#   <out_path>/plots/<fit_tag>_*.pdf         per estimator: gammahat, thetahat, zeroes
#   <out_path>/plots/<summary_tag>_compare_*.pdf   all estimators together
#
# For the unconstrained estimators (LS, lasso), gammahat is the projection of kappahat on the
# constrained space, (R'R)^{-1} R' kappahat: it is what the plots and mean.mse.gamma use.
# thetahat (network, momentum) is computed from Qhat by mat_to_par(): exact for the
# constrained estimators, the average diagonal / off-diagonal row sum for the unconstrained ones.

library(here)
library(ggplot2)

source(here::here("functions/CAL_LS_functions.R"))
source(here::here("functions/GVAR_functions.R"))                 # pmat2_zeroes, mat_to_par, gvar_fit_tag
source(here::here("functions/GrOU_functions_reorganized.R"))     # support_recovery_rates
source(here::here("functions/GrOU_plots.R"))                     # grou_summary, box_gammahat, box_gammahat_lambda


# setting -----------------------------------------------------------------

if (!exists("nT")) nT <- 10000
if (!exists("d"))  d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- "s88"   # which network with d nodes, see GVAR_main.R
if (!exists("out_path"))
  out_path <- here::here("results", "GVAR",
                         paste0("nodes", d, "_", graph_tag),
                         paste0("nT", nT))

## load setting info: nT, d, W, graph_tag, theta0, Q, R, gamma0, q, sigmaeps
load(file.path(out_path, "setting_info.RData"))

## which fits: same settings (and same defaults) as GVAR_fit.R
if (!exists("B"))                 B                 <- 10
if (!exists("Bstima"))            Bstima            <- B
if (!exists("n.obs.stima"))       n.obs.stima       <- nT

if (!exists("plot_estimators"))   plot_estimators   <- c("LS", "CLS", "lasso", "CALcv")

if (!exists("log10_lambda_grid")) log10_lambda_grid <- seq(-1, 4, length.out = 11)
if (!exists("rho_adapt_grid"))    rho_adapt_grid    <- c(0.5, 1, 2)
if (!exists("adapt_weights"))     adapt_weights     <- "ls"
if (!exists("sign_constraint"))   sign_constraint   <- "none"
if (!exists("admm_solver"))       admm_solver       <- "weighted"

# same grids as in GVAR_fit.R (that is how they enter the file name)
log10_lambda_grid.plot <- sort(unique(log10_lambda_grid))
rho_adapt_grid.plot    <- if (adapt_weights == "none") 0 else sort(unique(rho_adapt_grid))

fit_tag_of <- function(estimator)
  gvar_fit_tag(estimator, Bstima, n.obs.stima, adapt_weights,
               log10_lambda_grid.plot, rho_adapt_grid.plot, sign_constraint, admm_solver)

# tag of the files with all estimators together: the CAL settings are part of it
summary_tag <- sub("_CALcv", "", fit_tag_of("CALcv"))

plots_path <- file.path(out_path, "plots")
dir.create(plots_path, recursive = TRUE, showWarnings = FALSE)

estimator_label <- function(estimator) switch(estimator,
  LS    = "LS",
  CLS   = "constrained LS",
  lasso = "lasso - CV",
  CALcv = paste0(switch(adapt_weights, ls = "CAL", gamma0 = "CAL (oracle weights)",
                        none = "constrained lasso"),
                 " - CV",
                 if (sign_constraint == "nonneg") " (Q >= 0)" else ""))

# box_gammahat() / box_gammahat_lambda() (GrOU_plots.R) write "Delta = .. s" in the subtitle,
# which has no meaning for a VAR: replaced by the same subtitle without it
gvar_subtitle <- function(n.rep)
  paste0("n.obs = ", n.obs.stima, strrep(" ", 5), "n.rep = ", n.rep)


# load the fits -------------------------------------------------------------

fits <- list()
for (est in plot_estimators) {
  f <- file.path(out_path, paste0(fit_tag_of(est), ".rds"))
  if (file.exists(f)) fits[[est]] <- readRDS(f)
  else cat("\n No results for", est, "-- skipped:", basename(f), "\n")
}
if (length(fits) == 0)
  stop("No results file found in ", out_path, " for n.obs.stima = ", n.obs.stima,
       ", Bstima = ", Bstima, ". Run GVAR_fit.R first, with the same settings.")

cat("\n ================ results: ", summary_tag, " ================\n")


# one estimator at a time -----------------------------------------------------

summary_rows <- list()
gammahat_all <- list()      # [ q x Bstima ] per estimator, for the comparison plots
theta_all    <- list()      # [ 2 x Bstima ] per estimator
sqerr_all    <- list()      # [ Bstima ]     ||kappahat - vec(Q)||^2 per estimator

for (est in names(fits)) {

  fit_res  <- fits[[est]]
  kappahat <- fit_res$kappahat                                        # [ d^2 x B ]
  gammahat <- if (!is.null(fit_res$gammahat)) fit_res$gammahat        # [ q x B ]
              else solve(crossprod(R), crossprod(R, kappahat))        # projection on span(R)
  gammahat <- matrix(gammahat, ncol = Bstima)

  # replicates whose fit failed are stored as NA by GVAR_fit.R
  ok <- colSums(is.na(gammahat)) == 0 & colSums(is.na(kappahat)) == 0
  if (!any(ok)) {
    warning("no valid fit for ", est, " -- skipped")
    next
  }
  gammahat <- gammahat[, ok, drop = FALSE]
  kappahat <- kappahat[, ok, drop = FALSE]
  B_ok     <- sum(ok)

  main_g <- estimator_label(est)
  cat("\n ---------------- ", main_g, " ----------------")

  ## results summary -------------------------------------------------------
  summ <- grou_summary(gammahat, gamma0, kappahat, Q, theta0, R, nT = n.obs.stima)

  theta_df <- summ$theta_df
  colnames(theta_df) <- c("network", "momentum")

  theta_all[[est]]    <- matrix(NA_real_, 2, Bstima); theta_all[[est]][, ok] <- t(theta_df)
  gammahat_all[[est]] <- matrix(NA_real_, q, Bstima); gammahat_all[[est]][, ok] <- gammahat
  sqerr_all[[est]]    <- rep(NA_real_, Bstima)
  sqerr_all[[est]][ok] <- colSums((kappahat - c(Q))^2)

  ## support recovery -------------------------------------------------------
  # exact zeros: LS and CLS never set an entry to 0; the lasso and CALcv do
  supp <- support_recovery_rates(c(Q), kappahat)

  ## ADMM checks (CALcv) --------------------------------------------------------
  niter_g <- if (!is.null(fit_res$niter)) fit_res$niter[ok] else NA_real_

  summary_rows[[est]] <- data.frame(
    estimator     = est,
    adapt_weights = if (est == "CALcv") adapt_weights else NA_character_,
    sign_constraint = if (est == "CALcv") sign_constraint else NA_character_,
    n.obs         = n.obs.stima,
    n.rep         = B_ok,
    t(summ$bias_mse),                                  # bias/mse theta1 (network), theta2 (momentum), mean.mse.gamma
    mean.mse.kappa        = mean(colSums((kappahat - c(Q))^2)),
    prop.support.kept     = supp$mean_prop_support_included,  # avg share of true non-zeros estimated non-zero
    prop.zeros.found      = supp$mean_prop_zero_included,     # avg share of true zeros estimated zero
    prop.rep.support.kept = supp$prop_is_support_included,    # share of replicates keeping ALL true non-zeros
    prop.rep.zeros.found  = supp$prop_is_zero_included,       # share of replicates finding ALL true zeros
    mean.niter            = mean(niter_g),                    # CALcv: ADMM iterations of the final fit
    prop.maxiter          = if (est == "CALcv") mean(niter_g >= fit_res$meta$maxiter.cal) else NA_real_,
    time.avg              = fit_res$time_avg,                 # sec per replicate (CV included)
    row.names = NULL
  )

  ## boxplot gammahat -------------------------------------------------------
  gammahat_t <- t(gammahat)
  colnames(gammahat_t) <- paste0("V", seq_len(q))
  box_gammhat_obj <- box_gammahat(gammahat_t, gamma0, NA, n.obs.stima,
                                  title = paste0("Boxplot gammahat - ", main_g,
                                                 if (is.null(fit_res$gammahat)) " (projection on span(R))")) +
    labs(subtitle = gvar_subtitle(B_ok))
  # print(box_gammhat_obj)
  ggsave(file.path(plots_path, paste0(fit_tag_of(est), "_boxplot_gammahat.pdf")),
         plot = box_gammhat_obj, width = 12, height = 6)

  ## boxplots theta ----------------------------------------------------------
  # all parameters in one plot, consistent with gammahat
  box_thetahat_obj <- box_gammahat(theta_df, theta0, NA, n.obs.stima,
                                   title = paste0("Boxplot thetahat - ", main_g)) +
    labs(subtitle = gvar_subtitle(B_ok))
  # print(box_thetahat_obj)
  ggsave(file.path(plots_path, paste0(fit_tag_of(est), "_boxplot_thetahat.pdf")),
         plot = box_thetahat_obj, width = 12, height = 6)

  ## zeroes ------------------------------------------------------------------
  # only for the estimators that set entries exactly to zero
  if (est %in% c("lasso", "CALcv")) {
    Qhat <- sapply(1:B_ok, function(i) matrix(kappahat[, i], nrow = d), simplify = "array")
    diamont_zeroes <- pmat2_zeroes(Qhat, mat0 = Q, main = paste0("Proportion of zeroes - ", main_g))
    # diamont_zeroes
    ggsave(file.path(plots_path, paste0(fit_tag_of(est), "_diamont_zeroes.pdf")),
           plot = diamont_zeroes, width = 12, height = 12)
  }
}


# summary table -----------------------------------------------------------

summary_tab <- do.call(rbind, summary_rows)

cat("\n\n ---------------- summary ----------------\n")
print(summary_tab, digits = 4, row.names = FALSE)

write.csv(summary_tab, file.path(out_path, paste0(summary_tag, "_summary.csv")), row.names = FALSE)


### elapsed time ---------------------------------------------------
# per replicate, as measured by run_mc_fits() on the worker; for CALcv also split into CV and final fit

time_tab <- do.call(rbind, lapply(names(fits), function(est) {
  fr <- fits[[est]]
  data.frame(estimator    = est,
             mean.sec     = mean(fr$times, na.rm = TRUE),
             median.sec   = median(fr$times, na.rm = TRUE),
             max.sec      = max(fr$times, na.rm = TRUE),
             mean.cv.sec  = if (!is.null(fr$elapsed_cv))  mean(fr$elapsed_cv,  na.rm = TRUE) else NA_real_,
             mean.fit.sec = if (!is.null(fr$elapsed_fit)) mean(fr$elapsed_fit, na.rm = TRUE) else NA_real_,
             total.sec    = fr$meta$elapsed_total,          # wall clock, all replicates
             n.workers    = fr$meta$n_workers)
}))
cat("\n Elapsed time per replicate (sec; CALcv and lasso: CV + final fit):\n")
print(time_tab, digits = 3, row.names = FALSE)
write.csv(time_tab, file.path(out_path, paste0(summary_tag, "_time.csv")), row.names = FALSE)

n_failed <- sapply(fits, function(fr) sum(is.na(fr$kappahat[1, ])))
if (any(n_failed > 0)) {
  cat("\n Failed fits (stored as NA):\n")
  print(n_failed[n_failed > 0])
}


# selected hyperparameters -------------------------------------------------------

## CALcv: selected (lambda, rho_adapt) -------------------------------------------
if (!is.null(fits$CALcv)) {
  fr <- fits$CALcv
  selected <- list(lambda = signif(fr$best_lambda, 4))
  if (adapt_weights != "none") selected$rho_adapt <- fr$best_rho_adapt
  selected_tab <- as.data.frame(table(selected), responseName = "n.rep", stringsAsFactors = FALSE)
  selected_tab <- selected_tab[selected_tab$n.rep > 0, ]
  cat("\n CALcv - selected (lambda, rho_adapt) across replicates:\n")
  print(selected_tab, row.names = FALSE)
  write.csv(selected_tab, file.path(out_path, paste0(fit_tag_of("CALcv"), "_selected.csv")), row.names = FALSE)

  edge <- fr$best_lambda %in% range(10^log10_lambda_grid.plot)
  if (any(edge, na.rm = TRUE))
    cat("\n NB: the selected lambda is at an end of the grid in", sum(edge, na.rm = TRUE),
        "replicate(s): consider widening log10_lambda_grid.\n")

  ## CV error over the grid ----------------------------------------------------
  # one row per (lambda, rho_adapt), averaged over the replicates:
  #   delta.cv   : mean CV error minus the smallest mean CV error of the same replicate (0 = selected)
  #   n.selected : number of replicates in which this pair was selected
  cv_list <- lapply(fr$fits, function(x) x$cv$summary)
  cv_list <- cv_list[!vapply(cv_list, is.null, logical(1))]
  if (length(cv_list) > 0) {
    cv_all <- do.call(rbind, lapply(cv_list, function(s) {
      s$delta.cv <- s$mean_error - min(s$mean_error, na.rm = TRUE)
      s$selected <- seq_len(nrow(s)) == which.min(s$mean_error)
      s
    }))
    cv_tab <- do.call(rbind, lapply(split(cv_all, list(cv_all$lambda, cv_all$rho_adapt), drop = TRUE),
                                    function(s) data.frame(
                                      lambda          = s$lambda[1],
                                      rho_adapt       = s$rho_adapt[1],
                                      n.selected      = sum(s$selected),
                                      mean.cv.error   = mean(s$mean_error, na.rm = TRUE),
                                      mean.delta.cv   = mean(s$delta.cv, na.rm = TRUE),
                                      mean.se.cv      = mean(s$se_error, na.rm = TRUE))))
    cv_tab <- cv_tab[order(cv_tab$rho_adapt, cv_tab$lambda), ]
    rownames(cv_tab) <- NULL
    if (adapt_weights == "none") cv_tab$rho_adapt <- NULL
    cat("\n CALcv - CV error over the grid, averaged over replicates:\n")
    print(cv_tab, digits = 4, row.names = FALSE)
    write.csv(cv_tab, file.path(out_path, paste0(fit_tag_of("CALcv"), "_cv.csv")), row.names = FALSE)

    ## CV curves: mean CV error against lambda, one line per rho_adapt ------------
    cv_plot_df <- cv_tab
    if (is.null(cv_plot_df$rho_adapt)) cv_plot_df$rho_adapt <- 0
    cv_plot_df$rho_adapt <- factor(cv_plot_df$rho_adapt)
    obj_cv_curve <- ggplot(cv_plot_df, aes(x = lambda, y = mean.cv.error,
                                           colour = rho_adapt, group = rho_adapt)) +
      geom_line(linewidth = 0.6) +
      geom_point(aes(size = n.selected), alpha = 0.7) +
      scale_x_log10() +
      scale_size_area(max_size = 6, name = "n. replicates\nselected") +
      scale_colour_manual(values = c("cadetblue4", "darkgoldenrod3", "deeppink4", "gray40",
                                     "darkseagreen4")[seq_along(levels(cv_plot_df$rho_adapt))],
                          name = expression(rho[adapt])) +
      xlab(expression(lambda)) + ylab("mean CV error") +
      ggtitle(paste0("CV error over the grid - ", estimator_label("CALcv")),
              sub = gvar_subtitle(length(cv_list))) +
      theme_bw()
    # print(obj_cv_curve)
    ggsave(file.path(plots_path, paste0(fit_tag_of("CALcv"), "_cv_curve.pdf")),
           plot = obj_cv_curve, width = 8, height = 5)
  }
}

## lasso: selected lambda ---------------------------------------------------------
if (!is.null(fits$lasso)) {
  fr <- fits$lasso
  lasso_sel <- data.frame(stat = c("min", "median", "max"),
                          lambda.min = as.numeric(quantile(fr$best_lambda, c(0, .5, 1), na.rm = TRUE)),
                          lambda.1se = as.numeric(quantile(fr$lambda_1se,  c(0, .5, 1), na.rm = TRUE)))
  cat("\n lasso - selected lambda across replicates (glmnet scale):\n")
  print(lasso_sel, digits = 4, row.names = FALSE)
  write.csv(lasso_sel, file.path(out_path, paste0(fit_tag_of("lasso"), "_selected.csv")), row.names = FALSE)
}


# boxplots to compare the estimators ------------------------------------------------
# the counterpart of the "across the grid" plots of cGrOU_plot.R: one box per estimator

est_ok <- names(theta_all)
if (length(est_ok) > 1) {

  est_labels <- vapply(est_ok, estimator_label, character(1))

  ## boxplots theta ----------------------------------------------------------
  theta_arr <- simplify2array(theta_all)                          # [ 2 x Bstima x n.est ]
  dimnames(theta_arr)[[1]] <- c("network", "momentum")
  obj_box_thetahat_cmp <-
    box_gammahat_lambda(theta_arr, theta0, lambda_values = est_labels,
                        sampled_interval = NA, n.obs = n.obs.stima,
                        title = "Effects across estimators") +
    labs(subtitle = gvar_subtitle(Bstima)) +
    xlab(NULL)
  # print(obj_box_thetahat_cmp)
  ggsave(file.path(plots_path, paste0(summary_tag, "_compare_boxplot_thetahat.pdf")),
         plot = obj_box_thetahat_cmp, width = max(8, 2 * length(est_ok)), height = 6)

  ## boxplots squared error of vec(Q) -----------------------------------------
  # same style, without the true value (it would be 0)
  sqerr_df <- data.frame(
    estimator = factor(rep(est_labels, each = Bstima), levels = est_labels),
    value     = unlist(sqerr_all))
  obj_box_sqerr <- ggplot(sqerr_df, aes(x = estimator, y = value)) +
    geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.5, outlier.size = 3) +
    stat_summary(aes(fill = "Mean"), fun = mean, geom = "point", shape = 21, size = 4, alpha = 0.7) +
    scale_fill_manual(values = c("Mean" = "darkgoldenrod3"), name = "Legend") +
    ggtitle("Squared error of Qhat across estimators", sub = gvar_subtitle(Bstima)) +
    xlab(NULL) + ylab(expression("||" * hat(kappa) - kappa[0] * "||"^2)) +
    theme_bw()
  # print(obj_box_sqerr)
  ggsave(file.path(plots_path, paste0(summary_tag, "_compare_boxplot_sqerr_kappa.pdf")),
         plot = obj_box_sqerr, width = max(8, 2 * length(est_ok)), height = 6)

  ## boxplots gammahat -------------------------------------------------------
  # one facet per component of gamma: only readable for small q (e.g. known graph, q = 2)
  if (q <= 30) {
    gammahat_arr <- simplify2array(gammahat_all)                  # [ q x Bstima x n.est ]
    obj_box_gammahat_cmp <-
      box_gammahat_lambda(gammahat_arr, gamma0, lambda_values = est_labels,
                          sampled_interval = NA, n.obs = n.obs.stima,
                          title = "Gamma-hat across estimators") +
      labs(subtitle = gvar_subtitle(Bstima)) +
      xlab(NULL)
    # print(obj_box_gammahat_cmp)
    ggsave(file.path(plots_path, paste0(summary_tag, "_compare_boxplot_gammahat.pdf")),
           plot = obj_box_gammahat_cmp, width = 16, height = 12)
  }
}
