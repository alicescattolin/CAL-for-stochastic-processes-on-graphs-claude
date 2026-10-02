library(dplyr)
library(tidyr)
library(ggplot2)


# extract results from gammahat
grou_summary = function(gammahat, gamma0, kappahat, Q, theta0, R, nT = "?"){

  d = sqrt(nrow(R))
  q = nrow(gammahat)
  B = ncol(gammahat)
  
  cat("\n Number of nodes: ", d)
  cat("\n Number of observed time points: ", nT)
  cat("\n Number of unconstrained parameters: ", q)
  cat("\n Number of MonteCarlo replicates: ", B)
  
  
  params = list()
  theta_df = matrix(NA, nrow = B, ncol=2)
  for(i in 1:B){
    params[[i]] = mat_to_par(matrix(kappahat[,i], ncol=d))
    theta_df[i,1] = params[[i]]$theta1
    theta_df[i,2] = params[[i]]$theta2
  }
  
  # bias and mse
  bias_mse = c(
    bias.theta1     = mean(theta_df[,1] - theta0[1]),
    mse.theta1      = mean((theta_df[,1] - theta0[1])^2),
    bias.theta2     = mean(theta_df[,2] - theta0[2]),
    mse.theta2      = mean((theta_df[,2] - theta0[2])^2),
    mean.mse.gamma  = mean(sapply(1:B, function(i) sum((gammahat[,i] - gamma0)^2)))
  )
  cat("\n")
  print(bias_mse)
  cat("\n")
 
  return(list(d=d, nT=nT, q=q, B=B, kappahat = kappahat,
              theta_df = theta_df, bias_mse = bias_mse)) 
}


# boxplot thetahat

box_thetahat <- function(df, truetheta, sigma, sampled_interval, n.obs, ylim_){
  
  # *df*   
  # *truetheta*
  # *ylim_* : list [ylim_theta1, ylim_theta2]
  
  par.names = c("theta1", "theta2")
  colnames(df) <- par.names
  
  #boxplot theta1
  p1 <- as_tibble(df) %>% 
    ggplot(aes(x = "", y = theta1)) +
    geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.75, outlier.size=3) +
    geom_hline(aes( yintercept = truetheta[1], col = "True value"),
               linetype = "dashed", linewidth = 1.2) +
    stat_summary(aes(col = "Mean"), fun="mean", geom="point", shape=22, size=5, fill = "darkgoldenrod2") +
    xlab(" ") +
    ylim(ylim_[[1]]) +
    ggtitle("Boxplot theta1",
            sub = paste0("sigma = ", sigma, strrep(" ", 5),
                         "n.iter = ", nrow(df), strrep(" ", 5),
                         "Delta = ", sampled_interval, "s", strrep(" ", 5),
                         "n.obs = ", n.obs ) %>% as.character()) +
    scale_colour_manual(values = c("True value" = "deeppink4",
                                   "Mean" = "darkgoldenrod3"),
                        name = "Legend") +
    theme_bw() +
    theme(plot.title = element_text(size = 28), 
          plot.subtitle = element_text(size = 18),
          axis.text=element_text(size=22),
          axis.title=element_text(size=24),
          legend.text = element_text(size=18, face = "italic"),
          legend.title = element_text(size=22, face = "italic"))
  
  
  # boxplot theta2
  p2 <- as_tibble(df) %>% 
    ggplot(aes(x = "", y = theta2)) +
    geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.75, outlier.size=3) +
    geom_hline(aes(yintercept = truetheta[2], col = "True value"),
               linetype = "dashed", linewidth = 1.2) +
    stat_summary(aes(col = "Mean"), fun="mean", geom="point", shape=22, size=5, fill = "darkgoldenrod2") +
    xlab(" ") +
    ylim(ylim_[[2]]) +
    ggtitle("Boxplot theta2",
            sub = paste0("sigma = ", sigma, strrep(" ", 5),
                         "n.iter = ", nrow(df), strrep(" ", 5),
                         "Delta = ", sampled_interval, "s", strrep(" ", 5),
                         "n.obs = ", n.obs) %>% as.character()) +
    scale_colour_manual(values = c("True value" = "deeppink4",
                                   "Mean" = "darkgoldenrod3"),
                        name = "Legend") +
    theme_bw() +
    theme(plot.title = element_text(size = 28), 
          plot.subtitle = element_text(size = 18),
          axis.text=element_text(size=22),
          axis.title=element_text(size=24),
          legend.text = element_text(size=18, face = "italic"),
          legend.title = element_text(size=22, face = "italic"))
  
  return(list(box1 = p1, box2 = p2))
}


box_gammahat <- function(df.gammahat, gamma0, sampled_interval, n.obs,
                         title = NULL, ylim_ = NULL){
  
  # *df*   
  # *truetheta*
  # *ylim_* : list [ylim_theta1, ylim_theta2]
  
  q <- ncol(df.gammahat)
  rep <- nrow(df.gammahat)
  
  if(is.null(colnames(df.gammahat)))
    var_names = paste0("V", 1:q)
  else
    var_names = colnames(df.gammahat)
  
  df_long <- as_tibble(df.gammahat) |>
    pivot_longer(
      cols = everything(),
      names_to = "variable",
      values_to = "value"
    )
  
  df_long$variable <- factor(
    df_long$variable,
    levels = var_names
  )
  
  gamma0_df <- data.frame(
    variable = var_names,
    gamma0 = as.numeric(gamma0)
  )
  
  if(is.null(title))
    title = "Boxplot"
  
  p <- ggplot(df_long, aes(x = variable, y = value)) +
    geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2, linewidth = 0.5, outlier.size=3) +
    geom_point(
      data = gamma0_df,
      aes(x = variable, y = gamma0, fill="True"),
      shape = 22,
      size = 5
      ) +
    stat_summary( aes(fill = "Mean"),
      fun = mean,
      geom = "point",
      shape = 21,
      size = 4,
      alpha = 0.7
    ) +
    ggtitle(title,
            sub = paste0("Delta = ", sampled_interval, "s", strrep(" ", 5),
                         "n.obs = ", n.obs %>% as.character(), strrep(" ", 5),
                         "n.rep = ", rep)) +
    scale_fill_manual(values = c("True" = "deeppink4",
                                   "Mean" = "darkgoldenrod3"),
                        name = "Legend") +
    #scale_x_discrete(
    #  breaks = levels(df_long$variable),
    #  labels = function(x) {
    #    ifelse(seq_along(x) %% 10 == 0, x, "")
    #  }
    #) +
    theme_bw()
  
  return(p)
}


# box_gammahat_lambda.R
#
# Extension of box_gammahat() to a 3-dimensional array of dimension
# q x rep x n.lam. For each of the q variables, draws a boxplot of the
# `rep` replicates, with one boxplot per lambda value (n.lam groups),
# faceted by variable. True value and replicate mean are overlaid per
# lambda group, same style as the original box_gammahat().
#
# Requires: ggplot2 (dplyr/tidyverse not strictly needed here)


box_gammahat_lambda <- function(arr_gammahat, gamma0, lambda_values = NULL,
                                sampled_interval, n.obs,
                                title = NULL, ylim_ = NULL, free_y = TRUE){
  
  # *arr_gammahat* : array [q, rep, n.lam]
  # *gamma0*       : true values, length q, ordered to match dim 1 of the array
  # *lambda_values*: labels for the n.lam dimension (e.g. actual lambda values
  #                  used). Defaults to dimnames(arr)[[3]] if present, else 1:n.lam
  # *ylim_*        : c(ymin, ymax) applied to every facet (only used if free_y = FALSE)
  # *free_y*       : let each facet (variable) have its own y-scale (default TRUE)
  
  dims <- dim(arr_gammahat)
  if (is.null(dims) || length(dims) != 3)
    stop("arr_gammahat must be a 3-dimensional array [q, rep, n.lam]")
  
  q     <- dims[1]
  rep   <- dims[2]
  n.lam <- dims[3]
  
  # variable names (dim 1)
  var_names <- if (!is.null(dimnames(arr_gammahat)[[1]]))
    dimnames(arr_gammahat)[[1]] else paste0("V", 1:q)
  
  # lambda labels (dim 3)
  if (is.null(lambda_values)) {
    lambda_values <- if (!is.null(dimnames(arr_gammahat)[[3]]))
      dimnames(arr_gammahat)[[3]] else 1:n.lam
  }
  
  # Tag the array with names so as.data.frame.table() lines everything up
  # correctly by (variable, rep_idx, lambda) instead of relying on manual
  # array-flattening order.
  dimnames(arr_gammahat) <- list(var_names, 1:rep, as.character(lambda_values))
  
  df_long <- as.data.frame.table(arr_gammahat, responseName = "value")
  names(df_long)[1:3] <- c("variable", "rep_idx", "lambda")
  
  df_long$variable <- factor(df_long$variable, levels = var_names)
  df_long$lambda   <- factor(df_long$lambda,   levels = as.character(lambda_values))
  
  # True value per variable, repeated at every lambda x-position so it
  # renders as a square marker on every boxplot (as in box_gammahat()).
  gamma0_df <- expand.grid(
    variable = factor(var_names, levels = var_names),
    lambda   = factor(as.character(lambda_values), levels = as.character(lambda_values))
  )
  gamma0_df$gamma0 <- gamma0[as.integer(gamma0_df$variable)]
  
  if (is.null(title))
    title <- "Boxplot"
  
  p <- ggplot(df_long, aes(x = lambda, y = value)) +
    geom_boxplot(color = "cadetblue4", fill = "cadetblue3", alpha = 0.2,
                 linewidth = 0.5, outlier.size = 2) +
    geom_point(
      data = gamma0_df,
      aes(x = lambda, y = gamma0, fill = "True"),
      shape = 22,
      size = 4
    ) +
    stat_summary(
      aes(fill = "Mean"),
      fun = mean,
      geom = "point",
      shape = 21,
      size = 3,
      alpha = 0.7
    ) +
    facet_wrap(~ variable, scales = if (free_y) "free_y" else "fixed") +
    ggtitle(title,
            sub = paste0("Delta = ", sampled_interval, "s", strrep(" ", 5),
                         "n.obs = ", as.character(n.obs), strrep(" ", 5),
                         "n.rep = ", rep)) +
    scale_fill_manual(values = c("True" = "deeppink4",
                                 "Mean" = "darkgoldenrod3"),
                      name = "Legend") +
    xlab(expression(lambda)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (!is.null(ylim_) && !free_y)
    p <- p + coord_cartesian(ylim = ylim_)
  
  return(p)
}



support_recovery_rates <- function(kappa, kappahat, tol = 1e-8) {
  # *kappa*    : [ d^2 x 1 ] vector     true parameter
  # *kappahat* : [ d^2 x rep ] matrix   estimated parameter, one column per replicate
  # *tol*      : scalar                 threshold below which an entry counts as zero
  #                                     (same convention as effective_dof() elsewhere in your code)
  #
  # OUTPUT: list with
  #   prop_support_included : proportion of replicates where the true support (true nonzero
  #                            entries) is fully contained in that replicate's estimated support
  #                            (i.e. no true nonzero was missed / set to zero)
  #   prop_zero_included    : proportion of replicates where the true zero set is fully contained
  #                            in that replicate's estimated zero set (i.e. no true zero was
  #                            falsely selected as nonzero)
  #   support_included, zero_included : the underlying per-replicate logical vectors, in case
  #                            you want to inspect which specific replicates failed
  
  true_support <- abs(kappa) > tol
  true_zero    <- !true_support
  
  est_support <- abs(kappahat) > tol   # d^2 x rep, logical
  
  is_support_included    <- apply(est_support[true_support, , drop = FALSE], 2, all)
  prop_support_included  <- apply(est_support[true_support, , drop = FALSE], 2, mean)
  is_zero_included       <- apply(!est_support[true_zero, , drop = FALSE], 2, all)
  prop_zero_included     <- apply(!est_support[true_zero, , drop = FALSE], 2, mean)
  
  list(
    prop_is_support_included = mean(is_support_included),
    prop_is_zero_included    = mean(is_zero_included),
    is_support_included = is_support_included,
    is_zero_included    = is_zero_included,
    prop_support_included = prop_support_included,
    prop_zero_included    = prop_zero_included,
    mean_prop_support_included = mean(prop_support_included),
    mean_prop_zero_included    = mean(prop_zero_included)
  )
}
