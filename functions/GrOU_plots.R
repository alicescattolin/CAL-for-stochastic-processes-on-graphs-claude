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


.hatch_unit_segments <- function(n){
  # n diagonal (slope +1) segments clipped to the unit square [0,1]^2, equally spaced
  cc = -1 + 2 * (1:n) / (n + 1)
  data.frame(u0 = pmax(0, -cc), v0 = pmax(0,  cc),
             u1 = pmin(1, 1 - cc), v1 = pmin(1, 1 + cc))
}

heatmap_Wbar <- function(Wbar, title = NULL,
                         x_names = NULL, y_names = NULL,
                         xlab = "", ylab = "",
                         x_angle = 0,
                         zero_tol = 0, zero_outline = TRUE,
                         zero_col = "black", zero_lwd = 0.5,
                         zero_label = "estimated zero",
                         zero_style = "hatch",
                         zero_hatch_col = "grey60", zero_hatch_n = 4, zero_hatch_lwd = 0.3,
                         zero_fill = "grey85",
                         layout = "matrix"){
  
  # Wbar     :  [ d x d ] matrix
  # title    :  plot title (default "Heatmap of fitted matrix")
  # layout   :  "matrix" (default): the plot reads like the printed matrix, Wbar[i,j] is drawn at
  #               row i (y-axis, top to bottom) and column j (x-axis, left to right)
  #             "transposed": old orientation, Wbar[i,j] drawn at x = i, y = j
  # x_names  :  tick labels for the x-axis, one per x position
  #             ("matrix": columns of Wbar, default colnames(Wbar); "transposed": rows, default rownames(Wbar)),
  #             falling back to 1, 2, ... when Wbar has no dimnames
  # y_names  :  tick labels for the y-axis, one per y position, top to bottom
  #             ("matrix": rows of Wbar, default rownames(Wbar); "transposed": columns, default colnames(Wbar))
  # xlab, ylab : axis titles (default: none)
  # x_angle  :  rotation of the x-axis tick labels in degrees (e.g. 90 for long names)
  # zero_tol :  entries with |Wbar[i,j]| <= zero_tol are treated as estimated zeros (default 0 = exact zeros)
  # zero_outline : if TRUE, draw a perimeter around the estimated-zero entries
  # zero_col, zero_lwd : colour and line width of that perimeter
  # zero_label : text of the legend key for the estimated zeros (NULL = no legend key)
  # zero_style : how to mark the inside of the estimated-zero entries, any of
  #              "hatch" (grey diagonal lines), "fill" (flat grey fill), both c("fill", "hatch"), or "none"
  # zero_hatch_col, zero_hatch_n, zero_hatch_lwd : colour, number of lines per entry and line width of the hatching
  # zero_fill : fill colour used by zero_style = "fill"
  
  layout = match.arg(layout, c("matrix", "transposed"))
  if(layout == "matrix"){
    nx = ncol(Wbar); ny = nrow(Wbar)
    x_default = colnames(Wbar); y_default = rownames(Wbar)
  } else {
    nx = nrow(Wbar); ny = ncol(Wbar)
    x_default = rownames(Wbar); y_default = colnames(Wbar)
  }
  
  if(is.null(title))
    title = "Heatmap of fitted matrix"
  
  if(is.null(x_names))
    x_names = if(!is.null(x_default)) x_default else 1:nx
  if(is.null(y_names))
    y_names = if(!is.null(y_default)) y_default else 1:ny
  
  if(length(x_names) != nx)
    stop("x_names must have length ", nx, " (number of x positions with layout = \"", layout, "\")")
  if(length(y_names) != ny)
    stop("y_names must have length ", ny, " (number of y positions with layout = \"", layout, "\")")
  if(!all(zero_style %in% c("hatch", "fill", "none")))
    stop("zero_style must be any of \"hatch\", \"fill\", \"none\"")
  
  do_hatch = "hatch" %in% zero_style
  do_fill  = "fill"  %in% zero_style
  
  # long format with integer positions, built directly so that dimnames on Wbar
  # do not turn the indices into factors
  if(layout == "matrix"){
    df = data.frame(nodes.x = as.vector(col(Wbar)),   # column j -> x
                    nodes.y = as.vector(row(Wbar)),   # row i    -> y (reversed scale: row 1 on top)
                    signal  = as.vector(Wbar))
  } else {
    df = data.frame(nodes.x = as.vector(row(Wbar)),
                    nodes.y = as.vector(col(Wbar)),
                    signal  = as.vector(Wbar))
  }
  df_zero = df[abs(df$signal) <= zero_tol, , drop = FALSE]
  any_zero = nrow(df_zero) > 0
  draw_zero = any_zero && (zero_outline || do_hatch || do_fill)
  show_zero_key = draw_zero && !is.null(zero_label)
  if(draw_zero)
    df_zero$zero_type = if(show_zero_key) zero_label else "zero"
  
  # hatching: the same unit-square segments shifted onto every zero entry
  if(any_zero && do_hatch){
    hs = .hatch_unit_segments(zero_hatch_n)
    df_hatch = do.call(rbind, lapply(seq_len(nrow(df_zero)), function(k){
      data.frame(x0 = df_zero$nodes.x[k] - 0.5 + hs$u0, y0 = df_zero$nodes.y[k] - 0.5 + hs$v0,
                 x1 = df_zero$nodes.x[k] - 0.5 + hs$u1, y1 = df_zero$nodes.y[k] - 0.5 + hs$v1)
    }))
  }
  
  # legend key reproducing the look of a zero entry (fill, hatching, perimeter)
  key_zero = function(data, params, size){
    grobs = list(grid::rectGrob(gp = grid::gpar(col = NA, fill = if(do_fill) zero_fill else "white")))
    if(do_hatch){
      hs = .hatch_unit_segments(zero_hatch_n)
      # y-axis of the plot is reversed, so mirror vertically to match the direction drawn in the panel
      grobs = c(grobs, list(grid::segmentsGrob(hs$u0, 1 - hs$v0, hs$u1, 1 - hs$v1,
                                               gp = grid::gpar(col = zero_hatch_col, lwd = zero_hatch_lwd * .pt))))
    }
    if(zero_outline)
      grobs = c(grobs, list(grid::rectGrob(gp = grid::gpar(col = zero_col, fill = NA, lwd = zero_lwd * .pt))))
    do.call(grid::grobTree, grobs)
  }
  
  p = ggplot(df, aes(nodes.x, nodes.y)) +   
    geom_tile(aes(fill = signal)) +
    {if(any_zero && do_fill)
      geom_tile(data = df_zero, fill = zero_fill)} +
    {if(any_zero && do_hatch)
      geom_segment(data = df_hatch, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
                   colour = zero_hatch_col, linewidth = zero_hatch_lwd, lineend = "butt")} +
    {if(draw_zero)
      geom_tile(data = df_zero, aes(colour = zero_type), fill = NA,
                linewidth = if(zero_outline) zero_lwd else 0, alpha = 0,
                show.legend = show_zero_key, key_glyph = key_zero)} +
    {if(draw_zero)
      scale_colour_manual(name = NULL, values = setNames(if(zero_outline) zero_col else NA, df_zero$zero_type[1]),
                          guide = guide_legend(order = 2))} +
    scale_x_continuous(breaks = 1:nx, labels = x_names) +
    scale_y_reverse(breaks = 1:ny, labels = y_names) +
    scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0,
                         guide = guide_colourbar(order = 1)) +
    ggtitle(title) +
    xlab(xlab) +
    ylab(ylab) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = x_angle,
                                     hjust = if(x_angle == 0) 0.5 else 1,
                                     vjust = if(x_angle == 90) 0.5 else 1))
  
  return(p)
}

