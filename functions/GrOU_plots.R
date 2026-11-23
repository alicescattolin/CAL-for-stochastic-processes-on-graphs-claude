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

heatmap_Wbar <- function(Wbar, title = NULL, subtitle = NULL,
                         x_names = NULL, y_names = NULL,
                         xlab = "", ylab = "",
                         x_angle = 0,
                         zero_tol = 0, zero_outline = TRUE,
                         zero_col = "black", zero_lwd = 0.5,
                         zero_label = "estimated zero",
                         zero_style = "hatch",
                         zero_hatch_col = "grey60", zero_hatch_n = 4, zero_hatch_lwd = 0.3,
                         zero_fill = "grey85",
                         zero_diag = FALSE, diag_fill = "grey90",
                         diag_label = "zero by construction",
                         title_size = NULL, subtitle_size = NULL,
                         legend_title_size = NULL, label_size = NULL,
                         layout = "matrix"){
  
  # Wbar     :  [ d x d ] matrix
  # title    :  plot title (default "Heatmap of fitted matrix")
  # subtitle :  plot subtitle (default NULL)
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
  # title_size, subtitle_size : font size (pt) of the title and the subtitle; NULL = theme default
  # legend_title_size : font size (pt) of the legend titles and of the legend values (colour-bar
  #             numbers, zero keys); NULL = theme default size of the legend titles
  # label_size : font size (pt) of the text on both axes (tick labels and axis titles xlab, ylab);
  #             NULL = theme default
  # zero_tol :  entries with |Wbar[i,j]| <= zero_tol are treated as estimated zeros (default 0 = exact zeros)
  # zero_outline : if TRUE, draw a perimeter around the estimated-zero entries
  # zero_col, zero_lwd : colour and line width of that perimeter
  # zero_label : text of the legend key for the estimated zeros (NULL = no legend key)
  # zero_style : how to mark the inside of the estimated-zero entries, any of
  #              "hatch" (grey diagonal lines), "fill" (flat grey fill), both c("fill", "hatch"), or "none"
  # zero_hatch_col, zero_hatch_n, zero_hatch_lwd : colour, number of lines per entry and line width of the hatching
  # zero_fill : fill colour used by zero_style = "fill"
  # zero_diag : if TRUE, the diagonal is zero by construction (e.g. Wbar): the plot uses
  #             Wbar - diag(diag(Wbar)) and draws the diagonal in diag_fill, with its own legend key,
  #             instead of marking it as estimated zeros. FALSE (default): the diagonal is drawn like
  #             every other entry (e.g. Q, whose diagonal is the momentum effect)
  # diag_fill  : fill colour of the diagonal with zero_diag = TRUE (light grey)
  # diag_label : text of its legend key (NULL = no legend key)
  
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
  if(zero_diag){
    if(nrow(Wbar) != ncol(Wbar)) stop("zero_diag = TRUE needs a square matrix")
    Wbar = Wbar - diag(diag(Wbar), nrow(Wbar))
  }
  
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
  is_diag = df$nodes.x == df$nodes.y                  # the diagonal in both layouts
  df_diag = df[zero_diag & is_diag, , drop = FALSE]
  show_diag_key = zero_diag && !is.null(diag_label)
  if(zero_diag)
    df_diag$diag_type = if(show_diag_key) diag_label else "diagonal"
  # estimated zeros: off the diagonal when the diagonal is zero by construction
  df_zero = df[abs(df$signal) <= zero_tol & !(zero_diag & is_diag), , drop = FALSE]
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
  # legend key of the diagonal (zero by construction)
  key_diag = function(data, params, size)
    grid::rectGrob(gp = grid::gpar(col = "grey60", fill = diag_fill, lwd = 0.5 * .pt))
  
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
                show.legend = c(colour = show_zero_key, linetype = FALSE), key_glyph = key_zero)} +
    {if(draw_zero)
      scale_colour_manual(name = NULL, values = setNames(if(zero_outline) zero_col else NA, df_zero$zero_type[1]),
                          guide = guide_legend(order = 2))} +
    {if(zero_diag)
      geom_tile(data = df_diag, aes(linetype = diag_type), fill = diag_fill, colour = NA,
                show.legend = c(linetype = show_diag_key, colour = FALSE), key_glyph = key_diag)} +
    {if(zero_diag)
      scale_linetype_manual(name = NULL, values = setNames("solid", df_diag$diag_type[1]),
                            guide = guide_legend(order = 3))} +
    scale_x_continuous(breaks = 1:nx, labels = x_names) +
    scale_y_reverse(breaks = 1:ny, labels = y_names) +
    scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0,
                         guide = guide_colourbar(order = 1)) +
    labs(title = title, subtitle = subtitle) +
    xlab(xlab) +
    ylab(ylab) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold", size = title_size),
          plot.subtitle = element_text(hjust = 0.5, size = subtitle_size),
          legend.title = element_text(size = legend_title_size),
          legend.text  = element_text(size = if(is.null(legend_title_size)) rel(1) else legend_title_size),
          axis.text.y = element_text(size = label_size),
          axis.title  = element_text(size = label_size),
          axis.text.x = element_text(angle = x_angle,
                                     hjust = if(x_angle == 0) 0.5 else 1,
                                     vjust = if(x_angle == 90) 0.5 else 1,
                                     size = label_size))
  
  return(p)
}


# ---- graph plot: edge weights and network effect ----------------------

graph_plot_limits <- function(W = NULL, network = NULL,
                              edge_tol = 0, symmetric = FALSE){

  # Common limits for the scales of plot_grou_graph(), so that several plots can be compared:
  # compute them once over all the fits and pass the result as `limits` to every plot.
  #
  #   *W*         : [ d x d ] matrix, or a list of such matrices (diagonal ignored)
  #   *network*   : [ d x 1 ] vector, or a list of them
  #   *edge_tol*  : off-diagonal entries with |W[i,j]| <= edge_tol are not edges (as in plot_grou_graph())
  #   *symmetric* : if TRUE the limits are c(-m, m), m = largest absolute value;
  #                 if FALSE (default) they are the range of the values, extended to contain 0
  #
  # OUTPUT
  #   list(edge = c(lo, hi), network = c(lo, hi)); an element is NULL when the corresponding
  #   input is NULL. Any element can be edited by hand before use, e.g. lims$edge = c(-1, 1).

  as_list = function(x) if(is.list(x) && !is.data.frame(x)) x else list(x)
  offdiag = function(A){
    A = as.matrix(A)
    v = A[row(A) != col(A)]
    v[abs(v) > edge_tol]
  }
  lim = function(v){
    v = v[is.finite(v)]
    r = range(c(0, v))
    if(symmetric) r = c(-1, 1) * max(abs(r))
    if(r[1] == r[2]) r = if(symmetric) c(-1, 1) else r + c(0, 1)   # all zero: avoid a degenerate scale
    r
  }

  list(edge    = if(!is.null(W))       lim(unlist(lapply(as_list(W), offdiag))),
       network = if(!is.null(network)) lim(unlist(as_list(network))))
}

## ---- helpers of plot_grou_graph(): node size in mm, arrows that stop at the node edge ----

.text_size_mm <- function(labels, size_mm){
  # width and height (mm) of each label drawn as geom_text(size = size_mm), measured on a
  # temporary off-screen device (the device that is open, if any, is left as it was)
  old = grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({ grDevices::dev.off(); if(old > 1) grDevices::dev.set(old) })
  gp = grid::gpar(fontsize = size_mm * .pt)
  w = vapply(as.character(labels), function(l)
    grid::convertWidth(grid::grobWidth(grid::textGrob(l, gp = gp)), "mm", valueOnly = TRUE), numeric(1))
  list(w = unname(w), h = rep(size_mm, length(labels)))     # height: the font size (ascent + descent)
}

# legend key of the nodes: a filled circle
draw_key_node_circle <- function(data, params, size)
  grid::circleGrob(0.5, 0.5, r = grid::unit(0.45, "snpc"),
                   gp = grid::gpar(fill = scales::alpha(data$fill, data$alpha), col = data$colour,
                                   lwd = data$linewidth * .pt))

# nodes: circles with a radius in mm (r_mm), whatever the size of the plot
GeomNodeCircle <- ggproto("GeomNodeCircle", Geom,
  required_aes = c("x", "y"),
  default_aes = aes(fill = "white", colour = "grey40", linewidth = 0.2, alpha = NA),
  draw_key = draw_key_node_circle,
  draw_panel = function(data, panel_params, coord, r_mm = 3){
    t = coord$transform(data, panel_params)
    grid::gTree(t = t, r_mm = r_mm, cl = "node_circles")
  }
)
makeContent.node_circles <- function(x){
  t = x$t
  xm = grid::convertX(grid::unit(t$x, "npc"), "mm", valueOnly = TRUE)
  ym = grid::convertY(grid::unit(t$y, "npc"), "mm", valueOnly = TRUE)
  if(length(xm) > 1 && min(dist(cbind(xm, ym))) < 2 * x$r_mm)
    warning("plot_grou_graph(): the nodes overlap at this plot size; save the plot larger ",
            "or use a smaller label_size", call. = FALSE)
  grid::setChildren(x, grid::gList(grid::circleGrob(
    grid::unit(xm, "mm"), grid::unit(ym, "mm"), r = grid::unit(x$r_mm, "mm"),
    gp = grid::gpar(fill = scales::alpha(t$fill, t$alpha), col = t$colour, lwd = t$linewidth * .pt))))
}

# edges: geom_curve() whose ends are moved cap_mm (mm) towards each other along the chord, so that
# the arrows start and end at the edge of the nodes
GeomCappedCurve <- ggproto("GeomCappedCurve", GeomCurve,
  draw_panel = function(data, panel_params, coord, curvature = 0.5, angle = 90, ncp = 5,
                        arrow = NULL, arrow.fill = NULL, lineend = "butt", na.rm = FALSE, cap_mm = 0){
    t = coord$transform(data, panel_params)
    if(is.null(arrow.fill)) arrow.fill = t$colour
    grid::gTree(t = t, curvature = curvature, angle = angle, ncp = ncp, arrow = arrow,
                arrow.fill = arrow.fill, lineend = lineend, cap_mm = cap_mm, cl = "capped_curve")
  }
)
makeContent.capped_curve <- function(x){
  t = x$t
  x0 = grid::convertX(grid::unit(t$x,    "npc"), "mm", valueOnly = TRUE)
  y0 = grid::convertY(grid::unit(t$y,    "npc"), "mm", valueOnly = TRUE)
  x1 = grid::convertX(grid::unit(t$xend, "npc"), "mm", valueOnly = TRUE)
  y1 = grid::convertY(grid::unit(t$yend, "npc"), "mm", valueOnly = TRUE)
  len = sqrt((x1 - x0)^2 + (y1 - y0)^2)
  ux = (x1 - x0) / len; uy = (y1 - y0) / len
  cap = pmin(x$cap_mm, 0.45 * len)                 # never past the middle of the edge
  grid::setChildren(x, grid::gList(grid::curveGrob(
    grid::unit(x0 + cap * ux, "mm"), grid::unit(y0 + cap * uy, "mm"),
    grid::unit(x1 - cap * ux, "mm"), grid::unit(y1 - cap * uy, "mm"),
    curvature = x$curvature, angle = x$angle, ncp = x$ncp,
    square = FALSE, squareShape = 1, inflect = FALSE, open = TRUE, arrow = x$arrow,
    gp = grid::gpar(col = scales::alpha(t$colour, t$alpha), fill = scales::alpha(x$arrow.fill, t$alpha),
                    lwd = t$linewidth * .pt, lty = t$linetype, lineend = x$lineend))))
}
# register the drawing methods, so that they are found however this file is sourced
registerS3method("makeContent", "node_circles", makeContent.node_circles, envir = asNamespace("grid"))
registerS3method("makeContent", "capped_curve", makeContent.capped_curve, envir = asNamespace("grid"))

plot_grou_graph <- function(W, network,
                            limits = NULL,
                            node_names = NULL,
                            coords = NULL,
                            direction = "row_to_col",
                            edge_tol = 0,
                            edge_colours = c("blue", "white", "red"),
                            network_colours = c("#1B7837", "white", "#762A83"),
                            edge_width_range = c(0.2, 2.5),
                            node_radius = NULL,
                            curvature = 0.15, arrow_length = 2.5,
                            label_size = 3.5,
                            background = "grey92",
                            title = NULL, subtitle = NULL,
                            edge_name = "edge weight", network_name = "network\neffect",
                            title_size = NULL, subtitle_size = NULL,
                            legend_title_size = NULL){

  # Directed weighted graph of a GrOU-type model, drawn with ggplot2:
  #   - each edge W[i,j] != 0 (i != j) is an arrow; its width is |W[i,j]| and its colour is W[i,j]
  #     on a blue - white - red scale with 0 = white;
  #   - each node is filled with its network effect, on a second diverging scale (0 = white).
  #
  #   *W*          : [ d x d ] matrix    directed weights; the diagonal is ignored (no self-loops)
  #   *network*    : [ d x 1 ] vector    network effect of each node (a scalar gives the same
  #                                      value to every node). When all nodes have the same value,
  #                                      the legend shows one circle of that colour with the value,
  #                                      instead of the colour bar.
  #   *limits*     : NULL, or list(edge = c(lo, hi), network = c(lo, hi)), e.g. from
  #                  graph_plot_limits(). Use the same `limits` in several plots to make colours and
  #                  edge widths comparable across them. Missing or NULL elements are computed from
  #                  this plot's data. Values outside the limits are drawn at the nearest limit
  #                  (with a warning). Default limits: range of the values extended to contain 0.
  #   *node_names* : node labels (default rownames(W), else 1:d); "" for no labels
  #   *coords*     : NULL (nodes on a circle, node 1 at the top, clockwise) or [ d x 2 ] matrix of
  #                  node positions, e.g. from igraph::layout_with_fr()
  #   *direction*  : "row_to_col" (default): W[i,j] is drawn as an arrow i -> j (igraph convention)
  #                  "col_to_row": W[i,j] is drawn as j -> i, i.e. "node j acts on node i", as Q[i,j]
  #                  or Abar[i,j] in dY_i = -(Q Y)_i dt + dL_i
  #   *edge_tol*   : off-diagonal entries with |W[i,j]| <= edge_tol are not drawn
  #   *edge_colours*, *network_colours* : c(low, mid, high) colours of the two diverging scales;
  #                  mid is the colour of 0
  #   *edge_width_range* : line widths (mm) for |weight| = 0 and |weight| = max(|limits$edge|)
  #   *node_radius*: radius of the nodes in mm (the same at any plot size). NULL (default) = just
  #                  large enough for the longest label to fit inside its node; a smaller value gives
  #                  a warning. If the nodes overlap when the plot is drawn (plot saved too small for
  #                  the labels), a warning says so: save it larger or use a smaller label_size.
  #   *curvature*  : curvature of the arrows (0 = straight); with curvature != 0 the two arrows
  #                  i -> j and j -> i do not overlap
  #   *arrow_length* : length of the arrow heads (mm)
  #   *label_size* : size of the node labels (black or white, whichever reads better on the fill)
  #   *background* : panel colour; light grey by default so that white (near-zero) edges are visible
  #   *title*, *subtitle* : plot title and subtitle
  #   *edge_name*, *network_name* : legend titles
  #   *title_size*, *subtitle_size* : font size (pt) of the title and the subtitle; NULL = theme default
  #   *legend_title_size* : font size (pt) of the legend titles and of the legend values;
  #                  NULL = theme default size of the legend titles
  #
  # OUTPUT
  #   ggplot object (coord_fixed: save it with equal width and height for a circle layout)
  #
  # e.g.
  #   p1 = plot_grou_graph(W1, net1)
  #   lims = graph_plot_limits(list(W1, W2), list(net1, net2))
  #   p1 = plot_grou_graph(W1, net1, limits = lims)
  #   p2 = plot_grou_graph(W2, net2, limits = lims)        # same scales as p1


  # ---- checks ----
  W = as.matrix(W)
  d = nrow(W)
  if(ncol(W) != d)
    stop("W must be a square matrix")
  if(!(length(network) %in% c(1, d)))
    stop("network must be a scalar or have length ", d, " (number of nodes)")
  if(length(edge_colours) != 3 || length(network_colours) != 3)
    stop("edge_colours and network_colours must be c(low, mid, high)")
  direction = match.arg(direction, c("row_to_col", "col_to_row"))
  network = rep(as.numeric(network), length.out = d)

  if(is.null(node_names))
    node_names = if(!is.null(rownames(W))) rownames(W) else seq_len(d)
  node_names = rep(as.character(node_names), length.out = d)


  # ---- node positions and sizes ----
  if(is.null(coords)){
    a = pi / 2 - 2 * pi * (seq_len(d) - 1) / d
    coords = cbind(cos(a), sin(a))
  } else {
    coords = as.matrix(coords)
    if(nrow(coords) != d || ncol(coords) != 2)
      stop("coords must be a [ d x 2 ] matrix")
  }
  nx = coords[, 1]; ny = coords[, 2]
  span = max(diff(range(nx)), diff(range(ny)), 1e-8)

  # node radius (mm): the longest label (a rectangle) fits inside the circle, with a margin
  lab_mm = .text_size_mm(node_names, label_size)
  r_need = max(sqrt((lab_mm$w / 2)^2 + (lab_mm$h / 2)^2)) * 1.05 + 0.6
  if(is.null(node_radius)){
    node_radius = r_need
  } else if(node_radius < r_need)
    warning("node_radius = ", signif(node_radius, 3), " mm: some labels need ", signif(r_need, 3),
            " mm to fit inside their node")


  # ---- limits ----
  lims = graph_plot_limits(W, network, edge_tol = edge_tol)
  if(!is.null(limits)){
    if(!is.list(limits) || !all(names(limits) %in% c("edge", "network")))
      stop("limits must be a list with elements among edge, network")
    limits = limits[!vapply(limits, is.null, logical(1))]
    lims[names(limits)] = limits
  }
  for(nm in c("edge", "network"))
    if(length(lims[[nm]]) != 2 || !(lims[[nm]][1] < lims[[nm]][2]))
      stop("limits$", nm, " must be c(lo, hi) with lo < hi")


  # ---- edges ----
  keep = abs(W) > edge_tol & row(W) != col(W) & is.finite(W)
  idx = which(keep, arr.ind = TRUE)
  from = if(direction == "row_to_col") idx[, 1] else idx[, 2]
  to   = if(direction == "row_to_col") idx[, 2] else idx[, 1]
  w = W[keep]

  out_of = function(v, l) any(v < l[1] - 1e-12 | v > l[2] + 1e-12)
  if(length(w) && out_of(w, lims$edge))
    warning("some edge weights are outside limits$edge = [", signif(lims$edge[1], 3), ", ",
            signif(lims$edge[2], 3), "]: drawn at the nearest limit")
  if(out_of(network, lims$network))
    warning("some network effects are outside limits$network = [", signif(lims$network[1], 3), ", ",
            signif(lims$network[2], 3), "]: drawn at the nearest limit")

  edges = data.frame(x = nx[from], y = ny[from], xend = nx[to], yend = ny[to], w = w)
  if(nrow(edges)){
    edges$aw = pmin(abs(edges$w), max(abs(lims$edge)))   # |weight| squished into the width scale
    edges = edges[order(abs(edges$w)), ]                 # strongest edges on top
  }


  # ---- nodes ----
  nodes = data.frame(x = nx, y = ny, net = network)
  # common network effect: one legend entry (circle of the node colour, labelled with the value)
  const_net = all(abs(network - network[1]) <= 1e-12 * max(1, abs(network[1])))
  if(const_net) nodes$net_lab = format(signif(network[1], 3))

  # label colour: white on dark fills
  net_sq = pmin(pmax(network, lims$network[1]), lims$network[2])
  fill_col = scales::div_gradient_pal(network_colours[1], network_colours[2], network_colours[3])(
    scales::rescale_mid(net_sq, to = c(0, 1), from = lims$network, mid = 0))
  lum = colSums(grDevices::col2rgb(fill_col) * c(0.299, 0.587, 0.114)) / 255
  labels = data.frame(x = nx, y = ny, lab = node_names, col = ifelse(lum < 0.5, "white", "black"))


  # ---- plot extent ----
  pad = 0.12 * span                                      # room for the nodes (drawn in mm, clip = "off")
  xr = range(nx) + c(-pad, pad); yr = range(ny) + c(-pad, pad)


  # ---- plot ----
  p = ggplot() +
    {if(nrow(edges))
      layer(geom = GeomCappedCurve, stat = "identity", position = "identity", data = edges,
            mapping = aes(x = x, y = y, xend = xend, yend = yend, colour = w, linewidth = aw),
            inherit.aes = FALSE, show.legend = NA,
            params = list(curvature = curvature, lineend = "butt", na.rm = FALSE,
                          arrow = grid::arrow(length = grid::unit(arrow_length, "mm"), type = "closed"),
                          cap_mm = node_radius + 0.8))} +           # arrows stop 0.8 mm before the node
    layer(geom = GeomNodeCircle, stat = "identity", position = "identity", data = nodes,
          mapping = if(const_net) aes(x = x, y = y, fill = net_lab) else aes(x = x, y = y, fill = net),
          inherit.aes = FALSE, show.legend = NA,
          params = list(r_mm = node_radius, colour = "grey40", linewidth = 0.2)) +
    geom_text(data = labels, aes(x, y, label = lab), colour = labels$col, size = label_size) +
    scale_colour_gradient2(name = edge_name,
                           low = edge_colours[1], mid = edge_colours[2], high = edge_colours[3],
                           midpoint = 0, limits = lims$edge, oob = scales::squish,
                           guide = guide_colourbar(order = 1)) +
    scale_linewidth(name = paste0("|", edge_name, "|"), range = edge_width_range,
                    limits = c(0, max(abs(lims$edge))),
                    breaks = function(l) { b = scales::extended_breaks()(l); b[b > 0] },  # no key for 0: not drawn
                    guide = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
    {if(const_net)
      scale_fill_manual(name = network_name, values = setNames(fill_col[1], nodes$net_lab[1]),
                        guide = guide_legend(order = 3))
     else
      scale_fill_gradient2(name = network_name,
                           low = network_colours[1], mid = network_colours[2], high = network_colours[3],
                           midpoint = 0, limits = lims$network, oob = scales::squish,
                           guide = guide_colourbar(order = 3))} +
    coord_fixed(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    labs(title = title, subtitle = subtitle) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = title_size),
          plot.subtitle = element_text(hjust = 0.5, size = subtitle_size),
          legend.title = element_text(size = legend_title_size),
          legend.text  = element_text(size = if(is.null(legend_title_size)) rel(1) else legend_title_size),
          panel.background = element_rect(fill = background, colour = NA),
          plot.margin = margin(5, 5, 5, 5))

  return(p)
}