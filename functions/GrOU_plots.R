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
                         zero_diag = FALSE, diag_fill = "grey90",
                         diag_label = "zero by construction",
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


# ---- graph plot: edge weights, network effect, momentum ---------------

.circle_polygons <- function(x, y, r, n = 72){
  # one polygon per centre (x[k], y[k]) with radius r[k], for geom_polygon(aes(group = id))
  a = seq(0, 2 * pi, length.out = n + 1)[-(n + 1)]
  data.frame(id = rep(seq_along(x), each = n),
             x  = rep(x, each = n) + rep(r, each = n) * cos(a),
             y  = rep(y, each = n) + rep(r, each = n) * sin(a))
}

graph_plot_limits <- function(W = NULL, momentum = NULL, network = NULL,
                              edge_tol = 0, symmetric = FALSE){

  # Common limits for the scales of plot_grou_graph(), so that several plots can be compared:
  # compute them once over all the fits and pass the result as `limits` to every plot.
  #
  #   *W*         : [ d x d ] matrix, or a list of such matrices (diagonal ignored)
  #   *momentum*  : scalar or [ d x 1 ] vector, or a list of them
  #   *network*   : [ d x 1 ] vector, or a list of them
  #   *edge_tol*  : off-diagonal entries with |W[i,j]| <= edge_tol are not edges (as in plot_grou_graph())
  #   *symmetric* : if TRUE the edge and network limits are c(-m, m), m = largest absolute value;
  #                 if FALSE (default) they are the range of the values, extended to contain 0
  #
  # OUTPUT
  #   list(edge = c(lo, hi), network = c(lo, hi), momentum = c(0, hi)); an element is NULL
  #   when the corresponding input is NULL. Any element can be edited by hand before use,
  #   e.g. lims$edge = c(-1, 1).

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

  list(edge     = if(!is.null(W))       lim(unlist(lapply(as_list(W), offdiag))),
       network  = if(!is.null(network)) lim(unlist(as_list(network))),
       momentum = if(!is.null(momentum)){
         m = max(abs(unlist(as_list(momentum))), na.rm = TRUE)
         c(0, if(m > 0) m else 1)
       })
}

plot_grou_graph <- function(W, momentum, network,
                            limits = NULL,
                            node_names = NULL,
                            coords = NULL,
                            direction = "row_to_col",
                            edge_tol = 0,
                            edge_colours = c("blue", "white", "red"),
                            network_colours = c("#1B7837", "white", "#762A83"),
                            edge_width_range = c(0.2, 2.5),
                            node_radius = NULL, ring_max = NULL,
                            ring_colour = "grey15", ring_neg_colour = "grey65",
                            curvature = 0.15, arrow_length = 2.5,
                            label_size = 3.5,
                            momentum_key = TRUE,
                            background = "grey92",
                            title = NULL, subtitle = NULL,
                            edge_name = "edge weight", network_name = "network\neffect"){

  # Directed weighted graph of a GrOU-type model, drawn with ggplot2:
  #   - each edge W[i,j] != 0 (i != j) is an arrow; its width is |W[i,j]| and its colour is W[i,j]
  #     on a blue - white - red scale with 0 = white;
  #   - each node is filled with its network effect, on a second diverging scale (0 = white);
  #   - the ring around each node has a thickness proportional to |momentum|.
  #
  #   *W*          : [ d x d ] matrix    directed weights; the diagonal is ignored (no self-loops)
  #   *momentum*   : scalar, or [ d x 1 ] vector (one value per node); a scalar gives the same ring
  #                  to every node. Negative values are drawn with |momentum| in ring_neg_colour.
  #   *network*    : [ d x 1 ] vector    network effect of each node
  #   *limits*     : NULL, or list(edge = c(lo, hi), network = c(lo, hi), momentum = c(0, hi)),
  #                  e.g. from graph_plot_limits(). Use the same `limits` in several plots to make
  #                  colours, edge widths and ring thicknesses comparable across them. Missing or
  #                  NULL elements are computed from this plot's data. Values outside the limits are
  #                  drawn at the nearest limit (with a warning).
  #                  Default limits: range of the values extended to contain 0; momentum c(0, max|momentum|).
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
  #   *node_radius*: radius of the inner disk, in the units of the coordinates
  #                  (default: 1/4 of the smallest distance between nodes, at most 0.15 * half the layout span)
  #   *ring_max*   : ring thickness for |momentum| = limits$momentum[2] (default node_radius / 2);
  #                  the thickness is ring_max * |momentum| / limits$momentum[2]
  #   *ring_colour*, *ring_neg_colour* : ring colour for momentum >= 0 and < 0
  #   *curvature*  : curvature of the arrows (0 = straight); with curvature != 0 the two arrows
  #                  i -> j and j -> i do not overlap
  #   *arrow_length* : length of the arrow heads (mm)
  #   *label_size* : size of the node labels (black or white, whichever reads better on the fill)
  #   *momentum_key* : if TRUE, draw a reference ring (|momentum| = limits$momentum[2]) in the
  #                  bottom-right corner, so that the ring thickness can be read
  #   *background* : panel colour; light grey by default so that white (near-zero) edges are visible
  #   *title*      : plot title
  #   *subtitle*   : NULL (default): "momentum = <value>" when momentum is a scalar; "" for none
  #   *edge_name*, *network_name* : legend titles
  #
  # OUTPUT
  #   ggplot object (coord_fixed: save it with equal width and height for a circle layout)
  #
  # e.g.
  #   p1 = plot_grou_graph(W1, 0.9, net1)
  #   lims = graph_plot_limits(list(W1, W2), list(0.9, 0.7), list(net1, net2))
  #   p1 = plot_grou_graph(W1, 0.9, net1, limits = lims)
  #   p2 = plot_grou_graph(W2, 0.7, net2, limits = lims)        # same scales as p1


  # ---- checks ----
  W = as.matrix(W)
  d = nrow(W)
  if(ncol(W) != d)
    stop("W must be a square matrix")
  if(length(network) != d)
    stop("network must have length ", d, " (number of nodes)")
  if(!(length(momentum) %in% c(1, d)))
    stop("momentum must be a scalar or have length ", d)
  if(length(edge_colours) != 3 || length(network_colours) != 3)
    stop("edge_colours and network_colours must be c(low, mid, high)")
  direction = match.arg(direction, c("row_to_col", "col_to_row"))
  network = as.numeric(network)
  mom = rep(as.numeric(momentum), length.out = d)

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

  if(is.null(node_radius)){
    min_dist = if(d > 1) min(dist(coords)[dist(coords) > 0], na.rm = TRUE) else span
    node_radius = min(0.25 * min_dist, 0.15 * span / 2, if(d == 1) 0.15 else Inf)
  }
  if(is.null(ring_max))
    ring_max = node_radius / 2


  # ---- limits ----
  lims = graph_plot_limits(W, momentum, network, edge_tol = edge_tol)
  if(!is.null(limits)){
    if(!is.list(limits) || !all(names(limits) %in% c("edge", "network", "momentum")))
      stop("limits must be a list with elements among edge, network, momentum")
    limits = limits[!vapply(limits, is.null, logical(1))]
    lims[names(limits)] = limits
  }
  if(length(lims$momentum) == 1) lims$momentum = c(0, lims$momentum)
  for(nm in c("edge", "network", "momentum"))
    if(length(lims[[nm]]) != 2 || !(lims[[nm]][1] < lims[[nm]][2]))
      stop("limits$", nm, " must be c(lo, hi) with lo < hi")
  mom_max = lims$momentum[2]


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
  if(any(abs(mom) > mom_max + 1e-12))
    warning("some |momentum| are above limits$momentum[2] = ", signif(mom_max, 3),
            ": drawn with the ring of the limit")
  if(any(mom < 0))
    warning("negative momentum: ring drawn with |momentum| in ring_neg_colour")

  ring = ring_max * pmin(abs(mom), mom_max) / mom_max   # ring thickness of each node
  R_out = node_radius + ring                             # outer radius of each node
  gap = 0.15 * node_radius                               # space between arrow tip and ring

  edges = data.frame(x = nx[from], y = ny[from], xend = nx[to], yend = ny[to], w = w)
  if(nrow(edges)){
    len = sqrt((edges$xend - edges$x)^2 + (edges$yend - edges$y)^2)
    ux = (edges$xend - edges$x) / len; uy = (edges$yend - edges$y) / len
    s0 = R_out[from] + gap; s1 = R_out[to] + gap
    edges = transform(edges,
                      x = x + s0 * ux, y = y + s0 * uy,
                      xend = xend - s1 * ux, yend = yend - s1 * uy)
    edges$aw = pmin(abs(edges$w), max(abs(lims$edge)))   # |weight| squished into the width scale
    edges = edges[order(abs(edges$w)), ]                 # strongest edges on top
  }


  # ---- nodes ----
  outer = .circle_polygons(nx, ny, R_out)
  outer$neg = mom[outer$id] < 0
  inner = .circle_polygons(nx, ny, rep(node_radius, d))
  inner$net = network[inner$id]

  # label colour: white on dark fills
  net_sq = pmin(pmax(network, lims$network[1]), lims$network[2])
  fill_col = scales::div_gradient_pal(network_colours[1], network_colours[2], network_colours[3])(
    scales::rescale_mid(net_sq, to = c(0, 1), from = lims$network, mid = 0))
  lum = colSums(grDevices::col2rgb(fill_col) * c(0.299, 0.587, 0.114)) / 255
  labels = data.frame(x = nx, y = ny, lab = node_names, col = ifelse(lum < 0.5, "white", "black"))


  # ---- momentum key and plot extent ----
  R_all = node_radius + ring_max
  xr = c(min(nx - R_out), max(nx + R_out))
  yr = c(min(ny - R_out), max(ny + R_out))
  if(momentum_key){
    kx = max(nx) + R_all
    ky = min(ny) - R_all
    key_outer = .circle_polygons(kx, ky, R_all)
    key_inner = .circle_polygons(kx, ky, node_radius)
    key_txt = data.frame(x = kx, y = ky - R_all - 0.04 * span,
                         lab = paste0("ring: |momentum| = ", format(signif(mom_max, 3))))
    xr = range(xr, kx + R_all)
    yr = range(yr, ky - R_all - 0.12 * span)
  }
  pad = 0.05 * span
  xr = xr + c(-pad, pad); yr = yr + c(-pad, pad)

  if(is.null(subtitle))
    subtitle = if(length(momentum) == 1) paste0("momentum = ", format(signif(momentum, 3))) else NULL
  if(identical(subtitle, "")) subtitle = NULL


  # ---- plot ----
  ring_layer = function(neg, col){
    dd = outer[outer$neg == neg, , drop = FALSE]
    if(nrow(dd)) geom_polygon(data = dd, aes(x, y, group = id), fill = col, colour = NA)
  }

  p = ggplot() +
    {if(nrow(edges))
      geom_curve(data = edges, aes(x = x, y = y, xend = xend, yend = yend, colour = w, linewidth = aw),
                 curvature = curvature, lineend = "butt",
                 arrow = grid::arrow(length = grid::unit(arrow_length, "mm"), type = "closed"))} +
    ring_layer(FALSE, ring_colour) +
    ring_layer(TRUE, ring_neg_colour) +
    geom_polygon(data = inner, aes(x, y, group = id, fill = net), colour = "grey40", linewidth = 0.2) +
    geom_text(data = labels, aes(x, y, label = lab), colour = labels$col, size = label_size) +
    {if(momentum_key)
      list(geom_polygon(data = key_outer, aes(x, y, group = id), fill = ring_colour, colour = NA),
           geom_polygon(data = key_inner, aes(x, y, group = id), fill = background,
                        colour = "grey40", linewidth = 0.2),
           geom_text(data = key_txt, aes(x, y, label = lab), size = 3, hjust = 1, vjust = 1, colour = "grey20"))} +
    scale_colour_gradient2(name = edge_name,
                           low = edge_colours[1], mid = edge_colours[2], high = edge_colours[3],
                           midpoint = 0, limits = lims$edge, oob = scales::squish,
                           guide = guide_colourbar(order = 1)) +
    scale_linewidth(name = paste0("|", edge_name, "|"), range = edge_width_range,
                    limits = c(0, max(abs(lims$edge))),
                    guide = guide_legend(order = 2, override.aes = list(colour = "grey30"))) +
    scale_fill_gradient2(name = network_name,
                         low = network_colours[1], mid = network_colours[2], high = network_colours[3],
                         midpoint = 0, limits = lims$network, oob = scales::squish,
                         guide = guide_colourbar(order = 3)) +
    coord_fixed(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    labs(title = title, subtitle = subtitle) +
    theme_void() +
    theme(panel.background = element_rect(fill = background, colour = NA),
          plot.margin = margin(5, 5, 5, 5))

  return(p)
}


# ---- heatmap of Q with the regions grouped by Yeo network --------------

yeo_network_of <- function(region_names){
  # Yeo network of each Schaefer parcel, read from its name, e.g.
  #   "7Networks_LH_Vis_1"            -> "Vis"
  #   "17Networks_RH_DefaultA_PFCm_2" -> "DefaultA"
  # NA for names of another form.
  m = regmatches(region_names, regexec("^[0-9]+Networks_(LH|RH)_([A-Za-z]+)_", region_names))
  vapply(m, function(x) if(length(x)) x[3] else NA_character_, character(1))
}

yeo_network_order <- function(networks){
  # Networks in the usual Yeo order: Vis, SomMot, DorsAttn, SalVentAttn, Limbic, Cont, Default, and
  # within a family alphabetical (17 networks: VisCent, VisPeri, SomMotA, SomMotB, ..., DefaultC);
  # other names (e.g. TempPar) after these, in order of first appearance.
  nets = unique(as.character(networks))
  yeo7 = c("Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default")
  fam  = vapply(nets, function(n){ k = which(startsWith(n, yeo7)); if(length(k)) k[1] else Inf }, numeric(1))
  nets[order(fam, ifelse(is.finite(fam), nets, ""), seq_along(nets))]
}

heatmap_Q_yeo <- function(Q, network = NULL, network_order = NULL,
                          title = NULL, fill_name = "Q", show_diag = TRUE, limits = NULL,
                          line_col = "black", line_lwd = 0.4, x_angle = 45,
                          zero_style = "fill", zero_outline = FALSE, ...){

  # Heatmap of a [ d x d ] matrix (e.g. a fitted Q) drawn with heatmap_Wbar(), with the rows and the
  # columns ordered by Yeo network: the regions of a network are next to each other, lines separate
  # the networks and the axes show the network names (one label per block).
  #
  # Q             :  [ d x d ] matrix, Q[i,j] at row i (y-axis, top to bottom) and column j (x-axis)
  # network       :  [ d ] network of each row/column of Q, in the order of the rows of Q;
  #                  NULL (default) = read from rownames(Q), which must be Schaefer parcel names such as
  #                  "7Networks_LH_Vis_1" or "17Networks_RH_DefaultA_PFCm_2"
  # network_order :  order of the networks along the axes; NULL (default) = Yeo order: Vis, SomMot,
  #                  DorsAttn, SalVentAttn, Limbic, Cont, Default (17 networks: VisCent, VisPeri, SomMotA,
  #                  ..., DefaultC), other names after these. Networks left out of network_order are put
  #                  after the listed ones.
  #                  Within a network: left hemisphere before right (if the rownames are Schaefer names),
  #                  then the order of the rows of Q.
  # title         :  plot title (default "Q, regions ordered by Yeo network")
  # fill_name     :  title of the colour legend
  # show_diag     :  FALSE: the diagonal is drawn in grey and left out of the colour scale (useful when
  #                  the momentum effect on the diagonal flattens the colours of the off-diagonal entries)
  # limits        :  c(lo, hi) of the colour scale, e.g. the same for several subjects to compare them;
  #                  NULL = from the data. Values outside are drawn at the nearest limit.
  # line_col, line_lwd : colour and width of the lines between networks
  # x_angle       :  rotation of the network names on the x-axis
  # zero_style, zero_outline, ... : passed to heatmap_Wbar() (defaults suited to a large matrix:
  #                  flat grey fill for the zeros, no perimeter); e.g. zero_style = "none" to not mark them
  #
  # OUTPUT
  #   ggplot object; attribute "order" = permutation applied to the rows and columns of Q
  #   (Q[ord, ord] is the matrix drawn), attribute "network" = network of each drawn row/column.

  Q = as.matrix(Q)
  d = nrow(Q)
  if(ncol(Q) != d) stop("Q must be a square matrix")

  if(is.null(network)){
    if(is.null(rownames(Q))) stop("Q has no rownames: give `network`")
    network = yeo_network_of(rownames(Q))
    if(anyNA(network))
      stop("cannot read the Yeo network from some rownames of Q (e.g. \"", rownames(Q)[is.na(network)][1],
           "\"): give `network`")
  }
  network = as.character(network)
  if(length(network) != d) stop("network must have length ", d)

  if(is.null(network_order)) network_order = yeo_network_order(network)
  network_order = c(intersect(network_order, network), setdiff(unique(network), network_order))

  hemi = if(is.null(rownames(Q))) rep(NA_integer_, d) else      # 1 = LH, 2 = RH, NA = other names
           match(sub("^.*_(LH|RH)_.*$", "\\1", rownames(Q)), c("LH", "RH"))
  ord = order(match(network, network_order), hemi, seq_len(d))   # by network, hemisphere, row of Q
  Qo = Q[ord, ord, drop = FALSE]
  net_o = network[ord]

  # blocks: sizes, boundaries, centres
  sizes   = as.vector(table(factor(net_o, levels = network_order)))
  keep    = sizes > 0
  labs_n  = network_order[keep]; sizes = sizes[keep]
  ends    = cumsum(sizes)
  centres = ends - (sizes - 1) / 2
  bounds  = head(ends, -1) + 0.5

  if(is.null(title)) title = "Q, regions ordered by Yeo network"
  nm = if(!is.null(rownames(Qo))) rownames(Qo) else as.character(ord)

  off = Qo[row(Qo) != col(Qo)]
  if(is.null(limits))
    limits = range(c(0, if(show_diag) Qo else off), na.rm = TRUE)

  p = heatmap_Wbar(Qo, title = title, x_names = nm, y_names = nm,
                   zero_style = zero_style, zero_outline = zero_outline, ...)

  diag_df = data.frame(nodes.x = seq_len(d), nodes.y = seq_len(d))
  p = suppressMessages(
    p +
      {if(!show_diag) geom_tile(data = diag_df, aes(nodes.x, nodes.y), fill = "grey60", inherit.aes = FALSE)} +
      geom_vline(xintercept = bounds, colour = line_col, linewidth = line_lwd) +
      geom_hline(yintercept = bounds, colour = line_col, linewidth = line_lwd) +
      scale_x_continuous(breaks = centres, labels = labs_n, expand = c(0, 0)) +
      scale_y_reverse(breaks = centres, labels = labs_n, expand = c(0, 0)) +
      scale_fill_gradient2(name = fill_name, low = "blue", high = "red", mid = "white", midpoint = 0,
                           limits = limits, oob = scales::squish,
                           guide = guide_colourbar(order = 1)) +
      coord_fixed() +
      theme(axis.ticks = element_blank(),
            axis.text.x = element_text(angle = x_angle,
                                       hjust = if(x_angle == 0) 0.5 else 1,
                                       vjust = if(x_angle == 90) 0.5 else 1))
  )

  attr(p, "order")   = ord
  attr(p, "network") = net_o
  p
}


# ---- directed graph of a matrix (rows = to, columns = from) ------------

plot_matrix_graph <- function(M, direction = "col_to_row",
                              colour_by = "sign",
                              pos_colour = "#F4A582", neg_colour = "#6BAED6",
                              limits = NULL,
                              width_by_weight = FALSE, edge_width = 1.2, width_range = c(0.3, 2.5),
                              edge_tol = 0,
                              coords = NULL, clockwise = FALSE,
                              node_radius = NULL, node_colour = "#1A2A9E", node_fill = "white",
                              node_lwd = 1, label_size = 6,
                              curvature = 0.2, arrow_length = 3,
                              title = NULL, legend = TRUE){

  # Directed graph of the off-diagonal entries of a square matrix, e.g. Q or Wbar: one arrow for each
  # M[i,j] != 0 (i != j), coloured by its sign (or value). The graph drawn next to its heatmap
  # (heatmap_Wbar()) uses the same colours: positive red, negative blue.
  #
  # M          :  [ d x d ] matrix; the diagonal is ignored (no self-loops)
  # direction  :  "col_to_row" (default): M[i,j] is an arrow j -> i (rows = "to", columns = "from"),
  #               as Q[i,j] = effect of node j on node i
  #               "row_to_col": M[i,j] is an arrow i -> j (igraph convention)
  # colour_by  :  "sign" (default): positive arrows in pos_colour, negative in neg_colour
  #               "value": colour on the blue - white - red scale of heatmap_Wbar(), 0 = white
  #               (arrows close to 0 are then pale)
  # limits     :  colour_by = "value": c(lo, hi) of the colour scale (same limits for several plots
  #               to compare them); NULL = c(-m, m), m = largest |M[i,j]|
  # width_by_weight : if TRUE the width of an arrow grows with |M[i,j]| (from width_range[1] at 0 to
  #               width_range[2] at the largest |M[i,j]|, or max(|limits|)); if FALSE all arrows
  #               have width edge_width
  # edge_tol   :  entries with |M[i,j]| <= edge_tol are not drawn
  # coords     :  [ d x 2 ] node positions; NULL = on a circle, node 1 at the top, the next ones
  #               counter-clockwise (clockwise = TRUE for the other way)
  # node_radius:  radius of the nodes in the units of the coordinates (default from the number of nodes)
  # node_colour, node_fill, node_lwd, label_size : look of the nodes and of their labels
  #               (labels: rownames(M), else colnames(M), else 1:d)
  # curvature  :  curvature of the arrows; with curvature != 0 the arrows i -> j and j -> i do not overlap
  # arrow_length : length of the arrow heads (mm)
  # legend     :  FALSE to hide the legend
  #
  # OUTPUT
  #   ggplot object
  #
  # e.g. the matrix  (rows = to, columns = from)
  #   M = rbind(A = c( 0, -1, 1),
  #             B = c( 1,  0, 1),
  #             C = c( 0, -1, 0)); colnames(M) = rownames(M)
  #   plot_matrix_graph(M)    # A -> B, C -> A, C -> B positive; B -> A, B -> C negative

  M = as.matrix(M)
  d = nrow(M)
  if(ncol(M) != d) stop("M must be a square matrix")
  direction = match.arg(direction, c("col_to_row", "row_to_col"))
  colour_by = match.arg(colour_by, c("sign", "value"))

  labs_n = if(!is.null(rownames(M))) rownames(M) else if(!is.null(colnames(M))) colnames(M) else seq_len(d)
  labs_n = as.character(labs_n)
  if(any(abs(diag(M)) > edge_tol, na.rm = TRUE))
    message("plot_matrix_graph(): the diagonal of M is not drawn (no self-loops)")

  # ---- nodes ----
  if(is.null(coords)){
    a = pi / 2 + (if(clockwise) -1 else 1) * 2 * pi * (seq_len(d) - 1) / d
    coords = cbind(cos(a), sin(a))
  } else {
    coords = as.matrix(coords)
    if(nrow(coords) != d || ncol(coords) != 2) stop("coords must be a [ d x 2 ] matrix")
  }
  nx = coords[, 1]; ny = coords[, 2]
  span = max(diff(range(nx)), diff(range(ny)), 1e-8)
  if(is.null(node_radius)){
    min_dist = if(d > 1) min(dist(coords)[dist(coords) > 0]) else span
    node_radius = min(0.2 * min_dist, 0.15 * span)
  }

  # ---- edges ----
  keep = abs(M) > edge_tol & row(M) != col(M) & is.finite(M)
  idx  = which(keep, arr.ind = TRUE)
  from = if(direction == "col_to_row") idx[, 2] else idx[, 1]
  to   = if(direction == "col_to_row") idx[, 1] else idx[, 2]
  w    = M[keep]

  edges = data.frame(x = nx[from], y = ny[from], xend = nx[to], yend = ny[to], w = w)
  if(nrow(edges)){
    len = sqrt((edges$xend - edges$x)^2 + (edges$yend - edges$y)^2)
    ux = (edges$xend - edges$x) / len; uy = (edges$yend - edges$y) / len
    s = 1.25 * node_radius                                  # arrows start and end outside the nodes
    edges = transform(edges, x = x + s * ux, y = y + s * uy, xend = xend - s * ux, yend = yend - s * uy)
    edges$sign = factor(ifelse(edges$w > 0, "positive", "negative"), levels = c("positive", "negative"))
    edges = edges[order(abs(edges$w)), ]                    # strongest arrows on top
  }

  if(is.null(limits)) limits = c(-1, 1) * max(abs(w), 1e-12)
  wmax = max(abs(limits))
  edges$aw = pmin(abs(edges$w), wmax)

  circles = .circle_polygons(nx, ny, rep(node_radius, d))
  pad = node_radius * 1.6

  # ---- plot ----
  edges$col = if(colour_by == "sign") edges$sign else edges$w
  edge_aes = if(width_by_weight) aes(x = x, y = y, xend = xend, yend = yend, colour = col, linewidth = aw) else
                                 aes(x = x, y = y, xend = xend, yend = yend, colour = col)

  p = ggplot() +
    {if(nrow(edges))
      if(width_by_weight)
        geom_curve(data = edges, mapping = edge_aes, curvature = curvature, lineend = "round",
                   arrow = grid::arrow(length = grid::unit(arrow_length, "mm"), type = "open"))
      else
        geom_curve(data = edges, mapping = edge_aes, curvature = curvature, lineend = "round",
                   linewidth = edge_width,
                   arrow = grid::arrow(length = grid::unit(arrow_length, "mm"), type = "open"))} +
    geom_polygon(data = circles, aes(x, y, group = id), fill = node_fill, colour = node_colour,
                 linewidth = node_lwd) +
    geom_text(data = data.frame(x = nx, y = ny, lab = labs_n), aes(x, y, label = lab),
              colour = node_colour, size = label_size, fontface = "bold") +
    {if(colour_by == "sign")
      scale_colour_manual(name = "sign", values = c(positive = pos_colour, negative = neg_colour), drop = TRUE)
     else
      scale_colour_gradient2(name = "weight", low = "blue", mid = "white", high = "red", midpoint = 0,
                             limits = limits, oob = scales::squish)} +
    {if(width_by_weight) scale_linewidth(name = "|weight|", range = width_range, limits = c(0, wmax))} +
    coord_fixed(xlim = range(nx) + c(-pad, pad), ylim = range(ny) + c(-pad, pad), clip = "off") +
    labs(title = title) +
    theme_void() +
    theme(plot.margin = margin(10, 10, 10, 10),
          legend.position = if(legend) "right" else "none")

  p
}
