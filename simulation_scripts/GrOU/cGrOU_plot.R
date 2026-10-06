# summary tables and plots of constrained GrOU fits --- Monte Carlo replicates
#
# Reads <out_path>/<fit_tag>.rds written by cGrOU_fit.R and works for the three
# fit methods ("mef", "cal_grid", "cal_cv", "cal_bic"). Writes
#   <out_path>/<fit_tag>_summary.csv          one row per fit configuration
#   <out_path>/<fit_tag>_selected.csv         "cal_cv", "cal_bic": selected (lambda, rho_adapt)
#   <out_path>/<fit_tag>_bic.csv              "cal_bic": BIC and degrees of freedom over the grid
#   <out_path>/plots/<fit_tag>_*.pdf

library(here)
library(ggplot2)
#library(tidygraph)   # only for the (commented) network plots at the end
#library(ggraph)

source(here::here("functions/GrOU_functions_reorganized.R"))
source(here::here("functions/GrOU_plots.R"))
source(here::here("functions/GVAR_functions.R"))  # for mat_to_par, pmat2_zeroes

# setting -----------------------------------------------------------------

if (!exists("Tsec")) Tsec <- 100
if (!exists("d"))    d <- 20

## outputs path
if (!exists("graph_tag")) graph_tag <- ""    # which network with d nodes, see cGrOU_main.R
if (!exists("out_path"))
  out_path <- here::here("results", "GrOU",
                         paste0("W", d, if (nzchar(graph_tag)) paste0("_", graph_tag)),
                         paste0("Tsec", Tsec))

## load setting info: Tsec, delta, nT, W, d, theta0, Q, R, gamma0, q, sigmaeps
load(file.path(out_path, "setting_info.RData"))

## load sample info
if (!exists("sampling_freq_on_sim")) sampling_freq_on_sim <- 1/1000
D_tag <- paste0("D", round(1 / sampling_freq_on_sim))
sampling_info    <- readRDS(file.path(out_path, paste0(D_tag, "_sampling_info.rds")))
sampled_interval <- sampling_info$sampled_interval
n.obs            <- sampling_info$n.obs

## which fit: same settings (and same defaults) as cGrOU_fit.R
if (!exists("fit_method"))     fit_method     <- "cal_cv"
if (!exists("adapt_weights"))  adapt_weights  <- "mef"
if (!exists("lambda_grid"))    lambda_grid    <- 10^(seq(-1, 1, length.out = 5))
if (!exists("rho_adapt_grid")) rho_adapt_grid <- c(0.5, 1, 2)
if (!exists("Bstima"))         Bstima         <- sampling_info$B
if (!exists("n.obs.stima"))    n.obs.stima    <- n.obs

if (!exists("scale_by_n"))     scale_by_n     <- FALSE
if (!exists("step_control"))   step_control   <- FALSE

if (!exists("plots_per_grid_point")) plots_per_grid_point <- TRUE

fit_tag <- grou_fit_tag(fit_method, adapt_weights,
                        sort(unique(lambda_grid)),
                        if (adapt_weights == "none") 1 else sort(unique(rho_adapt_grid)),
                        sampling_freq = sampling_freq_on_sim, B = Bstima, n.obs = n.obs.stima,
                        scale_by_n = (fit_method != "mef") && scale_by_n,
                        step_control = step_control)

## load fit
fit_res <- readRDS(file.path(out_path, paste0(fit_tag, ".rds")))
meta    <- fit_res$meta

plots_path <- file.path(out_path, "plots")
dir.create(plots_path, recursive = TRUE, showWarnings = FALSE)

cat("\n ================ results: ", fit_tag, " ================\n")


# common layout -------------------------------------------------------------
# estimates as arrays [ . x Bstima x G ], G = number of fit configurations:
#   "mef", "cal_cv", "cal_bic" : G = 1
#   "cal_grid"      : G = number of (lambda, rho_adapt) values

gammahat_arr <- fit_res$gammahat
kappahat_arr <- fit_res$kappahat
if (length(dim(gammahat_arr)) == 2) {
  dim(gammahat_arr) <- c(dim(gammahat_arr), 1)
  dim(kappahat_arr) <- c(dim(kappahat_arr), 1)
}
G <- dim(gammahat_arr)[3]

niter_mat <- matrix(fit_res$niter, nrow = Bstima)          # Bstima x G

if (fit_method == "cal_grid") {
  grid <- fit_res$grid
} else {
  grid <- data.frame(lambda = NA_real_, rho_adapt = NA_real_)
}
if (adapt_weights == "none") grid$rho_adapt <- NA_real_    # plain lasso: no rho_adapt

## labels of the fit configurations (titles, file names, x axis)
point_label <- function(g, sep = ", ") {
  lab <- c(if (!is.na(grid$lambda[g]))    paste0("lambda = ", signif(grid$lambda[g], 4)),
           if (!is.na(grid$rho_adapt[g])) paste0("rho_adapt = ", signif(grid$rho_adapt[g], 4)))
  paste(lab, collapse = sep)
}
point_tag <- function(g) {
  if (G == 1) return("")
  paste0("_lam", format_dec_for_filename(grid$lambda[g]),
         if (!is.na(grid$rho_adapt[g])) paste0("_rho", format_dec_for_filename(grid$rho_adapt[g])))
}
method_label <- switch(fit_method,
                       mef      = "cMEF",
                       cal_grid = ,
                       cal_cv   = ,
                       cal_bic  = switch(adapt_weights, mef = "CAL", gamma0 = "CAL (oracle weights)",
                                         none = "constrained lasso"))
if (fit_method == "cal_cv")  method_label <- paste(method_label, "- CV")
if (fit_method == "cal_bic") method_label <- paste(method_label, "- BIC")
if (step_control)            method_label <- paste(method_label, "(step control)")


# one fit configuration at a time ---------------------------------------------

summary_rows <- vector("list", G)
theta_arr    <- array(NA_real_, dim = c(2, Bstima, G),
                      dimnames = list(c("network", "momentum"), NULL, NULL))

for (g in seq_len(G)) {

  gammahat <- matrix(gammahat_arr[, , g], ncol = Bstima)      # [ q x B ]   matrix
  kappahat <- matrix(kappahat_arr[, , g], ncol = Bstima)      # [ d^2 x B ] matrix

  # replicates whose fit failed are stored as NA by cGrOU_fit.R
  ok <- colSums(is.na(gammahat)) == 0 & colSums(is.na(kappahat)) == 0
  if (!any(ok)) {
    warning("no valid fit for ", point_label(g), " -- skipped")
    next
  }
  gammahat <- gammahat[, ok, drop = FALSE]
  kappahat <- kappahat[, ok, drop = FALSE]
  B_ok     <- sum(ok)

  main_g <- paste0(method_label, if (nzchar(point_label(g))) paste0(" - ", point_label(g)))
  cat("\n ---------------- ", main_g, " ----------------")

  ## results summary -------------------------------------------------------
  summ <- grou_summary(gammahat, gamma0, kappahat, Q, theta0, R, nT = n.obs.stima)

  theta_df <- summ$theta_df
  colnames(theta_df) <- c("network", "momentum")
  theta_arr[, ok, g] <- t(theta_df)

  ## support recovery -------------------------------------------------------
  supp <- support_recovery_rates(c(Q), kappahat)

  ## ADMM checks: n.iter ------------------------------------------------------
  niter_g <- niter_mat[ok, g]

  summary_rows[[g]] <- data.frame(
    fit_method    = fit_method,
    adapt_weights = if (fit_method == "mef") NA_character_ else adapt_weights,
    n.obs         = n.obs.stima,
    lambda        = grid$lambda[g],
    rho_adapt     = grid$rho_adapt[g],
    n.rep         = B_ok,
    t(summ$bias_mse),                                  # bias/mse theta1 (network), theta2 (momentum), mean.mse.gamma
    mean.mse.kappa        = mean(colSums((kappahat - c(Q))^2)),
    prop.support.kept     = supp$mean_prop_support_included,  # avg share of true non-zeros estimated non-zero
    prop.zeros.found      = supp$mean_prop_zero_included,     # avg share of true zeros estimated zero
    prop.rep.support.kept = supp$prop_is_support_included,    # share of replicates keeping ALL true non-zeros
    prop.rep.zeros.found  = supp$prop_is_zero_included,       # share of replicates finding ALL true zeros
    mean.niter            = mean(niter_g),
    prop.maxiter          = if (fit_method == "mef") mean(niter_g >= meta$maxiter.mef)
                            else mean(niter_g >= meta$maxiter.cal),  # share of fits stopped by maxiter
    row.names = NULL
  )

  if (G > 1 && !plots_per_grid_point) next

  ## boxplot gammahat -------------------------------------------------------
  gammahat_t <- t(gammahat)
  colnames(gammahat_t) <- paste0("V", seq_len(q))
  box_gammhat_obj <- box_gammahat(gammahat_t, gamma0, sampled_interval, n.obs.stima,
                                  title = paste0("Boxplot gammahat - ", main_g))
  # print(box_gammhat_obj)
  ggsave(file.path(plots_path, paste0(fit_tag, point_tag(g), "_boxplot_gammahat.pdf")),
         plot = box_gammhat_obj, width = 12, height = 6)

  ## boxplot kappahat -------------------------------------------------------
  # box_kappahat_obj = box_gammahat(t(kappahat), c(Q), sampled_interval, n.obs.stima,
  #                                 title = "Boxplot kappahat")
  # print(box_kappahat_obj)
  #
  # ggsave(file.path(plots_path, paste0(fit_tag, point_tag(g), "_boxplot_kappahat.pdf")), plot = box_kappahat_obj, width = 12, height = 6)

  ## boxplots theta ----------------------------------------------------------
  # option 1 -- one plot per parameter
  # box_thetahat(theta_df, theta0, sigmaeps, sampled_interval, n.obs.stima,
  #              ylim_ = list(range(theta_df[,1]), range(theta_df[,2])) )

  # option 2 -- all parameters in one plot, consistent with gammahat e kappahat
  box_thetahat_obj <- box_gammahat(theta_df, theta0, sampled_interval, n.obs.stima,
                                   title = paste0("Boxplot thetahat - ", main_g))
  # print(box_thetahat_obj)
  ggsave(file.path(plots_path, paste0(fit_tag, point_tag(g), "_boxplot_thetahat.pdf")),
         plot = box_thetahat_obj, width = 12, height = 6)

  ## zeroes ------------------------------------------------------------------
  Qhat <- sapply(1:B_ok, function(i) matrix(kappahat[, i], nrow = d), simplify = "array")
  diamont_zeroes <- pmat2_zeroes(Qhat, mat0 = Q, main = paste0("Proportion of zeroes - ", main_g))
  # diamont_zeroes
  ggsave(file.path(plots_path, paste0(fit_tag, point_tag(g), "_diamont_zeroes.pdf")),
         plot = diamont_zeroes, width = 12, height = 12)
}


# summary table -----------------------------------------------------------

summary_tab <- do.call(rbind, summary_rows)

cat("\n\n ---------------- summary ----------------\n")
print(summary_tab, digits = 4, row.names = FALSE)

write.csv(summary_tab, file.path(out_path, paste0(fit_tag, "_summary.csv")), row.names = FALSE)

### avg time ---------------------------------------------------
cat("\n Average elapsed time per replicate (sec): ", round(fit_res$time_avg, 2),
    if (fit_method == "cal_grid" && G > 1) paste0(" (whole grid, ", G, " fits)"),
    if (fit_method == "cal_cv")  " (CV + final fit)",
    if (fit_method == "cal_bic") " (whole grid)", "\n")

n_failed <- sum(is.na(niter_mat))
if (n_failed > 0) cat("\n Failed fits (stored as NA): ", n_failed, "\n")


# selected lambda and rho ("cal_cv", "cal_bic") ---------------------------------

if (fit_method %in% c("cal_cv", "cal_bic")) {
  selected <- list(lambda = fit_res$best_lambda)
  if (adapt_weights != "none") selected$rho_adapt <- fit_res$best_rho_adapt
  selected_tab <- as.data.frame(table(selected), responseName = "n.rep", stringsAsFactors = FALSE)
  selected_tab <- selected_tab[selected_tab$n.rep > 0, ]
  cat("\n Selected (lambda, rho_adapt) across replicates:\n")
  print(selected_tab, row.names = FALSE)
  write.csv(selected_tab, file.path(out_path, paste0(fit_tag, "_selected.csv")), row.names = FALSE)
}


# BIC over the grid ("cal_bic") -------------------------------------------------
# one row per (lambda, rho_adapt), averaged over the replicates:
#   delta.bic  : BIC minus the smallest BIC of the same replicate (0 = selected)
#   df         : degrees of freedom, cal_df()  (true model: cal_df(c(Q), R))
#   n.selected : number of replicates in which this pair was selected

if (fit_method == "cal_bic") {
  bic_list <- lapply(fit_res$fits, function(x) x$bic$summary)
  bic_list <- bic_list[!vapply(bic_list, is.null, logical(1))]

  if (length(bic_list) > 0) {
    bic_all <- do.call(rbind, lapply(bic_list, function(s) {
      s$delta.bic <- s$bic - min(s$bic, na.rm = TRUE)
      s$selected  <- seq_len(nrow(s)) == which.min(s$bic)
      s
    }))
    bic_tab <- do.call(rbind, lapply(split(bic_all, list(bic_all$lambda, bic_all$rho_adapt), drop = TRUE),
                                     function(s) data.frame(
                                       lambda         = s$lambda[1],
                                       rho_adapt      = s$rho_adapt[1],
                                       n.selected     = sum(s$selected),
                                       mean.delta.bic = mean(s$delta.bic, na.rm = TRUE),
                                       mean.df        = mean(s$df, na.rm = TRUE),
                                       mean.n.zero    = mean(s$n_zero, na.rm = TRUE),
                                       mean.sigma2hat = mean(s$sigma2hat, na.rm = TRUE),
                                       prop.converged = mean(s$converged, na.rm = TRUE))))
    bic_tab <- bic_tab[order(bic_tab$rho_adapt, bic_tab$lambda), ]
    rownames(bic_tab) <- NULL
    if (adapt_weights == "none") bic_tab$rho_adapt <- NULL

    cat("\n BIC over the grid, averaged over replicates (true model: df = ", cal_df(c(Q), R),
        ", zeros = ", sum(Q == 0), "):\n", sep = "")
    print(bic_tab, digits = 4, row.names = FALSE)
    write.csv(bic_tab, file.path(out_path, paste0(fit_tag, "_bic.csv")), row.names = FALSE)
  }
}


# boxplots to compare the fit configurations ("cal_grid", G > 1) ----------------

if (G > 1) {

  grid_labels <- vapply(seq_len(G), point_label, character(1), sep = "\n")

  ## boxplots theta ----------------------------------------------------------
  obj_box_thetahat_grid <-
    box_gammahat_lambda(theta_arr, theta0, lambda_values = grid_labels,
                        sampled_interval = sampled_interval, n.obs = n.obs.stima,
                        title = paste0("Effects across the grid - ", method_label)) +
    xlab(NULL)
  # print(obj_box_thetahat_grid)
  ggsave(file.path(plots_path, paste0(fit_tag, "_grid_boxplot_thetahat.pdf")),
         plot = obj_box_thetahat_grid, width = max(8, 1.2 * G), height = 6)

  ## boxplots gammahat -------------------------------------------------------
  # one facet per component of gamma: only readable for small q
  if (q <= 30) {
    obj_box_gammahat_grid <-
      box_gammahat_lambda(gammahat_arr, gamma0, lambda_values = grid_labels,
                          sampled_interval = sampled_interval, n.obs = n.obs.stima,
                          title = paste0("Gamma-hat across the grid - ", method_label)) +
      xlab(NULL)
    # print(obj_box_gammahat_grid)
    ggsave(file.path(plots_path, paste0(fit_tag, "_grid_boxplot_gammahat.pdf")),
           plot = obj_box_gammahat_grid, width = 16, height = 12)
  }
}



## mean estimated graph network --------------------------------------------

## more complex because you have to deal with directed graph and negative weights

# upload true W to keep the same position
# W <- read.csv2(here("graph", "W_10nodes.csv"), sep=",", dec = ".")
# W <- as.matrix(W)
# Wbar <- (rowSums(W)^(-1) %>% diag()) %*% W
# 
# 
# W.hat = sapply(1:rep, function(i) params[[i]]$Wbar)
# W.hat.mean = matrix(rowMeans(W.hat), ncol = n)
# W.hat.mean = ifelse(W.hat.mean >= 0, W.hat.mean, 0)
# 
# graph.hat <- graph_from_adjacency_matrix(W.hat.mean, mode = "directed", weighted = TRUE)
# plot.igraph(
#   graph.hat,
#   main = "Estimated graph structure",
#   vertex.color = "#D8D0F0",
#   vertex.size = 10,
#   edge.arrow.size = 0.5
# )
# 
# 
# rownames(W.hat.mean) <- colnames(W.hat.mean) <- paste0("",1:n)
# rownames(Wbar) <- colnames(Wbar) <- paste0("", 1:n)
# 
# graph1 <- as_tbl_graph(W.hat.mean, directed = TRUE)
# graph2 <- as_tbl_graph(Wbar, directed = TRUE)
# 
# set.seed(123)
# layout <- create_layout(graph2, layout = "stress")
# 
# 
# ggraph(graph1, layout = layout) +
#   geom_edge_link(
#     aes(color = weight, width = weight),
#     alpha = 0.8
#   ) +
#   geom_point(data = data.frame(x = -Inf, y = -Inf, w = 0),
#              aes(x = -Inf, y = -Inf, fill = 0), shape = NA, inherit.aes = FALSE) +
#   scale_edge_color_gradientn(
#     colours = c("#FEF3D0", "#FCCF6B", "#F5A623")
#     ,
#     guide = "none"
#   ) +
#   scale_edge_width(range = c(0.3, 1.5), guide = "none") +
#   scale_fill_gradientn(
#     colours = c("#FEF3D0", "#FCCF6B", "#F5A623")
#     ,
#     name = "Edge weight",
#     limits = range(W.hat.mean[W.hat.mean>0]),
#     guide = guide_colorbar(
#       barwidth = 8, barheight = 0.8,
#       title.position = "top", title.hjust = 0.5,
#       ticks = FALSE, frame.colour = NA
#     )
#   ) +
#   geom_node_point(shape = 21, size = 10, fill = "#D8D0F0", color = "#D8D0F0", stroke = 2) +
#   #geom_node_label(aes(label = name), fill = NA, fontface = "bold", size = 4) +
#   geom_node_text(
#     aes(label = name),
#     fontface = "bold",
#     size = 4
#   )+
#   theme_graph(base_family = "sans") +
#   theme(
#     legend.position = "bottom",
#     legend.title = element_text(size = 10),
#     legend.text  = element_text(size = 9)
#   ) +
#   ggtitle("Network estimated")
# 
# 
# 
# ggraph(layout) +
#   geom_edge_link(
#     aes(
#       color = type,
#       width = weight,
#       linetype = type
#     ),
#     alpha = 0.8,
#     arrow = arrow(
#       length = unit(3, "mm"),
#       type = "closed"
#     ),
#     end_cap = circle(3, "mm")
#   ) +
#   geom_node_point(
#     shape = 21,
#     size = 10,
#     fill = "#D8D0F0",
#     color = "#D8D0F0",
#     stroke = 2
#   ) +
#   geom_node_text(
#     aes(label = name),
#     fontface = "bold",
#     size = 4
#   ) +
#   scale_edge_color_manual(
#     values = c(
#       "Estimated" = "#F5A623",
#       "True" = "cadetblue4"
#     )
#   ) +
#   scale_edge_linetype_manual(
#     values = c(
#       "Estimated" = "solid",
#       "True" = "dashed"
#     )
#   ) +
#   scale_edge_width(
#     range = c(0.3, 1.5),
#     guide = "none"
#   ) +
#   theme_graph(base_family = "sans") +
#   theme(
#     legend.position = "bottom"
#   )
# 
# 
# graph1 <- graph_from_adjacency_matrix(
#   W.hat.mean,
#   mode = "directed",
#   weighted = TRUE
# )
# 
# graph2 <- graph_from_adjacency_matrix(
#   W.true,
#   mode = "directed",
#   weighted = TRUE
# )
# 
# 
# graph1 <- graph_from_adjacency_matrix(
#   W.hat.mean,
#   mode = "directed",
#   weighted = TRUE
# )
# 
# graph2 <- graph_from_adjacency_matrix(
#   Wbar,
#   mode = "directed",
#   weighted = TRUE
# )
# E(graph1)$type <- "Estimated"
# E(graph2)$type <- "True"
# 
# graph_combined <- graph1
# 
# graph_combined <- add_edges(
#   graph_combined,
#   as.vector(t(as_edgelist(graph2))),
#   attr = list(
#     weight = E(graph2)$weight,
#     type = "True"
#   )
# )
# 
# graph <- as_tbl_graph(W.hat.mean)
# 
# set.seed(123)
# lay <- create_layout(graph, layout = "stress")
# node_pos <- lay[, c("name", "x", "y")]
# 
# 
# ggsave(
#   filename = here(out_plots_path, "D1000_network_meanWbar.pdf"),    # or .svg, .png
#   width = 7,
#   height = 7,
#   dpi = 300                         # only matters for .png
# )
# 
# 
#
