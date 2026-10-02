library(here)
library(tidygraph)
library(ggraph)

source(here::here("functions/GrOU_functions_reorganized.R"))
source(here::here("functions/GrOU_plots.R"))
source(here::here("functions/GVAR_functions.R"))  # for mat_to_par

# setting -----------------------------------------------------------------

if (!exists("Tsec")) Tsec = 100
if (!exists("d"))    d = 20

## outputs path
if (!exists("out_path"))
  out_path = here::here(paste0("simulation_studies/GrOU/W",d,"/Tsec", Tsec))


## load setting info
if (!exists("R"))
  load(here::here(out_path, "setting_info.RData"))

## load sample
if (!exists("sampling_freq_on_sim")) sampling_freq_on_sim <- 1/1000
sampling_info    <- readRDS(here::here(out_path, paste0("D",1/sampling_freq_on_sim,"_sampling_info.rds")))
sampled_interval <- sampling_info$sampled_interval
n.obs            <- sampling_info$n.obs

## load fit
if (!exists("lam_fixed")) lam_fixed = 1

if (!exists("rho_adapt_fixed")) rho_adapt_fixed = 1

if (!exists("Bstima")) Bstima = 10

fit_type = paste0("D", 1/sampling_freq_on_sim,
                  "_rep", Bstima,
                  "_CAL_gamma0_fixed_lam",format_dec_for_filename(lam_fixed), "_rho",format_dec_for_filename(rho_adapt_fixed))

results = readRDS(here::here(out_path, paste0(fit_type,".rds")))
results = cal_cv_summary

n.obs.stima = 1000

#fit = readRDS(here::here(out_path, "cal_cv_checkpoint.rds"))
#B = fit$B
#fit = fit$results

# one fit ----------------------------------------------------

gammahat = results$gammahat            # [ q x B ]   matrix
kappahat = results$kappahat            # [ d^2 x B ] matrix

## results summary -------------------------------------------------------
summ = grou_summary(gammahat, gamma0, kappahat, Q, theta0, R, nT = n.obs.stima)


## boxplot gammahat -------------------------------------------------------

box_gammhat_obj = box_gammahat(t(gammahat), gamma0, sampling_freq_on_sim, n.obs.stima,
                               title = "Boxplot gammahat")

# print(box_gammhat_obj)

ggsave(here(out_path, paste0(fit_type,"_boxplot_gammahat.pdf")), plot = box_gammhat_obj, width = 12, height = 6)




## boxplot kappahat -------------------------------------------------------
# box_kappahat_obj = box_gammahat(t(kappahat), c(Q), sampling_freq_on_sim, n.obs.stima,
#                                 title = "Boxplot kappahat")
# print(box_kappahat_obj)
# 
# ggsave(here(out_path, paste0(fit_type,"_boxplot_kappahat.pdf")), plot = box_kappahat_obj, width = 12, height = 6)


## boxplots theta ----------------------------------------------------------

params = list()
theta_df = matrix(NA, nrow = ncol(kappahat), ncol = 2)
colnames(theta_df) = c("network", "momentum")

for(i in (1:ncol(kappahat))){
  params[[i]] = mat_to_par(matrix(kappahat[,i], ncol=d))
  theta_df[i,1] = params[[i]]$theta1
  theta_df[i,2] = params[[i]]$theta2
}

# option 1 -- one plot per parameter
# box_thetahat(theta_df, theta0, sigmaeps, sampling_freq_on_sim, n.obs.stima,
#              ylim_ = list(range(theta_df[,1]), range(theta_df[,2])) )

#option 2 -- all parameters in one plot, consistent with gammahat e kappahat
box_thetahat_obj = box_gammahat(theta_df, theta0, sampling_freq_on_sim, n.obs.stima,
                                title = "Boxplot thetahat")
# print(box_thetahat_obj)

ggsave(here(out_path, paste0(fit_type, "_boxplot_thetahat.pdf")), plot = box_thetahat_obj, width = 12, height = 6)



## zeroes ------------------------------------------------------------------
Qhat = sapply(1:Bstima, function(i) matrix(kappahat[,i], nrow = d), simplify = "array")
diamont_zeroes = pmat2_zeroes(Qhat, mat0 = Q, main = "Proportion of zeroes")

# diamont_zeroes

ggsave(here(out_path, paste0(fit_type, "_diamont_zeroes.pdf")), plot = diamont_zeroes, width = 12, height = 12)


## support recovery ---------------------------------------------------
support_recovery_rates(c(Q), kappahat)


## best lambda and rho ---------------------------------------------------
# table(results$best_lambda)
# table(results$best_rho_adapt)

## ADMM checks ---------------------------------------------------

### residuals ---------------------------------------------------


### n.iter ---------------------------------------------------
#cat("\n Average number of iterations: ", sapply(results$fits, function(x) x$fit$niter) %>% mean())
cat("\n Average number of iterations: ", sapply(results$cv_fits, function(x) x$fit$niter) %>% mean())

### avg time ---------------------------------------------------
cat("\n Average elapsed time: ", results$time_avg)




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
# # boxplots to compare multiple fits ---------------------------------------
# ## e.g. different estimation methods or different values of hyperparameters
# 
# 
# ## boxplots gammahat -------------------------------------------------------
# obj_box_gammahat_lambda = 
#   box_gammahat_lambda(gammahat.cal.lams, gamma0, lambda_values = lambda_seq,
#                     sampled_interval = sampled_interval, n.obs = n.obs,
#                     title = "Gamma-hat across lambda")
# 
# print(obj_box_gammahat_lambda)
# 
# ggsave(here(out_plots_path, "D1000_CAL_lams_boxplot_gammahat.pdf"), plot = obj_box_gammahat_lambda, width = 12, height = 6)
# 
# 
# ## boxplots kappahat -------------------------------------------------------
# gammahat.cal.lams.reshape      <- gammahat.cal.lams
# dim(gammahat.cal.lams.reshape) <- c(q, rep * length(lambda_seq))
# 
# kappahat <- R %*% gammahat.cal.lams.reshape              # d^2 x (rep*n.lam)
# kappahat <- array(kappahat, dim = c(n^2, rep, length(lambda_seq)))
# 
# obj_box_kappahat_lambda = 
#   box_gammahat_lambda(kappahat, c(Q), lambda_values = lambda_seq,
#                     sampled_interval = sampled_interval, n.obs = n.obs,
#                     title = "Kappa-hat across lambda")
# print(obj_box_kappahat_lambda)
# 
# ggsave(here(out_plots_path, "D1000_CAL_lams_boxplot_kappahat.pdf"), plot = obj_box_kappahat_lambda, width = 12, height = 6)
# 
# 
# 
# ## boxplots theta ----------------------------------------------------------
# 
# params = list()
# theta_df = array(NA, dim = c(2, rep, length(lambda_seq) ))
# 
# effects_df <- array(NA_real_, dim = c(2, rep, length(lambda_seq)))
# W_hats     <- array(NA_real_, dim = c(n^2, rep, length(lambda_seq)))
# 
# for (i in 1:length(lambda_seq)) {
#   for (r in 1:rep) {
#     mat <- matrix(kappahat[, r, i], nrow = n, ncol = n)
#     res <- mat_to_par(mat)
#     
#     effects_df[1, r, i] <- res$theta1    # momentum effect
#     effects_df[2, r, i] <- res$theta2    # network effect
#     W_hats[, r, i]      <- as.vector(res$Wbar)
#   }
# }
# 
# obj_box_thetahat_lambda = 
#   box_gammahat_lambda(effects_df, theta0, lambda_values = lambda_seq,
#                     sampled_interval = sampled_interval, n.obs = n.obs,
#                     title = "Effects across lambda")
# print(obj_box_thetahat_lambda)
# ggsave(here(out_plots_path, "D1000_CAL_lams_boxplot_thetahat.pdf"), plot = obj_box_thetahat_lambda, width = 12, height = 6)
# 
# 
# ## zeroes ------------------------------------------------------------------
# for( l in 1:length(lambda_seq)){
#   
#   Qhat = sapply(1:rep, function(i) matrix(z.cal.lams[,i,l], nrow = n), simplify = "array")
#   pmat2_zeroes(Qhat, mat0 = Q, main = paste0("\n constrained LASSO - lambda = ", lambda_seq[l]))
# }
# 
