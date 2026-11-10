### graph simulation


# packages ----------------------------------------------------------------

library(here)
library(igraph)
library(tidygraph)
library(ggraph)

source(here::here("functions", "graph_functions.R"))
# rW() in graph_functions.R is now the one of GVAR_functions.R: it reproduces the saved
# W_3nodes.csv, W_5nodes.csv and W_20nodes.csv with the calls below.
# TO DO: W_10nodes.csv is not reproduced by rW(10, adj = TRUE, sparsity = 80, seed = 1)


# simulate W --------------------------------------------------------------

## GROU --- setting with known W
n = 70
sparsity = 0.9*n^2
W <- rW(n=n, adj = FALSE, sparsity = sparsity, seed = 2)
rownames(W) <- colnames(W) <- paste0("",1:n)
write.csv(W, file = here("simulation_scripts", "graph", paste0("W_",n,"nodes.csv")),
          row.names = FALSE)


## GROU --- setting with unknown W
n = 3
sparsity = round(3^2*0.4)
W <- rW(n=n, adj = TRUE, sparsity = sparsity, seed = 2)
write.csv(W, file = here("simulation_scripts", "graph", paste0("W_",n,"nodes.csv")),
          row.names = FALSE)

n = 5
sparsity = round(25*0.4)
W <- rW(n=n, adj = TRUE, sparsity = sparsity, seed = 2)
write.csv(W, file = here("simulation_scripts", "graph", paste0("W_",n,"nodes.csv")),
          row.names = FALSE)

n = 20
sparsity = round((n^2)*0.7)
W <- rW(n=n, adj = TRUE, sparsity = sparsity, seed = 2)
write.csv(W, file = here("simulation_scripts", "graph", paste0("W_",n,"nodes.csv")),
          row.names = FALSE)


## GROU --- unknown W, sparser network with 20 nodes
# 87.5% zeros instead of 70%: 50 non-zero entries (25 undirected edges) instead of 120, every
# node has 1 to 4 neighbours and the graph is connected. Same seed as W_20nodes.csv, so its
# edges are a subset of the edges of that network. After row-normalisation the entries of
# theta1 * Wbar are 0.5 / (number of neighbours): 0.125 to 0.5 with theta1 = 0.5, against
# 0.056 to 0.25 for W_20nodes.csv -> the signal sits on fewer, larger entries of Q.
# Used by cGrOU_main.R with graph_tag <- "sparse".
n = 20
sparsity = round((n^2)*0.875)
W <- rW(n=n, adj = TRUE, sparsity = sparsity, seed = 2)
rownames(W) <- colnames(W) <- paste0("",1:n)
stopifnot(all(rowSums(W) > 0))            # no isolated node (row-normalisation needs it)
write.csv(W, file = here("simulation_scripts", "graph", paste0("W_",n,"nodes_sparse.csv")),
          row.names = FALSE)
# plot: run this block, then the ggraph code below, and save it with the commented ggsave()
# at the end of the script (network_20nodes_sparse.pdf)


## gSVAR
n = 10
sparsity = 80
W = rW(n, adj = TRUE, sparsity = sparsity, seed = 1)
rownames(W) <- colnames(W) <- paste0("",1:n)

write.csv(W,
          file = here("simulation_scripts", "graph", paste0("W_",n,"nodes_", sparsity, "s.csv")),
          row.names = FALSE, col.names = FALSE)


# plot graph --------------------------------------------------------------

graph <- graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE)
#pdf(here("simulation_scripts", "graph", paste0("W_",n,"nodes_", sparsity, "s.pdf")), width = 8, height = 6)
plot.igraph(graph, main = "Graph structure",
            vertex.color = "#D8D0F0",
            vertex.size = 10)
#dev.off()

graph <- as_tbl_graph(W)

ggraph(graph, layout = "stress") +
  geom_edge_link(
    aes(color = weight, width = weight),
    alpha = 0.8
  ) +
  geom_point(data = data.frame(x = -Inf, y = -Inf, w = 0),
             aes(x = -Inf, y = -Inf, fill = 0), shape = NA, inherit.aes = FALSE) +
  scale_edge_color_gradientn(
    colours = c("#FEF3D0", "#FCCF6B", "#F5A623")
,
    guide = "none"
  ) +
  scale_edge_width(range = c(0.3, 1.5), guide = "none") +
  scale_fill_gradientn(
    colours = c("#FEF3D0", "#FCCF6B", "#F5A623")
,
    name = "Edge weight",
    limits = range(W[W>0]),
    guide = guide_colorbar(
      barwidth = 8, barheight = 0.8,
      title.position = "top", title.hjust = 0.5,
      ticks = FALSE, frame.colour = NA
    )
  ) +
  geom_node_point(shape = 21, size = 10, fill = "#D8D0F0", color = "#D8D0F0", stroke = 2) +
  #geom_node_label(aes(label = name), fill = NA, fontface = "bold", size = 4) +
  geom_node_text(
    aes(label = name),
    fontface = "bold",
    size = 4
  )+
  theme_graph(base_family = "sans") +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9)
  )

ggsave(
  filename = here("simulation_scripts", "graph", paste0("W_",n,"nodes_", sparsity, "s.pdf")),    
  width = 7,
  height = 7,
  dpi = 300                         # only matters for .png
)

# sparse 20-node network (W_20nodes_sparse.csv): same plot, saved as
# ggsave(
#   filename = here("simulation_scripts", "graph", paste0("network_",n,"nodes_sparse.pdf")),
#   width = 7,
#   height = 7,
#   dpi = 300
# )
