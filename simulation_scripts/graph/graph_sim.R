### graph simulation


# packages ----------------------------------------------------------------

library(here)
library(igraph)
library(tidygraph)
library(ggraph)

source(here::here("functions", "graph_functions.R"))
# I think there is amistake and the function rW should be the one defined in GVAR_functions.R
# TO DO: check if it gives the networks for n = 10 and n = 5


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


## gSVAR
n = 10
sparsity = 80
W = rW(n, adj = TRUE, sparsity = sparsity, seed = 1)
rownames(W) <- colnames(W) <- paste0("",1:n)


# plot graph --------------------------------------------------------------

graph <- graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE)
pdf(here("simulation_scripts", "graph", "graph_10nodes.pdf"), width = 8, height = 6)
plot.igraph(graph, main = "Graph structure",
            vertex.color = "#D8D0F0",
            vertex.size = 10)
dev.off()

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
  filename = here("simulation_scripts", "graph", paste0("network_",n,"nodes_70s.pdf")),    # or .svg, .png
  width = 7,
  height = 7,
  dpi = 300                         # only matters for .png
)
