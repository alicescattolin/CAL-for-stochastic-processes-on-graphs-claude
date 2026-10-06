### all functions related to the graph and not with the processes



# generate W --------------------------------------------------------------

rW <- function(n, directed = FALSE, adj = TRUE, sparsity = 0, seed = 1){
  # Random graph on n nodes: n x n matrix with zero diagonal.
  #
  #   *n*        : number of nodes
  #   *directed* : FALSE (default) = symmetric matrix (undirected graph)
  #   *adj*      : TRUE = adjacency matrix (0/1); FALSE = uniform weights on the edges
  #   *sparsity* : number of zeros in the matrix, between 0 and n^2 (the diagonal counts).
  #                The n^2 - sparsity entries with the largest uniform draws are kept, so for a
  #                given seed a sparser graph is a sub-graph of a denser one.
  #   *seed*     : seed of the uniform draws
  #
  # Same function as rW() in GVAR_functions.R. It reproduces the saved W_3nodes.csv,
  # W_5nodes.csv and W_20nodes.csv (the previous version here did not: with adj = TRUE it
  # turned W into a one-column matrix).

  set.seed(seed)
  vec_edges = runif(n^2)

  W = matrix(vec_edges, nrow = n, ncol=n)
  diag(W) <- 0

  if(directed == FALSE)
    W[lower.tri(W)] = t(W)[lower.tri(W)]

  if(sparsity > 0){
    s_max = max(sort(W)[1:sparsity])
    if(adj == TRUE){
      W = ifelse(W > s_max, 1, 0)
    } else
      W = ifelse(W > s_max, W, 0)
  }

  return(W)
}
