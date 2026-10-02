### all functions related to the graph and not with the processes



# generate W --------------------------------------------------------------

rW <- function(n, p = 0.5, directed = FALSE, adj = TRUE, sparsity = 0, seed = 1){
  
  # sparsity should be a number between 0 and n^2 that indicates the number of zeros in the matrix
  
  set.seed(seed)
  vec_edges = runif(n^2)
  
  W = matrix(vec_edges, nrow = n, ncol=n)
  diag(W) <- 0
  
  if(adj)
    W = matrix(W < p)
  
  if(directed == FALSE)
    W[lower.tri(W)] = t(W)[lower.tri(W)]
  
  if(sparsity > 0){
    s_max = max(sort(W[which(W!= 0)])[1:sparsity])
    W = ifelse(W > s_max, W, 0)
  }
  
  return(W)
}
