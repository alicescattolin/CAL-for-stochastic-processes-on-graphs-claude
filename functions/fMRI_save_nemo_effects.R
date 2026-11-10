save_nemo_effects <- function(out_dir, subject, rest, scan_type,
                              momentum, network, node_names = rownames(network)) {
  # Saves the fitted momentum and network effects of one fit (one subject, REST, SCAN_TYPE)
  # in four CSV files in out_dir:
  #   <subject>_momentum.csv      REST, SCAN_TYPE, <estimators>
  #   <subject>_network.csv       REST, SCAN_TYPE, NODE_NAME, <estimators>
  #   all_subjects_momentum.csv   SUBJECT, REST, SCAN_TYPE, <estimators>
  #   all_subjects_network.csv    SUBJECT, REST, SCAN_TYPE, NODE_NAME, <estimators>
  # A file is created at the first call and the new rows are appended at the next calls.
  # Rows with the same SUBJECT, REST and SCAN_TYPE as the new fit are replaced,
  # so running a fit again does not duplicate it.
  # Files are written without quotes (quote = FALSE).
  #
  # INPUTS
  #  * momentum *   named vector [ 9 ], or 1-row matrix/data.frame, one value per estimator
  #  * network *    matrix/data.frame [ n.nodes x 9 ], one row per node, one column per estimator
  #  * node_names * [ n.nodes ] names of the nodes, defaults to rownames(network)

  est <- c("VAR", "VAR.proj", "cVAR.nemo", "cMEF.nemo", "CAL.nemo",
           "VAR.proj.mo", "cVAR.mo", "cMEF.mo", "CAL.mo")

  # ---- check and arrange the inputs ----
  momentum <- if (is.matrix(momentum) || is.data.frame(momentum)) as.data.frame(momentum)
              else as.data.frame(as.list(momentum))
  if (nrow(momentum) != 1) stop("momentum must have one value per estimator (one row)")
  network  <- as.data.frame(network)
  miss_m <- setdiff(est, names(momentum))
  miss_n <- setdiff(est, names(network))
  if (length(miss_m)) stop("momentum has no value for: ", paste(miss_m, collapse = ", "))
  if (length(miss_n)) stop("network has no column for: ", paste(miss_n, collapse = ", "))
  if (is.null(node_names)) stop("give node_names, or set rownames(network) to the node names")
  if (length(node_names) != nrow(network))
    stop("node_names has ", length(node_names), " names, network has ", nrow(network), " rows")

  mom_subj <- data.frame(REST = rest, SCAN_TYPE = scan_type, momentum[est],
                         stringsAsFactors = FALSE)
  net_subj <- data.frame(REST = rest, SCAN_TYPE = scan_type, NODE_NAME = node_names,
                         network[est], stringsAsFactors = FALSE, row.names = NULL)

  # ---- append to a file, replacing a previous fit with the same key ----
  append_rows <- function(file, new_rows, key) {
    if (file.exists(file)) {
      old <- read.csv(file, stringsAsFactors = FALSE)
      same <- rep(TRUE, nrow(old))
      for (k in names(key)) same <- same & as.character(old[[k]]) == as.character(key[[k]])
      old <- old[!same, , drop = FALSE]
      cols <- union(names(new_rows), names(old))
      for (nm in setdiff(cols, names(old)))      old[[nm]]      <- rep(NA, nrow(old))
      for (nm in setdiff(cols, names(new_rows))) new_rows[[nm]] <- NA
      new_rows <- rbind(old[cols], new_rows[cols])
    }
    write.csv(new_rows, file, row.names = FALSE, quote = FALSE)
  }

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  key_subj <- list(REST = rest, SCAN_TYPE = scan_type)
  key_all  <- list(SUBJECT = subject, REST = rest, SCAN_TYPE = scan_type)

  append_rows(file.path(out_dir, paste0("sub", subject, "_momentum.csv")), mom_subj, key_subj)
  append_rows(file.path(out_dir, paste0("sub",subject, "_network.csv")),  net_subj, key_subj)
  append_rows(file.path(out_dir, "all_subjects_momentum.csv"),
              data.frame(SUBJECT = subject, mom_subj, stringsAsFactors = FALSE), key_all)
  append_rows(file.path(out_dir, "all_subjects_network.csv"),
              data.frame(SUBJECT = subject, net_subj, stringsAsFactors = FALSE), key_all)

  invisible(list(momentum = mom_subj, network = net_subj))
}



save_Q_matrices <- function(out_dir, subject, rest, scan_type, Q,
                            node_names = NULL,
                            filename = "Q_matrices",
                            est = names(Q)) {
  # Saves the fitted matrices in sub<subject>_<filename>.rds in <out_dir>: one array per subject,
  #   [ NODE_I, NODE_J, ESTIMATOR, REST, SCAN_TYPE ]
  # with names on every dimension, e.g. a[, , "CAL.nemo", "REST1", "LR"].
  # The file is created at the first call; the next calls add the new fit.
  # A fit with the same REST and SCAN_TYPE as an earlier one replaces it (the estimators it gives;
  # the others saved for that REST and SCAN_TYPE are kept). Estimators are matched by name: an estimator that a fit does not have is NA for that fit, and
  # combinations of REST and SCAN_TYPE that were never fitted are NA.
  # as.data.frame.table(a, responseName = "VALUE") gives the long format
  #   NODE_I, NODE_J, ESTIMATOR, REST, SCAN_TYPE, VALUE
  # Used for the Q matrices (filename = "Q_matrices") and for the Wbar matrices, e.g.
  #   save_Q_matrices(out_dir, subject, rest, scan_type, Wbar_mats,
  #                   node_names = rownames(Q_mats$VAR), filename = "Wbar_matrices")
  
  # INPUTS
  #  * Q *          named list with one [ n.nodes x n.nodes ] matrix per estimator (Q, Wbar, ...),
  #                 e.g. list(VAR = ..., cVAR.nemo = ..., CAL.nemo = ...)
  #  * node_names * [ n.nodes ] names of the nodes; NULL (default) = the rownames of the first
  #                 matrix that has them. Give them for matrices without names (e.g. the Wbar of
  #                 mat_to_par()), e.g. node_names = rownames(Q_mats$VAR)
  #  * filename *   the file is sub<subject>_<filename>.rds
  #  * est *        estimators to save, in this order (default: all the elements of Q)
  
  # ---- check the input, bring it to a [ n.nodes x n.nodes x n.est ] array ----
  if (!is.list(Q) || is.null(names(Q)) || any(names(Q) == ""))
    stop("Q must be a named list of matrices")
  miss <- setdiff(est, names(Q))
  if (length(miss)) stop("Q has no matrix for: ", paste(miss, collapse = ", "))
  if (anyDuplicated(est)) stop("duplicated estimator names: ", paste(est[duplicated(est)], collapse = ", "))
  Q <- lapply(Q[est], as.matrix)
  
  if (is.null(node_names))
    for (m in Q) if (!is.null(rownames(m))) { node_names <- rownames(m); break }
  if (is.null(node_names))
    stop("the matrices have no rownames: give node_names (e.g. the rownames of the Q matrices)")
  node_names <- as.character(node_names)
  n <- length(node_names)
  bad <- names(Q)[!vapply(Q, function(m) identical(dim(m), c(n, n)), logical(1))]
  if (length(bad))
    stop("not ", n, " x ", n, " (number of node names): ", paste(bad, collapse = ", "))
  Q <- simplify2array(Q)        # [ n x n x n.est ]
  if (length(est) == 1) Q <- array(Q, c(n, n, 1))
  
  # ---- add the fit to the subject's array ----
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(out_dir, paste0("sub", subject, "_", filename, ".rds"))
  old  <- if (file.exists(file)) readRDS(file) else NULL
  if (!is.null(old) && !identical(dimnames(old)$NODE_I, node_names))
    stop("the node names differ from those already saved in ", file)
  
  ests  <- union(dimnames(old)$ESTIMATOR, est)
  rests <- union(dimnames(old)$REST,      as.character(rest))
  scans <- union(dimnames(old)$SCAN_TYPE, as.character(scan_type))
  arr <- array(NA_real_, c(n, n, length(ests), length(rests), length(scans)),
               dimnames = list(NODE_I = node_names, NODE_J = node_names, ESTIMATOR = ests,
                               REST = rests, SCAN_TYPE = scans))
  if (!is.null(old))
    arr[, , dimnames(old)$ESTIMATOR, dimnames(old)$REST, dimnames(old)$SCAN_TYPE] <- old
  arr[, , est, as.character(rest), as.character(scan_type)] <- Q
  
  saveRDS(arr, file)
  invisible(arr)
}