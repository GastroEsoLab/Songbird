#' Identify Subclones using breakpoint identification and leiden clustering. Clusters with fewer than min_size cells are marked as noisy and put in cluster 0.
#'
#' Reads the assay \code{assay} (default \code{copy}, the delivered copy numbers) and the assay \code{counts}.
#' A cell without any value in the assay is left out of the clustering, with a message, and gets NA in
#' \code{column_name} and an NA row in the stored changepoint matrix. In the default pipeline of 1.15.0 these are
#' the cells without a call (their \code{copy} column is NA). Before 1.15.0 such cells were clustered as cells
#' without any change of copy number. \code{k} cannot be larger than the number of cells that are clustered.
#'
#' @param sbird_sce songbird object
#' @param assay the assay to use for clustering
#' @param k number of nearest neighbors to use for clustering
#' @param res Leiden resolution, or 'auto' to choose the resolution that maximises modularity
#' @param method not used (the k-nearest-neighbour graph is built on Euclidean distances of the changepoint
#'   matrix); kept so that existing calls still work. Its old default, \code{inv_manhattan}, no longer exists.
#' @param min_size minimum size of a subclone to be considered, default is 5 cells
#' @param seed random seed for reproducibility (calls \code{set.seed})
#' @param min_readCount minimum read count for a cell to be considered, default is 1e5
#' @param column_name the column name to store the subclone information in, default is 'subclone'
#'
#' @return A SingleCellExperiment object with clonal membership
#' @export
identify_subclones <- function(sbird_sce, assay = 'copy', k = 30, res = 'auto', method = NULL, min_size = 5, seed = 1234, min_readCount = 1e5, column_name = 'subclone'){
  set.seed(seed)
  # Cluster the cells using the changepoint matrix and sce

  counts <- SummarizedExperiment::assay(sbird_sce, 'counts')
  bin_mask <- (rowMeans(counts, na.rm = T)>30)
  bin_mask <- which(!bin_mask)
  bin_mask <- unique(c(bin_mask - 2, bin_mask, bin_mask + 2))
  bin_mask <- !seq(1, nrow(counts)) %in% bin_mask

  assay_mtx <- SummarizedExperiment::assay(sbird_sce, assay)
  # 1.15.0: cells without any value in the assay (cells without a call have an NA column in 'copy') are left
  # out. Before, their NAs became zeros: they were clustered as cells without any change of copy number.
  no_value <- colSums(!is.na(assay_mtx)) == 0
  if(any(no_value)){
    message('identify_subclones: ', sum(no_value), ' of ', length(no_value), ' cells have no value in the assay "',
            assay, '" (no call); they are left out of the clustering and get NA in "', column_name, '"')
    if(all(no_value)) stop('identify_subclones: no cell has a value in the assay "', assay, '"')
    assay_mtx <- assay_mtx[, !no_value, drop = FALSE]
  }
  change_used <- generate_changepoint_matrix(assay_mtx,
                                             bin_mask = bin_mask,
                                             cell_mask = sbird_sce$total_reads > min_readCount)
  change_used[is.na(change_used)] <- 0  # Replace NAs with 0s
  # cells that were left out get NA rows in the stored matrix
  change_mtx <- matrix(NA_real_, ncol(sbird_sce), ncol(change_used), dimnames = list(colnames(sbird_sce), colnames(change_used)))
  if(any(no_value)) change_mtx[!no_value, ] <- change_used else change_mtx <- change_used
  SingleCellExperiment::reducedDim(sbird_sce, paste0(assay, '_changepoint')) <- change_mtx

  # Make graph using euclidean distance of the change matrix
  knn_graph <- RANN::nn2(change_used, k = k)
  knn_matrix <- knn_graph$nn.idx

  # perform clustering
  membership_used <- clustering(knn_matrix = knn_matrix, res = res)

  # Clusters under min_size are marked as 0
  subclones <- unique(membership_used)
  subclone_counts <- sapply(subclones, function(x) sum(membership_used == x))
  membership_used[membership_used %in% subclones[subclone_counts < min_size]] <- 0
  membership <- membership_used
  if(any(no_value)){
    membership <- rep(NA, length(no_value))
    membership[!no_value] <- membership_used
  }

  # Add the subclone information to the SingleCellExperiment object
  if(column_name %in% colnames(SummarizedExperiment::colData(sbird_sce))){
    warning(paste0('Column ', column_name, ' already exists in the SingleCellExperiment object. Overwriting.'))
  }
  SummarizedExperiment::colData(sbird_sce)[[column_name]] <- membership
  return(sbird_sce)
}

#' generate_changepoint_matrix
#'
#' @param matrix the inputted matrix to identify changepoints from
#' @param bin_mask bins to use
#' @param cell_mask cells to use
#' @param window number of neighbouring bins on each side added to every selected changepoint bin
#'
#' @return a matrix of changepoints
generate_changepoint_matrix <- function(matrix, bin_mask, cell_mask, window = 2){

  # Find the change points in the mixed matrix
  matrix <- t(matrix)[,bin_mask]
  change_mtx <- t(apply(matrix, 1, diff))

  # Identify common bins with a box kernel
  kernel <- c(1,1,1)
  binarized_mtx <- abs(change_mtx) > 0.1
  binarized_mtx[is.na(binarized_mtx)] <- 0
  binarized_mtx <- t(apply(binarized_mtx, 1, function(row){
    as.numeric(stats::filter(row, kernel, sides = 2))
  }))
  binarized_mtx[,1] <- abs(change_mtx)[,1] > 0.1
  binarized_mtx[,ncol(change_mtx)] <- abs(change_mtx)[,ncol(change_mtx)] > 0.1

  # Select change points observed in more than 10% of cells & fewer than 90% of cells
  prop_obs <- colMeans(binarized_mtx > 1)
  bins_to_use <- which((prop_obs > 0.1) & (prop_obs < 0.9))

  # Grab neighboring bins too
  bins_to_use <- unique(c(bins_to_use - window, bins_to_use, bins_to_use + window))
  bins_to_use <- bins_to_use[(bins_to_use > 0) & (bins_to_use) <= ncol(change_mtx)]
  kernel_mtx <- change_mtx[,bins_to_use,drop=F]
  return(kernel_mtx)
}

#' convert_mtxlong
#'
#' @param mtx a matrix to convert to long format
#' @return a long format data frame
convert_mtxlong <- function(mtx){
  mtx <- data.frame(mtx)
  mtx$from <- mtx[,1]
  mtx_long <- tidyr::pivot_longer(mtx, cols = -from, names_to = 'col', values_to = 'value')
  return(mtx_long)
}

#' leiden
#'
#' @param graph an igraph graph
#' @param res resolution parameter
#' @param return_modularity TRUE returns the negative modularity (for minimisation); FALSE the membership
#'
#' @return either the negative modularity or the membership
leiden <- function(graph, res, return_modularity = TRUE){
  # Run the Leiden algorithm
  clustering <- igraph::cluster_leiden(graph, resolution = res,
                                       objective_function = 'modularity',
                                       n_iterations = 5)
  membership <- clustering$membership

  if(return_modularity){
    return(-igraph::modularity(graph, membership = membership))
  } else {
    return(membership)
  }
}

#' clustering
#'
#' @param knn_matrix a matrix of k-nearest neighbors
#' @param res resolution to use or whether to tune the resolution
#' @param symmetrize method to symmetrize the jaccard weighted graph
#'
#' @return a vector of cluster membership for each cell
clustering <- function(knn_matrix, res = 'auto', symmetrize = c('mean', 'prod')){
  symmetrize <- match.arg(symmetrize)
  n_cells <- nrow(knn_matrix)
  k       <- ncol(knn_matrix)

  # Build neighbor sets (excluding self, col 1)
  neighbor_sets <- lapply(1:n_cells, function(i) knn_matrix[i, 2:k])

  # Jaccard edge weighting + leiden community detection - native R implementation of the phenograph algo.
  relations <- do.call(rbind, lapply(1:n_cells, function(i) {
    neighbors_i <- neighbor_sets[[i]]
    do.call(rbind, lapply(neighbors_i, function(j) {
      neighbors_j <- neighbor_sets[[j]]
      intersection <- length(intersect(neighbors_i, neighbors_j))
      union        <- length(union(neighbors_i, neighbors_j))
      data.frame(from = i, to = j, weight = intersection / union)
    }))
  }))

  # Remove self-loops & enforce symmetry
  relations <- relations[relations$from != relations$to, ]
  relations$key <- paste(pmin(relations$from, relations$to),
                         pmax(relations$from, relations$to), sep = "_")
  agg_fn <- if (symmetrize == 'mean') mean else prod
  relations <- aggregate(weight ~ key, data = relations, FUN = agg_fn)
  parts <- strsplit(relations$key, "_")
  relations$from <- paste0('Cell_', sapply(parts, `[`, 1))
  relations$to   <- paste0('Cell_', sapply(parts, `[`, 2))

  # 1.15.0: the vertices are given in cell order. Without them igraph orders the vertices by their first
  # appearance in the edge table, which is sorted by the text key ("1_10" before "1_2"): the membership then came
  # back in that order and was attached to the wrong cells (10 cells or more), and a cell without an edge was
  # missing from it.
  graph <- igraph::graph_from_data_frame(relations[, c('from', 'to', 'weight')],
                                         directed = FALSE,
                                         vertices = data.frame(name = paste0('Cell_', seq_len(n_cells))))
  if (res == 'auto') {
    optim_res <- stats::optim(par = 1, fn = leiden, graph = graph,
                              return_modularity = TRUE, method = 'L-BFGS-B',
                              lower = 0.0001, upper = 10)$par
    message(paste0('Optimized resolution parameter: ', round(optim_res, 3)))
  } else {
    optim_res <- res
  }

  return(leiden(graph, optim_res, return_modularity = FALSE))
}
