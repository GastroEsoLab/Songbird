#' Identify Subclones using breakpoint identification and leiden clustering. Clusters with fewer than min_size cells are marked as noisy and put in cluster 0.
#'
#' @param sbird_sce songbird object
#' @param assay the assay to use for clustering
#' @param k number of nearest neighbors to use for clustering
#' @param method the clustering method to use, default is inverse manhattan distance
#' @param min_size minimum size of a subclone to be considered, default is 5 cells
#' @param seed random seed for reproducibility
#' @param min_readCount minimum read count for a cell to be considered, default is 1e5
#' @param column_name the column name to store the subclone information in, default is 'subclone'
#'
#' @return A SingleCellExperiment object with clonal membership
#' @export
#'
#' @examples
identify_subclones <- function(sbird_sce, assay = 'copy', k = 30, res = 'auto', method = inv_manhattan, min_size = 5, seed = 1234, min_readCount = 1e5, column_name = 'subclone'){
  set.seed(seed)
  # Cluster the cells using the changepoint matrix and sce
  change_mtx <- generate_changepoint_matrix(SummarizedExperiment::assay(sbird_sce, assay),
                                            bin_mask = SummarizedExperiment::rowData(sbird_sce)$overlap_use,
                                            cell_mask = sbird_sce$total_reads > min_readCount)
  change_mtx[is.na(change_mtx)] <- 0  # Replace NAs with 0s
  change_mtx <- sign(change_mtx)
  SingleCellExperiment::reducedDim(sbird_sce, paste0(assay, '_changepoint')) <- change_mtx

  # Make graph using euclidean distance of the change matrix
  knn_graph <- RANN::nn2(change_mtx, k = k)
  knn_matrix <- knn_graph$nn.idx

  # perform clustering
  membership <- clustering(knn_matrix = knn_matrix, res = res)

  # Clusters under min_size are marked as 0
  subclones <- unique(membership)
  subclone_counts <- sapply(subclones, function(x) sum(membership == x))
  membership[membership %in% subclones[subclone_counts < min_size]] <- 0

  # Add the subclone information to the SingleCellExperiment object
  if(column_name %in% colnames(SummarizedExperiment::colData(sbird_sce))){
    warning(paste0('Column ', column_name, ' already exists in the SingleCellExperiment object. Overwriting.'))
  }
  SummarizedExperiment::colData(sbird_sce)[[column_name]] <- membership
  return(sbird_sce)
}

#' gauss_kernel
#'
#' @param matrix the inputted matrix to smooth over
#' @param n_neighbors number of adjacent bins to smooth with
#'
#' @return a smoothed matrix
gauss_kernel <- function(matrix, n_neighbors){
  # Check that n_neighbors is odd
  if(n_neighbors %% 2 == 0){
    stop('n_neighbors must be odd')
  }

  # Define a linear gaussian kernel
  kernel <- c()
  for(i in 1:n_neighbors){
    kernel <- c(kernel, stats::dnorm(i, mean = (n_neighbors + 1)/2, sd = n_neighbors/6))
  }
  kernel <- kernel/max(kernel)
  span <- n_neighbors%/%2

  # Apply the kernel to the matrix
  kernel_mtx <- matrix(0, nrow = nrow(matrix), ncol = ncol(matrix)-span+1)
  max_idx <- 0
  for(i in 1:nrow(matrix)){
    for(j in (span+1):(ncol(matrix)-span)){
      kernel_mtx[i,j] <- sum(matrix[i, (j-span):(j+span)] * kernel)
    }
  }
  return(kernel_mtx)
}

#' generate_changepoint_matrix
#'
#' @param matrix the inputted matrix to identify changepoints from
#' @param bin_mask bins to use
#' @param cell_mask cells to use
#'
#' @return a matrix of changepoints
generate_changepoint_matrix <- function(matrix, bin_mask, cell_mask){
  # Find the change points in the mixed matrix
  matrix <- t(matrix)#[,bin_mask]
  change_mtx <- t(apply(matrix, 1, diff))

  # Smooth the change matrix by applying a gaussian kernel
  kernel_mtx <- round(gauss_kernel(change_mtx, 7), 2)

  # Select change points observed in more than 10% of cells
  highq_mtx <- kernel_mtx[cell_mask,,drop=F]
  bins_to_use <- which(colSums(abs(highq_mtx)>0.1)>(nrow(highq_mtx)*0.1))
  kernel_mtx <- kernel_mtx[,bins_to_use,drop=F]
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
#' @param graph
#' @param res
#' @return_modularity (default = TRUE)
#'
#' @return either modularity or the membership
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

  graph <- igraph::graph_from_data_frame(relations[, c('from', 'to', 'weight')],
                                         directed = FALSE)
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
