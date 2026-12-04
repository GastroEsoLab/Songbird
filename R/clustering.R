#' Identify subclones
#'
#' Calls the clones of a sample. Three methods:
#' \itemize{
#'   \item \code{"leiden"} (default from 1.20.0): \code{\link{leiden_clones}}, Leiden clustering of the shapes of the
#'     copy-number profiles, then pairwise merging of the groups until every pair differs by at least 0.6 copies over a
#'     whole arm or 30 Mb. \code{min_size} (default 10), \code{seed} (default 1), \code{column_name} and the arguments
#'     in \code{...} go to \code{leiden_clones}; so do \code{k} (default 15 for this method) and \code{res} (the
#'     resolution, default 1 for this method; a number). \code{assay} and \code{min_readCount} are not used.
#'   \item \code{"consensus"} (the default of 1.19.0, unchanged): \code{\link{consensus_clones}}, divisive splitting of
#'     the cells by the consensus profiles of their copy numbers; a split needs a clonal difference of at least 0.6
#'     copies over at least 15 Mb. \code{min_size} (default 10), \code{seed} (default 1), \code{column_name} and the
#'     arguments in \code{...} go to \code{consensus_clones}; \code{assay}, \code{k}, \code{res} and
#'     \code{min_readCount} are not used.
#'   \item \code{"changepoint"} (the method up to 1.18.0, unchanged): changepoints of the assay \code{assay} seen in
#'     10-90\% of the cells, a k-nearest-neighbour graph on their Euclidean distances (edges weighted by the Jaccard
#'     index of the neighbour sets) and Leiden clustering. Bins with a mean of 30 or fewer in the assay \code{counts},
#'     and the bins two positions away from them, are left out. Clusters with fewer than \code{min_size} (default 5)
#'     cells are put in cluster 0. Reads the assay \code{assay} (default \code{copy}) and the assay \code{counts}. A
#'     cell without any value in the assay is left out, with a message, and gets NA in \code{column_name} and an NA row
#'     in the stored changepoint matrix (reducedDim \code{<assay>_changepoint}). NA bins of a called cell (bins without
#'     a call: excluded arms and, from 1.21.1, the bins that QDNAseq filtered, which had copy 0 before) count as no
#'     change; before 1.21.1 a filtered bin with enough raw counts made a dip to 0 in every cell, which could be taken
#'     as a changepoint. \code{k} cannot be larger than the
#'     number of cells that are clustered. On the test chip this method split an all-normal sample into 11 clusters;
#'     \code{ploidy_correction(method = "window")} still uses it.
#' }
#'
#' @param sbird_sce songbird object; for the leiden and consensus methods after \code{copyCall}, made from fragment
#'   files (see \code{\link{leiden_clones}})
#' @param assay changepoint method: the assay to use for clustering (default \code{"copy"})
#' @param k changepoint method: number of nearest neighbours, the cell itself included (default 30); leiden method:
#'   number of nearest neighbours (default 15 when not given; at least 2)
#' @param res changepoint method: Leiden resolution, or 'auto' to choose the resolution that maximises modularity
#'   (default); leiden method: the Leiden resolution, a number (default 1 when not given; it may also be given as
#'   \code{resolution}, the name in \code{leiden_clones}, but not both)
#' @param method NULL or "leiden" (default), "consensus" or "changepoint". "inv_manhattan", the old default of this
#'   argument when it was not used (1.18.0 and earlier ran the changepoint method whatever was given), runs
#'   "changepoint" with a warning; other values are an error. On an object without rowData \code{overlap_bin_set} (BAM
#'   input only) use "changepoint". When "changepoint" overwrites a column of an earlier leiden or consensus run, that
#'   run's companion columns (\code{_local}, \code{_core}, \code{_nearest}, \code{_mismatch}, \code{_compression}) and
#'   metadata are removed.
#' @param min_size minimum size of a clone; NULL: 10 core cells (leiden, consensus) or 5 cells (changepoint)
#' @param seed random seed; NULL: 1 (leiden, consensus; the random state is restored afterwards) or 1234 (changepoint;
#'   calls \code{set.seed})
#' @param min_readCount changepoint method: meant as the minimum \code{total_reads} of a cell (default 1e5); in this
#'   version it is not applied: every cell with a value in the assay is clustered
#' @param column_name the colData column to store the clone in, default is 'subclone'
#' @param ... leiden or consensus method: further arguments of \code{\link{leiden_clones}} or
#'   \code{\link{consensus_clones}}
#'
#' @return the songbird object with colData \code{column_name} (the clone; 0 = fits no clone or, for the changepoint
#'   method, a cluster below \code{min_size}; NA = not clustered); see \code{\link{leiden_clones}} and
#'   \code{\link{consensus_clones}} for the further columns and metadata of these methods. The changepoint method
#'   also writes reducedDim \code{<assay>_changepoint}.
#' @seealso \code{\link{leiden_clones}}, \code{\link{consensus_clones}}, \code{\link{cell_cycle_label}}
#' @examples
#' \dontrun{
#' # after process.batch(bedpes = ...), sphase_score(), ploidy_correction() and copyCall()
#' sbird_sce <- identify_subclones(sbird_sce)       # leiden_clones(); colData subclone
#' table(sbird_sce$subclone, useNA = 'ifany')
#' sbird_sce <- identify_subclones(sbird_sce, method = 'consensus', column_name = 'subclone_1190')
#' sbird_sce <- cell_cycle_label(sbird_sce)         # G1 ploidy per clone of colData subclone
#' }
#' @export
identify_subclones <- function(sbird_sce, assay = 'copy', k = 30, res = 'auto', method = NULL, min_size = NULL, seed = NULL, min_readCount = 1e5, column_name = 'subclone', ...){
  if(is.null(method)) method <- 'leiden'
  # the old default value of the unused argument (1.18.0 and earlier ran the changepoint method whatever was given)
  if(identical(method, 'inv_manhattan')){
    warning('identify_subclones: method = "inv_manhattan" is the old default of an argument that was not used; it runs ',
            'method = "changepoint" (the method of 1.18.0). The default from 1.20.0 is "leiden".')
    method <- 'changepoint'
  }
  if(!(is.character(method) && length(method) == 1 && method %in% c('leiden', 'consensus', 'changepoint'))){
    stop('identify_subclones: method must be "leiden" (default), "consensus" or "changepoint"')
  }
  if(method == 'leiden'){
    unused <- c(assay = !missing(assay), min_readCount = !missing(min_readCount))
    if(any(unused)) warning('identify_subclones: ', paste(names(unused)[unused], collapse = ', '),
                            ' not used by the leiden method (only by method = "changepoint")')
    if(!missing(res) && !(is.numeric(res) && length(res) == 1)) stop('identify_subclones: res must be a number for the leiden method')
    # 1.20.0: the resolution may also come as leiden_clones' own argument name, resolution, in ...
    dots <- list(...)
    if('resolution' %in% names(dots)){
      if(!missing(res)) stop('identify_subclones: give the resolution once, as res or as resolution')
      resolution <- dots$resolution; dots$resolution <- NULL
    } else resolution <- if(missing(res)) 1 else res
    # by name and with the object as a symbol, so that messages and tracebacks read leiden_clones(sbird_sce, ...), not the
    # function body and the whole object
    return(do.call('leiden_clones', c(list(quote(sbird_sce), column_name = column_name, min_size = if(is.null(min_size)) 10 else min_size,
                                           seed = if(is.null(seed)) 1 else seed, k = if(missing(k)) 15 else k,
                                           resolution = resolution), dots)))
  }
  if(method == 'consensus'){
    unused <- c(assay = !missing(assay), k = !missing(k), res = !missing(res), min_readCount = !missing(min_readCount))
    if(any(unused)) warning('identify_subclones: ', paste(names(unused)[unused], collapse = ', '),
                            ' not used by the consensus method (only by method = "changepoint")')
    return(consensus_clones(sbird_sce, column_name = column_name, min_size = if(is.null(min_size)) 10 else min_size,
                            seed = if(is.null(seed)) 1 else seed, ...))
  }
  if(length(list(...))) stop('identify_subclones: arguments in ... are only used by the leiden and consensus methods')
  if(is.null(min_size)) min_size <- 5
  if(is.null(seed)) seed <- 1234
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
  # 1.19.0: the companion columns and the metadata of an earlier consensus_clones (or, from 1.20.0, leiden_clones) run
  # under this name describe another clustering; they are removed
  comp <- intersect(paste0(column_name, c('_local', '_core', '_nearest', '_mismatch', '_compression')), names(SummarizedExperiment::colData(sbird_sce)))
  md <- S4Vectors::metadata(sbird_sce)
  if(length(comp) || !is.null(md$clones[[column_name]])){
    message('identify_subclones: the clone columns and metadata of an earlier leiden or consensus run in "', column_name, '" are removed (', paste(comp, collapse = ', '), ')')
    for(cc in comp) SummarizedExperiment::colData(sbird_sce)[[cc]] <- NULL
    if(!is.null(md$clones[[column_name]])){ md$clones[[column_name]] <- NULL; S4Vectors::metadata(sbird_sce) <- md }
  }
  SummarizedExperiment::colData(sbird_sce)[[column_name]] <- membership
  return(sbird_sce)
}

#' generate_changepoint_matrix
#'
#' @param matrix the inputted matrix to identify changepoints from
#' @param bin_mask bins to use
#' @param cell_mask cells to use; not used (every cell is kept)
#' @param window the bins this many positions before and after every selected changepoint bin are added (the bins
#'   in between are not)
#'
#' @return a matrix of changepoints
#' @noRd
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

#' leiden
#'
#' @param graph an igraph graph
#' @param res resolution parameter
#' @param return_modularity TRUE returns the negative modularity (for minimisation); FALSE the membership
#'
#' @return either the negative modularity or the membership
#' @noRd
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
#' @noRd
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
