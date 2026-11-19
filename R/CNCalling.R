#' Reads_to_Matrix
#' This function converts a long form data into a matrix
#'
#' @param data list of cell processing results
#' @param column column to select from
#' @param return_counts boolean to return total reads
#'
#' @return a matrix of reads or counts
#'
reads_to_matrix <- function(data, column, return_counts = FALSE) {
  all_bins <- c()
  total_reads <- c()
  for(cell in data){
    cell$binName <- paste0(cell$chromosome, "_", cell$start, "_", cell$end)
    all_bins <- c(all_bins, cell$binName)
    total_reads <- c(total_reads, sum(cell$uncorrected.reads, na.rm = T))
  }
  all_bins <- unique(all_bins)
  cell_names <- sapply(data, function(x) unique(x$cell_id))
  dat_matrix <- matrix(nrow = length(data), ncol = length(all_bins),
                       dimnames = list(cell_names, all_bins))
  for(i in 1:length(data)){
    dat <- unlist(data[[i]][column])
    col_index <- match(colnames(dat_matrix), paste0(data[[i]]$chromosome, "_", data[[i]]$start, "_", data[[i]]$end))
    dat_matrix[i,col_index] <- dat
  }
  if(return_counts){
    return(list(dat_matrix, total_reads))
  }else{
    return(dat_matrix)
  }
}

#' Sanitize_Ploidy
#'
#' @param expected_ploidy noisy estimator of true cell ploidy
#'
#' @return a vector of possible modal ploidy for the cell
#'
sanitize_ploidy <- function(expected_ploidy){
  # If using the overlap calling pipeline
  if(!is.na(expected_ploidy)){
    if(expected_ploidy < 0.5){
      expected_ploidy <- 2
    }else if(expected_ploidy > 15){
      expected_ploidy <- 15
    }
    # propose a set of true ploidies around the expected ploidy
    modeState <- seq(round(expected_ploidy*0.75), round(expected_ploidy*1.5))

    # Catch any proposed ploidies which are WGD (ie CN1 or CN4 for a CN2 cell) as they will be non-identifiable
    wgh <- round(expected_ploidy)/2 # Whole genome halving
    wgd <- round(expected_ploidy)*2 # Whole genome doubling
    modeState <- modeState[(modeState > wgh) & (modeState < wgd)]

    # Make sure there's nothing else goofy going on
    modeState <- modeState[modeState>0]

  }else{ # If skipping the overlap calling pipeline, assume ploidies from 2 to 8
    modeState <- seq(2, 8)
  }
  return(modeState)
}

#' est_cn
#'
#' Rounds values to the nearest multiple of \code{rpcn} and scores the fit with a normal log-likelihood.
#'
#' @param values numeric vector of segmented read counts to fit
#' @param rpcn reads per copy number (the value of one copy)
#' @param sigma estimate of the noise within the bins
#' @param return_cn TRUE returns the per-value log-likelihoods and copy numbers; FALSE their sum
#'
#' @return a list with \code{fit} (log-likelihood per value) and \code{states} (copy numbers) if
#'   \code{return_cn}, otherwise the summed log-likelihood
#'
#' @export
est_cn <- function(values, rpcn, sigma, return_cn = F){
  # Do most of the dnorm calc once
  inv_sig2 <- -0.5/(sigma * sigma)
  const <- -log(sigma) - 0.5*log(2*pi)

  # Efficient log dnorm calcs
  state <- round(values/rpcn)
  mus <- state * rpcn
  score <- inv_sig2 * (values - mus)^2 + const

  if(return_cn){
    out <- list(fit = score, states = state)
    return(out)
  }else{
    return(sum(score))
  }
}

#' tune_rpcn
#'
#' @param values numeric vector of segmented read counts to fit
#' @param null numeric vector of null values to compare against
#' @param uniploid estimated ratio of reads per copy number
#' @param sigma estimate of the noise within the bins
#'
#' @return negative log likelihood (for minimization by an optimizer)
#'
tune_rpcn <- function(values, null, uniploid, sigma){
  score <- est_cn(values, uniploid, sigma) - est_cn(null, uniploid, sigma)
  return(-score)
}

#' get_peak
#'
#' @param vals numeric vector of segmented read counts to pick a peak from
#'
#' @return The final peak - either the density peak or the median
#' @export
get_peak <- function(vals){
  vals <- vals[!is.na(vals)]
  vals <- vals[vals > 0]
  if (length(unique(vals)) <= 1) {
    return(median(vals, na.rm = T))
  }
  tryCatch(
    {
      dens_peak <- density(vals, bw = 'SJ', na.rm = T)
      dens_peak <- dens_peak$x[which.max(dens_peak$y)]

      if(dens_peak < 0){
        return(median(vals, na.rm = T))
      }else{
        return(dens_peak)
      }
    },
    error = function(msg) {return(median(vals, na.rm = T))}
  )
}


#' fitMeans
#'
#' @param means numeric vector of segmented read counts to fit
#' @param use logical vector indicating which bins are good to use
#' @param sigma estimate of the noise within the bins - calculated by the residual of the reads - segmented state
#' @param expected_ploidy noisy estimator of true cell ploidy - NA results in testing all Cell Ploidies 2-8
#' @param cn_anchor NULL, or a copy number per bin (e.g. the overlap HMM's \code{hmm_cn}) that sets the scale:
#'   reads per copy = the median of \code{means / cn_anchor} over bins with a finite \code{cn_anchor >= 1}, and
#'   every bin's copy number is \code{round(means / reads per copy)}. This replaces the search over modal states
#'   and the tuning of reads per copy. It needs at least 10 such bins; otherwise the search is used. Bins with an
#'   NA anchor (e.g. HMM bins above the ceiling, masked by \code{copyCall}) set no scale but are still called.
#'
#' @return The final CN state for each bin
#' @export
fitMeans <- function(means, use, sigma, expected_ploidy = NA, cn_anchor = NULL){
  # If more than half the bins are na (ie empty) return NAs
  if(sum(is.na(means))>(length(means)/2)){
    return(rep(NA, length(means)))
  }
  # Scale from an independent copy-number estimate (overlap HMM): no search
  if(!is.null(cn_anchor)){
    anchored <- is.finite(means) & (means > 1e-3) & is.finite(cn_anchor) & (cn_anchor >= 1)
    if(sum(anchored) >= 10){
      rpcn <- stats::median(means[anchored] / cn_anchor[anchored])
      if(is.finite(rpcn) && rpcn > 0){
        return(round(means / rpcn))
      }
    }
  }
  # If expected ploidy is not provided, assume a range of possible ploidies
  modeState <- sanitize_ploidy(expected_ploidy)

  final_cn <- rep(NA, length(means))
  all_means <- means

  # Values we want are labelled use, are real, and not outliers
  use_idx <- use & !is.na(means) & (means > 1e-3)
  if(sum(use_idx)==0){
    return(means)
  }
  means <- means[use_idx]
  nBins <- length(means)

  # Identify largest peak and propose CN state
  peak <- get_peak(means)
  if(peak < 0){
    means <- abs(means)
    peak <- get_peak(means)
  }

  best_states <- NULL
  best_score <- -Inf
  best_rpcn <- NULL

  # High CN regions can have noisy CN calls, so exclude them
  mid_means <- means < quantile(means, 0.9, na.rm = T)
  if(sum(mid_means, na.rm = T) < 100){
    mid_means <- rep(TRUE, length(means))
  }
  # Null model: values spread evenly between the 10th and 90th percentiles. Evenly spaced quantiles of that
  # uniform distribution replace random draws from it, so the calls are reproducible and the random number
  # generator is not used.
  null_range <- stats::quantile(means, c(0.1, 0.9), names = FALSE)
  null_means <- null_range[1] + (null_range[2] - null_range[1]) * (seq_len(nBins) - 0.5) / nBins

  for(i in 1:length(modeState)){
    # Given mode state - find uniploid state
    uniploid <- peak/modeState[i]

    # Tune the estimated uniploid value
    lb <- (uniploid * modeState[i])/(modeState[i] + 0.5)
    ub <- (uniploid * modeState[i])/(modeState[i] - 0.5)
    if(ub < lb){
      lb <- 0.5 * uniploid
      ub <- 2 * uniploid
    }
    best_uniploid <- stats::optim(par = uniploid, fn = tune_rpcn,
                                  values = means[mid_means], null = null_means,
                                  sigma = sigma, method = 'Brent', lower = lb, upper = ub)
    uniploid <- best_uniploid$par

    # Predict CN States
    res <- est_cn(means, uniploid, sigma, return_cn = T)
    null_res <- est_cn(null_means, uniploid, sigma, return_cn = T)
    # Null term for the mid_means bins: the expected value of the sum over a random subset of that size
    score <- sum(res$fit[mid_means]) - mean(null_res$fit) * sum(mid_means)

    # If we have an estimated ploidy add a gaussian penalty
    if(!is.na(expected_ploidy)){
      ploidy_error <- (mean(res$states) - expected_ploidy) / expected_ploidy
      score <- score - 0.5 * sum(mid_means) * ploidy_error**2
    }
    if(score > best_score){
      best_score <- score
      best_states <- res$states
      best_rpcn <- uniploid
    }
  }

  # Propogate the rpcn value to the rest of the bins
  final_cn[use_idx] <- best_states
  final_cn[!use_idx] <- round(all_means[!use_idx]/best_rpcn)
  return(final_cn)
}


#' ploidy_correction
#'
#' Sets each cell's ploidy (\code{corr.ploidy}), which \code{copyCall} uses.
#'
#' \code{method = "overlap"} (the default when the overlap assays of \code{process.batch(overlap = TRUE)} are
#' present): every cell gets its own ploidy from the overlap HMM (\code{overlap_hmm}): \code{hmm_ploidy}, the mean
#' copy number over the autosomal overlap bins, with the HMM state in bins up to \code{max_identified_state} and
#' read depth (\code{round(segmented / hmm_rpcn)}) in the bins called above it (1.9.0; before, the mean Viterbi
#' state, now \code{hmm_ploidy_raw}). Cells with fewer than \code{min_fragments} fragments in those bins
#' get the pooled DNA content K - N F, with K = 1/(1 - r/g) (K when F = 0), instead, and cells with fewer than
#' \code{min_fragments_pooled} get no ploidy (NA; \code{copyCall} then searches modal states 2-8). Cells with
#' \code{ploidy_source = "above_range"} also get NA, and no copy calls: r/g >= 1, an HMM cell with less than
#' \code{min_identified_share} of its bins identified, or a pooled-ratio cell with K - N F above
#' \code{max_identified_state}. There is no clustering and no WGD test: a G2 cell or a cell after whole-genome
#' doubling simply reads about twice the ploidy. \code{wgd} is NA (not assessed).
#'
#' \code{method = "window"} (1.4.0 and earlier): clusters cells on their segmented profiles
#' (\code{identify_subclones}, stored as \code{pc_groups}) and gives each cell the mean \code{est_ploidy} of the
#' good cells in its cluster (finite estimate between 0 and 10, more than \code{min_reads} reads; at least 11
#' needed). Within a cluster, \code{detect_wgd} can split off a group at about twice the ploidy; each group then
#' gets its own mean. Cells without a finite estimate get the mean of the lower group.
#'
#' @param sbird_sce the songbird object from \code{process.batch}
#' @param min_reads ("window") minimum number of reads for a cell's estimate to be used
#' @param k ("window") number of nearest neighbours for the clustering
#' @param callWGD ("window") if FALSE, \code{wgd} is reported as FALSE for every cell (the group means are still
#'   used)
#' @param method "overlap" or "window"; NULL chooses "overlap" when the overlap assays are present
#' @param expectation ("overlap") 'panel' or 'mask' expected counts
#' @param g ("overlap") calibration factor; 1 = uncalibrated. One finite number > 0, or one value per cell
#' @param states ("overlap") copy-number states of the HMM
#' @param min_fragments ("overlap") cells with fewer fragments in the HMM bins use the pooled ratio
#' @param min_fragments_pooled ("overlap") cells with fewer fragments in the HMM bins get no ploidy (NA)
#' @param eps ("overlap") emission floor of the HMM's 1-copy state
#' @param min_bin_fraction ("overlap") bins with fewer fragments than this fraction of the cell's median are left
#'   out of the HMM
#' @param n_cpu ("overlap") number of cores; NULL uses all but one
#' @param max_identified_state ("overlap") highest HMM state the overlaps identify (default 9); bins called above
#'   it take their copy number from read depth, see \code{overlap_hmm}
#' @param min_identified_share ("overlap") HMM cells with a smaller share of identified bins are "above_range"
#' @param F ("overlap") per-cell offset in copies: a number, one value per cell, a colData column name, or "cell"
#'   (estimated per cell from the HMM's modal state); 0 = none. See \code{overlap_hmm}
#' @param cells_per_well ("overlap") cells per well N: a number, one value per cell, or a colData column name;
#'   the HMM uses the well offset N F
#' @param F_window,F_max,F_passes,min_modal_bins ("overlap", \code{F = "cell"} only) see \code{overlap_hmm}
#'
#' @return the songbird object with \code{corr.ploidy} and \code{wgd} in colData; "window" adds
#'   \code{pc_groups}, "overlap" adds the \code{overlap_hmm} outputs (assay \code{hmm_cn}, \code{hmm_ploidy},
#'   \code{hmm_ploidy_raw}, \code{hmm_unidentified_frac}, \code{ploidy_source}, ...; with \code{F = "cell"} also
#'   the per-cell F of \code{cell_offset_F}, \code{F_cell}, \code{F_status}, ..., \code{F_passes_used} and
#'   \code{F_converged}; without it, per-cell F columns of an earlier run are removed)
#' @export
ploidy_correction <- function(sbird_sce, min_reads = 100000, k = 45, callWGD = TRUE, method = NULL,
                              expectation = 'panel', g = 1, states = 1:12, min_fragments = 3e5,
                              min_fragments_pooled = 1e5, eps = 0.01, min_bin_fraction = 0.1, n_cpu = NULL,
                              max_identified_state = 9, min_identified_share = 0.5, F = 0, cells_per_well = 1,
                              F_window = c(-0.1, 0.9), F_max = 0.6, F_passes = 3, min_modal_bins = 50){
  if(is.null(method)){
    method <- if('overlap_C' %in% SummarizedExperiment::assayNames(sbird_sce)) 'overlap' else 'window'
  }
  method <- match.arg(method, c('overlap', 'window'))
  if(method == 'overlap'){
    sbird_sce <- overlap_hmm(sbird_sce, expectation = expectation, g = g, states = states,
                             min_fragments = min_fragments, min_fragments_pooled = min_fragments_pooled,
                             eps = eps, min_bin_fraction = min_bin_fraction, n_cpu = n_cpu,
                             max_identified_state = max_identified_state,
                             min_identified_share = min_identified_share, F = F, cells_per_well = cells_per_well,
                             F_window = F_window, F_max = F_max, F_passes = F_passes,
                             min_modal_bins = min_modal_bins)
    src <- sbird_sce$ploidy_source
    sbird_sce$corr.ploidy <- ifelse(src %in% 'hmm', sbird_sce$hmm_ploidy,
                                    ifelse(src %in% 'pooled_ratio', sbird_sce$pooled_ploidy, NA_real_))
    sbird_sce$wgd <- NA
    return(sbird_sce)
  }

  # method = "window": for each subclone average the ploidy_estimate
  sbird_sce <- identify_subclones(sbird_sce, assay = 'segmented', k = k, column_name = 'pc_groups')
  clonal_membership <- SingleCellExperiment::colData(sbird_sce)[['pc_groups']]
  subclones <- unique(clonal_membership)
  sbird_sce$wgd <- FALSE
  sbird_sce$corr.ploidy <- NA
  for(subclone in subclones){
    clone <- clonal_membership == subclone
    est_ploidies <- sbird_sce$est_ploidy[clone]
    readCounts <- sbird_sce$total_reads[clone]

    high_qPloidies <- est_ploidies > 0 & est_ploidies < 10 & is.finite(est_ploidies) & readCounts > min_reads
    if(sum(high_qPloidies, na.rm = T) > 10){
      wgd <- detect_wgd(est_ploidies[high_qPloidies], est_ploidies)
      corr.ploidies <- rep(NA, length(est_ploidies))
      corr.ploidies[!wgd] <- mean(est_ploidies[high_qPloidies & !wgd], na.rm = T)
      corr.ploidies[wgd] <- mean(est_ploidies[high_qPloidies & wgd], na.rm = T)

      sbird_sce$wgd[clone] <- wgd
      sbird_sce$corr.ploidy[clone] <- corr.ploidies
    }else{
      warning(paste0("Not enough high quality cells to estimate ploidy for subclone: ", subclone, '\nDefaulting to a range from 2-8'))
      sbird_sce$corr.ploidy[clone] <- NA
    }
  }

  if(!callWGD){
    sbird_sce$wgd = FALSE
  }
  return(sbird_sce)
}

#' detect_wgd
#'
#' Splits the good ploidy estimates of a cluster into two groups (k-means, k = 2). If the groups are well
#' separated (between-group sum of squares > 70% of the total) and the upper centre is 1.8-2.2 times the lower
#' one, cells closer to the upper centre are flagged. The k-means start is fixed (lower and upper quartile),
#' so the result does not depend on the random number generator.
#'
#' @param high_qPloidies ploidy estimates used to find the groups
#' @param all_ploidies ploidy estimates of all cells to label
#'
#' @return a logical vector along \code{all_ploidies}; never NA (cells without a finite estimate are FALSE).
#'   Only one whole-genome doubling is detected.
detect_wgd <- function(high_qPloidies, all_ploidies){
  wgd_cells <- rep(FALSE, length(all_ploidies))
  high_qPloidies <- high_qPloidies[is.finite(high_qPloidies)]
  if(length(high_qPloidies) <= 2 || length(unique(high_qPloidies)) < 2){
    return(wgd_cells)
  }

  start <- stats::quantile(high_qPloidies, c(0.25, 0.75), names = FALSE)
  if(start[1] == start[2]){
    start <- range(high_qPloidies)
  }
  wgd_clustering <- stats::kmeans(high_qPloidies, centers = matrix(start, ncol = 1))
  centers <- as.vector(wgd_clustering$centers)

  fold_change <- max(centers)/min(centers)
  if((wgd_clustering$betweenss/wgd_clustering$totss > 0.7) &
     (abs(fold_change-2) < 0.2)){
    # Assign each cell to the closer centre
    finite <- is.finite(all_ploidies)
    upper <- abs(all_ploidies - max(centers)) < abs(all_ploidies - min(centers))
    wgd_cells[finite] <- upper[finite]
  }
  return(wgd_cells)
}

#' copyCall
#'
#' Calls the copy number of every bin of every cell with \code{fitMeans} on the segmented read depth.
#'
#' With \code{anchor = "hmm"} (the default when the assay \code{hmm_cn} from \code{ploidy_correction(method =
#' "overlap")} is present), cells whose ploidy came from the overlap HMM (\code{ploidy_source == "hmm"}) take their
#' scale from it: reads per copy = the median of segmented / hmm_cn over the identified HMM bins, those called at
#' most colData \code{hmm_max_identified_state} (1.9.0, default 9; the overlaps cannot tell the states above it
#' apart). Every bin, unidentified ones included, then gets \code{round(segmented / reads per copy)}. Objects
#' without \code{hmm_max_identified_state} (from Songbird 1.8.0 or earlier) use all HMM bins, as before, with a
#' message; so does a cell where it is NA. The other cells, and all cells with \code{anchor = "peak"}, use the
#' search over modal states around \code{corr.ploidy} (1.4.0 and earlier). Cells with \code{ploidy_source ==
#' "above_range"} (r/g >= 1, too few identified bins, or a pooled DNA content above the ceiling; see
#' \code{overlap_hmm}) get NA copy calls (\code{copy_anchor = "none"}).
#'
#' The HMM anchor assumes that read depth is proportional to the well's own copies. With a well offset F != 0
#' (\code{ploidy_correction(F = )}), foreign DNA also adds read depth, so reads per copy is inflated and the copy
#' numbers are pulled toward the modal state (e.g. in a diploid with 0.45 foreign copies, 5 copies read as 4 and
#' 10-12 copies about one copy low; see \code{overlap_hmm}, "Read depth with a well offset").
#'
#' @param sbird_sce the songbird object; requires the 'segmented' and 'reads' assays and \code{corr.ploidy}
#' @param n_cpu number of cores for parallel processing; NULL uses all but one
#' @param anchor "hmm" or "peak"; NULL chooses "hmm" when the assay \code{hmm_cn} is present
#'
#' @return the songbird object with the assay 'copy', the per-cell noise estimate \code{bin_noise} and the
#'   scale used per cell, \code{copy_anchor} ("hmm", "peak" or "none")
#' @export
copyCall <- function(sbird_sce, n_cpu = NULL, anchor = NULL){
  if(is.null(n_cpu)){
    n_cpu <- parallel::detectCores() - 1
  }
  if(is.null(anchor)){
    anchor <- if('hmm_cn' %in% SummarizedExperiment::assayNames(sbird_sce)) 'hmm' else 'peak'
  }
  anchor <- match.arg(anchor, c('hmm', 'peak'))
  src <- SummarizedExperiment::colData(sbird_sce)$ploidy_source
  if(is.null(src)) src <- rep(NA_character_, ncol(sbird_sce))
  use_anchor <- (anchor == 'hmm') & (src %in% 'hmm')
  hmm_cn <- if(any(use_anchor)) SummarizedExperiment::assay(sbird_sce, 'hmm_cn') else NULL
  # anchor only on identified bins (state <= hmm_max_identified_state, 1.9.0); Inf = all bins (1.8.0)
  max_id <- rep(Inf, ncol(sbird_sce))
  if(any(use_anchor)){
    mi <- SummarizedExperiment::colData(sbird_sce)$hmm_max_identified_state
    if(is.null(mi)){
      message('copyCall: colData hmm_max_identified_state is missing (object from Songbird 1.8.0 or earlier); ',
              'the HMM anchor uses all HMM bins')
    }else{
      max_id <- as.numeric(mi)
      max_id[is.na(max_id)] <- Inf
    }
  }
  # Fit means to produce the final copy matrix
  cn_matrix <- c()
  segmented_matrix <- SummarizedExperiment::assay(sbird_sce, 'segmented')
  reads_matrix <- SummarizedExperiment::assay(sbird_sce, 'reads')

  use <- TRUE
  # drop = FALSE: a one-cell object stays a matrix (1.9.0 review E9)
  var_matrix <- segmented_matrix[use, , drop = FALSE] - reads_matrix[use, , drop = FALSE]
  sigmas <- apply(var_matrix, 2, function(x) sqrt(sum(x^2, na.rm = T)))
  sigmas[is.na(sigmas)] <- min(sigmas[sigmas > 0], na.rm = T)
  sigmas[sigmas == 0] <- min(sigmas[sigmas > 0], na.rm = T)

  # above_range cells (r/g >= 1; from 1.9.0 also too few identified HMM bins or a pooled DNA content above the
  # ceiling): no scale can be set from the overlaps, and the 2-8 search would silently report too few copies, so
  # their copy calls are NA (1.8.0)
  above <- src %in% 'above_range'
  cn_matrix <- pbmcapply::pbmclapply(1:ncol(segmented_matrix), function(i){
    if(above[i]) return(rep(NA_real_, nrow(segmented_matrix)))
    a <- NULL
    if(use_anchor[i]){
      a <- hmm_cn[, i]
      a[which(a > max_id[i])] <- NA_real_
    }
    fitMeans(segmented_matrix[,i], use, sigmas[i], sbird_sce$corr.ploidy[i], cn_anchor = a)
  }, mc.cores = n_cpu)
  cn_matrix <- do.call(cbind, cn_matrix)

  SummarizedExperiment::assay(sbird_sce, 'copy', withDimnames = F) <- cn_matrix
  sbird_sce$bin_noise <- sigmas
  sbird_sce$copy_anchor <- ifelse(above, 'none', ifelse(use_anchor, 'hmm', 'peak'))
  return(sbird_sce)
}

#' create_sce
#'
#' @param res a list of results from cell processing
#'
#' @return the initial songbird object
create_sce <- function(res){
  assay_cols <- c('uncorrected.reads', 'reads', 'ubh_tx')
  counts <- reads_to_matrix(res, assay_cols[1])
  reads <- reads_to_matrix(res, assay_cols[2])
  segmented <- reads_to_matrix(res, assay_cols[3])

  sbird_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = t(counts), reads = t(reads), segmented = t(segmented)))

  # Per cell file information
  sbird_sce$bam_file <- sapply(res, function(x) x$bam_file[1])
  sbird_sce$bedpe_file <- sapply(res, function(x) x$bedpe_file[1])
  sbird_sce$cell_id <- sapply(res, function(x) x$cell_id[1])

  # Global Cell Quantified Information
  sbird_sce$total_reads <- sapply(res, function(x) sum(x$uncorrected.reads, na.rm = T))
  sbird_sce$state_variance <- sapply(res, function(x) sqrt(sum((x$reads - x$ubh_tx)^2, na.rm = T)/nrow(x)))

  # Cell information derived from just the high quality regions
  sbird_sce$est_ploidy <- sapply(res, function(x) mean(x$est_ploidy))
  sbird_sce$coverage <- sapply(res, function(x) mean(x$Bin.Coverage, na.rm = T))
  avail_coverage <- rep(0, length(res))
  for(i in 1:length(res)){
    values <- res[[i]]$Bin.Quality
    values <- values[is.finite(values)]
    avail_coverage[i] <- mean(values, na.rm = T)
  }
  sbird_sce$est_genome_size <- avail_coverage

  # Artefactual duplicates counted before filter.bed (1.11.0, TODO R8); NA for cells without the counts
  cell_value <- function(x, col) if(col %in% names(x) && any(!is.na(x[[col]]))) x[[col]][!is.na(x[[col]])][1] else NA_real_
  if(any(vapply(res, function(x) 'dup_same' %in% names(x), logical(1)))){
    sbird_sce$dup_fragments <- vapply(res, cell_value, numeric(1), col = 'dup_fragments')
    sbird_sce$dup_same <- vapply(res, cell_value, numeric(1), col = 'dup_same')
    sbird_sce$dup_opp <- vapply(res, cell_value, numeric(1), col = 'dup_opp')
    sbird_sce$dup_rate <- (sbird_sce$dup_same - sbird_sce$dup_opp) / sbird_sce$dup_fragments
  }

  # Bin information
  SummarizedExperiment::rowData(sbird_sce)$chr <- res[[1]]$chromosome
  SummarizedExperiment::rowData(sbird_sce)$start <- res[[1]]$start
  SummarizedExperiment::rowData(sbird_sce)$end <- res[[1]]$end
  SummarizedExperiment::rowData(sbird_sce)$bin_name <- paste0(res[[1]]$chromosome, ':', res[[1]]$start, '-', res[[1]]$end)
  SummarizedExperiment::rowData(sbird_sce)$overlap_use <- res[[1]]$use
  SummarizedExperiment::rowData(sbird_sce)$gc <- res[[1]]$gc
  SummarizedExperiment::rowData(sbird_sce)$mappability <- res[[1]]$mappability
  SummarizedExperiment::rowData(sbird_sce)$euchromatin <- res[[1]]$euchromatin

  # All-pairs overlap counts and expectations (process.batch with overlap = TRUE)
  overlap_cols <- c('overlap_N', 'overlap_C', 'overlap_E_panel', 'overlap_E_mask')
  if(all(vapply(res, function(x) all(overlap_cols %in% names(x)), logical(1)))){
    for(a in overlap_cols){
      SummarizedExperiment::assay(sbird_sce, a, withDimnames = FALSE) <- t(reads_to_matrix(res, a))
    }
    # same-molecule neighbours (adjacency_qc), when counted
    adj_cols <- c('overlap_D_sig', 'overlap_D_bg')
    if(all(vapply(res, function(x) all(adj_cols %in% names(x)), logical(1)))){
      for(a in adj_cols){
        SummarizedExperiment::assay(sbird_sce, a, withDimnames = FALSE) <- t(reads_to_matrix(res, a))
      }
    }
    b <- res[[1]]
    bin_set <- (b$bases >= 90) & (b$mappability >= 50) & (b$use | b$mappability >= 80)
    SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set <- bin_set %in% TRUE
    sbird_sce$overlap_max_length <- sapply(res, function(x) {
      v <- attr(x, 'overlap')$max_length
      if(is.null(v)) NA_real_ else v
    })
  }
  return(sbird_sce)
}

#' create_sce_from_res
#'
#' @param res a list of results similar to the cell processing results
#' @param n_cpu number of cores to use for parallel processing, default is all but one core
#'
#' @return songbird object with the reads, counts, and segmented data
create_sce_from_res <- function(res, n_cpu=NULL){
  if(is.null(n_cpu)){
    n_cpu <- parallel::detectCores() - 1
  }

  reads <- reads_to_matrix(res, 'reads')
  counts <- reads_to_matrix(res, 'uncorrected.reads')
  segmented <- pbmcapply::pbmclapply(res, function(x) ubh_segment(x$reads), mc.cores = n_cpu)
  segmented <- do.call(rbind, segmented)

  sbird_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = t(counts), reads = t(reads), segmented = t(segmented)))

  # Per cell file information
  sbird_sce$bam_file <- NA
  sbird_sce$bedpe_file <- NA
  sbird_sce$cell_id <- sapply(res, function(x) unique(x$cell_id))
  sbird_sce$total_reads <- apply(counts, 1, function(x) sum(x, na.rm = T))

  # Cell information derived from just the high quality regions
  sbird_sce$est_ploidy <- NULL
  sbird_sce$coverage <- NULL
  sbird_sce$est_genome_size <- NULL

  # Bin information
  SummarizedExperiment::rowData(sbird_sce)$chr <- res[[1]]$chromosome
  SummarizedExperiment::rowData(sbird_sce)$start <- res[[1]]$start
  SummarizedExperiment::rowData(sbird_sce)$end <- res[[1]]$end
  SummarizedExperiment::rowData(sbird_sce)$bin_name <- paste0(res[[1]]$chromosome, ':', res[[1]]$start, '-', res[[1]]$end)
  SummarizedExperiment::rowData(sbird_sce)$overlap_use <- res[[1]]$use
  SummarizedExperiment::rowData(sbird_sce)$gc <- res[[1]]$gc
  SummarizedExperiment::rowData(sbird_sce)$mappability <- res[[1]]$mappability
  return(sbird_sce)
}

