#' Reads_to_Matrix
#' This function converts a long form data into a matrix
#'
#' @param data list of cell processing results
#' @param column column to select from
#' @param return_counts boolean to return total reads
#'
#' @return a matrix of reads or counts
#' @noRd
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
#' @noRd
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
#' \strong{Deprecated} in Songbird 1.21.0; use \code{copyCall()} instead. It still works and gives the same result;
#' see \link{Songbird-deprecated}. Rounds values to the nearest multiple of \code{rpcn} and scores the fit with a
#' normal log-likelihood.
#'
#' @param values numeric vector of segmented read counts to fit
#' @param rpcn reads per copy number (the value of one copy)
#' @param sigma estimate of the noise within the bins
#' @param return_cn TRUE returns the per-value log-likelihoods and copy numbers; FALSE (default) their sum
#'
#' @return a list with \code{fit} (log-likelihood per value) and \code{states} (copy numbers) if
#'   \code{return_cn}, otherwise the summed log-likelihood
#'
#' @export
est_cn <- function(values, rpcn, sigma, return_cn = F){
  songbird_deprecated('est_cn', 'copyCall()')
  .est_cn(values = values, rpcn = rpcn, sigma = sigma, return_cn = return_cn)
}

# Internal copy of est_cn() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.est_cn <- function(values, rpcn, sigma, return_cn = F){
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
#' @noRd
tune_rpcn <- function(values, null, uniploid, sigma){
  score <- .est_cn(values, uniploid, sigma) - .est_cn(null, uniploid, sigma)
  return(-score)
}

#' get_peak
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{copyCall()} instead. It still works and gives the same result;
#' see \link{Songbird-deprecated}.
#' The most frequent value of a cell's segmented depth: the top of a kernel density (Sheather-Jones bandwidth) of the
#' positive, non-NA values. It returns their median instead when there is at most one distinct value, when the top
#' lies below 0, or when the density fails. Used by the search over modal states (\code{fitMeans} without an
#' anchor).
#'
#' @param vals numeric vector of segmented read counts to pick a peak from
#'
#' @return The final peak - either the density peak or the median
#' @export
get_peak <- function(vals){
  songbird_deprecated('get_peak', 'copyCall()')
  .get_peak(vals = vals)
}

# Internal copy of get_peak() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.get_peak <- function(vals){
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
#' \strong{Deprecated} in Songbird 1.21.0; use \code{copyCall()} instead. It still works and gives the same result;
#' see \link{Songbird-deprecated}.
#' Copy numbers of one cell from its segmented depth by the search over modal states of Songbird 1.4.0 and earlier
#' (\code{copyCall(anchor = "peak")} or \code{fallback = "peak"}), or from a given copy-number anchor. Without an
#' anchor, each candidate modal state around \code{expected_ploidy} (2 to 8 without one; half and twice the expected
#' ploidy are left out) sets reads per copy from the density peak of the depth (\code{get_peak}), tuned within half a
#' copy; the candidate with the best normal log-likelihood against a uniform null, with a penalty for a mean copy
#' number away from \code{expected_ploidy}, wins. Not used by the default pipeline (\code{copyCall} after the block
#' model takes the copy numbers of \code{cell_block_model} as they are).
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
#' @return The final CN state for each bin (all NA when more than half of \code{means} is NA)
#' @export
fitMeans <- function(means, use, sigma, expected_ploidy = NA, cn_anchor = NULL){
  songbird_deprecated('fitMeans', 'copyCall()')
  .fitMeans(means = means, use = use, sigma = sigma, expected_ploidy = expected_ploidy, cn_anchor = cn_anchor)
}

# Internal copy of fitMeans() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.fitMeans <- function(means, use, sigma, expected_ploidy = NA, cn_anchor = NULL){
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
  peak <- .get_peak(means)
  if(peak < 0){
    means <- abs(means)
    peak <- .get_peak(means)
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
    res <- .est_cn(means, uniploid, sigma, return_cn = T)
    null_res <- .est_cn(null_means, uniploid, sigma, return_cn = T)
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
#' Sets each cell's ploidy (\code{corr.ploidy}) and its source (\code{ploidy_source}), which \code{copyCall} uses.
#'
#' \code{method = "block"} (the default from 1.18.0; needs the overlap assays of \code{process.batch(overlap =
#' TRUE)}, \code{segmented} and \code{reads}): runs \code{cell_block_model}. The overlap rate of a segment with k
#' copies is \eqn{g [1 - (1 - A) k / (k + f)^2]}: A (overlaps inside one molecule, measured from the crossings of
#' \code{count_crossings}) and the ambient DNA in f are constants per dispense block (\code{dispense_blocks}),
#' estimated from the cells with at least 300,000 fragments; index hopping per well comes from
#' \code{add_contamination}; nothing is fitted per cell and there is no prior. Every cell with at least
#' \code{min_fragments} fragments (default 100,000 for this method) is called; a called cell below 300,000 gets
#' \code{qc_low_depth}. The calibration factor g must be given (\code{fit_overlap_g_pairs}) or be in colData
#' \code{overlap_g}: the default \code{g = 1} is not used. Optional inputs, each with a message when absent: the
#' dispense blocks (one block), the hopped share \code{contam_hop} (0), the S-phase flag \code{s_phase} (no cell
#' left out of the block constants). Without colData \code{cross_pairs} the crossings are counted here
#' (\code{count_crossings}), which needs the fragment files on disk. Further arguments of \code{cell_block_model} go
#' in \code{block_args}. The
#' outputs carry the same names as those of \code{method = "excess"}: \code{ploidy_source} is "excess" for a
#' called cell, \code{metadata(sbird_sce)$ploidy_method} is "excess" (the family: the scale from the excess of
#' the overlap rate), and \code{metadata(sbird_sce)$ploidy_model} says which model ran, "block" or "cell".
#'
#' \code{method = "excess"} (the default of 1.15.0 to 1.17.0; needs the overlap assays of \code{process.batch(overlap =
#' TRUE)} and \code{segmented}): runs \code{cell_excess_A}. Every cell with at least \code{min_fragments}
#' fragments gets its depth scale and its copy numbers from the model \eqn{C = g E (k - 1 + A) / k}, with one
#' excess A per cell. \code{corr.ploidy} is \code{scale_ploidy}; \code{ploidy_source} is "excess", or
#' "too_shallow" (fewer fragments than \code{min_fragments}) or "no_estimate" (no fit for another reason: no g,
#' too few usable bins or segments) for a cell without an estimate. Such a cell gets no ploidy and, in
#' \code{copyCall}, no copy numbers. There is no clustering, no test for a doubled ploidy and no preference for
#' even ploidies: a G2 cell, a well with two cells or a cell after whole-genome doubling is fitted like any other
#' cell and reads its own ploidy, about twice that of a G1 cell. One limit applies to every cell with a single
#' copy state (a flat G2 cell, for example): its overlaps cannot fix its scale, so the excess A of its group
#' decides, and a cell whose own excess is far from that of its group can read one copy off. Such cells are
#' marked in \code{A_status} and by the check \code{scale_status} of \code{qc_overall}. \code{wgd} is NA (not
#' assessed). \code{overlap_g} (the g used) and \code{overlap_fragments} (fragments in the bins of the fit) are
#' written as well. The overlap HMM does not run. If it ran on the object before, or is run afterwards with
#' \code{overlap_hmm}, it is a second opinion: its source per cell is in \code{hmm_source}, and
#' \code{ploidy_source} and \code{corr.ploidy} stay those of this estimate, so that \code{qc_overall} can compare
#' the two. Pass the cross-cell g of \code{fit_overlap_g_pairs}; the default \code{g = 1} is uncalibrated.
#'
#' The method that ran last is recorded in \code{metadata(sbird_sce)$ploidy_method}; \code{copyCall} and the QC
#' functions follow it.
#'
#' The two older methods run only when asked for. An object without overlap counts is an error with the default
#' \code{method = NULL}: "window" must be named.
#'
#' \code{method = "overlap"} (the default of 1.5.0 to 1.14.0):
#' every cell gets its own ploidy from the overlap HMM (\code{overlap_hmm}): \code{hmm_ploidy}, the mean
#' copy number over the autosomal overlap bins, with the HMM state in bins up to \code{max_identified_state} and
#' read depth (\code{round(segmented / hmm_rpcn)}) in the bins called above it (1.9.0; before, the mean Viterbi
#' state, now \code{hmm_ploidy_raw}). Cells with fewer than \code{min_fragments} fragments in those bins
#' get the pooled DNA content K - N F, with K = 1/(1 - r/g) (K when F = 0), instead, and cells with fewer than
#' \code{min_fragments_pooled} get no ploidy (NA). Cells with
#' \code{ploidy_source = "above_range"} also get NA, and no copy calls: r/g >= 1, an HMM cell with less than
#' \code{min_identified_share} of its bins identified, or a pooled-ratio cell with K - N F above
#' \code{max_identified_state}. There is no clustering and no WGD test: a G2 cell or a cell after whole-genome
#' doubling simply reads about twice the ploidy. \code{wgd} is NA (not assessed).
#'
#' \code{method = "window"} (1.4.0 and earlier; this is the only place in the package that changes a ploidy by a
#' test for a doubled genome; \code{ploidy_source} is "window" for every cell, and \code{copyCall} then needs
#' \code{anchor = "peak"}): clusters cells on their segmented profiles
#' (\code{identify_subclones(method = "changepoint")}, stored as \code{pc_groups}) and gives each cell the mean
#' \code{est_ploidy} of the
#' good cells in its cluster (finite estimate between 0 and 10, more than \code{min_reads} reads; at least 11
#' needed). Within a cluster, \code{detect_wgd} can split off a group at about twice the ploidy; each group then
#' gets its own mean. Cells without a finite estimate get the mean of the lower group.
#'
#' @param sbird_sce the songbird object from \code{process.batch}
#' @param min_reads ("window") minimum number of reads (colData \code{total_reads}) for a cell's estimate to be
#'   used (default 100000)
#' @param k ("window") number of nearest neighbours for the clustering (default 45)
#' @param callWGD ("window") if FALSE, \code{wgd} is reported as FALSE for every cell (the group means are still
#'   used; default TRUE)
#' @param method "block", "excess", "overlap" or "window"; NULL is "block", and an error when the object has no
#'   overlap counts
#' @param expectation ("block", "excess", "overlap") 'panel' (default) or 'mask' expected counts
#' @param g ("block", "excess", "overlap") calibration factor: one finite number > 0, or one value per cell;
#'   "block" also takes the list of \code{fit_overlap_g_pairs}. The default 1 (uncalibrated) is used by "excess"
#'   and "overlap" only: "block" needs a g, given here or in colData \code{overlap_g}
#' @param states ("overlap") copy-number states of the HMM (default 1:12)
#' @param min_fragments ("block", "excess") cells with fewer fragments in the bins of the fit get no estimate;
#'   ("overlap") cells with fewer fragments in the HMM bins use the pooled ratio. NULL (default): 1e5 for "block",
#'   3e5 for the other methods. With "block", a value above the \code{deep_fragments} of \code{cell_block_model}
#'   (3e5) raises \code{deep_fragments} to it, with a message, unless \code{block_args} sets it
#' @param min_fragments_pooled ("overlap") cells with fewer fragments in the HMM bins get no ploidy (NA; default 1e5)
#' @param eps ("overlap") emission floor of the HMM's 1-copy state (default 0.01)
#' @param min_bin_fraction ("block", "excess", "overlap") bins with fewer fragments than this fraction of the cell's
#'   median are left out (default 0.1)
#' @param n_cpu ("block", "excess", "overlap") number of cores; NULL uses all but one
#' @param group ("excess") NULL (default; one group) or the name of a colData column, for example the sample: the
#'   prior of A is made per group, see \code{cell_excess_A}. Ignored by "block", with a warning
#' @param excess_args ("excess") named list of further arguments of \code{cell_excess_A} (for example
#'   \code{list(prior_covariates = "contam_line")}); not the arguments that \code{ploidy_correction} sets
#' @param block_args ("block") named list of further arguments of \code{cell_block_model} (for example
#'   \code{list(donor_profile = dp)} or \code{list(depth_sd = 0.15)}); not the arguments that
#'   \code{ploidy_correction} sets
#' @param max_identified_state ("overlap") highest HMM state the overlaps identify (default 9); bins called above
#'   it take their copy number from read depth, see \code{overlap_hmm}
#' @param min_identified_share ("overlap") HMM cells with a smaller share of identified bins are "above_range"
#'   (default 0.5)
#' @param F ("overlap") per-cell offset in copies: a number, one value per cell, a colData column name, or "cell"
#'   (estimated per cell from the HMM's modal state); 0 (default) = none. See \code{overlap_hmm}
#' @param cells_per_well ("overlap") cells per well N: a number (default 1), one value per cell, or a colData column
#'   name; the HMM uses the well offset N F
#' @param F_window,F_max,F_passes,min_modal_bins ("overlap", \code{F = "cell"} only) see \code{overlap_hmm}
#'
#' @return the songbird object with \code{corr.ploidy} and \code{wgd} in colData, and
#'   \code{metadata(sbird_sce)$ploidy_method} ("excess" after "block" and "excess", else the method's name).
#'   \itemize{
#'     \item "block" and "excess" add \code{ploidy_source} ("excess", "too_shallow" or "no_estimate"),
#'       \code{overlap_g} (the g used), \code{overlap_fragments} (fragments in the bins of the fit) and the outputs
#'       of \code{cell_block_model} or \code{cell_excess_A} (\code{scale_ploidy}, \code{scale_k}, \code{scale_rpcn},
#'       \code{scale_posterior}, \code{A_cell}, \code{A_status}, ..., assay \code{copy_A}), and
#'       \code{metadata(sbird_sce)$ploidy_model} ("block" or "cell"). "block" also adds \code{block_id},
#'       \code{block_A}, \code{block_phi}, \code{block_h}, \code{f_ambient}, \code{f_hopping}, \code{scale_lead},
#'       \code{qc_low_depth}, ... and \code{metadata(sbird_sce)$block_model}, and the crossings
#'       (\code{cross_pairs}, ...) when it counted them.
#'     \item "overlap" adds the \code{overlap_hmm} outputs (assay \code{hmm_cn}, \code{hmm_ploidy},
#'       \code{hmm_ploidy_raw}, \code{hmm_unidentified_frac}, \code{ploidy_source}, ...; with \code{F = "cell"} also
#'       the per-cell F of \code{cell_offset_F}, \code{F_cell}, \code{F_status}, ..., \code{F_passes_used} and
#'       \code{F_converged}; without it, per-cell F columns of an earlier run are removed).
#'     \item "window" adds \code{pc_groups} and sets \code{ploidy_source} to "window".
#'   }
#'   "overlap" and "window" remove the colData and metadata that only a block-model fit writes.
#' @examples
#' \dontrun{
#' # sbird_sce from process.batch(bedpes = bedpes, genome = "hg38")
#' g <- fit_overlap_g_pairs(sbird_sce)$g
#' sbird_sce <- count_crossings(sbird_sce, n_cpu = 8)   # optional: counted here when absent
#' sbird_sce <- dispense_blocks(sbird_sce)              # optional: one block without it
#' sbird_sce <- ploidy_correction(sbird_sce, g = g)     # the block model
#' sbird_sce <- copyCall(sbird_sce)
#'
#' # an argument of cell_block_model
#' sbird_sce <- ploidy_correction(sbird_sce, g = g, block_args = list(depth_sd = 0.2))
#' }
#' @export
ploidy_correction <- function(sbird_sce, min_reads = 100000, k = 45, callWGD = TRUE, method = NULL,
                              expectation = 'panel', g = 1, states = 1:12, min_fragments = NULL,
                              min_fragments_pooled = 1e5, eps = 0.01, min_bin_fraction = 0.1, n_cpu = NULL,
                              max_identified_state = 9, min_identified_share = 0.5, F = 0, cells_per_well = 1,
                              F_window = c(-0.1, 0.9), F_max = 0.6, F_passes = 3, min_modal_bins = 50,
                              group = NULL, excess_args = list(), block_args = list()){
  g_given <- !missing(g) && !is.null(g)
  if(is.null(method)){
    # 1.15.0: no method is chosen silently for an object without overlap counts ("window" clusters the cells
    # and splits clusters by a test for a doubled ploidy)
    if(!('overlap_C' %in% SummarizedExperiment::assayNames(sbird_sce))){
      stop('ploidy_correction: the object has no overlap counts (process.batch(overlap = TRUE) with bedpe files), ',
           'so the default method "block" cannot run. The method of Songbird 1.4.0 and earlier must be asked ',
           'for: method = "window" (it clusters the cells and can split a cluster at twice the ploidy).')
    }
    method <- 'block'
  }
  method <- match.arg(method, c('block', 'excess', 'overlap', 'window'))
  # 1.18.0: the block model calls cells from 1e5 fragments; the other methods keep 3e5
  if(is.null(min_fragments)) min_fragments <- if(method == 'block') 1e5 else 3e5
  # the outputs that "block" and "excess" share (the contract of copyCall and of the QC and plot functions)
  finish_excess <- function(sbird_sce, g_cell, model){
    idx <- hmm_rows(sbird_sce)
    N <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE])
    # the same fragment count as the estimate uses for its limit (bins that pass the near-empty mask)
    frags <- colSums(ifelse(bin_mask(N, min_bin_fraction), N, 0), na.rm = TRUE)
    has <- is.finite(sbird_sce$scale_ploidy) & is.finite(sbird_sce$scale_rpcn)
    sbird_sce$overlap_fragments <- as.numeric(frags)
    sbird_sce$overlap_g <- g_cell
    sbird_sce$ploidy_source <- ifelse(has, 'excess', ifelse(frags < min_fragments, 'too_shallow', 'no_estimate'))
    sbird_sce$corr.ploidy <- ifelse(has, sbird_sce$scale_ploidy, NA_real_)
    sbird_sce$wgd <- NA
    S4Vectors::metadata(sbird_sce)$ploidy_method <- 'excess'
    S4Vectors::metadata(sbird_sce)$ploidy_model <- model
    sbird_sce
  }
  keep_hmm_source <- function(sbird_sce){
    cd0 <- SummarizedExperiment::colData(sbird_sce)
    # An earlier overlap-HMM run keeps its source in hmm_source (overlap_hmm writes it from 1.15.0). An object of
    # 1.14.0 or earlier has it in ploidy_source only: it is copied before ploidy_source is overwritten.
    if(is.null(cd0$hmm_source) && !is.null(cd0$ploidy_source) && !is.null(cd0$hmm_ploidy) &&
       ploidy_method(sbird_sce) %in% 'overlap'){
      sbird_sce$hmm_source <- as.character(cd0$ploidy_source)
    }
    sbird_sce
  }
  if(method == 'block'){
    if(!is.list(block_args)) stop('block_args must be a list of arguments of cell_block_model')
    reserved <- c('sbird_sce', 'g', 'expectation', 'min_fragments', 'min_bin_fraction', 'n_cpu')
    if(length(block_args) > 0 && (is.null(names(block_args)) || any(names(block_args) %in% c('', reserved)))){
      stop('block_args must be named, and must not hold ', paste(reserved, collapse = ', '),
           ' (these are arguments of ploidy_correction)')
    }
    if(!is.null(group)){
      warning('ploidy_correction: group is an argument of method "excess" (the prior of A per group); the block ',
              'model has no prior and ignores it. Dispense blocks are given with block_args = list(block = ).')
    }
    if(length(excess_args) > 0){
      warning('ploidy_correction: excess_args are arguments of method "excess" (cell_excess_A) and are ignored by ',
              'the default method "block"; its arguments go in block_args')
    }
    sbird_sce <- keep_hmm_source(sbird_sce)
    no_g <- 'ploidy_correction: the block model needs the calibration factor g. Fit it with fit_overlap_g_pairs(sbird_sce)$g and pass it as g (the default g = 1, uncalibrated, is not used).'
    if(g_given){
      g_cell <- per_cell(sbird_sce, if(is.list(g) && !is.null(g$g)) g$g else g, 'g')
    }else{
      if(!('overlap_g' %in% names(SummarizedExperiment::colData(sbird_sce)))) stop(no_g)
      g_cell <- per_cell(sbird_sce, 'overlap_g', 'g')
      # an overlap_g of 1 in every cell is the uncalibrated default of an earlier run, not a fitted g
      if(all(g_cell[is.finite(g_cell)] == 1)){
        stop(no_g, ' colData overlap_g holds 1 for every cell: the uncalibrated default of an earlier run.')
      }
    }
    # the block constants come from the cells with deep_fragments (3e5) or more; a higher call limit raises it
    if(is.null(block_args$deep_fragments) && min_fragments > eval(formals(cell_block_model)$deep_fragments)){
      message('ploidy_correction: min_fragments (', min_fragments, ') is above the limit of the cells that give ',
              'the block constants; block_args deep_fragments is set to it')
      block_args$deep_fragments <- min_fragments
    }
    cores <- if(is.null(n_cpu)) max(parallel::detectCores() - 1L, 1L) else n_cpu
    sbird_sce <- do.call(cell_block_model, c(list(sbird_sce, g = g_cell, expectation = expectation,
                                                  min_fragments = min_fragments,
                                                  min_bin_fraction = min_bin_fraction, n_cpu = cores), block_args))
    return(finish_excess(sbird_sce, g_cell, 'block'))
  }
  if(method == 'excess'){
    if(!is.list(excess_args)) stop('excess_args must be a list of arguments of cell_excess_A')
    reserved <- c('sbird_sce', 'g', 'group', 'expectation', 'min_fragments', 'min_bin_fraction', 'n_cpu')
    if(length(excess_args) > 0 && (is.null(names(excess_args)) || any(names(excess_args) %in% c('', reserved)))){
      stop('excess_args must be named, and must not hold ', paste(reserved, collapse = ', '),
           ' (these are arguments of ploidy_correction)')
    }
    if(length(block_args) > 0){
      warning('ploidy_correction: block_args are arguments of the default method "block" (cell_block_model) and ',
              'are ignored by method "excess"; its arguments go in excess_args')
    }
    sbird_sce <- keep_hmm_source(sbird_sce)
    g_cell <- per_cell(sbird_sce, g, 'g')
    cores <- if(is.null(n_cpu)) max(parallel::detectCores() - 1L, 1L) else n_cpu
    # (cell_excess_A removes the columns of an earlier run of the block model: they do not describe this estimate)
    sbird_sce <- do.call(cell_excess_A, c(list(sbird_sce, g = g_cell, group = group, expectation = expectation,
                                               min_fragments = min_fragments,
                                               min_bin_fraction = min_bin_fraction, n_cpu = cores), excess_args))
    return(finish_excess(sbird_sce, g_cell, 'cell'))
  }
  # the method that makes the calls is recorded before the estimate runs: overlap_hmm writes ploidy_source only
  # when the overlap HMM is that method
  S4Vectors::metadata(sbird_sce)$ploidy_method <- method
  # another estimate takes over the calls: what only a block-model fit wrote goes (1.18.0), so that qc_overall and
  # the plots do not read it
  sbird_sce <- block_clear(sbird_sce)
  if(method == 'overlap'){
    sbird_sce <- .overlap_hmm(sbird_sce, expectation = expectation, g = g, states = states,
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
  # 1.19.0: the changepoint method (the default of identify_subclones is the consensus method in 1.19.0 and the leiden
  # method from 1.20.0; both need copy calls)
  sbird_sce <- identify_subclones(sbird_sce, assay = 'segmented', k = k, method = 'changepoint', column_name = 'pc_groups')
  clonal_membership <- SingleCellExperiment::colData(sbird_sce)[['pc_groups']]
  # cells that the clustering left out (no value in 'segmented') have NA membership: no ploidy
  subclones <- unique(stats::na.omit(clonal_membership))
  sbird_sce$wgd <- FALSE
  sbird_sce$corr.ploidy <- NA
  # 1.15.0: the source says that this method set the ploidy (a "excess" or "hmm" of an earlier run must not stay)
  sbird_sce$ploidy_source <- rep('window', ncol(sbird_sce))
  for(subclone in subclones){
    clone <- clonal_membership %in% subclone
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
#' @noRd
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

# The bins whose depth QDNAseq could not correct (no reference sequence, or GC content / mappability outside the range of
# its correction fit, e.g. most of chrY): stored by process.batch from 1.17.0 on as rowData or assay reads_filtered; their
# reads and segmented depth are stored as 0. A bins x cells logical matrix, or NULL for an object without stored flags.
filtered_bins <- function(sbird_sce){
  n <- nrow(sbird_sce); m <- ncol(sbird_sce)
  if('reads_filtered' %in% SummarizedExperiment::assayNames(sbird_sce)){
    fl <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'reads_filtered')) %in% TRUE
  }else if('reads_filtered' %in% names(SummarizedExperiment::rowData(sbird_sce))){
    fl <- rep(SummarizedExperiment::rowData(sbird_sce)$reads_filtered %in% TRUE, m)
  }else return(NULL)
  matrix(fl, n, m)
}

# A copy-number matrix (bins x cells of sbird_sce) with NA on the bins without a call: the excluded short arms of the
# acrocentric chromosomes (rowData arm_excluded, 1.17.0) and the filtered bins (filtered_bins, 1.21.1; before, their
# segmented depth of 0 gave copy 0)
na_uncalled_bins <- function(sbird_sce, M){
  ex <- SummarizedExperiment::rowData(sbird_sce)$arm_excluded
  if(!is.null(ex)) M[ex %in% TRUE, ] <- NA_real_
  fl <- filtered_bins(sbird_sce)
  if(!is.null(fl)) M[fl] <- NA_real_
  M
}

#' copyCall
#'
#' Writes the copy number of every bin of every cell (assay \code{copy}), from the estimate that
#' \code{ploidy_correction} ran.
#'
#' With \code{anchor = "excess"} (the default after \code{ploidy_correction} with the default method "block" or
#' with \code{method = "excess"}, also when that run gave no cell an estimate), the copy numbers of a cell with an
#' estimate (\code{ploidy_source == "excess"}) are the copy numbers of \code{cell_block_model} or
#' \code{cell_excess_A}, assay \code{copy_A}, unchanged: in a fitted autosomal segment the copy number that its depth
#' and its overlaps support together; in a bin outside the fit that lies in the same run of constant segmented depth
#' as a fitted segment (a masked or near-empty bin, for example) the copy number of that segment; in every other bin
#' (short segments, chrX, chrY) \code{round(segmented / scale_rpcn)}. No search and no rounding to a preferred
#' ploidy follows.
#'
#' Under every anchor, the bins that QDNAseq filtered (rowData or assay \code{reads_filtered}: no reference
#' sequence, or GC content and mappability outside the range of its correction fit; most of chrY, about 85 of its
#' 115 bins of 500 kb on hg38) get NA, as do the excluded short arms of \code{annotate_arms}. Their depth is stored as
#' 0, which gave them copy 0 up to 1.21.0. Objects without stored flags (e.g. made before 1.17.0) keep the old values.
#'
#' A cell without an anchor gets no call: its copy numbers are NA and \code{copy_anchor} is "none". With the
#' anchor "excess" these are the cells with \code{ploidy_source} "too_shallow" or "no_estimate"; with the anchor
#' "hmm" the cells whose ploidy did not come from the HMM (pooled ratio, too shallow) and HMM cells with fewer
#' than 10 bins to set the scale. Up to 1.14.0 such cells went into the search over modal states (below) without
#' a word. \code{fallback = "peak"} brings that back for them.
#'
#' The search over modal states (\code{fitMeans} without an anchor; 1.4.0 and earlier) tries modal copy numbers
#' around \code{corr.ploidy}, or 2 to 8 without one, and leaves out candidates at half and at twice the expected
#' ploidy. It runs only when asked for: \code{anchor = "peak"} (all cells) or \code{fallback = "peak"} (cells
#' without an anchor). With \code{anchor = NULL} an object without an estimate, or with the ploidy of
#' \code{method = "window"}, is an error that names \code{anchor = "peak"}. An anchor given by name that no cell
#' of the object can serve gives a warning.
#'
#' With \code{anchor = "hmm"} (the default after \code{ploidy_correction(method = "overlap")}), cells whose
#' ploidy came from the overlap HMM (source "hmm" in \code{hmm_source}, or in \code{ploidy_source} on objects
#' of 1.14.0 and earlier) take their
#' scale from it: reads per copy = the median of segmented / hmm_cn over the identified HMM bins, those called at
#' most colData \code{hmm_max_identified_state} (1.9.0, default 9; the overlaps cannot tell the states above it
#' apart). Every bin, unidentified ones included, then gets \code{round(segmented / reads per copy)}. Objects
#' without \code{hmm_max_identified_state} (from Songbird 1.8.0 or earlier) use all HMM bins, as before, with a
#' message; so does a cell where it is NA. Cells with \code{ploidy_source ==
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
#' @param anchor "excess", "hmm" or "peak"; NULL follows the method that \code{ploidy_correction} ran last:
#'   "excess" after the default \code{method = "block"} and after \code{method = "excess"} (the copy numbers of
#'   \code{cell_block_model} or \code{cell_excess_A}, assay \code{copy_A}), "hmm" after \code{method = "overlap"},
#'   else an error
#' @param fallback what a cell without an anchor gets: "none" (the default: no call) or "peak" (the search over
#'   modal states)
#'
#' @return the songbird object with the assay 'copy' (NA for cells without a call and, under every anchor, on the
#'   excluded short arms of \code{annotate_arms} and on the bins that QDNAseq filtered), the per-cell noise estimate \code{bin_noise} (root of the summed
#'   squares of \code{segmented - reads}) and the source of the copy numbers of each cell, \code{copy_anchor}
#'   ("excess", "hmm", "peak" or "none")
#' @examples
#' \dontrun{
#' # after the default ploidy_correction(sbird_sce, g = g): the copy numbers of the block model
#' sbird_sce <- copyCall(sbird_sce)
#' table(sbird_sce$copy_anchor)
#' cn <- SummarizedExperiment::assay(sbird_sce, "copy")
#' }
#' @export
copyCall <- function(sbird_sce, n_cpu = NULL, anchor = NULL, fallback = c('none', 'peak')){
  fallback <- match.arg(fallback)
  if(is.null(n_cpu)){
    n_cpu <- max(parallel::detectCores() - 1L, 1L, na.rm = TRUE)
  }
  an <- SummarizedExperiment::assayNames(sbird_sce)
  src <- SummarizedExperiment::colData(sbird_sce)$ploidy_source
  if(is.null(src)) src <- rep(NA_character_, ncol(sbird_sce))
  src <- as.character(src)
  # the source of the overlap HMM per cell: hmm_source (1.15.0), or ploidy_source when the HMM makes the calls
  method <- ploidy_method(sbird_sce)
  hsrc <- hmm_src(sbird_sce)
  explicit <- !is.null(anchor)
  if(is.null(anchor)){
    # 1.15.0: the anchor follows the estimate that ploidy_correction ran last (also when that run gave no cell an
    # estimate); the search over modal states is never chosen silently
    anchor <- if(method %in% 'excess') 'excess' else if(method %in% 'overlap' && 'hmm_cn' %in% an) 'hmm' else
      if(method %in% 'window') stop('copyCall: the ploidy of this object comes from ploidy_correction(method = ',
                                    '"window"), which gives no scale per cell. The search over modal states ',
                                    'must be asked for: anchor = "peak".') else
      stop('copyCall: the object has no ploidy estimate to anchor the copy numbers on (run ploidy_correction ',
           'first). The search over modal states of Songbird 1.4.0 and earlier must be asked for: anchor = "peak".')
  }
  anchor <- match.arg(anchor, c('excess', 'hmm', 'peak'))
  if(anchor == 'excess' && !all(c('copy_A') %in% an)){
    stop('copyCall(anchor = "excess") needs the assay copy_A (ploidy_correction with the default method or method = "excess")')
  }
  if(anchor == 'hmm' && !('hmm_cn' %in% an)){
    stop('copyCall(anchor = "hmm") needs the assay hmm_cn (ploidy_correction(method = "overlap"))')
  }
  corr_ploidy <- SummarizedExperiment::colData(sbird_sce)$corr.ploidy
  if(is.null(corr_ploidy)) corr_ploidy <- rep(NA_real_, ncol(sbird_sce))
  corr_ploidy <- as.numeric(corr_ploidy)
  # anchor "excess": the copy numbers of cell_excess_A (copy_A) as they are, for the cells whose ploidy it set
  use_excess <- rep(FALSE, ncol(sbird_sce))
  copy_A <- NULL
  if(anchor == 'excess'){
    copy_A <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'copy_A'))
    rpcn_A <- SummarizedExperiment::colData(sbird_sce)$scale_rpcn
    # cells with an estimate of cell_excess_A: a finite scale and copy numbers (ploidy_source is "excess" for
    # exactly these cells after ploidy_correction; cell_excess_A called directly writes no source)
    use_excess <- (if(is.null(rpcn_A)) rep(FALSE, ncol(sbird_sce)) else is.finite(rpcn_A)) &
      unname(colSums(is.finite(copy_A)) > 0)
  }
  use_anchor <- (anchor == 'hmm') & (hsrc %in% 'hmm')
  if(explicit && anchor != 'peak' && !any(use_excess | use_anchor)){
    warning('copyCall(anchor = "', anchor, '"): no cell of this object has that estimate; every cell is without ',
            'a call', if(fallback == 'peak') ' from it and goes into the search' else '')
  }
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
  # drop = FALSE: a one-cell object stays a matrix (1.9.0)
  var_matrix <- segmented_matrix[use, , drop = FALSE] - reads_matrix[use, , drop = FALSE]
  sigmas <- apply(var_matrix, 2, function(x) sqrt(sum(x^2, na.rm = T)))
  sigmas[is.na(sigmas)] <- min(sigmas[sigmas > 0], na.rm = T)
  sigmas[sigmas == 0] <- min(sigmas[sigmas > 0], na.rm = T)

  # above_range cells (r/g >= 1; from 1.9.0 also too few identified HMM bins or a pooled DNA content above the
  # ceiling): no scale can be set from the overlaps, and the 2-8 search would silently report too few copies, so
  # their copy calls are NA (1.8.0)
  above <- (anchor != 'excess') & ((if(anchor == 'hmm') hsrc else src) %in% 'above_range')
  # 1.15.0: a cell labelled "hmm" must have the bins to set the scale (fitMeans needs 10 and would otherwise
  # enter the search without a word); the label then says what was done
  if(any(use_anchor)){
    for(i in which(use_anchor)){
      a <- hmm_cn[, i]
      a[which(a > max_id[i])] <- NA_real_
      s <- segmented_matrix[, i]
      ok <- is.finite(s) & (s > 1e-3) & is.finite(a) & (a >= 1)
      if(sum(ok) < 10 || !is.finite(stats::median(s[ok] / a[ok]))) use_anchor[i] <- FALSE
    }
  }
  # cells without an anchor: no call, unless the search over modal states is asked for (fallback = "peak", or
  # anchor = "peak" for all cells)
  search <- !above & !use_excess & !use_anchor & (anchor == 'peak' | fallback == 'peak')
  cn_matrix <- pbmcapply::pbmclapply(1:ncol(segmented_matrix), function(i){
    if(use_excess[i]) return(as.numeric(copy_A[, i]))
    if(above[i] || !(use_anchor[i] || search[i])) return(rep(NA_real_, nrow(segmented_matrix)))
    a <- NULL
    if(use_anchor[i]){
      a <- hmm_cn[, i]
      a[which(a > max_id[i])] <- NA_real_
    }
    .fitMeans(segmented_matrix[,i], use, sigmas[i], corr_ploidy[i], cn_anchor = a)
  }, mc.cores = n_cpu)
  cn_matrix <- do.call(cbind, cn_matrix)
  # no call under any anchor on the short arms of the acrocentric chromosomes (annotate_arms, 1.17.0) and on the bins
  # that QDNAseq filtered (1.21.1; before, copy 0)
  cn_matrix <- na_uncalled_bins(sbird_sce, cn_matrix)

  SummarizedExperiment::assay(sbird_sce, 'copy', withDimnames = F) <- cn_matrix
  sbird_sce$bin_noise <- sigmas
  sbird_sce$copy_anchor <- ifelse(use_excess, 'excess', ifelse(use_anchor, 'hmm', ifelse(search, 'peak', 'none')))
  return(sbird_sce)
}

#' create_sce
#'
#' @param res a list of results from cell processing
#'
#' @return the initial songbird object
#' @noRd
create_sce <- function(res){
  assay_cols <- c('uncorrected.reads', 'reads', 'ubh_tx')
  counts <- reads_to_matrix(res, assay_cols[1])
  reads <- reads_to_matrix(res, assay_cols[2])
  segmented <- reads_to_matrix(res, assay_cols[3])

  sbird_sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = t(counts), reads = t(reads), segmented = t(segmented)))
  # 1.17.0: the bins that QDNAseq filtered (left out of the segmentation; their reads are stored as 0), so that
  # segment_by_arm() can segment again: rowData when every cell has the same flags, else an assay.
  # 1.21.1: a cell with fewer than 100 fragments (or an empty fragment file) has no corrected reads and no flags; before,
  # one such cell left the whole object without flags. Now the flags of the other cells are stored, and such a cell
  # gets no flag (it has no reads, hence no call)
  has_flags <- vapply(res, function(x) 'reads_filtered' %in% names(x) && any(!is.na(x$reads_filtered)), logical(1))
  if(any(has_flags)){
    res_fl <- lapply(seq_along(res), function(i){
      x <- res[[i]]
      if(!has_flags[i]) x$reads_filtered <- NA
      x
    })
    flt <- t(reads_to_matrix(res_fl, 'reads_filtered')) %in% TRUE
    dim(flt) <- dim(t(reads))
    if(all(flt[, has_flags] == flt[, which(has_flags)[1]])){
      flt[, !has_flags] <- flt[, which(has_flags)[1]]
      SummarizedExperiment::rowData(sbird_sce)$reads_filtered <- flt[, 1]
    }else{
      SummarizedExperiment::assay(sbird_sce, 'reads_filtered', withDimnames = FALSE) <- flt
    }
  }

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

  # Artefactual duplicates counted before filter.bed (1.11.0); NA for cells without the counts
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


# Which estimate makes the copy calls of an object (1.15.0): "excess", "overlap" or "window", as recorded by
# ploidy_correction in metadata ploidy_method. Objects without the record (1.14.0 and earlier, overlap_hmm called
# directly, or built by hand) are read from ploidy_source: "excess" or "no_estimate" -> "excess"; "window" ->
# "window"; a value of the overlap HMM, or the assay hmm_cn -> "overlap"; else NA.
ploidy_method <- function(sbird_sce){
  m <- S4Vectors::metadata(sbird_sce)$ploidy_method
  if(is.character(m) && length(m) == 1 && m %in% c('excess', 'overlap', 'window')) return(m)
  src <- as.character(SummarizedExperiment::colData(sbird_sce)$ploidy_source)
  if(any(src %in% c('excess', 'no_estimate'))) return('excess')
  if(any(src %in% 'window')) return('window')
  if(any(src %in% c('hmm', 'pooled_ratio', 'above_range')) ||
     'hmm_cn' %in% SummarizedExperiment::assayNames(sbird_sce)) return('overlap')
  NA_character_
}

# The source of the overlap HMM per cell ("hmm", "pooled_ratio", "too_shallow", "above_range"; NA when the HMM did
# not run): colData hmm_source (written by overlap_hmm from 1.15.0), else ploidy_source when the overlap HMM is
# the estimate that makes the calls (objects of 1.14.0 and earlier, or built by hand).
hmm_src <- function(sbird_sce){
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!is.null(cd$hmm_source)) return(as.character(cd$hmm_source))
  if(!is.null(cd$ploidy_source) && !(ploidy_method(sbird_sce) %in% c('excess', 'window'))){
    return(as.character(cd$ploidy_source))
  }
  rep(NA_character_, ncol(sbird_sce))
}

# The ploidy that made the copy calls of each cell (1.15.0): colData corr.ploidy for the cells whose
# ploidy_source is "excess" (cell_block_model or cell_excess_A), "hmm" (overlap HMM) or "window", NA for the other
# cells. Objects without corr.ploidy (built by hand, or from an old version) use hmm_ploidy, else scale_ploidy;
# objects without ploidy_source count every finite value. Readers of "the ploidy of the cell" (labels, QC, plots)
# use this, so that they follow the estimate that ploidy_correction ran.
call_ploidy <- function(sbird_sce){
  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)
  p <- cd$corr.ploidy
  if(is.null(p)) p <- cd$hmm_ploidy
  if(is.null(p)) p <- cd$scale_ploidy
  if(is.null(p)) p <- rep(NA_real_, n)
  p <- as.numeric(p)
  src <- cd$ploidy_source
  called <- if(is.null(src)) is.finite(p) else (as.character(src) %in% c("excess", "hmm", "window")) & is.finite(p)
  src <- if(is.null(src)) rep(NA_character_, n) else as.character(src)
  list(ploidy = ifelse(called, p, NA_real_), called = called, source = src)
}
