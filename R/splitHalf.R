# Split-half validation (1.14.0).
#
# An estimate that is right gives the same answer from two halves of the data of a cell. The bins of each cell
# go alternately into two halves; each half is fitted on its own. The difference between the halves is an error
# of the estimate that needs no ground truth.

# Half (1 or 2) of each row: the usable autosomal bins (hmm_rows) of each chromosome alternate in blocks of
# `block` bins. Rows outside the set get NA.
split_half_rows <- function(sbird_sce, block = 1L){
  idx <- hmm_rows(sbird_sce)
  chr <- as.character(SummarizedExperiment::rowData(sbird_sce)$chr)[idx]
  pos <- stats::ave(seq_along(idx), chr, FUN = seq_along)          # 1, 2, 3, ... inside each chromosome
  half <- rep(NA_integer_, nrow(sbird_sce))
  half[idx] <- as.integer(((pos - 1) %/% block) %% 2) + 1L
  half
}

#' split_half
#'
#' \strong{Deprecated} in Songbird 1.21.0. It still works and gives the same result; see
#' \link{Songbird-deprecated}.
#' Split-half validation of two older ploidy estimates of a cell. The default estimate since 1.18.0, the block
#' model (\code{cell_block_model}, \code{ploidy_correction(method = "block")}), is not split here. The usable
#' autosomal bins of each chromosome go alternately into two halves. Each half is fitted on its own, as if it
#' were the whole cell:
#' \itemize{
#'   \item \code{"excess_A"}: \code{cell_excess_A} (depth segments, excess A / k); the ploidy
#'     \code{scale_ploidy} and the excess \code{A_cell} of each half;
#'   \item \code{"hmm_F"}: \code{overlap_hmm(F = "cell")}, as \code{ploidy_correction(method = "overlap",
#'     F = "cell")} runs it (overlap HMM with a constant offset F per cell); the ploidy \code{hmm_ploidy} and the
#'     offset \code{F_cell} of each half.
#' }
#' \strong{What the difference between the halves is.} It holds the part of the error of an estimate that is
#' independent from bin to bin: the count noise of the overlaps. It is a lower limit of the error, and it needs
#' no ground truth. For count noise the SD of a \code{*_diff} column is about twice the standard error of the
#' estimate from all bins. Both ploidy estimates are decisions between whole-number scales, so the ploidy of
#' the two halves is equal unless the cell is near the edge of a decision; a flag (\code{qc_split_scale},
#' \code{qc_split_hmm}) means that count noise alone moves the estimate of this cell by a step between the
#' halves.
#'
#' \strong{What it is not.} A cell without a flag is not shown to be right: an error that the two halves share
#' is not seen. The halves share
#' \itemize{
#'   \item the calibration factor g and the expected overlap counts;
#'   \item the depth segmentation and its levels (assay \code{segmented}, made once from all bins);
#'   \item with \code{block = 1}, every effect that changes slowly along the genome;
#'   \item for \code{"hmm_F"}: the window of F;
#'   \item for \code{"excess_A"}: the candidate scales and the depth term (they come from the depth levels), and
#'     the prior of A, which each half makes again from the same cells of the group.
#' }
#' For this reason \strong{the flag rates of the two estimates must not be compared as "which one is more
#' stable"}: a cell with one copy state gets its scale of \code{cell_excess_A} from the prior of the group, in
#' both halves alike (its \code{split_scale_diff} is 0, right or wrong), and a group can change its scale as a
#' whole between the halves. The halves of \code{"hmm_F"} have no such tie, and the noise of the HMM ploidy
#' increases with the ploidy. Compare the two estimates only in cells with two or more copy states
#' (\code{A_states}) and within strata of ploidy and depth.
#'
#' \strong{Depth of a half.} A half has about half the fragments of the cell (\code{split_fragments_1},
#' \code{split_fragments_2}). The fragment limits of the fits are halved (\code{min_fragments} of
#' \code{cell_excess_A}; \code{min_fragments} and \code{min_fragments_pooled} of \code{overlap_hmm}), and so
#' are \code{min_segment_bins} and \code{min_modal_bins}. A cell with fewer than twice the limit of a fit is
#' fitted in each half below the depth for which the fit was made: use its half difference with care. The
#' limit of 100 usable bins of \code{cell_excess_A} is not halved.
#'
#' \strong{Blocks.} With \code{block = 1} the two halves hold bins of every segment. With larger blocks a
#' segment can lie mostly in one half; the two halves then have different true mean copy numbers, and the
#' difference of the ploidies is not only an error. Each chromosome starts with half 1.
#'
#' The estimates, assays and QC columns of the object itself are not changed. Columns of an earlier
#' \code{split_half} run are removed first.
#'
#' @param sbird_sce songbird object from \code{process.batch} (assays \code{overlap_N}, \code{overlap_C}, the
#'   expectation and \code{segmented}; rowData \code{overlap_bin_set})
#' @param g calibration factor: a number, one per cell, a colData column name, or NULL for colData
#'   \code{overlap_g}
#' @param estimates which estimates to split: \code{"excess_A"}, \code{"hmm_F"} or both
#' @param cells_per_well for \code{"hmm_F"}: number of cells in the well (a number, one per cell or a colData
#'   column), as in \code{overlap_hmm}
#' @param block number of bins next to each other that go into the same half (1: single bins alternate)
#' @param max_diff the halves of a cell disagree when their ploidies differ by more than this number of copies
#' @param n_cpu number of cores
#' @param excess_args,hmm_args named lists of more arguments for \code{cell_excess_A} and \code{overlap_hmm}
#'   (they replace the halved defaults when they name the same argument). They must not name
#'   \code{sbird_sce} or \code{g}, and \code{hmm_args} must not name \code{F} or \code{cells_per_well}.
#'
#' @return the songbird object with colData \code{split_fragments_1}, \code{split_fragments_2} (fragments in the
#'   bins of each half) and, for \code{"excess_A"}: \code{split_scale_1}, \code{split_scale_2},
#'   \code{split_scale_diff} (half 1 minus half 2, in copies), \code{split_A_1}, \code{split_A_2},
#'   \code{split_A_diff}, \code{split_A_status_1}, \code{split_A_status_2} (\code{A_status} of each half),
#'   \code{qc_split_scale}; for \code{"hmm_F"}: \code{split_hmm_1}, \code{split_hmm_2}, \code{split_hmm_diff},
#'   \code{split_F_1}, \code{split_F_2}, \code{split_F_diff}, \code{split_F_status_1}, \code{split_F_status_2}
#'   (\code{F_status} of each half), \code{split_hmm_source_1}, \code{split_hmm_source_2}
#'   (the source of the HMM run of each half, \code{hmm_source}), \code{qc_split_hmm}. The ploidy and F of a
#'   half of \code{"hmm_F"} are NA when that source is not "hmm". A flag is TRUE when the absolute difference of
#'   the ploidies is above \code{max_diff}, and NA when a half has no estimate.
#'   \code{metadata(sbird_sce)$split_half} holds the arguments, the number of bins of each half and, for \code{"hmm_F"}, the number of cells of each half
#'   whose F did not converge.
#' @export
split_half <- function(sbird_sce, g = NULL, estimates = c('excess_A', 'hmm_F'), cells_per_well = 1, block = 1L,
                       max_diff = 0.5, n_cpu = 1L, excess_args = list(), hmm_args = list()){
  songbird_deprecated('split_half')
  .split_half(sbird_sce = sbird_sce, g = g, estimates = estimates, cells_per_well = cells_per_well, block = block,
              max_diff = max_diff, n_cpu = n_cpu, excess_args = excess_args, hmm_args = hmm_args)
}

# Internal copy of split_half() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.split_half <- function(sbird_sce, g = NULL, estimates = c('excess_A', 'hmm_F'), cells_per_well = 1, block = 1L,
                        max_diff = 0.5, n_cpu = 1L, excess_args = list(), hmm_args = list()){
  estimates <- match.arg(estimates, several.ok = TRUE)
  if(!is.numeric(block) || length(block) != 1 || !is.finite(block) || block < 1 || block != round(block)){
    stop('split_half: block must be one whole number >= 1')
  }
  named <- function(l) length(l) == 0 || (!is.null(names(l)) && all(nzchar(names(l))) && !any(vapply(l, is.null, logical(1))))
  if(is.list(excess_args) && is.list(hmm_args)){
    if(!named(excess_args) || !named(hmm_args)) stop('split_half: every entry of excess_args and hmm_args needs a name and a value')
    bad <- c(intersect(names(excess_args), c('sbird_sce', 'g')), intersect(names(hmm_args), c('sbird_sce', 'g', 'F', 'cells_per_well')))
    if(length(bad)) stop('split_half: excess_args / hmm_args must not name ', paste(unique(bad), collapse = ', '),
                         ' (they are arguments of split_half itself)')
  }
  if(!is.numeric(max_diff) || length(max_diff) != 1 || !is.finite(max_diff) || max_diff <= 0){
    stop('split_half: max_diff must be one number > 0')
  }
  if(!is.list(excess_args) || !is.list(hmm_args)) stop('split_half: excess_args and hmm_args must be lists')
  if(!('overlap_bin_set' %in% names(SummarizedExperiment::rowData(sbird_sce)))){
    stop('split_half needs rowData overlap_bin_set (process.batch)')
  }
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(is.null(g)){
    if(!('overlap_g' %in% names(cd))) stop('split_half: give g, or colData overlap_g')
    g <- cd$overlap_g
  }
  g <- per_cell(sbird_sce, g, 'g')
  if('hmm_F' %in% estimates && any(!is.finite(g) | g <= 0)){
    stop('split_half: g is not a number > 0 for ', sum(!is.finite(g) | g <= 0), ' cell(s); "hmm_F" needs g for every cell')
  }
  n <- ncol(sbird_sce)
  # columns of an earlier run leave the object: a second run with other settings must not stand beside them
  stale <- grep('^(split_(scale|A|hmm|F|fragments)_|qc_split_(scale|hmm)$)', names(cd), value = TRUE)
  for(v in stale) SummarizedExperiment::colData(sbird_sce)[[v]] <- NULL
  half <- split_half_rows(sbird_sce, as.integer(block))
  n_half <- c(sum(half %in% 1L), sum(half %in% 2L))
  if(min(n_half) < 100){
    stop('split_half: fewer than 100 usable autosomal bins in a half (', n_half[1], ' and ', n_half[2],
         '; with a large block a half can be empty)')
  }
  set <- SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set %in% TRUE
  Nall <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N'))
  for(h in 1:2){
    SummarizedExperiment::colData(sbird_sce)[[paste0('split_fragments_', h)]] <-
      unname(colSums(Nall[which(half == h), , drop = FALSE], na.rm = TRUE))
  }
  rm(Nall)
  not_converged <- c(NA_integer_, NA_integer_)

  one_half <- function(h){
    S <- sbird_sce
    # the bins of the other half leave the set; chrX and chrY bins stay (no fit uses them)
    SummarizedExperiment::rowData(S)$overlap_bin_set <- set & (is.na(half) | half == h)
    out <- list()
    if('excess_A' %in% estimates){
      f <- formals(cell_excess_A)
      a <- utils::modifyList(list(min_fragments = eval(f$min_fragments) / 2,
                                  min_segment_bins = ceiling(eval(f$min_segment_bins) / 2), n_cpu = n_cpu), excess_args)
      E <- do.call(cell_excess_A, c(list(S, g = g), a))
      out$scale <- as.numeric(E$scale_ploidy); out$A <- as.numeric(E$A_cell); out$A_status <- as.character(E$A_status)
    }
    if('hmm_F' %in% estimates){
      f <- formals(.overlap_hmm)
      a <- utils::modifyList(list(min_fragments = eval(f$min_fragments) / 2,
                                  min_fragments_pooled = eval(f$min_fragments_pooled) / 2,
                                  min_modal_bins = ceiling(eval(f$min_modal_bins) / 2), n_cpu = n_cpu), hmm_args)
      H <- suppressMessages(do.call(.overlap_hmm, c(list(S, g = g, F = 'cell', cells_per_well = cells_per_well), a)))
      hc <- SummarizedExperiment::colData(H)
      p <- as.numeric(hc$hmm_ploidy)
      Fh <- if('F_cell' %in% names(hc)) as.numeric(hc$F_cell) else rep(NA_real_, n)
      # the source of the HMM run of the half (1.18.0: hmm_source; ploidy_source is that of the estimate that makes
      # the calls, so after the default ploidy_correction every half read "excess" and gave NA)
      src <- hmm_src(H)
      # hmm_ploidy and F are the estimates of the half only where the HMM was taken
      p[!(src %in% 'hmm')] <- NA_real_; Fh[!(src %in% 'hmm')] <- NA_real_
      out$hmm <- p; out$F <- Fh; out$source <- src
      out$F_status <- if('F_status' %in% names(hc)) as.character(hc$F_status) else rep(NA_character_, n)
      if('F_converged' %in% names(hc)) not_converged[h] <<- sum(hc$F_converged %in% FALSE)
    }
    out
  }
  h1 <- one_half(1L); h2 <- one_half(2L)
  chr_col <- function(name, a, b){
    SummarizedExperiment::colData(sbird_sce)[[paste0(name, '_1')]] <<- a
    SummarizedExperiment::colData(sbird_sce)[[paste0(name, '_2')]] <<- b
  }
  put <- function(name, a, b, flag = NULL){
    SummarizedExperiment::colData(sbird_sce)[[paste0('split_', name, '_1')]] <<- a
    SummarizedExperiment::colData(sbird_sce)[[paste0('split_', name, '_2')]] <<- b
    SummarizedExperiment::colData(sbird_sce)[[paste0('split_', name, '_diff')]] <<- a - b
    if(!is.null(flag)){
      d <- a - b
      SummarizedExperiment::colData(sbird_sce)[[flag]] <<- ifelse(is.finite(d), abs(d) > max_diff, NA)
    }
  }
  if('excess_A' %in% estimates){
    put('scale', h1$scale, h2$scale, 'qc_split_scale'); put('A', h1$A, h2$A)
    chr_col('split_A_status', h1$A_status, h2$A_status)
  }
  if('hmm_F' %in% estimates){
    put('hmm', h1$hmm, h2$hmm, 'qc_split_hmm'); put('F', h1$F, h2$F)
    chr_col('split_F_status', h1$F_status, h2$F_status); chr_col('split_hmm_source', h1$source, h2$source)
  }
  md <- S4Vectors::metadata(sbird_sce)
  md$split_half <- list(estimates = estimates, block = as.integer(block), max_diff = max_diff, bins = n_half,
                        F_not_converged = not_converged, excess_args = excess_args, hmm_args = hmm_args)
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
