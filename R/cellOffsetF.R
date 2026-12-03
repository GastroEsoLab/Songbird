# Per-cell well offset F from the HMM's modal state (1.9.0).
#
# In the overlap model, a bin with k own copies in a well of N cells that carries F foreign copies per cell
# (contamination, index hopping) reads C/E = g (k + N F - 1)/(k + N F). Pooled over the bins of the cell's modal
# HMM state, K_m = 1/(1 - r_m/g) = k* + o, with k* the well's own copies in those bins and o = N F the well offset.
# o is read in a one-copy window [F_window[1], F_window[2]) (default [-0.1, 0.9)), so k* = floor(K_m - F_window[1]).
# overlap_hmm(F = "cell") alternates HMM passes and this estimate (see overlapHMM.R).

# Estimate per cell from matrices over the HMM rows (bins x cells): overlap counts C, expectations E, Viterbi
# states H, bin mask keep (bin_mask). g, Nw, max_id: one value per cell (or one value). Shared by cell_offset_F
# and overlap_hmm(F = "cell").
# Returns list(tab = data.frame with the colData columns of cell_offset_F, modal = list of the modal-bin row
# positions per cell, for the convergence check of overlap_hmm).
offset_F_core <- function(C, E, H, keep, g, Nw, max_id, F_window, F_max, min_modal_bins){
  n <- ncol(H)
  g <- rep_len(as.numeric(g), n)
  Nw <- rep_len(as.numeric(Nw), n)
  max_id <- rep_len(as.numeric(max_id), n)
  res <- lapply(seq_len(n), function(j){
    out <- list(F_cell = NA_real_, F_cell_se = NA_real_, F_status = 'no_estimate', F_modal_state = NA_integer_,
                F_modal_hmm_state = NA_integer_, F_modal_bins = 0L, F_modal_share = NA_real_, F_modal_K = NA_real_,
                F_modal_C = NA_real_, modal = integer(0))
    h <- H[, j]; cj <- C[, j]; ej <- E[, j]
    # 1. identified HMM bins with a usable expectation, near-empty bins left out (as in overlap_hmm)
    use <- keep[, j] & is.finite(ej) & ej > 0 & is.finite(cj) & is.finite(h) & h <= max_id[j]
    use[is.na(use)] <- FALSE
    if(!any(use)) return(out)
    # 2. modal HMM state: most bins; ties go to the lower state
    u <- sort(unique(h[use]))
    m <- u[which.max(tabulate(match(h[use], u), length(u)))]
    mb <- which(use & h == m)
    out$F_modal_hmm_state <- as.integer(m)
    out$F_modal_bins <- length(mb)
    out$F_modal_share <- length(mb) / sum(use)
    out$modal <- mb
    if(length(mb) < min_modal_bins) return(out)
    # 3. overlap copies of the modal bins
    Cm <- sum(cj[mb]); Em <- sum(ej[mb])
    out$F_modal_C <- Cm
    if(!is.finite(g[j]) || g[j] <= 0) return(out)
    x <- Cm / Em / g[j]
    if(!is.finite(x) || x <= 0) return(out)
    if(x >= 1){
      out$F_modal_K <- Inf                          # more than the overlap model can read
      return(out)
    }
    K <- 1 / (1 - x)
    out$F_modal_K <- K
    # 4. well offset o in the one-copy window, above the well's own copies k*
    ks <- floor(K - F_window[1])
    if(ks < 1) return(out)
    out$F_modal_state <- as.integer(ks)
    if(!is.finite(Nw[j]) || Nw[j] <= 0) return(out)
    o <- K - ks
    out$F_cell <- o / Nw[j]
    # 6. Poisson SE: dK/dlog r = K (K - 1), sd(log r) = 1/sqrt(C); the error of g is not included
    out$F_cell_se <- K * (K - 1) / sqrt(Cm) / Nw[j]
    # 5. reliability
    out$F_status <- if(out$F_cell <= F_max) 'ok' else 'unreliable'
    out
  })
  get <- function(nm, type) vapply(res, function(x) x[[nm]], type)
  tab <- data.frame(F_cell = get('F_cell', numeric(1)), F_cell_se = get('F_cell_se', numeric(1)),
                    F_status = get('F_status', character(1)), stringsAsFactors = FALSE)
  tab$F_reliable <- is.finite(tab$F_cell) & tab$F_cell <= F_max
  tab$F_modal_state <- get('F_modal_state', integer(1))
  tab$F_modal_hmm_state <- get('F_modal_hmm_state', integer(1))
  tab$F_modal_bins <- get('F_modal_bins', integer(1))
  tab$F_modal_share <- get('F_modal_share', numeric(1))
  tab$F_modal_K <- get('F_modal_K', numeric(1))
  tab$F_modal_C <- get('F_modal_C', numeric(1))
  # the N of F_cell = o / N, stored per cell so that later steps use the same units (1.9.0)
  tab$F_cells_per_well <- Nw
  list(tab = tab, modal = lapply(res, function(x) x$modal))
}

# the per-cell F columns written by cell_offset_F and overlap_hmm(F = "cell"); overlap_hmm removes them when it
# writes a new hmm_cn without F = "cell" (1.9.0)
OFFSET_F_COLUMNS <- c('F_cell', 'F_cell_se', 'F_status', 'F_reliable', 'F_modal_state', 'F_modal_hmm_state',
                      'F_modal_bins', 'F_modal_share', 'F_modal_K', 'F_modal_C', 'F_cells_per_well',
                      'F_passes_used', 'F_converged')

# what F_cell_se covers (metadata()$cell_offset_F$se of both writers)
OFFSET_F_SE_NOTE <- paste('K_m (K_m - 1) / sqrt(C_m) / N: Poisson only, a lower bound: it assumes the modal bins',
                          'are known and leaves out label errors near copy-number changes, over-dispersion and',
                          'the error of g')

# F_window must be one copy wide: k* = floor(K - F_window[1]) puts the offset in [F_window[1], F_window[1] + 1)
check_F_window <- function(F_window, caller){
  if(!is.numeric(F_window) || length(F_window) != 2 || any(!is.finite(F_window)) ||
     abs(F_window[2] - F_window[1] - 1) > 1e-9){
    stop(caller, ': F_window must be two finite numbers one copy apart, e.g. c(-0.1, 0.9)')
  }
  invisible(TRUE)
}

# writes the per-cell columns and the settings (metadata()$cell_offset_F)
store_offset_F <- function(sbird_sce, tab, settings){
  for(nm in names(tab)){
    sbird_sce[[nm]] <- tab[[nm]]
  }
  md <- S4Vectors::metadata(sbird_sce)
  md$cell_offset_F <- settings
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}

# the g = 1 warning of the per-cell F (overlap_hmm(F = "cell") and cell_offset_F)
warn_uncalibrated_F <- function(caller){
  warning(caller, ': g = 1 (uncalibrated): the per-cell F needs the cross-cell g of fit_overlap_g_pairs. With ',
          'g = 1, K at 4 copies reads about 0.4 copies low, so F wraps to the copy below', call. = FALSE)
}

#' cell_offset_F
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Estimates each cell's offset F (foreign copies per cell: contamination, index hopping) from the overlap counts
#' of the bins in its modal HMM state (1.9.0). It works the same way in aneuploid cells: only the bins of the
#' modal state are used. It belongs to the older overlap HMM estimate (\code{overlap_hmm},
#' \code{ploidy_correction(method = "overlap")}); the default block model does not use F.
#'
#' In the overlap model a bin with k own copies in a well of N cells reads C/E = g (k + N F - 1)/(k + N F). Per
#' cell:
#' \enumerate{
#'   \item \strong{Bins}: the autosomal HMM bins (\code{overlap_bin_set}) without the near-empty bins of
#'     \code{overlap_hmm} (fewer than \code{min_bin_fraction} x the cell's median fragments per bin), with a finite
#'     E > 0, a finite \code{hmm_cn} and an identified state (\code{hmm_cn <= max_identified_state}).
#'   \item \strong{Modal HMM state} m: the state with the most such bins (ties go to the lower state). The modal
#'     bins are the bins in state m; with fewer than \code{min_modal_bins} of them the status is
#'     \code{"no_estimate"}.
#'   \item \strong{Modal overlap copies}: C_m and E_m are the sums of C and E over the modal bins, r_m = C_m / E_m
#'     and K_m = 1 / (1 - r_m/g); \code{"no_estimate"} unless 0 < r_m/g < 1.
#'   \item \strong{Well offset} o in the one-copy window: k* = floor(K_m - F_window[1]) (the well's own copies in
#'     the modal bins) and o = K_m - k*, so o lies in [F_window[1], F_window[2]); k* < 1 gives
#'     \code{"no_estimate"}. The per-cell offset is \code{F_cell} = o / N. The window applies to the well offset
#'     N F (the first solution from the bottom), so N F is identified only when it is below F_window[2].
#'   \item \strong{Reliability}: \code{F_reliable} = finite \code{F_cell} <= \code{F_max};
#'     \code{F_status} is "ok", "unreliable" (\code{F_cell > F_max}; \code{ploidy_call(F = "cell")} gates such
#'     a cell and \code{qc_overall} fails it when the overlap HMM makes the calls; its estimate is kept) or
#'     "no_estimate".
#'   \item \strong{Standard error} (Poisson only; a lower bound, see Limits):
#'     \code{F_cell_se} = K_m (K_m - 1) / sqrt(C_m) / N.
#' }
#'
#' \strong{Limits.}
#' \itemize{
#'   \item \emph{The one-copy window} cannot tell an offset o from o - 1 at one copy more: with the default
#'     window, a well offset of 0.95 is reported as -0.05 at k + 1 (\code{F_modal_state} one copy too high), and
#'     one of -0.15 as 0.85 at k - 1 (and then unreliable).
#'   \item \emph{g.} A relative error e in g moves K_m, and so the well offset, by about K_m (K_m - 1) e: 0.02
#'     copies at 2 copies and 0.12 at 4 copies for a 1\% error. g must therefore be calibrated (the cross-cell g of
#'     \code{fit_overlap_g_pairs}); with g = 1 instead of about 0.97, K at 4 copies reads about 0.4 copies low and
#'     F wraps to the copy below, and a warning is given. A g about 1\% too high already wraps a G2 or tetraploid
#'     cell (true F near 0) to k - 1, where it is "unreliable".
#'   \item \emph{Copy calls after a downward wrap.} With \code{overlap_hmm(F = "cell")}, a wrapped cell (a true F
#'     below \code{F_window[1]}, or g too high) is rerun at its wrapped offset, so its \code{hmm_cn},
#'     \code{hmm_ploidy}, \code{corr.ploidy}, \code{pooled_ploidy} and \code{copyCall} copy numbers are one copy
#'     low. An "unreliable" cell is failed by \code{qc_overall} and gated by \code{ploidy_call}, but its copy assay
#'     is still written; a wrapped cell whose offset lies in [F_window[2] - 0.5, F_max] is "ok" and cannot be
#'     detected from the overlaps.
#'   \item \emph{Wells of N >= 2 cells.} F_cell = o / N is below F_window[2] / N <= 0.45, so \code{F_max} never
#'     fires in such wells: a per-cell F at or above F_window[2] / N is reported as a smaller F at one copy more
#'     (\code{F_modal_state} too high), with status "ok".
#'   \item \emph{Shallow cells.} Below about 2 x 10^5 fragments in the HMM bins (pooled-ratio cells), noisy HMM
#'     labels bias \code{F_cell} and spread it beyond \code{F_cell_se}: cells are flagged unreliable from noise,
#'     and \code{pooled_ploidy} = K - N F_cell is noisier than K.
#'   \item \emph{F_cell_se is a lower bound.} It is the Poisson SE for known modal bins. It leaves out label errors
#'     near copy-number changes (about -1 SE of bias in genomes cut into many short segments), over-dispersion
#'     (the per-cell spread seen on real cells, about 0.3 copies at k = 2, is far above the Poisson SE of about
#'     0.01) and the error of g.
#' }
#' K_m does not depend on which state the HMM gave the modal bins, only on which bins share it;
#' \code{overlap_hmm(F = "cell")} reruns the HMM at the estimated offset so that bins of different copy numbers are
#' not pooled.
#'
#' @param sbird_sce songbird object with the assays \code{hmm_cn} (\code{overlap_hmm} or
#'   \code{ploidy_correction(method = "overlap")}), \code{overlap_N}, \code{overlap_C} and
#'   \code{overlap_E_panel} / \code{overlap_E_mask}
#' @param g calibration factor: a number, one value per cell, a colData column name, the list from
#'   \code{fit_overlap_g_pairs} (its \code{g}), or NULL to use colData \code{overlap_g}. Without either, every
#'   cell is "no_estimate" (with a message). A non-finite or non-positive g gives "no_estimate" for that cell.
#' @param cells_per_well cells per well N: a number, one value per cell, or a colData column name. A non-finite
#'   or non-positive N gives "no_estimate".
#' @param expectation 'panel' or 'mask' expected counts
#' @param max_identified_state highest HMM state the overlaps identify (default 9). When this argument is not
#'   given and colData \code{hmm_max_identified_state} (from \code{overlap_hmm}) is present, that column is used
#'   per cell (9 where it is NA).
#' @param F_window the window of the well offset, two numbers one copy apart (default \code{c(-0.1, 0.9)})
#' @param F_max cells with \code{F_cell} above this are "unreliable". In wells of N >= 2 cells it never fires,
#'   since F_cell = o / N stays below F_window[2] / N (see Limits)
#' @param min_modal_bins minimum number of bins in the modal state
#' @param min_bin_fraction near-empty bin threshold (as in \code{overlap_hmm}; use the same value)
#'
#' @return the songbird object with colData:
#'   \itemize{
#'     \item \code{F_cell} (per-cell offset in copies, o / N), \code{F_cell_se} (Poisson SE for known modal bins,
#'       a lower bound: see Limits), \code{F_status} ("ok", "unreliable" or "no_estimate") and \code{F_reliable}
#'       (logical; FALSE unless "ok");
#'     \item \code{F_modal_state} (k*, the well's own copies in the modal bins) and \code{F_modal_hmm_state} (m,
#'       the HMM's modal state);
#'     \item \code{F_modal_bins} (number of modal bins), \code{F_modal_share} (modal bins / usable identified
#'       bins), \code{F_modal_K} (K_m; Inf when r_m/g >= 1) and \code{F_modal_C} (C_m);
#'     \item \code{F_cells_per_well}: the N used for F_cell = o / N. \code{cell_overlap_summary(F = "F_cell")},
#'       \code{ploidy_call(F = "cell")} and \code{plot_F_hopping} take it as their default N.
#'   }
#'   \code{S4Vectors::metadata(sbird_sce)$cell_offset_F} records the settings (\code{run_by}, \code{g},
#'   \code{g_source}, \code{cells_per_well}, \code{expectation}, \code{max_identified_state}, \code{F_window},
#'   \code{F_max}, \code{min_modal_bins}, \code{min_bin_fraction}, \code{se}).
#' @export
cell_offset_F <- function(sbird_sce, g = NULL, cells_per_well = 1, expectation = c('panel', 'mask'),
                          max_identified_state = 9, F_window = c(-0.1, 0.9), F_max = 0.6, min_modal_bins = 50,
                          min_bin_fraction = 0.1){
  songbird_deprecated('cell_offset_F', 'ploidy_correction() (default method "block")')
  # max_identified_state is passed on only when it was given: .cell_offset_F tests missing(max_identified_state)
  # (colData hmm_max_identified_state is used when it is missing), and a forwarded argument with a default is
  # never missing
  if(missing(max_identified_state)){
    .cell_offset_F(sbird_sce = sbird_sce, g = g, cells_per_well = cells_per_well, expectation = expectation,
                   F_window = F_window, F_max = F_max, min_modal_bins = min_modal_bins,
                   min_bin_fraction = min_bin_fraction)
  }else{
    .cell_offset_F(sbird_sce = sbird_sce, g = g, cells_per_well = cells_per_well, expectation = expectation,
                   max_identified_state = max_identified_state, F_window = F_window, F_max = F_max,
                   min_modal_bins = min_modal_bins, min_bin_fraction = min_bin_fraction)
  }
}

# Internal copy of cell_offset_F() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.cell_offset_F <- function(sbird_sce, g = NULL, cells_per_well = 1, expectation = c('panel', 'mask'),
                          max_identified_state = 9, F_window = c(-0.1, 0.9), F_max = 0.6, min_modal_bins = 50,
                          min_bin_fraction = 0.1){
  expectation <- match.arg(expectation)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('hmm_cn', 'overlap_N', 'overlap_C', paste0('overlap_E_', expectation))
  if(!all(needed %in% an)){
    stop('cell_offset_F needs the assays ', paste(needed, collapse = ', '),
         ' (overlap_hmm or ploidy_correction(method = "overlap") on an object with the overlap assays)')
  }
  check_F_window(F_window, 'cell_offset_F')
  if(!is.numeric(F_max) || length(F_max) != 1 || is.na(F_max)) stop('cell_offset_F: F_max must be one number')
  if(!is.numeric(min_modal_bins) || length(min_modal_bins) != 1 || is.na(min_modal_bins)){
    stop('cell_offset_F: min_modal_bins must be one number')
  }
  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)

  # g: argument, fit list, or colData overlap_g
  g_source <- 'argument'
  if(is.list(g)){
    if(is.null(g[['g']])) stop('cell_offset_F: g must be a number, one value per cell, a colData column name, ',
                               'a fit_overlap_g_pairs() result or NULL')
    g <- as.numeric(g[['g']])[1]
    g_source <- 'fit list ($g)'
  }
  if(is.null(g)){
    if('overlap_g' %in% names(cd)){
      g <- cd$overlap_g
      g_source <- 'colData overlap_g'
    }else{
      message('cell_offset_F: no g given and no colData overlap_g; every cell is no_estimate')
      g <- NA_real_
      g_source <- 'none'
    }
  }else if(is.character(g)){
    if(!(length(g) == 1 && g %in% names(cd))){
      stop('cell_offset_F: g must be a number, one value per cell, a colData column name, ',
           'a fit_overlap_g_pairs() result or NULL')
    }
    g_source <- paste('colData', g)
  }
  if(is.character(cells_per_well) && !(length(cells_per_well) == 1 && cells_per_well %in% names(cd))){
    stop('cell_offset_F: cells_per_well must be a number, one value per cell or a colData column name')
  }
  g <- per_cell(sbird_sce, g, 'g')
  if(any(g %in% 1)) warn_uncalibrated_F('cell_offset_F')
  Nw <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')

  # ceiling: the argument, or colData hmm_max_identified_state when the argument is not given
  if(missing(max_identified_state) && 'hmm_max_identified_state' %in% names(cd)){
    max_id <- as.numeric(cd$hmm_max_identified_state)
    max_id[is.na(max_id)] <- max_identified_state
    max_id_source <- 'colData hmm_max_identified_state'
  }else{
    if(!is.numeric(max_identified_state) || length(max_identified_state) != 1 || is.na(max_identified_state)){
      stop('cell_offset_F: max_identified_state must be one number')
    }
    max_id <- rep(max_identified_state, n)
    max_id_source <- max_identified_state
  }

  idx <- hmm_rows(sbird_sce)
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N')
  est <- offset_F_core(asy('overlap_C'), asy(paste0('overlap_E_', expectation)), asy('hmm_cn'),
                       bin_mask(N, min_bin_fraction), g, Nw, max_id, F_window, F_max, min_modal_bins)
  settings <- list(run_by = 'cell_offset_F', g = if(length(unique(g)) == 1) unique(g) else g, g_source = g_source,
                   cells_per_well = cells_per_well, expectation = expectation, max_identified_state = max_id_source, F_window = F_window,
                   F_max = F_max, min_modal_bins = min_modal_bins, min_bin_fraction = min_bin_fraction,
                   se = OFFSET_F_SE_NOTE)
  store_offset_F(sbird_sce, est$tab, settings)
}
