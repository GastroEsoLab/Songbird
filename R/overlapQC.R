# Calibration, cell-cycle labels and per-cell QC for the overlap-based ploidy.
# fit_overlap_g needs a songbird object after ploidy_correction(method = "overlap"). From 1.15.0 the other
# functions read the ploidy that made the calls (call_ploidy), so they also run after the default
# ploidy_correction (the block model from 1.18.0, method "excess" before; both give ploidy_source "excess").

# rows used by the overlap HMM: autosomal bins of overlap_bin_set
hmm_rows <- function(sbird_sce){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- as.character(rd$chr)
  which(rd$overlap_bin_set %in% TRUE & !(chr %in% c('X', 'Y', 'MT', 'chrX', 'chrY', 'chrM')))
}

cell_index <- function(sbird_sce, cells){
  n <- ncol(sbird_sce)
  if(is.null(cells)) return(rep(TRUE, n))
  if(is.logical(cells)) return(rep_len(cells, n) %in% TRUE)
  if(is.character(cells)) return(colnames(sbird_sce) %in% cells)
  seq_len(n) %in% cells
}

#' Calibration factor g from control cells of known copy number
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{fit_overlap_g_pairs} instead. It still works and gives the same
#' result; see \link{Songbird-deprecated}.
#' Fits the calibration factor g of the overlap counts, \code{C = g * (k - 1)/k * E}, on control cells of known
#' copy number, from a run of the overlap HMM. For the block model (the default of \code{ploidy_correction} from
#' 1.18.0) use the g of \code{fit_overlap_g_pairs} instead. The default uses G2 cells of a diploid control
#' (k = 4). In the 2026-11 tests, a g fitted at k = 2 (G1 cells, about 1.04) was wrong at 4 copies and above
#' (about 0.98), while a g fitted at k = 4 kept 2
#' copies and corrected 6 and 8. Cells are used if their HMM ploidy is within \code{k +- tol}, if at least
#' \code{min_frac_modal} of their HMM bins are in one state (uniform cells), and if their source in the HMM run
#' is "hmm" (colData \code{hmm_source}; \code{ploidy_source} on an object of 1.14.0 or earlier).
#' Per cell, r = sum C / sum E over its HMM bins in state \code{k}; g = median(r) / ((k - 1)/k).
#'
#' @param sbird_sce songbird object after \code{ploidy_correction(method = "overlap")} or \code{overlap_hmm}
#'   (any g)
#' @param cells control cells (logical, indices or column names); NULL = all cells
#' @param k copy number of the control cells to use
#' @param tol accepted distance of the HMM ploidy from \code{k}
#' @param min_frac_modal minimum fraction of HMM bins in the modal state
#' @param expectation 'panel' or 'mask' expected counts (assay \code{overlap_E_panel} or \code{overlap_E_mask})
#' @param min_cells minimum number of control cells; with fewer, g is NA (with a warning)
#'
#' @return a list: \code{g}, \code{k}, \code{n_cells}, \code{r_median}, \code{r_q10}, \code{r_q90} and \code{cells}
#'   (indices of the cells used). Pass \code{g} to \code{ploidy_correction(g = )}.
#' @export
fit_overlap_g <- function(sbird_sce, cells = NULL, k = 4, tol = 0.5, min_frac_modal = 0.9,
                          expectation = c('panel', 'mask'), min_cells = 5){
  songbird_deprecated('fit_overlap_g', 'fit_overlap_g_pairs()')
  .fit_overlap_g(sbird_sce = sbird_sce, cells = cells, k = k, tol = tol, min_frac_modal = min_frac_modal,
                 expectation = expectation, min_cells = min_cells)
}

# Internal copy of fit_overlap_g() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.fit_overlap_g <- function(sbird_sce, cells = NULL, k = 4, tol = 0.5, min_frac_modal = 0.9,
                          expectation = c('panel', 'mask'), min_cells = 5){
  expectation <- match.arg(expectation)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!all(c('hmm_ploidy', 'hmm_frac_modal') %in% names(cd)) || !any(c('ploidy_source', 'hmm_source') %in% names(cd))){
    stop('fit_overlap_g needs ploidy_correction(method = "overlap") first')
  }
  # the source of the cell in the HMM run (1.15.0: also when another estimate makes the calls)
  cand <- which(cell_index(sbird_sce, cells) & hmm_src(sbird_sce) %in% 'hmm' & is.finite(cd$hmm_ploidy) &
                  abs(cd$hmm_ploidy - k) <= tol & cd$hmm_frac_modal >= min_frac_modal)
  out <- list(g = NA_real_, k = k, n_cells = length(cand), r_median = NA_real_, r_q10 = NA_real_,
              r_q90 = NA_real_, cells = cand)
  if(length(cand) < min_cells){
    warning('fit_overlap_g: only ', length(cand), ' control cell(s) with HMM ploidy ', k, ' +- ', tol,
            '; g not fitted')
    return(out)
  }
  idx <- hmm_rows(sbird_sce)
  C <- SummarizedExperiment::assay(sbird_sce, 'overlap_C')[idx, cand, drop = FALSE]
  E <- SummarizedExperiment::assay(sbird_sce, paste0('overlap_E_', expectation))[idx, cand, drop = FALSE]
  H <- SummarizedExperiment::assay(sbird_sce, 'hmm_cn')[idx, cand, drop = FALSE]
  use <- (H %in% k) & is.finite(E) & E > 0 & is.finite(C)
  dim(use) <- dim(H)
  r <- colSums(ifelse(use, C, 0)) / colSums(ifelse(use, E, 0))
  r <- r[is.finite(r)]
  out$r_median <- stats::median(r)
  out$r_q10 <- as.numeric(stats::quantile(r, 0.1))
  out$r_q90 <- as.numeric(stats::quantile(r, 0.9))
  out$g <- out$r_median / ((k - 1) / k)
  out
}

#' Cell-cycle label of each cell
#'
#' Labels the cell-cycle phase of each cell. Two methods:
#' \itemize{
#'   \item \code{"replication"} (default from 1.19.0): "S" comes only from the S-phase scorer (colData \code{s_phase}
#'     TRUE, \code{\link{sphase_score}}: the replication-timing slope of the read depth). Every other cell gets "G1",
#'     "between", "G2" or ">G2" from the ratio of its ploidy to the G1 ploidy of its own group, by default its clone
#'     (colData \code{subclone} of \code{\link{identify_subclones}}): ratio < 1.25 "G1", 1.25-1.75 "between", 1.75-2.3
#'     "G2", above ">G2". The G1 ploidy of a group is taken from its cells outside S phase. "between" marks a cell
#'     whose ploidy lies between G1 and G2 of its clone that the scorer did not call S: a missed S cell, a subclone
#'     that was not split off, a doublet or a cell called on a wrong scale. Cells of clone 0 (fit no clone; value 0
#'     in \code{subclone}, in a clone column of \code{\link{leiden_clones}} or \code{consensus_clones}
#'     (\code{column_name}) or in its \code{_local} column) or without a group get no ratio and no label other than
#'     "S". When the clones come from \code{leiden_clones} or \code{consensus_clones} with several samples (\code{by}),
#'     the G1 ploidy is taken per sample and clone, so the labels of a sample do not depend on the other samples in the
#'     object. Cells that were not scored
#'     (\code{s_phase} NA: fewer than about 200,000 fragments, wells with another number of cells than one, failed fits)
#'     get their ratio label only. A cell without a called ploidy gets NA, also when it is flagged as S phase.
#'   \item \code{"ploidy"} (the label up to 1.18.0, unchanged): the ratio of the ploidy to the G1 ploidy of the group
#'     (by default all cells together), labelled "G1" (< 1.2), "S" (1.2-1.8), "G2" (1.8-2.3) or ">G2" (> 2.3). In a
#'     tumour with normal cells the G1 ploidy is that of the normal cells, so tumour G1 cells with a ploidy 1.2-1.8
#'     times the normal one are labelled S (on the test chip: 115 of 373 G1 cells of the main clone of the tumour
#'     sample and all 31 cells of a subclone with a gain of chr1).
#' }
#' The ploidy of a cell is the ploidy that made its copy calls (1.15.0): colData \code{corr.ploidy} of the cells whose
#' \code{ploidy_source} is "excess" (the default estimate), "hmm" (the overlap HMM) or "window"
#' (\code{ploidy_correction(method = "window")}); an overlap HMM run as a second opinion (colData \code{hmm_source},
#' \code{hmm_ploidy}) is not read. The G1 ploidy (\code{cycle_base}) is the lowest clear peak of the ploidies of the
#' group: a peak of their density on the log2 scale (bandwidth \code{bw}) at least \code{min_rel_height} times the
#' highest peak, refined as the median of the cells within 15\% of it; a group needs at least 3 such cells. Cells
#' without such a ploidy (for example \code{ploidy_source} "too_shallow" or "no_estimate") get NA. A cell after
#' whole-genome doubling reads as "G2" of its clone, unless the clone has no G1 cells. The labels change no copy call.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} (and for the default method after
#'   \code{sphase_score} and \code{identify_subclones})
#' @param group the name of a colData column that groups the cells (e.g. sample or clone), NULL for the default
#'   ("replication": "subclone" when the column exists, else all cells together; "ploidy": all cells together), or
#'   FALSE for all cells together
#' @param breaks ratio boundaries; NULL for the default of the method (c(1.25, 1.75, 2.3) between G1, between, G2 and
#'   >G2; "ploidy": c(1.2, 1.8, 2.3) between G1, S, G2 and >G2)
#' @param bw bandwidth of the density of the log2 ploidies
#' @param min_rel_height minimum height of the G1 peak relative to the highest peak
#' @param method "replication" (default) or "ploidy" (the label of 1.18.0)
#'
#' @return the songbird object with colData \code{cycle_base} (the G1 ploidy of the cell's group), \code{cycle_ratio}
#'   (the cell's ploidy / \code{cycle_base}) and \code{cycle_label} (character: "G1", "S", "between", "G2", ">G2" or
#'   NA), and \code{metadata()$cycle_label} (method, group, by = the sample column when the G1 ploidy was taken per
#'   sample, else NA, breaks)
#' @examples
#' \dontrun{
#' # after sphase_score(), ploidy_correction(), copyCall() and identify_subclones()
#' sbird_sce <- cell_cycle_label(sbird_sce)          # G1 ploidy per clone (colData subclone)
#' table(sbird_sce$subclone, sbird_sce$cycle_label, useNA = 'ifany')
#' sbird_sce <- cell_cycle_label(sbird_sce, method = 'ploidy')   # the label of 1.18.0
#' }
#' @export
cell_cycle_label <- function(sbird_sce, group = NULL, breaks = NULL, bw = 0.05, min_rel_height = 0.25, method = c('replication', 'ploidy')){
  method <- match.arg(method)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(is.null(breaks)) breaks <- if(method == 'replication') c(1.25, 1.75, 2.3) else c(1.2, 1.8, 2.3)
  if(!is.numeric(breaks) || length(breaks) != 3 || any(!is.finite(breaks)) || is.unsorted(breaks, strictly = TRUE)){
    stop('cell_cycle_label: breaks must be three increasing numbers')
  }
  if(isFALSE(group)) group <- NULL else if(is.null(group) && method == 'replication'){
    if('subclone' %in% names(cd)) group <- 'subclone' else
      message('cell_cycle_label: no colData subclone (identify_subclones not run); the G1 ploidy is taken from all cells together')
  }
  if(!is.null(group) && !(is.character(group) && length(group) == 1 && group %in% names(cd))){
    stop('cell_cycle_label: group must be the name of a colData column')
  }
  # the ploidy that made the calls (1.15.0): corr.ploidy where ploidy_source is "excess", "hmm" or "window"
  cp <- call_ploidy(sbird_sce)
  p <- cp$ploidy
  ok <- cp$called & is.finite(p) & p > 0
  grp <- if(is.null(group)) rep('all', ncol(sbird_sce)) else as.character(cd[[group]])
  sph <- rep(FALSE, ncol(sbird_sce)); by_col <- NA_character_
  if(method == 'replication'){
    if(is.null(cd$s_phase)) warning('cell_cycle_label: no colData s_phase (sphase_score not run); no cell is labelled S') else
      sph <- as.logical(cd$s_phase) %in% TRUE
    # clone 0 (fits no clone) has no G1 ploidy of its own: only in a column of clones (subclone, or a clone column of
    # leiden_clones or consensus_clones or its _local column); a value 0 in another column is a group like any other
    cl_md <- S4Vectors::metadata(sbird_sce)$clones
    clone_cols <- c('subclone', names(cl_md), if(length(names(cl_md))) paste0(names(cl_md), '_local'))
    if(!is.null(group) && group %in% clone_cols){
      grp[grp %in% '0'] <- NA_character_
      # clones of several samples (leiden_clones or consensus_clones with by): the G1 ploidy is taken per sample and clone, so the labels
      # of one sample do not depend on the other samples in the object
      key <- sub('_local$', '', group)
      b <- if(!is.null(cl_md[[key]])) cl_md[[key]]$by else NULL
      if(!is.null(b) && !is.na(b) && b %in% names(cd)){
        by_col <- b; sm <- as.character(cd[[b]])
        grp <- ifelse(is.na(grp) | is.na(sm) | !nzchar(trimws(sm)), NA_character_, paste(sm, grp, sep = '\r'))
      }
    }
  }
  base <- rep(NA_real_, ncol(sbird_sce))
  for(gname in unique(stats::na.omit(grp))){
    i <- which(grp == gname & ok & !sph)
    if(length(i) < 3) next
    base[grp %in% gname] <- lowest_peak(p[i], bw, min_rel_height)
  }
  ratio <- p / base
  labs <- if(method == 'replication') c('G1', 'between', 'G2', '>G2') else c('G1', 'S', 'G2', '>G2')
  label <- as.character(cut(ratio, c(-Inf, breaks, Inf), labels = labs, right = FALSE))
  if(method == 'replication') label[sph] <- 'S'
  label[!ok] <- NA_character_
  ratio[!ok] <- NA_real_
  sbird_sce$cycle_base <- base
  sbird_sce$cycle_ratio <- ratio
  sbird_sce$cycle_label <- label
  md <- S4Vectors::metadata(sbird_sce)
  md$cycle_label <- list(method = method, group = if(is.null(group)) NA_character_ else group, by = by_col, breaks = breaks)
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}

# the levels of colData cycle_label in the order of the cell cycle (both methods; "between" from 1.19.0)
cycle_levels <- c('G1', 'S', 'between', 'G2', '>G2')

#' lowest_peak
#'
#' @param p ploidies (positive)
#' @param bw bandwidth on the log2 scale
#' @param min_rel_height minimum peak height relative to the highest peak
#'
#' @return the median of the values within 15\% of the lowest clear density peak
#' @noRd
lowest_peak <- function(p, bw = 0.05, min_rel_height = 0.25){
  if(length(unique(p)) < 2){
    return(stats::median(p))
  }
  d <- stats::density(log2(p), bw = bw, n = 1024)
  y <- d$y
  peaks <- which(diff(sign(diff(y))) == -2) + 1
  if(length(peaks) == 0){
    return(stats::median(p))
  }
  keep <- peaks[y[peaks] >= min_rel_height * max(y[peaks])]
  pk <- 2^d$x[min(keep)]
  stats::median(p[abs(p / pk - 1) <= 0.15])
}

#' Ploidy per group of cells
#'
#' Number of cells and median ploidy per group. The ploidy is the one that made the copy calls (1.15.0):
#' colData \code{corr.ploidy} of the cells whose \code{ploidy_source} is "excess", "hmm" or "window"; cells
#' without a call do not count. The mean copy call is read from the assay \code{copy} (autosomes) if \code{copyCall} has run.
#'
#' @param sbird_sce songbird object
#' @param by names of colData columns to group by (e.g. \code{"cycle_label"})
#'
#' @return a data.frame with one row per group: the columns of \code{by}, \code{cells} (all cells of the
#'   group), \code{ploidy_cells} (cells with a ploidy), \code{ploidy_median}, \code{ploidy_q10},
#'   \code{ploidy_q90} and \code{copy_mean_median}. When the object has colData \code{hmm_ploidy} (the overlap
#'   HMM was run), \code{hmm_ploidy_median}, \code{hmm_ploidy_q10} and \code{hmm_ploidy_q90} are given too, as
#'   before 1.15.0: they are read from \code{hmm_ploidy} of all cells of the group, whatever their source, and
#'   also when the overlap HMM is not the estimate that makes the calls.
#' @export
ploidy_summary <- function(sbird_sce, by = 'cycle_label'){
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  if('copy' %in% SummarizedExperiment::assayNames(sbird_sce)){
    rd <- SummarizedExperiment::rowData(sbird_sce)
    auto <- !(as.character(rd$chr) %in% c('X', 'Y', 'MT', 'chrX', 'chrY', 'chrM'))
    cd$copy_mean <- colMeans(SummarizedExperiment::assay(sbird_sce, 'copy')[auto, , drop = FALSE], na.rm = TRUE)
  }else{
    cd$copy_mean <- NA_real_
  }
  pl <- call_ploidy(sbird_sce)$ploidy
  has_hmm <- 'hmm_ploidy' %in% names(cd)
  key <- interaction(cd[by], drop = TRUE, sep = ' | ', lex.order = TRUE)
  q <- function(v, p) as.numeric(stats::quantile(v, p, na.rm = TRUE, names = FALSE))
  do.call(rbind, lapply(split(seq_len(nrow(cd)), key), function(i){
    out <- data.frame(cd[i[1], by, drop = FALSE], cells = length(i), ploidy_cells = sum(is.finite(pl[i])),
                      ploidy_median = stats::median(pl[i], na.rm = TRUE),
                      ploidy_q10 = q(pl[i], 0.1), ploidy_q90 = q(pl[i], 0.9), row.names = NULL)
    if(has_hmm){
      out$hmm_ploidy_median <- stats::median(cd$hmm_ploidy[i], na.rm = TRUE)
      out$hmm_ploidy_q10 <- q(cd$hmm_ploidy[i], 0.1)
      out$hmm_ploidy_q90 <- q(cd$hmm_ploidy[i], 0.9)
    }
    out$copy_mean_median <- stats::median(cd$copy_mean[i], na.rm = TRUE)
    out
  }))
}

#' QC of each cell against the line of overlaps and same-molecule neighbours
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{overlap_adjacency_qc} instead. It still works and gives the same
#' result; see \link{Songbird-deprecated}.
#' Checks each cell against the line that links two independent signals:
#' \itemize{
#'   \item X = sum C / sum E, the uncalibrated overlap ratio over the HMM bins. Overlaps come from other copies:
#'     X = g * (1 - H), where H is the N^2-weighted mean of 1/k;
#'   \item Y = (sum D_sig - 3/26 * sum D_bg) / S2, the excess of same-molecule neighbours (\code{count_adjacency})
#'     over background, with S2 = sum N_b (N_b - 1) / L_b. Neighbours come from the same copy: Y = mu' * H.
#' }
#' So every cell, whatever its copy-number profile, should lie on X = g - (g / mu') * Y. Per group, the line is
#' fitted by least squares and refitted without residuals above 3 MAD; mu' reflects Tn5 cut spacing and capture.
#' The line is fitted on the cells whose ploidy made copy calls (\code{ploidy_source} "hmm", or from 1.15.0
#' "excess" or "window"; all cells when the column is absent); every cell with X and Y gets a z. The source of
#' a second run of the overlap HMM (\code{hmm_source}) is not read.
#' Cells with |z| > \code{max_z} (residual / (1.4826 MAD)) are flagged. Flags are only set when the line holds
#' (R^2 >= \code{min_r2}, negative slope); otherwise they are NA and a warning is given. On one test chip the line
#' held in all three samples (R^2 0.93-0.95, HEK cells included); on other chips it need not hold, which is why
#' \code{overlap_adjacency_qc} takes its scale from the cells instead. The intercept is NOT a substitute for
#' \code{fit_overlap_g}: the overlap rate is about 4\% above (k - 1)/k at 2 copies but about 2\% below it at 4 and
#' more, so the line through G1 and G2 cells extrapolates to 1.00-1.04 instead of the 0.977 fitted on G2 cells.
#'
#' @param sbird_sce songbird object with the overlap assays including overlap_D_sig and overlap_D_bg
#'   (\code{process.batch} 1.6.0 or later)
#' @param group NULL (all cells) or the name of a colData column; each group gets its own line
#' @param expectation 'panel' or 'mask' expected counts for X
#' @param d_sig_n,d_bg_n number of offsets counted in D_sig and D_bg (to scale the background)
#' @param min_r2 minimum R^2 of the line for flags to be set
#' @param max_z flag cells with |z| above this
#' @param min_cells minimum number of cells per group for a fit
#'
#' @return the songbird object with colData \code{adj_X} (X), \code{adj_Y} (Y), \code{adj_z} (the cell's z; NA in a
#'   group without a fit), \code{adj_g} (intercept of the group's line), \code{adj_mu} (mu' = -intercept / slope; NA
#'   for a slope >= 0), \code{adj_r2} (R^2 of the group's line) and \code{qc_adjacency} (TRUE / FALSE, or NA where
#'   the line does not hold)
#' @export
adjacency_qc <- function(sbird_sce, group = NULL, expectation = c('panel', 'mask'), d_sig_n = 3, d_bg_n = 26,
                         min_r2 = 0.3, max_z = 3.5, min_cells = 10){
  songbird_deprecated('adjacency_qc', 'overlap_adjacency_qc()')
  .adjacency_qc(sbird_sce = sbird_sce, group = group, expectation = expectation, d_sig_n = d_sig_n,
                d_bg_n = d_bg_n, min_r2 = min_r2, max_z = max_z, min_cells = min_cells)
}

# Internal copy of adjacency_qc() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.adjacency_qc <- function(sbird_sce, group = NULL, expectation = c('panel', 'mask'), d_sig_n = 3, d_bg_n = 26,
                         min_r2 = 0.3, max_z = 3.5, min_cells = 10){
  expectation <- match.arg(expectation)
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation), 'overlap_D_sig', 'overlap_D_bg')
  if(!all(needed %in% SummarizedExperiment::assayNames(sbird_sce))){
    stop('adjacency_qc needs the assays ', paste(needed, collapse = ', '), ' (process.batch 1.6.0 or later)')
  }
  idx <- hmm_rows(sbird_sce)
  rd <- SummarizedExperiment::rowData(sbird_sce)
  L <- (rd$end - rd$start + 1)[idx]
  asy <- function(a) SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE]
  C <- asy('overlap_C'); E <- asy(paste0('overlap_E_', expectation)); N <- asy('overlap_N')
  Ds <- asy('overlap_D_sig'); Db <- asy('overlap_D_bg')
  ok <- is.finite(E) & E > 0 & is.finite(C) & is.finite(N) & is.finite(Ds) & is.finite(Db)
  X <- colSums(ifelse(ok, C, 0)) / colSums(ifelse(ok, E, 0))
  S2 <- colSums(ifelse(ok, N * (N - 1) / L, 0))
  Y <- (colSums(ifelse(ok, Ds, 0)) - d_sig_n / d_bg_n * colSums(ifelse(ok, Db, 0))) / S2
  X[!is.finite(X)] <- NA_real_
  Y[!is.finite(Y)] <- NA_real_

  cd <- SummarizedExperiment::colData(sbird_sce)
  # 1.15.0: cells of the default estimate ("excess") and of method "window" fit the line too; before, an object
  # without HMM cells had no fit. ploidy_source is the source of the estimate that makes the calls
  src_ok <- if(is.null(cd$ploidy_source)) rep(TRUE, ncol(sbird_sce)) else
    as.character(cd$ploidy_source) %in% c('hmm', 'excess', 'window')
  grp <- if(is.null(group)) rep('all', ncol(sbird_sce)) else as.character(cd[[group]])
  z <- a_g <- a_mu <- a_r2 <- rep(NA_real_, ncol(sbird_sce))
  flag <- rep(NA, ncol(sbird_sce))
  for(gname in unique(grp)){
    all_i <- which(grp == gname & is.finite(X) & is.finite(Y))
    i <- all_i[src_ok[all_i]]
    if(length(i) < min_cells){
      warning('adjacency_qc: group ', gname, ' has only ', length(i), ' usable cells; no fit')
      next
    }
    fit <- stats::lm(X[i] ~ Y[i])
    r <- stats::residuals(fit)
    keep <- abs(r - stats::median(r)) <= 3 * stats::mad(r)
    if(sum(keep) >= min_cells){
      fit <- stats::lm(X[i][keep] ~ Y[i][keep])
    }
    a <- unname(stats::coef(fit)[1]); b <- unname(stats::coef(fit)[2])
    r2 <- summary(fit)$r.squared
    s <- stats::mad(stats::residuals(fit))
    zz <- (X[all_i] - (a + b * Y[all_i])) / s
    z[all_i] <- zz
    a_g[grp == gname] <- a
    a_mu[grp == gname] <- if(b < 0) -a / b else NA_real_
    a_r2[grp == gname] <- r2
    if(is.finite(r2) && r2 >= min_r2 && b < 0 && is.finite(s) && s > 0){
      flag[all_i] <- abs(zz) > max_z
    }else{
      warning(sprintf('adjacency_qc: the X-Y line does not hold in group %s (R^2 = %.2f, slope %.3g); no flags set',
                      gname, r2, b))
    }
  }
  sbird_sce$adj_X <- X
  sbird_sce$adj_Y <- Y
  sbird_sce$adj_z <- z
  sbird_sce$adj_g <- a_g
  sbird_sce$adj_mu <- a_mu
  sbird_sce$adj_r2 <- a_r2
  sbird_sce$qc_adjacency <- flag
  sbird_sce
}

#' Per-cell QC flags of the ploidy estimate and the copy calls
#'
#' Per-cell QC flags for the ploidy estimate and the copy calls. Three flags describe the run of the overlap
#' HMM (\code{qc_top_state}, \code{qc_depth_vs_hmm}, \code{qc_above_range}); they need the assay \code{hmm_cn}
#' (\code{ploidy_correction(method = "overlap")} or \code{overlap_hmm}). On an object of the default pipeline
#' (no \code{hmm_cn}: the block model of \code{ploidy_correction} from 1.18.0, or \code{method = "excess"} of
#' 1.15.0-1.17.0) these three flags and their values are NA (not assessed); the other flags are made as before.
#' The flags feed \code{qc_overall}.
#'
#' \strong{Which estimate makes the calls (1.15.0).} It is the one that \code{ploidy_correction} ran last
#' (\code{metadata(sbird_sce)$ploidy_method}; read from the values of \code{ploidy_source} on an object without
#' the record). \code{ploidy_source} is the source of that estimate. The source of a cell in the run of the
#' overlap HMM is colData \code{hmm_source} (written by every run of \code{overlap_hmm}); on an object without
#' that column it is \code{ploidy_source} when the overlap HMM makes the calls. The three HMM flags always
#' describe the HMM run. When another estimate makes the calls ("excess" or "window") they are a second opinion:
#' they are written, but they do not change \code{qc_pass}.
#' \itemize{
#'   \item \code{qc_top_state}: more than half of the HMM bins are in the top state, so the cell probably has more
#'     copies than the HMM allows (e.g. a doublet of high-ploidy cells);
#'   \item \code{qc_karyotype}: the per-chromosome relative read depth differs from the group's median profile by
#'     more than \code{karyotype_max} on average (mean absolute difference over autosomes);
#'   \item \code{qc_missing_chromosome}: an autosome with relative read depth below \code{missing_max} (a lost
#'     chromosome: probably a dying cell, a partial nucleus or a mis-segregation product);
#'   \item \code{qc_depth_vs_hmm}: read depth and HMM states disagree, i.e. the bin-weighted mean of
#'     |depth / state - 1| over HMM segments of at least 5 bins exceeds \code{depth_hmm_max};
#'   \item \code{qc_shallow}: the cell has no estimate that makes copy calls. When the calls come from the
#'     default estimate: \code{ploidy_source} is "too_shallow" or "no_estimate". With method "window": the cell
#'     has no \code{corr.ploidy}. Otherwise, as before 1.15.0: the ploidy did not come from the HMM
#'     (\code{ploidy_source} is not "hmm" or "above_range"; too few fragments);
#'   \item \code{qc_above_range}: the cell's source in the run of the overlap HMM (see above) is "above_range"
#'     (before 1.8.0 such cells were flagged as shallow). It follows \code{overlap_hmm}, so from 1.9.0 it fires
#'     for r/g >= 1 (more DNA than the overlap model can read), for an HMM cell with less than \code{min_identified_share} of its bins identified
#'     (at most \code{max_identified_state}), and for a pooled-ratio cell whose DNA content K - N F exceeds
#'     \code{max_identified_state};
#'   \item \code{qc_adjacency} (if the adjacency assays exist and \code{adjacency = TRUE}): the cell is off the
#'     overlap / same-molecule-neighbour line (\code{adjacency_qc}); NA where that line does not hold.
#' }
#' \code{qc_pass} is TRUE when no flag that judges the calls is set (NA counts as not set) and the cell has a
#' copy call. The three HMM flags count only when the overlap HMM makes the calls. From 1.15.0 a cell without a
#' copy call does not pass: colData \code{copy_anchor} is "none" (after \code{copyCall}); before \code{copyCall}
#' such a cell is found by \code{qc_shallow}. Relative depth is the chromosome's median
#' corrected read depth divided by the cell's genome-wide median (autosomal QDNAseq \code{use} bins).
#' \code{qc_karyotype} and \code{qc_missing_chromosome} read the assay \code{reads} only, so they do not depend
#' on the estimate. The function changes no ploidy and no copy call.
#'
#' The value \code{qc_unidentified_frac} (1.9.0, no flag of its own) is the share of the cell's HMM bins called
#' above colData \code{hmm_max_identified_state}: the bins whose copy number comes from read depth only. It is NA
#' for objects without that column (from Songbird 1.8.0 or earlier).
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} (any method with overlap counts) and
#'   \code{copyCall}. Read: assays \code{reads}, \code{segmented} and, when present, \code{hmm_cn}; colData
#'   \code{ploidy_source}, \code{hmm_source}, \code{copy_anchor}, \code{hmm_max_identified_state}; metadata
#'   \code{ploidy_method}; rowData \code{chr},
#'   \code{overlap_bin_set}, \code{overlap_use}
#' @param group NULL (all cells) or the name of a colData column defining groups with a shared karyotype
#'   (e.g. sample or clone)
#' @param top_state the HMM's top state (used only with the assay \code{hmm_cn})
#' @param karyotype_max,missing_max,depth_hmm_max thresholds (see above)
#' @param adjacency run \code{adjacency_qc} when the adjacency assays exist
#'
#' @return the songbird object with, in colData, the flags (\code{qc_top_state}, \code{qc_karyotype},
#'   \code{qc_missing_chromosome}, \code{qc_depth_vs_hmm}, \code{qc_shallow}, \code{qc_above_range}, and
#'   \code{qc_adjacency} when \code{adjacency_qc} ran), \code{qc_pass}, and the underlying values
#'   (\code{qc_top_state_frac}, \code{qc_unidentified_frac}, \code{qc_karyotype_dev}, \code{qc_min_chr_depth},
#'   \code{qc_depth_hmm_dev}, and the other \code{adjacency_qc} columns)
#' @examples
#' \dontrun{
#' # after ploidy_correction() and copyCall(); the karyotype check then compares each cell
#' # with its own sample (group = 'subclone' compares it with its clone)
#' sbird_sce <- overlap_qc(sbird_sce, group = 'sample')
#' table(sbird_sce$qc_pass)
#' sbird_sce <- qc_overall(sbird_sce)
#' }
#' @export
overlap_qc <- function(sbird_sce, group = NULL, top_state = 12, karyotype_max = 0.25, missing_max = 0.2,
                       depth_hmm_max = 0.25, adjacency = TRUE){
  cd <- SummarizedExperiment::colData(sbird_sce)
  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- as.character(rd$chr)
  n <- ncol(sbird_sce)
  hidx <- hmm_rows(sbird_sce)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  # 1.15.0: the overlap HMM is optional. Without its assay the three HMM checks are not assessed (NA)
  has_hmm <- 'hmm_cn' %in% an
  if(!has_hmm && is.null(cd$ploidy_source)){
    stop('overlap_qc: the object has neither the assay hmm_cn nor colData ploidy_source; run ploidy_correction ',
         'first')
  }
  miss <- setdiff(c('reads', 'segmented'), an)
  if(length(miss)) stop('overlap_qc needs the assay(s) ', paste(miss, collapse = ', '))
  src <- if(is.null(cd$ploidy_source)) rep(NA_character_, n) else as.character(cd$ploidy_source)
  # the estimate that makes the calls, and the source of each cell in the run of the overlap HMM (1.15.0)
  method <- qc_call_method(sbird_sce)
  hmm_calls <- !(method %in% c('excess', 'window'))
  hsrc <- hmm_src(sbird_sce)
  if(!hmm_calls && is.null(cd$hmm_source)) hsrc <- rep(NA_character_, n)
  H <- if(has_hmm) SummarizedExperiment::assay(sbird_sce, 'hmm_cn') else NULL
  reads <- SummarizedExperiment::assay(sbird_sce, 'reads')
  seg <- SummarizedExperiment::assay(sbird_sce, 'segmented')

  # top state
  top_frac <- if(!has_hmm) rep(NA_real_, n) else vapply(seq_len(n), function(j){
    h <- H[hidx, j]; h <- h[is.finite(h)]
    if(length(h)) mean(h == top_state) else NA_real_
  }, numeric(1))

  # share of HMM bins above the ceiling (1.9.0): copy number from read depth only
  max_id <- cd$hmm_max_identified_state
  if(is.null(max_id)){
    if(has_hmm){
      message('overlap_qc: colData hmm_max_identified_state is missing (object from Songbird 1.8.0 or earlier); ',
              'qc_unidentified_frac is NA')
    }
    max_id <- rep(NA_real_, n)
  }
  max_id <- as.numeric(max_id)
  unid_frac <- if(!has_hmm) rep(NA_real_, n) else vapply(seq_len(n), function(j){
    h <- H[hidx, j]; h <- h[is.finite(h)]
    if(length(h) && is.finite(max_id[j])) mean(h > max_id[j]) else NA_real_
  }, numeric(1))

  # per-chromosome relative depth and its deviation from the group profile
  auto_chr <- as.character(1:22)
  use <- chr %in% c(auto_chr, paste0('chr', auto_chr)) & (rd$overlap_use %in% TRUE)
  chr_use <- sub('^chr', '', chr[use])
  rel <- vapply(seq_len(n), function(j){
    v <- reads[use, j]
    m <- stats::median(v, na.rm = TRUE)
    vapply(auto_chr, function(ch) stats::median(v[chr_use == ch], na.rm = TRUE) / m, numeric(1))
  }, numeric(length(auto_chr)))
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])
  kary_dev <- rep(NA_real_, n)
  for(gname in unique(grp)){
    i <- which(grp == gname)
    prof <- apply(rel[, i, drop = FALSE], 1, stats::median, na.rm = TRUE)
    kary_dev[i] <- colMeans(abs(rel[, i, drop = FALSE] - prof), na.rm = TRUE)
  }
  min_chr <- apply(rel, 2, min, na.rm = TRUE)

  # read depth vs HMM state per HMM segment, with the 1.8.0 copyCall anchor (median of segmented / hmm_cn over all
  # HMM bins; unchanged in 1.9.0, although copyCall now anchors on the identified bins only)
  hchr <- chr[hidx]
  dev <- if(!has_hmm) rep(NA_real_, n) else vapply(seq_len(n), function(j){
    h <- H[hidx, j]; s <- seg[hidx, j]; r <- reads[hidx, j]
    a <- is.finite(h) & h >= 1 & is.finite(s) & s > 1e-3
    if(sum(a) < 10) return(NA_real_)
    rpcn <- stats::median(s[a] / h[a])
    ok <- is.finite(h) & h >= 1 & is.finite(r)
    run <- cumsum(c(TRUE, (hchr[ok][-1] != hchr[ok][-sum(ok)]) | (h[ok][-1] != h[ok][-sum(ok)])))
    depth <- r[ok] / rpcn
    st <- h[ok]
    seg_n <- tabulate(run)
    seg_dev <- vapply(seq_along(seg_n), function(s_) {
      w <- run == s_
      abs(stats::median(depth[w]) / st[w][1] - 1)
    }, numeric(1))
    keep <- seg_n >= 5
    if(!any(keep)) return(NA_real_)
    sum(seg_dev[keep] * seg_n[keep]) / sum(seg_n[keep])
  }, numeric(1))

  sbird_sce$qc_top_state_frac <- top_frac
  sbird_sce$qc_unidentified_frac <- unid_frac
  sbird_sce$qc_karyotype_dev <- kary_dev
  sbird_sce$qc_min_chr_depth <- min_chr
  sbird_sce$qc_depth_hmm_dev <- dev
  # without the HMM assay its three flags are NA: not assessed (qc_overall then does not count them)
  sbird_sce$qc_top_state <- if(has_hmm) (top_frac > 0.5) %in% TRUE else rep(NA, n)
  sbird_sce$qc_karyotype <- (kary_dev > karyotype_max) %in% TRUE
  sbird_sce$qc_missing_chromosome <- (min_chr < missing_max) %in% TRUE
  sbird_sce$qc_depth_vs_hmm <- if(has_hmm) (dev > depth_hmm_max) %in% TRUE else rep(NA, n)
  # 1.8.0: above-range cells have their own flag instead of being called shallow; it follows the source of the HMM
  # run, so from 1.9.0 it also covers too few identified bins and a pooled DNA content above the ceiling
  sbird_sce$qc_above_range <- if(has_hmm) hsrc %in% 'above_range' else rep(NA, n)
  # 1.15.0: with calls from the default estimate, a cell is shallow when that estimate gave it no call; with
  # method "window", when it has no ploidy
  sbird_sce$qc_shallow <- if(method %in% 'excess') src %in% c('too_shallow', 'no_estimate') else
    if(method %in% 'window') !call_ploidy(sbird_sce)$called else !(src %in% c('hmm', 'above_range'))
  adj_flag <- rep(FALSE, n)
  if(adjacency && all(c('overlap_D_sig', 'overlap_D_bg') %in% SummarizedExperiment::assayNames(sbird_sce))){
    sbird_sce <- .adjacency_qc(sbird_sce, group = group)
    adj_flag <- sbird_sce$qc_adjacency %in% TRUE
  }
  set <- function(v) v %in% TRUE                           # NA (not assessed) counts as not set
  # the three HMM flags count in qc_pass only when the overlap HMM makes the calls
  hmm_flag <- hmm_calls & (set(sbird_sce$qc_top_state) | set(sbird_sce$qc_depth_vs_hmm) | set(sbird_sce$qc_above_range))
  # a cell without a copy call does not pass: copy_anchor "none" after copyCall
  anchor <- if(is.null(cd$copy_anchor)) rep(NA_character_, n) else as.character(cd$copy_anchor)
  no_call <- anchor %in% 'none'
  sbird_sce$qc_pass <- !(sbird_sce$qc_karyotype | sbird_sce$qc_missing_chromosome | sbird_sce$qc_shallow |
                           hmm_flag | no_call | adj_flag)
  sbird_sce
}
