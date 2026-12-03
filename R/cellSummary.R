# Whole-cell summaries shared by the QC modules of 1.8.0 (S phase, offset F, prior, QC score, chip maps):
# plate position from the cell ID, whole-cell overlap copies K and DNA content v, flatness of the read-depth
# segmentation, and the adjacency molecule count with its G1/G2 label.

#' Plate position of each well
#'
#' Plate row and column of each well, read from the DLP+ cell ID, which ends in \code{-R<row>-C<column>} (e.g.
#' \code{...-R03-C07}). IDs without that pattern get NA. Used by \code{chip_wells}.
#'
#' @param cell_ids character vector of cell IDs (e.g. \code{colnames(sbird_sce)})
#' @param pattern regular expression with two groups, row and column
#'
#' @return a data.frame with \code{cell_id}, \code{row} and \code{column} (integers)
#' @examples
#' well_position(c('LIB1-R03-C07', 'LIB1-R12-C40', 'no_position'))
#' @export
well_position <- function(cell_ids, pattern = '-R([0-9]+)-C([0-9]+)'){
  cell_ids <- as.character(cell_ids)
  m <- regmatches(cell_ids, regexec(pattern, cell_ids))
  get <- function(j) vapply(m, function(x) if(length(x) == 3) as.integer(x[j]) else NA_integer_, integer(1))
  data.frame(cell_id = cell_ids, row = get(2), column = get(3), stringsAsFactors = FALSE)
}

# a per-cell vector from a scalar, a vector along the cells, or the name of a colData column
per_cell <- function(sbird_sce, x, name){
  n <- ncol(sbird_sce)
  if(is.character(x) && length(x) == 1 && x %in% names(SummarizedExperiment::colData(sbird_sce))){
    x <- SummarizedExperiment::colData(sbird_sce)[[x]]
  }
  if(length(x) == 1) x <- rep(x, n)
  if(length(x) != n) stop(name, ' must be a single value, one value per cell, or a colData column name')
  as.numeric(x)
}

# number of cells whose cells per well N differs from the N of F_cell (colData F_cells_per_well, cell_offset_F),
# counted over cells with a finite F_cells_per_well (1.9.0)
cpw_mismatch <- function(N, F_N){
  F_N <- suppressWarnings(as.numeric(F_N))
  N <- rep_len(as.numeric(N), length(F_N))
  sum(is.finite(F_N) & !(is.finite(N) & abs(N - F_N) < 1e-9))
}

#' Whole-cell overlap summary
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Whole-cell overlap summary over the autosomal HMM bins (\code{overlap_bin_set}), with near-empty bins left out
#' as in \code{overlap_hmm} (fewer than \code{min_bin_fraction} x the cell's median fragments per bin):
#' \itemize{
#'   \item \code{wc_C}, \code{wc_E}: summed observed and expected overlap counts; \code{wc_r} = wc_C / wc_E
#'     (uncalibrated);
#'   \item \code{wc_K} = 1 / (1 - r/g), the whole-cell overlap copies (Inf when r/g >= 1). In the overlap model
#'     C/E = g (k + N F - 1)/(k + N F), a well of N cells with k own copies reads K = k + N F;
#'   \item \code{wc_v} = K - N F, the DNA content in copies, and \code{wc_cells_per_well} = N;
#'   \item \code{flat_share}: share of the bins (same mask, \code{segmented} > 0) whose segmented read depth is
#'     within \code{flat_dev} of the cell's median level; NA with \code{min_flat_bins} bins or fewer. A flat
#'     cell (>= 0.9) has no copy-number change larger than about 10\% of the genome;
#'   \item \code{km}: number of DNA molecules in the library estimated from same-molecule neighbours, sum N / p
#'     with capture fraction p = (sum D_sig - 3/26 sum D_bg) / sum N (needs the adjacency assays);
#'   \item \code{km_ratio}: km / the lowest clear peak of km among cells with at least \code{km_min_fragments}
#'     fragments (per group; NA in a group with fewer than 5 such cells), and \code{km_label}: "G1" (<= 1.15),
#'     "between" (1.15-1.40), "S" (1.40-1.65), "G2" (1.65-2.2) or ">G2", the adjacency labels of the 2026-11 tests. This
#'     DNA-content label does not use the overlap copies, so it can label cells for \code{fit_offset_F}. It
#'     assumes the lowest peak is G1 of the main population; on poor chips it can sit on low-quality libraries.
#' }
#'
#' @param sbird_sce songbird object after \code{ploidy_correction(method = "overlap")} (or with the overlap assays)
#' @param g calibration factor: a number, one per cell, or NULL to use colData \code{overlap_g} (K is NA when
#'   neither is available). Use the cross-cell g of \code{fit_overlap_g_pairs}.
#' @param F per-cell offset in copies: a number, one value per cell, or a colData column name, e.g.
#'   \code{"F_cell"} for the per-cell F of \code{cell_offset_F} (1.9.0; \code{wc_v} is NA where F_cell is NA);
#'   0 = none. F_cell = o / N is per cell, with the N stored as colData \code{F_cells_per_well}: with
#'   \code{F = "F_cell"} that column is the default \code{cells_per_well} (with a message), and a
#'   \code{cells_per_well} that differs from it gives a warning
#' @param cells_per_well cells per well: a number, one per cell, or a colData column name (default 1; with
#'   \code{F = "F_cell"}, colData \code{F_cells_per_well} when present)
#' @param group NULL or a colData column name: km peaks are found per group
#' @param expectation 'panel' or 'mask' expected counts
#' @param min_bin_fraction near-empty bin threshold (as in \code{overlap_hmm})
#' @param flat_dev,min_flat_bins flatness tolerance and minimum number of bins
#' @param km_min_fragments,km_bw,km_breaks cells used for the km peak, density bandwidth (log2 scale) and label
#'   boundaries
#'
#' @return the songbird object with the columns above in colData
#' @export
cell_overlap_summary <- function(sbird_sce, g = NULL, F = 0, cells_per_well = 1, group = NULL,
                                 expectation = c('panel', 'mask'), min_bin_fraction = 0.1, flat_dev = 0.2,
                                 min_flat_bins = 100, km_min_fragments = 3e5, km_bw = 0.06,
                                 km_breaks = c(1.15, 1.40, 1.65, 2.2)){
  songbird_deprecated('cell_overlap_summary', 'ploidy_correction() (default method "block")')
  # cells_per_well is passed on only when it was given: .cell_overlap_summary tests missing(cells_per_well)
  # (with F = "F_cell" it then uses colData F_cells_per_well), and a forwarded argument with a default is never
  # missing
  if(missing(cells_per_well)){
    .cell_overlap_summary(sbird_sce = sbird_sce, g = g, F = F, group = group, expectation = expectation,
                          min_bin_fraction = min_bin_fraction, flat_dev = flat_dev, min_flat_bins = min_flat_bins,
                          km_min_fragments = km_min_fragments, km_bw = km_bw, km_breaks = km_breaks)
  }else{
    .cell_overlap_summary(sbird_sce = sbird_sce, g = g, F = F, cells_per_well = cells_per_well, group = group,
                          expectation = expectation, min_bin_fraction = min_bin_fraction, flat_dev = flat_dev,
                          min_flat_bins = min_flat_bins, km_min_fragments = km_min_fragments, km_bw = km_bw,
                          km_breaks = km_breaks)
  }
}

# Internal copy of cell_overlap_summary() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.cell_overlap_summary <- function(sbird_sce, g = NULL, F = 0, cells_per_well = 1, group = NULL,
                                 expectation = c('panel', 'mask'), min_bin_fraction = 0.1, flat_dev = 0.2,
                                 min_flat_bins = 100, km_min_fragments = 3e5, km_bw = 0.06,
                                 km_breaks = c(1.15, 1.40, 1.65, 2.2)){
  expectation <- match.arg(expectation)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation))
  if(!all(needed %in% an)) stop('cell_overlap_summary needs the assays ', paste(needed, collapse = ', '))
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(is.null(g)) g <- if('overlap_g' %in% names(cd)) cd$overlap_g else NA_real_
  g <- per_cell(sbird_sce, g, 'g')
  Fv <- per_cell(sbird_sce, F, 'F')
  # F = "F_cell" (1.9.0): F_cell = o / N is in the units of the N used by cell_offset_F
  # (F_cells_per_well), which is the default N here; a different N is warned about
  F_N <- identical(F, 'F_cell') && 'F_cells_per_well' %in% names(cd)
  if(F_N && missing(cells_per_well)){
    message('cell_overlap_summary: cells_per_well is colData F_cells_per_well (the N of F_cell)')
    cells_per_well <- 'F_cells_per_well'
  }
  Nw <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')
  if(F_N && (n_diff <- cpw_mismatch(Nw, cd$F_cells_per_well)) > 0){
    warning('cell_overlap_summary: cells_per_well differs from colData F_cells_per_well (the N of F_cell) in ',
            n_diff, ' cell(s); wc_v = K - N F_cell then mixes per-cell and per-well units', call. = FALSE)
  }

  idx <- hmm_rows(sbird_sce)
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N'); C <- asy('overlap_C'); E <- asy(paste0('overlap_E_', expectation))
  keep <- bin_mask(N, min_bin_fraction)
  ok <- keep & is.finite(C) & is.finite(E) & E > 0
  wc_C <- unname(colSums(ifelse(ok, C, 0))); wc_E <- unname(colSums(ifelse(ok, E, 0)))
  r <- wc_C / wc_E
  r[!is.finite(r)] <- NA_real_
  rg <- r / g
  K <- ifelse(is.finite(rg) & rg < 1, 1 / (1 - rg), ifelse(is.finite(rg), Inf, NA_real_))

  flat <- rep(NA_real_, ncol(sbird_sce))
  if('segmented' %in% an){
    S <- asy('segmented')
    flat <- vapply(seq_len(ncol(S)), function(j){
      s <- S[, j]; os <- keep[, j] & is.finite(s) & s > 0
      if(sum(os) <= min_flat_bins) return(NA_real_)
      lev <- stats::median(s[os])
      mean(abs(s[os] / lev - 1) <= flat_dev)
    }, numeric(1))
  }

  km <- rep(NA_real_, ncol(sbird_sce))
  if(all(c('overlap_D_sig', 'overlap_D_bg') %in% an)){
    Ds <- asy('overlap_D_sig'); Db <- asy('overlap_D_bg')
    okd <- ok & is.finite(Ds) & is.finite(Db)
    nN <- colSums(ifelse(okd, N, 0))
    p <- (colSums(ifelse(okd, Ds, 0)) - 3 / 26 * colSums(ifelse(okd, Db, 0))) / nN
    km <- unname(ifelse(is.finite(p) & p > 0, nN / p, NA_real_))
  }
  frags <- unname(colSums(ifelse(keep, N, 0)))
  grp <- if(is.null(group)) rep('all', ncol(sbird_sce)) else as.character(cd[[group]])
  km_ratio <- rep(NA_real_, ncol(sbird_sce))
  for(gname in unique(grp)){
    i <- which(grp == gname)
    v <- km[i][is.finite(km[i]) & km[i] > 0 & frags[i] >= km_min_fragments]
    if(length(v) >= 5) km_ratio[i] <- km[i] / lowest_peak(v, bw = km_bw, min_rel_height = 0.25)
  }
  km_label <- as.character(cut(km_ratio, c(-Inf, km_breaks, Inf), labels = c('G1', 'between', 'S', 'G2', '>G2')))

  sbird_sce$wc_C <- wc_C
  sbird_sce$wc_E <- wc_E
  sbird_sce$wc_r <- r
  sbird_sce$wc_K <- K
  sbird_sce$wc_v <- K - Nw * Fv
  sbird_sce$wc_cells_per_well <- Nw
  sbird_sce$flat_share <- flat
  sbird_sce$km <- km
  sbird_sce$km_ratio <- km_ratio
  sbird_sce$km_label <- km_label
  sbird_sce
}

#' Noise of the read depth of each cell
#'
#' Noise of the read depth of each cell, from the fragment counts per bin (1.10.0). For a cell with
#' counts n_b and the pooled counts P_b of the other cells (its own counts left out), the extra-Poisson squared
#' coefficient of variation is
#' \deqn{depth\_cv2 = \frac{\sum_u \sum_{b \in u} n_b (n_b - 1)}{\sum_u (\sum_{b \in u} n_b P_b) \, n_u / P_u} - 1}
#' with one normaliser \eqn{n_u / P_u} per unit u (a chromosome, or a depth segment of the cell). Count noise
#' alone gives 0. The pooled profile takes out what all cells share (mappability, GC). What is left is the
#' variation of the recovery along the genome of this cell. In the 2026-11 checks it was per copy inside
#' chromosomes (depth_cv2 = tau / k), it was higher in cells with fewer fragments, and it is the amount by which
#' the expected overlap count E is too high. This function only measures it; no expectation is corrected.
#'
#' Only the autosomal bins of \code{overlap_bin_set} are used, without near-empty bins (as in
#' \code{overlap_hmm}). \code{unit = "chromosome"} is right for cells without copy-number changes inside
#' chromosomes; a change inside a chromosome that the other cells do not have raises the value.
#' \code{unit = "segment"} uses the runs of constant \code{segmented} depth of the cell inside each chromosome;
#' it takes such changes out, but the segmentation also follows a part of the noise, so the value is a lower
#' limit.
#'
#' @param sbird_sce songbird object with the assay \code{overlap_N} (or \code{counts})
#' @param unit "chromosome" or "segment" (needs the assay \code{segmented})
#' @param cells cells whose counts may make the pooled profile (logical, indices or column names); NULL = all
#'   cells. Of these, only the cells with at least \code{min_fragments} fragments in the bins used are pooled
#' @param assay the assay with the fragment counts per bin
#' @param min_fragments minimum number of fragments for a cell of the pool
#' @param min_bin_fraction near-empty bin threshold (as in \code{overlap_hmm})
#' @param min_unit_bins units with fewer bins are left out
#'
#' @return the songbird object with colData \code{depth_cv2}, \code{depth_index} (index of dispersion,
#'   1 + depth_cv2 x mean count per bin) and \code{depth_cv2_bins} (number of bins used); NA for a cell with
#'   fewer than 100 bins or without a pool
#' @export
depth_dispersion <- function(sbird_sce, unit = c('chromosome', 'segment'), cells = NULL,
                             assay = if('overlap_N' %in% SummarizedExperiment::assayNames(sbird_sce)) 'overlap_N' else 'counts',
                             min_fragments = 1e5, min_bin_fraction = 0.1, min_unit_bins = 10){
  unit <- match.arg(unit)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  if(!(assay %in% an)) stop('depth_dispersion needs the assay ', assay)
  if(unit == 'segment' && !('segmented' %in% an)) stop('unit = "segment" needs the assay segmented')
  idx <- hmm_rows(sbird_sce)
  if(length(idx) == 0) stop('no autosomal bins in overlap_bin_set')
  chr <- as.character(SummarizedExperiment::rowData(sbird_sce)$chr)[idx]
  N <- as.matrix(SummarizedExperiment::assay(sbird_sce, assay)[idx, , drop = FALSE])
  keep <- bin_mask(N, min_bin_fraction)
  N0 <- ifelse(keep, N, 0)
  in_pool <- cell_index(sbird_sce, cells) & colSums(N0, na.rm = TRUE) >= min_fragments
  pool <- rowSums(N0[, in_pool, drop = FALSE], na.rm = TRUE)
  seg <- if(unit == 'segment') as.matrix(SummarizedExperiment::assay(sbird_sce, 'segmented')[idx, , drop = FALSE]) else NULL
  chr_id <- match(chr, unique(chr))

  res <- vapply(seq_len(ncol(N)), function(j){
    P <- pool - if(in_pool[j]) N0[, j] else 0
    o <- keep[, j] & is.finite(P) & P > 0
    if(unit == 'segment') o <- o & is.finite(seg[, j])
    if(sum(o) < 100) return(c(NA_real_, NA_real_, sum(o)))
    n <- N[o, j]; P <- P[o]
    u <- chr_id[o]
    if(unit == 'segment'){
      s <- seg[o, j]
      u <- cumsum(c(TRUE, diff(s) != 0 | diff(u) != 0))
    }
    nb <- tabulate(u)
    ok <- nb[u] >= min_unit_bins
    if(sum(ok) < 100) return(c(NA_real_, NA_real_, sum(ok)))
    n <- n[ok]; P <- P[ok]; u <- u[ok]
    s1 <- sum(n * (n - 1))
    nP <- rowsum(n * P, u)[, 1]; nu <- rowsum(n, u)[, 1]; Pu <- rowsum(P, u)[, 1]
    cv2 <- s1 / sum(nP * nu / Pu) - 1
    c(cv2, 1 + cv2 * mean(n), length(n))
  }, numeric(3))
  sbird_sce$depth_cv2 <- res[1, ]
  sbird_sce$depth_index <- res[2, ]
  sbird_sce$depth_cv2_bins <- as.integer(res[3, ])
  sbird_sce
}

#' Proportion of poorly loaded Tn5 per cell
#'
#' \strong{Deprecated} in Songbird 1.21.0. It still works and gives the same result; see
#' \link{Songbird-deprecated}.
#' Descriptive estimate of the proportion of poorly loaded Tn5 per cell (1.11.0). No other function
#' uses its columns.
#'
#' A Tn5 complex that cuts one strand only (a "half-site") leaves two products of one DNA molecule that share
#' one end: the artefactual duplicates that \code{filter.bed} removes. \code{process.batch} counts them before
#' the filter (colData \code{dup_rate}: fragments that share a start or an end with a fragment of the same
#' orientation, minus the chance level from the opposite orientation, per fragment). A duplicate pair is seen
#' only when its second product is captured into the library and sequenced. With the capture fraction p of a
#' library molecule (from the same-molecule neighbours, as in \code{cell_overlap_summary}) and a capture
#' penalty e of a product with one template strand, the number of half-sites per full insertion is about
#' \deqn{tn5\_halfsite\_rate = dup\_rate / (p \, e^2)}
#' and the proportion of poorly loaded complexes is \code{tn5_halfsite_rate / (1 + tn5_halfsite_rate)}.
#'
#' Limits (2026-11 tests and assessment): the form is linear, so it is too low when half-sites are frequent
#' (the duplicate rate saturates); the factor e^2 assumes that ordinary fragments have two template strands,
#' and the estimate can be up to about 1.8 times too high if most have one; p and so the estimate change with
#' the sequencing depth of the library. Compare cells of similar depth, and read the value as an index.
#'
#' @param sbird_sce songbird object from \code{process.batch} 1.11.0 or later (colData \code{dup_rate}) with
#'   the adjacency assays \code{overlap_D_sig} and \code{overlap_D_bg}
#' @param capture_penalty e: chance that a one-template product is seen, relative to a two-template product
#'   (0.53 to 0.595 on two test chips, from the sizes of PCR families)
#' @param min_bin_fraction near-empty bin threshold (as in \code{overlap_hmm})
#'
#' @return the songbird object with colData \code{tn5_capture} (p), \code{tn5_halfsite_rate} and
#'   \code{tn5_poorly_loaded}; NA where the duplicate rate or p is missing or not positive
#' @export
tn5_loading <- function(sbird_sce, capture_penalty = 0.6, min_bin_fraction = 0.1){
  songbird_deprecated('tn5_loading')
  .tn5_loading(sbird_sce = sbird_sce, capture_penalty = capture_penalty, min_bin_fraction = min_bin_fraction)
}

# Internal copy of tn5_loading() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.tn5_loading <- function(sbird_sce, capture_penalty = 0.6, min_bin_fraction = 0.1){
  cd <- SummarizedExperiment::colData(sbird_sce)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  if(!('dup_rate' %in% names(cd))){
    stop('tn5_loading needs colData dup_rate: make the object with process.batch of Songbird 1.11.0 or later')
  }
  needed <- c('overlap_N', 'overlap_D_sig', 'overlap_D_bg')
  if(!all(needed %in% an)) stop('tn5_loading needs the assays ', paste(needed, collapse = ', '))
  if(!is.numeric(capture_penalty) || length(capture_penalty) != 1 || !is.finite(capture_penalty) ||
     capture_penalty <= 0 || capture_penalty > 1){
    stop('capture_penalty must be one number in (0, 1]')
  }
  idx <- hmm_rows(sbird_sce)
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N'); Ds <- asy('overlap_D_sig'); Db <- asy('overlap_D_bg')
  ok <- bin_mask(N, min_bin_fraction) & is.finite(Ds) & is.finite(Db)
  p <- (colSums(ifelse(ok, Ds, 0)) - 3 / 26 * colSums(ifelse(ok, Db, 0))) / colSums(ifelse(ok, N, 0))
  p[!is.finite(p) | p <= 0] <- NA_real_
  rate <- as.numeric(cd$dup_rate)
  rate[!is.finite(rate) | rate <= 0] <- NA_real_
  hs <- unname(rate / (p * capture_penalty^2))
  sbird_sce$tn5_capture <- unname(p)
  sbird_sce$tn5_halfsite_rate <- hs
  sbird_sce$tn5_poorly_loaded <- hs / (1 + hs)
  sbird_sce
}
