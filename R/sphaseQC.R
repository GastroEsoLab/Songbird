# S-phase scorer (1.8.0): replication-timing (RT) slope of read depth, with the sign of the overlap rate C/E as a
# second channel, a two-pass reference and a split-half rotation null.

#' bin_rt_track
#'
#' Bins a replication-timing (RT) track onto the bins of a songbird object, as the RT proxy of
#' \code{sphase_score}. Steps, over the HMM bins (autosomal \code{overlap_bin_set}):
#' \enumerate{
#'   \item each bin gets the mean of the track positions inside its [start, end] (per cell-type column; several
#'     columns are then averaged, e.g. the two lines of a mix);
#'   \item a running median over \code{smooth_bins} bins within each chromosome;
#'   \item if \code{residualise}, the residuals of a linear fit on poly(gc, 3) + poly(mappability, 2) (rowData
#'     \code{gc} and \code{mappability}), so that the proxy carries no GC or mappability signal;
#'   \item scaling to SD 1 (centred too when not residualised).
#' }
#' High values are early replication. Chromosome names are compared without a leading "chr", so "chr1" and "1"
#' match. A track with start and end columns is placed at the interval midpoints. No track is bundled with the
#' package. The tests of the scorer used the 4DN Repli-seq loess track (50 kb windows at a 5 kb step) with the
#' column of the matching cell line (hTERT: RPE, HEK: HEK293, PBMC: GM12878; mixes: the mean of both lines).
#' The result is the \code{rt} input of \code{sphase_score}, an optional step of the default pipeline (before
#' \code{ploidy_correction}, which leaves the flagged cells out of the block constants).
#'
#' @param sbird_sce songbird object (rowData \code{chr}, \code{start}, \code{end}, \code{overlap_bin_set}, and
#'   \code{gc} and \code{mappability} when \code{residualise})
#' @param track a data.frame with columns \code{chr} and \code{pos} (or \code{chr}, \code{start} and \code{end})
#'   plus one numeric column per cell type, or the path to an .rds file holding such a data.frame or a list with
#'   element \code{track}
#' @param cell_type one or more cell-type column names of \code{track}; the prefix "rt." may be left out (e.g.
#'   "RPE" for column "rt.RPE"). Several columns are averaged
#' @param smooth_bins width of the running median in bins (odd; 1 = no smoothing)
#' @param residualise remove GC and mappability effects by linear regression
#'
#' @return a numeric vector along all rows of \code{sbird_sce}: the RT proxy (SD 1, high = early) on the HMM
#'   bins and NA elsewhere. Store it with \code{rowData(sbird_sce)$rt_proxy <- ...} to pass its name to
#'   \code{sphase_score}.
#'
#' @examples
#' \dontrun{
#' bedpes <- list.files("individualBams", pattern = "bedpe", full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = "hg38")
#' track <- readRDS("repliseq_track.rds")   # chr, pos and one column per cell type, e.g. rt.RPE
#' rt <- bin_rt_track(sbird_sce, track, cell_type = "RPE")
#' SummarizedExperiment::rowData(sbird_sce)$rt_proxy <- rt
#' }
#' @export
bin_rt_track <- function(sbird_sce, track, cell_type, smooth_bins = 9L, residualise = TRUE){
  if(is.character(track) && length(track) == 1){
    if(!file.exists(track)) stop('bin_rt_track: track file not found: ', track)
    track <- readRDS(track)
  }
  if(is.list(track) && !is.data.frame(track) && !is.null(track$track)) track <- track$track
  if(!is.data.frame(track)) stop('bin_rt_track: track must be a data.frame, or an .rds file holding one (or a list with $track)')
  track <- as.data.frame(track)
  if(!('chr' %in% names(track))) stop('bin_rt_track: track needs a chr column')
  if('pos' %in% names(track)){
    pos <- as.numeric(track$pos)
  }else if(all(c('start', 'end') %in% names(track))){
    pos <- (as.numeric(track$start) + as.numeric(track$end)) / 2
  }else{
    stop('bin_rt_track: track needs a pos column, or start and end columns')
  }
  if(missing(cell_type) || !length(cell_type)) stop('bin_rt_track: cell_type is missing')
  cols <- vapply(cell_type, function(ct){
    if(ct %in% names(track)) return(ct)
    if(paste0('rt.', ct) %in% names(track)) return(paste0('rt.', ct))
    stop('bin_rt_track: no track column "', ct, '" or "rt.', ct, '"; available: ',
         paste(setdiff(names(track), c('chr', 'pos', 'start', 'end')), collapse = ', '))
  }, character(1), USE.NAMES = FALSE)
  cols <- unique(cols)
  smooth_bins <- as.integer(smooth_bins)
  if(smooth_bins > 1 && smooth_bins %% 2 == 0) stop('bin_rt_track: smooth_bins must be odd')

  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(is.null(rd$start) || is.null(rd$end)) stop('bin_rt_track: rowData needs start and end')
  idx <- hmm_rows(sbird_sce)
  if(!length(idx)) stop('bin_rt_track: no HMM bins (autosomal overlap_bin_set)')
  bin_chr <- sub('^chr', '', as.character(rd$chr[idx]), ignore.case = TRUE)

  # mean of the track positions inside each bin, per column (non-equi join), then the mean over columns
  tr <- data.table::data.table(chr = sub('^chr', '', as.character(track$chr), ignore.case = TRUE), pos = pos)
  for(cl in cols) data.table::set(tr, j = cl, value = as.numeric(track[[cl]]))
  co <- data.table::data.table(chr = bin_chr, start = as.numeric(rd$start[idx]), end = as.numeric(rd$end[idx]))
  m <- tr[co, on = c('chr', 'pos>=start', 'pos<=end'), lapply(.SD, mean, na.rm = TRUE), by = .EACHI,
          .SDcols = cols]
  v <- rowMeans(as.matrix(m[, cols, with = FALSE]), na.rm = TRUE)
  v[!is.finite(v)] <- NA_real_
  if(sum(is.finite(v)) == 0) stop('bin_rt_track: no track position falls inside the HMM bins (check chromosome names and genome)')

  v <- sphase_smooth(v, bin_chr, smooth_bins)
  if(residualise){
    if(is.null(rd$gc) || is.null(rd$mappability)) stop('bin_rt_track: residualise = TRUE needs rowData gc and mappability')
    v <- sphase_resid_cov(v, as.numeric(rd$gc[idx]), as.numeric(rd$mappability[idx]))
    v <- v / stats::sd(v, na.rm = TRUE)
  }else{
    v <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
  }
  out <- rep(NA_real_, nrow(sbird_sce))
  out[idx] <- v
  out
}

# running median of width k (odd) within each chromosome over the finite values
sphase_smooth <- function(v, chr, k){
  if(k <= 1) return(v)
  out <- v
  for(ch in unique(chr)){
    i <- which(chr == ch & is.finite(v))
    if(length(i) >= k) out[i] <- stats::runmed(v[i], k, endrule = 'constant')
  }
  out
}

# residuals of v on poly(gc, 3) + poly(map, 2); a covariate with too few distinct values
# gets a lower degree or is left out
sphase_resid_cov <- function(v, gc, map){
  ok <- is.finite(v) & is.finite(gc) & is.finite(map)
  if(sum(ok) <= 100) stop('bin_rt_track: 100 or fewer bins with a track value, gc and mappability; cannot residualise')
  dg <- min(3L, length(unique(gc[ok])) - 1L)
  dm <- min(2L, length(unique(map[ok])) - 1L)
  X <- cbind(if(dg >= 1) stats::poly(gc[ok], dg) else NULL, if(dm >= 1) stats::poly(map[ok], dm) else NULL)
  r <- rep(NA_real_, length(v))
  r[ok] <- if(is.null(X)) v[ok] - mean(v[ok]) else stats::residuals(stats::lm(v[ok] ~ X))
  r
}

# circular shift of a vector by k positions
sphase_rotate <- function(v, k){
  n <- length(v)
  v[((seq_len(n) - 1 + k) %% n) + 1]
}

# per-bin median over the columns
sphase_median_ref <- function(P, cols){
  if(!length(cols)) return(rep(NA_real_, nrow(P)))
  apply(P[, cols, drop = FALSE], 1, stats::median, na.rm = TRUE)
}

# bins x cells: near-empty mask plus the modal-level mask: bins whose segmented level
# is within +-dev of the cell's median level; cells with fewer than 100 bins with segmented > 0 keep okn
sphase_keep <- function(S, okn, dev){
  keep <- okn
  for(j in seq_len(ncol(S))){
    sg <- S[, j]
    os <- okn[, j] & is.finite(sg) & sg > 0
    if(sum(os) < 100) next
    lev <- stats::median(sg[os])
    keep[, j] <- okn[, j] & is.finite(sg) & abs(sg / lev - 1) <= dev
  }
  keep
}

# quasi-Poisson log-link fit; slope and t of column 2 of X, as summary.glm gives them (NA if rank-deficient)
sphase_qp <- function(y, X, offset){
  if(length(y) <= ncol(X)) return(c(NA_real_, NA_real_))
  fit <- tryCatch(suppressWarnings(stats::glm.fit(X, y, offset = offset, family = stats::quasipoisson())),
                  error = function(e) NULL)
  if(is.null(fit) || fit$rank < ncol(X) || fit$df.residual < 1) return(c(NA_real_, NA_real_))
  w <- fit$weights
  disp <- sum((w * fit$residuals^2)[w > 0]) / fit$df.residual
  p1 <- seq_len(fit$rank)
  covu <- chol2inv(fit$qr$qr[p1, p1, drop = FALSE])
  b <- unname(fit$coefficients[fit$qr$pivot[p1]])
  se <- sqrt(diag(covu) * disp)
  c(b[2], b[2] / se[2])
}

# the decision rule, with the thresholds as arguments
sphase_rule <- function(b_dep, t_dep, b_ce, t99, slope_min, t_floor, ce_check){
  r <- is.finite(b_dep) & b_dep > slope_min & t_dep > max(t99, t_floor)
  if(ce_check) r <- r & is.finite(b_ce) & b_ce > 0
  r
}

# per-cell value on the K scale for the lowest-mode reference: wc_K, else the ploidy of the cell (1.15.0: the
# ploidy that made the calls, fallback_ploidy; hmm_ploidy on an object of the overlap HMM alone, as before), else
# the pooled 1/(1 - sum C / sum E) (uncalibrated) over the masked HMM bins
sphase_k_like <- function(sbird_sce, cells, okn, C, E){
  cd <- SummarizedExperiment::colData(sbird_sce)
  if('wc_K' %in% names(cd)){
    v <- suppressWarnings(as.numeric(cd[['wc_K']]))
    if(any(is.finite(v[cells]) & v[cells] > 0)) return(list(k = v, source = 'wc_K'))
  }
  fb <- fallback_ploidy(sbird_sce)
  if(any(is.finite(fb$ploidy[cells]) & fb$ploidy[cells] > 0)) return(list(k = fb$ploidy, source = fb$source))
  ok <- okn & is.finite(C) & is.finite(E) & E > 0
  r <- colSums(ifelse(ok, C, 0)) / colSums(ifelse(ok, E, 0))
  list(k = unname(ifelse(is.finite(r) & r < 1, 1 / (1 - r), NA_real_)), source = 'pooled_ratio')
}

#' sphase_score
#'
#' Flags cells in S phase from the replication-timing (RT) slope of their read depth. Per group (e.g. one
#' experiment: one chemistry, cell line and chip), on the HMM bins (autosomal \code{overlap_bin_set}):
#' \itemize{
#'   \item \strong{Mask per cell.} Bins with fragments n >= 0.1 x the cell's median and, if the
#'     \code{segmented} assay exists, a segmented level within \code{mask_dev} of the cell's median level (this
#'     drops copy-number-changed segments; cells with fewer than 100 bins with segmented > 0 keep all bins).
#'     Fits need \code{min_bins} bins.
#'   \item \strong{Depth channel.} Quasi-Poisson fit n ~ rt + gc + gc^2 with offset log(ref x N), where N is the
#'     cell's fragments in the HMM bins, ref the reference share of fragments per bin, and gc standardised GC.
#'     The rt coefficient (\code{s_rt_slope}) is the log depth change per SD of RT (0.015 = 1.5\%/SD).
#'   \item \strong{Overlap channel.} The same fit of the overlap count C with offset log(E_panel)
#'     (\code{s_ce_slope}). In a replicating cell early regions have more copies, so both depth and the overlap
#'     rate rise; a depth artefact moves depth only.
#'   \item \strong{Reference.} Pass 1: the per-bin median fragment share of all scored cells. Pass 2
#'     (\code{"two_pass"}): the same without the cells flagged in pass 1 (slope > \code{slope_min} and t >
#'     \code{t_floor}). \code{"lowest_mode"}: the cells not flagged in pass 1 whose K-like value is within 10\%
#'     of the lowest clear peak of the group (a peak of the density of the log2 values at least 0.25 times the
#'     highest). K-like is colData \code{wc_K} (\code{cell_overlap_summary}) if present; else the ploidy that
#'     made the copy calls (\code{corr.ploidy} of the cells whose \code{ploidy_source} is "excess", "hmm" or
#'     "window", or \code{hmm_ploidy} when the overlap HMM makes the calls); else the uncalibrated pooled ratio
#'     1/(1 - sum C / sum E). In the order of the default pipeline (\code{sphase_score} before
#'     \code{ploidy_correction}) no ploidy exists yet, so it is \code{wc_K} or the pooled ratio. With fewer than
#'     10 such cells it falls back to two_pass with a warning. The all-cell reference tilts when S cells are
#'     common; lowest_mode is untested on real data. The metadata column \code{low_mode_tilt} shows that tilt
#'     under two_pass (\code{ref_tilt} does not).
#'   \item \strong{Null.} Each cell not flagged in pass 1 is refitted \code{n_rot} times with the RT proxy
#'     shifted circularly by a random number of bins worth at least \code{min_shift_bp}. Rotations of the first
#'     half (A) set the threshold t99, the \code{t_quantile} quantile of the null t (with an \code{n_boot}
#'     bootstrap 95\% CI); the second half (B) estimates the false-positive rates at that threshold.
#'   \item \strong{Calls} (cells with at least \code{min_fragments} fragments in the HMM bins):
#'     \code{s_phase} (full rule) = slope > \code{slope_min} and t > max(t99, \code{t_floor}) and, if
#'     \code{ce_check}, C/E slope > 0; \code{s_phase_depth} (depth only, more sensitive, more false flags) =
#'     slope > \code{slope_min} and t > t99.
#' }
#' The calls are calibrated for single-cell wells only: wells with another number of cells
#' (\code{s_uncalibrated}) keep their slopes but get NA calls (multi-cell wells were flagged at 20-32\% in
#' tests). S is a cell state, not a quality failure. In tests with an external RT track: held-out null false
#' positives 0.44-0.49\% (full rule); sensitivity against full-depth calls 82/62/50\% at 4e5/2e5/1e5
#' fragments (\code{s_power}: "ok" >= 4e5, "low" 1e5-4e5). Known limits: a GC tilt confined to some plate rows
#' passes the rotation null (PBMC: 3.1\% flags); aneuploid lines get more flags (HEK G1 9/96); late-S cells have
#' small slopes and are missed.
#'
#' In the default pipeline the step is optional and runs before \code{ploidy_correction}. \code{s_phase} is read,
#' among others, by the block model (flagged cells are left out of the block constants), by
#' \code{overlap_adjacency_qc} (flagged cells are not reference cells), by \code{leiden_clones} (flagged cells are
#' kept out of the clone cores), by \code{cell_cycle_label} (method "replication": the only source of the label
#' "S"), by \code{cell_qc_score} and by \code{qc_overall} (warning \code{S_phase}).
#'
#' @param sbird_sce songbird object with assays \code{overlap_N}, \code{overlap_C}, \code{overlap_E_panel}
#'   (and \code{segmented} for the modal-level mask), rowData \code{chr}, \code{start}, \code{end}, \code{gc},
#'   \code{overlap_bin_set}
#' @param rt the RT proxy: a numeric vector along all rows (from \code{bin_rt_track}; high = early) or the name
#'   of a rowData column holding it
#' @param group NULL (all cells together) or a colData column name; reference, null and threshold are computed
#'   per group. Cells with an NA group are not scored
#' @param cells_per_well cells per well: a number, one per cell, or a colData column name. Only wells with
#'   exactly 1 cell get calls; any other count (more than 1, 0 or NA) is \code{s_uncalibrated}, and NA counts give a
#'   warning
#' @param reference "two_pass" (default) or "lowest_mode" (see above)
#' @param min_fragments minimum fragments in the HMM bins for a cell to be scored (and to enter the reference
#'   and the null)
#' @param slope_min minimum depth slope (log depth per SD of RT)
#' @param t_floor minimum t of the full rule, and the t of the pass-1 flags
#' @param t_quantile quantile of the null t used as threshold
#' @param ce_check require a positive C/E slope in the full rule
#' @param n_rot number of rotations per null cell (split into halves A and B)
#' @param min_shift_bp minimum rotation, in bp (converted to bins with the median bin size of the HMM bins; at
#'   least 1 bin, so the unrotated proxy never enters the null). If the HMM bins are too few for \code{n_rot}
#'   such shifts, shifts of nb/4 to 3nb/4 bins are used with a warning
#' @param mask_dev modal-level tolerance of the mask
#' @param min_bins minimum number of bins for a fit
#' @param power_breaks fragment counts below which \code{s_power} is NA, and below which it is "low"
#' @param n_boot bootstrap replicates for the CI of t99
#' @param seed random seed of the rotations and the bootstrap; \code{set.seed(seed)} is called for each group, so
#'   a group gets the same result whether it is scored alone or with others (this changes the global random
#'   number state)
#' @param n_cpu number of cores for the fits (\code{parallel::mclapply}; 1 on Windows); results do not depend on it
#'
#' @return the songbird object with colData \code{s_rt_slope}, \code{s_rt_t}, \code{s_ce_slope},
#'   \code{s_ce_t} (pass-2 fits; NA for cells not scored), \code{s_t99} (the group's threshold),
#'   \code{s_phase}, \code{s_phase_depth} (TRUE / FALSE; NA for cells not scored, cells whose fit failed, and
#'   \code{s_uncalibrated} cells), \code{s_power} ("ok", "low" or NA), \code{s_ref} (cell in the pass-2
#'   reference set) and \code{s_uncalibrated} (TRUE unless the well holds exactly one cell); and
#'   \code{metadata(sbird_sce)$sphase}, a data.frame with one row per group: \code{group}, \code{reference}
#'   (the reference used: "two_pass", "lowest_mode" or "two_pass_fallback"), \code{ref_k_source} (source of the
#'   K-like value: "wc_K", "corr.ploidy", "hmm_ploidy", "scale_ploidy" or "pooled_ratio"), \code{n_cells}
#'   (cells in the group), \code{n_scored} (cells with at least \code{min_fragments}), \code{n_ref} (cells in
#'   the pass-2 reference), \code{n_null_cells} (cells not flagged in pass 1, refitted for the null), \code{t99},
#'   \code{t99_lo} and \code{t99_hi} (the threshold and its bootstrap 95\% CI), \code{fp_full} and
#'   \code{fp_depth} (false-positive rates of the two rules in null half B),
#'   \code{ref_tilt} (median \code{s_rt_slope} of the scored cells not flagged by the full rule; with two_pass
#'   these are mostly the reference's own cells, so it stays near 0 even when S cells tilt the reference and does
#'   not detect that case), \code{low_mode_tilt} (median \code{s_rt_slope} of the scored cells whose K-like value
#'   is within 10\% of its lowest clear peak, flagged or not; NA with fewer than 10 such cells. Under two_pass it
#'   is not computed from the reference's own cells: a clearly negative value means that the reference leans
#'   early, i.e. carries S cells, and that lowest_mode may be the better reference), \code{ce_base_rate} (share
#'   of the cells of \code{ref_tilt} with a positive C/E slope) and \code{n_bins} (HMM bins with a finite RT
#'   proxy and GC). The arguments are kept in \code{attr(, "params")} of that data.frame.
#'
#' @examples
#' \dontrun{
#' sbird_sce <- process.batch(bedpes = bedpes, genome = "hg38")
#' rt <- bin_rt_track(sbird_sce, readRDS("repliseq_track.rds"), cell_type = "RPE")
#' sbird_sce <- sphase_score(sbird_sce, rt, cells_per_well = 1)
#' table(sbird_sce$s_phase, useNA = "ifany")
#' # then ploidy_correction(sbird_sce, g = g) leaves the flagged cells out of the block constants
#' }
#' @export
sphase_score <- function(sbird_sce, rt, group = NULL, cells_per_well = 1, reference = c('two_pass', 'lowest_mode'),
                         min_fragments = 2e5, slope_min = 0.015, t_floor = 3, t_quantile = 0.99, ce_check = TRUE,
                         n_rot = 20L, min_shift_bp = 2e8, mask_dev = 0.2, min_bins = 200L,
                         power_breaks = c(1e5, 4e5), n_boot = 300L, seed = 1L, n_cpu = 1L){
  reference <- match.arg(reference)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('overlap_N', 'overlap_C', 'overlap_E_panel')
  if(!all(needed %in% an)) stop('sphase_score needs the assays ', paste(needed, collapse = ', '),
                                ' (process.batch with overlap = TRUE)')
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(is.null(rd$gc) || is.null(rd$start) || is.null(rd$end)) stop('sphase_score needs rowData gc, start and end')
  if(is.character(rt) && length(rt) == 1){
    if(!(rt %in% names(rd))) stop('sphase_score: rt "', rt, '" is not a rowData column')
    rt <- rd[[rt]]
  }
  rt <- as.numeric(rt)
  if(length(rt) != nrow(sbird_sce)) stop('sphase_score: rt must have one value per row (bin) of sbird_sce, or name a rowData column')
  if(length(power_breaks) != 2) stop('sphase_score: power_breaks must have two values')
  n_rot <- as.integer(n_rot)
  if(length(n_rot) != 1 || is.na(n_rot) || n_rot < 2) stop('sphase_score: n_rot must be at least 2')
  if(length(min_shift_bp) != 1 || !is.finite(min_shift_bp) || min_shift_bp < 0)
    stop('sphase_score: min_shift_bp must be a single number >= 0')
  if(.Platform$OS.type == 'windows') n_cpu <- 1L

  n <- ncol(sbird_sce)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!is.null(group) && !(group %in% names(cd))) stop('sphase_score: group "', group, '" is not a colData column')
  if(is.character(cells_per_well) && length(cells_per_well) == 1 && !(cells_per_well %in% names(cd)))
    stop('sphase_score: cells_per_well "', cells_per_well, '" is not a colData column')
  Nw <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')
  if(anyNA(Nw)) warning('sphase_score: cells_per_well is NA for ', sum(is.na(Nw)),
                        ' cell(s); they are treated as uncalibrated (s_phase NA)')
  uncal <- !(Nw %in% 1)
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])

  idx <- hmm_rows(sbird_sce)
  nb <- length(idx)
  if(nb < min_bins) stop('sphase_score: only ', nb, ' HMM bins (autosomal overlap_bin_set); min_bins = ', min_bins)
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N'); C <- asy('overlap_C'); E <- asy('overlap_E_panel')
  rtv <- rt[idx]
  gc <- as.numeric(rd$gc[idx])
  gcc <- (gc - mean(gc, na.rm = TRUE)) / stats::sd(gc, na.rm = TRUE)
  frags <- unname(colSums(N, na.rm = TRUE))
  P <- sweep(N, 2, pmax(frags, 1), '/')
  okn <- bin_mask(N, 0.1)
  keep <- if('segmented' %in% an) sphase_keep(asy('segmented'), okn, mask_dev) else okn
  n_bins <- sum(is.finite(rtv) & is.finite(gcc))

  # rotation range: at least min_shift_bp (and at least 1 bin, never the identity) from both ends of the bin vector
  bin_size <- stats::median(as.numeric(rd$end[idx]) - as.numeric(rd$start[idx]) + 1, na.rm = TRUE)
  if(!is.finite(bin_size) || bin_size <= 0)
    stop('sphase_score: no valid bin size from rowData start and end of the HMM bins')
  lo <- as.integer(min(nb, max(1, ceiling(min_shift_bp / bin_size))))
  hi <- nb - lo
  if(hi - lo + 1 < n_rot){
    lo <- max(1L, as.integer(floor(nb / 4)))
    hi <- nb - lo
    warning(sprintf('sphase_score: %d HMM bins of %.0f bp are too few for shifts of >= %.3g bp; shifts of %d-%d bins used',
                    nb, bin_size, min_shift_bp, lo, hi))
    if(hi - lo + 1 < n_rot) stop('sphase_score: too few HMM bins for ', n_rot, ' distinct rotations')
  }

  # one cell's fits against a reference, with the proxy rotated by rot bins
  fit_one <- function(j, ref, rot = 0L){
    x <- if(rot) sphase_rotate(rtv, rot) else rtv
    nn <- N[, j]
    ok <- keep[, j] & is.finite(nn) & is.finite(ref) & ref > 0 & is.finite(x) & is.finite(gcc)
    out <- c(b_dep = NA_real_, t_dep = NA_real_, b_ce = NA_real_, t_ce = NA_real_)
    if(sum(ok) < min_bins) return(out)
    X <- cbind(1, x[ok], gcc[ok], gcc[ok]^2)
    out[c('b_dep', 't_dep')] <- sphase_qp(nn[ok], X, log(ref[ok] * frags[j]))
    cc <- C[, j]; ee <- E[, j]
    ok2 <- ok & is.finite(cc) & is.finite(ee) & ee > 0
    X2 <- cbind(1, x[ok2], gcc[ok2], gcc[ok2]^2)
    out[c('b_ce', 't_ce')] <- sphase_qp(cc[ok2], X2, log(ee[ok2]))
    out
  }
  run <- function(X, FUN){
    out <- if(n_cpu > 1) parallel::mclapply(X, FUN, mc.cores = n_cpu) else lapply(X, FUN)
    bad <- vapply(out, function(o) is.null(o) || inherits(o, 'try-error'), logical(1))
    if(any(bad)) stop('sphase_score: ', sum(bad), ' fit job(s) failed in the parallel workers')
    out
  }
  fit_many <- function(cols, ref){
    res <- run(cols, function(j) fit_one(j, ref))
    m <- do.call(rbind, res)
    if(is.null(m)) m <- matrix(NA_real_, 0, 4, dimnames = list(NULL, c('b_dep', 't_dep', 'b_ce', 't_ce')))
    m
  }

  # K-like value per cell: the lowest_mode reference and the low_mode_tilt diagnostic
  kl <- sphase_k_like(sbird_sce, which(frags >= min_fragments), okn, C, E)

  res <- matrix(NA_real_, n, 4, dimnames = list(NULL, c('b_dep', 't_dep', 'b_ce', 't_ce')))
  t99_cell <- rep(NA_real_, n)
  s_full <- s_depth <- rep(NA, n)
  s_ref <- rep(FALSE, n)
  meta <- list()
  for(gname in unique(grp[!is.na(grp)])){
    in_g <- which(grp == gname)
    ids <- in_g[frags[in_g] >= min_fragments]
    row <- data.frame(group = gname, reference = NA_character_, ref_k_source = NA_character_,
                      n_cells = length(in_g), n_scored = length(ids), n_ref = 0L, n_null_cells = 0L,
                      t99 = NA_real_, t99_lo = NA_real_, t99_hi = NA_real_, fp_full = NA_real_, fp_depth = NA_real_,
                      ref_tilt = NA_real_, low_mode_tilt = NA_real_, ce_base_rate = NA_real_, n_bins = n_bins,
                      stringsAsFactors = FALSE)
    if(!length(ids)){
      warning('sphase_score: group ', gname, ' has no cell with >= ', min_fragments, ' fragments; not scored')
      meta[[length(meta) + 1]] <- row
      next
    }
    if(length(ids) < 10) warning('sphase_score: group ', gname, ' has only ', length(ids),
                                 ' scored cells; the reference and the null are unreliable')

    # pass 1: all scored cells; cells flagged here leave the reference and the null
    f1 <- fit_many(ids, sphase_median_ref(P, ids))
    non_s <- ids[(!(f1[, 'b_dep'] > slope_min & f1[, 't_dep'] > t_floor)) %in% TRUE]
    # the lowest K-like mode of the group's scored cells (within 10% of lowest_peak), flagged or not
    row$ref_k_source <- kl$source
    kv <- kl$k
    cand <- ids[is.finite(kv[ids]) & kv[ids] > 0]
    low_ids <- integer(0)
    if(length(cand)){
      pk <- lowest_peak(kv[cand])
      low_ids <- cand[(abs(kv[cand] / pk - 1) <= 0.1) %in% TRUE]
    }
    ref_ids <- non_s
    ref_used <- 'two_pass'
    if(reference == 'lowest_mode'){
      ref_used <- 'lowest_mode'
      lm_ids <- non_s[non_s %in% low_ids]
      if(length(lm_ids) < 10){
        warning('sphase_score: group ', gname, ': only ', length(lm_ids),
                ' cells in the lowest mode; two_pass reference used instead')
        ref_used <- 'two_pass_fallback'
      }else{
        ref_ids <- lm_ids
      }
    }
    row$reference <- ref_used
    row$n_ref <- length(ref_ids)
    row$n_null_cells <- length(non_s)
    s_ref[ref_ids] <- TRUE
    if(!length(ref_ids)){
      warning('sphase_score: group ', gname, ': every scored cell was flagged in pass 1; no reference, not scored')
      meta[[length(meta) + 1]] <- row
      next
    }

    # pass 2
    ref2 <- sphase_median_ref(P, ref_ids)
    f2 <- fit_many(ids, ref2)
    res[ids, ] <- f2
    # tilt of the lowest-mode cells against this reference (not circular under two_pass, unlike ref_tilt)
    lt <- low_ids[is.finite(res[low_ids, 'b_dep'])]
    row$low_mode_tilt <- if(length(lt) >= 10) stats::median(res[lt, 'b_dep']) else NA_real_

    # null: n_rot rotations per non-flagged cell, split halves
    set.seed(seed)
    ks <- lapply(non_s, function(j) lo - 1L + sample.int(hi - lo + 1L, n_rot))
    nul <- run(seq_along(non_s), function(q) do.call(rbind, lapply(ks[[q]], function(k) fit_one(non_s[q], ref2, k))))
    half <- rep(rep(c('A', 'B'), c(n_rot %/% 2, n_rot - n_rot %/% 2)), length(non_s))
    nul <- do.call(rbind, nul)
    tA <- nul[half == 'A', 't_dep']
    if(sum(is.finite(tA)) == 0){
      warning('sphase_score: group ', gname, ': no finite null fit; calls are NA')
    }else{
      t99 <- stats::quantile(tA, t_quantile, na.rm = TRUE, names = FALSE)
      boot <- if(n_boot > 0) replicate(n_boot, stats::quantile(tA[sample.int(length(tA), replace = TRUE)],
                                                               t_quantile, na.rm = TRUE, names = FALSE)) else NA_real_
      ci <- stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
      B <- nul[half == 'B', , drop = FALSE]
      row$t99 <- t99
      row$t99_lo <- ci[1]
      row$t99_hi <- ci[2]
      row$fp_full <- mean(sphase_rule(B[, 'b_dep'], B[, 't_dep'], B[, 'b_ce'], t99, slope_min, t_floor, ce_check),
                          na.rm = TRUE)
      row$fp_depth <- mean(B[, 'b_dep'] > slope_min & B[, 't_dep'] > t99, na.rm = TRUE)
      t99_cell[in_g] <- t99

      full <- sphase_rule(f2[, 'b_dep'], f2[, 't_dep'], f2[, 'b_ce'], t99, slope_min, t_floor, ce_check) %in% TRUE
      dep <- (is.finite(f2[, 'b_dep']) & f2[, 'b_dep'] > slope_min & f2[, 't_dep'] > t99) %in% TRUE
      fitted <- is.finite(f2[, 'b_dep'])
      s_full[ids] <- ifelse(fitted, full, NA)
      s_depth[ids] <- ifelse(fitted, dep, NA)
      nf <- fitted & !full
      row$ref_tilt <- if(any(nf)) stats::median(f2[nf, 'b_dep']) else NA_real_
      ce_ok <- nf & is.finite(f2[, 'b_ce'])
      row$ce_base_rate <- if(any(ce_ok)) mean(f2[ce_ok, 'b_ce'] > 0) else NA_real_
    }
    meta[[length(meta) + 1]] <- row
  }
  s_full[uncal] <- NA
  s_depth[uncal] <- NA

  sbird_sce$s_rt_slope <- unname(res[, 'b_dep'])
  sbird_sce$s_rt_t <- unname(res[, 't_dep'])
  sbird_sce$s_ce_slope <- unname(res[, 'b_ce'])
  sbird_sce$s_ce_t <- unname(res[, 't_ce'])
  sbird_sce$s_t99 <- t99_cell
  sbird_sce$s_phase <- as.logical(s_full)
  sbird_sce$s_phase_depth <- as.logical(s_depth)
  sbird_sce$s_power <- ifelse(frags < power_breaks[1], NA_character_, ifelse(frags < power_breaks[2], 'low', 'ok'))
  sbird_sce$s_ref <- s_ref
  sbird_sce$s_uncalibrated <- uncal

  md <- do.call(rbind, meta)
  if(is.null(md)) md <- data.frame()
  attr(md, 'params') <- list(reference = reference, min_fragments = min_fragments, slope_min = slope_min,
                             t_floor = t_floor, t_quantile = t_quantile, ce_check = ce_check, n_rot = n_rot,
                             min_shift_bp = min_shift_bp, shift_bins = c(lo, hi), mask_dev = mask_dev,
                             min_bins = min_bins, power_breaks = power_breaks, n_boot = n_boot, seed = seed)
  meta_all <- S4Vectors::metadata(sbird_sce)
  meta_all$sphase <- md
  S4Vectors::metadata(sbird_sce) <- meta_all
  sbird_sce
}
