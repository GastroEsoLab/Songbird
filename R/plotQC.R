# QC plots: copy number from read depth, overlaps and same-molecule adjacencies on one axis, per cell.

# The ploidy that the QC plots show and order the cells by (1.15.0). Which estimate makes the calls is read from
# ploidy_method(), not from the columns that happen to exist.
# - The overlap HMM makes the calls (ploidy_method() "overlap"; or unknown, on an old or hand-built object) and
#   colData hmm_ploidy exists: hmm_ploidy with the source of the HMM (hmm_src()), labelled "HMM ploidy", as in
#   1.14.0.
# - Every other object: the ploidy that made the calls, call_ploidy(), with ploidy_source. This is so for the
#   default pipeline of 1.15.0, also when overlap_hmm ran after it (hmm_ploidy and hmm_source are then present,
#   but make no call), and when every cell of the default estimate is too shallow. The label is "ploidy", or
#   "ploidy (window)" after ploidy_correction(method = "window").
# Returns list(ploidy, source, label, has): has is FALSE when the object holds no ploidy column at all (the cells
# then keep their order).
plot_ploidy <- function(sbird_sce){
  cd <- SummarizedExperiment::colData(sbird_sce)
  method <- ploidy_method(sbird_sce)
  if(!is.null(cd$hmm_ploidy) && (is.na(method) || method %in% 'overlap')){
    return(list(ploidy = cd$hmm_ploidy, source = hmm_src(sbird_sce), label = 'HMM ploidy', has = TRUE))
  }
  cp <- call_ploidy(sbird_sce)
  list(ploidy = cp$ploidy, source = cp$source, label = if(method %in% 'window') 'ploidy (window)' else 'ploidy',
       has = !is.null(cd$corr.ploidy) || !is.null(cd$hmm_ploidy) || !is.null(cd$scale_ploidy))
}

# The ploidy of one cell as text for a subtitle, from the output of plot_ploidy(): "ploidy 2.04 (excess)".
# When copyCall did not take the calls of the cell from the estimate that the source names (colData copy_anchor
# differs: for example anchor = "peak", or a cell of the HMM that could not set a scale), the anchor is added:
# "ploidy 2.04 (excess; calls: peak)". A source without an estimate (too_shallow, no_estimate, pooled_ratio,
# above_range, window) names no anchor: there the text is added for every anchor but "none". Objects without
# copy_anchor (copyCall not run, or an older version) get no addition.
ploidy_text <- function(sbird_sce, pp, j){
  src <- as.character(pp$source[j])
  anc <- SummarizedExperiment::colData(sbird_sce)$copy_anchor
  anc <- if(is.null(anc)) NA_character_ else as.character(anc[j])
  expected <- if(src %in% c('excess', 'hmm')) src else 'none'
  calls <- if(!is.na(anc) && anc != expected) paste0('; calls: ', anc) else ''
  # "ploidy (window) 2.04 (window)" would say it twice
  label <- if(src %in% 'window') sub(' \\(window\\)$', '', pp$label) else pp$label
  sprintf('%s %.2f (%s%s)', label, pp$ploidy[j], src, calls)
}

# The adjacency constant mu' of each cell for the QC plots. With the block model (1.18.0; metadata ploidy_model
# "block") it is the scale of overlap_adjacency_qc (colData adjacency_scale: the median over the deep cells with
# status "ok", consistent with the calls); where that is absent or NA, and for every other object, the one of the
# X-Y line of adjacency_qc (colData adj_mu). On a test chip that line gave no scale for one sample and a scale
# 1.8 times too high (intercept 0.75 instead of g) for the other.
plot_adjacency_mu <- function(sbird_sce){
  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)
  mu <- if(is.null(cd$adj_mu)) rep(NA_real_, n) else as.numeric(cd$adj_mu)
  if(identical(S4Vectors::metadata(sbird_sce)$ploidy_model, 'block') && !is.null(cd$adjacency_scale)){
    s <- as.numeric(cd$adjacency_scale)
    mu <- ifelse(is.finite(s), s, mu)
  }
  mu
}

# Reads per copy of one cell from the new estimate (1.15.0): colData scale_rpcn, when copyCall took the calls of
# the cell from it (colData copy_anchor "excess"). On an object without copy_anchor (copyCall not run yet): for a
# cell whose ploidy_source is "excess". NA for every other cell (for example after copyCall(anchor = "peak"));
# the caller then uses another scale (call_rpcn).
excess_rpcn <- function(sbird_sce, j){
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(is.null(cd$scale_rpcn)) return(NA_real_)
  from_excess <- if(!is.null(cd$copy_anchor)) as.character(cd$copy_anchor[j]) %in% 'excess' else
    as.character(cd$ploidy_source[j]) %in% 'excess'
  if(isTRUE(from_excess) && is.finite(cd$scale_rpcn[j])) as.numeric(cd$scale_rpcn[j]) else NA_real_
}

# Reads per copy of one cell on the scale that made its calls, for the read depth in copies of the QC plots.
# seg, copy, hmm: the cell's values of the assays segmented, copy and hmm_cn over the bins that are drawn.
# - copy_anchor "none" (the cell has no call): NA. No copy numbers are drawn for a cell without a call, also when
#   the object holds HMM states for it.
# - copy_anchor "excess": colData scale_rpcn (excess_rpcn).
# - copy_anchor "hmm", or no copy_anchor (objects of 1.14.0 and earlier): the median of segmented / hmm_cn, as in
#   1.14.0; with fewer than 10 usable bins the median of segmented / copy.
# - copy_anchor "peak": the median of segmented / copy (the HMM states did not set the scale of these calls).
call_rpcn <- function(sbird_sce, j, seg, copy, hmm){
  anc <- SummarizedExperiment::colData(sbird_sce)$copy_anchor
  anc <- if(is.null(anc)) NA_character_ else as.character(anc[j])
  if(anc %in% 'none') return(NA_real_)
  rpcn <- excess_rpcn(sbird_sce, j)
  if(is.finite(rpcn)) return(rpcn)
  med <- function(k){
    ok <- is.finite(k) & k >= 1 & is.finite(seg) & seg > 1e-3
    if(sum(ok) >= 10) stats::median(seg[ok] / k[ok]) else NA_real_
  }
  r <- if(is.na(anc) || anc %in% 'hmm') med(hmm) else NA_real_
  if(is.finite(r)) r else med(copy)
}

#' cn_profile_data
#'
#' Per-bin copy-number estimates of one cell on the autosomes, in genome order, for \code{plot_cn_qc}.
#'
#' Reads the assays \code{reads}, \code{segmented}, \code{copy}, the overlap counts and, when present,
#' \code{hmm_cn}. Read depth is put on the scale that made the calls of the cell (colData \code{copy_anchor},
#' written by \code{copyCall}):
#' \itemize{
#'   \item "excess": colData \code{scale_rpcn};
#'   \item "hmm", or an object without \code{copy_anchor} (1.14.0 and earlier): the median of segmented / hmm_cn,
#'     or of segmented / copy when there are fewer than 10 usable HMM bins;
#'   \item "peak": the median of segmented / copy;
#'   \item "none" (a cell without a call): no scale. \code{depth_cn} is NA, also when the object holds HMM states
#'     for the cell.
#' }
#' The segments are the runs of the HMM states when the object has the assay \code{hmm_cn}. Without it they are
#' the runs of the delivered copy number (assay \code{copy}); a cell without a call then has no segments.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} and \code{copyCall}
#' @param j cell (column index)
#' @param window number of bins in the rolling overlap and adjacency estimates (within a chromosome)
#' @param g calibration factor for the overlap estimate
#' @param mu adjacency constant mu' (from \code{adjacency_qc}); NA skips the adjacency estimate
#' @param kmax upper limit of the copy-number axis values
#' @param expectation 'panel' or 'mask' expected counts
#' @param A,f the excess A and the foreign DNA f (copies) of the cell for the overlap estimate: with both 0 the
#'   copies are 1 / (1 - r); else the rate is inverted through the block model, r = 1 - (1 - A) k / (k + f)^2
#'
#' @return a list: \code{bins} (data.table with x, chr, depth_cn, copy, hmm, overlap_roll, adjacency_roll),
#'   \code{segments} (segments with their state and their continuous overlap copy number), \code{rpcn},
#'   \code{state_source} ("hmm" or "copy": what the segments are runs of) and \code{copy_source} ("hmm" when the
#'   copy call of the cell was anchored on the HMM states, else "copy"; it sets the legend label of the call)
#' @noRd
cn_profile_data <- function(sbird_sce, j, window = 21L, g = 1, mu = NA_real_, kmax = 12, expectation = 'panel',
                            A = 0, f = 0){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- sub('^chr', '', as.character(rd$chr))
  auto <- which(chr %in% as.character(1:22))
  an <- SummarizedExperiment::assayNames(sbird_sce)
  col <- function(a) if(a %in% an) SummarizedExperiment::assay(sbird_sce, a)[auto, j] else rep(NA_real_, length(auto))
  d <- data.table(chr = factor(chr[auto], levels = as.character(1:22)),
                  set = rd$overlap_bin_set[auto] %in% TRUE, L = (rd$end - rd$start + 1)[auto],
                  C = col('overlap_C'), E = col(paste0('overlap_E_', expectation)), N = col('overlap_N'),
                  Ds = col('overlap_D_sig'), Db = col('overlap_D_bg'), hmm = col('hmm_cn'),
                  reads = col('reads'), seg = col('segmented'), copy = col('copy'))
  d[, x := .I]
  d[, ok := set & is.finite(E) & E > 0 & is.finite(C)]
  state_source <- if('hmm_cn' %in% an) 'hmm' else 'copy'

  # scale read depth to copies as copyCall did for this cell (call_rpcn): scale_rpcn, the HMM states or the copy
  # calls; NA for a cell without a call
  rpcn <- call_rpcn(sbird_sce, j, seg = d$seg, copy = d$copy, hmm = d$hmm)
  d[, depth_cn := reads / rpcn]
  # 1.21.1: a bin that QDNAseq filtered has no corrected depth (stored as 0): NA, as in the copy calls
  fl <- filtered_bins(sbird_sce)
  if(!is.null(fl)) d[fl[auto, j], depth_cn := NA_real_]
  # were the calls of this cell anchored on the HMM states? copy_anchor says so; objects without it (1.14.0 and
  # earlier) anchored on hmm_cn whenever the overlap HMM made the calls
  anc <- SummarizedExperiment::colData(sbird_sce)$copy_anchor
  method <- ploidy_method(sbird_sce)
  copy_source <- if(!is.null(anc)){
    if(as.character(anc[j]) %in% 'hmm') 'hmm' else 'copy'
  }else if(state_source == 'hmm' && (is.na(method) || method %in% 'overlap')) 'hmm' else 'copy'

  # copies from an overlap rate in g units: 1 / (1 - r); with the block model (1.18.0) the inverse of
  # r = 1 - (1 - A) k / (k + f)^2 with the A and the foreign DNA f of the cell
  to_k <- if(A == 0 && f == 0){
    function(r) ifelse(is.finite(r), ifelse(r >= (kmax - 1) / kmax, kmax, 1 / (1 - pmax(r, 0))), NA_real_)
  }else{
    function(r) ifelse(is.finite(r), block_inv_k(pmax(r, 0), A, f, kmax), NA_real_)
  }
  roll_sum <- function(v, lo, hi){ cs <- c(0, cumsum(v)); cs[hi + 1] - cs[lo] }
  d[, `:=`(overlap_roll = NA_real_, adjacency_roll = NA_real_)]
  for(ch in levels(d$chr)){
    idx <- d[chr == ch & ok == TRUE, which = TRUE]
    n <- length(idx)
    if(n < 5) next
    h <- window %/% 2
    lo <- pmax(1L, seq_len(n) - h); hi <- pmin(n, seq_len(n) + h)
    short <- (hi - lo + 1) < ceiling(0.7 * window)
    r <- roll_sum(d$C[idx], lo, hi) / (g * roll_sum(d$E[idx], lo, hi))
    v <- to_k(r); v[short] <- NA_real_
    set(d, i = idx, j = 'overlap_roll', value = v)
    if(is.finite(mu)){
      s2 <- d$N[idx] * (d$N[idx] - 1) / d$L[idx]
      dex <- d$Ds[idx] - 3 / 26 * d$Db[idx]
      num <- roll_sum(ifelse(is.finite(s2), s2, 0), lo, hi)
      den <- roll_sum(ifelse(is.finite(dex), dex, 0), lo, hi)
      k <- ifelse(den > 0, pmin(kmax, mu * num / den), kmax)
      k[short] <- NA_real_
      set(d, i = idx, j = 'adjacency_roll', value = k)
    }
  }

  # segments: runs of the HMM states; without the assay hmm_cn (1.15.0 default), runs of the delivered copy number
  d[, state := if(state_source == 'hmm') hmm else copy]
  s <- d[ok == TRUE & is.finite(state)]
  s[, run := rleid(chr, state)]
  # (a cell without states, as a cell without a call, has no segments: min and max of nothing would warn)
  quiet <- if(nrow(s)) identity else suppressWarnings
  segs <- quiet(s[, .(chr = chr[1], x0 = min(x), x1 = max(x), bins = .N, state = state[1],
                      overlap_cn = to_k(sum(C) / (g * sum(E)))), by = run])
  d[, state := NULL]
  list(bins = d, segments = segs, rpcn = rpcn, state_source = state_source, copy_source = copy_source)
}

#' plot_cn_profile
#'
#' Draws one cell of \code{plot_cn_qc}. With \code{prof$state_source} "hmm" (the object has the assay
#' \code{hmm_cn}) the figure shows the HMM state and the overlap copy number per HMM segment, as in 1.14.0.
#' With "copy" there is no HMM line, and the segments are those of the copy call. The legend names the copy call
#' "copy call (read depth)" when it was anchored on the HMM states (\code{prof$copy_source} "hmm", as in 1.14.0),
#' and "copy call" otherwise, for example on an object with both estimates whose calls are those of the default
#' estimate.
#'
#' @param prof output of \code{cn_profile_data}
#' @param title,subtitle plot titles
#'
#' @return a ggplot object
#' @noRd
plot_cn_profile <- function(prof, title, subtitle = NULL){
  d <- prof$bins
  s <- prof$segments
  with_hmm <- !identical(prof$state_source, 'copy')
  brk <- d[, .(end = max(x), mid = (min(x) + max(x)) / 2), by = chr]
  ymax <- max(6, min(14, ceiling(stats::quantile(c(d$depth_cn, d$overlap_roll, d$adjacency_roll), 0.99, na.rm = TRUE)) + 1))
  if(!is.finite(ymax)) ymax <- 6                               # a cell without any estimate: an empty panel
  # the label of the copy call: "(read depth)" only when the call was anchored on the HMM states (a profile list
  # without copy_source, from an older version, is read as before: by the presence of the HMM states)
  hmm_call <- if(is.null(prof$copy_source)) with_hmm else identical(prof$copy_source, 'hmm')
  lab_copy <- if(hmm_call) 'copy call (read depth)' else 'copy call'
  lab_seg <- if(with_hmm) 'overlap, per HMM segment' else 'overlap, per copy-call segment'
  cols <- c('read depth (corrected)' = 'grey55', stats::setNames('black', lab_copy),
            if(with_hmm) c('overlap HMM state' = '#d7301f'),
            'overlap, rolling' = '#2b8cbe', stats::setNames('#fd8d3c', lab_seg), 'adjacency, rolling' = '#31a354')
  p <- ggplot2::ggplot(d, ggplot2::aes(x = x)) +
    ggplot2::geom_vline(xintercept = brk$end[-nrow(brk)] + 0.5, colour = 'grey85', linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(y = depth_cn, colour = 'read depth (corrected)'), size = 0.25, alpha = 0.5, na.rm = TRUE)
  if(with_hmm){
    p <- p + ggplot2::geom_line(ggplot2::aes(y = hmm, group = chr, colour = 'overlap HMM state'), linewidth = 1.6, alpha = 0.45, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_line(ggplot2::aes(y = copy, group = chr, colour = lab_copy), linewidth = 0.35, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = overlap_roll, group = chr, colour = 'overlap, rolling'), linewidth = 0.5, na.rm = TRUE)
  if(any(is.finite(d$adjacency_roll))){
    p <- p + ggplot2::geom_line(ggplot2::aes(y = adjacency_roll, group = chr, colour = 'adjacency, rolling'),
                                linewidth = 0.5, na.rm = TRUE)
  }
  if(nrow(s) > 0){
    p <- p + ggplot2::geom_segment(data = s, ggplot2::aes(x = x0, xend = x1, y = overlap_cn, yend = overlap_cn,
                                                          colour = lab_seg),
                                   linewidth = 1.1, inherit.aes = FALSE, na.rm = TRUE)
  }
  p + ggplot2::scale_colour_manual(NULL, values = cols, breaks = names(cols)) +
    ggplot2::scale_x_continuous(NULL, breaks = brk$mid, labels = brk$chr, expand = c(0.005, 0)) +
    ggplot2::scale_y_continuous('copy number', breaks = 0:ymax) +
    ggplot2::coord_cartesian(ylim = c(0, ymax)) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank(),
                   legend.position = 'bottom', axis.text.x = ggplot2::element_text(size = 6)) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1, override.aes = list(size = 2, linewidth = 1)))
}

#' qc_page_note
#'
#' Extra subtitle lines of a \code{plot_cn_qc} page: the per-cell results of the QC modules, for those present in
#' colData (parts whose columns are missing, or whose values are NA, are left out). The 1.9.0 results form their
#' own line, above the 1.8.0 line, so that neither runs off the page:
#' \itemize{
#'   \item overall verdict: \code{qc_overall} with \code{qc_overall_flags} (\code{qc_overall}); left out when
#'     \code{qc_overall} is NA;
#'   \item offset: \code{F_cell} +- \code{F_cell_se} with \code{F_status} (\code{cell_offset_F}); only the
#'     status when \code{F_cell} is NA;
#'   \item excess of the default estimate (1.15.0): \code{A_cell} +- \code{A_cell_se} with \code{A_status}
#'     (\code{cell_excess_A}); only the status when \code{A_cell} is NA;
#'   \item unidentified bins: \code{hmm_unidentified_frac} in \% (\code{overlap_hmm}).
#' }
#' 1.8.0 line:
#' \itemize{
#'   \item QC: \code{qc_class} and \code{qc_flags} (\code{cell_qc_score});
#'   \item S phase: \code{s_phase} (yes / no / not called; "uncalibrated" when \code{s_uncalibrated}), with
#'     \code{s_rt_slope} as \% per SD of replication timing, \code{s_rt_t} and \code{s_power};
#'   \item contamination: \code{contam_line} and \code{contam_local} in \%, with \code{contam_scale};
#'   \item prior: \code{ploidy_prior}, the call (\code{ploidy_call}) or class (\code{ploidy_class}),
#'     \code{ploidy_posterior}, and \code{dna_content} with \code{dna_content_lo} - \code{dna_content_hi}.
#' }
#' Without the 1.9.0 columns the note is the same as in 1.8.0.
#'
#' @param cd colData as a data.frame
#' @param j cell index
#'
#' @return a character string: the 1.9.0 line and the 1.8.0 line, separated by a newline when both are present
#'   ('' when none of the columns exist)
#' @noRd
qc_page_note <- function(cd, j){
  has <- function(v) !is.null(cd[[v]]) && length(cd[[v]]) >= j
  get <- function(v) if(has(v)) cd[[v]][j] else NA
  parts <- character(0)
  if(has('qc_class')){
    fl <- get('qc_flags')
    parts <- c(parts, sprintf('QC %s%s', ifelse(is.na(get('qc_class')), 'NA', get('qc_class')),
                              if(!is.na(fl) && nzchar(fl)) paste0(' (', gsub(';', ', ', fl), ')') else ''))
  }
  if(has('s_phase') || has('s_uncalibrated')){
    s <- get('s_phase')
    state <- if(isTRUE(get('s_uncalibrated'))) 'uncalibrated (multi-cell well)' else if(is.na(s)) 'not called' else if(isTRUE(s)) 'yes' else 'no'
    sl <- get('s_rt_slope'); tt <- get('s_rt_t'); pw <- get('s_power')
    parts <- c(parts, sprintf('S phase %s%s%s', state,
                              if(is.finite(sl) && is.finite(tt)) sprintf(' (slope %+.1f%%/SD, t %.1f)', 100 * sl, tt) else '',
                              if(!is.na(pw)) sprintf(', power %s', pw) else ''))
  }
  if(has('contam_line')){
    ln <- get('contam_line'); lc <- get('contam_local'); sc <- get('contam_scale')
    if(is.finite(ln)) parts <- c(parts, sprintf('contamination %.2f%%%s%s', 100 * ln,
                                                if(is.finite(lc)) sprintf(' (local %.2f%%)', 100 * lc) else '',
                                                if(!is.na(sc) && sc %in% 'twin_share') ' [twin share, lower bound]' else ''))
  }
  if(has('ploidy_class') || has('dna_content')){
    pr <- get('ploidy_prior'); call <- get('ploidy_call'); cls <- get('ploidy_class'); po <- get('ploidy_posterior')
    v <- get('dna_content'); lo <- get('dna_content_lo'); hi <- get('dna_content_hi')
    what <- if(is.finite(call)) sprintf('call %d', as.integer(call)) else sprintf('class %s', ifelse(is.na(cls), 'NA', cls))
    parts <- c(parts, sprintf('prior %s: %s%s%s', ifelse(is.na(pr), 'NA', pr), what,
                              if(is.finite(po)) sprintf(' (posterior %.2f)', po) else '',
                              if(is.finite(v)) sprintf(', DNA content %.2f%s', v,
                                                       if(is.finite(lo) && is.finite(hi)) sprintf(' [%.2f, %.2f]', lo, hi) else '') else ''))
  }
  old <- paste(parts, collapse = '; ')

  # 1.9.0: overall verdict, per-cell offset F, unidentified HMM bins
  new <- character(0)
  if(has('qc_overall')){
    ov <- get('qc_overall'); ofl <- get('qc_overall_flags')
    if(!is.na(ov)) new <- c(new, sprintf('overall %s%s', ov,
                                         if(!is.na(ofl) && nzchar(ofl)) paste0(' (', gsub(';', ', ', ofl), ')') else ''))
  }
  if(has('F_cell')){
    Fc <- get('F_cell'); se <- get('F_cell_se'); st <- get('F_status')
    if(is.finite(Fc)){
      new <- c(new, sprintf('F_cell %.3f%s%s', Fc, if(is.finite(se)) sprintf(' +- %.3f', se) else '',
                            if(!is.na(st)) sprintf(' (%s)', st) else ''))
    }else if(!is.na(st)){
      new <- c(new, sprintf('F_cell %s', st))
    }
  }
  # 1.15.0: the excess A of the default estimate (cell_excess_A), written as F_cell is
  if(has('A_cell')){
    Ac <- get('A_cell'); se <- get('A_cell_se'); st <- get('A_status')
    if(is.finite(Ac)){
      new <- c(new, sprintf('A_cell %.3f%s%s', Ac, if(is.finite(se)) sprintf(' +- %.3f', se) else '',
                            if(!is.na(st)) sprintf(' (%s)', st) else ''))
    }else if(!is.na(st)){
      new <- c(new, sprintf('A_cell %s', st))
    }
  }
  if(has('hmm_unidentified_frac')){
    u <- get('hmm_unidentified_frac')
    if(is.finite(u)) new <- c(new, sprintf('unidentified bins %.1f%%', 100 * u))
  }
  if(!length(new)) return(old)
  new <- paste(new, collapse = '; ')
  if(nzchar(old)) paste0(new, '\n', old) else new
}

#' plot_cn_qc
#'
#' Writes a PDF to check the copy-number calls cell by cell.
#'
#' The first pages summarise the run: each cell's ploidy against its mean copy call over the autosomes (when the
#' object has a ploidy and the assay \code{copy}), and, after \code{adjacency_qc} (or \code{overlap_qc}), the
#' overlap ratio X against the same-molecule adjacency Y with the fitted line and the cells flagged by
#' \code{qc_adjacency} as crosses. Then one page per cell shows three copy-number estimates on one axis, along
#' the autosomes:
#' \itemize{
#'   \item read depth: corrected reads per bin (assay \code{reads}) in copies, on the scale that made the calls of
#'     the cell, and the final copy call (assay \code{copy});
#'   \item overlaps: the rate r = sum C / (g sum E) over \code{window} bins within each chromosome, turned into
#'     copies, and the same per segment (runs of the copy call, or of the HMM states when the object has the assay
#'     \code{hmm_cn});
#'   \item adjacency: rolling mu' * sum N(N-1)/L / sum(D_sig - 3/26 D_bg), i.e. 1/H, drawn only when the cell has a
#'     scale mu'.
#' }
#' Rolling windows with fewer than 70\% of \code{window} usable bins are left out; overlap and adjacency values
#' are clipped at 12 copies.
#'
#' Default pipeline (block model, \code{metadata()$ploidy_model} "block"): the ploidy shown is \code{corr.ploidy}
#' (pages say, for example, "ploidy 2.04 (excess)"), the depth scale is colData \code{scale_rpcn}, and the overlap
#' rate is turned into copies through r = 1 - (1 - A) k / (k + f)^2, with A the constant of the cell's dispense
#' block (\code{block_A}) and f the cell's foreign DNA (\code{f_ambient + f_hopping}). Cells without these terms
#' (no call) use 1 / (1 - r). The adjacency scale mu' is colData \code{adjacency_scale} of
#' \code{overlap_adjacency_qc}, or \code{adj_mu} of \code{adjacency_qc} where that is missing. A subtitle line
#' gives the block, A, the ambient amount (\code{block_phi}), the hopped share (\code{block_h}), f and
#' \code{scale_lead}.
#'
#' Other estimates: after \code{ploidy_correction(method = "excess")} the overlap line uses 1 / (1 - r), with no
#' excess term A, so it reads a little above the copy call. When the overlap HMM makes the calls
#' (\code{method = "overlap"}) the pages say "HMM ploidy", the depth scale is the median of segmented / hmm_cn,
#' and the copy call is named "copy call (read depth)". After \code{method = "window"} the summary page says
#' "ploidy (window)". An overlap HMM run as a second opinion (\code{overlap_hmm} after the default estimate) does
#' not change the ploidy shown; its states are drawn when the assay \code{hmm_cn} exists.
#'
#' The pages follow what \code{copyCall} did for each cell (colData \code{copy_anchor}). When the calls of a cell
#' do not come from the estimate that its source names, the page says so, for example
#' "ploidy 2.04 (excess; calls: peak)" after \code{copyCall(anchor = "peak")}; the depth scale is then the median
#' of segmented / copy. A cell without a call (\code{copy_anchor} "none") has no copy line and no read depth in
#' copies, also when the object holds HMM states for it.
#'
#' The overall level of read depth matches the estimate that set the scale by construction; the comparison is
#' about segment levels and shapes. The overlap and adjacency estimates are independent of read depth and of each
#' other.
#'
#' The subtitle also lists the QC flags that are TRUE for the cell (\code{qc_top_state}, \code{qc_karyotype},
#' \code{qc_missing_chromosome}, \code{qc_depth_vs_hmm}, \code{qc_shallow}, \code{qc_above_range},
#' \code{qc_adjacency}, \code{qc_low_depth}, \code{qc_overlap_adjacency}) and, when present, two lines of
#' per-cell results: the overall verdict with its flags (\code{qc_overall}), the offset F (\code{cell_offset_F}),
#' the excess A with its SE and status (\code{A_cell}, \code{A_status}) and the share of unidentified HMM bins;
#' then the QC class (\code{cell_qc_score}), the S-phase call (\code{sphase_score}), the contamination shares
#' (\code{add_contamination}) and the whole-cell call with the prior used (\code{ploidy_call}). Parts whose
#' columns are missing or NA are left out.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} and \code{copyCall}; \code{cell_cycle_label},
#'   \code{overlap_adjacency_qc} (block model), \code{adjacency_qc} or \code{overlap_qc}, and the QC functions add
#'   information if run
#' @param file path of the PDF to write
#' @param cells cells to plot (logical, indices or column names); NULL = all
#' @param window number of bins in the rolling estimates
#' @param order TRUE orders the cells by cycle label (G1, S, between, G2, >G2) and by the ploidy that made the
#'   calls; FALSE keeps their order
#' @param width,height page size in inches
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- process.batch(bedpes = bedpes, genome = "hg38")
#' sbird_sce <- ploidy_correction(sbird_sce, g = g)
#' sbird_sce <- copyCall(sbird_sce)
#' sbird_sce <- overlap_adjacency_qc(sbird_sce)
#' sbird_sce <- qc_overall(sbird_sce)
#' plot_cn_qc(sbird_sce, "cn_qc.pdf")
#' plot_cn_qc(sbird_sce, "cn_qc_failed.pdf", cells = which(sbird_sce$qc_overall == "fail"))
#' }
#' @export
plot_cn_qc <- function(sbird_sce, file, cells = NULL, window = 21L, order = TRUE, width = 11, height = 3.8){
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  n <- ncol(sbird_sce)
  ids <- if(!is.null(colnames(sbird_sce))) colnames(sbird_sce) else paste0('cell_', seq_len(n))
  pick <- which(cell_index(sbird_sce, cells))
  val <- function(v, j, default = NA) if(!is.null(cd[[v]]) && length(cd[[v]]) >= j) cd[[v]][j] else default
  # the ploidy that made the calls (1.15.0); hmm_ploidy, as in 1.14.0, when the overlap HMM makes the calls
  pp <- plot_ploidy(sbird_sce)
  old <- pp$label == 'HMM ploidy'
  if(order && pp$has){
    lab <- if(!is.null(cd$cycle_label)) factor(cd$cycle_label, levels = cycle_levels) else NA
    pick <- pick[base::order(lab[pick], pp$ploidy[pick], na.last = TRUE)]
  }
  qc_cols <- intersect(c('qc_top_state', 'qc_karyotype', 'qc_missing_chromosome', 'qc_depth_vs_hmm', 'qc_shallow',
                         'qc_above_range', 'qc_adjacency', 'qc_low_depth', 'qc_overlap_adjacency'), names(cd))
  block_model <- identical(S4Vectors::metadata(sbird_sce)$ploidy_model, 'block')

  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)

  # summary page
  if(pp$has && 'copy' %in% SummarizedExperiment::assayNames(sbird_sce)){
    rd <- SummarizedExperiment::rowData(sbird_sce)
    auto <- sub('^chr', '', as.character(rd$chr)) %in% as.character(1:22)
    # colour: the cycle label; without it the status of the new estimate (1.15.0), when the calls come from it
    colour_by <- if(!is.null(cd$cycle_label)) 'cycle label' else if(!old && !is.null(cd$A_status)) 'A status' else 'cycle label'
    sm <- data.frame(hmm = pp$ploidy, copy = colMeans(SummarizedExperiment::assay(sbird_sce, 'copy')[auto, , drop = FALSE], na.rm = TRUE),
                     label = if(!is.null(cd$cycle_label)) cd$cycle_label else if(colour_by == 'A status') as.character(cd$A_status) else 'all')
    print(ggplot2::ggplot(sm[is.finite(sm$hmm), ], ggplot2::aes(hmm, copy, colour = label)) +
            ggplot2::geom_abline(linetype = 2, colour = 'grey60') + ggplot2::geom_point(size = 1.2) +
            ggplot2::labs(x = if(old) 'HMM ploidy (overlaps)' else if(pp$label != 'ploidy') pp$label else
                            'ploidy (the estimate that made the calls)',
                          y = if(old) 'mean copy call (read depth)' else 'mean copy call', colour = colour_by,
                          title = if(old) 'Overlap HMM ploidy vs read-depth copy calls' else 'Ploidy vs mean copy call (autosomes)') +
            ggplot2::theme_bw(base_size = 9))
  }
  if(!is.null(cd$adj_X) && any(is.finite(cd$adj_X))){
    xy <- data.frame(X = cd$adj_X, Y = cd$adj_Y, g = cd$adj_g, mu = cd$adj_mu,
                     flagged = cd$qc_adjacency %in% TRUE,
                     label = if(!is.null(cd$cycle_label)) cd$cycle_label else 'all')
    xy <- xy[is.finite(xy$X) & is.finite(xy$Y), ]
    ln <- unique(xy[is.finite(xy$g) & is.finite(xy$mu), c('g', 'mu')])
    p <- ggplot2::ggplot(xy, ggplot2::aes(Y, X)) +
      ggplot2::geom_point(ggplot2::aes(colour = label, shape = flagged), size = 1.4) +
      ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4)) +
      ggplot2::labs(x = 'Y: same-molecule neighbours (excess per N(N-1)/L)', y = 'X: overlap ratio sum C / sum E',
                    colour = 'cycle label', shape = 'flagged',
                    title = 'Overlaps vs same-molecule adjacency (adjacency_qc)',
                    subtitle = if(nrow(ln)) sprintf('fitted line: g = %.3f, mu\' = %.1f, R^2 = %.2f', ln$g[1], ln$mu[1],
                                                   stats::na.omit(cd$adj_r2)[1]) else 'no line fitted') +
      ggplot2::theme_bw(base_size = 9)
    if(nrow(ln)) p <- p + ggplot2::geom_abline(intercept = ln$g, slope = -ln$g / ln$mu, linetype = 2, colour = 'grey40')
    print(p)
  }

  mu_all <- plot_adjacency_mu(sbird_sce)
  for(j in pick){
    g <- val('overlap_g', j, 1); if(!is.finite(g)) g <- 1
    mu <- mu_all[j]
    # 1.18.0, block model: the overlap copies use the A and the foreign DNA of the cell; the adjacency scale is
    # that of overlap_adjacency_qc (plot_adjacency_mu)
    A_j <- 0; f_j <- 0; block_note <- ''
    f_fit <- val('f_ambient', j, NA_real_) + val('f_hopping', j, NA_real_)
    # only a cell with a fit has its foreign DNA; a cell without a call keeps the plain 1 / (1 - r)
    if(block_model && is.finite(val('block_A', j, NA_real_)) && is.finite(f_fit)){
      A_j <- val('block_A', j, 0)
      f_j <- f_fit
      block_note <- sprintf('\nblock %s: A %.3f, ambient %.3f copies, hopped share %.3f; foreign DNA f %.2f copies; lead over the next scale %.1f',
                            val('block_id', j), A_j, val('block_phi', j, NA_real_), val('block_h', j, NA_real_), f_j,
                            val('scale_lead', j, NA_real_))
    }
    prof <- cn_profile_data(sbird_sce, j, window = window, g = g, mu = mu, A = A_j, f = f_j)
    failed <- qc_cols[vapply(qc_cols, function(q) isTRUE(cd[[q]][j]), logical(1))]
    sub <- sprintf('%s, copy mean %.2f, cycle %s, g = %.3f%s%s',
                   ploidy_text(sbird_sce, pp, j), mean(prof$bins$copy, na.rm = TRUE),
                   val('cycle_label', j), g, if(is.finite(mu)) sprintf(', mu\' = %.1f', mu) else '',
                   if(length(failed)) paste0('; QC: ', paste(sub('^qc_', '', failed), collapse = ', ')) else '')
    sub <- paste0(sub, block_note)
    note <- qc_page_note(cd, j)
    if(nzchar(note)) sub <- paste0(sub, '\n', note)
    print(plot_cn_profile(prof, ids[j], sub))
  }
  invisible(file)
}
