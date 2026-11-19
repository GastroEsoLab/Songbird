# QC plots: copy number from read depth, overlaps and same-molecule adjacencies on one axis, per cell.

#' cn_profile_data
#'
#' Per-bin copy-number estimates of one cell on the autosomes, in genome order, for \code{plot_cn_qc}.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction(method = "overlap")} and \code{copyCall}
#' @param j cell (column index)
#' @param window number of bins in the rolling overlap and adjacency estimates (within a chromosome)
#' @param g calibration factor for the overlap estimate
#' @param mu adjacency constant mu' (from \code{adjacency_qc}); NA skips the adjacency estimate
#' @param kmax upper limit of the copy-number axis values
#' @param expectation 'panel' or 'mask' expected counts
#'
#' @return a list: \code{bins} (data.table with x, chr, depth_cn, copy, hmm, overlap_roll, adjacency_roll) and
#'   \code{segments} (HMM segments with their continuous overlap copy number), and \code{rpcn}
cn_profile_data <- function(sbird_sce, j, window = 21L, g = 1, mu = NA_real_, kmax = 12, expectation = 'panel'){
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

  # scale read depth to copies as copyCall does (anchor on hmm_cn, else on the copy calls)
  a <- d[is.finite(hmm) & hmm >= 1 & is.finite(seg) & seg > 1e-3]
  rpcn <- if(nrow(a) >= 10) stats::median(a$seg / a$hmm) else {
    b <- d[is.finite(copy) & copy >= 1 & is.finite(seg) & seg > 1e-3]
    if(nrow(b) >= 10) stats::median(b$seg / b$copy) else NA_real_
  }
  d[, depth_cn := reads / rpcn]

  to_k <- function(r) ifelse(is.finite(r), ifelse(r >= (kmax - 1) / kmax, kmax, 1 / (1 - pmax(r, 0))), NA_real_)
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

  s <- d[ok == TRUE & is.finite(hmm)]
  s[, run := rleid(chr, hmm)]
  segs <- s[, .(chr = chr[1], x0 = min(x), x1 = max(x), bins = .N, state = hmm[1],
                overlap_cn = to_k(sum(C) / (g * sum(E)))), by = run]
  list(bins = d, segments = segs, rpcn = rpcn)
}

#' plot_cn_profile
#'
#' @param prof output of \code{cn_profile_data}
#' @param title,subtitle plot titles
#'
#' @return a ggplot object
plot_cn_profile <- function(prof, title, subtitle = NULL){
  d <- prof$bins
  s <- prof$segments
  brk <- d[, .(end = max(x), mid = (min(x) + max(x)) / 2), by = chr]
  ymax <- max(6, min(14, ceiling(stats::quantile(c(d$depth_cn, d$overlap_roll, d$adjacency_roll), 0.99, na.rm = TRUE)) + 1))
  cols <- c('read depth (corrected)' = 'grey55', 'copy call (read depth)' = 'black', 'overlap HMM state' = '#d7301f',
            'overlap, rolling' = '#2b8cbe', 'overlap, per HMM segment' = '#fd8d3c', 'adjacency, rolling' = '#31a354')
  p <- ggplot2::ggplot(d, ggplot2::aes(x = x)) +
    ggplot2::geom_vline(xintercept = brk$end[-nrow(brk)] + 0.5, colour = 'grey85', linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(y = depth_cn, colour = 'read depth (corrected)'), size = 0.25, alpha = 0.5, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = hmm, group = chr, colour = 'overlap HMM state'), linewidth = 1.6, alpha = 0.45, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = copy, group = chr, colour = 'copy call (read depth)'), linewidth = 0.35, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = overlap_roll, group = chr, colour = 'overlap, rolling'), linewidth = 0.5, na.rm = TRUE)
  if(any(is.finite(d$adjacency_roll))){
    p <- p + ggplot2::geom_line(ggplot2::aes(y = adjacency_roll, group = chr, colour = 'adjacency, rolling'),
                                linewidth = 0.5, na.rm = TRUE)
  }
  if(nrow(s) > 0){
    p <- p + ggplot2::geom_segment(data = s, ggplot2::aes(x = x0, xend = x1, y = overlap_cn, yend = overlap_cn,
                                                          colour = 'overlap, per HMM segment'),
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
#' Writes a PDF to check the copy-number calls cell by cell. Page 1 summarises the run: each cell's HMM ploidy
#' against its mean copy call, and (after \code{adjacency_qc}) the overlap ratio X against the same-molecule
#' adjacency Y with the fitted line, highlighting flagged cells. Then one page per cell shows three
#' copy-number estimates on one axis, along the autosomes:
#' \itemize{
#'   \item read depth: GC/mappability-corrected reads per bin in copies (the \code{copyCall} scale: median of
#'     segmented / hmm_cn), and the final copy call;
#'   \item overlaps: rolling 1/(1 - sum C / (g sum E)) over \code{window} bins within each chromosome, the HMM
#'     state, and the continuous value per HMM segment;
#'   \item adjacency: rolling mu' * sum N(N-1)/L / sum(D_sig - 3/26 D_bg), i.e. 1/H, with the group's mu' from
#'     \code{adjacency_qc} (only if it was fitted).
#' }
#' The overall level of read depth matches the overlap HMM by construction; the comparison is about segment
#' levels and shapes. The overlap and adjacency estimates are independent of read depth and of each other.
#' When the 1.8.0 per-cell results are present, a second subtitle line shows them (\code{qc_page_note}): the QC
#' class and its reasons (\code{cell_qc_score}), the S-phase call (\code{sphase_score}), the contamination shares
#' (\code{add_contamination}) and the whole-cell call with the prior used (\code{ploidy_call}). The 1.9.0
#' results, when present, get a line of their own above it: the overall verdict with its flags
#' (\code{qc_overall}), the per-cell offset F with its SE and status (\code{cell_offset_F}) and the share of HMM
#' bins above the identified states (\code{hmm_unidentified_frac}).
#'
#' @param sbird_sce songbird object after \code{ploidy_correction(method = "overlap")} and \code{copyCall};
#'   \code{cell_cycle_label}, \code{overlap_qc} and \code{adjacency_qc} add information if run
#' @param file path of the PDF to write
#' @param cells cells to plot (logical, indices or column names); NULL = all
#' @param window number of bins in the rolling estimates
#' @param order TRUE orders the cells by cycle label and HMM ploidy; FALSE keeps their order
#' @param width,height page size in inches
#'
#' @return \code{file}, invisibly
#' @export
plot_cn_qc <- function(sbird_sce, file, cells = NULL, window = 21L, order = TRUE, width = 11, height = 3.8){
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  n <- ncol(sbird_sce)
  ids <- if(!is.null(colnames(sbird_sce))) colnames(sbird_sce) else paste0('cell_', seq_len(n))
  pick <- which(cell_index(sbird_sce, cells))
  val <- function(v, j, default = NA) if(!is.null(cd[[v]]) && length(cd[[v]]) >= j) cd[[v]][j] else default
  if(order && !is.null(cd$hmm_ploidy)){
    lab <- if(!is.null(cd$cycle_label)) factor(cd$cycle_label, levels = c('G1', 'S', 'G2', '>G2')) else NA
    pick <- pick[base::order(lab[pick], cd$hmm_ploidy[pick], na.last = TRUE)]
  }
  qc_cols <- intersect(c('qc_top_state', 'qc_karyotype', 'qc_missing_chromosome', 'qc_depth_vs_hmm', 'qc_shallow',
                         'qc_above_range', 'qc_adjacency'), names(cd))

  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)

  # summary page
  if(!is.null(cd$hmm_ploidy) && 'copy' %in% SummarizedExperiment::assayNames(sbird_sce)){
    rd <- SummarizedExperiment::rowData(sbird_sce)
    auto <- sub('^chr', '', as.character(rd$chr)) %in% as.character(1:22)
    sm <- data.frame(hmm = cd$hmm_ploidy, copy = colMeans(SummarizedExperiment::assay(sbird_sce, 'copy')[auto, , drop = FALSE], na.rm = TRUE),
                     label = if(!is.null(cd$cycle_label)) cd$cycle_label else 'all')
    print(ggplot2::ggplot(sm[is.finite(sm$hmm), ], ggplot2::aes(hmm, copy, colour = label)) +
            ggplot2::geom_abline(linetype = 2, colour = 'grey60') + ggplot2::geom_point(size = 1.2) +
            ggplot2::labs(x = 'HMM ploidy (overlaps)', y = 'mean copy call (read depth)', colour = 'cycle label',
                          title = 'Overlap HMM ploidy vs read-depth copy calls') +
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

  for(j in pick){
    g <- val('overlap_g', j, 1); if(!is.finite(g)) g <- 1
    mu <- val('adj_mu', j, NA_real_)
    prof <- cn_profile_data(sbird_sce, j, window = window, g = g, mu = mu)
    failed <- qc_cols[vapply(qc_cols, function(q) isTRUE(cd[[q]][j]), logical(1))]
    sub <- sprintf('HMM ploidy %.2f (%s), copy mean %.2f, cycle %s, g = %.3f%s%s',
                   val('hmm_ploidy', j), val('ploidy_source', j), mean(prof$bins$copy, na.rm = TRUE),
                   val('cycle_label', j), g, if(is.finite(mu)) sprintf(', mu\' = %.1f', mu) else '',
                   if(length(failed)) paste0('; QC: ', paste(sub('^qc_', '', failed), collapse = ', ')) else '')
    note <- qc_page_note(cd, j)
    if(nzchar(note)) sub <- paste0(sub, '\n', note)
    print(plot_cn_profile(prof, ids[j], sub))
  }
  invisible(file)
}
