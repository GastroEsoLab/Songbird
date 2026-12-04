# Heatmap QC: copy number from read depth, overlaps and same-molecule adjacency, per bin and segmented.

#' cn_estimate_matrices
#'
#' Six copy-number matrices (autosomal bins x cells) for \code{plot_cn_heatmaps}: read depth, overlaps and
#' adjacency, each per bin and segmented.
#'
#' Reads the assays \code{reads}, \code{segmented}, \code{copy}, the overlap counts and, when present,
#' \code{hmm_cn}.
#'
#' \code{depth_seg} is the assay \code{copy} as delivered. A cell without a call has NA there. Only when the
#' object has no assay \code{copy} at all (\code{copyCall} was not run) it is the segmented read depth divided by
#' the scale below, rounded.
#'
#' \code{depth_raw} is the read depth on the scale that made the calls of the cell (colData \code{copy_anchor},
#' written by \code{copyCall}):
#' \itemize{
#'   \item "excess": colData \code{scale_rpcn};
#'   \item "hmm", or an object without \code{copy_anchor} (1.14.0 and earlier): the median of segmented / hmm_cn,
#'     or of segmented / copy when there are fewer than 10 usable HMM bins;
#'   \item "peak": the median of segmented / copy;
#'   \item "none" (a cell without a call): no scale, NA. No copy numbers are drawn from read depth for a cell
#'     without a call, also when the object holds HMM states for it.
#' }
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} and \code{copyCall}
#'   (adjacency needs \code{overlap_adjacency_qc} or \code{adjacency_qc})
#' @param cells cells (logical, indices or column names); NULL = all
#' @param segmentation "depth" (runs of the read-depth segmentation, shared by all three signals) or "hmm" (runs
#'   of the overlap HMM; the overlap panel then shows the HMM states). "hmm" needs the assay \code{hmm_cn}
#'   (\code{ploidy_correction(method = "overlap")}) and stops without it
#' @param raw_window number of bins summed for the per-bin overlap and adjacency values (1 = single bins)
#' @param kmax values are clipped at this copy number
#' @param expectation 'panel' or 'mask' expected counts
#'
#' @return a list: \code{mats} (named list of six matrices: depth_raw, depth_seg, overlap_raw, overlap_seg,
#'   adjacency_raw, adjacency_seg; bins x cells), \code{chr} (chromosome of each row) and \code{cells}
#' @noRd
cn_estimate_matrices <- function(sbird_sce, cells = NULL, segmentation = c('depth', 'hmm'), raw_window = 1L,
                                 kmax = 12, expectation = 'panel'){
  segmentation <- match.arg(segmentation)
  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- sub('^chr', '', as.character(rd$chr))
  auto <- which(chr %in% as.character(1:22))
  chr_a <- chr[auto]
  sel <- which(cell_index(sbird_sce, cells))
  an <- SummarizedExperiment::assayNames(sbird_sce)
  if(segmentation == 'hmm' && !('hmm_cn' %in% an)){
    stop('segmentation = "hmm" needs the assay hmm_cn (ploidy_correction(method = "overlap")); use segmentation = "depth"')
  }
  asy <- function(a) if(a %in% an) SummarizedExperiment::assay(sbird_sce, a)[auto, sel, drop = FALSE] else
    matrix(NA_real_, length(auto), length(sel))
  reads <- asy('reads'); seg <- asy('segmented'); copy <- asy('copy'); hmm <- asy('hmm_cn')
  C <- asy('overlap_C'); E <- asy(paste0('overlap_E_', expectation)); N <- asy('overlap_N')
  Ds <- asy('overlap_D_sig'); Db <- asy('overlap_D_bg')
  in_set <- rd$overlap_bin_set[auto] %in% TRUE
  fl_auto <- filtered_bins(sbird_sce)
  if(!is.null(fl_auto)) fl_auto <- fl_auto[auto, sel, drop = FALSE]
  L <- (rd$end - rd$start + 1)[auto]
  cd <- SummarizedExperiment::colData(sbird_sce)
  g_all <- if(is.null(cd$overlap_g)) rep(1, ncol(sbird_sce)) else cd$overlap_g
  mu_all <- plot_adjacency_mu(sbird_sce)             # 1.18.0: the scale of overlap_adjacency_qc with the block model

  to_k <- function(r) ifelse(is.finite(r), ifelse(r >= (kmax - 1) / kmax, kmax, 1 / (1 - pmax(r, 0))), NA_real_)
  # sums over a centred window of usable bins within each chromosome
  roll <- function(v, ok, w){
    out <- rep(NA_real_, length(v))
    if(w <= 1){ out[ok] <- v[ok]; return(out) }
    for(ch in unique(chr_a)){
      idx <- which(chr_a == ch & ok)
      n <- length(idx); if(n == 0) next
      h <- w %/% 2; lo <- pmax(1L, seq_len(n) - h); hi <- pmin(n, seq_len(n) + h)
      cs <- c(0, cumsum(v[idx])); out[idx] <- cs[hi + 1] - cs[lo]
    }
    out
  }

  nb <- length(auto); nc <- length(sel)
  mats <- lapply(stats::setNames(nm = c('depth_raw', 'depth_seg', 'overlap_raw', 'overlap_seg',
                                        'adjacency_raw', 'adjacency_seg')), function(x) matrix(NA_real_, nb, nc))
  for(jj in seq_len(nc)){
    j <- sel[jj]
    g <- if(is.finite(g_all[j])) g_all[j] else 1
    mu <- mu_all[j]
    h <- hmm[, jj]; s <- seg[, jj]
    # the scale that made the calls of this cell (call_rpcn in plotQC.R): scale_rpcn, the HMM states or the copy
    # calls; NA for a cell without a call (copy_anchor "none"), also when the object holds HMM states for it
    rpcn <- call_rpcn(sbird_sce, j, seg = s, copy = copy[, jj], hmm = h)
    mats$depth_raw[, jj] <- reads[, jj] / rpcn
    # 1.21.1: a bin that QDNAseq filtered has no corrected depth (stored as 0): NA, as in the copy calls
    if(!is.null(fl_auto)) mats$depth_raw[fl_auto[, jj], jj] <- NA_real_
    # the copy calls as delivered: a cell without a call stays NA. Only an object without the assay copy
    # (copyCall not run) shows the rounded segment levels on the scale above
    mats$depth_seg[, jj] <- if('copy' %in% an) copy[, jj] else round(s / rpcn)
    if(!is.null(fl_auto)) mats$depth_seg[fl_auto[, jj], jj] <- NA_real_   # also without the assay copy (1.21.1)

    ok <- in_set & is.finite(E[, jj]) & E[, jj] > 0 & is.finite(C[, jj])
    mats$overlap_raw[, jj] <- to_k(roll(C[, jj], ok, raw_window) / (g * roll(E[, jj], ok, raw_window)))
    s2 <- N[, jj] * (N[, jj] - 1) / L
    dex <- Ds[, jj] - 3 / 26 * Db[, jj]
    oka <- ok & is.finite(s2) & is.finite(dex)
    if(is.finite(mu)){
      num <- roll(s2, oka, raw_window); den <- roll(dex, oka, raw_window)
      mats$adjacency_raw[, jj] <- ifelse(oka, ifelse(den > 0, pmin(kmax, mu * num / den), kmax), NA_real_)
    }

    # segments: runs of the read-depth segmentation or of the HMM states, within chromosomes
    key <- if(segmentation == 'depth') s else h
    run <- data.table::rleid(chr_a, ifelse(is.finite(key), key, -1))
    dt <- data.table(run = run, C = ifelse(ok, C[, jj], NA_real_), E = ifelse(ok, E[, jj], NA_real_),
                     s2 = ifelse(oka, s2, NA_real_), dex = ifelse(oka, dex, NA_real_))
    agg <- dt[, .(r = sum(C, na.rm = TRUE) / (g * sum(E, na.rm = TRUE)),
                  a = sum(s2, na.rm = TRUE) / sum(dex, na.rm = TRUE), n = sum(!is.na(C))), by = run]
    m <- match(run, agg$run)
    ov <- ifelse(agg$n[m] > 0, to_k(agg$r[m]), NA_real_)
    mats$overlap_seg[, jj] <- if(segmentation == 'hmm') ifelse(ok, h, NA_real_) else ifelse(ok, ov, NA_real_)
    if(is.finite(mu)){
      adj <- ifelse(is.finite(agg$a[m]) & agg$a[m] > 0, pmin(kmax, mu * agg$a[m]), kmax)
      mats$adjacency_seg[, jj] <- ifelse(oka & agg$n[m] > 0, adj, NA_real_)
    }
  }
  mats <- lapply(mats, function(x){ x[x > kmax] <- kmax; x[x < 0] <- 0; x })
  list(mats = mats, chr = chr_a, cells = sel)
}

#' cell_state_annotation
#'
#' Row annotation of the copy-number heatmaps (\code{plot_cn_heatmaps}, and from 1.21.1 \code{plot_clone_heatmap}):
#' cell-cycle label, \code{ploidy_source} and \code{qc_pass} of the cells, each where the column exists;
#' \code{verdict = TRUE} adds \code{qc_overall} (pass / warn / fail in green, amber and red).
#'
#' @param cd colData of the cells as a data.frame, rows in drawing order
#' @param verdict add the column \code{qc_overall}
#'
#' @return a ComplexHeatmap row annotation, or NULL when none of the columns exists
#' @noRd
cell_state_annotation <- function(cd, verdict = FALSE){
  ann_df <- list(); ann_col <- list()
  if(!is.null(cd$cycle_label)){
    ann_df$cycle <- cd$cycle_label
    ann_col$cycle <- c(G1 = '#1b9e77', S = '#d95f02', between = '#e6ab02', G2 = '#7570b3', '>G2' = '#e7298a')
  }
  if(!is.null(cd$ploidy_source)){
    ann_df$source <- cd$ploidy_source
    src_col <- c(hmm = '#66a61e', pooled_ratio = '#e6ab02', too_shallow = '#a6761d', above_range = '#e7298a')
    # 1.15.0: the sources of the default estimate get their own colours when they occur
    if(any(ann_df$source %in% c('excess', 'no_estimate'))) src_col <- c(excess = '#1f78b4', src_col, no_estimate = '#525252')
    if(any(ann_df$source %in% 'window')) src_col <- c(src_col, window = '#7570b3')
    extra <- setdiff(unique(stats::na.omit(ann_df$source)), names(src_col))
    ann_col$source <- c(src_col, stats::setNames(rep('#969696', length(extra)), extra))
  }
  if(!is.null(cd$qc_pass)){
    ann_df$qc_pass <- as.character(cd$qc_pass)
    ann_col$qc_pass <- c('TRUE' = '#d9d9d9', 'FALSE' = '#000000')
  }
  if(verdict && 'qc_overall' %in% names(cd)){
    ann_df$qc_overall <- as.character(cd$qc_overall)
    ann_col$qc_overall <- c(pass = '#009E73', warn = '#E69F00', fail = '#D55E00')
  }
  if(!length(ann_df)) return(NULL)
  do.call(ComplexHeatmap::rowAnnotation, c(ann_df, list(col = ann_col, na_col = 'white', show_legend = TRUE,
                                                        annotation_name_gp = grid::gpar(fontsize = 7))))
}

#' plot_cn_heatmaps
#'
#' Writes a PDF with six cells x bins heatmaps of copy number along the autosomes. The rows are the three
#' estimates, from read depth, from overlaps between fragments of different copies, and from same-molecule
#' adjacency. The columns are per bin ("raw") and segmented:
#' \itemize{
#'   \item read depth: corrected reads per bin (assay \code{reads}) in copies, on the scale that made the calls
#'     of the cell (colData \code{scale_rpcn} for the default estimate; the median of segmented / hmm_cn or of
#'     segmented / copy otherwise), and the final copy calls (assay \code{copy}; without that assay, the
#'     segmented read depth on the same scale, rounded);
#'   \item overlaps: 1/(1 - C/(g E)) per bin with the cell's \code{overlap_g}, and pooled within segments;
#'   \item adjacency: mu' * N(N-1)/L / (D_sig - 3/26 D_bg) per bin, and pooled within segments. mu' is colData
#'     \code{adjacency_scale} of \code{overlap_adjacency_qc} with the block model, else \code{adj_mu} of
#'     \code{adjacency_qc}; cells without it have empty adjacency rows.
#' }
#' The overlap panels use the plain 1/(1 - r): no excess term A and no foreign DNA f, so with the block model
#' (and with \code{method = "excess"}) they read a little above the copy calls. Values are clipped to 0 to
#' \code{kmax}.
#'
#' By default the segments are those of the read-depth segmentation, so the three signals are compared on the
#' same segments; \code{segmentation = "hmm"} uses the overlap HMM's segments, and the overlap panel then shows the
#' HMM states. Single bins hold only a few overlap and adjacency events, so their per-bin panels are noisy;
#' \code{raw_window} > 1 sums neighbouring bins. Page 1 shows all six; then each heatmap follows on its own page.
#' Cells are ordered by cycle label and by the ploidy that made the calls (if available) and annotated with cycle
#' label, \code{ploidy_source} and \code{qc_pass}. The ploidy is the one of the estimate that makes the calls:
#' colData \code{corr.ploidy} of the cells with \code{ploidy_source} "excess" for the default estimate, also
#' when \code{overlap_hmm} was run after it; \code{hmm_ploidy} when the overlap HMM makes the calls. All panels
#' share the copy-number colours of \code{plot_heatmap}.
#'
#' A cell without a call (colData \code{copy_anchor} "none") is a white row in both read-depth panels, also when
#' the object holds HMM states for it. \code{segmentation = "hmm"} needs the assay \code{hmm_cn}
#' (\code{ploidy_correction(method = "overlap")}); the default object does not have it.
#'
#' @param sbird_sce songbird object after \code{ploidy_correction} and \code{copyCall} (adjacency needs
#'   \code{overlap_adjacency_qc} or \code{adjacency_qc})
#' @param file path of the PDF to write
#' @param cells cells to plot (logical, indices or column names); NULL = all
#' @param segmentation "depth" or "hmm" (see above)
#' @param raw_window number of bins summed for the per-bin overlap and adjacency panels
#' @param order TRUE orders cells by cycle label and by the ploidy that made the calls
#' @param kmax values are clipped at this copy number
#' @param width,height page size of the PDF in inches; the overview page holds all six heatmaps, each later page
#'   one heatmap in 98\% of the width and 60\% of the height
#' @param use_raster rasterise the heatmap bodies (smaller files)
#'
#' @return \code{file}, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- ploidy_correction(sbird_sce, g = g)
#' sbird_sce <- copyCall(sbird_sce)
#' sbird_sce <- overlap_adjacency_qc(sbird_sce)
#' plot_cn_heatmaps(sbird_sce, "cn_heatmaps.pdf", raw_window = 5)
#' }
#' @export
plot_cn_heatmaps <- function(sbird_sce, file, cells = NULL, segmentation = c('depth', 'hmm'), raw_window = 1L,
                             order = TRUE, kmax = 12, width = 22, height = 16, use_raster = TRUE){
  segmentation <- match.arg(segmentation)
  est <- cn_estimate_matrices(sbird_sce, cells = cells, segmentation = segmentation, raw_window = raw_window,
                              kmax = kmax)
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))[est$cells, , drop = FALSE]
  ord <- seq_along(est$cells)
  # the ploidy that made the calls (1.15.0); hmm_ploidy, as in 1.14.0, when the overlap HMM makes the calls
  pp <- plot_ploidy(sbird_sce)
  if(order && pp$has){
    lab <- if(!is.null(cd$cycle_label)) factor(cd$cycle_label, levels = cycle_levels) else rep(NA, nrow(cd))
    ord <- base::order(lab, pp$ploidy[est$cells], na.last = TRUE)
  }
  col_fun <- circlize::colorRamp2(breaks = 0:11,
                                  colors = c('#496bab', '#9fbdd7', '#c1c1c1', '#e9c47e', '#d6804f', '#b3402e',
                                             '#821010', '#6a0936', '#ab1964', '#b6519f', '#ad80b9', '#c2a9d1'))
  chr_f <- factor(est$chr, levels = as.character(1:22))

  cd_ord <- cd[ord, , drop = FALSE]
  make_ann <- function() cell_state_annotation(cd_ord)
  titles <- c(depth_raw = 'read depth, per bin', depth_seg = 'read depth, copy calls',
              overlap_raw = if(raw_window > 1) sprintf('overlaps, %d-bin windows', raw_window) else 'overlaps, per bin',
              overlap_seg = if(segmentation == 'hmm') 'overlaps, HMM states' else 'overlaps, per read-depth segment',
              adjacency_raw = if(raw_window > 1) sprintf('adjacency, %d-bin windows', raw_window) else 'adjacency, per bin',
              adjacency_seg = if(segmentation == 'hmm') 'adjacency, per HMM segment' else 'adjacency, per read-depth segment')
  make_ht <- function(name){
    m <- t(est$mats[[name]])[ord, , drop = FALSE]
    ComplexHeatmap::Heatmap(m, name = 'copy number', col = col_fun, na_col = 'white', cluster_rows = FALSE,
                            cluster_columns = FALSE, column_split = chr_f, show_row_names = FALSE,
                            show_column_names = FALSE, column_title_gp = grid::gpar(fontsize = 6),
                            column_gap = grid::unit(0.5, 'mm'), left_annotation = make_ann(),
                            heatmap_legend_param = list(at = seq(0, kmax, by = 2)),
                            use_raster = use_raster)
  }
  panels <- names(titles)

  old_msg <- ComplexHeatmap::ht_opt('message')
  ComplexHeatmap::ht_opt(message = FALSE)
  on.exit(ComplexHeatmap::ht_opt(message = old_msg), add = TRUE)
  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 2)))
  for(i in seq_along(panels)){
    grid::pushViewport(grid::viewport(layout.pos.row = (i - 1) %/% 2 + 1, layout.pos.col = (i - 1) %% 2 + 1))
    ComplexHeatmap::draw(make_ht(panels[i]), newpage = FALSE, column_title = titles[[panels[i]]],
                         column_title_gp = grid::gpar(fontsize = 11, fontface = 'bold'), merge_legend = TRUE)
    grid::upViewport()
  }
  grid::upViewport()
  for(p in panels){
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = 0.98, height = 0.6))
    ComplexHeatmap::draw(make_ht(p), newpage = FALSE, column_title = titles[[p]],
                         column_title_gp = grid::gpar(fontsize = 14, fontface = 'bold'), merge_legend = TRUE)
    grid::upViewport()
  }
  invisible(file)
}
