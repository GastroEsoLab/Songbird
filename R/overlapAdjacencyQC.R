# Overlaps against adjacency, per segment (1.18.0): a QC flag for cells with segments whose call is well
# above their read depth (the overlaps pulled it up) while the same-molecule neighbours agree with the depth.
#
# Three readings of the copy number of a segment:
#   depth      d / scale: copies x fragments per molecule (relative; the scale comes from the fit)
#   overlaps   the overlap rate C / (g E) turned into copies with A and the foreign DNA f of the block model.
#              Overlaps count molecules: two fragments overlap only when they come from two different molecules.
#   adjacency  same-molecule neighbours (count_adjacency: the upstream fragment's untrimmed end lies 9 bp after
#              the start of the next fragment, opposite orientation). Their number above background per
#              N (N - 1) / L is mu' / k, so k = mu' * sum N(N - 1)/L / sum (D_sig - 3/26 D_bg). mu' is taken as
#              the median over the deep cells with status "ok" (the calibration line of adjacency_qc does not
#              hold on every chip). Adjacency, like depth, follows copies x fragments per molecule.
# In the 2026-11 tests a few cells had regions with a depth of about 1 copy, an
# adjacency of about 1 copy and overlaps that read 5 copies; the model called them 3. Foreign DNA cannot do
# that (it would raise the adjacency reading too). The flag marks the segments whose CALL is pulled well above
# the depth while the adjacency stays with the depth, and the cells with many such bins; no call is changed.

#' Overlaps against same-molecule neighbours, per segment
#'
#' Compares, segment by segment, the copies that the overlaps imply with the copies that the read depth and
#' the same-molecule neighbours (adjacency) imply, after \code{cell_block_model} (\code{ploidy_correction}).
#' \itemize{
#'   \item \strong{Overlap copies} of a segment: its rate C / (g E) inverted through the model of the cell,
#'     \eqn{r = 1 - (1 - A) k / (k + f)^2}, with the A and the foreign DNA f used for the cell.
#'   \item \strong{Adjacency copies}: \eqn{\mu' \sum N(N-1)/L \, / \, \sum (D_{sig} - 3/26 \, D_{bg})} over the
#'     bins of the segment. \eqn{\mu'} is the median, over the reference cells of the group, of
#'     \eqn{\sum (D_{sig} - 3/26 \, D_{bg}) \, / \, \sum (N(N-1)/L \, / \, k)} over the fitted segments of a cell, with k
#'     the call of each segment. Reference cells: at least \code{min_fragments} fragments, status "ok", not in S
#'     phase.
#'   \item \strong{Depth copies}: segmented depth / scale of the cell.
#' }
#' A segment is flagged when its call is at least \code{min_excess} copies above its depth copies while its
#' adjacency copies are within \code{max_adjacency_diff} of the depth. A call can leave the rounding of the
#' depth only when the overlaps pull it there, so these are the segments in which the overlaps overrule the depth
#' and the neighbours side with the depth: the pattern of fragments clustered inside the bins, not of extra
#' copies (foreign DNA would raise the adjacency reading as well). Comparing the overlap copies of single
#' segments with the adjacency directly would mostly flag noise: at 4 copies the overlap copies of a segment
#' scatter by about a copy. A cell is flagged (\code{qc_overlap_adjacency}) when more than \code{max_share} of its
#' fitted bins lie in flagged segments. On the test chip (one normal and one tumour sample; 1.18.0 defaults) 12 of
#' 1,519 assessed cells were flagged: 1 of 587 in the normal sample and 11 of 932 in the tumour sample, one of them
#' among the 839 cells of a scored truth set; 0.06\% and 0.18\% of the fitted bins lay in flagged segments.
#' The flag changes no call.
#'
#' Two more numbers describe how well the segments of a cell support its calls: \code{overlap_agreement} and
#' \code{adjacency_agreement}, the share of fitted bins whose segment reads within 0.5 copies of its call. In
#' the tests, right calls of 2-copy cells had a median overlap agreement of 0.96; at 4 copies a single segment
#' is too noisy (0.65 to 0.81), and the adjacency reads 4-copy cells about half a copy low.
#'
#' Cells below \code{min_fragments} are not assessed (NA): with few fragments the overlap copies of a segment
#' scatter by more than the threshold.
#'
#' The segments are matched to the cells by cell ID (column name), so the object can be subset or reordered
#' after the fit. An object without column names is matched by position: it must be passed with the cells of the
#' fit in the order of the fit (another number of cells is an error; another order cannot be seen).
#'
#' @param sbird_sce songbird object after \code{cell_block_model} (or \code{ploidy_correction}, default
#'   method), from a \code{process.batch} run that counted adjacency (assays \code{overlap_D_sig},
#'   \code{overlap_D_bg})
#' @param group NULL (all cells share one adjacency scale) or the name of a colData column, for example the
#'   sample
#' @param s_phase name of a logical colData column (default \code{s_phase}) or a logical per cell: flagged cells
#'   are not reference cells. An absent default column leaves out no cell
#' @param min_fragments cells with fewer fragments are not assessed and are not reference cells
#' @param min_excess a segment needs a call at least this far above its depth copies
#' @param max_adjacency_diff and adjacency copies within this distance of its depth copies
#' @param max_share a cell is flagged when a larger share of its fitted bins lies in flagged segments
#' @param min_cells fewest reference cells of a group for an adjacency scale
#'
#' @return the songbird object with colData \code{adjacency_scale} (the \eqn{\mu'} of the cell's group),
#'   \code{overlap_agreement}, \code{adjacency_agreement}, \code{overlap_adjacency_share} (share of fitted bins
#'   in flagged segments) and \code{qc_overlap_adjacency} (TRUE / FALSE; NA where not assessed); the segment
#'   table \code{metadata(sbird_sce)$block_model$segments} gets the columns \code{adj} (adjacency copies) and
#'   \code{flag}; the settings and the scale per group are in \code{metadata(sbird_sce)$overlap_adjacency_qc}.
#'   \code{qc_overall} reads \code{qc_overlap_adjacency} (check \code{overlap_adjacency}, warn by default).
#' @examples
#' \dontrun{
#' bedpes <- list.files('individualBams', pattern = 'bedpe', full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = 'hg38')   # counts adjacency too
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = fit_overlap_g_pairs(sbird_sce)$g))
#' sbird_sce <- overlap_adjacency_qc(sbird_sce)
#' table(sbird_sce$qc_overlap_adjacency, useNA = 'ifany')
#' sbird_sce <- qc_overall(sbird_sce)
#' }
#' @export
overlap_adjacency_qc <- function(sbird_sce, group = NULL, s_phase = 's_phase', min_fragments = 3e5, min_excess = 1.5,
                                 max_adjacency_diff = 0.5, max_share = 0.05, min_cells = 10L){
  md <- S4Vectors::metadata(sbird_sce)
  if(sum(names(md) %in% 'block_model') > 1){
    stop('overlap_adjacency_qc: the object holds ', sum(names(md) %in% 'block_model'), ' block-model fits (objects ',
         'combined with cbind()); run overlap_adjacency_qc() on each object before combining, or fit the combined object')
  }
  sg <- md$block_model$segments
  if(is.null(sg) || !all(c('cell', 'n', 'k', 'depth_cn', 'ovl', 'adj_s2', 'adj_dex') %in% names(sg))){
    stop('overlap_adjacency_qc needs the segment table of cell_block_model (ploidy_correction with the default method)')
  }
  if(all(is.na(sg$adj_s2))){
    stop('overlap_adjacency_qc: no adjacency counts (assays overlap_D_sig and overlap_D_bg of process.batch 1.6.0 or later)')
  }
  for(v in c('min_excess', 'max_adjacency_diff', 'max_share', 'min_fragments', 'min_cells')){
    x <- get(v)
    if(!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < 0) stop('overlap_adjacency_qc: ', v, ' must be one number >= 0')
  }
  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)
  ids <- calib_ids(sbird_sce)
  if(!is.null(group) && (!is.character(group) || length(group) != 1 || !(group %in% names(cd)))){
    stop('overlap_adjacency_qc: group must be NULL or the name of one colData column')
  }
  # the segment table is keyed by cell ID; without column names the IDs are positions, which a subset changes
  if(is.null(colnames(sbird_sce)) && !identical(as.integer(md$block_model$settings$n_cells), ncol(sbird_sce))){
    stop('overlap_adjacency_qc: the object has no column names and not the number of cells of the fit, so its ',
         'segments cannot be matched to its cells; give the object column names before cell_block_model()')
  }
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])
  sph <- block_flag(sbird_sce, s_phase, 'overlap_adjacency_qc: s_phase', 's_phase')$v
  status <- if('A_status' %in% names(cd)) as.character(cd$A_status) else rep(NA_character_, n)
  # fragments as the fit counted them (colData block_fragments); else recounted with the fit's near-empty rule
  frags <- if('block_fragments' %in% names(cd)) as.numeric(cd$block_fragments) else {
    idx <- hmm_rows(sbird_sce)
    N <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE])
    mbf <- md$block_model$settings$min_bin_fraction
    unname(colSums(ifelse(bin_mask(N, if(is.null(mbf)) 0.1 else mbf), N, 0), na.rm = TRUE))
  }
  kmax <- 12
  ci <- match(sg$cell, ids)
  if(anyNA(ci)) sg <- sg[!is.na(ci), , drop = FALSE]
  ci <- match(sg$cell, ids)

  # adjacency scale mu' per cell: sum Dex / sum (S2 / k) over its fitted segments; per group the median over the
  # reference cells
  num <- tapply(sg$adj_dex, ci, sum)
  den <- tapply(sg$adj_s2 / sg$k, ci, sum)
  mu_cell <- rep(NA_real_, n)
  mu_cell[as.integer(names(num))] <- ifelse(den > 0, num / den, NA_real_)
  ref <- status %in% 'ok' & !sph & is.finite(frags) & frags >= min_fragments & is.finite(mu_cell) & mu_cell > 0
  mu_grp <- rep(NA_real_, n)
  scale_tab <- list()
  if(all(is.na(grp))) warning('overlap_adjacency_qc: every cell has NA in group "', group, '"; no cell is assessed')
  for(gname in unique(stats::na.omit(grp))){
    i <- which(grp == gname)
    r <- i[ref[i]]
    m <- if(length(r) >= min_cells) stats::median(mu_cell[r]) else NA_real_
    if(!is.finite(m)) warning('overlap_adjacency_qc: group ', gname, ' has ', length(r), ' reference cell(s); no adjacency scale, cells not assessed')
    mu_grp[i] <- m
    scale_tab[[length(scale_tab) + 1]] <- data.frame(group = gname, cells = length(r), adjacency_scale = m,
                                                     robust_cv = if(is.finite(m)) stats::mad(mu_cell[r]) / m else NA_real_,
                                                     stringsAsFactors = FALSE)
  }

  mu_seg <- mu_grp[ci]
  adj <- ifelse(is.finite(mu_seg), ifelse(sg$adj_dex > 0, pmin(kmax, mu_seg * sg$adj_s2 / sg$adj_dex), kmax), NA_real_)
  # the call sits well above the depth (only the overlaps can pull it there) while the neighbours agree with the depth
  flag <- is.finite(adj) & (sg$k - sg$depth_cn >= min_excess) & (abs(adj - sg$depth_cn) < max_adjacency_diff)
  bins <- tapply(sg$n, ci, sum)
  share <- function(x){
    v <- rep(NA_real_, n)
    s <- tapply(sg$n * x, ci, sum)
    v[as.integer(names(s))] <- s / bins[names(s)]
    v
  }
  assessed <- is.finite(mu_grp) & is.finite(frags) & frags >= min_fragments & seq_len(n) %in% ci
  fl_share <- share(flag)
  sbird_sce$adjacency_scale <- mu_grp
  sbird_sce$overlap_agreement <- share(is.finite(sg$ovl) & abs(sg$ovl - sg$k) < 0.5)
  sbird_sce$adjacency_agreement <- ifelse(is.finite(mu_grp), share(is.finite(adj) & abs(adj - sg$k) < 0.5), NA_real_)
  sbird_sce$overlap_adjacency_share <- ifelse(assessed, fl_share, NA_real_)
  sbird_sce$qc_overlap_adjacency <- ifelse(assessed, fl_share > max_share, NA)
  sg$adj <- adj
  sg$flag <- ifelse(assessed[ci], flag, NA)
  md$block_model$segments <- sg
  md$overlap_adjacency_qc <- list(scale = if(length(scale_tab)) do.call(rbind, scale_tab) else
                                    data.frame(group = character(0), cells = integer(0), adjacency_scale = numeric(0),
                                               robust_cv = numeric(0), stringsAsFactors = FALSE),
                                  settings = list(group = if(is.null(group)) NA_character_ else group,
                                                  min_fragments = min_fragments, min_excess = min_excess,
                                                  max_adjacency_diff = max_adjacency_diff, max_share = max_share,
                                                  min_cells = min_cells))
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
