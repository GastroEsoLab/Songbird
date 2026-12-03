#' Overlap hotspot bins of GRCh38
#'
#' Reads the list of 500-kb bins whose overlap rate is wrong in normal cells for a reason of the genome, not of the cell
#' (segmental duplications, blacklisted repeats). In such a bin the overlaps per fragment depart from the rate that the
#' bin's copy number allows (chr18:0-0.5 Mb has about 50 times the normal overlaps per fragment at normal depth, in all
#' five normal samples tested). Left in the overlap fit, one such bin can call a whole arm one copy too high.
#'
#' The list was built once (2026-11) from normal G1 cells of five samples (four of them hTERT samples). A bin is listed
#' when its pooled overlap rate departs by more than 30\% from the rate expected at its segment's copy level in 3 or
#' more samples and in 2/3 or more of the samples where it could be tested (expected count >= 100). It is never built
#' from the cells or the sample under analysis, so a focal amplification or ecDNA of a tumour cannot enter it. Column
#' \code{prior} names the prior track that covers each bin: "blacklist" (ENCODE blacklist share >= 10\%, QDNAseq.hg38),
#' "segdup" (UCSC segmental duplications cover >= 10\% of the bin) or "cen/acro" (centromere or acrocentric short arm).
#' Every listed bin is covered by one; for a few the cover is small (segmental duplications on 12-20\% of the bin).
#'
#' \code{process.batch} applies the list itself (\code{mask_hotspots = TRUE}, hg38 with 500-kb bins).
#'
#' @param genome only "hg38" (QDNAseq 500-kb bins; the default) is available
#' @return data.frame with \code{chr}, \code{start}, \code{end}, \code{direction} ("excess"; "deficit" is possible but
#'   not in the current list), \code{panels_tested}, \code{panels_flagged}, \code{blacklist_pct}, \code{segdup_frac},
#'   \code{arm} and \code{prior}
#' @seealso \code{\link{mask_overlap_hotspots}}
#' @examples
#' hs <- overlap_hotspots()
#' nrow(hs)
#' table(hs$prior)
#' @export
overlap_hotspots <- function(genome = 'hg38'){
  genome <- match.arg(genome, 'hg38')
  f <- system.file('extdata', paste0('overlap_hotspots_', genome, '.tsv'), package = 'Songbird')
  if(!nzchar(f)) stop('overlap_hotspots: no hotspot list for genome ', genome)
  utils::read.delim(f, comment.char = '#', colClasses = c(chr = 'character'))
}

#' Leave overlap hotspot bins out of the overlap fit
#'
#' Marks the bins of a hotspot list in rowData \code{overlap_hotspot} and removes them from \code{overlap_bin_set}, the
#' bins that every overlap step uses (calibration g, the crossings, the block model \code{cell_block_model},
#' \code{cell_excess_A}, the overlap HMM, QC). The
#' read depth of a removed bin is kept: inside a segment it takes the segment's call, and with a depth level of its own
#' it is called from its depth and the cell's scale. \code{process.batch} applies the default list itself; use this
#' function for objects made by an earlier version, then fit g again (\code{fit_overlap_g_pairs}) and run
#' \code{ploidy_correction} and \code{copyCall} again. The per-cell summaries \code{overlap_r_panel},
#' \code{overlap_r_mask} and \code{overlap_ploidy} are recomputed here.
#'
#' Bins are matched by chromosome (with or without "chr"), start, and end when both the object and the list have one.
#' When no bin matches (another bin layout), nothing is changed and a message says so. The default list is for GRCh38: an
#' object whose recorded genome (\code{metadata(sbird_sce)$songbird$genome}) is another assembly is refused unless
#' \code{hotspots} is given; an object without a recorded genome is not checked.
#'
#' \code{cbind()} of objects with different bin sets stops (rowData \code{overlap_bin_set} differs). Mask both, or
#' unmask both, before combining an object of 1.16.0 with one of an earlier version or made with
#' \code{process.batch(mask_hotspots = FALSE)}.
#'
#' @param sbird_sce songbird object with rowData \code{chr}, \code{start} and \code{overlap_bin_set}
#' @param hotspots data.frame with \code{chr} and \code{start} (and \code{end}); default \code{overlap_hotspots()}
#' @param mask TRUE (default) to leave the bins out; FALSE to put back the bin set as it was before masking
#' @return the object with rowData \code{overlap_hotspot} (logical), \code{overlap_bin_set_base} (the set before
#'   masking; once it exists, the next call starts from it, so a later hand edit of \code{overlap_bin_set} is
#'   replaced) and the changed \code{overlap_bin_set}; metadata \code{overlap_hotspots} records the number of bins
#'   listed and removed and whether the mask is on (also in \code{metadata(sbird_sce)$songbird$mask_hotspots})
#' @seealso \code{\link{overlap_hotspots}}
#' @examples
#' \dontrun{
#' # an object made with process.batch(mask_hotspots = FALSE) or by a version before 1.16.0
#' sbird_sce <- mask_overlap_hotspots(sbird_sce)
#' S4Vectors::metadata(sbird_sce)$overlap_hotspots
#' g <- fit_overlap_g_pairs(sbird_sce)$g
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' }
#' @export
mask_overlap_hotspots <- function(sbird_sce, hotspots = overlap_hotspots(), mask = TRUE){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(!all(c('chr', 'start', 'overlap_bin_set') %in% names(rd))){
    stop('mask_overlap_hotspots needs rowData chr, start and overlap_bin_set (process.batch with overlap = TRUE)')
  }
  if(!is.logical(mask) || length(mask) != 1 || is.na(mask)) stop('mask must be TRUE or FALSE')
  md <- S4Vectors::metadata(sbird_sce)
  base <- if('overlap_bin_set_base' %in% names(rd)) rd$overlap_bin_set_base %in% TRUE else rd$overlap_bin_set %in% TRUE
  if(mask){
    if(!all(c('chr', 'start') %in% names(hotspots))) stop('hotspots needs columns chr and start')
    # the default list is GRCh38 only: the same 500-kb coordinates exist in other assemblies
    gen <- md$songbird$genome
    if(missing(hotspots) && !is.null(gen) && !identical(gen, 'hg38')){
      stop('mask_overlap_hotspots: the default list is for hg38; this object is ', gen, '. Pass hotspots for this genome.')
    }
    use_end <- 'end' %in% names(hotspots) && 'end' %in% names(rd)
    key <- function(chr, start, end) paste(sub('^chr', '', as.character(chr)), as.numeric(start), if(use_end) as.numeric(end) else '')
    hit <- key(rd$chr, rd$start, rd$end) %in% key(hotspots$chr, hotspots$start, hotspots$end)
    if(nrow(hotspots) > 0 && !any(hit)){
      message('mask_overlap_hotspots: no bin of the object matches the hotspot list (another bin layout?); nothing masked')
    }
    record <- list(listed = nrow(hotspots), removed = sum(base & hit), masked = TRUE)
  } else {
    hit <- rep(FALSE, nrow(sbird_sce))
    record <- list(listed = 0L, removed = 0L, masked = FALSE)
  }
  SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set_base <- base
  SummarizedExperiment::rowData(sbird_sce)$overlap_hotspot <- hit
  SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set <- base & !hit
  md$overlap_hotspots <- record
  if(!is.null(md$songbird)) md$songbird$mask_hotspots <- record$masked
  S4Vectors::metadata(sbird_sce) <- md
  # the per-cell overlap ratios follow the bin set
  if(all(c('overlap_C', 'overlap_E_panel', 'overlap_E_mask') %in% SummarizedExperiment::assayNames(sbird_sce)) &&
     'overlap_r_panel' %in% names(SummarizedExperiment::colData(sbird_sce))){
    ex <- if(identical(md$songbird$expectation, 'mask')) 'mask' else 'panel'
    sbird_sce <- summarise_overlap(sbird_sce, ex)
  }
  sbird_sce
}
