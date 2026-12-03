# Chromosome arms (1.17.0). The arm tables are package data (inst/extdata/arms_<genome>.tsv, from the
# UCSC cytobands): centromere = the acen bands. A bin belongs to the p arm when its midpoint lies before the middle of the
# centromere, else to the q arm. Genomes without a table use whole chromosomes as units.

# the arm table of a genome, or NULL
arm_table <- function(genome){
  if(is.null(genome) || !is.character(genome) || length(genome) != 1) return(NULL)
  f <- system.file('extdata', paste0('arms_', genome, '.tsv'), package = 'Songbird')
  if(!nzchar(f)) return(NULL)
  utils::read.delim(f, comment.char = '#', colClasses = c(chr = 'character'))
}

# Units (arms) and excluded bins for bins given by chromosome, start and end. unit: "<chr>p" / "<chr>q", or the chromosome
# when the genome has no table or the chromosome is not in it; excluded: bins on the short arm of an acrocentric
# chromosome (13, 14, 15, 21, 22).
bin_arm_units <- function(chr, start, end, genome){
  chr <- sub('^chr', '', as.character(chr))
  tab <- arm_table(genome)
  unit <- chr
  excluded <- rep(FALSE, length(chr))
  if(!is.null(tab)){
    m <- match(chr, tab$chr)
    has <- !is.na(m)
    mid <- (as.numeric(start) + as.numeric(end)) / 2
    cen_mid <- (tab$cen_start[m] + tab$cen_end[m]) / 2
    arm <- ifelse(mid < cen_mid, 'p', 'q')
    unit[has] <- paste0(chr[has], arm[has])
    excluded[has] <- (tab$acrocentric[m] %in% TRUE)[has] & arm[has] == 'p'
  }
  list(unit = unit, excluded = excluded)
}

#' Chromosome arms of the bins
#'
#' Writes the arm of every bin to rowData \code{arm_unit} ("1p", "1q", ...) and marks the short arms of the acrocentric
#' chromosomes (13, 14, 15, 21 and 22) in rowData \code{arm_excluded}. The arms come from the centromeres (acen bands) of
#' the UCSC cytobands, shipped for "hg38" and "hg19"; a bin belongs to the p arm when its midpoint lies before the middle
#' of the centromere. Other genomes use whole chromosomes as units and exclude nothing.
#'
#' The arm is the unit of the segmentation (\code{\link{segment_by_arm}}, \code{process.batch(segment_by_arm = TRUE)})
#' and of the depth segments of \code{\link{cell_block_model}} and \code{\link{cell_excess_A}}: no segment crosses a
#' centromere or a chromosome end. With \code{exclude_acro_p = TRUE} the excluded bins leave \code{overlap_bin_set}
#' (and \code{overlap_bin_set_base}; the set before the exclusion is kept as \code{overlap_bin_set_arms0}, so
#' \code{exclude_acro_p = FALSE} puts them back), are left out of the segmentation like filtered bins, and get no copy
#' number (NA) from \code{cell_block_model}, \code{cell_excess_A} and \code{copyCall}. The q arms of these chromosomes
#' are analysed as usual.
#'
#' \code{process.batch} calls this itself (with \code{by_arm = segment_by_arm}). For an object of an earlier version
#' run \code{annotate_arms}, then \code{segment_by_arm}, then fit g again and run \code{ploidy_correction} and
#' \code{copyCall}.
#'
#' @param sbird_sce songbird object with rowData \code{chr}, \code{start} and \code{end}
#' @param genome genome of the bins; NULL (default): the one recorded by \code{process.batch}, else "hg38"
#' @param exclude_acro_p TRUE (default) to exclude the short arms of the acrocentric chromosomes
#' @param by_arm TRUE (default): the units are arms; FALSE: the units are whole chromosomes and
#'   \code{segment_by_arm} segments the whole genome at once, as \code{process.batch(segment_by_arm = FALSE)}
#' @return the object with rowData \code{arm_unit} and \code{arm_excluded} and metadata \code{arms} (genome, whether a
#'   table was found, \code{by_arm}, \code{exclude_acro_p}, number of excluded bins). When the object has
#'   \code{overlap_bin_set}, it is updated and \code{overlap_bin_set_arms0} is added; the per-cell overlap ratios
#'   (\code{overlap_r_panel}, \code{overlap_r_mask}, \code{overlap_ploidy}) are recomputed when present
#' @seealso \code{\link{segment_by_arm}}
#' @examples
#' \dontrun{
#' # an object of an earlier version: arms, segmentation per arm, then g and the calls again
#' sbird_sce <- annotate_arms(sbird_sce, genome = "hg38")
#' sbird_sce <- segment_by_arm(sbird_sce, n_cpu = 4)
#' g <- fit_overlap_g_pairs(sbird_sce)$g
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' }
#' @export
annotate_arms <- function(sbird_sce, genome = NULL, exclude_acro_p = TRUE, by_arm = TRUE){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(!all(c('chr', 'start', 'end') %in% names(rd))) stop('annotate_arms needs rowData chr, start and end')
  for(a in c('exclude_acro_p', 'by_arm')){ v <- get(a); if(!is.logical(v) || length(v) != 1 || is.na(v)) stop(a, ' must be TRUE or FALSE') }
  md <- S4Vectors::metadata(sbird_sce)
  if(is.null(genome)) genome <- if(!is.null(md$songbird$genome)) md$songbird$genome else 'hg38'
  au <- bin_arm_units(rd$chr, rd$start, rd$end, genome)
  if(is.null(arm_table(genome))) message('annotate_arms: no arm table for genome ', genome, '; whole chromosomes are the units')
  ex <- exclude_acro_p & au$excluded
  SummarizedExperiment::rowData(sbird_sce)$arm_unit <- if(by_arm) au$unit else sub('^chr', '', as.character(rd$chr))
  SummarizedExperiment::rowData(sbird_sce)$arm_excluded <- ex
  if('overlap_bin_set' %in% names(rd)){
    # the bin set before any arm exclusion is kept (first call), so that exclude_acro_p = FALSE puts the bins back
    arms0 <- if('overlap_bin_set_arms0' %in% names(rd)) rd$overlap_bin_set_arms0 %in% TRUE else
      if('overlap_bin_set_base' %in% names(rd)) rd$overlap_bin_set_base %in% TRUE else rd$overlap_bin_set %in% TRUE
    hot <- if('overlap_hotspot' %in% names(rd)) rd$overlap_hotspot %in% TRUE else rep(FALSE, nrow(sbird_sce))
    SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set_arms0 <- arms0
    if('overlap_bin_set_base' %in% names(rd)) SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set_base <- arms0 & !ex
    SummarizedExperiment::rowData(sbird_sce)$overlap_bin_set <- arms0 & !ex & !hot
  }
  new <- list(genome = genome, table = !is.null(arm_table(genome)), by_arm = by_arm, exclude_acro_p = exclude_acro_p, excluded = sum(ex))
  if(is.null(md$arms)) md$arms <- list()
  md$arms[names(new)] <- new
  S4Vectors::metadata(sbird_sce) <- md
  # the per-cell overlap ratios follow the bin set
  if(all(c('overlap_C', 'overlap_E_panel', 'overlap_E_mask') %in% SummarizedExperiment::assayNames(sbird_sce)) &&
     'overlap_r_panel' %in% names(SummarizedExperiment::colData(sbird_sce))){
    sbird_sce <- summarise_overlap(sbird_sce, if(identical(md$songbird$expectation, 'mask')) 'mask' else 'panel')
  }
  sbird_sce
}

#' Segment the read depth per chromosome arm
#'
#' Recomputes the assay \code{segmented} from the assay \code{reads} with the arms of \code{annotate_arms} as units:
#' the unbalanced Haar segmentation runs on each arm with the noise level and the threshold of the whole cell (sigma *
#' sqrt(2 log n), n = the cell's bins that are not filtered or excluded), so a break needs the same evidence as in the
#' genome-wide run; each arm border is a break of its own. Single-bin corrections stay inside their arm. The bins that
#' QDNAseq filtered and the excluded bins (\code{arm_excluded}) are left out and get 0, as before.
#' \code{process.batch(segment_by_arm = TRUE)} does the same at the start. The filter flags are stored by
#' \code{process.batch} from 1.17.0 on (rowData or assay \code{reads_filtered}); for an older object the bins with 0
#' reads and 0 segmented depth are taken as filtered, which also leaves bins without any reads out of the segmentation
#' (they keep 0). After \code{annotate_arms(by_arm = FALSE)} the whole genome is segmented at once, as in
#' \code{process.batch(segment_by_arm = FALSE)}.
#'
#' @param sbird_sce songbird object with assay \code{reads} and rowData \code{arm_unit} (\code{annotate_arms})
#' @param n_cpu number of CPUs (default 1)
#' @return the object with the new \code{segmented} (NA for a cell with 100 or fewer usable bins); metadata
#'   \code{arms$segment_by_arm} is TRUE
#' @seealso \code{\link{annotate_arms}}
#' @export
segment_by_arm <- function(sbird_sce, n_cpu = 1){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(!('arm_unit' %in% names(rd))) stop('segment_by_arm needs rowData arm_unit (run annotate_arms first)')
  R <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'reads'))
  unit <- if(isFALSE(S4Vectors::metadata(sbird_sce)$arms$by_arm)) NULL else as.character(rd$arm_unit)
  ex <- rd$arm_excluded %in% TRUE
  # the bins that QDNAseq filtered: stored by process.batch from 1.17.0 on; for older objects they are the bins with 0
  # reads and 0 segmented depth (this also takes bins with no reads at all, e.g. a homozygous deletion, out of the
  # segmentation; they keep 0)
  FL <- if('reads_filtered' %in% SummarizedExperiment::assayNames(sbird_sce)) as.matrix(SummarizedExperiment::assay(sbird_sce, 'reads_filtered')) %in% TRUE else
    if('reads_filtered' %in% names(rd)) matrix(rd$reads_filtered %in% TRUE, nrow(R), ncol(R)) else
    if('segmented' %in% SummarizedExperiment::assayNames(sbird_sce)){
      message('segment_by_arm: no stored filter flags (object of an earlier version); bins with 0 reads and 0 segmented depth are taken as filtered')
      G <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'segmented'))
      (R %in% 0) & (G %in% 0)
    } else matrix(FALSE, nrow(R), ncol(R))
  dim(FL) <- dim(R)
  seg <- parallel::mclapply(seq_len(ncol(R)), function(j){
    r <- R[, j]
    f <- is.na(r) | FL[, j]
    if(sum(!f) <= 100) return(rep(NA_real_, length(r)))
    segment_reads(r, f | ex, unit = unit)
  }, mc.cores = n_cpu)
  S <- do.call(cbind, seg)
  dimnames(S) <- dimnames(R)
  SummarizedExperiment::assay(sbird_sce, 'segmented', withDimnames = FALSE) <- S
  md <- S4Vectors::metadata(sbird_sce)
  md$arms$segment_by_arm <- TRUE
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
