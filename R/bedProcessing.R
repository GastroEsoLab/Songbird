#' process.batch
#'
#' Processes every cell of a run with \code{process.cell} and collects the cells in one SingleCellExperiment, the
#' "songbird object" that every later step reads. Per cell it bins the reads (from the bam file with QDNAseq, or
#' from the bedpe fragments when no bam files are given), corrects them for GC content and mappability, segments
#' them, and estimates the cell's ploidy from its fragments (\code{est_ploidy}, the estimate of 1.4.0 and earlier).
#' With \code{overlap = TRUE} (the default, bedpe files needed) it also counts, per bin, the overlapping fragment
#' pairs and their expected number, the input of \code{fit_overlap_g_pairs}, \code{count_crossings} and
#' \code{ploidy_correction}. The default pipeline from here is \code{ploidy_correction} (the block model), then
#' \code{copyCall}.
#'
#' @param bams paths to the per-cell bam files, or NULL (the default; bedpe files only)
#' @param genome genome assembly: 'hg38' (default), 'hg19', 'hs1' or 'mm10'. Its QDNAseq annotation package
#'   (\code{QDNAseq.hg38}, ...) must be installed
#' @param bedpes paths to the per-cell bedpe files (output of \code{bedtools bamtobed -bedpe -mate1},
#'   optionally gzipped), or NULL. When bams are given too, both lists must be in the same order and the
#'   names must match: \code{cell.bam} pairs with \code{cell.bam.bedpe.gz}, \code{cell.bam.bedpe},
#'   \code{cell.bedpe.gz} or \code{cell.bedpe}. Without bams the cell IDs (column names) are the bedpe file names
#'   without these endings
#' @param bin.size bin size in bp (default 500000); must exist as a QDNAseq annotation, and be a multiple of 50 bp
#'   for overlap counting
#' @param min_length minimum fragment length (bp) for \code{est_ploidy}; also the width of its overlap window
#'   (default 50)
#' @param max_length maximum fragment length (bp) for \code{est_ploidy} and for the all-pairs overlap counts; NULL
#'   (default) uses each cell's 99th percentile (colData \code{overlap_max_length})
#' @param tag_overlap length (bp) of the Tn5 target-site duplication trimmed from the fragment ends (default 10)
#' @param n_cpu number of CPUs for parallel processing; NULL uses all but one
#' @param dup_window starts (or ends) that differ by at most this many bp count as shared when removing
#'   artefactual duplicates (\code{filter.bed}); 0 (default) = identical positions only
#' @param overlap if TRUE (default; needs bedpes), also count all-pairs overlaps per bin and their expected
#'   values from the run's pooled fragment starts (see Details). FALSE reproduces 1.3.1.
#' @param near_start_exclusion overlapping fragments that start within this many bp of each other are not
#'   counted (all-pairs counting only; default 10)
#' @param expectation 'panel' (default) or 'mask': which expectation gives \code{overlap_ploidy}
#' @param well_metadata \code{NULL} or per-well metadata from \code{\link{read_well_metadata}} (a data.frame with
#'   \code{cell_id}), checked before the run and joined into colData by cell ID at the end
#'   (\code{\link{add_well_metadata}})
#' @param mask_hotspots if TRUE (default; applies to hg38 with 500-kb bins and \code{overlap = TRUE} only), the bins
#'   of \code{\link{overlap_hotspots}} leave \code{overlap_bin_set} (see \code{\link{mask_overlap_hotspots}}); their
#'   read depth stays. FALSE reproduces 1.15.0.
#' @param segment_by_arm if TRUE, each chromosome arm is segmented on its own and is the unit of the depth segments
#'   of \code{cell_block_model} and \code{cell_excess_A}: no segment crosses a centromere or a chromosome end
#'   (\code{\link{annotate_arms}}; arm tables for hg38 and hg19, whole chromosomes otherwise). FALSE (default): the
#'   whole genome is segmented at once and the units are whole chromosomes, as in 1.16.0 (per-arm segmentation gave
#'   no gain on real cells in 1.17.0 tests)
#' @param exclude_acro_p if TRUE (default), the short arms of chromosomes 13, 14, 15, 21 and 22 are left out of the
#'   segmentation and the overlap fit and get no copy number (NA). With both FALSE the result is that of 1.16.0.
#'
#' @details With \code{overlap = TRUE} the run is read twice. The first pass processes the cells in chunks of
#'   2 x \code{n_cpu}. Each cell returns, next to its bins, its all-pairs counts and its fragment starts per
#'   50 bp tile, and the starts are added to a run-level pool. The second pass re-reads each bedpe and
#'   computes the expected counts from the pool without the cell's own starts. The pool holds one integer per
#'   50 bp of the genome (about 250 MB for hg38). The expectations need at least 2 cells and no minimum depth.
#'   The panel is unbiased with any number of other cells, as long as the cells share the same start density
#'   (genome, protocol, read filters). Each cell's precision is set by its own fragment count. The mask is
#'   uniform over tiles with starts of other cells. In deep runs it does not follow an uneven start density
#'   within bins, so the panel is the default.
#'
#' @return a SingleCellExperiment ("songbird object"), one column per cell and one row per bin, with
#'   \itemize{
#'     \item assays \code{counts} (uncorrected counts per bin: the QDNAseq read counts with bam files, else the
#'       fragments with a length between \code{min_length} and the length cap), \code{reads} (GC- and
#'       mappability-corrected depth, scaled to a sum of 10,000 per cell; 0 or NA in the bins that QDNAseq
#'       filtered) and \code{segmented} (the segmented \code{reads}; 0 in filtered and excluded bins);
#'     \item rowData \code{chr}, \code{start}, \code{end}, \code{bin_name}, \code{overlap_use} (QDNAseq \code{use}),
#'       \code{gc}, \code{mappability}, \code{euchromatin}, \code{reads_filtered} (with bedpe files: the bins that
#'       QDNAseq filtered; an assay of that name instead when the cells differ), and (\code{segment_by_arm} or \code{exclude_acro_p})
#'       \code{arm_unit} and \code{arm_excluded} of \code{\link{annotate_arms}};
#'     \item colData \code{bam_file}, \code{bedpe_file}, \code{cell_id}, \code{total_reads} (sum of
#'       \code{counts}), \code{state_variance} (root mean square of \code{reads - segmented}), \code{est_ploidy},
#'       \code{coverage}, \code{est_genome_size}, and with bedpe files the artefactual duplicates counted before
#'       their removal: \code{dup_fragments}, \code{dup_same}, \code{dup_opp} and \code{dup_rate} (\code{(dup_same -
#'       dup_opp) / dup_fragments}).
#'   }
#'   With \code{overlap = TRUE} also:
#'   \itemize{
#'     \item assays \code{overlap_N} (references per bin), \code{overlap_C} (all-pairs overlap count),
#'       \code{overlap_E_panel} and \code{overlap_E_mask} (expected counts without the factor (k - 1)/k),
#'       \code{overlap_D_sig} and \code{overlap_D_bg} (same-molecule neighbours, read by \code{adjacency_qc} and
#'       the block model);
#'     \item rowData \code{overlap_bin_set}: bins used for the overlap fit (bases >= 90, mappability >= 50,
#'       and QDNAseq use or mappability >= 80), without the excluded short arms (\code{overlap_bin_set_arms0} keeps
#'       the set before that exclusion) and without the hotspot bins when \code{mask_hotspots} applies (rowData
#'       \code{overlap_hotspot}, \code{overlap_bin_set_base});
#'     \item colData \code{overlap_r_panel}, \code{overlap_r_mask} (sum C / sum E over the autosomal bin set),
#'       \code{overlap_ploidy} (1/(1 - r), pooled and uncalibrated) and \code{overlap_max_length} (the length cap
#'       used).
#'   }
#'   The run's settings are recorded in \code{metadata(sbird_sce)$songbird}, a list with \code{version} (Songbird),
#'   \code{date}, \code{genome}, \code{bin.size}, \code{min_length}, \code{max_length} (as passed; NULL = per-cell
#'   99th percentile), \code{tag_overlap}, \code{dup_window}, \code{overlap} (TRUE when overlaps were counted),
#'   \code{near_start_exclusion}, \code{expectation}, \code{mask_hotspots} (TRUE when the hotspot mask was applied),
#'   \code{segment_by_arm}, \code{exclude_acro_p}, \code{n_bedpe}, \code{bedpe_dirs} (the folders of the bedpe
#'   files), \code{n_bam} and \code{cells} (the cell IDs of this run). After \code{cbind()} of several runs,
#'   \code{metadata()} holds one \code{songbird} element per run and \code{metadata(sbird_sce)$songbird} returns the
#'   first only: use \code{metadata(sbird_sce)[names(metadata(sbird_sce)) == "songbird"]}, and \code{cells} to tell
#'   the runs apart. Metadata \code{arms} (when the arms were annotated) and \code{overlap_hotspots} (when the mask
#'   ran) record the arm annotation and the hotspot mask.
#'   With \code{well_metadata}, its columns are in colData.
#' @examples
#' \dontrun{
#' bedpes <- list.files("individualBams", pattern = "bedpe(\\.gz)?$", full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = "hg38", n_cpu = 8)
#'
#' # the default pipeline from here
#' g <- fit_overlap_g_pairs(sbird_sce)$g
#' sbird_sce <- count_crossings(sbird_sce, n_cpu = 8)
#' sbird_sce <- dispense_blocks(sbird_sce)
#' sbird_sce <- ploidy_correction(sbird_sce, g = g)
#' sbird_sce <- copyCall(sbird_sce)
#' }
#' @export
process.batch <- function(bams = NULL, genome = 'hg38', bedpes = NULL, bin.size = 500000, min_length = 50, max_length = NULL, tag_overlap = 10, n_cpu=NULL, dup_window = 0,
                          overlap = TRUE, near_start_exclusion = 10, expectation = c('panel', 'mask'), well_metadata = NULL,
                          mask_hotspots = TRUE, segment_by_arm = FALSE, exclude_acro_p = TRUE){
  expectation <- match.arg(expectation)
  for(a in c('mask_hotspots', 'segment_by_arm', 'exclude_acro_p')){
    v <- get(a)
    if(!is.logical(v) || length(v) != 1 || is.na(v)) stop(a, ' must be TRUE or FALSE')
  }
  if(!is.null(well_metadata)){
    well_metadata <- check_well_metadata(well_metadata)   # fail before the run, not after it
  }
  if(is.null(n_cpu)){
    n_cpu <- parallel::detectCores() - 1
  }

  if(is.null(bams) & is.null(bedpes)){
    stop('Either bams or bedpes must be provided')
  }

  if(!genome %in% c('hg38', 'hg19', 'hs1', 'mm10')){
    stop('Genome must be one of hg38, hg19, hs1 or mm10')
  }
  check_bam_bedpe_pairs(bams, bedpes)
  overlap <- isTRUE(overlap) && !is.null(bedpes)
  if(overlap && bin.size %% TILE_BP != 0){
    stop('bin.size must be a multiple of ', TILE_BP, ' bp for overlap counting')
  }

  # First pass, in chunks: per cell bins, ploidy estimate, segmentation, and (overlap = TRUE) all-pairs
  # counts and start tiles. Start tiles go into the run-level pool and are then dropped.
  n_files <- max(length(bams), length(bedpes))
  res <- vector('list', n_files)
  pool <- new_start_pool()
  chunks <- split(seq_len(n_files), ceiling(seq_len(n_files) / max(1, 2 * n_cpu)))
  for(chunk in chunks){
    out <- parallel::mclapply(chunk, function(i)
      .process.cell(bam = bams[i],
                    genome = genome,
                    bedpe = bedpes[i],
                    bin.size = bin.size,
                    min_length = min_length,
                    max_length = max_length,
                    tag_overlap = tag_overlap,
                    dup_window = dup_window,
                    overlap_nse = if(overlap) near_start_exclusion else NULL,
                    segment_by_arm = segment_by_arm,
                    exclude_acro_p = exclude_acro_p),
      mc.cores = n_cpu)
    for(j in seq_along(chunk)){
      ov <- attr(out[[j]], 'overlap')
      if(!is.null(ov)){
        pool_add(pool, ov$tiles)
        ov$tiles <- NULL
        attr(out[[j]], 'overlap') <- ov
      }
      res[[chunk[j]]] <- out[[j]]
    }
    rm(out)
  }

  # Second pass: expected counts from the pool (the cell's own starts left out)
  if(overlap){
    res <- add_overlap_expectations(res, bedpes, pool, bin.size, tag_overlap, dup_window, near_start_exclusion, n_cpu)
  }
  rm(pool)

  sbird_sce <- create_sce(res)
  # 1.17.0: chromosome arms (units of the segmentation and of the excess fit) and the excluded short arms of the
  # acrocentric chromosomes; before the hotspot mask and the overlap summary, which read overlap_bin_set
  if((segment_by_arm || exclude_acro_p) && methods::is(sbird_sce, 'SummarizedExperiment') &&
     all(c('chr', 'start', 'end') %in% names(SummarizedExperiment::rowData(sbird_sce)))){
    sbird_sce <- annotate_arms(sbird_sce, genome = genome, exclude_acro_p = exclude_acro_p, by_arm = segment_by_arm)
  }
  if(overlap){
    # bins whose overlap rate is wrong in every normal sample (segmental duplications, blacklisted repeats) leave the
    # overlap fit; their depth stays (overlapHotspots.R, 1.16.0). Only the GRCh38 500-kb layout has a list.
    if(genome == 'hg38' && bin.size == 500000 && mask_hotspots){
      sbird_sce <- mask_overlap_hotspots(sbird_sce)
    }
    sbird_sce <- summarise_overlap(sbird_sce, expectation)
  }

  # provenance; only an object with metadata can hold it
  if(methods::is(sbird_sce, 'SummarizedExperiment')){
    md <- S4Vectors::metadata(sbird_sce)
    md$songbird <- list(version = songbird_version(), date = format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z'),
                        genome = genome, bin.size = bin.size, min_length = min_length, max_length = max_length,
                        tag_overlap = tag_overlap, dup_window = dup_window, overlap = overlap,
                        near_start_exclusion = near_start_exclusion, expectation = expectation,
                        mask_hotspots = isTRUE(S4Vectors::metadata(sbird_sce)$overlap_hotspots$masked),
                        segment_by_arm = segment_by_arm, exclude_acro_p = exclude_acro_p,
                        n_bedpe = length(bedpes), bedpe_dirs = unique(dirname(as.character(bedpes))),
                        n_bam = length(bams), cells = colnames(sbird_sce))
    S4Vectors::metadata(sbird_sce) <- md
  }
  if(!is.null(well_metadata)){
    sbird_sce <- add_well_metadata(sbird_sce, well_metadata)
  }
  return(sbird_sce)
}

#' check_bam_bedpe_pairs
#'
#' Stops unless bams and bedpes pair up by position and by name. Either may be NULL.
#'
#' @param bams paths to bam files, or NULL
#' @param bedpes paths to bedpe files, or NULL
#'
#' @return TRUE, invisibly
#' @noRd
check_bam_bedpe_pairs <- function(bams, bedpes){
  if(is.null(bams) || is.null(bedpes)){
    return(invisible(TRUE))
  }
  if(length(bams) != length(bedpes)){
    stop('bams and bedpes must contain the same number of files (', length(bams), ' bams, ', length(bedpes), ' bedpes)')
  }
  key_bam <- sub('\\.bam$', '', basename(bams))
  key_bedpe <- sub('(\\.bam)?\\.bedpe(\\.gz)?$', '', basename(bedpes))
  bad <- which(key_bam != key_bedpe)
  if(length(bad) > 0){
    stop('bam and bedpe file names do not match at ', length(bad), ' position(s); the first is position ', bad[1],
         " ('", basename(bams[bad[1]]), "' vs '", basename(bedpes[bad[1]]), "'). Give both lists in the same order.")
  }
  invisible(TRUE)
}

#' process.cell
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{process.batch()} instead. It still works and gives the same
#' result; see \link{Songbird-deprecated}.
#' Processes one cell: bins its reads (from the bam file, or from the bedpe fragments when no bam is given),
#' estimates its ploidy from the bedpe file (\code{estimate.ploidy}) and segments the binned reads
#' (\code{ubh_segment}). It is the worker of \code{process.batch}, which calls it for every cell and combines the
#' results; the expected overlap counts need the other cells of the run and are added there.
#'
#' @param bam path to a bam file. If NULL (default), the bins are the QDNAseq bin annotations and the reads are
#'   counted from the bedpe fragments.
#' @param genome genome assembly: 'hg38', 'hg19', 'hs1' or 'mm10' (no default)
#' @param bedpe path to the accompanying bedpe file. If NULL, ploidy estimation is skipped (then \code{bam} is
#'   needed: give \code{bam}, \code{bedpe} or both).
#' @param bin.size bin size in bp (default 500000)
#' @param min_length minimum fragment length (bp) for ploidy estimation (default 50)
#' @param max_length maximum fragment length (bp) for ploidy estimation and the all-pairs counts; NULL (default)
#'   uses the cell's 99th percentile
#' @param tag_overlap length (bp) of the Tn5 target-site duplication trimmed from the fragment ends (default 10)
#' @param dup_window tolerance (bp) for shared starts and ends in \code{filter.bed} (default 0)
#' @param overlap_nse NULL (default), or the near-start exclusion (bp) for all-pairs overlap counting. If given, the
#'   result carries an attribute "overlap": a list with the per-bin all-pairs counts (\code{pairs}), the
#'   fragment starts per 50 bp tile (\code{tiles}) and the length cap used (\code{max_length}).
#' @param segment_by_arm if TRUE, segment each chromosome arm on its own (\code{segment_reads}, \code{unit}); FALSE
#'   (default) as up to 1.16.0.
#' @param exclude_acro_p if TRUE, leave the short arms of the acrocentric chromosomes out of the segmentation
#'   (FALSE by default here; \code{process.batch} passes TRUE by default)
#'
#' @return a data frame with one row per bin: QDNAseq annotations, the uncorrected counts
#'   (\code{uncorrected.reads}), the corrected reads (\code{reads}, sum 10,000), with a bedpe \code{reads_filtered}
#'   and the per-bin counts of the ploidy estimate (\code{Count.Over}, \code{Count.Upstream}, ...), \code{bin_ratio} and
#'   \code{est_ploidy} (from the bedpe), the segmentation (\code{ubh_tx}), \code{bin.depth} (\code{reads / ubh_tx}),
#'   \code{bedpe_file}, \code{cell_id} and, with a bedpe, the duplicate counts \code{dup_fragments},
#'   \code{dup_same} and \code{dup_opp}. Fewer than 100 fragments in the length window give NA bins.
#' @examples
#' \dontrun{
#' # one cell; process.batch() is the function to use for a run
#' cell <- process.cell(bedpe = "individualBams/cell-R03-C05.bedpe.gz", genome = "hg38")
#' }
#' @export
process.cell <- function(bam = NULL, genome, bedpe = NULL, bin.size = 500000, min_length = 50, max_length = NULL, tag_overlap = 10, dup_window = 0, overlap_nse = NULL,
                         segment_by_arm = FALSE, exclude_acro_p = FALSE) {
  songbird_deprecated('process.cell', 'process.batch()')
  .process.cell(bam = bam, genome = genome, bedpe = bedpe, bin.size = bin.size, min_length = min_length,
                max_length = max_length, tag_overlap = tag_overlap, dup_window = dup_window, overlap_nse = overlap_nse,
                segment_by_arm = segment_by_arm, exclude_acro_p = exclude_acro_p)
}

# Internal copy of process.cell() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.process.cell <- function(bam = NULL, genome, bedpe = NULL, bin.size = 500000, min_length = 50, max_length = NULL, tag_overlap = 10, dup_window = 0, overlap_nse = NULL,
                         segment_by_arm = FALSE, exclude_acro_p = FALSE) {

  # Load bin data — from BAM or from QDNAseq annotations
  if (!is.null(bam)) {
    reads <- load_cell(bam, binSize = bin.size, genome)
    reads.cor <- convert_long(reads)
    reads.cor$reads <- (reads.cor$reads / sum(reads.cor$reads, na.rm = TRUE)) * 10000
    reads.cor$bam_file <- bam
  } else {
    reads.cor <- bin_annotations(bin.size, genome)
  }

  # Estimate ploidy from BEDPE, or mark as absent
  overlap <- NULL
  if (!is.null(bedpe)) {
    reads.cor <- estimate.ploidy(bedpe, reads.cor, min_length, max_length, tag_overlap, dup_window, overlap_nse = overlap_nse)
    overlap <- attr(reads.cor, 'overlap')
    reads.cor$bedpe_file <- bedpe
  } else {
    reads.cor$bedpe_file <- NA
    reads.cor$est_ploidy <- NA
  }
  # Without a BAM, QDNAseq names no sample: take the cell ID from the bedpe file name (the key that
  # check_bam_bedpe_pairs uses), so that bedpe-only runs get their cell IDs as column names (1.7.0)
  if (is.null(bam) && !is.null(bedpe)) {
    reads.cor$cell_id <- sub('(\\.bam)?\\.bedpe(\\.gz)?$', '', basename(bedpe))
  }

  if(sum(!is.na(reads.cor$reads))>100){
    # 1.17.0: segmentation per chromosome arm; short arms of acrocentric chromosomes left out like filtered bins
    filt <- reads.cor$reads_filtered %in% TRUE
    if(length(filt) != length(reads.cor$reads)) filt <- rep(FALSE, length(reads.cor$reads))
    unit <- NULL
    if(segment_by_arm || exclude_acro_p){
      au <- bin_arm_units(reads.cor$chromosome, reads.cor$start, reads.cor$end, genome)
      if(segment_by_arm) unit <- au$unit
      if(exclude_acro_p) filt <- filt | au$excluded
    }
    reads.cor$ubh_tx <- segment_reads(reads.cor$reads, filt, unit = unit)
    reads.cor$bin.depth <- reads.cor$reads / reads.cor$ubh_tx
  }else{
    reads.cor$ubh_tx <- NA
    reads.cor$bin.depth <- NA
  }
  attr(reads.cor, 'overlap') <- overlap
  return(reads.cor)
}

#' estimate.ploidy
#'
#' Estimates a cell's ploidy from its fragments. For each fragment, the starts of other fragments are counted
#' in an overlap window just upstream of its start (\code{count.overlaps}); a fragment that starts there
#' overlaps the reference, so it comes from another copy. That density is compared with the density of
#' starts in an upstream background window, which contains all copies. Per bin, r = overlap density /
#' background density estimates (k - 1)/k, and the cell's ploidy is 1/(1 - mean r) over bins with
#' mappability >= 90, bases >= 90 and QDNAseq \code{use}. Fragments whose total count (overlap + background)
#' is above the cell's 99th percentile are left out, to protect against focal amplifications.
#' @import data.table
#'
#' @param bedpe path to the bedpe file
#' @param bin_data bin annotations: a QDNAseq object (bedpe-only input) or a data frame of bins with reads
#' @param min_length minimum fragment length (bp); also the width of the overlap window
#' @param max_length maximum fragment length (bp); NULL uses the cell's 99th percentile
#' @param tag_overlap length (bp) of the Tn5 target-site duplication trimmed from the fragment ends
#' @param dup_window tolerance (bp) for shared starts and ends in \code{filter.bed}
#' @param overlap_nse NULL, or the near-start exclusion (bp) for all-pairs overlap counting; if given, the
#'   all-pairs counts and start tiles are attached as attribute "overlap" (see \code{process.cell})
#'
#' @return \code{bin_data} as a data frame, with per-bin counts (Bin.Reads, Count.Over, Count.Upstream,
#'   Norm.Count.Over, Norm.Count.Upstream, ...), the per-bin ratio \code{bin_ratio} and the cell's
#'   \code{est_ploidy}
#' @noRd
estimate.ploidy <- function(bedpe, bin_data, min_length, max_length, tag_overlap, dup_window = 0, overlap_nse = NULL){
  no_bam <- FALSE
  if(typeof(bin_data)=='S4'){
    bins <- bin_data
    bin_data <- bin_data@data
    no_bam <- TRUE
  }

  bin_data$binName <- paste0('chr', bin_data$chromosome, '_', bin_data$start)

  missing_cols <- c("binName", "Bin.Reads", "Count.Upstream", "Norm.Count.Upstream",
                    "Count.Over", "Norm.Count.Over", "Bin.Coverage", "Avg.Length",
                    "Num.Doublets", "Olap.Count", "Bin.Prop.Doublets", "Bin.Quality",
                    "bin_ratio", "est_ploidy", 'reads', 'uncorrected.reads', 'ubh_tx')

  # Load bed and get QC and Ploidy Estimation Metrics, filter for length & handle empty bedpes
  bed <- load.preprocess.bed(bedpe, tag_overlap, dup_window)
  if(!data.table::is.data.table(bed) || nrow(bed) == 0 || !('Length' %in% names(bed))){
    # an empty fragment file (e.g. a cell without passing reads): NA bins, as for fewer than 100 fragments
    bin_data[setdiff(missing_cols, 'binName')] <- NA
    return(bin_data)
  }
  sisters <- attr(bed, 'sisters')            # counted before filter.bed; lost when bed is subset below
  if(is.null(max_length)){
    max_length <- min(max(bed$Length, na.rm = T), quantile(bed$Length, .99)) # Strip out any extremely long reads (misaligns)
  }
  binSize <- max(bin_data$end-bin_data$start) + 1

  # All-pairs overlap counts (all fragment lengths up to the cap; see overlapPairs.R)
  overlap <- NULL
  if(!is.null(overlap_nse) && data.table::is.data.table(bed) && nrow(bed) > 1 && is.finite(max_length)){
    frag <- overlap_fragments(bed, max_length, overlap_nse)
    pairs <- count_fragment_pairs(frag, binSize, overlap_nse)
    adj <- count_adjacency(frag, binSize, tag_overlap)        # same-molecule neighbours (QC, adjacency_qc)
    if(nrow(adj) > 0){
      pairs <- merge(pairs, adj, by = c('Chr', 'bin'), all.x = TRUE)
      pairs[is.na(D_sig), D_sig := 0L]
      pairs[is.na(D_bg), D_bg := 0L]
    }
    overlap <- list(pairs = pairs,
                    tiles = start_tile_counts(frag),
                    max_length = max_length)
    rm(frag, pairs, adj)
  }

  bed <- bed[(Length>min_length) & (Length<max_length),]
  bed$binStart <- floor(bed$Start/binSize)*binSize+1
  bed$binName <- paste0(bed$Chr, '_', bed$binStart)

  if(nrow(bed)< 100){
    bin_data[missing_cols] <- NA
    return(bin_data)
  }

  # Count overlaps & strip the outliers to correct for focal amplifications.
  # Both bounds are inclusive, so at most the top 1% of fragments is dropped. (With `<` and a 99th percentile
  # of 1, only fragments without any overlap were kept, and the estimate was NaN.)
  bed <- count.overlaps(bed, min.size = min_length, max.size = max_length)
  bed[, OlapCount := Count.Over + Count.Upstream]
  bounds <- quantile(bed$OlapCount, c(0.01, 0.99), na.rm = T)
  overlap_bed <- bed[(OlapCount >= bounds[1]) & (OlapCount <= bounds[2]),]

  reads_summary <- bed[
    , .(
      Bin.Reads           = .N
    ),
    by = binName
  ]

  bed_summary <- overlap_bed[
    , .(
      Count.Upstream      = sum(Count.Upstream,      na.rm = TRUE),
      Norm.Count.Upstream = sum(Norm.Count.Upstream, na.rm = TRUE),
      Count.Over          = sum(Count.Over,          na.rm = TRUE),
      Norm.Count.Over     = sum(Norm.Count.Over,     na.rm = TRUE),
      Bin.Coverage        = sum(Length,              na.rm = TRUE),
      Avg.Length          = mean(Length,             na.rm = TRUE),
      Num.Doublets        = sum(doublet,             na.rm = TRUE),
      Olap.Count          = sum(OlapCount,           na.rm = TRUE)
    ),
    by = binName
  ]

  match_idx <- match(bin_data$binName, bed_summary$binName)
  bin_data <- cbind(bin_data, bed_summary[match_idx,-c('binName')], reads_summary[match_idx, -c('binName'),drop = F])

  if(no_bam){
    counts <- matrix(bin_data$Bin.Reads, ncol = 1)
    counts[is.na(counts)] <- 0
    pheno_data <- data.frame(
      reads = sum(bin_data$Bin.Reads, na.rm = T),
      used.reads = sum(bin_data$Bin.Reads, na.rm = T),
      stringsAsFactors = FALSE
    )
    pheno_data_anno <- Biobase::AnnotatedDataFrame(pheno_data)

    reads <- methods::new("QDNAseqReadCounts",
                 bins = bins,
                 counts = counts,
                 phenodata = pheno_data_anno)
    reads <- QDNAseq::applyFilters(reads, verbose = F)
    reads <- QDNAseq::estimateCorrection(reads)
    reads <- QDNAseq::applyFilters(reads, chromosomes = NA, verbose = F)
    reads <- QDNAseq::correctBins(reads)
    bin_data$reads <- reads@assayData$copynumber
    bin_data$reads <- (bin_data$reads/sum(bin_data$reads, na.rm = T))*10000
    bin_data$uncorrected.reads <- bin_data$Bin.Reads
  }
  # Bins that QDNAseq filtered have no corrected reads. They are set to 0 below; keep their positions, so that the
  # segmentation can leave them out (1.10.0)
  bin_data$reads_filtered <- is.na(bin_data$reads)
  bin_data$reads[is.na(bin_data$reads)] <- 0

  # Get Doublet Proportion per bin & calc prop available genome
  bin_data$Bin.Coverage <- bin_data$Bin.Coverage / (bin_data$end - bin_data$start)
  bin_data$Bin.Prop.Doublets <- bin_data$Num.Doublets / bin_data$Bin.Reads
  bin_data$Bin.Quality <- bin_data$Bin.Coverage/bin_data$Bin.Prop.Doublets

  # Estimate the ploidy using high quality bins
  bin_selection <- (bin_data$mappability >= 90) & (bin_data$bases >= 90) & bin_data$use
  selector <- bin_selection
  selector[is.na(selector)] <- FALSE
  ratios <- bin_data$Norm.Count.Over / bin_data$Norm.Count.Upstream
  ratios[!selector] <- NA
  ratios[!is.finite(ratios)] <- NA

  bin_data$bin_ratio <- ratios
  bin_data$est_ploidy <- 1/(1-(mean(bin_data$bin_ratio, na.rm = T)))
  # per-cell counts of artefactual duplicates (one value per cell, repeated per bin as est_ploidy is)
  if(!is.null(sisters)){
    bin_data$dup_fragments <- sisters[['fragments']]
    bin_data$dup_same <- sisters[['same']]
    bin_data$dup_opp <- sisters[['opp']]
  }
  attr(bin_data, 'overlap') <- overlap

  rm(list = setdiff(ls(), "bin_data"))
  gc()
  return(bin_data)
}

#' convert_long
#'
#' @param reads reads object from QDNASeq
#'
#' @return table of reads for each cell
#' @noRd
convert_long <- function(reads){
  uncorReads <- reads$reads
  reads <- reads$reads.cor
  metadata <- reads@featureData@data

  # Add the corrected reads
  table <- reads@assayData$copynumber
  out_table <- c()
  for(i in 1:ncol(table)){
    new_dat <- metadata
    new_dat$reads <- table[,i]
    new_dat$cell_id <- colnames(table)[i]
    out_table <- rbind(out_table, new_dat)
  }

  # Add the raw reads
  table <- uncorReads@assayData$counts
  out_table$uncorrected.reads <- table[,1]
  return(out_table)
}


#' bin_annotations
#'
#' Loads the QDNAseq bin annotations of a genome, with mappability as a number. The annotation packages
#' (\code{QDNAseq.hg38}, \code{QDNAseq.hg19}, \code{QDNAseq.hs1}, \code{QDNAseq.mm10}) are suggested, not imported:
#' only the one of the genome in use must be installed.
#'
#' @param bin.size bin size in bp
#' @param genome genome assembly (hg38, hg19, hs1 or mm10)
#'
#' @return the QDNAseq \code{AnnotatedDataFrame} of the bins
#' @noRd
bin_annotations <- function(bin.size, genome){
  pkg <- paste0('QDNAseq.', genome)
  if(!requireNamespace(pkg, quietly = TRUE)){
    stop('the bin annotations of ', genome, ' need the package ', pkg, ' (see the README, "Install")')
  }
  bins <- QDNAseq::getBinAnnotations(binSize = bin.size / 1000, genome = genome, verbose = FALSE)
  bins@data$mappability <- as.numeric(bins@data$mappability)
  bins
}

#' load_cell
#'
#' Bins the reads of one bam file with QDNAseq and corrects them for GC content and mappability.
#'
#' @param bamPath path to the bam file
#' @param binSize size of the bins in bp
#' @param genome genome to use for binning
#'
#' @return a list with the filtered QDNAseq read counts (\code{reads}) and the corrected copy numbers
#'   (\code{reads.cor})
#' @noRd
load_cell <- function(bamPath, binSize, genome){
  bins <- bin_annotations(binSize, genome)
  reads <- QDNAseq::binReadCounts(bins, bamfiles = bamPath, pairedEnds = T, verbose = F)
  reads <- QDNAseq::applyFilters(reads, verbose = F)
  reads <- QDNAseq::estimateCorrection(reads, )
  reads <- QDNAseq::applyFilters(reads, chromosomes = NA, verbose = F)
  reads.cor <- QDNAseq::correctBins(reads)
  return(list(reads = reads, reads.cor = reads.cor))
}

#' ubh_segment
#'
#' Segments a cell's binned reads with the unbalanced Haar wavelet transform (package unbalhaar).
#'
#' @param values GC- and mappability-corrected reads per bin; NA bins are skipped and bridged
#' @param unit NULL, or one unit label per bin (see \code{segment_reads})
#'
#' @return the segmented (piecewise constant) values, one per bin
#' @noRd
ubh_segment <- function(values, unit = NULL){

  # Strip NAs and save their position
  out <- rep(NA, length(values))
  real_idxs <- which(!is.na(values))
  filt_values <- values[!is.na(values)]
  init_sigma <- calc_madOffset(filt_values)

  # Run UBH: on the whole vector, or (1.17.0) on each unit (chromosome arm) with the noise level and the threshold of
  # the whole vector: hard.thresh uses sigma * sqrt(2 log n) with n the length of its input, so sigma is scaled to keep
  # n = all bins of the cell
  if(is.null(unit)){
    transform <- unbalhaar::best.unbal.haar(filt_values)
    transform.filt <- unbalhaar::hard.thresh(transform, init_sigma)
    reconstr <- unbalhaar::reconstr(transform.filt)
  }else{
    u <- as.character(unit)[real_idxs]
    n_all <- length(filt_values)
    reconstr <- filt_values
    for(g in unique(u)){
      ii <- which(u == g)
      if(length(ii) < 2) next
      s_eff <- init_sigma * sqrt(log(n_all) / log(length(ii)))
      reconstr[ii] <- unbalhaar::reconstr(unbalhaar::hard.thresh(unbalhaar::best.unbal.haar(filt_values[ii]), s_eff))
    }
  }
  reconstr[(filt_values == 0) | (reconstr < 0)] = 0
  out[real_idxs] <- reconstr

  # Bridge the exclusion regions by setting NAs to their next value
  na_idx <- which(is.na(values))
  next_idx <- na_idx + 1
  next_idx[next_idx > length(out)] <- length(out)-1
  if(is.null(unit)){
    out[na_idx] <- out[next_idx]
  }else{
    # 1.17.0: only from the same unit (the next bin, else the previous one), never across a unit border
    un <- as.character(unit)
    prev_idx <- pmax(na_idx - 1, 1)
    out[na_idx] <- ifelse(un[next_idx] == un[na_idx], out[next_idx], ifelse(un[prev_idx] == un[na_idx], out[prev_idx], NA))
  }

  # Singlets which are far higher than the main distribution are likely true values, but make sure that ubh hasn't mis-estimated them
  # These are probs from focal amplifications where evidence is low, but CN fidelity is important
  bin_var <- var(out[(out > quantile(out, 0.05, na.rm = T)) & (out < quantile(out, 0.95, na.rm = T))])
  if(is.null(unit)){
    shift_idx <- which(c(0, diff(out)) != 0)
    singlets <- shift_idx[out[shift_idx] != out[shift_idx + 1]]
    from <- singlets - 1
  }else{
    # 1.17.0: a singlet is a one-bin segment inside its unit. Inside the unit it differs from both neighbours; at the
    # first (last) bin of a unit it differs from the next (previous) bin of the unit, which belongs to a segment of 2 or
    # more bins. A smoothed singlet takes the value of that in-unit neighbour.
    n <- length(out)
    eq <- function(i, j) { ok <- i >= 1 & i <= n & j >= 1 & j <= n; r <- rep(FALSE, length(i)); r[ok] <- un[i[ok]] == un[j[ok]] & isTRUE_v(out[i[ok]] == out[j[ok]]); r }
    su <- function(i, j) { ok <- i >= 1 & i <= n & j >= 1 & j <= n; r <- rep(FALSE, length(i)); r[ok] <- un[i[ok]] == un[j[ok]]; r }
    i <- seq_len(n)
    has_p <- su(i, i - 1); has_n <- su(i, i + 1)
    dp <- has_p & !eq(i, i - 1); dn <- has_n & !eq(i, i + 1)
    inner <- dp & dn
    first <- !has_p & dn & eq(i + 1, i + 2)
    last <- !has_n & dp & eq(i - 1, i - 2)
    ok <- is.finite(out)
    singlets <- which((inner | first | last) & ok)
    from <- ifelse(first[singlets], singlets + 1, singlets - 1)
  }

  # Make sure that high singlets actually reflect the underlying value - UBH can overestimate them
  is_peak <- (abs(out[singlets] - values[singlets]) > bin_var) & (out[singlets] > quantile(out, 0.9, na.rm = T))
  is_peak[is.na(is_peak)] <- FALSE
  peak_singlets <- singlets[is_peak]
  out[peak_singlets] <- values[peak_singlets]

  # Singlets which are within the main distribution are likely errors, so smooth them out
  is_main <- out[singlets] < quantile(out, 0.9, na.rm = T)
  is_main[is.na(is_main)] <- FALSE
  main_singlets <- singlets[is_main]
  if(is.null(unit)){
    main_singlets[main_singlets >= length(out)] <- length(out)-1
    main_singlets <- main_singlets[main_singlets > 1]
    out[main_singlets] <- out[main_singlets - 1]
  }else{
    out[main_singlets] <- out[from[is_main]]
  }
  return(out)
}

# element-wise TRUE for comparisons that may hold NA
isTRUE_v <- function(x) !is.na(x) & x

#' segment_reads
#'
#' Segments a cell's corrected reads with \code{ubh_segment}, without the bins that QDNAseq filtered. Up to
#' 1.9.0 these bins went into the segmentation as 0 reads, and the wavelet transform made breakpoints around
#' them (G1 cells of a cell line: 126 breakpoints instead of 73). Now they are NA for the segmentation, which bridges
#' them, and they get the value 0 afterwards, as before, so that "segmented > 0" still means "bin with depth".
#'
#' @param reads corrected reads per bin (filtered bins hold 0)
#' @param filtered logical, TRUE for the bins that QDNAseq filtered; NULL: no bin is left out
#' @param unit NULL (whole genome, as up to 1.16.0), or one unit label per bin (the chromosome arm, rowData
#'   \code{arm_unit}): each unit is segmented on its own with the noise level and threshold of the whole cell, and no
#'   segment crosses a unit border (1.17.0)
#'
#' @return the segmented values, one per bin; 0 at the filtered bins
#' @noRd
segment_reads <- function(reads, filtered = NULL, unit = NULL){
  filtered <- if(is.null(filtered)) rep(FALSE, length(reads)) else filtered %in% TRUE
  if(!is.null(unit) && length(unit) != length(reads)) stop('segment_reads: unit must have one value per bin')
  values <- reads
  values[filtered] <- NA
  if(sum(!is.na(values)) <= 100){
    # too few bins are left: segment as before (with units, the filtered and excluded bins still get 0)
    out <- ubh_segment(reads)
    if(!is.null(unit)) out[filtered] <- 0
    return(out)
  }
  out <- ubh_segment(values, unit)
  out[filtered] <- 0
  out
}

#' calc_madOffset
#'
#' @param values vector of values to calculate the MAD offset
#' @return MAD offset
#' @noRd
calc_madOffset <- function(values){
  values <- values[!is.na(values)]
  offset <- utils::tail(values, -1)
  values <- utils::head(values, -1)
  return(stats::mad(sqrt(2)*abs(offset - values)))
}

#' load.preprocess.bed
#'
#' Reads a bedpe file and turns read pairs into fragments: drops pairs whose mates map to the same strand,
#' takes the fragment ends from the two 5' read ends, keeps chromosomes 1-22, X and Y, flags doublets,
#' trims \code{tag_overlap} bp from the fragment end, and removes artefactual duplicates (\code{filter.bed}).
#' @import data.table
#'
#' @param bedpe_file path to the bedpe file (\code{bedtools bamtobed -bedpe -mate1}, optionally gzipped)
#' @param tag_overlap length (bp) of the Tn5 target-site duplication trimmed from the fragment end
#' @param tolerance tolerance (bp) for shared starts and ends in \code{filter.bed}
#'
#' @return a data.table of fragments: Chr, Start, End, Name, doublet, Length, Strandedness; attribute
#'   \code{sisters} holds the counts of \code{count_sisters}
#' @noRd
load.preprocess.bed <- function(bedpe_file, tag_overlap, tolerance){
  # Load bed and get QC and Ploidy Estimation Metrics
  bedpe <- tryCatch({data.table::fread(bedpe_file, sep = '\t')},
                    error = function(e) {
                      warning(paste0("Empty Bedpe file :", bedpe_file, ". Returning empty data frame."))
                      return(data.frame(Chr1 = character(0), Start1 = integer(0), End1 = integer(0),
                                        Chr2 = character(0), Start2 = integer(0), End2 = integer(0),
                                        Name = character(0), Score = numeric(0),
                                        R1_direction = character(0), R2_direction = character(0)))})
  if (nrow(bedpe) == 0) {return(bedpe)}
  colnames(bedpe) <-  c("Chr1", "Start1", "End1", "Chr2", "Start2", "End2",
                        "Name", "Score", "R1_direction", "R2_direction")

  # Remove the FF and RR reads before creating the bed file
  bedpe <- bedpe[R1_direction!=R2_direction,]

  # Only grab the 5' end of the fragments for the most reliable start and end positions
  bed <- bedpe[, {
    plus_minus  <- R1_direction == "+" & R2_direction == "-"
    minus_plus  <- R1_direction == "-" & R2_direction == "+"

    frag_start <- fcase(
      plus_minus,  pmin(Start1, End2),    # both 5' ends: Start1 and End2
      minus_plus,  pmin(End1,   Start2),  # both 5' ends: End1 and Start2
      default =     NA_integer_
    )

    frag_end <- fcase(
      plus_minus,  pmax(Start1, End2),
      minus_plus,  pmax(End1,   Start2),
      default =    NA_integer_
    )

    .(Chr   = Chr1,
      Start = frag_start,
      End   = frag_end,
      Name  = paste0(Name, ":", R1_direction, "/", R2_direction))
  }]

  # Grab the first three characters of the chromosome names to see if its prefixed properly. If not add chr
  chr_prefix <- substr(bed$Chr, 1, 3)
  if(sum(grepl('chr', chr_prefix)) == 0){
    bed$Chr <- paste0('chr', bed$Chr)
  }

  bed <- bed[grep('(chr[0-9]+|X|Y)$', bed$Chr),] # Remove all decoy and alt contigs

  # Count doublets prior to trimming the Tn5 overlap
  bed$doublet <- is.doublet(bed, min.tag.overlap = tag_overlap-1, max.tag.overlap = tag_overlap)
  bed$End <- bed$End - tag_overlap
  bed[, Length := End - Start]
  bed[, Strandedness := extractStrandedness(Name, 3)]

  # Remove negative length beds after oeverlap removal - these ones also had inappropriate 3' alignments
  bed <- bed[Length > 0]

  # Count the artefactual duplicates before they are removed (1.11.0; descriptive, see tn5_loading)
  sisters <- count_sisters(bed)

  # Remove the artifactual duplications
  bed <- filter.bed(bed, tol = tolerance)
  data.table::setattr(bed, 'sisters', sisters)
  return(bed)
}

#' count_sisters
#'
#' Counts the artefactual duplicates of a cell before \code{filter.bed} removes them. Two fragments of the same
#' orientation (R1/R2 strands) that share an exact start, or an exact end, are products of one DNA molecule
#' ("sisters"): in the 2026-11 tests they came from Tn5 complexes that cut one strand only (poorly loaded
#' Tn5). Fragments of opposite orientations that share a position occur at the rate of independent
#' fragments, so their number is the chance level.
#'
#' @param bed fragments with Chr, Start, End and Strandedness, before \code{filter.bed}
#'
#' @return a named numeric vector: \code{fragments}; \code{same}, the fragments beyond the first in every group
#'   of one orientation that shares a start, plus the same for ends; \code{opp}, the number of starts, plus the
#'   number of ends, that fragments of both orientations share. NA counts when the input cannot be used.
#' @noRd
count_sisters <- function(bed){
  out <- c(fragments = NROW(bed), same = NA_real_, opp = NA_real_)
  if(!data.table::is.data.table(bed) || nrow(bed) < 2 ||
     !all(c('Chr', 'Start', 'End', 'Strandedness') %in% names(bed))){
    return(out)
  }
  one_side <- function(pos){
    groups <- bed[, .(n = .N), by = c('Chr', pos, 'Strandedness')]
    sites <- groups[, .(n_orient = .N), by = c('Chr', pos)]
    c(sum(groups$n - 1), sum(sites$n_orient > 1))
  }
  s <- one_side('Start')
  e <- one_side('End')
  out[['same']] <- s[1] + e[1]
  out[['opp']] <- s[2] + e[2]
  out
}

#' filter.bed
#'
#' Removes artefactual duplicates that standard duplicate marking misses: fragments that share a start, or
#' an end, with another fragment of the same orientation (R1/R2 strands). In 2026-11 tests such
#' same-orientation shared sites were 3-10 times more frequent than opposite-orientation ones, and they
#' inflate the overlap counts. Opposite-orientation shared sites occur at the rate expected for independent
#' fragments (Tn5 hotspots on different copies) and are kept. Every fragment is compared with all others of
#' the same chromosome and orientation, not only with its neighbour in start order. Of a group of
#' fragments sharing a start one is kept, and likewise for a shared end.
#'
#' @param bed a data.table with columns Chr, Start, End and Strandedness (as made by load.preprocess.bed)
#' @param tol positions that differ by at most \code{tol} bp count as shared (0 = identical positions)
#'
#' @return \code{bed} without the duplicates, sorted by Chr, Start, End and Strandedness
#' @noRd
filter.bed <- function(bed, tol = 0) {
  if(nrow(bed) < 2){
    return(bed)
  }
  n <- nrow(bed)
  same_group <- function(o) {
    ch <- bed$Chr[o]; st <- bed$Strandedness[o]
    c(FALSE, ch[-1] == ch[-n] & st[-1] == st[-n])
  }

  # Shared starts: in start order within chromosome and orientation; drop the earlier of each close pair
  o <- order(bed$Chr, bed$Strandedness, bed$Start, bed$End)
  close_start <- same_group(o) & c(Inf, diff(bed$Start[o])) <= tol
  drop_start <- o[which(close_start) - 1]

  # Shared ends: in end order within chromosome and orientation; drop the later of each close pair
  o <- order(bed$Chr, bed$Strandedness, bed$End, bed$Start)
  close_end <- same_group(o) & c(Inf, diff(bed$End[o])) <= tol
  drop_end <- o[close_end]

  drop <- unique(c(drop_start, drop_end))
  if(length(drop) > 0){
    bed <- bed[-drop, ]
  }
  setorder(bed, Chr, Start, End, Strandedness)
  return(bed)
}

#' extractStrandedness
#'
#' @param readName name for each read pulled from the bed file
#' @param n number of characters to count back to get strandedness
#'
#' @return read orientation from the last n characters of the read name
#' @noRd
extractStrandedness <- function(readName, n){
  readName.count <- nchar(readName)
  return(substr(readName, readName.count - n + 1, readName.count))
}

#' is.doublet
#'
#' @param bed a data frame formatted as a bed file with fragment positions (before the Tn5 duplication is trimmed
#'   and before \code{filter.bed})
#' @param min.tag.overlap smallest length of the tagmentation read overlap (\code{tag_overlap - 1}: 9 nt by default)
#' @param max.tag.overlap largest length of the tagmentation read overlap (\code{tag_overlap}: 10 nt by default)
#'
#' @return a boolean for each read if it is a doublet, i.e. comes from 2 successful sequential tagmentation events
#' @noRd
is.doublet <- function(bed, min.tag.overlap, max.tag.overlap){
  read.starts <- GenomicRanges::GRanges(seqnames = bed$Chr,
                                        ranges = IRanges::IRanges(start = bed$Start+min.tag.overlap, end = bed$Start+max.tag.overlap))
  read.ends <- GenomicRanges::GRanges(seqnames = bed$Chr,
                                      ranges = IRanges::IRanges(start = bed$End, end = bed$End))

  return(GenomicRanges::countOverlaps(read.starts, read.ends)>0)
}

#' count.overlaps
#'
#' For each fragment (the reference), counts the starts of other fragments with
#' \code{min.size < Length < max.size} in two windows:
#' \itemize{
#'   \item over window \code{[Start - min.size, Start - excl.window]}: such a fragment covers the reference
#'     start, so it comes from another copy;
#'   \item upstream window \code{[Start - 2 max.size, Start - max.size]}: such a fragment ends before the
#'     reference starts, so fragments of all copies, the reference's own included, can start there.
#' }
#' Densities are counts divided by the window widths (number of positions).
#'
#' @param bed a data.table of fragments (Chr, Start, End, Length), after \code{filter.bed}
#' @param min.size minimum fragment length (bp); also the width of the over window
#' @param max.size maximum fragment length (bp); also the width of the upstream window
#' @param excl.window the over window ends this many bp before the reference start (default 1: only
#'   fragments starting at the same position are excluded)
#'
#' @return \code{bed} with columns Count.Upstream, Count.Over, Norm.Count.Upstream and Norm.Count.Over
#' @noRd
count.overlaps <- function(bed, min.size, max.size, excl.window = 1) {
  # bed <- tmp2
  upstream.ranges <- IRanges::IRanges(start = bed$Start - max.size * 2,
                                      end = bed$Start - max.size)
  upstream.counting <- GenomicRanges::GRanges(seqnames = bed$Chr,
                                              ranges = upstream.ranges)

  overlap.ranges <- IRanges::IRanges(start = bed$Start - min.size,
                                     end = bed$Start - excl.window)
  over.counting <- GenomicRanges::GRanges(seqnames = bed$Chr,
                                          ranges = overlap.ranges)

  bed.sized <- bed[bed$Length > min.size & bed$Length < max.size, ]
  counting.ranges <- IRanges::IRanges(start = bed.sized$Start,
                                      end = bed.sized$Start)
  for.counting <- GenomicRanges::GRanges(seqnames = bed.sized$Chr,
                                         ranges = counting.ranges)

  counted.over.overlaps <- GenomicRanges::countOverlaps(over.counting, for.counting)
  counted.upstream.overlaps <- GenomicRanges::countOverlaps(upstream.counting, for.counting)

  # Densities per position: divide by the number of positions in each window (the over window
  # [Start - min.size, Start - excl.window] has min.size - excl.window + 1 positions, not min.size - excl.window)
  data.out <- data.frame(Count.Upstream = counted.upstream.overlaps,
                         Count.Over = counted.over.overlaps,
                         Norm.Count.Upstream = counted.upstream.overlaps / IRanges::width(upstream.ranges),
                         Norm.Count.Over = counted.over.overlaps / IRanges::width(overlap.ranges))
  data.out <- cbind(bed, data.out)
  return(data.out)
}

