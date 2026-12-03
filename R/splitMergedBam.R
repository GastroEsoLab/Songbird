# Per-cell fragment files straight from a merged DLP+ BAM.
#
# Reproduces bam_preprocessing/preprocess_mergedBam.sh without per-cell BAM files:
#   samtools view -q 30 -f 3 -F 3072 | sinto filterbarcodes (cells from the @CO CB: header lines)
#   per cell: samtools sort -n | fixmate -rm | sort | markdup -r | sort -n | bedtools bamtobed -bedpe -mate1 | bgzip
# The rules of fixmate/markdup/bamtobed that matter here were checked against samtools 1.19 and bedtools 2.31 on
# synthetic BAMs (tests/testthat/test-split-merged-bam.R compares the output line by line with that pipeline).

#' split_merged_bam
#'
#' Writes one bgzip-compressed bedpe fragment file per cell from one or more merged BAM files, such as the DLP+
#' pipeline's \code{all_cells_bulk.bam} and \code{all_cells_bulk_control.bam}, in which every read carries its cell
#' in a tag (\code{CB}). No per-cell BAM files are made: each merged BAM is read once, contig by contig, through its
#' index. The output reproduces \code{bam_preprocessing/preprocess_mergedBam.sh}:
#' \itemize{
#'   \item \strong{cells}: those listed in the BAM header as \code{@CO CB:<cell>} lines (as \code{CellIDGenerator.R}),
#'     unless \code{cells} is given;
#'   \item \strong{reads} (\code{samtools view -q 30 -f 3 -F 3072}, then \code{fixmate -r}): paired, properly paired,
#'     mapping quality \code{>= min_mapq}, and not unmapped, secondary, supplementary or marked duplicate;
#'   \item \strong{fragments}: read pairs with both mates passing (mates on different contigs included);
#'   \item \strong{duplicates} (\code{samtools markdup -r}, within each cell): pairs whose two mates have the same
#'     contigs, unclipped 5' ends (soft and hard clips) and strands, whichever mate is read 1. Of each set the pair with
#'     the highest sum of base qualities \code{>= 15} over both reads (soft-clipped bases included; a missing quality
#'     string counts 255 per base) is kept; ties go to the read name that comes first in byte order. Pairs whose two
#'     reads both fail QC (flag 0x200) are not deduplicated, as \code{markdup} leaves them out by default;
#'   \item \strong{columns} (\code{bedtools bamtobed -bedpe -mate1}): read 1's chromosome, 0-based start and end;
#'     the same for read 2; read name; the lower of the two mapping qualities; read 1's strand; read 2's strand.
#' }
#' Rows are in the contig order of the BAM header(s), sorted by start within a contig, with pairs whose mates lie on
#' different contigs last; the shell pipeline orders them by read name. Apart from row order the lines are the same,
#' with these deliberate exceptions, all on input that does not occur in DLP+ BWA output or that
#' \code{process.batch} (\code{load.preprocess.bed}) drops anyway:
#' \itemize{
#'   \item an end-of-file artefact of \code{bedtools bamtobed -bedpe}: when a cell's name-sorted file ends with an
#'     unpaired read, bedtools writes the read before it once more, paired with itself (at most one line per cell,
#'     sometimes in place of its proper pair). Six test cells rebuilt from their merged BAM (5.5 million fragments)
#'     matched the shell pipeline's files apart from one such line;
#'   \item same-strand (FF/RR) pairs are deduplicated by the same unordered rule as other pairs; \code{markdup} keys
#'     them on which mate is read 1 and on the right mate's unclipped end. \code{load.preprocess.bed} drops FF/RR pairs;
#'   \item read names that \code{samtools sort -n} treats as equal (numbers differing only in leading zeros) lose
#'     their pairs in the shell pipeline; here they are written;
#'   \item reads with neither or both of the read-1/read-2 flags are counted as orphans.
#' }
#' Cells without any fragment get no file; they are listed in a warning and in \code{split_summary.tsv}.
#'
#' Provenance, so that \code{outdir} stays self-contained once the BAMs are archived:
#' \itemize{
#'   \item \code{split_manifest.tsv} in \code{outdir} gets one row per call (rows accumulate over resumed runs):
#'     \code{date}, \code{status}, \code{songbird_version}, \code{r_version}; \code{bam}, \code{bam_bytes},
#'     \code{bam_mtime} and \code{bam_index} (absolute paths, sizes in bytes, modification times and index files of
#'     the input BAMs, separated by \code{;} when there are several); \code{cell_tag}, \code{min_mapq},
#'     \code{subdir}, \code{overwrite}; \code{cells_requested}, \code{cells_to_write} (not done before),
#'     \code{cells_written} (cells given a fragment file in this call), \code{cells_without_fragments},
#'     \code{fragments_written}; and \code{tmpdir}. \code{status} is \code{completed}, or \code{stopped} for a call
#'     that ended in an error or was interrupted after its arguments were checked and its metadata files copied
#'     (the row is written on exit, with the written-cell and fragment counts empty; fragment files written before
#'     the stop stay and a resumed call skips them). A call with nothing left to write adds a \code{completed} row
#'     with zero counts. A call stopped by an invalid argument or a metadata conflict writes nothing;
#'   \item \code{metadata_files} are copied into \code{outdir/metadata/} under the file names they were given (a
#'     symbolic link is copied as its target's content, under the link's name), and
#'     \code{metadata/metadata_manifest.tsv} records each copy: \code{source} (absolute path as given, links not
#'     resolved), \code{source_resolved} (links resolved), \code{source_mtime}, \code{copied} (absolute path),
#'     \code{bytes}, \code{md5} (\code{tools::md5sum}) and \code{date}. A file already there with the same md5 is not
#'     copied again (and recorded once); a file there with other content is never overwritten: the call stops before
#'     any file is copied or any read is processed.
#' }
#'
#' Memory: a worker holds one contig group's passing reads (base qualities are read again only for duplicate
#' candidates), about 1.4 KB per read at its peak. Contigs are packed into at least 24 groups, so chromosome 1 forms a
#' group of its own whatever \code{cores} is, and the total scales with \code{cores}. Measured: a 12 GB merged BAM
#' (49 cells, about 117 million passing reads) peaked at 13 GB in the chromosome 1 worker; allow about that much per
#' worker for BAMs of this size. Disk: temporary text about the size of the uncompressed output, in a temporary folder
#' (\code{.split_tmp_*}) inside \code{tmpdir}, removed at the end.
#'
#' @param bam path(s) to coordinate-sorted, indexed (\code{.bai} or \code{.csi}) merged BAM file(s). Give all BAMs of
#'   a library in one call: a cell's reads in several files are combined and deduplicated together. A file given twice
#'   is used once.
#' @param outdir output directory. Fragment files are written to
#'   \code{file.path(outdir, subdir, paste0(cell, ".bam.bedpe.gz"))}, the layout of the shell pipeline, together with
#'   \code{CellIDList.txt} (all cells written so far), \code{split_summary.tsv} (counts per cell),
#'   \code{split_manifest.tsv} (one row per call) and, with \code{metadata_files}, the folder \code{metadata/}
#' @param cells cell IDs to write; \code{NULL} (default) takes the \code{@CO CB:} lines of the BAM header(s)
#' @param cell_tag the read tag holding the cell ID
#' @param min_mapq minimum mapping quality of each mate
#' @param cores number of contig groups processed in parallel (\code{parallel::mclapply}; 1 on Windows)
#' @param subdir subdirectory of \code{outdir} for the fragment files
#' @param overwrite if \code{FALSE} (default), cells already done (a fragment file exists, or the summary records no
#'   fragments) are skipped, so an interrupted run can be resumed. Rerun with \code{TRUE} after changing the inputs or
#'   \code{min_mapq}.
#' @param verbose print progress messages
#' @param metadata_files \code{NULL} (default) or paths of small tables that belong with the BAMs, such as the DLP+
#'   \code{alignment_metrics.csv.gz} and \code{hmmcopy_metrics.csv.gz}. They are copied into
#'   \code{file.path(outdir, "metadata")} under the file names given here (which must differ from each other; a
#'   symbolic link keeps its own name) and listed with their md5 in \code{metadata/metadata_manifest.tsv}. Read them
#'   back with \code{\link{read_well_metadata}}.
#' @param tmpdir an existing folder in which the temporary folder is created (default \code{outdir}, which is created
#'   if needed). Choose one on a disk with room for about the uncompressed output; it is removed at the end of the
#'   call.
#'
#' @return invisibly, a data.table with one row per cell written in this call: \code{cell_id}, \code{reads} (records
#'   passing the read filter), \code{pairs} (read pairs before duplicate removal), \code{duplicates} (pairs removed),
#'   \code{fragments} (rows written; \code{pairs - duplicates}), \code{orphans} (passing reads whose mate did not
#'   pass), \code{multi} (reads of a read name seen more than once as read 1 or read 2, e.g. the same reads in two
#'   input BAMs; not written) and \code{file} (\code{NA} for cells without fragments). \code{reads = 2 pairs +
#'   orphans + multi}.
#'
#' @examples
#' \dontrun{
#' split_merged_bam("sample_1/alignment/all_cells_bulk.bam", "sample_1_fragments", cores = 8)
#' # with the DLP+ metrics kept next to the fragments, and the temporary text on another disk
#' split_merged_bam("sample_1/alignment/all_cells_bulk.bam", "sample_1_fragments", cores = 8,
#'                  metadata_files = c("sample_1/alignment/alignment_metrics.csv.gz",
#'                                     "sample_1/hmmcopy/hmmcopy_metrics.csv.gz"),
#'                  tmpdir = "/scratch")
#' # then the default pipeline starts from the fragment files
#' bedpes <- list.files("sample_1_fragments/individualBams", pattern = "bedpe", full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = "hg38")
#' }
#' @export
split_merged_bam <- function(bam, outdir, cells = NULL, cell_tag = 'CB', min_mapq = 30L, cores = 4L,
                             subdir = 'individualBams', overwrite = FALSE, verbose = TRUE,
                             metadata_files = NULL, tmpdir = outdir){
  for(p in c('Rsamtools', 'GenomicAlignments', 'IRanges', 'GenomicRanges')){
    if(!requireNamespace(p, quietly = TRUE)) stop('split_merged_bam needs the Bioconductor package ', p)
  }
  # arguments
  if(!is.character(bam) || length(bam) == 0 || anyNA(bam)) stop('bam must be one or more file paths')
  if(!all(file.exists(bam))) stop('BAM file(s) not found: ', paste(bam[!file.exists(bam)], collapse = ', '))
  same <- duplicated(normalizePath(bam))
  if(any(same)){
    warning('the same BAM file was given more than once; it is read once')
    bam <- bam[!same]
  }
  if(length(min_mapq) != 1 || is.na(min_mapq) || min_mapq < 0) stop('min_mapq must be a single number >= 0')
  if(length(cores) != 1 || is.na(cores) || cores < 1) stop('cores must be a single number >= 1')
  cores <- as.integer(cores)
  if(.Platform$OS.type == 'windows') cores <- 1L
  if(length(cell_tag) != 1 || !grepl('^[A-Za-z][A-Za-z0-9]$', cell_tag)) stop('cell_tag must be a two-character SAM tag')
  if(length(outdir) != 1 || is.na(outdir)) stop('outdir must be one path')
  if(!is.character(tmpdir) || length(tmpdir) != 1 || is.na(tmpdir)) stop('tmpdir must be one path')
  if(!dir.exists(tmpdir) && canonical_path(tmpdir) != canonical_path(outdir)){
    stop('tmpdir does not exist: ', tmpdir)
  }
  metadata_files <- check_metadata_files(metadata_files)
  say <- function(...) if(verbose) message(sprintf(...))
  for(b in bam){
    if(!isTRUE(tryCatch({Rsamtools::idxstatsBam(b); TRUE}, error = function(e) FALSE))){
      stop('no usable index (.bai or .csi) for ', b, '; create one with samtools index or Rsamtools::indexBam()')
    }
  }

  # cells
  if(is.null(cells)){
    cells <- unique(unlist(lapply(bam, header_cells, cell_tag = cell_tag)))
    if(length(cells) == 0) stop('no @CO ', cell_tag, ': lines in the BAM header(s); pass the cell IDs as cells')
  }
  if(!is.character(cells) || length(cells) == 0 || anyNA(cells) || any(cells == '')) stop('cells must be non-empty, non-NA character IDs')
  cells <- unique(cells)
  if(any(grepl('[/\\\\]', cells))) stop('cell IDs must not contain path separators')
  out_dir <- file.path(outdir, subdir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  n_meta <- copy_metadata_files(metadata_files, outdir)
  if(n_meta > 0) say('copied %d metadata file(s) to %s', n_meta, file.path(outdir, 'metadata'))
  if(!dir.exists(tmpdir)) stop('tmpdir does not exist: ', tmpdir)
  # one split_manifest.tsv row per call from here on: 'completed' at the end, or 'stopped' (written on exit; a
  # failure to write it is ignored so that it never hides the error) when the call ends in an error or is
  # interrupted, so that fragment files written by a failed call keep a trace. manifest() reads todo, sm and status
  # as they are when it runs.
  todo <- NULL; sm <- NULL; status <- 'stopped'
  manifest <- function() append_tsv_rows(split_manifest_row(bam, cells, todo, sm, cell_tag, min_mapq, subdir, overwrite,
                                                            tmpdir, status), file.path(outdir, 'split_manifest.tsv'))
  on.exit(if(identical(status, 'stopped')) try(manifest(), silent = TRUE), add = TRUE)
  files <- file.path(out_dir, paste0(cells, '.bam.bedpe.gz'))
  sum_file <- file.path(outdir, 'split_summary.tsv')
  old <- if(file.exists(sum_file)) fread(sum_file, colClasses = list(character = c('cell_id', 'file'))) else NULL
  done_empty <- if(!overwrite && !is.null(old) && 'fragments' %in% names(old)) old[fragments == 0, cell_id] else character(0)
  todo <- if(overwrite) cells else cells[!file.exists(files) & !(cells %in% done_empty)]
  say('%d cells, %d to write', length(cells), length(todo))
  if(length(todo) == 0){
    sm <- summary_template()
    status <- 'completed'
    manifest()
    return(invisible(sm))
  }

  # contigs of all BAM headers in header order; idxstats only balance the groups
  ct <- contig_table(bam)
  if(nrow(ct) == 0) stop('the BAM header(s) list no contigs')
  chunks <- pack_contigs(ct, n_groups = max(24L, 2L * cores))
  targets <- lapply(bam, function(b) names(Rsamtools::scanBamHeader(b, what = 'targets')[[1]]$targets))
  tmp <- tempfile('.split_tmp_', tmpdir = tmpdir)
  if(!dir.create(tmp)) stop('could not create a temporary folder in ', tmpdir)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  say('%d BAM file(s), %d contigs in %d groups, %d workers', length(bam), nrow(ct), length(chunks), cores)

  t0 <- Sys.time()
  args <- list(bams = bam, targets = targets, cells = todo, cell_tag = cell_tag, min_mapq = min_mapq,
               chr_index = stats::setNames(ct$idx, ct$seqnames), tmp = tmp)
  res <- run_parallel(seq_along(chunks), function(j) do.call(split_chunk, c(list(contigs = chunks[[j]]), args)), cores)
  bad <- vapply(res, function(r) is.null(r) || inherits(r, 'error'), TRUE)
  if(any(bad)){
    msg <- unique(vapply(res[bad], function(r) if(is.null(r)) 'a worker died (out of memory?)' else conditionMessage(r), ''))
    stop('split_merged_bam failed for ', sum(bad), ' contig group(s): ', paste(msg, collapse = '; '))
  }
  say('read %d contig groups in %.1f min', length(chunks), as.numeric(difftime(Sys.time(), t0, units = 'mins')))

  # reads not paired within their contig group (mates on other contigs, inconsistent mate fields)
  loose <- rbindlist(lapply(res, `[[`, 'loose'), fill = TRUE)
  stats <- rbindlist(lapply(res, `[[`, 'stats'), fill = TRUE)
  if(nrow(loose) > 0){
    cr <- pair_and_dedup(loose, args$chr_index, bam, cell_tag, min_mapq)
    if(nrow(cr$out) > 0) write_cell_parts(cr$out, file.path(tmp, 'kx'))
    stats <- rbind(stats, cr$stats, fill = TRUE)
    stats <- rbind(stats, cr$loose[, .(orphans = .N), by = cell_id], fill = TRUE)
  }
  if(nrow(stats) == 0 || !('reads' %in% names(stats)) || sum(stats$reads, na.rm = TRUE) == 0){
    stop('no read passed the filters for the requested cells; check cells, cell_tag (', cell_tag, ') and min_mapq (', min_mapq, ')')
  }
  num <- c('reads', 'pairs', 'duplicates', 'fragments', 'orphans', 'multi')
  for(v in setdiff(num, names(stats))) set(stats, j = v, value = 0L)
  sm <- stats[, lapply(.SD, function(x) sum(x, na.rm = TRUE)), by = cell_id, .SDcols = num]
  sm <- merge(data.table(cell_id = todo), sm, by = 'cell_id', all.x = TRUE)
  for(v in num) set(sm, which(is.na(sm[[v]])), v, 0L)
  sm[, file := ifelse(fragments > 0, file.path(out_dir, paste0(cell_id, '.bam.bedpe.gz')), NA_character_)]

  # assemble one file per cell: parts in contig order (k00001, k00002, ...), then cross-contig pairs (kx)
  parts <- sort(list.dirs(tmp, recursive = FALSE))
  ok <- run_parallel(seq_len(nrow(sm)), function(i){
    cl <- sm$cell_id[i]
    target <- file.path(out_dir, paste0(cl, '.bam.bedpe.gz'))
    p <- file.path(parts, paste0(cl, '.txt'))
    p <- p[file.exists(p)]
    if(sm$fragments[i] == 0){
      if(overwrite && file.exists(target)) unlink(target)
      return('empty')
    }
    txt <- file.path(tmp, paste0(cl, '.all.txt'))
    file.create(txt)
    want <- sum(file.size(p))
    file.append(txt, p)
    if(!isTRUE(file.size(txt) == want)) stop('incomplete text for cell ', cl, ' (disk full?)')
    part <- paste0(target, '.part')
    Rsamtools::bgzip(txt, dest = part, overwrite = TRUE)
    unlink(c(txt, p))
    if(!file.rename(part, target)) stop('could not write ', target)
    'ok'
  }, cores)
  bad <- vapply(ok, function(r) !(is.character(r) && length(r) == 1 && r %in% c('ok', 'empty')), TRUE)
  written <- !is.na(sm$file)
  if(any(bad) || !all(file.exists(sm$file[written]))){
    msg <- unique(vapply(ok[bad], function(r) if(is.null(r)) 'a worker died' else if(inherits(r, 'error')) conditionMessage(r) else 'unknown', ''))
    stop('could not write all fragment files: ', paste(msg, collapse = '; '))
  }
  if(any(!written)){
    warning(sprintf('%d cell(s) had no fragments and got no file: %s', sum(!written),
                    paste(utils::head(sm$cell_id[!written], 10), collapse = ', ')), call. = FALSE)
  }

  # bookkeeping: keep earlier rows for cells not rewritten in this call; write via a temporary file
  keep <- if(!is.null(old) && 'cell_id' %in% names(old)) old[!(cell_id %in% sm$cell_id)] else NULL
  write_atomic(rbind(keep, sm, fill = TRUE), sum_file)
  id_file <- file.path(outdir, 'CellIDList.txt')
  ids <- unique(c(if(file.exists(id_file)) fread(id_file, header = FALSE, colClasses = 'character')[[1]], sm$cell_id[written]))
  write_atomic(data.table(ids, ids), id_file, col.names = FALSE)
  status <- 'completed'
  manifest()
  say('wrote %d cells: %s fragments (median %.0f per cell), %s duplicate pairs removed, %s orphan reads, in %.1f min',
      sum(written), format(sum(sm$fragments), big.mark = ','), stats::median(sm$fragments),
      format(sum(sm$duplicates), big.mark = ','), format(sum(sm$orphans), big.mark = ','),
      as.numeric(difftime(Sys.time(), t0, units = 'mins')))
  if(sum(sm$multi) > 0) warning(sum(sm$multi), ' reads had their read name more than once as read 1 or read 2 ',
                                '(the same reads in two inputs?) and were not written', call. = FALSE)
  invisible(sm)
}

summary_template <- function(){
  data.table(cell_id = character(0), reads = integer(0), pairs = integer(0), duplicates = integer(0),
             fragments = integer(0), orphans = integer(0), multi = integer(0), file = character(0))
}

run_parallel <- function(x, f, cores){
  if(cores > 1){
    parallel::mclapply(x, function(i) tryCatch(f(i), error = function(e) e), mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(x, function(i) tryCatch(f(i), error = function(e) e))
  }
}

write_atomic <- function(x, file, ...){
  tmpf <- paste0(file, '.tmp')
  fwrite(x, tmpf, sep = '\t', ...)
  if(!file.rename(tmpf, file)) stop('could not write ', file)
}

# append rows to a tab-separated table (all columns kept as text; new columns are added), via write_atomic
append_tsv_rows <- function(rows, file){
  old <- if(file.exists(file)) fread(file, sep = '\t', colClasses = 'character') else NULL
  new <- as.data.table(lapply(rows, as.character))
  write_atomic(rbind(old, new, fill = TRUE), file)
}

fmt_time <- function(x) format(x, '%Y-%m-%d %H:%M:%S %Z')

# the index file next to a BAM (x.bam.bai, x.bai, x.bam.csi or x.csi), or NA. Only a name ending in .bam has its
# extension replaced, so that a BAM named otherwise is never recorded as its own index.
bam_index_path <- function(b){
  stem <- if(grepl('\\.bam$', b)) sub('\\.bam$', '', b) else NULL
  cand <- c(paste0(b, '.bai'), if(!is.null(stem)) paste0(stem, '.bai'), paste0(b, '.csi'), if(!is.null(stem)) paste0(stem, '.csi'))
  cand <- cand[file.exists(cand) & !dir.exists(cand)]
  if(length(cand)) normalizePath(cand[1]) else NA_character_
}

# a path made absolute, its longest existing part canonical (normalizePath) and the rest appended, so that spellings
# of a folder that does not exist yet ('out', 'out/', './out') compare equal
canonical_path <- function(p){
  p <- path.expand(p)
  rest <- character(0)
  while(!file.exists(p)){
    d <- dirname(p)
    if(identical(d, p)) break
    rest <- c(basename(p), rest)
    p <- d
  }
  rest <- rest[!(rest %in% c('', '.'))]
  base <- normalizePath(p, mustWork = FALSE)
  if(length(rest)) paste(c(sub('[/\\\\]+$', '', base), rest), collapse = '/') else base
}

# one row of split_manifest.tsv; several BAMs are joined with ';'. A 'stopped' call has no written-cell
# or fragment counts (NA), and cells_to_write is NA if it stopped before they were known.
split_manifest_row <- function(bam, cells, todo, sm, cell_tag, min_mapq, subdir, overwrite, tmpdir, status = 'completed'){
  j <- function(x) paste(x, collapse = ';')
  done <- identical(status, 'completed')
  data.table(date = fmt_time(Sys.time()), status = status, songbird_version = songbird_version(),
             r_version = paste(R.version$major, R.version$minor, sep = '.'),
             bam = j(normalizePath(bam)), bam_bytes = j(sprintf('%.0f', file.size(bam))),
             bam_mtime = j(fmt_time(file.mtime(bam))), bam_index = j(vapply(bam, bam_index_path, '')),
             cell_tag = cell_tag, min_mapq = min_mapq, subdir = subdir, overwrite = overwrite,
             cells_requested = length(cells), cells_to_write = if(is.null(todo)) NA_integer_ else length(todo),
             cells_written = if(done) sum(!is.na(sm$file)) else NA_integer_,
             cells_without_fragments = if(done) sum(is.na(sm$file)) else NA_integer_,
             fragments_written = if(done) sprintf('%.0f', sum(as.numeric(sm$fragments))) else NA_character_,
             tmpdir = normalizePath(tmpdir))
}

# validate metadata_files: existing files with distinct names; returns absolute paths that keep the given file names
# (only the folders are resolved, so a symbolic link keeps its own name, not its target's); a path given twice once
check_metadata_files <- function(files){
  if(is.null(files) || length(files) == 0) return(character(0))
  if(!is.character(files) || anyNA(files) || any(files == '')) stop('metadata_files must be file paths')
  miss <- files[!file.exists(files) | dir.exists(files)]
  if(length(miss)) stop('metadata file(s) not found: ', paste(miss, collapse = ', '))
  files <- unique(file.path(normalizePath(dirname(files)), basename(files)))
  nm <- basename(files)
  if(anyDuplicated(nm)){
    stop('metadata_files must have distinct file names (they are copied into one folder); repeated: ',
         paste(unique(nm[duplicated(nm)]), collapse = ', '))
  }
  if('metadata_manifest.tsv' %in% nm) stop('metadata_manifest.tsv is the name of the manifest; rename that file')
  files
}

# copy metadata files into <outdir>/metadata and record them in metadata_manifest.tsv. Every target is
# checked before anything is copied: an identical file (same md5) is skipped, a different one stops the call.
# Returns the number of files copied.
copy_metadata_files <- function(files, outdir){
  if(length(files) == 0) return(0L)
  mdir <- file.path(outdir, 'metadata')
  dest <- file.path(mdir, basename(files))
  src_md5 <- unname(tools::md5sum(files))
  same <- rep(FALSE, length(files))
  there <- file.exists(dest)
  if(any(there)){
    same[there] <- (unname(tools::md5sum(dest[there])) == src_md5[there]) %in% TRUE
    bad <- there & !same
    if(any(bad)){
      stop('metadata file(s) with different content already in ', mdir, ': ', paste(basename(files[bad]), collapse = ', '),
           '. Existing files are never overwritten; give the new files other names or move the old ones away.')
    }
  }
  dir.create(mdir, recursive = TRUE, showWarnings = FALSE)
  man_file <- file.path(mdir, 'metadata_manifest.tsv')
  recorded <- if(file.exists(man_file)) fread(man_file, sep = '\t', colClasses = 'character')$copied else character(0)
  rows <- list()
  for(i in seq_along(files)){
    if(same[i] && normalizePath(dest[i]) %in% recorded) next
    if(!same[i]){
      part <- paste0(dest[i], '.part')
      if(!file.copy(files[i], part, overwrite = TRUE, copy.date = TRUE)) stop('could not copy ', files[i], ' to ', mdir)
      if(!identical(unname(tools::md5sum(part)), src_md5[i])){
        unlink(part)
        stop('the copy of ', files[i], ' differs from the source (disk full?)')
      }
      if(!file.rename(part, dest[i])) stop('could not write ', dest[i])
    }
    rows[[length(rows) + 1L]] <- data.table(source = files[i], source_resolved = normalizePath(files[i]),
                                            source_mtime = fmt_time(file.mtime(files[i])),
                                            copied = normalizePath(dest[i]), bytes = sprintf('%.0f', file.size(files[i])),
                                            md5 = src_md5[i], date = fmt_time(Sys.time()))
  }
  if(length(rows)) append_tsv_rows(rbindlist(rows), man_file)
  sum(!same)
}

# cell IDs from the header's @CO lines (CellIDGenerator.R: '.*CB:(.*)')
header_cells <- function(bam, cell_tag = 'CB'){
  h <- Rsamtools::scanBamHeader(bam, what = 'text')[[1]]$text
  co <- unlist(h[names(h) == '@CO'], use.names = FALSE)
  co <- co[grepl(paste0(cell_tag, ':'), co, fixed = TRUE)]
  ids <- unique(sub(paste0('.*', cell_tag, ':'), '', co))
  ids[nzchar(ids)]
}

# contigs of all BAM headers (first BAM's order, then new ones), with mapped reads from idxstats where available
contig_table <- function(bams){
  tg <- rbindlist(lapply(seq_along(bams), function(i){
    t <- Rsamtools::scanBamHeader(bams[i], what = 'targets')[[1]]$targets
    data.table(seqnames = names(t), seqlength = as.numeric(t), rank = i * 1e7 + seq_along(t))
  }))
  if(nrow(tg) == 0) return(data.table(seqnames = character(0)))
  ct <- tg[, .(seqlength = max(seqlength), rank = min(rank)), by = seqnames][order(rank)][, idx := .I]
  st <- rbindlist(lapply(bams, function(b) tryCatch({
    s <- Rsamtools::idxstatsBam(b); data.table(seqnames = as.character(s$seqnames), mapped = as.numeric(s$mapped))
  }, error = function(e) NULL)))
  ct[, mapped := 0]
  if(nrow(st) > 0){
    m <- st[, .(mapped = sum(mapped)), by = seqnames]
    ct[m, mapped := i.mapped, on = 'seqnames']
  }
  # weights only balance the groups; every contig is read. Without counts, weight by length.
  ct[, weight := if(sum(mapped) > 0) pmax(mapped, 1) else seqlength]
  ct[, .(seqnames, seqlength, idx, weight)]
}

# pack contigs into groups of about total / n_groups weight (a big contig forms its own group)
pack_contigs <- function(ct, n_groups){
  o <- ct[order(-weight)]
  cap <- max(sum(o$weight) / n_groups, 1)
  grp <- integer(nrow(o)); load <- numeric(0)
  for(i in seq_len(nrow(o))){
    j <- which(load + o$weight[i] <= cap)[1]
    if(is.na(j)){ load <- c(load, o$weight[i]); grp[i] <- length(load) } else { load[j] <- load[j] + o$weight[i]; grp[i] <- j }
  }
  split(o[, .(seqnames, seqlength)], grp)
}

scan_flags <- function(){
  Rsamtools::scanBamFlag(isPaired = TRUE, isProperPair = TRUE, isUnmappedQuery = FALSE,
                         isSecondaryAlignment = FALSE, isSupplementaryAlignment = FALSE, isDuplicate = FALSE)
}

# read the passing records of the given contigs (or windows) from every BAM. Without qualities unless asked.
scan_reads <- function(bams, targets, gr_dt, cells, cell_tag, min_mapq, what){
  use_tf <- length(cells) <= 500L   # Rsamtools' tag filter is a linear search per read
  out <- list()
  for(i in seq_along(bams)){
    g <- gr_dt[seqnames %in% targets[[i]]]
    if(nrow(g) == 0) next
    prm <- list(which = GenomicRanges::GRanges(g$seqnames, IRanges::IRanges(g$start, g$end)), flag = scan_flags(),
                mapqFilter = as.integer(min_mapq), tag = cell_tag, what = what)
    if(use_tf){ tf <- list(cells); names(tf) <- cell_tag; prm$tagFilter <- tf }
    x <- unname(Rsamtools::scanBam(bams[i], param = do.call(Rsamtools::ScanBamParam, prm)))
    out <- c(out, x[vapply(x, function(r) length(r$qname) > 0, TRUE)])
  }
  out
}

# one contig group, read from every BAM: pair, deduplicate, write per-contig parts; returns per-cell stats and the
# reads not paired here (mates on other contigs, or inconsistent mate fields)
split_chunk <- function(contigs, bams, targets, cells, cell_tag, min_mapq, chr_index, tmp){
  x <- scan_reads(bams, targets, contigs[, .(seqnames, start = 1L, end = seqlength)], cells, cell_tag, min_mapq,
                  what = c('qname', 'flag', 'rname', 'pos', 'mapq', 'cigar'))
  if(length(x) == 0) return(list(stats = NULL, loose = NULL))
  rd <- rbindlist(lapply(x, function(r) data.table(qname = r$qname, flag = r$flag, chr = as.character(r$rname),
                                                     pos = r$pos, mapq = r$mapq, cigar = r$cigar,
                                                     cell_id = as.character(r$tag[[cell_tag]]))))
  rm(x)
  rd <- rd[cell_id %chin% cells]
  if(nrow(rd) == 0) return(list(stats = NULL, loose = NULL))
  rd <- read_ends(rd)
  st_reads <- rd[, .(reads = .N), by = cell_id]
  # read names on two contigs of this group go to the global pass, with all cross-contig pairs, so that those are
  # deduplicated together and written in a fixed place
  xchr <- rd[, .(nchr = uniqueN(chr)), by = .(cell_id, qname)][nchr > 1L, .(cell_id, qname)]
  xl <- rd[xchr, on = .(cell_id, qname), nomatch = NULL]
  rd <- rd[!xchr, on = .(cell_id, qname)]
  pd <- pair_and_dedup(rd, chr_index, bams, cell_tag, min_mapq, targets = targets)
  rm(rd)
  if(nrow(pd$out) > 0) write_cell_parts(pd$out, tmp, chr_index)
  list(stats = rbind(st_reads, pd$stats, fill = TRUE), loose = rbind(pd$loose, xl))
}

# strand, reference width, unclipped 5' end and QC-fail state of each read
read_ends <- function(rd){
  rd[, rev := bitwAnd(flag, 16L) > 0L]
  rd[, r1 := bitwAnd(flag, 64L) > 0L & bitwAnd(flag, 128L) == 0L]
  rd[, r2 := bitwAnd(flag, 128L) > 0L & bitwAnd(flag, 64L) == 0L]
  rd[, qcfail := bitwAnd(flag, 512L) > 0L]
  rd[, width := GenomicAlignments::cigarWidthAlongReferenceSpace(cigar)]
  rd[, lead := 0L][, trail := 0L]
  clip <- which(grepl('[SH]', rd$cigar))
  if(length(clip)){
    cg <- rd$cigar[clip]
    clip_sum <- function(s) vapply(regmatches(s, gregexpr('[0-9]+', s)), function(v) sum(as.integer(v)), 0L)
    set(rd, clip, 'lead', clip_sum(sub('^((?:[0-9]+[SH])*).*$', '\\1', cg, perl = TRUE)))
    set(rd, clip, 'trail', clip_sum(sub('^.*?((?:[0-9]+[SH])*)$', '\\1', cg, perl = TRUE)))
  }
  rd[, u5 := ifelse(rev, pos + width - 1L + trail, pos - lead)]
  rd
}

# samtools markdup's score of a read: sum of base qualities >= 15 (soft-clipped bases are in QUAL and count);
# a missing quality string ('*', stored as 0xFF) counts 255 per base
qual_score <- function(q){
  if(length(q) == 0) return(integer(0))
  v <- methods::as(q, 'IntegerList')
  s <- as.integer(sum(v[v >= 15L]))
  miss <- all(v < 0L)
  s[miss] <- 255L * as.integer(lengths(v))[miss]
  s
}

# base-quality scores of the given reads (cell_id, qname, r1, chr, pos, width), read again from small windows
fetch_scores <- function(need, bams, cell_tag, min_mapq, targets){
  win <- GenomicRanges::reduce(GenomicRanges::GRanges(need$chr, IRanges::IRanges(need$pos, need$pos + pmax(need$width, 1L) - 1L)))
  wd <- data.table(seqnames = as.character(GenomicRanges::seqnames(win)), start = GenomicRanges::start(win), end = GenomicRanges::end(win))
  x <- scan_reads(bams, targets, wd, unique(need$cell_id), cell_tag, min_mapq, what = c('qname', 'flag', 'qual'))
  sc <- rbindlist(lapply(x, function(r) data.table(qname = r$qname, r1 = bitwAnd(r$flag, 64L) > 0L,
                                                     cell_id = as.character(r$tag[[cell_tag]]), score = qual_score(r$qual))))
  sc <- unique(sc, by = c('cell_id', 'qname', 'r1'))
  sc[need, on = .(cell_id, qname, r1), score]
}

# pair mates by (cell, read name); remove duplicate pairs per cell; build the bedpe columns
pair_and_dedup <- function(rd, chr_index, bams, cell_tag, min_mapq, targets = NULL){
  if(is.null(targets)) targets <- lapply(bams, function(b) names(Rsamtools::scanBamHeader(b, what = 'targets')[[1]]$targets))
  cnt <- rd[, .(n1 = sum(r1), n2 = sum(r2), n = .N), by = .(cell_id, qname)]
  good <- cnt[n1 == 1L & n2 == 1L & n == 2L, .(cell_id, qname)]
  multi <- cnt[n1 > 1L | n2 > 1L, .(cell_id, qname)]
  a <- rd[r1 == TRUE][good, on = .(cell_id, qname), nomatch = NULL]
  b <- rd[r2 == TRUE][good, on = .(cell_id, qname), nomatch = NULL]
  p <- merge(a, b, by = c('cell_id', 'qname'), suffixes = c('1', '2'))
  rest <- rd[!good, on = .(cell_id, qname)]
  st_multi <- rest[multi, on = .(cell_id, qname), nomatch = NULL][, .(multi = .N), by = cell_id]
  loose <- rest[!multi, on = .(cell_id, qname)]
  # duplicate key: the two ends ordered by (contig index, unclipped 5' end, strand)
  ci1 <- chr_index[p$chr1]; ci2 <- chr_index[p$chr2]
  sw <- ci2 < ci1 | (ci2 == ci1 & (p$u52 < p$u51 | (p$u52 == p$u51 & p$rev2 < p$rev1)))
  p[, `:=`(kc_lo = ifelse(sw, ci2, ci1), k_lo = ifelse(sw, u52, u51), k_lo_rev = ifelse(sw, rev2, rev1),
           kc_hi = ifelse(sw, ci1, ci2), k_hi = ifelse(sw, u51, u52), k_hi_rev = ifelse(sw, rev1, rev2),
           qc_both = qcfail1 & qcfail2)]
  keys <- c('cell_id', 'kc_lo', 'k_lo', 'k_lo_rev', 'kc_hi', 'k_hi', 'k_hi_rev')
  p[, n_key := .N, by = c(keys, 'qc_both')]
  p[qc_both == TRUE, n_key := 1L]   # samtools markdup leaves QC-fail reads out of duplicate marking by default
  ndup <- data.table(cell_id = character(0), duplicates = integer(0))
  npairs <- p[, .(pairs = .N), by = cell_id]
  dup <- p[n_key > 1L]
  if(nrow(dup) > 0){
    need <- rbind(dup[, .(cell_id, qname, r1 = TRUE, chr = chr1, pos = pos1, width = width1)],
                  dup[, .(cell_id, qname, r1 = FALSE, chr = chr2, pos = pos2, width = width2)])
    s <- fetch_scores(need, bams, cell_tag, min_mapq, targets)
    if(anyNA(s)) stop('internal: base qualities not found for ', sum(is.na(s)), ' duplicate candidates')
    n <- nrow(dup)
    dup[, pscore := s[seq_len(n)] + s[n + seq_len(n)]]
    setorderv(dup, c(keys, 'pscore', 'qname'), order = c(rep(1L, length(keys)), -1L, 1L))   # C-locale string order
    kept <- dup[, .SD[1L], by = keys]
    ndup <- dup[, .(duplicates = .N - 1L), by = keys][, .(duplicates = sum(duplicates)), by = cell_id]
    p <- rbind(p[n_key == 1L], kept[, names(p), with = FALSE])
  }
  out <- p[, .(cell_id, chr1, start1 = pos1 - 1L, end1 = pos1 - 1L + width1, chr2, start2 = pos2 - 1L,
               end2 = pos2 - 1L + width2, name = qname, score = pmin(mapq1, mapq2),
               strand1 = ifelse(rev1, '-', '+'), strand2 = ifelse(rev2, '-', '+'))]
  st <- merge(npairs, ndup, by = 'cell_id', all = TRUE)
  st <- merge(st, out[, .(fragments = .N), by = cell_id], by = 'cell_id', all = TRUE)
  st <- merge(st, st_multi, by = 'cell_id', all = TRUE)
  list(out = out, stats = st, loose = loose)
}

# write rows per contig and cell: <dir>/k<contig index>/<cell>.txt, or <dir>/<cell>.txt if chr_index is NULL
write_cell_parts <- function(out, dir, chr_index = NULL){
  setorderv(out, c('cell_id', 'chr1', 'start1', 'chr2', 'start2', 'name'))
  if(is.null(chr_index)){
    dir.create(dir, showWarnings = FALSE)
    for(cl in unique(out$cell_id)) fwrite(out[cell_id == cl, !'cell_id'], file.path(dir, paste0(cl, '.txt')), sep = '\t',
                                          col.names = FALSE, quote = FALSE)
    return(invisible())
  }
  for(ch in unique(out$chr1)){
    d <- file.path(dir, sprintf('k%05d', chr_index[[ch]]))
    dir.create(d, showWarnings = FALSE)
    o <- out[chr1 == ch]
    for(cl in unique(o$cell_id)) fwrite(o[cell_id == cl, !'cell_id'], file.path(d, paste0(cl, '.txt')), sep = '\t',
                                        col.names = FALSE, quote = FALSE)
  }
  invisible()
}
