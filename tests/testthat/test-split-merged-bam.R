skip_if_not_installed('Rsamtools')
skip_if_not_installed('GenomicAlignments')

out_lines <- function(dir, cl) read_bedpe_lines(file.path(dir, 'individualBams', paste0(cl, '.bam.bedpe.gz')))
out_names <- function(dir, cl) sub('^([^\t]*\t){6}([^\t]*).*', '\\2', out_lines(dir, cl))

# hand-built merged BAM: every documented rule, with the expected kept / dropped read names
hand_cases <- function(){
  q <- function(ch, n = 20) strrep(ch, n)
  c(
    # cellA: duplicates of p01 (lower quality; R1/R2 swapped; soft clip), score, MAPQ, filters
    sam_pair('p01_ref', 'cellA', 'chr1', 1001, 1201, cig1 = '20M', cig2 = '20M'),
    sam_pair('p02_dupLowQ', 'cellA', 'chr1', 1001, 1201, cig1 = '20M', cig2 = '20M', qual1 = q('+'), qual2 = q('+')),
    sam_pair('p03_dupSwap', 'cellA', 'chr1', 1201, 1001, rev1 = TRUE, rev2 = FALSE, cig1 = '20M', cig2 = '20M'),
    sam_pair('p04_softclip', 'cellA', 'chr1', 1004, 1201, cig1 = '3S17M', cig2 = '20M'),
    sam_pair('p05_mapq', 'cellA', 'chr1', 2001, 2201, cig1 = '20M', cig2 = '20M', mq2 = 35),
    sam_pair('p06_lowmq_mate', 'cellA', 'chr1', 3001, 3201, cig1 = '20M', cig2 = '20M', mq2 = 10),
    sam_pair('p07_improper', 'cellA', 'chr1', 4001, 4201, cig1 = '20M', cig2 = '20M', proper = FALSE),
    sam_pair('p08_dupflag', 'cellA', 'chr1', 5001, 5201, cig1 = '20M', cig2 = '20M', extra = 1024),
    sam_pair('p09_noCB', NA, 'chr1', 6001, 6201, cig1 = '20M', cig2 = '20M'),
    sam_pair('p10_cellC', 'cellC', 'chr1', 7001, 7201, cig1 = '20M', cig2 = '20M'),
    sam_pair('p15_dupDiffEnd', 'cellA', 'chr1', 1001, 1205, cig1 = '20M', cig2 = '20M'),
    sam_pair('m30', 'cellA', 'chr1', 8001, 8201, cig1 = '20M', cig2 = '20M', mq1 = 30, mq2 = 30),
    sam_pair('m29', 'cellA', 'chr1', 8501, 8701, cig1 = '20M', cig2 = '20M', mq1 = 60, mq2 = 29),
    # hard clip on a forward read, trailing soft/hard clips on a reverse read: same unclipped ends -> duplicates
    sam_pair('h1', 'cellA', 'chr1', 9001, 9201, cig1 = '20M', cig2 = '20M'),
    sam_pair('h2_hardclip', 'cellA', 'chr1', 9004, 9201, cig1 = '3H17M', cig2 = '20M', qual1 = q('5', 17)),
    sam_pair('t1', 'cellA', 'chr1', 9501, 9701, cig1 = '20M', cig2 = '20M'),
    sam_pair('t2_rsoft', 'cellA', 'chr1', 9501, 9701, cig1 = '20M', cig2 = '17M3S', qual2 = q('5')),
    sam_pair('t3_rhard', 'cellA', 'chr1', 9501, 9701, cig1 = '20M', cig2 = '17M3H', qual2 = q('5', 17)),
    # same 5' coordinates on swapped strands: not duplicates
    sam_pair('s_fr', 'cellA', 'chr1', 10001, 10201, cig1 = '20M', cig2 = '20M'),
    sam_pair('s_rf', 'cellA', 'chr1', 9982, 10220, rev1 = TRUE, rev2 = FALSE, cig1 = '20M', cig2 = '20M'),
    # quality threshold 15: q15 (20 x Q15) beats q14 (20 x Q14) although q14 comes first by name
    sam_pair('q14', 'cellA', 'chr1', 11001, 11201, cig1 = '20M', cig2 = '20M', qual1 = q('/'), qual2 = q('/')),
    sam_pair('q15', 'cellA', 'chr1', 11001, 11201, cig1 = '20M', cig2 = '20M', qual1 = q('0'), qual2 = q('0')),
    # QC-fail pairs (both reads 0x200) are not deduplicated and never displace a normal pair
    sam_pair('qc1_normal', 'cellA', 'chr1', 12001, 12201, cig1 = '20M', cig2 = '20M'),
    sam_pair('qc2_fail', 'cellA', 'chr1', 12001, 12201, cig1 = '20M', cig2 = '20M', extra = 512),
    sam_pair('qc3_fail_high', 'cellA', 'chr1', 13001, 13201, cig1 = '20M', cig2 = '20M', extra = 512),
    sam_pair('qc4_normal_low', 'cellA', 'chr1', 13001, 13201, cig1 = '20M', cig2 = '20M', qual1 = q('5'), qual2 = q('5')),
    # a missing quality string counts 255 per base (z_noqual wins although n2_q40 comes first by name)
    sam_pair('z_noqual', 'cellA', 'chr1', 14001, 14201, cig1 = '20M', cig2 = '20M', qual1 = '*', qual2 = '*'),
    sam_pair('n2_q40', 'cellA', 'chr1', 14001, 14201, cig1 = '20M', cig2 = '20M'),
    # mates on two contigs: written; the same fragment with R1/R2 swapped is a duplicate; the mirror locus is not
    sam_pair('x1', 'cellA', 'chr1', 20001, 5001, cig1 = '20M', cig2 = '20M', chr2 = 'chr2'),
    sam_pair('x2_swap_low', 'cellA', 'chr2', 5001, 20001, rev1 = TRUE, rev2 = FALSE, cig1 = '20M', cig2 = '20M', chr2 = 'chr1',
             qual1 = q('5')),
    sam_pair('x3', 'cellA', 'chr1', 30001, 40001, cig1 = '20M', cig2 = '20M', chr2 = 'chr2'),
    # x4: chr1 40020 (-) with chr2 30001 (+), vs x3: chr1 30001 (+) with chr2 40020 (-); ordering ends by position
    # alone, ignoring the contig, would give both the same key
    sam_pair('x4_other_locus', 'cellA', 'chr1', 40001, 30001, rev1 = TRUE, rev2 = FALSE, cig1 = '20M', cig2 = '20M', chr2 = 'chr2',
             qual1 = q('5')),
    # secondary and supplementary records of p05's read 1 are filtered
    sprintf('p05_mapq\t%d\tchr1\t9001\t60\t20M\t=\t2201\t0\t%s\t%s\tCB:Z:cellA', 1 + 2 + 64 + 32 + 256, strrep('A', 20), q('I')),
    sprintf('p05_mapq\t%d\tchr1\t9501\t60\t10H10M\t=\t2201\t0\t%s\t%s\tCB:Z:cellA', 1 + 2 + 64 + 32 + 2048, strrep('A', 10), q('I', 10)),
    # cellB: same coordinates as cellA (not duplicates across cells); R1 downstream; ties by byte order
    sam_pair('p11_cellB', 'cellB', 'chr1', 1001, 1201, cig1 = '20M', cig2 = '20M'),
    sam_pair('p12_rev_mate1', 'cellB', 'chr1', 8201, 8001, rev1 = TRUE, rev2 = FALSE, cig1 = '20M', cig2 = '20M'),
    sam_pair('p13_dupTie', 'cellB', 'chr1', 1001, 1201, cig1 = '20M', cig2 = '20M'),
    sam_pair('p14_chr2', 'cellB', 'chr2', 1001, 1301, cig1 = '20M', cig2 = '20M'),
    sam_pair('A:1:9', 'cellB', 'chr1', 3001, 3201, cig1 = '20M', cig2 = '20M'),
    sam_pair('A:1:10', 'cellB', 'chr1', 3001, 3201, cig1 = '20M', cig2 = '20M'),
    sam_pair('o1_orphan', 'cellB', 'chr1', 4001, 4201, cig1 = '20M', cig2 = '20M', mq1 = 5))   # read 2 passes alone
}
kept_A <- c('p01_ref', 'p05_mapq', 'p15_dupDiffEnd', 'm30', 'h1', 't1', 's_fr', 's_rf', 'q15', 'qc1_normal', 'qc2_fail',
            'qc3_fail_high', 'qc4_normal_low', 'z_noqual', 'x1', 'x3', 'x4_other_locus')
kept_B <- c('p11_cellB', 'p12_rev_mate1', 'p14_chr2', 'A:1:10')

test_that('split_merged_bam applies every documented filter, pairing and duplicate rule (hand-built cases)', {
  dir <- withr::local_tempdir()
  bam <- write_test_bam(c(sam_header(c('cellA', 'cellB', 'cellE')), hand_cases()), file.path(dir, 'merged.bam'))
  expect_warning(sm <- split_merged_bam(bam, file.path(dir, 'out'), cores = 2, verbose = FALSE), 'no fragments.*cellE')
  expect_setequal(out_names(file.path(dir, 'out'), 'cellA'), kept_A)
  expect_setequal(out_names(file.path(dir, 'out'), 'cellB'), kept_B)
  a <- out_lines(file.path(dir, 'out'), 'cellA')
  expect_true('chr1\t1000\t1020\tchr1\t1200\t1220\tp01_ref\t60\t+\t-' %in% a)
  expect_true('chr1\t2000\t2020\tchr1\t2200\t2220\tp05_mapq\t35\t+\t-' %in% a)          # score = lower MAPQ
  expect_true('chr1\t20000\t20020\tchr2\t5000\t5020\tx1\t60\t+\t-' %in% a)              # mates on two contigs
  expect_true('chr1\t8200\t8220\tchr1\t8000\t8020\tp12_rev_mate1\t60\t-\t+' %in% out_lines(file.path(dir, 'out'), 'cellB'))
  # summary: exact counts, and reads = 2 pairs + orphans + multi, fragments = pairs - duplicates
  setkey(sm, cell_id)
  expect_equal(sm['cellA', duplicates], 9L)    # p02 p03 p04, h2, t2 t3, q14, n2_q40, x2_swap_low
  expect_equal(sm['cellA', orphans], 2L)       # read 1 of p06 and of m29
  expect_equal(sm['cellB', duplicates], 2L)    # p13, A:1:9
  expect_equal(sm['cellB', orphans], 1L)       # read 2 of o1
  expect_equal(sm['cellE', fragments], 0L)
  expect_true(is.na(sm['cellE', file]))
  expect_false(file.exists(file.path(dir, 'out', 'individualBams', 'cellE.bam.bedpe.gz')))
  expect_equal(sm$reads, 2L * sm$pairs + sm$orphans + sm$multi)
  expect_equal(sm$fragments, sm$pairs - sm$duplicates)
  expect_equal(sm['cellA', fragments], length(kept_A))
})

test_that('split_merged_bam equals the shell pipeline on the hand-built cases and on random merged BAMs', {
  skip_if_not(have_cli_tools(), 'samtools (with split -d) and bedtools not available')
  dir <- withr::local_tempdir()
  bam <- write_test_bam(c(sam_header(c('cellA', 'cellB')), hand_cases()), file.path(dir, 'hand.bam'))
  ref <- reference_bedpe(bam, c('cellA', 'cellB'), dir)
  split_merged_bam(bam, file.path(dir, 'hand'), cores = 1, verbose = FALSE)
  for(cl in c('cellA', 'cellB')) expect_same_as_shell(out_lines(file.path(dir, 'hand'), cl), ref[[cl]])
  n_self <- 0
  for(sd in c(3, 11)){
    d <- file.path(dir, paste0('r', sd)); dir.create(d)
    b <- write_test_bam(sim_merged_sam(3000, seed = sd), file.path(d, 'merged.bam'))
    rf <- reference_bedpe(b, c('cellA', 'cellB'), d)
    sm <- split_merged_bam(b, file.path(d, 'out'), cores = 2, verbose = FALSE)
    expect_gt(sum(sm$duplicates), 10)
    for(cl in c('cellA', 'cellB')){
      got <- out_lines(file.path(d, 'out'), cl)
      expect_gt(length(got), 100)
      n_self <- n_self + expect_same_as_shell(got, rf[[cl]])
    }
  }
  expect_lte(n_self, 4)   # bedtools' end-of-file self-pair: at most one per cell
})

test_that('split_merged_bam arguments: min_mapq, cell_tag, cells, overwrite, resume, repeated inputs, validation', {
  dir <- withr::local_tempdir()
  hdr <- sam_header(c('cellA', 'cellB'))
  bam <- write_test_bam(c(hdr, hand_cases()), file.path(dir, 'm.bam'))
  # min_mapq
  suppressWarnings(split_merged_bam(bam, file.path(dir, 'mq40'), min_mapq = 40, cores = 1, verbose = FALSE))
  expect_false('p05_mapq' %in% out_names(file.path(dir, 'mq40'), 'cellA'))
  expect_false('m30' %in% out_names(file.path(dir, 'mq40'), 'cellA'))
  # cell_tag
  xc <- sub('\tCB:Z:', '\tXC:Z:', hand_cases(), fixed = TRUE)
  bxc <- write_test_bam(c(sam_header(c('cellA', 'cellB')), xc), file.path(dir, 'xc.bam'))
  split_merged_bam(bxc, file.path(dir, 'xc'), cells = c('cellA', 'cellB'), cell_tag = 'XC', cores = 1, verbose = FALSE)
  expect_setequal(out_names(file.path(dir, 'xc'), 'cellA'), kept_A)
  expect_error(split_merged_bam(bxc, file.path(dir, 'xc_cb'), cells = 'cellA', cores = 1, verbose = FALSE), 'no read passed')
  # subsets, resume and overwrite keep the bookkeeping of the other cells
  o <- file.path(dir, 'sub')
  split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE)
  split_merged_bam(bam, o, cells = 'cellB', cores = 1, verbose = FALSE)
  expect_equal(nrow(split_merged_bam(bam, o, cores = 1, verbose = FALSE)), 0L)    # all done
  split_merged_bam(bam, o, cells = 'cellB', overwrite = TRUE, cores = 1, verbose = FALSE)
  s <- data.table::fread(file.path(o, 'split_summary.tsv'))
  expect_setequal(s$cell_id, c('cellA', 'cellB'))
  expect_setequal(data.table::fread(file.path(o, 'CellIDList.txt'), header = FALSE)[[1]], c('cellA', 'cellB'))
  # the same file twice is read once
  expect_warning(split_merged_bam(c(bam, bam), file.path(dir, 'twice'), cells = 'cellB', cores = 1, verbose = FALSE), 'more than once')
  expect_setequal(out_names(file.path(dir, 'twice'), 'cellB'), kept_B)
  # the same reads in two different BAMs: counted as multi, not written, with a warning
  b2 <- write_test_bam(c(hdr, sam_pair('p11_cellB', 'cellB', 'chr1', 1001, 1201, cig1 = '20M', cig2 = '20M')), file.path(dir, 'overlap.bam'))
  expect_warning(sm <- split_merged_bam(c(bam, b2), file.path(dir, 'multi'), cells = 'cellB', cores = 1, verbose = FALSE),
                 'more than once as read 1')
  expect_equal(sm$multi, 4L)
  expect_false('p11_cellB' %in% out_names(file.path(dir, 'multi'), 'cellB'))
  # argument validation
  expect_error(split_merged_bam(bam, file.path(dir, 'v'), cells = c('cellA', NA), verbose = FALSE), 'cells')
  expect_error(split_merged_bam(bam, file.path(dir, 'v'), cells = character(0), verbose = FALSE), 'cells')
  expect_error(split_merged_bam(bam, file.path(dir, 'v'), cores = 0, verbose = FALSE), 'cores')
  expect_error(split_merged_bam(bam, file.path(dir, 'v'), min_mapq = NA, verbose = FALSE), 'min_mapq')
})

test_that('split_merged_bam output does not depend on cores; several BAMs are combined per cell', {
  dir <- withr::local_tempdir()
  lines <- sim_merged_sam(800, seed = 7)
  hdr <- lines[startsWith(lines, '@')]; recs <- lines[!startsWith(lines, '@')]
  ball <- write_test_bam(lines, file.path(dir, 'all.bam'))
  split_merged_bam(ball, file.path(dir, 'c1'), cores = 1, verbose = FALSE)
  split_merged_bam(ball, file.path(dir, 'c2'), cores = 2, verbose = FALSE)   # R CMD check allows 2 cores
  rd <- function(d, cl){ con <- gzfile(file.path(d, 'individualBams', paste0(cl, '.bam.bedpe.gz'))); on.exit(close(con)); readLines(con) }
  for(cl in c('cellA', 'cellB')) expect_identical(rd(file.path(dir, 'c2'), cl), rd(file.path(dir, 'c1'), cl))   # same order
  # records split over two BAMs by read name: same output as one BAM
  nm <- sub('\t.*', '', recs)
  half <- nm %in% unique(nm)[c(TRUE, FALSE)]
  b1 <- write_test_bam(c(hdr, recs[half]), file.path(dir, 'part1.bam'))
  b2 <- write_test_bam(c(hdr, recs[!half]), file.path(dir, 'part2.bam'))
  split_merged_bam(c(b1, b2), file.path(dir, 'two'), cores = 2, verbose = FALSE)
  for(cl in c('cellA', 'cellB')) expect_identical(out_lines(file.path(dir, 'two'), cl), out_lines(file.path(dir, 'c1'), cl))
  # without idxstats counts every header contig is still read
  testthat::local_mocked_bindings(idxstatsBam = function(...) data.frame(seqnames = c('chr1', 'chr2'), seqlength = c(2e5, 1e5),
                                                                          mapped = 0, unmapped = 0), .package = 'Rsamtools')
  split_merged_bam(ball, file.path(dir, 'nostats'), cores = 1, verbose = FALSE)
  for(cl in c('cellA', 'cellB')) expect_identical(out_lines(file.path(dir, 'nostats'), cl), out_lines(file.path(dir, 'c1'), cl))
})

test_that('split_merged_bam rejects BAMs without an index or cells', {
  dir <- withr::local_tempdir()
  sam <- file.path(dir, 'x.sam')
  writeLines(c(sam_header(character(0)), sam_pair('p', 'cellA', 'chr1', 1001, 1201)), sam)
  Rsamtools::asBam(sam, file.path(dir, 'x'), overwrite = TRUE, indexDestination = FALSE)
  expect_error(split_merged_bam(file.path(dir, 'x.bam'), file.path(dir, 'o'), verbose = FALSE), 'index')
  Rsamtools::indexBam(file.path(dir, 'x.bam'))
  expect_error(split_merged_bam(file.path(dir, 'x.bam'), file.path(dir, 'o'), verbose = FALSE), 'cells')
})

test_that('split_merged_bam writes a manifest per call, copies metadata files with their md5, and uses tmpdir (TODO Q.D1)', {
  dir <- withr::local_tempdir()
  bam <- write_test_bam(c(sam_header(c('cellA', 'cellB')), hand_cases()), file.path(dir, 'm.bam'))
  src <- file.path(dir, 'raw'); dir.create(src)
  m1 <- file.path(src, 'alignment_metrics.csv.gz'); m2 <- file.path(src, 'hmmcopy_metrics.csv.gz')
  data.table::fwrite(data.frame(cell_id = c('cellA', 'cellB'), total_reads = c(100, 200)), m1)
  data.table::fwrite(data.frame(cell_id = c('cellA', 'cellB'), quality = c(0.9, 0.1)), m2)
  tdir <- file.path(dir, 'scratch'); dir.create(tdir)
  o <- file.path(dir, 'out')
  # the temporary folder is made in tmpdir while the contig groups are read
  seen_tmpdir <- character(0); seen_outdir <- character(0)
  real_run_parallel <- run_parallel
  local_mocked_bindings(run_parallel = function(x, f, cores){
    seen_tmpdir <<- c(seen_tmpdir, list.files(tdir, all.files = TRUE, no.. = TRUE))
    seen_outdir <<- c(seen_outdir, list.files(o, pattern = '^\\.split_tmp_', all.files = TRUE))
    real_run_parallel(x, f, cores)
  })
  sm <- split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE, metadata_files = c(m1, m2), tmpdir = tdir)
  expect_gt(length(seen_tmpdir), 0)
  expect_true(all(startsWith(seen_tmpdir, '.split_tmp_')))
  expect_length(seen_outdir, 0)
  expect_length(list.files(tdir, all.files = TRUE, no.. = TRUE), 0)          # removed at the end
  # manifest: one row for this call
  man <- data.table::fread(file.path(o, 'split_manifest.tsv'), colClasses = 'character')
  expect_equal(nrow(man), 1L)
  expect_identical(man$status, 'completed')
  expect_identical(man$bam, normalizePath(bam))
  expect_identical(man$bam_bytes, sprintf('%.0f', file.size(bam)))
  expect_identical(man$bam_index, normalizePath(paste0(bam, '.bai')))
  expect_identical(man$songbird_version, as.character(utils::packageVersion('Songbird')))
  expect_identical(man$r_version, paste(R.version$major, R.version$minor, sep = '.'))
  expect_identical(man$cell_tag, 'CB')
  expect_identical(man$min_mapq, '30')
  expect_identical(man$subdir, 'individualBams')
  expect_identical(man$cells_requested, '1')
  expect_identical(man$cells_written, '1')
  expect_identical(man$fragments_written, sprintf('%.0f', sum(sm$fragments)))
  expect_identical(man$tmpdir, normalizePath(tdir))
  expect_true(all(c('date', 'bam_mtime', 'overwrite', 'cells_to_write', 'cells_without_fragments') %in% names(man)))
  # metadata: copied byte for byte, recorded with md5
  cp <- file.path(o, 'metadata', basename(c(m1, m2)))
  expect_true(all(file.exists(cp)))
  expect_identical(unname(tools::md5sum(cp)), unname(tools::md5sum(c(m1, m2))))
  mm <- data.table::fread(file.path(o, 'metadata', 'metadata_manifest.tsv'), colClasses = 'character')
  expect_identical(mm$source, normalizePath(c(m1, m2)))
  expect_identical(mm$source_resolved, normalizePath(c(m1, m2)))
  expect_identical(mm$copied, normalizePath(cp))
  expect_identical(mm$md5, unname(tools::md5sum(c(m1, m2))))
  expect_identical(mm$bytes, sprintf('%.0f', file.size(c(m1, m2))))
  expect_true(all(c('date', 'source_mtime') %in% names(mm)))
  expect_identical(read_well_metadata(cp[1], cp[2])$well_quality, c(0.9, 0.1))   # readable from the copies
  # resumed run (default tmpdir = outdir): one more row; the identical metadata file is neither copied nor recorded again.
  # The copy's time is moved back: a new copy would carry m1's time again (copy.date = TRUE)
  t_old <- as.POSIXct('2001-02-03 04:05:06', tz = 'UTC')
  Sys.setFileTime(cp[1], t_old)
  split_merged_bam(bam, o, cores = 1, verbose = FALSE, metadata_files = m1)
  expect_equal(as.numeric(file.mtime(cp[1])), as.numeric(t_old))
  man <- data.table::fread(file.path(o, 'split_manifest.tsv'), colClasses = 'character')
  expect_equal(nrow(man), 2L)
  expect_identical(man$status, c('completed', 'completed'))
  expect_identical(man$cells_requested, c('1', '2'))
  expect_identical(man$cells_written, c('1', '1'))
  expect_identical(man$tmpdir[2], normalizePath(o))
  expect_length(list.files(o, pattern = '^\\.split_tmp_', all.files = TRUE), 0)
  expect_equal(nrow(data.table::fread(file.path(o, 'metadata', 'metadata_manifest.tsv'))), 2L)
  # nothing left to write: still one row, with zero counts
  expect_equal(nrow(split_merged_bam(bam, o, cores = 1, verbose = FALSE)), 0L)
  man <- data.table::fread(file.path(o, 'split_manifest.tsv'), colClasses = 'character')
  expect_equal(nrow(man), 3L)
  expect_identical(man$cells_written[3], '0')
  expect_identical(man$fragments_written[3], '0')
  # a different file of the same name is never overwritten; the call stops before reading any BAM
  m3 <- file.path(dir, 'other', 'alignment_metrics.csv.gz'); dir.create(dirname(m3))
  data.table::fwrite(data.frame(cell_id = 'cellA', total_reads = 999), m3)
  expect_error(split_merged_bam(bam, o, cores = 1, verbose = FALSE, metadata_files = m3), 'different content.*alignment_metrics')
  expect_identical(unname(tools::md5sum(cp[1])), unname(tools::md5sum(m1)))
  expect_equal(nrow(data.table::fread(file.path(o, 'split_manifest.tsv'))), 3L)
  # validation
  expect_error(split_merged_bam(bam, o, verbose = FALSE, metadata_files = c(m1, m3)), 'distinct file names')
  expect_error(split_merged_bam(bam, o, verbose = FALSE, metadata_files = file.path(dir, 'none.csv')), 'not found')
  expect_error(split_merged_bam(bam, file.path(dir, 'o2'), verbose = FALSE, tmpdir = file.path(dir, 'none')), 'tmpdir does not exist')
  expect_false(dir.exists(file.path(dir, 'o2')))
})

test_that('split_merged_bam copies symbolically linked metadata files under the names given (review F1)', {
  skip_on_os('windows')
  dir <- withr::local_tempdir()
  bam <- write_test_bam(c(sam_header(c('cellA', 'cellB')), hand_cases()), file.path(dir, 'm.bam'))
  src <- file.path(dir, 'raw'); dir.create(src)
  t1 <- file.path(src, 'v2_metrics_export.csv.gz'); t2 <- file.path(src, 'hmm_v7.csv')
  data.table::fwrite(data.frame(cell_id = c('cellA', 'cellB'), total_reads = c(100, 200)), t1)
  data.table::fwrite(data.frame(cell_id = c('cellA', 'cellB'), quality = c(0.9, 0.1)), t2)
  lk <- file.path(dir, 'links'); dir.create(lk)
  l1 <- file.path(lk, 'alignment_metrics.csv.gz'); l2 <- file.path(lk, 'hmmcopy_metrics.csv')
  skip_if_not(file.symlink(t1, l1) && file.symlink(t2, l2), 'symbolic links not supported')
  o <- file.path(dir, 'out')
  split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE, metadata_files = c(l1, l2))
  cp <- file.path(o, 'metadata', basename(c(l1, l2)))
  expect_true(all(file.exists(cp)))
  expect_false(any(file.exists(file.path(o, 'metadata', basename(c(t1, t2))))))   # not under the targets' names
  expect_identical(Sys.readlink(cp), c('', ''))                                     # real files, not links
  expect_identical(unname(tools::md5sum(cp)), unname(tools::md5sum(c(t1, t2))))
  mm <- data.table::fread(file.path(o, 'metadata', 'metadata_manifest.tsv'), colClasses = 'character')
  expect_identical(mm$source, file.path(normalizePath(lk), basename(c(l1, l2))))   # the link, as given
  expect_identical(mm$source_resolved, normalizePath(c(t1, t2)))                     # its target
  expect_identical(mm$copied, normalizePath(cp))
  expect_identical(read_well_metadata(cp[1], cp[2])$well_quality, c(0.9, 0.1))
  # two links of one name in two folders are refused, although their targets' names differ
  lk2 <- file.path(dir, 'links2'); dir.create(lk2)
  l3 <- file.path(lk2, 'alignment_metrics.csv.gz'); file.symlink(t2, l3)
  expect_error(split_merged_bam(bam, o, verbose = FALSE, metadata_files = c(l1, l3)), 'distinct file names.*alignment_metrics')
  # two differently named links to one target: each is kept under its own name
  l4 <- file.path(lk, 'alignment_metrics_b.csv.gz'); file.symlink(t1, l4)
  split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE, metadata_files = c(l1, l4))
  expect_true(file.exists(file.path(o, 'metadata', 'alignment_metrics_b.csv.gz')))
  mm <- data.table::fread(file.path(o, 'metadata', 'metadata_manifest.tsv'), colClasses = 'character')
  expect_identical(basename(mm$copied), c(basename(c(l1, l2)), 'alignment_metrics_b.csv.gz'))
  expect_identical(mm$source_resolved[3], normalizePath(t1))
})

test_that('the manifest records the index file, never the BAM itself (review F3)', {
  d <- withr::local_tempdir()
  mk <- function(...) { p <- file.path(d, ...); file.create(p); p }
  x <- mk('merged.sorted'); mk('merged.sorted.csi')
  expect_identical(bam_index_path(x), normalizePath(file.path(d, 'merged.sorted.csi')))
  expect_true(is.na(bam_index_path(mk('no_index'))))
  expect_true(is.na(bam_index_path(mk('no_index.bam'))))
  z <- mk('z.bam'); mk('z.bai')
  expect_identical(bam_index_path(z), normalizePath(file.path(d, 'z.bai')))
  w <- mk('w.bam'); mk('w.bam.csi')
  expect_identical(bam_index_path(w), normalizePath(file.path(d, 'w.bam.csi')))
  v <- mk('v.bam'); mk('v.bam.bai'); mk('v.bam.csi')
  expect_identical(bam_index_path(v), normalizePath(file.path(d, 'v.bam.bai')))   # .bai first
})

test_that('split_merged_bam: a call that stops leaves a "stopped" manifest row; tmpdir may spell outdir differently (review F6, F8)', {
  dir <- withr::local_tempdir()
  bam <- write_test_bam(c(sam_header(c('cellA', 'cellB')), hand_cases()), file.path(dir, 'm.bam'))
  m1 <- file.path(dir, 'alignment_metrics.csv')
  data.table::fwrite(data.frame(cell_id = 'cellA', total_reads = 1), m1)
  o <- file.path(dir, 'out')
  man_file <- file.path(o, 'split_manifest.tsv')
  read_man <- function() data.table::fread(man_file, colClasses = 'character')
  counts_empty <- function(man, i) all(c(man$cells_written[i], man$cells_without_fragments[i], man$fragments_written[i]) %in% c('', NA))
  # an invalid argument: nothing is written
  expect_error(split_merged_bam(bam, o, min_mapq = -1, verbose = FALSE), 'min_mapq')
  expect_false(file.exists(man_file))
  # stopped after the metadata were copied (no read of the requested cell passes): one 'stopped' row, counts empty
  expect_error(split_merged_bam(bam, o, cells = 'nobody', cores = 1, verbose = FALSE, metadata_files = m1), 'no read passed')
  expect_true(file.exists(file.path(o, 'metadata', 'alignment_metrics.csv')))
  man <- read_man()
  expect_equal(nrow(man), 1L)
  expect_identical(man$status, 'stopped')
  expect_identical(man$cells_requested, '1')
  expect_identical(man$cells_to_write, '1')
  expect_true(counts_empty(man, 1))
  expect_identical(man$bam, normalizePath(bam))
  # a worker that dies: another 'stopped' row; the temporary folder is still removed
  die <- function(){
    local_mocked_bindings(run_parallel = function(x, f, cores) list(NULL))
    split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE)
  }
  expect_error(die(), 'worker died')
  expect_length(list.files(o, pattern = '^\\.split_tmp_', all.files = TRUE), 0)
  # resumed: 'completed'
  sm <- split_merged_bam(bam, o, cells = 'cellA', cores = 1, verbose = FALSE)
  man <- read_man()
  expect_identical(man$status, c('stopped', 'stopped', 'completed'))
  expect_true(counts_empty(man, 2))
  expect_identical(man$cells_written[3], '1')
  expect_identical(man$fragments_written[3], sprintf('%.0f', sum(sm$fragments)))
  # tmpdir naming a folder that does not exist yet but is outdir, spelled differently
  o3 <- file.path(dir, 'o3')
  expect_equal(nrow(split_merged_bam(bam, o3, cells = 'cellA', cores = 1, verbose = FALSE, tmpdir = paste0(o3, '/'))), 1L)
  o4 <- file.path(dir, 'o4')
  split_merged_bam(bam, o4, cells = 'cellA', cores = 1, verbose = FALSE, tmpdir = file.path(dir, '.', 'o4'))
  expect_identical(data.table::fread(file.path(o4, 'split_manifest.tsv'), colClasses = 'character')$tmpdir, normalizePath(o4))
  expect_identical(canonical_path(file.path(dir, 'nx', 'y', '')), canonical_path(file.path(dir, '.', 'nx', 'y')))
  expect_false(identical(canonical_path(file.path(dir, 'nx')), canonical_path(file.path(dir, 'ny'))))
  # a tmpdir that is neither an existing folder nor outdir still stops before anything is written
  expect_error(split_merged_bam(bam, file.path(dir, 'o5'), verbose = FALSE, tmpdir = file.path(dir, 'o5', 'tmp')), 'tmpdir does not exist')
  expect_false(dir.exists(file.path(dir, 'o5')))
})

test_that('process.batch runs on bedpe files alone: cell IDs from the file names, empty files tolerated', {
  skip_if_not_installed('QDNAseq.hg38')
  dir <- withr::local_tempdir()
  f1 <- file.path(dir, 'cellX.bam.bedpe.gz'); f2 <- file.path(dir, 'cellY.bam.bedpe.gz'); fe <- file.path(dir, 'cellE.bam.bedpe.gz')
  write_bedpe(sim_cell(cn_profile(2, chr_len = 5e6), s = 0.2, seed = 1), sub('\\.gz$', '', f1))
  write_bedpe(sim_cell(cn_profile(2, chr_len = 5e6), s = 0.2, seed = 2), sub('\\.gz$', '', f2))
  Rsamtools::bgzip(sub('\\.gz$', '', f1), f1); Rsamtools::bgzip(sub('\\.gz$', '', f2), f2)
  file.create(sub('\\.gz$', '', fe)); Rsamtools::bgzip(sub('\\.gz$', '', fe), fe)
  pc <- suppressWarnings(process.cell(genome = 'hg38', bedpe = fe))
  expect_true(all(pc$cell_id == 'cellE'))
  expect_true(all(is.na(pc$est_ploidy)))
  sce <- suppressWarnings(suppressMessages(process.batch(bedpes = c(f1, f2, fe), genome = 'hg38', n_cpu = 1)))
  expect_identical(colnames(sce), c('cellX', 'cellY', 'cellE'))
})
