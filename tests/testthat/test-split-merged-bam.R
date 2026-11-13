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
