# Synthetic merged DLP+ BAMs for split_merged_bam(): SAM records with a cell tag, and the reference shell pipeline
# (bam_preprocessing/preprocess_mergedBam.sh, with samtools split in place of sinto) for comparison.

sam_reflen <- function(cig) vapply(regmatches(cig, gregexpr('[0-9]+[MDN=X]', cig)), function(m) sum(as.integer(sub('[MDN=X]', '', m))), 0)
sam_qlen <- function(cig) vapply(regmatches(cig, gregexpr('[0-9]+[MIS=X]', cig)), function(m) sum(as.integer(sub('[MIS=X]', '', m))), 0)

# two SAM lines for a read pair; rev1/rev2: strands of read 1 and read 2; chr2: read 2's contig; qual '*' = missing;
# extra1/extra2: flag bits added to read 1 / read 2 only (e.g. 512 = QC fail)
sam_pair <- function(name, cell, chr, pos1, pos2, rev1 = FALSE, rev2 = TRUE, cig1 = '50M', cig2 = '50M', mq1 = 60, mq2 = 60,
                     qual1 = NULL, qual2 = NULL, proper = TRUE, extra = 0, extra1 = 0, extra2 = 0, chr2 = chr, tag = 'CB'){
  f1 <- 1 + 2 * proper + 64 + 16 * rev1 + 32 * rev2 + extra + extra1
  f2 <- 1 + 2 * proper + 128 + 16 * rev2 + 32 * rev1 + extra + extra2
  e1 <- pos1 + sam_reflen(cig1) - 1; e2 <- pos2 + sam_reflen(cig2) - 1
  same <- chr2 == chr
  tl <- if(same) max(e1, e2) - min(pos1, pos2) + 1 else 0
  t1 <- if(pos1 <= pos2) tl else -tl
  n1 <- sam_qlen(cig1); n2 <- sam_qlen(cig2)
  if(is.null(qual1)) qual1 <- strrep('I', n1)
  if(is.null(qual2)) qual2 <- strrep('I', n2)
  tg <- if(is.na(cell)) '' else paste0('\t', tag, ':Z:', cell)
  c(sprintf('%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s%s', name, f1, chr, pos1, mq1, cig1, if(same) '=' else chr2, pos2, t1,
            strrep('A', n1), qual1, tg),
    sprintf('%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s%s', name, f2, chr2, pos2, mq2, cig2, if(same) '=' else chr, pos1, -t1,
            strrep('C', n2), qual2, tg))
}

sam_header <- function(cells, contigs = c(chr1 = 200000, chr2 = 100000)){
  c('@HD\tVN:1.6\tSO:unsorted', sprintf('@SQ\tSN:%s\tLN:%d', names(contigs), as.integer(contigs)),
    '@RG\tID:rg1\tSM:s\tLB:lib1', if(length(cells)) paste0('@CO\tCB:', cells))
}

# random merged SAM with every case the filter and the duplicate rule must handle
sim_merged_sam <- function(n = 1500, seed = 1){
  set.seed(seed)
  rq <- function(k) paste(sample(c('#', '+', '/', '0', '5', '?', 'I'), k, replace = TRUE), collapse = '')
  nm <- function(i) sprintf('A:%d:%d', sample(1:12, 1), i)   # numbers of different lengths, for byte-order ties
  recs <- character(0)
  for(i in seq_len(n)){
    cell <- sample(c('cellA', 'cellB', 'cellC', NA), 1, prob = c(.45, .45, .05, .05))   # cellC is not in the header
    chr <- sample(c('chr1', 'chr2'), 1, prob = c(2, 1))
    a <- sample(1000:(if(chr == 'chr1') 190000 else 90000), 1)
    flen <- sample(80:400, 1)
    cig_l <- sample(c('50M', '50M', '50M', '5S45M', '3H47M', '20M3D30M', '20M2I28M'), 1)
    cig_r <- sample(c('50M', '50M', '50M', '45M5S', '47M3H', '30M3D20M'), 1)
    posl <- a; posr <- a + flen - sam_reflen(cig_r)
    r1_left <- runif(1) < 0.5
    mq <- sample(c(60, 60, 60, 60, 35, 30, 29, 20), 2, replace = TRUE)
    proper <- runif(1) > 0.03
    extra <- if(runif(1) < 0.02) 1024 else 0
    ql <- rq(sam_qlen(cig_l)); qr <- rq(sam_qlen(cig_r))
    mk <- function(name, cl, pl, pr, cl_cig, cr_cig, r1l, qll, qrr)
      if(r1l) sam_pair(name, cell, chr, pl, pr, FALSE, TRUE, cl_cig, cr_cig, mq[1], mq[2], qll, qrr, proper, extra) else
        sam_pair(name, cell, chr, pr, pl, TRUE, FALSE, cr_cig, cl_cig, mq[1], mq[2], qrr, qll, proper, extra)
    recs <- c(recs, mk(nm(i), cell, posl, posr, cig_l, cig_r, r1_left, ql, qr))
    if(runif(1) < 0.15){   # duplicates: same unclipped 5' ends and strands, maybe R1/R2 swapped, soft-clipped or tied
      for(d in seq_len(sample(1:3, 1))){
        kind <- sample(c('same', 'swap', 'clip', 'hclip', 'rclip', 'tie'), 1)
        qd <- if(kind == 'tie') ql else rq(sam_qlen(cig_l))
        if(kind == 'clip' && cig_l == '50M'){
          recs <- c(recs, mk(nm(n + i * 10 + d), cell, posl + 3, posr, '3S47M', cig_r, r1_left, rq(50), qr))
        } else if(kind == 'hclip' && cig_l == '50M'){
          recs <- c(recs, mk(nm(n + i * 10 + d), cell, posl + 3, posr, '3H47M', cig_r, r1_left, rq(47), qr))
        } else if(kind == 'rclip' && cig_r == '50M'){   # reverse read with a trailing clip: same unclipped end
          rc <- sample(c('47M3S', '47M3H'), 1)
          recs <- c(recs, mk(nm(n + i * 10 + d), cell, posl, posr, cig_l, rc, r1_left, qd, rq(sam_qlen(rc))))
        } else {
          recs <- c(recs, mk(nm(n + i * 10 + d), cell, posl, posr, cig_l, cig_r, if(kind == 'swap') !r1_left else r1_left, qd, qr))
        }
      }
    }
    if(runif(1) < 0.02){   # a secondary and a supplementary record of read 1
      recs <- c(recs, sprintf('%s\t%d\t%s\t%d\t60\t50M\t=\t%d\t0\t%s\t%s%s', nm(i), 1 + 2 + 64 + 32 + 256, chr, a + 5000, posr,
                              strrep('A', 50), strrep('I', 50), if(is.na(cell)) '' else paste0('\tCB:Z:', cell)),
                sprintf('%s\t%d\t%s\t%d\t60\t20H30M\t=\t%d\t0\t%s\t%s%s', nm(i), 1 + 2 + 64 + 32 + 2048, chr, a + 7000, posr,
                        strrep('A', 30), strrep('I', 30), if(is.na(cell)) '' else paste0('\tCB:Z:', cell)))
    }
  }
  c(sam_header(c('cellA', 'cellB')), recs)
}

# SAM text -> sorted, indexed BAM
write_test_bam <- function(lines, bam){
  sam <- sub('\\.bam$', '.sam', bam)
  writeLines(lines, sam)
  Rsamtools::asBam(sam, sub('\\.bam$', '', bam), overwrite = TRUE, indexDestination = TRUE)
  invisible(bam)
}

# samtools (with view -D and split -d, 1.12 or later) and bedtools available for the reference pipeline
have_cli_tools <- function(){
  if(!nzchar(Sys.which('samtools')) || !nzchar(Sys.which('bedtools'))) return(FALSE)
  h <- suppressWarnings(system2('samtools', c('split'), stdout = TRUE, stderr = TRUE))
  any(grepl('-d TAG', h, fixed = TRUE))
}

# the shell pipeline (preprocess_mergedBam.sh with samtools split for sinto); returns sorted bedpe lines per cell
reference_bedpe <- function(bam, cells, dir){
  sh <- function(cmd){
    out <- suppressWarnings(system2('bash', c('-c', shQuote(paste('set -o pipefail;', cmd))), stdout = TRUE, stderr = FALSE))
    st <- attr(out, 'status')
    if(!is.null(st) && st != 0) stop('reference pipeline failed (status ', st, '): ', cmd)
    out
  }
  writeLines(cells, file.path(dir, 'cells.txt'))
  sh(sprintf('cd %s && samtools view -b -q 30 -f 3 -F 3072 -D CB:cells.txt -o filtered.bam %s && samtools split -d CB -f "split_%%!.%%." filtered.bam',
             shQuote(dir), shQuote(normalizePath(bam))))
  out <- lapply(cells, function(cl){
    f <- file.path(dir, paste0('split_', cl, '.bam'))
    if(!file.exists(f)) return(character(0))
    sort(sh(sprintf('samtools sort -n %s | samtools fixmate -rm - - | samtools sort - | samtools markdup -r - - | samtools sort -n - | bedtools bamtobed -bedpe -mate1 -i - 2>/dev/null',
                    shQuote(f))), method = 'radix')
  })
  names(out) <- cells
  out
}

# compare split_merged_bam output with the shell pipeline. The one accepted difference is a bedtools bamtobed -bedpe
# end-of-file artefact: when a cell's name-sorted file ends with an unpaired read, the read before it is written once more,
# paired with itself (both blocks equal), sometimes in place of its proper pair. At most one such line per cell.
# Returns the number of such lines; fails on anything else.
expect_same_as_shell <- function(got, ref){
  only_ref <- setdiff(ref, got); only_got <- setdiff(got, ref)
  blocks <- function(x) do.call(rbind, strsplit(x, '\t'))
  testthat::expect_lte(length(only_ref), 1L)
  if(length(only_ref)){
    b <- blocks(only_ref)
    testthat::expect_true(all(b[, 1] == b[, 4] & b[, 2] == b[, 5] & b[, 3] == b[, 6]))   # a self-pair
    if(length(only_got)) testthat::expect_true(all(blocks(only_got)[, 7] %in% b[, 7]))   # its proper pair, if replaced
  } else {
    testthat::expect_length(only_got, 0)
  }
  length(only_ref)
}

read_bedpe_lines <- function(file){
  con <- gzfile(file); on.exit(close(con))
  sort(readLines(con), method = 'radix')
}
