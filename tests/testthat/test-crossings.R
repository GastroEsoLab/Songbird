# 1.18.0 (TODO B2): crossings, the overlapping fragment pairs that come from ONE molecule. count_crossings() and its
# internals cross_* (R/crossings.R), and the crossings that cell_block_model(A = NULL) counts itself when the object
# has none. Synthetic data only.

# ---- helpers ------------------------------------------------------------------------------------------------------

cx_tag <- 10L; cx_nse <- 10L                     # tag_overlap and near_start_exclusion of the runs
cx_bin <- 20000L; cx_len <- 2e6                  # synthetic genome: chr1, chr2 (and chrX) of 2 Mb, 100 bins each
cx_min <- 2e4                                    # fragment limit for these small cells (package default 3e5)

# One synthetic cell, ported from as2_sim_cell() of the prototype s1_as2_lib.R (work folder 2026-11-25_block_AB).
# Every copy of a chromosome is a chain of fragments that touch but never overlap (untrimmed lengths: 70% around
# 175 + shift nt, 30% 60 nt + exponential); each fragment is sequenced with probability cap.
#   phi: share of the fragments of at least 120 nt that are cut into two pieces of the same molecule whose ends
#        cross by 31 nt or more: the crossings (mol > 0, the same number for both pieces). One value per chromosome.
#   ste: share of the other fragments of at least 100 nt that are cut into two pieces of OPPOSITE orientation
#        crossing by 13 to 30 nt ("single-transposome events", mol < 0).
#   weight: NULL, or a function of the fragment start giving a relative capture probability (<= 1) that all
#        copies and cells share: an uneven start density.
# Unlike the prototype, each copy starts at a random place before the chromosome, so that the copies are not in
# phase at its start. Returns Chr, Start, TrueEnd (untrimmed), Length (trimmed by 10), Strandedness and mol.
cx_sim_cell <- function(k, phi = 0, ste = 0, shift = 0, cap = 0.8, chrs = c("chr1", "chr2"), weight = NULL, seed = 1) {
  phi <- rep_len(phi, length(chrs)); ori <- c("+/-", "-/+")
  piece <- function(start, end, o, mol) data.table::data.table(Start = start, TrueEnd = end, Strandedness = o, mol = mol)
  out <- withr::with_seed(seed, {
    out <- list()
    for (ci in seq_along(chrs)) for (cp in seq_len(k)) {
      off <- 2e4 + round(stats::runif(1) * 2e4)
      n <- ceiling((cx_len + off) / 150)
      L <- ifelse(stats::runif(n) < 0.7, round(stats::rnorm(n, 175 + shift, 25)), 60 + round(stats::rexp(n, 1 / 90)))
      L <- pmin(pmax(L, 40), 900)
      st <- cumsum(c(1, L[-n])) - off; en <- st + L
      ok <- st >= 1 & en < cx_len; st <- st[ok]; en <- en[ok]
      fr <- piece(st, en, sample(ori, length(st), TRUE), 0L)
      id0 <- (ci * 10L + cp) * 10000000L
      cand <- which(en - st >= 120); ev <- cand[stats::runif(length(cand)) < phi[ci]]
      if (length(ev)) {                                   # crossings: [start, y] and [x, end] with y - x >= 31
        x <- st[ev] + 20 + floor(stats::runif(length(ev)) * (en[ev] - st[ev] - 90) / 2)
        y <- x + 31 + floor(stats::runif(length(ev)) * pmax(1, en[ev] - 20 - x - 31))
        ids <- id0 + seq_along(ev)
        fr <- rbind(fr[-ev], piece(st[ev], y, sample(ori, length(ev), TRUE), ids),
                    piece(x, en[ev], sample(ori, length(ev), TRUE), ids))
      }
      cand <- which(fr$mol == 0L & fr$TrueEnd - fr$Start >= 100); ev <- cand[stats::runif(length(cand)) < ste]
      if (length(ev)) {                                   # single-transposome events: [start, p + d] and [p, end]
        p <- fr$Start[ev] + 40 + floor(stats::runif(length(ev)) * (fr$TrueEnd[ev] - fr$Start[ev] - 80))
        dd <- 13 + floor(stats::runif(length(ev)) * 18)
        oo <- fr$Strandedness[ev]; ids <- -(id0 + seq_along(ev))
        fr <- rbind(fr[-ev], piece(fr$Start[ev], p + dd, oo, ids),
                    piece(p, fr$TrueEnd[ev], ifelse(oo == "+/-", "-/+", "+/-"), ids))
      }
      fr <- fr[stats::runif(nrow(fr)) < cap * (if (is.null(weight)) 1 else weight(fr$Start))]
      out[[length(out) + 1]] <- data.table::data.table(Chr = chrs[ci], Start = as.integer(fr$Start), TrueEnd = as.integer(fr$TrueEnd),
                                                       Strandedness = fr$Strandedness, mol = fr$mol)
    }
    out
  })
  f <- data.table::rbindlist(out)
  f[, Length := TrueEnd - cx_tag - Start]
  f <- f[Length > cx_nse + 1L]
  data.table::setorder(f, Chr, Start)
  f[]
}

# The fragments as `bedtools bamtobed -bedpe -mate1` output (see write_bedpe() in helper-synthetic.R), with the
# planted orientation: "+/-" = read 1 on the + strand at the left end, "-/+" = read 1 on the - strand at the right
# end. load.preprocess.bed() reads Start and the untrimmed end back from the two 5' read ends and the orientation
# from the two strand columns. The read name carries the molecule label.
cx_write_bedpe <- function(f, file, read_len = 100L) {
  plus <- f$Strandedness == "+/-"
  left_s <- f$Start;                               left_e <- pmin(f$TrueEnd, f$Start + read_len)
  right_s <- pmax(f$Start, f$TrueEnd - read_len);  right_e <- f$TrueEnd
  dt <- data.table::data.table(
    Chr1 = f$Chr, Start1 = ifelse(plus, left_s, right_s), End1 = ifelse(plus, left_e, right_e),
    Chr2 = f$Chr, Start2 = ifelse(plus, right_s, left_s), End2 = ifelse(plus, right_e, left_e),
    Name = paste0("m", f$mol, "_", seq_len(nrow(f))), Score = 60L,
    R1_direction = ifelse(plus, "+", "-"), R2_direction = ifelse(plus, "-", "+"))
  data.table::fwrite(dt, file, sep = "\t", col.names = FALSE)
  invisible(file)
}

# What the package reads from such a file (load.preprocess.bed, then the fragment set of overlap_fragments with
# the cell's length cap), with the molecule label of each fragment.
cx_read <- function(file, max_length) {
  bed <- load.preprocess.bed(file, cx_tag, 0)
  bed <- bed[bed$Length > cx_nse + 1 & bed$Length < max_length & bed$Start > max_length + cx_nse + 1]
  data.table::data.table(Chr = bed$Chr, Start = as.integer(bed$Start), Length = as.integer(bed$Length),
                         Strandedness = bed$Strandedness, mol = as.integer(sub("^m(-?[0-9]+)_.*$", "\\1", bed$Name)))
}

# All overlapping pairs of the upstream fragments ft and the reference fragments fr of one chromosome, by a
# non-equi join (the package uses IRanges): the start of R inside T, more than 10 nt after its start; pairs that
# share an end are left out. One row per pair: L = untrimmed length of T, d = untrimmed end of T - start of R,
# same orientation, start of R, and whether the two are pieces of one molecule (a crossing).
cx_brute <- function(ft, fr) {
  mol <- function(x) if (is.null(x$mol)) rep(0L, nrow(x)) else x$mol
  a <- data.table::data.table(t_start = ft$Start, t_len = ft$Length, t_or = ft$Strandedness, t_mol = mol(ft),
                              lo = ft$Start + cx_nse + 1L, hi = ft$Start + ft$Length - 1L)
  b <- data.table::data.table(r_start = fr$Start, r_len = fr$Length, r_or = fr$Strandedness, r_mol = mol(fr),
                              pos = fr$Start)
  p <- b[a, on = list(pos >= lo, pos <= hi), nomatch = NULL, allow.cartesian = TRUE]
  p <- p[p$t_start + p$t_len != p$r_start + p$r_len]
  data.table::data.table(L = p$t_len + cx_tag, d = p$t_start + p$t_len + cx_tag - p$r_start, same = p$t_or == p$r_or,
                         r_start = p$r_start, cross = p$t_mol == p$r_mol & p$t_mol > 0L)
}
# the pairs whose reference fragment starts in a used bin (ok: one logical per bin of the chromosome)
cx_in_bins <- function(p, ok, bin_size) {
  b <- p$r_start %/% bin_size + 1L
  p[b <= length(ok) & ok[pmin(b, length(ok))]]
}
# ... counted as cross_pairs_chr() counts them
cx_brute_tab <- function(ft, fr, ok, bin_size) {
  p <- cx_in_bins(cx_brute(ft, fr), ok, bin_size)
  if (!nrow(p)) return(NULL)
  dc <- ifelse(p$d <= 12, "11-12", ifelse(p$d <= 30, "13-30", ifelse(p$d <= 250, "31-250", ">250")))
  x <- data.table::data.table(L1 = pmin(p$L, 262L), dc = dc, same = p$same, odd = (p$r_start %/% bin_size + 1L) %% 2L == 1L)
  x[, list(n = .N), by = list(L1, dc, same, odd)]
}
# the pairs of one cell (fragments f with Chr; ok: list of used-bin vectors per chromosome)
cx_cell_pairs <- function(f, ok) {
  data.table::rbindlist(lapply(names(ok), function(ch) { z <- f[f$Chr == ch]; cx_in_bins(cx_brute(z, z), ok[[ch]], cx_bin) }))
}
# the truth of a cell: W = pairs at 13-250 nt, X = the crossings among them; share_all = the share of crossings
# among the pairs at 13-250 nt with an upstream fragment of at least 60 nt (as2_sim_truth() of the prototype);
# share = the same among the same-orientation pairs (what cross_share estimates; the orientations of the two
# pieces of a crossing are independent, so the two shares agree); n13 = the same-orientation pairs at 13-30 nt
# (they carry the noise of the estimate)
cx_truth <- function(p) {
  p <- p[p$d >= 13 & p$d <= 250]
  a <- p[p$L >= 60L]; u <- a[a$same]
  list(W = nrow(p), X = sum(p$cross), share = mean(u$cross), share_all = mean(a$cross), n13 = sum(u$d <= 30))
}

# a count table in a fixed row order, for comparisons
cx_df <- function(x) {
  x <- as.data.frame(x)
  x <- x[order(x$L1, x$dc, x$same, x$odd, method = "radix"), c("L1", "dc", "same", "odd", "n")]
  rownames(x) <- NULL
  x
}
cx_split <- function(f) split(f[, list(Start, Length, Strandedness)], f$Chr)
cx_all_bins <- function() list(chr1 = rep(TRUE, cx_len / cx_bin), chr2 = rep(TRUE, cx_len / cx_bin))
# the pair counts of the package for simulated cells, every autosomal bin used: within one cell, and between two
# cells (both ways, as count_crossings does for a reference pair)
cx_within <- function(f) cross_within(cx_split(f), cx_all_bins(), cx_bin, cx_tag, cx_nse)
cx_between <- function(a, b) {
  cross_sum(list(cross_between(cx_split(a), cx_split(b), cx_all_bins(), cx_bin, cx_tag, cx_nse),
                 cross_between(cx_split(b), cx_split(a), cx_all_bins(), cx_bin, cx_tag, cx_nse)))
}
cx_flat <- function() data.table::data.table(c = 3:14, r = 1)     # the reference of a uniform start density

# Thirteen hand-made fragments on one chromosome (bins of 1 kb). Ends (Start + Length, trimmed): A 1200, B 1350,
# C 1285, D 1350, E 2340, F 2350, G 2095, H 4100, I 4131, J 4119, K 4150, L 5090, M 5050. T covers the start of R when
# Start_T + 11 <= Start_R <= Start_T + Length_T - 1; d = Start_T + Length_T + 10 - Start_R. The 12 pairs:
#   T R   d    class    L    same   bin of R
#   A B   160  31-250   210  yes    2      A C  25   13-30   210  no   2      A D  12  11-12   210  yes  2
#   B C   175  31-250   310  no     2      B D  share the end 1350: left out
#   C D   97   31-250   110  no     2
#   E F   290  >250     310  yes    3      (G starts 5 nt after E: within the near-start exclusion, no pair)
#   G F   45   31-250   60   yes    3
#   H I   99   31-250   110  no     5      H J  11   11-12   110  yes  5      (K starts at the end of H: no pair)
#   I J   42   31-250   130  no     5      I K  41   31-250  130  no   5
#   L M   80   31-250   110  no     6      (L starts in bin 5, M in bin 6)
cx_handmade <- function() {
  data.table::data.table(
    id = c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M"),
    Start = c(1000L, 1050L, 1185L, 1198L, 2040L, 2060L, 2045L, 4000L, 4011L, 4099L, 4100L, 4990L, 5020L),
    Length = c(200L, 300L, 100L, 152L, 300L, 290L, 50L, 100L, 120L, 20L, 50L, 100L, 30L),
    Strandedness = c("+/-", "+/-", "-/+", "+/-", "+/-", "+/-", "+/-", "+/-", "-/+", "+/-", "+/-", "+/-", "-/+"))
}
# the 12 pairs as the count table of cross_pairs_chr (L1 = L, 262 for all longer; odd = bin parity of R)
cx_handmade_counts <- function() {
  data.frame(L1 = c(210L, 210L, 210L, 262L, 110L, 262L, 60L, 110L, 110L, 130L),
             dc = c("31-250", "13-30", "11-12", "31-250", "31-250", ">250", "31-250", "31-250", "11-12", "31-250"),
             same = c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE),
             odd = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
             n = c(1L, 1L, 1L, 1L, 2L, 1L, 1L, 1L, 1L, 2L), stringsAsFactors = FALSE)
}

# A songbird-like object built from bedpe files as process.batch builds it (after gp_sce() of
# test-overlap-calibration.R): colData bedpe_file and overlap_max_length (the cell's 99th percentile length cap),
# rowData chr, start, end and overlap_bin_set for 20 kb bins of chr1, chr2 and chrX, and the all-pairs counts
# overlap_N and overlap_C of the fragment set (count_fragment_pairs). The other assays are only read by
# cell_block_model: overlap_E_panel is the expectation of a uniform start density, which these cells have,
# E = (N - 1) x sum(Length - 11) / bin size (process.batch takes the density from the other cells of the run);
# segmented = 1.7 x the copy number of the cell; reads = segmented with a 2% ripple (no random numbers).
cx_sce <- function(frags, dir, k) {
  files <- file.path(dir, paste0("cell", seq_along(frags), ".bam.bedpe"))
  nbc <- cx_len / cx_bin; chrs <- c("1", "2", "X")
  chr <- rep(chrs, each = nbc); start <- rep(seq(1, by = cx_bin, length.out = nbc), length(chrs))
  key <- paste0("chr", chr, "_", (start - 1) %/% cx_bin + 1)
  cap <- numeric(length(frags))
  N <- C <- E <- matrix(0, length(chr), length(frags))
  for (i in seq_along(frags)) {
    cx_write_bedpe(frags[[i]], files[i])
    bed <- load.preprocess.bed(files[i], cx_tag, 0)
    cap[i] <- min(max(bed$Length), stats::quantile(bed$Length, 0.99, names = FALSE))
    pr <- count_fragment_pairs(overlap_fragments(bed, cap[i], cx_nse), cx_bin, cx_nse)
    m <- match(paste0(pr$Chr, "_", pr$bin), key)
    N[m, i] <- pr$N; C[m, i] <- pr$C; E[m, i] <- (pr$N - 1) * pr$S / cx_bin
  }
  seg <- matrix(1.7 * k, length(chr), length(frags), byrow = TRUE)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = N, overlap_C = C, overlap_E_panel = E, segmented = seg, reads = seg * (1 + 0.02 * cos(seq_along(chr)))))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$start <- start
  SummarizedExperiment::rowData(sce)$end <- start + cx_bin - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_along(frags))
  sce$bedpe_file <- files
  sce$overlap_max_length <- cap
  sce
}

# The bins that count_crossings uses for cell j, worked out from the object: autosomal rows of overlap_bin_set
# outside excluded arms, with at least min_bin_fraction x the cell's median fragments per bin (bins with > 0 over
# these rows). frags = the fragments in them; ok = one logical per bin, by chromosome.
cx_used <- function(sce, j, min_bin_fraction = 0.1) {
  rd <- SummarizedExperiment::rowData(sce)
  n <- as.numeric(SummarizedExperiment::assay(sce, "overlap_N")[, j])
  arm_out <- if ("arm_excluded" %in% names(rd)) rd$arm_excluded %in% TRUE else rep(FALSE, nrow(sce))
  fit <- rd$overlap_bin_set %in% TRUE & !(rd$chr %in% c("X", "Y")) & !arm_out
  use <- fit & n >= min_bin_fraction * stats::median(n[fit & n > 0])
  ok <- lapply(split(seq_len(nrow(sce))[fit], paste0("chr", rd$chr[fit])), function(i) {
    v <- logical(cx_len / cx_bin); v[(rd$start[i] - 1) / cx_bin + 1] <- use[i]; v
  })
  list(frags = sum(n[use]), ok = ok)
}

# The cells of the end-to-end tests, simulated once per test run:
#   1  2 copies, no crossings                  5  2 copies, single-transposome events only
#   2  2 copies, crossings (phi = 0.5)         6  2 copies, shallow (below the fragment limit)
#   3  4 copies, no crossings                  7  2 copies, crossings on chrX only
#   4  4 copies, crossings (phi = 0.5)         8  2 copies, no crossings
cx_k <- c(2, 2, 4, 4, 2, 2, 2, 2)
cx_cache <- new.env()
cx_frags <- function() {
  if (is.null(cx_cache$frags)) {
    spec <- list(list(phi = 0), list(phi = 0.5, shift = 5), list(phi = 0, shift = -5), list(phi = 0.5, shift = 10),
                 list(phi = 0, ste = 0.05, shift = -10), list(phi = 0, cap = 0.1),
                 list(phi = c(0, 0, 0.5), chrs = c("chr1", "chr2", "chrX"), shift = 15), list(phi = 0, shift = 20))
    cx_cache$frags <- lapply(seq_along(spec), function(i) do.call(cx_sim_cell, c(list(k = cx_k[i], seed = 100 + i), spec[[i]])))
  }
  cx_cache$frags
}
# ... as an object with their bedpe files (kept until the end of the test run), and with the crossings counted
cx_cells <- function() {
  if (is.null(cx_cache$sce)) {
    dir <- withr::local_tempdir(.local_envir = testthat::teardown_env())
    cx_cache$sce <- cx_sce(cx_frags(), dir, cx_k)
  }
  cx_cache$sce
}
cx_counted <- function() {
  if (is.null(cx_cache$counted)) cx_cache$counted <- count_crossings(cx_cells(), min_fragments = cx_min, n_cpu = 1)
  cx_cache$counted
}
# a short run for comparisons: some cells counted against ONE reference pair, drawn with the seed
cx_short <- function(x, cells = 1, seed = 1) {
  count_crossings(x, cells = cells, min_fragments = cx_min, n_ref_pairs = 1, seed = seed, n_cpu = 1)
}
cx_short1 <- function() {
  if (is.null(cx_cache$short1)) cx_cache$short1 <- cx_short(cx_cells())
  cx_cache$short1
}
cx_cd <- function(x) as.data.frame(SummarizedExperiment::colData(x)[, cx_cols])
cx_md <- function(x) S4Vectors::metadata(x)$crossings
cx_cols <- c("cross_fragments", "cross_pairs", "cross_share", "cross_rho")

# ---- the internals ------------------------------------------------------------------------------------------------

test_that("the offset classes, the share 18 / (L - 23) and the length classes are those of the estimate (1.18.0)", {
  # offset d = untrimmed end of T - start of R: 13-30 count the pairs of two molecules, 13-250 is the range used
  expect_equal(cross_dclass(c(11, 12, 13, 30, 31, 250, 251, 600)),
               c("11-12", "11-12", "13-30", "13-30", "31-250", "31-250", ">250", ">250"))
  # an upstream fragment of untrimmed length L allows the offsets 11 to L - 11: the share of 13-30 among 13-250
  L <- 60:400
  by_hand <- vapply(L, function(l) { d <- 11:(l - 11); sum(d >= 13 & d <= 30) / sum(d >= 13 & d <= 250) }, numeric(1))
  expect_equal(cross_null_share(L), by_hand)
  expect_equal(cross_null_share(c(60, 100, 261)), 18 / c(37, 77, 238))
  expect_equal(cross_null_share(c(262, 500, 900)), rep(18 / 238, 3))      # capped: every longer fragment allows 13-250
  # 20-nt classes of L for the reference; the last class holds 280 nt and more
  expect_equal(cross_len_class(c(60L, 79L, 80L, 199L, 261L, 262L, 279L, 280L, 900L)),
               c(3L, 3L, 4L, 9L, 13L, 13L, 13L, 14L, 14L))
  expect_equal(CROSS_LMIN, 60L)
})

test_that("cross_pairs_chr counts the pairs of a hand-made example: offsets, shared ends, used bins, orientation, parity (1.18.0)", {
  hm <- cx_handmade(); f <- hm[, list(Start, Length, Strandedness)]
  all6 <- rep(TRUE, 6)
  got <- cross_pairs_chr(f, f, all6, 1000L, cx_tag, cx_nse)
  expect_named(got, c("L1", "dc", "same", "odd", "n"))
  expect_equal(sum(got$n), 12L)
  expect_equal(cx_df(got), cx_df(cx_handmade_counts()))
  expect_equal(cx_df(cx_brute_tab(f, f, all6, 1000L)), cx_df(cx_handmade_counts()))     # the brute-force helper agrees
  # the used bins restrict the bin of the reference fragment R, not that of T
  n_pairs <- function(ok) { x <- cross_pairs_chr(f, f, ok, 1000L, cx_tag, cx_nse); if (is.null(x)) 0L else sum(x$n) }
  expect_equal(n_pairs(c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE)), 10L)        # without E-F and G-F
  expect_equal(n_pairs(c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE)), 11L)        # L-M: T in a used bin, R not
  no5 <- cross_pairs_chr(f, f, c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE), 1000L, cx_tag, cx_nse)
  expect_equal(sum(no5$n), 8L)                                              # without the four pairs of H and I
  expect_equal(no5[L1 == 110L & dc == "31-250" & same == FALSE & odd == FALSE]$n, 2L)   # C-D and L-M (T in bin 5)
  expect_equal(n_pairs(c(FALSE, TRUE)), 5L)                                 # bins beyond the vector are not used
  expect_equal(n_pairs(rep(FALSE, 6)), 0L)
  expect_null(cross_pairs_chr(f, f, rep(FALSE, 6), 1000L, cx_tag, cx_nse))
  expect_null(cross_pairs_chr(f[0], f, all6, 1000L, cx_tag, cx_nse))
  expect_null(cross_pairs_chr(f, NULL, all6, 1000L, cx_tag, cx_nse))
  expect_null(cross_pairs_chr(f[hm$id %in% c("A", "E")], f[hm$id %in% c("H", "M")], all6, 1000L, cx_tag, cx_nse))   # no pair
  # two cells: T from one, R from the other
  up <- hm$id %in% c("A", "E", "H")
  ab <- cross_pairs_chr(f[up], f[!up], all6, 1000L, cx_tag, cx_nse)
  expect_equal(cx_df(ab), cx_df(data.frame(L1 = c(210L, 210L, 210L, 262L, 110L, 110L),
                                           dc = c("31-250", "13-30", "11-12", ">250", "31-250", "11-12"),
                                           same = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE),
                                           odd = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE), n = 1L)))
  expect_null(cross_pairs_chr(f[!up], f[up], all6, 1000L, cx_tag, cx_nse))  # no fragment of the first set starts inside
  # the offset moves with the tag (d = trimmed end + tag - start of R), the pairs do not: A-C at 25 nt is 27 at tag 12
  t12 <- cross_pairs_chr(f, f, all6, 1000L, 12L, cx_nse)
  expect_equal(sum(t12$n), 12L)
  expect_equal(sort(t12[dc == "13-30"]$L1), c(112L, 212L, 212L))            # H-J (13), A-D (14), A-C (27)
  # random fragments of two cells against the brute-force count, with random used bins
  withr::with_seed(41, {
    mk <- function(n) {
      x <- data.table::data.table(Start = sort(sample.int(30000L, n)), Length = sample(15:400, n, TRUE),
                                  Strandedness = sample(c("+/-", "-/+"), n, TRUE))
      x[!duplicated(x$Start)]
    }
    a <- mk(700); b <- mk(500); ok <- stats::runif(31) < 0.7
  })
  for (pair in list(list(a, a), list(a, b), list(b, a))) {
    got <- cross_pairs_chr(pair[[1]], pair[[2]], ok, 1000L, cx_tag, cx_nse)
    expect_gt(sum(got$n), 1000L)
    expect_equal(cx_df(got), cx_df(cx_brute_tab(pair[[1]], pair[[2]], ok, 1000L)))
  }
})

test_that("cross_sum, cross_within and cross_between add up the chromosomes; cross_okbins lists the used bins (1.18.0)", {
  hm <- cx_handmade(); f <- hm[, list(Start, Length, Strandedness)]
  all6 <- rep(TRUE, 6); want <- cx_df(cx_handmade_counts())
  twice <- want; twice$n <- 2L * twice$n
  one <- cross_pairs_chr(f, f, all6, 1000L, cx_tag, cx_nse)
  expect_equal(cx_df(cross_sum(list(one, NULL, one))), twice)
  empty <- cross_sum(list())
  expect_named(empty, c("L1", "dc", "same", "odd", "n")); expect_equal(nrow(empty), 0L)
  expect_equal(nrow(cross_sum(list(NULL, NULL))), 0L)
  # within a cell: the chromosomes that have used bins; chromosomes without fragments add nothing
  fA <- list(chr1 = f, chr2 = f, chrX = f)
  expect_equal(cx_df(cross_within(fA, list(chr1 = all6, chr2 = all6), 1000L, cx_tag, cx_nse)), twice)
  expect_equal(cx_df(cross_within(fA, list(chr1 = all6, chr5 = all6), 1000L, cx_tag, cx_nse)), want)
  expect_equal(nrow(cross_within(list(), list(chr1 = all6), 1000L, cx_tag, cx_nse)), 0L)
  # between two cells: upstream fragments of the first, reference fragments and used bins of the second
  up <- hm$id %in% c("A", "E", "H")
  a <- list(chr1 = f[up], chr2 = f[up], chr3 = f[up]); b <- list(chr1 = f[!up], chr3 = f[!up], chrX = f[!up])
  x <- cross_between(a, b, list(chr1 = all6, chr2 = all6, chrX = all6), 1000L, cx_tag, cx_nse)       # chr1 only
  expect_equal(sum(x$n), 6L)
  expect_equal(cx_df(x), cx_df(cross_pairs_chr(f[up], f[!up], all6, 1000L, cx_tag, cx_nse)))
  expect_equal(nrow(cross_between(b, a, list(chr1 = all6, chr3 = all6), 1000L, cx_tag, cx_nse)), 0L)
  # used bins: rows of the object (chr, 1-based start) -> one logical per bin up to the last used bin; "chr" is added
  ok <- cross_okbins(chr = c("1", "1", "1", "1", "2", "2", "chr3", "4"), start = c(1, 1001, 2001, 3001, 1, 1001, 1, 1),
                     rows_ok = c(1, 3, 6, 7), bin_size = 1000L)
  expect_equal(ok, list(chr1 = c(TRUE, FALSE, TRUE), chr2 = c(FALSE, TRUE), chr3 = TRUE))
  expect_length(cross_okbins(c("1", "2"), c(1, 1), integer(0), 1000L), 0L)
})

test_that("cross_reference is observed / expected pairs at 13-30 nt per 20-nt class, and drops classes without them (1.18.0)", {
  X <- data.table::data.table(
    L1 = c(100L, 100L, 100L, 110L, 110L, 200L, 262L, 262L, 50L, 150L, 150L, 150L),
    dc = c("13-30", "13-30", "31-250", "13-30", "31-250", "31-250", "13-30", "31-250", "13-30", "13-30", "11-12", ">250"),
    same = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
    odd = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
    n = c(12L, 8L, 60L, 10L, 77L, 50L, 9L, 110L, 100L, 100L, 40L, 40L))
  ref <- cross_reference(X)
  expect_named(ref, c("c", "obs", "exp", "r"))
  # class 5 (L 100-119): 30 pairs at 13-30; expected (20 + 60) 18/77 + (10 + 77) 18/87. Class 13 (L 260 and more):
  # 9 against 119 x 18/238 = 9. Class 10 (L = 200) has no pair at 13-30 and is dropped; pairs of fragments below
  # 60 nt, of opposite orientation, or at offsets outside 13-250 do not enter (class 7 is absent).
  expect_equal(ref$c, c(5L, 13L))
  expect_equal(ref$obs, c(30, 9))
  expect_equal(ref$exp, c(80 * 18 / 77 + 87 * 18 / 87, 9))
  expect_equal(ref$r, c(30 / (80 * 18 / 77 + 18), 1))
  # the rows may come in any order; an empty table gives an empty reference
  expect_equal(as.data.frame(cross_reference(X[rev(seq_len(nrow(X)))])), as.data.frame(ref))
  none <- cross_reference(cross_sum(list()))
  expect_named(none, c("c", "obs", "exp", "r")); expect_equal(nrow(none), 0L)
  expect_equal(nrow(cross_reference(X[same == FALSE])), 0L)
})

test_that("cross_estimate is 0 at the expected share of 13-30 pairs and returns the share of the pairs beyond it (1.18.0)", {
  ref <- data.table::data.table(c = c(5L, 13L), r = c(1.25, 1))
  W <- data.table::data.table(
    L1 = c(100L, 100L, 100L, 262L, 262L, 100L, 100L, 200L, 50L, 100L, 262L),
    dc = c("13-30", "31-250", "31-250", "13-30", "31-250", "13-30", "31-250", "31-250", "13-30", "11-12", ">250"),
    same = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE),
    odd = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    n = c(10, 50, 40, 5, 95, 30, 70, 1000, 7, 50, 60))
  e <- cross_estimate(W, ref)
  expect_named(e, c("s", "s_all", "W13_250"))
  # same orientation, classes of the reference: 200 pairs, 10 at 13-30 with L = 100 and 5 with L = 262
  expect_equal(e[["s"]], 1 - (10 / (18 / 77 * 1.25) + 5 / (18 / 238)) / 200)
  # both orientations: 300 pairs, 30 more at 13-30 with L = 100
  expect_equal(e[["s_all"]], 1 - (40 / (18 / 77 * 1.25) + 5 / (18 / 238)) / 300)
  # W13_250: every pair at 13-250 nt, also of classes without a reference (L = 200) and of short fragments (L = 50)
  expect_equal(e[["W13_250"]], 10 + 90 + 5 + 95 + 30 + 70 + 1000 + 7)
  # at exactly the expected share e(L) r of 13-30 pairs the estimate is 0; with extra pairs at 31-250 it is their share
  L <- c(60L, 75L, 120L, 185L, 261L, 262L); tot <- c(400, 900, 2500, 6000, 1500, 800)
  ref2 <- data.table::data.table(c = 3:13, r = seq(0.9, 1.1, length.out = 11))
  n13 <- cross_null_share(L) * ref2$r[match(cross_len_class(L), ref2$c)] * tot
  null <- data.table::data.table(L1 = rep(L, 2), dc = rep(c("13-30", "31-250"), each = 6), same = TRUE, odd = TRUE,
                                 n = c(n13, tot - n13))
  expect_equal(cross_estimate(null, ref2)[["s"]], 0)
  extra <- data.table::data.table(L1 = c(120L, 185L), dc = "31-250", same = TRUE, odd = FALSE, n = c(1000, 2025))
  expect_equal(cross_estimate(rbind(null, extra), ref2)[["s"]], 3025 / (sum(tot) + 3025))
  expect_equal(cross_estimate(rbind(null, extra), ref2)[["W13_250"]], sum(tot) + 3025)
  # nothing to estimate from: NA, and no pairs
  expect_equal(cross_estimate(cross_sum(list()), ref2), c(s = NA_real_, s_all = NA_real_, W13_250 = 0))
  only_opp <- cross_estimate(W[same == FALSE], ref)
  expect_true(is.na(only_opp[["s"]])); expect_true(is.finite(only_opp[["s_all"]]))
  expect_true(is.na(cross_estimate(W, ref[0])[["s"]]))
})

test_that("synthetic cells: no crossings read as 0 and planted crossings as their share, with a flat and a between-cell reference (1.18.0)", {
  fr <- cx_frags()
  W <- lapply(fr[1:5], cx_within)
  # the planted share of cells 2 and 4 (about 0.23 and 0.09); cells 1, 3 and 5 have no crossings
  truth <- lapply(fr[c(2, 4)], function(f) cx_truth(cx_cell_pairs(f, cx_all_bins())))
  t_share <- c(0, truth[[1]]$share, 0, truth[[2]]$share, 0)
  expect_gt(t_share[2], 0.2); expect_gt(t_share[4], 0.08)
  # (a) flat reference: the starts of the synthetic copies have a uniform density, so r = 1 in every class.
  # Noise of s: SD = (1 - s) / sqrt(same-orientation pairs at 13-30 nt), that is 0.027 for a 2-copy cell without
  # crossings (12,000 pairs at 13-250, 1,400 of them at 13-30), 0.015 for the 2-copy cell with crossings, 0.010 and
  # 0.007 for the 4-copy cells. Tolerances, about 3 SD: 0.08, 0.05, 0.035 and 0.025. (The flat reference reads
  # 0.003 low: pairs that share an end are left out, which no pair at 13-30 can; the between-cell reference
  # carries the same loss.)
  tol <- c(0.08, 0.05, 0.035, 0.025, 0.08)
  flat <- cx_flat()
  e <- vapply(W, cross_estimate, numeric(3), ref = flat)
  expect_equal(unname(e["W13_250", c(2, 4)]), c(truth[[1]]$W, truth[[2]]$W))
  expect_true(all(abs(e["s", ] - t_share) < tol))
  # single-transposome events (cell 5) are pairs of opposite orientation at 13-30 nt: s, from the same-orientation
  # pairs, does not see them; the estimate from both orientations is far below 0
  expect_lt(e["s_all", 5], -0.1)
  expect_lt(abs(e["s_all", 1]), tol[1])
  # (b) between-cell reference from two cells without crossings (1 and 8): every class of L from 60 nt, each with
  # the expected number of pairs at 13-30 (within 3 SD of a count), so r is near 1
  X18 <- cx_between(fr[[1]], fr[[8]])
  ref <- cross_reference(X18)
  expect_equal(ref$c, 3:13)
  expect_true(all(abs(ref$obs - ref$exp) < 3 * sqrt(ref$exp)))
  expect_equal(sum(ref$obs) / sum(ref$exp), 1, tolerance = 0.02)
  e2 <- vapply(W, cross_estimate, numeric(3), ref = ref)
  expect_true(all(abs(e2["s", ] - t_share) < tol))
  expect_lt(max(abs(e2["s", ] - e["s", ])), 0.02)                          # the two references agree
  # the pairs of two different cells hold no crossings, also when one of the cells has them: their own s is 0
  # (50,000 same-orientation pairs: SD 0.013)
  expect_lt(abs(cross_estimate(X18, flat)[["s"]]), 0.04)
  expect_lt(abs(cross_estimate(cx_between(fr[[2]], fr[[8]]), flat)[["s"]]), 0.04)
})

test_that("a start density that the cells share moves the flat value; the between-cell reference corrects it (1.18.0)", {
  # Tn5 prefers the same places in every cell: here a capture probability with a period of 190 nt (1 in one half,
  # 0.1 in the other), shared by four 4-copy cells. The offsets of two molecules are then not spread evenly, and the
  # share of 13-30 pairs departs from 18 / (L - 23), in a direction that depends on L.
  w <- function(x) ifelse(x %% 190L < 95L, 1, 0.1)
  cells <- lapply(1:4, function(i) cx_sim_cell(4, phi = if (i > 2) 0.5 else 0, cap = 1, weight = w, seed = 200 + i))
  # two cells without crossings: the reference from the pairs between them is far from 1, up and down
  ref <- cross_reference(cx_between(cells[[1]], cells[[2]]))
  expect_equal(ref$c, 3:13)
  expect_lt(min(ref$r), 0.7); expect_gt(max(ref$r), 1.3)
  # ... and each of them reads far below 0 against the flat value, and 0 against the reference (SD of s 0.017:
  # 0.014 from the pairs of the cell, the rest from the reference; tolerance 0.05)
  for (i in 1:2) {
    W <- cx_within(cells[[i]])
    expect_lt(cross_estimate(W, cx_flat())[["s"]], -0.15)
    expect_lt(abs(cross_estimate(W, ref)[["s"]]), 0.05)
  }
  # two cells with crossings, read against the pairs between them: the planted share (about 0.11; SD of s 0.010,
  # tolerance 0.03). The reference cells must have the fragment lengths of the cell: against the reference of the
  # two cells above, whose fragments are longer, s was 0.011 too high in 8 simulations (r changes by a third
  # from one 20-nt class to the next here, and one r serves a whole class).
  ref_x <- cross_reference(cx_between(cells[[3]], cells[[4]]))
  for (i in 3:4) {
    truth <- cx_truth(cx_cell_pairs(cells[[i]], cx_all_bins()))
    expect_gt(truth$share, 0.08)
    expect_lt(abs(cross_estimate(cx_within(cells[[i]]), ref_x)[["s"]] - truth$share), 0.03)
  }
})

# ---- count_crossings, end to end ----------------------------------------------------------------------------------

test_that("the bedpe files give the planted fragments back, orientation and molecule included (1.18.0)", {
  sce <- cx_cells(); fr <- cx_frags()
  expect_true(all(file.exists(sce$bedpe_file)))
  for (j in c(2, 7)) {
    got <- cx_read(sce$bedpe_file[j], sce$overlap_max_length[j])
    pkg <- load_overlap_fragments(sce$bedpe_file[j], sce$overlap_max_length[j], cx_tag, 0L, cx_nse)
    for (v in c("Chr", "Start", "Length", "Strandedness")) expect_equal(got[[v]], pkg[[v]])
    key <- function(x) paste(x$Chr, x$Start, x$Length, x$Strandedness, x$mol)
    expect_true(all(key(got) %in% key(fr[[j]])))                             # every fragment read is a planted one
    # lost: the 1% above the length cap and fragments that share a start or an end in the same orientation
    expect_gt(nrow(got) / nrow(fr[[j]]), 0.97)
    expect_gt(mean(got$Strandedness == "+/-"), 0.45); expect_lt(mean(got$Strandedness == "+/-"), 0.55)
    expect_gt(sum(got$mol > 0L), 5000L)                                      # pieces of crossing molecules
  }
  # the fragment counts of the object are those of the files
  N <- SummarizedExperiment::assay(sce, "overlap_N")
  expect_equal(sum(N[, 2]), nrow(cx_read(sce$bedpe_file[2], sce$overlap_max_length[2])))
  expect_equal(sum(N[201:300, -7]), 0)                                       # only cell 7 has fragments on chrX
  expect_gt(sum(N[201:300, 7]), 1e4)
})

test_that("count_crossings: the share of the planted crossings, X = s W, rho = X / fragments, fragments of the used bins (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted()
  expect_true(all(cx_cols %in% names(SummarizedExperiment::colData(out))))
  expect_equal(dim(out), dim(sce))
  used <- lapply(1:8, function(j) cx_used(sce, j))
  # fragments in the used bins (here: every autosomal bin), for every cell
  expect_equal(out$cross_fragments, vapply(used, function(u) u$frags, numeric(1)))
  expect_equal(out$cross_fragments, unname(colSums(SummarizedExperiment::assay(sce, "overlap_N")[1:200, ])))
  counted <- c(1:5, 7:8)
  expect_true(all(out$cross_fragments[counted] >= cx_min)); expect_lt(out$cross_fragments[6], cx_min)
  expect_true(all(is.finite(out$cross_share[counted])))
  # the truth from the fragments that the package reads, by brute force
  truth <- lapply(counted, function(j) cx_truth(cx_cell_pairs(cx_read(sce$bedpe_file[j], sce$overlap_max_length[j]), used[[j]]$ok)))
  get <- function(what) vapply(truth, function(x) as.numeric(x[[what]]), numeric(1))
  # X = s x (all pairs at 13-250 nt), rho = X per fragment
  expect_equal(out$cross_pairs[counted], out$cross_share[counted] * get("W"))
  expect_equal(out$cross_rho[counted], out$cross_pairs[counted] / out$cross_fragments[counted])
  # the share: planted in cells 2 (about 0.23) and 4 (about 0.09), none elsewhere. Noise of s: SD = (1 - s) /
  # sqrt(same-orientation pairs at 13-30 nt) = 0.027 for the 2-copy cells without crossings, 0.015 for cell 2, 0.010
  # for cell 3 and 0.007 for cell 4. Tolerances, about 3 SD: 0.08, 0.05, 0.035 and 0.025.
  t_share <- get("share")
  expect_equal(t_share[c(1, 3, 5, 6, 7)], rep(0, 5))
  expect_gt(t_share[2], 0.2); expect_gt(t_share[4], 0.08)
  expect_lt(max(abs(t_share - get("share_all"))), 0.005)                    # the truth of as2_sim_truth(): both orientations
  tol <- c(0.08, 0.05, 0.035, 0.025, 0.08, 0.08, 0.08)
  sd_s <- (1 - t_share) / sqrt(get("n13"))
  expect_true(all(tol > 2.5 * sd_s & tol < 4 * sd_s))
  expect_true(all(abs(out$cross_share[counted] - t_share) < tol))
  # the crossings themselves: within 15% of the planted number in the two cells that have them
  expect_lt(abs(out$cross_pairs[2] / get("X")[2] - 1), 0.15)
  expect_lt(abs(out$cross_pairs[4] / get("X")[4] - 1), 0.15)
  expect_gt(out$cross_rho[2], 0.15); expect_gt(out$cross_rho[4], 0.15)      # planted far above the 1 per 1,000 of real cells
  # these crossings are the excess of the overlap rate, the term A of the block model: with k copies, g = 1 and no
  # foreign DNA the rate is C / E = (k - 1 + A) / k. A = 0.31 and 0.32 in cells 2 and 4, and the counted crossings
  # give k X / E = 0.29 (crossings at offsets beyond 250 nt are not counted); cells without crossings have no excess
  C <- colSums(SummarizedExperiment::assay(sce, "overlap_C")[1:200, ])
  E <- colSums(SummarizedExperiment::assay(sce, "overlap_E_panel")[1:200, ])
  A_rate <- cx_k * C / E - (cx_k - 1); A_cross <- cx_k * out$cross_pairs / E
  expect_true(all(A_rate[c(2, 4)] > 0.28 & A_rate[c(2, 4)] < 0.34))
  expect_true(all(A_cross[c(2, 4)] / A_rate[c(2, 4)] > 0.85 & A_cross[c(2, 4)] / A_rate[c(2, 4)] < 1))
  expect_true(all(abs(A_rate[c(1, 3, 7, 8)]) < 0.02))
  # the estimate of a cell is that of its own pairs against the recorded reference
  ref <- data.table::as.data.table(cx_md(out)$reference)
  for (j in c(2, 8)) {
    f <- load_overlap_fragments(sce$bedpe_file[j], sce$overlap_max_length[j], cx_tag, 0L, cx_nse)
    e <- cross_estimate(cross_within(split(f[, list(Start, Length, Strandedness)], f$Chr), used[[j]]$ok, cx_bin, cx_tag, cx_nse), ref)
    expect_equal(out$cross_share[j], e[["s"]])
  }
  # nothing else of the object changes
  expect_equal(SummarizedExperiment::assays(out), SummarizedExperiment::assays(sce))
  expect_equal(out$overlap_max_length, sce$overlap_max_length)
})

test_that("count_crossings records the reference and the settings; shallow cells are not counted and are not reference cells (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted(); md <- cx_md(out)
  expect_named(md, c("reference", "n_ref_pairs", "ref_pairs_13_250", "params"))
  # the reference: one row per 20-nt class of L with pairs; r near 1 for the uniform synthetic density
  ref <- md$reference
  expect_s3_class(ref, "data.frame"); expect_named(ref, c("c", "obs", "exp", "r"))
  expect_equal(ref$c, 3:13)
  expect_equal(ref$r, ref$obs / ref$exp)
  expect_true(all(abs(ref$obs - ref$exp) < 3 * sqrt(ref$exp)))             # within 3 SD of a count
  expect_true(all(abs(ref$r - 1) < 0.08))
  expect_equal(sum(ref$obs) / sum(ref$exp), 1, tolerance = 0.02)
  # 7 reference cells with 7 different length caps, paired within the quartiles of the cap (2, 2, 1 and 2 cells): 3 pairs
  expect_equal(anyDuplicated(sce$overlap_max_length[-6]), 0L)
  expect_equal(md$n_ref_pairs, 3L)
  expect_gt(md$ref_pairs_13_250, 1e5)
  expect_gt(sum(ref$obs), 0.1 * md$ref_pairs_13_250)                       # pairs at 13-30: about 1 in 7 of those at 13-250
  expect_lt(sum(ref$obs), 0.2 * md$ref_pairs_13_250)
  expect_equal(md$params, list(min_fragments = cx_min, min_bin_fraction = 0.1, seed = 20261125L, tag_overlap = 10L,
                               near_start_exclusion = 10L, dup_window = 0L, bin_size = cx_bin, cells = 7L))
  # the shallow cell 6: its fragments are reported, nothing else
  expect_gt(out$cross_fragments[6], 1000)
  expect_equal(unlist(cx_cd(out)[6, -1], use.names = FALSE), rep(NA_real_, 3))
  expect_false(anyNA(cx_cd(out)[-6, ]))
  # ... and its file is never read, for its own count or for the reference: the same numbers without the file
  short <- cx_short1()
  gone <- sce; gone$bedpe_file[6] <- file.path(dirname(sce$bedpe_file[6]), "moved", "cell6.bam.bedpe")
  expect_equal(cx_cd(cx_short(gone)), cx_cd(short))
  expect_equal(cx_md(cx_short(gone)), cx_md(short))
  # a cell without a length cap (cell 5 here) is not usable either: not counted, and its file is not read
  nocap <- gone; nocap$overlap_max_length[5] <- NA; nocap$bedpe_file[5] <- gone$bedpe_file[6]
  one5 <- cx_short(nocap, cells = c(1, 5))
  expect_true(is.na(one5$cross_pairs[5]) && is.finite(one5$cross_pairs[1]))
  expect_equal(cx_md(one5)$params$cells, 1L)
  # the limit is inclusive: two cells at a limit of exactly the fragments of the smaller one are both counted,
  # against each other as the one reference pair; one fragment more leaves one cell, and no reference
  pair <- sce[, c(1, 8)]
  lim <- min(out$cross_fragments[c(1, 8)])
  at <- count_crossings(pair, min_fragments = lim, n_cpu = 1)
  expect_true(all(is.finite(at$cross_pairs)))
  expect_equal(at$cross_fragments, out$cross_fragments[c(1, 8)])
  expect_equal(cx_md(at)$n_ref_pairs, 1L)
  expect_equal(cx_md(at)$params[c("min_fragments", "cells")], list(min_fragments = lim, cells = 2L))
  expect_error(count_crossings(pair, min_fragments = lim + 1, n_cpu = 1), "at least 2 cells")
})

test_that("the cells argument restricts the cells that are counted, not the reference (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted()
  sub <- count_crossings(sce, cells = c("cell2", "cell6", "cell8"), min_fragments = cx_min, n_cpu = 1)
  expect_equal(which(is.finite(sub$cross_pairs)), c(2L, 8L))                # cell 6 is below the limit
  expect_equal(cx_cd(sub)[c(2, 8), ], cx_cd(out)[c(2, 8), ])
  expect_equal(sub$cross_fragments, out$cross_fragments)                   # reported for every cell
  expect_true(all(is.na(sub$cross_share[-c(2, 8)])) && all(is.na(sub$cross_rho[-c(2, 8)])))
  # the reference is that of all cells above the limit
  expect_equal(cx_md(sub)$reference, cx_md(out)$reference)
  expect_equal(cx_md(sub)[c("n_ref_pairs", "ref_pairs_13_250")], cx_md(out)[c("n_ref_pairs", "ref_pairs_13_250")])
  expect_equal(cx_md(sub)$params, utils::modifyList(cx_md(out)$params, list(cells = 2L)))
  # indices and a logical select the same cells as names (short runs: one reference pair)
  by_name <- cx_short(sce, cells = c("cell1", "cell8"))
  expect_equal(which(is.finite(by_name$cross_pairs)), c(1L, 8L))
  expect_equal(cx_cd(by_name)[1, ], cx_cd(cx_short1())[1, ])
  expect_equal(cx_cd(cx_short(sce, cells = c(1, 8))), cx_cd(by_name))
  expect_equal(cx_cd(cx_short(sce, cells = seq_len(8) %in% c(1, 8))), cx_cd(by_name))
  # the files of the reference cells are needed also when these cells are not counted
  gone <- sce; gone$bedpe_file[3] <- file.path(dirname(sce$bedpe_file[3]), "moved", "cell3.bam.bedpe")
  expect_error(count_crossings(gone, cells = 1, min_fragments = cx_min, n_cpu = 1), "1 fragment file\\(s\\) not found")
  # no cell left to count
  expect_error(count_crossings(sce, cells = 6, min_fragments = cx_min, n_cpu = 1), "no cell with a fragment file")
  expect_error(count_crossings(sce, cells = "nobody", min_fragments = cx_min, n_cpu = 1), "no cell with a fragment file")
})

test_that("the result does not depend on n_cpu, the caller's random numbers are untouched, and the seed fixes the reference pairs (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted()
  withr::local_preserve_seed()
  set.seed(5); before <- stats::runif(1); set.seed(5)
  two <- count_crossings(sce, min_fragments = cx_min, n_cpu = 2)
  expect_equal(stats::runif(1), before)
  expect_equal(SummarizedExperiment::colData(two), SummarizedExperiment::colData(out))
  expect_equal(cx_md(two), cx_md(out))
  # one of the three reference pairs, drawn with the seed: the same seed draws the same pair, another seed can
  # draw another one (seeds 1 and 2 do, for these cells)
  a <- cx_short1(); a2 <- cx_short(sce, seed = 1); b <- cx_short(sce, seed = 2)
  expect_equal(cx_md(a)$n_ref_pairs, 1L)
  expect_equal(cx_md(a)$params$seed, 1)
  expect_equal(cx_md(a2), cx_md(a))
  expect_equal(cx_cd(a2), cx_cd(a))
  expect_false(cx_md(b)$ref_pairs_13_250 == cx_md(a)$ref_pairs_13_250)
  expect_false(isTRUE(all.equal(cx_md(b)$reference$r, cx_md(a)$reference$r)))
  expect_lt(cx_md(a)$ref_pairs_13_250 + cx_md(b)$ref_pairs_13_250, cx_md(out)$ref_pairs_13_250)
  # the estimate moves little with the reference (SD of r per class: a few percent)
  expect_lt(abs(a$cross_share[1] - out$cross_share[1]), 0.02)
  expect_lt(abs(b$cross_share[1] - out$cross_share[1]), 0.02)
})

test_that("fragments on chrX never enter: a cell with crossings on chrX only reads like a cell without crossings (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted(); fr <- cx_frags()
  # the crossings are there: among the pairs of cell 7 on chrX about a quarter are pieces of one molecule
  f7 <- cx_read(sce$bedpe_file[7], sce$overlap_max_length[7])
  on_x <- cx_truth(cx_cell_pairs(f7, list(chrX = rep(TRUE, cx_len / cx_bin))))
  expect_gt(on_x$share, 0.2); expect_gt(on_x$X, 3000)
  # the estimate of the cell is that of its autosomes: no crossings (SD of s 0.027: tolerance 0.08, as for cell 1)
  expect_lt(abs(out$cross_share[7]), 0.08)
  expect_lt(abs(out$cross_pairs[7]), 0.5 * on_x$X)
  # exactly: the same cell without its chrX fragments gives the same numbers, as a counted cell and as a reference
  # cell (cells 7 and 8 alone: they are the one reference pair)
  dir <- withr::local_tempdir()
  no_x <- sce; no_x$bedpe_file[7] <- file.path(dir, "cell7_autosomes.bam.bedpe")
  cx_write_bedpe(fr[[7]][fr[[7]]$Chr != "chrX"], no_x$bedpe_file[7])
  expect_lt(file.size(no_x$bedpe_file[7]), 0.75 * file.size(sce$bedpe_file[7]))
  with_x <- count_crossings(sce[, 7:8], min_fragments = cx_min, n_cpu = 1)
  alt <- count_crossings(no_x[, 7:8], min_fragments = cx_min, n_cpu = 1)
  expect_true(all(is.finite(with_x$cross_pairs)))
  expect_equal(cx_cd(alt), cx_cd(with_x))
  expect_equal(cx_md(alt), cx_md(with_x))
  expect_equal(with_x$cross_fragments, out$cross_fragments[7:8])
  # chromosome names with the "chr" prefix in the object: the same bins, and chrX is left out as before
  pref <- sce
  SummarizedExperiment::rowData(pref)$chr <- paste0("chr", SummarizedExperiment::rowData(sce)$chr)
  short <- cx_short(pref, cells = 7)
  expect_equal(cx_cd(short), cx_cd(cx_short(sce, cells = 7)))
  expect_equal(short$cross_fragments[7], out$cross_fragments[7])
  # the rows of the estimate are the autosomal ones, although the chrX bins are in overlap_bin_set
  expect_true(all(SummarizedExperiment::rowData(sce)$overlap_bin_set[201:300]))
  expect_equal(block_used_rows(sce), 1:200); expect_equal(block_used_rows(pref), 1:200)
})

test_that("only the bins of the fit that pass the near-empty mask are used: overlap_bin_set, excluded arms, the mask of each cell (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted()
  # cells 1 and 3 of an object whose chr1 bins 1-10 are outside overlap_bin_set and whose chr2 bins 51-100 lie on an
  # excluded arm; in the fragment counts of the object, cell 1 is near-empty in chr1 bins 21-25 and cell 3 in chr1 bins
  # 31-35 (the files are unchanged, so the pairs of these bins exist). The settings of the run are recorded.
  mod <- sce[, c(1, 3)]
  rd <- SummarizedExperiment::rowData(mod)
  rd$overlap_bin_set[1:10] <- FALSE
  rd$arm_excluded <- FALSE; rd$arm_excluded[151:200] <- TRUE
  SummarizedExperiment::rowData(mod) <- rd
  N <- SummarizedExperiment::assay(mod, "overlap_N"); N[21:25, 1] <- 1; N[31:35, 2] <- 1
  SummarizedExperiment::assay(mod, "overlap_N") <- N
  S4Vectors::metadata(mod)$songbird <- list(tag_overlap = 10, dup_window = 0, near_start_exclusion = 10, bin.size = cx_bin,
                                            cells = colnames(mod))
  m <- count_crossings(mod, min_fragments = cx_min, n_cpu = 1)
  used <- lapply(1:2, function(j) cx_used(mod, j))
  expect_equal(vapply(used, function(u) sum(unlist(u$ok)), numeric(1)), c(135, 135))      # of 200 autosomal bins
  expect_false(any(used[[1]]$ok$chr1[c(1:10, 21:25)])); expect_true(all(used[[2]]$ok$chr1[21:25]))
  # fragments: those of the used bins
  expect_equal(m$cross_fragments, vapply(used, function(u) u$frags, numeric(1)))
  expect_true(all(m$cross_fragments < 0.7 * out$cross_fragments[c(1, 3)]))
  # pairs: those whose reference fragment starts in a used bin of the cell
  f <- lapply(1:2, function(j) cx_read(mod$bedpe_file[j], mod$overlap_max_length[j]))
  W <- vapply(1:2, function(j) cx_truth(cx_cell_pairs(f[[j]], used[[j]]$ok))$W, numeric(1))
  expect_equal(m$cross_pairs, m$cross_share * W)
  W_all <- out$cross_pairs[c(1, 3)] / out$cross_share[c(1, 3)]
  expect_true(all(W / W_all > 0.6 & W / W_all < 0.75))                        # 135 of 200 bins
  expect_equal(m$cross_rho, m$cross_pairs / m$cross_fragments)
  # the reference: the pairs between the two cells, both ways, with the reference fragment in a bin that BOTH cells
  # use (130 bins), counted by brute force
  both <- Map(function(a, b) a & b, used[[1]]$ok, used[[2]]$ok)
  expect_equal(sum(unlist(both)), 130)
  x <- data.table::rbindlist(lapply(names(both), function(ch) {
    a <- f[[1]][f[[1]]$Chr == ch]; b <- f[[2]][f[[2]]$Chr == ch]
    rbind(cx_in_bins(cx_brute(a, b), both[[ch]], cx_bin), cx_in_bins(cx_brute(b, a), both[[ch]], cx_bin))
  }))
  x <- x[x$same & x$d >= 13 & x$d <= 250]
  md <- cx_md(m)
  expect_equal(md$n_ref_pairs, 1L)
  expect_equal(md$ref_pairs_13_250, nrow(x))
  x <- x[x$L >= 60L]
  cls <- pmin(pmin(x$L, 262L) %/% 20L, 14L)
  obs <- tapply(x$d <= 30, cls, sum); ex <- tapply(18 / (pmin(x$L, 261L) - 23), cls, sum)
  expect_equal(md$reference$c, as.integer(names(obs)))
  expect_equal(md$reference$obs, as.numeric(obs))
  expect_equal(md$reference$exp, as.numeric(ex))
  expect_equal(md$reference$r, as.numeric(obs / ex))
  expect_equal(md$params[c("tag_overlap", "near_start_exclusion", "dup_window", "bin_size", "cells")],
               list(tag_overlap = 10L, near_start_exclusion = 10L, dup_window = 0, bin_size = cx_bin, cells = 2L))
})

test_that("count_crossings stops with a clear message when its inputs are missing or the run had other settings (1.18.0)", {
  sce <- cx_cells()
  bare <- SingleCellExperiment::SingleCellExperiment(assays = list(reads = matrix(1, 4, 3)))
  expect_error(count_crossings(bare), "overlap_N")
  SummarizedExperiment::assay(bare, "overlap_N") <- matrix(100, 4, 3)
  expect_error(count_crossings(bare), "colData bedpe_file")
  # arguments, checked before any file is read
  expect_error(count_crossings(sce, seed = NA), "seed"); expect_error(count_crossings(sce, seed = "a"), "seed")
  expect_error(count_crossings(sce, n_ref_pairs = 0), "n_ref_pairs")
  expect_error(count_crossings(sce, n_ref_pairs = c(1, 2)), "n_ref_pairs")
  expect_error(count_crossings(sce, n_ref_pairs = NA), "n_ref_pairs")
  # the estimate is defined for tag_overlap = 10 and near_start_exclusion = 10: a run with other settings is refused
  run <- function(tag, nse) list(songbird = list(tag_overlap = tag, dup_window = 0, near_start_exclusion = nse,
                                                  bin.size = cx_bin, cells = colnames(sce)))
  other <- sce; S4Vectors::metadata(other) <- run(12, 10)
  expect_error(count_crossings(other, min_fragments = cx_min, n_cpu = 1),
               "defined for tag_overlap = 10 and near_start_exclusion = 10 \\(this run: 12, 10\\)")
  S4Vectors::metadata(other) <- run(10, 12)
  expect_error(count_crossings(other, min_fragments = cx_min, n_cpu = 1), "this run: 10, 12")
  S4Vectors::metadata(other) <- run(9, 0)
  expect_error(count_crossings(other, min_fragments = cx_min, n_cpu = 1), "this run: 9, 0")
  # an object of two runs (cbind): the same settings in both are fine; runs that differ are refused, and the cells
  # of one run alone (a subset of the object) are counted
  runs <- function(dup) {
    one <- function(cells, dup) list(tag_overlap = 10, dup_window = dup, near_start_exclusion = 10, bin.size = cx_bin, cells = cells)
    list(songbird = one(c("cell1", "cell8"), 0), songbird = one(paste0("cell", 2:7), dup))
  }
  S4Vectors::metadata(other) <- runs(0)
  expect_equal(cx_cd(cx_short(other)), cx_cd(cx_short1()))
  S4Vectors::metadata(other) <- runs(2)
  # the message names the function, the setting that differs and the way out (the object subset to one run)
  msg <- conditionMessage(expect_error(count_crossings(other, min_fragments = cx_min, n_cpu = 1)))
  expect_match(msg, "^count_crossings: ")
  expect_match(msg, "different dup_window (0, 2)", fixed = TRUE)
  expect_match(msg, "subset it to the cells of one process.batch run", fixed = TRUE)
  first <- count_crossings(other[, c(1, 8)], min_fragments = cx_min, n_cpu = 1)
  expect_true(all(is.finite(first$cross_pairs)))
  expect_equal(cx_md(first)$params$dup_window, 0)
  # the bins
  norow <- sce; SummarizedExperiment::rowData(norow)$start <- NULL
  expect_error(count_crossings(norow, min_fragments = cx_min, n_cpu = 1), "rowData chr, start and end")
  allx <- sce; SummarizedExperiment::rowData(allx)$chr <- "X"
  expect_error(count_crossings(allx, min_fragments = cx_min, n_cpu = 1), "no autosomal bins")
  nofit <- sce; SummarizedExperiment::rowData(nofit)$overlap_bin_set <- FALSE
  expect_error(count_crossings(nofit, min_fragments = cx_min, n_cpu = 1), "no autosomal bins")
  # no usable cell: too few fragments, no length cap, no file name
  expect_error(count_crossings(sce, n_cpu = 1), "no cell with a fragment file.*at least 3e\\+05 fragments")
  nocap <- sce; nocap$overlap_max_length <- NULL
  expect_error(count_crossings(nocap, min_fragments = cx_min, n_cpu = 1), "length cap \\(overlap_max_length\\)")
  noname <- sce; noname$bedpe_file <- NA_character_
  expect_error(count_crossings(noname, min_fragments = cx_min, n_cpu = 1), "no cell with a fragment file")
  # fewer than 2 usable cells: no reference
  expect_error(count_crossings(sce[, c(1, 6)], min_fragments = cx_min, n_cpu = 1), "at least 2 cells")
  expect_error(count_crossings(sce[, 1], min_fragments = cx_min, n_cpu = 1), "at least 2 cells")
  # the fragment files are not on disk: the message says what is needed
  moved <- sce; moved$bedpe_file <- file.path(dirname(sce$bedpe_file), "moved", basename(sce$bedpe_file))
  msg <- conditionMessage(expect_error(count_crossings(moved, min_fragments = cx_min, n_cpu = 1)))
  expect_match(msg, "7 fragment file(s) not found", fixed = TRUE)           # the shallow cell is not needed
  expect_match(msg, "cell1.bam.bedpe", fixed = TRUE)
  expect_match(msg, "The crossings are counted from the fragment files", fixed = TRUE)
  expect_match(msg, "count_crossings()", fixed = TRUE)
  expect_match(msg, "colData bedpe_file", fixed = TRUE)
  # a file that cannot be read stops the run with the reason; an empty file leaves the reference without pairs
  dir <- withr::local_tempdir()
  bad <- sce[, c(1, 8)]; bad$bedpe_file[2] <- file.path(dir, "broken.bam.bedpe")
  writeLines(c("chr1\t100\t200", "chr1\t300\t400"), bad$bedpe_file[2])
  expect_error(count_crossings(bad, min_fragments = cx_min, n_cpu = 1), "count_crossings: 1 job\\(s\\) failed")
  file.create(bad$bedpe_file[2])
  expect_error(count_crossings(bad, min_fragments = cx_min, n_cpu = 1), "gave no pairs at 13-250 nt")
})

test_that("a worker that dies stops count_crossings; the estimates are not written to other cells (1.18.0)", {
  # mclapply returns NULL for a job whose worker was killed (and warns that a call did not deliver a result). Before
  # the fix of 2026-12-02 the run went on: with the worker of cell 5 killed, cell 5 got the estimate of cell 7, cell 7
  # that of cell 8 and cell 8 that of cell 1; a worker killed in a reference pair was lost without a trace (the
  # reference had the pairs of 2 cell pairs, n_ref_pairs said 3). Now the run stops and says that a job failed.
  sce <- cx_cells()
  dead <- "^count_crossings: 1 job\\(s\\) failed: a worker died \\(memory\\?\\)$"
  parent <- Sys.getpid(); real <- load_overlap_fragments
  # every file that a worker reads is written to a log; the worker that reads the victim's file is then killed
  die_at <- function(victim, log) function(file, ...) {
    if (Sys.getpid() != parent) {
      cat(basename(file), "\n", sep = "", file = log, append = TRUE)
      if (basename(file) == victim) tools::pskill(Sys.getpid(), tools::SIGKILL)
    }
    real(file, ...)
  }
  # the warning of mclapply about the lost job is expected; any other warning is reported
  lost_job <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (identical(deparse(conditionCall(w)[[1]]), "parallel::mclapply")) invokeRestart("muffleWarning")
  })
  # (a) the worker that counts cell 5. Cell 5 is in no reference pair: its file is read once, for its own count,
  # after the 6 files of the 3 reference pairs; the 6 other cells are counted to the end (13 files read in all)
  log_a <- withr::local_tempfile()
  local_mocked_bindings(load_overlap_fragments = die_at("cell5.bam.bedpe", log_a))
  expect_error(lost_job(count_crossings(sce, min_fragments = cx_min, n_cpu = 2)), dead)
  read_a <- readLines(log_a)
  expect_equal(sum(read_a == "cell5.bam.bedpe"), 1L)
  expect_length(read_a, 13L)
  # (b) a worker of a reference pair (cell 3; cell 5 is the cell to count): the run stops at the reference, before
  # any cell is counted
  log_b <- withr::local_tempfile()
  local_mocked_bindings(load_overlap_fragments = die_at("cell3.bam.bedpe", log_b))
  expect_error(lost_job(count_crossings(sce, cells = 5, min_fragments = cx_min, n_cpu = 2)), dead)
  read_b <- readLines(log_b)
  expect_equal(sum(read_b == "cell3.bam.bedpe"), 1L)
  expect_false("cell5.bam.bedpe" %in% read_b)
  expect_lte(length(read_b), 6L)
  # without a kill the same call with 2 workers runs to the end (the stop is not an effect of the mock itself)
  local_mocked_bindings(load_overlap_fragments = die_at("nobody.bam.bedpe", withr::local_tempfile()))
  ok <- count_crossings(sce, cells = 5, min_fragments = cx_min, n_cpu = 2)
  expect_equal(cx_cd(ok)[5, ], cx_cd(cx_counted())[5, ])
})

# ---- cell_block_model(A = NULL) -----------------------------------------------------------------------------------

test_that("cell_block_model(A = NULL) counts the crossings itself when the fragment files are on disk (1.18.0)", {
  sce <- cx_cells(); out <- cx_counted()
  expect_false(any(cx_cols %in% names(SummarizedExperiment::colData(sce))))
  fit <- function(x, ...) cell_block_model(x, g = 1, min_fragments = cx_min, deep_fragments = cx_min,
                                           phi_grid = c(0, 0.1, 0.2), n_boot = 0L, n_cpu = 1, ...)
  msgs <- testthat::capture_messages(bm <- fit(sce))
  expect_true(any(grepl("counting crossings (count_crossings) from the fragment files", msgs, fixed = TRUE)))
  # the columns and the metadata of count_crossings(min_fragments = deep_fragments)
  for (v in cx_cols) expect_equal(bm[[v]], out[[v]])
  expect_equal(cx_md(bm), cx_md(out))
  # the block constants come from these crossings: rho of the block = crossings / fragments of its deep cells
  md <- S4Vectors::metadata(bm)$block_model
  deep <- which(out$cross_fragments >= cx_min)
  expect_equal(md$settings$A, "crossings")
  expect_equal(md$pooled$rho, sum(out$cross_pairs[deep]) / sum(out$cross_fragments[deep]))
  expect_equal(md$constants$rho_b, md$pooled$rho)                          # one block
  expect_true(all(is.finite(md$constants$A_b) & md$constants$A_b > 0 & md$constants$A_b < 1))
  expect_true(all(is.finite(bm$scale_k[deep]))); expect_true(is.na(bm$scale_k[6]))
  expect_equal(bm$block_deep, seq_len(8) %in% deep)
  # an object that has the crossings is not counted again, and gives the same estimate
  msgs2 <- testthat::capture_messages(bm2 <- fit(out))
  expect_false(any(grepl("counting crossings", msgs2)))
  expect_equal(S4Vectors::metadata(bm2)$block_model$constants, md$constants)
  expect_equal(bm2$scale_k, bm$scale_k)
  # a fixed A needs neither crossings nor files
  moved <- sce; moved$bedpe_file <- file.path(dirname(sce$bedpe_file), "moved", basename(sce$bedpe_file))
  fixed <- suppressMessages(fit(moved, A = 0.05))
  expect_false(any(cx_cols %in% names(SummarizedExperiment::colData(fixed))))
  expect_equal(S4Vectors::metadata(fixed)$block_model$settings$A, "fixed")
  # without the files (moved, or no colData bedpe_file) it stops and names the ways out
  nofile <- sce; nofile$bedpe_file <- NULL
  for (x in list(moved, nofile)) {
    msg <- conditionMessage(expect_error(suppressMessages(fit(x))))
    expect_match(msg, "count_crossings()", fixed = TRUE)
    expect_match(msg, "counted from the fragment files", fixed = TRUE)
    expect_match(msg, "give A as a number", fixed = TRUE)
    expect_match(msg, "ploidy_correction(method = \"excess\")", fixed = TRUE)
  }
})
