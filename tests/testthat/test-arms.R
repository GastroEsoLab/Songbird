# Chromosome arms (1.17.0, TODO P2 and P3): arm units, per-arm segmentation, excluded acrocentric short arms. Synthetic only.

test_that("bins get their arm; acrocentric short arms are excluded; unknown genomes use chromosomes", {
  a <- bin_arm_units(c("18", "chr18", "18", "21", "21", "1"), c(1, 1, 30e6 + 1, 5e6 + 1, 40e6 + 1, 200e6 + 1),
                     c(5e5, 5e5, 30.5e6, 5.5e6, 40.5e6, 200.5e6), "hg38")
  expect_equal(a$unit, c("18p", "18p", "18q", "21p", "21q", "1q"))
  expect_equal(a$excluded, c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_false(is.null(arm_table("hg19")))
  expect_null(arm_table("mm10"))
  b <- bin_arm_units(c("1", "2"), c(1, 1), c(5e5, 5e5), "mm10")
  expect_equal(b$unit, c("1", "2"))
  expect_false(any(b$excluded))
  # every hg38 chromosome has its centromere inside the chromosome
  t38 <- arm_table("hg38")
  expect_true(all(t38$cen_start > 0 & t38$cen_end < t38$chr_end & t38$cen_start < t38$cen_end))
  expect_equal(sort(t38$chr[t38$acrocentric]), sort(c("13", "14", "15", "21", "22")))
})

test_that("one unit reproduces the whole-genome segmentation", {
  set.seed(5)
  x <- c(rnorm(300, 1, 0.1), rnorm(80, 1.5, 0.1), rnorm(400, 1, 0.1), 4, rnorm(200, 0.5, 0.1))
  f <- rep(FALSE, length(x)); f[c(50:55, 700)] <- TRUE
  one <- segment_reads(x, f, unit = rep("a", length(x))); all <- segment_reads(x, f)
  inner <- 3:(length(x) - 2)                                   # the first and last bins follow the one-sided edge rule
  expect_equal(one[inner], all[inner])
  expect_error(segment_reads(x, f, unit = "a"), "one value per bin")
})

test_that("each arm is segmented on its own with the threshold of the whole cell", {
  set.seed(8)
  n_long <- 2000
  # a long arm at 1.0 and, after it, a short arm of 30 bins at 1.15 (15% step, as a small real difference) and a
  # short arm of 30 bins with no change at all
  x <- c(rnorm(n_long, 1, 0.1), rnorm(30, 1.15, 0.1), rnorm(30, 1, 0.1))
  u <- c(rep("1q", n_long), rep("2p", 30), rep("2q", 30))
  s <- segment_reads(x, NULL, unit = u)
  expect_lt(abs(mean(s[u == "2p"]) - 1.15), 0.05)              # the short arm keeps its own level
  expect_equal(length(unique(s[u == "2q"])), 1L)              # no break inside a short arm without a change
  expect_equal(length(unique(s[u == "1q"])), 1L)
  # no segment crosses a unit border: the two short arms are separate even at similar levels
  y <- c(rnorm(n_long, 1, 0.1), rnorm(30, 1.05, 0.1), rnorm(30, 1.05, 0.1))
  s2 <- segment_reads(y, NULL, unit = u)
  expect_false(isTRUE(all.equal(s2[n_long + 1], s2[n_long + 31])))
})

test_that("a one-bin amplicon keeps its value per arm, and a smoothed singlet takes its value from its own arm", {
  set.seed(9)
  x <- c(rnorm(500, 1, 0.08), 10, rnorm(500, 1, 0.08), rnorm(400, 2, 0.08))   # 1401 bins
  u <- c(rep("3p", 1001), rep("4q", 400))
  s <- segment_reads(x, NULL, unit = u)
  expect_equal(s[501], x[501])                                 # the amplicon bin: its own value
  expect_lt(abs(s[1002] - 2), 0.2)                             # first bin of 4q: its own level, not 3p's
  expect_lt(abs(s[1001] - 1), 0.2)                             # last bin of 3p: its own level
})

arm_sce <- function() {
  chr <- rep(c("13", "18"), each = 100)
  start <- c((0:99) * 5e5 + 1, (0:99) * 5e5 + 1)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(reads = matrix(stats::rnorm(400, 1, 0.05), 200, 2)))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$start <- start
  SummarizedExperiment::rowData(sce)$end <- start + 5e5 - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  SummarizedExperiment::rowData(sce)$overlap_bin_set_base <- TRUE
  sce
}

test_that("default path (P2 without P3): excluded bins leave a whole-genome segmentation and get 0", {
  set.seed(21)
  # 13p (excluded) at a high level next to 13q and chr18 at 1.0: whole-genome UBH without the excluded bins
  chr <- rep(c("13", "18"), each = 100); start <- c((0:99) * 5e5 + 1, (0:99) * 5e5 + 1)
  au <- bin_arm_units(chr, start, start + 5e5 - 1, "hg38")
  x <- rnorm(200, 1, 0.05); x[au$excluded] <- rnorm(sum(au$excluded), 3, 0.05)
  s <- segment_reads(x, au$excluded)                            # as process.cell(segment_by_arm = FALSE, exclude_acro_p = TRUE)
  expect_true(all(s[au$excluded] == 0))
  ref <- segment_reads(x[!au$excluded], NULL)                   # the same as segmenting the other bins alone
  expect_equal(s[!au$excluded], ref)
  expect_true(all(abs(s[!au$excluded] - 1) < 0.2))              # the 13p level does not leak into 13q
  # the object side: chromosomes as units, 13p excluded
  k <- annotate_arms(arm_sce(), genome = "hg38", exclude_acro_p = TRUE, by_arm = FALSE)
  rd <- SummarizedExperiment::rowData(k)
  expect_equal(rd$arm_unit, chr)
  expect_equal(rd$arm_excluded, au$excluded)
  expect_false(any(rd$overlap_bin_set[au$excluded]))
})

test_that("annotate_arms writes the units, excludes 13p and records what it did", {
  set.seed(1)
  m <- annotate_arms(arm_sce(), genome = "hg38")
  rd <- SummarizedExperiment::rowData(m)
  p13 <- rd$chr == "13" & (rd$start + rd$end) / 2 < (16.5e6 + 18.9e6) / 2
  expect_equal(rd$arm_excluded, p13)
  expect_true(all(rd$arm_unit[rd$chr == "18" & rd$start < 15e6] == "18p"))
  expect_true(all(rd$arm_unit[rd$chr == "18" & rd$start > 22e6] == "18q"))
  expect_false(any(rd$overlap_bin_set[p13]))
  expect_false(any(rd$overlap_bin_set_base[p13]))
  expect_true(all(rd$overlap_bin_set[!p13]))
  md <- S4Vectors::metadata(m)$arms
  expect_equal(md$excluded, sum(p13))
  expect_true(md$table)
  k <- annotate_arms(arm_sce(), genome = "hg38", exclude_acro_p = FALSE, by_arm = FALSE)
  expect_equal(SummarizedExperiment::rowData(k)$arm_unit, rep(c("13", "18"), each = 100))
  expect_false(any(SummarizedExperiment::rowData(k)$arm_excluded))
  expect_message(annotate_arms(arm_sce(), genome = "mm10"), "no arm table")
  expect_error(annotate_arms(arm_sce(), exclude_acro_p = NA), "TRUE or FALSE")
})

test_that("segment_by_arm gives excluded and missing bins 0 and needs the arms", {
  set.seed(2)
  s <- arm_sce(); R <- SummarizedExperiment::assay(s, "reads"); R[150, 1] <- NA; SummarizedExperiment::assay(s, "reads") <- R
  expect_error(segment_by_arm(s), "annotate_arms")
  m <- segment_by_arm(annotate_arms(s, genome = "hg38"))
  S <- SummarizedExperiment::assay(m, "segmented")
  ex <- SummarizedExperiment::rowData(m)$arm_excluded
  expect_true(all(S[ex, ] == 0))
  expect_equal(S[150, 1], 0)
  expect_true(all(S[!ex & seq_len(200) != 150, ] > 0))
  expect_true(S4Vectors::metadata(m)$arms$segment_by_arm)
})

test_that("excluded bins get no call from cell_excess_A or copyCall", {
  sce <- default_sce(run = FALSE)
  ex <- rep(FALSE, nrow(sce)); ex[1:20] <- TRUE
  SummarizedExperiment::rowData(sce)$arm_excluded <- ex
  SummarizedExperiment::rowData(sce)$arm_unit <- SummarizedExperiment::rowData(sce)$chr
  sce <- ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)   # 1.18.0: by name
  sce <- copyCall(sce, n_cpu = 1)
  called <- which(colSums(is.finite(SummarizedExperiment::assay(sce, "copy"))) > 0)
  expect_gt(length(called), 0)
  expect_true(all(is.na(SummarizedExperiment::assay(sce, "copy_A")[1:20, ])))
  expect_true(all(is.na(SummarizedExperiment::assay(sce, "copy")[1:20, called])))
  expect_true(all(is.finite(SummarizedExperiment::assay(sce, "copy")[21:300, called])))
})

test_that("a segment is split at the arm border in cell_excess_A", {
  # chr1 bins 1-150 = "1p", 151-300 = "1q"; the depth is the same on both, but 1p has 3 copies by its overlaps and
  # 1q 2; one depth run spans both arms. Split per arm, each arm takes its own copy number.
  p <- rep(2, 1200); p[1:150] <- 3
  sce <- excess_sce(list(p, p, p, p), A = 0.1, g = 0.97, seed = 4)
  S <- SummarizedExperiment::assay(sce, "segmented"); S[1:300, ] <- 1.7 * 2.5; SummarizedExperiment::assay(sce, "segmented") <- S
  SummarizedExperiment::rowData(sce)$arm_unit <- c(rep("1p", 150), rep("1q", 150), SummarizedExperiment::rowData(sce)$chr[301:1200])
  cp <- SummarizedExperiment::assay(cell_excess_A(sce, g = 0.97, min_fragments = 1e4, n_cpu = 1), "copy_A")
  expect_true(all(cp[1:150, ] == 3))
  expect_true(all(cp[151:300, ] == 2))
})

test_that("segment_by_arm uses the stored filter flags, or 0 reads and 0 depth in older objects", {
  set.seed(12)
  s <- arm_sce(); R <- SummarizedExperiment::assay(s, "reads")
  fl <- rep(FALSE, 200); fl[c(130, 131, 160)] <- TRUE; R[fl, ] <- 0          # filtered bins are stored as 0, as in real objects
  SummarizedExperiment::assay(s, "reads") <- R
  ref <- vapply(1:2, function(j) segment_reads(R[, j], fl, unit = bin_arm_units(rep(c("13", "18"), each = 100),
                SummarizedExperiment::rowData(s)$start, SummarizedExperiment::rowData(s)$end, "hg38")$unit), numeric(200))
  a <- annotate_arms(s, genome = "hg38"); ex <- SummarizedExperiment::rowData(a)$arm_excluded
  ref2 <- vapply(1:2, function(j) segment_reads(R[, j], fl | ex, unit = SummarizedExperiment::rowData(a)$arm_unit), numeric(200))
  SummarizedExperiment::rowData(a)$reads_filtered <- fl
  expect_equal(unname(SummarizedExperiment::assay(segment_by_arm(a), "segmented")), unname(ref2))
  # an older object: no flags; 0 reads with 0 segmented depth are taken as filtered
  b <- annotate_arms(s, genome = "hg38"); G <- matrix(1, 200, 2); G[fl, ] <- 0
  SummarizedExperiment::assay(b, "segmented") <- G
  expect_message(m <- segment_by_arm(b), "no stored filter flags")
  expect_equal(unname(SummarizedExperiment::assay(m, "segmented")), unname(ref2))
  # filtered bins as real zeros would add breaks: the result must differ from that
  bad <- vapply(1:2, function(j) segment_reads(R[, j], ex, unit = SummarizedExperiment::rowData(a)$arm_unit), numeric(200))
  expect_false(isTRUE(all.equal(unname(ref2), unname(bad))))
})

test_that("a low single bin at an arm end is smoothed into its arm; gaps are bridged inside the arm only", {
  set.seed(13)
  x <- c(0.6, rnorm(499, 1, 0.03), rnorm(500, 2, 0.03))
  u <- c(rep("5p", 500), rep("5q", 500))
  s <- segment_reads(x, NULL, unit = u)
  expect_equal(s[1], s[2])                                      # first bin of 5p: low noise bin smoothed
  # a step in the last bin of 5p followed by one filtered bin: judged inside 5p only, never against 5q's level
  y <- c(rnorm(498, 1, 0.03), 3, NA, rnorm(500, 2.5, 0.03)); f <- is.na(y)
  s2 <- segment_reads(ifelse(f, 0, y), f, unit = u)
  expect_equal(s2[500], 0)
  expect_equal(s2[499], 3)                                      # a high last bin keeps its value
})

test_that("the exclusion can be undone and the record follows", {
  set.seed(14)
  a <- annotate_arms(arm_sce(), genome = "hg38")
  u <- annotate_arms(a, genome = "hg38", exclude_acro_p = FALSE)
  rd <- SummarizedExperiment::rowData(u)
  expect_true(all(rd$overlap_bin_set)); expect_true(all(rd$overlap_bin_set_base))
  expect_equal(S4Vectors::metadata(u)$arms$excluded, 0)
  # with a hotspot mask in place, undoing the exclusion keeps the hotspots out
  h <- mask_overlap_hotspots(a, hotspots = data.frame(chr = "18", start = 1, end = 5e5))
  hu <- annotate_arms(h, genome = "hg38", exclude_acro_p = FALSE)
  r2 <- SummarizedExperiment::rowData(hu)
  expect_false(r2$overlap_bin_set[r2$chr == "18" & r2$start == 1])
  expect_true(all(r2$overlap_bin_set[!(r2$chr == "18" & r2$start == 1)]))
  m2 <- S4Vectors::metadata(segment_by_arm(a))$arms
  expect_true(m2$segment_by_arm); expect_true(m2$exclude_acro_p)          # annotate does not drop segment_by_arm, and back
  expect_true(S4Vectors::metadata(annotate_arms(segment_by_arm(a), genome = "hg38"))$arms$segment_by_arm)
})
