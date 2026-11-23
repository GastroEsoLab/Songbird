# overlap_hotspots() and mask_overlap_hotspots() (1.16.0). Synthetic objects only; the list file is package data.

hot_sce <- function(n = 40, chr_prefix = "", bin = 500000, genome = NULL) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(segmented = matrix(1, n, 2)))
  SummarizedExperiment::rowData(sce)$chr <- paste0(chr_prefix, rep("18", n))
  SummarizedExperiment::rowData(sce)$start <- (seq_len(n) - 1) * bin + 1
  SummarizedExperiment::rowData(sce)$end <- seq_len(n) * bin
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- c(TRUE, TRUE, FALSE, rep(TRUE, n - 3))   # bin 3 outside the set
  if (!is.null(genome)) S4Vectors::metadata(sce)$songbird <- list(genome = genome)
  sce
}

test_that("the shipped list is readable and every bin has a prior track", {
  h <- overlap_hotspots()
  expect_true(all(c("chr", "start", "end", "direction", "panels_tested", "panels_flagged", "prior") %in% names(h)))
  expect_type(h$chr, "character")
  expect_gt(nrow(h), 0)
  expect_true(all(h$prior != "none"))
  expect_true(all(h$panels_flagged >= 3))
  expect_true(all(h$panels_flagged / h$panels_tested >= 2 / 3))
  expect_equal(nrow(h), 123L)
  expect_true(all(h$end - h$start + 1 <= 500000 & (h$start - 1) %% 500000 == 0))   # last bin of a chromosome is shorter
  expect_true(any(h$chr == "18" & h$start == 1))           # chr18:0-0.5 Mb, the bin behind the 18p calls
  expect_error(overlap_hotspots("hg19"))
})

test_that("listed bins leave the bin set, the rest stays, and the change can be undone", {
  sce <- hot_sce()
  m <- mask_overlap_hotspots(sce)
  rd <- SummarizedExperiment::rowData(m)
  expect_true(rd$overlap_hotspot[1])                        # chr18:1-500000 is listed
  expect_false(rd$overlap_bin_set[1])
  expect_equal(sum(rd$overlap_hotspot), sum(overlap_hotspots()$chr == "18" & overlap_hotspots()$start <= 40 * 500000))
  base <- c(TRUE, TRUE, FALSE, rep(TRUE, 37))
  expect_equal(rd$overlap_bin_set_base, base)
  expect_equal(rd$overlap_bin_set, base & !rd$overlap_hotspot)
  expect_equal(S4Vectors::metadata(m)$overlap_hotspots$removed, sum(base & rd$overlap_hotspot))
  expect_true(S4Vectors::metadata(m)$overlap_hotspots$masked)
  m2 <- mask_overlap_hotspots(m)                            # twice = once
  expect_equal(SummarizedExperiment::rowData(m2)$overlap_bin_set, rd$overlap_bin_set)
  u <- mask_overlap_hotspots(m, mask = FALSE)
  expect_equal(SummarizedExperiment::rowData(u)$overlap_bin_set, base)
  expect_false(any(SummarizedExperiment::rowData(u)$overlap_hotspot))
  expect_false(S4Vectors::metadata(u)$overlap_hotspots$masked)
})

test_that("the provenance record and the per-cell ratios follow the mask", {
  sce <- hot_sce(genome = "hg38")
  m <- mask_overlap_hotspots(sce)
  expect_true(S4Vectors::metadata(m)$songbird$mask_hotspots)
  expect_false(S4Vectors::metadata(mask_overlap_hotspots(m, mask = FALSE))$songbird$mask_hotspots)
  # with overlap assays and ratios present, the ratios are recomputed over the new set
  p <- rep(2, 1200)
  s2 <- excess_sce(list(p, p), A = 0.1, g = 0.97, seed = 3)
  SummarizedExperiment::assay(s2, "overlap_E_mask") <- SummarizedExperiment::assay(s2, "overlap_E_panel")
  SummarizedExperiment::rowData(s2)$start <- (rep(1:300, 4) - 1) * 500000 + 1
  SummarizedExperiment::rowData(s2)$end <- rep(1:300, 4) * 500000
  C <- SummarizedExperiment::assay(s2, "overlap_C"); C[1, ] <- C[1, ] * 50; SummarizedExperiment::assay(s2, "overlap_C") <- C
  s2 <- summarise_overlap(s2)
  r0 <- s2$overlap_r_panel
  m2 <- mask_overlap_hotspots(s2, hotspots = data.frame(chr = "1", start = 1, end = 500000))
  expect_true(all(m2$overlap_r_panel < r0))
})

test_that("a masked bin inside a segment takes the segment's call; a one-bin amplicon keeps its own (1.16.0)", {
  # chr1 bins 1-30: true 2 copies, but the segmented depth sits at 2.55 copies (off the lattice), next to a loss;
  # the overlaps fit 2. Bin 15 is masked: it must be called 2 like its segment, not round(2.55) = 3.
  # chr2 bin 100: a one-bin amplicon at 20 copies (depth level of its own): it keeps its depth call.
  p <- rep(2, 1200); p[31:300] <- 1; p[400] <- 20
  sce <- excess_sce(list(p, p, p, p), A = 0.1, g = 0.97, seed = 11)
  S <- SummarizedExperiment::assay(sce, "segmented"); S[1:30, ] <- 1.7 * 2.55; SummarizedExperiment::assay(sce, "segmented") <- S
  SummarizedExperiment::rowData(sce)$start <- (rep(1:300, 4) - 1) * 500000 + 1
  SummarizedExperiment::rowData(sce)$end <- rep(1:300, 4) * 500000
  m <- mask_overlap_hotspots(sce, hotspots = data.frame(chr = "1", start = 14 * 500000 + 1, end = 15 * 500000))
  cp <- SummarizedExperiment::assay(cell_excess_A(m, g = 0.97, min_fragments = 1e4, n_cpu = 1), "copy_A")
  expect_true(all(cp[c(1:14, 16:30), ] == 2))
  expect_true(all(cp[15, ] == 2))
  expect_true(all(abs(cp[400, ] - 20) <= 1))
})

test_that("matching accepts the chr prefix and needs the same bin end", {
  expect_true(SummarizedExperiment::rowData(mask_overlap_hotspots(hot_sce(chr_prefix = "chr")))$overlap_hotspot[1])
  small <- hot_sce(n = 200, bin = 100000)                    # same starts every 5th bin, other ends
  expect_message(m <- mask_overlap_hotspots(small), "no bin")
  expect_false(any(SummarizedExperiment::rowData(m)$overlap_hotspot))
  expect_equal(SummarizedExperiment::rowData(m)$overlap_bin_set, SummarizedExperiment::rowData(small)$overlap_bin_set)
})

test_that("the default list is refused for another genome, a given list is not", {
  expect_error(mask_overlap_hotspots(hot_sce(genome = "hg19")), "hg38")
  own <- data.frame(chr = "18", start = 500001, end = 1000000)
  m <- mask_overlap_hotspots(hot_sce(genome = "hg19"), hotspots = own)
  expect_equal(which(SummarizedExperiment::rowData(m)$overlap_hotspot), 2L)
  expect_error(mask_overlap_hotspots(hot_sce(), mask = NA), "TRUE or FALSE")
  expect_error(mask_overlap_hotspots(hot_sce(), hotspots = data.frame(x = 1)), "chr and start")
})

test_that("a masked hotspot no longer lifts its region, and keeps a depth-only call", {
  # chr1: bins 1-30 at 2 copies next to a loss (31-300 at 1 copy), so 1-30 is its own segment; the other chromosomes at 2.
  p <- rep(2, 1200); p[31:300] <- 1
  sce <- excess_sce(list(p, p, p, p), A = 0.1, g = 0.97, seed = 7)
  SummarizedExperiment::rowData(sce)$start <- (rep(1:300, 4) - 1) * 500000 + 1
  SummarizedExperiment::rowData(sce)$end <- rep(1:300, 4) * 500000
  C <- SummarizedExperiment::assay(sce, "overlap_C"); E <- SummarizedExperiment::assay(sce, "overlap_E_panel")
  C[1, ] <- C[1, ] * 50; E[1, ] <- E[1, ] * 25                # the artefact: 50x overlaps, expectation only 25x
  SummarizedExperiment::assay(sce, "overlap_C") <- C; SummarizedExperiment::assay(sce, "overlap_E_panel") <- E
  hs <- data.frame(chr = "1", start = 1, end = 500000)
  m <- mask_overlap_hotspots(sce, hotspots = hs)
  fit_m <- cell_excess_A(m, g = 0.97, min_fragments = 1e4, n_cpu = 1)
  cp <- SummarizedExperiment::assay(fit_m, "copy_A")
  expect_true(all(cp[2:30, ] == 2))                          # the region keeps its true copy number
  expect_true(all(is.finite(cp[1, ])))                       # the masked bin still has a call, from its depth
  expect_true(all(cp[1, ] == 2))
  fit_u <- cell_excess_A(sce, g = 0.97, min_fragments = 1e4, n_cpu = 1)
  expect_gt(mean(SummarizedExperiment::assay(fit_u, "copy_A")[2:30, ] != 2), 0.5)   # unmasked, the artefact lifts the region
})
