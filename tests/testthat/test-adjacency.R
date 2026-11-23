# Same-molecule neighbours (count_adjacency) and the overlap / adjacency line (adjacency_qc)

adj_frag <- function(start, length, strand, chr = "chr1") {
  f <- data.table::data.table(Chr = chr, Start = as.integer(start), Length = as.integer(length), Strandedness = strand)
  data.table::setorder(f, Chr, Start)
  f
}

test_that("count_adjacency counts opposite-orientation neighbours at 8-10 bp, and background at 15-40 bp", {
  # untrimmed end = Start + Length + 10
  f <- adj_frag(
    start  = c(1000, 1291,   2000, 2291,   3000, 3280,   4000, 4295,   600000, 600291),
    length = c(290,  200,    290,  200,    290,  200,    290,  200,    290,    200),
    strand = c("+/-", "-/+", "+/-", "+/-", "-/+", "+/-", "+/-", "-/+", "-/+", "+/-"))
  # A-B: d = 9, opposite -> signal; C-D: d = 9, same orientation -> not counted;
  # E-F: d = 20, opposite -> background; G-H: d = 5 -> neither; second bin: d = 9, opposite -> signal
  out <- count_adjacency(f, bin_size = 500000, tag = 10L)
  data.table::setorder(out, bin)
  expect_equal(out$bin, c(1L, 2L))
  expect_equal(out$D_sig, c(1L, 1L))
  expect_equal(out$D_bg, c(1L, 0L))
  # no orientation, no counts
  expect_equal(nrow(count_adjacency(f[, .(Chr, Start, Length)], 500000)), 0L)
})

test_that("overlap_fragments keeps the orientation for count_adjacency", {
  bed <- data.table::data.table(Chr = "chr1", Start = c(5000L, 6000L), End = c(5300L, 6200L), Length = c(300L, 200L),
                                Strandedness = c("+/-", "-/+"))
  f <- overlap_fragments(bed, max_length = 1000, nse = 10L)
  expect_true("Strandedness" %in% names(f))
  expect_equal(f$Strandedness, c("+/-", "-/+"))
})

# cells on the line X = g (1 - H), Y = mu * H, built per bin
adj_sce <- function(H, g = 0.97, mu = 200, noise = 0.004, shift = rep(0, length(H)), seed = 1) {
  nb <- 300; n <- length(H)
  L <- 500000; N <- matrix(800, nb, n); E <- matrix(100, nb, n)
  X <- g * (1 - H) + withr::with_seed(seed, stats::rnorm(n, sd = noise)) + shift
  S2 <- nb * 800 * 799 / L
  C <- sweep(E, 2, X, `*`)
  Dbg <- matrix(26, nb, n)                                  # background: 1 per offset per bin
  Dsig <- sweep(matrix(0, nb, n), 2, mu * H * S2 / nb, `+`) + 3
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(overlap_N = N, overlap_C = C, overlap_E_panel = E,
                                                                  overlap_D_sig = Dsig, overlap_D_bg = Dbg))
  SummarizedExperiment::rowData(sce)$chr <- rep(as.character(1:3), each = 100)
  SummarizedExperiment::rowData(sce)$start <- rep(seq(1, by = L, length.out = 100), 3)
  SummarizedExperiment::rowData(sce)$end <- SummarizedExperiment::rowData(sce)$start + L - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  sce$ploidy_source <- "hmm"
  sce
}

test_that("adjacency_qc recovers g and mu' from the line and flags a cell off it", {
  H <- c(rep(1 / 2, 15), rep(1 / 4, 10), rep(1 / 3, 6))
  shift <- c(rep(0, 30), 0.08)                                # the last cell is off the line
  out <- adjacency_qc(adj_sce(H, shift = shift))
  expect_lt(abs(out$adj_g[1] - 0.97), 0.01)
  expect_lt(abs(out$adj_mu[1] - 200) / 200, 0.03)
  expect_gt(out$adj_r2[1], 0.9)
  expect_equal(which(out$qc_adjacency), 31L)
  expect_lt(abs(out$adj_Y[1] - 100), 1)                       # Y = mu * H = 100 for H = 1/2
})

test_that("adjacency_qc fits the line on the cells of the calling estimate (1.15.0)", {
  H <- c(rep(1 / 2, 15), rep(1 / 4, 10), rep(1 / 3, 6))
  shift <- c(rep(0, 30), 0.08)
  ref <- adjacency_qc(adj_sce(H, shift = shift))
  # method "window" (ploidy_source "window"): the same fit as with "hmm"
  w <- adj_sce(H, shift = shift); w$ploidy_source <- "window"
  expect_equal(adjacency_qc(w)$adj_z, ref$adj_z)
  # the default estimate makes the calls and the HMM ran as a second opinion: ploidy_source decides, not hmm_source
  b <- adj_sce(H, shift = shift); b$ploidy_source <- "excess"; b$hmm_source <- "too_shallow"
  expect_equal(adjacency_qc(b)$adj_z, ref$adj_z)
  # cells without a call are left out of the fit, and still get a z
  n <- adj_sce(H, shift = shift); n$ploidy_source <- c(rep("excess", 30), "no_estimate"); n$hmm_source <- "hmm"
  on <- adjacency_qc(n)
  expect_true(is.finite(on$adj_z[31]))
  expect_equal(which(on$qc_adjacency), 31L)
})

test_that("adjacency_qc sets no flags where the line does not hold", {
  H <- withr::with_seed(3, stats::runif(30, 0.25, 0.5))
  sce <- adj_sce(H, noise = 0.2, seed = 4)
  expect_warning(out <- adjacency_qc(sce), "does not hold")
  expect_true(all(is.na(out$qc_adjacency)))
})
