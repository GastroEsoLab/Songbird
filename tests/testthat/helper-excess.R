# Synthetic cells for cell_excess_A and split_half (moved here from test-excess-A.R in 1.14.0). Synthetic data only.
#
# cells x bins: 4 autosomes x 300 bins (+ chrX with 100 bins when x_copy is given). profiles: one integer copy
# vector (length 1200) per cell. N ~ Poisson(60 k); E = (60 k)^2 / 100; C ~ Poisson(g E (k - 1 + A) / k);
# segmented = 1.7 k with 1% jitter per run of constant copy number inside a chromosome.
excess_sce <- function(profiles, A = 0.1, g = 0.97, seed = 1, x_copy = NULL, index = NULL) {
  set.seed(seed)
  nc <- length(profiles); A <- rep_len(A, nc); chr <- rep(as.character(1:4), each = 300)
  one <- function(k, a, chr_k) {
    N <- stats::rpois(length(k), 60 * k); E <- (60 * k)^2 / 100
    C <- stats::rpois(length(k), g * E * (k - 1 + a) / k)
    run <- cumsum(c(TRUE, diff(k) != 0 | chr_k[-1] != chr_k[-length(k)]))
    seg <- 1.7 * k * (1 + stats::rnorm(max(run), 0, 0.01))[run]
    if (!is.null(index)) E <- E * (1 + (index - 1) / pmax(N, 1))   # an expectation that is too high, as with clustered counts
    list(N = N, C = C, E = E, seg = seg)
  }
  cells <- lapply(seq_len(nc), function(j) one(profiles[[j]], A[j], chr))
  mk <- function(what) vapply(cells, function(x) as.numeric(x[[what]]), numeric(1200))
  M <- list(overlap_N = mk("N"), overlap_C = mk("C"), overlap_E_panel = mk("E"), segmented = mk("seg"))
  if (!is.null(x_copy)) {                                # chrX is drawn after the autosomes: these do not change
    xc <- lapply(seq_len(nc), function(j) one(rep(x_copy, 100), A[j], rep("X", 100)))
    mx <- function(what) vapply(xc, function(x) as.numeric(x[[what]]), numeric(100))
    M <- Map(rbind, M, list(mx("N"), mx("C"), mx("E"), mx("seg"))); chr <- c(chr, rep("X", 100))
  }
  sce <- SingleCellExperiment::SingleCellExperiment(assays = M)
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- paste0("cell", seq_len(nc))
  if (!is.null(index)) sce$depth_index <- index
  sce
}
