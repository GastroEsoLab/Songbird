# Songbird-like objects with Poisson overlap counts for synthetic cells (moved from test-overlap-qc.R in 1.8.0
# so that several test files can use them). No real data.

# songbird-like object with overlap assays for synthetic cells: 4 chromosomes x 150 bins
qc_sce <- function(cells, g_true = 1) {
  nb <- 600
  chr <- rep(as.character(1:4), each = 150)
  mk <- function(f) do.call(cbind, lapply(cells, f))
  E <- mk(function(x) x$e_per_copy2 * x$cn^2)
  C <- mk(function(x) withr::with_seed(x$seed, stats::rpois(nb, g_true * (x$cn - 1) / x$cn * x$e_per_copy2 * x$cn^2)))
  N <- mk(function(x) x$n_per_copy * x$cn)
  reads <- mk(function(x) x$cn * withr::with_seed(x$seed + 1, exp(stats::rnorm(nb, sd = 0.05))))
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(
    overlap_N = N, overlap_C = C, overlap_E_panel = E, overlap_E_mask = E, reads = reads, segmented = mk(function(x) x$cn)))
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  SummarizedExperiment::rowData(sce)$overlap_use <- TRUE
  sce
}
flat <- function(k, seed, n_per_copy = 300, e_per_copy2 = 40) list(cn = rep(k, 600), seed = seed, n_per_copy = n_per_copy, e_per_copy2 = e_per_copy2)
