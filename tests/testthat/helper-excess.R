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

# An object of the default pipeline of 1.15.0, before or after the calls (synthetic). Five cells: cell1 2 copies
# with a gain to 3 and a loss to 1; cell2 4 copies with a region at 2; cell3 as cell1; cell4 3 copies with a
# region at 2; cell5 as cell1 with 5% of the fragments (below the limit: "too_shallow", no call). An assay
# 'reads' is added without random numbers (copyCall needs it for bin_noise). run = FALSE returns the object
# before ploidy_correction. From 1.18.0 the default method of ploidy_correction is the block model, so the
# estimator of 1.15.0 to 1.17.0 (cell_excess_A) is asked for by name: method = "excess".
default_profiles <- function() {
  p1 <- rep(2, 1200); p1[301:450] <- 3; p1[901:1000] <- 1
  p2 <- rep(4, 1200); p2[1:200] <- 2
  p4 <- rep(3, 1200); p4[601:800] <- 2
  list(p1, p2, p1, p4, p1)
}
default_sce <- function(run = TRUE, seed = 1, x_copy = NULL) {
  sce <- excess_sce(default_profiles(), A = 0.1, g = 0.97, seed = seed, x_copy = x_copy)
  N <- SummarizedExperiment::assay(sce, "overlap_N"); N[, 5] <- round(N[, 5] * 0.05)
  SummarizedExperiment::assay(sce, "overlap_N") <- N
  seg <- SummarizedExperiment::assay(sce, "segmented")
  SummarizedExperiment::assay(sce, "reads") <- seg * (1 + 0.03 * cos(seq_len(nrow(seg))))
  if (!run) return(sce)
  sce <- ploidy_correction(sce, method = "excess", g = 0.97, min_fragments = 1e4, n_cpu = 1)
  copyCall(sce, n_cpu = 1)
}
