# Synthetic cells for cell_block_model (1.18.0), drawn from the block model. Synthetic data only.
#
# Bins as in excess_sce(): 4 autosomes x 300 bins of 500 kb (+ chrX with 100 bins when x_copy is given).
# One cell with the integer copy profile k (length 1200), the constants A and phi of its dispense block, its hopped
# share h and its depth factor dp:
#   N ~ Poisson(60 k dp);  E = (60 k dp)^2 / 100;  P = mean(k)
#   f = phi * q_avg + P * h / (1 - h) * q_donor            foreign DNA in copies
#   C ~ Poisson(g E [1 - (1 - A) k / (k + f)^2])
#   segmented = 1.7 k dp with 1% jitter per run of constant copy number inside a chromosome
#   reads     = segmented x (1 + 2% noise per bin)
#   crossings: cross_fragments = sum(N); cross_pairs = rho x cross_fragments with rho = A sum(g E) / sum(k N), so
#              that A = k rho N / (g E) of the package gives A back. (A is the same at every depth; rho then
#              follows dp, so the deep cells of a block should share one dp.)
#   adjacency (adj_mu given): overlap_D_bg = 26, overlap_D_sig = adj_mu N (N - 1) / L / k + 3, so that
#              D_sig - 3/26 D_bg = adj_mu N (N - 1) / L / k and the adjacency copies of a segment equal k.
# q = "flat": q_avg = q_donor = 1 in the draw. q = "block": the shapes that the package builds from the assay
# reads (q_avg = average profile of the block's cells with at least `deep` fragments outside S phase, q_donor =
# that of all such cells), so that the cells are drawn from exactly the model that is fitted. q_donor (a vector
# per bin or a matrix bins x cells) replaces the donor shape in both cases.
# block, A, phi: per cell; A and phi can also be vectors named by block. The truth is in metadata(sce)$truth.

# n copy profiles with two or three copy states: 2 copies with a gain to 3 (151 bins) and a loss to 1 (101 bins)
# at random places; every fifth cell has 4 copies with 2 copies in the first 200 bins
block_profiles <- function(n, seed = 1, every_4n = 5L) {
  withr::with_seed(seed, lapply(seq_len(n), function(i) {
    if (every_4n > 0 && i %% every_4n == 0) { k <- rep(4, 1200); k[1:200] <- 2; return(k) }
    k <- rep(2, 1200)
    a <- sample(1:900, 1); k[a:(a + 150)] <- 3
    b <- sample(1:1000, 1); k[b:(b + 100)] <- 1
    k
  }))
}

block_sce <- function(profiles, block = NULL, A = 0.04, phi = 0.1, h = 0.02, g = 0.97, depth = 1, seed = 1,
                      q = c("flat", "block"), q_donor = NULL, deep = 1e5, s_phase = NULL, x_copy = NULL,
                      adj_mu = NULL, ids = NULL) {
  q <- match.arg(q)
  nc <- length(profiles); nb <- 1200L; L <- 500000
  block <- if (is.null(block)) rep("b1", nc) else as.character(block)
  by_block <- function(x) if (!is.null(names(x))) unname(x[block]) else rep_len(x, nc)
  A <- by_block(A); phi <- by_block(phi)
  h <- rep_len(h, nc); g <- rep_len(g, nc); depth <- rep_len(depth, nc)
  sph <- if (is.null(s_phase)) rep(FALSE, nc) else rep_len(s_phase, nc) %in% TRUE
  chr <- rep(as.character(1:4), each = 300)
  K <- vapply(profiles, as.numeric, numeric(nb))
  withr::with_seed(seed, {
    # fragments, expectation and depth of every cell first: the shapes of the foreign DNA come from the depth
    N <- vapply(seq_len(nc), function(j) as.numeric(stats::rpois(nb, 60 * K[, j] * depth[j])), numeric(nb))
    E <- vapply(seq_len(nc), function(j) (60 * K[, j] * depth[j])^2 / 100, numeric(nb))
    S <- vapply(seq_len(nc), function(j) {
      k <- K[, j]
      run <- cumsum(c(TRUE, diff(k) != 0 | chr[-1] != chr[-nb]))
      1.7 * k * depth[j] * (1 + stats::rnorm(max(run), 0, 0.01))[run]
    }, numeric(nb))
    R <- S * (1 + matrix(stats::rnorm(nb * nc, 0, 0.02), nb, nc))
    shape <- function(cells) {
      if (length(cells) < 3) return(rep(1, nb))
      v <- rowMeans(sweep(R[, cells, drop = FALSE], 2, colMeans(R[, cells, drop = FALSE]), "/"))
      v / mean(v)
    }
    base <- which(colSums(N) >= deep & !sph)
    QA <- matrix(1, nb, nc); QD <- matrix(1, nb, nc)
    if (q == "block") {
      for (b in unique(block)) QA[, block == b] <- shape(intersect(which(block == b), base))
      QD[] <- shape(base)
    }
    if (!is.null(q_donor)) QD[] <- if (is.matrix(q_donor)) q_donor[seq_len(nb), ] else q_donor[seq_len(nb)]
    P <- colMeans(K)
    Fa <- sweep(QA, 2, phi, "*"); Fh <- sweep(QD, 2, P * h / (1 - h), "*")
    C <- vapply(seq_len(nc), function(j) {
      k <- K[, j]
      as.numeric(stats::rpois(nb, g[j] * E[, j] * (1 - (1 - A[j]) * k / (k + Fa[, j] + Fh[, j])^2)))
    }, numeric(nb))
    M <- list(overlap_N = N, overlap_C = C, overlap_E_panel = E, segmented = S, reads = R)
    if (!is.null(adj_mu)) {
      M$overlap_D_sig <- adj_mu * N * (N - 1) / L / K + 3
      M$overlap_D_bg <- matrix(26, nb, nc)
    }
    Kall <- K
    if (!is.null(x_copy)) {                                # chrX is drawn after the autosomes: these do not change
      nx <- 100L; kx <- rep(x_copy, nx)
      X <- lapply(seq_len(nc), function(j) {
        n <- as.numeric(stats::rpois(nx, 60 * kx * depth[j])); e <- (60 * kx * depth[j])^2 / 100
        f <- phi[j] + P[j] * h[j] / (1 - h[j])
        s <- rep(1.7 * x_copy * depth[j] * (1 + stats::rnorm(1, 0, 0.01)), nx)
        list(overlap_N = n, overlap_C = as.numeric(stats::rpois(nx, g[j] * e * (1 - (1 - A[j]) * kx / (kx + f)^2))),
             overlap_E_panel = e, segmented = s, reads = s * (1 + stats::rnorm(nx, 0, 0.02)),
             overlap_D_sig = adj_mu * n * (n - 1) / L / kx + 3, overlap_D_bg = rep(26, nx))
      })
      M <- lapply(stats::setNames(names(M), names(M)), function(a) rbind(M[[a]], vapply(X, function(x) x[[a]], numeric(nx))))
      chr <- c(chr, rep("X", nx)); Kall <- rbind(K, matrix(x_copy, nx, nc))
    }
  })
  sce <- SingleCellExperiment::SingleCellExperiment(assays = M)
  start <- unlist(lapply(table(chr)[unique(chr)], function(n) seq(1, by = L, length.out = n)), use.names = FALSE)
  SummarizedExperiment::rowData(sce)$chr <- chr
  SummarizedExperiment::rowData(sce)$start <- start
  SummarizedExperiment::rowData(sce)$end <- start + L - 1
  SummarizedExperiment::rowData(sce)$overlap_bin_set <- TRUE
  colnames(sce) <- if (is.null(ids)) paste0("cell", seq_len(nc)) else ids
  sce$dispense_block <- block
  sce$contam_hop <- h
  sce$s_phase <- sph
  sce$cross_fragments <- colSums(N)
  sce$cross_pairs <- A * colSums(sweep(E, 2, g, "*")) / colSums(K * N) * colSums(N)
  S4Vectors::metadata(sce)$truth <- list(k = Kall, ploidy = P, A = A, phi = phi, h = h, g = g, depth = depth,
                                         block = block, q_avg = QA, q_donor = QD, adj_mu = adj_mu)
  sce
}

# The cells of most tests: 3 dispense blocks of 12 cells with ambient DNA 0, 0.10 and 0.25 copies and A = 0.03,
# 0.04 and 0.06; h between 0.01 and 0.03 per cell. Built once per test run.
block_truth <- list(phi = c(b1 = 0, b2 = 0.10, b3 = 0.25), A = c(b1 = 0.03, b2 = 0.04, b3 = 0.06))
block_cache <- new.env()
block_cells <- function() {
  if (is.null(block_cache$cells)) {
    blk <- rep(names(block_truth$phi), each = 12)
    h <- withr::with_seed(7, stats::runif(36, 0.01, 0.03))
    block_cache$cells <- block_sce(block_profiles(36, seed = 3), block = blk, A = block_truth$A, phi = block_truth$phi,
                                   h = h, seed = 11)
  }
  block_cache$cells
}
# the synthetic cells are small (about 1.5e5 fragments at 2 copies): lower the fragment limits of the package
block_fit <- function(sce, ...) {
  args <- list(...)                                        # NULL arguments (block = NULL, hop = NULL) are kept
  def <- list(g = 0.97, min_fragments = 1e4, deep_fragments = 1e5, n_cpu = 1)
  # the object is passed by name, so that a call that fails does not carry the whole object
  suppressMessages(do.call(cell_block_model, c(list(quote(sce)), args, def[setdiff(names(def), names(args))])))
}
# the cells above with the block constants measured (pass 1 and pass 2), once per test run
block_fitted <- function() {
  if (is.null(block_cache$fitted)) block_cache$fitted <- block_fit(block_cells(), n_boot = 20L)
  block_cache$fitted
}
# the true constants as fixed arguments: pass 1 is skipped (fast)
block_fixed <- function(sce, ...) block_fit(sce, A = block_truth$A, phi_b = block_truth$phi, ...)
