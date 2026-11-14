# Overlap-only HMM: per-bin copy number and per-cell ploidy from the all-pairs overlap counts
# (Phase 2 of the 2026-11 fix plan; port of the 2026-11 review's proposals_lib.R::hmm_overlap).
#
# In a bin with copy number k, the all-pairs overlap count is C_b ~ Poisson(g * (k - 1)/k * E_b), where E_b is
# the expected count without the copy factor (overlapPairs.R) and g a calibration factor (1 = uncalibrated).
# Copy number changes along a chromosome follow a hidden Markov chain over the states (default 1-12, so that
# 8 copies, a dividing tetraploid cell, is not at the edge).

#' hmm_overlap
#'
#' Fits the overlap HMM to one cell. Emission: \code{C_b ~ Poisson(g * max((k - 1)/k, eps) * E_b)} for state k
#' (eps keeps k = 1 from forbidding any overlap). One transition matrix is shared by all chromosomes and fitted by
#' Baum-Welch in scaled form, with a Dirichlet prior centred on \code{p_stay}, so states that are never visited
#' cannot produce NaN transitions. The path is decoded per chromosome with Viterbi.
#'
#' @param C all-pairs overlap counts per bin
#' @param E expected counts per bin without the factor (k - 1)/k; bins with E not finite or <= 0 are skipped
#' @param chr chromosome of each bin (bins must be in genome order)
#' @param states copy-number states
#' @param g calibration factor: the observed overlap rate is \code{g * (k - 1)/k * E}
#' @param p_stay prior probability of staying in the same state from one bin to the next
#' @param eps floor on (k - 1)/k
#' @param max_iter maximum number of Baum-Welch iterations
#' @param prior_strength weight (pseudo-counts per row) of the Dirichlet prior on the transitions
#'
#' @return a list: \code{viterbi} (state per input bin, NA for skipped bins), \code{viterbi_mean} (the ploidy:
#'   mean state over the decoded bins), \code{post_mean} (mean posterior expected state), \code{frac_modal}
#'   (fraction of bins in the most common state), \code{n_bins}, \code{transition} (fitted matrix) and \code{ok}
#'   (bins used)
#' @export
hmm_overlap <- function(C, E, chr, states = 1:12, g = 1, p_stay = 0.999, eps = 0.01, max_iter = 20L,
                        prior_strength = 100){
  n_all <- length(C)
  ok <- is.finite(E) & E > 0 & is.finite(C)
  vit_all <- rep(NA_integer_, n_all)
  K <- length(states)
  if(sum(ok) == 0 || K == 0){
    return(list(viterbi = vit_all, viterbi_mean = NA_real_, post_mean = NA_real_, frac_modal = NA_real_,
                n_bins = 0L, transition = NULL, ok = ok))
  }
  C <- round(C[ok]); E <- E[ok]; chr <- as.character(chr[ok])
  if(K == 1){
    vit_all[ok] <- states
    return(list(viterbi = vit_all, viterbi_mean = states, post_mean = states, frac_modal = 1,
                n_bins = length(C), transition = matrix(1), ok = ok))
  }

  ratio <- g * pmax((states - 1) / states, eps)
  le <- matrix(vapply(seq_len(K), function(k) stats::dpois(C, ratio[k] * E, log = TRUE), numeric(length(C))),
               ncol = K)
  A0 <- matrix((1 - p_stay) / (K - 1), K, K)
  diag(A0) <- p_stay
  prior <- A0 * prior_strength
  A <- A0
  chr_idx <- split(seq_along(C), factor(chr, levels = unique(chr)))
  em <- exp(le - apply(le, 1, max))
  post <- matrix(NA_real_, length(C), K)

  # Baum-Welch with scaled forward-backward
  for(it in 0:max_iter){
    Anum <- matrix(0, K, K)
    for(idx in chr_idx){
      n <- length(idx)
      e <- em[idx, , drop = FALSE]
      al <- matrix(0, n, K)
      sc <- numeric(n)
      a <- e[1, ] / K
      sc[1] <- sum(a)
      al[1, ] <- a / sc[1]
      if(n > 1) for(t in 2:n){
        a <- as.vector(al[t - 1, ] %*% A) * e[t, ]
        sc[t] <- sum(a)
        al[t, ] <- a / sc[t]
      }
      be <- matrix(1, n, K)
      if(n > 1) for(t in (n - 1):1){
        be[t, ] <- as.vector(A %*% (e[t + 1, ] * be[t + 1, ])) / sc[t + 1]
      }
      gam <- al * be
      post[idx, ] <- gam / rowSums(gam)
      if(n > 1) for(t in 1:(n - 1)){
        Anum <- Anum + outer(al[t, ], e[t + 1, ] * be[t + 1, ]) * A / sc[t + 1]
      }
    }
    if(it == max_iter) break
    A_new <- (Anum + prior) / rowSums(Anum + prior)
    done <- max(abs(A_new - A)) < 1e-6
    A <- A_new
    if(done) break
  }

  # Viterbi per chromosome
  lA <- log(A)
  vit <- integer(length(C))
  for(idx in chr_idx){
    n <- length(idx)
    d <- log(1 / K) + le[idx[1], ]
    psi <- matrix(0L, n, K)
    if(n > 1) for(t in 2:n){
      M <- d + lA                                  # M[j, k] = d[j] + log A[j, k]
      best <- max.col(t(M), ties.method = 'first')
      d <- M[cbind(best, seq_len(K))] + le[idx[t], ]
      psi[t, ] <- best
    }
    p <- integer(n)
    p[n] <- which.max(d)
    if(n > 1) for(t in (n - 1):1) p[t] <- psi[t + 1, p[t + 1]]
    vit[idx] <- states[p]
  }
  vit_all[ok] <- vit
  list(viterbi = vit_all, viterbi_mean = mean(vit), post_mean = mean(post %*% states),
       frac_modal = max(tabulate(match(vit, states), K)) / length(vit), n_bins = length(C),
       transition = A, ok = ok)
}

# bins x cells logical: bins with at least min_bin_fraction x the cell's median fragments per bin (bins with > 0)
bin_mask <- function(N, min_bin_fraction){
  med <- apply(N, 2, function(n) stats::median(n[is.finite(n) & n > 0]))
  m <- is.finite(N) & sweep(N, 2, min_bin_fraction * med, '>=')
  m[is.na(m)] <- FALSE
  m
}

#' overlap_hmm
#'
#' Runs \code{hmm_overlap} on every cell of a songbird object made by \code{process.batch(overlap = TRUE)},
#' using the autosomal bins of \code{overlap_bin_set}. The cell's ploidy source is chosen by its number of
#' fragments in those bins:
#' \itemize{
#'   \item at least \code{min_fragments}: the HMM (\code{ploidy_source = "hmm"});
#'   \item at least \code{min_fragments_pooled}: the pooled ratio 1/(1 - r/g) (\code{"pooled_ratio"}). Below about
#'     2-5 x 10^5 fragments the HMM's mean state is biased upwards, while the pooled ratio is not;
#'   \item fewer: no overlap-based ploidy (\code{"too_shallow"}). On thinned real cells the pooled ratio was off by
#'     up to 6 copies at 5 x 10^4 fragments.
#' }
#'
#' @param sbird_sce songbird object with the assays overlap_N, overlap_C and overlap_E_panel / overlap_E_mask
#' @param expectation 'panel' or 'mask': which expected counts to use
#' @param g calibration factor (1 = uncalibrated)
#' @param states copy-number states
#' @param min_fragments minimum number of fragments in the HMM bins for the HMM ploidy to be used
#' @param min_fragments_pooled minimum number of fragments in the HMM bins for the pooled ratio to be used
#' @param eps emission floor of the 1-copy state (fraction of E), see \code{hmm_overlap}
#' @param min_bin_fraction bins with fewer fragments than this fraction of the cell's median per bin are left
#'   out of the HMM (e.g. chromosomes the cell has lost: there is no 0-copy state, and with E near 0 every state
#'   fits equally). Their \code{hmm_cn} is NA.
#' @param n_cpu number of cores; NULL uses all but one
#'
#' Cells with r/g >= 1 (more DNA than about 8-10 copies, e.g. multi-cell or flooded wells) have no finite
#' overlap ploidy: \code{pooled_ploidy} is Inf and \code{ploidy_source} is "above_range", whatever their depth
#' (before 1.8.0 both were NA, or "hmm" with an HMM pinned at its top state).
#'
#' @return the songbird object with assay \code{hmm_cn} (Viterbi copy number per bin, NA outside the HMM bins)
#'   and colData \code{hmm_ploidy} (mean Viterbi copy number), \code{hmm_frac_modal}, \code{hmm_bins},
#'   \code{overlap_fragments} (fragments in the HMM bins), \code{pooled_ploidy} (1/(1 - r/g) over the HMM's bins,
#'   near-empty bins left out; Inf when r/g >= 1), \code{ploidy_source} ("hmm", "pooled_ratio", "too_shallow",
#'   "above_range", or NA when no bin has a finite expectation) and \code{overlap_g} (the g used)
#' @export
overlap_hmm <- function(sbird_sce, expectation = c('panel', 'mask'), g = 1, states = 1:12, min_fragments = 3e5,
                        min_fragments_pooled = 1e5, eps = 0.01, min_bin_fraction = 0.1, n_cpu = NULL){
  expectation <- match.arg(expectation)
  if(is.null(n_cpu)){
    n_cpu <- max(1, parallel::detectCores() - 1)
  }
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation))
  if(!all(needed %in% SummarizedExperiment::assayNames(sbird_sce))){
    stop('overlap_hmm needs the assays ', paste(needed, collapse = ', '), ' (process.batch with overlap = TRUE)')
  }
  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- as.character(rd$chr)
  idx <- which(rd$overlap_bin_set %in% TRUE & !(chr %in% c('X', 'Y', 'MT', 'chrX', 'chrY', 'chrM')))
  C <- SummarizedExperiment::assay(sbird_sce, 'overlap_C')[idx, , drop = FALSE]
  E <- SummarizedExperiment::assay(sbird_sce, paste0('overlap_E_', expectation))[idx, , drop = FALSE]
  N <- SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE]

  keep_bins <- bin_mask(N, min_bin_fraction)
  fits <- parallel::mclapply(seq_len(ncol(sbird_sce)), function(i){
    e <- E[, i]
    e[!keep_bins[, i]] <- NA_real_                                    # near-empty bins: left to read depth
    hmm_overlap(C[, i], e, chr[idx], states = states, g = g, eps = eps)
  }, mc.cores = n_cpu)
  failed <- vapply(fits, function(f) !is.list(f), logical(1))
  if(any(failed)){
    warning(sum(failed), ' cell(s) failed in hmm_overlap; their HMM results are NA')
  }
  pick <- function(name) vapply(seq_along(fits), function(i) if(failed[i]) NA_real_ else as.numeric(fits[[i]][[name]]), numeric(1))

  hmm_cn <- matrix(NA_real_, nrow(sbird_sce), ncol(sbird_sce))
  for(i in which(!failed)){
    hmm_cn[idx, i] <- fits[[i]]$viterbi
  }
  SummarizedExperiment::assay(sbird_sce, 'hmm_cn', withDimnames = FALSE) <- hmm_cn

  # pooled ratio over the same bins as the HMM (near-empty bins left out, 1.8.0)
  ok <- is.finite(E) & E > 0 & is.finite(C) & bin_mask(N, min_bin_fraction)
  r <- colSums(ifelse(ok, C, 0)) / colSums(ifelse(ok, E, 0)) / g
  # r/g >= 1: more DNA than the overlap model can read (about 8-10 copies and more); Inf, not NA (1.8.0)
  above <- is.finite(r) & r >= 1
  pooled <- ifelse(is.finite(r) & r < 1, 1 / (1 - r), ifelse(above, Inf, NA_real_))
  frags <- colSums(N, na.rm = TRUE)
  hmm_ploidy <- pick('viterbi_mean')

  sbird_sce$hmm_ploidy <- hmm_ploidy
  sbird_sce$hmm_frac_modal <- pick('frac_modal')
  sbird_sce$hmm_bins <- pick('n_bins')
  sbird_sce$overlap_fragments <- frags
  sbird_sce$pooled_ploidy <- pooled
  sbird_sce$ploidy_source <- ifelse(frags < min_fragments_pooled, 'too_shallow',
                             ifelse(above, 'above_range',
                             ifelse(frags >= min_fragments & is.finite(hmm_ploidy), 'hmm',
                             ifelse(is.finite(pooled), 'pooled_ratio', NA_character_))))
  sbird_sce$overlap_g <- g
  sbird_sce
}
