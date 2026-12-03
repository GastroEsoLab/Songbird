# Overlap-only HMM: per-bin copy number and per-cell ploidy from the all-pairs overlap counts (from 1.5.0; the
# estimate of ploidy_correction(method = "overlap"), not the default since 1.15.0).
#
# In a bin with copy number k, the all-pairs overlap count is C_b ~ Poisson(g * (k - 1)/k * E_b), where E_b is
# the expected count without the copy factor (overlapPairs.R) and g a calibration factor (1 = uncalibrated).
# Copy number changes along a chromosome follow a hidden Markov chain over the states (default 1-12, so that
# 8 copies, a dividing tetraploid cell, is not at the edge).
# 1.9.0: a well offset F in copies (foreign DNA, index hopping) enters the emission as (k + F - 1)/(k + F), and
# overlap_hmm treats states above max_identified_state (default 9) as not identified by the overlaps ("cap-9").

#' hmm_overlap
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Fits the overlap HMM to one cell; \code{overlap_hmm} runs it on every cell of an object. This belongs to the
#' older overlap HMM estimate (\code{ploidy_correction(method = "overlap")}), not to the default block model.
#' Emission: \code{C_b ~ Poisson(g * max((k + F - 1)/(k + F), eps) * E_b)} for
#' state k, where F is the well's offset in copies (0 = none, the emission of Songbird 1.8.0 and earlier) and eps
#' keeps k = 1 from forbidding any overlap. The states stay the well's own copies: a bin of k own copies in a well
#' carrying F foreign copies reads like k + F copies. One transition matrix is shared by all chromosomes and fitted
#' by Baum-Welch in scaled form, with a Dirichlet prior centred on \code{p_stay}, so states that are never visited
#' cannot produce NaN transitions. The path is decoded per chromosome with Viterbi.
#'
#' @param C all-pairs overlap counts per bin
#' @param E expected counts per bin without the factor (k - 1)/k; bins with E not finite or <= 0 are skipped
#' @param chr chromosome of each bin (bins must be in genome order)
#' @param states copy-number states (default 1-12)
#' @param g calibration factor, one finite number > 0 (default 1, uncalibrated): the observed overlap rate is
#'   \code{g * (k + F - 1)/(k + F) * E}
#' @param F the well's offset in copies: one finite number, with \code{min(states) + F > 0}. For a well of N cells
#'   with a per-cell offset F_cell this is N * F_cell. 0 (the default) gives the 1.8.0 emission exactly. F is the
#'   sixth argument (after g, since 1.9.0): a positional call written for 1.8.0 that passed p_stay sixth now sets
#'   F. Name \code{p_stay}, \code{eps}, \code{max_iter} and \code{prior_strength}.
#' @param p_stay prior probability of staying in the same state from one bin to the next (default 0.999)
#' @param eps floor on (k + F - 1)/(k + F) (default 0.01)
#' @param max_iter maximum number of Baum-Welch iterations (default 20)
#' @param prior_strength weight (pseudo-counts per row) of the Dirichlet prior on the transitions (default 100)
#'
#' @return a list: \code{viterbi} (state per input bin, NA for skipped bins), \code{viterbi_mean} (mean state
#'   over the decoded bins; \code{overlap_hmm} stores it as \code{hmm_ploidy_raw}), \code{post_mean} (mean
#'   posterior expected state), \code{frac_modal} (fraction of bins in the most common state), \code{n_bins},
#'   \code{transition} (fitted matrix) and \code{ok} (bins used)
#' @export
hmm_overlap <- function(C, E, chr, states = 1:12, g = 1, F = 0, p_stay = 0.999, eps = 0.01, max_iter = 20L,
                        prior_strength = 100){
  songbird_deprecated('hmm_overlap', 'ploidy_correction() (default method "block")')
  .hmm_overlap(C = C, E = E, chr = chr, states = states, g = g, F = F, p_stay = p_stay, eps = eps,
               max_iter = max_iter, prior_strength = prior_strength)
}

# Internal copy of hmm_overlap() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.hmm_overlap <- function(C, E, chr, states = 1:12, g = 1, F = 0, p_stay = 0.999, eps = 0.01, max_iter = 20L,
                         prior_strength = 100){
  if(!is.numeric(g) || length(g) != 1 || !is.finite(g) || g <= 0){
    stop('hmm_overlap: g must be one finite number > 0')
  }
  if(!is.numeric(F) || length(F) != 1 || !is.finite(F)){
    stop('hmm_overlap: F must be one finite number (the well offset in copies)')
  }
  if(length(states) && min(states) + F <= 0){
    stop('hmm_overlap: min(states) + F must be > 0')
  }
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

  # F = 0: (states + 0 - 1)/(states + 0) is exactly (states - 1)/states, the 1.8.0 emission
  ratio <- g * pmax((states + F - 1) / (states + F), eps)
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

# Per-cell copy number of the HMM bins under the ceiling ("cap-9", 1.9.0).
# h: Viterbi states of one cell over the HMM rows (NA outside the HMM bins); s: segmented read depth over the same
# rows, or NULL when the assay is missing. Identified bins (state <= max_identified_state) keep their state; an
# unidentified bin takes round(s / rpcn), NA where s <= 1e-3. rpcn = median(s / h) over identified bins with
# s > 1e-3 (at least min_rpcn_bins of them, as fitMeans needs for its anchor; NA otherwise). Without s, the ploidy
# is the mean state over the identified bins only.
# Returns c(ploidy, rpcn, unidentified_frac, identified_bins); ploidy and unidentified_frac are NA without HMM bins.
identified_ploidy <- function(h, s, max_identified_state, min_rpcn_bins = 10L){
  hb <- is.finite(h)
  out <- c(ploidy = NA_real_, rpcn = NA_real_, unidentified_frac = NA_real_, identified_bins = 0)
  if(!any(hb)) return(out)
  ident <- hb & h <= max_identified_state
  unid <- hb & !ident
  out[['unidentified_frac']] <- sum(unid) / sum(hb)
  out[['identified_bins']] <- sum(ident)
  if(is.null(s)){
    if(any(ident)) out[['ploidy']] <- mean(h[ident])
    return(out)
  }
  a <- ident & h >= 1 & is.finite(s) & s > 1e-3
  if(sum(a) >= min_rpcn_bins) out[['rpcn']] <- stats::median(s[a] / h[a])
  cn <- h
  if(any(unid)){
    pos <- is.finite(s[unid]) & s[unid] > 1e-3
    cn[unid] <- if(is.finite(out[['rpcn']])) ifelse(pos, round(s[unid] / out[['rpcn']]), NA_real_) else NA_real_
  }
  v <- cn[hb]
  if(any(!is.na(v))) out[['ploidy']] <- mean(v, na.rm = TRUE)
  out
}

# the message of a failed hmm_overlap call: a caught condition, or the try-error of a core that died
hmm_fail_message <- function(f){
  if(inherits(f, 'condition')) return(conditionMessage(f))
  cond <- attr(f, 'condition')
  if(inherits(cond, 'condition')) return(conditionMessage(cond))
  trimws(paste(as.character(f), collapse = ' '))
}

# up to n cell IDs for a message, with the number left out
few_ids <- function(ids, n = 10){
  ids <- as.character(ids)
  out <- paste(ids[seq_len(min(n, length(ids)))], collapse = ', ')
  if(length(ids) > n) out <- paste0(out, sprintf(', ... (%d more)', length(ids) - n))
  out
}

#' overlap_hmm
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Runs \code{hmm_overlap} on every cell of a songbird object made by \code{process.batch(overlap = TRUE)},
#' using the autosomal bins of \code{overlap_bin_set}, and sets each cell's overlap-based ploidy. This is the
#' older estimate of \code{ploidy_correction(method = "overlap")} (the default of 1.5.0 to 1.14.0). The default
#' estimate since 1.18.0 is the block model (\code{cell_block_model}); run on such an object, this function is a
#' second opinion (see \code{hmm_source} below).
#'
#' \strong{Ploidy source.} The cell's ploidy source is set in this order (fragments counted in those bins, r the
#' pooled overlap ratio sum C / sum E over them):
#' \itemize{
#'   \item fewer than \code{min_fragments_pooled}: no overlap-based ploidy (\code{"too_shallow"}). On thinned real
#'     cells the pooled ratio was off by up to 6 copies at 5 x 10^4 fragments;
#'   \item r/g >= 1 (more DNA than about 8-10 copies, e.g. multi-cell or flooded wells): \code{"above_range"},
#'     whatever the depth, with \code{pooled_ploidy} Inf (1.8.0; before, both were NA, or "hmm" with an HMM
#'     pinned at its top state);
#'   \item at least \code{min_fragments}: the HMM (\code{"hmm"}), or \code{"above_range"} when less than
#'     \code{min_identified_share} of its HMM bins are identified (see below);
#'   \item at least \code{min_fragments_pooled}: the pooled ratio (\code{"pooled_ratio"}), or \code{"above_range"}
#'     when its DNA content K - N F exceeds \code{max_identified_state}. Below about 2-5 x 10^5 fragments the HMM's
#'     mean state is biased upwards, while the pooled ratio is not.
#' }
#' Cells that are \code{"above_range"} get no ploidy and no copy calls downstream (\code{ploidy_correction},
#' \code{copyCall}).
#'
#' \strong{HMM ceiling (1.9.0, "cap-9").} The HMM keeps its states (default 1-12, so that 8 copies is not at the
#' edge), but the overlaps cannot tell the upper states apart: the overlap rate (k - 1)/k changes by about 1\% from
#' 9 to 10 copies, and a 1-2\% error in g moves a call by about one copy. Bins called above
#' \code{max_identified_state} are therefore \emph{unidentified}; the others are \emph{identified}. The cell's
#' ploidy is anchored on the identified bins:
#' \itemize{
#'   \item reads per copy, \code{hmm_rpcn}, is the median of \code{segmented / hmm_cn} over identified bins with
#'     \code{segmented} > 1e-3 (NA with fewer than 10 such bins);
#'   \item \code{hmm_ploidy} is the mean over the HMM bins of a per-bin copy number: the HMM state for an
#'     identified bin, \code{round(segmented / hmm_rpcn)} for an unidentified bin (left out of the mean where
#'     \code{segmented} <= 1e-3 or \code{hmm_rpcn} is NA). Without unidentified bins this is the mean Viterbi
#'     state, as in 1.8.0, which is kept as \code{hmm_ploidy_raw};
#'   \item without the assay \code{segmented}, \code{hmm_ploidy} is the mean state over the identified bins only
#'     (with a message);
#'   \item so is the \code{hmm_ploidy} of a cell that has unidentified bins but no usable segmented depth
#'     (\code{hmm_rpcn} NA: its segmented values are NA or <= 1e-3, or it has fewer than 10 usable identified
#'     bins). That value is biased low; a message names such cells (except "above_range" ones, which get no
#'     ploidy).
#' }
#' The assay \code{hmm_cn} keeps the raw Viterbi states (unidentified bins included); \code{copyCall} masks the
#' unidentified bins out of its anchor.
#'
#' \strong{Read depth with a well offset.} \code{hmm_rpcn} assumes that read depth is proportional to the
#' well's own copies. With a well offset F != 0 the foreign DNA also adds read depth (delta between about N F / 2
#' and N F copies, depending on how diffuse it is). \code{hmm_rpcn} is then inflated by (k_m + delta)/k_m, with k_m
#' the modal state, and copy numbers taken from depth are pulled toward the modal state: the unidentified bins in
#' \code{hmm_ploidy}, and every bin in \code{copyCall(anchor = "hmm")}. In a diploid with delta = 0.45, 5 copies
#' read as 4 and 10-12 copies about one copy low. The cap-9 accuracy (within 0.05 copies for a diploid with 15\%
#' of its bins at 10-12) was verified at F = 0.
#'
#' \strong{Well offset F.} A well of N cells (\code{cells_per_well}) that carries F foreign copies per cell
#' (contamination, index hopping) reads like k + N F copies. The HMM of that cell uses the emission
#' \code{(k + N F - 1)/(k + N F)} (\code{hmm_overlap(F = N F)}), so its states stay the well's own copies, and
#' \code{pooled_ploidy} is the DNA content K - N F, with K = 1/(1 - r/g). With F = 0 (the default) both equal
#' 1.8.0. \code{F = "cell"} estimates F per cell from the HMM's modal state (\code{cell_offset_F}): a first pass at
#' F = 0, then passes at the well offset N F_cell (0 where F_cell is NA; unreliable cells keep their estimate and
#' are only flagged), repeated per cell while its modal bins change or F_cell moves by more than 0.01, up to
#' \code{F_passes} HMM passes in all. A cell whose next offset equals that of its last pass (e.g. no estimate after
#' the pass at F = 0) stops, since the pass would repeat. \code{F_cell} and the other \code{cell_offset_F} columns
#' are those of the final \code{hmm_cn}, and \code{pooled_ploidy} is K - N F_cell. \code{F_converged} is TRUE for a
#' cell whose passes stopped by that rule (or whose next offset would repeat its last one) and FALSE for a cell
#' that ran out of \code{F_passes}; FALSE cells are named in a message. This needs a calibrated g (the cross-cell
#' g of \code{fit_overlap_g_pairs}); with g = 1 a warning is given.
#'
#' \strong{Limits of F = "cell"} (1.9.0):
#' \itemize{
#'   \item \emph{Pass 1 at F = 0.} A k-copy bin reads like k + F, and the Poisson boundary between the states k and
#'     k + 1 lies near k + k/(2k + 1): 2.40 at k = 2 and 3.43 at k = 3. With F >= about 0.4, pass 1 therefore pools
#'     bins of adjacent copy numbers (with F = 0.45 a bin of 2 copies reads like 2.45 and one of 3 like 3.45).
#'     Cells with bins at adjacent copy numbers can then need more than the default 3 passes (\code{F_converged}
#'     FALSE; their \code{F_cell}, \code{hmm_cn}, \code{hmm_ploidy}, \code{corr.ploidy} and \code{pooled_ploidy}
#'     may be biased), or can settle on a wrong F with status "ok". In cells with one copy number in all bins, pass
#'     1 only splits bins of the same copy number between two states; their final F_cell is right, but they too
#'     can end with \code{F_converged} FALSE after 3 passes (seen at F of about 0.25-0.45 in synthetic cells), since
#'     the rule needs the modal bins unchanged.
#'   \item \emph{Downward wrap.} A modal offset below \code{F_window[1]} (a true F below -0.1, or g too high by
#'     about 1\% at 4 copies: K moves by K (K - 1) e for a relative error e of g) wraps to k* - 1 with an offset
#'     near \code{F_window[2]}. The next pass then labels the whole cell one copy lower, so \code{hmm_cn},
#'     \code{hmm_ploidy}, \code{corr.ploidy}, \code{pooled_ploidy}, the \code{copy} of \code{copyCall} and the
#'     \code{dna_content} of \code{ploidy_call} are one copy low. With an offset above \code{F_max} the cell is
#'     "unreliable" (\code{qc_overall} fail, \code{ploidy_call} gate "F_unreliable"), but its copy assay is still
#'     written. With an offset in [F_window[2] - 0.5, F_max] (an F-equivalent of about -0.5 to -0.3 copies) it is
#'     "ok", and the overlaps cannot detect it.
#'   \item \emph{Wells of N >= 2 cells.} F_cell = o / N stays below F_window[2] / N <= 0.45, so \code{F_max} never
#'     fires: a per-cell F at or above F_window[2] / N is reported as a smaller F at one copy more
#'     (\code{F_modal_state} too high), with status "ok".
#'   \item \emph{Shallow cells.} Below about 2 x 10^5 fragments in the HMM bins (pooled-ratio cells), noisy HMM
#'     labels bias \code{F_cell} and spread it beyond \code{F_cell_se}; cells are then flagged unreliable from
#'     noise, and \code{pooled_ploidy} = K - N F_cell is noisier than K.
#' }
#'
#' @param sbird_sce songbird object with the assays overlap_N, overlap_C and overlap_E_panel / overlap_E_mask,
#'   and (for the ceiling) segmented
#' @param expectation 'panel' (default) or 'mask': which expected counts to use
#' @param g calibration factor (default 1 = uncalibrated): one finite number > 0, or one value per cell
#' @param states copy-number states (default 1-12)
#' @param min_fragments minimum number of fragments in the HMM bins for the HMM ploidy to be used (default 3e5)
#' @param min_fragments_pooled minimum number of fragments in the HMM bins for the pooled ratio to be used
#'   (default 1e5)
#' @param eps emission floor of the 1-copy state (fraction of E), see \code{hmm_overlap}
#' @param min_bin_fraction bins with fewer fragments than this fraction (default 0.1) of the cell's median per bin
#'   are left out of the HMM (e.g. chromosomes the cell has lost: there is no 0-copy state, and with E near 0
#'   every state fits equally). Their \code{hmm_cn} is NA.
#' @param n_cpu number of cores; NULL uses all but one
#' @param max_identified_state highest HMM state the overlaps identify (default 9, so that 8 copies, a dividing
#'   tetraploid cell, fits); bins called above it are unidentified. Stored per cell as
#'   \code{hmm_max_identified_state} for \code{copyCall}.
#' @param min_identified_share HMM cells with a smaller share of identified bins are \code{"above_range"}
#'   (default 0.5). For a uniform genome the share acts as a cutoff on its copies near the ceiling (in tests at
#'   a ceiling of 8: about 8.5 copies at 0.5 and 8.0 at 0.8).
#' @param F per-cell offset in copies (default 0): a number, one value per cell, a colData column name, or "cell"
#'   (estimated per cell, see above). The HMM uses the well offset \code{cells_per_well * F}. Non-finite values
#'   are replaced by 0 with a warning.
#' @param cells_per_well cells per well N: a number, one value per cell, or a colData column name. Only used where
#'   F is not 0.
#' @param F_window,F_max,F_passes,min_modal_bins used only with \code{F = "cell"}: the window of the well offset
#'   in one copy (default [-0.1, 0.9)), the per-cell F above which a cell is unreliable (default 0.6), the
#'   maximum number of HMM passes in all (default 3), and the minimum number of modal-state bins (default 50; see
#'   \code{cell_offset_F})
#'
#' @return the songbird object with assay \code{hmm_cn} (Viterbi copy number per bin, NA outside the HMM bins) and
#'   colData:
#'   \itemize{
#'     \item \code{hmm_ploidy} (the ploidy anchored on the identified bins, see above) and \code{hmm_ploidy_raw}
#'       (mean Viterbi state, the \code{hmm_ploidy} of 1.8.0);
#'     \item \code{hmm_rpcn} (reads per copy of the identified bins), \code{hmm_unidentified_frac} (share of HMM
#'       bins above \code{max_identified_state}), \code{hmm_identified_bins} and \code{hmm_max_identified_state}
#'       (the setting);
#'     \item \code{hmm_source} (1.15.0): the source of this run per cell, the same values as
#'       \code{ploidy_source}. \code{ploidy_source} itself is written only when the overlap HMM is the estimate
#'       that makes the copy calls; after \code{ploidy_correction} with the default method \code{"block"}, or
#'       with \code{"excess"} or \code{"window"} (\code{metadata()$ploidy_method} "excess" or "window"), it and
#'       \code{corr.ploidy} are left as they are (a message says so), and this run is a second opinion;
#'     \item \code{hmm_frac_modal}, \code{hmm_bins}, \code{overlap_fragments} (fragments in the HMM bins);
#'     \item \code{pooled_ploidy}: K - N F with K = 1/(1 - r/g) over the HMM's bins, near-empty bins left out (K with
#'       F = 0); Inf when r/g >= 1;
#'     \item \code{ploidy_source}: "hmm", "pooled_ratio", "too_shallow", "above_range", or NA when no bin has a
#'       finite expectation;
#'     \item \code{overlap_g} (the g used, per cell);
#'     \item with \code{F = "cell"} only: the columns of \code{cell_offset_F} (\code{F_cell}, \code{F_cell_se},
#'       \code{F_status}, \code{F_reliable}, \code{F_modal_state}, \code{F_modal_hmm_state}, \code{F_modal_bins},
#'       \code{F_modal_share}, \code{F_modal_K}, \code{F_modal_C}, \code{F_cells_per_well}) for the final pass,
#'       \code{F_passes_used} (HMM passes run for the cell), \code{F_converged} (TRUE when the passes stopped by
#'       the rule above before \code{F_passes} ran out) and \code{S4Vectors::metadata(sbird_sce)$cell_offset_F}
#'       (the settings, with \code{run_by = 'overlap_hmm(F = "cell")'} and \code{n_not_converged}).
#'   }
#'   Without \code{F = "cell"}, the per-cell F columns of an earlier run (those above, \code{F_passes_used} and
#'   \code{F_converged}) and \code{metadata()$cell_offset_F} are removed, with a message: they described an
#'   earlier \code{hmm_cn}. A colData column given as \code{F} or \code{cells_per_well} is kept (with
#'   \code{F = "F_cell"}, so is \code{F_cells_per_well}, the N of F_cell).
#'   A cell whose \code{hmm_overlap} call fails gets NA HMM results, and a warning names it with the first error;
#'   the other cells are not affected (1.9.0).
#' @export
overlap_hmm <- function(sbird_sce, expectation = c('panel', 'mask'), g = 1, states = 1:12, min_fragments = 3e5,
                        min_fragments_pooled = 1e5, eps = 0.01, min_bin_fraction = 0.1, n_cpu = NULL,
                        max_identified_state = 9, min_identified_share = 0.5, F = 0, cells_per_well = 1,
                        F_window = c(-0.1, 0.9), F_max = 0.6, F_passes = 3, min_modal_bins = 50){
  songbird_deprecated('overlap_hmm', 'ploidy_correction() (default method "block")')
  .overlap_hmm(sbird_sce = sbird_sce, expectation = expectation, g = g, states = states,
               min_fragments = min_fragments, min_fragments_pooled = min_fragments_pooled, eps = eps,
               min_bin_fraction = min_bin_fraction, n_cpu = n_cpu, max_identified_state = max_identified_state,
               min_identified_share = min_identified_share, F = F, cells_per_well = cells_per_well,
               F_window = F_window, F_max = F_max, F_passes = F_passes, min_modal_bins = min_modal_bins)
}

# Internal copy of overlap_hmm() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.overlap_hmm <- function(sbird_sce, expectation = c('panel', 'mask'), g = 1, states = 1:12, min_fragments = 3e5,
                         min_fragments_pooled = 1e5, eps = 0.01, min_bin_fraction = 0.1, n_cpu = NULL,
                         max_identified_state = 9, min_identified_share = 0.5, F = 0, cells_per_well = 1,
                         F_window = c(-0.1, 0.9), F_max = 0.6, F_passes = 3, min_modal_bins = 50){
  expectation <- match.arg(expectation)
  if(is.null(n_cpu)){
    n_cpu <- max(1, parallel::detectCores() - 1)
  }
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation))
  if(!all(needed %in% an)){
    stop('overlap_hmm needs the assays ', paste(needed, collapse = ', '), ' (process.batch with overlap = TRUE)')
  }
  if(!is.numeric(max_identified_state) || length(max_identified_state) != 1 || is.na(max_identified_state)){
    stop('overlap_hmm: max_identified_state must be one number')
  }
  if(!is.numeric(min_identified_share) || length(min_identified_share) != 1 || is.na(min_identified_share)){
    stop('overlap_hmm: min_identified_share must be one number')
  }
  cd_names <- names(SummarizedExperiment::colData(sbird_sce))
  F_by_cell <- is.character(F) && length(F) == 1 && identical(F, 'cell')
  if(is.character(F) && !F_by_cell && !(length(F) == 1 && F %in% cd_names)){
    stop('overlap_hmm: F must be a number, one value per cell, a colData column name or "cell"')
  }
  if(is.character(cells_per_well) && !(length(cells_per_well) == 1 && cells_per_well %in% cd_names)){
    stop('overlap_hmm: cells_per_well must be a number, one value per cell or a colData column name')
  }
  Nw <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')
  # g: one value, or one per cell (1.9.0: a vector g used to be recycled over the HMM states)
  if(!is.numeric(g) || !(length(g) %in% c(1, ncol(sbird_sce))) || any(!is.finite(g)) || any(g <= 0)){
    stop('overlap_hmm: g must be finite and > 0: one number or one value per cell')
  }
  g_cell <- rep_len(as.numeric(g), ncol(sbird_sce))
  ids <- colnames(sbird_sce)
  if(is.null(ids)) ids <- as.character(seq_len(ncol(sbird_sce)))

  rd <- SummarizedExperiment::rowData(sbird_sce)
  chr <- as.character(rd$chr)
  idx <- which(rd$overlap_bin_set %in% TRUE & !(chr %in% c('X', 'Y', 'MT', 'chrX', 'chrY', 'chrM')))
  C <- SummarizedExperiment::assay(sbird_sce, 'overlap_C')[idx, , drop = FALSE]
  E <- SummarizedExperiment::assay(sbird_sce, paste0('overlap_E_', expectation))[idx, , drop = FALSE]
  N <- SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE]
  keep_bins <- bin_mask(N, min_bin_fraction)

  # one HMM pass over the given cells (default all), cell i with the well offset F_well[i] (in copies); the
  # result's columns follow `cells`. Each cell fails alone (1.9.0): an error is caught per cell, so it
  # neither stops the call (n_cpu = 1) nor spoils the cells sharing its core (mclapply's prescheduling)
  hmm_pass <- function(F_well, cells = seq_len(ncol(sbird_sce))){
    fits <- parallel::mclapply(cells, function(i){
      e <- E[, i]
      e[!keep_bins[, i]] <- NA_real_                                  # near-empty bins: left to read depth
      tryCatch(.hmm_overlap(C[, i], e, chr[idx], states = states, g = g_cell[i], F = F_well[i], eps = eps),
               error = function(err) err)
    }, mc.cores = n_cpu)
    # a caught error is a condition, which is also a list; a try-error (a core that died) is not a list
    failed <- vapply(fits, function(f) !is.list(f) || inherits(f, 'condition'), logical(1))
    hmm_cn <- matrix(NA_real_, nrow(sbird_sce), length(cells))
    for(i in which(!failed)){
      hmm_cn[idx, i] <- fits[[i]]$viterbi
    }
    first_error <- if(any(failed)) hmm_fail_message(fits[[which(failed)[1]]]) else NA_character_
    list(fits = fits, failed = failed, hmm_cn = hmm_cn, first_error = first_error)
  }

  if(F_by_cell){
    # F = "cell" (1.9.0): pass 1 at F = 0, then the per-cell offset from the modal state (cell_offset_F) and
    # further passes at the well offset N F_cell (0 where NA; unreliable cells keep their estimate), per cell
    # while its modal bins change or F_cell moves by more than 0.01, up to F_passes HMM passes in all
    if(all(g_cell == 1)) warn_uncalibrated_F('overlap_hmm(F = "cell")')
    check_F_window(F_window, 'overlap_hmm')
    if(length(states) && min(states) + F_window[1] <= 0){
      stop('overlap_hmm: min(states) + F_window[1] must be > 0')
    }
    if(!is.numeric(F_passes) || length(F_passes) != 1 || !is.finite(F_passes) || F_passes < 1){
      stop('overlap_hmm: F_passes must be one number >= 1')
    }
    if(!is.numeric(F_max) || length(F_max) != 1 || is.na(F_max)) stop('overlap_hmm: F_max must be one number')
    nc <- ncol(sbird_sce)
    est_F <- function(cells){
      offset_F_core(C[, cells, drop = FALSE], E[, cells, drop = FALSE], pass$hmm_cn[idx, cells, drop = FALSE],
                    keep_bins[, cells, drop = FALSE], g_cell[cells], Nw[cells], max_identified_state, F_window,
                    F_max, min_modal_bins)
    }
    F_well <- rep(0, nc)
    pass <- hmm_pass(F_well)
    ever_failed <- pass$failed                                        # cells that failed in any pass
    first_err <- pass$first_error
    est <- est_F(seq_len(nc))
    passes_used <- rep(1L, nc)
    todo <- rep(TRUE, nc)
    p <- 1L
    while(p < F_passes){
      F_next <- Nw * est$tab$F_cell
      F_next[!is.finite(F_next)] <- 0
      # a pass at the offset of the last one would repeat it (the HMM is deterministic): such cells are done
      todo <- todo & (F_next != F_well)
      if(!any(todo)) break
      p <- p + 1L
      cells <- which(todo)
      F_well[cells] <- F_next[cells]
      nxt <- hmm_pass(F_well, cells)
      pass$fits[cells] <- nxt$fits
      pass$failed[cells] <- nxt$failed
      pass$hmm_cn[, cells] <- nxt$hmm_cn
      ever_failed[cells] <- ever_failed[cells] | nxt$failed
      if(is.na(first_err)) first_err <- nxt$first_error
      new <- est_F(cells)
      same_bins <- mapply(identical, est$modal[cells], new$modal)
      F_old <- est$tab$F_cell[cells]
      F_new <- new$tab$F_cell
      same_F <- (is.na(F_old) & is.na(F_new)) | ((abs(F_new - F_old) <= 0.01) %in% TRUE)
      est$tab[cells, ] <- new$tab
      est$modal[cells] <- new$modal
      passes_used[cells] <- p
      todo[cells] <- !(same_bins & same_F)
    }
    # the final estimate: the DNA content below (pooled_ploidy = K - N F) uses it, as ploidy_call(F = "cell") does
    F_fin <- Nw * est$tab$F_cell
    F_fin[!is.finite(F_fin)] <- 0
    # convergence (1.9.0): F_well still holds each cell's last-pass offset. A cell has converged when
    # its passes stopped by the rule above (todo FALSE), or when its next offset would repeat its last pass; it has
    # not when F_passes ran out first (with F_passes = 1: unless the next offset would be 0)
    F_converged <- !(todo & (F_fin != F_well))
    F_well <- F_fin
  }else{
    Fv <- per_cell(sbird_sce, F, 'F')
    F_well <- Nw * Fv
    F_well[Fv %in% 0] <- 0                                            # F = 0 needs no cells_per_well
    if(any(!is.finite(F_well))){
      warning('overlap_hmm: F or cells_per_well is not finite for ', sum(!is.finite(F_well)),
              ' cell(s); F = 0 is used for them')
      F_well[!is.finite(F_well)] <- 0
    }
    if(length(states) && any(min(states) + F_well <= 0)){
      stop('overlap_hmm: min(states) + cells_per_well * F must be > 0 in every cell')
    }
    pass <- hmm_pass(F_well)
    ever_failed <- pass$failed
    first_err <- pass$first_error
  }

  fits <- pass$fits
  failed <- pass$failed
  any_failed <- ever_failed | failed
  if(any(any_failed)){
    warning(sum(any_failed), ' cell(s) failed in hmm_overlap', if(F_by_cell) ' in at least one pass' else '',
            ' (', few_ids(ids[any_failed]), '); first error: ', first_err, '. ',
            if(F_by_cell) paste0(sum(failed), ' of them failed in the final pass: their') else 'Their',
            ' HMM results are NA',
            if(F_by_cell && any(any_failed & !failed)) paste0('; the others were rerun after the failed pass (at ',
                                                              'F = 0), so their passes differ from a run without ',
                                                              'the failure') else '')
  }
  pick <- function(name) vapply(seq_along(fits), function(i) if(failed[i]) NA_real_ else as.numeric(fits[[i]][[name]]), numeric(1))
  hmm_cn <- pass$hmm_cn
  SummarizedExperiment::assay(sbird_sce, 'hmm_cn', withDimnames = FALSE) <- hmm_cn

  # pooled ratio over the same bins as the HMM (near-empty bins left out, 1.8.0)
  ok <- is.finite(E) & E > 0 & is.finite(C) & keep_bins
  r <- colSums(ifelse(ok, C, 0)) / colSums(ifelse(ok, E, 0)) / g_cell
  # r/g >= 1: more DNA than the overlap model can read (about 8-10 copies and more); Inf, not NA (1.8.0)
  above <- is.finite(r) & r >= 1
  K <- ifelse(is.finite(r) & r < 1, 1 / (1 - r), ifelse(above, Inf, NA_real_))
  pooled <- K - F_well                                                # DNA content K - N F (1.9.0)
  frags <- colSums(N, na.rm = TRUE)
  hmm_raw <- pick('viterbi_mean')

  # HMM ceiling: identified bins, reads per copy and the ploidy anchored on them (1.9.0)
  seg <- NULL
  if('segmented' %in% an){
    seg <- SummarizedExperiment::assay(sbird_sce, 'segmented')[idx, , drop = FALSE]
  }else{
    message('overlap_hmm: no segmented assay; hmm_ploidy is the mean state over the identified bins ',
            '(<= ', max_identified_state, ') only')
  }
  H <- hmm_cn[idx, , drop = FALSE]
  cap <- vapply(seq_len(ncol(sbird_sce)), function(j){
    identified_ploidy(H[, j], if(is.null(seg)) NULL else seg[, j], max_identified_state)
  }, c(ploidy = 0, rpcn = 0, unidentified_frac = 0, identified_bins = 0))
  unid_frac <- cap['unidentified_frac', ]
  hmm_ploidy <- cap['ploidy', ]
  # no unidentified bin: exactly the 1.8.0 value (mean Viterbi state)
  same <- is.finite(unid_frac) & unid_frac == 0
  hmm_ploidy[same] <- hmm_raw[same]

  hmm_cell <- frags >= min_fragments & is.finite(hmm_raw)
  src <- ifelse(frags < min_fragments_pooled, 'too_shallow',
         ifelse(above, 'above_range',                                                  # (a) r/g >= 1
         ifelse(hmm_cell, ifelse((1 - unid_frac) < min_identified_share, 'above_range', 'hmm'),   # (b)
         ifelse(is.finite(pooled), ifelse(pooled > max_identified_state, 'above_range', 'pooled_ratio'), # (c)
                NA_character_))))

  # unidentified bins but no usable depth in the cell (1.9.0): as without the segmented assay. Not said
  # for above_range cells, which get no ploidy anyway
  no_rpcn <- is.finite(unid_frac) & unid_frac > 0 & !is.finite(cap['rpcn', ]) & !is.null(seg) &
    !(src %in% 'above_range')
  if(any(no_rpcn)){
    message('overlap_hmm: ', sum(no_rpcn), ' cell(s) have unidentified bins but no usable segmented depth ',
            '(hmm_rpcn NA: ', few_ids(ids[no_rpcn]), '); their hmm_ploidy is the mean state over the identified ',
            'bins only, which is biased low')
  }

  sbird_sce$hmm_ploidy <- unname(hmm_ploidy)
  sbird_sce$hmm_ploidy_raw <- hmm_raw
  sbird_sce$hmm_rpcn <- unname(cap['rpcn', ])
  sbird_sce$hmm_unidentified_frac <- unname(unid_frac)
  sbird_sce$hmm_identified_bins <- unname(cap['identified_bins', ])
  sbird_sce$hmm_max_identified_state <- rep(max_identified_state, ncol(sbird_sce))
  sbird_sce$hmm_frac_modal <- pick('frac_modal')
  sbird_sce$hmm_bins <- pick('n_bins')
  sbird_sce$overlap_fragments <- frags
  sbird_sce$pooled_ploidy <- pooled
  # 1.15.0: the source of this HMM run is always in hmm_source. ploidy_source says which estimate makes the copy
  # calls; when that is another estimate (ploidy_correction(method = "excess") or "window" ran on the object),
  # this run is a second opinion and leaves ploidy_source and corr.ploidy as they are.
  sbird_sce$hmm_source <- src
  if(ploidy_method(sbird_sce) %in% c('excess', 'window')){
    message('overlap_hmm: the copy calls of this object come from ploidy_correction(method = "',
            ploidy_method(sbird_sce), '"); ploidy_source and corr.ploidy are not changed (the source of this run ',
            'is in hmm_source). ploidy_correction(method = "overlap") makes the overlap HMM the calling estimate.')
  }else{
    sbird_sce$ploidy_source <- src
  }
  sbird_sce$overlap_g <- g_cell
  if(F_by_cell){
    # the per-cell F of the final pass (as cell_offset_F on the final hmm_cn), the passes per cell and whether
    # they converged
    settings <- list(run_by = 'overlap_hmm(F = "cell")', g = if(length(unique(g_cell)) == 1) g_cell[1] else g_cell,
                     g_source = 'argument', cells_per_well = cells_per_well, expectation = expectation,
                     max_identified_state = max_identified_state, F_window = F_window, F_max = F_max,
                     min_modal_bins = min_modal_bins, min_bin_fraction = min_bin_fraction, F_passes = F_passes,
                     converged = 'modal bins unchanged and |change of F_cell| <= 0.01',
                     n_not_converged = sum(!F_converged), se = OFFSET_F_SE_NOTE)
    sbird_sce <- store_offset_F(sbird_sce, est$tab, settings)
    sbird_sce$F_passes_used <- passes_used
    sbird_sce$F_converged <- F_converged
    if(any(!F_converged)){
      message('overlap_hmm(F = "cell"): ', sum(!F_converged), ' cell(s) did not converge within F_passes = ',
              F_passes, ' HMM passes (', few_ids(ids[!F_converged]), '; F_converged FALSE): their hmm_cn, ',
              'hmm_ploidy, corr.ploidy, pooled_ploidy and F_cell may be biased; consider a larger F_passes')
    }
  }else{
    # a new hmm_cn without F = "cell" (1.9.0): the per-cell F of an earlier run described the old hmm_cn
    # and g, and would still drive ploidy_call(F = "cell"), qc_overall and plot_F_hopping. A column that was this
    # run's input (F or cells_per_well) is kept, with F = "F_cell" also its N (F_cells_per_well).
    stale <- intersect(OFFSET_F_COLUMNS, names(SummarizedExperiment::colData(sbird_sce)))
    if(is.character(F) && length(F) == 1){
      stale <- setdiff(stale, c(F, if(identical(F, 'F_cell')) 'F_cells_per_well'))
    }
    if(is.character(cells_per_well) && length(cells_per_well) == 1) stale <- setdiff(stale, cells_per_well)
    md <- S4Vectors::metadata(sbird_sce)
    had_md <- !is.null(md$cell_offset_F)
    for(nm in stale) sbird_sce[[nm]] <- NULL
    if(had_md){
      md$cell_offset_F <- NULL
      S4Vectors::metadata(sbird_sce) <- md
    }
    if(length(stale) || had_md){
      message('overlap_hmm: removed the per-cell F columns of an earlier run (',
              paste(c(stale, if(had_md) 'metadata()$cell_offset_F'), collapse = ', '),
              '): they described an earlier hmm_cn; rerun cell_offset_F or use F = "cell"')
    }
  }
  sbird_sce
}
