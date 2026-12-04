# The excess of the overlap rate as A / k, one A per cell, and the depth scale that the overlaps choose
# (1.11.0; the estimate of ploidy_correction(method = "excess"), the default of 1.15.0 to 1.17.0).
#
# Model for a set of bins with k copies:   C = g * E * (k - 1 + A) / k
# A is the excess of the cell in units of 1/k: overlaps that do not come from a second copy (crossing pairs of
# one molecule, index hopping). In the 2026-11 tests the excess decreased with the copy number about as 1/k; a
# constant offset F (cell_offset_F, 1.9.0) did not fit copy states 2 to 4.

# Depth segments of one cell: runs of constant segmented depth inside chromosomes, over the usable bins.
# seg, C, E: values of the cell on the autosomal rows; chr_id: integer chromosome index of these rows; keep: bins
# to use. Returns a data.frame (n bins, d depth level, C, E) or NULL with fewer than 100 bins.
excess_segments <- function(seg, chr_id, C, E, keep, min_segment_bins){
  o <- which(keep & is.finite(seg) & seg > 0 & is.finite(C) & is.finite(E) & E > 0)
  if(length(o) < 100) return(NULL)
  s <- seg[o]
  u <- cumsum(c(TRUE, diff(s) != 0 | diff(chr_id[o]) != 0))
  out <- data.frame(n = tabulate(u), d = s[!duplicated(u)],
                    C = rowsum(C[o], u)[, 1], E = rowsum(E[o], u)[, 1])
  big <- out$n >= min_segment_bins
  out <- out[big, , drop = FALSE]
  if(nrow(out) == 0 || sum(out$n) < 100) return(NULL)
  # which bin (row of the autosomal set) belongs to which kept segment: for the copy numbers of the bins
  seg_of <- match(u, which(big))
  attr(out, 'bins') <- o[!is.na(seg_of)]
  attr(out, 'bin_segment') <- seg_of[!is.na(seg_of)]
  out
}

# relative distance of the depth levels from the integer lattice of a scale rho (reads per copy)
excess_lattice <- function(d, rho){
  x <- d / rho
  k <- round(x)
  list(k = k, rel = ifelse(k >= 1, (x - k) / pmax(k, 1), x))
}

# One candidate scale. Each segment gets the integer k that fits its depth level AND its overlap count best; A is
# then estimated from all segments; the two steps alternate. The depth of a segment alone is not enough: the
# depth of one cell has a large noise (2026-11 checks: extra CV of 15 to 26% per bin), and a segmentation follows
# a part of it. A noise segment of a 2-copy region with a depth of 2.6 "copies" has the overlap rate of 2 copies.
#   depth term of a segment:    ((d / rho - k) / (k * depth_sd))^2
#   overlap term of a segment:  (C - mu)^2 / V + log V,  mu = g E (k - 1 + A) / k,  V = phi * mu + (sigma * mu)^2
# The relative part of V (an error of the rate that the bins share) keeps a segment with very many overlaps (high
# copy number, many bins) from outweighing the low-copy segments.
excess_fit_scale <- function(sg, rho, g, A0, s0, phi, sigma, bounds, depth_sd){
  x <- sg$d / rho
  # Every segment is scored at every candidate scale, with at least 1 copy. (A segment that rounds to 0 copies
  # must not leave the fit: a candidate could then drop the segments that speak against it at no cost.)
  k <- pmax(round(x), 1)
  C <- sg$C; gE <- g * sg$E; nb <- sg$n
  terms <- function(kk, A){
    mu <- pmax(gE * (kk - 1 + A) / kk, 0.5)
    V <- phi * mu + (sigma * mu)^2
    ((x - kk) / (kk * depth_sd))^2 + (C - mu)^2 / V + log(V)
  }
  fit_A <- function(k){
    a <- gE * (k - 1) / k; b <- gE / k; A <- A0
    for(it in seq_len(20)){
      mu <- pmax(a + b * A, 0.5); V <- phi * mu + (sigma * mu)^2
      A_new <- min(max((sum(b * (C - a) / V) + A0 / s0^2) / (sum(b^2 / V) + 1 / s0^2), bounds[1]), bounds[2])
      done <- abs(A_new - A) < 1e-7; A <- A_new
      if(done) break
    }
    mu <- pmax(a + b * A, 0.5); V <- phi * mu + (sigma * mu)^2
    list(A = A, se = 1 / sqrt(sum(b^2 / V) + 1 / s0^2))
  }
  k0 <- k
  for(round_i in seq_len(5)){
    fa <- fit_A(k)
    cand <- vapply(-2:2, function(dk) { kk <- pmax(k0 + dk, 1); terms(kk, fa$A) }, numeric(length(k)))
    cand <- matrix(cand, nrow = length(k))
    k_new <- pmax(k0 + (-2:2)[max.col(-cand, ties.method = 'first')], 1)
    if(all(k_new == k)) break
    k <- k_new
  }
  fa <- fit_A(k)
  ll <- -0.5 * sum(terms(k, fa$A)) - 0.5 * ((fa$A - A0) / s0)^2
  share <- tapply(nb, k, sum) / sum(nb)
  states <- as.numeric(names(share)[share >= 0.05])          # copy states with at least 5% of the fitted bins
  if(length(states) == 0) states <- as.numeric(names(share))
  list(A = fa$A, se = fa$se, ll = ll, k = k, rho = rho, ploidy = sum(nb * k) / sum(nb),
       min_state = min(states), n_states = length(states))
}

# All candidate scales of one cell. The reference depth level (bin-weighted median of the segments) is tried at
# 1 to states_max copies; each candidate scale is moved by up to +-5% to the best fit of the integer lattice.
excess_fit_cell <- function(sg, g, A0, s0, states_max, phi, sigma, bounds, depth_sd){
  o <- order(sg$d)
  d_ref <- sg$d[o][which(cumsum(sg$n[o]) >= sum(sg$n) / 2)[1]]
  shifts <- 1 + seq(-0.05, 0.05, by = 0.005)
  fits <- lapply(seq_len(states_max), function(m){
    rhos <- d_ref / m * shifts
    miss <- vapply(rhos, function(r) stats::weighted.mean(excess_lattice(sg$d, r)$rel^2, sg$n), numeric(1))
    excess_fit_scale(sg, rhos[which.min(miss)], g, A0, s0, phi, sigma, bounds, depth_sd)
  })
  ok <- !vapply(fits, is.null, logical(1))
  if(!any(ok)) return(NULL)
  ll <- vapply(fits[ok], function(f) f$ll, numeric(1))
  post <- exp(ll - max(ll)); post <- post / sum(post)
  best <- fits[ok][[which.max(ll)]]
  best$scale_k <- which(ok)[which.max(ll)]
  best$posterior <- max(post)
  best
}

#' cell_excess_A
#'
#' Fits the excess of the overlap rate and the depth scale of each cell with the model
#' \deqn{C = g \, E \, (k - 1 + A) / k}
#' for bins with k copies. A is one number per cell: the overlaps that do not come from a second copy, in
#' units of 1/k. It replaces the constant offset F of \code{cell_offset_F} for the choice of the scale. It was
#' the default estimate of 1.15.0 to 1.17.0; from 1.18.0 the default is the block model
#' (\code{cell_block_model}), and \code{ploidy_correction(method = "excess")} runs this function. \code{copyCall}
#' delivers its copy numbers (\code{copy_A}) as the assay \code{copy}. The estimate with F
#' (\code{ploidy_correction(method = "overlap")}, \code{overlap_hmm}) is still in the package for comparison.
#'
#' Steps for one cell:
#' \enumerate{
#'   \item Depth segments: runs of constant \code{segmented} depth inside chromosomes (inside chromosome arms
#'     when \code{annotate_arms} has run, 1.17.0), over the usable autosomal bins. Bins on chrX and chrY are in
#'     no fit; no bin is selected by a copy call of the cell.
#'   \item Candidate scales: the reference depth level of the cell (the bin-weighted median of its segments)
#'     is 1, 2, ... \code{states_max} copies.
#'   \item For each candidate, every segment gets the integer copy number that fits its depth level and its
#'     overlap count best, and A is estimated from all segments by quasi-likelihood; the two steps alternate.
#'     The depth alone is not enough: the depth of one cell is noisy, and a part of the segments are noise. A
#'     noise segment has the overlap rate of its true copy number. The variance of an overlap count is
#'     \code{phi * mu + (sigma * mu)^2}: count noise plus a relative error that the bins share, so a segment
#'     with very many overlaps (high copy number) does not outweigh the low-copy segments.
#'   \item The score of a candidate is the sum of the depth and overlap terms of its segments and the prior
#'     of A. The best candidate gives the scale; \code{scale_posterior} is its share of the summed
#'     likelihoods.
#' }
#' A cell with one copy state cannot fix its scale from the overlaps alone (2 copies with A = 0.1 and 1 copy
#' with A = 0.55 give the same rate). There the prior of A decides. The fit runs twice: first with the wide
#' prior \code{prior}; then with a prior per group from the cells of the first pass that are not ambiguous
#' (centre: their median A, or a linear fit on \code{prior_covariates}; SD: their robust SD, at least
#' \code{prior_min_sd}). This assumes that most cells of a group have a similar excess, and that the first
#' pass puts most of them at the right scale. A population with one state at 3 or 4 copies can fail this.
#'
#' Switches (off by default): \code{tau = "cell"} divides the
#' expected count of every bin by \code{1 + (depth_index - 1) / N}, the amount by which the expectation is too
#' high when the fragment counts of each copy have extra variance (\code{depth_dispersion});
#' \code{rate} multiplies the expected rate by \code{1 + rate}.
#'
#' @param sbird_sce songbird object with the assays \code{overlap_N}, \code{overlap_C}, the expectation and
#'   \code{segmented}
#' @param g calibration factor: a number, one per cell, a colData column name, or NULL for colData
#'   \code{overlap_g}. Use the cross-cell g of \code{fit_overlap_g_pairs} (the number \code{$g}, not the list).
#' @param group NULL (one group) or the name of a colData column: the prior of the second pass is per group
#' @param expectation 'panel' or 'mask' expected counts
#' @param states_max highest copy number tried for the reference depth level
#' @param phi over-dispersion of the overlap counts (count part)
#' @param sigma relative error of the rate that the bins of a copy state share
#' @param prior centre and SD of the prior of A in the first pass
#' @param prior_min_sd smallest SD of the prior of the second pass
#' @param prior_covariates NULL, or names of numeric colData columns (for example \code{"contam_line"}): the
#'   centre of the second-pass prior is then a linear fit of A on these columns within the group
#' @param tau "none" or "cell" (needs colData \code{depth_index})
#' @param rate rate-type term (0 = none)
#' @param A_bounds limits of A. The lower limit is 0 from 1.11.1 (it was -0.05): an excess below 0 has no
#'   physical meaning, and with room below 0 a cell could be put at a higher scale with a negative excess. A
#'   small negative estimate can also come from an error of g or of the expectation; with the limit at 0 such
#'   an error goes into the copy numbers of single segments instead. A cell whose A ends within 0.005 of the
#'   lower limit gets the status "at_limit": the fit had no room below. This is expected for many cells of a
#'   group whose excess is near the limit, and it is also what a scale that is too high looks like; the flag
#'   cannot tell the two apart, and \code{A_cell_se} is NA there (and within 0.005 of the upper limit). The
#'   first pass uses a lower limit that is
#'   0.05 smaller, so that the prior of the second pass is not built from values cut at the limit.
#' @param depth_sd relative SD of the depth level of a segment (noise of the depth of one cell)
#' @param min_posterior a best scale with a smaller \code{scale_posterior} is "ambiguous"
#' @param max_low_state a cell without a state at or below this copy number is "no_low_state"
#' @param min_fragments,min_bin_fraction,min_segment_bins cells with fewer fragments get no estimate (the
#'   default is the limit of \code{overlap_hmm}; on patient cells with 1e5 to 3e5 fragments the scale scattered);
#'   near-empty bin threshold (as in \code{overlap_hmm}); segments with fewer bins are left out
#' @param n_cpu number of cores
#'
#' @return the songbird object with colData \code{A_cell}, \code{A_cell_se}, \code{A_prior},
#'   \code{A_prior_sd}, \code{scale_k} (copies of the reference depth level), \code{scale_ploidy} (mean copy
#'   number of the fitted autosomal bins), \code{scale_rpcn} (segmented depth per copy),
#'   \code{scale_posterior}, \code{A_states} (number of copy states), \code{A_min_state} and \code{A_status}
#'   ("ok", "ambiguous", "no_low_state", "at_limit": A at its lower limit, "off_prior": A more than 3 prior SD
#'   from the prior centre, or "no_estimate"; when several apply, the order of precedence is "ambiguous",
#'   "no_low_state", "at_limit", "off_prior"), and the assay \code{copy_A}: the fitted copy number of its
#'   segment for a bin of a fitted autosomal segment; for a bin outside the fit (hotspot, near-empty or not in
#'   \code{overlap_bin_set}) that lies in a run of equal \code{segmented} depth with fitted bins of the same
#'   chromosome (arm), the copy number of that run (1.16.0); \code{round(segmented / scale_rpcn)} for every
#'   other bin, chrX and chrY included; NA on the excluded short arms of the acrocentric chromosomes (rowData
#'   \code{arm_excluded}, \code{annotate_arms}) and, from 1.21.1, on the bins that QDNAseq filtered (rowData or
#'   assay \code{reads_filtered}; most of chrY; copy 0 before). The colData and metadata that only \code{cell_block_model}
#'   writes are removed, since they do not describe this estimate.
#' @export
cell_excess_A <- function(sbird_sce, g = NULL, group = NULL, expectation = c('panel', 'mask'), states_max = 9L,
                          phi = 1.3, sigma = 0.02, prior = c(0.15, 0.15), prior_min_sd = 0.03,
                          prior_covariates = NULL, tau = c('none', 'cell'), rate = 0, A_bounds = c(0, 0.9),
                          depth_sd = 0.15, min_posterior = 0.9, max_low_state = 4, min_fragments = 3e5,
                          min_bin_fraction = 0.1, min_segment_bins = 10L, n_cpu = 1L){
  expectation <- match.arg(expectation)
  tau <- match.arg(tau)
  an <- SummarizedExperiment::assayNames(sbird_sce)
  needed <- c('overlap_N', 'overlap_C', paste0('overlap_E_', expectation), 'segmented')
  if(!all(needed %in% an)) stop('cell_excess_A needs the assays ', paste(needed, collapse = ', '))
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  n <- ncol(sbird_sce)
  if(is.null(g)){
    # 1.15.0: without a g every cell got "no_estimate" and no message
    if(!('overlap_g' %in% names(cd))) stop('cell_excess_A needs g: a number, one value per cell, or colData overlap_g')
    g <- cd$overlap_g
  }
  g <- per_cell(sbird_sce, g, 'g') * (1 + rate)
  if(!is.null(group) && !(group %in% names(cd))) stop('group must be NULL or a colData column')
  if(!is.null(prior_covariates) && !all(prior_covariates %in% names(cd))){
    stop('prior_covariates must be colData columns: ', paste(setdiff(prior_covariates, names(cd)), collapse = ', '))
  }
  if(length(prior) != 2 || !all(is.finite(prior)) || prior[2] <= 0) stop('prior must be a centre and an SD > 0')
  if(length(A_bounds) != 2 || !all(is.finite(A_bounds)) || A_bounds[1] >= A_bounds[2]){
    stop('A_bounds must be a lower and a higher limit of A')
  }
  if(prior[1] < A_bounds[1] || prior[1] > A_bounds[2]) stop('the centre of prior must lie inside A_bounds')
  if(tau == 'cell' && !('depth_index' %in% names(cd))) stop('tau = "cell" needs colData depth_index (depth_dispersion)')

  idx <- hmm_rows(sbird_sce)
  if(length(idx) == 0) stop('no autosomal bins in overlap_bin_set')
  # units of the segments: the chromosome arm when annotate_arms ran (1.17.0), else the chromosome
  rd_all <- SummarizedExperiment::rowData(sbird_sce)
  unit_all <- if('arm_unit' %in% names(rd_all)) as.character(rd_all$arm_unit) else as.character(rd_all$chr)
  chr <- unit_all[idx]
  chr_id <- match(chr, unique(chr))
  asy <- function(a) as.matrix(SummarizedExperiment::assay(sbird_sce, a)[idx, , drop = FALSE])
  N <- asy('overlap_N'); C <- asy('overlap_C'); E <- asy(paste0('overlap_E_', expectation)); S <- asy('segmented')
  keep <- bin_mask(N, min_bin_fraction)
  if(tau == 'cell'){
    # the expectation counts pairs from one copy too: too high by 1 + (index - 1) / N when the counts of each
    # copy have extra variance
    ix <- as.numeric(cd$depth_index); ix[!is.finite(ix)] <- 1
    E <- E / (1 + sweep(1 / pmax(N, 1), 2, pmax(ix - 1, 0), '*'))
  }
  frags <- colSums(ifelse(keep, N, 0), na.rm = TRUE)
  segs <- lapply(seq_len(n), function(j){
    if(!is.finite(g[j]) || frags[j] < min_fragments) return(NULL)
    excess_segments(S[, j], chr_id, C[, j], E[, j], keep[, j], min_segment_bins)
  })
  run <- function(A0, s0, bounds){
    parallel::mclapply(seq_len(n), function(j){
      if(is.null(segs[[j]])) return(NULL)
      excess_fit_cell(segs[[j]], g[j], A0[j], s0[j], states_max, phi, sigma, bounds, depth_sd)
    }, mc.cores = n_cpu)
  }
  get <- function(fits, what) vapply(fits, function(f) if(is.null(f)) NA_real_ else as.numeric(f[[what]]), numeric(1))

  # pass 1: one wide prior for all cells. Its lower limit of A is 0.05 below A_bounds[1]: the prior of pass 2 is
  # the median and the robust SD of these values, and values cut at the limit make that SD too small and move
  # the centre (1.11.1; in a group with an excess near 0 the cut prior changed the scale of cells).
  fit1 <- run(rep(prior[1], n), rep(prior[2], n), c(A_bounds[1] - 0.05, A_bounds[2]))
  A1 <- get(fit1, 'A'); post1 <- get(fit1, 'posterior')
  # pass 2: prior per group from the cells of pass 1 that are not ambiguous
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])
  A0 <- rep(prior[1], n); s0 <- rep(prior[2], n)
  for(gname in unique(stats::na.omit(grp))){
    i <- which(grp == gname)
    ref <- i[is.finite(A1[i]) & post1[i] >= min_posterior]
    if(length(ref) < 5) next
    centre <- rep(stats::median(A1[ref]), length(i))
    resid <- A1[ref] - stats::median(A1[ref])
    if(!is.null(prior_covariates) && length(ref) >= 10 + 2 * length(prior_covariates)){
      X <- cd[, prior_covariates, drop = FALSE]
      okx <- stats::complete.cases(X[ref, , drop = FALSE])
      if(sum(okx) >= 10 + 2 * length(prior_covariates)){
        d <- cbind(A = A1[ref][okx], X[ref[okx], , drop = FALSE])
        lmf <- stats::lm(A ~ ., data = d)
        pr <- suppressWarnings(stats::predict(lmf, newdata = X[i, , drop = FALSE]))
        centre <- ifelse(is.finite(pr), pr, centre)
        resid <- stats::residuals(lmf)
      }
    }
    A0[i] <- pmin(pmax(centre, A_bounds[1]), A_bounds[2])
    s0[i] <- max(stats::mad(resid), prior_min_sd)
  }
  fit2 <- run(A0, s0, A_bounds)

  A <- get(fit2, 'A'); post <- get(fit2, 'posterior'); min_state <- get(fit2, 'min_state'); rho <- get(fit2, 'rho')
  status <- rep('ok', n)
  status[is.finite(A) & abs(A - A0) > 3 * s0] <- 'off_prior'
  # 1.11.1: the fit had no room below this A. Either the excess of the cell is at the limit (expected for many
  # cells of a group whose excess is near the limit), or the scale is too high and the fit wanted a smaller
  # excess to explain the overlap rate. The flag cannot tell the two apart.
  at_limit <- is.finite(A) & A <= A_bounds[1] + 0.005
  status[at_limit] <- 'at_limit'
  status[is.finite(A) & min_state > max_low_state] <- 'no_low_state'
  status[is.finite(A) & post < min_posterior] <- 'ambiguous'
  status[!is.finite(A)] <- 'no_estimate'
  sbird_sce$A_cell <- A
  se <- get(fit2, 'se')
  se[at_limit | (is.finite(A) & A >= A_bounds[2] - 0.005)] <- NA_real_     # no valid SE for an estimate at a limit
  sbird_sce$A_cell_se <- se
  sbird_sce$A_prior <- ifelse(is.finite(A), A0, NA_real_)
  sbird_sce$A_prior_sd <- ifelse(is.finite(A), s0, NA_real_)
  sbird_sce$scale_k <- get(fit2, 'scale_k')
  sbird_sce$scale_ploidy <- get(fit2, 'ploidy')
  sbird_sce$scale_rpcn <- rho
  sbird_sce$scale_posterior <- post
  sbird_sce$A_states <- get(fit2, 'n_states')
  sbird_sce$A_min_state <- min_state
  sbird_sce$A_status <- status
  # copy numbers of all bins (chrX and chrY included) with the chosen scale
  S_all <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'segmented'))
  copy_A <- round(sweep(S_all, 2, rho, '/'))
  chr_all <- unit_all
  fit_chr <- chr_all %in% unique(chr)
  for(j in which(is.finite(A))){
    kj <- fit2[[j]]$k[attr(segs[[j]], 'bin_segment')]
    rows <- idx[attr(segs[[j]], 'bins')]
    copy_A[rows[kj >= 1], j] <- kj[kj >= 1]
    # a bin outside the fit (hotspot bins, near-empty bins, bins outside overlap_bin_set) that lies inside a run of
    # equal segmented depth on the same chromosome as fitted bins takes that run's fitted copy number, so one
    # segment gets one call (1.16.0). A bin with its own depth level (a focal amplification) keeps round(depth / rho).
    v <- S_all[, j]; v[!is.finite(v)] <- -seq_len(sum(!is.finite(v)))
    rid <- cumsum(c(TRUE, diff(v) != 0 | chr_all[-1] != chr_all[-length(chr_all)]))
    run_k <- rep(NA_real_, max(rid)); ok <- kj >= 1
    run_k[rid[rows[ok]]] <- kj[ok]
    out <- setdiff(which(fit_chr & is.finite(run_k[rid])), rows[ok])
    copy_A[out, j] <- run_k[rid[out]]
  }
  # no call on the short arms of the acrocentric chromosomes (annotate_arms, 1.17.0) and on the bins that QDNAseq
  # filtered (1.21.1; their segmented depth of 0 gave copy 0)
  copy_A <- na_uncalled_bins(sbird_sce, copy_A)
  SummarizedExperiment::assay(sbird_sce, 'copy_A', withDimnames = FALSE) <- copy_A
  # 1.18.0: what only a block-model fit wrote on the object (cell_block_model) does not describe this estimate
  block_clear(sbird_sce)
}
