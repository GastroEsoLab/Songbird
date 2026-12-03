# Whole-cell ploidy call with a user-selectable prior for flat single cells (1.8.0, QC module 6). Report-only:
# it never changes hmm_cn, corr.ploidy, copy or any other existing column. Default 'none', continuous DNA content
# with an interval when the prior is off, sample gate generalised to 'even'.

# states that carry the prior weight
prior_states <- function(states, ploidy_prior){
  switch(ploidy_prior,
         '248' = states[states %in% c(2, 4, 8)],
         'even' = states[states %% 2 == 0],
         states[0])
}

# odd states whose density mode switches the prior off (sample gate): 3 for '248'; every odd state >= 3 for 'even'
gate_odd_states <- function(states, ploidy_prior){
  switch(ploidy_prior,
         '248' = 3,
         'even' = states[states %% 2 == 1 & states >= 3],
         numeric(0))
}

# prior weight per state: prior_weight on the preferred states, 1 elsewhere ('none': all 1)
prior_weights <- function(states, ploidy_prior, prior_weight){
  ifelse(states %in% prior_states(states, ploidy_prior), prior_weight, 1)
}

# per-state sigma of log r (cells x states): sig_G1 for k <= 2, sig_G2 for k >= 4, linear in between; both
# floored at sigma_floor. sig1, sig2: one value per cell (or one value).
state_sigma <- function(states, sig1, sig2, sigma_floor){
  fl <- function(s) ifelse(is.finite(s), pmax(s, sigma_floor), sigma_floor)
  s1 <- fl(sig1); s2 <- fl(sig2)
  n <- max(length(s1), length(s2))
  s1 <- rep_len(s1, n); s2 <- rep_len(s2, n)
  out <- matrix(NA_real_, n, length(states))
  for(j in seq_along(states)){
    k <- states[j]
    out[, j] <- if(k <= 2) s1 else if(k >= 4) s2 else s1 + (s2 - s1) * (k - 2) / 2
  }
  out
}

# call_posterior: posterior over copy-number states per cell (vectorised).
# log r ~ N(mu_k, sd_k) with mu_k = log g + log((k + F - 1)/(k + F)) and sd_k = sqrt(sig_k^2 + 1/max(C, 1));
# post_k is proportional to w_k * dnorm (computed on the log scale, which gives the same values without underflow).
# r, C, g, F: one value per cell; sig_k: cells x states matrix (or one value per state); w: one value per state.
# Returns list(k = argmax state, post = its posterior, z = (log r - mu_k)/sd_k, sd = sd_k at the argmax, P = cells x
# states posterior matrix); NA for cells with a non-finite log r, g, F or C.
call_posterior <- function(r, C, g, F, sig_k, w, states){
  n <- length(r); nk <- length(states)
  g <- rep_len(g, n); F <- rep_len(F, n); C <- rep_len(C, n)
  if(is.null(dim(sig_k))) sig_k <- matrix(sig_k, n, nk, byrow = TRUE)
  x <- suppressWarnings(log(r))
  ok <- is.finite(x) & is.finite(g) & g > 0 & is.finite(F) & !is.na(C)
  out <- list(k = rep(NA_integer_, n), post = rep(NA_real_, n), z = rep(NA_real_, n), sd = rep(NA_real_, n),
              P = matrix(NA_real_, n, nk, dimnames = list(NULL, states)))
  if(!any(ok)) return(out)
  i <- which(ok); m <- length(i)
  ratio <- outer(F[i], states, function(f, k) (k + f - 1) / (k + f))
  mu <- log(g[i]) + log(pmax(ratio, 1e-6))
  sd <- sqrt(sig_k[i, , drop = FALSE]^2 + 1 / pmax(C[i], 1))
  ll <- stats::dnorm(x[i], mu, sd, log = TRUE) + rep(log(w), each = m)
  ll <- ll - apply(ll, 1, max)
  P <- exp(ll); P <- P / rowSums(P)
  j <- max.col(P, ties.method = 'first')
  ij <- cbind(seq_len(m), j)
  out$k[i] <- as.integer(states[j])
  out$post[i] <- P[ij]
  out$z[i] <- (x[i] - mu[ij]) / sd[ij]
  out$sd[i] <- sd[ij]
  out$P[i, ] <- P
  out
}

# prior_sample_gate: per-group gate of the prior. v and cls: DNA
# content and class of the group's eligible cells (those that reached the posterior). The prior is off when
# there are fewer than min_cells cells, when more than max_between of them are 'between', when a density mode
# of v (bandwidth bw, height >= 0.2 x the maximum) lies within tol of an odd state, or when no mode lies within
# tol of 2 and none within tol of 4.
prior_sample_gate <- function(v, cls, odd, min_cells = 10L, max_between = 0.2, bw = 0.15, tol = 0.4){
  n <- length(v)
  between <- if(n) mean(cls == 'between') else NA_real_
  vv <- v[is.finite(v)]
  pk <- numeric(0)
  if(length(vv) >= 2){
    d <- stats::density(vv, bw = bw)
    i <- which(diff(sign(diff(d$y))) == -2) + 1
    pk <- d$x[i][d$y[i] >= 0.2 * max(d$y)]
  }else if(length(vv) == 1){
    pk <- vv
  }
  near <- function(target) length(pk) > 0 && length(target) > 0 && any(abs(outer(pk, target, '-')) < tol)
  reasons <- c(
    if(n < min_cells) sprintf('fewer than %d eligible cells', min_cells),
    if(isTRUE(between > max_between)) sprintf('between share %.2f > %.2f', between, max_between),
    if(near(odd)) sprintf('v mode within %.2f of an odd state (%s)', tol, paste(odd, collapse = ', ')),
    if(!(near(2) || near(4))) sprintf('no v mode within %.2f of 2 or 4', tol))
  list(n_eligible = n, between_share = between, v_modes = pk, ok = length(reasons) == 0,
       reason = if(length(reasons)) paste(reasons, collapse = '; ') else 'ok')
}

# g per cell: a number, a per-group named vector, a fit_overlap_g_pairs() list (its $g), a named list of such lists
# per group, one value per cell, or NULL (colData overlap_g)
resolve_ploidy_g <- function(sbird_sce, g, grp){
  n <- ncol(sbird_sce)
  if(is.null(g)){
    cd <- SummarizedExperiment::colData(sbird_sce)
    if(!('overlap_g' %in% names(cd))){
      stop('ploidy_call: no g given and no colData overlap_g; pass g (e.g. fit_overlap_g_pairs())')
    }
    message('ploidy_call: g not given, using colData overlap_g')
    return(list(g = as.numeric(cd$overlap_g), source = 'colData overlap_g'))
  }
  src <- 'argument'
  if(is.list(g)){
    if(!is.null(g[['g']])){
      g <- as.numeric(g[['g']])[1]
      src <- 'fit list ($g)'
    }else if(length(g) && !is.null(names(g)) &&
             all(vapply(g, function(x) is.numeric(x) || (is.list(x) && !is.null(x[['g']])), logical(1)))){
      g <- vapply(g, function(x) if(is.list(x)) as.numeric(x[['g']])[1] else as.numeric(x)[1], numeric(1))
      src <- 'per-group list'
    }else{
      stop('ploidy_call: g must be a number, a per-group named vector, a fit_overlap_g_pairs() result or NULL')
    }
  }
  g <- unlist(g)
  if(!is.null(names(g)) && all(unique(grp) %in% names(g))){
    return(list(g = as.numeric(g[grp]), source = paste(src, 'per group')))
  }
  if(length(g) == 1) return(list(g = rep(as.numeric(g), n), source = src))
  if(length(g) == n) return(list(g = as.numeric(g), source = paste(src, 'per cell')))
  stop('ploidy_call: g must be one number, a vector named by the groups (', paste(unique(grp), collapse = ', '),
       '), one value per cell, or a fit_overlap_g_pairs() result')
}

# F, its identification and the fitted sigmas per group: a number, a per-group named vector, a fit_offset_F() list
# ($F, $identified, $details$sig), a named list of these per group, or NULL (F = 0, identified NA)
resolve_ploidy_F <- function(F, groups){
  one <- function(x){
    if(is.null(x)) return(list(F = 0, identified = NA, sig = NULL, source = 'none (F = 0)'))
    if(is.list(x)){
      sg <- if(is.list(x[['details']]) && !is.null(x[['details']][['sig']])) x[['details']][['sig']] else x[['sig']]
      id <- x[['identified']]
      return(list(F = as.numeric(x[['F']])[1], identified = if(is.null(id)) NA else as.logical(id)[1],
                  sig = sg, source = 'fit list'))
    }
    list(F = as.numeric(x)[1], identified = NA, sig = NULL, source = 'argument')
  }
  per <- if(is.null(F) || (is.list(F) && !is.null(F[['F']])) || (is.numeric(F) && length(F) == 1)){
    rep(list(one(F)), length(groups))
  }else if(!is.null(names(F)) && all(groups %in% names(F))){
    lapply(groups, function(gname) one(F[[gname]]))
  }else{
    stop('ploidy_call: F must be a number, a fit_offset_F() result, a vector or list named by the groups (',
         paste(groups, collapse = ', '), ') or NULL')
  }
  names(per) <- groups
  per
}

#' ploidy_call
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Whole-cell copy-number call for flat single cells, with a user-selectable prior on the copy-number lattice
#' (1.8.0). \strong{Report-only}: it adds columns but never changes \code{hmm_cn}, \code{corr.ploidy},
#' \code{copy} or any other existing column. It uses the overlap model with an offset F of the older overlap HMM
#' estimate, not the default block model, and is not part of the default pipeline.
#'
#' Per cell, the whole-cell overlap rate r = sum C / sum E (\code{cell_overlap_summary}, computed if colData
#' \code{wc_r} is missing) gives K = 1/(1 - r/g) overlap copies and the DNA content v = K - N F, with N cells per
#' well and offset F per cell (the model is C/E = g (k + N F - 1)/(k + N F)).
#'
#' \strong{Per-cell F} (1.9.0): with \code{F = "cell"}, each cell uses its own offset, colData \code{F_cell} from
#' \code{cell_offset_F} (or \code{ploidy_correction} / \code{overlap_hmm} with \code{F = "cell"}), so v = K - N
#' F_cell. Cells whose \code{F_reliable} is FALSE or NA (F_cell above \code{F_max} of \code{cell_offset_F}, or no
#' estimate) are gated as \code{"F_unreliable"} with any prior, \code{"none"} included; their DNA content is still
#' reported (NA when F_cell is NA). The group gate \code{"F_unidentified"} does not apply, and
#' \code{params$by_group$F} is the group median of F_cell (used for the reachability table). F_cell is measured on
#' the same overlap counts as \code{wc_r}: v = k* + (K_wc - K_m), with k* = \code{F_modal_state} and K_m the
#' overlap copies of the modal bins. For a cell whose usable bins all share the modal state, \code{dna_content}
#' therefore equals \code{F_modal_state} exactly. \code{ploidy_z} and the posterior then reflect only the
#' window's choice of k*, so "between" and "out_of_model" cannot catch an offset problem; only
#' \code{"F_unreliable"} does.
#'
#' \strong{Gates}, in this order (the first that applies sets \code{ploidy_class}):
#' \enumerate{
#'   \item \code{"multi"}: \code{cells_per_well} != 1 (or NA);
#'   \item \code{"shallow"}: fewer than \code{min_fragments} fragments (colData \code{overlap_fragments}, else the
#'     sum of \code{overlap_N} over the autosomal HMM bins);
#'   \item \code{"qc_fail"}: colData \code{qc_col} is "fail";
#'   \item \code{"S"}: colData \code{s_col} is TRUE;
#'   \item \code{"F_unreliable"} (only with \code{F = "cell"}, and with any prior): colData \code{F_reliable} is
#'     FALSE or NA;
#'   \item \code{"F_unidentified"} (only when \code{ploidy_prior != "none"}, and not with \code{F = "cell"}): F
#'     flagged as not identified (\code{identified} FALSE in the \code{fit_offset_F} result), non-finite, or
#'     |F| >= \code{max_F};
#'   \item \code{"no_estimate"}: no finite r, g or v (e.g. no bin with a finite expectation);
#'   \item \code{"above_range"}: r/g >= \code{above_rg} (K infinite included) or v >= \code{above_v};
#'   \item \code{"below_range"}: v < \code{below_v};
#'   \item \code{"nonflat"}: \code{flat_share} < \code{flat_min} or NA.
#' }
#' NA in \code{s_col} or \code{qc_col} counts as not flagged; a missing column is skipped with a message.
#'
#' \strong{Posterior} (cells passing every gate, "eligible"): over \code{states}, log r ~ N(mu_k, sd_k) with
#' mu_k = log g + log((k + F - 1)/(k + F)), sd_k = sqrt(sig_k^2 + 1/C), sig_k = sig_G1 for k <= 2, sig_G2 for
#' k >= 4 and linear in between (both floored at \code{sigma_floor}), and prior weights w_k:
#' \code{prior_weight} on \{2, 4, 8\} (\code{"248"}) or on every even state (\code{"even"}), 1 elsewhere. Classes:
#' \code{"between"} if the top posterior is below \code{post_min}; \code{"non_lattice"} if the argmax state is not
#' a preferred state (a QC signal: contamination, a doublet or a missed S cell; never a copy number);
#' \code{"out_of_model"} if |z| > \code{max_z}; otherwise the state, which is also \code{ploidy_call}.
#' With \code{"none"} all weights are 1 and nothing is called: eligible cells get \code{"continuous"}, and the
#' posterior, argmax and z are still reported.
#'
#' \strong{Sample gate} (per group, when \code{sample_gate = TRUE} and the prior is on), over the eligible cells:
#' the prior is switched off when there are fewer than \code{gate_min_cells} of them, more than
#' \code{gate_max_between} are "between", a density mode of v (bandwidth \code{gate_bw}, height >= 0.2 x the
#' highest) lies within \code{gate_tol} of an odd state (3 for "248"; 3, 5, 7, 9 for "even"), or no mode lies
#' within \code{gate_tol} of 2 and none of 4. The group's eligible cells then get \code{"prior_off"} and no call;
#' their DNA content and its interval are still reported, and their \code{ploidy_posterior}, \code{ploidy_argmax}
#' and \code{ploidy_z} are those under flat weights (as with \code{"none"}). The gate itself (its "between" share)
#' uses the classes under the chosen prior.
#'
#' \strong{Interval}: \code{dna_content_lo}/\code{_hi} = v -/+ 1.96 K (K - 1) sd_k, the 95\% delta-method interval
#' from dK/dlog r = K (K - 1), with sd_k = sqrt(sig_k^2 + 1/C) at the argmax state (\code{ploidy_argmax} for
#' eligible cells; the argmax under flat weights for gated cells). It does not include the uncertainty of g
#' or F (with \code{F = "cell"}, nor that of F_cell). NA where K is not finite.
#'
#' A non-finite F (e.g. a \code{fit_offset_F} result with reason "too_few_cells" or "insufficient_G2") is replaced
#' by F = 0 with a warning, so \code{dna_content} is K for that group; with a prior its cells are
#' \code{"F_unidentified"}, and no reachability table is stored for it.
#'
#' With a prior and the other settings at their defaults, only 2, 3 (as "non_lattice") and 4 can be called
#' confidently: 6 and 8 never reach a posterior of 0.9 (see \code{ploidy_reachability}, stored with every run).
#' The prior was not validated on held-out data, hence the default \code{"none"}.
#'
#' @param sbird_sce songbird object with the overlap assays (\code{overlap_N}, \code{overlap_C},
#'   \code{overlap_E_panel}, \code{segmented}), e.g. after \code{ploidy_correction(method = "overlap")}
#' @param ploidy_prior \code{"none"} (no call, default), \code{"248"} (weight on 2, 4 and 8) or \code{"even"}
#'   (weight on every even state)
#' @param g calibration factor (> 0): a number, a vector named by the groups, the list from
#'   \code{fit_overlap_g_pairs} (its \code{g}), or NULL to use colData \code{overlap_g} (with a message). A
#'   non-positive g is an error; an NA g gives \code{"no_estimate"}.
#' @param F offset in copies per cell: a number, the list from \code{fit_offset_F} (its \code{F},
#'   \code{identified} and, when \code{sigma} is NULL, \code{details$sig}), a vector or list named by the groups,
#'   NULL (F = 0, identification unknown), or \code{"cell"}: colData \code{F_cell} per cell (from
#'   \code{cell_offset_F}), with the gate \code{"F_unreliable"} on colData \code{F_reliable} (when that column is
#'   missing, a finite F_cell <= F_max counts as reliable, with a message; F_max is
#'   \code{metadata()$cell_offset_F$F_max}, else 0.6). A non-finite group F is replaced by 0 with a warning; with
#'   \code{"cell"}, a non-finite F_cell gives an NA DNA content and the gate \code{"F_unreliable"}. With
#'   \code{"cell"}, the DNA content is close to \code{F_modal_state} by construction (see Per-cell F)
#' @param sigma \code{c(sig_G1, sig_G2)}, the per-cell spread of log r beyond Poisson at 2 and at 4 copies (log-rate
#'   units), floored at \code{sigma_floor}; NULL takes them from the \code{fit_offset_F} result
#'   (\code{details$sig}, the values named "2" and "4", else the first two), else
#'   \code{c(sigma_floor, sigma_floor)}
#' @param cells_per_well cells per well: a number, one value per cell, or a colData column name (default 1). With
#'   \code{F = "cell"}, colData \code{F_cells_per_well} (the N of F_cell = o / N) is the default when present (with
#'   a message), and a \code{cells_per_well} that differs from it gives a warning
#' @param group NULL (all cells together) or a colData column (experiment or sample): g, F, sigma and the sample
#'   gate are per group
#' @param states copy-number states of the posterior
#' @param prior_weight prior weight w of the preferred states
#' @param sigma_floor lower bound of sig_G1 and sig_G2
#' @param post_min minimum posterior for a call
#' @param max_z maximum |z| at the argmax state
#' @param min_fragments minimum number of fragments in the HMM bins
#' @param flat_min minimum \code{flat_share}
#' @param above_rg,above_v upper limits of r/g and v
#' @param below_v lower limit of v
#' @param max_F maximum |F|
#' @param s_col colData column with the S-phase flag (TRUE = S), or NULL
#' @param qc_col colData column with the QC class ("fail" is gated), or NULL
#' @param sample_gate apply the per-group sample gate
#' @param gate_min_cells,gate_max_between,gate_bw,gate_tol sample-gate settings (see above)
#'
#' @return the songbird object with colData \code{dna_content} (v = K - N F, with F_cell per cell for
#'   \code{F = "cell"}), \code{dna_content_lo}, \code{dna_content_hi}, \code{ploidy_class} (a gate above, a
#'   posterior class, or the called state), \code{ploidy_call} (integer; NA unless a confident lattice call with
#'   the prior applied),
#'   \code{ploidy_posterior}, \code{ploidy_argmax}, \code{ploidy_z} (NA for gated cells), \code{ploidy_prior}
#'   (the option used) and \code{prior_applied} (logical), plus the \code{cell_overlap_summary} columns when they
#'   were missing (existing columns are kept). \code{S4Vectors::metadata(sbird_sce)$ploidy_prior} holds a list:
#'   \code{gate} (data.frame per group: \code{group}, \code{n_eligible}, \code{between_share}, \code{v_modes},
#'   \code{gate_ok}, \code{reason}), \code{reachability} (\code{ploidy_reachability} per group at the group's g,
#'   F, sigma and median C of eligible cells, with the gate settings of this run), \code{max_posterior} (per
#'   group and state, the highest posterior reachable at those settings) and \code{params} (settings, and g, F,
#'   \code{F_fallback}, identification and sigma per group in \code{params$by_group}; with \code{F = "cell"},
#'   \code{F} is the group median of F_cell and \code{F_source} is "cell (colData F_cell)").
#' @export
ploidy_call <- function(sbird_sce, ploidy_prior = c('none', '248', 'even'), g = NULL, F = NULL, sigma = NULL,
                        cells_per_well = 1, group = NULL, states = 1:10, prior_weight = 10, sigma_floor = 0.03,
                        post_min = 0.9, max_z = 3, min_fragments = 3e5, flat_min = 0.9, above_rg = 0.99,
                        above_v = 9, below_v = 1.5, max_F = 1, s_col = 's_phase', qc_col = 'qc_class',
                        sample_gate = TRUE, gate_min_cells = 10L, gate_max_between = 0.2, gate_bw = 0.15,
                        gate_tol = 0.4){
  songbird_deprecated('ploidy_call', 'ploidy_correction() (default method "block")')
  # .ploidy_call() tests missing(cells_per_well) (F = "cell": colData F_cells_per_well is then the default), and
  # missing() does not see through an argument forwarded from a formal with a default, so cells_per_well is
  # forwarded only when it was given
  if(missing(cells_per_well)){
    .ploidy_call(sbird_sce = sbird_sce, ploidy_prior = ploidy_prior, g = g, F = F, sigma = sigma, group = group,
                 states = states, prior_weight = prior_weight, sigma_floor = sigma_floor, post_min = post_min,
                 max_z = max_z, min_fragments = min_fragments, flat_min = flat_min, above_rg = above_rg,
                 above_v = above_v, below_v = below_v, max_F = max_F, s_col = s_col, qc_col = qc_col,
                 sample_gate = sample_gate, gate_min_cells = gate_min_cells, gate_max_between = gate_max_between,
                 gate_bw = gate_bw, gate_tol = gate_tol)
  }else{
    .ploidy_call(sbird_sce = sbird_sce, ploidy_prior = ploidy_prior, g = g, F = F, sigma = sigma,
                 cells_per_well = cells_per_well, group = group, states = states, prior_weight = prior_weight,
                 sigma_floor = sigma_floor, post_min = post_min, max_z = max_z, min_fragments = min_fragments,
                 flat_min = flat_min, above_rg = above_rg, above_v = above_v, below_v = below_v, max_F = max_F,
                 s_col = s_col, qc_col = qc_col, sample_gate = sample_gate, gate_min_cells = gate_min_cells,
                 gate_max_between = gate_max_between, gate_bw = gate_bw, gate_tol = gate_tol)
  }
}

# Internal copy of ploidy_call() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.ploidy_call <- function(sbird_sce, ploidy_prior = c('none', '248', 'even'), g = NULL, F = NULL, sigma = NULL,
                        cells_per_well = 1, group = NULL, states = 1:10, prior_weight = 10, sigma_floor = 0.03,
                        post_min = 0.9, max_z = 3, min_fragments = 3e5, flat_min = 0.9, above_rg = 0.99,
                        above_v = 9, below_v = 1.5, max_F = 1, s_col = 's_phase', qc_col = 'qc_class',
                        sample_gate = TRUE, gate_min_cells = 10L, gate_max_between = 0.2, gate_bw = 0.15,
                        gate_tol = 0.4){
  ploidy_prior <- match.arg(ploidy_prior)
  n <- ncol(sbird_sce)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!is.null(group) && !(group %in% names(cd))) stop('ploidy_call: group column ', group, ' not in colData')
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])
  grp[is.na(grp)] <- 'NA'
  groups <- unique(grp)

  # g, F, identification and sigma
  gr <- resolve_ploidy_g(sbird_sce, g, grp)
  g_cell <- gr$g
  if(any(is.finite(g_cell) & g_cell <= 0)){
    stop('ploidy_call: g must be positive (got ', paste(unique(signif(g_cell[is.finite(g_cell) & g_cell <= 0], 4)),
                                                        collapse = ', '), ')')
  }
  # F = "cell" (1.9.0): the per-cell F of cell_offset_F (colData F_cell), gated by F_reliable
  F_by_cell <- is.character(F) && length(F) == 1 && identical(F, 'cell')
  if(F_by_cell){
    if(!('F_cell' %in% names(cd))){
      stop('ploidy_call: F = "cell" needs colData F_cell (cell_offset_F, or ploidy_correction / overlap_hmm with ',
           'F = "cell")')
    }
    F_percell <- as.numeric(cd$F_cell)
    if('F_reliable' %in% names(cd)){
      F_rel <- as.logical(cd$F_reliable)
    }else{
      # the rule of cell_offset_F (1.9.0): F_cell above F_max is unreliable
      Fm <- S4Vectors::metadata(sbird_sce)$cell_offset_F$F_max
      if(!(is.numeric(Fm) && length(Fm) == 1 && is.finite(Fm))) Fm <- 0.6
      message('ploidy_call: colData F_reliable not found; cells with a finite F_cell <= ', Fm, ' count as reliable')
      F_rel <- is.finite(F_percell) & F_percell <= Fm
    }
    # F_cell = o / N is in the units of the N used by cell_offset_F (colData F_cells_per_well, 1.9.0)
    if('F_cells_per_well' %in% names(cd) && missing(cells_per_well)){
      message('ploidy_call: cells_per_well is colData F_cells_per_well (the N of F_cell)')
      cells_per_well <- 'F_cells_per_well'
    }
    Fl <- lapply(groups, function(gname){
      list(F = stats::median(F_percell[grp == gname], na.rm = TRUE), identified = NA, sig = NULL,
           source = 'cell (colData F_cell)')
    })
    names(Fl) <- groups
  }else{
    Fl <- resolve_ploidy_F(F, groups)
  }
  # a non-finite F (e.g. a fit_offset_F result with reason too_few_cells or insufficient_G2): F = 0 is used for v,
  # with a warning; with a prior these groups stay F_unidentified. Not for F = "cell": there the group F (the
  # median F_cell) is only reported, and cells without a reliable F_cell are F_unreliable.
  F_fb <- vapply(Fl, function(x) !is.finite(x$F), logical(1)) & !F_by_cell
  if(any(F_fb)){
    warning('ploidy_call: F is not finite for group(s) ', paste(groups[F_fb], collapse = ', '),
            '; F = 0 is used, so dna_content is K', if(ploidy_prior != 'none') ' and these cells are F_unidentified',
            call. = FALSE)
    for(q in which(F_fb)){
      Fl[[q]]$F <- 0
      Fl[[q]]$source <- paste0(Fl[[q]]$source, ' (F not finite: F = 0 used)')
    }
  }
  by_group <- data.frame(group = groups, stringsAsFactors = FALSE)
  by_group$g <- vapply(groups, function(gname) stats::median(g_cell[grp == gname], na.rm = TRUE), numeric(1))
  by_group$F <- vapply(Fl, function(x) x$F, numeric(1))
  by_group$F_fallback <- unname(F_fb)
  by_group$F_identified <- vapply(Fl, function(x) as.logical(x$identified), logical(1))
  # sig_G1, sig_G2: the values named '2' and '4' (fit_offset_F names details$sig by its states), else the first two
  sig_of <- function(x){
    s <- if(!is.null(sigma)) sigma else x$sig
    nm <- names(s)
    s <- as.numeric(s)
    if(!is.null(nm) && all(c('2', '4') %in% nm)) s <- s[match(c('2', '4'), nm)]
    if(!length(s)) s <- c(NA_real_, NA_real_)
    if(length(s) == 1) s <- c(s, s)
    fl <- function(v) if(is.finite(v)) max(v, sigma_floor) else sigma_floor
    c(fl(s[1]), fl(s[2]))
  }
  sg <- t(vapply(Fl, sig_of, numeric(2)))
  by_group$sig_G1 <- sg[, 1]
  by_group$sig_G2 <- sg[, 2]
  by_group$g_source <- gr$source
  by_group$F_source <- vapply(Fl, function(x) x$source, character(1))
  by_group$sigma_source <- if(!is.null(sigma)) 'argument' else
    vapply(Fl, function(x) if(length(x$sig)) 'fit list' else 'sigma_floor', character(1))
  gi <- match(grp, groups)
  F_cell <- if(F_by_cell) F_percell else by_group$F[gi]
  F_id <- by_group$F_identified[gi]
  F_fb_cell <- by_group$F_fallback[gi]
  sig1 <- by_group$sig_G1[gi]; sig2 <- by_group$sig_G2[gi]
  N <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')
  if(F_by_cell && 'F_cells_per_well' %in% names(cd) && (n_diff <- cpw_mismatch(N, cd$F_cells_per_well)) > 0){
    warning('ploidy_call: cells_per_well differs from colData F_cells_per_well (the N of F_cell) in ', n_diff,
            ' cell(s); v = K - N F_cell then mixes per-cell and per-well units', call. = FALSE)
  }

  # whole-cell values: from cell_overlap_summary() when missing (only columns not yet in colData are added)
  if(!all(c('wc_r', 'wc_C', 'flat_share') %in% names(cd))){
    tmp <- .cell_overlap_summary(sbird_sce, g = g_cell, F = ifelse(is.finite(F_cell), F_cell, 0),
                                cells_per_well = N, group = group)
    for(nm in setdiff(names(SummarizedExperiment::colData(tmp)), names(cd))){
      sbird_sce[[nm]] <- tmp[[nm]]
    }
    cd <- SummarizedExperiment::colData(sbird_sce)
  }
  r <- as.numeric(cd$wc_r); Cn <- as.numeric(cd$wc_C); fs <- as.numeric(cd$flat_share)
  rg <- r / g_cell
  K <- ifelse(is.finite(rg) & rg < 1, 1 / (1 - rg), ifelse(is.finite(rg), Inf, NA_real_))
  v <- K - N * F_cell
  frags <- if('overlap_fragments' %in% names(cd)){
    as.numeric(cd$overlap_fragments)
  }else{
    idx <- hmm_rows(sbird_sce)
    unname(colSums(as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE]), na.rm = TRUE))
  }
  col_flag <- function(col, value, what){
    if(is.null(col)) return(rep(FALSE, n))
    if(!(col %in% names(cd))){
      message('ploidy_call: colData column ', col, ' not found; the ', what, ' gate is skipped')
      return(rep(FALSE, n))
    }
    cd[[col]] %in% value
  }
  s_flag <- col_flag(s_col, TRUE, 'S')
  qc_fail <- col_flag(qc_col, 'fail', 'qc_fail')

  # gates, in order: the first that applies sets the class
  cls <- rep(NA_character_, n)
  gate <- function(cond, label){
    i <- is.na(cls) & (cond %in% TRUE)
    cls[i] <<- label
  }
  gate(!(N %in% 1), 'multi')
  gate(!((frags >= min_fragments) %in% TRUE), 'shallow')
  gate(qc_fail, 'qc_fail')
  gate(s_flag, 'S')
  if(F_by_cell){
    # per-cell F: an unreliable or missing F_cell is gated with any prior, 'none' included (1.9.0); the group
    # gate F_unidentified does not apply
    gate(!(F_rel %in% TRUE), 'F_unreliable')
  }else if(ploidy_prior != 'none'){
    gate((F_id %in% FALSE) | F_fb_cell | !is.finite(F_cell) | abs(F_cell) >= max_F, 'F_unidentified')
  }
  gate(is.na(K) | !is.finite(g_cell), 'no_estimate')
  gate(is.infinite(K) | (rg >= above_rg) | (v >= above_v), 'above_range')
  gate(is.na(v), 'no_estimate')
  gate(v < below_v, 'below_range')
  gate(!((fs >= flat_min) %in% TRUE), 'nonflat')
  elig <- is.na(cls)

  # posterior: chosen weights for eligible cells; flat weights for the interval of gated cells
  sig_k <- state_sigma(states, sig1, sig2, sigma_floor)
  w <- prior_weights(states, ploidy_prior, prior_weight)
  pref <- prior_states(states, ploidy_prior)
  cp <- call_posterior(r, Cn, g_cell, N * F_cell, sig_k, w, states)
  cp_flat <- if(ploidy_prior == 'none') cp else call_posterior(r, Cn, g_cell, N * F_cell, sig_k, rep(1, length(states)), states)
  if(ploidy_prior == 'none'){
    post_cls <- ifelse(is.finite(cp$post), 'continuous', 'no_estimate')
  }else{
    post_cls <- ifelse(!is.finite(cp$post), 'no_estimate',
                ifelse(cp$post < post_min, 'between',
                ifelse(!(cp$k %in% pref), 'non_lattice',
                ifelse(abs(cp$z) > max_z, 'out_of_model', as.character(cp$k)))))
  }
  cls[elig] <- post_cls[elig]
  reached <- elig & cls != 'no_estimate'

  # sample gate per group
  applied <- rep(FALSE, n)
  odd <- gate_odd_states(states, ploidy_prior)
  gate_rows <- lapply(groups, function(gname){
    i <- which(reached & grp == gname)
    sgt <- prior_sample_gate(v[i], cls[i], odd, gate_min_cells, gate_max_between, gate_bw, gate_tol)
    if(ploidy_prior == 'none'){
      ok <- NA; reason <- 'ploidy_prior = "none": no call'
    }else if(!sample_gate){
      ok <- TRUE; reason <- 'sample gate not applied (sample_gate = FALSE)'
    }else{
      ok <- sgt$ok; reason <- sgt$reason
    }
    data.frame(group = gname, n_eligible = sgt$n_eligible, between_share = sgt$between_share,
               v_modes = paste(sprintf('%.2f', sgt$v_modes), collapse = ', '), gate_ok = ok, reason = reason,
               stringsAsFactors = FALSE)
  })
  gate_df <- do.call(rbind, gate_rows)
  if(ploidy_prior != 'none'){
    for(gname in groups){
      i <- reached & grp == gname
      if(isTRUE(gate_df$gate_ok[gate_df$group == gname])){
        applied[i] <- TRUE
      }else{
        cls[i] <- 'prior_off'
      }
    }
  }

  # cells of a group whose prior was switched off report the flat-weight posterior, argmax, z and interval
  # (as with 'none'), so that these columns agree with prior_applied = FALSE
  off <- cls %in% 'prior_off'
  use_cp <- elig & !off

  # DNA content interval (delta method): dK/dlog r = K (K - 1), sd of log r at the argmax state
  sd_at <- ifelse(use_cp, cp$sd, cp_flat$sd)
  half <- stats::qnorm(0.975) * K * (K - 1) * sd_at
  okI <- is.finite(K) & is.finite(v) & is.finite(half)

  pcall <- rep(NA_integer_, n)
  num <- grepl('^[0-9]+$', cls) & applied
  pcall[num] <- as.integer(cls[num])

  sbird_sce$dna_content <- v
  sbird_sce$dna_content_lo <- ifelse(okI, v - half, NA_real_)
  sbird_sce$dna_content_hi <- ifelse(okI, v + half, NA_real_)
  sbird_sce$ploidy_class <- cls
  sbird_sce$ploidy_call <- pcall
  sbird_sce$ploidy_posterior <- ifelse(elig, ifelse(off, cp_flat$post, cp$post), NA_real_)
  sbird_sce$ploidy_argmax <- ifelse(elig, ifelse(off, cp_flat$k, cp$k), NA_integer_)
  sbird_sce$ploidy_z <- ifelse(elig, ifelse(off, cp_flat$z, cp$z), NA_real_)
  sbird_sce$ploidy_prior <- rep(ploidy_prior, n)
  sbird_sce$prior_applied <- applied

  # reachability per group, at the group's g, F, sigma and median C of eligible cells (5e4 if none); not for
  # groups without a finite g or with the F = 0 fallback
  rq <- lapply(seq_along(groups), function(q){
    b <- by_group[q, ]
    Cg <- stats::median(Cn[reached & grp == b$group & is.finite(Cn)])
    if(!is.finite(Cg)) Cg <- 5e4
    if(!is.finite(b$g) || b$g <= 0 || !is.finite(b$F) || b$F_fallback) return(NULL)
    rt <- .ploidy_reachability(b$g, b$F, c(b$sig_G1, b$sig_G2), ploidy_prior = ploidy_prior,
                              prior_weight = prior_weight, sigma_floor = sigma_floor, C = Cg, post_min = post_min,
                              states = states, max_z = max_z, below_v = below_v, above_v = above_v,
                              above_rg = above_rg)
    mp <- attr(rt, 'max_posterior')
    list(reach = if(nrow(rt)) data.frame(group = b$group, rt, C = Cg, stringsAsFactors = FALSE) else NULL,
         max_posterior = data.frame(group = b$group, mp, C = Cg, stringsAsFactors = FALSE))
  })
  reach <- do.call(rbind, lapply(rq, function(x) x$reach))
  if(is.null(reach)){
    reach <- data.frame(group = character(0), state = integer(0), v_lo = numeric(0), v_hi = numeric(0),
                        preferred = logical(0), call_lo = numeric(0), call_hi = numeric(0), C = numeric(0))
  }
  maxp <- do.call(rbind, lapply(rq, function(x) x$max_posterior))
  if(is.null(maxp)){
    maxp <- data.frame(group = character(0), state = integer(0), max_posterior = numeric(0), C = numeric(0))
  }

  params <- list(ploidy_prior = ploidy_prior, preferred_states = pref, states = states, prior_weight = prior_weight,
                 sigma_floor = sigma_floor, post_min = post_min, max_z = max_z, min_fragments = min_fragments,
                 flat_min = flat_min, above_rg = above_rg, above_v = above_v, below_v = below_v, max_F = max_F,
                 s_col = s_col, s_col_found = !is.null(s_col) && s_col %in% names(cd),
                 qc_col = qc_col, qc_col_found = !is.null(qc_col) && qc_col %in% names(cd),
                 cells_per_well = if(is.character(cells_per_well) && length(cells_per_well) == 1) cells_per_well else
                   'argument', group = group, sample_gate = sample_gate, gate_min_cells = gate_min_cells,
                 gate_max_between = gate_max_between, gate_bw = gate_bw, gate_tol = gate_tol, gate_odd_states = odd,
                 interval = 'v -/+ 1.96 K (K - 1) sqrt(sig_k^2 + 1/C) at the argmax state (g and F uncertainty not included)',
                 by_group = by_group)
  md <- S4Vectors::metadata(sbird_sce)
  md$ploidy_prior <- list(gate = gate_df, reachability = reach, max_posterior = maxp, params = params)
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}

#' ploidy_reachability
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Confident DNA-content bands of the whole-cell call of \code{ploidy_call}: for each v on \code{v_grid}, a single
#' cell with K = v + F overlap copies (r = g (K - 1)/K, exactly on the model) and \code{C} overlapping pairs gets
#' the posterior of \code{ploidy_call}; v is in the band of state k when k is the argmax with posterior >=
#' \code{post_min} (the posterior band). Bands of non-preferred states
#' (\code{"non_lattice"} in \code{ploidy_call}) are included and marked \code{preferred = FALSE}. Within each band,
#' \code{call_lo}-\code{call_hi} is the part that \code{ploidy_call} actually calls as that state under the
#' frozen rule: preferred state, |z| <= \code{max_z}, \code{below_v} <= v < \code{above_v} and r/g <
#' \code{above_rg} (NA for non-preferred states and for \code{"none"}, which never call). The sample gate is
#' data-dependent and not included. A state without a row is never confident at these settings. With g = 0.965,
#' F = 0.17, \code{"248"} and the other arguments at their defaults (sigma floored at 0.03, C = 5e4, prior
#' weight 10), the posterior band of 2 is v 1.22-2.37
#' (called 1.80-2.27), of 3 (non_lattice) 2.45-3.09 and of 4 3.42-4.42 (all called), while 6 and 8 have none
#' (posterior of 8 at most about 0.79).
#'
#' @param g calibration factor (a number, or the list from \code{fit_overlap_g_pairs})
#' @param F offset in copies (a number, or the list from \code{fit_offset_F})
#' @param sigma \code{c(sig_G1, sig_G2)} in log-rate units (floored at \code{sigma_floor}); a vector named by
#'   states (as \code{fit_offset_F}'s \code{details$sig}) is read at "2" and "4"
#' @param ploidy_prior \code{"248"}, \code{"even"} or \code{"none"} (flat weights)
#' @param prior_weight prior weight of the preferred states
#' @param sigma_floor lower bound of the sigmas
#' @param C number of overlapping pairs of the cell (sets the Poisson part of the spread, 1/C)
#' @param post_min minimum posterior for a confident call
#' @param states copy-number states
#' @param v_grid DNA-content values to evaluate
#' @param max_z maximum |z| of a call (as in \code{ploidy_call})
#' @param below_v,above_v,above_rg range gates of \code{ploidy_call}: lower limit of v, upper limits of v and r/g
#'
#' @return a data.frame with one row per confident band: \code{state}, \code{v_lo}, \code{v_hi},
#'   \code{preferred} (the state carries the prior weight), \code{call_lo} and \code{call_hi} (the called part).
#'   Attribute \code{"max_posterior"}: a data.frame with the highest posterior each state reaches on the grid.
#' @export
ploidy_reachability <- function(g, F = 0, sigma = c(0.03, 0.03), ploidy_prior = c('248', 'even', 'none'),
                                prior_weight = 10, sigma_floor = 0.03, C = 5e4, post_min = 0.9, states = 1:10,
                                v_grid = seq(1, 11, by = 0.01), max_z = 3, below_v = 1.5, above_v = 9,
                                above_rg = 0.99){
  songbird_deprecated('ploidy_reachability', 'ploidy_correction() (default method "block")')
  .ploidy_reachability(g = g, F = F, sigma = sigma, ploidy_prior = ploidy_prior, prior_weight = prior_weight,
                       sigma_floor = sigma_floor, C = C, post_min = post_min, states = states, v_grid = v_grid,
                       max_z = max_z, below_v = below_v, above_v = above_v, above_rg = above_rg)
}

# Internal copy of ploidy_reachability() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.ploidy_reachability <- function(g, F = 0, sigma = c(0.03, 0.03), ploidy_prior = c('248', 'even', 'none'),
                                prior_weight = 10, sigma_floor = 0.03, C = 5e4, post_min = 0.9, states = 1:10,
                                v_grid = seq(1, 11, by = 0.01), max_z = 3, below_v = 1.5, above_v = 9,
                                above_rg = 0.99){
  ploidy_prior <- match.arg(ploidy_prior)
  if(is.list(g)) g <- g[['g']]
  if(is.list(F)) F <- F[['F']]
  g <- as.numeric(g)[1]; F <- as.numeric(F)[1]
  if(!is.finite(g) || g <= 0 || !is.finite(F)) stop('ploidy_reachability: g must be positive and F finite')
  nm <- names(sigma)
  sigma <- as.numeric(sigma)
  if(!is.null(nm) && all(c('2', '4') %in% nm)) sigma <- sigma[match(c('2', '4'), nm)]
  sigma <- rep_len(sigma, 2)
  K <- v_grid + F
  ok <- is.finite(K) & K > 1
  vv <- v_grid[ok]; K <- K[ok]
  sig_k <- state_sigma(states, sigma[1], sigma[2], sigma_floor)
  w <- prior_weights(states, ploidy_prior, prior_weight)
  pref <- prior_states(states, ploidy_prior)
  rg <- (K - 1) / K
  cp <- call_posterior(g * rg, rep(C, length(K)), g, F, sig_k[rep(1, length(K)), , drop = FALSE], w, states)
  conf <- is.finite(cp$post) & cp$post >= post_min
  st <- ifelse(conf, cp$k, -1L)
  # grid points that ploidy_call calls as their state: confident, preferred, |z| <= max_z and inside the range gates
  called <- conf & cp$k %in% pref & abs(cp$z) <= max_z & vv >= below_v & vv < above_v & rg < above_rg
  rl <- rle(st)
  ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1
  keep <- rl$values >= 0
  out <- data.frame(state = as.integer(rl$values[keep]), v_lo = vv[starts[keep]], v_hi = vv[ends[keep]],
                    stringsAsFactors = FALSE)
  out$preferred <- out$state %in% pref
  # within one band the argmax is fixed and z is monotone in v, so the called points form one interval
  cb <- lapply(which(keep), function(b){
    i <- starts[b]:ends[b]
    vc <- vv[i][called[i]]
    if(length(vc)) range(vc) else c(NA_real_, NA_real_)
  })
  out$call_lo <- vapply(cb, function(x) x[1], numeric(1))
  out$call_hi <- vapply(cb, function(x) x[2], numeric(1))
  attr(out, 'max_posterior') <- data.frame(state = states,
                                           max_posterior = if(length(K)) apply(cp$P, 2, max, na.rm = TRUE) else NA_real_)
  out
}
