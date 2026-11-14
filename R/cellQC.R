# Per-cell QC score of 1.8.0 (module 3): plate contamination (module 1), S phase (module 2) and library size,
# combined into one class per cell with its reasons. Ported from the preset flags of the 2026-11 plate QC
# prototype (p6_plate_qc.R L100-106) and the contamination-in-copies conversion of p9_contam_F.R (L18).

# names of the checks, in the order they are reported, and whether each one fails the cell (else it warns)
QC_CHECKS <- c(contam_local = TRUE, contam_noindex = TRUE, hopping_high = FALSE, low_library = FALSE,
               S_phase = FALSE)

#' cell_qc_score
#'
#' Combines the per-well contamination shares, the S-phase call and the library size into one QC class per
#' cell. Five checks, with the preset thresholds of the 2026-11 plate QC (chip 139571A, where they caught 435 of
#' 500 wells of a flooded positive control; untested on chips with free Tn5 only):
#' \tabular{lll}{
#'   check \tab rule \tab class \cr
#'   \code{contam_local} \tab \code{contam_local > local_max} and \code{contam_z_local > z_min}: exchange with
#'     nearby wells of the same row or column \tab fail \cr
#'   \code{contam_noindex} \tab \code{contam_noindex > noindex_max} and \code{contam_z_noindex > z_min}:
#'     exchange with diagonal neighbours, which share no index (liquid exchange) \tab fail \cr
#'   \code{hopping_high} \tab \code{contam_line > line_max} (hopping floor + local exchange), in cells that are
#'     not \code{low_library}: the hopping share rises as the library shrinks, so a small library is reported
#'     once, as \code{low_library} \tab warn \cr
#'   \code{low_library} \tab fewer than \code{min_fragments} fragments: \code{overlap_fragments}, or
#'     \code{contam_n} where \code{overlap_fragments} is missing or NA. Contamination shares are unreliable
#'     there \tab warn \cr
#'   \code{S_phase} \tab \code{s_phase} is TRUE (only if \code{use_s_phase}); a cell state, not a quality
#'     defect \tab warn \cr
#' }
#' A check is not assessed when one of its inputs is missing (column absent, or NA in that cell). It is then
#' not counted, and \code{qc_flags} records a marker instead: \code{contamination_not_assessed} (none of the
#' three contamination checks could be made), or else \code{contam_local_not_assessed},
#' \code{contam_noindex_not_assessed} or \code{hopping_not_assessed} for single checks;
#' \code{library_not_assessed}; and \code{S_not_assessed} (only if \code{use_s_phase}).
#'
#' \code{qc_contam_copies} is the contamination in copies, k / (1 - f)^2 - k (about 2 f k): the rise in the
#' cell's overlap copies K caused by a share f of foreign molecules, on the same scale as K and the offset F.
#' f = \code{contam_total}, or \code{contam_line + contam_noindex} where \code{contam_total} is NA, each part
#' clipped at 0 (as in the prototype); a negative f counts as 0. Twin shares see only exchange after
#' amplification, so f and these copies are lower bounds.
#'
#' \code{qc_pass} (\code{overlap_qc}) and all other existing columns are left unchanged.
#'
#' @param sbird_sce songbird object. Uses colData \code{contam_line}, \code{contam_local},
#'   \code{contam_z_local}, \code{contam_noindex}, \code{contam_z_noindex}, \code{contam_total} and
#'   \code{contam_n} (chip contamination fit), \code{s_phase} (S-phase scorer), \code{overlap_fragments}
#'   (\code{overlap_hmm}), and \code{wc_K} (\code{cell_overlap_summary}) or \code{hmm_ploidy} for k. Missing
#'   columns mean "not assessed".
#' @param line_max maximum line exchange share (hopping floor + local exchange) of the well's fragments
#' @param local_max maximum local-exchange share
#' @param noindex_max maximum no-index (diagonal) exchange share
#' @param z_min minimum z-score for the local and no-index checks
#' @param min_fragments minimum number of fragments
#' @param use_s_phase include the S-phase check
#' @param k own copy number of each cell for \code{qc_contam_copies}: NULL uses round(\code{wc_K}) where
#'   \code{wc_K} is finite, NA where it is Inf (above range), and round(\code{hmm_ploidy}) where \code{wc_K} is
#'   NA or missing; or a number, one value per cell, or the name of a colData column (used as given). A name
#'   that is not a colData column is an error.
#'
#' @return the songbird object with colData \code{qc_contam_copies}, \code{qc_flags} (the triggered checks,
#'   then the not-assessed markers, joined by ";"; "" when there are none), \code{qc_score} (number of
#'   triggered checks; 0 = clean) and \code{qc_class} ("fail" if a fail check is triggered, else "warn" if a
#'   warn check is, else "pass"; NA when no check could be assessed). The thresholds are recorded in
#'   \code{metadata(sbird_sce)$cell_qc_score}.
#' @export
cell_qc_score <- function(sbird_sce, line_max = 0.03, local_max = 0.02, noindex_max = 0.005, z_min = 3,
                          min_fragments = 3e5, use_s_phase = TRUE, k = NULL){
  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)
  num <- function(nm) if(nm %in% names(cd)) suppressWarnings(as.numeric(cd[[nm]])) else rep(NA_real_, n)

  local <- num('contam_local'); z_local <- num('contam_z_local')
  noidx <- num('contam_noindex'); z_noidx <- num('contam_z_noindex')
  line <- num('contam_line')
  frags <- num('overlap_fragments')
  frags[is.na(frags)] <- num('contam_n')[is.na(frags)]
  s_ph <- if('s_phase' %in% names(cd)) as.logical(cd$s_phase) else rep(NA, n)

  # assessed = all inputs of the check are present
  assessed <- cbind(contam_local = !is.na(local) & !is.na(z_local),
                    contam_noindex = !is.na(noidx) & !is.na(z_noidx),
                    hopping_high = !is.na(line),
                    low_library = !is.na(frags),
                    S_phase = if(use_s_phase) !is.na(s_ph) else rep(FALSE, n))
  low <- assessed[, 'low_library'] & frags < min_fragments
  hits <- cbind(contam_local = assessed[, 'contam_local'] & local > local_max & z_local > z_min,
                contam_noindex = assessed[, 'contam_noindex'] & noidx > noindex_max & z_noidx > z_min,
                hopping_high = assessed[, 'hopping_high'] & line > line_max & !low,
                low_library = low,
                S_phase = assessed[, 'S_phase'] & s_ph %in% TRUE)
  hits[is.na(hits)] <- FALSE
  is_fail <- QC_CHECKS[colnames(hits)]

  # not-assessed markers (not counted in the score)
  none_contam <- rowSums(assessed[, c('contam_local', 'contam_noindex', 'hopping_high'), drop = FALSE]) == 0
  marks <- cbind(contamination_not_assessed = none_contam,
                 contam_local_not_assessed = !assessed[, 'contam_local'] & !none_contam,
                 contam_noindex_not_assessed = !assessed[, 'contam_noindex'] & !none_contam,
                 hopping_not_assessed = !assessed[, 'hopping_high'] & !none_contam,
                 library_not_assessed = !assessed[, 'low_library'],
                 S_not_assessed = if(use_s_phase) !assessed[, 'S_phase'] else rep(FALSE, n))
  flags <- vapply(seq_len(n), function(j){
    paste(c(colnames(hits)[hits[j, ]], colnames(marks)[marks[j, ]]), collapse = ';')
  }, character(1))

  score <- as.integer(rowSums(hits))
  cls <- ifelse(rowSums(hits[, is_fail, drop = FALSE]) > 0, 'fail',
                ifelse(rowSums(hits[, !is_fail, drop = FALSE]) > 0, 'warn', 'pass'))
  cls[rowSums(assessed) == 0] <- NA_character_

  # contamination in copies at the cell's own copy number k (p9_contam_F.R: k / (1 - max(f, 0))^2 - k)
  # fallback where contam_total is NA: each part clipped at 0, as in p9_contam_F.R L21 (Fc_v3_obs); module 1's
  # contam_line is already >= 0 (contam_hop >= 0, contam_local clipped), contam_noindex is not clipped there
  f <- num('contam_total')
  alt <- pmax(line, 0) + pmax(noidx, 0)
  f[is.na(f)] <- alt[is.na(f)]
  f <- pmax(f, 0)
  f[!is.finite(f) | f >= 1] <- NA_real_
  if(is.null(k)){
    wk <- num('wc_K')
    kk <- ifelse(is.finite(wk), round(wk), NA_real_)
    fill <- is.na(wk)                          # wc_K missing or NA; Inf (above range) stays NA
    kk[fill] <- round(num('hmm_ploidy'))[fill]
  }else{
    if(is.character(k) && length(k) == 1 && !k %in% names(cd)){
      stop('cell_qc_score: k = "', k, '" is not a colData column; give a number, one per cell, or a column name')
    }
    if(!is.numeric(k) && !(is.character(k) && length(k) == 1)){
      stop('cell_qc_score: k must be a number, one number per cell, or the name of a colData column')
    }
    kk <- per_cell(sbird_sce, k, 'k')
  }
  kk[!is.finite(kk) | kk <= 0] <- NA_real_

  sbird_sce$qc_contam_copies <- kk / (1 - f)^2 - kk
  sbird_sce$qc_flags <- flags
  sbird_sce$qc_score <- score
  sbird_sce$qc_class <- unname(cls)
  md <- S4Vectors::metadata(sbird_sce)
  md$cell_qc_score <- list(line_max = line_max, local_max = local_max, noindex_max = noindex_max, z_min = z_min,
                           min_fragments = min_fragments, use_s_phase = use_s_phase,
                           k = if(is.null(k)) 'round(wc_K), else round(hmm_ploidy)' else
                             if(is.character(k) && length(k) == 1) k else 'given')
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
