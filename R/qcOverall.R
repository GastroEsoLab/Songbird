# One QC verdict per cell (1.9.0, design R3): the well checks of cell_qc_score (qc_flags), the readout checks of
# overlap_qc and the offset status of cell_offset_F (F_status), combined with a written precedence. Follows the
# recommendation of report 7.5 (option A): both detailed verdicts (qc_class, qc_pass) stay as they are.

# the checks qc_overall knows, in their default order, with their default class
QC_OVERALL_CHECKS <- c(contam_local = 'fail', contam_noindex = 'fail', above_range = 'fail', hmm_top_state = 'fail',
                       missing_chromosome = 'fail', F_unreliable = 'fail', low_library = 'warn', S_phase = 'warn',
                       hopping_high = 'warn', karyotype = 'warn', depth_vs_hmm = 'warn', adjacency = 'warn',
                       scale_disagreement = 'warn', off_mode = 'warn')

# entries of cell_qc_score's qc_flags: the checks, and its not-assessed markers with the checks each one covers
QC_OVERALL_CELLQC_CHECKS <- c('contam_local', 'contam_noindex', 'hopping_high', 'low_library', 'S_phase')
QC_OVERALL_CELLQC_MARKERS <- list(contamination_not_assessed = c('contam_local', 'contam_noindex', 'hopping_high'),
                                  contam_local_not_assessed = 'contam_local',
                                  contam_noindex_not_assessed = 'contam_noindex',
                                  hopping_not_assessed = 'hopping_high',
                                  library_not_assessed = 'low_library',
                                  S_not_assessed = 'S_phase')

# overlap_qc flag columns and the check each one feeds
QC_OVERALL_OVERLAP_COLS <- c(qc_above_range = 'above_range', qc_top_state = 'hmm_top_state',
                             qc_missing_chromosome = 'missing_chromosome', qc_shallow = 'low_library',
                             qc_karyotype = 'karyotype', qc_depth_vs_hmm = 'depth_vs_hmm', qc_adjacency = 'adjacency')

# all not-assessed markers of qc_overall, in the order they are reported, with the checks each one covers
QC_OVERALL_MARKERS <- c(
  list(cell_qc_not_assessed = QC_OVERALL_CELLQC_CHECKS),
  QC_OVERALL_CELLQC_MARKERS,
  list(overlap_qc_not_assessed = unname(QC_OVERALL_OVERLAP_COLS),
       above_range_not_assessed = 'above_range',
       hmm_top_state_not_assessed = 'hmm_top_state',
       missing_chromosome_not_assessed = 'missing_chromosome',
       karyotype_not_assessed = 'karyotype',
       depth_vs_hmm_not_assessed = 'depth_vs_hmm',
       adjacency_not_assessed = 'adjacency',
       F_not_assessed = 'F_unreliable',
       scale_not_assessed = 'scale_disagreement',
       off_mode_not_assessed = 'off_mode'))

#' qc_overall
#'
#' One QC verdict per cell. Combines the well checks of \code{cell_qc_score} (is the well clean?), the readout
#' checks of \code{overlap_qc} (is the cell's copy-number readout consistent?) and the offset status of
#' \code{cell_offset_F} (is the cell's offset F usable?) with a written precedence:
#' \enumerate{
#'   \item "fail" if any check of \code{fail} fires;
#'   \item else "warn" if any check of \code{warn} fires;
#'   \item else "pass" if at least one check of \code{fail} or \code{warn} could be assessed;
#'   \item else NA (nothing could be assessed).
#' }
#' The detailed verdicts \code{qc_class} (\code{cell_qc_score}) and \code{qc_pass} (\code{overlap_qc}) are left
#' unchanged.
#'
#' Checks, the colData they are read from, and their default class:
#' \tabular{llll}{
#'   check \tab source \tab fires when \tab default \cr
#'   \code{contam_local} \tab \code{cell_qc_score} \tab \code{contam_local} is in \code{qc_flags} (exchange with
#'     nearby wells of the same row or column) \tab fail \cr
#'   \code{contam_noindex} \tab \code{cell_qc_score} \tab \code{contam_noindex} is in \code{qc_flags} (exchange
#'     with diagonal neighbours) \tab fail \cr
#'   \code{above_range} \tab \code{overlap_qc}, \code{ploidy_correction} \tab \code{qc_above_range} is TRUE or
#'     \code{ploidy_source} is "above_range" \tab fail \cr
#'   \code{hmm_top_state} \tab \code{overlap_qc} \tab \code{qc_top_state} is TRUE (more than half of the HMM
#'     bins in the top state) \tab fail \cr
#'   \code{missing_chromosome} \tab \code{overlap_qc} \tab \code{qc_missing_chromosome} is TRUE \tab fail \cr
#'   \code{F_unreliable} \tab \code{cell_offset_F} \tab \code{F_status} is "unreliable" (F_cell > F_max) \tab
#'     fail \cr
#'   \code{low_library} \tab \code{cell_qc_score}, \code{overlap_qc} \tab \code{low_library} is in
#'     \code{qc_flags} or \code{qc_shallow} is TRUE; reported once \tab warn \cr
#'   \code{S_phase} \tab \code{cell_qc_score} \tab \code{S_phase} is in \code{qc_flags} \tab warn \cr
#'   \code{hopping_high} \tab \code{cell_qc_score} \tab \code{hopping_high} is in \code{qc_flags} \tab warn \cr
#'   \code{karyotype} \tab \code{overlap_qc} \tab \code{qc_karyotype} is TRUE \tab warn \cr
#'   \code{depth_vs_hmm} \tab \code{overlap_qc} \tab \code{qc_depth_vs_hmm} is TRUE \tab warn \cr
#'   \code{adjacency} \tab \code{overlap_qc} (\code{adjacency_qc}) \tab \code{qc_adjacency} is TRUE \tab warn \cr
#'   \code{scale_disagreement} \tab \code{cell_excess_A}, \code{ploidy_correction} \tab the two estimates of the
#'     ploidy of the cell, \code{scale_ploidy} and \code{hmm_ploidy}, differ by more than \code{max_scale_diff}
#'     copies \tab warn \cr
#'   \code{off_mode} \tab \code{ploidy_mode_qc} \tab \code{qc_off_mode} is TRUE (the ploidy of the cell is not
#'     near a ploidy that many cells of its group have) \tab warn \cr
#' }
#' \code{off_mode} (1.13.0) is read from \code{qc_off_mode}. It is assessed only on an object on which
#' \code{ploidy_mode_qc} has run; a cell with NA there gets the marker \code{off_mode_not_assessed}. On an
#' object without the column the check is not assessed and not marked.
#' \code{scale_disagreement} (1.12.0) compares two estimates of the ploidy of a cell. \code{hmm_ploidy} is the
#' ploidy of the overlap HMM of \code{ploidy_correction}; it holds a model of the excess of the overlap rate only
#' when that function ran with \code{F = "cell"} (a constant offset F per cell). \code{scale_ploidy}
#' (\code{cell_excess_A}) uses the same overlap counts and the depth levels of the segments, with an excess
#' A / k. When the two differ by about a copy, the scale of the cell is not settled; the check does not say which
#' of the two is right, so it only warns by default. The check is meant for objects from
#' \code{ploidy_correction(F = "cell")}: with the default \code{F = 0} the excess is not in \code{hmm_ploidy},
#' and the check can also fire for cells whose only difference is that excess. It does not read
#' \code{A_status}: in the 2026-11 comparison most cells in which it fired had a \code{scale_ploidy} that
#' \code{cell_excess_A} itself did not give the status "ok". A cell is compared only where \code{hmm_ploidy} is
#' its ploidy (\code{ploidy_source} is "hmm" or absent). The difference is written to colData
#' \code{scale_agreement} (NA where the check is not assessed).
#' A check that is in neither \code{fail} nor \code{warn} is ignored: it is not counted and not reported.
#'
#' \strong{Inputs.} All are optional; \code{qc_overall} only reads colData, so run it after the functions whose
#' results it should use (\code{ploidy_correction}, \code{overlap_qc}, \code{cell_qc_score}, \code{cell_offset_F};
#' their order among themselves does not matter):
#' \itemize{
#'   \item \code{qc_flags} (\code{cell_qc_score}): the ";"-joined fired checks and not-assessed markers. Its
#'     markers are carried over. Entries that are neither are ignored with a warning;
#'   \item \code{qc_top_state}, \code{qc_karyotype}, \code{qc_missing_chromosome}, \code{qc_depth_vs_hmm},
#'     \code{qc_shallow}, \code{qc_above_range} and \code{qc_adjacency} (\code{overlap_qc}). \code{qc_adjacency}
#'     is absent when the adjacency assays are missing and NA where the adjacency line does not hold;
#'   \item \code{ploidy_source} (\code{ploidy_correction(method = "overlap")});
#'   \item \code{F_status} (\code{cell_offset_F}): "ok", "unreliable" or "no_estimate";
#'   \item \code{scale_ploidy} (\code{cell_excess_A}) and \code{hmm_ploidy}
#'     (\code{ploidy_correction(method = "overlap")}).
#' }
#'
#' \strong{Not assessed.} A check is assessed in a cell when at least one of its sources is present there (column
#' present and not NA in that cell); a check with two sources (\code{low_library}, \code{above_range}) fires when
#' either source fires. Checks that cannot be assessed are not counted, and \code{qc_overall_flags} lists a
#' marker after the fired checks instead:
#' \itemize{
#'   \item \code{cell_qc_not_assessed}: \code{qc_flags} is absent or NA (\code{cell_qc_score} has not run);
#'   \item the markers of \code{cell_qc_score} (\code{contamination_not_assessed}, \code{contam_local_not_assessed},
#'     \code{contam_noindex_not_assessed}, \code{hopping_not_assessed}, \code{library_not_assessed},
#'     \code{S_not_assessed}), carried over; \code{library_not_assessed} is dropped where \code{qc_shallow}
#'     assessed the library;
#'   \item \code{overlap_qc_not_assessed}: none of the \code{overlap_qc} columns is present (\code{overlap_qc} has
#'     not run); otherwise one marker per missing check: \code{above_range_not_assessed} (neither
#'     \code{qc_above_range} nor \code{ploidy_source}), \code{hmm_top_state_not_assessed},
#'     \code{missing_chromosome_not_assessed}, \code{karyotype_not_assessed}, \code{depth_vs_hmm_not_assessed},
#'     \code{adjacency_not_assessed};
#'   \item \code{F_not_assessed}: \code{F_status} is absent, NA or "no_estimate". Unlike the
#'     \code{F_unreliable} gate of \code{ploidy_call(F = "cell")}, which also gates cells without an estimate, such
#'     a cell is only marked here;
#'   \item \code{scale_not_assessed}: \code{cell_excess_A} has run on the object (colData \code{scale_ploidy}
#'     is present) and the cell has no \code{scale_ploidy} or no \code{hmm_ploidy} (for example a cell below the
#'     fragment limit of \code{cell_excess_A}), or its \code{ploidy_source} is not "hmm". Like every marker it
#'     makes \code{qc_overall_flags} non-empty without changing the verdict or the score. On an object without \code{scale_ploidy} the check is not
#'     assessed and not marked: \code{cell_excess_A} is optional, and such an object keeps the verdicts and the
#'     flags it had before 1.12.0.
#' }
#' A marker is listed only when one of the checks it covers is in \code{fail} or \code{warn} and is not assessed.
#' With \code{cell_qc_score(use_s_phase = FALSE)} (recorded in its metadata) S phase is not assessed and, as in
#' \code{cell_qc_score}, not marked.
#'
#' \strong{Caveats.}
#' \itemize{
#'   \item \code{karyotype} compares the cell's per-chromosome depth profile with the median profile of its
#'     \code{overlap_qc} group. With \code{group = NULL} that is the whole experiment, so in tumours real
#'     subclones are flagged: run \code{overlap_qc} with \code{group} set to the sample or clone. For that
#'     reason the check only warns by default.
#'   \item \code{S_phase} is a cell state, not a quality defect: an S-phase cell has a replicating genome, so its
#'     depth profile and overlap ploidy sit between G1 and G2. It only warns by default.
#' }
#'
#' @param sbird_sce songbird object (see "Inputs")
#' @param fail checks that fail the cell (names from the table in Details)
#' @param warn checks that make the cell "warn" (names from the table in Details). A name that is not a known check
#'   is an error. A check given in only one of \code{fail} and \code{warn} moves there from the other one's
#'   default (e.g. adding \code{"karyotype"} to the default \code{fail} set, with \code{warn} left at its default,
#'   makes karyotype fail); a check given explicitly in both is an error. At least one check must be given.
#' @param max_scale_diff \code{scale_disagreement} fires when \code{scale_ploidy} and \code{hmm_ploidy} differ by
#'   more than this number of copies
#'
#' @return the songbird object with colData \code{qc_overall} ("fail", "warn" or "pass"; NA when no check could be
#'   assessed), \code{qc_overall_flags} (the fired checks, in the order of \code{c(fail, warn)}, then the
#'   not-assessed markers, joined by ";"; "" when there are none) and \code{qc_overall_score} (integer, the number
#'   of fired checks; markers are not counted) and, when \code{scale_ploidy} and \code{hmm_ploidy} are both
#'   present, \code{scale_agreement} (\code{scale_ploidy - hmm_ploidy}, in copies). The fail and warn sets and
#'   \code{max_scale_diff} are recorded in \code{metadata(sbird_sce)$qc_overall}. \code{qc_class}, \code{qc_pass} and all other existing columns are
#'   left unchanged.
#' @export
qc_overall <- function(sbird_sce,
                       fail = c('contam_local', 'contam_noindex', 'above_range', 'hmm_top_state',
                                'missing_chromosome', 'F_unreliable'),
                       warn = c('low_library', 'S_phase', 'hopping_high', 'karyotype', 'depth_vs_hmm',
                                'adjacency', 'scale_disagreement', 'off_mode'),
                       max_scale_diff = 0.75){
  if(!is.numeric(max_scale_diff) || length(max_scale_diff) != 1 || !is.finite(max_scale_diff) || max_scale_diff <= 0){
    stop('qc_overall: max_scale_diff must be one number > 0')
  }
  # the fail and warn sets (which of them were given is read before either is altered)
  fail_given <- !missing(fail)
  warn_given <- !missing(warn)
  if(is.null(fail)) fail <- character(0)
  if(is.null(warn)) warn <- character(0)
  if(!is.character(fail) || !is.character(warn) || anyNA(fail) || anyNA(warn)){
    stop('qc_overall: fail and warn must be character vectors of check names')
  }
  fail <- unique(fail); warn <- unique(warn)
  bad <- setdiff(c(fail, warn), names(QC_OVERALL_CHECKS))
  if(length(bad)){
    stop('qc_overall: unknown check name(s): ', paste(bad, collapse = ', '), '; known checks: ',
         paste(names(QC_OVERALL_CHECKS), collapse = ', '))
  }
  both <- intersect(fail, warn)
  if(length(both)){
    if(fail_given && !warn_given){
      warn <- setdiff(warn, both)
    }else if(!fail_given && warn_given){
      fail <- setdiff(fail, both)
    }else{
      stop('qc_overall: check(s) given in both fail and warn: ', paste(both, collapse = ', '))
    }
  }
  in_use <- c(fail, warn)
  if(!length(in_use)) stop('qc_overall: no checks given in fail or warn')

  cd <- SummarizedExperiment::colData(sbird_sce)
  n <- ncol(sbird_sce)
  checks <- names(QC_OVERALL_CHECKS)
  lgl <- function(nm) if(nm %in% names(cd)) as.logical(cd[[nm]]) else rep(NA, n)
  chr <- function(nm) if(nm %in% names(cd)) as.character(cd[[nm]]) else rep(NA_character_, n)

  # cell_qc_score: parse qc_flags into the fired checks and the not-assessed markers
  flags_in <- chr('qc_flags')
  has_cq <- !is.na(flags_in)
  known_tok <- c(QC_OVERALL_CELLQC_CHECKS, names(QC_OVERALL_CELLQC_MARKERS))
  tok <- matrix(FALSE, n, length(known_tok), dimnames = list(NULL, known_tok))
  unknown <- character(0)
  for(j in which(has_cq)){
    t_j <- trimws(strsplit(flags_in[j], ';', fixed = TRUE)[[1]])
    t_j <- t_j[nzchar(t_j)]
    tok[j, ] <- known_tok %in% t_j
    unknown <- c(unknown, setdiff(t_j, known_tok))
  }
  if(length(unknown)){
    warning('qc_overall: unknown entries in qc_flags ignored: ', paste(unique(unknown), collapse = ', '))
  }
  # a cell where cell_qc_score could assess nothing (qc_class NA) has none of its checks assessed; S phase is not
  # assessed when cell_qc_score ran with use_s_phase = FALSE
  cq_none <- if('qc_class' %in% names(cd)) is.na(cd$qc_class) else rep(FALSE, n)
  use_s <- !isFALSE(S4Vectors::metadata(sbird_sce)$cell_qc_score$use_s_phase)
  cq_assessed <- vapply(QC_OVERALL_CELLQC_CHECKS, function(ck){
    covering <- names(QC_OVERALL_CELLQC_MARKERS)[vapply(QC_OVERALL_CELLQC_MARKERS, function(m) ck %in% m,
                                                        logical(1))]
    has_cq & !cq_none & rowSums(tok[, covering, drop = FALSE]) == 0 & (ck != 'S_phase' | use_s)
  }, logical(n))
  if(!is.matrix(cq_assessed)) cq_assessed <- matrix(cq_assessed, n, length(QC_OVERALL_CELLQC_CHECKS),
                                                    dimnames = list(NULL, QC_OVERALL_CELLQC_CHECKS))
  cq_fired <- tok[, QC_OVERALL_CELLQC_CHECKS, drop = FALSE] & cq_assessed

  # overlap_qc flags and ploidy_source
  oq <- vapply(names(QC_OVERALL_OVERLAP_COLS), lgl, logical(n))
  if(!is.matrix(oq)) oq <- matrix(oq, n, length(QC_OVERALL_OVERLAP_COLS),
                                  dimnames = list(NULL, names(QC_OVERALL_OVERLAP_COLS)))
  has_oq <- rowSums(!is.na(oq)) > 0
  src <- chr('ploidy_source')

  # cell_offset_F
  f_status <- chr('F_status')
  f_assessed <- f_status %in% c('ok', 'unreliable')

  # the two estimates of the ploidy (1.12.0): excess A / k (cell_excess_A) against the offset F (ploidy_correction)
  num <- function(nm){
    if(!(nm %in% names(cd))) return(rep(NA_real_, n))
    x <- cd[[nm]]
    if(is.factor(x)) x <- as.character(x)                  # as.numeric of a factor gives the level codes
    if(!is.numeric(x) && !is.character(x)) stop('qc_overall: colData ', nm, ' must be numeric')
    suppressWarnings(as.numeric(x))
  }
  has_scale <- 'scale_ploidy' %in% names(cd)
  scale_diff <- num('scale_ploidy') - num('hmm_ploidy')
  # hmm_ploidy is the ploidy of the cell only where ploidy_correction took it (ploidy_source "hmm"); for a cell
  # with a pooled-ratio fallback, a shallow cell or a cell above the range it is not compared
  scale_diff[!is.finite(scale_diff) | !(is.na(src) | src %in% 'hmm')] <- NA_real_
  scale_assessed <- !is.na(scale_diff)

  # ploidy between the modes of the group (1.13.0; ploidy_mode_qc)
  if('qc_off_mode' %in% names(cd) && !is.logical(cd$qc_off_mode)) stop('qc_overall: colData qc_off_mode must be logical')
  off_mode <- lgl('qc_off_mode')

  # assessed and fired, per check (columns in the order of QC_OVERALL_CHECKS)
  assessed <- cbind(
    contam_local = cq_assessed[, 'contam_local'],
    contam_noindex = cq_assessed[, 'contam_noindex'],
    above_range = !is.na(oq[, 'qc_above_range']) | !is.na(src),
    hmm_top_state = !is.na(oq[, 'qc_top_state']),
    missing_chromosome = !is.na(oq[, 'qc_missing_chromosome']),
    F_unreliable = f_assessed,
    low_library = cq_assessed[, 'low_library'] | !is.na(oq[, 'qc_shallow']),
    S_phase = cq_assessed[, 'S_phase'],
    hopping_high = cq_assessed[, 'hopping_high'],
    karyotype = !is.na(oq[, 'qc_karyotype']),
    depth_vs_hmm = !is.na(oq[, 'qc_depth_vs_hmm']),
    adjacency = !is.na(oq[, 'qc_adjacency']),
    scale_disagreement = scale_assessed,
    off_mode = !is.na(off_mode))
  fired <- cbind(
    contam_local = cq_fired[, 'contam_local'],
    contam_noindex = cq_fired[, 'contam_noindex'],
    above_range = oq[, 'qc_above_range'] %in% TRUE | src %in% 'above_range',
    hmm_top_state = oq[, 'qc_top_state'] %in% TRUE,
    missing_chromosome = oq[, 'qc_missing_chromosome'] %in% TRUE,
    F_unreliable = f_status %in% 'unreliable',
    low_library = cq_fired[, 'low_library'] | oq[, 'qc_shallow'] %in% TRUE,
    S_phase = cq_fired[, 'S_phase'],
    hopping_high = cq_fired[, 'hopping_high'],
    karyotype = oq[, 'qc_karyotype'] %in% TRUE,
    depth_vs_hmm = oq[, 'qc_depth_vs_hmm'] %in% TRUE,
    adjacency = oq[, 'qc_adjacency'] %in% TRUE,
    scale_disagreement = scale_assessed & abs(scale_diff) > max_scale_diff,
    off_mode = off_mode %in% TRUE)
  fired <- fired & assessed

  # not-assessed markers: the source or entry is missing, and a check it covers is in use and not assessed
  open <- !assessed[, in_use, drop = FALSE]
  trigger <- cbind(
    cell_qc_not_assessed = !has_cq,
    tok[, names(QC_OVERALL_CELLQC_MARKERS), drop = FALSE],
    overlap_qc_not_assessed = !has_oq,
    above_range_not_assessed = has_oq,
    hmm_top_state_not_assessed = has_oq,
    missing_chromosome_not_assessed = has_oq,
    karyotype_not_assessed = has_oq,
    depth_vs_hmm_not_assessed = has_oq,
    adjacency_not_assessed = has_oq,
    F_not_assessed = rep(TRUE, n),
    scale_not_assessed = rep(has_scale, n),
    off_mode_not_assessed = rep('qc_off_mode' %in% names(cd), n))
  marks <- vapply(names(QC_OVERALL_MARKERS), function(m){
    cov <- intersect(QC_OVERALL_MARKERS[[m]], in_use)
    trigger[, m] & rowSums(open[, cov, drop = FALSE]) > 0
  }, logical(n))
  if(!is.matrix(marks)) marks <- matrix(marks, n, length(QC_OVERALL_MARKERS),
                                        dimnames = list(NULL, names(QC_OVERALL_MARKERS)))

  # the verdict
  hits <- fired[, in_use, drop = FALSE]
  flags <- vapply(seq_len(n), function(j){
    paste(c(in_use[hits[j, ]], colnames(marks)[marks[j, ]]), collapse = ';')
  }, character(1))
  cls <- ifelse(rowSums(fired[, fail, drop = FALSE]) > 0, 'fail',
                ifelse(rowSums(fired[, warn, drop = FALSE]) > 0, 'warn', 'pass'))
  cls[rowSums(assessed[, in_use, drop = FALSE]) == 0] <- NA_character_

  sbird_sce$qc_overall <- as.character(unname(cls))
  sbird_sce$qc_overall_flags <- flags
  sbird_sce$qc_overall_score <- as.integer(rowSums(hits))
  md <- S4Vectors::metadata(sbird_sce)
  # written when both estimates are on the object, removed otherwise (no stale column after a second run)
  sbird_sce$scale_agreement <- if(has_scale && 'hmm_ploidy' %in% names(cd)) scale_diff else NULL
  md$qc_overall <- list(fail = fail, warn = warn, max_scale_diff = max_scale_diff)
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
