# One QC verdict per cell (1.9.0): the well checks of cell_qc_score (qc_flags), the readout checks of overlap_qc and
# the offset status of cell_offset_F (F_status), combined with a written precedence. Both detailed verdicts (qc_class,
# qc_pass) stay as they are.

# the checks qc_overall knows, in their default order, with their default class. adjacency is in neither default
# set from 1.21.0 (it duplicates overlap_adjacency); "warn" is the class it is meant for when it is given
QC_OVERALL_CHECKS <- c(contam_local = 'fail', contam_noindex = 'fail', above_range = 'fail', hmm_top_state = 'fail',
                       missing_chromosome = 'fail', F_unreliable = 'fail', no_call = 'fail', low_library = 'warn',
                       S_phase = 'warn', hopping_high = 'warn', karyotype = 'warn', depth_vs_hmm = 'warn',
                       adjacency = 'warn', scale_disagreement = 'warn', off_mode = 'warn', scale_status = 'warn',
                       low_depth = 'warn', overlap_adjacency = 'warn')

# the checks that describe the old estimate (overlap HMM, offset F, and its comparison with the new estimate).
# They are assessed, and their markers written, only on an object on which the old estimate was run (1.15.0)
QC_OVERALL_OLD_CHECKS <- c('above_range', 'hmm_top_state', 'F_unreliable', 'depth_vs_hmm', 'scale_disagreement')

# the checks that judge the overlap HMM alone. They fail or warn a cell only when the overlap HMM makes the calls;
# with another calling estimate a fired one is reported as the marker "<check>_hmm_only" (1.15.0)
QC_OVERALL_HMM_CHECKS <- c('above_range', 'hmm_top_state', 'F_unreliable', 'depth_vs_hmm')

# Which estimate makes the calls, for the QC functions: ploidy_method(). An object without a record and without a
# source value that names an estimate (for example every cell "too_shallow", built by hand) is an object of the
# default estimate when it has scale_ploidy and no hmm_ploidy. Else NA: treated as before 1.15.0.
qc_call_method <- function(sbird_sce){
  m <- ploidy_method(sbird_sce)
  if(!is.na(m)) return(m)
  cd <- SummarizedExperiment::colData(sbird_sce)
  src <- as.character(cd$ploidy_source)
  if('scale_ploidy' %in% names(cd) && !('hmm_ploidy' %in% names(cd)) && any(!is.na(src))) return('excess')
  NA_character_
}

# values of A_status (cell_excess_A) that make scale_status fire
QC_OVERALL_A_STATUS <- c('ambiguous', 'no_low_state', 'at_limit', 'off_prior')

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
       off_mode_not_assessed = 'off_mode',
       overlap_adjacency_not_assessed = 'overlap_adjacency'))

#' One QC verdict per cell
#'
#' One QC verdict per cell. Combines the well checks of \code{cell_qc_score} (is the well clean?), the readout
#' checks of \code{overlap_qc} (is the cell's copy-number readout consistent?), the offset status of
#' \code{cell_offset_F} (is the cell's offset F usable?) and the checks of the default pipeline (\code{copyCall},
#' the block model, \code{sphase_score}, \code{overlap_adjacency_qc}) with a written precedence:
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
#'     with diagonal and ring-2 neighbours, which share no index) \tab fail \cr
#'   \code{above_range} \tab \code{overlap_qc}, \code{ploidy_correction} \tab \code{qc_above_range} is TRUE or
#'     the source of the cell in the run of the overlap HMM is "above_range" \tab fail \cr
#'   \code{hmm_top_state} \tab \code{overlap_qc} \tab \code{qc_top_state} is TRUE (more than half of the HMM
#'     bins in the top state) \tab fail \cr
#'   \code{missing_chromosome} \tab \code{overlap_qc} \tab \code{qc_missing_chromosome} is TRUE \tab fail \cr
#'   \code{F_unreliable} \tab \code{cell_offset_F} \tab \code{F_status} is "unreliable" (F_cell > F_max) \tab
#'     fail \cr
#'   \code{low_library} \tab \code{cell_qc_score}, \code{overlap_qc} \tab \code{low_library} is in
#'     \code{qc_flags} or \code{qc_shallow} is TRUE; reported once \tab warn \cr
#'   \code{S_phase} \tab \code{sphase_score}, \code{cell_qc_score} \tab colData \code{s_phase} is TRUE (1.18.0:
#'     read directly), or \code{S_phase} is in \code{qc_flags} \tab warn \cr
#'   \code{hopping_high} \tab \code{cell_qc_score} \tab \code{hopping_high} is in \code{qc_flags} \tab warn \cr
#'   \code{karyotype} \tab \code{overlap_qc} \tab \code{qc_karyotype} is TRUE \tab warn \cr
#'   \code{depth_vs_hmm} \tab \code{overlap_qc} \tab \code{qc_depth_vs_hmm} is TRUE \tab warn \cr
#'   \code{adjacency} \tab \code{overlap_qc} (\code{adjacency_qc}) \tab \code{qc_adjacency} is TRUE (one
#'     overlap-adjacency line per run; superseded by \code{overlap_adjacency}) \tab none (from 1.21.0; give it
#'     in \code{warn} to use it) \cr
#'   \code{scale_disagreement} \tab \code{cell_excess_A}, \code{ploidy_correction} \tab the two estimates of the
#'     ploidy of the cell, \code{scale_ploidy} and \code{hmm_ploidy}, differ by more than \code{max_scale_diff}
#'     copies \tab warn \cr
#'   \code{off_mode} \tab \code{ploidy_mode_qc} \tab \code{qc_off_mode} is TRUE (the ploidy of the cell is not
#'     near a ploidy that many cells of its group have) \tab warn \cr
#'   \code{no_call} \tab \code{copyCall}, \code{ploidy_correction} \tab the cell has no copy call:
#'     \code{copy_anchor} is "none" (after \code{copyCall}, with any estimate); before \code{copyCall}, on an
#'     object of the default estimate, \code{ploidy_source} is "too_shallow" or "no_estimate" \tab fail \cr
#'   \code{scale_status} \tab \code{cell_block_model}, \code{cell_excess_A}, \code{ploidy_correction} \tab the
#'     call of the cell comes from the default estimate (\code{ploidy_source} is "excess") and \code{A_status} is
#'     "ambiguous", "no_low_state", "at_limit" or "off_prior" \tab warn \cr
#'   \code{low_depth} \tab \code{cell_block_model}, \code{ploidy_correction} \tab \code{qc_low_depth} is TRUE: the
#'     cell is called, with fewer fragments than the cells that gave the block constants (300,000) \tab warn \cr
#'   \code{overlap_adjacency} \tab \code{overlap_adjacency_qc} \tab \code{qc_overlap_adjacency} is TRUE: more
#'     than 5\% of the fitted bins lie in segments whose call is at least 1.5 copies above their depth while the
#'     same-molecule neighbours agree with the depth \tab warn \cr
#' }
#' \strong{The two estimates (1.15.0).} The default estimate is the scale from the excess of the overlap rate:
#' the block model from 1.18.0 (\code{cell_block_model}, \code{ploidy_correction(method = "block")}) and
#' \code{cell_excess_A} before (\code{method = "excess"}); both record \code{ploidy_method} "excess" and write
#' the same columns. The old estimate is the overlap HMM with the offset F
#' (\code{ploidy_correction(method = "overlap")}, \code{overlap_hmm}, \code{cell_offset_F}).
#' Only one of them makes the copy calls of an object: the one that \code{ploidy_correction} ran last. It is
#' recorded in \code{metadata(sbird_sce)$ploidy_method} ("excess", "overlap" or "window"). On an object without
#' the record (1.14.0 or earlier, or built by hand) it is read from the values of \code{ploidy_source}; an object
#' on which nothing names another estimate is treated as an object of the overlap HMM, as before 1.15.0.
#' \code{ploidy_source} is the source of the estimate that makes the calls. The source of a cell in the run of the
#' overlap HMM is colData \code{hmm_source} (written by every run of \code{overlap_hmm}); on an object without
#' that column it is \code{ploidy_source} when the overlap HMM makes the calls.
#' \itemize{
#'   \item \code{no_call} says that the cell has no copy call. After \code{copyCall} it is assessed in every cell
#'     with a \code{copy_anchor} and fires for "none", whatever estimate makes the calls. With the overlap HMM
#'     these are the cells with a pooled ratio only, the shallow cells and the HMM cells without enough bins to
#'     set a scale (unless \code{copyCall(fallback = "peak")} was used). One exception: a cell whose source in
#'     the calling HMM is "above_range" is left to the check \code{above_range}, so that the flags of objects
#'     made before 1.15.0 do not change. Before \code{copyCall} (no \code{copy_anchor}, or NA in the cell) the
#'     check is assessed on an object of the default estimate only, in the cells with a \code{ploidy_source},
#'     and fires for "too_shallow" and "no_estimate". The check has no not-assessed marker.
#'   \item \code{scale_status} describes the default estimate. It is assessed in the cells whose
#'     \code{ploidy_source} is "excess" and whose \code{A_status} is not NA. A status other than "ok" says that
#'     the scale of the cell (how many copies its depth levels are) was decided with less support; the calls are
#'     still delivered, so the check only warns. It has no not-assessed marker.
#'   \item \code{above_range}, \code{hmm_top_state}, \code{F_unreliable}, \code{depth_vs_hmm} and
#'     \code{scale_disagreement} describe the old estimate. They are assessed only when the old estimate was run
#'     on the object: colData \code{hmm_ploidy} or the assay \code{hmm_cn} is present. An object with
#'     \code{scale_ploidy} and without them (the default pipeline alone) gets neither these checks nor their
#'     markers. An object without all three is treated as before 1.15.0.
#'   \item When the overlap HMM makes the calls, these five checks have their configured class (fail or warn).
#'   \item When another estimate makes the calls ("excess" or "window") and the overlap HMM was also run, the HMM
#'     is a second opinion. \code{above_range}, \code{hmm_top_state}, \code{F_unreliable} and \code{depth_vs_hmm}
#'     then judge an estimate that the calls do not come from. They do not fail or warn the cell, are not
#'     counted in the score and do not count as assessed. A check that fired is listed in
#'     \code{qc_overall_flags} as a marker with the suffix \code{_hmm_only} (\code{above_range_hmm_only},
#'     \code{hmm_top_state_hmm_only}, \code{F_unreliable_hmm_only}, \code{depth_vs_hmm_hmm_only}), after the
#'     fired checks; their not-assessed markers are not written. \code{scale_disagreement} keeps its class: it
#'     compares the two estimates.
#' }
#' \code{S_phase} (1.18.0) is assessed in every cell with a value in colData \code{s_phase} (\code{sphase_score}),
#' also when \code{cell_qc_score} has not run; with \code{cell_qc_score(use_s_phase = FALSE)} it is not assessed.
#' \code{low_depth} and \code{overlap_adjacency} (1.18.0) are assessed where \code{qc_low_depth} and
#' \code{qc_overlap_adjacency} are not NA; a cell with NA in \code{qc_overlap_adjacency} (below the depth limit
#' of \code{overlap_adjacency_qc}) gets the marker \code{overlap_adjacency_not_assessed}. On an object without
#' these columns the two checks are not assessed and not marked.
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
#' its ploidy in the HMM run (its source in that run, see above, is "hmm" or absent). The
#' difference is written to colData
#' \code{scale_agreement} (NA where the check is not assessed).
#' A check that is in neither \code{fail} nor \code{warn} is ignored: it is not counted and not reported.
#' \code{adjacency} is in neither default set from 1.21.0: \code{overlap_adjacency} checks the same evidence per
#' segment of the cell, against the calls of the default estimate; \code{adjacency} remains available, and
#' \code{overlap_qc} still writes \code{qc_adjacency}. The warn set of 1.20.1, which gives its verdicts and flags
#' exactly, has \code{"adjacency"} after \code{"depth_vs_hmm"}: \code{warn = c("low_library", "S_phase",
#' "hopping_high", "karyotype", "depth_vs_hmm", "adjacency", "scale_disagreement", "off_mode", "scale_status",
#' "low_depth", "overlap_adjacency")}.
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
#'   \item \code{ploidy_source} (\code{ploidy_correction}: the source of the estimate that makes the calls),
#'     \code{hmm_source} (\code{overlap_hmm}: the source of its run), \code{metadata(sbird_sce)$ploidy_method}
#'     and \code{copy_anchor} (\code{copyCall});
#'   \item \code{F_status} (\code{cell_offset_F}): "ok", "unreliable" or "no_estimate";
#'   \item \code{scale_ploidy} and \code{A_status} (\code{cell_excess_A}) and \code{hmm_ploidy}
#'     (\code{ploidy_correction(method = "overlap")}).
#' }
#'
#' \strong{Not assessed.} A check is assessed in a cell when at least one of its sources is present there (column
#' present and not NA in that cell); a check with two sources (\code{low_library}, \code{above_range}, and from
#' 1.18.0 \code{S_phase}) fires when either source fires. Checks that cannot be assessed are not counted, and
#' \code{qc_overall_flags} lists a marker after the fired checks instead:
#' \itemize{
#'   \item \code{cell_qc_not_assessed}: \code{qc_flags} is absent or NA (\code{cell_qc_score} has not run);
#'   \item the markers of \code{cell_qc_score} (\code{contamination_not_assessed}, \code{contam_local_not_assessed},
#'     \code{contam_noindex_not_assessed}, \code{hopping_not_assessed}, \code{library_not_assessed},
#'     \code{S_not_assessed}), carried over; \code{library_not_assessed} is dropped where \code{qc_shallow}
#'     assessed the library;
#'   \item \code{overlap_qc_not_assessed}: none of the \code{overlap_qc} columns is present (\code{overlap_qc} has
#'     not run); otherwise one marker per missing check: \code{above_range_not_assessed} (neither
#'     \code{qc_above_range} nor a source of the HMM run), \code{hmm_top_state_not_assessed},
#'     \code{missing_chromosome_not_assessed}, \code{karyotype_not_assessed}, \code{depth_vs_hmm_not_assessed},
#'     \code{adjacency_not_assessed};
#'   \item \code{F_not_assessed}: \code{F_status} is absent, NA or "no_estimate". Unlike the
#'     \code{F_unreliable} gate of \code{ploidy_call(F = "cell")}, which also gates cells without an estimate, such
#'     a cell is only marked here;
#'   \item \code{scale_not_assessed}: both estimates were run on the object (colData \code{scale_ploidy} and
#'     \code{hmm_ploidy} are present) and the cell has no \code{scale_ploidy} or no \code{hmm_ploidy} (for
#'     example a cell below the fragment limit of \code{cell_excess_A}), or its source in the HMM run is not
#'     "hmm". Like every marker it makes \code{qc_overall_flags} non-empty without changing the verdict or the
#'     score. On an object without \code{scale_ploidy} the check is not assessed and not marked, and such an
#'     object keeps the verdicts and the flags it had before 1.12.0. From 1.15.0 the same holds for an object
#'     with \code{scale_ploidy} and without \code{hmm_ploidy} (before, every cell of it was marked).
#' }
#' A marker is listed only when one of the checks it covers is in \code{fail} or \code{warn} and is not assessed.
#' The markers of the checks of the old estimate (\code{above_range_not_assessed},
#' \code{hmm_top_state_not_assessed}, \code{depth_vs_hmm_not_assessed}, \code{F_not_assessed},
#' \code{scale_not_assessed}) are not written on an object on which the old estimate was not run (see above). The
#' first four are also not written when another estimate makes the calls.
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
#'   \code{_hmm_only} markers, then the not-assessed markers, joined by ";"; "" when there are none) and
#'   \code{qc_overall_score} (integer, the number of fired checks; markers are not counted) and, when
#'   \code{scale_ploidy} and \code{hmm_ploidy} are both present, \code{scale_agreement} (\code{scale_ploidy -
#'   hmm_ploidy}, in copies; removed otherwise). The fail and warn sets and \code{max_scale_diff} are recorded in
#'   \code{metadata(sbird_sce)$qc_overall}. \code{qc_class}, \code{qc_pass} and all other existing columns are left
#'   unchanged.
#' @examples
#' \dontrun{
#' # after ploidy_correction(), copyCall() and overlap_adjacency_qc(); sphase_score(), overlap_qc()
#' # and cell_qc_score() (after add_contamination()) add their checks when they have run
#' sbird_sce <- qc_overall(sbird_sce)
#' table(sbird_sce$qc_overall, useNA = 'ifany')
#' table(unlist(strsplit(sbird_sce$qc_overall_flags, ';')))   # how often each check or marker
#' # karyotype outliers fail instead of warn; above_range, hmm_top_state, F_unreliable unused
#' sbird_sce <- qc_overall(sbird_sce, fail = c('contam_local', 'contam_noindex', 'missing_chromosome',
#'                                             'no_call', 'karyotype'))
#' }
#' @export
qc_overall <- function(sbird_sce,
                       fail = c('contam_local', 'contam_noindex', 'above_range', 'hmm_top_state',
                                'missing_chromosome', 'F_unreliable', 'no_call'),
                       warn = c('low_library', 'S_phase', 'hopping_high', 'karyotype', 'depth_vs_hmm',
                                'scale_disagreement', 'off_mode', 'scale_status', 'low_depth', 'overlap_adjacency'),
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
  # the estimate that makes the calls (1.15.0). The overlap HMM makes them unless another estimate is known to
  # (objects without a record, as in 1.14.0 and earlier, count as objects of the overlap HMM)
  method <- qc_call_method(sbird_sce)
  hmm_calls <- !(method %in% c('excess', 'window'))
  # the source of the HMM run per cell (NA where the HMM did not run)
  hsrc <- hmm_src(sbird_sce)
  if(!hmm_calls && !('hmm_source' %in% names(cd))) hsrc <- rep(NA_character_, n)
  has_scale <- 'scale_ploidy' %in% names(cd)
  has_hmm <- 'hmm_ploidy' %in% names(cd)
  # the old estimate (overlap HMM, F) was run. An object with neither estimate column is treated as before 1.15.0
  old_run <- has_hmm || 'hmm_cn' %in% SummarizedExperiment::assayNames(sbird_sce) || !has_scale
  a_status <- chr('A_status')
  # no_call (1.15.0): copy_anchor "none" where copyCall has run, whatever estimate makes the calls. A cell that the
  # above_range check of the calling HMM covers is left to that check (objects made before 1.15.0 keep their
  # flags). Without copy_anchor: the source of the default estimate
  anchor <- chr('copy_anchor')
  above_calls <- old_run & hmm_calls & hsrc %in% 'above_range'
  by_src <- is.na(anchor) & method %in% 'excess' & !is.na(src)
  no_call_assessed <- (!is.na(anchor) & !above_calls) | by_src
  no_call_fired <- ifelse(by_src, src %in% c('too_shallow', 'no_estimate'), anchor %in% 'none')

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
  scale_diff <- num('scale_ploidy') - num('hmm_ploidy')
  # hmm_ploidy is the ploidy of the cell only where the HMM run took it (its source "hmm"); for a cell with a
  # pooled-ratio fallback, a shallow cell or a cell above the range it is not compared
  scale_diff[!is.finite(scale_diff) | !(is.na(hsrc) | hsrc %in% 'hmm')] <- NA_real_
  scale_assessed <- !is.na(scale_diff)

  # ploidy between the modes of the group (1.13.0; ploidy_mode_qc)
  if('qc_off_mode' %in% names(cd) && !is.logical(cd$qc_off_mode)) stop('qc_overall: colData qc_off_mode must be logical')
  off_mode <- lgl('qc_off_mode')
  # 1.18.0: the S-phase flag of sphase_score is read directly as well (before: only through cell_qc_score's
  # qc_flags); a called cell below the depth of the block constants; overlaps against adjacency per segment
  s_col <- lgl('s_phase')
  s_direct <- !is.na(s_col) & use_s
  low_depth <- lgl('qc_low_depth')
  if('qc_overlap_adjacency' %in% names(cd) && !is.logical(cd$qc_overlap_adjacency)){
    stop('qc_overall: colData qc_overlap_adjacency must be logical')
  }
  ovl_adj <- lgl('qc_overlap_adjacency')

  # assessed and fired, per check (columns in the order of QC_OVERALL_CHECKS)
  assessed <- cbind(
    contam_local = cq_assessed[, 'contam_local'],
    contam_noindex = cq_assessed[, 'contam_noindex'],
    above_range = !is.na(oq[, 'qc_above_range']) | !is.na(hsrc),
    hmm_top_state = !is.na(oq[, 'qc_top_state']),
    missing_chromosome = !is.na(oq[, 'qc_missing_chromosome']),
    F_unreliable = f_assessed,
    no_call = no_call_assessed,
    low_library = cq_assessed[, 'low_library'] | !is.na(oq[, 'qc_shallow']),
    S_phase = cq_assessed[, 'S_phase'] | s_direct,
    hopping_high = cq_assessed[, 'hopping_high'],
    karyotype = !is.na(oq[, 'qc_karyotype']),
    depth_vs_hmm = !is.na(oq[, 'qc_depth_vs_hmm']),
    adjacency = !is.na(oq[, 'qc_adjacency']),
    scale_disagreement = scale_assessed,
    off_mode = !is.na(off_mode),
    scale_status = src %in% 'excess' & !is.na(a_status),
    low_depth = !is.na(low_depth),
    overlap_adjacency = !is.na(ovl_adj))
  # the checks of the old estimate are assessed only where it was run (1.15.0)
  if(!old_run) assessed[, QC_OVERALL_OLD_CHECKS] <- FALSE
  fired <- cbind(
    contam_local = cq_fired[, 'contam_local'],
    contam_noindex = cq_fired[, 'contam_noindex'],
    above_range = oq[, 'qc_above_range'] %in% TRUE | hsrc %in% 'above_range',
    hmm_top_state = oq[, 'qc_top_state'] %in% TRUE,
    missing_chromosome = oq[, 'qc_missing_chromosome'] %in% TRUE,
    F_unreliable = f_status %in% 'unreliable',
    no_call = no_call_fired,
    low_library = cq_fired[, 'low_library'] | oq[, 'qc_shallow'] %in% TRUE,
    S_phase = cq_fired[, 'S_phase'] | (s_direct & s_col %in% TRUE),
    hopping_high = cq_fired[, 'hopping_high'],
    karyotype = oq[, 'qc_karyotype'] %in% TRUE,
    depth_vs_hmm = oq[, 'qc_depth_vs_hmm'] %in% TRUE,
    adjacency = oq[, 'qc_adjacency'] %in% TRUE,
    scale_disagreement = scale_assessed & abs(scale_diff) > max_scale_diff,
    off_mode = off_mode %in% TRUE,
    scale_status = a_status %in% QC_OVERALL_A_STATUS,
    low_depth = low_depth %in% TRUE,
    overlap_adjacency = ovl_adj %in% TRUE)
  fired <- fired & assessed
  # The checks of the overlap HMM judge a call only when the HMM makes the calls. With another calling estimate
  # they are a second opinion: a fired one is reported as a marker ("<check>_hmm_only"), and none of them is
  # counted as assessed, fails or warns the cell, or gets a not-assessed marker
  hmm_only <- fired[, QC_OVERALL_HMM_CHECKS, drop = FALSE] & !hmm_calls
  hmm_only[, !(QC_OVERALL_HMM_CHECKS %in% in_use)] <- FALSE
  colnames(hmm_only) <- paste0(QC_OVERALL_HMM_CHECKS, '_hmm_only')
  if(!hmm_calls){
    assessed[, QC_OVERALL_HMM_CHECKS] <- FALSE
    fired[, QC_OVERALL_HMM_CHECKS] <- FALSE
  }

  # not-assessed markers: the source or entry is missing, and a check it covers is in use and not assessed.
  # A check of the old estimate is not "open" on an object without that estimate: no marker is written for it
  open <- !assessed[, in_use, drop = FALSE]
  if(!old_run) open[, intersect(in_use, QC_OVERALL_OLD_CHECKS)] <- FALSE
  if(!hmm_calls) open[, intersect(in_use, QC_OVERALL_HMM_CHECKS)] <- FALSE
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
    off_mode_not_assessed = rep('qc_off_mode' %in% names(cd), n),
    overlap_adjacency_not_assessed = rep('qc_overlap_adjacency' %in% names(cd), n))
  marks <- vapply(names(QC_OVERALL_MARKERS), function(m){
    cov <- intersect(QC_OVERALL_MARKERS[[m]], in_use)
    trigger[, m] & rowSums(open[, cov, drop = FALSE]) > 0
  }, logical(n))
  if(!is.matrix(marks)) marks <- matrix(marks, n, length(QC_OVERALL_MARKERS),
                                        dimnames = list(NULL, names(QC_OVERALL_MARKERS)))

  # the verdict
  hits <- fired[, in_use, drop = FALSE]
  flags <- vapply(seq_len(n), function(j){
    paste(c(in_use[hits[j, ]], colnames(hmm_only)[hmm_only[j, ]], colnames(marks)[marks[j, ]]), collapse = ';')
  }, character(1))
  cls <- ifelse(rowSums(fired[, fail, drop = FALSE]) > 0, 'fail',
                ifelse(rowSums(fired[, warn, drop = FALSE]) > 0, 'warn', 'pass'))
  cls[rowSums(assessed[, in_use, drop = FALSE]) == 0] <- NA_character_

  sbird_sce$qc_overall <- as.character(unname(cls))
  sbird_sce$qc_overall_flags <- flags
  sbird_sce$qc_overall_score <- as.integer(rowSums(hits))
  md <- S4Vectors::metadata(sbird_sce)
  # written when both estimates are on the object, removed otherwise (no stale column after a second run)
  sbird_sce$scale_agreement <- if(has_scale && has_hmm) scale_diff else NULL
  md$qc_overall <- list(fail = fail, warn = warn, max_scale_diff = max_scale_diff)
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
