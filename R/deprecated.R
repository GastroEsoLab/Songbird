# Deprecated exports (1.21.0).
# Each deprecated function keeps its name, arguments and result: the exported version warns (deprecatedWarning) and
# calls an internal copy named with a leading dot (e.g. .overlap_hmm). The package's own code calls the internal
# copies, so the default pipeline gives no deprecation warning.

#' Deprecated functions in Songbird
#'
#' These functions still work and give the same results as before, but each call warns (a warning of class
#' \code{"deprecatedWarning"}). They belong to the older estimates of the scale (the overlap HMM, the
#' per-cell offset F, the ploidy prior) or are internal steps that were exported. They will be removed from
#' the exports in a later version.
#'
#' \tabular{ll}{
#'   \strong{Deprecated} \tab \strong{Use instead} \cr
#'   \code{overlap_hmm}, \code{hmm_overlap} \tab \code{ploidy_correction} (default method \code{"block"}) \cr
#'   \code{cell_offset_F}, \code{fit_offset_F} \tab \code{ploidy_correction} (the block model fits hopping and
#'     ambient DNA per dispense block) \cr
#'   \code{ploidy_call}, \code{ploidy_reachability} \tab \code{ploidy_correction} \cr
#'   \code{cell_overlap_summary} \tab \code{ploidy_correction} \cr
#'   \code{plot_F_hopping} \tab no replacement (plots of the per-cell offset F) \cr
#'   \code{fit_overlap_g} \tab \code{fit_overlap_g_pairs} \cr
#'   \code{adjacency_qc} \tab \code{overlap_adjacency_qc} \cr
#'   \code{fitMeans}, \code{get_peak}, \code{est_cn} \tab \code{copyCall} (they are its internal steps) \cr
#'   \code{process.cell} \tab \code{process.batch} \cr
#'   \code{split_half} \tab no replacement (validation of the older estimates) \cr
#'   \code{tn5_loading} \tab no replacement (a diagnostic) \cr
#' }
#'
#' \code{options(songbird.warn_deprecated = FALSE)} silences the warnings, for example in scripts that compare
#' the older estimates. Code that catches warnings or turns them into errors (\code{options(warn = 2)}) sees the
#' deprecation warning too, so it should set this option. The package's own functions use internal copies and
#' give no deprecation warning: \code{process.batch()}, \code{ploidy_correction()} (every method),
#' \code{copyCall()} (every anchor) and \code{overlap_qc()}. An error inside a deprecated function shows the call
#' of its internal copy (e.g. \code{.overlap_hmm(...)}); the message itself is unchanged.
#'
#' @name Songbird-deprecated
#' @aliases Songbird-deprecated
NULL

# Warn that `old` is deprecated, unless options(songbird.warn_deprecated = FALSE). `new` names the replacement.
# The warning has the class and fields of .Deprecated() and names the user's call of the deprecated function.
songbird_deprecated <- function(old, new = NULL){
  if(isFALSE(getOption('songbird.warn_deprecated', TRUE))) return(invisible(NULL))
  msg <- paste0("'", old, "()' is deprecated in Songbird 1.21.0",
                if(!is.null(new)) paste0("; use ", new, " instead") else "",
                ". It still works; see help(\"Songbird-deprecated\").")
  warning(warningCondition(msg, old = old, new = if(is.null(new)) "" else new, package = 'Songbird',
                           class = 'deprecatedWarning', call = sys.call(-1L)))
}
