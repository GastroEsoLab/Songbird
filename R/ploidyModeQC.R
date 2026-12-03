# A cell whose ploidy lies between the modes of its group (1.13.0).
#
# Why: in a normal sample (2026-11) cells with a ploidy near 3 passed every check. They were not a scale error: the
# wells held DNA that read about 3 copies, from more than one cause (a part of a second genome, regions with
# different copy numbers, possibly S phase). No check of the well or of the readout marks such a cell. The ploidy
# of a cell that is not at a ploidy that many cells of its group share is a reason to look at the cell.

# Modes of a set of ploidies. A mode is found greedily: the value with the most cells within the relative
# distance tol; its centre is the median of these cells; it is kept when it holds at least `need` cells. The cells
# of a kept mode leave the set, and the search goes on. Returns the centres, sorted.
ploidy_modes <- function(x, tol, need){
  x <- sort(x[is.finite(x) & x > 0])
  modes <- numeric(0); cells <- integer(0)
  while(length(x) >= need){
    # number of cells within tol of each cell (x is sorted)
    lo <- findInterval(x * (1 - tol), x, left.open = TRUE)
    hi <- findInterval(x * (1 + tol), x)
    cnt <- hi - lo
    kept <- FALSE
    # the best candidate whose cells round its centre are enough; a candidate that fails is passed over (it
    # must not end the search: another mode can be valid)
    for(best in order(cnt, decreasing = TRUE)){
      if(cnt[best] < need) break
      centre <- stats::median(x[(lo[best] + 1):hi[best]])
      inside <- abs(x - centre) <= tol * centre
      if(sum(inside) >= need){ kept <- TRUE; break }
    }
    if(!kept) break
    modes <- c(modes, centre); cells <- c(cells, sum(inside))
    x <- x[!inside]
  }
  o <- order(modes)
  structure(modes[o], cells = cells[o])
}

#' ploidy_mode_qc
#'
#' Marks cells whose ploidy is not near a ploidy that many cells of their group have. In a normal sample the
#' modes are 2 copies (G1) and, when enough cells are there, 4 copies (G2); a cell at 3 copies is then between
#' the modes. The function makes no assumption about the values of the modes: it finds them in the data of each
#' group.
#'
#' For each group:
#' \enumerate{
#'   \item the cells with a ploidy are taken. With the default \code{ploidy = NULL} (1.15.0) this is the ploidy
#'     that made the copy calls: colData \code{corr.ploidy} of the cells whose \code{ploidy_source} is "excess"
#'     (the default block model, or \code{ploidy_correction(method = "excess")}), "hmm" (the overlap HMM) or
#'     "window" (method "window"); on an object without \code{corr.ploidy} it is \code{hmm_ploidy}, else
#'     \code{scale_ploidy}. \code{ploidy_source} is the source
#'     of the estimate that makes the calls, so an overlap HMM that was run as a second opinion is not read.
#'     With a column name the column is read as it is; for \code{"hmm_ploidy"} only the cells whose source in
#'     the HMM run is "hmm" are taken. That source is colData \code{hmm_source} (written by every run of
#'     \code{overlap_hmm}); on an object without the column it is \code{ploidy_source} when the overlap HMM
#'     makes the calls. Cells for which no source of the HMM run is known (NA) are taken, as before 1.15.0;
#'   \item a mode is the ploidy with the most cells within the relative distance \code{tol}; its centre is the
#'     median of these cells. It is kept when it holds at least \code{min_share} of the cells of the group and at
#'     least \code{min_cells} cells. Its cells are set aside and the search is repeated;
#'   \item with \code{doubled = TRUE} twice the ploidy of each mode is an expected ploidy too: the cells of a
#'     population after replication (G2). In a normal sample these cells are often too few to be a mode (2026-11:
#'     about 10\% of the cells), and a threshold low enough to make them a mode also makes a mode of the cells
#'     between 2 and 4 copies;
#'   \item each cell gets its nearest expected ploidy (\code{ploidy_mode}) and its relative distance to it
#'     (\code{ploidy_mode_dev = (ploidy - mode) / mode}); \code{qc_off_mode} is TRUE when the absolute distance
#'     is above \code{tol}.
#' }
#' A cell without a ploidy, and every cell of a group with fewer than \code{2 * min_cells} cells with a ploidy or
#' with no mode, gets NA in the three columns.
#'
#' \strong{What the flag means.} The ploidy of the cell is rare in its group. It does not mean that the ploidy
#' is wrong, and a cell without the flag is not shown to be right. Known causes of a flag are a cell in S phase,
#' a well with a cell and a part of a second cell, and a real rare subclone. The flag does not say which.
#'
#' \strong{Limits.}
#' \itemize{
#'   \item The check measures how rare a ploidy is, not if it is correct. An error of the estimate that
#'     \code{min_share} of the cells share is a mode (2026-11: a control with wells planned at 4, 6 and 8 copies
#'     got a mode at 5.1), and in a sample of mixed ploidy the flagged minority can be the correct cells.
#'   \item Cells between two modes are a mode themselves when they are \code{min_share} of the cells with a
#'     ploidy (the cells without a ploidy do not count); then none of them is flagged. In a group of up to
#'     \code{min_cells / min_share} cells, \code{min_cells} cells are enough.
#'   \item With three or more modes the tolerance bands can cover the whole range, and the check cannot fire.
#'     \code{metadata(sbird_sce)$ploidy_mode_qc$covered} gives the covered share of each group, and a message
#'     names the groups above 0.8.
#'   \item Two populations nearer than \code{2 * tol} are not separated reliably.
#'   \item In a diploid sample the flag is close to the label "S" or ">G2" of
#'     \code{cell_cycle_label(method = "ploidy")}, which is cut from the same ploidy.
#'   \item The result changes with \code{tol} and \code{min_share}. The defaults were chosen on five samples.
#' }
#' For these reasons \code{qc_overall} only warns on the flag. Give \code{group} so that a group holds the cells
#' of one sample or condition: the modes of two samples in one group hide the cells between the modes of each.
#' Run \code{qc_overall} after this function.
#'
#' @param sbird_sce songbird object with a colData column of the ploidy of each cell
#' @param group NULL (one group) or the name of a colData column
#' @param ploidy NULL (default: the ploidy that made the copy calls, see Details) or the name of the colData
#'   column with the ploidy. Before 1.15.0 the default was \code{"hmm_ploidy"}; on an object of the overlap HMM
#'   the default reads the same numbers. The function writes flags only and changes no ploidy
#' @param tol relative distance to a mode within which a cell belongs to it (default 0.12)
#' @param min_share,min_cells a mode needs at least this share of the cells of the group with a ploidy (default
#'   0.1), and at least this number of cells (default 10)
#' @param doubled TRUE (default): twice the ploidy of a mode is an expected ploidy too (see Details)
#'
#' @return the songbird object with colData \code{ploidy_mode}, \code{ploidy_mode_dev} and \code{qc_off_mode},
#'   and \code{metadata(sbird_sce)$ploidy_mode_qc}: the arguments (\code{ploidy} is "call_ploidy" for the
#'   default) and, for each group, the modes
#'   (\code{modes}), the number of cells of each mode (\code{mode_cells}), the expected ploidies
#'   (\code{expected}: the modes and, with \code{doubled}, the doubles that are not within \code{tol} of a
#'   mode) and the covered share of their range (\code{covered}).
#' @export
ploidy_mode_qc <- function(sbird_sce, group = NULL, ploidy = NULL, tol = 0.12, min_share = 0.1,
                           min_cells = 10L, doubled = TRUE){
  if(!is.logical(doubled) || length(doubled) != 1 || is.na(doubled)) stop('ploidy_mode_qc: doubled must be TRUE or FALSE')
  cd <- as.data.frame(SummarizedExperiment::colData(sbird_sce))
  n <- ncol(sbird_sce)
  if(!is.null(ploidy)){
    if(length(ploidy) != 1 || !(ploidy %in% names(cd))) stop('ploidy_mode_qc: ploidy must be NULL or one colData column')
    if(!is.numeric(cd[[ploidy]])) stop('ploidy_mode_qc: colData ', ploidy, ' must be numeric')
  }else if(!any(c('corr.ploidy', 'hmm_ploidy', 'scale_ploidy') %in% names(cd))){
    stop('ploidy_mode_qc: the object has no ploidy (colData corr.ploidy, hmm_ploidy or scale_ploidy); run ',
         'ploidy_correction first, or name a column in ploidy')
  }
  if(!is.null(group) && (length(group) != 1 || !(group %in% names(cd)))){
    stop('ploidy_mode_qc: group must be NULL or one colData column')
  }
  ok_num <- function(v, lo, hi) is.numeric(v) && length(v) == 1 && is.finite(v) && v > lo && v < hi
  if(!ok_num(tol, 0, 1)) stop('ploidy_mode_qc: tol must be one number between 0 and 1')
  if(!ok_num(min_share, 0, 1)) stop('ploidy_mode_qc: min_share must be one number between 0 and 1')
  if(!ok_num(min_cells, 0, Inf)) stop('ploidy_mode_qc: min_cells must be one number > 0')

  if(is.null(ploidy)){
    # 1.15.0: the ploidy that made the calls (corr.ploidy where ploidy_source is "excess", "hmm" or "window")
    x <- call_ploidy(sbird_sce)$ploidy
    use <- is.finite(x) & x > 0
  }else{
    x <- as.numeric(cd[[ploidy]])
    use <- is.finite(x) & x > 0
    # hmm_ploidy counts only where the HMM run took it: the source of the cell in that run (hmm_src) is "hmm". A
    # cell without such a source (NA: an object without the source of the HMM run) is taken, as before 1.15.0
    if(ploidy == 'hmm_ploidy'){
      src <- hmm_src(sbird_sce)
      use <- use & (is.na(src) | src == 'hmm')
    }
  }
  grp <- if(is.null(group)) rep('all', n) else as.character(cd[[group]])
  mode <- rep(NA_real_, n); dev <- rep(NA_real_, n); off <- rep(NA, n)
  found <- list(); expected <- list(); mode_cells <- list(); covered <- list()
  for(gname in unique(stats::na.omit(grp))){
    i <- which(grp == gname & use)
    if(length(i) < 2 * min_cells){ found[[gname]] <- numeric(0); next }
    m <- ploidy_modes(x[i], tol, max(min_cells, ceiling(min_share * length(i) - 1e-9)))
    mode_cells[[gname]] <- attr(m, 'cells'); m <- as.numeric(m)
    found[[gname]] <- m
    if(!length(m)) next
    # the cells of a population after replication (G2) have twice its ploidy; they are often too few to be a mode.
    # A double that lies within tol of a found mode is that mode: the found mode is kept.
    if(doubled){
      d <- 2 * m
      d <- d[vapply(d, function(v) all(abs(v - m) / m > tol), logical(1))]
      m <- sort(c(m, d))
    }
    expected[[gname]] <- m
    # share of the range of the expected ploidies (log scale) in which a cell is NOT flagged: near 1, the check
    # cannot fire between the lowest and the highest expected ploidy
    grid <- exp(seq(log(min(m)), log(max(m)), length.out = 400))
    covered[[gname]] <- if(length(m) < 2) NA_real_ else mean(vapply(grid, function(v) min(abs(v - m) / m) <= tol, logical(1)))
    near <- vapply(x[i], function(v) m[which.min(abs(v - m) / m)], numeric(1))
    mode[i] <- near
    dev[i] <- (x[i] - near) / near
    off[i] <- abs(dev[i]) > tol
  }
  sbird_sce$ploidy_mode <- mode
  sbird_sce$ploidy_mode_dev <- dev
  sbird_sce$qc_off_mode <- off
  md <- S4Vectors::metadata(sbird_sce)
  md$ploidy_mode_qc <- list(group = group, ploidy = if(is.null(ploidy)) 'call_ploidy' else ploidy, tol = tol, min_share = min_share, min_cells = min_cells,
                            doubled = doubled, modes = found, mode_cells = mode_cells, expected = expected,
                            covered = covered)
  full <- names(covered)[vapply(covered, function(v) is.finite(v) && v > 0.8, logical(1))]
  if(length(full)){
    message('ploidy_mode_qc: in group(s) ', paste(full, collapse = ', '), ' the expected ploidies cover more than 80% ',
            'of their range; the check can flag few cells there (see metadata ploidy_mode_qc$covered)')
  }
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
