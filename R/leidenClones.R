# Clones by Leiden clustering of profiles with pairwise merging (1.20.0). The bins and windows come from cc_rows and the
# called cells and reads per copy follow cc_prep (R/clones.R), as in consensus_clones.
#
# Internal constants of the method (fixed before any scoring):
LC_CLIP <- 3            # the relative profile is clipped to [0, 3]
LC_LEVEL_CAP <- 3       # robust level of a cell: its windows capped at 3 x its median window
LC_FLAT_SS <- 5         # a consensus with sum over windows of (r - 1)^2 below 5 is flat: no compression is fitted to it
LC_SIGMA <- 0.886       # window noise = 0.886 x roughness (sqrt(pi) / 2: two independent normal values differ by 2 sigma / sqrt(pi) on average)
LC_CAP <- 1             # distances to a consensus: residuals truncated at 1 copy
LC_SPLIT_ROUNDS <- 3L   # rounds of the divisive check
LC_REFINE_ROUNDS <- 5L  # rounds of refinement

#' Clones by Leiden clustering of copy-number profiles
#'
#' Calls clones (subclones) from the shapes of the copy-number profiles: a graph of the cells is cut into many small groups
#' by Leiden clustering, and groups are merged two at a time until every pair left differs by a clonal copy-number change.
#' The default of \code{\link{identify_subclones}} from 1.20.0 on. It replaces \code{\link{consensus_clones}} (1.19.0)
#' as the default: on the test chip (one normal and one tumour sample) one clustering over both samples with
#' \code{consensus_clones} gave tumour clones that changed with the number of normal cells in the object (the valley
#' rule of the divisive splits counted the cells of a third population as cells between two clones), while this method
#' gave the same tumour clones with 0 to 100\% of the normal sample added (adjusted Rand index of the tumour cells at
#' least 0.996).
#'
#' \strong{Features.} The autosomal fit bins (\code{overlap_bin_set}, not on an excluded arm) in genome order; the
#' continuous copies x = segmented / (reads per copy), NA where the copy call is NA. The reads per copy are colData
#' \code{scale_rpcn} for cells called by the default estimate (\code{copy_anchor} "excess"), else the median of
#' segmented / copy over the bins with a copy call of at least 1. Windows of \code{window} bins (5 Mb with 500-kb bins)
#' inside each chromosome arm (from the arm table of the genome); a remainder of fewer than \code{window} / 2 bins joins
#' the arm's previous window; window value = median of x. The level L of a cell is the mean of its windows after capping
#' each at 3 x the cell's median window (a few amplified windows do not raise it); the feature is r = window / L,
#' clipped to [0, 3] (a window without data gets 1): the \emph{shape} of the profile, the same for G1, G2 and doubled
#' cells of a clone and for a cell called on a wrong scale. The roughness of a cell is the mean absolute difference of
#' its windows between neighbours inside one arm, divided by L; its window noise is sigma = 0.886 x roughness.
#'
#' \strong{Core cells} shape the clones: called, not \code{qc_low_depth}, \code{A_status} "ok" and \code{s_phase}
#' FALSE (NA counts as not FALSE: cells that were not scored stay out). With \code{s_phase_core = "flat"} (not the
#' default), a cell flagged as S phase joins the core when its roughness is at most the \code{rough_q} quantile of the
#' roughness of the other eligible cells (not low depth, status ok, \code{s_phase} FALSE) of its sample; cells that
#' were not scored still stay out. Missing columns: without \code{qc_low_depth} no cell counts as low depth, without
#' \code{A_status} every cell counts as "ok", without \code{s_phase} (\code{\link{sphase_score}} not run) no cell is kept
#' out as S phase (with a warning).
#'
#' \strong{Clustering of the core.} Principal components of r (\code{n_pc}, centred, not scaled); a graph that joins
#' every cell to its \code{k} nearest neighbours, weighted by the Jaccard index of their neighbour sets; Leiden clustering
#' (modularity, \code{resolution}, iterated until stable; seed \code{seed}). At resolution 1 this gives more groups than
#' there are clones; the merge rule then joins them.
#'
#' \strong{Merge rule.} Two groups of cells are the same clone unless their consensus profiles (median r per window)
#' differ by a clonal change. First the less flat profile (larger sum of (r - 1)^2) is compressed towards 1 by the
#' factor s that fits it best to the flatter one (least squares on r - 1: flatter - 1 = s x (less flat - 1); s limited to
#' \code{compression}; s = 1 when the less flat profile is itself flat, sum of (r - 1)^2 below 5). The difference
#' d = ((flatter - 1) - s x (less flat - 1)) / s is then taken in copies at the median level of the less flat group:
#' dividing by s stretches the flatter profile to the amplitude of the other, so a profile flattened by ambient DNA or
#' by a doublet with a normal cell does not make a clone, and a difference in the flatter group counts about 1/s times
#' (at most 1 / the lower limit: 2.5 times at the default 0.4). The pair differs when d reaches \code{delta} over a whole
#' arm (median over an arm of at least \code{arm_windows} windows) or over a run of at least \code{run_windows}
#' consecutive windows inside one arm (30 Mb at the defaults). Groups are merged two at a time, the closest pair (mean
#' absolute d) first, until every pair differs. There is no valley rule: the decision for a pair depends only on its two
#' consensus profiles (but which groups exist depends on the cells; see Limits).
#'
#' \strong{Divisive check, refinement, clean-up.} Every clone with at least 2 x \code{min_size} core cells is clustered
#' again on its own cells (the same graph and Leiden) and split when the merge rule keeps at least two of its groups of at
#' least \code{min_size} cells apart; groups below \code{min_size} stay with the clone (at most 3 rounds). Core cells then
#' move to the nearest consensus of the groups with at least \code{min_size} cells (at most 5 rounds; distance below),
#' the merge rule is applied once more, and clusters with fewer than \code{min_size} core cells are dissolved (their cells
#' are assigned like the other cells). Clones are numbered within a sample by size (1 = most cells).
#'
#' \strong{Assignment of the other called cells} (low depth, S phase, A status not ok, not scored, dissolved): for each
#' clone, the clone's consensus is compressed towards 1 by the factor s that fits the cell best (least squares:
#' cell - 1 = s x (consensus - 1); s limited to \code{compression}; s = 1 for a flat consensus), so for a cell that fits
#' the clone (a small residual) s below 1 means that its profile is flatter than the clone's (a cell that fits no clone
#' gets s at a limit whatever its amplitude); the residuals (cell - 1) - s x (consensus - 1) are taken in
#' copies at the clone's median level. The cell goes to the clone with the smallest mean residual (each window's
#' residual truncated at 1 copy); it gets clone 0 (fits no clone) when its median residual to that clone exceeds
#' max(\code{fit_max}, \code{noise_k} x sigma x the clone's median level): the threshold grows with the cell's own noise,
#' so noisy low-depth cells are assigned when they fit as well as their noise allows (a cell without a noise estimate
#' gets \code{fit_max}). Core cells keep their clone.
#'
#' \strong{Several samples.} As in \code{\link{consensus_clones}}: the clones of each sample (the groups of colData
#' \code{by}) are called from that sample's cells alone, with the same parameters and seed (the result for a sample
#' equals a run on the sample alone); then clones of different samples are matched with the merge rule (two clones
#' whose consensus profiles do not differ are the same clone), by complete linkage, at most one clone per sample, the
#' closest pairs first. \code{by = FALSE} clusters all cells of the object together, as one sample: on the test chip one
#' clustering over the normal and the tumour sample gave the same tumour clones as the tumour sample alone.
#'
#' \strong{Limits.} Two populations whose difference covers less than about half of every arm (the arm median does not
#' reach \code{delta}) and fewer than \code{run_windows} consecutive windows are one clone. A group with fewer than
#' \code{min_size} core cells is never a clone. A small clone that holds two groups near that size can stay one clone:
#' on the test chip a 31-cell clone of the tumour sample with a gain of chr7 holds cells of both chr18 lineages (15 and
#' 16 cells; 11 and 12 core cells). The clone also holds a few core cells with very noisy profiles; in the squared
#' distances between its core cells of different chr18 state chr18 makes up about a tenth, and a cell's nearest
#' neighbours share its chr18 state no more often than by chance, so the graph does not separate the two halves.
#' \emph{Chaining}: two populations that differ by the rule can end up in one clone when a third population lies
#' between them (similar to each by the rule): the closest pair is merged first and its consensus then resembles the
#' third population (on synthetic data, 40 cells with a 45-Mb gain joined the normal clone when 40 or more cells with a
#' 25-Mb gain at the same place were present; a merge that requires every pair of the merged Leiden groups to pass the
#' rule was tried: it did not prevent this, and it split the normal sample of the test chip into 7 clones). A group of
#' at most \code{k} + 2 cells gets a (nearly) complete neighbour graph and, at resolution 1 or below, is one Leiden
#' group: a sample with so few core cells (a warning is given), or, when 2 x \code{min_size} <= \code{k} + 2 (a warning
#' is given), a clone of 2 x \code{min_size} to \code{k} + 2 core cells in the divisive check. There is no doublet
#' model: a cell made of tumour and normal DNA (a doublet or a heavily contaminated well) goes to the clone it fits
#' best, often the normal clone or, with a compression of at least the lower limit, a tumour clone (on the test chip,
#' 36 cells with the tumour signature, ploidy about 4, sit in the normal clone of the tumour sample); clone 0 holds few
#' cells. A window without data counts as flat (r = 1), so a cell with many such windows looks flatter than it is. The
#' parameters were fixed on one chip (the normal sample as the negative control, the tumour sample as the positive
#' one).
#'
#' @param sbird_sce songbird object after \code{copyCall}, made from fragment files (assays \code{copy} and
#'   \code{segmented}; rowData \code{overlap_bin_set}; colData \code{copy_anchor}; usually \code{qc_low_depth},
#'   \code{A_status} and \code{s_phase}). For an object without \code{overlap_bin_set} (BAM input only) use
#'   \code{identify_subclones(method = "changepoint")}.
#' @param by the colData column that names the sample of each cell; NULL: the column \code{sample} when it exists with
#'   at least two values, else all cells form one sample; FALSE: all cells form one sample. Cells with NA or an empty
#'   name in it are not clustered (NA).
#' @param column_name colData column for the clone; \code{<column_name>_local}, \code{_core}, \code{_nearest},
#'   \code{_mismatch} and \code{_compression} are written too
#' @param min_size minimum number of core cells of a clone (a whole number >= 2)
#' @param delta minimum difference in copies between two clones, over a whole arm or a run of windows (> 0)
#' @param window number of bins per window
#' @param arm_windows minimum number of windows of an arm for its median difference to count
#' @param run_windows minimum number of consecutive windows inside one arm that differ by \code{delta}
#' @param n_pc number of principal components
#' @param k number of nearest neighbours in the graph (a whole number >= 2); keep it well below the number of core cells
#'   (see Limits)
#' @param resolution Leiden resolution (modularity)
#' @param compression lower and upper limit of the compression factor s (0 < lower <= 1 <= upper)
#' @param fit_max lowest clone-0 threshold of the median residual, in copies
#' @param noise_k the clone-0 threshold in multiples of the cell's window noise (in copies)
#' @param s_phase_core "exclude" (default: no S-flagged cell in the core) or "flat" (S-flagged cells with a flat
#'   profile may join the core; cells that were not scored stay out)
#' @param rough_q with \code{s_phase_core = "flat"}: quantile of the roughness of the eligible cells outside S phase
#'   below which an S-flagged cell is flat
#' @param seed random seed of the Leiden clustering, the same for every sample (a whole number; the random state of the
#'   session is restored afterwards). window, arm_windows, run_windows and n_pc are whole numbers >= 1.
#'
#' @return the songbird object with colData \code{<column_name>} (integer: clone 1, 2, ... by size over the object;
#'   0 = fits no clone of its sample; NA = no copy call or no sample), \code{<column_name>_local} (the clone number within
#'   the sample, by size), \code{<column_name>_core} (TRUE for the cells that shaped the clones),
#'   \code{<column_name>_nearest} (the clone the cell fits best, before the clone-0 check, numbered as
#'   \code{<column_name>}; for core cells their own clone), \code{<column_name>_mismatch} (median absolute residual in
#'   copies to that clone, after the compression) and \code{<column_name>_compression} (the factor s by which that clone's
#'   consensus is compressed to fit the cell: for a cell that fits its clone, below 1 = the cell's profile is flatter than
#'   the clone's, for example ambient DNA or a doublet with a normal cell; 1 for a flat clone), and
#'   \code{metadata()$clones[[column_name]]}: \code{method} ("leiden"), \code{by},
#'   \code{parameters}, \code{windows} (chr, start, end, arm, length and bins of each window), \code{clones} (per clone of
#'   the object: cells, core cells, number of samples, members as "sample:local clone"), \code{matching} (every pair of
#'   clones of different samples: the arms that differ, mean absolute difference in copies, same by the rule, matched)
#'   and \code{samples}, one entry per sample with: \code{called}, \code{core}, \code{clones} (per local clone: global
#'   number, cells, core cells, median level), \code{consensus} (windows x local clones, consensus copies at the clone's
#'   median level), \code{arm_consensus} (arms x local clones, the median over the arm's windows), \code{steps} (number
#'   of groups after Leiden, the first merge, the divisive check and the refinement, core cells moved by the
#'   refinement, clones after the final merge, clusters and core cells dissolved), \code{splits} (every split of the
#'   divisive check: round, intermediate cluster, core cells, sizes of the parts), \code{unassigned} (cells in clone 0)
#'   and \code{s_phase_core} (mode, cells flagged, rescued, the roughness cut)
#' @seealso \code{\link{identify_subclones}}, \code{\link{consensus_clones}}, \code{\link{cell_cycle_label}}
#' @examples
#' \dontrun{
#' bedpes <- list.files('individualBams', pattern = 'bedpe', full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = 'hg38')
#' g <- fit_overlap_g_pairs(sbird_sce, n_pairs = 40)$g
#' sbird_sce <- sphase_score(sbird_sce, rt)   # rt from bin_rt_track(); S cells stay out of the core
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' sbird_sce <- leiden_clones(sbird_sce)           # the same as identify_subclones(sbird_sce)
#' table(sbird_sce$subclone, useNA = 'ifany')
#' S4Vectors::metadata(sbird_sce)$clones$subclone$clones
#' }
#' @export
leiden_clones <- function(sbird_sce, by = NULL, column_name = 'subclone', min_size = 10, delta = 0.6, window = 10,
                          arm_windows = 3, run_windows = 6, n_pc = 20, k = 15, resolution = 1, compression = c(0.4, 1.25),
                          fit_max = 0.5, noise_k = 4, s_phase_core = c('exclude', 'flat'), rough_q = 0.9, seed = 1){
  s_phase_core <- match.arg(s_phase_core)
  # one finite number >= lo (> lo when strict); whole = a whole number in the integer range
  num1 <- function(v, nm, lo = -Inf, strict = FALSE, whole = FALSE){
    ok <- is.numeric(v) && length(v) == 1 && is.finite(v) && (if(strict) v > lo else v >= lo) &&
      (!whole || (v == round(v) && abs(v) <= .Machine$integer.max))
    if(!ok) stop('leiden_clones: ', nm, ' must be one number ', if(strict) '> ' else '>= ', lo, if(whole) ', a whole number' else '')
  }
  num1(min_size, 'min_size', 2, whole = TRUE); num1(delta, 'delta', 0, strict = TRUE); num1(window, 'window', 1, whole = TRUE)
  num1(arm_windows, 'arm_windows', 1, whole = TRUE); num1(run_windows, 'run_windows', 1, whole = TRUE)
  num1(n_pc, 'n_pc', 1, whole = TRUE); num1(k, 'k', 2, whole = TRUE); num1(resolution, 'resolution', 0, strict = TRUE)
  num1(fit_max, 'fit_max', 0); num1(noise_k, 'noise_k', 0); num1(rough_q, 'rough_q', 0); num1(seed, 'seed', whole = TRUE)
  if(rough_q > 1) stop('leiden_clones: rough_q must lie between 0 and 1')
  if(!(is.numeric(compression) && length(compression) == 2 && all(is.finite(compression)) && compression[1] > 0 &&
       compression[1] <= 1 && compression[2] >= 1)) stop('leiden_clones: compression must be two numbers, 0 < lower <= 1 <= upper')
  if(!is.character(column_name) || length(column_name) != 1 || is.na(column_name) || !nzchar(column_name)) stop('leiden_clones: column_name must be one name')
  P <- list(W = as.integer(window), theta = delta, arm_min_win = as.integer(arm_windows), run_min_win = as.integer(run_windows),
            min_size = as.integer(min_size), npc = as.integer(n_pc), k = as.integer(k), res = resolution,
            s_lo = compression[1], s_hi = compression[2], fit_max = fit_max, noise_k = noise_k, s_phase_core = s_phase_core,
            rough_q = rough_q, seed = as.integer(seed))
  cd <- SummarizedExperiment::colData(sbird_sce)
  n_all <- ncol(sbird_sce)
  # the samples
  if(is.null(by)){
    by <- if('sample' %in% names(cd) && length(unique(stats::na.omit(as.character(cd$sample)))) >= 2) 'sample' else FALSE
    if(!isFALSE(by)) message('leiden_clones: the clones of each sample (colData "sample") are called separately, then matched')
  }
  if(isFALSE(by)){ smp <- rep('all', n_all); by_name <- NA_character_ } else {
    if(!(is.character(by) && length(by) == 1 && by %in% names(cd))) stop('leiden_clones: by must be the name of a colData column, NULL or FALSE')
    smp <- as.character(cd[[by]]); by_name <- by
    smp[!is.na(smp) & !nzchar(trimws(smp))] <- NA_character_      # an empty name (blank field of a sample sheet) is no sample
    if(anyNA(smp)) message('leiden_clones: ', sum(is.na(smp)), ' cell(s) without a value in ', by, ' are not clustered (NA)')
  }
  if(is.null(cd$s_phase)) warning('leiden_clones: no colData s_phase (sphase_score not run); S-phase cells cannot be kept out of the core')
  # 1.20.0: a group of at most k + 2 cells gets a (nearly) complete neighbour graph with equal weights, and Leiden
  # returns one cluster; the divisive check therefore cannot split clones of 2 x min_size to k + 2 core cells
  if(2 * min_size <= k + 2 && resolution <= 1) warning('leiden_clones: with min_size = ', min_size, ' and k = ', k, ', the divisive check cannot split clones of ',
                                    2 * min_size, ' to ', k + 2, ' core cells (their neighbour graph is nearly complete); use k below 2 x min_size - 2')
  # the random state of the session is restored on exit
  had_seed <- exists('.Random.seed', envir = globalenv(), inherits = FALSE)
  if(had_seed) old_seed <- get('.Random.seed', envir = globalenv(), inherits = FALSE)
  on.exit(if(had_seed) assign('.Random.seed', old_seed, envir = globalenv()) else
    if(exists('.Random.seed', envir = globalenv(), inherits = FALSE)) rm('.Random.seed', envir = globalenv()), add = TRUE)

  rows <- tryCatch(cc_rows(sbird_sce, P), error = function(e) stop(gsub('consensus_clones', 'leiden_clones', conditionMessage(e), fixed = TRUE), call. = FALSE))
  samples <- unique(stats::na.omit(smp))
  out_local <- rep(NA_integer_, n_all); out_core <- rep(NA, n_all); out_near <- rep(NA_integer_, n_all)
  out_mm <- rep(NA_real_, n_all); out_s <- rep(NA_real_, n_all)
  SR <- list()
  for(s in samples){
    D <- lc_prep(sbird_sce, P, rows, cols = which(smp %in% s))
    if(is.null(D)){
      SR[[s]] <- list(called = 0L, core = 0L, s_phase_core = list(mode = s_phase_core, flagged = 0L, rescued = 0L, roughness_cut = NA_real_),
                      unassigned = 0L)
      next
    }
    sinfo <- list(called = length(D$called), core = sum(D$core),
                  s_phase_core = list(mode = s_phase_core, flagged = D$n_sflag, rescued = D$n_rescued, roughness_cut = D$rough_cut))
    # 1.20.0: the graph of max(3, min_size) to k + 2 core cells is (nearly) complete; at resolution <= 1 Leiden finds one group
    # (2 cells: no edge; every cell is its own group, see lc_cluster)
    if(sum(D$core) >= max(3L, P$min_size) && sum(D$core) <= P$k + 2 && P$res <= 1){
      warning('leiden_clones: ', if(length(samples) > 1) paste0('sample ', s, ': ') else '', sum(D$core), ' core cells for k = ', P$k,
              ' neighbours: the neighbour graph is (nearly) complete and Leiden finds one group', if(P$k > 2) '; use a smaller k' else '')
    }
    res <- if(sum(D$core) >= P$min_size) lc_pipeline(D, P) else NULL
    if(is.null(res) || res$n_clones == 0L){
      why <- if(is.null(res)) paste0('fewer than ', P$min_size, ' core cells (', sum(D$core), ' core cells of ', length(D$called), ' called)') else
        paste0('every cluster was dissolved (', res$steps$dissolved_cells, ' core cells in clusters under ', P$min_size, ' core cells)')
      warning('leiden_clones: ', if(length(samples) > 1) paste0('sample ', s, ': ') else '', 'no clone: ', why, '; every called cell gets clone 0')
      out_local[D$called] <- 0L; out_core[D$called] <- FALSE
      if(!is.null(res)){ sinfo$steps <- res$steps; sinfo['splits'] <- list(res$splits) }
      sinfo$unassigned <- length(D$called)
      SR[[s]] <- sinfo; next
    }
    # local numbers by size (cells), ties in the order of the method's numbers (by core cells)
    map <- cc_relabel_map(res$clone)                     # method's number -> local number
    loc <- integer(length(res$clone)); loc[res$clone > 0] <- unname(map[as.character(res$clone[res$clone > 0])])
    out_local[D$called] <- loc; out_core[D$called] <- res$core
    out_near[D$called] <- unname(map[as.character(res$nearest)]); out_mm[D$called] <- res$mismatch; out_s[D$called] <- res$s
    ids <- as.integer(names(map))[order(map)]           # the method's numbers in local order
    j <- match(ids, res$cs$ids)
    Rk <- res$cs$C[, j, drop = FALSE]; Pk <- res$cs$P[j]; colnames(Rk) <- seq_along(ids)
    cons <- sweep(Rk, 2, Pk, '*'); rownames(cons) <- NULL
    acons <- t(vapply(D$arms, function(a) matrixStats::colMedians(cons, rows = which(D$warm == a)), numeric(ncol(cons))))
    if(ncol(cons) == 1) acons <- matrix(acons, ncol = 1)
    dimnames(acons) <- list(D$arms, colnames(cons))
    sinfo$clones <- data.frame(clone = seq_along(ids), global = NA_integer_, cells = vapply(seq_along(ids), function(i) sum(loc == i), 0L),
                               core_cells = vapply(seq_along(ids), function(i) sum(loc == i & res$core), 0L), level = Pk)
    sinfo$consensus <- cons; sinfo$arm_consensus <- acons; sinfo$steps <- res$steps
    sinfo['splits'] <- list(res$splits)                  # list() keeps the element when it is NULL (no split)
    sinfo$unassigned <- sum(loc == 0L)
    sinfo$R <- Rk; sinfo$P <- Pk                          # relative consensus and level, for the matching (dropped below)
    SR[[s]] <- sinfo
  }
  # matching across samples and the numbers over the object
  M <- lc_match(SR, rows, P)
  gmap <- M$map
  key_l <- paste(smp, out_local, sep = '\r'); key_m <- paste(gmap$sample, gmap$local, sep = '\r')
  out_clone <- ifelse(is.na(out_local), NA_integer_, ifelse(out_local %in% 0L, 0L, gmap$global[match(key_l, key_m)]))
  out_gnear <- gmap$global[match(paste(smp, out_near, sep = '\r'), key_m)]; out_gnear[is.na(out_near)] <- NA_integer_
  for(s in names(SR)) if(!is.null(SR[[s]]$clones)){
    SR[[s]]$clones$global <- gmap$global[match(paste(s, SR[[s]]$clones$clone, sep = '\r'), key_m)]
    SR[[s]]$R <- NULL; SR[[s]]$P <- NULL
  }
  for(nm in c('', '_local', '_core', '_nearest', '_mismatch', '_compression')) if(paste0(column_name, nm) %in% names(cd)){
    message('leiden_clones: colData column ', paste0(column_name, nm), ' exists and is overwritten')
  }
  SummarizedExperiment::colData(sbird_sce)[[column_name]] <- as.integer(out_clone)
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_local')]] <- out_local
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_core')]] <- out_core
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_nearest')]] <- as.integer(out_gnear)
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_mismatch')]] <- out_mm
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_compression')]] <- out_s
  gl <- M$global
  gl$cells <- vapply(gl$clone, function(k) sum(out_clone %in% k), 0L)
  gl$core_cells <- vapply(gl$clone, function(k) sum(out_clone %in% k & out_core %in% TRUE), 0L)
  info <- list(method = 'leiden', by = by_name,
               parameters = list(min_size = P$min_size, delta = P$theta, window = P$W, arm_windows = P$arm_min_win,
                                 run_windows = P$run_min_win, n_pc = P$npc, k = P$k, resolution = P$res,
                                 compression = c(P$s_lo, P$s_hi), fit_max = P$fit_max, noise_k = P$noise_k,
                                 s_phase_core = P$s_phase_core, rough_q = P$rough_q, seed = P$seed),
               windows = rows$windows, clones = gl[, c('clone', 'cells', 'core_cells', 'samples', 'members'), drop = FALSE],
               matching = M$pairs, samples = SR)
  md <- S4Vectors::metadata(sbird_sce)
  if(is.null(md$clones)) md$clones <- list()
  md$clones[[column_name]] <- info
  S4Vectors::metadata(sbird_sce) <- md
  for(s in names(SR)){
    sz <- if(!is.null(SR[[s]]$clones)) SR[[s]]$clones$cells else integer(0)
    message(sprintf('leiden_clones: %s%d called cells, %d core%s; %d clone(s) (%s); %d cell(s) in clone 0',
                    if(length(SR) > 1) paste0(s, ': ') else '', SR[[s]]$called, SR[[s]]$core,
                    if(s_phase_core == 'flat') sprintf(' (%d S-flagged cells with a flat profile in the core)', SR[[s]]$s_phase_core$rescued) else '',
                    length(sz), paste(sz, collapse = ', '), if(is.null(SR[[s]]$unassigned)) 0L else SR[[s]]$unassigned))
  }
  if(length(SR) > 1){
    shared <- gl[gl$samples > 1, , drop = FALSE]
    message('leiden_clones: clones found in more than one sample: ',
            if(nrow(shared)) paste(sprintf('%d = %s', shared$clone, shared$members), collapse = '; ') else 'none')
  }
  sbird_sce
}

# ---------- features of one sample ----------
# cols = column indices of S; NULL when no cell has a call. Called cells and reads per copy as cc_prep (consensus_clones).
lc_prep <- function(S, P, rows, cols){
  cd <- SummarizedExperiment::colData(S)[cols, , drop = FALSE]
  idx <- rows$idx
  anc <- if(!is.null(cd$copy_anchor)) as.character(cd$copy_anchor) else rep(NA_character_, length(cols))
  CP <- as.matrix(SummarizedExperiment::assay(S, 'copy')[idx, cols, drop = FALSE])
  SG <- as.matrix(SummarizedExperiment::assay(S, 'segmented')[idx, cols, drop = FALSE])
  rpcn <- rep(NA_real_, length(cols))
  if(!is.null(cd$scale_rpcn)) rpcn <- ifelse(anc %in% 'excess', as.numeric(cd$scale_rpcn), NA_real_)
  for(j in which(!is.finite(rpcn) & !(anc %in% 'none') & colSums(is.finite(CP)) > 0)){
    ok <- is.finite(CP[, j]) & CP[, j] >= 1 & is.finite(SG[, j]) & SG[, j] > 1e-3
    if(sum(ok) >= 10) rpcn[j] <- stats::median(SG[ok, j] / CP[ok, j])
  }
  called <- which(!(anc %in% 'none') & colSums(is.finite(CP)) > 0 & is.finite(rpcn) & rpcn > 0)
  if(!length(called)) return(NULL)
  x <- sweep(SG[, called, drop = FALSE], 2, rpcn[called], '/'); x[is.na(CP[, called, drop = FALSE])] <- NA
  nw <- length(rows$wb)
  # windows x cells (built by row, so that one cell gives a one-column matrix)
  W <- matrix(vapply(rows$wb, function(i) matrixStats::colMedians(x, rows = i, na.rm = TRUE), numeric(ncol(x))), nrow = nw, byrow = TRUE)
  medW <- matrixStats::colMedians(W, na.rm = TRUE)
  L <- colMeans(pmin(W, LC_LEVEL_CAP * rep(medW, each = nw)), na.rm = TRUE)
  keep <- is.finite(L) & L > 0
  if(any(!keep)){
    message('leiden_clones: ', sum(!keep), ' called cell(s) without a usable level are left out (NA)')
    called <- called[keep]; W <- W[, keep, drop = FALSE]; L <- L[keep]
  }
  if(!length(called)) return(NULL)
  r <- pmin(pmax(sweep(W, 2, L, '/'), 0), LC_CLIP); r[is.na(r)] <- 1
  same <- rows$warm[-1] == rows$warm[-nw]
  rough <- colMeans(abs(W[-1, , drop = FALSE] - W[-nw, , drop = FALSE])[same, , drop = FALSE], na.rm = TRUE) / L
  # core cells
  low <- if(!is.null(cd$qc_low_depth)) cd$qc_low_depth[called] %in% TRUE else rep(FALSE, length(called))
  aok <- if(!is.null(cd$A_status)) cd$A_status[called] %in% 'ok' else rep(TRUE, length(called))
  sph <- if(is.null(cd$s_phase)) rep(FALSE, length(called)) else as.logical(cd$s_phase[called])
  elig <- !low & aok
  core <- elig & (sph %in% FALSE)
  n_sflag <- sum(elig & sph %in% TRUE); n_rescued <- 0L; rough_cut <- NA_real_
  if(P$s_phase_core == 'flat' && n_sflag > 0 && any(core & is.finite(rough))){
    rough_cut <- as.numeric(stats::quantile(rough[core], P$rough_q, names = FALSE, na.rm = TRUE))
    rescue <- elig & (sph %in% TRUE) & is.finite(rough) & rough <= rough_cut
    n_rescued <- sum(rescue); core <- core | rescue
  }
  list(called = cols[called], r = r, L = L, rough = rough, warm = rows$warm, arms = rows$arms, core = core,
       n_sflag = n_sflag, n_rescued = n_rescued, rough_cut = rough_cut)
}

# ---------- the steps of the method ----------
# Leiden clusters of the columns of r (windows x cells)
lc_cluster <- function(r, P, seed){
  pc <- stats::prcomp(t(r), center = TRUE, scale. = FALSE, rank. = P$npc)$x
  n <- nrow(pc); k <- min(P$k, n - 1L)
  nn <- RANN::nn2(pc, k = k + 1)$nn.idx[, -1, drop = FALSE]
  A <- Matrix::sparseMatrix(i = rep(seq_len(n), k), j = as.vector(nn), x = 1, dims = c(n, n))
  sh <- Matrix::tcrossprod(A)                         # shared neighbours
  U <- A + Matrix::t(A); U@x[] <- 1; ed <- Matrix::summary(methods::as(Matrix::triu(U, 1), 'TsparseMatrix'))
  s <- sh[cbind(ed$i, ed$j)]; jac <- s / (2 * k - s); keep <- jac > 0
  # 1.20.0: without any edge (2 cells: their one edge shares no neighbour) Leiden with modularity stops with an
  # error; every cell is then a group of its own and the merge rule decides
  if(!any(keep)) return(seq_len(n))
  g <- igraph::graph_from_data_frame(data.frame(from = ed$i[keep], to = ed$j[keep], weight = jac[keep]), directed = FALSE,
                                     vertices = data.frame(name = as.character(seq_len(n))))
  set.seed(seed)
  as.integer(igraph::membership(igraph::cluster_leiden(g, objective_function = 'modularity', weights = igraph::E(g)$weight,
                                                      resolution = P$res, n_iterations = -1)))
}
# consensus (median r per window), median level and size of each group
lc_consensus <- function(r, L, lab){
  ids <- sort(unique(lab))
  list(ids = ids, C = vapply(ids, function(k) matrixStats::rowMedians(r[, lab == k, drop = FALSE]), numeric(nrow(r))),
       P = vapply(ids, function(k) stats::median(L[lab == k]), 0), n = vapply(ids, function(k) sum(lab == k), 0L))
}
# least-squares compression of the columns of a on the reference b, limited to [s_lo, s_hi]; 1 when b is flat
lc_sfit <- function(a, b, P){
  ss <- sum(b^2); if(ss < LC_FLAT_SS) return(rep(1, NCOL(a)))
  pmin(pmax(colSums(as.matrix(a) * b) / ss, P$s_lo), P$s_hi)
}
# the merge rule: do two consensus profiles (relative, levels Pi and Pj) differ by a clonal change?
lc_compare <- function(ci, cj, Pi, Pj, warm, P){
  if(sum((ci - 1)^2) >= sum((cj - 1)^2)){ ref <- ci; oth <- cj; Pr <- Pi } else { ref <- cj; oth <- ci; Pr <- Pj }
  s <- lc_sfit(oth - 1, ref - 1, P)
  d <- ((oth - 1) - s * (ref - 1)) / s * Pr
  if(identical(ref, ci)) d <- -d
  an <- table(warm); am <- tapply(d, warm, stats::median)
  arm_hit <- names(an)[an >= P$arm_min_win & abs(am[names(an)]) >= P$theta]
  sg <- sign(d) * (abs(d) >= P$theta); run_hit <- character()
  for(a in unique(warm)){ rl <- rle(sg[warm == a]); if(any(rl$lengths[rl$values != 0] >= P$run_min_win)) run_hit <- c(run_hit, a) }
  list(hit = length(arm_hit) + length(run_hit) > 0, arms = union(arm_hit, run_hit), dist = mean(abs(d)), s = s)
}
# merge pairs of groups that do not differ, the closest pair first
lc_merge <- function(r, L, lab, warm, P){
  repeat {
    cs <- lc_consensus(r, L, lab); m <- length(cs$ids); if(m < 2) break
    best <- NULL; bd <- Inf
    for(a in 1:(m - 1)) for(b in (a + 1):m){
      t <- lc_compare(cs$C[, a], cs$C[, b], cs$P[a], cs$P[b], warm, P)
      if(!t$hit && t$dist < bd){ bd <- t$dist; best <- cs$ids[c(a, b)] }
    }
    if(is.null(best)) break
    lab[lab == best[2]] <- best[1]
  }
  lab
}
# divisive check: every group with >= 2 x min_size cells is clustered again on its own cells
lc_split <- function(r, L, lab, warm, P, seed){
  LOG <- list()
  for(round in seq_len(LC_SPLIT_ROUNDS)){
    changed <- FALSE
    for(k in sort(unique(lab))){
      ix <- which(lab == k); if(length(ix) < 2 * P$min_size) next
      sub <- lc_cluster(r[, ix, drop = FALSE], P, seed); if(length(unique(sub)) < 2) next
      sub <- lc_merge(r[, ix, drop = FALSE], L[ix], sub, warm, P)
      sz <- table(sub); big <- as.integer(names(sz)[sz >= P$min_size]); if(length(big) < 2) next
      nl <- max(lab) + seq_along(big); for(j in seq_along(big)) lab[ix[sub == big[j]]] <- nl[j]
      LOG[[length(LOG) + 1]] <- data.frame(round = round, cluster = k, core_cells = length(ix),
                                           parts = paste(as.integer(sz[as.character(big)]), collapse = '+'), stringsAsFactors = FALSE)
      changed <- TRUE
    }
    if(!changed) break
  }
  list(lab = lab, log = if(length(LOG)) do.call(rbind, LOG) else NULL)
}
# mean truncated residual of every cell (column of r) to every consensus, after the compression fit (cells x clones)
lc_score <- function(r, cs, P){
  vapply(seq_along(cs$ids), function(c){ b <- cs$C[, c] - 1; s <- lc_sfit(r - 1, b, P)
    colMeans(pmin(abs(((r - 1) - outer(b, s)) * cs$P[c]), LC_CAP)) }, numeric(ncol(r)))
}
# refinement: core cells move to the nearest consensus of the groups with >= min_size cells
lc_refine <- function(r, L, lab, P){
  for(it in seq_len(LC_REFINE_ROUNDS)){
    sz <- table(lab); ok <- lab %in% as.integer(names(sz)[sz >= P$min_size]); if(!any(ok)) break
    cs <- lc_consensus(r[, ok, drop = FALSE], L[ok], lab[ok]); m <- length(cs$ids)
    new <- cs$ids[max.col(-matrix(lc_score(r, cs, P), ncol = m), ties.method = 'first')]
    if(all(new == lab)) break
    lab <- new
  }
  lab
}
# nearest clone of every cell, its residual and compression; clone 0 when the median residual exceeds the cell's threshold
lc_assign <- function(r, cs, sigma, P){
  m <- length(cs$ids); n <- ncol(r); sc <- fit <- sv <- matrix(NA_real_, n, m)
  for(c in seq_len(m)){
    b <- cs$C[, c] - 1; s <- lc_sfit(r - 1, b, P)
    D <- abs(((r - 1) - outer(b, s)) * cs$P[c])
    sc[, c] <- colMeans(pmin(D, LC_CAP)); fit[, c] <- matrixStats::colMedians(D); sv[, c] <- s
  }
  bi <- max.col(-sc, ties.method = 'first'); f <- fit[cbind(seq_len(n), bi)]
  cut <- pmax(P$fit_max, P$noise_k * sigma * cs$P[bi], na.rm = TRUE)
  list(clone = ifelse(f > cut, 0L, cs$ids[bi]), best = bi, fit = fit, s = sv, cut = cut)
}
# the whole method on the cells of one sample (D of lc_prep); clone numbers by the number of core cells (1 = most)
lc_pipeline <- function(D, P){
  ic <- which(D$core); r <- D$r; L <- D$L; warm <- D$warm
  rc <- r[, ic, drop = FALSE]; Lc <- L[ic]
  lab0 <- lc_cluster(rc, P, P$seed)
  lab1a <- lc_merge(rc, Lc, lab0, warm, P)
  sp <- lc_split(rc, Lc, lab1a, warm, P, P$seed); lab1b <- sp$lab
  lab1c <- lc_refine(rc, Lc, lab1b, P)
  lab1 <- lc_merge(rc, Lc, lab1c, warm, P)
  sz <- table(lab1); small <- as.integer(names(sz)[sz < P$min_size]); keep <- !(lab1 %in% small)
  steps <- data.frame(core = length(ic), leiden = length(unique(lab0)), first_merge = length(unique(lab1a)),
                      after_divisive = length(unique(lab1b)), after_refinement = length(unique(lab1c)),
                      moved_by_refinement = sum(lab1c != lab1b), final_merge = length(unique(lab1)),
                      dissolved_clusters = length(small), dissolved_cells = sum(!keep))
  n <- ncol(r); clone <- integer(n); core <- rep(FALSE, n)
  if(!any(keep)) return(list(n_clones = 0L, clone = clone, core = core, steps = steps, splits = sp$log))
  ord <- names(sort(table(lab1[keep]), decreasing = TRUE)); lab2 <- match(lab1, as.integer(ord)); lab2[!keep] <- NA
  clone[ic[keep]] <- lab2[keep]; core[ic[keep]] <- TRUE
  cs <- lc_consensus(r[, ic[keep], drop = FALSE], L[ic[keep]], lab2[keep])
  asg <- lc_assign(r, cs, LC_SIGMA * D$rough, P)     # every called cell; per cell, so the same as for the non-core cells alone
  rest <- which(!core); clone[rest] <- asg$clone[rest]
  near <- asg$best; near[core] <- match(clone[core], cs$ids)
  ix <- cbind(seq_len(n), near)
  list(n_clones = length(cs$ids), clone = clone, core = core, nearest = cs$ids[near], mismatch = asg$fit[ix], s = asg$s[ix],
       cs = cs, steps = steps, splits = sp$log)
}

# ---------- matching of the clones of different samples ----------
# Pairs of clones of different samples are the same clone when the merge rule does not keep them apart. Complete linkage,
# at most one clone per sample in a match, closest pairs first. Returns map (sample, local, global), global (clone, samples,
# members) and pairs.
lc_match <- function(SR, rows, P){
  nodes <- do.call(rbind, lapply(names(SR), function(s) if(!is.null(SR[[s]]$clones))
    data.frame(sample = s, local = SR[[s]]$clones$clone, cells = SR[[s]]$clones$cells, stringsAsFactors = FALSE) else NULL))
  empty_pairs <- data.frame(sample_a = character(0), clone_a = integer(0), sample_b = character(0), clone_b = integer(0),
                            arms_differing = character(0), mean_abs_diff = numeric(0), same = logical(0), matched = logical(0))
  if(is.null(nodes) || !nrow(nodes)){
    return(list(map = data.frame(sample = character(0), local = integer(0), global = integer(0)),
                global = data.frame(clone = integer(0), samples = integer(0), members = character(0)), pairs = empty_pairs))
  }
  n <- nrow(nodes)
  getR <- function(i) SR[[nodes$sample[i]]]$R[, as.character(nodes$local[i])]
  getP <- function(i) SR[[nodes$sample[i]]]$P[match(nodes$local[i], SR[[nodes$sample[i]]]$clones$clone)]
  same <- matrix(FALSE, n, n); pr <- list()
  for(i in seq_len(n - 1)) for(j in (i + 1):n){
    if(nodes$sample[i] == nodes$sample[j]) next
    t <- lc_compare(getR(i), getR(j), getP(i), getP(j), rows$warm, P)
    same[i, j] <- same[j, i] <- !t$hit
    pr[[length(pr) + 1]] <- data.frame(i = i, j = j, arms = if(length(t$arms)) paste(t$arms, collapse = ' ') else '-', mad = t$dist,
                                       stringsAsFactors = FALSE)
  }
  comp <- seq_len(n)
  pairs <- if(length(pr)) do.call(rbind, pr) else NULL
  if(!is.null(pairs)){
    cand <- pairs[same[cbind(pairs$i, pairs$j)], , drop = FALSE]
    cand <- cand[order(cand$mad), , drop = FALSE]
    for(r in seq_len(nrow(cand))){
      ci <- comp[cand$i[r]]; cj <- comp[cand$j[r]]
      if(ci == cj) next
      a <- which(comp == ci); b <- which(comp == cj)
      if(any(nodes$sample[a] %in% nodes$sample[b])) next
      if(all(same[a, b])) comp[b] <- ci
    }
  }
  # global numbers by the number of cells (ties: order of the samples, then local number)
  tot <- tapply(nodes$cells, comp, sum); first <- tapply(seq_len(n), comp, min)
  ord <- as.integer(names(tot))[order(-tot, first)]
  gnum <- match(comp, ord)
  map <- data.frame(sample = nodes$sample, local = nodes$local, global = gnum, stringsAsFactors = FALSE)
  global <- do.call(rbind, lapply(seq_along(ord), function(g){ i <- which(gnum == g)
    data.frame(clone = g, samples = length(i), members = paste(sprintf('%s:%d', nodes$sample[i], nodes$local[i]), collapse = ' + '),
               stringsAsFactors = FALSE) }))
  out_pairs <- if(is.null(pairs)) empty_pairs else
    data.frame(sample_a = nodes$sample[pairs$i], clone_a = nodes$local[pairs$i], sample_b = nodes$sample[pairs$j], clone_b = nodes$local[pairs$j],
               arms_differing = pairs$arms, mean_abs_diff = pairs$mad, same = same[cbind(pairs$i, pairs$j)],
               matched = comp[pairs$i] == comp[pairs$j], stringsAsFactors = FALSE)
  list(map = map, global = global, pairs = out_pairs)
}
