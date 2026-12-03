# Clones by consensus profiles (1.19.0). (a) S-flagged cells whose profile is as flat as G1 cells may join the core, as an
# option (s_phase_core = "flat"; default "exclude"); (b) matrixStats is called with its package name, so that
# rowMedians(cols =) does not resolve to the MatrixGenerics generic, which ignores cols. Several samples in one object: the
# clones of each sample come from its own cells; clones of different samples are matched afterwards.
#
# Internal constants of the method (fixed before any scoring; see the documentation of consensus_clones):
# 2-means on PC1..PC6 separately, Ward tree cut at k = 2..10, relative profiles capped at 3 for the PCA, valley band 0.25-0.75,
# at most 10 refinement rounds.
CC_N_PC1D <- 6L
CC_HC_K <- 2:10
CC_CAP <- 3
CC_VALLEY_BAND <- c(0.25, 0.75)
CC_REFINE_ROUNDS <- 10L

#' Clones by consensus profiles
#'
#' Calls clones (subclones) from the shapes of the copy-number profiles by divisive splitting. The default of
#' \code{\link{identify_subclones}} in 1.19.0 (now \code{method = "consensus"}); from 1.20.0 the default is
#' \code{\link{leiden_clones}}, whose tumour clones do not depend on the number of normal cells clustered with them (one
#' clustering over several samples here can lose tumour splits; see \strong{Several samples}). It replaced the
#' changepoint method, which kept the changepoints seen in 10-90\% of the cells, measured Euclidean distances of raw
#' copy differences and cut the cell graph at the modularity-maximising resolution: on the test chip (one normal and one
#' tumour sample) that split the all-normal sample into 11 clusters, split the main clone of the tumour sample and its
#' stroma, grouped S-phase cells by their phase and lost a 31-cell subclone with a gain of chr1.
#'
#' \strong{Several samples.} The clones of each sample (the groups of colData \code{by}) are called from that sample's
#' cells alone, with the same parameters and seed: the result for a sample does not depend on the other samples in the
#' object and equals a run on the sample alone. Then the clones of different samples are matched with the rule that
#' separates clones (below): two clones whose consensus profiles do not differ by at least \code{delta} copies over at
#' least \code{min_extent} bp are the same clone. Matching is by complete linkage (every pair of clones in a match passes
#' the rule), at most one clone per sample, closest pairs first (smallest extent, then smallest mean difference). Why:
#' in one clustering over the normal and the tumour sample of the test chip, the about 5\% of normal cells with garbled
#' profiles (arms that fit no clone) entered tumour groups during splitting and blocked real tumour splits, and the
#' tumour clones changed with the number of normal cells in the object. Sample noise differs, and nothing estimated
#' in one sample is used for another.
#'
#' \strong{Features.} The autosomal fit bins (\code{overlap_bin_set}, not on an excluded arm) in genome order; the
#' continuous copies x = segmented / (reads per copy), NA where the copy call is NA. The reads per copy are colData
#' \code{scale_rpcn} for cells called by the default estimate (\code{copy_anchor} "excess"), else the median of
#' segmented / copy over the bins with a copy call of at least 1. Windows of \code{window} bins (3 Mb with 500-kb bins)
#' inside each chromosome arm (from the arm table of the genome, as in \code{\link{annotate_arms}}, also when the
#' segmentation ran per chromosome; whole chromosomes for a genome without a table); a remainder of fewer than
#' \code{window} / 2 bins joins the arm's previous window; window value = median of x. The level L of a cell is its mean
#' continuous copy over the bins; the feature is r = window / L, the \emph{shape} of the profile: a G2 or doubled cell and
#' a cell called on a wrong scale have the same r as the G1 cells of their clone. Arm-level r (median of x over the arm /
#' L) is used for candidate splits and for the fit check.
#'
#' \strong{Core cells} shape the clones: called, not \code{qc_low_depth}, \code{A_status} "ok" and \code{s_phase}
#' FALSE (NA counts as not FALSE: cells that were not scored stay out). With \code{s_phase_core = "flat"} (not the
#' default), a cell flagged as S phase joins the core when its profile is as flat as the profiles of G1 cells: its
#' roughness (mean absolute difference of r between neighbouring windows of one arm) is at most the \code{rough_q}
#' quantile of the roughness of the core cells of its sample. On the test chip this let 30 of 33 S-flagged cells of the
#' normal sample into the core: at 3-Mb windows the roughness does not separate S-phase cells, so the default keeps
#' every S-flagged cell out. Missing columns: without \code{qc_low_depth} no cell counts as low depth, without
#' \code{A_status} every cell counts as "ok", without \code{s_phase} (\code{\link{sphase_score}} not run) no cell is kept
#' out as S phase (with a warning).
#'
#' \strong{Divisive splitting.} All core cells of a sample start in one group. For a group, candidate 2-way splits are:
#' 2-means on the top \code{n_pc} principal components of r (r capped at 3); 2-means on each of PC1 to PC6 alone; every
#' cluster against the rest of a Ward tree on the components cut at k = 2 to 10; and, per arm, the cells whose arm copy
#' lies at least \code{delta} above (or below) the group's consensus against the rest. A candidate is accepted only when
#' all of these hold:
#' \itemize{
#'   \item both halves have at least \code{min_size} core cells;
#'   \item their consensus profiles (per-window median r over the cells of the half, in copies at P = the lower of the
#'     two halves' median levels) differ by at least \code{delta} copies over at least \code{min_extent} bp, counting only
#'     runs of at least \code{run_min} consecutive windows inside one arm;
#'   \item valley: at most \code{valley_max} x (size of the smaller half) cells lie between the two consensus profiles
#'     (projection s = median over the differing windows of (r - consensus b) / (consensus a - consensus b) between 0.25
#'     and 0.75). A clonal difference is bimodal; a cut through a continuum (noise, mixtures, doublets) is not;
#'   \item tightness: the median arm mismatch of the smaller half's cells to its own consensus is at most \code{tight_max}.
#' }
#' The accepted candidate with the largest extent wins (ties: the more balanced split); both halves are split again
#' until no candidate is accepted or \code{max_clones} groups exist. For the principal components a window without data
#' (r NA) is set to 1 (the cell's own level). The split of number s of a sample (s = 0, 1, ...) uses the seed
#' \code{seed} x 1000 + s (wrapped into the integer range).
#'
#' \strong{Missing data.} A window or arm without data in a cell (all its bins NA) neither agrees nor differs: the
#' distances and the arm mismatch of that cell are taken over the windows and arms it has (for a cell without missing
#' windows these are the weighted means over all windows and arms).
#'
#' \strong{Clean-up.} Core cells move to the nearest consensus (window L1 distance on r after a per-cell level fitted
#' to each consensus, weighted by window length) for at most 10 rounds; pairs of clones whose consensus profiles fail
#' the extent rule are merged (closest pair first); clones with fewer than \code{min_size} core cells, or with a median
#' arm mismatch above \code{tight_max}, are dissolved and their cells handled like non-core cells.
#'
#' \strong{Assignment of the other called cells} (low depth, S phase, A status not ok, not scored, dissolved): the
#' nearest consensus of their sample by the same distance; then a fit check at arm level: the arm mismatch (share of the
#' autosomal genome, by arm length, whose arm differs from the clone's arm consensus by at least \code{delta} copies at
#' the clone's median level) must be at most tau_k = max(\code{tau}, the \code{tau_q} quantile of the mismatch of the
#' clone's own core cells), otherwise the cell gets clone 0 (fits no clone).
#'
#' \strong{Numbers.} Clones are numbered by size over the whole object (1 = largest; a matched clone counts the cells of
#' all its samples); \code{<column_name>_local} holds the number within the sample (also by size).
#'
#' \strong{Limits.} Events shorter than about \code{min_extent} minus one window (focal amplifications, partial arms)
#' cannot define a clone: the extent is counted in whole windows, and a window counts once about half of its bins carry
#' the event (with 500-kb bins a 14-Mb event can reach 15 Mb; 10 Mb cannot). Groups with fewer than \code{min_size} core
#' cells are never a clone (a clone that is small in one sample is not found there, even when it is a clone of another
#' sample). A tight population that cannot be split from a loose (garbled) one is lost with it: the joint group is
#' dissolved as loose and its cells get clone 0 (then a warning says that every clone was dissolved). Core cells keep
#' their clone: a garbled core cell (arms that fit no clone) is not sent to clone 0. The valley
#' rule counts only the cells between the two consensus profiles: a very wide continuum of copies on one arm within one
#' population (in a synthetic test, 1 to 4 copies across 100 cells) can be cut into a middle group and the two tails.
#' Doublets and mixtures are not modelled (a mixture can land in a clone when its arms fit); the divisive tree is not a
#' phylogeny. The parameters were set on one chip (the normal sample as the negative control, the tumour sample as the
#' positive one).
#'
#' @param sbird_sce songbird object after \code{copyCall}, made from fragment files (assays \code{copy} and
#'   \code{segmented}; rowData \code{overlap_bin_set}; colData \code{copy_anchor}; usually \code{qc_low_depth},
#'   \code{A_status} and \code{s_phase}). For an object without \code{overlap_bin_set} (BAM input only) use
#'   \code{identify_subclones(method = "changepoint")}.
#' @param by the colData column that names the sample of each cell; NULL: the column \code{sample} when it exists with
#'   at least two values, else all cells form one sample; FALSE: all cells form one sample. Cells with NA or an empty
#'   name in it are not clustered (NA).
#' @param column_name colData column for the clone; \code{<column_name>_local}, \code{_core}, \code{_nearest} and
#'   \code{_mismatch} are written too
#' @param min_size minimum number of core cells of a clone (and of each half of a split); a whole number
#' @param delta minimum consensus difference in copies (> 0)
#' @param min_extent minimum genome length (bp) over which two consensus profiles must differ (> 0)
#' @param run_min minimum number of consecutive windows inside one arm that count towards the extent
#' @param window number of bins per window
#' @param valley_max maximum number of cells between the two consensus profiles of a split, relative to the smaller half
#' @param tight_max maximum median arm mismatch of the cells of a clone
#' @param tau minimum clone-0 threshold of the arm mismatch
#' @param tau_q quantile of the core cells' arm mismatch that sets a clone's own threshold
#' @param s_phase_core "exclude" (default: no S-flagged cell in the core) or "flat" (S-flagged cells with a flat
#'   profile may join the core)
#' @param rough_q with \code{s_phase_core = "flat"}: quantile of the roughness of the core cells below which an
#'   S-flagged cell is flat
#' @param max_clones maximum number of clones per sample
#' @param n_pc number of principal components
#' @param seed random seed of the 2-means splits, the same for every sample (a whole number; the random state of the
#'   session is restored afterwards). run_min, window, max_clones and n_pc are whole numbers too.
#'
#' @return the songbird object with colData \code{<column_name>} (integer: clone 1, 2, ... by size over the object;
#'   0 = fits no clone of its sample; NA = no copy call or no sample), \code{<column_name>_local} (the clone number within
#'   the sample), \code{<column_name>_core} (TRUE for the cells that shaped the clones), \code{<column_name>_nearest}
#'   (nearest clone of the sample before the fit check, numbered as \code{<column_name>}) and \code{<column_name>_mismatch}
#'   (arm mismatch to that clone), and \code{metadata()$clones[[column_name]]}: \code{method}, \code{by},
#'   \code{parameters}, \code{windows} (chr, start, end, arm and length of each window), \code{clones} (per clone of the
#'   object: cells, core cells, number of samples, members as "sample:local clone"), \code{matching} (every pair of
#'   clones of different samples: extent in Mb over which they differ, mean absolute difference in copies, same by the
#'   rule, matched) and \code{samples}, one entry per sample with: \code{called}, \code{core}, \code{clones} (per local
#'   clone: global number, cells, core cells, median level, tightness, tau_k), \code{consensus} (windows x local clones,
#'   consensus copies at the clone's median level), \code{arm_consensus} (arms x local clones, the same per arm),
#'   \code{splits} (every split tried: size, accepted, candidate, halves, extent in Mb, valley, tightness, arms that
#'   differ with the sign of half 1 minus half 2), \code{merges}, \code{dissolved}, \code{unassigned} and
#'   \code{s_phase_core} (mode, cells flagged, rescued, the roughness cut). A colData column
#'   \code{<column_name>_compression} of an earlier \code{leiden_clones} run under the same name is removed.
#' @seealso \code{\link{identify_subclones}}, \code{\link{leiden_clones}}, \code{\link{cell_cycle_label}}
#' @examples
#' \dontrun{
#' # after process.batch(bedpes = ...), sphase_score(), ploidy_correction() and copyCall()
#' sbird_sce <- consensus_clones(sbird_sce, column_name = 'subclone_consensus')
#' # as identify_subclones(sbird_sce, method = 'consensus', column_name = 'subclone_consensus')
#' table(sbird_sce$subclone_consensus, useNA = 'ifany')
#' }
#' @export
consensus_clones <- function(sbird_sce, by = NULL, column_name = 'subclone', min_size = 10, delta = 0.6, min_extent = 15e6,
                             run_min = 3, window = 6, valley_max = 0.25, tight_max = 0.1, tau = 0.2, tau_q = 0.95,
                             s_phase_core = c('exclude', 'flat'), rough_q = 0.9, max_clones = 30, n_pc = 10, seed = 1){
  s_phase_core <- match.arg(s_phase_core)
  # one finite number >= lo (> lo when strict); whole = a whole number in the integer range
  num1 <- function(v, nm, lo = -Inf, strict = FALSE, whole = FALSE){
    ok <- is.numeric(v) && length(v) == 1 && is.finite(v) && (if(strict) v > lo else v >= lo) &&
      (!whole || (v == round(v) && abs(v) <= .Machine$integer.max))
    if(!ok) stop('consensus_clones: ', nm, ' must be one number ', if(strict) '> ' else '>= ', lo, if(whole) ', a whole number' else '')
  }
  num1(min_size, 'min_size', 2, whole = TRUE); num1(delta, 'delta', 0, strict = TRUE); num1(min_extent, 'min_extent', 0, strict = TRUE)
  num1(run_min, 'run_min', 1, whole = TRUE); num1(window, 'window', 1, whole = TRUE); num1(valley_max, 'valley_max', 0)
  num1(tight_max, 'tight_max', 0); num1(tau, 'tau', 0); num1(tau_q, 'tau_q', 0); num1(rough_q, 'rough_q', 0)
  num1(max_clones, 'max_clones', 1, whole = TRUE); num1(n_pc, 'n_pc', 1, whole = TRUE); num1(seed, 'seed', whole = TRUE)
  if(tau_q > 1 || rough_q > 1) stop('consensus_clones: tau_q and rough_q must lie between 0 and 1')
  if(!is.character(column_name) || length(column_name) != 1 || is.na(column_name) || !nzchar(column_name)) stop('consensus_clones: column_name must be one name')
  P <- list(W = as.integer(window), delta = delta, run_min = as.integer(run_min), E = min_extent, min_size = as.integer(min_size),
            npc = as.integer(n_pc), n_pc1d = CC_N_PC1D, hc_k = CC_HC_K, cap = CC_CAP, tau = tau, max_clones = as.integer(max_clones),
            seed = as.integer(seed), valley_band = CC_VALLEY_BAND, valley_max = valley_max, tight_max = tight_max, tau_q = tau_q,
            s_phase_core = s_phase_core, rough_q = rough_q)
  cd <- SummarizedExperiment::colData(sbird_sce)
  n_all <- ncol(sbird_sce)
  # the samples
  if(is.null(by)){
    by <- if('sample' %in% names(cd) && length(unique(stats::na.omit(as.character(cd$sample)))) >= 2) 'sample' else FALSE
    if(!isFALSE(by)) message('consensus_clones: the clones of each sample (colData "sample") are called separately, then matched')
  }
  if(isFALSE(by)){ smp <- rep('all', n_all); by_name <- NA_character_ } else {
    if(!(is.character(by) && length(by) == 1 && by %in% names(cd))) stop('consensus_clones: by must be the name of a colData column, NULL or FALSE')
    smp <- as.character(cd[[by]]); by_name <- by
    smp[!is.na(smp) & !nzchar(trimws(smp))] <- NA_character_      # an empty name (blank field of a sample sheet) is no sample
    if(anyNA(smp)) message('consensus_clones: ', sum(is.na(smp)), ' cell(s) without a value in ', by, ' are not clustered (NA)')
  }
  if(is.null(cd$s_phase)) warning('consensus_clones: no colData s_phase (sphase_score not run); S-phase cells cannot be kept out of the core')
  # the random state of the session is restored on exit
  had_seed <- exists('.Random.seed', envir = globalenv(), inherits = FALSE)
  if(had_seed) old_seed <- get('.Random.seed', envir = globalenv(), inherits = FALSE)
  on.exit(if(had_seed) assign('.Random.seed', old_seed, envir = globalenv()) else
    if(exists('.Random.seed', envir = globalenv(), inherits = FALSE)) rm('.Random.seed', envir = globalenv()), add = TRUE)

  rows <- cc_rows(sbird_sce, P)
  samples <- unique(stats::na.omit(smp))
  out_local <- rep(NA_integer_, n_all); out_core <- rep(NA, n_all); out_near <- rep(NA_integer_, n_all); out_mm <- rep(NA_real_, n_all)
  SR <- list()
  for(s in samples){
    D <- cc_prep(sbird_sce, P, rows, cols = which(smp %in% s))
    if(is.null(D)){
      SR[[s]] <- list(called = 0L, core = 0L, s_phase_core = list(mode = s_phase_core, flagged = 0L, rescued = 0L, roughness_cut = NA_real_),
                      unassigned = 0L)
      next
    }
    core_cols <- which(D$core)
    cl <- if(length(core_cols) >= P$min_size) cc_cluster_core(core_cols, D, P) else NULL
    sinfo <- list(called = length(D$called), core = length(core_cols),
                  s_phase_core = list(mode = s_phase_core, flagged = D$n_sflag, rescued = D$n_rescued, roughness_cut = D$rough_cut))
    if(is.null(cl) || !length(cl$core)){
      why <- if(is.null(cl)) paste0('fewer than ', P$min_size, ' core cells (', length(core_cols), ' core cells of ', length(D$called), ' called)') else
        paste0('every clone was dissolved (', cl$n_dissolved, ' core cells in clones under ', P$min_size, ' cells, ', cl$n_loose,
               ' in clones with a median arm mismatch above tight_max = ', P$tight_max, ')')
      warning('consensus_clones: ', if(length(samples) > 1) paste0('sample ', s, ': ') else '', 'no clone: ', why, '; every called cell gets clone 0')
      out_local[D$called] <- 0L; out_core[D$called] <- FALSE
      if(!is.null(cl)){ sinfo['splits'] <- list(cl$tree); sinfo['merges'] <- list(cl$merges); sinfo$dissolved <- c(small = cl$n_dissolved, loose = cl$n_loose) }
      sinfo$unassigned <- length(D$called)
      SR[[s]] <- sinfo; next
    }
    A <- cc_assign_all(cl, D, P)
    map <- cc_relabel_map(A$clone)                     # internal number -> local number (by size)
    out_local[D$called] <- cc_relabel(A$clone); out_core[D$called] <- A$core
    out_near[D$called] <- unname(map[as.character(A$nearest)]); out_mm[D$called] <- A$mismatch
    ks_old <- as.integer(names(map)); o <- order(map); ks_old <- ks_old[o]; ks_new <- unname(map)[o]
    lab <- cl$lab; cc <- cl$core
    Cw <- cc_consensus(lab, cc, D); Ca <- cc_consensus(lab, cc, D, D$Ra)
    Pk <- vapply(ks_old, function(k) stats::median(D$lev[cc[lab[cc] == k]]), 0)
    Rk <- Cw[, as.character(ks_old), drop = FALSE]; colnames(Rk) <- ks_new
    acons <- sweep(Ca[, as.character(ks_old), drop = FALSE], 2, Pk, '*'); colnames(acons) <- ks_new; rownames(acons) <- D$arms
    tt <- cl$tight_log
    sinfo$clones <- data.frame(clone = ks_new, global = NA_integer_, cells = vapply(ks_new, function(k) sum(out_local[D$called] %in% k), 0L),
                               core_cells = vapply(ks_old, function(k) sum(lab[cc] == k), 0L), level = Pk,
                               tightness = tt$tightness[match(ks_old, tt$clone)], tau_k = unname(A$tau_k[as.character(ks_old)]))
    sinfo$consensus <- sweep(Rk, 2, Pk, '*'); sinfo$arm_consensus <- acons
    # list() keeps the elements also when they are NULL (no split tried, no merge)
    sinfo['splits'] <- list(cl$tree); sinfo['merges'] <- list(cl$merges); sinfo$dissolved <- c(small = cl$n_dissolved, loose = cl$n_loose)
    sinfo$unassigned <- sum(out_local[D$called] %in% 0L)
    sinfo$R <- Rk; sinfo$P <- Pk                        # relative consensus and level, for the matching (dropped below)
    SR[[s]] <- sinfo
  }
  # matching across samples and the numbers over the object
  M <- cc_match(SR, rows, P)
  gmap <- M$map                                         # data.frame sample, local, global
  key_l <- paste(smp, out_local, sep = '\r'); key_m <- paste(gmap$sample, gmap$local, sep = '\r')
  out_clone <- ifelse(is.na(out_local), NA_integer_, ifelse(out_local %in% 0L, 0L, gmap$global[match(key_l, key_m)]))
  out_gnear <- gmap$global[match(paste(smp, out_near, sep = '\r'), key_m)]; out_gnear[is.na(out_near)] <- NA_integer_
  for(s in names(SR)) if(!is.null(SR[[s]]$clones)){
    SR[[s]]$clones$global <- gmap$global[match(paste(s, SR[[s]]$clones$clone, sep = '\r'), key_m)]
    SR[[s]]$R <- NULL; SR[[s]]$P <- NULL
  }
  for(nm in c('', '_local', '_core', '_nearest', '_mismatch')) if(paste0(column_name, nm) %in% names(cd)){
    message('consensus_clones: colData column ', paste0(column_name, nm), ' exists and is overwritten')
  }
  SummarizedExperiment::colData(sbird_sce)[[column_name]] <- as.integer(out_clone)
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_local')]] <- out_local
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_core')]] <- out_core
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_nearest')]] <- as.integer(out_gnear)
  SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_mismatch')]] <- out_mm
  # 1.20.0: a column _compression of an earlier leiden_clones run under this name describes another clustering
  if(paste0(column_name, '_compression') %in% names(cd)){
    message('consensus_clones: colData column ', paste0(column_name, '_compression'), ' of an earlier leiden_clones run is removed')
    SummarizedExperiment::colData(sbird_sce)[[paste0(column_name, '_compression')]] <- NULL
  }
  gl <- M$global
  gl$cells <- vapply(gl$clone, function(k) sum(out_clone %in% k), 0L)
  gl$core_cells <- vapply(gl$clone, function(k) sum(out_clone %in% k & out_core %in% TRUE), 0L)
  info <- list(method = 'consensus', by = by_name,
               parameters = P[c('W', 'delta', 'run_min', 'E', 'min_size', 'npc', 'valley_max', 'tight_max', 'tau', 'tau_q',
                                's_phase_core', 'rough_q', 'max_clones', 'seed')],
               windows = rows$windows, clones = gl[, c('clone', 'cells', 'core_cells', 'samples', 'members'), drop = FALSE],
               matching = M$pairs, samples = SR)
  md <- S4Vectors::metadata(sbird_sce)
  if(is.null(md$clones)) md$clones <- list()
  md$clones[[column_name]] <- info
  S4Vectors::metadata(sbird_sce) <- md
  for(s in names(SR)){
    sz <- if(!is.null(SR[[s]]$clones)) SR[[s]]$clones$cells else integer(0)
    message(sprintf('consensus_clones: %s%d called cells, %d core%s; %d clone(s) (%s); %d cell(s) in clone 0',
                    if(length(SR) > 1) paste0(s, ': ') else '', SR[[s]]$called, SR[[s]]$core,
                    if(s_phase_core == 'flat') sprintf(' (%d S-flagged cells with a flat profile in the core)', SR[[s]]$s_phase_core$rescued) else '',
                    length(sz), paste(sz, collapse = ', '), if(is.null(SR[[s]]$unassigned)) 0L else SR[[s]]$unassigned))
  }
  if(length(SR) > 1){
    shared <- gl[gl$samples > 1, , drop = FALSE]
    message('consensus_clones: clones found in more than one sample: ',
            if(nrow(shared)) paste(sprintf('%d = %s', shared$clone, shared$members), collapse = '; ') else 'none')
  }
  sbird_sce
}

# ---------- matching of the clones of different samples ----------
# Pairs of clones of different samples are the same clone when their consensus profiles (relative r, in copies at the lower of
# the two median levels) do not differ by >= delta over >= E (the merge rule of one sample). Complete linkage, at most one clone
# per sample in a match, closest pairs first. Returns map (sample, local, global), global (clone, samples, members) and pairs.
cc_match <- function(SR, rows, P){
  nodes <- do.call(rbind, lapply(names(SR), function(s) if(!is.null(SR[[s]]$clones))
    data.frame(sample = s, local = SR[[s]]$clones$clone, cells = SR[[s]]$clones$cells, stringsAsFactors = FALSE) else NULL))
  empty_pairs <- data.frame(sample_a = character(0), clone_a = integer(0), sample_b = character(0), clone_b = integer(0),
                            extent_Mb = numeric(0), mean_abs_diff = numeric(0), same = logical(0), matched = logical(0))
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
    d <- (getR(i) - getR(j)) * min(getP(i), getP(j))
    e <- cc_extent(abs(d) >= P$delta, rows$warm, rows$wlen, P)$ext
    same[i, j] <- same[j, i] <- e < P$E
    pr[[length(pr) + 1]] <- data.frame(i = i, j = j, ext = e, mad = mean(abs(d), na.rm = TRUE))
  }
  comp <- seq_len(n)
  pairs <- if(length(pr)) do.call(rbind, pr) else NULL
  if(!is.null(pairs)){
    cand <- pairs[same[cbind(pairs$i, pairs$j)], , drop = FALSE]
    cand <- cand[order(cand$ext, cand$mad), , drop = FALSE]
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
               extent_Mb = round(pairs$ext / 1e6, 1), mean_abs_diff = pairs$mad, same = same[cbind(pairs$i, pairs$j)],
               matched = comp[pairs$i] == comp[pairs$j], stringsAsFactors = FALSE)
  list(map = map, global = global, pairs = out_pairs)
}

# ---------- features ----------
# the bins and windows (the same for every sample of the object)
cc_rows <- function(S, P){
  rd <- SummarizedExperiment::rowData(S)
  for(a in c('copy', 'segmented')) if(!(a %in% SummarizedExperiment::assayNames(S))) stop('consensus_clones needs the assay ', a, ' (run copyCall first)')
  if(!('overlap_bin_set' %in% names(rd))) stop('consensus_clones needs rowData overlap_bin_set (objects made from fragment files by ',
                                                'process.batch); for other objects use identify_subclones(method = "changepoint")')
  idx <- hmm_rows(S)
  if('arm_excluded' %in% names(rd)) idx <- idx[!(rd$arm_excluded[idx] %in% TRUE)]   # objects before 1.17.0 have no arm_excluded
  if(length(idx) < 2 * P$W) stop('consensus_clones: too few autosomal fit bins (rowData overlap_bin_set)')
  chr <- sub('^chr', '', as.character(rd$chr[idx])); st <- as.numeric(rd$start[idx]); en <- as.numeric(rd$end[idx])
  ci <- suppressWarnings(as.integer(chr)); if(anyNA(ci)) ci <- match(chr, unique(chr))
  o <- order(ci, st); idx <- idx[o]; chr <- chr[o]; st <- st[o]; en <- en[o]
  # arms from the genome's arm table, not rowData arm_unit: arm_unit holds whole chromosomes when the segmentation does not
  # run per arm (annotate_arms(by_arm = FALSE), the default since 1.17.0)
  md <- S4Vectors::metadata(S)
  genome <- if(!is.null(md$arms$genome)) md$arms$genome else if(!is.null(md$songbird$genome)) md$songbird$genome else 'hg38'
  arm <- bin_arm_units(chr, st, en, genome)$unit
  arm[is.na(arm)] <- chr[is.na(arm)]
  # windows of W bins inside each arm; a remainder of < W/2 bins joins the arm's previous window
  arms <- unique(arm); win <- integer(length(idx)); nxt <- 0L
  for(a in arms){
    i <- which(arm == a); k <- ceiling(seq_along(i) / P$W); nk <- max(k)
    if(nk > 1 && sum(k == nk) < P$W / 2) k[k == nk] <- nk - 1L
    win[i] <- nxt + k; nxt <- nxt + max(k)
  }
  wb <- split(seq_along(idx), win); ab <- split(seq_along(idx), factor(arm, levels = arms))
  warm <- vapply(wb, function(i) arm[i[1]], '')
  wlen <- vapply(wb, function(i) sum(en[i] - st[i] + 1), 0)
  windows <- data.frame(chr = vapply(wb, function(i) chr[i[1]], ''), start = vapply(wb, function(i) min(st[i]), 0),
                        end = vapply(wb, function(i) max(en[i]), 0), arm = warm, length = wlen, bins = lengths(wb), row.names = NULL)
  list(idx = idx, wb = wb, ab = ab, warm = warm, wlen = wlen, arms = arms, alen = vapply(ab, function(i) sum(en[i] - st[i] + 1), 0),
       windows = windows)
}
# the features of the cells cols (column indices of S); called = the column indices of the cells with a call; NULL when none
cc_prep <- function(S, P, rows, cols){
  cd <- SummarizedExperiment::colData(S)[cols, , drop = FALSE]
  idx <- rows$idx
  anc <- if(!is.null(cd$copy_anchor)) as.character(cd$copy_anchor) else rep(NA_character_, length(cols))
  CP <- as.matrix(SummarizedExperiment::assay(S, 'copy')[idx, cols, drop = FALSE])
  SG <- as.matrix(SummarizedExperiment::assay(S, 'segmented')[idx, cols, drop = FALSE])
  # reads per copy: scale_rpcn of the default estimate, else the median of segmented / copy over bins with copy >= 1
  rpcn <- rep(NA_real_, length(cols))
  if(!is.null(cd$scale_rpcn)) rpcn <- ifelse(anc %in% 'excess', as.numeric(cd$scale_rpcn), NA_real_)
  for(j in which(!is.finite(rpcn) & !(anc %in% 'none') & colSums(is.finite(CP)) > 0)){
    ok <- is.finite(CP[, j]) & CP[, j] >= 1 & is.finite(SG[, j]) & SG[, j] > 1e-3
    if(sum(ok) >= 10) rpcn[j] <- stats::median(SG[ok, j] / CP[ok, j])
  }
  called <- which(!(anc %in% 'none') & colSums(is.finite(CP)) > 0 & is.finite(rpcn) & rpcn > 0)
  cp <- CP[, called, drop = FALSE]
  x <- sweep(SG[, called, drop = FALSE], 2, rpcn[called], '/'); x[is.na(cp)] <- NA
  lev <- colMeans(x, na.rm = TRUE)
  keep <- is.finite(lev) & lev > 0
  if(any(!keep)){
    message('consensus_clones: ', sum(!keep), ' called cell(s) without a usable level are left out (NA)')
    called <- called[keep]; x <- x[, keep, drop = FALSE]; lev <- lev[keep]
  }
  if(!length(called)) return(NULL)
  med_rows <- function(M, groups) t(vapply(groups, function(i) matrixStats::colMedians(M, rows = i, na.rm = TRUE), numeric(ncol(M))))
  Xw <- med_rows(x, rows$wb); Xa <- med_rows(x, rows$ab)
  R <- sweep(Xw, 2, lev, '/'); Ra <- sweep(Xa, 2, lev, '/')
  # core cells
  low <- if(!is.null(cd$qc_low_depth)) cd$qc_low_depth[called] %in% TRUE else rep(FALSE, length(called))
  aok <- if(!is.null(cd$A_status)) cd$A_status[called] %in% 'ok' else rep(TRUE, length(called))
  sph <- if(is.null(cd$s_phase)) rep(FALSE, length(called)) else as.logical(cd$s_phase[called])
  elig <- !low & aok
  core <- elig & (sph %in% FALSE)
  n_sflag <- sum(elig & sph %in% TRUE); n_rescued <- 0L; rough_cut <- NA_real_
  if(P$s_phase_core == 'flat' && n_sflag > 0 && sum(core) >= 2){
    same <- rows$warm[-1] == rows$warm[-length(rows$warm)]
    dR <- abs(R[-1, , drop = FALSE] - R[-nrow(R), , drop = FALSE])[same, , drop = FALSE]
    rough <- colMeans(dR, na.rm = TRUE)
    rough_cut <- as.numeric(stats::quantile(rough[core], P$rough_q, names = FALSE, na.rm = TRUE))
    rescue <- elig & (sph %in% TRUE) & is.finite(rough) & rough <= rough_cut
    n_rescued <- sum(rescue); core <- core | rescue
  }
  list(called = cols[called], R = R, Ra = Ra, lev = lev, wlen = rows$wlen, warm = rows$warm, arms = rows$arms, alen = rows$alen,
       core = core, n_sflag = n_sflag, n_rescued = n_rescued, rough_cut = rough_cut)
}

# ---------- the acceptance rule ----------
# total length of the windows in runs of >= run_min hits inside one arm
cc_extent <- function(hit, warm, wlen, P){
  hit[is.na(hit)] <- FALSE
  if(!any(hit)) return(list(ext = 0, keep = hit))
  rid <- cumsum(c(TRUE, hit[-1] != hit[-length(hit)] | warm[-1] != warm[-length(warm)])); nr <- tabulate(rid)
  keep <- hit & nr[rid] >= P$run_min
  list(ext = sum(wlen[keep]), keep = keep)
}
# consensus difference of two groups of cells (columns of D$R), in copies at the lower median level
cc_cons_diff <- function(a, b, D, P){
  ca <- matrixStats::rowMedians(D$R, cols = a, na.rm = TRUE); cb <- matrixStats::rowMedians(D$R, cols = b, na.rm = TRUE)
  pref <- min(stats::median(D$lev[a]), stats::median(D$lev[b])); d <- (ca - cb) * pref
  e <- cc_extent(abs(d) >= P$delta, D$warm, D$wlen, P)
  c(e, list(d = d, pref = pref, ca = ca, cb = cb))
}
# per-cell level fitted to a consensus: median ratio of r to the consensus over windows with consensus > 0.1
cc_fit_scale <- function(R, ck){
  ok <- which(ck > 0.1)
  matrixStats::colMedians(R[ok, , drop = FALSE] / ck[ok], na.rm = TRUE)
}
# the weighted share of x (a windows-or-arms x cells matrix of hits or deviations) over the rows where x is finite, per cell:
# a window or arm without data (NA) neither agrees nor differs. Columns without NA are divided by sum(w).
cc_wmean <- function(x, w){
  num <- colSums(x * w, na.rm = TRUE)
  fin <- is.finite(x)
  if(all(fin)) return(num / sum(w))
  den <- ifelse(colSums(!fin) > 0, colSums(fin * w), sum(w))
  ifelse(den > 0, num / den, NA_real_)
}
# window L1 distance (weighted by window length) of every cell to every consensus, after the fitted level
cc_dist_fit <- function(R, C, w){
  n <- ncol(R); K <- ncol(C); d <- matrix(NA_real_, n, K); a <- matrix(NA_real_, n, K)
  for(k in seq_len(K)){
    s <- cc_fit_scale(R, C[, k]); a[, k] <- s
    dk <- cc_wmean(abs(sweep(R, 2, s, '/') - C[, k]), w)
    dk[!is.finite(dk)] <- Inf
    d[, k] <- dk
  }
  list(d = d, a = a)
}
# share of the genome (by arm length) whose arm differs from the arm consensus ca by >= delta copies at level Pl
cc_arm_mm <- function(Ra, ca, s, Pl, D, P){
  dev <- abs(sweep(Ra, 2, s, '/') - ca) * Pl
  cc_wmean((dev >= P$delta) + 0, D$alen)
}
cc_valley <- function(a, b, cd, D, P){
  k <- which(cd$keep)
  if(!length(k)) return(Inf)
  s <- matrixStats::colMedians((D$R[k, c(a, b), drop = FALSE] - cd$cb[k]) / (cd$ca[k] - cd$cb[k]), na.rm = TRUE)
  sum(s > P$valley_band[1] & s < P$valley_band[2]) / min(length(a), length(b))
}
cc_tightness <- function(cells, D, P){
  cw <- matrixStats::rowMedians(D$R, cols = cells, na.rm = TRUE); ca <- matrixStats::rowMedians(D$Ra, cols = cells, na.rm = TRUE)
  stats::median(cc_arm_mm(D$Ra[, cells, drop = FALSE], ca, cc_fit_scale(D$R[, cells, drop = FALSE], cw), stats::median(D$lev[cells]), D, P))
}
# arms with >= half of their length in accepted runs, with the sign of half a minus half b
cc_diff_arms <- function(cd, D){
  s <- tapply(D$wlen * cd$keep, D$warm, sum) / tapply(D$wlen, D$warm, sum); s <- s[D$arms]; a <- names(s)[s >= 0.5]
  if(!length(a)) return('-')
  sg <- tapply(cd$d * cd$keep, D$warm, function(v) stats::median(v[v != 0]))[a]
  paste0(a, sprintf('%+.1f', sg), collapse = ' ')
}

# ---------- candidates and the best accepted split ----------
cc_candidates <- function(cols, D, P, seed){
  Y <- t(pmin(D$R[, cols, drop = FALSE], P$cap)); Y[!is.finite(Y)] <- 1
  npc <- min(P$npc, length(cols) - 1L)
  pc <- stats::prcomp(Y, center = TRUE, rank. = npc)$x
  set.seed(seed); C <- list()
  v <- tryCatch(stats::kmeans(pc, 2, nstart = 25, iter.max = 100)$cluster == 1, error = function(e) NULL)
  if(!is.null(v)) C[['km2']] <- v
  for(j in seq_len(min(P$n_pc1d, ncol(pc)))){
    v <- tryCatch(stats::kmeans(pc[, j], 2, nstart = 10, iter.max = 100)$cluster == 1, error = function(e) NULL)
    if(!is.null(v)) C[[paste0('pc', j)]] <- v
  }
  hc <- stats::hclust(stats::dist(pc), 'ward.D2')
  for(k in P$hc_k[P$hc_k < length(cols)]){ ct <- stats::cutree(hc, k); for(g in seq_len(k)) C[[sprintf('hc%d.%d', k, g)]] <- ct == g }
  ca <- matrixStats::rowMedians(D$Ra, cols = cols, na.rm = TRUE); dv <- (D$Ra[, cols, drop = FALSE] - ca) * stats::median(D$lev[cols])
  for(a in seq_along(D$arms)){ C[[paste0('up_', D$arms[a])]] <- dv[a, ] >= P$delta; C[[paste0('dn_', D$arms[a])]] <- dv[a, ] <= -P$delta }
  C <- C[vapply(C, function(v){ s <- sum(v, na.rm = TRUE); s >= P$min_size && length(v) - s >= P$min_size }, TRUE)]
  C <- lapply(C, function(v){ v[is.na(v)] <- FALSE; v })
  key <- vapply(C, function(v){ if(v[1]) v <- !v; paste(which(v), collapse = ',') }, '')
  C[!duplicated(key)]
}
cc_best_split <- function(cols, D, P, seed){
  C <- cc_candidates(cols, D, P, seed)
  if(!length(C)) return(list(acc = FALSE, n_cand = 0L, n_pass = 0L, n_valley_fail = 0L, n_tight_fail = 0L, max_ext = 0))
  ev <- data.frame(cand = names(C), n1 = vapply(C, sum, 0L), n2 = vapply(C, function(v) sum(!v), 0L),
                   ext = vapply(C, function(v) cc_cons_diff(cols[v], cols[!v], D, P)$ext, 0), stringsAsFactors = FALSE, row.names = NULL)
  ev$pass <- ev$ext >= P$E; ev$valley <- NA_real_; ev$tight <- NA_real_
  for(i in which(ev$pass)){
    v <- C[[ev$cand[i]]]; a <- cols[v]; b <- cols[!v]; cd <- cc_cons_diff(a, b, D, P)
    ev$valley[i] <- cc_valley(a, b, cd, D, P)
    ev$tight[i] <- cc_tightness(if(length(a) <= length(b)) a else b, D, P)
  }
  ev$ok <- ev$pass & ev$valley <= P$valley_max & ev$tight <= P$tight_max; ev$ok[is.na(ev$ok)] <- FALSE
  cnt <- list(n_cand = nrow(ev), n_pass = sum(ev$pass), n_valley_fail = sum(ev$pass & ev$valley > P$valley_max, na.rm = TRUE),
              n_tight_fail = sum(ev$pass & ev$tight > P$tight_max, na.rm = TRUE), max_ext = max(ev$ext))
  if(!any(ev$ok)) return(c(list(acc = FALSE), cnt))
  okr <- ev[ev$ok, , drop = FALSE]
  b <- okr[order(-okr$ext, -pmin(okr$n1, okr$n2)), , drop = FALSE][1, ]
  c(list(acc = TRUE, v = C[[b$cand]], best = b), cnt)
}
# the seed of split number `step`: seed x 1000 + step, in double precision and wrapped into the integer range (seed = 1 gives
# 1000, 1001, ...; a large seed does not overflow)
cc_seed <- function(seed, step){
  s <- as.double(seed) * 1000 + step
  if(abs(s) > .Machine$integer.max) s <- s %% .Machine$integer.max
  as.integer(s)
}
cc_divide <- function(core_cols, D, P){
  queue <- list(core_cols); done <- list(); LOG <- list(); step <- 0L
  while(length(queue)){
    g <- queue[[1]]; queue <- queue[-1]
    if(length(g) < 2L * P$min_size || length(done) + length(queue) + 2L > P$max_clones){ done <- c(done, list(g)); next }
    bs <- cc_best_split(g, D, P, cc_seed(P$seed, step)); step <- step + 1L
    if(!bs$acc){
      done <- c(done, list(g))
      LOG[[length(LOG) + 1]] <- data.frame(step = step, n = length(g), accepted = FALSE, cand = '-', n1 = NA_integer_, n2 = NA_integer_,
                                           ext_Mb = round(bs$max_ext / 1e6, 1), valley = NA_real_, tight = NA_real_, n_cand = bs$n_cand,
                                           n_ext_pass = bs$n_pass, n_valley_fail = bs$n_valley_fail, n_tight_fail = bs$n_tight_fail, arms = '-')
      next
    }
    cd <- cc_cons_diff(g[bs$v], g[!bs$v], D, P)
    LOG[[length(LOG) + 1]] <- data.frame(step = step, n = length(g), accepted = TRUE, cand = bs$best$cand, n1 = bs$best$n1, n2 = bs$best$n2,
                                         ext_Mb = round(bs$best$ext / 1e6, 1), valley = round(bs$best$valley, 3), tight = round(bs$best$tight, 3),
                                         n_cand = bs$n_cand, n_ext_pass = bs$n_pass, n_valley_fail = bs$n_valley_fail,
                                         n_tight_fail = bs$n_tight_fail, arms = cc_diff_arms(cd, D))
    queue <- c(queue, list(g[bs$v], g[!bs$v]))
  }
  lab <- integer(ncol(D$R)); for(k in seq_along(done)) lab[done[[k]]] <- k
  list(lab = lab, log = if(length(LOG)) do.call(rbind, LOG) else NULL)
}

# ---------- refinement, merging, assignment ----------
cc_consensus <- function(lab, cols, D, M = D$R){
  ks <- sort(unique(lab[cols])); ks <- ks[ks > 0]
  C <- vapply(ks, function(k) matrixStats::rowMedians(M, cols = cols[lab[cols] == k], na.rm = TRUE), numeric(nrow(M)))
  C <- matrix(C, nrow(M)); colnames(C) <- ks
  C
}
cc_refine <- function(lab, cols, D){
  for(it in seq_len(CC_REFINE_ROUNDS)){
    C <- cc_consensus(lab, cols, D); dd <- cc_dist_fit(D$R[, cols, drop = FALSE], C, D$wlen)$d
    new <- as.integer(colnames(C))[max.col(-dd, ties.method = 'first')]
    if(all(new == lab[cols])) break
    lab[cols] <- new
  }
  lab
}
cc_merge <- function(lab, cols, D, P){
  ML <- list()
  repeat {
    ks <- sort(unique(lab[cols])); if(length(ks) < 2) break
    pr <- utils::combn(ks, 2); ex <- apply(pr, 2, function(p) cc_cons_diff(cols[lab[cols] == p[1]], cols[lab[cols] == p[2]], D, P)$ext)
    if(min(ex) >= P$E) break
    p <- pr[, which.min(ex)]
    ML[[length(ML) + 1]] <- data.frame(merged = paste(p, collapse = '+'), sizes = paste(sum(lab[cols] == p[1]), sum(lab[cols] == p[2]), sep = '+'),
                                       ext_Mb = round(min(ex) / 1e6, 1))
    lab[lab == p[2]] <- p[1]; lab <- cc_refine(lab, cols, D)
  }
  list(lab = lab, log = if(length(ML)) do.call(rbind, ML) else NULL)
}
cc_cluster_core <- function(core_cols, D, P){
  dv <- cc_divide(core_cols, D, P); lab <- cc_refine(dv$lab, core_cols, D); mg <- cc_merge(lab, core_cols, D, P); lab <- mg$lab
  sz <- table(lab[core_cols]); small <- as.integer(names(sz)[sz < P$min_size]); n_dissolved <- sum(lab[core_cols] %in% small)
  lab[lab %in% small] <- 0L
  # tightness of the final clones; loose clones are dissolved (their cells are assigned like non-core cells)
  ks <- sort(unique(lab[core_cols])); ks <- ks[ks > 0]
  tt <- vapply(ks, function(k) cc_tightness(core_cols[lab[core_cols] == k], D, P), 0)
  tight_log <- data.frame(clone = ks, core_cells = vapply(ks, function(k) sum(lab[core_cols] == k), 0L), tightness = tt,
                          dissolved = tt > P$tight_max)
  loose <- ks[tt > P$tight_max]; n_loose <- sum(lab[core_cols] %in% loose); lab[lab %in% loose] <- 0L
  list(lab = lab, core = core_cols[lab[core_cols] > 0], tree = dv$log, merges = mg$log, n_dissolved = n_dissolved, n_loose = n_loose,
       tight_log = tight_log)
}
cc_assign_all <- function(cl, D, P){
  cols <- cl$core; lab <- cl$lab
  C <- cc_consensus(lab, cols, D); Ca <- cc_consensus(lab, cols, D, D$Ra); ks <- as.integer(colnames(C))
  Pk <- vapply(ks, function(k) stats::median(D$lev[cols[lab[cols] == k]]), 0)
  n <- ncol(D$R); df <- cc_dist_fit(D$R, C, D$wlen); dd <- df$d; best <- max.col(-dd, ties.method = 'first')
  is_core <- seq_len(n) %in% cols
  best[is_core] <- match(lab[is_core], ks)  # core cells are measured against their own clone
  mm <- vapply(seq_len(n), function(j){ k <- best[j]
    cc_wmean(matrix((abs(D$Ra[, j] / df$a[j, k] - Ca[, k]) * Pk[k] >= P$delta) + 0), D$alen) }, 0)
  clone <- ks[best]
  # per-clone threshold = max(tau, the tau_q quantile of the clone's own core members' mismatch)
  tau_k <- vapply(seq_along(ks), function(i) max(P$tau, stats::quantile(mm[is_core & best == i], P$tau_q, names = FALSE)), 0)
  names(tau_k) <- ks
  nearest <- clone
  clone[!is_core & mm > tau_k[best]] <- 0L
  list(clone = clone, nearest = nearest, core = is_core, dist = dd[cbind(seq_len(n), best)], mismatch = mm, tau_k = tau_k)
}
# clones numbered by size (1 = largest); the map from the internal numbers
cc_relabel_map <- function(clone){
  sz <- sort(table(clone[clone > 0]), decreasing = TRUE)
  stats::setNames(seq_along(sz), names(sz))
}
cc_relabel <- function(clone){
  map <- cc_relabel_map(clone)
  out <- integer(length(clone)); out[clone > 0] <- map[as.character(clone[clone > 0])]
  out
}
