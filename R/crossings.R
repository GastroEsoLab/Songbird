# Crossings: overlapping fragment pairs that come from ONE molecule (1.18.0).
#
# Two fragments of one DNA molecule cannot overlap when Tn5 cuts both strands at each insertion. A Tn5 that cuts
# one strand only (a half-site) leaves two fragments of the same molecule whose ends cross by a few to a few
# hundred nucleotides. These pairs are counted as overlaps (count_fragment_pairs) although they need no second
# copy: they are the measured part of the term A of the block model (cell_block_model).
#
# How they are told from the overlaps of two different copies:
#   - For an overlapping pair, T is the upstream fragment and R the fragment whose start lies inside T. The
#     offset d = (untrimmed end of T) - (start of R) runs from 11 to L - 11, L = the untrimmed length of T.
#   - Pairs of two different molecules have no preferred offset: d is spread evenly over its range (up to the
#     local start density). Crossings of one molecule sit at the larger offsets; almost none has d of 13 to 30.
#   - So the pairs at 13-30 nt count the different-molecule pairs, and their expected share among all pairs at
#     13-250 nt is known: e(L) = 18 / (L - 23) for a flat density. The same offsets counted between two
#     DIFFERENT cells (no shared molecule) give the correction r of that flat value, per class of L.
#   - Crossing share s = 1 - sum over the cell's 13-30 pairs of 1 / (e(L) r) / (its pairs at 13-250), on the
#     same-orientation pairs with an upstream fragment of at least 60 nt (the share does not depend on orientation);
#     crossings X = s * (ALL pairs of the cell at 13-250, both orientations); rho = X / fragments.

CROSS_LMIN <- 60L                   # shortest upstream fragment (untrimmed) that is used

cross_dclass <- function(d) ifelse(d >= 13 & d <= 30, '13-30', ifelse(d >= 31 & d <= 250, '31-250',
                                                                      ifelse(d > 250, '>250', '11-12')))
# share of the offsets 13-30 among the offsets 13-250 that an upstream fragment of length L allows (flat density)
cross_null_share <- function(L) ifelse(L <= 261, 18 / (L - 23), 18 / 238)
cross_len_class <- function(L) pmin(L %/% 20L, 14L)

# Overlapping pairs (as count_fragment_pairs: the start of R inside T, more than nse after its start) between
# the upstream fragments ft and the reference fragments fr of one chromosome, by untrimmed length of T (L1, 262
# for all longer ones), offset class, same orientation and bin parity of R. Pairs that share an end are left
# out. okbin: logical per bin of the chromosome (bins that are used).
cross_pairs_chr <- function(ft, fr, okbin, bin_size, tag, nse){
  if(is.null(ft) || is.null(fr) || !nrow(ft) || !nrow(fr)) return(NULL)
  rb <- as.integer(fr$Start %/% bin_size) + 1L
  keep <- rb <= length(okbin)
  keep[keep] <- okbin[rb[keep]]
  fr <- fr[keep]; rb <- rb[keep]
  if(!nrow(fr)) return(NULL)
  h <- IRanges::findOverlaps(IRanges::IRanges(fr$Start, width = 1L),
                             IRanges::IRanges(ft$Start + nse + 1L, ft$Start + ft$Length - 1L))
  if(!length(h)) return(NULL)
  qi <- S4Vectors::queryHits(h); si <- S4Vectors::subjectHits(h)
  ne <- (ft$Start[si] + ft$Length[si]) != (fr$Start[qi] + fr$Length[qi])          # no shared end
  qi <- qi[ne]; si <- si[ne]
  if(!length(qi)) return(NULL)
  L <- ft$Length[si] + tag
  d <- ft$Start[si] + ft$Length[si] + tag - fr$Start[qi]
  data.table::data.table(L1 = pmin(L, 262L), dc = cross_dclass(d),
                         same = ft$Strandedness[si] == fr$Strandedness[qi],
                         odd = rb[qi] %% 2L == 1L)[, list(n = .N), by = list(L1, dc, same, odd)]
}

cross_sum <- function(x){
  x <- data.table::rbindlist(x)
  if(!nrow(x)) return(data.table::data.table(L1 = integer(0), dc = character(0), same = logical(0),
                                             odd = logical(0), n = integer(0)))
  x[, list(n = sum(n)), by = list(L1, dc, same, odd)]
}
# pairs within one cell (fA: list of fragment tables per chromosome; okA: list of used-bin vectors per chromosome)
cross_within <- function(fA, okA, bin_size, tag, nse){
  cross_sum(lapply(names(okA), function(ch) cross_pairs_chr(fA[[ch]], fA[[ch]], okA[[ch]], bin_size, tag, nse)))
}
# pairs between two cells: upstream fragments of A, reference fragments of B
cross_between <- function(fA, fB, okB, bin_size, tag, nse){
  cross_sum(lapply(intersect(names(fA), names(okB)),
                   function(ch) cross_pairs_chr(fA[[ch]], fB[[ch]], okB[[ch]], bin_size, tag, nse)))
}

# reference correction r per 20-nt class of L: observed 13-30 pairs / expected sum of e(L), from same-orientation
# pairs of different cells at 13-250. Classes without pairs are left out (their pairs are then not used).
cross_reference <- function(X){
  x <- X[same == TRUE & dc %in% c('13-30', '31-250') & L1 >= CROSS_LMIN]
  if(!nrow(x)) return(data.table::data.table(c = integer(0), obs = numeric(0), exp = numeric(0), r = numeric(0)))
  ref <- x[, list(obs = sum(n[dc == '13-30']), exp = sum(n * cross_null_share(L1))), by = list(c = cross_len_class(L1))]
  ref[, r := obs / exp]
  ref[is.finite(r) & r > 0][order(c)]
}

# crossing share of one cell from its within-cell table W and the reference
cross_estimate <- function(W, ref){
  w <- W[dc %in% c('13-30', '31-250') & L1 >= CROSS_LMIN]
  w[, c := cross_len_class(L1)]
  w <- merge(w, ref[, list(c, r)], by = 'c')
  one <- function(x){
    tot <- sum(x$n)
    if(tot == 0) return(NA_real_)
    i <- x$dc == '13-30'
    1 - sum(x$n[i] / (cross_null_share(x$L1[i]) * x$r[i])) / tot
  }
  c(s = one(w[same == TRUE]), s_all = one(w), W13_250 = sum(W$n[W$dc %in% c('13-30', '31-250')]))
}

# used bins of one cell as a list of logical vectors per chromosome ("chr1", ...)
cross_okbins <- function(chr, start, rows_ok, bin_size){
  b <- data.table::data.table(chr = as.character(chr), start = as.numeric(start))[rows_ok]
  b[, chr := ifelse(grepl('^chr', chr), chr, paste0('chr', chr))]
  b[, bin := as.integer(start %/% bin_size) + 1L]
  lapply(split(b, by = 'chr'), function(x){ v <- logical(max(x$bin)); v[x$bin] <- TRUE; v })
}

#' count_crossings
#'
#' Counts, per cell, the overlapping fragment pairs that come from one molecule ("crossings"): the measured part
#' of the term A of the block model (\code{cell_block_model}). A Tn5 that cuts one strand only leaves two
#' fragments of the same molecule whose ends cross; \code{count_fragment_pairs} counts them as overlaps although
#' they need no second copy.
#'
#' For an overlapping pair with upstream fragment T (untrimmed length L) and a fragment R that starts inside
#' it, the offset d = end of T - start of R lies between 11 and L - 11. Pairs of two different molecules have
#' no preferred offset; crossings almost never have d of 13 to 30. The pairs at 13-30 therefore count the
#' different-molecule pairs, and all pairs at 13-250 beyond their expected multiple are crossings:
#' \deqn{s = 1 - \frac{\sum_{13-30} 1 / (e(L)\, r_c)}{W_{13-250}}, \quad X = s \, W_{13-250}, \quad
#'       \rho = X / N}
#' with e(L) = 18 / (L - 23) (capped at L = 261), r_c the correction of this flat value per 20-nt class of L,
#' measured on the same offsets between \code{n_ref_pairs} pairs of different cells (stratified by fragment
#' length), and N the cell's fragments. The share s is measured on the cell's same-orientation pairs with an
#' upstream fragment of at least 60 nt (the sum and its denominator); the crossings X apply it to ALL pairs of
#' the cell at 13-250 nt (\eqn{W_{13-250}} in X: both orientations, every length). Only the autosomal bins of the
#' overlap fit (\code{overlap_bin_set}, without excluded arms) that pass the near-empty mask of the cell are used.
#'
#' The fragment files are read again (colData \code{bedpe_file}; they must be on disk), with the settings of the
#' run (\code{metadata()$songbird}): the object must hold cells of \code{process.batch} runs with the same settings.
#' The estimate was built and tested with \code{tag_overlap = 10} and \code{near_start_exclusion = 10}; other
#' settings are an error. Per cell the crossings are few (about 1 per 1,000 fragments), so \code{cell_block_model}
#' pools them per dispense block. \code{ploidy_correction} counts them itself when colData \code{cross_pairs} is
#' absent.
#'
#' @param sbird_sce songbird object of \code{process.batch} (bedpe input), with colData \code{bedpe_file} and
#'   \code{overlap_max_length}
#' @param cells cells to count (logical, indices or column names); NULL (default) = every cell with a fragment file,
#'   a length cap and at least \code{min_fragments}. The reference pairs are drawn from all such cells
#' @param min_fragments cells with fewer fragments in the used bins are not counted and are not reference cells
#'   (default 3e5)
#' @param n_ref_pairs largest number of pairs of different cells for the reference (default 60); the cells are
#'   paired within quartiles of their length cap, so fewer pairs are drawn when there are few cells
#' @param min_bin_fraction near-empty bin threshold (default 0.1; as in \code{cell_block_model})
#' @param seed seed of the draw of the reference pairs (the caller's random number state is restored)
#' @param n_cpu number of cores (default 4)
#'
#' @return the songbird object with colData \code{cross_fragments} (fragments in the used bins),
#'   \code{cross_pairs} (crossings X; NA for cells that were not counted), \code{cross_share} (s) and
#'   \code{cross_rho} (X per fragment), and \code{metadata(sbird_sce)$crossings}: the reference table, the number
#'   of reference pairs and of their pairs at 13-250, and the settings.
#' @examples
#' \dontrun{
#' # sbird_sce from process.batch(bedpes = bedpes, genome = "hg38"), with the bedpe files still on disk
#' sbird_sce <- count_crossings(sbird_sce, n_cpu = 8)
#' summary(sbird_sce$cross_rho)
#' }
#' @export
count_crossings <- function(sbird_sce, cells = NULL, min_fragments = 3e5, n_ref_pairs = 60L, min_bin_fraction = 0.1,
                            seed = 20261125L, n_cpu = 4L){
  an <- SummarizedExperiment::assayNames(sbird_sce)
  if(!('overlap_N' %in% an)) stop('count_crossings needs the assay overlap_N (process.batch with bedpe files)')
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!('bedpe_file' %in% names(cd))) stop('count_crossings needs colData bedpe_file (process.batch with bedpes)')
  calib_check_seed(seed)
  n_ref_pairs <- as.integer(n_ref_pairs)
  if(length(n_ref_pairs) != 1 || is.na(n_ref_pairs) || n_ref_pairs < 1) stop('count_crossings: n_ref_pairs must be a number >= 1')
  n <- ncol(sbird_sce)
  ids <- calib_ids(sbird_sce)
  st <- tryCatch(calib_run_settings(sbird_sce, ids, list()), error = function(e){
    stop('count_crossings: ', conditionMessage(e), ' (count_crossings takes the settings of the run from the ',
         'object: subset it to the cells of one process.batch run)', call. = FALSE)
  })
  tag <- as.integer(st$values$tag_overlap); nse <- as.integer(st$values$near_start_exclusion)
  dup_window <- st$values$dup_window
  if(tag != 10L || nse != 10L){
    stop('count_crossings: the crossing estimate is defined for tag_overlap = 10 and near_start_exclusion = 10 ',
         '(this run: ', tag, ', ', nse, ')')
  }
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(!all(c('chr', 'start', 'end') %in% names(rd))) stop('count_crossings needs rowData chr, start and end')
  idx <- block_used_rows(sbird_sce)
  if(length(idx) == 0) stop('count_crossings: no autosomal bins in overlap_bin_set')
  bin_size <- as.integer(max(rd$end - rd$start + 1, na.rm = TRUE))
  N <- as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE])
  keep <- bin_mask(N, min_bin_fraction)
  frags <- unname(colSums(ifelse(keep, N, 0), na.rm = TRUE))
  files <- as.character(cd$bedpe_file)
  ml <- if('overlap_max_length' %in% names(cd)) as.numeric(cd$overlap_max_length) else rep(NA_real_, n)
  usable <- !is.na(files) & nzchar(files) & files != 'NA' & is.finite(ml) & frags >= min_fragments
  sel <- which(usable & cell_index(sbird_sce, cells))
  if(length(sel) == 0){
    stop('count_crossings: no cell with a fragment file, a length cap (overlap_max_length) and at least ',
         min_fragments, ' fragments')
  }
  ref_cells <- which(usable)
  if(length(ref_cells) < 2) stop('count_crossings: at least 2 cells with ', min_fragments, ' fragments are needed for the reference')
  need <- sort(unique(c(sel, ref_cells)))
  absent <- need[!file.exists(files[need])]
  if(length(absent) > 0){
    stop('count_crossings: ', length(absent), ' fragment file(s) not found, e.g. ', files[absent[1]],
         '. The crossings are counted from the fragment files: run count_crossings() while they are on disk ',
         '(update colData bedpe_file if they were moved).')
  }
  chr_idx <- rd$chr[idx]; start_idx <- rd$start[idx]
  okb <- function(j) cross_okbins(chr_idx, start_idx, which(keep[, j]), bin_size)
  load <- function(j){
    fr <- load_overlap_fragments(files[j], ml[j], tag, dup_window, nse)
    if(is.null(fr) || !nrow(fr) || !('Strandedness' %in% names(fr))) return(NULL)
    split(fr[, list(Start, Length, Strandedness)], fr$Chr)
  }
  run <- function(X, FUN){
    out <- parallel::mclapply(X, function(z) tryCatch(FUN(z), error = function(e) e), mc.cores = n_cpu,
                              mc.preschedule = FALSE)
    # a worker that dies (memory) returns NULL: an error, never a shorter result
    bad <- vapply(out, function(o) is.null(o) || inherits(o, 'error') || inherits(o, 'try-error'), logical(1))
    if(any(bad)){
      o <- out[[which(bad)[1]]]
      stop('count_crossings: ', sum(bad), ' job(s) failed: ',
           if(is.null(o)) 'a worker died (memory?)' else if(inherits(o, 'error')) conditionMessage(o) else as.character(o))
    }
    out
  }

  # reference pairs: cells paired within quartiles of their length cap (similar fragment lengths), drawn before
  # any parallel work
  pr <- calib_with_seed(seed, {
    br <- unique(stats::quantile(ml[ref_cells], 0:4 / 4, names = FALSE))
    grp <- if(length(br) >= 2) cut(ml[ref_cells], br, include.lowest = TRUE) else factor(rep('all', length(ref_cells)))
    pp <- do.call(rbind, lapply(split(ref_cells, grp), function(v){
      v <- v[sample.int(length(v))]
      m <- floor(length(v) / 2)
      cbind(a = v[seq_len(m)], b = v[m + seq_len(m)])
    }))
    if(is.null(pp) || nrow(pp) == 0) pp <- matrix(ref_cells[1:2], 1, 2, dimnames = list(NULL, c('a', 'b')))
    pp[sample.int(nrow(pp), min(n_ref_pairs, nrow(pp))), , drop = FALSE]
  })
  RX <- run(seq_len(nrow(pr)), function(i){
    a <- pr[i, 1]; b <- pr[i, 2]
    fa <- load(a); fb <- load(b)
    if(is.null(fa) || is.null(fb)) return(cross_sum(list()))
    ka <- okb(a); kb <- okb(b)
    nm <- intersect(names(ka), names(kb))
    both <- lapply(stats::setNames(nm, nm), function(ch){
      m <- min(length(ka[[ch]]), length(kb[[ch]]))
      ka[[ch]][seq_len(m)] & kb[[ch]][seq_len(m)]
    })
    cross_sum(list(cross_between(fa, fb, both, bin_size, tag, nse), cross_between(fb, fa, both, bin_size, tag, nse)))
  })
  Xall <- cross_sum(RX)
  ref <- cross_reference(Xall)
  n_ref <- sum(Xall$n[Xall$same == TRUE & Xall$dc %in% c('13-30', '31-250')])
  if(nrow(ref) == 0) stop('count_crossings: the reference pairs gave no pairs at 13-250 nt')

  PC <- run(sel, function(j){
    fr <- load(j)
    if(is.null(fr)) return(c(s = NA_real_, s_all = NA_real_, W13_250 = NA_real_))
    cross_estimate(cross_within(fr, okb(j), bin_size, tag, nse), ref)
  })
  PC <- do.call(rbind, PC)
  if(is.null(PC) || nrow(PC) != length(sel)) stop('count_crossings: the per-cell results do not match the cells counted')
  X <- s <- rep(NA_real_, n)
  s[sel] <- PC[, 's']
  X[sel] <- PC[, 's'] * PC[, 'W13_250']
  sbird_sce$cross_fragments <- frags
  sbird_sce$cross_pairs <- X
  sbird_sce$cross_share <- s
  sbird_sce$cross_rho <- ifelse(frags > 0, X / frags, NA_real_)
  md <- S4Vectors::metadata(sbird_sce)
  md$crossings <- list(reference = as.data.frame(ref), n_ref_pairs = nrow(pr), ref_pairs_13_250 = n_ref,
                       params = list(min_fragments = min_fragments, min_bin_fraction = min_bin_fraction, seed = seed,
                                     tag_overlap = tag, near_start_exclusion = nse, dup_window = dup_window,
                                     bin_size = bin_size, cells = length(sel)))
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
