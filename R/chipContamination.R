# Contamination scorer for a DLP+ chip from exact-fragment twins (1.8.0). A library molecule of well b
# that ends up in the reads of well a (index hopping, or exchange between nearby wells) carries the same fragment
# (chromosome, both outer ends, read-1 strand) as b's own read of that molecule, if b sequenced it: a "twin".
# Twins are counted for all pairs of wells of a chip, chance coincidences are measured on pairs that share neither
# row nor column index, and the excess on shared rows and columns is split by a plate model into a hopping floor
# and a distance kernel.

#' Wells table of a chip
#'
#' The wells table of a chip for \code{count_twins}: one row per bedpe file, with the plate position read from the
#' cell ID (\code{well_position}). All wells of the chip should be given together (all experiments), because
#' twins are counted between every pair of wells.
#'
#' @param bedpes paths to the per-well bedpe files (\code{bedtools bamtobed -bedpe -mate1} output, optionally
#'   gzipped). Missing and empty files are allowed; they count as wells without fragments. NA paths (wells
#'   without a file) are allowed only with \code{cell_ids}, since the cell ID is otherwise read from the path.
#' @param experiment NULL, one value, or one value per file (e.g. the experiment or library name). Chance twins are
#'   measured per pair of experiments.
#' @param cell_ids NULL (the file name without \code{.bam.bedpe.gz}, \code{.bedpe.gz} or \code{.bedpe}, as
#'   \code{process.cell} names cells) or one ID per file
#' @param control NULL (no controls), one value, or one logical per file: TRUE for control wells (NTC or no-reagent
#'   wells). Controls are left out of the plate fit.
#' @param M read pairs sequenced per well: NULL, one value, one value per file, or a data.frame with columns
#'   \code{cell_id} and \code{M} (as returned by \code{well_exposure}; then \code{s} is also taken from its column
#'   \code{s} when \code{s} is NULL)
#' @param s share of each well's library that was sequenced (0-1): NULL, one value, one value per file, or a
#'   data.frame with columns \code{cell_id} and \code{s}
#' @param pattern regular expression with two groups (row, column) matched against the cell IDs
#'
#' @return a data.table with \code{cell_id}, \code{experiment}, \code{bedpe}, \code{row}, \code{column},
#'   \code{control}, \code{M} and \code{s} (NA where not given). Extra columns (e.g. a region label for
#'   \code{fit_chip_contamination(region = )}) can be added before \code{count_twins}.
#' @examples
#' \dontrun{
#' # every well of the chip, from all its experiments (samples); one experiment name per file
#' exposure <- well_exposure(read_well_metadata(hmmcopy_metrics = chip_hmmcopy_metrics))
#' wells <- chip_wells(chip_bedpes, experiment = chip_samples, M = exposure)
#' fit <- fit_chip_contamination(count_twins(wells, n_cpu = 16))
#' sbird_sce <- add_contamination(sbird_sce, fit)   # colData contam_hop, used by the block model
#' }
#' @export
chip_wells <- function(bedpes, experiment = NULL, cell_ids = NULL, control = NULL, M = NULL, s = NULL,
                       pattern = '-R([0-9]+)-C([0-9]+)'){
  bedpes <- as.character(bedpes)
  if(!length(bedpes)) stop('chip_wells: no bedpe files given')
  if(is.null(cell_ids)){
    if(anyNA(bedpes)) stop('chip_wells: ', sum(is.na(bedpes)), ' bedpe path(s) are NA; give cell_ids for wells ',
                           'without a file (the cell ID is otherwise read from the file name)')
    cell_ids <- sub('(\\.bam)?\\.bedpe(\\.gz)?$', '', basename(bedpes))
  }
  cell_ids <- as.character(cell_ids)
  if(length(cell_ids) != length(bedpes)) stop('chip_wells: cell_ids must have one ID per bedpe file')
  if(anyNA(cell_ids) || any(cell_ids == '')) stop('chip_wells: empty or NA cell IDs')
  dup <- unique(cell_ids[duplicated(cell_ids)])
  if(length(dup)) stop('chip_wells: ', length(dup), ' duplicated cell ID(s), e.g. "', dup[1], '"; every well must ',
                       'have its own ID')
  dupf <- unique(bedpes[!is.na(bedpes) & duplicated(bedpes)])
  if(length(dupf)) stop('chip_wells: ', length(dupf), ' bedpe file(s) given twice, e.g. "', dupf[1], '"; a file ',
                        'given twice would make all its fragments twins')
  wp <- well_position(cell_ids, pattern)
  bad <- which(is.na(wp$row) | is.na(wp$column))
  if(length(bad)) stop('chip_wells: no plate position (pattern "', pattern, '") in ', length(bad), ' cell ID(s), e.g. "',
                       cell_ids[bad[1]], '"; give cell_ids that end in -R<row>-C<column>, or another pattern')
  if(is.data.frame(M) && is.null(s) && 's' %in% names(M)) s <- M
  ctl <- chip_value(control, cell_ids, 'control')
  ctl <- if(all(is.na(ctl))) rep(FALSE, length(cell_ids)) else as.logical(ctl) %in% TRUE
  data.table::data.table(
    cell_id = cell_ids,
    experiment = as.character(chip_value(experiment, cell_ids, 'experiment')),
    bedpe = bedpes,
    row = wp$row,
    column = wp$column,
    control = ctl,
    M = as.numeric(chip_value(M, cell_ids, 'M')),
    s = as.numeric(chip_value(s, cell_ids, 's')))
}

# a per-well value from NULL (NA), one value, one value per well, or a data.frame keyed by cell_id
chip_value <- function(v, cell_ids, name){
  n <- length(cell_ids)
  if(is.null(v)) return(rep(NA, n))
  if(is.data.frame(v)){
    if(!all(c('cell_id', name) %in% names(v))) stop('chip_wells: ', name, ' given as a table needs the columns cell_id and ', name)
    return(v[[name]][match(cell_ids, as.character(v$cell_id))])
  }
  if(length(v) == 1) return(rep(v, n))
  if(length(v) != n) stop('chip_wells: ', name, ' must be NULL, a single value, one value per bedpe file or a table')
  v
}

# twin_keys: the sorted unique exact fragment keys of one bedpe file, as doubles (exact below 2^53).
# Kept: read pairs with both mates on the same chromosome (1-22, X, Y, with or without 'chr') and on opposite
# strands; start = min(start1, start2), length = max(end1, end2) - start, 0 < length <= max_length, start < 2^28.
# key = ((chr * 2^28 + start) * 2^11 + length) * 2 + (strand1 == '+'). NA, missing or empty files (also an empty
# .gz) give no keys. A malformed file is an error, not a silently shortened well: fread only warns when a line has
# the wrong number of fields (it stops there, or drops a last line), and positions must be numbers. Error messages
# never quote the file's lines.
twin_keys <- function(file, max_length = 2047L, autosomes_only = FALSE){
  if(is.na(file) || !file.exists(file) || file.size(file) == 0) return(numeric(0))
  x <- withCallingHandlers(
    tryCatch(data.table::fread(file, header = FALSE, sep = '\t', showProgress = FALSE, nThread = 1),
             error = function(e){
               # an empty gzipped file (or whitespace only) is a well without fragments
               if(grepl('^(File is empty|Input is either empty)', conditionMessage(e))) return(NULL)
               stop(e)
             }),
    warning = function(w){
      m <- conditionMessage(w)
      if(grepl('Stopped early|Discarded', m)){
        at <- regmatches(m, regexpr('line [0-9]+', m))
        nf <- regmatches(m, regexpr('Expected [0-9]+ fields but found [0-9]+', m))
        stop('bedpe file ', file, ': a line with the wrong number of fields',
             if(length(at)) paste0(' at ', at) else ' at the end', if(length(nf)) paste0(' (', nf, ')') else '',
             '; reading it would drop lines, so the file is not used (line contents not shown)', call. = FALSE)
      }
      invokeRestart('muffleWarning')
    })
  if(is.null(x) || !nrow(x)) return(numeric(0))
  if(ncol(x) < 10) stop('bedpe file ', file, ' has ', ncol(x), ' columns; 10 are needed (bedtools bamtobed -bedpe -mate1)')
  pos <- function(j){
    v <- x[[j]]
    if(is.numeric(v)) return(as.numeric(v))
    r <- suppressWarnings(as.numeric(v))
    nb <- sum(is.na(r) & !is.na(v))
    if(nb) stop('bedpe file ', file, ': ', nb, ' line(s) with a position that is not a number in column ', j, call. = FALSE)
    r
  }
  # 1.18.0: with autosomes_only, read pairs on chrX and chrY give no key (no sex chromosome in any estimate)
  chrs <- if(autosomes_only) as.character(1:22) else c(as.character(1:22), 'X', 'Y')
  c1 <- sub('^chr', '', as.character(x[[1]])); c2 <- sub('^chr', '', as.character(x[[4]]))
  ci <- match(c1, chrs)
  st <- pmin(pos(2), pos(5))
  len <- pmax(pos(3), pos(6)) - st
  s1 <- as.character(x[[9]]); s2 <- as.character(x[[10]])
  ok <- !is.na(ci) & c1 == c2 & s1 %in% c('+', '-') & s2 %in% c('+', '-') & s1 != s2 &
    len > 0 & len <= max_length & st >= 0 & st < 2^28
  ok[is.na(ok)] <- FALSE
  sort(unique(((ci[ok] * 2^28 + st[ok]) * 2^11 + len[ok]) * 2 + (s1[ok] == '+')))
}

# twin_chr: twins per pair of wells from the keys of chromosome ci (key range [ci 2^40, (ci + 1) 2^40)). Keys found
# in 2 or more wells form a sparse key x well incidence matrix X; crossprod(X) counts shared keys per pair. Returns
# sparse matrices for all shared keys and for keys in at most `cap` wells, the multiplicity table and the number of
# keys of the chromosome (for the completeness check).
twin_chr <- function(keys, ci, cap){
  NW <- length(keys)
  lo <- ci * 2^40; hi <- (ci + 1) * 2^40
  sl <- lapply(keys, function(v){
    if(!length(v)) return(numeric(0))
    r <- findInterval(c(lo, hi), v, left.open = TRUE)
    if(r[2] > r[1]) v[(r[1] + 1):r[2]] else numeric(0)
  })
  dt <- data.table::data.table(k = unlist(sl, use.names = FALSE), w = rep.int(seq_len(NW), lengths(sl)))
  rm(sl)
  nkeys <- nrow(dt)
  if(!nkeys) return(list(all = NULL, cap = NULL, mult = data.table::data.table(nw = integer(0), N = integer(0)), nkeys = 0))
  dt[, nw := .N, by = k]
  d <- dt[nw >= 2L]
  rm(dt)
  mult <- d[, list(nw = nw[1]), by = k][, .N, by = nw]
  tm <- function(dd){
    if(!nrow(dd)) return(NULL)
    ki <- match(dd$k, unique(dd$k))
    Matrix::crossprod(Matrix::sparseMatrix(i = ki, j = dd$w, x = 1, dims = c(max(ki), NW)))
  }
  list(all = tm(d), cap = tm(d[nw <= cap]), mult = mult, nkeys = nkeys)
}

#' Exact-fragment twins between the wells of a chip
#'
#' Counts exact-fragment twins between every pair of wells of a chip. Each well's read pairs become exact keys
#' (chromosome, fragment start, fragment length, read-1 strand); a key found in two wells is a twin. Only read pairs
#' with both mates on the same chromosome (1-22; also X and Y with \code{autosomes_only = FALSE}) and on opposite
#' strands are keyed; the fragment runs from the
#' smaller start to the larger end of the two mates, with 0 < length <= \code{max_length}. Keys found in more than
#' \code{cap} wells (pile-ups) are left out of \code{T} (on one test chip they doubled the chance twins) but are
#' kept in \code{T_all}. The bedpe files are read as they are (already deduplicated within the well by the
#' preprocessing); \code{load.preprocess.bed} filters are not applied. Missing and empty files (also an empty
#' \code{.gz}) give n = 0; a malformed file (a line with the wrong number of fields, or a position that is not a
#' number) stops the run rather than being read in part.
#'
#' Files are read in parallel (\code{n_cpu} workers) and twins are counted per chromosome (\code{chr_cores} workers
#' at a time) with a sparse matrix product. Memory: all keys are held as doubles (8 bytes per fragment, about 16 GB
#' for 2 G fragments) plus the workers' tables; a chip of 1,622 wells and 2.03 G fragments took 18 min. The run
#' stops if a worker fails or if the per-chromosome key counts do not add up to the total.
#'
#' @param wells wells table from \code{chip_wells} (needs \code{cell_id} and \code{bedpe}), or a vector of bedpe
#'   paths (passed to \code{chip_wells})
#' @param cap keys in more than \code{cap} wells are left out of \code{T}
#' @param max_length longest fragment keyed (at most 2047, the key's length field)
#' @param n_cpu workers for reading the files
#' @param chr_cores workers for counting (one chromosome each)
#' @param autosomes_only TRUE (the default from 1.18.0): only read pairs on chromosomes 1-22 are keyed, so that
#'   the hopped share of a well (\code{contam_hop}), which enters the block model, uses no sex chromosome. FALSE
#'   keys chrX and chrY too, as before 1.18.0
#'
#' @return a list of class \code{songbird_twins}:
#' \itemize{
#'   \item \code{T}: wells x wells matrix of shared keys found in 2 to \code{cap} wells (dimnames = cell IDs; the
#'     diagonal holds each well's keys shared with at least one other well);
#'   \item \code{T_all}: the same for all shared keys;
#'   \item \code{wells}: the input table plus \code{n}, the number of unique fragment keys per well (0 for empty
#'     or missing files);
#'   \item \code{multiplicity}: data.table of \code{wells_per_key} and \code{keys} (keys shared by 2 or more wells);
#'   \item \code{params}: cap, max_length, total keys, shared keys, number of wells, \code{autosomes_only} and
#'     run time.
#' }
#' @examples
#' \dontrun{
#' wells <- chip_wells(chip_bedpes, experiment = chip_samples, M = exposure)   # all wells
#' twins <- count_twins(wells, n_cpu = 16)
#' twins                                       # a short summary, no per-well values
#' fit <- fit_chip_contamination(twins)
#' }
#' @export
count_twins <- function(wells, cap = 6L, max_length = 2047L, n_cpu = 4L, chr_cores = 2L, autosomes_only = TRUE){
  t0 <- Sys.time()
  if(is.character(wells)) wells <- chip_wells(wells)
  wells <- data.table::as.data.table(wells)
  if(!all(c('cell_id', 'bedpe') %in% names(wells))) stop('count_twins: wells needs the columns cell_id and bedpe (see chip_wells)')
  if(anyDuplicated(wells$cell_id)) stop('count_twins: duplicated cell IDs in wells')
  cap <- as.integer(cap)
  if(length(cap) != 1 || is.na(cap) || cap < 2L) stop('count_twins: cap must be a number of wells >= 2')
  if(!is.numeric(max_length) || length(max_length) != 1 || max_length < 1 || max_length > 2047){
    stop('count_twins: max_length must be between 1 and 2047 (the key holds lengths below 2048)')
  }
  n_cpu <- max(1L, as.integer(n_cpu)); chr_cores <- max(1L, as.integer(chr_cores))
  if(!is.logical(autosomes_only) || length(autosomes_only) != 1 || is.na(autosomes_only)){
    stop('count_twins: autosomes_only must be TRUE or FALSE')
  }
  files <- as.character(wells$bedpe)
  NW <- length(files)
  if(NW < 2) stop('count_twins: at least 2 wells are needed')
  absent <- is.na(files) | !file.exists(files)
  if(any(absent)) warning('count_twins: ', sum(absent), ' bedpe file(s) missing; these wells get n = 0')

  keys <- parallel::mclapply(seq_len(NW), function(i) tryCatch(twin_keys(files[i], max_length, autosomes_only),
                                                              error = function(e) e),
                             mc.cores = n_cpu, mc.preschedule = FALSE)
  bad <- vapply(keys, function(k) is.null(k) || inherits(k, 'error') || inherits(k, 'try-error'), TRUE)
  if(any(bad)){
    i <- which(bad)[1]
    msg <- if(is.null(keys[[i]])) 'worker died' else if(inherits(keys[[i]], 'error')) conditionMessage(keys[[i]]) else as.character(keys[[i]])
    stop('count_twins: reading failed for ', sum(bad), ' file(s); the first is ', files[i], ': ', msg)
  }
  n <- as.numeric(lengths(keys))                     # doubles: a chip's key total can pass the integer range

  T_all <- matrix(0, NW, NW); T_cap <- matrix(0, NW, NW)
  mult <- list(); nk <- 0
  chrs <- seq_len(24)
  for(batch in split(chrs, ceiling(chrs / chr_cores))){
    res <- parallel::mclapply(batch, function(ci) tryCatch(twin_chr(keys, ci, cap), error = function(e) e),
                              mc.cores = min(chr_cores, length(batch)), mc.preschedule = FALSE)
    bad <- vapply(res, function(r) is.null(r) || inherits(r, 'error') || inherits(r, 'try-error'), TRUE)
    if(any(bad)){
      r <- res[[which(bad)[1]]]
      msg <- if(is.null(r)) 'worker died' else if(inherits(r, 'error')) conditionMessage(r) else as.character(r)
      stop('count_twins: twin counting failed for ', sum(bad), ' chromosome(s): ', msg)
    }
    for(r in res){
      if(!is.null(r$all)) T_all <- T_all + as.matrix(r$all)
      if(!is.null(r$cap)) T_cap <- T_cap + as.matrix(r$cap)
      mult[[length(mult) + 1]] <- r$mult
      nk <- nk + r$nkeys
    }
    rm(res)
  }
  if(nk != sum(n)) stop(sprintf('count_twins: keys per chromosome (%.0f) do not add up to all keys (%.0f)', nk, sum(n)))
  rm(keys)
  dimnames(T_all) <- dimnames(T_cap) <- list(wells$cell_id, wells$cell_id)
  mult <- data.table::rbindlist(mult)
  mult <- if(nrow(mult)) mult[, list(keys = sum(as.numeric(N))), keyby = list(wells_per_key = nw)] else
    data.table::data.table(wells_per_key = integer(0), keys = numeric(0))
  out_w <- data.table::copy(wells)
  data.table::set(out_w, j = 'n', value = as.numeric(n))
  structure(list(T = T_cap, T_all = T_all, wells = out_w, multiplicity = mult,
                 params = list(cap = cap, max_length = as.integer(max_length), n_keys = sum(n),
                               shared_keys = sum(mult$keys), wells = NW, autosomes_only = autosomes_only,
                               minutes = as.numeric(difftime(Sys.time(), t0, units = 'mins')))),
            class = 'songbird_twins')
}

#' Print a twin count
#'
#' Prints a short summary of a twin count (no per-well values).
#'
#' @param x output of \code{count_twins}
#' @param ... ignored
#'
#' @return \code{x}, invisibly
#' @export
print.songbird_twins <- function(x, ...){
  cat(sprintf('songbird_twins: %d wells, %.4g fragment keys, %.4g keys shared by >= 2 wells (cap %d wells)\n',
              x$params$wells, x$params$n_keys, x$params$shared_keys, x$params$cap))
  invisible(x)
}

# distance bins along a line: labels '1', '2', '3-4', ..., and '<last>+' (the floor bin)
chip_dist_labels <- function(breaks){
  c(paste0(utils::head(breaks, -1), ifelse(diff(breaks) > 1, paste0('-', breaks[-1] - 1), '')),
    paste0(utils::tail(breaks, 1), '+'))
}
chip_dist_bin <- function(d, breaks){
  i <- findInterval(d, breaks)
  i[i == 0] <- NA_integer_
  chip_dist_labels(breaks)[i]
}

# chip_phi: dispersion per region, Pearson chi2 / df, from ph (region, pairs, chi2 of the line pairs). The fit's df
# (n_line line pairs - n_par parameters) are shared out in proportion to each region's pairs; regions with df < 1
# get the chip-wide value, which is added as region '(all)'. Computed in doubles: pairs x df passes the integer
# range (2^31) on full chips, from about 46k line pairs.
chip_phi <- function(ph, n_line, n_par){
  n_line <- as.numeric(n_line); tot_df <- n_line - as.numeric(n_par)
  ph <- data.table::copy(data.table::as.data.table(ph))
  phi_glob <- if(tot_df >= 1) sum(ph$chi2) / tot_df else NA_real_
  ph[, df := if(n_line > 0) as.numeric(pairs) / n_line * tot_df else 0]
  ph[, phi := data.table::fifelse(df >= 1, chi2 / df, phi_glob)]
  rbind(ph, data.table::data.table(region = '(all)', pairs = as.integer(n_line), chi2 = sum(ph$chi2), df = tot_df,
                                   phi = phi_glob))
}

# region of each pair (a, b: row indices of W): one region (NULL), a wells column (shared value, else 'cross'), or
# a function(wells_a, wells_b)
chip_pair_region <- function(W, a, b, region){
  if(is.null(region)) return(rep('all', length(a)))
  if(is.function(region)){
    r <- as.character(region(W[a], W[b]))
    if(length(r) != length(a)) stop('fit_chip_contamination: the region function must return one region per pair')
  } else if(is.character(region) && length(region) == 1 && region %in% names(W)){
    va <- as.character(W[[region]][a]); vb <- as.character(W[[region]][b])
    r <- ifelse(!is.na(va) & !is.na(vb) & va == vb, va, 'cross')
  } else {
    stop('fit_chip_contamination: region must be NULL, the name of a column of twins$wells, or a function(wells_a, wells_b)')
  }
  r[is.na(r)] <- 'cross'
  r
}

#' Contamination of each well from the twins of a chip
#'
#' Splits the twins of a chip (\code{count_twins}) into chance, index hopping and exchange between nearby wells,
#' and gives each well the share of its fragments that are other wells' molecules.
#'
#' \strong{Pairs.} Each pair of wells is classed by chip geometry: \code{row} (same row), \code{col} (same column)
#' or \code{none} (no shared index). Along a shared line the distance is binned by \code{breaks} (default 1, 2,
#' 3-4, 5-9, 10-19, 20+); for \code{none} pairs the distance is the Chebyshev distance (1 = diagonal neighbour,
#' 2 = ring 2).
#'
#' \strong{Chance.} kappa per unordered pair of experiments = sum of twins / sum of n_a n_b over its \code{none}
#' pairs, when these hold at least \code{kappa_min_null} twins; otherwise the chip-wide value. Excess
#' E_ab = T_ab - kappa n_a n_b.
#'
#' \strong{Exposure.} x = M s (read pairs x share of the library sequenced) when \code{M} and \code{s} are known for
#' all wells in the fit; shares are then shares of foreign reads (\code{contam_scale = "foreign"}). Otherwise
#' x = n, the well's own fragment keys, and shares are observed twin shares (\code{"twin_share"}): a lower bound on
#' foreign DNA, smaller by the donor's sequenced share s, since a hopped molecule is seen as a twin only if the
#' donor sequenced it too. x = n stands in for M s only when the reads per unique fragment (M / n) are similar in
#' all wells; where duplication differs strongly between wells, the per-well twin shares are less accurate.
#'
#' \strong{Model.} On same-line pairs, E_ab = h_a x_b + h_b x_a + kernel[cls, region](distance bin) (x_a + x_b),
#' with h >= 0 each well's receiving (hopping) rate per class, and kernel >= 0 the extra exchange between nearby
#' wells on a line; the kernel is 0 in the last distance bin, which defines the hopping floor. Quasi-Poisson
#' weighted least squares (weights 1 / fitted mean), alternating a closed-form kernel step and a projected, damped
#' (0.5) Jacobi step for h with a ridge (\code{ridge} x the median information) towards the median h of the well's
#' line; wells with fewer than \code{min_pairs} pairs get the class median. Iterated until the largest change of h
#' relative to the largest h is below \code{tol}. The dispersion phi (Pearson chi2 / df) is estimated per region.
#' Exchange with diagonal and ring-2 neighbours (no shared index) is measured directly from their excess.
#'
#' \strong{Shares per well} (fractions of the well's fragment keys n), attributing each pair's excess to the two
#' wells in proportion to the donor's reads (equal rates both ways; direction is not identifiable):
#' \itemize{
#'   \item \code{contam_hop}: hopping floor, sum over row and column mates of h x donor reads;
#'   \item \code{contam_local}: observed excess above the hopping model on same-line pairs within the kernel range,
#'     clipped at 0; \code{contam_local_model}: the same from the fitted kernel;
#'   \item \code{contam_line} = \code{contam_hop} + \code{contam_local}: the robust total (the split between floor
#'     and local exchange is not well identified on clean rows);
#'   \item \code{contam_noindex}: excess with diagonal and ring-2 neighbours;
#'   \item \code{contam_total} = hop + local (model) + no-index; \code{contam_equal_split}: all line, diagonal and
#'     ring-2 excess split equally (an alternative attribution);
#'   \item \code{contam_z_local}, \code{contam_z_noindex}: excess / sqrt(phi x fitted mean), with the phi of each
#'     pair's region.
#' }
#' Twins see only molecules exchanged after amplification and donors present in the data, so all shares are lower
#' bounds. Control wells and \code{exclude} wells are left out of the fit as donors and recipients, as are wells
#' without fragments; their shares are NA. A share and its z-score are also NA (not assessed) for a well in the
#' fit that has no pairs of its type: \code{contam_hop} without row or column mates in the fit;
#' \code{contam_local}, \code{contam_local_model} and \code{contam_z_local} without line mates closer than the
#' floor bin; \code{contam_noindex} and \code{contam_z_noindex} without diagonal or ring-2 neighbours;
#' \code{contam_equal_split} without any of these. The sums \code{contam_line} and \code{contam_total} are then NA
#' too.
#'
#' @param twins output of \code{count_twins}
#' @param region NULL (one kernel per class for the whole chip), the name of a column of \code{twins$wells} (a
#'   pair's region is the shared value, else "cross"), or a function(wells_a, wells_b) of the two wells' rows of
#'   the wells table returning one region per pair
#' @param breaks lower edges of the distance bins; must start at 1; the last bin is the hopping floor
#' @param ridge ridge strength towards the line median, relative to the median information of a well
#' @param min_pairs wells with fewer same-line pairs get the median h of their class
#' @param max_iter maximum number of iterations
#' @param tol convergence: largest change of h relative to the largest h
#' @param kappa_min_null minimum number of twins on the null pairs of an experiment pair for its own kappa
#' @param exclude cell IDs left out of the fit (e.g. a known flood)
#'
#' @return a list:
#' \itemize{
#'   \item \code{wells}: per well \code{cell_id}, \code{experiment}, \code{row}, \code{column}, \code{control},
#'     \code{in_fit}, \code{n}, \code{x}, \code{mates_row}, \code{mates_col} (row and column mates in the fit),
#'     \code{h_row}, \code{h_col} and the \code{contam_*} shares above, plus \code{contam_scale};
#'   \item \code{pairs_near}: same-line pairs up to 2 apart and diagonal pairs, with the two wells' IDs and
#'     positions, \code{twins}, \code{twins_all}, \code{chance}, \code{excess}, \code{exposure} (x_a + x_b), the
#'     model parts (\code{hop}, \code{kernel}, the fitted mean \code{mu}) and \code{exchange_share} (excess above the
#'     hopping floor per neighbour, as a share of the two wells' fragments);
#'   \item \code{kernel}: \code{cls}, \code{region}, \code{dbin}, \code{d_lo}, \code{pairs}, \code{kernel},
#'     \code{floor} (the floor bins have kernel 0);
#'   \item \code{kappa}: chance per experiment pair (\code{experiment_pair}, \code{null_pairs}, \code{null_twins},
#'     \code{chance_pairs}, \code{kappa}, \code{source});
#'   \item \code{phi}: dispersion per region (\code{region}, \code{pairs}, \code{chi2}, \code{df}, \code{phi}),
#'     with the chip-wide value as region "(all)";
#'   \item \code{class_summary}: per class and distance bin (and "all"), pairs, twins, chance, enrichment
#'     (twins / chance) and rate (excess / exposure);
#'   \item \code{scale}: "foreign" or "twin_share"; \code{params}; \code{converged}.
#' }
#' @examples
#' \dontrun{
#' fit <- fit_chip_contamination(count_twins(wells, n_cpu = 16))   # wells from chip_wells()
#' fit$scale                   # "foreign" when M and s are known for every well in the fit
#' summary(fit$wells$contam_hop)
#' sbird_sce <- add_contamination(sbird_sce, fit)
#' }
#' @export
fit_chip_contamination <- function(twins, region = NULL, breaks = c(1, 2, 3, 5, 10, 20), ridge = 0.2,
                                   min_pairs = 5L, max_iter = 500L, tol = 1e-8, kappa_min_null = 30L,
                                   exclude = NULL){
  if(!inherits(twins, 'songbird_twins')) stop('fit_chip_contamination: twins must come from count_twins()')
  damp <- 0.5
  W <- data.table::copy(data.table::as.data.table(twins$wells))
  if(!all(c('cell_id', 'row', 'column', 'n') %in% names(W))) stop('fit_chip_contamination: twins$wells needs cell_id, row, column and n')
  NW <- nrow(W)
  if(!identical(dim(twins$T), c(NW, NW)) || !identical(dim(twins$T_all), c(NW, NW))) stop('fit_chip_contamination: twin matrices do not match the wells table')
  if(!is.null(rownames(twins$T)) && !identical(rownames(twins$T), as.character(W$cell_id))) stop('fit_chip_contamination: twin matrices are not in the order of the wells table')
  for(v in c('experiment', 'M', 's')) if(is.null(W[[v]])) W[, (v) := NA]
  if(is.null(W$control)) W[, control := FALSE]
  W[, `:=`(experiment = as.character(experiment), control = control %in% TRUE, M = as.numeric(M), s = as.numeric(s), n = as.numeric(n))]
  breaks <- sort(unique(as.integer(breaks)))
  if(length(breaks) < 2 || breaks[1] != 1L) stop('fit_chip_contamination: breaks must start at 1 and have at least 2 values')
  labs <- chip_dist_labels(breaks)
  floor_lab <- utils::tail(labs, 1)

  excluded <- W$cell_id %in% exclude
  if(length(setdiff(exclude, W$cell_id))) warning('fit_chip_contamination: ', length(setdiff(exclude, W$cell_id)), ' excluded cell ID(s) are not in the chip')
  fitw <- !W$control & !excluded & W$n > 0 & !is.na(W$row) & !is.na(W$column)
  fi <- which(fitw)
  if(length(fi) < 3) stop('fit_chip_contamination: fewer than 3 wells with fragments in the fit')
  pos <- paste(W$row[fi], W$column[fi])
  if(anyDuplicated(pos)) warning('fit_chip_contamination: ', sum(duplicated(pos)), ' well(s) share a plate position with another well; ',
                                 'pairs at the same position are left out')

  # exposure: x = M s when known for every well in the fit, else x = n (observed twin shares)
  foreign <- all(is.finite(W$M[fi]) & is.finite(W$s[fi]) & W$M[fi] > 0 & W$s[fi] > 0)
  if(!foreign && any(is.finite(W$M[fi]) & is.finite(W$s[fi]))){
    message('fit_chip_contamination: M and s are missing for some wells in the fit; using x = n (scale "twin_share")')
  }
  scale <- if(foreign) 'foreign' else 'twin_share'
  W[, `:=`(Mx = if(foreign) M else n, x = if(foreign) M * s else n)]

  # pair table (each unordered pair of wells in the fit once)
  k <- length(fi)
  P <- data.table::data.table(a = fi[sequence(seq_len(k - 1))], b = fi[rep.int(2:k, seq_len(k - 1))])
  P[, `:=`(tw = as.numeric(twins$T[cbind(a, b)]), tw_all = as.numeric(twins$T_all[cbind(a, b)]))]
  P[, `:=`(sr = W$row[a] == W$row[b], sc = W$column[a] == W$column[b])]
  P[, cls := data.table::fcase(sr & !sc, 'row', sc & !sr, 'col', !sr & !sc, 'none', default = 'both')]
  P <- P[cls != 'both']
  P[, `:=`(na = W$n[a], nb = W$n[b], xa = W$x[a], xb = W$x[b], Ma = W$Mx[a], Mb = W$Mx[b],
           dr = abs(W$row[a] - W$row[b]), dc = abs(W$column[a] - W$column[b]))]
  ex <- ifelse(is.na(W$experiment), 'NA', W$experiment)
  P[, ep := paste(pmin(ex[a], ex[b]), pmax(ex[a], ex[b]), sep = '|')]

  # chance per experiment pair from the pairs sharing no index
  ke <- P[cls == 'none', list(null_pairs = .N, null_twins = sum(tw), chance_pairs = sum(na * nb)), keyby = ep]
  k_glob <- if(nrow(ke) && sum(ke$chance_pairs) > 0) sum(ke$null_twins) / sum(ke$chance_pairs) else NA_real_
  if(!is.finite(k_glob)){
    warning('fit_chip_contamination: no pairs sharing neither row nor column; chance twins set to 0')
    k_glob <- 0
  }
  ke[, own := null_twins >= kappa_min_null & chance_pairs > 0]
  ke[, `:=`(kappa = data.table::fifelse(own, null_twins / chance_pairs, k_glob),
            source = data.table::fifelse(own, 'experiment_pair', 'global'))]
  P[, kchance := ke$kappa[match(ep, ke$ep)]]
  P[is.na(kchance), kchance := k_glob]
  P[, expct := kchance * na * nb]
  P[, `:=`(E = tw - expct, D = xa + xb)]
  P[, d := data.table::fifelse(cls == 'row', dc, data.table::fifelse(cls == 'col', dr, pmax(dr, dc)))]
  P[, dbin := chip_dist_bin(d, breaks)]
  P[, region := chip_pair_region(W, a, b, region)]

  # plate model on same-line pairs
  L <- P[cls %in% c('row', 'col') & D > 0]
  line_id <- list(row = W$row, col = W$column)
  h0 <- function(cl){
    f <- L[cls == cl & dbin == floor_lab]
    if(!nrow(f) && nrow(L[cls == cl])){
      warning('fit_chip_contamination: no same-', cl, ' pairs in the floor bin (', floor_lab, ' apart); the ', cl,
              ' hopping floor is not separated from local exchange')
      f <- L[cls == cl]
    }
    if(nrow(f) && sum(f$D) > 0) max(0, sum(f$E) / sum(f$D)) else 0
  }
  h <- list(row = rep(h0('row'), NW), col = rep(h0('col'), NW))
  L[, kap := 0]
  kt <- data.table::data.table(cls = character(0), region = character(0), dbin = character(0), k_new = numeric(0), pairs = integer(0))
  converged <- FALSE; rel <- NA_real_; it <- 0L
  for(it in seq_len(max_iter)){
    L[, hop := data.table::fifelse(cls == 'row', h$row[a] * xb + h$row[b] * xa, h$col[a] * xb + h$col[b] * xa)]
    L[, wt := 1 / pmax(expct + pmax(hop + kap * D, 0), 1)]
    # kernel step (per class, region and distance bin; the floor bin is fixed at 0)
    kt <- L[dbin != floor_lab, list(k_new = max(0, sum(wt * (E - hop) * D) / sum(wt * D^2)), pairs = .N), by = list(cls, region, dbin)]
    if(nrow(kt)) L[kt, on = c('cls', 'region', 'dbin'), kap := i.k_new]
    L[dbin == floor_lab, kap := 0]
    # h step (per class): projected Jacobi with a ridge towards the line median
    chg <- 0; scl <- 0
    for(cl in c('row', 'col')){
      f <- L[cls == cl]
      if(!nrow(f)) next
      w <- c(f$a, f$b); dd <- c(f$b, f$a); r <- rep(f$E - f$kap * f$D, 2)
      xw <- c(f$xa, f$xb); xd <- c(f$xb, f$xa); wt <- rep(f$wt, 2)
      hc <- h[[cl]]
      num <- rowsum(wt * (r - hc[dd] * xw) * xd, w); den <- rowsum(wt * xd^2, w); np <- tabulate(w, NW)
      ii <- as.integer(rownames(num))
      lines <- line_id[[cl]][ii]
      hl <- tapply(hc[ii], lines, stats::median)
      lam <- ridge * stats::median(den[, 1])
      new <- hc
      new[ii] <- pmax(0, (num[, 1] + lam * hl[as.character(lines)]) / (den[, 1] + lam))
      new[setdiff(seq_len(NW), ii[np[ii] >= min_pairs])] <- stats::median(new[ii])
      chg <- max(chg, max(abs(new - hc)[fi]))
      scl <- max(scl, max(abs(c(new[fi], hc[fi]))))
      h[[cl]] <- damp * new + (1 - damp) * hc
    }
    rel <- if(chg == 0) 0 else chg / max(scl, .Machine$double.xmin)
    if(rel < tol){ converged <- TRUE; break }
  }
  if(!converged) warning(sprintf('fit_chip_contamination: not converged after %d iterations (relative change of h %.2g)', max_iter, rel))
  L[, hop := data.table::fifelse(cls == 'row', h$row[a] * xb + h$row[b] * xa, h$col[a] * xb + h$col[b] * xa)]
  L[, mu := expct + pmax(hop + kap * D, 0)]

  # dispersion per region (parameters shared out in proportion to the pairs)
  npar <- data.table::uniqueN(c(L$a, L$b)) + nrow(kt)
  if(!nrow(kt)) kt <- data.table::data.table(cls = character(0), region = character(0), dbin = character(0), k_new = numeric(0), pairs = integer(0))
  ph <- chip_phi(L[, list(pairs = .N, chi2 = sum((tw - mu)^2 / pmax(mu, 1))), keyby = region], nrow(L), npar)
  phi_glob <- ph[region == '(all)', phi]
  if(!is.finite(phi_glob)) warning('fit_chip_contamination: too few pairs to estimate the dispersion; z-scores are NA')

  # per-pair model parts and per-well shares
  P[, kap := 0]
  if(nrow(kt)) P[kt, on = c('cls', 'region', 'dbin'), kap := i.k_new]
  P[cls %in% c('none') | dbin == floor_lab, kap := 0]
  P[, `:=`(ha = data.table::fcase(cls == 'row', h$row[a], cls == 'col', h$col[a], default = 0),
           hb = data.table::fcase(cls == 'row', h$row[b], cls == 'col', h$col[b], default = 0))]
  P[, hop := ha * xb + hb * xa]
  P[, `:=`(mu = expct + pmax(hop + kap * D, 0), resid_line = data.table::fifelse(cls %in% c('row', 'col'), E - hop, 0))]
  P[, typ := data.table::fcase(cls %in% c('row', 'col') & dbin != floor_lab, 'local', cls %in% c('row', 'col'), 'floor',
                               cls == 'none' & d == 1, 'diag', cls == 'none' & d == 2, 'ring2', default = 'other')]
  phr <- ph[region != '(all)']
  P[, phi_p := phr$phi[match(region, phr$region)]]
  P[is.na(phi_p), phi_p := phi_glob]
  two <- rbind(P[, list(w = a, Md = Mb, h_rec = ha, cls, typ, kap, E, D, mu, resid_line, phi_p)],
               P[, list(w = b, Md = Ma, h_rec = hb, cls, typ, kap, E, D, mu, resid_line, phi_p)])
  two[, inr := Md / pmax(D, 1)]
  hw <- two[, list(H_hop = sum((cls %in% c('row', 'col')) * h_rec * Md),
                   H_local = sum(kap * Md), H_local_obs = sum((typ == 'local') * resid_line * inr),
                   H_noindex = sum((typ %in% c('diag', 'ring2')) * E * inr),
                   H_eq = sum((typ %in% c('local', 'floor', 'diag', 'ring2')) * E * inr),
                   loc_X = sum((typ == 'local') * resid_line), loc_mu = sum((typ == 'local') * mu),
                   loc_v = sum((typ == 'local') * mu * phi_p),
                   ni_X = sum((typ %in% c('diag', 'ring2')) * E), ni_mu = sum((typ %in% c('diag', 'ring2')) * mu),
                   ni_v = sum((typ %in% c('diag', 'ring2')) * mu * phi_p),
                   n_line = sum(cls %in% c('row', 'col')), n_loc = sum(typ == 'local'),
                   n_ni = sum(typ %in% c('diag', 'ring2')), n_eq = sum(typ %in% c('local', 'floor', 'diag', 'ring2')),
                   mates_row = sum(cls == 'row'), mates_col = sum(cls == 'col')), keyby = w]
  rm(two)
  zsc <- function(X, mu, v){
    ph_bar <- ifelse(mu > 0, v / mu, phi_glob)
    X / sqrt(ph_bar * pmax(mu, 1))
  }
  m <- match(seq_len(NW), hw$w)
  nn <- pmax(W$n, 1)
  # a share or z-score is NA (not assessed) for wells outside the fit and for wells without pairs of its type
  has <- function(cnt){
    v <- hw[[cnt]][m]
    fitw & !is.na(v) & v > 0
  }
  sh <- function(v, cnt) ifelse(has(cnt), hw[[v]][m] / nn, NA_real_)
  out <- W[, list(cell_id, experiment, row, column, control, in_fit = fitw, n, x)]
  out[, `:=`(mates_row = ifelse(fitw, hw$mates_row[m], NA_integer_), mates_col = ifelse(fitw, hw$mates_col[m], NA_integer_),
             h_row = ifelse(fitw, h$row, NA_real_), h_col = ifelse(fitw, h$col, NA_real_))]
  out[, `:=`(contam_hop = sh('H_hop', 'n_line'), contam_local = pmax(sh('H_local_obs', 'n_loc'), 0),
             contam_local_model = sh('H_local', 'n_loc'), contam_noindex = sh('H_noindex', 'n_ni'),
             contam_equal_split = sh('H_eq', 'n_eq'))]
  out[, `:=`(contam_line = contam_hop + contam_local, contam_total = contam_hop + contam_local_model + contam_noindex)]
  out[, `:=`(contam_z_local = ifelse(has('n_loc'), zsc(hw$loc_X[m], hw$loc_mu[m], hw$loc_v[m]), NA_real_),
             contam_z_noindex = ifelse(has('n_ni'), zsc(hw$ni_X[m], hw$ni_mu[m], hw$ni_v[m]), NA_real_),
             contam_scale = scale)]
  data.table::setcolorder(out, c('cell_id', 'experiment', 'row', 'column', 'control', 'in_fit', 'n', 'x', 'mates_row',
                                 'mates_col', 'h_row', 'h_col', 'contam_hop', 'contam_local', 'contam_local_model',
                                 'contam_line', 'contam_noindex', 'contam_total', 'contam_equal_split',
                                 'contam_z_local', 'contam_z_noindex', 'contam_scale'))

  # near pairs (neighbour exchange), kernel, chance, class summary
  near <- P[(cls %in% c('row', 'col') & d <= 2) | typ == 'diag']
  near[, exchange_share := data.table::fifelse(cls %in% c('row', 'col'), E - hop, E) / pmax(D, 1) * (Ma + Mb) / pmax(na + nb, 1)]
  near <- near[, list(cell_a = W$cell_id[a], cell_b = W$cell_id[b], row_a = W$row[a], column_a = W$column[a],
                      row_b = W$row[b], column_b = W$column[b], cls, typ, d, dbin, region, twins = tw,
                      twins_all = tw_all, chance = expct, excess = E, exposure = D, hop, kernel = kap, mu,
                      exchange_share)]
  fl <- unique(L[, list(cls, region)])
  fl <- merge(fl, L[dbin == floor_lab, list(pairs = .N), by = list(cls, region)], by = c('cls', 'region'), all.x = TRUE)
  fl[is.na(pairs), pairs := 0L]
  kernel <- rbind(kt[, list(cls, region, dbin, pairs, kernel = k_new, floor = FALSE)],
                  fl[, list(cls, region, dbin = floor_lab, pairs, kernel = 0, floor = TRUE)])
  kernel[, d_lo := breaks[match(dbin, labs)]]
  data.table::setorder(kernel, cls, region, d_lo)
  data.table::setcolorder(kernel, c('cls', 'region', 'dbin', 'd_lo', 'pairs', 'kernel', 'floor'))
  kappa <- ke[, list(experiment_pair = ep, null_pairs, null_twins, chance_pairs, kappa, source)]
  cs_bin <- P[, list(pairs = .N, twins = sum(tw), twins_all = sum(tw_all), chance = sum(expct), excess = sum(E), exposure = sum(D)), by = list(cls, dbin)]
  cs_all <- P[, list(dbin = 'all', pairs = .N, twins = sum(tw), twins_all = sum(tw_all), chance = sum(expct), excess = sum(E), exposure = sum(D)), by = cls]
  cs <- rbind(cs_bin, cs_all)
  cs[, `:=`(enrichment = twins / chance, rate = excess / exposure)]
  cs[, `:=`(o1 = match(cls, c('row', 'col', 'none')), o2 = match(dbin, c(labs, 'all')))]
  data.table::setorder(cs, o1, o2)
  cs[, `:=`(o1 = NULL, o2 = NULL)]

  reg_desc <- if(is.null(region)) 'none' else if(is.function(region)) 'function' else region
  list(wells = out, pairs_near = near, kernel = kernel, kappa = kappa, phi = ph, class_summary = cs, scale = scale,
       params = list(breaks = breaks, floor = floor_lab, ridge = ridge, damp = damp, min_pairs = min_pairs,
                     max_iter = max_iter, tol = tol, iterations = it, relative_change = rel,
                     kappa_min_null = kappa_min_null, kappa_global = k_glob, phi_global = phi_glob,
                     region = reg_desc, exclude = exclude, wells_in_fit = length(fi), pairs = nrow(P),
                     line_pairs = nrow(L), cap = twins$params$cap,
                     autosomes_only = isTRUE(twins$params$autosomes_only)),
       converged = converged)
}

#' Add the contamination of each well to a songbird object
#'
#' Adds the per-well contamination shares of \code{fit_chip_contamination} to a songbird object, matching its
#' column names (cell IDs) to the wells' cell IDs. Cells not in the wells table get NA in every column; wells that
#' were left out of the fit (controls, \code{exclude}, no fragments) keep their plate position, \code{contam_n} and
#' \code{contam_scale} and get NA shares, z-scores and \code{contam_mates}. \code{contam_hop} is read by the block
#' model (\code{cell_block_model}). The kernel, chance, dispersion and class tables and the fit parameters go to
#' \code{metadata(sbird_sce)$contamination}.
#'
#' @param sbird_sce songbird object (SingleCellExperiment) whose column names are cell IDs
#' @param fit output of \code{fit_chip_contamination}
#'
#' @return the songbird object with colData \code{chip_row}, \code{chip_column}, \code{contam_n} (fragment keys),
#'   \code{contam_hop}, \code{contam_local}, \code{contam_line}, \code{contam_noindex}, \code{contam_total},
#'   \code{contam_z_local}, \code{contam_z_noindex}, \code{contam_mates} (row plus column mates in the fit) and
#'   \code{contam_scale}
#' @examples
#' \dontrun{
#' fit <- fit_chip_contamination(count_twins(wells, n_cpu = 16))   # wells: all wells of the chip
#' sbird_sce <- add_contamination(sbird_sce, fit)    # before ploidy_correction(): hopping per well
#' sbird_sce <- ploidy_correction(sbird_sce, g = g)
#' }
#' @export
add_contamination <- function(sbird_sce, fit){
  if(!is.list(fit) || is.null(fit$wells) || !all(c('cell_id', 'contam_line') %in% names(fit$wells))){
    stop('add_contamination: fit must come from fit_chip_contamination()')
  }
  cn <- colnames(sbird_sce)
  if(is.null(cn)) stop('add_contamination: sbird_sce needs column names (cell IDs)')
  w <- fit$wells
  m <- match(cn, w$cell_id)
  if(all(is.na(m))) warning('add_contamination: none of the cells is in the fit')
  get <- function(v) w[[v]][m]
  sbird_sce$chip_row <- get('row')
  sbird_sce$chip_column <- get('column')
  sbird_sce$contam_n <- get('n')
  sbird_sce$contam_hop <- get('contam_hop')
  sbird_sce$contam_local <- get('contam_local')
  sbird_sce$contam_line <- get('contam_line')
  sbird_sce$contam_noindex <- get('contam_noindex')
  sbird_sce$contam_total <- get('contam_total')
  sbird_sce$contam_z_local <- get('contam_z_local')
  sbird_sce$contam_z_noindex <- get('contam_z_noindex')
  sbird_sce$contam_mates <- get('mates_row') + get('mates_col')
  sbird_sce$contam_scale <- get('contam_scale')
  md <- S4Vectors::metadata(sbird_sce)
  md$contamination <- fit[c('kernel', 'kappa', 'phi', 'class_summary', 'scale', 'params', 'converged')]
  S4Vectors::metadata(sbird_sce) <- md
  sbird_sce
}
