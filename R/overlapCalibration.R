# Cross-cell calibration factor g and the per-cell copy offset F (QC modules 4 and 5 of 1.8.0).
#
# Model: the overlap rate of a well of N cells with k own copies is
#   C / E = g (k + N F - 1) / (k + N F),
# so a cell reads K = 1 / (1 - r/g) = k + F whole-cell overlap copies (r = sum C / sum E).
#   g : calibration factor of the overlap counts. fit_overlap_g_pairs() measures it from pairs of cells: overlaps
#       between the fragments of two different cells always come from different molecules, so their rate is g
#       itself, without any copy number or HMM state (fit_overlap_g selects cells and bins by HMM state).
#   F : extra copies per cell (foreign or contaminating DNA, residual artefacts). fit_offset_F() estimates it
#       from flat single cells, (a) with a guarded mixture over the {2, 4, 8} lattice or (b) from pairs of
#       G1 and G2 cells (F = 2 K_G1 - K_G2).

# evaluates expr with the RNG seeded, then restores the caller's RNG state
calib_with_seed <- function(seed, expr){
  genv <- globalenv()
  old <- if(exists('.Random.seed', envir = genv, inherits = FALSE)) get('.Random.seed', envir = genv) else NULL
  on.exit({
    if(is.null(old)){
      if(exists('.Random.seed', envir = genv, inherits = FALSE)) rm('.Random.seed', envir = genv)
    }else{
      assign('.Random.seed', old, envir = genv)
    }
  })
  set.seed(seed)
  expr
}

# stops unless seed is one number that set.seed() accepts (checked before any work is done)
calib_check_seed <- function(seed){
  if(!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) || abs(seed) > .Machine$integer.max){
    stop('seed must be one whole number with |seed| <= .Machine$integer.max')
  }
  invisible(seed)
}

# fragments per cell in the HMM bins: colData overlap_fragments (overlap_hmm), else the sum of overlap_N
calib_fragments <- function(sbird_sce){
  cd <- SummarizedExperiment::colData(sbird_sce)
  if('overlap_fragments' %in% names(cd)) return(as.numeric(cd$overlap_fragments))
  if(!('overlap_N' %in% SummarizedExperiment::assayNames(sbird_sce))){
    stop('needs colData overlap_fragments or the assay overlap_N')
  }
  idx <- hmm_rows(sbird_sce)
  unname(colSums(as.matrix(SummarizedExperiment::assay(sbird_sce, 'overlap_N')[idx, , drop = FALSE]), na.rm = TRUE))
}

# cell IDs (column names, or positions when the object has none)
calib_ids <- function(sbird_sce){
  ids <- colnames(sbird_sce)
  if(is.null(ids)) ids <- as.character(seq_len(ncol(sbird_sce)))
  ids
}

# the HMM bins (hmm_rows) as fragment-table keys "chr<chr>_<bin index>", with the bin size of the run
calib_bin_key <- function(sbird_sce){
  rd <- SummarizedExperiment::rowData(sbird_sce)
  if(!all(c('chr', 'start', 'end', 'overlap_bin_set') %in% names(rd))){
    stop('rowData needs chr, start, end and overlap_bin_set (process.batch with overlap = TRUE)')
  }
  bin_size <- max(rd$end - rd$start + 1, na.rm = TRUE)          # as estimate.ploidy
  if(!is.finite(bin_size) || bin_size %% TILE_BP != 0){
    stop('the bin size must be a multiple of ', TILE_BP, ' bp')
  }
  idx <- hmm_rows(sbird_sce)
  if(length(idx) == 0) stop('no HMM bins (autosomal overlap_bin_set)')
  bin <- as.integer((rd$start[idx] - 1) %/% bin_size + 1)
  list(id = paste0('chr', sub('^chr', '', as.character(rd$chr[idx])), '_', bin), bin_size = bin_size, idx = idx)
}

# The process.batch settings that rebuild the fragment sets: from metadata()$songbird (one element per run after
# cbind(), restricted to the runs holding cell_ids) where the argument is NULL, else the default.
# An argument that differs from the recorded value is used, with a warning; runs that differ need the argument.
# Returns the values, their source ('metadata', 'argument' or 'default'), the number of runs and the bin sizes.
calib_run_settings <- function(sbird_sce, cell_ids, given,
                               defaults = list(tag_overlap = 10L, dup_window = 0L, near_start_exclusion = 10L)){
  md <- tryCatch(S4Vectors::metadata(sbird_sce), error = function(e) list())
  runs <- md[names(md) %in% 'songbird']
  runs <- runs[vapply(runs, function(s) is.list(s) && (is.null(s$cells) || any(cell_ids %in% s$cells)), logical(1))]
  values <- list(); source <- character(0)
  for(p in names(defaults)){
    rec <- unique(as.numeric(unlist(lapply(runs, function(s) s[[p]]))))
    if(is.null(given[[p]])){
      if(length(rec) > 1){
        stop('the process.batch runs of these cells used different ', p, ' (', paste(rec, collapse = ', '),
             '): restrict cells and pool_cells to one run, or pass ', p)
      }
      values[[p]] <- if(length(rec) == 1) rec else defaults[[p]]
      source[p] <- if(length(rec) == 1) 'metadata' else 'default'
    }else{
      values[[p]] <- given[[p]]
      source[p] <- 'argument'
    }
    v <- values[[p]]
    if(!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 0) stop(p, ' must be one number >= 0')
    if(source[p] == 'argument' && length(rec) > 0 && any(rec != v)){
      warning(p, ' = ', v, ' differs from the value recorded by process.batch (',
              paste(rec, collapse = ', '), '): the rebuilt fragments and E will not match the object')
    }
  }
  list(values = values, source = source, n_runs = length(runs),
       bin_size = unique(as.numeric(unlist(lapply(runs, function(s) s$bin.size)))))
}

# draws the pairs of cells (call inside calib_with_seed). 'disjoint': consecutive cells of a shuffle (1-2, 3-4,
# ...), at most half the cells; 'reuse': distinct unordered pairs. A larger n_pairs at the same seed keeps the
# pairs of a smaller one and adds to them.
calib_draw_pairs <- function(elig, n_pairs, pairing){
  if(pairing == 'disjoint'){
    n_max <- length(elig) %/% 2
    if(n_pairs > n_max){
      message('fit_overlap_g_pairs: n_pairs capped at ', n_max, ' disjoint pairs (', length(elig),
              ' eligible cells); use pairing = "reuse" for more')
    }
    n_use <- min(n_pairs, n_max)
    sh <- elig[sample.int(length(elig))]
    matrix(sh[seq_len(2 * n_use)], ncol = 2, byrow = TRUE)
  }else{
    all_pr <- t(utils::combn(elig, 2))
    if(n_pairs > nrow(all_pr)){
      message('fit_overlap_g_pairs: n_pairs capped at ', nrow(all_pr), ', all pairs of the ', length(elig),
              ' eligible cells')
    }
    all_pr[sample.int(nrow(all_pr), min(n_pairs, nrow(all_pr))), , drop = FALSE]
  }
}

# a cell's all-pairs fragment set as process.batch builds it; NULL for empty files.
# max_length NA uses the cell's 99th percentile rule of estimate.ploidy.
load_overlap_fragments <- function(file, max_length, tag_overlap, dup_window, nse){
  bed <- suppressWarnings(load.preprocess.bed(file, tag_overlap, dup_window))
  if(!data.table::is.data.table(bed) || nrow(bed) <= 1 || !('Length' %in% names(bed))) return(NULL)
  if(!is.finite(max_length)){
    max_length <- min(max(bed$Length, na.rm = TRUE), stats::quantile(bed$Length, 0.99, names = FALSE))
  }
  if(!is.finite(max_length)) return(NULL)
  overlap_fragments(bed, max_length, nse)
}

# reads each bedpe once, in chunks as process.batch does. The start tiles of the cells
# pool_ids go into a new start pool (in the order of process.batch); the fragment tables of the cells `need`
# are kept. Returns list(pool, frag (one element per cell, NULL if not kept), n_pooled).
calib_read_cells <- function(files, max_length, pool_ids, need, tag_overlap, dup_window, nse, n_cpu){
  load_ids <- sort(unique(c(pool_ids, need)))
  pool <- new_start_pool()
  frag_list <- vector('list', length(files))
  n_pooled <- 0L
  chunks <- split(load_ids, ceiling(seq_along(load_ids) / max(1, 2 * n_cpu)))
  for(ch in chunks){
    out <- parallel::mclapply(ch, function(i){
      fr <- load_overlap_fragments(files[i], max_length[i], tag_overlap, dup_window, nse)
      list(tiles = if(!is.null(fr) && i %in% pool_ids) start_tile_counts(fr) else NULL,
           frag = if(i %in% need) fr else NULL)
    }, mc.cores = n_cpu)
    for(j in seq_along(ch)){
      o <- out[[j]]
      if(!is.list(o)){
        stop('fit_overlap_g_pairs: reading ', files[ch[j]], ' failed: ', paste(as.character(o), collapse = ' '))
      }
      if(!is.null(o$tiles)){
        pool_add(pool, o$tiles)
        n_pooled <- n_pooled + 1L
      }
      if(!is.null(o$frag)) frag_list[[ch[j]]] <- o$frag
    }
    rm(out)
  }
  list(pool = pool, frag = frag_list, n_pooled = n_pooled)
}

# a copy of the start pool with one fragment set's starts removed
pool_minus <- function(pool, frag){
  p2 <- new_start_pool()
  for(ch in ls(pool)) assign(ch, get(ch, envir = pool), envir = p2)
  tt <- start_tile_counts(frag)
  for(x in split(tt, by = 'Chr')){
    ch <- x$Chr[1]
    if(!exists(ch, envir = p2, inherits = FALSE)) next
    v <- get(ch, envir = p2)
    i <- x$tile <= length(v)                       # tiles beyond the pool (cell not pooled) have no starts
    v[x$tile[i]] <- pmax(v[x$tile[i]] - as.integer(x$n[i]), 0L)
    assign(ch, v, envir = p2)
  }
  p2
}

# C and E of one fragment set on the key bins; 0 where the set has no reference fragment,
# NA where the other cells have no starts in the bin
bin_CE <- function(frag, pool, bin_size, nse, key_id, ecol){
  cc <- count_fragment_pairs(frag, bin_size, nse)
  ee <- expected_pairs(frag, pool, bin_size, nse)
  mc <- match(key_id, paste0(cc$Chr, '_', cc$bin))
  me <- match(key_id, paste0(ee$Chr, '_', ee$bin))
  list(C = ifelse(is.na(mc), 0, cc$C[mc]), E = ifelse(is.na(me), 0, ee[[ecol]][me]))
}

#' cross_cell_CE
#'
#' Cross-cell overlap counts of one in-silico merge. The fragments of the
#' two cells are deduplicated together (\code{filter.bed}), then C and E are computed for the union and for each
#' cell's surviving fragments: \code{C_x = C(A u B) - C(A) - C(B)} and \code{E_x = E(A u B) - E(A) - E(B)}. E of
#' the union uses the pool minus the union's starts (as \code{expected_pairs} does), E(A) the pool minus B's
#' starts (and then A's), E(B) the pool minus A's, so all three share one density. Both cells' starts must be in
#' the pool.
#'
#' @param A,B fragment tables of the two cells (\code{overlap_fragments})
#' @param pool start pool of the run (\code{new_start_pool}, \code{pool_add}), including both cells
#' @param bin_size bin size (bp)
#' @param nse near-start exclusion (bp)
#' @param tol \code{filter.bed} tolerance of the joint deduplication
#' @param key_id bins to report, as "chr<chr>_<bin index>"
#' @param ecol 'E_panel' or 'E_mask'
#'
#' @return a data.frame per key bin: \code{C_x}, \code{E_x} and \code{ok} (all three expectations finite)
#' @noRd
cross_cell_CE <- function(A, B, pool, bin_size, nse, tol, key_id, ecol = 'E_panel'){
  cols <- c('Chr', 'Start', 'Length', 'Strandedness')
  prep <- function(x, lab){
    x <- data.table::copy(data.table::as.data.table(x))
    if(!('Strandedness' %in% names(x))) data.table::set(x, j = 'Strandedness', value = '+/-')
    x <- x[, cols, with = FALSE]
    data.table::set(x, j = 'cell', value = lab)
    x
  }
  AB <- rbind(prep(A, 1L), prep(B, 2L))
  data.table::set(AB, j = 'End', value = AB$Start + AB$Length)
  AB <- filter.bed(AB, tol = tol)
  data.table::set(AB, j = 'End', value = NULL)
  data.table::setorderv(AB, c('Chr', 'Start'))
  a <- AB[which(AB$cell == 1L), cols, with = FALSE]
  b <- AB[which(AB$cell == 2L), cols, with = FALSE]
  ab <- AB[, cols, with = FALSE]
  x_ab <- bin_CE(ab, pool, bin_size, nse, key_id, ecol)
  x_a <- bin_CE(a, pool_minus(pool, b), bin_size, nse, key_id, ecol)
  x_b <- bin_CE(b, pool_minus(pool, a), bin_size, nse, key_id, ecol)
  data.frame(bin = key_id, C_x = x_ab$C - x_a$C - x_b$C, E_x = x_ab$E - x_a$E - x_b$E,
             ok = is.finite(x_ab$E) & is.finite(x_a$E) & is.finite(x_b$E), stringsAsFactors = FALSE)
}

#' fit_overlap_g_pairs
#'
#' Fits the calibration factor g of the overlap counts from in-silico merges of pairs of cells (cross-cell g).
#' This is the first step of the default pipeline: \code{ploidy_correction} (block model, 1.18.0) needs g.
#' For each pair, both cells' bedpe files are re-read and their fragments deduplicated
#' together; the overlaps between the two cells are \code{C_x = C(A u B) - C(A) - C(B)}, with expectation
#' \code{E_x} from the same start density (\code{cross_cell_CE}). Fragments of two cells are always different
#' molecules, so \code{C_x / E_x} is g itself: no copy number, HMM state or cell-cycle label is involved. This
#' removes the circularity of \code{fit_overlap_g}, which selects cells and bins by HMM state at the g being
#' fitted. g = sum C_x / sum E_x over the pairs (ratio of sums), over the HMM bins (\code{hmm_rows}) where all
#' three expectations are finite.
#'
#' Eligible cells are those in \code{cells} with a bedpe file, at least \code{min_fragments} fragments in the
#' HMM bins, a \code{ploidy_source} other than "above_range" (set only by an earlier overlap HMM run), and a
#' place in the pool (\code{pool_cells}). At least 2 are needed.
#'
#' The start pool is rebuilt from the bedpe files of all cells (or \code{pool_cells}) with the package's pool
#' functions, as \code{process.batch} builds it, so that E matches the object's \code{overlap_E_*}. For this,
#' \code{tag_overlap}, \code{dup_window} and \code{near_start_exclusion} must be the values given to
#' \code{process.batch}: when an argument is not given (or NULL), the value recorded by \code{process.batch} in
#' \code{metadata(sbird_sce)$songbird} is used, and the default shown only when nothing is recorded; a given
#' value that differs from the recorded one is used with a warning. Each cell's length cap is colData
#' \code{overlap_max_length}. Only cells in the pool are paired: the expectation leaves each cell's own starts
#' out of the pool, which is only correct when they were added to it. An object combining several
#' \code{process.batch} runs (\code{cbind}) had one pool per run; restrict \code{cells} and \code{pool_cells} to
#' one run (a warning says when the pool cells span several runs).
#'
#' Pairs are drawn before any parallel work, so a run is reproducible for a given \code{seed}:
#' \itemize{
#'   \item \code{"disjoint"}: the eligible cells are shuffled and consecutive cells are paired (1-2, 3-4, ...);
#'     \code{n_pairs} is capped at half the eligible cells. The CI comes from a bootstrap over pairs.
#'   \item \code{"reuse"}: \code{n_pairs} distinct unordered pairs are drawn from all pairs of eligible cells,
#'     so cells may recur. The CI comes from a cell-cluster bootstrap (cells resampled; each pair weighted by
#'     the product of its cells' multiplicities).
#' }
#' In both, a larger \code{n_pairs} at the same seed keeps the pairs of a smaller one and adds to them.
#' In one test experiment 12 disjoint pairs gave half-widths of 0.1-0.2\%; in another, with a larger spread
#' between merges, a half-width of 0.25\% needed about 25-100 pairs. g differs between cell lines (hTERT 0.965 vs
#' HEK 0.971), so it is fitted per experiment. Runtime: about 3-5 min per experiment at 4-8 cores (the pool needs
#' every cell's bedpe file); memory about 0.5 GB per worker for hg38.
#'
#' @param sbird_sce songbird object from \code{process.batch(overlap = TRUE)} with colData \code{bedpe_file}
#'   (the files must still exist at those paths; update the column if they were moved)
#' @param n_pairs number of pairs (merges), chosen by the user (default 12)
#' @param cells cells that may be paired (logical, indices or column names); NULL = all
#' @param min_fragments minimum number of fragments in the HMM bins for a cell to be paired (default 3e5;
#'   colData \code{overlap_fragments}, else the sum of \code{overlap_N} over the HMM bins)
#' @param pairing 'disjoint' (default: each cell in at most one pair) or 'reuse'
#' @param B number of bootstrap resamples (default 1000)
#' @param seed random seed for the pairs and the bootstrap (default 7; the caller's RNG state is restored)
#' @param expectation 'panel' (default) or 'mask' expected counts
#' @param tag_overlap,dup_window as given to \code{process.batch} (missing or NULL: the recorded value);
#'   \code{dup_window} is also the tolerance of the joint deduplication of each merge
#' @param near_start_exclusion as given to \code{process.batch} (missing or NULL: the recorded value)
#' @param pool_cells cells whose fragment starts make up the pool (logical, indices or column names); NULL = all
#'   cells with a bedpe file, as in \code{process.batch}. Eligible cells outside the pool are not paired.
#' @param n_cpu number of cores (default 4)
#'
#' @return a list: \code{g}, \code{lo}, \code{hi} (95\% percentile CI), \code{se} (bootstrap SD),
#'   \code{n_pairs}, \code{n_cells} (distinct cells in the pairs), \code{pairing}, \code{pairs} (data.frame
#'   with \code{cell_a}, \code{cell_b}, \code{C_x}, \code{E_x}, \code{g_pair}, \code{frags_a}, \code{frags_b},
#'   \code{bins}), \code{boot} (bootstrap values) and \code{params} (the arguments and settings used, with
#'   \code{settings_source} saying where each setting came from, the bin size, the numbers of eligible and
#'   pooled cells and of \code{process.batch} runs, and the number of HMM bins). Pass \code{g} to
#'   \code{ploidy_correction(g = )}, \code{cell_overlap_summary(g = )} and the other functions that take g. The
#'   whole list is also accepted by \code{ploidy_correction} with the default method "block",
#'   \code{cell_block_model}, \code{fit_offset_F}, \code{cell_offset_F}, \code{ploidy_call} and
#'   \code{ploidy_reachability}; the other functions need the number \code{$g}.
#' @examples
#' \dontrun{
#' bedpes <- list.files('individualBams', pattern = 'bedpe', full.names = TRUE)
#' sbird_sce <- process.batch(bedpes = bedpes, genome = 'hg38')
#' gfit <- fit_overlap_g_pairs(sbird_sce, n_pairs = 40, n_cpu = 8)
#' c(g = gfit$g, lo = gfit$lo, hi = gfit$hi)
#' sbird_sce <- ploidy_correction(sbird_sce, g = gfit$g)
#' }
#' @export
fit_overlap_g_pairs <- function(sbird_sce, n_pairs = 12L, cells = NULL, min_fragments = 3e5,
                                pairing = c('disjoint', 'reuse'), B = 1000L, seed = 7L, expectation = 'panel',
                                tag_overlap = 10L, dup_window = 0L, near_start_exclusion = 10L,
                                pool_cells = NULL, n_cpu = 4L){
  given <- list(tag_overlap = if(missing(tag_overlap)) NULL else tag_overlap,
                dup_window = if(missing(dup_window)) NULL else dup_window,
                near_start_exclusion = if(missing(near_start_exclusion)) NULL else near_start_exclusion)
  pairing <- match.arg(pairing)
  expectation <- match.arg(expectation, c('panel', 'mask'))
  ecol <- paste0('E_', expectation)
  if(!is.numeric(n_pairs) || length(n_pairs) != 1 || !is.finite(n_pairs) || n_pairs < 1){
    stop('n_pairs must be one positive number')
  }
  n_pairs <- as.integer(n_pairs)
  if(!is.numeric(B) || length(B) != 1 || !is.finite(B) || B < 1) stop('B must be one number >= 1')
  calib_check_seed(seed)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!('bedpe_file' %in% names(cd))) stop('fit_overlap_g_pairs needs colData bedpe_file (process.batch with bedpes)')
  n <- ncol(sbird_sce)
  ids <- calib_ids(sbird_sce)
  bk <- calib_bin_key(sbird_sce)
  files <- as.character(cd$bedpe_file)
  has_file <- !is.na(files) & nzchar(files) & files != 'NA'
  ml <- if('overlap_max_length' %in% names(cd)) as.numeric(cd$overlap_max_length) else rep(NA_real_, n)
  frags <- calib_fragments(sbird_sce)
  above <- if('ploidy_source' %in% names(cd)) cd$ploidy_source %in% 'above_range' else rep(FALSE, n)
  elig <- which(cell_index(sbird_sce, cells) & has_file & is.finite(frags) & frags >= min_fragments & !above)
  in_pool <- which(cell_index(sbird_sce, pool_cells) & has_file)
  # expected_pairs and pool_minus take a cell's own starts out of the pool: a cell outside it would lose the
  # other cells' starts at its own tiles (E too low, g too high)
  out_pool <- setdiff(elig, in_pool)
  if(length(out_pool) > 0){
    message('fit_overlap_g_pairs: ', length(out_pool), ' eligible cell(s) outside pool_cells are not paired')
    elig <- intersect(elig, in_pool)
  }
  if(length(elig) < 2){
    stop('fit_overlap_g_pairs: ', length(elig), ' eligible cell(s) (>= ', min_fragments,
         ' fragments, a bedpe file, not above range, in the pool); at least 2 are needed')
  }

  # the process.batch settings of these cells
  st <- calib_run_settings(sbird_sce, ids[union(in_pool, elig)], given)
  tag_overlap <- st$values$tag_overlap
  dup_window <- st$values$dup_window
  near_start_exclusion <- st$values$near_start_exclusion
  if(length(st$bin_size) > 0 && any(st$bin_size != bk$bin_size)){
    warning('the bin size of rowData (', bk$bin_size, ') differs from metadata()$songbird$bin.size (',
            paste(st$bin_size, collapse = ', '), ')')
  }
  if(st$n_runs > 1){
    warning('the pool cells come from ', st$n_runs, ' process.batch runs, each of whose E used its own pool: ',
            'restrict cells and pool_cells to one run (metadata()$songbird cells)')
  }

  # the pairs and the bootstrap seed, drawn before any parallel work
  drawn <- calib_with_seed(seed, list(pr = calib_draw_pairs(elig, n_pairs, pairing),
                                      boot_seed = sample.int(.Machine$integer.max, 1L)))
  pr <- drawn$pr

  # one read per file: start tiles of the pool cells, fragment tables of the paired cells
  need <- sort(unique(as.vector(pr)))
  load_ids <- sort(unique(c(in_pool, need)))
  missing_f <- load_ids[!file.exists(files[load_ids])]
  if(length(missing_f) > 0){
    stop(length(missing_f), ' bedpe file(s) not found, e.g. ', files[missing_f[1]],
         '. Update colData bedpe_file if the files were moved, or restrict pool_cells (pairs come from the pool).')
  }
  rd <- calib_read_cells(files, ml, in_pool, need, tag_overlap, dup_window, near_start_exclusion, n_cpu)
  pool <- rd$pool
  frag_list <- rd$frag

  res <- parallel::mclapply(seq_len(nrow(pr)), function(m){
    fa <- frag_list[[pr[m, 1]]]; fb <- frag_list[[pr[m, 2]]]
    if(is.null(fa) || is.null(fb)) return(NULL)
    x <- cross_cell_CE(fa, fb, pool, bk$bin_size, near_start_exclusion, dup_window, bk$id, ecol)
    c(C_x = sum(x$C_x[x$ok]), E_x = sum(x$E_x[x$ok]), bins = sum(x$ok))
  }, mc.cores = n_cpu, mc.preschedule = FALSE)
  good <- vapply(res, function(z) is.numeric(z) && length(z) == 3, logical(1))
  if(any(!good)){
    warning('fit_overlap_g_pairs: ', sum(!good), ' pair(s) failed and were left out')
  }
  if(!any(good)) stop('fit_overlap_g_pairs: no pair could be scored')
  M <- do.call(rbind, res[good])
  pairs <- data.frame(cell_a = ids[pr[good, 1]], cell_b = ids[pr[good, 2]], C_x = M[, 'C_x'], E_x = M[, 'E_x'],
                      g_pair = M[, 'C_x'] / M[, 'E_x'], frags_a = frags[pr[good, 1]], frags_b = frags[pr[good, 2]],
                      bins = as.integer(M[, 'bins']), stringsAsFactors = FALSE)
  rownames(pairs) <- NULL
  g <- sum(pairs$C_x) / sum(pairs$E_x)

  # bootstrap: over pairs (disjoint) or over cells (reuse)
  np <- nrow(pairs)
  boot <- calib_with_seed(drawn$boot_seed, {
    if(pairing == 'disjoint'){
      replicate(B, { i <- sample.int(np, replace = TRUE); sum(pairs$C_x[i]) / sum(pairs$E_x[i]) })
    }else{
      u <- unique(c(pairs$cell_a, pairs$cell_b))
      ia <- match(pairs$cell_a, u); ib <- match(pairs$cell_b, u)
      replicate(B, {
        mult <- tabulate(sample.int(length(u), replace = TRUE), length(u))
        w <- mult[ia] * mult[ib]
        if(sum(w * pairs$E_x) > 0) sum(w * pairs$C_x) / sum(w * pairs$E_x) else NA_real_
      })
    }
  })
  ci <- as.numeric(stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE, names = FALSE))
  list(g = g, lo = ci[1], hi = ci[2], se = stats::sd(boot, na.rm = TRUE), n_pairs = np,
       n_cells = length(unique(c(pairs$cell_a, pairs$cell_b))), pairing = pairing, pairs = pairs, boot = boot,
       params = list(expectation = expectation, tag_overlap = tag_overlap, dup_window = dup_window,
                     near_start_exclusion = near_start_exclusion, settings_source = st$source,
                     bin_size = bk$bin_size, min_fragments = min_fragments, n_pairs_requested = n_pairs, B = B,
                     seed = seed, n_eligible = length(elig), n_pool_cells = rd$n_pooled, n_runs = st$n_runs,
                     n_bins = length(bk$id)))
}

# ---- offset F, 5a: the label-free mixture ----

# EM fit of log r_i ~ sum_s pi_s N(log g + log((s + F_s - 1)/(s + F_s)), sig_s^2 + 1/C_i) at a fixed F.
# model 'add': F_s = F; 'scale': F_s = F s / 2 (contamination-type). shared = TRUE: one sigma for all states.
offset_mix_fit <- function(r, Cn, g, F, model = 'add', states = c(2, 4, 8), iters = 60, sig0 = 0.02,
                           sd_floor = 0.004, shared = FALSE){
  Fs <- if(model == 'add') rep(F, length(states)) else F * states / 2
  mu <- log(g) + log(pmax((states + Fs - 1) / (states + Fs), 1e-6))
  x <- log(r); pois <- 1 / pmax(Cn, 1)                         # Poisson variance of log r ~ 1/C
  n <- length(x); K <- length(states)
  # cells x states, stored column-major as vectors (faster than matrices in this inner loop)
  D <- rep(x, K) - rep(mu, each = n)
  P <- rep(pois, K)
  R2 <- D^2 - P
  lik <- function(pi, sig){
    L <- rep(pi, each = n) * stats::dnorm(D, 0, sqrt(rep(sig^2, each = n) + P))
    dim(L) <- c(n, K)
    L
  }
  pi <- rep(1 / K, K); sig <- rep(sig0, K)
  for(it in seq_len(iters)){
    L <- lik(pi, sig)
    W <- L / pmax(rowSums(L), 1e-300)
    pi_new <- pmax(colMeans(W), 1e-4); pi_new <- pi_new / sum(pi_new)
    if(shared){
      sig_new <- rep(max(sd_floor, sqrt(max(sum(W * R2) / n, 0))), K)
    }else{
      sw <- colSums(W)
      upd <- sw > 1
      s_new <- sqrt(pmax(colSums(W * R2) / sw, 0))
      sig_new <- sig
      sig_new[upd] <- pmax(sd_floor, s_new[upd])
    }
    # converged: further iterations would change nothing at double precision
    done <- max(abs(pi_new - pi)) < 1e-12 && max(abs(sig_new - sig)) < 1e-12
    pi <- pi_new; sig <- sig_new
    if(done) break
  }
  L <- lik(pi, sig)
  tot <- rowSums(L)
  list(ll = sum(log(pmax(tot, 1e-300))), pi = pi, sig = sig, W = L / pmax(tot, 1e-300))
}

# profile log-likelihood over an F grid
offset_profile <- function(r, Cn, g, grid, states, model = 'add', shared = FALSE){
  vapply(grid, function(F) offset_mix_fit(r, Cn, g, F, model = model, states = states, shared = shared)$ll, numeric(1))
}

# argmax and 95% interval (ll >= max - drop) of a profile log-likelihood over a grid x, and whether the argmax
# (best_edge) or the interval (ci_edge) reaches the first or last grid point
calib_profile_ci <- function(x, ll, drop = 1.92){
  i <- which.max(ll)
  inn <- which(ll >= ll[i] - drop)
  list(best = x[i], lo = min(x[inn]), hi = max(x[inn]), best_edge = i %in% c(1, length(x)),
       ci_edge = any(inn %in% c(1, length(x))))
}

# the guards of the mixture fit of F: the per-state and shared-sigma fits must agree both
# ways (each argmax inside the other's interval), an argmax at the F grid edge is not unimodal, and a joint-g
# interval touching the g grid edge fails the g guard
offset_guards <- function(n_max, F_edge, n4, min_g2, g, g_lo, g_hi, g_edge, F_hat, F_lo, F_hi, F_shared,
                          F_shared_lo, F_shared_hi, sig_G1, v_G1){
  c(unimodal = n_max <= 1 && !F_edge,
    g2_cells = n4 >= min_g2,
    g_in_ci = g >= g_lo && g <= g_hi && !g_edge,
    shared_agree = (F_shared >= F_lo && F_shared <= F_hi) && (F_hat >= F_shared_lo && F_hat <= F_shared_hi),
    sig_g1 = sig_G1 < 0.05,
    g1_at_2 = is.finite(v_G1) && abs(v_G1 - 2) < 0.2)
}

# reason reported for the first failing guard, in this order
OFFSET_REASONS <- c(g2_cells = 'insufficient_G2', unimodal = 'multimodal', g_in_ci = 'g_mismatch',
                    shared_agree = 'disagree', sig_g1 = 'sigma_G1', g1_at_2 = 'G1_not_2')

# the guarded mixture fit of F (guards in offset_guards); add-vs-scale dAIC reported
offset_F_guarded <- function(r, Cn, g, grid, states, g_range, g_step, min_g2, ids){
  i2 <- match(2, states); i4 <- match(4, states)
  ll <- offset_profile(r, Cn, g, grid, states)
  pf <- calib_profile_ci(grid, ll)
  Fh <- pf$best; F_edge <- pf$best_edge
  pk <- which(diff(sign(diff(ll))) == -2) + 1
  nmax <- sum(ll[pk] >= max(ll) - 2) + F_edge
  lls <- offset_profile(r, Cn, g, grid, states, shared = TRUE)
  ps <- calib_profile_ci(grid, lls)
  fit <- offset_mix_fit(r, Cn, g, Fh, states = states)
  n4 <- sum(fit$W[, i4] > 0.5)
  n2 <- sum(fit$W[, i2] > 0.5)
  # joint g: profile over g (relative grid), maximised over a coarser F grid
  h <- round(g_range / g_step)
  gg <- g * (1 + seq(-h, h) * g_step)
  Fc <- grid[seq(1, length(grid), by = 2)]
  lg <- vapply(gg, function(gv) max(offset_profile(r, Cn, gv, Fc, states)), numeric(1))
  pg <- calib_profile_ci(gg, lg)
  K <- 1 / (1 - r / g)
  v1 <- stats::median((K - Fh)[fit$W[, i2] > 0.5])
  # additive vs proportional offset: dAIC = AIC(scale) - AIC(add), > 0 favours the additive offset
  lsc <- offset_profile(r, Cn, g, grid, states, model = 'scale')
  dAIC <- 2 * (max(ll) - max(lsc))
  guards <- offset_guards(n_max = nmax, F_edge = F_edge, n4 = n4, min_g2 = min_g2, g = g, g_lo = pg$lo,
                          g_hi = pg$hi, g_edge = pg$ci_edge, F_hat = Fh, F_lo = pf$lo, F_hi = pf$hi,
                          F_shared = ps$best, F_shared_lo = ps$lo, F_shared_hi = ps$hi, sig_G1 = fit$sig[i2],
                          v_G1 = v1)
  failed <- names(OFFSET_REASONS)[!guards[names(OFFSET_REASONS)]]
  post <- data.frame(cell_id = ids, fit$W, stringsAsFactors = FALSE)
  names(post) <- c('cell_id', paste0('post_', states))
  list(F = Fh, lo = pf$lo, hi = pf$hi, identified = all(guards),
       reason = if(length(failed)) unname(OFFSET_REASONS[failed[1]]) else NA_character_,
       n_G1 = n2, n_G2 = n4,
       details = list(F_shared = ps$best, F_shared_lo = ps$lo, F_shared_hi = ps$hi,
                      sig = stats::setNames(fit$sig, states), pi = stats::setNames(fit$pi, states),
                      n4 = n4, n_max = nmax, F_edge = F_edge, F_ci_edge = pf$ci_edge, g_hat = pg$best,
                      g_lo = pg$lo, g_hi = pg$hi, g_edge = pg$ci_edge, v_G1 = v1, F_scale = grid[which.max(lsc)],
                      dAIC_scale = dAIC, guards = guards, failed = unname(OFFSET_REASONS[failed]),
                      posterior = post, profile = data.frame(F = grid, ll = ll, ll_shared = lls, ll_scale = lsc)))
}

# ---- offset F, 5b: pairs of G1 and G2 cells ----

# weighted median with integer weights of values already sorted: the median of the values repeated w times
calib_wmedian_sorted <- function(xs, w){
  cw <- cumsum(w)
  tot <- cw[length(cw)]
  if(!length(xs) || tot <= 0) return(NA_real_)
  if(tot %% 2 == 1) return(xs[which(cw >= (tot + 1) / 2)[1]])
  (xs[which(cw >= tot / 2)[1]] + xs[which(cw >= tot / 2 + 1)[1]]) / 2
}

# weighted median with integer weights: the median of the values repeated w times
calib_wmedian <- function(x, w){
  o <- order(x)
  calib_wmedian_sorted(x[o], w[o])
}

# F_ij = 2 K_i - K_j and spacing K_j - K_i over pairs of one G1 (i) and one G2 (j) cell; medians; cell-cluster
# bootstrap; g_spacing2 = the g at which the median spacing is 2
offset_pairs_fit <- function(r, g, ids, is_g1, is_g2, n_pairs, B, seed, spacing_tol, min_g2){
  K <- 1 / (1 - r / g)
  i1 <- which(is_g1); i2 <- which(is_g2)
  n1 <- length(i1); n2 <- length(i2)
  na_out <- list(F = NA_real_, lo = NA_real_, hi = NA_real_, identified = FALSE,
                 reason = if(n2 == 0) 'insufficient_G2' else 'insufficient_G1', n_G1 = n1, n_G2 = n2,
                 details = list(spacing = NA_real_, spacing_lo = NA_real_, spacing_hi = NA_real_,
                                F_G1 = if(n1) stats::median(K[i1]) - 2 else NA_real_,
                                F_G2 = if(n2) stats::median(K[i2]) - 4 else NA_real_,
                                n_pairs = 0L, g_spacing2 = NA_real_, pairs = NULL))
  if(n1 == 0 || n2 == 0) return(na_out)
  all_p <- expand.grid(i = seq_len(n1), j = seq_len(n2))
  res <- calib_with_seed(seed, {
    sel <- seq_len(nrow(all_p))
    if(!is.null(n_pairs)){
      if(n_pairs > nrow(all_p)){
        message('fit_offset_F: n_pairs capped at ', nrow(all_p), ' (all G1 x G2 pairs)')
      }
      sel <- sort(sample.int(nrow(all_p), min(as.integer(n_pairs), nrow(all_p))))
    }
    pi_ <- all_p$i[sel]; pj <- all_p$j[sel]
    Fp <- 2 * K[i1[pi_]] - K[i2[pj]]
    sp <- K[i2[pj]] - K[i1[pi_]]
    # sorted once; each resample only reweights the pairs
    oF <- order(Fp); oS <- order(sp)
    FpS <- Fp[oF]; spS <- sp[oS]
    iF <- pi_[oF]; jF <- pj[oF]; iS <- pi_[oS]; jS <- pj[oS]
    bt <- replicate(B, {
      m1 <- tabulate(sample.int(n1, replace = TRUE), n1)
      m2 <- tabulate(sample.int(n2, replace = TRUE), n2)
      c(calib_wmedian_sorted(FpS, m1[iF] * m2[jF]), calib_wmedian_sorted(spS, m1[iS] * m2[jS]))
    })
    list(pi_ = pi_, pj = pj, Fp = Fp, sp = sp, bt = matrix(bt, nrow = 2))
  })
  a <- i1[res$pi_]; b <- i2[res$pj]
  F_hat <- stats::median(res$Fp); spacing <- stats::median(res$sp)
  q <- function(v) as.numeric(stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE))
  ciF <- q(res$bt[1, ]); ciS <- q(res$bt[2, ])
  # the g at which the median spacing would be 2 (spacing falls monotonically as g rises)
  f2 <- function(gv) stats::median(1 / (1 - r[b] / gv) - 1 / (1 - r[a] / gv)) - 2
  lower <- max(r[c(a, b)]) * (1 + 1e-6)
  g2 <- tryCatch({
    up <- max(lower * 1.5, g * 1.5)
    if(f2(lower) > 0 && f2(up) < 0) stats::uniroot(f2, c(lower, up), tol = 1e-10)$root else NA_real_
  }, error = function(e) NA_real_)
  identified <- n1 >= min_g2 && n2 >= min_g2 && is.finite(spacing) && abs(spacing - 2) <= spacing_tol
  reason <- if(n2 < min_g2) 'insufficient_G2' else if(n1 < min_g2) 'insufficient_G1' else
    if(!identified) 'spacing' else NA_character_
  list(F = F_hat, lo = ciF[1], hi = ciF[2], identified = identified, reason = reason, n_G1 = n1, n_G2 = n2,
       details = list(spacing = spacing, spacing_lo = ciS[1], spacing_hi = ciS[2],
                      F_G1 = stats::median(K[i1]) - 2, F_G2 = stats::median(K[i2]) - 4,
                      n_pairs = length(a), g_spacing2 = g2,
                      pairs = data.frame(cell_G1 = ids[a], cell_G2 = ids[b], K_G1 = K[a], K_G2 = K[b],
                                         F_pair = res$Fp, spacing = res$sp, stringsAsFactors = FALSE)))
}

# warns when colData wc_r matches the summary of the other expectation and not the one g was fitted with
calib_check_expectation <- function(sbird_sce, g, g_exp){
  other <- setdiff(c('panel', 'mask'), g_exp)
  if(!all(paste0('overlap_E_', c(g_exp, other)) %in% SummarizedExperiment::assayNames(sbird_sce))) return(invisible())
  stored <- as.numeric(SummarizedExperiment::colData(sbird_sce)$wc_r)
  same <- function(e){
    x <- .cell_overlap_summary(sbird_sce, g = g, expectation = e)$wc_r
    ok <- is.finite(x) & is.finite(stored)
    any(ok) && all(abs(x[ok] / stored[ok] - 1) < 1e-9)
  }
  if(same(other) && !same(g_exp)){
    warning('colData wc_r was computed with expectation = "', other, '", but g was fitted with "', g_exp,
            '": rerun cell_overlap_summary(expectation = "', g_exp, '") first')
  }
  invisible()
}

#' fit_offset_F
#'
#' \strong{Deprecated} in Songbird 1.21.0; use \code{ploidy_correction} (default method "block") instead. It still
#' works and gives the same result; see \link{Songbird-deprecated}.
#' Estimates one offset F for a group of cells (a group-level diagnostic since 1.9.0) of the overlap model
#' \code{C/E = g (k + N F - 1)/(k + N F)}, used by the older overlap HMM estimate (not by the default block
#' model): a single cell with k own copies reads K = 1/(1 - r/g) = k + F whole-cell overlap copies, with
#' r = sum C / sum E (\code{cell_overlap_summary}). F is fitted on eligible cells: selected by \code{cells},
#' single-cell wells (\code{cells_per_well} = 1), at least \code{min_fragments} fragments, flat
#' (\code{flat_share} >= \code{flat_min}), not S phase (\code{s_phase_col} TRUE; NA or a missing column
#' excludes nobody), not excluded (\code{exclude_col} TRUE), and with 0 < r/g < 1.
#' \describe{
#'   \item{\code{method = "mixture"}}{A mixture over the copy states \code{states} on log r: state s has
#'     mean log g + log((s + F - 1)/(s + F)) and variance sigma_s^2 + 1/C (EM, 60 iterations). F is the argmax
#'     of the profile likelihood over \code{F_grid}, with the 95\% interval ll >= max - 1.92. F is
#'     \code{identified} only if all guards hold: one peak of the profile, not at the grid edge
#'     (\code{"multimodal"}); at least \code{min_g2} cells in state 4 (\code{"insufficient_G2"}); a jointly
#'     fitted g (relative grid +-\code{g_range}) whose CI contains \code{g} and does not touch the grid edge
#'     (\code{"g_mismatch"}); a shared-sigma fit whose F lies in the per-state CI and vice versa
#'     (\code{"disagree"}); G1 sigma < 0.05 (\code{"sigma_G1"}); G1 cells at 2 +- 0.2 copies after removing F
#'     (\code{"G1_not_2"}). \code{reason} is the first failed guard in this order. Under the additive model the
#'     joint-g check is the same condition as a G1/G2 spacing of 2. An F interval reaching the end of
#'     \code{F_grid} is reported (\code{F_ci_edge}) but is not a guard.}
#'   \item{\code{method = "pairs"}}{G1 and G2 cells are labelled by the adjacency DNA-content label
#'     \code{km_label} (\code{labels = "adjacency"}, independent of K) or by the mixture's state posteriors
#'     > 0.5 for states 2 and 4 (\code{"mixture"}; then this repeats the mixture and is a consistency check, not an
#'     independent estimate). For each pair of one G1 cell i and one G2 cell j, F_ij = 2 K_i - K_j and
#'     spacing_ij = K_j - K_i; F and the spacing are the medians over all G1 x G2 pairs (or \code{n_pairs}
#'     random pairs), with a cell-cluster bootstrap CI (G1 and G2 cells resampled). This holds whatever the
#'     ploidy, if G2 cells have exactly twice the G1 cells' copies and both carry the same F. F is
#'     \code{identified} when there are at least \code{min_g2} G1 and G2 cells and |spacing - 2| <=
#'     \code{spacing_tol} (else \code{"insufficient_G2"}, \code{"insufficient_G1"} or \code{"spacing"}): a
#'     spacing away from 2 means a wrong g or a non-additive offset.}
#' }
#' Late-S cells among the G2 labels lower K_G2, so S cells should be flagged first (\code{s_phase_col}).
#' Without eligible cells, or with fewer than 5 for the mixture (or mixture labels), F is not fitted
#' (\code{reason = "too_few_cells"}); without any adjacency label among the eligible cells,
#' \code{labels = "adjacency"} gives \code{reason = "no_labels"}. When \code{g} is the list from
#' \code{fit_overlap_g_pairs}, the summary columns are computed with the same expectation as g, and a warning
#' says when colData \code{wc_r} was computed with the other one.
#'
#' \strong{Group level only (1.9.0).} The per-cell F used downstream comes from \code{cell_offset_F}, or from
#' \code{overlap_hmm} / \code{ploidy_correction} with \code{F = "cell"}; \code{ploidy_call(F = "cell")} uses it
#' with the \code{"F_unreliable"} gate. Passing this result to \code{ploidy_call(F = )} applies one F per group
#' with the \code{"F_unidentified"} gate instead.
#'
#' @seealso \code{\link{cell_offset_F}} for the per-cell F
#'
#' @param sbird_sce songbird object with the overlap assays; \code{cell_overlap_summary} columns (\code{wc_r},
#'   \code{wc_C}, \code{flat_share}, \code{km_label}) are computed when missing
#' @param g the cross-cell calibration factor: a number, or the list returned by \code{fit_overlap_g_pairs}
#' @param method 'mixture' or 'pairs'
#' @param cells cells to use (logical, indices or column names); NULL = all
#' @param cells_per_well cells per well: a number, one per cell, or a colData column name; only 1 is used
#' @param min_fragments minimum number of fragments in the HMM bins
#' @param flat_min minimum \code{flat_share} (needs the \code{segmented} assay); NULL or NA: no flatness filter
#' @param s_phase_col colData column flagging S-phase cells (TRUE = left out), or NULL
#' @param exclude_col NULL or a colData column flagging cells to leave out (TRUE), e.g. contaminated wells
#' @param states mixture states; must contain 2 (G1) and 4 (G2)
#' @param F_grid grid of F values for the profile likelihood
#' @param g_range,g_step relative half-width and step of the joint-g grid
#' @param labels 'adjacency' or 'mixture' (method 'pairs')
#' @param n_pairs NULL (all G1 x G2 pairs) or the number (>= 1) of random pairs (method 'pairs')
#' @param spacing_tol accepted distance of the median spacing from 2 (method 'pairs')
#' @param min_g2 minimum number of G2 cells (both methods) and of G1 cells (method 'pairs')
#' @param B number of bootstrap resamples (method 'pairs'; the mixture uses the profile-likelihood interval)
#' @param seed random seed for the pairs and the bootstrap (the caller's RNG state is restored)
#'
#' @return a list: \code{F}, \code{lo}, \code{hi} (95\% interval), \code{method}, \code{identified},
#'   \code{reason} (NA when identified), \code{n_cells} (eligible cells), \code{n_G1}, \code{n_G2} and
#'   \code{details}. For 'mixture': \code{F_shared} (with its interval), \code{sig} and \code{pi} per state,
#'   \code{n4}, \code{n_max} (profile peaks), \code{F_edge}, \code{F_ci_edge}, \code{g_hat}, \code{g_lo},
#'   \code{g_hi}, \code{g_edge}, \code{v_G1}, \code{F_scale}, \code{dAIC_scale} (AIC of the proportional offset
#'   minus that of the additive one; > 0 favours additive), \code{guards} (named logical), \code{failed},
#'   \code{posterior} (state posterior per eligible cell) and \code{profile}. For 'pairs': \code{spacing},
#'   \code{spacing_lo}, \code{spacing_hi}, \code{F_G1} (median K of G1 cells - 2), \code{F_G2} (median K of G2
#'   cells - 4), \code{n_pairs}, \code{g_spacing2} (the g at which the median spacing would be 2),
#'   \code{pairs} and \code{labels} (the labelling used). Both also hold \code{g} (the value used), \code{g_ci}
#'   (when \code{g} came from \code{fit_overlap_g_pairs}), \code{expectation} (of g, NA when unknown) and
#'   \code{cells} (eligible cell IDs).
#' @export
fit_offset_F <- function(sbird_sce, g, method = c('mixture', 'pairs'), cells = NULL, cells_per_well = 1,
                         min_fragments = 3e5, flat_min = 0.9, s_phase_col = 's_phase', exclude_col = NULL,
                         states = c(2, 4, 8), F_grid = seq(-0.4, 1.6, by = 0.01), g_range = 0.05,
                         g_step = 0.005, labels = c('adjacency', 'mixture'), n_pairs = NULL, spacing_tol = 0.1,
                         min_g2 = 10L, B = 1000L, seed = 1L){
  songbird_deprecated('fit_offset_F', 'ploidy_correction() (default method "block")')
  .fit_offset_F(sbird_sce = sbird_sce, g = g, method = method, cells = cells, cells_per_well = cells_per_well,
                min_fragments = min_fragments, flat_min = flat_min, s_phase_col = s_phase_col,
                exclude_col = exclude_col, states = states, F_grid = F_grid, g_range = g_range, g_step = g_step,
                labels = labels, n_pairs = n_pairs, spacing_tol = spacing_tol, min_g2 = min_g2, B = B, seed = seed)
}

# Internal copy of fit_offset_F() (1.21.0): the package's own code calls it, so it gives no deprecation warning.
.fit_offset_F <- function(sbird_sce, g, method = c('mixture', 'pairs'), cells = NULL, cells_per_well = 1,
                         min_fragments = 3e5, flat_min = 0.9, s_phase_col = 's_phase', exclude_col = NULL,
                         states = c(2, 4, 8), F_grid = seq(-0.4, 1.6, by = 0.01), g_range = 0.05,
                         g_step = 0.005, labels = c('adjacency', 'mixture'), n_pairs = NULL, spacing_tol = 0.1,
                         min_g2 = 10L, B = 1000L, seed = 1L){
  method <- match.arg(method)
  labels <- match.arg(labels)
  g_ci <- NULL
  g_exp <- NULL
  if(is.list(g)){
    if(all(c('lo', 'hi') %in% names(g))) g_ci <- c(g$lo, g$hi)
    if(is.list(g$params) && length(g$params$expectation) == 1) g_exp <- match.arg(g$params$expectation, c('panel', 'mask'))
    g <- g$g
  }
  if(!is.numeric(g) || length(g) != 1 || !is.finite(g) || g <= 0){
    stop('g must be one positive number, or the list returned by fit_overlap_g_pairs')
  }
  if(!all(c(2, 4) %in% states)) stop('states must contain 2 (G1) and 4 (G2)')
  if(!is.numeric(B) || length(B) != 1 || !is.finite(B) || B < 1) stop('B must be one number >= 1')
  if(!is.null(n_pairs) && (!is.numeric(n_pairs) || length(n_pairs) != 1 || !is.finite(n_pairs) || n_pairs < 1)){
    stop('n_pairs must be NULL or one number >= 1')
  }
  calib_check_seed(seed)
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!all(c('wc_r', 'wc_C', 'flat_share', 'km_label') %in% names(cd))){
    sbird_sce <- .cell_overlap_summary(sbird_sce, g = g, expectation = if(is.null(g_exp)) 'panel' else g_exp)
    cd <- SummarizedExperiment::colData(sbird_sce)
  }else if(!is.null(g_exp)){
    calib_check_expectation(sbird_sce, g, g_exp)
  }
  n <- ncol(sbird_sce)
  ids <- calib_ids(sbird_sce)
  Nw <- per_cell(sbird_sce, cells_per_well, 'cells_per_well')
  frags <- calib_fragments(sbird_sce)
  s_flag <- if(!is.null(s_phase_col) && s_phase_col %in% names(cd)) cd[[s_phase_col]] %in% TRUE else rep(FALSE, n)
  ex <- rep(FALSE, n)
  if(!is.null(exclude_col)){
    if(!(exclude_col %in% names(cd))) stop('exclude_col "', exclude_col, '" is not a colData column')
    ex <- cd[[exclude_col]] %in% TRUE
  }
  r <- as.numeric(cd$wc_r); Cn <- as.numeric(cd$wc_C)
  flat_ok <- if(is.null(flat_min) || is.na(flat_min)) rep(TRUE, n) else (cd$flat_share >= flat_min) %in% TRUE
  elig <- cell_index(sbird_sce, cells) & Nw %in% 1 & is.finite(frags) & frags >= min_fragments & flat_ok &
    !s_flag & !ex & is.finite(r) & r > 0 & r / g < 1
  e <- which(elig)

  extra <- list(g = g, g_ci = g_ci, expectation = if(is.null(g_exp)) NA_character_ else g_exp, cells = ids[e])
  base <- list(F = NA_real_, lo = NA_real_, hi = NA_real_, method = method, identified = FALSE,
               reason = 'too_few_cells', n_cells = length(e), n_G1 = 0L, n_G2 = 0L, details = extra)
  if(length(e) == 0) return(base)
  if(method == 'mixture' || labels == 'mixture'){
    if(length(e) < 5) return(base)
  }

  if(method == 'mixture'){
    fit <- offset_F_guarded(r[e], Cn[e], g, F_grid, states, g_range, g_step, min_g2, ids[e])
  }else{
    if(labels == 'adjacency'){
      lab <- as.character(cd$km_label)[e]
      if(all(is.na(lab))){
        base$reason <- 'no_labels'
        return(base)
      }
      is_g1 <- lab %in% 'G1'; is_g2 <- lab %in% 'G2'
    }else{
      ll <- offset_profile(r[e], Cn[e], g, F_grid, states)
      W <- offset_mix_fit(r[e], Cn[e], g, F_grid[which.max(ll)], states = states)$W
      is_g1 <- W[, match(2, states)] > 0.5; is_g2 <- W[, match(4, states)] > 0.5
    }
    fit <- offset_pairs_fit(r[e], g, ids[e], is_g1, is_g2, n_pairs, B, seed, spacing_tol, min_g2)
    fit$details$labels <- labels
  }
  list(F = fit$F, lo = fit$lo, hi = fit$hi, method = method, identified = fit$identified, reason = fit$reason,
       n_cells = length(e), n_G1 = as.integer(fit$n_G1), n_G2 = as.integer(fit$n_G2),
       details = c(fit$details, extra))
}
