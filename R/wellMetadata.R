# Per-well metadata from the DLP+ metrics tables: plate
# position, sequencing depth, duplicate rate, library size, DLP quality and S-phase call, read from explicit file
# paths (never searched for), joined into a songbird object by cell ID. Also the provenance helper shared by
# split_merged_bam() and process.batch().

# the Songbird version: the installed (or load_all-ed) package, else the DESCRIPTION of the loaded namespace, else NA
songbird_version <- function(){
  v <- tryCatch(as.character(utils::packageVersion('Songbird')), error = function(e) NA_character_)
  if(is.na(v)){
    v <- tryCatch({
      path <- getNamespaceInfo(asNamespace('Songbird'), 'path')
      unname(read.dcf(file.path(path, 'DESCRIPTION'), fields = 'Version')[1, 1])
    }, error = function(e) NA_character_)
  }
  v
}

# metrics columns that read_well_metadata() uses; every other column is ignored
WELL_METRICS_NUMERIC <- c('row', 'column', 'total_reads', 'percent_duplicate_reads', 'total_duplicate_reads',
                          'estimated_library_size', 'quality')

# one table (.csv, .tsv or their .gz) as a data.table. Gzipped files are read through a connection, so fread does
# not need R.utils.
read_table_file <- function(f){
  if(grepl('\\.gz$', f, ignore.case = TRUE)){
    con <- gzfile(f)
    on.exit(close(con))
    txt <- readLines(con, warn = FALSE)
    if(length(txt) == 0) return(data.table())
    return(fread(text = txt))
  }
  if(isTRUE(file.size(f) == 0)) return(data.table())
  fread(f)
}

# DLP writes booleans as True/False; anything else (empty, NaN) is NA
as_flag <- function(x){
  if(is.logical(x)) return(x)
  if(is.numeric(x)) return(ifelse(x %in% c(0, 1), x == 1, NA))
  x <- tolower(trimws(as.character(x)))
  ifelse(x %in% c('true', 't'), TRUE, ifelse(x %in% c('false', 'f'), FALSE, NA))
}

# the known columns of one or more metrics files, rows bound; one row per cell (the first is kept)
read_metrics_files <- function(files, what){
  if(is.null(files) || length(files) == 0) return(NULL)
  if(!is.character(files) || anyNA(files)) stop(what, ' must be file paths')
  miss <- files[!file.exists(files) | dir.exists(files)]
  if(length(miss)) stop(what, ' file(s) not found: ', paste(miss, collapse = ', '))
  tabs <- lapply(files, function(f){
    x <- read_table_file(f)
    if(!('cell_id' %in% names(x))) stop(what, ' file has no cell_id column: ', f)
    out <- data.frame(cell_id = as.character(x[['cell_id']]), stringsAsFactors = FALSE)
    for(v in intersect(WELL_METRICS_NUMERIC, names(x))) out[[v]] <- suppressWarnings(as.numeric(x[[v]]))
    # percent_duplicate_reads: a fraction in DLP+ output; read as percent when any value of this file exceeds 1
    pd <- out[['percent_duplicate_reads']]
    if(!is.null(pd) && any(pd > 1, na.rm = TRUE)) out[['percent_duplicate_reads']] <- pd / 100
    if('is_s_phase' %in% names(x)) out[['is_s_phase']] <- as_flag(x[['is_s_phase']])
    if('sample_type' %in% names(x)) out[['sample_type']] <- as.character(x[['sample_type']])
    out
  })
  x <- as.data.frame(rbindlist(tabs, fill = TRUE))
  x <- x[!is.na(x$cell_id) & x$cell_id != '', , drop = FALSE]
  if(anyDuplicated(x$cell_id)){
    warning(what, ': ', sum(duplicated(x$cell_id)), ' repeated cell_id row(s); the first row of each cell is used',
            call. = FALSE)
    x <- x[!duplicated(x$cell_id), , drop = FALSE]
  }
  x
}

#' read_well_metadata
#'
#' Reads per-well metadata from DLP+ metrics tables, one row per cell. Every path is given explicitly (nothing is
#' searched for); several files per table are bound by rows, \code{.csv} or \code{.csv.gz} (any table
#' \code{data.table::fread} reads). Columns other than those listed below are ignored. Where both tables have a
#' column (\code{row}, \code{column}, \code{total_reads}, ...), the alignment metrics are used first and the hmmcopy
#' metrics fill their gaps. Keep the tables with the fragments with \code{split_merged_bam(metadata_files = )}.
#'
#' @param alignment_metrics \code{NULL} or path(s) to DLP+ \code{alignment_metrics.csv(.gz)} files
#' @param hmmcopy_metrics \code{NULL} or path(s) to DLP+ \code{hmmcopy_metrics.csv(.gz)} files
#' @param cell_ids \code{NULL} (all cells of the tables, in their order) or the cells to return, in this order
#'   (e.g. \code{colnames(sbird_sce)}; must be unique); cells missing from the tables get a row of NA, with the plate
#'   position from the cell ID
#'
#' @return a data.frame with \code{cell_id} and, where the inputs have them:
#'   \itemize{
#'     \item \code{well_row}, \code{well_column}: plate position, from the metrics columns \code{row} and
#'       \code{column}, else from the \code{-R##-C##} suffix of the cell ID (\code{\link{well_position}}); always
#'       present;
#'     \item \code{well_total_reads}: \code{total_reads} (reads, not pairs);
#'     \item \code{well_duplicate_fraction}: \code{percent_duplicate_reads} as a fraction (a file whose values
#'       exceed 1 is read as percent), else \code{total_duplicate_reads / total_reads};
#'     \item \code{well_library_size}: \code{estimated_library_size} (molecules);
#'     \item \code{well_quality}: the hmmcopy \code{quality} score;
#'     \item \code{well_dlp_s_phase}: the hmmcopy \code{is_s_phase} call as logical (\code{True}/\code{False});
#'     \item \code{well_sample_type}: \code{sample_type}.
#'   }
#' @examples
#' \dontrun{
#' # the tables copied next to the fragments by split_merged_bam(metadata_files = )
#' wm <- read_well_metadata("split_out/metadata/alignment_metrics.csv.gz",
#'                          "split_out/metadata/hmmcopy_metrics.csv.gz",
#'                          cell_ids = colnames(sbird_sce))
#' sbird_sce <- add_well_metadata(sbird_sce, wm)
#' }
#' @export
read_well_metadata <- function(alignment_metrics = NULL, hmmcopy_metrics = NULL, cell_ids = NULL){
  A <- read_metrics_files(alignment_metrics, 'alignment_metrics')
  H <- read_metrics_files(hmmcopy_metrics, 'hmmcopy_metrics')
  if(is.null(A) && is.null(H) && is.null(cell_ids)) stop('give alignment_metrics, hmmcopy_metrics or cell_ids')
  if(is.null(cell_ids)){
    ids <- unique(c(A$cell_id, H$cell_id))
  } else {
    if(anyNA(cell_ids)) stop('cell_ids must not contain NA')
    ids <- as.character(cell_ids)
    if(anyDuplicated(ids)){
      stop('cell_ids must be unique (one row per cell); repeated: ',
           paste(utils::head(unique(ids[duplicated(ids)]), 5), collapse = ', '))
    }
  }
  # a column from the alignment metrics, gaps filled from the hmmcopy metrics; NULL if neither has it
  pick <- function(col, tabs = list(A, H)){
    v <- NULL
    for(t in tabs){
      if(is.null(t) || !(col %in% names(t))) next
      w <- t[[col]][match(ids, t$cell_id)]
      if(is.null(v)) v <- w else v[is.na(v)] <- w[is.na(v)]
    }
    v
  }
  pos <- well_position(ids)
  wm <- data.frame(cell_id = ids, stringsAsFactors = FALSE)
  r <- pick('row'); cl <- pick('column')
  wm$well_row <- if(is.null(r)) pos$row else ifelse(is.na(r), pos$row, as.integer(r))
  wm$well_column <- if(is.null(cl)) pos$column else ifelse(is.na(cl), pos$column, as.integer(cl))
  tr <- pick('total_reads')
  if(!is.null(tr)) wm$well_total_reads <- tr
  dup <- pick('percent_duplicate_reads')
  tdup <- pick('total_duplicate_reads')
  if(!is.null(tdup) && !is.null(tr)){
    alt <- tdup / tr
    alt[!is.finite(alt)] <- NA
    if(is.null(dup)) dup <- alt else dup[is.na(dup)] <- alt[is.na(dup)]
  }
  if(!is.null(dup)) wm$well_duplicate_fraction <- dup
  lib <- pick('estimated_library_size')
  if(!is.null(lib)) wm$well_library_size <- lib
  q <- pick('quality', list(H))
  if(!is.null(q)) wm$well_quality <- q
  sp <- pick('is_s_phase', list(H))
  if(!is.null(sp)) wm$well_dlp_s_phase <- as.logical(sp)
  st <- pick('sample_type')
  if(!is.null(st)) wm$well_sample_type <- st
  wm
}

#' well_exposure
#'
#' Sequencing exposure of each well, as used by the plate contamination model (\code{chip_wells(M = )},
#' \code{fit_chip_contamination}): \code{M} = \code{well_total_reads} / 2, the read pairs sequenced, and \code{s} =
#' min(1, M (1 - \code{well_duplicate_fraction}) / \code{well_library_size}), the share of the well's library that was
#' sequenced. A library size of 0 gives \code{s} = 1 when \code{M} > 0 (the formula's limit).
#'
#' \code{\link{fit_chip_contamination}} uses its foreign-read scale only when every well in the fit has a finite
#' \code{M} > 0 and \code{s} > 0; a single fitted well with \code{s} NA switches the whole chip to observed twin
#' shares. \code{fill = "median"} gives such wells the median \code{s} of the wells in \code{wm} (so pass the wells
#' of one chip).
#'
#' @param wm per-well metadata from \code{\link{read_well_metadata}} (a data.frame with \code{cell_id})
#' @param fill \code{"none"} (default): \code{s} is NA where it cannot be computed; \code{"median"}: those wells get
#'   the median of the other wells' \code{s}
#'
#' @return a data.frame with \code{cell_id}, \code{M} and \code{s}. \code{M} is NA where \code{well_total_reads} is
#'   missing; \code{s} is NA (unless filled) where an input is missing (a column absent or a value NA), where
#'   \code{M} and the library size are both 0, or where the inputs are invalid (a negative library size, or a
#'   negative result)
#' @examples
#' wm <- data.frame(cell_id = c("c-R1-C1", "c-R1-C2", "c-R2-C1"),
#'                  well_total_reads = c(2e6, 1e6, 3e6),
#'                  well_duplicate_fraction = c(0.10, 0.20, 0.15),
#'                  well_library_size = c(4e6, NA, 2e6))
#' well_exposure(wm)
#' well_exposure(wm, fill = "median")
#' @export
well_exposure <- function(wm, fill = c('none', 'median')){
  fill <- match.arg(fill)
  wm <- check_well_metadata(wm)
  col <- function(nm) if(nm %in% names(wm)) suppressWarnings(as.numeric(wm[[nm]])) else rep(NA_real_, nrow(wm))
  M <- col('well_total_reads') / 2
  dup <- col('well_duplicate_fraction')
  lib <- col('well_library_size')
  lib[lib < 0] <- NA                       # not a library size
  s <- pmin(1, M * (1 - dup) / lib)        # lib 0 with M > 0 gives min(1, Inf) = 1; 0 / 0 is NaN
  s[!is.finite(s) | s < 0] <- NA
  if(fill == 'median') s[is.na(s)] <- stats::median(s, na.rm = TRUE)
  data.frame(cell_id = wm$cell_id, M = M, s = s, stringsAsFactors = FALSE)
}

# a data.frame with unique, non-NA cell_id (as character); stops otherwise
check_well_metadata <- function(wm){
  if(!is.data.frame(wm)) stop('well metadata must be a data.frame, e.g. from read_well_metadata()')
  wm <- as.data.frame(wm, stringsAsFactors = FALSE)
  if(!('cell_id' %in% names(wm))) stop('well metadata needs a cell_id column')
  wm$cell_id <- as.character(wm$cell_id)
  if(anyNA(wm$cell_id) || anyDuplicated(wm$cell_id)) stop('well metadata cell_id must be unique and not NA')
  wm
}

#' add_well_metadata
#'
#' Joins per-well metadata into the colData of a songbird object by cell ID (the column names of the object). All
#' columns of \code{wm} except \code{cell_id} are added; colData columns of the same name are replaced (with a
#' message). Cells absent from \code{wm} get NA; rows of \code{wm} for other cells are ignored.
#' \code{process.batch(well_metadata = )} calls this at the end of a run.
#'
#' @param sbird_sce songbird object (SingleCellExperiment) with cell IDs as column names
#' @param wm per-well metadata, e.g. from \code{\link{read_well_metadata}}: a data.frame with \code{cell_id}
#'
#' @return the songbird object with the columns of \code{wm} in colData
#' @examples
#' ids <- c("c-R1-C1", "c-R1-C2", "c-R2-C1")
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'   assays = list(counts = matrix(0, nrow = 2, ncol = 3, dimnames = list(NULL, ids))))
#' wm <- data.frame(cell_id = c("c-R1-C1", "c-R2-C1"), well_total_reads = c(2e6, 3e6))
#' sce <- add_well_metadata(sce, wm)
#' sce$well_total_reads   # NA for the cell without metadata
#' @export
add_well_metadata <- function(sbird_sce, wm){
  wm <- check_well_metadata(wm)
  ids <- colnames(sbird_sce)
  if(is.null(ids)) stop('sbird_sce has no column names (cell IDs) to join on')
  cols <- setdiff(names(wm), 'cell_id')
  idx <- match(ids, wm$cell_id)
  if(length(ids) > 0 && all(is.na(idx))) warning('add_well_metadata: no cell ID of wm matches the songbird object', call. = FALSE)
  old <- intersect(cols, names(SummarizedExperiment::colData(sbird_sce)))
  if(length(old)) message('add_well_metadata: replacing colData column(s) ', paste(old, collapse = ', '))
  for(v in cols) sbird_sce[[v]] <- wm[[v]][idx]
  sbird_sce
}
