#' plot_clone_heatmap
#'
#' Copy number of the cells of each clone as one heatmap, with the QC and cell state of each cell as row
#' annotation (1.21.1). Rows: the cells with a call and a clone, split by clone (clone 0 = fits no clone) and
#' ordered within each clone by hierarchical clustering. Columns: the bins in genome order, split by chromosome,
#' with the chromosome names above them. The row annotation is the one of \code{plot_cn_heatmaps} (cell-cycle label,
#' \code{ploidy_source}, \code{qc_pass}) plus the verdict \code{qc_overall}. Copy numbers use the colours of
#' \code{plot_heatmap}; values above 11 take the colour of 11; NA (bins without a call: the excluded short arms and
#' the bins that QDNAseq filtered, most of chrY) is white.
#'
#' Two switches select the cells; the four combinations give four views of the same sample:
#' \itemize{
#'   \item \code{high_quality = TRUE}: only the cells with \code{qc_overall} "pass" (no "warn", "fail" or NA);
#'   \item \code{g1_only = TRUE}: only the cells with \code{cycle_label} "G1" (no S, between, G2, >G2 or NA).
#' }
#' A selection without any cell gives a page that says so.
#'
#' @param sbird_sce songbird object after \code{copyCall} and a clone call (\code{identify_subclones});
#'   \code{high_quality = TRUE} needs \code{qc_overall}, \code{g1_only = TRUE} needs \code{cell_cycle_label}
#' @param file path of the PDF to write (one page); NULL draws on the current device
#' @param high_quality TRUE keeps only the cells with \code{qc_overall} "pass"; FALSE keeps all cells
#' @param g1_only TRUE keeps only the cells with \code{cycle_label} "G1"; FALSE keeps all cells
#' @param clone colData column with the clone of each cell; cells with NA there are left out
#' @param assay_name the assay to draw (copy numbers)
#' @param plot_title title above the heatmap; the number of cells and the selection follow it (NULL: they make
#'   the title)
#' @param width,height page size of the PDF in inches
#' @param use_raster rasterise the heatmap body (smaller files)
#'
#' @return the names of the cells drawn, in drawing order, invisibly
#'
#' @examples
#' \dontrun{
#' sbird_sce <- identify_subclones(copyCall(ploidy_correction(sbird_sce, g = g)))
#' sbird_sce <- cell_cycle_label(sbird_sce)          # cycle_label, needed by g1_only = TRUE
#' sbird_sce <- qc_overall(sbird_sce)                # qc_overall, needed by high_quality = TRUE
#' plot_clone_heatmap(sbird_sce, "clones_all.pdf")
#' plot_clone_heatmap(sbird_sce, "clones_pass_G1.pdf", high_quality = TRUE, g1_only = TRUE)
#' }
#' @export
plot_clone_heatmap <- function(sbird_sce, file = NULL, high_quality = FALSE, g1_only = FALSE, clone = 'subclone',
                               assay_name = 'copy', plot_title = NULL, width = 16, height = 11, use_raster = TRUE){
  if(!(isTRUE(high_quality) || isFALSE(high_quality))) stop('high_quality must be TRUE or FALSE')
  if(!(isTRUE(g1_only) || isFALSE(g1_only))) stop('g1_only must be TRUE or FALSE')
  cd <- SummarizedExperiment::colData(sbird_sce)
  if(!(assay_name %in% SummarizedExperiment::assayNames(sbird_sce))) stop('plot_clone_heatmap: no assay ', assay_name)
  if(!(clone %in% names(cd))) stop('plot_clone_heatmap needs colData ', clone, ' (run identify_subclones)')
  if(high_quality && !('qc_overall' %in% names(cd))) stop('high_quality = TRUE needs colData qc_overall (run qc_overall)')
  if(g1_only && !('cycle_label' %in% names(cd))) stop('g1_only = TRUE needs colData cycle_label (run cell_cycle_label)')

  X <- as.matrix(SummarizedExperiment::assay(sbird_sce, assay_name))
  keep <- colSums(is.finite(X)) > 0 & !is.na(cd[[clone]])
  if(high_quality) keep <- keep & cd$qc_overall %in% 'pass'
  if(g1_only) keep <- keep & cd$cycle_label %in% 'G1'
  sel <- which(keep)
  what <- paste(c(if(high_quality) 'qc_overall pass only' else 'all QC verdicts',
                  if(g1_only) 'G1 only' else 'all cell-cycle labels'), collapse = '; ')
  count <- sprintf('%d cells (%s)', length(sel), what)
  title <- if(is.null(plot_title)) paste('copy number by clone:', count) else paste0(plot_title, '\n', count)

  if(!is.null(file)){
    grDevices::pdf(file, width = width, height = height)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  if(!length(sel)){
    grid::grid.newpage()
    grid::grid.text(paste0(title, '\nno cell in this selection'), gp = grid::gpar(fontsize = 14))
    return(invisible(character(0)))
  }

  m <- t(X[, sel, drop = FALSE])
  cl <- cd[[clone]][sel]
  lv_cl <- sort(unique(cl))
  # within each clone: hierarchical clustering (NA counted as 0 for the distances only)
  ord <- unlist(lapply(lv_cl, function(k){
    i <- which(cl == k)
    if(length(i) < 2) return(i)
    m0 <- m[i, , drop = FALSE]; m0[!is.finite(m0)] <- 0
    i[stats::hclust(stats::dist(m0))$order]
  }), use.names = FALSE)
  n_cl <- table(cl)
  lab_cl <- stats::setNames(ifelse(lv_cl == 0, sprintf('0: fits\nno clone\n(%d)', as.integer(n_cl[as.character(lv_cl)])),
                                   sprintf('clone %s\n(%d)', lv_cl, as.integer(n_cl[as.character(lv_cl)]))), lv_cl)
  row_f <- factor(lab_cl[as.character(cl[ord])], levels = lab_cl)

  # chromosome names over the columns, alternately above and below a line so that small chromosomes stay legible
  chr <- sub('^chr', '', as.character(SummarizedExperiment::rowData(sbird_sce)$chr))
  lv <- c(as.character(1:22), 'X', 'Y')
  lv <- c(lv[lv %in% chr], setdiff(unique(chr), lv))
  lab <- ifelse(seq_along(lv) %% 2 == 1, paste0(lv, '\n'), paste0('\n', lv))
  col_f <- factor(lab[match(chr, lv)], levels = lab)

  col_fun <- circlize::colorRamp2(breaks = 0:11,
                                  colors = c('#496bab', '#9fbdd7', '#c1c1c1', '#e9c47e', '#d6804f', '#b3402e',
                                             '#821010', '#6a0936', '#ab1964', '#b6519f', '#ad80b9', '#c2a9d1'))
  ann <- cell_state_annotation(as.data.frame(cd)[sel[ord], , drop = FALSE], verdict = TRUE)
  old_msg <- ComplexHeatmap::ht_opt('message')
  ComplexHeatmap::ht_opt(message = FALSE)
  on.exit(ComplexHeatmap::ht_opt(message = old_msg), add = TRUE)
  ht <- ComplexHeatmap::Heatmap(m[ord, , drop = FALSE], name = 'copy number', col = col_fun, na_col = 'white',
                                cluster_rows = FALSE, cluster_columns = FALSE, row_split = row_f, column_split = col_f,
                                column_title_gp = grid::gpar(fontsize = 8), column_gap = grid::unit(0.5, 'mm'),
                                row_title_rot = 0, row_title_gp = grid::gpar(fontsize = 8), row_gap = grid::unit(1, 'mm'),
                                show_row_names = FALSE, show_column_names = FALSE, left_annotation = ann,
                                heatmap_legend_param = list(at = 0:11), use_raster = use_raster)
  ComplexHeatmap::draw(ht, column_title = title, column_title_gp = grid::gpar(fontsize = 14, fontface = 'bold'),
                       merge_legend = TRUE)
  invisible(colnames(sbird_sce)[sel[ord]])
}
