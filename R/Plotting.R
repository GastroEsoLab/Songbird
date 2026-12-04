
#' plot_heatmap
#'
#' Plots one assay as a cells x bins heatmap (ComplexHeatmap), with the bins in genome order and split by
#' chromosome. The chromosome of each bin is rowData \code{chr}, named without "chr" ("1" to "22", "X", "Y").
#' Rows (cells) are always clustered.
#'
#' An assay whose name contains "copy" (\code{copy}, \code{copy_A}, ...) is drawn with fixed copy-number colours
#' for 0 to 11 copies (values above 11 take the colour of 11). NA in such an assay is drawn white, not as 0
#' copies: a cell without a call (a white row) and, from 1.21.1, the bins without a call (the excluded short arms
#' of \code{annotate_arms} and the bins that QDNAseq filtered, most of chrY; before 1.21.1 these were drawn as 0).
#' The order of the cells and of the row slices (\code{row_split}) is that of the matrix with NA counted as 0, as
#' before 1.21.1 (with a \code{row_split} that is not a vector, NA is still drawn as 0). Any other assay is drawn
#' on a continuous scale (scico "batlow") between its 1st and 99th percentiles, with NA drawn as 0.
#'
#' @param sce songbird object
#' @param assay_name the name of the assay to plot
#' @param cell_attribs colData column names drawn as annotations to the left of the cells; a vector whose names,
#'   if given, become the annotation labels. Numeric columns are drawn as bars (limited to their 1st to 99th
#'   percentiles), others as colours
#' @param row_split vector with one value per cell that splits the rows into groups, typically the clone
#'   (\code{sce$subclone})
#' @param rowClust not used: the rows are always clustered
#' @param use_raster use raster graphics for the heatmap body
#' @param bin_attribs rowData column names drawn as annotations above the bins (NA drawn as 0), named as
#'   \code{cell_attribs}
#' @param return TRUE returns the Heatmap object; FALSE draws it
#' @param row_title title for the rows of the heatmap
#' @param plot_title title of the heatmap. From 1.21.1 the chromosome names are shown over their columns (before,
#'   no names were shown). When the heatmap is drawn (\code{return = FALSE}) the title goes above them; a returned
#'   heatmap has it as its column title, in place of the chromosome names (give it to
#'   \code{ComplexHeatmap::draw(column_title = )} instead to keep them)
#' @param legend_title title of the heatmap legend
#' @param show_cellNames show the cell names
#'
#' @return a ComplexHeatmap Heatmap object if \code{return = TRUE}; otherwise the heatmap is drawn on the current
#'   device
#'
#' @examples
#' \dontrun{
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' sbird_sce <- leiden_clones(sbird_sce)
#' clustered <- sbird_sce[, !is.na(sbird_sce$subclone)]   # cells without a clone have no split value
#' plot_heatmap(clustered, "copy", cell_attribs = c(ploidy = "corr.ploidy"),
#'              row_split = clustered$subclone)
#' }
#' @export
plot_heatmap <- function(sce, assay_name, cell_attribs = NULL, row_split = NULL,
                         rowClust = T, use_raster = TRUE, bin_attribs = NULL, return = FALSE,
                         row_title = NULL, plot_title = NULL, legend_title = NULL,
                         show_cellNames = FALSE){

  # Extract the matrix and split by chromosomes
  matrix <- t(SummarizedExperiment::assay(sce, assay_name))
  # 1.21.1: in a copy assay, NA (a cell without a call, 1.15.0; a bin without a call: excluded arm or a bin that QDNAseq
  # filtered) is drawn white, not as 0 copies; the rows are clustered and ordered as before, with NA as 0
  is_copy <- grepl('copy', assay_name)
  if(!is_copy) matrix[is.na(matrix)] <- 0
  chr_names <- SingleCellExperiment::rowData(sce)$chr

  #Put a new line after odd chromosome names and before even chromosome names
  chr_names <- ifelse(grepl('(1$|3$|5$|7$|9$|11$|13$|15$|17$|19$|21$|X)', chr_names), paste0(chr_names, '\n'), paste0('\n', chr_names))
  chr_names <- factor(chr_names, levels = c("1\n", "\n2", "3\n", "\n4", "5\n",
                                            "\n6", "7\n", "\n8", "9\n", "\n10",
                                            "11\n", "\n12", "13\n", "\n14", "15\n",
                                            "\n16", "17\n", "\n18", "19\n", "\n20",
                                            "21\n", "\n22", "X\n", "\nY" ))

  # Set colormap
  if(grepl('copy', assay_name)){
    colScale <- circlize::colorRamp2(breaks = 0:11,
                                     colors = c('#496bab', '#9fbdd7', '#c1c1c1', '#e9c47e',
                                                '#d6804f', '#b3402e', '#821010', '#6a0936',
                                                '#ab1964', '#b6519f', '#ad80b9', '#c2a9d1'))
    matrix[matrix > 12] = 12
  }else{
    minMax <- stats::quantile(matrix, c(0.01, .99), na.rm = T)
    colScale <- circlize::colorRamp2(seq(from = minMax[1], to = minMax[2], length.out = 1000),
                                     scico::scico(1000, palette = 'batlow'))
  }

  #Create cell annotations
  if(!is.null(cell_attribs)){
    # Check that cell_attribs is a vector
    metadata <- as.data.frame(sce@colData)

    if(!is.vector(cell_attribs)){
      stop('cell_attribs must be a named vector of metadata columns')
    }

    if(!all(cell_attribs %in% names(metadata))){
      stop('cell_attribs must be a named vector of metadata columns')
    }

    if(is.null(names(cell_attribs))){
      names(cell_attribs) <- cell_attribs
    }

    lt <- lapply(metadata[,cell_attribs,drop=F], function(x) gen_annobar(x, 'row'))
    names(lt) <- names(cell_attribs)
    cell_anno <- do.call(ComplexHeatmap::rowAnnotation, lt)

    for(i in 1:length(cell_anno@anno_list)){
      cell_anno@anno_list[[i]]@name_param$rot <- 45
    }
  }else{
    cell_anno <- cell_attribs
  }

  # Repeat for the bin attribs
  if(!is.null(bin_attribs)){
    metadata <- get_binMetadata(sce)
    metadata[is.na(metadata)] <- 0
    if(!is.vector(bin_attribs)){
      stop('bin_anno must be a named vector of metadata columns')
    }

    if(!all(bin_attribs %in% names(metadata))){
      stop('bin_anno must be a named vector of metadata columns')
    }

    if(is.null(names(bin_attribs))){
      names(bin_attribs) <- bin_attribs
    }

    lt <- lapply(metadata[,bin_attribs,drop=F], function(x) gen_annobar(x, 'column'))
    names(lt) <- names(bin_attribs)
    bin_anno <- do.call(ComplexHeatmap::HeatmapAnnotation, lt)
  }else{
    bin_anno <- bin_attribs
  }


  # 1.21.1, copy assays: the order of the cells and of the row slices is the one of the matrix with NA as 0 (as up to
  # 1.21.0: ComplexHeatmap orders the slices by their means, and NA would change those means or, in a slice of cells
  # without a call, stop the clustering). It is taken from a heatmap of that matrix and then given as a fixed order.
  row_clust <- TRUE; row_ord <- NULL
  zero <- matrix; zero[is.na(zero)] <- 0
  # a row_split that is not a vector (e.g. a data.frame of several columns): NA drawn as 0, as up to 1.21.0
  if(is_copy && !(is.null(row_split) || is.atomic(row_split))) matrix <- zero
  if(is_copy && (is.null(row_split) || is.atomic(row_split))){
    ref <- ComplexHeatmap::prepare(ComplexHeatmap::Heatmap(zero, cluster_columns = FALSE, cluster_rows = TRUE,
                                                           row_split = row_split, show_heatmap_legend = FALSE))
    ro <- ComplexHeatmap::row_order(ref)
    if(is.list(ro)){
      # the slices in the order of the reference, named as there
      nm <- names(ro)
      if(is.null(nm) || anyDuplicated(nm)) nm <- as.character(seq_along(ro))
      slice <- integer(nrow(matrix))
      for(k in seq_along(ro)) slice[ro[[k]]] <- k
      row_split <- factor(nm[slice], levels = unique(nm))
      ro <- unlist(ro, use.names = FALSE)
    }
    row_clust <- FALSE; row_ord <- ro
  }

  # Plot the heatmap. 1.21.1: the chromosome names are drawn over their columns (character(0) keeps the split
  # labels; NULL, as before, drew none); when the heatmap is drawn here, plot_title goes above them; a returned
  # heatmap with a plot_title has it as its column title in their place (as before)
  p <- ComplexHeatmap::Heatmap(matrix,
               na_col = 'white',
               cluster_columns = F,
               cluster_rows = row_clust,
               row_order = row_ord,
               show_row_names = show_cellNames,
               show_column_names = F,
               column_split = chr_names,
               show_row_dend = F,
               row_split = row_split,
               left_annotation = cell_anno,
               top_annotation = bin_anno,
               col = colScale,
               use_raster = use_raster,
               row_title = row_title,
               column_title = if(return && !is.null(plot_title)) plot_title else character(0),
               name = legend_title)

  if(return){
    return(p)
  }else if(is.null(plot_title)){
    plot(p)
  }else{
    ComplexHeatmap::draw(p, column_title = plot_title)
  }
}

#' gen_annobar
#'
#' @param values a vector of values to plot as an annotation bar
#' @param orientation a string indicating the orientation of the annotation bar, either 'row' or 'column'
#' @param ylim a numeric vector of length 2 indicating the limits of the y-axis for the barplot. If NULL, the limits will be set to the 1st and 99th percentiles of the values.
#'
#' @return a ComplexHeatmap annotation object
#' @noRd
gen_annobar <- function(values, orientation, ylim = NULL){
  if(!is.numeric(values)){
    return(ComplexHeatmap::anno_simple(values, which = orientation))
  }else{
    if(is.null(ylim)){
      ylim <- minMax <- stats::quantile(values, c(0.01, .99), na.rm = T)
    }
    values[values > ylim[2]] <- ylim[2]
    values[values < ylim[1]] <- ylim[1]
    return(ComplexHeatmap::anno_barplot(values, ylim = ylim, which = orientation))
  }
}


#' get_binMetadata
#'
#' @param sce songbird object
#'
#' @return the bin (row) metadata of the songbird object as a data.frame
#' @noRd
get_binMetadata <- function(sce){
  return(as.data.frame(sce@rowRanges@elementMetadata))
}

#' plot_cell
#'
#' Plots one cell along the genome: the values of \code{assay} over the corrected reads per bin (assay
#' \code{reads}), which are scaled to the mean of \code{assay}. An assay whose name contains "copy" (\code{copy},
#' \code{copy_A}, ...) is drawn with the copy-number colours of \code{plot_heatmap}; any other assay is drawn in
#' black over grey reads. A cell without values in \code{assay} (a cell without a call, whose \code{copy}
#' column is NA) gives a message and a plot of its reads alone, in grey, on their own scale.
#'
#' @param sbird_sce songbird object
#' @param cell cell name to plot
#' @param assay assay to plot. Will be overlaid over reads
#' @param chr chromosome(s) to plot, for example \code{"3"} or \code{c("3", "X")} (with or without "chr"); if
#'   NULL all chromosomes will be plotted. Only the bins of these chromosomes are drawn (from 1.15.0). The reads
#'   keep the scale of the whole cell. An unknown chromosome is an error.
#' @param return_plot if TRUE, returns the plot object instead of plotting it
#'
#' @return a ggplot object if \code{return_plot = TRUE}; otherwise the plot is drawn
#'
#' @examples
#' \dontrun{
#' sbird_sce <- copyCall(ploidy_correction(sbird_sce, g = g))
#' plot_cell(sbird_sce, colnames(sbird_sce)[1])
#' plot_cell(sbird_sce, colnames(sbird_sce)[1], chr = c("7", "8"))
#' }
#' @export
plot_cell <- function(sbird_sce, cell, assay = 'copy', chr = NULL, return_plot = FALSE){
  copy_mtx <- SummarizedExperiment::assay(sbird_sce, assay)
  reads_mtx <- SummarizedExperiment::assay(sbird_sce, 'reads')
  # 1.21.1: one column per cell name (before, an unknown or repeated name failed later with an unclear error)
  jc <- which(colnames(sbird_sce) == cell)
  if(length(jc) != 1) stop('plot_cell: cell ', cell, if(length(jc)) ' occurs more than once in the object' else ' is not in the object')

  dat <- data.frame(copy = as.numeric(copy_mtx[, jc]),
                    reads = as.numeric(reads_mtx[, jc]),
                    bin_number = seq(1, nrow(reads_mtx)),
                    bin_name = if(is.null(rownames(reads_mtx))) rep(NA_character_, nrow(reads_mtx)) else rownames(reads_mtx))
  # 1.15.0: a cell without a call has no values to scale the reads to; show the reads alone
  no_values <- !any(is.finite(dat$copy))
  if(no_values){
    message('plot_cell: cell ', cell, ' has no values in the assay "', assay, '" (no call); only its reads are shown')
  }
  # 1.21.1: a bin that QDNAseq filtered has no corrected depth (reads and segmented are stored as 0, the copy calls are
  # NA): neither its reads nor its value in the assay are drawn
  fl <- filtered_bins(sbird_sce)
  if(!is.null(fl)){
    f <- fl[, jc]
    dat$reads[f] <- NA_real_; dat$copy[f] <- NA_real_
  }
  dat$outlier <- dat$copy > stats::quantile(dat$copy, 0.95, na.rm = T)
  # Scale the reads to fit on the plot grid: over the bins with both values (1.21.1; before, the mean of the reads also
  # counted the bins without a call, whose copy is NA)
  ok <- is.finite(dat$copy) & is.finite(dat$reads)
  deviation <- if(no_values) 1 else sum(dat$copy[ok]) / sum(dat$reads[ok])
  dat$adj_reads <- dat$reads*deviation

  # The chromosome of each bin: from the row names ("<chr>_..."); an object without row names uses rowData chr
  # (1.15.0)
  rd_chr <- SummarizedExperiment::rowData(sbird_sce)$chr
  dat$chr <- if(!is.null(rownames(reads_mtx))) gsub('^([0-9]+|X|Y)_.*', '\\1', dat$bin_name) else
    if(!is.null(rd_chr)) sub('^chr', '', as.character(rd_chr)) else rep('', nrow(dat))
  # 1.15.0: the bins of the requested chromosome(s) are selected here, before the plot is built. Before, the
  # selection came after the plot was built and had no effect. The scale of the reads and the outlier limit
  # above are those of the whole cell, so a chromosome looks the same alone and in the whole-genome plot.
  if(!is.null(chr)){
    keep <- sub('^chr', '', dat$chr) %in% sub('^chr', '', as.character(chr))
    if(!any(keep)) stop('plot_cell: no bin of chromosome ', paste(chr, collapse = ', '), ' in the object')
    dat <- dat[keep, , drop = FALSE]
  }

  # Set plotting max based on outliers
  # the copy colours for every assay whose name contains "copy", as plot_heatmap does (1.15.0; before, only "copy")
  use_colors <- grepl('copy', assay) && !no_values
  if(no_values){
    ymax <- 1.05 * stats::quantile(dat$adj_reads, 0.999, na.rm = T)
    if(!is.finite(ymax) || ymax <= 0) ymax <- 1
    p <- ggplot2::ggplot(dat, ggplot2::aes(x = bin_number, y = adj_reads)) + ggplot2::geom_point(size = 0.3, color = 'grey', na.rm = TRUE)
  }else if(use_colors){
    v <- dat$copy[!dat$outlier & is.finite(dat$copy)]                 # none on a chromosome without any call
    ymax <- max(10, if(length(v)) max(v) else 0)

    colors <- c('#496bab', '#9fbdd7', '#c1c1c1', '#e9c47e',
                '#d6804f', '#b3402e', '#821010', '#6a0936',
                '#ab1964', '#b6519f', '#ad80b9', '#c2a9d1')
    names(colors) <- c(0:11)
    dat$copy[dat$copy>11] <- 11
    p <- ggplot2::ggplot(dat, ggplot2::aes(x = bin_number, y = adj_reads, color = as.factor(copy))) + ggplot2::geom_point(size = 0.3, na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(y = copy), na.rm = TRUE)
  }else{
    ymax <- if(any(is.finite(dat$copy))) stats::quantile(dat$copy, 0.99, na.rm = T) else 1
    p <- ggplot2::ggplot(dat, ggplot2::aes(x = bin_number, y = adj_reads)) + ggplot2::geom_point(size = 0.3, color = 'grey', na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(y = copy), na.rm = TRUE)
  }

  # Get the plotting position for the chromsomes, from the bins that are drawn (bin_number is the position of a
  # bin in the whole object, also when only some chromosomes are drawn)
  chr_labels <- unique(dat$chr)
  chr_locs <- sapply(chr_labels, function(x) mean(dat$bin_number[dat$chr == x]))
  border_locs <- sapply(chr_labels, function(x) max(dat$bin_number[dat$chr == x]))
  border_locs <- border_locs[seq_len(length(border_locs)-1)]
  all_locs <- c(chr_locs, border_locs)
  all_labels <- c(chr_labels, rep('', length(border_locs)))
  all_tics <- c(rep(NA, length(chr_locs)), rep('black', length(border_locs)))

  # the colour scale only where the copy colours are used (it was called with an undefined object for other assays)
  if(use_colors) p <- p + ggplot2::scale_color_manual(name = 'Copy\nNumber', values = colors)
  y_breaks <- if(no_values) ggplot2::waiver() else seq(0, ymax, 1)
  y_name <- if(no_values) 'Reads (corrected), no call' else 'Copy Number'
  p <- p +
    ggplot2::scale_y_continuous(name = y_name, breaks = y_breaks, labels = y_breaks, limits = c(0, ymax)) +
    ggplot2::scale_x_continuous(name = 'Chromosome', breaks = all_locs, labels = all_labels) + ggplot2::theme_classic() +
    ggplot2::theme(axis.ticks.x = ggplot2::element_line(color = all_tics))

  if(return_plot){return(p)}
  else{plot(p)}
}

