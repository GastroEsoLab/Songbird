![Drawing of a Bird on a musical staff with a artistic rendition of the algorithm](https://github.com/GastroEsoLab/Songbird/blob/master/banner.jpg)
Songbird is a WGD aware copy number caller specifically designed for _very low_ coverage single cell whole genome sequencing data. It was initially designed for DLP+ , but is extensible to any WGS method that uses Tn5 prior to PCR amplification to ligate library adaptors to genomic fragments. For more details, please see our preprint on [bioRxiv](https://doi.org/10.64898/2025.12.18.693686).

# Quickstart

## Install
Songbird largely uses packages you can get from Bioconductor & CRAN. However, the per-genome qDNASeq annotations require manual install.
```R
BiocManager::install("QDNAseq.hg19")
remotes::install_github("asntech/QDNAseq.hg38@main")
remotes::install_github("GastroEsoLab/QDNAseq.hs1@main")
remotes::install_github("GastroEsoLab/Songbird@main")
```

## Bedpe Generation
### From a merged BAM, in R (1.7.0)
`split_merged_bam()` reads the DLP+ pipeline's merged BAM(s), where each read carries its cell in the `CB` tag, and writes one `<cell>.bam.bedpe.gz` per cell. It makes no per-cell BAMs, and needs neither sinto nor samtools.
- **Rules:** those of `preprocess_mergedBam.sh` below: MAPQ ≥ 30 on both mates, proper pairs, duplicates removed per cell.
- **Output:** the same lines as that script, apart from row order and a few documented edge cases (`?split_merged_bam`), such as bedtools' end-of-file self-pair (at most one line per cell).
- **Input:** the BAMs must be indexed (`.bai` or `.csi`).
```R
split_merged_bam('hTert-1-BLT-1X_139571A/alignment/all_cells_bulk.bam', outdir = '~/hTert-1-BLT-1X', cores = 8)
bedpes <- list.files('~/hTert-1-BLT-1X/individualBams', pattern = 'bedpe.gz$', full.names = TRUE)
sbird_sce <- process.batch(bedpes = bedpes, genome = 'hg38')   # no BAMs needed: depth is counted from the fragments
```
Without BAMs, read depth per bin is the number of fragments in the bedpe, corrected for GC and mappability by QDNAseq. With BAMs it is QDNAseq's read count from the BAM.
- **Cells** are taken from the header's `@CO CB:` lines unless `cells` is given.
- **Several BAMs:** give all BAMs of a library in one call (e.g. `all_cells_bulk.bam` and `all_cells_bulk_control.bam`); they are combined per cell.
- **Resuming:** cells already done are skipped, so an interrupted run resumes; use `overwrite = TRUE` after changing inputs or filters.
- **Cells without fragments** get no file, with a warning.
- **Output files:** `split_summary.tsv` has the counts per cell, and `CellIDList.txt` the cells written.
- **Memory:** about 13 GB per worker for a 12 GB merged BAM; choose `cores` to fit (a 12 GB BAM with 12 workers took 5–10 min).

### With the shell scripts
  - Requires [Sinto](https://timoast.github.io/sinto/basic_usage.html), [GNU Parallel](https://www.gnu.org/software/parallel/), [bedtools > 2.30.0](https://github.com/arq5x/bedtools2/releases/tag/v2.30.0), and [samtools > 1.16.1](https://github.com/samtools/samtools/releases/tag/1.16).
  - The scripts are in `bam_preprocessing/`. Both keep properly paired reads with MAPQ ≥ 30, remove duplicates (`samtools markdup -r`) and write one `<cell>.bam.bedpe.gz` per cell next to its bam.
  - From one merged bam with cell barcodes (`preprocess_mergedBam.sh` splits it with sinto, using `CellIDGenerator.R`, into the `individualBams` subdirectory of the output folder):
```bash
bash bam_preprocessing/preprocess_mergedBam.sh -b /path/to/all_cells.bam -o ~/htert-1/
```
  - From a folder of per-cell bams (note the trailing `/`; `-t` is a folder for temporary sort files):
```bash
bash bam_preprocessing/preprocess_splitBams.sh -b ~/htert-1/individualBams/ -t /tmp/
```

## Run Songbird
```R
library(devtools)
setwd('~/Songbird/')
load_all()

folder = '~/hTert-1/individualBams'
bedpes <- list.files(folder, pattern = 'bedpe(\\.gz)?$', full.names = T)
bams <- list.files(folder, pattern = 'bam$', full.names = T)
sbird_sce <- Songbird::process.batch(bams = bams, bedpes = bedpes, genome = 'hg38', n_cpu = 36)
g <- fit_overlap_g_pairs(sbird_sce)$g              # calibration factor from pairs of cells (no control needed)
sbird_sce <- ploidy_correction(sbird_sce, g = g)   # scale and copy numbers per cell from the overlaps (1.15.0)
sbird_sce <- copyCall(sbird_sce)                   # assay 'copy'
sbird_sce <- identify_subclones(sbird_sce)
```
From 1.15.0 `ploidy_correction` fits each cell with the model C = g · E · (k − 1 + A)/k (`cell_excess_A`): k is the copy number of a depth segment and A is the excess of overlaps of the cell (overlaps that do not come from a second copy). `copyCall` delivers the fitted copy numbers.
- **No call below 300,000 fragments.** Cells with fewer fragments in the bins of the fit (`min_fragments`) get `ploidy_source = 'too_shallow'` and NA copy numbers (`copy_anchor = 'none'`).
- **No doubling logic.** Nothing in this pipeline clusters cells, tests for a doubled genome or prefers even ploidies. A G2 cell, a well with two cells or a cell after whole-genome doubling is fitted like any other cell and reads its own ploidy.
- **Limit.** A cell with a single copy state (a flat G2 cell, for example) cannot fix its scale from its overlaps; there the excess of the other cells of its group decides (`group =`), and such a cell can read one copy off. Check `A_status` and `qc_overall` (checks `scale_status`, a warning, and `no_call`, a fail).
- **QC.** `qc_overall(sbird_sce)` gives one verdict per cell. A cell without a call fails.
- **Older methods, on request only.** `ploidy_correction(method = 'overlap')` (overlap HMM with offset F; default of 1.5.0–1.14.0), `method = 'window'` (clusters and whole-genome-doubling test; 1.4.0 and earlier; the only choice for BAM-only input) and `copyCall(anchor = 'peak')` or `fallback = 'peak'` (search over modal states).

### With calibration and QC (1.6.0; the overlap HMM, `method = 'overlap'`)
The overlap rate is (k − 1)/k times its expectation only up to a factor g close to 1. g matters above about 4 copies. Fit it on G2 cells of a diploid control processed the same way (k = 4), then refit the sample with it:
```R
control <- ploidy_correction(process.batch(bams = control_bams, bedpes = control_bedpes, genome = 'hg38'), method = 'overlap')
fit <- fit_overlap_g(control, k = 4)            # fit$g, fit$n_cells
sbird_sce <- ploidy_correction(sbird_sce, g = fit$g, method = 'overlap')
sbird_sce <- copyCall(sbird_sce)
sbird_sce <- cell_cycle_label(sbird_sce)         # G1 / S / G2 relative to the sample's G1 cells
sbird_sce <- overlap_qc(sbird_sce)               # qc_* flags and qc_pass (includes adjacency_qc)
ploidy_summary(sbird_sce, by = 'cycle_label')
plot_cn_qc(sbird_sce, 'songbird_qc.pdf')         # one PDF: summary page + one page per cell
plot_cn_heatmaps(sbird_sce, 'songbird_heatmaps.pdf')  # 6 heatmaps: depth / overlap / adjacency x per bin / segmented
plot_overlap_scatter(sbird_sce, 'songbird_overlap_scatter.pdf')      # per cell: observed vs expected overlaps per bin
plot_adjacency_scatter(sbird_sce, 'songbird_adjacency_scatter.pdf')  # per cell: observed vs expected neighbours per bin
plot_count_scatter(sbird_sce, 'songbird_count_scatter.pdf')          # per cell: raw neighbours vs raw overlaps per bin
plot_rate_scatter(sbird_sce, 'songbird_rate_scatter.pdf')            # per cell: adjacency rate vs overlap rate per bin
```
`plot_count_scatter()` puts each bin's raw counts against each other: same-molecule neighbours above background on x, and overlapping pairs on y. Bins with k copies fall on the line C = (k − 1)·g/(μ′ρ)·D through the origin, and depth moves a bin outward along it. The right panel colours bins by reads per bin.
`plot_rate_scatter()` puts each bin's adjacency rate against its overlap rate. Both are set by H, the chance that two fragments come from the same copy, so bins should lie on the line y = g − (g/μ′)·x, at (μ′/k, g·(k − 1)/k) for k copies. The right panel colours the bins by reads per bin. Its diamonds pool the bins per decile of reads, showing whether shallow or deep bins leave the line.
In the two scatter plots each dot is a bin, coloured by its HMM state. Dashed lines show the theory for 1–8 copies: y = g·(k − 1)/k·x for overlaps, and y = x/k for same-molecule neighbours. Four fits are drawn: least squares (black) and identity-link Poisson (green), each through (0, 0) (solid) and with a free intercept (dot-dash). For overlaps the Poisson fit through (0, 0) is ΣC/ΣE, the HMM's own scale. Bins of a uniform cell follow one line; bins of an aneuploid cell split between lines by HMM state.
`plot_cn_qc()` puts three copy-number estimates of each cell on one axis along the autosomes:
- read depth (corrected reads and the final copy calls);
- overlaps (rolling estimate, HMM state, value per HMM segment);
- same-molecule adjacency (rolling estimate, once `adjacency_qc()` has run).

The first page plots HMM ploidy against the copy calls, and the overlap–adjacency line.
Without a control, g = 1 (uncalibrated). In the 2026-11 review this read 2 and 4 copies correctly, and 6 and 8 copies about 15% low.

`adjacency_qc()` (called by `overlap_qc()`) compares two signals counted by `process.batch`: overlaps between fragments of different copies, and same-molecule neighbours, which share the 9 bp Tn5 duplication. For any copy-number profile they lie on one line per run, and cells far from it are flagged (`qc_adjacency`). Where the line does not hold for a group (R² < 0.3), no flags are set and a warning is given. Use `fit_overlap_g()` for calibration, not the line's intercept. The overlap rate is slightly higher than (k − 1)/k at 2 copies and slightly lower at 4 and more, so the intercept overshoots g.

## Final Plotting
For your convience & to help with validating the copy number calls, we provide a couple of plotting functions
```R
# Plots a heatmap of the copy number state of the whole sample split by subclone
plot_heatmap(sbird_sce, assay_name = 'copy', row_split = sbird_sce$subclone)

# Plots an individual cell for comparing 
plot_cell(parameters)
```

# Parameters
Most of the impactful parameters are in the initial segmentation and ploidy estimation function. Downstream functions have fewer parameters

- **process.batch**: Performs initial ploidy estimation and segmentation on samples
  - bams: `(Required if not providing bedpe)` List of bam files to perform CN calling
  - genome: `(Required)` Genome version for the bams ('hg19', 'hg38', 'hs1' or 'mm10')
  - bedpes: `(Required if not providing bam)` List of bedpe files generated from the bams (`.bedpe` or `.bedpe.gz`). Bedpes and bams must be in the same order, and their names must match (`cell.bam` with `cell.bam.bedpe.gz`, `cell.bam.bedpe`, `cell.bedpe.gz` or `cell.bedpe`); otherwise `process.batch` stops. Songbird can be run without bedpe files, but will not be able to use novel ploidy estimation algorithm.
  - bin.size: `(Default: 500000)` Bin size in bp. Possible values depend on the available QDNAseq annotation objects, but are typically `1000, 5000, 10000, 15000, 30000, 100000, 500000, 1000000`
  - min_length: `(Default: 50)` Minimum fragment length for ploidy estimation. 50 seems to perform best for Illumina 150bp short read sequencing.
  - max_length: `(Default: NULL)` Maximum fragment length for ploidy estimation. The default (99th percentile of fragment lengths) performs well for Illumina 150bp short read sequencing, but longer fragment length tools may need to specify a smaller value to ensure that the ploidy estimation is performed on a region with similar genome accessibility. (Before 1.3.1 a value given here was ignored.)
  - tag_overlap: `(Default: 10)` Overlap between adjacent fragments from Tn5 tagmentation. Should only be 10 nt unless using a different transposase, or with trimmed sequencing data
  - n_cpu: `(Default: NULL)` Number of cores to split across. Defaults to all cpus which may cause memory issues with higher coverage samples
  - dup_window: `(Default: 0)` Fragments of the same orientation whose starts (or ends) differ by at most this many bp count as artefactual duplicates, and only one is kept. 0 removes exact shared starts and ends only.
  - overlap: `(Default: TRUE)` Also count all-pairs fragment overlaps per bin and their expected values (new in 1.4.0; see below). Needs bedpes. `FALSE` gives the 1.3.1 output.
  - near_start_exclusion: `(Default: 10)` Overlapping fragments that start within this many bp of each other are not counted.
  - expectation: `(Default: 'panel')` Which expected count gives `overlap_ploidy`: `'panel'` (start density of the run's other cells) or `'mask'` (uniform over the 50 bp tiles where the other cells have fragment starts).

### All-pairs overlap counts (1.4.0)
For every fragment, Songbird counts the other fragments that cover its start (and start more than `near_start_exclusion` bp before it). Fragments of the same DNA molecule never overlap, so these come from the cell's other copies, and per bin the count is (k − 1)/k times its expected value E for k copies. E is computed from where the run's *other* cells have fragment starts (50 bp tiles), so mappability and local accessibility are part of the expectation. `process.batch` therefore reads the bedpe files twice and keeps a pool of fragment starts for the run in memory (about 250 MB for hg38). The expectation needs at least 2 cells and no minimum depth. The panel is unbiased with any number of other cells: in synthetic runs it held from 2 cells upwards, at pooled depths from 0.01 to 7 starts per 50 bp tile. The cells of a run must share the same start density, i.e. the same genome, protocol and read filters. The precision of each cell's estimate is set by its own fragment count. The mask is uniform over the tiles where other cells have starts. In deep runs it does not follow an uneven start density within bins, so the panel is the default.

Outputs: assays `overlap_N`, `overlap_C`, `overlap_E_panel`, `overlap_E_mask`; `rowData(sce)$overlap_bin_set` (bins with bases ≥ 90, mappability ≥ 50, and QDNAseq `use` or mappability ≥ 80); and per cell `overlap_r_panel`, `overlap_r_mask` (ΣC/ΣE over the autosomal bin set) and `overlap_ploidy` = 1/(1 − r).

- **ploidy_correction**: Sets each cell's ploidy (`corr.ploidy`), which `copyCall` uses.
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_
  - method: `(Default: NULL)` `'excess'` (1.15.0; needs `process.batch(overlap = TRUE)`): each cell gets its scale and copy numbers from `cell_excess_A`; no clustering and no WGD test (`wgd` is NA). `'overlap'`: the overlap HMM (see below; default of 1.5.0–1.14.0). `'window'`: the 1.4.0 method, which clusters cells and averages `est_ploidy` within clusters, with WGD detection. With `NULL` an object without overlap counts is an error; `'window'` must be named.
  - g: `(Default: 1)` ('excess', 'overlap') Calibration factor for the overlap rate; 1 = uncalibrated. Use `fit_overlap_g_pairs()`.
  - group, excess_args: ('excess') colData column for the prior of A per group (e.g. the sample); named list of further arguments of `cell_excess_A`.
  - states: `(Default: 1:12)` ('overlap') Copy-number states of the HMM.
  - min_fragments: `(Default: 3e5)` ('excess') Cells with fewer fragments get no estimate and no call. ('overlap') Cells with fewer fragments in the HMM bins get the pooled ratio 1/(1 − r/g) instead of the HMM ploidy. At lower depth the HMM reads too high. On thinned real cells it beat the pooled ratio from about 2–3 × 10⁵ fragments for simple genomes, but only from about 5 × 10⁵ for strongly aneuploid ones.
  - min_fragments_pooled: `(Default: 1e5)` ('overlap') Cells with fewer fragments get no overlap-based ploidy (`corr.ploidy` NA, `ploidy_source = 'too_shallow'`). On thinned real cells the pooled ratio was off by up to 6 copies at 5 × 10⁴ fragments.
  - expectation, n_cpu: ('excess', 'overlap') `'panel'` or `'mask'` expected counts; number of cores.
  - min_reads: `(Default: 100000)` ('window') Reads per cell threshold used to collect reliable ploidy estimates for averaging & WGD detection
  - k: `(Default: 45)` ('window') Number of neighbors for building the graph prior to cluster detection.

### Overlap HMM (1.5.0)
Per cell, a hidden Markov model over the bins of `overlap_bin_set` (autosomes) fits C_b ~ Poisson(g · (k − 1)/k · E_b), with k the bin's copy number (states 1–12). The model uses one transition matrix for all chromosomes, fitted by Baum–Welch with a prior that favours staying in a state, and decodes each chromosome with Viterbi. Outputs:
- assay `hmm_cn`: the copy number of each bin from overlaps alone. It is coarse: chromosome-arm scale at about 1 M fragments.
- per cell: `hmm_ploidy` (mean `hmm_cn`), `hmm_frac_modal`, `hmm_bins`, `overlap_fragments`, `pooled_ploidy`, and `ploidy_source` (`'hmm'` or `'pooled_ratio'`).
- `hmm_overlap()` and `overlap_hmm()` can be called directly, e.g. to refit with a calibration factor g.

- **copyCall**: Integrates ploidy estimate and segmented data to make a final copy number call for each cell
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_ & ploidy corrected with _ploidy_correction_
  - n_cpu: `(Default: NULL)` Number of cores to split across. Copy Calling is quite efficient and fast, so all cores should be best
  - anchor: `(Default: NULL)` follows `ploidy_source`. `'excess'` (after `ploidy_correction(method = 'excess')`): the copy numbers of `cell_excess_A` (assay `copy_A`) as they are. `'hmm'` (after `method = 'overlap'`): for cells whose ploidy came from the HMM, reads per copy = median of segmented depth / `hmm_cn`, and each bin's copy number = round(segmented / reads per copy). `'peak'`: the 1.4.0 search over modal states around `corr.ploidy`; only on request. The source used per cell is in `copy_anchor`.
  - fallback: `(Default: 'none')` Cells without an anchor (too shallow, no estimate, pooled ratio) get NA copy numbers. `'peak'` sends them into the search over modal states, as before 1.15.0.
 
- **identify_subclones**: Performs final subclone identification. Cluster 0 contains all cells which failed to be clustered properly
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_
  - assay: `(Default 'copy')` Which data to use for clustering. Options are `counts`, `reads`, `segmented`, `copy`
  - k: `(Default: 30)` Number of neighbors for building the graph prior to cluster detection.
  - res: `(Default: 'auto')` Resolution parameter for leiden clustering. `'auto'` will automatically tune to maximize modularity
  - method: Not used; the neighbour graph is built on Euclidean distances of the changepoint matrix. Kept so that existing calls still work.
  - min_size: `(Default: 5)` Minimum cluster size. All cells in clusters smaller than this will be lumped into cluster 0
  - seed: (`Default: 1234)` For reproducibility. Pick your favorite number.
  - min_readCount: `(Default: 100000)` Minimum read count for breakpoint identification for clustering
  - column_name: `(Default: 'subclone')` RowData entry name for the subclone. Change if you want to save older clusterings

- **plot_heatmap**: Convienence function for Plotting
  - sce: `(Required)` Songbird object generated by _process.batch_
  - assay: `(Required)` Which data to plot. Options are `counts`, `reads`, `segmented`, `copy`
  - cell_attribs: `(Default: NULL)` Which columns from RowData should be used to annotate the cells
  - rowClust: `(Default: TRUE)` Whether or not to cluster the rows
  - use_raster: `(Default: TRUE)` Whether or not to rasterize the heatmap. Raster heatmaps will plot faster, but lack detail & may hide focal amps
  - bin_attribs: `(Default: NULL)` Which columns from ColData should be used to annotate the cells
  - return: `(Default: FALSE)` Whether or not to return the heatmap object. Useful for plotting with `cowplot::plot_grid`
  - row_title: `(Default: NULL)` Row title to display
  - plot_title: `(Default: NULL)` Overall Plot Title
  - legend_title: `(Default: NULL)` Heatmap legend label. NULL uses the assay name specified
  - show_cellNames: `(Default: FALSE)` Whether or not to add the cell names to the plot
 
- **plot_cell**: Useful plotting function for hand validating CN calls vs reads
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_
  - cell: `(Required)` Cell Name to grab from the sbird single cell experiment object
  - assay: `(Default: 'copy')` Which assay to pull from
  - chr: `(Default: NULL)` Which chromosome to plot. NULL plots all chromosomes
  - return_plot: `(Default: FALSE)` Whether or not to return the ggplot object. Useful for plotting with `cowplot::plot_grid`

# Tips for use

## Minimum Read Depth Requirements
Songbird is able to accurately estimate the true ploidy of a cell up to hexaploid (CN 6). Depending on the cell's ploidy, the tool requires a minimum of 0.0025x (Diploid) to 0.01x (Pentaploid) coverage per cell to get an accurate copy number estimate. For a 150bp Illumina shortread sequencer, that corresponds to 50000 (Diploid) or 200000 (Pentaploid) reads per cell. 

## Focal amplifications
Cells with many highly amplified, small structural variants (<10kbp in size) can cause the ploidy estimator to overestimate. We filter for this by leaving out the fragments whose overlap counts (overlap window plus background window) are above the cell's 99th percentile. This filter is always on (the `focal_amps` option was removed in 1.3.0).

## Use with long read sequencing
In the paper we demonstrate accurate ploidy estimation on data sequenced with PacBio long read sequencing. In order to get a proper ploidy estimate we had to limit the longest fragments considered for ploidy estimation to 8kbp. Since Songbird compares the overlapping read density to upstream read density, an extremely long upstream window can cause the algorithm to consider regions with different genome availability for ploidy estimation. This causes inaccurate estimation.



Banner designed by [Jennifer Jones](https://github.com/jejonesu)
