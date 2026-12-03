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
sbird_sce <- Songbird::process.batch(bedpes = bedpes, genome = 'hg38', n_cpu = 36)

# 1. calibration factor and crossings (both read the fragment files again), and the dispense blocks (from the well positions)
g <- fit_overlap_g_pairs(sbird_sce, n_pairs = 40)$g   # calibration factor g, from pairs of different cells
sbird_sce <- count_crossings(sbird_sce, n_cpu = 16)   # overlaps inside one molecule (the term A)
sbird_sce <- dispense_blocks(sbird_sce)               # wells in dispense order, 8 rows per block (colData dispense_block)

# 2. optional inputs
rt <- bin_rt_track(sbird_sce, track, cell_type = 'RPE')    # a column of your replication-timing track (?bin_rt_track)
sbird_sce <- sphase_score(sbird_sce, rt)                   # S-phase cells: flagged, and left out of the block constants
exposure <- well_exposure(read_well_metadata(hmmcopy_metrics = chip_hmmcopy_metrics))   # read totals and sequenced share per well
wells <- chip_wells(chip_bedpes, experiment = chip_samples, M = exposure)   # ALL wells of the chip, every sample on it
fit <- fit_chip_contamination(count_twins(wells, n_cpu = 16))               # twins on autosomes; rows and columns exchange library molecules
sbird_sce <- add_contamination(sbird_sce, fit)             # index hopping per well (colData contam_hop)

# 3. scale, copy numbers and QC
sbird_sce <- ploidy_correction(sbird_sce, g = g)   # the block model (1.18.0): scale and copy numbers per cell
sbird_sce <- copyCall(sbird_sce)                   # assay 'copy'
sbird_sce <- overlap_adjacency_qc(sbird_sce)       # overlaps against same-molecule neighbours, per segment
sbird_sce <- qc_overall(sbird_sce)                 # one verdict per cell

# 4. clones and cell-cycle labels (1.20.0)
sbird_sce <- identify_subclones(sbird_sce)         # clones by Leiden clustering of the profiles (leiden_clones); colData 'subclone'
sbird_sce <- cell_cycle_label(sbird_sce)           # S from sphase_score; G1 / between / G2 / >G2 relative to the G1 cells of the clone
```
From 1.18.0 `ploidy_correction` runs the **block model** (`cell_block_model`). For a depth segment with k copies, the expected number of overlapping fragment pairs is

    μ = g · E · [1 − (1 − A) · k / (k + f)²],    f = φ_b · q_avg + P · h/(1 − h) · q_donor

| Term | What it is | Where it comes from |
|---|---|---|
| E | overlaps expected if every pair of fragments came from two different molecules | `process.batch` (assay `overlap_E_panel`) |
| g | calibration: the rate that fragments of two *different* cells reach against E (about 0.97) | `fit_overlap_g_pairs` |
| A | share of same-molecule pairs that overlap anyway (half-site Tn5 insertions), one value per dispense block | measured: `count_crossings` |
| φ_b · q_avg | ambient DNA in the well, in copies: the amount φ_b of the dispense block times the profile of the block's average cell | φ_b is the one fitted number (profile likelihood over the block's cells) |
| P · h/(1 − h) · q_donor | index hopping, in copies: h is the share of the well's fragments that came from other wells, P the cell's mean copy number, q_donor the profile of the donors | measured: `count_twins`, `fit_chip_contamination`, `add_contamination` |
| k | copy number of the segment | the call: chosen per cell by the scale search (read depth and overlaps together) |

Two fragments of the same molecule cannot overlap, so overlaps count copies: without A and f the rate is g · (k − 1)/k. A and f both raise the rate, as one more copy would. Left out, they push calls one level too high.
- **Two passes.** The cells with at least 300,000 fragments give the constants of their dispense block (A_b, φ_b); then every cell is called with these constants, its h and g. Nothing is fitted per cell, there is no prior, and nothing is carried from one sample to another. The constants, with ranges, are in `metadata(sbird_sce)$block_model$constants`.
- **Calls from 100,000 fragments, with a warning below 300,000.** Cells with fewer than 100,000 fragments in the bins of the fit (`min_fragments`) get `ploidy_source = 'too_shallow'` and NA copy numbers (`copy_anchor = 'none'`). A called cell below 300,000 gets `qc_low_depth` (check `low_depth` of `qc_overall`): at that depth 4-copy cells are limited by information, and natively small libraries are fitted less well.
- **Hopping needs the read totals.** With `M` and `s` for every well in the fit (read pairs per well and the share of the library that was sequenced, from the DLP metrics; `well_exposure()`, with `fill = 'median'` for wells without metrics) the hopped share is on the scale "foreign": the share of the well's fragments that came from other wells. Otherwise it is the share of twins only, a lower bound, and the block model warns.
- **Optional inputs.** Each one is replaced with a message when absent: no `dispense_block` column means one block for all cells; no `contam_hop` means no index hopping; no `s_phase` flag means no cell is left out of the block constants. The crossings are counted by `ploidy_correction` itself when `count_crossings` has not run and the fragment files are still on disk.
- **A chip with several samples.** Hopped DNA comes from the wells of the same row and column, which can hold another sample. Give its shape with `hop_donor_profile`:
```R
profiles <- list(N1 = average_profile(sce_N1), T1 = average_profile(sce_T1))   # names = the experiments of chip_wells()
sce_T1 <- ploidy_correction(sce_T1, g = g_T1, block_args = list(donor_profile = hop_donor_profile(sce_T1, fit, profiles)))
```
- **No doubling logic.** No call in this pipeline depends on a clustering of cells, a test for a doubled genome or a preference for even ploidies (`identify_subclones` only labels the cells afterwards). A G2 cell, a well with two cells or a cell after whole-genome doubling is fitted like any other cell and reads its own ploidy.
- **Limits.** A cell without a copy state at or below 4 (a doubled tumour clone, for example) cannot fix its scale firmly: the overlap rates of 4 and 5 copies differ by less than the terms above. On the test chip about a third of the doubled tumour cells (29 of 87) were called one level too high. Most of these wrong calls (25 of 29) carry a status other than 'ok' (`A_status = 'no_low_state'` or 'ambiguous'): the status is read from the called copy states, so a doubled cell that is called right is 'ok'. The model is confident also when it is wrong (`scale_posterior` near 1). On the truth set of that chip a `scale_lead` below 5 marked 8 of the 45 wrong calls and the overall verdict of `qc_overall` 44.
- **QC.** `qc_overall(sbird_sce)` gives one verdict per cell. A cell without a call fails. Warnings from 1.18.0: `S_phase` (the flag of `sphase_score`, read directly), `low_depth`, and `overlap_adjacency` (`overlap_adjacency_qc`: a cell with segments called at least 1.5 copies above their read depth while the same-molecule neighbours agree with the depth; the pattern of fragments clustered inside the bins, not of extra copies).
- **Per-cell pages.** `plot_cn_qc(sbird_sce, 'qc.pdf')` draws for each cell the read depth, the overlaps and the same-molecule neighbours in copies on one axis. With the block model the overlaps are converted with the cell's A and foreign DNA, the neighbours with the scale of `overlap_adjacency_qc`, and the subtitle gives the block's A, the ambient amount, the hopped share, f and the lead of the chosen scale. Run `overlap_adjacency_qc` before the plots.
- **Clones (1.20.0).** `identify_subclones` runs `leiden_clones`. It compares the *shapes* of the copy-number profiles: continuous copies in 5-Mb windows inside chromosome arms, divided by a robust level of the cell. G2 cells, doubled cells and cells called on a wrong scale therefore stay with their clone. The good cells are those that are called, have at least 300,000 fragments and status 'ok', and were scored as not S phase by `sphase_score` (`s_phase` FALSE). Cells it did not score, such as wells with a cell count other than one or failed fits, are not good cells.
  - The good cells are clustered with Leiden on a nearest-neighbour graph (20 principal components, 15 neighbours, modularity at resolution 1). This gives more groups than there are clones.
  - Groups are then merged two at a time, the closest pair first. Two groups stay apart only if their consensus profiles differ by at least 0.6 copies over a whole arm, or over a run of at least 6 windows (30 Mb) inside one arm. Before the comparison, the less flat profile is compressed towards 1 by the factor (0.4–1.25) that fits it best to the flatter one; in effect the flatter profile is stretched to the other's amplitude. So a profile flattened by ambient DNA or by a doublet with a normal cell does not make a clone. There is no valley rule: the decision for a pair depends only on the two profiles (which groups exist still depends on the cells; see Limits).
  - Each clone with at least 20 good cells is clustered again on its own cells, to find subclones; the good cells move to the nearest clone; clusters with fewer than 10 good cells are dissolved.

  All other called cells go to the nearest clone, or to clone 0 when their median residual to it exceeds max(0.5 copies, 4 × the cell's own window noise × the clone's level). Clones are numbered by size; NA = no call. On chip 139512A the normal sample N1 is one clone (808 of its 820 called cells; 12 in clone 0). The tumour T1 has 8: its stroma; two lineages of the main clone (chr18 lost or kept); a 13q subclone; a subclone with a chr9 gain and a 20q amplification; a group with a chr7 gain; and a subclone with a gain of chr1 in two parts that differ on chr6.
  - **Several samples in one object** (a colData column `sample`, or `by = '<column>'`): as in 1.19.0. The clones of each sample are called from that sample's cells alone. Clones of different samples whose consensus profiles do not differ by the same rule then get one number (`subclone`). The number within the sample is `subclone_local`, and the matches are in `metadata(sbird_sce)$clones$subclone$matching`. `by = FALSE` clusters all cells together: on chip 139512A, one clustering over N1 and T1 gives the tumour clones of T1 alone, whatever share of N1 is added.
  - **Limits.** A difference that covers less than about half of an arm (the arm median does not reach 0.6 copies) and fewer than 6 consecutive windows (30 Mb) cannot define a clone; on 17p (5 windows) a 1-copy gain over 15 Mb does, one over 10 Mb does not. A one-copy change of one arm can be partly absorbed by the compression of the whole profile. Clones with fewer than 10 good cells are not called. A small clone that holds two groups near that size can stay one clone: on chip 139512A the chr7-gain group of T1 holds cells of both chr18 lineages (and a few very noisy cells). Chaining: two populations that differ by the rule can end up in one clone when a third population lies between them (on synthetic data, 40 cells with a 45-Mb gain joined the normal clone when 40 cells with a 25-Mb gain at the same place were present). Doublets are not modelled: 36 T1 cells with the tumour signature and a ploidy of about 4 sit in the normal clone. Clone 0 holds few cells. The thresholds were set on one chip.
  - The method needs objects made from fragment files (rowData `overlap_bin_set`). `identify_subclones(method = 'consensus')` gives the method of 1.19.0 (divisive splitting with a valley rule; its tumour clones depend on the normal cells clustered with them). `method = 'changepoint'` gives the method of 1.18.0 and earlier, which split N1 into 11 clusters; use it for objects from BAM files only.
- **Cell-cycle labels (1.19.0).** `cell_cycle_label` takes "S" only from the replication-timing scorer (`sphase_score`, colData `s_phase`). Every other cell of a clone gets "G1", "between", "G2" or ">G2" from its ploidy relative to the G1 cells of its own clone (ratio below 1.25, 1.25–1.75, 1.75–2.3, above). Cells of clone 0 (they fit no clone) get no ratio and are labelled NA, unless the scorer flagged them as S. Cells without a call are labelled NA, even when they are flagged as S. "between" marks a cell between G1 and G2 of its clone that the scorer did not call S. With several samples the G1 ploidy is taken per sample and clone, so a sample's labels do not depend on the other samples in the object. The label of 1.18.0 (ratio to the lowest ploidy peak of the whole sample) is `method = 'ploidy'`. In a tumour with stroma the G1 ploidy it used was the stroma's, so tumour G1 cells with a ploidy 1.2 to 1.8 times that of the stroma were labelled "S". On chip 139512A these were 115 of the 373 cells of the main clone (whose G1 ploidy is about 1.19 times the stroma's) and all 31 cells of a subclone with a gain of chr1. In all, 195 T1 cells went from "S" to "G1" in 1.19.0. The labels change no call.
- **Older methods, on request only.** `ploidy_correction(method = 'excess')` (`cell_excess_A`: A fitted per cell under a prior, no foreign DNA; default of 1.15.0–1.17.0), `method = 'overlap'` (overlap HMM with offset F; default of 1.5.0–1.14.0), `method = 'window'` (clusters and whole-genome-doubling test; 1.4.0 and earlier; the only choice for BAM-only input) and `copyCall(anchor = 'peak')` or `fallback = 'peak'` (search over modal states).

### With calibration and QC (1.6.0; the overlap HMM, `method = 'overlap'`)
The overlap rate is (k − 1)/k times its expectation only up to a factor g close to 1. g matters above about 4 copies. Fit it on G2 cells of a diploid control processed the same way (k = 4), then refit the sample with it:
```R
control <- ploidy_correction(process.batch(bams = control_bams, bedpes = control_bedpes, genome = 'hg38'), method = 'overlap')
fit <- fit_overlap_g(control, k = 4)            # fit$g, fit$n_cells
sbird_sce <- ploidy_correction(sbird_sce, g = fit$g, method = 'overlap')
sbird_sce <- copyCall(sbird_sce)
sbird_sce <- cell_cycle_label(sbird_sce, method = 'ploidy')   # G1 / S / G2 by ploidy relative to the sample's G1 cells (label before 1.19.0)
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
  - genome: `(Default: 'hg38')` Genome version ('hg19', 'hg38', 'hs1' or 'mm10')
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
  - well_metadata: `(Default: NULL)` Table of `read_well_metadata()` (chip row and column, DLP metrics); joined into colData.
  - mask_hotspots: `(Default: TRUE)` (hg38, 500 kb bins) Bins of the cohort hotspot list (`overlap_hotspots()`) leave the overlap fit; their read depth and calls stay (1.16.0).
  - segment_by_arm, exclude_acro_p: `(Default: FALSE, TRUE)` Segment each chromosome arm on its own; give no call on the short arms of 13, 14, 15, 21 and 22 (1.17.0).

### All-pairs overlap counts (1.4.0)
For every fragment, Songbird counts the other fragments that cover its start (and start more than `near_start_exclusion` bp before it). Fragments of the same DNA molecule never overlap, so these come from the cell's other copies, and per bin the count is (k − 1)/k times its expected value E for k copies. E is computed from where the run's *other* cells have fragment starts (50 bp tiles), so mappability and local accessibility are part of the expectation. `process.batch` therefore reads the bedpe files twice and keeps a pool of fragment starts for the run in memory (about 250 MB for hg38). The expectation needs at least 2 cells and no minimum depth. The panel is unbiased with any number of other cells: in synthetic runs it held from 2 cells upwards, at pooled depths from 0.01 to 7 starts per 50 bp tile. The cells of a run must share the same start density, i.e. the same genome, protocol and read filters. The precision of each cell's estimate is set by its own fragment count. The mask is uniform over the tiles where other cells have starts. In deep runs it does not follow an uneven start density within bins, so the panel is the default.

For every fragment Songbird also counts its same-molecule neighbour: the upstream fragment whose untrimmed end lies 9 bp (8–10) after this fragment's start, with the opposite orientation. Adjacent fragments of one molecule share the 9 bp target-site duplication of Tn5. `overlap_D_sig` holds these pairs and `overlap_D_bg` the pairs at 15–40 bp (background). They are not part of the copy-number model; `adjacency_qc()` and `overlap_adjacency_qc()` use them as a second reading.

Outputs: assays `overlap_N`, `overlap_C`, `overlap_E_panel`, `overlap_E_mask`, `overlap_D_sig`, `overlap_D_bg`; `rowData(sce)$overlap_bin_set` (bins with bases ≥ 90, mappability ≥ 50, and QDNAseq `use` or mappability ≥ 80); and per cell `overlap_r_panel`, `overlap_r_mask` (ΣC/ΣE over the autosomal bin set) and `overlap_ploidy` = 1/(1 − r).

- **ploidy_correction**: Sets each cell's ploidy (`corr.ploidy`), which `copyCall` uses.
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_
  - method: `(Default: NULL)` `'block'` (1.18.0; needs `process.batch(overlap = TRUE)`): the block model, `cell_block_model`; no clustering and no WGD test (`wgd` is NA). `'excess'` (default of 1.15.0–1.17.0): each cell gets its scale and copy numbers from `cell_excess_A`. `'overlap'`: the overlap HMM (see below; default of 1.5.0–1.14.0). `'window'`: the 1.4.0 method, which clusters cells and averages `est_ploidy` within clusters, with WGD detection. With `NULL` an object without overlap counts is an error; `'window'` must be named.
  - g: `(Default: 1)` ('block', 'excess', 'overlap') Calibration factor for the overlap rate. Use `fit_overlap_g_pairs()`. `'block'` needs a g (given here or in colData `overlap_g`); for the other methods 1 = uncalibrated.
  - block_args: ('block') named list of further arguments of `cell_block_model`, e.g. `list(donor_profile = dp)`, `list(block = 'my_block_column')`, `list(depth_sd = 0.15)` or fixed constants `list(A = 0.03, phi_b = 0.1)`.
  - group, excess_args: ('excess') colData column for the prior of A per group (e.g. the sample); named list of further arguments of `cell_excess_A`.
  - states: `(Default: 1:12)` ('overlap') Copy-number states of the HMM.
  - min_fragments: `(Default: NULL = 1e5 for 'block', 3e5 otherwise)` ('block', 'excess') Cells with fewer fragments get no estimate and no call. ('overlap') Cells with fewer fragments in the HMM bins get the pooled ratio 1/(1 − r/g) instead of the HMM ploidy. At lower depth the HMM reads too high. On thinned real cells it beat the pooled ratio from about 2–3 × 10⁵ fragments for simple genomes, but only from about 5 × 10⁵ for strongly aneuploid ones.
  - min_fragments_pooled: `(Default: 1e5)` ('overlap') Cells with fewer fragments get no overlap-based ploidy (`corr.ploidy` NA, `ploidy_source = 'too_shallow'`). On thinned real cells the pooled ratio was off by up to 6 copies at 5 × 10⁴ fragments.
  - expectation, n_cpu: ('block', 'excess', 'overlap') `'panel'` or `'mask'` expected counts; number of cores.
  - min_reads: `(Default: 100000)` ('window') Reads per cell threshold used to collect reliable ploidy estimates for averaging & WGD detection
  - k: `(Default: 45)` ('window') Number of neighbors for building the graph prior to cluster detection.

### Block model (1.18.0)
- **cell_block_model**: the estimate behind `ploidy_correction(method = 'block')`; see `?cell_block_model` for the model and its limits.
  - g, block, hop, s_phase: the calibration factor; the colData columns with the dispense block (`dispense_block`), the hopped share (`contam_hop`) and the S-phase flag (`s_phase`).
  - A, phi_b: `(Default: NULL)` NULL = measured from the crossings (A) and fitted per block (φ_b). A number, or a vector named by block, fixes them.
  - donor_profile: `(Default: NULL)` Shape of the hopped DNA: NULL (this sample's average cell), one value per bin, or the matrix of `hop_donor_profile()`.
  - depth_sd, depth_sd_deep: `(Default: 0.25, 0.15)` Relative SD of the depth level of a segment, for cells below `deep_fragments` and for the deeper cells. With few overlaps 0.15 lets the read depth decide the scale too often; with many overlaps 0.25 lets the overlaps move more single segments away from their depth.
  - min_fragments, deep_fragments: `(Default: 1e5, 3e5)` Cells that are called; cells that give the block constants.
  - phi_grid, min_block_cells: `(Default: 0 to 0.6 by 0.025; 8)` Ambient amounts tried; a block with fewer deep cells takes the constants of all blocks pooled.
  - Outputs: colData `scale_ploidy`, `scale_k`, `scale_rpcn`, `scale_posterior`, `scale_lead`, `A_status` ("ok", "ambiguous", "no_low_state", "no_estimate"), `A_cell`, `block_id`, `block_A`, `block_phi`, `block_h`, `f_ambient`, `f_hopping`, `overlap_misfit`, `qc_low_depth`; assay `copy_A`; `metadata(sce)$block_model` (constants per block, likelihood profiles, one row per fitted segment).
- **dispense_blocks**: `(row, col, by, direction = 'row', first, block = 8, min_cells = 30)` Blocks of wells in dispense order. Positions come from `chip_row`/`chip_column`, `well_row`/`well_column` or the `-R##-C##` suffix of the cell IDs.
- **count_crossings**: `(cells, min_fragments = 3e5, n_ref_pairs = 60, n_cpu)` Same-molecule overlapping pairs per cell (colData `cross_pairs`, `cross_fragments`, `cross_rho`, `cross_share`), counted from the fragment files against pairs of different cells.
- **count_twins**: `autosomes_only` `(Default: TRUE, new in 1.18.0)` Read pairs on chrX and chrY give no twin key, so that the hopped share uses no sex chromosome.
- **overlap_adjacency_qc**: `(group, min_fragments = 3e5, min_excess = 1.5, max_adjacency_diff = 0.5, max_share = 0.05)` Per segment, copies by overlaps and by same-molecule neighbours; colData `qc_overlap_adjacency`, `overlap_adjacency_share`, `overlap_agreement`, `adjacency_agreement`, `adjacency_scale`.

### Overlap HMM (1.5.0)
Per cell, a hidden Markov model over the bins of `overlap_bin_set` (autosomes) fits C_b ~ Poisson(g · (k − 1)/k · E_b), with k the bin's copy number (states 1–12). The model uses one transition matrix for all chromosomes, fitted by Baum–Welch with a prior that favours staying in a state, and decodes each chromosome with Viterbi. Outputs:
- assay `hmm_cn`: the copy number of each bin from overlaps alone. It is coarse: chromosome-arm scale at about 1 M fragments.
- per cell: `hmm_ploidy` (mean `hmm_cn`), `hmm_frac_modal`, `hmm_bins`, `overlap_fragments`, `pooled_ploidy`, and `ploidy_source` (`'hmm'` or `'pooled_ratio'`).
- `hmm_overlap()` and `overlap_hmm()` can be called directly, e.g. to refit with a calibration factor g.

- **copyCall**: Integrates ploidy estimate and segmented data to make a final copy number call for each cell
  - sbird_sce: `(Required)` Songbird object generated by _process.batch_ & ploidy corrected with _ploidy_correction_
  - n_cpu: `(Default: NULL)` Number of cores to split across. Copy Calling is quite efficient and fast, so all cores should be best
  - anchor: `(Default: NULL)` follows the method that `ploidy_correction` ran last (`metadata()$ploidy_method`). `'excess'` (after `ploidy_correction` with the default method or `method = 'excess'`): the copy numbers of `cell_block_model` or `cell_excess_A` (assay `copy_A`) as they are. `'hmm'` (after `method = 'overlap'`): for cells whose ploidy came from the HMM, reads per copy = median of segmented depth / `hmm_cn`, and each bin's copy number = round(segmented / reads per copy). `'peak'`: the 1.4.0 search over modal states around `corr.ploidy`; only on request. The source used per cell is in `copy_anchor`.
  - fallback: `(Default: 'none')` Cells without an anchor (too shallow, no estimate, pooled ratio) get NA copy numbers. `'peak'` sends them into the search over modal states, as before 1.15.0.
 
- **identify_subclones**: Calls the clones. Clone 0 holds the cells that fit no clone; NA = no call
  - sbird_sce: `(Required)` Songbird object after _copyCall_
  - method: `(Default: NULL = 'leiden')` `'leiden'`: _leiden_clones_ (1.20.0; needs rowData `overlap_bin_set`, i.e. an object made from fragment files). `'consensus'`: _consensus_clones_ (the default of 1.19.0). `'changepoint'`: the method of 1.18.0 and earlier (changepoints seen in 10–90% of the cells, k-nearest-neighbour graph, Leiden clustering); `ploidy_correction(method = 'window')` uses it. `'inv_manhattan'` (the old default of the argument, which was not used) runs `'changepoint'` with a warning
  - min_size: `(Default: NULL)` minimum clone size: 10 good cells (leiden, consensus) or 5 cells (changepoint)
  - seed: `(Default: NULL)` 1 (leiden, consensus; the session's random state is restored) or 1234 (changepoint)
  - column_name: `(Default: 'subclone')` colData column for the clone. Change if you want to keep an older clustering
  - k, res: leiden method: nearest neighbours (at least 2) and Leiden resolution (a number; may also be given as `resolution`), 15 and 1 when not given; changepoint method: 30 neighbours and `'auto'` (the resolution that maximises modularity); not used by the consensus method
  - assay, min_readCount: changepoint method only (`assay` default `'copy'`; `min_readCount` 100,000)
  - ...: leiden or consensus method, the arguments of _leiden_clones_ or _consensus_clones_ (e.g. `by`)

- **leiden_clones**: Clones by Leiden clustering of the profiles with pairwise merging (default of _identify_subclones_ from 1.20.0; see "Clones" above)
  - by: `(Default: NULL)` colData column naming the sample of each cell; NULL uses a column `sample` when it has two or more values; FALSE = all cells together. With a sample column the clones of each sample come from its own cells and are matched across samples afterwards
  - min_size: `(Default: 10)` good cells of a clone
  - delta, arm_windows, run_windows: `(Default: 0.6, 3, 6)` two groups are different clones when their consensus profiles differ by at least `delta` copies over a whole arm (arms of at least `arm_windows` windows) or over at least `run_windows` consecutive windows of one arm; clones of different samples are matched by the same rule
  - window: `(Default: 10)` bins per window (5 Mb with 500-kb bins)
  - n_pc, k, resolution: `(Default: 20, 15, 1)` principal components, nearest neighbours (at least 2; keep it well below the number of good cells: at resolution 1 or below, a group of 3 to k + 2 cells is one Leiden group, with a warning), Leiden resolution (modularity)
  - compression: `(Default: c(0.4, 1.25))` limits of the factor s by which the less flat profile is compressed towards 1 to fit the flatter one (merge rule) or a clone's consensus to fit a cell (assignment; `_compression` below 1 = the cell is flatter than its clone)
  - fit_max, noise_k: `(Default: 0.5, 4)` a cell outside the good cells goes to clone 0 when its median residual to the nearest clone exceeds max(`fit_max`, `noise_k` x its window noise x the clone's level), in copies
  - s_phase_core, rough_q: `(Default: 'exclude', 0.9)` no S-phase cell shapes a clone; `'flat'` lets S-flagged cells in whose roughness is at most the `rough_q` quantile of the other good cells (the prototype's rule for S-flagged cells; cells that were not scored stay out, unlike in the prototype)
  - seed: `(Default: 1)`
  - column_name: `(Default: 'subclone')` also writes `<column_name>_local`, `_core`, `_nearest`, `_mismatch` (median absolute residual in copies to the nearest clone) and `_compression`

- **consensus_clones**: Clones by consensus profiles (default of _identify_subclones_ in 1.19.0; `method = 'consensus'`)
  - by: `(Default: NULL)` colData column naming the sample of each cell; NULL uses a column `sample` when it has two or more values; FALSE = all cells together. The clones of each sample come from its own cells and are matched across samples afterwards
  - min_size: `(Default: 10)` good cells of a clone and of each half of a split
  - delta, min_extent, run_min: `(Default: 0.6, 15e6, 3)` a split needs consensus profiles that differ by at least `delta` copies over at least `min_extent` bp, in runs of at least `run_min` windows inside one arm; clones of different samples are matched (one clone) when their consensus profiles do not differ by this rule
  - window: `(Default: 6)` bins per window (3 Mb with 500-kb bins)
  - valley_max, tight_max: `(Default: 0.25, 0.1)` at most `valley_max` x the smaller half's size of cells between the two consensus profiles; a clone's median arm mismatch at most `tight_max`
  - tau, tau_q: `(Default: 0.2, 0.95)` a cell outside the good cells goes to clone 0 when its arm mismatch to the nearest clone exceeds max(`tau`, the `tau_q` quantile of the clone's own good cells)
  - s_phase_core: `(Default: 'exclude')` no S-phase cell shapes a clone; `'flat'` lets S-flagged cells with a flat profile in. On chip 139512A the scorer flagged 42 normal cells; 33 of them pass the other gates of the good cells (called, at least 300,000 fragments, `A_status` ok), and 30 of these 33 passed as flat, so `'flat'` is not the default
  - max_clones, n_pc, seed: `(Default: 30, 10, 1)`
  - column_name: `(Default: 'subclone')` also writes `<column_name>_local`, `_core`, `_nearest` and `_mismatch`

- **cell_cycle_label**: Cell-cycle label of each cell (changes no call)
  - method: `(Default: 'replication')` S from colData `s_phase`; G1 / between / G2 / >G2 by the ratio of the ploidy to the G1 peak of the cell's group. `'ploidy'`: the label of 1.18.0 (G1 / S / G2 / >G2 by ratio alone)
  - group: `(Default: NULL)` 'replication': colData `subclone` when present (clone 0 gets no ratio; with several samples per sample and clone), else all cells; 'ploidy': all cells. FALSE = all cells; or the name of a colData column
  - breaks: `(Default: NULL)` c(1.25, 1.75, 2.3) ('replication') or c(1.2, 1.8, 2.3) ('ploidy')
  - bw, min_rel_height: `(Default: 0.05, 0.25)` the G1 peak: the lowest density peak of the log2 ploidies of the group at least `min_rel_height` times the highest

- **plot_heatmap**: Convienence function for Plotting
  - sce: `(Required)` Songbird object generated by _process.batch_
  - assay_name: `(Required)` Which data to plot. Options are `counts`, `reads`, `segmented`, `copy`
  - cell_attribs: `(Default: NULL)` Which columns of colData should be used to annotate the cells
  - rowClust: `(Default: TRUE)` Whether or not to cluster the rows
  - use_raster: `(Default: TRUE)` Whether or not to rasterize the heatmap. Raster heatmaps will plot faster, but lack detail & may hide focal amps
  - bin_attribs: `(Default: NULL)` Which columns of the bin metadata (rowData) should be used to annotate the bins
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
The default pipeline calls cells with at least 100,000 fragments in the bins of the fit, and warns below 300,000 (`low_depth`). The block constants come from the cells with 300,000 fragments or more: a block with fewer than 8 of them takes the constants of all blocks pooled, and an object with fewer than 3 needs A and φ_b as numbers. In the 2026-11 tests on one chip (a normal and a tumour sample), cells thinned to 100,000 fragments kept 341 of 345 right calls for normal diploid cells and 381 of 394 for the tumour's main clone when the constants came from the deeper cells of the same sample; cells at 4 copies and more were right in about half of the cases at that depth. Natively small libraries are fitted less well than thinned good libraries.

The window estimator of 1.4.0 (`est_ploidy`, `method = 'window'`) needs 0.0025x (diploid) to 0.01x (pentaploid) coverage per cell: for a 150 bp Illumina short-read sequencer, 50,000 (diploid) or 200,000 (pentaploid) reads per cell.

## Focal amplifications
(Window estimator, `est_ploidy`.) Cells with many highly amplified, small structural variants (<10kbp in size) can cause the ploidy estimator to overestimate. We filter for this by leaving out the fragments whose overlap counts (overlap window plus background window) are above the cell's 99th percentile. This filter is always on (the `focal_amps` option was removed in 1.3.0).

## Use with long read sequencing
In the paper we demonstrate accurate ploidy estimation on data sequenced with PacBio long read sequencing. In order to get a proper ploidy estimate we had to limit the longest fragments considered for ploidy estimation to 8kbp. Since the window estimator (`est_ploidy`) compares the overlapping read density to upstream read density, an extremely long upstream window can cause the algorithm to consider regions with different genome availability for ploidy estimation. This causes inaccurate estimation.



Banner designed by [Jennifer Jones](https://github.com/jejonesu)
