![Drawing of a Bird on a musical staff with a artistic rendition of the algorithm](https://github.com/GastroEsoLab/Songbird/blob/master/banner.jpg)
Songbird calls absolute integer copy numbers of single cells from _very low_ coverage whole-genome sequencing. It was designed for DLP+, and works with any method that uses Tn5 to add the library adaptors before PCR. Read depth gives the relative copy-number profile of a cell; the overlaps between the cell's own fragments give its absolute scale. For more details, see our preprint on [bioRxiv](https://doi.org/10.64898/2025.12.18.693686).

# Quick start

## Install
Songbird uses packages from Bioconductor and CRAN. The bin annotations of the genome are a separate package: install the one of your genome (hg38 for the default pipeline).
```R
remotes::install_github("asntech/QDNAseq.hg38@main")     # hg38 (default)
BiocManager::install("QDNAseq.hg19")                     # hg19, if needed
remotes::install_github("GastroEsoLab/QDNAseq.hs1@main") # hs1 (T2T), if needed
```
Then install Songbird from a local copy of this repository (branch `overlap_hmm`):
```R
remotes::install_local("path/to/Songbird", dependencies = TRUE, build_vignettes = TRUE)
```
The vignette `vignette("songbird", package = "Songbird")` walks through a whole chip and runs a small synthetic example.

## Inputs

| Input | Required | Format and source | Used by |
|---|---|---|---|
| Fragment files | yes | one `<cell>.bam.bedpe.gz` per cell (see "Fragment files" below); cell IDs end in `-R##-C##` (chip row and column) | `process.batch()`, `fit_overlap_g_pairs()`, `count_crossings()`, `chip_wells()` |
| DLP hmmcopy metrics | yes, for index hopping | `hmmcopy_metrics.csv.gz` of the DLP+ pipeline, for every sample on the chip | `read_well_metadata()`, `well_exposure()` |
| DLP alignment metrics | no | `alignment_metrics.csv.gz` of the DLP+ pipeline | `read_well_metadata()` |
| Replication-timing track | no; without it no cell is flagged as S phase | an `.rds` of replication-timing tracks per cell type, e.g. from 4DN Repli-seq (`?bin_rt_track`) | `bin_rt_track()`, `sphase_score()` |
| Genome and bin size | yes | hg38 at 500 kb (the default). hg19, hs1 and mm10 are accepted by `process.batch()`, but the hotspot mask exists for hg38 at 500 kb only, the arm tables for hg38 and hg19 only, and the pipeline was validated on hg38 at 500 kb only | `process.batch()` |

Cells need at least 100,000 fragments in the bins of the fit for a call; calls below 300,000 fragments carry the warning `low_depth`. The calibration factor g needs at least 2 cells with 300,000 fragments or more.

## Fragment files
### From a merged BAM, in R
`split_merged_bam()` reads the merged BAM(s) of the DLP+ pipeline, where each read carries its cell in the `CB` tag, and writes one `<cell>.bam.bedpe.gz` per cell. It makes no per-cell BAMs, and needs neither sinto nor samtools.
- **Rules:** those of `preprocess_mergedBam.sh` below: MAPQ ≥ 30 on both mates, proper pairs, duplicates removed per cell.
- **Output:** the same lines as that script, apart from row order and a few documented edge cases (`?split_merged_bam`).
- **Input:** the BAMs must be indexed (`.bai` or `.csi`).
```R
split_merged_bam('sample_1/alignment/all_cells_bulk.bam', outdir = '~/sample_1', cores = 8,
                 metadata_files = c('sample_1/alignment/alignment_metrics.csv.gz',
                                    'sample_1/hmmcopy/hmmcopy_metrics.csv.gz'))
```
- **Cells** are taken from the header's `@CO CB:` lines unless `cells` is given.
- **Several BAMs:** give all BAMs of a library in one call (e.g. `all_cells_bulk.bam` and `all_cells_bulk_control.bam`); they are combined per cell.
- **Resuming:** cells already done are skipped, so an interrupted run resumes; use `overwrite = TRUE` after changing inputs or filters.
- **Cells without fragments** get no file, with a warning.
- **Output files:** `split_summary.tsv` has the counts per cell, and `CellIDList.txt` the cells written; `metadata_files` are copied into `metadata/` in `outdir`, next to the fragments.
- **Memory:** about 13 GB per worker for a 12 GB merged BAM; choose `cores` to fit.

### With the shell scripts
The scripts in `bam_preprocessing/` (in the repository, not in the installed package) need [Sinto](https://timoast.github.io/sinto/basic_usage.html), [GNU Parallel](https://www.gnu.org/software/parallel/), [bedtools > 2.30.0](https://github.com/arq5x/bedtools2/releases/tag/v2.30.0) and [samtools > 1.16.1](https://github.com/samtools/samtools/releases/tag/1.16). Both keep properly paired reads with MAPQ ≥ 30, remove duplicates (`samtools markdup -r`) and write one `<cell>.bam.bedpe.gz` per cell next to its BAM.
```bash
# from one merged BAM with cell barcodes (split with sinto into <output>/individualBams)
bash bam_preprocessing/preprocess_mergedBam.sh -b /path/to/all_cells.bam -o ~/sample_1/
# from a folder of per-cell BAMs (note the trailing /; -t is a folder for temporary sort files)
bash bam_preprocessing/preprocess_splitBams.sh -b ~/sample_1/individualBams/ -t /tmp/
```

## Run Songbird
One chip with two samples, `normal` and `tumour`. Index hopping is estimated over all wells of the chip, so the steps marked "per chip" need every sample of the chip.
```R
library(Songbird)

bedpes <- list(normal = list.files('~/normal/individualBams', pattern = '\\.bedpe(\\.gz)?$', full.names = TRUE),
               tumour = list.files('~/tumour/individualBams', pattern = '\\.bedpe(\\.gz)?$', full.names = TRUE))
hmmcopy <- c(normal = '~/normal/hmmcopy_metrics.csv.gz', tumour = '~/tumour/hmmcopy_metrics.csv.gz')
track <- 'RT_tracks.rds'                              # replication-timing track (optional)

# 1. per sample: counts, well positions, dispense blocks, calibration factor g, crossings, S phase
pre <- lapply(names(bedpes), function(s) {
  sce <- process.batch(bedpes = bedpes[[s]], genome = 'hg38', n_cpu = 24)
  sce <- add_well_metadata(sce, read_well_metadata(hmmcopy_metrics = hmmcopy[[s]], cell_ids = colnames(sce)))
  sce <- dispense_blocks(sce)                         # wells in dispense order, 8 rows per block
  sce$overlap_g <- fit_overlap_g_pairs(sce, n_pairs = 40, n_cpu = 24)$g
  sce <- count_crossings(sce, n_cpu = 24)             # same-molecule overlaps (the term A)
  sphase_score(sce, bin_rt_track(sce, track, cell_type = 'mean'), cells_per_well = 1)
})
names(pre) <- names(bedpes)

# 2. per chip: index hopping from identical fragments ("twins") in different wells
exposure <- well_exposure(read_well_metadata(hmmcopy_metrics = hmmcopy))
wells <- chip_wells(unlist(bedpes, use.names = FALSE), experiment = rep(names(bedpes), lengths(bedpes)), M = exposure)
fit <- fit_chip_contamination(count_twins(wells, n_cpu = 16))
profiles <- lapply(pre, average_profile)              # names = the experiments of chip_wells()

# 3. per sample: scale and copy numbers, clones, cell-cycle labels, QC
sce <- pre$tumour
sce <- add_contamination(sce, fit)                    # hopped share per well (colData contam_hop)
sce <- ploidy_correction(sce, g = unique(sce$overlap_g),
                         block_args = list(donor_profile = hop_donor_profile(sce, fit, profiles)))
sce <- copyCall(sce)                                  # assay 'copy'
sce <- identify_subclones(sce)                        # colData 'subclone'; 0 = fits no clone
sce <- cell_cycle_label(sce)                          # S from sphase_score; G1 / between / G2 / >G2 within the clone
sce <- overlap_qc(sce)                                # missing chromosomes, karyotype checks
sce <- overlap_adjacency_qc(sce)                      # overlaps against same-molecule neighbours, per segment
sce <- ploidy_mode_qc(sce)                            # cells off the ploidy modes of the sample
sce <- depth_dispersion(sce)                          # read-depth noise per cell (descriptive; no verdict uses it)
sce <- cell_qc_score(sce)                             # contamination and library checks per well
sce <- qc_overall(sce)                                # one verdict per cell: pass, warn or fail
```
`qc_overall()` reads the checks of the QC functions run before it; a check whose function did not run is not counted instead of failing the cell (most such checks are listed as "not assessed" in `qc_overall_flags`).

### A whole chip with the run driver
`inst/scripts/songbird_chip.R` runs these steps for every sample of a chip from one config file, in four stages (`pre` per sample, `twins` per chip, `call` per sample, `final` per chip: clones matched across samples, chip table, plate maps). It writes objects, tables, figures and one log per stage and sample, and stops on any missing input or failed step. `figures = "summary"` (the default) draws the summary pages, the heatmap by clone, the clone heatmaps with QC and cell-state annotation (all cells, `qc_overall` pass only, G1 only, both) and the plate maps; `"all"` adds the six-estimate heatmaps, the per-cell profiles, the overlap, adjacency, count and rate scatters and one page per cell. The stage `figures` redraws them from the saved objects without recomputing anything (`Rscript songbird_chip.R my_chip.R figures`; add a sample name, or `chip` for the plate maps only).
```R
file.copy(system.file('scripts', 'config_template.R', package = 'Songbird'), 'my_chip.R')   # then fill it in
```
```bash
Rscript "$(Rscript -e 'cat(system.file("scripts", "songbird_chip.R", package = "Songbird"))')" my_chip.R all
```
On a chip of 2 × 1,216 wells (34 GB of fragment files) a run took about 2 hours with 24 cores per sample, and wrote about 1 GB of objects; the per-cell figures (`figures = "all"`) add about 4 GB.

### Main outputs
- assay `copy`: integer copy number per bin and cell. NA means no call: a cell without a call, the excluded short arms of the acrocentric chromosomes (rowData `arm_excluded`) and, from 1.21.1, the bins whose depth QDNAseq could not correct (rowData `reads_filtered`: no reference sequence or too low mappability, e.g. 85 of the 115 chrY bins of 500 kb on hg38). Before 1.21.1 those bins had copy 0.
- colData `corr.ploidy` (ploidy), `ploidy_source` (`"excess"` = called; `"too_shallow"` = below 100,000 fragments; `"no_estimate"` = enough fragments but no fit), `A_status` (`"ok"`, `"ambiguous"`, `"no_low_state"`, `"no_estimate"`), `scale_lead` (support of the chosen scale over the next best, log-likelihood units), `qc_low_depth`.
- colData `qc_overall` (`"pass"`, `"warn"`, `"fail"`) and `qc_overall_flags` (the checks that fired, and the markers of checks not assessed).
- colData `subclone` (0 = fits no clone), `cycle_label` (`"S"`, `"G1"`, `"between"`, `"G2"`, `">G2"`), `s_phase`.
- `metadata(sce)$block_model` (constants per dispense block with ranges, likelihood profiles, one row per fitted segment) and `metadata(sce)$clones` (clones, consensus profiles, matching across samples).

## Plots
```R
called <- sce[, !is.na(sce$subclone)]                             # cells without a call have no clone
plot_heatmap(called, assay_name = 'copy', row_split = called$subclone)   # copy numbers, split by clone
plot_clone_heatmap(sce, 'clones.pdf', high_quality = TRUE, g1_only = TRUE)  # by clone, with QC and cell-state annotation
plot_cell(sce, cell = colnames(sce)[1])                             # one cell: reads and copy calls along the genome
plot_cn_qc(sce, 'qc.pdf')                                           # per cell: depth, overlaps and neighbours in copies
plot_cn_heatmaps(sce, 'heatmaps.pdf')                               # depth / overlap / adjacency, per bin and segmented
# plate maps of the chip: step 3 run for each sample (here sce_normal from pre$normal, sce_tumour from pre$tumour)
plot_chip_qc(chip_table(list(normal = sce_normal, tumour = sce_tumour)), 'plate_maps.pdf', fit = fit)
```
Run `overlap_adjacency_qc()` before `plot_cn_qc()`, so that the same-molecule neighbours are drawn in copies.

# How it works

## The block model
`ploidy_correction()` runs the **block model** (`cell_block_model()`). For a depth segment with k copies, the expected number of overlapping fragment pairs is

    μ = g · E · [1 − (1 − A) · k / (k + f)²],    f = φ_b · q_avg + P · h/(1 − h) · q_donor

| Term | What it is | Where it comes from |
|---|---|---|
| E | overlaps expected if every pair of fragments came from two different molecules | `process.batch()` (assay `overlap_E_panel`) |
| g | calibration: the rate that fragments of two *different* cells reach against E (about 0.97) | `fit_overlap_g_pairs()` |
| A | share of same-molecule pairs that overlap anyway (half-site Tn5 insertions), one value per dispense block | measured: `count_crossings()` |
| φ_b · q_avg | ambient DNA in the well, in copies: the amount φ_b of the dispense block times the profile of the block's average cell | φ_b is the one fitted number (profile likelihood over the block's cells) |
| P · h/(1 − h) · q_donor | index hopping, in copies: h is the share of the well's fragments that came from other wells, P the cell's mean copy number, q_donor the profile of the donors | measured: `count_twins()`, `fit_chip_contamination()`, `add_contamination()`, `hop_donor_profile()` |
| k | copy number of the segment | the call: chosen per cell by the scale search (read depth and overlaps together) |

Two fragments of the same molecule cannot overlap, so overlaps count copies: without A and f the rate is g · (k − 1)/k. A and f both raise the rate, as one more copy would. Left out, they push calls one level too high.
- **Two passes.** The cells with at least 300,000 fragments give the constants of their dispense block (A_b, φ_b); then every cell with at least 100,000 fragments is called with these constants, its h and g. Nothing is fitted per cell, there is no prior, and nothing is carried from one sample to another. The constants, with ranges, are in `metadata(sce)$block_model$constants`.
- **Calls from 100,000 fragments, with a warning below 300,000.** Cells with fewer than 100,000 fragments in the bins of the fit get `ploidy_source = 'too_shallow'` and NA copy numbers. A called cell below 300,000 gets `qc_low_depth` (check `low_depth` of `qc_overall()`).
- **Hopping needs the read totals.** With the read pairs per well and the sequenced share of the library (`well_exposure()`, from the DLP metrics) the hopped share is the share of the well's fragments that came from other wells. Otherwise it is the share of twins only, a lower bound, and the block model warns.
- **Optional inputs.** Each one is replaced with a message when absent: no `dispense_block` column means one block for all cells; no `contam_hop` means no index hopping; no `s_phase` flag means no cell is left out of the block constants. The crossings are counted by `ploidy_correction()` itself when `count_crossings()` has not run and the fragment files are still on disk.
- **Several samples on a chip.** Hopped DNA comes from the wells of the same row and column, which can hold another sample: give its shape with `hop_donor_profile()` (as in "Run Songbird").
- **No doubling logic.** No call depends on a clustering of cells, a test for a doubled genome or a preference for even ploidies. A G2 cell, a well with two cells or a cell after whole-genome doubling is fitted like any other cell and reads its own ploidy.

## Fragment counts
For every fragment, `process.batch()` counts the other fragments of the cell that cover its start (and start more than `near_start_exclusion` bp before it). Per bin the count is about (k − 1)/k times its expected value E for k copies. E is computed from where the run's *other* cells have fragment starts (50 bp tiles), so mappability and local accessibility are part of the expectation; the cells of a run must therefore share the same genome, protocol and read filters. `process.batch()` reads the fragment files twice and keeps a pool of fragment starts of the run in memory (about 250 MB for hg38). Bins of the hotspot list (`overlap_hotspots()`, hg38 at 500 kb), whose overlap rate is wrong in every normal sample, leave the overlap fit; their depth stays.

For every fragment Songbird also counts its same-molecule neighbour: the upstream fragment whose untrimmed end lies 9 bp (8–10) after this fragment's start, with the opposite orientation (adjacent fragments of one molecule share the 9 bp target-site duplication of Tn5). These counts are not part of the copy-number model; `overlap_adjacency_qc()` uses them as a second reading.

Outputs: assays `overlap_N`, `overlap_C`, `overlap_E_panel`, `overlap_E_mask`, `overlap_D_sig`, `overlap_D_bg`; rowData `overlap_bin_set` (bins with bases ≥ 90, mappability ≥ 50, and QDNAseq `use` or mappability ≥ 80); per cell `overlap_r_panel`, `overlap_r_mask` (ΣC/ΣE over the autosomal bin set) and `overlap_ploidy` = 1/(1 − r).

## QC
`qc_overall()` gives one verdict per cell. A cell without a call fails; so do cells with exchange with nearby wells of the same row or column, or with diagonal neighbours that share no index (`cell_qc_score()`) and cells with a missing chromosome (`overlap_qc()`). Warnings include `S_phase` (the flag of `sphase_score()`), `low_depth`, `overlap_adjacency` (`overlap_adjacency_qc()`: segments called at least 1.5 copies above their read depth while the same-molecule neighbours agree with the depth) and `off_mode` (`ploidy_mode_qc()`). The older line check `adjacency` (one overlap–adjacency line per run, from `overlap_qc()`) is not in the default sets from 1.21.0; `overlap_adjacency` checks the same evidence per segment. `?qc_overall` lists every check, the function it comes from, and how to change the `fail` and `warn` sets.

## Clones
`identify_subclones()` runs `leiden_clones()`. It compares the *shapes* of the copy-number profiles: continuous copies in 5-Mb windows inside chromosome arms, divided by a robust level of the cell. G2 cells, doubled cells and cells called on a wrong scale therefore stay with their clone. The good cells (the core) are those that are called, have at least 300,000 fragments and status `"ok"`, and were scored as not S phase by `sphase_score()` (`s_phase` FALSE).
- The good cells are clustered with Leiden on a nearest-neighbour graph (20 principal components, 15 neighbours, modularity at resolution 1). This gives more groups than there are clones.
- Groups are then merged two at a time, the closest pair first. Two groups stay apart only if their consensus profiles differ by at least 0.6 copies over a whole arm, or over a run of at least 6 windows (30 Mb) inside one arm. Before the comparison, the less flat profile is compressed towards 1 by the factor (0.4–1.25) that fits it best to the flatter one, so a profile flattened by ambient DNA or by a doublet with a normal cell does not make a clone.
- Each clone with at least 20 good cells is clustered again on its own cells, to find subclones; clusters with fewer than 10 good cells are dissolved.
- All other called cells go to the nearest clone, or to clone 0 when their median residual to it exceeds max(0.5 copies, 4 × the cell's own window noise × the clone's level). Clones are numbered by size; NA = no call.
- **Several samples in one object** (a colData column `sample`, or `by = '<column>'`): the clones of each sample are called from that sample's cells alone, then clones of different samples whose consensus profiles do not differ by the same rule get one number (`subclone`). The number within the sample is `subclone_local`; the matches are in `metadata(sce)$clones$subclone$matching`. `by = FALSE` clusters all cells together.

## Cell-cycle labels
`cell_cycle_label()` takes "S" only from the replication-timing scorer (`sphase_score()`, colData `s_phase`). Every other cell of a clone gets "G1", "between", "G2" or ">G2" from its ploidy relative to the G1 cells of its own clone (ratio below 1.25, 1.25–1.75, 1.75–2.3, above). Cells of clone 0 are labelled NA unless the scorer flagged them as S; cells without a call are NA. With several samples the G1 ploidy is taken per sample and clone. The labels change no call.

## Known limits
- **Cells without a copy state at or below 4** (a doubled tumour clone, for example) cannot fix their scale firmly: the overlap rates of 4 and 5 copies differ by less than the terms of the model. On the test chip about a third of the doubled tumour cells were called one level too high. Most of these wrong calls carry a status other than `"ok"` (`A_status` `"no_low_state"` or `"ambiguous"`).
- **The model is confident also when it is wrong** (`scale_posterior` near 1). `scale_lead`, `A_status` and the verdict of `qc_overall()` are the checks that do not rely on the posterior.
- **Below 300,000 fragments** 4-copy cells are limited by information, and natively small libraries are fitted less well than thinned deep libraries. With fewer than 8 deep cells (`min_block_cells`) in a dispense block, the block takes the pooled constants of the sample.
- **Copy states of 6 and more** are not validated.
- **Clones.** No doublet or mixture model: mixtures sit in the normal clone. A difference over less than about half of an arm and fewer than 6 consecutive windows (30 Mb) cannot define a clone. Clones with fewer than 10 good cells are not called. A small group of very noisy cells can keep two lineages in one clone. Chaining: two populations that differ by the rule can end up in one clone when a third population lies between them. The thresholds were set on one chip.
- **Genomes:** validated on hg38 with 500-kb bins only.

# Parameters of the default pipeline
See the help page of each function for all arguments and outputs.

- **process.batch**: bins, segments and counts overlaps for one run of cells.
  - bedpes: fragment files (`.bedpe` or `.bedpe.gz`). bams: optional per-cell BAMs (then depth is QDNAseq's read count from the BAM); bams and bedpes must be in the same order and their names must match.
  - genome: `(Default: 'hg38')` 'hg19', 'hg38', 'hs1' or 'mm10'. bin.size: `(Default: 500000)`.
  - min_length, max_length: `(Default: 50, NULL)` fragment lengths used; NULL = the cell's 99th percentile.
  - tag_overlap: `(Default: 10)` overlap of adjacent Tn5 fragments, trimmed from the ends. near_start_exclusion: `(Default: 10)` overlapping fragments that start within this many bp are not counted. dup_window: `(Default: 0)` tolerance for shared starts and ends.
  - expectation: `(Default: 'panel')` expected counts from the start density of the run's other cells; `'mask'` = uniform over the tiles with starts.
  - mask_hotspots: `(Default: TRUE)` hotspot bins leave the overlap fit (hg38, 500 kb). segment_by_arm, exclude_acro_p: `(Default: FALSE, TRUE)` segment each arm on its own; no call on the short arms of 13, 14, 15, 21 and 22.
  - well_metadata: `(Default: NULL)` table of `read_well_metadata()`, joined into colData. n_cpu: `(Default: all cores but one)`.
- **dispense_blocks**: `(row, col, by, direction = 'row', first, block = 8, min_cells = 30)` blocks of wells in dispense order; positions from `chip_row`/`chip_column`, `well_row`/`well_column` or the `-R##-C##` suffix of the cell IDs.
- **fit_overlap_g_pairs**: `(n_pairs = 12, min_fragments = 3e5, n_cpu = 4)` calibration factor g from pairs of different cells (the run driver uses 40 pairs).
- **count_crossings**: `(min_fragments = 3e5, n_ref_pairs = 60, n_cpu = 4)` same-molecule overlapping pairs per cell (colData `cross_pairs`, `cross_fragments`, `cross_rho`, `cross_share`).
- **count_twins**: `(n_cpu = 4, chr_cores = 2, autosomes_only = TRUE)` twins on autosomes only, so that the hopped share uses no sex chromosome.
- **ploidy_correction**: sets each cell's scale and ploidy (`corr.ploidy`), which `copyCall()` uses.
  - g: calibration factor (given here or in colData `overlap_g`); the block model needs one.
  - block_args: named list of further arguments of `cell_block_model()`, e.g. `list(donor_profile = dp)`, `list(block = 'my_block_column')` or fixed constants `list(A = 0.03, phi_b = 0.1)`.
  - min_fragments: `(Default: NULL = 1e5 for the block model)` cells with fewer fragments get no call. n_cpu.
  - method: `(Default: NULL = the block model)`; older methods under "Older methods".
- **cell_block_model**: the estimate behind `ploidy_correction()`.
  - A, phi_b: `(Default: NULL)` measured from the crossings (A) and fitted per block (φ_b); a number, or a vector named by block, fixes them.
  - donor_profile: `(Default: NULL)` shape of the hopped DNA: NULL (this sample's average cell), one value per bin, or the matrix of `hop_donor_profile()`.
  - depth_sd, depth_sd_deep: `(Default: 0.25, 0.15)` relative SD of the depth level of a segment, below and above `deep_fragments`.
  - min_fragments, deep_fragments: `(Default: 1e5, 3e5)` cells that are called; cells that give the block constants.
  - phi_grid, min_block_cells: `(Default: 0 to 0.6 by 0.025; 8)` ambient amounts tried; a block with fewer deep cells takes the pooled constants.
  - Outputs: colData `scale_ploidy`, `scale_k`, `scale_rpcn`, `scale_posterior`, `scale_lead`, `A_status`, `A_cell`, `block_id`, `block_A`, `block_phi`, `block_h`, `f_ambient`, `f_hopping`, `overlap_misfit`, `qc_low_depth`; assay `copy_A`; `metadata(sce)$block_model`.
- **copyCall**: integer copy numbers (assay `copy`) from the estimate of `ploidy_correction()`. fallback: `(Default: 'none')` cells without an estimate get NA.
- **overlap_adjacency_qc**: `(min_fragments = 3e5, min_excess = 1.5, max_adjacency_diff = 0.5, max_share = 0.05)` per segment, copies by overlaps and by same-molecule neighbours; colData `qc_overlap_adjacency`, `overlap_adjacency_share`, `overlap_agreement`, `adjacency_agreement`, `adjacency_scale`.
- **identify_subclones** / **leiden_clones**: clones (see "Clones").
  - by: `(Default: NULL)` colData column naming the sample of each cell; NULL uses a column `sample` when it has two or more values; FALSE = all cells together.
  - min_size: `(Default: 10)` good cells of a clone. delta, arm_windows, run_windows: `(Default: 0.6, 3, 6)` the merge rule. window: `(Default: 10)` bins per window.
  - n_pc, k, resolution: `(Default: 20, 15, 1)`; keep k well below the number of good cells.
  - compression: `(Default: c(0.4, 1.25))`. fit_max, noise_k: `(Default: 0.5, 4)` the clone-0 rule.
  - s_phase_core: `(Default: 'exclude')` no S-phase cell shapes a clone. seed: `(Default: 1)`.
  - column_name: `(Default: 'subclone')` also writes `<column_name>_local`, `_core`, `_nearest`, `_mismatch` and `_compression`.
- **cell_cycle_label**: `(group = NULL, breaks = NULL, bw = 0.05, min_rel_height = 0.25, method = 'replication')`; breaks NULL = c(1.25, 1.75, 2.3). Labels only; changes no call.
- **plot_heatmap**: `(sce, assay_name, cell_attribs = NULL, row_split = NULL, rowClust = TRUE, use_raster = TRUE, bin_attribs = NULL, return = FALSE, row_title = NULL, plot_title = NULL, legend_title = NULL, show_cellNames = FALSE)`; `row_split` splits the rows (e.g. by clone); `rowClust` is not used (rows are always clustered). Chromosome names over the columns from 1.21.1.
- **plot_clone_heatmap**: `(sbird_sce, file = NULL, high_quality = FALSE, g1_only = FALSE, clone = 'subclone', assay_name = 'copy', plot_title = NULL, width = 16, height = 11, use_raster = TRUE)`; 1.21.1. Rows split by clone, annotated with cycle label, ploidy source, `qc_pass` and `qc_overall`; `high_quality = TRUE` keeps only `qc_overall` "pass", `g1_only = TRUE` only G1 cells.
- **plot_cell**: `(sbird_sce, cell, assay = 'copy', chr = NULL, return_plot = FALSE)`.

# Older methods (on request only)
These methods were the defaults of earlier versions. They still work, but the block model, `leiden_clones()` and `cell_cycle_label(method = 'replication')` replace them.

**Deprecated in 1.21.0** (`help("Songbird-deprecated")`): `overlap_hmm()`, `hmm_overlap()`, `cell_offset_F()`, `fit_offset_F()`, `plot_F_hopping()`, `ploidy_call()`, `ploidy_reachability()`, `cell_overlap_summary()`, `fit_overlap_g()`, `adjacency_qc()`, `fitMeans()`, `get_peak()`, `est_cn()`, `split_half()`, `tn5_loading()` and `process.cell()`. Called directly they give the same results as before, with a warning; `options(songbird.warn_deprecated = FALSE)` silences it. The routes below through `ploidy_correction()`, `copyCall()` and `overlap_qc()` use internal copies and give no warning.
- `ploidy_correction(method = 'excess')`: `cell_excess_A()`, A fitted per cell under a prior, no foreign DNA (default of 1.15.0–1.17.0).
- `ploidy_correction(method = 'overlap')`: the overlap HMM (`overlap_hmm()`, `hmm_overlap()`; default of 1.5.0–1.14.0). Per cell, a hidden Markov model over the bins of `overlap_bin_set` fits C_b ~ Poisson(g · (k − 1)/k · E_b) for copy states 1–12, and gives assay `hmm_cn` and per cell `hmm_ploidy`, `pooled_ploidy` and `ploidy_source` (`'hmm'` or `'pooled_ratio'`). g came from G2 cells of a diploid control (`fit_overlap_g()`); without it g = 1 (uncalibrated). Its QC checks are `overlap_qc()` and `adjacency_qc()` (an overlap–adjacency line per run; flags are set only where the line holds, R² ≥ 0.3; `qc_overall()` uses it only when `"adjacency"` is given in `warn` or `fail`), and `copyCall(anchor = 'hmm')` gives its calls.
- `ploidy_correction(method = 'window')`: the window estimator of 1.4.0 and earlier (`est_ploidy`), with clusters of cells and a test for whole-genome doubling; the only choice for BAM-only input. It needs 0.0025x (diploid) to 0.01x (pentaploid) coverage per cell: for 150 bp reads, 50,000 (diploid) or 200,000 (pentaploid) reads. Fragments with overlap counts above the cell's 99th percentile are left out, so that small amplified regions do not inflate the estimate. For long reads (PacBio) the longest fragments had to be limited to 8 kb (`max_length`).
- `copyCall(anchor = 'peak')` or `fallback = 'peak'`: the search over modal states (`fitMeans()`, `get_peak()`, `est_cn()`).
- `identify_subclones(method = 'consensus')`: `consensus_clones()`, divisive splitting with a valley rule (default of 1.19.0); its tumour clones depend on the normal cells clustered with them. `method = 'changepoint'`: the clustering of 1.18.0 and earlier; use it for objects made from BAM files only.
- `cell_cycle_label(method = 'ploidy')`: G1 / S / G2 / >G2 by the ratio to the lowest ploidy peak of the whole sample (label of 1.18.0 and earlier). In a tumour with stroma that peak is the stroma's, so tumour G1 cells can be labelled "S".
- Offset F and the ploidy prior (`cell_offset_F()`, `fit_offset_F()`, `plot_F_hopping()`, `ploidy_call()`, `ploidy_reachability()`, `cell_overlap_summary()`), `split_half()` and `tn5_loading()` are diagnostics of the older methods.

Banner designed by [Jennifer Jones](https://github.com/jejonesu)
