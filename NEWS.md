# Songbird NEWS

Changelog of the Songbird R package, newest version first. Each entry lists the changes a user sees: new functions and
arguments, changed defaults and results, bug fixes and known limits.

- Versions 1.3.1 and later are on the branch `overlap_hmm`, which was started from 1.3.0 (`master`). Up to 1.3.0 the
  `Version` field of `DESCRIPTION` stayed at 1.0.0 and the versions were git tags; the entries up to 1.3.0 were
  reconstructed from the git history. 1.12.0 has no commit of its own: it was released together with 1.13.0.
- `hmm_experimental` (1.1.0.9000, last entry) is a side branch started from 1.1.0; its code is not part of `overlap_hmm`.

# Songbird 1.21.1 (2026-12-04)

No call (NA) on the bins that QDNAseq filtered, a clone heatmap with QC annotation and a more complete run driver. Copy
numbers change only on the filtered bins (0 before, NA now); no ploidy, S-phase flag or QC verdict changes, and no clone
changes with `leiden_clones()` (default) or `consensus_clones()` (see Changed (results) for the changepoint method).

## Changed (results)
- `copyCall()` (assay `copy`, every anchor), `cell_block_model()` and `cell_excess_A()` (assay `copy_A`) give NA, no
  call, on the bins whose depth QDNAseq could not correct (rowData `reads_filtered`, or the assay of that name when the
  flags differ between cells): bins without reference sequence, or with a GC content and mappability outside the range
  of its correction fit. Their `reads` and `segmented` are stored as 0 (unchanged), which gave them copy 0 up to 1.21.0,
  drawn as a homozygous loss. On hg38 with bins of 500 kb these are 85 of the 115 chrY bins (Yq12 heterochromatin, the
  pseudoautosomal regions, the X-transposed and ampliconic regions), 12 chrX bins and 490 autosomal bins (329 of them
  outside the excluded short arms, which were NA already). A male normal cell (chip 139512A) is at 1 copy on the 30
  usable chrY bins. Objects without stored flags (e.g. made before 1.17.0) keep the old values.
- `process.batch()` stores the filter flags also when some cells had fewer than 100 fragments or an empty fragment
  file (such a cell has no corrected reads and no flags of its own). Before, one such cell left the whole object
  without flags, so `segment_by_arm()` had to guess them and the NA above would not apply.
- No fit uses these bins (none is in `overlap_bin_set`), so ploidies, scales, A, clones (`leiden_clones()`,
  `consensus_clones()`) and QC verdicts are unchanged. What changes: means of `copy` over all autosomal bins no
  longer count them as 0, so `ploidy_summary()` `copy_mean` / `copy_mean_median` and the mean copy call of
  `plot_cn_qc()` are about 6% higher (closer to the ploidy); `identify_subclones(method = "changepoint")` no longer
  sees a dip to 0 at a filtered bin with enough raw counts (such a dip next to a real break could be taken as a
  changepoint).

## New
- `plot_clone_heatmap()`: copy number by clone with the QC and cell state of each cell as row annotation (cycle
  label, `ploidy_source`, `qc_pass`, as in `plot_cn_heatmaps()`, and the verdict `qc_overall`) and the chromosome
  names over the columns. `high_quality = TRUE` keeps only the cells with `qc_overall` "pass", `g1_only = TRUE`
  only the G1 cells; the four combinations give four views of a sample.

## Changed (figures)
- `plot_heatmap()` shows the chromosome names over the columns. Before, it showed none (the split titles were
  switched off, and `plot_title` took their place); a drawn heatmap now has `plot_title` above them. A returned
  heatmap with a `plot_title` keeps it as its column title, as before.
- Bins without a call are drawn as no call, not as 0 copies: `plot_heatmap()` draws NA in a copy assay white (before,
  as 0; only cells without a call were white) and orders the cells as before (NA counted as 0 for the clustering);
  `plot_clone_heatmap()` and the copy-call panel of `plot_cn_heatmaps()` show the filtered bins white (they hold NA
  now); the per-bin read depth of `plot_cn_heatmaps()`, `plot_cn_qc()` and `plot_cell()` (also for a cell without a
  call, and the assay value of `plot_cell()` for other assays, e.g. `segmented`) leaves the filtered bins out (their
  stored depth is 0). `plot_cell()` scales the reads to the copy calls over the bins with both values (before, the
  mean of the reads also counted the bins without a call, so the reads were drawn a few per cent high); its points no
  longer warn about missing values.
- `plot_heatmap()` takes the order of the cells and of the clones (`row_split`) from the matrix with NA as 0, as
  before; a clone of cells without a call (e.g. `row_split = subclone` with NA for those cells) is drawn as before.

## Run driver (`inst/scripts/songbird_chip.R`)
- Stage `call` also runs `depth_dispersion()` (after `ploidy_mode_qc()`): colData `depth_cv2`, `depth_index` and
  `depth_cv2_bins`, as in the analyses before 1.20.1. Descriptive only; no verdict or call uses them.
- The figures of the analyses before 1.20.1 are back, under their earlier names. `figures = "summary"` (default):
  `01_summary` (depth, ploidy, ambient DNA and A per dispense block, profile likelihood, foreign DNA, scale lead,
  overlap and adjacency agreement, verdicts, flags, ploidy per clone and cell-cycle label, each cell's fit and
  compression to its clone), `02_heatmap_copy_by_subclone`, new `02a`-`02d` (`plot_clone_heatmap()`: all cells,
  `qc_overall` pass only, G1 only, both) and `chip/10_plate_maps` (24 values again, among them the
  called, pass, S-phase, low-depth and overlap_adjacency wells and `depth_cv2`; the clone page now shows the clones
  matched across the samples as categories); `figures = "all"` adds
  `03_heatmaps_six_estimates`, `04_profiles_per_cell`, `05_overlap_scatter`, `06_adjacency_scatter`,
  `07_count_scatter`, `08_rate_scatter` and `09_plot_cell` (one page per called cell). In 1.20.1 and 1.21.0 the driver drew only
  the heatmap by clone and plate maps of 7 values (`"summary"`) and five of these figures (`"all"`), as
  `heatmap_by_clone_*` and `plate_maps_*`.
- New stage `figures [sample|chip]`: redraws the figures (of one sample, only the plate maps, or all) from the saved
  objects, without recomputing anything.
- Figures are drawn in parallel; `results/figures_<sample>.tsv` lists each with its time, warnings and size. A figure
  that fails no longer leaves the others undrawn; the stage stops with its name after the rest.

# Songbird 1.21.0 (2026-12-03)

Deprecations and one change to the default QC sets. No copy number, ploidy, S-phase flag or clone changes; QC verdicts
change only where the check `adjacency` fired (see Changed).

## Changed
- `qc_overall()`: `adjacency` is no longer in the default `warn` set. It judged every cell against one overlap–adjacency
  line per run, written by `overlap_qc()` through `adjacency_qc()`; `overlap_adjacency` (`overlap_adjacency_qc()`, from
  1.18.0) checks the same evidence per segment against the calls of the block model. Cells that warned only for
  `adjacency` now pass (or get NA in the unlikely case that it was their only assessed check), the check and the marker
  `adjacency_not_assessed` leave `qc_overall_flags`, and `qc_overall_score` drops by one where it fired. Giving
  `"adjacency"` in `warn` uses it again; the warn set of 1.20.1 (listed on `?qc_overall`, `adjacency` after
  `depth_vs_hmm`) gives the flags of 1.20.1 exactly. `overlap_qc()` still writes `qc_adjacency`.

## Deprecated
- Deprecated, with the same arguments and results; each call warns (class `deprecatedWarning`), and
  `options(songbird.warn_deprecated = FALSE)` silences the warnings. See `help("Songbird-deprecated")` for the
  replacements:
  - older estimates and their diagnostics: `overlap_hmm()`, `hmm_overlap()`, `cell_offset_F()`, `fit_offset_F()`,
    `plot_F_hopping()`, `ploidy_call()`, `ploidy_reachability()`, `cell_overlap_summary()`, `fit_overlap_g()`,
    `adjacency_qc()`, `split_half()`, `tn5_loading()`;
  - internal steps that were exported: `fitMeans()`, `get_peak()`, `est_cn()` (steps of `copyCall()`), `process.cell()`
    (step of `process.batch()`).
- The package's own code uses internal copies, so `process.batch()`, `ploidy_correction()` (every method), `copyCall()`
  (every anchor) and `overlap_qc()` give no deprecation warning.
- Code that catches warnings or turns them into errors (`options(warn = 2)`) also catches the deprecation warning: set
  the option there. An error inside a deprecated function now shows the call of its internal copy (e.g.
  `.overlap_hmm(...)`); the message is unchanged.

# Songbird 1.20.1 (2026-12-03)

Housekeeping. No copy number, ploidy, S-phase flag, QC verdict or clone changes.

## New
- Run driver `inst/scripts/songbird_chip.R` with `config_template.R`: the default pipeline for every sample of a chip from
  one config file, in four stages (`pre` per sample, `twins` per chip, `call` per sample, `final` per chip). It writes
  objects, tables, figures and one log per stage and sample, and stops on any missing input or failed step. Find it with
  `system.file("scripts", package = "Songbird")`.
- Vignette "Running Songbird on a DLP+ chip" (`vignette("songbird", package = "Songbird")`): the whole pipeline, and a
  synthetic example of clones and cell-cycle labels that runs.
- Examples on the help pages of the default-pipeline functions.

## Changed
- The genome annotation packages (`QDNAseq.hg38`, `QDNAseq.hg19`, `QDNAseq.hs1`, `QDNAseq.mm10`) are suggested instead of
  imported: install the one of your genome. A missing one stops `process.batch()` with a message naming it.
- `DESCRIPTION`: new title and description, `Authors@R`, `R (>= 4.1)`; `graphics` imported; `tidyr` and `Biostrings` no
  longer needed.
- Help pages: descriptions, arguments and outputs checked against the code and corrected; internal functions no longer have
  help pages; references to local files and data removed.
- README rewritten: inputs, a runnable quick start with `library(Songbird)`, how it works, known limits, older methods.
- NEWS condensed to the changes a user sees.

## Removed
- Internal functions without a caller: `calc.breadth()`, `convert_mtxlong()`, `create_sce_from_res()`.

## Known limits
- Bins of an object cannot be selected (`sce[rows, ]` fails) because rowData has columns named `start` and `end`; columns
  (cells) can be.

# Songbird 1.20.0 (2026-12-03)

Clones are now called by Leiden clustering of the copy-number profiles, followed by pairwise merging. With this method, the number of normal cells in an object no longer changes which tumour clones are found. **Results change** for `identify_subclones()` with its defaults, and so for `cell_cycle_label()`, which reads the clones. No copy number, ploidy, S-phase flag or QC verdict changes.

## New
- `leiden_clones()`, the new default of `identify_subclones()`:
  - Features: the shape of each cell's profile. These are continuous copies in 5-Mb windows inside chromosome arms, divided by a robust level of the cell and clipped to [0, 3].
  - Core cells as in 1.19.0: called, not low depth, `A_status` "ok", `s_phase` FALSE. With `s_phase_core = "flat"`, S-flagged cells that are as flat as the other eligible cells also join the core. Cells that were not scored (`s_phase` NA) stay out.
  - 20 principal components, a graph of the 15 nearest neighbours with Jaccard weights, and Leiden clustering (modularity, resolution 1).
  - Pairwise merging, closest pair first. The less flat consensus profile is first compressed towards 1 by the factor (0.4-1.25) that fits it best to the flatter one. The two groups then stay apart only if a whole arm (at least 3 windows), or a run of at least 6 windows (30 Mb) inside one arm, still differs by at least 0.6 copies. As a result, ambient DNA and doublets with a normal cell do not make a clone. There is no valley rule.
  - A divisive check of every clone with at least 20 core cells, then refinement and a final merge. Clusters with fewer than 10 core cells are dissolved.
  - The other called cells go to the nearest clone (by a distance that allows for compression). A cell goes to clone 0 when its median residual exceeds max(0.5 copies, 4 × the cell's window noise × the clone's level). A cell without a noise estimate gets the lowest clone-0 threshold.
  - Several samples are handled as in 1.19.0: clones are called per sample and then matched (complete linkage, at most one clone per sample). `by = FALSE` clusters all cells together; the tumour clones then do not depend on the number of normal cells.
  - Outputs in colData: `subclone`, `subclone_local`, `subclone_core`, `subclone_nearest`, `subclone_mismatch` (now the median absolute residual to the nearest clone, in copies), and the new `subclone_compression` (below 1 means the cell is flatter than its clone).
  - Outputs in `metadata()$clones$subclone`: method "leiden", parameters, windows, clones, matching, consensus profiles per sample, arm consensus, step counts and the splits of the divisive check.
  - `k` must be at least 2. A sample with only 2 core cells no longer stops the call.
  - At resolution 1 or below, a warning is given when a sample has `min_size` to `k` + 2 core cells (Leiden then finds one group). A warning is also given when 2 × `min_size` ≤ `k` + 2, because the divisive check cannot split clones of that size.

## Changed defaults and results
- `identify_subclones(sce)` now runs `leiden_clones()`. `method = "consensus"` gives the 1.19.0 result unchanged, and `method = "changepoint"` gives the 1.18.0 result.
- For the leiden method:
  - `k` and `res` (a number) are passed on, with defaults 15 and 1 when not given. The resolution may also be given as `resolution`, but not both.
  - `assay` and `min_readCount` are ignored with a warning. Other arguments of `leiden_clones()` go in `...`.
- An unknown method is an error that names "leiden", "consensus" and "changepoint". `"inv_manhattan"` still runs "changepoint".
- The changepoint method and `consensus_clones()` remove a `_compression` column left by an earlier `leiden_clones()` run under the same column name.
- `cell_cycle_label()` itself is unchanged. Its labels change because it reads the new clones (per sample and clone with `by`).

## Known limits
- There is no doublet model. Some cells with the tumour signature can end up in the normal clone.
- A small clone that holds two groups near the minimum size can stay one clone.
- Chaining: two populations that the merge rule would keep apart can end up in one clone when a third population lies between them, because the closest pair is merged first.
- Clone 0 holds few cells, because its threshold grows with the cell's noise.
- The parameters were set on one chip.

# Songbird 1.19.0 (2026-12-02)

Clones are called from the consensus profiles of the cells, and `cell_cycle_label()` now takes "S" only from the S-phase scorer. Before, the label compared each cell's ploidy with the lowest ploidy peak of the whole sample, so in a tumour with stroma tumour G1 cells were labelled "S"; the old clone method also over-split normal samples and lost a small subclone. **Results change** for `identify_subclones()` and `cell_cycle_label()` with their defaults; no copy number, ploidy, S-phase flag or QC verdict changes.

## New
- `consensus_clones()`, the default of `identify_subclones()`:
  - Features: continuous copies in 3-Mb windows inside chromosome arms, divided by the cell's mean copy. This is the shape of the profile, so G2, doubled and mis-scaled cells stay with their clone.
  - Core cells (called, not low depth, `A_status` "ok", `s_phase` FALSE) are split divisively. A split is accepted only when all of these hold:
    - each half has at least 10 core cells;
    - the two consensus profiles differ by at least 0.6 copies over at least 15 Mb (runs of at least 3 windows inside one arm);
    - few cells lie between the two profiles (valley rule);
    - the smaller half is tight.
  - Clean-up: refinement, merging, and dissolving of small or loose clones. The other called cells go to the nearest clone, or to clone 0 when their arms do not fit it.
  - By default, S-flagged cells never shape a clone (`s_phase_core = "exclude"`). `s_phase_core = "flat"` is an option.
  - Several samples (`by`; default: a colData column `sample` with two or more values): each sample's clones come from its own cells, as in a run on that sample alone. They are then matched across samples with the same rule (complete linkage, at most one clone per sample).
  - Outputs in colData: `subclone` (numbered over the object by size; 0 = fits no clone; NA = no call), `subclone_local`, `subclone_core`, `subclone_nearest`, `subclone_mismatch`.
  - Outputs in `metadata()$clones$subclone`: windows, consensus profiles per sample, clone tables, split logs and the matching table.
  - New import: `matrixStats`.
- `cell_cycle_label(method = "replication")`, the new default:
  - "S" comes only from colData `s_phase` (`sphase_score()`).
  - Every other cell gets "G1", "between", "G2" or ">G2" from the ratio of its ploidy to the G1 ploidy of its own clone. The G1 ploidy comes from the clone's cells outside S phase; the breaks are 1.25, 1.75 and 2.3. With several samples, the G1 ploidy is taken per sample and clone. Clone 0 gets no ratio.
  - New label "between": a cell between G1 and G2 of its clone that the scorer did not call S.
  - `metadata()$cycle_label` records the method, group, sample column and breaks.
- The QC plots (`plot_cn_qc()`, the scatter plots and `plot_cn_heatmaps()`) order and colour the new label.

## Changed defaults and results
- `identify_subclones(sce)` now runs `consensus_clones()`. `method = "changepoint"` gives the 1.18.0 result unchanged.
  - With the changepoint method, an explicit `min_size = NULL` or `seed = NULL` now means its defaults 5 and 1234. In 1.18.0 it meant no size filter and a random seed.
  - With the consensus method, `assay`, `k`, `res` and `min_readCount` are ignored with a warning. Arguments of `consensus_clones()` go in `...`.
  - `method = "inv_manhattan"` (the old default, which was not used) runs "changepoint" with a warning. Any other value except "consensus" and "changepoint" is an error.
  - The consensus method needs `copy` and rowData `overlap_bin_set`. Objects made from BAM files need `method = "changepoint"`.
  - The random state of the session is restored after the consensus method. The changepoint method calls `set.seed()` as before.
  - When the changepoint method overwrites a column written by `consensus_clones()`, it removes that run's companion columns and metadata.
- `ploidy_correction(method = "window")` now asks for the changepoint method explicitly. Its result is unchanged.
- `cell_cycle_label(sce)` uses the method "replication":
  - It groups by `subclone` when that column exists. In 1.18.0 all cells were grouped together.
  - "S" comes only from `s_phase`, and labels between G1 and G2 are "between".
  - Calls such as `cell_cycle_label(sce, 'grp')`, and calls that give the 1.18.0 breaks by position, therefore give different labels.
  - `method = "ploidy"` gives the 1.18.0 label unchanged.
  - `breaks` defaults to NULL (the breaks of the method). Unsorted breaks, and a group that is not a colData column, are now errors. In 1.18.0 the breaks were sorted and such a group gave NA labels.

## Known limits
- One clustering over a normal and a tumour sample together (`by = FALSE`) does not give the tumour sample's own clones. The tumour clones then depend on the number of normal cells. Calling per sample (the default) avoids this.
- ">G2" mostly marks suspect calls: cells at very high ploidy, cells with a status other than "ok", or doubled cells called one level too high.

# Songbird 1.18.0 (2026-12-01)

The block model becomes the default estimate of the scale and the copy numbers. The estimate of 1.15.0 to 1.17.0 had no term for DNA that is not the cell's own, and ambient DNA in a well pushed calls one level too high. The block model measures A and fits the ambient DNA per dispense block, with no priors and no sex chromosomes. `qc_overall()` gets flags for S phase, for low depth and for a disagreement between overlaps and same-molecule neighbours. **Results change** for every object. There is still no doubling logic.

## New
- `cell_block_model()`: expected overlaps μ = g·E·[1 − (1 − A)·k/(k + f)²], where f is ambient plus hopped DNA. Pass 1 fits A_b and the ambient amount φ_b (profile likelihood over `phi_grid`) per dispense block on cells with at least `deep_fragments` (3e5). Blocks with fewer than `min_block_cells` (8) deep cells take pooled constants. Pass 2 calls every cell with at least `min_fragments` (1e5).
  - Depth SD: `depth_sd_deep` = 0.15 for deep cells, `depth_sd` = 0.25 below. `A` and `phi_b` can be given as numbers.
  - Outputs use the names of `cell_excess_A()` (`scale_ploidy`, `A_status`, assay `copy_A`, ...), so `copyCall()`, QC and plots read them unchanged. New colData includes `block_id`, `block_A`, `block_phi`, `f_ambient`, `f_hopping`, `scale_lead`, `overlap_misfit` and `qc_low_depth`. `metadata()$block_model` holds the constants per block with bootstrap ranges.
- `count_crossings()`: the measured part of A (same-molecule overlapping pairs, compared with pairs of different cells). `cell_block_model()` runs it when needed.
- `dispense_blocks()`, `average_profile()`, `hop_donor_profile()`: dispense blocks of wells, a sample's average depth profile, and the shape of hopped DNA per well.
- `overlap_adjacency_qc()`: flags segments called at least 1.5 copies above their depth while the same-molecule neighbours agree with the depth. A cell is flagged when more than 5% of its fitted bins lie in such segments (colData `qc_overlap_adjacency`).
- `plot_cn_qc()` on a block-model object converts overlaps to copies with the cell's A and f (new arguments `A`, `f` of `cn_profile_data()`) and adds a subtitle with the block constants. There, `plot_cn_qc()`, `plot_cn_heatmaps()`, `plot_adjacency_scatter()`, `plot_count_scatter()` and `plot_rate_scatter()` take the adjacency scale from `overlap_adjacency_qc()`.

## Changed defaults and results
- `ploidy_correction(method = NULL)` is now `"block"` (was `"excess"`). It needs g: without `g` and without colData `overlap_g` it stops with an error. `min_fragments = NULL` means 1e5 for `"block"` and 3e5 for the other methods. New argument `block_args`.
- Cells from 100,000 fragments are called. Below 300,000 fragments they get the `low_depth` warning.
- Fewer calls one copy level too high in wells with ambient DNA.
- `metadata()$ploidy_method` is "excess" for both excess models. The new `metadata()$ploidy_model` is "block" or "cell".
- `count_twins(autosomes_only = TRUE)` (new argument; recorded in `fit_chip_contamination()$params$autosomes_only`): the hopped share no longer uses chrX and chrY. `FALSE` gives the counts of 1.17.0.
- `qc_overall()`: `low_depth` and `overlap_adjacency` join the default `warn` set. `S_phase` also reads colData `s_phase` directly.
- `cell_excess_A()` and the other `ploidy_correction()` methods remove the outputs of an earlier block-model fit.

## Bug fixes
- `split_half(estimates = "hmm_F")` gave NA for every cell on objects of the default pipeline since 1.15.0. It now reads `hmm_source`.

## Known limits
- Cells with 100,000 to 300,000 fragments are weak calls.
- `split_half()` tests `cell_excess_A()`, not the block model.
- The X-Y line of `adjacency_qc()` can be invalid on a chip. The block-model plots therefore use the scale of `overlap_adjacency_qc()`.

# Songbird 1.17.0 (2026-11-23)

The short arms of the acrocentric chromosomes are no longer analysed by default. On request, chromosome arms can be the units of the segmentation and of the excess fit. This stays off by default because it gave no gain: arms at the same level could take different calls by noise. **Results change** for every object made with `process.batch`: bins of 13p, 14p, 15p, 21p and 22p get no call.

## New
- Arm tables as package data (`inst/extdata/arms_hg38.tsv`, `arms_hg19.tsv`; centromere = UCSC acen bands).
- `annotate_arms(sbird_sce, genome, exclude_acro_p, by_arm)`: adds rowData `arm_unit` and `arm_excluded`. Excluded bins leave `overlap_bin_set` (the earlier set is kept in `overlap_bin_set_arms0`). Genomes without a table use whole chromosomes. Its default `by_arm = TRUE` gives per-arm units; for the 1.17.0 default on an older object use `by_arm = FALSE`.
- `segment_by_arm(sbird_sce)`: segments `reads` again, for objects of earlier versions. After it, fit g again and rerun `ploidy_correction()` and `copyCall()`. `process.batch` now stores the bins that QDNAseq filtered (rowData `reads_filtered`).
- `segment_reads(reads, filtered, unit)`: with `unit`, each unit is segmented on its own with the cell-wide threshold. Each arm border is a break. Without `unit` the result is that of 1.16.0.

## Changed defaults and results
- `process.batch(segment_by_arm = FALSE, exclude_acro_p = TRUE)`. In `process.cell` both default to FALSE. With both FALSE the result is that of 1.16.0. The settings are recorded in `metadata(sbird_sce)$songbird`.
- `cell_excess_A()`: segments and the run rule for non-fitted bins are split at `arm_unit` borders (whole chromosomes by default). A, the scale and g stay one per cell.
- `cell_excess_A()` (`copy_A`) and `copyCall()` (`copy`): bins with `arm_excluded` get NA.
- Single-bin clean-up is judged within each unit. A high one-bin segment keeps its raw value, so a one-bin amplicon stays.

## Known limits
- `overlap_hmm()`, the cell summaries and the QC groupings still group by chromosome. They are not on the default calling path.

# Songbird 1.16.0 (2026-11-23)

Overlap hotspot bins leave the overlap fit. These are bins whose overlap rate in normal cells is wrong for a reason of the genome. One such bin at the start of 18p lifted the whole 18p segment by one copy in most normal cells. **Results change** for GRCh38 objects made with `process.batch`: 18p returns to 2 copies in normal cells, and some doubled tumour cells change scale.

## New
- `overlap_hotspots()`: a list of 123 GRCh38 500-kb bins (`inst/extdata/overlap_hotspots_hg38.tsv`). It was built from normal G1 cells of five samples, never from the cells under analysis, so focal amplifications cannot enter it. Each bin is covered by a blacklist, segmental-duplication or centromere track (column `prior`).
- `mask_overlap_hotspots(sbird_sce, hotspots, mask)`: marks the bins (rowData `overlap_hotspot`) and removes them from `overlap_bin_set`. The earlier set is kept in `overlap_bin_set_base`. It recomputes `overlap_r_panel`, `overlap_r_mask` and `overlap_ploidy`. `mask = FALSE` undoes it. It refuses the default list for an object whose recorded genome is not hg38. For objects of earlier versions; then fit g again and rerun `ploidy_correction()` and `copyCall()`.

## Changed defaults and results
- `process.batch(mask_hotspots = TRUE)`. `FALSE` reproduces the bin set of 1.15.0. The setting is recorded in `metadata(sbird_sce)$songbird$mask_hotspots`.
- `cell_excess_A()`: a bin outside the fit that lies inside a run of equal segmented depth with fitted bins takes that run's fitted copy number. Before, it took round(depth / scale). A bin with a depth level of its own is still called from its depth.
- g, the scale, A and all overlap-based QC use the smaller bin set.

## Known limits
- `cbind()` of a masked with an unmasked object stops. Mask or unmask both first.
- Bins of the acrocentric short arms still get depth calls. Segmentation and the fit are per chromosome, not per arm.

# Songbird 1.15.0 (2026-11-20)

The excess-A estimate (`cell_excess_A()`) makes the copy calls by default. Its model is not changed. **Results change** for every object: the default calls come from another estimate, cells below the fragment limit get no call, and `identify_subclones()` attaches its labels to the right cells. No doubling logic runs in the default pipeline: `detect_wgd`, `sanitize_ploidy` and the search of `fitMeans` run only on request.

## New
- `ploidy_correction()` arguments `group` (prior of A per group) and `excess_args`.
- `copyCall()`: anchor `"excess"` and argument `fallback = c("none", "peak")`.
- `overlap_hmm()` writes `hmm_source`.
- `ploidy_summary()` columns `ploidy_cells`, `ploidy_median`, `ploidy_q10`, `ploidy_q90`.
- `qc_overall()` checks `no_call` (fail: the cell has no call) and `scale_status` (warn: `A_status` is "ambiguous", "no_low_state", "at_limit" or "off_prior").

## Changed defaults and results
- `ploidy_correction(method = NULL)` is `"excess"`. It writes `corr.ploidy`, `ploidy_source` ("excess", "too_shallow", "no_estimate"), `overlap_g` and `overlap_fragments`. An object without overlap counts is an error; before, it silently fell back to `"window"`. `"overlap"` and `"window"` run on request. The method used is recorded in `metadata(sce)$ploidy_method`.
- `copyCall(anchor = NULL)` follows that method. A cell without an anchor gets no call (NA, `copy_anchor` "none"). `fallback = "peak"` gives the behaviour of 1.14.0. With `anchor = NULL`, an object without an estimate, or with the ploidy of `method = "window"`, is an error that names `anchor = "peak"`.
- `overlap_hmm()` changes `ploidy_source` and `corr.ploidy` only when it makes the calls. `cell_excess_A()` without g is an error. `ploidy_mode_qc(ploidy = NULL)` reads the ploidy that made the calls.
- Readers (`cell_cycle_label()`, `ploidy_summary()`, `ploidy_mode_qc()`, `cell_qc_score()`, `sphase_score()`, `adjacency_qc()`, `overlap_qc()`, QC plots) work without HMM columns. They read `corr.ploidy` and the assay `copy`.
- `overlap_qc()`: HMM flags are NA when the HMM did not run, and `qc_pass` is FALSE for a cell without a call. `qc_overall()`: HMM checks judge a cell only when the HMM makes the calls; otherwise they become markers `<check>_hmm_only`. `scale_not_assessed` is no longer written on objects without the HMM.

## Bug fixes
- `clustering()` returned the membership in graph-vertex order, not cell order. With 10 or more cells, `identify_subclones()` (and `ploidy_correction(method = "window")`) attached labels to the wrong cells. Every `subclone` column made before 1.15.0 is affected.
- `identify_subclones()`: cells without a call get NA. Before, they were clustered as flat cells.
- `plot_cell()`: assays other than "copy" failed, and `chr` had no effect.
- `copyCall(n_cpu = NULL)` asked for 0 cores on a one-core machine.

## Known limits
- A cell with one copy state gets its scale from the excess of its group.

# Songbird 1.14.0 (2026-11-19)

Split-half validation of the two ploidy estimates. No estimate, call or QC verdict changes.

## New
- `split_half()`: the usable autosomal bins of each chromosome go alternately into two halves, in blocks of `block` bins (default 1). Each half is fitted with `cell_excess_A()` and `overlap_hmm(F = "cell")`, with the fragment and bin limits halved.
- New colData for the new estimate: `split_scale_1`, `split_scale_2`, `split_scale_diff`, `split_A_*`, `qc_split_scale`. For the old estimate: `split_hmm_*`, `split_F_*`, `qc_split_hmm`. Also the fragments and status of each half. A flag is TRUE when the halves differ by more than `max_diff` (0.5 copies).
- The difference measures the count-noise part of the error. It is a lower limit and needs no ground truth.

## Known limits
- No flag does not mean the call is right. The halves share g, the expected counts, the depth segmentation and the prior of A. Compare the flag rates of the two estimates only in cells with two or more copy states.
- Cells with fewer than twice the fragment limit are fitted below their design depth in each half. With `block` above 1 the halves can have different true copy numbers.
- `qc_overall()` does not read the new columns.

# Songbird 1.13.0 (2026-11-19)

A QC warning for a cell whose ploidy lies between the main ploidies of its group. No copy number call changes.

## New
- `ploidy_mode_qc()`: finds the ploidy modes of each group (default `hmm_ploidy`). A mode needs `min_share` (0.1) of the group's cells and `min_cells` (10) within relative distance `tol` (0.12). With `doubled = TRUE` (default), twice a mode is also an expected ploidy.
  - New colData: `ploidy_mode`, `ploidy_mode_dev`, `qc_off_mode`. Modes, counts and the `covered` share are in `metadata(sbird_sce)$ploidy_mode_qc`. A message names groups with `covered` above 0.8.
- `qc_overall()`: check `off_mode` (warn) and marker `off_mode_not_assessed`.

## Changed defaults and results
- Only objects on which `ploidy_mode_qc()` has run are affected. Some verdicts move from "pass" to "warn". None move to "fail".

## Known limits
- The flag says a ploidy is rare in its group, not that it is wrong. An error shared by enough cells becomes a mode.
- Cells between two modes form a mode themselves when they reach `min_share`. With three or more modes the check can have no power.
- A real subclone smaller than `min_share` is flagged. In a diploid sample the flag is close to the "S" or ">G2" label of `cell_cycle_label()`.
- The defaults were chosen on five samples and have not been tested on other data.

# Songbird 1.12.0 (2026-11-19)

Agreement of the two ploidy estimates becomes a QC check (no commit of its own; released together with 1.13.0). No copy number call changes: `ploidy_correction()`, `copyCall()` and `cell_excess_A()` are as in 1.11.1.

## New
- `qc_overall()`: check `scale_disagreement`, argument `max_scale_diff` (default 0.75) and colData `scale_agreement`. The check compares `scale_ploidy` (`cell_excess_A()`) with `hmm_ploidy` and fires when they differ by more than `max_scale_diff` copies.
- It warns by default. `fail = c(..., "scale_disagreement")` makes it fail the cell.
- A cell is compared only where `hmm_ploidy` is its ploidy. Otherwise it gets the marker `scale_not_assessed`, written only when `cell_excess_A()` has run. `max_scale_diff` is recorded in `metadata(sbird_sce)$qc_overall`.

## Changed defaults and results
- On objects where `cell_excess_A()` has run, some cells move from "pass" to "warn". None move to "fail". Objects without `scale_ploidy` keep their verdicts, flags and scores.

## Known limits
- Meant for objects from `ploidy_correction(F = "cell")`. With `F = 0` the check can fire for that reason alone.
- It says the scale of the cell is not settled, not which estimate is right. It does not read `A_status`.

# Songbird 1.11.1 (2026-11-19)

Bug fix of `cell_excess_A()`: the excess A can no longer be negative. A negative A had put some cells one copy above the call of `overlap_hmm()`. Results of `cell_excess_A()` change for such cells, and no other function changes. The `Maintainer` field in `DESCRIPTION` is fixed so that the package builds again.

## New
- `A_status` gets the value "at_limit": A ended within 0.005 of the lower limit, so the fit had no room below. This happens both when the excess is really near the limit and when the scale is too high, and the flag cannot tell the two apart. `A_cell_se` is NA for these cells.
- Status precedence: "no_estimate", "ambiguous", "no_low_state", "at_limit", "off_prior", "ok".

## Changed defaults and results
- `cell_excess_A()`: the default `A_bounds` is now `c(0, 0.9)` (was `c(-0.05, 0.9)`), so fewer cells are called one copy above `overlap_hmm()`. The first pass keeps a limit 0.05 lower, so the prior of the second pass is not built from values cut at the limit.
- `A_bounds` is checked: it must be two finite increasing numbers with the centre of `prior` inside.

## Bug fixes
- `DESCRIPTION`: `Maintainer` has the form `Name <address>` again. With the address in round brackets, the package did not build.

## Known limits
- The fix holds only in a narrow range of the excess. An error in g can now go into the copy number of single high-copy segments.

# Songbird 1.11.0 (2026-11-19)

Adds a per-cell excess model (`cell_excess_A()`), counting of artefactual duplicates in `process.batch()`, and a descriptive estimate of Tn5 loading. Everything is new: no existing function, default or result changes, except that `process.batch()` adds four colData columns.

## New
- `cell_excess_A()` fits `C = g · E · (k − 1 + A) / k` per cell. It gives one excess A per cell, in units of 1/k, and the depth scale that the overlaps choose.
  - The unit is the depth segment on the autosomes. Segments on chrX and chrY are not in the fit and get their copy number afterwards.
  - Each candidate scale (reference depth level of 1 to 9 copies) gets its A by quasi-likelihood on the overlap counts of the segments. The variance has a count part and a relative part shared within a segment (`sigma`, default 0.02).
  - The copy number of a segment is chosen from its depth (`depth_sd`, default 0.15) and its overlaps together. It stays within 2 copies of the depth guess and is at least 1.
  - The fit runs in two passes: a wide prior for A first, then a prior per group (the median, or a linear fit on `prior_covariates`). Cells below `min_fragments` (default 3e5) get "no_estimate".
  - Output: colData `A_cell`, `A_cell_se`, `A_prior`, `A_prior_sd`, `scale_k`, `scale_ploidy`, `scale_rpcn`, `scale_posterior`, `A_states`, `A_min_state`, `A_status` ("ok", "ambiguous", "no_low_state", "off_prior", "no_estimate"), and the assay `copy_A`.
  - Two switches are off by default: `tau = "cell"` and `rate`.
- `process.batch()` counts duplicates before `filter.bed`, in new colData columns: `dup_same` (fragments sharing a start or end with a fragment of the same orientation), `dup_opp` (the chance level), `dup_fragments` and `dup_rate = (dup_same − dup_opp) / dup_fragments`. The internal helper `count_sisters()` is new.
- `tn5_loading()` gives a descriptive estimate of poorly loaded Tn5: `tn5_halfsite_rate` and `tn5_poorly_loaded`, with a capture penalty `e` (default 0.6). It is not calibrated and no function uses it.

## Known limits
- A cell with one copy state cannot fix its scale from the overlaps, so the prior of its group decides.
- Flat cells at 6 copies or more are flagged "ambiguous" or "no_low_state". On real cells, 8 copies cannot be told from 9.
- The `tau` switch made the scale worse and should stay off.
- `cell_offset_F()`, `ploidy_correction()` and `copyCall()` are not yet connected to the new fit.

# Songbird 1.10.0 (2026-11-19)

Fixes the segmentation around bins that QDNAseq filters out, and adds a per-cell measure of depth noise. The overlap model does not change. Everything that reads the `segmented` assay does change, and objects must be rebuilt with `process.batch()` to get the new segmentation.

## New
- `depth_dispersion()` gives per-cell `depth_cv2`, `depth_index` and `depth_cv2_bins`, from autosomal bins only. `depth_cv2` is the extra-Poisson squared CV of the fragment counts per bin against the pooled profile of the other cells, with one normaliser per chromosome or per depth segment. It is a noise measure only; no expected overlap count is corrected with it.
- The per-cell table of `process.cell()` has a new column, `reads_filtered`.

## Changed defaults and results
- The `segmented` assay changes, and with it `copyCall()`, `hmm_rpcn` and `hmm_ploidy` of cells with bins above the HMM ceiling, `flat_share`, the S-phase mask and the depth-based QC flags.

## Bug fixes
- `process.cell()` passed the bins that QDNAseq filtered out to `ubh_segment` as 0 reads, and the segmentation made breakpoints around them. The new `segment_reads()` leaves these bins out of the segmentation. They still have the value 0 in `segmented`.

## Known limits
- `create_sce_from_res()` is not changed, because it has no record of the filtered bins.

# Songbird 1.9.0 (2026-11-14)

Adds an HMM ceiling at 9 copies, a per-cell well offset F, one combined QC verdict and a plot of F against index hopping. The ceiling is needed because the overlaps cannot tell the upper HMM states apart: (k − 1)/k changes by about 1% from 9 to 10 copies. Results change for cells with bins called above 9 copies. With the default F = 0, `hmm_cn` and `pooled_ploidy` are the same as in 1.8.0.

## New
- `cell_offset_F()` estimates a per-cell F from the HMM's modal state, using identified bins only. The well offset lies in a one-copy window [−0.1, 0.9), and F_cell = offset / N. It adds `F_cell`, `F_cell_se`, `F_status` ("ok"; "unreliable" above `F_max`; "no_estimate"), `F_reliable` and `F_modal_*` columns.
- `hmm_overlap(F = 0)`: the emission becomes g · (k + F − 1)/(k + F).
- `overlap_hmm()` and `ploidy_correction()` gain `max_identified_state = 9`, `min_identified_share = 0.5`, `F = 0`, `cells_per_well = 1`, `F_window = c(-0.1, 0.9)`, `F_max = 0.6`, `F_passes = 3` and `min_modal_bins = 50`. F is a number, one value per cell, a colData column name, or `"cell"`.
- `overlap_hmm(F = "cell")` repeats the HMM, starting at F = 0, until the modal bins are stable and F_cell moves by 0.01 or less, for up to `F_passes` passes. It adds `F_passes_used`, `F_converged` and `F_cells_per_well`, and warns when g = 1. A rerun of `overlap_hmm()` without F = "cell" removes the per-cell F columns of an earlier run.
- New colData from `overlap_hmm()`: `hmm_ploidy_raw`, `hmm_rpcn`, `hmm_unidentified_frac`, `hmm_identified_bins` and `hmm_max_identified_state`. `overlap_qc()` adds `qc_unidentified_frac`.
- `ploidy_call(F = "cell")` uses v = K − N F_cell, with a new gate, "F_unreliable".
- `qc_overall()` combines `cell_qc_score()`, `overlap_qc()` and `cell_offset_F()` into `qc_overall` ("fail" > "warn" > "pass"), `qc_overall_flags` and `qc_overall_score`. The checks that give fail and warn can be changed.
- `plot_F_hopping()` writes a PDF of per-cell F against index hopping in copy units, per condition. `plot_cn_qc()` pages also show `qc_overall`, F_cell and the unidentified share.

## Changed defaults and results
- Bins called above `max_identified_state` (states 10–12) are now unidentified.
  - `hmm_ploidy` is redefined: identified bins count their HMM state, and unidentified bins count `round(segmented / hmm_rpcn)`. The old value is kept as `hmm_ploidy_raw`.
  - `corr.ploidy`, `fit_overlap_g()`, `cell_cycle_label()` and `cell_qc_score()` follow the new `hmm_ploidy`.
- `ploidy_source = "above_range"` now also applies to HMM cells with fewer than `min_identified_share` identified bins, and to pooled-ratio cells with K − N F above the ceiling. `qc_above_range` follows.
- `copyCall(anchor = "hmm")` takes reads per copy from identified bins only.
- Interface break: F is now the sixth argument of `hmm_overlap()`, before `p_stay`, so pass `p_stay` by name.
- An invalid g now stops `overlap_hmm()` and `ploidy_correction()`; before, it gave NA results silently. With `n_cpu = 1`, a cell whose HMM fails gives a warning and NA instead of stopping the run; with more cores, it no longer takes down the other cells of its chunk.

## Bug fixes
- `copyCall()` works on an object with one cell.

## Known limits
- Because pass 1 runs at F = 0, a cell with F of about 0.4 or more and bins at adjacent copy numbers can converge slowly, or converge to a wrong F with status "ok". Good cells often need a 4th pass, so they show `F_converged = FALSE` at the default `F_passes = 3`.
- Offsets wrap at the edges of the window: an offset below −0.1 labels the whole cell one copy lower, and an offset of 0.95 is read as −0.05 at k + 1. In wells with 2 or more cells, "unreliable" never fires.
- An offset inflates reads per copy, so depth-based copy numbers are pulled towards the modal state.
- With `F = "cell"`, a flat cell's `dna_content` equals `F_modal_state`. In shallow cells (below about 2e5 fragments), F_cell is biased. `F_cell_se` is a lower bound.
- The ceiling and F rely on a calibrated g. `plot_cn_qc()` and `plot_cn_heatmaps()` still scale depth using all HMM bins.

# Songbird 1.8.0 (2026-11-14)

Adds QC modules for scoring a chip before cancer samples are run, plus provenance records for data handling. Results change for cells with r/g ≥ 1 (about 8–10 copies or more), which are now marked "above_range". `pooled_ploidy` changes slightly for cells with lost chromosomes.

## New
- `well_position()` gives the plate row and column. `cell_overlap_summary()` gives `wc_K`, `wc_v`, `flat_share`, `km` and `km_label`.
- `chip_wells()`, `count_twins()`, `fit_chip_contamination()` and `add_contamination()` estimate contamination from adjacent wells and from index hopping. They give per-well shares `contam_hop`, `contam_local`, `contam_line`, `contam_noindex` and `contam_total`, with z-scores. Without `well_exposure()` inputs, the shares are a lower bound.
- `bin_rt_track()` maps a replication-timing track supplied by the user onto the bins; no track is bundled. `sphase_score()` scores S phase with the reference `"two_pass"` (default) or `"lowest_mode"`.
- `cell_qc_score()` gives `qc_class` (pass / warn / fail), `qc_score`, `qc_flags` and `qc_contam_copies`.
- `chip_table()` and `plot_chip_qc()` give chip heatmaps per value.
- `fit_overlap_g_pairs(n_pairs = 12)` gets g from in-silico pairs of cells. Unlike `fit_overlap_g()`, which is kept, it is not circular.
- `fit_offset_F(method = c("mixture", "pairs"))` estimates the offset F.
- `ploidy_call(ploidy_prior = c("none", "248", "even"))` gives a whole-cell posterior over k = 1–10, with gates. It only reports and does not change `hmm_cn`, `corr.ploidy` or `copy`. `ploidy_reachability()` gives the bands that can be called; at the defaults, only 2 and 4 copies are confident.
- `split_merged_bam()` writes `split_manifest.tsv`, copies `metadata_files` into `outdir/metadata/` with md5 sums, and takes `tmpdir`.
- `read_well_metadata()`, `well_exposure()` and `add_well_metadata()` add DLP well metrics.
- `process.batch()` records provenance in `metadata(sce)$songbird` and takes `well_metadata`.
- `plot_cn_qc()` pages get a second subtitle line with the QC results.
- Imports gain `Matrix`, `S4Vectors` and `tools`.

## Changed defaults and results
- Cells with r/g ≥ 1:
  - `overlap_hmm()` sets `pooled_ploidy = Inf` and `ploidy_source = "above_range"`;
  - `corr.ploidy` is NA;
  - `copyCall()` gives NA calls (`copy_anchor = "none"`) instead of searching 2–8;
  - `overlap_qc()` flags `qc_above_range` instead of `qc_shallow`;
  - the legacy `overlap_ploidy` is Inf instead of NA.
- `pooled_ploidy` excludes near-empty bins, using the same mask as the HMM.
- No function searches fixed folders. Every input is an explicit argument.

## Bug fixes
- `plot_cn_heatmaps()` no longer stops on the "above_range" source (unknown sources are grey). It also no longer fails without `cycle_label` on objects with more than one cell.

# Songbird 1.7.0 (2026-11-12)

Writes per-cell fragment files straight from a merged DLP+ BAM, and fixes two bugs in running `process.batch(bedpes = )` without per-cell BAMs. In that mode, read depth per bin is the number of bedpe fragments, corrected by QDNAseq.

## New
- `split_merged_bam(bam, outdir, cells = NULL, cell_tag = "CB", min_mapq = 30, cores = 4)` reads one or more merged BAMs in which each read carries its cell in the `CB` tag.
  - It writes `individualBams/<cell>.bam.bedpe.gz` per cell, plus `CellIDList.txt` and `split_summary.tsv`.
  - It writes no per-cell BAMs. Each BAM is read once through its index, contig by contig, in parallel.
- Its output matches `bam_preprocessing/preprocess_mergedBam.sh` (MAPQ 30, proper pairs, fixmate, per-cell duplicate removal, bedtools bedpe columns) apart from row order. The deliberate exceptions, all on input that DLP+ does not produce, are listed in `?split_merged_bam`.
- Several BAMs are combined per cell and deduplicated together. Reads found in two inputs are counted as `multi`, not written, and give a warning. Cells without fragments get no file, also with a warning.
- Interrupted runs resume (`overwrite = TRUE` redoes cells). Failed workers stop the run, and outputs are written atomically.
- Memory scales with `cores`, and the worker for chromosome 1 needs the most.
- Needs Rsamtools, GenomicAlignments and Biostrings (in Suggests). samtools, sinto and GNU parallel are not needed.

## Bug fixes
- `process.batch(bedpes = )` without BAMs named every cell `"NULL"`. `process.cell()` now takes the cell ID from the bedpe file name.
- An empty bedpe file stopped the whole batch. It now gives NA bins.

# Songbird 1.6.0 (2026-11-11)

Phase 3 of the fix plan: calibration of the overlap rate, cell-cycle labels, per-cell QC and QC plots. Near-empty bins are now left out of the HMM, so `hmm_ploidy` can change slightly. Ploidies change further when a fitted g is passed to `ploidy_correction()`.

## New
- `fit_overlap_g()` fits the calibration factor g in C = g · (k − 1)/k · E on control cells of known copy number. By default it uses G2 cells of a diploid control (k = 4), with g = median(r) / 0.75. Pass the result to `ploidy_correction(g = )`. A g fitted on G1 cells is wrong at 4 copies and above.
- `cell_cycle_label()` labels cells "G1", "S", "G2" or ">G2" relative to the lowest clear ploidy peak of their group. It adds `cycle_label`, `cycle_ratio` and `cycle_base`.
- `ploidy_summary()` gives cells, HMM ploidy and mean copy call per group.
- `overlap_qc()` gives the flags `qc_top_state`, `qc_karyotype`, `qc_missing_chromosome`, `qc_depth_vs_hmm`, `qc_shallow` and `qc_adjacency`, and an overall `qc_pass`.
- `count_adjacency()` counts same-molecule neighbours (8–10 bp overlap in opposite orientation, with a background at 15–40 bp).
  - `process.batch()` stores the counts as the assays `overlap_D_sig` and `overlap_D_bg`.
  - `overlap_fragments()` keeps `Strandedness`.
- `adjacency_qc()` checks each cell against the line X = g − (g/μ′)·Y fitted per group (`adj_g`, `adj_mu`, `adj_r2`). Cells with |z| > 3.5 are flagged, but only where the line holds (R² ≥ 0.3); otherwise the flags are NA, with a warning.
- QC plots, each written to one PDF:
  - `plot_cn_qc()`: per-cell pages with copy number from depth, overlaps and adjacency along the autosomes;
  - `plot_cn_heatmaps()`: heatmaps, with the arguments `segmentation = "hmm"` and `raw_window`;
  - `plot_overlap_scatter()`, `plot_adjacency_scatter()`, `plot_count_scatter()` and `plot_rate_scatter()`: per-cell scatter plots with theory lines and four fits.
- Imports gain `grDevices` and `grid`.

## Changed defaults and results
- In `overlap_hmm()` and `ploidy_correction()`, bins with less than `min_bin_fraction` (0.1) of the cell's median fragments per bin are left out of the HMM. Their `hmm_cn` is NA. Before, lost chromosomes could get states 11–12.
- The 1-copy emission floor `eps` (0.01) is now an argument. The g used is stored per cell in `overlap_g`.

## Known limits
- The overlap rate departs from (k − 1)/k in opposite directions at 2 copies and at 4 or more, which tilts the adjacency line. Its intercept is therefore not a substitute for `fit_overlap_g()`.
- In the scatter plots, fits lean towards the high-copy bins. Per-bin rate fits are flatter than the theory (regression dilution).

# Songbird 1.5.0 (2026-11-11)

Phase 2 of the fix plan: the overlap HMM becomes the ploidy estimator, and copy calls take their scale from it. Default results change for runs made with `process.batch(overlap = TRUE)`, whose own outputs are unchanged. The 1.4.0 behaviour is still available with `ploidy_correction(method = "window")` and `copyCall(anchor = "peak")`.

## New
- `hmm_overlap()` runs a per-cell HMM on the all-pairs counts.
  - Emission: C_b ~ Poisson(g · max((k − 1)/k, 0.01) · E_b), with states 1–12.
  - One transition matrix is fitted by scaled Baum–Welch with a Dirichlet prior, and Viterbi decoding runs per chromosome.
- `overlap_hmm()` runs the HMM on every cell over the autosomal `overlap_bin_set` bins. It adds the assay `hmm_cn` and the colData `hmm_ploidy`, `hmm_frac_modal`, `hmm_bins`, `overlap_fragments`, `pooled_ploidy` and `ploidy_source`.
- `ploidy_correction()` gains `method`, `expectation`, `g`, `states`, `min_fragments` and `n_cpu`. `copyCall()` gains `anchor`, and `fitMeans()` gains `cn_anchor`.

## Changed defaults and results
- `ploidy_correction()` uses `method = "overlap"` by default when the overlap assays exist.
  - `corr.ploidy` is the cell's own HMM ploidy. There is no clustering, so `pc_groups` is not computed, and no `detect_wgd()` step (`wgd` = NA).
  - A G2 cell, or a cell after whole-genome doubling, now reads about twice the ploidy instead of sharing its cluster's value.
- Cells with fewer than `min_fragments` (3e5) fragments in the HMM bins use the pooled ratio 1/(1 − r/g), because the HMM reads too high at low depth.
- Cells below `min_fragments_pooled` (1e5) get no overlap-based ploidy: `ploidy_source` is "too_shallow" and `corr.ploidy` is NA. `copyCall()` then searches modal states 2–8 as before.
- `copyCall()` uses `anchor = "hmm"` by default when `hmm_cn` exists: reads per copy = median(segmented / `hmm_cn`), and copy = round(segmented / reads per copy).
  - This replaces the search over modal states, whose upper limit made some diploid cells haploid.
  - The scale used is stored in `copy_anchor`.
- Diploid cells are now called closer to 2 copies, and G2-like cells near 4.

## Known limits
- The HMM is uncalibrated (g = 1) in this version, so high ploidies, such as 6 or 8 copies, read too low. Calibration follows in 1.6.0.

# Songbird 1.4.0 (2026-11-11)

Adds all-pairs overlap counting. The expected count now comes from the run's own fragment starts, because the QDNAseq bin-length expectation is about 13% short for these fragments. The change is additive: `est_ploidy`, `corr.ploidy` and `copy` are computed exactly as in 1.3.1. The new per-cell `overlap_ploidy` is reported next to them and is not yet used downstream.

## New

- `process.batch()` gains `overlap = TRUE` (FALSE gives the 1.3.1 output), `near_start_exclusion = 10` and `expectation = c("panel", "mask")`.
- `count_fragment_pairs()`: for each fragment, counts the other fragments that cover its start and start more than `near_start_exclusion` bp before it. Every covering fragment counts, whatever its length. Per bin, the count is (k − 1)/k times its expectation.
- `expected_pairs()`: the expected count from the cumulative start density on 50 bp tiles, taken from the run's other cells (the cell itself is left out). `panel` uses the pooled starts of the other cells. `mask` is uniform over the tiles where the other cells have starts.
- New assays `overlap_N`, `overlap_C`, `overlap_E_panel` and `overlap_E_mask`. New `rowData` column `overlap_bin_set`: bases ≥ 90, mappability ≥ 50, and QDNAseq `use` or mappability ≥ 80. This keeps most autosomal bins, against about a third for `est_ploidy`.
- New colData columns `overlap_r_panel` and `overlap_r_mask` (ΣC/ΣE over the autosomal bin set), `overlap_ploidy` (1/(1 − r); pooled, uncalibrated) and `overlap_max_length`.
- `process.cell()` and `estimate.ploidy()` gain `overlap_nse` (NULL by default). When it is set, the counts and start tiles are attached as the attribute "overlap".

## Changed defaults and results

- `process.batch()` reads the run twice. The first pass pools the start tiles of all cells (about 250 MB for hg38). The second pass re-reads each bedpe to compute the expectation. Runtime about doubles, and `overlap = FALSE` restores the 1.3.1 runtime.
- `overlap_ploidy` reads higher than `est_ploidy`, most at high ploidy. Calibration and a per-bin HMM follow in later versions.

# Songbird 1.3.1 (2026-11-11)

Bug fixes. No argument of an existing function changed. Results change: `est_ploidy` is a few percent lower, fewer cells are flagged as WGD, and `copy` is now reproducible.

## New

- `process.cell()` and `get_peak()` are now exported. Their `@export` tags had not reached the 1.3.0 NAMESPACE. New help pages for `check_bam_bedpe_pairs` and `get_peak`.
- `Biobase`, `methods` and `utils` added to Imports (review issue M12).

## Changed defaults and results

- `est_ploidy` is 2–9% lower per cell, most at high ploidy. This comes mainly from the corrected window normalisation in `count.overlaps()`. Cells with ≥ 10⁵ reads no longer get NaN.
- `detect_wgd()`: with the lower estimates, the G2/G1 ratio can fall below its 1.8 threshold, so fewer cells (or none) are flagged as WGD. G1 and G2 cells of a cluster then share one ploidy. More G1 cells may be called triploid, and G2-like cells lose their 4-copy calls.
- `copy` no longer depends on the random seed or on `n_cpu`. The mean copy number per cell changes, mostly downward (in some groups by close to one copy); diploid G1 cells change little.

## Bug fixes

- `filter.bed()`:
  - It no longer returns zero rows when a cell has no duplicates.
  - It compares positions only within a chromosome.
  - It compares each fragment with all others of the same chromosome and orientation, in start order and in end order.
  - Opposite-orientation fragments that share a site are kept again, as in 1.1.0.
- `estimate.ploidy()`: the trimming keeps fragments *at most* at the 99th percentile (it was *below* it). Cells whose 99th percentile was 1 no longer get NaN.
- `count.overlaps()`: densities are divided by the true number of window positions (50, not 49; `max + 1`, not `max`). The old division made r about 2% too high.
- `detect_wgd()`: returns FALSE, not NA, for cells without a finite estimate. Its k-means start is fixed, so the result no longer depends on the random number generator.
- `fitMeans()`: the random null is replaced by evenly spaced quantiles, and its mid-range sum by its expected value (review issue M7).
- `process.batch()`: passes `max_length` on to `process.cell()` (review issue I1). It stops when bams and bedpes differ in number or names (review issue M8).
- `plot_heatmap()`: `bin_attribs` without names no longer fails. `identify_subclones()`: the unused `method` now defaults to NULL.
- Roxygen documentation (review issue M9) and README (review issue M10) corrected: the README names the preprocessing scripts, its bedpe pattern now matches `.bedpe.gz`, and it documents `dup_window`.

## Removed

- `matrixStats` from Imports (it was unused). Help pages for functions that no longer exist: `count.doublets`, `gauss_kernel`, `inv_manhattan` and `inv_wasserstein`.

## Known limits

- `detect_wgd()` needs a fold change of 1.8–2.2, and the window estimator compresses the G2/G1 ratio to about 1.75. WGD is therefore rarely detected.
- `fitMeans()` can push the reads per copy to the upper edge of its range, so some diploid cells are called haploid.
- `ploidy_correction()` gives one ploidy to each cluster, even when the cluster mixes G1 and G2 cells or two-cell wells.

# Songbird 1.3.0.9000 (2026-11-11, development)

Development marker for the work after 1.3.0. The R code is identical to 1.3.0. `DESCRIPTION` now reads 1.3.0.9000 (it still read 1.0.0 although the code was tagged 1.3.0). `NEWS.md` and `.gitattributes` were added, and local working files are excluded from the built package through `.Rbuildignore`.

## Known limits

- `filter.bed()` returns zero rows when a cell has no duplicate starts or ends (fixed in 1.3.1).
- `estimate.ploidy()` returns NaN for cells whose 99th percentile of per-fragment overlap counts is 1 (fixed in 1.3.1).
- `count.overlaps()` divides the 50-position over window by 49 (fixed in 1.3.1).
- `ploidy_correction()` gives one ploidy to clusters that mix G1 and G2 cells.

# Songbird 1.3.0 (2026-07-06, tag 1.3.0)

"Commit for Resubmission". One `process.cell()` now handles bam and/or bedpe input. Duplicate filtering, ploidy estimation and copy-number fitting were reworked, and results change. This version is not contained in `hmm_experimental`.

## New

- `process.cell()` replaces the three per-cell functions. Without a bam, the bin annotations come from QDNAseq. Without a bedpe, ploidy estimation is skipped.
- `process.batch()` gains `dup_window = 0`, and genome `mm10` is added. `load.preprocess.bed()` gains `tolerance` (set from `dup_window`).
- `count.overlaps()` gains `excl.window = 1`, the number of bp next to the reference that are excluded from the overlap window.

## Changed defaults and results

- `load.preprocess.bed()`:
  - drops FF/RR pairs;
  - takes fragment coordinates from the two 5′ read ends;
  - removes fragments with non-positive length after the Tn5 trim.
- `filter.bed()`: consecutive fragments whose starts, or whose ends, differ by at most `tol` bp count as duplicates. Orientation is no longer part of the key.
- `count.overlaps()`: the overlap window is normalised by `min.size − excl.window`.
- `estimate.ploidy()`:
  - drops fragments outside the 1–99% quantiles of `OlapCount`, in place of the bin-level focal-amplification filter;
  - returns NA columns for cells with fewer than 100 fragments;
  - rescales bedpe-derived reads to sum to 10,000.
- `sanitize_ploidy()`: candidate modal states run from `round(0.75p)` to `round(1.5p)`, without halving or doubling states.
- `fitMeans()`:
  - returns NA for cells with more than 50% empty bins;
  - takes the peak from `get_peak()`;
  - excludes bins above the 90% quantile from the score;
  - draws the null over the 10–90% quantiles.
- `ploidy_correction()`: within each clone, WGD and non-WGD cells get their own mean ploidy (WGD cells are no longer doubled). `detect_wgd()` needs more than 2 cells and a fold change within 0.2 of 2.
- `copyCall()`: the per-cell noise is `sqrt(sum(x²))` of the residuals, not 0.9 × SD.
- `ubh_segment()`: a single-bin segment takes the value of the preceding bin, not the following one.

## Bug fixes

- `estimate.ploidy()`: empty bins are set to 0 (the old code did nothing). `get_peak()` no longer refers to an undefined variable.

## Removed

- `process.bam()`, `process.bedpe()` and `process.bam.bedpe()`.
- The `focal_amps` argument of `process.batch()`.
- The low-coverage "hybrid" ratio branch of `estimate.ploidy()`.
- `poisson_nll()`.
- `inv_manhattan()` and `inv_wasserstein()` are no longer exported.

## Known limits

- `process.batch()` does not pass `max_length` on.

# Songbird 1.2.0 (2026-04-03, tag 1.2.0)

"Updating CN Calling and Integer fitting to be more accurate". Changes the overlap background window and the integer fit, so results change. This version is not contained in `hmm_experimental`.

## New

- `get_peak()` (not yet used).
- `ploidy_correction(callWGD = TRUE)`: WGD calling can be switched off.
- `process.bam.bedpe()` gets an `@export` tag.

## Changed defaults and results

- `count.overlaps()`: the background window moves from `[Start − max, Start − min − 1]` to `[Start − 2·max, Start − max]`, normalised by `max.size`.
- `sanitize_ploidy()`: candidate modal states extend up to `round(1.75p)`.
- `fitMeans()`: the null is drawn uniformly between the minimum and maximum segment means. A Gaussian penalty is added for deviation of the fitted mean copy number from the expected ploidy.

## Known limits

- `get_peak()` refers to an undefined variable (fixed in 1.3.0).

# Songbird 1.1.0 (2026-01-30, tag 1.1.0)

Bedpe-only input: cells can be processed from bedpe files without bams.

## New

- `process.batch(bams = NULL)` accepts bedpe files alone, and stops if neither bams nor bedpes are given.
- `process.cell()` is split into `process.bam.bedpe()` (bam plus bedpe), `process.bam()` (bam only, no ploidy estimate) and `process.bedpe()`. `process.bedpe()` counts reads per bin from the fragments, on QDNAseq bin annotations, with QDNAseq filtering and GC/mappability correction.
- `estimate.ploidy()` accepts a QDNAseq bin annotation object.

## Changed defaults and results

- The per-cell defaults now match `process.batch()`: `tag_overlap = 10` (was 9) and `focal_amps = TRUE` (was FALSE).
- The genome must be `hg38`, `hg19` or `hs1` (T2T; previously `chm13v2`).
- `preprocess_splitBams.sh` applies the MAPQ ≥ 30, proper-pair, no-duplicate/supplementary filter (`-q 30 -f 3 -F 3072`) before name sorting, and removes the BAM index files at the end.
- README: either bams or bedpes are required.

# Songbird 1.0.0 (2025-12-22, tag release)

First package release. The workflow runs `process.batch()` (per cell: QDNAseq read counts with GC/mappability correction, `ubh_segment()` segmentation, and ploidy from bedpe fragment overlaps), then `ploidy_correction()` (clone-level ploidy with WGD detection), `copyCall()` (integer fit per cell) and `identify_subclones()`.

## New

- Exported: `process.batch`, `ploidy_correction`, `copyCall`, `fitMeans`, `est_cn`, `identify_subclones`, `inv_manhattan`, `inv_wasserstein`, `plot_cell` and `plot_heatmap`.
- Genomes: hg38, hg19 and chm13v2.
- BAM-to-bedpe preprocessing scripts in `bam_preprocessing/`.

## Development before 1.0.0 (2025-02 to 2025-12)

- **2025-02 to 2025-04:** first ploidy-estimation and segmentation functions; first functional package; fix for segmentation blackout regions; plotting; genome flexibility; plotting and copy-number fixes.
- **2025-05 to 2025-08:**
  - own clustering;
  - whole-genome-doubling fixes;
  - simpler, faster segmentation and copy-number calling;
  - ploidy correction, bin averaging, wavelet optimisation and minimum SV-size estimates removed;
  - fitting on reads instead of segments was tried.
- **2025-10/11:**
  - bed filtering reworked; ploidy estimation fixed;
  - reads-per-copy optimiser;
  - mappability filtering actually applied;
  - fix for single-bin segments;
  - data.table rewrite and probabilistic copy-number assignment;
  - preprocessing scripts;
  - fix for low-coverage cells whose segmentation fits the bin counts exactly;
  - hg19 and T2T fixes; unified parameters.
- **2025-12:** 99% cap on fragment length (against misalignments and slow runs); installation instructions.

# Songbird 1.1.0.9000 (side branch hmm_experimental, not merged)

Experimental overlap-based HMM ploidy estimation, based on 1.1.0 (2026-03). It contains none of the 1.2.0 or 1.3.0 changes. It was not merged into `master` or `overlap_hmm`.

## New

- `hmm_ploidy()`: a Poisson HMM over bins on the overlap counts against the upstream background. It returns a per-bin copy-number path and the cell ploidy. `hmm_ploidy_joint()` is a joint HMM on overlap counts and read depth.
- `ploidy_correction_hmm()` and `ploidy_correction_hmm_joint()`: cluster-level ploidy correction based on these HMMs, selected with `process.batch(ploidy_method = "hmm")`. The choice is stored in `metadata(sce)$ploidy_method`.
- `process.batch()` gains `ploidy_method = c("ratio", "hmm")`, `background_method = c("original", "symmetric")`, `symmetric_x = 25000`, `background_exclusion = NULL` and `near_start_exclusion = 0L`.
- `count.overlaps()` gains a `"symmetric"` background (±`symmetric_x` around the start, without the overlap zone) and optional exclusion regions.
- `create_sce()` stores the overlap counts as assays (`Count.Over`, `Count.Upstream`, `Total.Window.Size`, `Bin.Reads`), and `bases` and `use` in `rowData`.
- Diagnostics: `optimise_symmetric_x()`, `plot_background_decay()`, `plot_hmm_doublet()` and `plot_overlap_fit()`.

## Changed defaults and results

- `detect_wgd()` returns "no WGD" when fewer than two distinct ploidies are available. `copyCall()` and `create_sce_from_res()` always use at least one core. `S4Vectors` added to Imports.

## Known limits

- `hmm_ploidy_joint()` returns the middle copy-number state as the ploidy, whatever the data (review issue C1).
- The Baum–Welch step of `hmm_ploidy()` works in linear space, so rows become NaN when the signal is strong (review issue C2).
- `sanitize_ploidy()` (`floor(p)` to `round(1.5p)`) lets diploid cells be called haploid (review issue C3).
- `process.batch()` does not pass `max_length` on, and the bam + bedpe branch drops `background_exclusion` (review issues I1, I2).
- Ploidy estimation uses only bins with mappability ≥ 90 (35% of autosomal bins). The effective bin length is about 13% too short for paired-end fragments.
