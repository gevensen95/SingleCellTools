# SingleCellTools 2.9

## New functions

- `SplitSections()` splits each spatial FOV into its separate tissue
  sections (for slides with several serial sections per region). Pieces are
  found by DBSCAN on cell centroids with a density-adaptive radius; debris
  below `min_cells` is dropped and oversized pieces (touching sections) are
  split at the density gaps between them. A fixes table (`fov`, `from`, `to`) renames, merges,
  drops or splits pieces on a second pass, and per-FOV check plots can be
  written to `plot_dir`. Results go to `section_fov`, `section_auto` and
  `section_id`; an existing `fov` column (e.g. CosMx FOV numbers) is left
  untouched. Works with FOV-based images and older `VisiumV1` images.
  Needs the `dbscan` package (Suggests).

## Changes

- `GenerateQCReport()` renders a redesigned report. It gains a fixed sidebar
  listing every section, which highlights the section in view and jumps to a
  section when clicked; a header strip with the run's timestamp, package
  version and modality; and a row of summary tiles (samples, cells, features
  and counts per cell, median mitochondrial percentage) above the first
  section. Tables, figures, code and the "nothing to show here" notices are
  styled consistently, and each section carries a one-line note on what to
  look for in it. Styling lives in `inst/rmd/qc_report.css`; if that file
  isn't found the report still renders with `rmarkdown`'s stock appearance.
  The output remains a single self-contained HTML file with no external
  assets, and now has a print stylesheet for saving to PDF.

  Two fixes came with it. The run-parameters block used to print its own
  code fence and `##` prefixes literally (the fence trick needs
  `results = 'asis'`, which that chunk did not set), so the call was shown
  surrounded by stray backticks; it now renders as a plain code block. And
  the Rmd header wrote file paths into double-quoted YAML scalars, where a
  backslash is an escape character -- paths are now normalised to forward
  slashes, which a Windows temp directory needs.

  Reports with many samples get three automatic adjustments. Figure
  heights already scaled with panel count, but the width is fixed at nine
  inches, so past about a dozen samples each one gets a quarter inch:
  rotated names overlap, the leftmost runs off the device and is clipped
  mid-word, and bar value labels collide. Above 12 samples the cell-count
  and violin sections now put samples on the y axis, which gives every name
  the full width of the column and grows the figure downwards, and a prefix
  shared by every sample name is dropped from the axis labels and noted in
  the figure caption (tables and the sidecar CSV keep the full names).
  Above 15 samples the correlation heatmap drops its per-cell numbers --
  36 samples is 1296 overlapping labels -- and orders rows and columns by
  hierarchical clustering so block structure is visible. Reports with fewer
  samples render exactly as before.

  The Spatial QC section now draws one map per metric, each under its own
  subheading, instead of a single map coloured by whichever metric happened
  to come first in `metadata_cols` (in practice always `nFeature`). A new
  `spatial_metrics` argument chooses them; the default is the resolved
  `nFeature*` and `nCount*` columns, and any other `metadata_cols` entry
  present on the samples can be named instead (`"volume"` for MERFISH, say).
  Colour is clipped to each metric's 1st-99th percentile, so a handful of
  very bright cells no longer flatten every real difference into the bottom
  of the ramp, and the ramp switches to log when the clipped range still
  spans more than a decade -- clipping guarantees no zeros are left for the
  log to drop. The clip range is stated in the figure caption. Each map is a
  full per-cell scatter over every FOV, so `spatial_metrics` is also the
  lever when a spatial report gets too large to move around.

  Five further additions, all automatic and all skipped when the data
  doesn't support them:

  - A binned tile map beside each per-cell spatial map (median per tile,
    tiles of at least 3 cells). Once a section holds tens of thousands of
    cells every point is sub-pixel, so the per-cell map hides exactly the
    stripe and block artifacts that follow the imaging fields; the tile map
    shows them, and costs a few hundred tiles instead of 100k points.
  - A "QC-failed cells" section: per-sample counts and a map of where the
    cells outside the suggested cutoffs sit. Failures clustered at an edge,
    a fold or one region mean the cutoffs are catching an artifact rather
    than bad cells. It mirrors `ApplyQCFilters()`'s skip rules, so a
    degenerate or missing cutoff counts as no failure here either.
  - `percent.blank`, the share of each cell's counts coming from
    negative-control probes (MERFISH `Blank-*`, Xenium `NegControlProbe_*`
    / `NegControlCodeword_*`). Nothing in this package strips those probes,
    so finding them also means they are inflating `nCount` and riding
    through normalization and clustering -- a message now says so.
  - `transcripts_per_volume`, `nCount` over segmented cell volume or area,
    which separates a genuinely small cell from a large badly imaged one.
    Volume comes from the same mask as the counts, so this finds
    under-filled cells, not segmentation merges.
  - A cell-volume vs `nCount` scatter, which is where merges do show up.

  The density overlay drops its legend above 12 samples. One entry per
  sample was taking nearly half the figure width, squeezing the panels that
  carry the signal, and no reader can match a curve to a name among that
  many near-identical colours anyway.

  The section order changed in one place: the call that produced the report
  now appears as "Run parameters" at the end, beside the session info,
  rather than at the top.

- `NeighborhoodEnrichment()` gains five additions, all opt-in: with default
  arguments it returns exactly what 2.8 returned, for the same `seed` and
  `workers`.

  - `strata` (character vector of metadata columns, default `NULL`)
    restricts each permutation to cells sharing a stratum — the interaction
    of those columns, within each FOV. The unstratified null shuffles
    across the whole FOV, so enrichment that merely follows anatomy (grey
    versus white matter, cortex versus medulla) dominates the result;
    stratifying holds that structure fixed so the test measures only what
    sits on top of it. Neighbour indices are unchanged. Cells whose stratum
    is `NA` keep their label in every permutation and stay in the neighbour
    graph; their count is reported in a message. Singleton strata are
    allowed.
  - `max_dist` (default `Inf`) drops neighbour slots farther than this from
    the focal cell, in the coordinate units of the images, so a cell at the
    edge of one tissue section stops counting neighbours on a different
    section in the same FOV. `n_dropped_pairs` reports how many slots went.
  - `log2oe`, `log2((observed + 1) / (expected + 1))`, is returned as a
    matrix and as a `results` column. Unlike `z` it does not grow with cell
    number, so it can be compared between animals or groups that differ in
    cell density.
  - `per_fov = TRUE` adds `per_fov_results`, one row per (FOV, focal,
    neighbor) with that FOV's own `observed`, `expected`, `z`, `log2oe`,
    `n_focal` and `n_neighbor`, computed from the permutations already
    drawn rather than a second draw. Summing `observed` and `expected` over
    a chosen set of FOVs reproduces the pooled matrices, so one call per run
    now gives per-section-column results.
  - `n_cells`, a named integer vector of cells per label over the requested
    FOVs after dropping `NA` labels.

  The new arguments are appended to the signature rather than placed beside
  the arguments they relate to, so no existing positional call changes
  meaning, and `log2oe` is appended to `results` rather than slotted in
  beside `z`.

- `PlotNeighborhoodEnrichment()` gains `value = c("z", "log2oe")`, drawing
  the chosen matrix with the legend labelled to match. Significance stars
  still come from `padj`. A result from before this release has no `log2oe`
  column and now says so rather than failing obscurely.

- `detect_fov_edges()` and `detect_tissue_holes()` accept a list of Seurat
  objects as well as a single object, and return the same shape (names
  kept). With a list, `fovs` is matched against each object's own images.
- `detect_tissue_holes()` now works on older `VisiumV1` images. It read
  `x`/`y` coordinate columns directly and failed with "undefined columns
  selected" on `imagerow`/`imagecol` coordinates; it now uses the same
  coordinate helper as `detect_fov_edges()`.
- `GenerateQCReport()`'s edge section now reads `detect_fov_edges()`'s
  ring column (new `edge_col`, default `"edge_layer"`) instead of an
  `is_edge` column that nothing in the package created, so the section
  previously never showed anything. It reports spots per ring and the %
  flagged per sample, with a spatial map coloured by ring. A new tissue
  holes section does the same for `detect_tissue_holes()` (`hole_col`,
  default `"hole_layer"`) and, when both columns exist, shows how many
  spots per sample survive both filters. Set either argument to `NULL` to
  skip its section.

- `SetImageBoundary()` errored on any object with images: it called
  `Seurat::DefaultBoundary<-`, which Seurat imports from SeuratObject but
  never exported. It now uses `SeuratObject::DefaultBoundary<-`. It also
  accepts a list of Seurat objects (same shape returned, names kept), and
  warnings for FOVs lacking the requested boundary name the object.

- `detect_tissue_holes()`'s `exclude_gene` now accepts several genes
  (e.g. `c("Pecam1", "Cdh5")`); each cell is scored by its mean across
  them before binning. One endothelial marker alone is often too sparse in
  a Visium or Xenium panel to clear the cutoff on a given vessel ring.
  There is still no default marker, and `NULL` still means every hole is
  treated as a tear — on any tissue with vessel or duct lumens (liver
  central and portal veins, kidney tubules) set `exclude_gene`, or those
  lumens cost you their border spots. The error for an absent gene now
  names every missing symbol rather than only the first, and a
  non-character `exclude_gene` is rejected up front.

## Bug fixes

- `PseudobulkDE()` produced an all-`NA` condition column whenever a level
  of `condition_col` contained an underscore (e.g. `"WT_4mo"`).
  `AggregateExpression()` rewrites `_` to `-` inside each `group.by`
  value, so the labels read back from the aggregated object
  (`"WT-4mo"`) no longer matched the caller's `ident_1` / `ident_2`, and
  `factor(..., levels = c(ident_2, ident_1))` matched nothing. DESeq2 then
  failed on a design variable with no usable levels, with a message
  pointing nowhere near the cause. The sample labels were already repaired;
  the condition labels now are too, so raw labels reach `coldata`, the
  default `contrast` and the pseudobulk column names. A mismatch that
  survives both repairs now raises a named error instead of reaching DESeq2.
  Workarounds that avoided underscores in condition labels are unaffected.

- `PseudobulkDE()` now checks up front that both `ident_1` and `ident_2`
  are values of `condition_col`, naming the ones that aren't. A typo'd
  ident previously left a single condition level after subsetting, and
  `AggregateExpression()` omits a one-level grouping column from the
  aggregated object's metadata -- so the condition vector came back empty
  against a full-length sample vector and the failure surfaced as
  `arguments imply differing number of rows: n, 0` from `data.frame()`,
  pointing nowhere near the typo. In multi-cluster mode such a cluster is
  still skipped, now with a message that says why.

## Seurat 6 compatibility

- No changes are needed for SingleCellTools to run on Seurat 6.0.0: no
  function it uses was removed or renamed, and R / SeuratObject
  requirements are unchanged.
- `SplitSections()` check plots now match the installed Seurat's
  `ImageDimPlot()` orientation. Seurat 6 draws FOVs with x horizontal and y
  increasing downward (Seurat 5 drew y horizontally), so a row of sections
  along y now reads top to bottom. Stored coordinates and labels are
  unchanged.
- `SplitSections()` gains `axis = c("auto", "y", "x")`. Labels are ordered,
  and touching sections split, along the row axis; `"auto"` uses each FOV's
  longer axis. Slides laid out along y give the same results as before;
  set `axis = "y"` to force the old behaviour for FOVs wider in x.
- Seurat 6 no longer installs several packages its functions use. Added to
  Suggests and checked up front with a clear error: `fitdistrplus`
  (`DemultiplexHashtags(method = "htodemux")`), `spatstat.explore` and
  `spatstat.geom` (`SpatialAutocorrelation(selection.method =
  "markvariogram")`), and `lmtest` (mentioned for `test.use = "LR"`).

---

# SingleCellTools 2.8

Six commits since v2.7; 42 files, +4,040 / −250.

This release is mostly correctness work. Several long-standing bugs were
found by running tests that had been silently skipping for months — four of
them were only reachable once a blanket `skip_if()` was narrowed. One
affects the validity of previously generated results and needs action.

---

## ⚠️ Action required: re-run doublet calling

`calldoublet()` computed the expected doublet count as:

```r
nExp.poi <- round(optimal.pk * nrow(obj@meta.data))
```

`pK` is DoubletFinder's pANN **neighborhood size**, chosen from the data by
`find.pK()`. It is not a doublet rate and carries no information about how
many multiplets a run produced. Using it there made each sample's assumed
doublet rate an artifact of where its own BCmvn curve happened to peak.

Measured across one 8-sample experiment, the called-doublet rate ranged from
**0.4% to 18.4%**, rank-ordered by fitted pK rather than by anything
biological:

| | PN2 | PN1 | PBS2 | Alt1 | Alt2 | Alt3 | PN3 | PBS1 |
|---|---|---|---|---|---|---|---|---|
| fitted pK | .005 | .01 | .01 | .02 | .05 | .1 | .24 | .24 |
| % called doublet | 0.4 | 0.8 | 0.6 | 1.1 | 3.7 | 7.1 | 16.2 | 18.4 |

**Any object built with v2.7 or earlier carries doublet calls made this way**,
as does anything filtered on them. Re-run `calldoublet()` (or
`CreateRNAObjects(run_doublet_finder = TRUE)`) with an explicit
`doublet_rate`.

`doublet_rate` (default `0.075`) is now an argument: the assumed doublet
*formation* rate given how many cells were loaded. Scale it to your recovery
— for 10X Chromium roughly 0.8% per 1,000 cells recovered — rather than
accepting the default:

```r
objs <- CreateRNAObjects(dirs, doublet_rate = 0.03)   # ~4,000 cells recovered

objs <- Map(function(o, r) calldoublet(o, doublet_rate = r),
            objs, c(Alt1 = 0.035, Alt2 = 0.05, PBS1 = 0.04))
```

---

## Breaking changes

- **`calldoublet()` gained `doublet_rate`** and no longer derives `nExp` from
  `pK`. See above.
- **DoubletFinder's `pANN_<pN>_<pK>_<nExp>` column is renamed to
  `doublet_pANN`.** The old name embedded per-sample fitted values, so every
  object in a list carried a differently-named column — which broke any
  function that stacks metadata across samples. Code referencing the old
  names must be updated. The classification column is now selected by
  `grep("^DF.classifications")` rather than by position.
- **`assign_cell_cycle_phase()`'s G1 boundary is now `<=`, not `<`.** Phase
  calls will change on sparse data. See Bug fixes.
- **`ClusterR` moved from Imports to Suggests.** Only
  `BuildMultipleNicheAssays()` used it; that function now checks for it and
  fails fast with a clear message. Users who need niche clustering must
  install it explicitly.

## Installation

- **`DESCRIPTION` gained `Remotes:` entries for `DoubletFinder` and
  `liana`.** Both are `Imports` and neither is on CRAN or Bioconductor, so
  dependency resolution could not find them — breaking
  `devtools::install_github()`, `R CMD check`, and `build_vignettes()` for
  anyone who didn't already have them installed. `Remotes:` previously
  covered only the GitHub packages in `Suggests`.

## New features

- **`CombineParseRounds()` / `CombineCellRangerRounds()`** — combine two
  sequencing rounds of the *same* library by cell barcode, over a shared
  union/reindex/sum core. Barcodes in both rounds have counts summed; genes
  are unioned. Output is written in each platform's native format, ready to
  feed straight back into `MakeParseObj()` / `CreateRNAObjects()`.

  Note the documented caveat: summing two independently UMI-deduplicated
  matrices double-counts any molecule sequenced in both rounds. If you still
  have the FASTQs, `cellranger count --fastqs=/round1,/round2` (or
  concatenating and re-running `split-pipe`) is exact and preferable.

- **`TopMarkerPlot()`** — one call from a clustered object to a labeled marker
  panel: `FindAllMarkers()`, top *n* per cluster, then `MarkerPlot()`, so
  styling and auto-sizing match every other marker figure. Pass an existing
  markers table to skip the slow step, or `group_by` a metadata column to
  label by cell type. Genes topping two clusters are assigned to their
  best-scoring one; numeric cluster IDs are zero-padded past 9 so
  `MarkerPlot()`'s alphabetical group ordering matches numeric order.

- **`assign_cell_cycle_phase()` now works with no gene lists.** Defaults to
  `Seurat::cc.genes.updated.2019`, and matches symbols to the object's
  features case-insensitively — so human (`MCM5`) and mouse (`Mcm5`) both
  work with no `species` argument and no ortholog table to maintain. Verified
  against a 24,593-row human/mouse ortholog map: all 97 cell-cycle genes
  agree exactly, with no one-to-many ambiguity. Also gained an `assay`
  argument and a phase-count summary.

- **`MergeSeurat()` gained `marker_n`** (default 10) and now draws
  `marker_plot.pdf` through `TopMarkerPlot()`, so it gets right-edge cluster
  labels and the same content-aware sizing instead of a fixed 10×10 inch page.

- **`QCComparePlots()` gained `counts_size`** for the retention annotations.

- **`CreateRNAObjects()` gained `doublet_rate`**, `doublet_pk_sweep_max_cells`
  and `doublet_sweep_cores` passthroughs, plus an oversubscription guard that
  errors when `workers * doublet_sweep_cores` exceeds the core count.

## Bug fixes

### `calldoublet()`

- **Layer stripping was a silent no-op on Seurat v5.**
  `obj[["RNA"]][["data"]] <- NULL` neither errors nor removes anything on an
  `Assay5`, so every returned object still carried its `data` and
  `scale.data` layers despite the documentation promising otherwise. Now uses
  `LayerData()<-` and matches v5 split variants (`data.1`, `scale.data.2`).
  On a small test object this is a 56% size reduction; on real samples those
  dense layers dwarf the sparse counts they sit beside.
- **`min(co1, co2)` returned `NA` whenever either PC-selection heuristic came
  up empty**, aborting the function even when the other had found a perfectly
  usable cutoff. Now falls back to whichever succeeded, erroring only when
  both fail.
- **A degenerate pANN distribution surfaced as
  `missing value where TRUE/FALSE needed`** from deep inside
  `KernSmooth::bkde`, naming neither DoubletFinder nor the sample. Now
  translated into an explanation with a suggested fix.

### `QCComparePlots()`

- **Failed with `names do not match previous names`** when stacking a list of
  objects whose metadata carried per-sample column names (most often the
  `pANN_*` column above). List elements are now stacked on their common
  columns, with one warning naming what was dropped.
- **Retention annotations were clipped at the panel edge.** The label is text
  drawn in absolute units, so the y scale never expanded to fit it. Fixed
  with scale expansion sized to the label's line count plus `clip = "off"`;
  labels are also stacked over three lines so they stop colliding at 8+
  samples.

### `ApplyQCFilters()`

- **A `(sample, metric)` row with `suggest_lo == suggest_hi` kept only cells
  matching that exact value.** This arises whenever a metric is constant or
  near-constant across a sample, making the suggested quantiles coincide — so
  the samples needing filtering least were the ones being gutted. Degenerate
  rows are now skipped for that sample only, leaving other metrics in force.
- **A missing bound poisoned the mask.** `v >= NA` is `NA`, so `keep` carried
  `NA`s, `sum(keep)` became `NA`, and `cells[keep]` produced `NA` cell names
  that went on to `subset()`. Now skipped.
- **Inverted bounds (`lo > hi`)** would keep zero cells; now skipped with a
  warning, since it means the cutoffs table itself is malformed.

### `assign_cell_cycle_phase()`

- **No cell was ever called G1 on sparse data.** UCell returns exactly `0`
  for a cell expressing none of a signature's genes; on shallow data that is
  a large share of cells, often enough that the median — the default cutoff —
  is itself `0`. With the strict `score < threshold` test, `0 < 0` is never
  true, so every all-zero cell fell through both comparisons to `NA`. On a
  60%-zero sample that meant **0 G1 cells and 60% NA**, where the answer
  should be 60% G1. The boundary is now `<=`.
- **Re-running scored off stale columns.** The score-column `grep` matched
  both the previous run's columns and the fresh ones, and silently used the
  first. Prior columns are now cleared, making re-runs idempotent.
- Added a `requireNamespace("UCell")` guard.

### `PlotFeatureDensity()`

- **The joint panel was wrong, not just noisy.** Per-feature density grids are
  trimmed to different lengths before being multiplied, so R recycled and
  paired unrelated grid points. The product is now computed on the untrimmed
  grid and thresholded afterwards.

### `PseudobulkDE()`

- **`sample_col = "orig.ident"` was silently overwritten.**
  `AggregateExpression(return.seurat = TRUE)` rebuilds via
  `CreateSeuratObject()`, which always repopulates `orig.ident` with the new
  object's colnames. Since `orig.ident` is Seurat's own default sample column,
  this was the single most likely value a caller would pass. Aggregation now
  goes through guaranteed-safe temporary columns.
- **One-vs-rest designs produced duplicate colnames** whenever a sample
  contributed to both condition arms — previously masked by the `orig.ident`
  bug, which made colnames unique for the wrong reason. Colliding entries are
  disambiguated as `<sample>_<condition>`; `coldata$sample` still carries the
  undecorated label.

### `MergeSeurat()`

- `marker_plot.pdf` was a fixed 10×10 inches regardless of marker count — up
  to 100 gene labels in 10 inches. Now sized to content via `TopMarkerPlot()`,
  and skipped cleanly (rather than aborting the whole function at its last
  step) when no gene survives filtering.

### combine-rounds core

Four bugs in the shared core, all found by tests written before the code was
ever executed:

- Metadata columns present only in round 2 were overwritten with `NA` on every
  shared barcode.
- Seurat's `nCount_RNA` / `nFeature_RNA` survived as stale values, because the
  count-derived blocklist matched `"nCount"` exactly rather than as a prefix.
- Factor columns whose level sets differed between rounds aborted the combine.
- Round-2-only gene rows were filled by position, silently transposing values
  when the two rounds' gene tables had columns in a different order.

## Documentation

- **New QC vignette** — `vignette("SingleCellTools_QC_vignette")`. Part one is
  single-cell (report → edit cutoffs → apply → verify, doublets, batch
  effects, cell cycle); part two is spatial (object inspection, edge and hole
  detection, spatial concordance, image-safe subsetting).
- **The main vignette is now a real package vignette** — converted from a
  root-level `.md` to `vignettes/SingleCellTools_vignette.Rmd`, discoverable
  via `vignette()` / `browseVignettes()`. Added coverage for
  `PlotQCMetrics()`, `GetHiresVisiumImage()`, `combine_fovs()` and
  `SetImageBoundary()`, which had no worked example anywhere.
- **README dependency table rebuilt** against DESCRIPTION's actual
  Imports/Suggests split — DESeq2, SummarizedExperiment, edgeR, speckle,
  liana and OmnipathR are hard Imports, not the optional Suggests previously
  documented. New rows for `TopMarkerPlot()`, `CombineParseRounds()`,
  `CombineCellRangerRounds()`, and updated entries for `MergeSeurat()`,
  `calldoublet()` and `assign_cell_cycle_phase()`.

## Testing

- **Narrowed the blanket `skip_if(inherits(result, "error"))` guards.** These
  turned any regression into a silent green run; four of the bugs above were
  hiding behind one of them. Skips are now conditioned on the specific
  environmental cause they were meant to cover.
- **`calldoublet()`'s smoke test now actually runs.** Its fixture was uniform
  Poisson noise, which produces a flat PC stdev curve, so the PC-selection
  heuristics found nothing and the test skipped every time. It now uses a
  fixture with real per-cluster structure, verified across all 159 (pN, pK)
  grid points `paramSweep()` visits.
- **Test fixtures build sparse matrices** rather than handing dense ones to
  `CreateSeuratObject()`. Nearly every test in the suite builds a fixture, so
  the resulting `Data is of class matrix. Coercing to dgCMatrix.` warnings
  accounted for the large majority of a full run's output — enough to bury
  the real ones.
- Regression tests added for every fix above.
