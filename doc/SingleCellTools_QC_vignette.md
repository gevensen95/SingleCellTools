Quality Control with SingleCellTools
================

**Package:** `SingleCellTools`  
**Author:** K. Garrett Evensen, PhD — Bioinformatics Analyst II, The
Salk Institute  
**Version:** 2.8  
**Source:**
[github.com/gevensen95/SingleCellTools](https://github.com/gevensen95/SingleCellTools)

------------------------------------------------------------------------

## Table of Contents

**Part I — Single-cell QC**

1.  [How this package thinks about
    QC](#1-how-this-package-thinks-about-qc)
2.  [Look before you filter](#2-look-before-you-filter)
    - 2.1 [`PlotQCMetrics()` — the 30-second
      look](#21-plotqcmetrics--the-30-second-look)
    - 2.2 [`AddQCMetrics()` — compute the metrics
      first](#22-addqcmetrics--compute-the-metrics-first)
    - 2.3 [`GenerateQCReport()` — the real
      report](#23-generateqcreport--the-real-report)
3.  [Choosing cutoffs](#3-choosing-cutoffs)
4.  [`ApplyQCFilters()` — applying
    them](#4-applyqcfilters--applying-them)
5.  [`QCComparePlots()` — did the filter do what you
    meant?](#5-qccompareplots--did-the-filter-do-what-you-meant)
6.  [Doublets — `calldoublet()`](#6-doublets--calldoublet)
7.  [Batch effects — `BatchEffectQC()`](#7-batch-effects--batcheffectqc)
8.  [Cell cycle —
    `assign_cell_cycle_phase()`](#8-cell-cycle--assign_cell_cycle_phase)
9.  [Structural sanity checks](#9-structural-sanity-checks)

**Part II — Spatial QC**

10. [What changes when the data has
    coordinates](#10-what-changes-when-the-data-has-coordinates)
11. [Inspecting a spatial object](#11-inspecting-a-spatial-object)
12. [Metric-based QC still applies](#12-metric-based-qc-still-applies)
13. [Spatial artifacts](#13-spatial-artifacts)
    - 13.1 [Visium edge spots —
      `EdgeDetectionVisium()`](#131-visium-edge-spots--edgedetectionvisium)
    - 13.2 [Imaging-platform FOV edges —
      `detect_fov_edges()`](#132-imaging-platform-fov-edges--detect_fov_edges)
    - 13.3 [Tissue holes —
      `detect_tissue_holes()`](#133-tissue-holes--detect_tissue_holes)
    - 13.4 [Tissue folds —
      `detect_tissue_folds()`](#134-tissue-folds--detect_tissue_folds)
14. [Is the annotation spatially coherent? —
    `SpatialConcordance()`](#14-is-the-annotation-spatially-coherent--spatialconcordance)
15. [Subsetting without corrupting
    images](#15-subsetting-without-corrupting-images)
16. [A spatial QC recipe](#16-a-spatial-qc-recipe)

------------------------------------------------------------------------

# Part I — Single-cell QC

## 1. How this package thinks about QC

QC here is four separable questions, and it helps to keep them apart
because they fail differently:

| Question | Tool |
|----|----|
| Are these barcodes cells? | `GenerateQCReport()` → `ApplyQCFilters()` |
| Are they *single* cells? | `calldoublet()` |
| Is variation between samples technical? | `BatchEffectQC()` |
| Is variation within a sample a confounder? | `assign_cell_cycle_phase()` |

The metric-based path is deliberately **two-step**: a report that
*suggests* cutoffs and writes them to a CSV, then a separate call that
*applies* them. The point is that the CSV is editable. You are expected
to look at the report, disagree with some of its suggestions, change
those numbers, and keep the file as the record of what you actually did.

``` r
library(SingleCellTools)
library(Seurat)

# objs is a named list of Seurat objects, one per sample
objs <- CreateRNAObjects(data_dirs, run_doublet_finder = TRUE)
```

## 2. Look before you filter

### 2.1 `PlotQCMetrics()` — the 30-second look

Violin panels of whatever QC columns exist, split by a grouping
variable. Use it to decide whether anything is obviously wrong before
investing in the full report.

``` r
PlotQCMetrics(obj, group.by = "orig.ident")

# Restrict to specific metrics, control the grid
PlotQCMetrics(obj,
              group.by = "sample",
              qc_cols  = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
              ncol     = 3)
```

### 2.2 `AddQCMetrics()` — compute the metrics first

Optional, but it changes what you can do with the report’s output. The
report derives several per-cell metrics while it renders —
`log10GenesPerUMI`, `pct_counts_in_top_N`, `percent.blank`,
`transcripts_per_volume`, `neighbor_distance` — and writes suggested
cutoffs for all of them into the sidecar CSV. Until now it never wrote
the *columns* back onto the object, so `ApplyQCFilters()` reached them
and said `metric 'percent.blank' not in metadata; skipping`. Running
this first puts the columns in `meta.data`, and those cutoffs become
ones you can actually apply.

``` r
objs <- AddQCMetrics(objs)                        # autodetects
objs <- AddQCMetrics(objs, platform = "snRNA")    # or say what it is
```

Detection reads the data, not the assay name: an assay called `"RNA"` on
a Xenium object is still recognised as a segmented spatial panel,
because blank probes are found by a regex over feature names and the
geometry from the coordinates. `platform` is for what detection
genuinely can’t settle:

- **Nuclei vs whole cells.** Nothing in the data distinguishes them, and
  it changes how you read `percent.mt` — a nuclei prep should be near
  zero, so a high value means cytoplasmic carryover, not dying cells.
- **A panel whose control probes were already stripped**, which then
  looks like a very small whole-transcriptome experiment.
- **Grid vs segmented geometry** when no volume column survived.

**On a targeted panel, two of these metrics largely restate sequencing
depth.** `nFeature` is capped by the panel while `nCount` isn’t, so
`log10GenesPerUMI` falls as depth rises, and twenty genes hold a large
share of a hundred counts almost by construction. Across 36 MERSCOPE
sections both tracked `transcripts_per_volume` closely (Spearman −0.91
and −0.67) while `neighbor_distance` did not (−0.07). Read as
independent signals they make one shallow section look like three
separate problems — in the triage list, and again in the joint-survival
counts. Prefer `nCount` for depth-based filtering and treat the other
two as context; `AddQCMetrics()` says so when it detects a panel.

**If your slides carry several sections each, pass `section_col`.** One
image is not always one piece of tissue — a Vizgen slide with five
serial sections is one image holding five — and `neighbor_distance` has
to know where one piece ends, or a cell at a section edge finds a
neighbour in the next section and reads as interior. The default
`"section_id"` is what `SplitSections()` writes, so this usually just
works; the function reports the grouping either way. Nothing else is
affected, so splitting the object by section changes no other metric.

`GenerateQCReport()` takes the same argument and uses it for a second
purpose: naming the sections on the spatial maps. Those maps facet by
image, so a slide carrying five sections is one panel with five
anonymous pieces of tissue — and a fold or a dim quadrant you can see in
the figure cannot be matched to its row in the tables above it. With
`section_col` set, each piece gets a small tag above it showing the part
of its name the panel title doesn’t already say (`M303agedfemale1_sec3`
inside the `M303agedfemale1` panel reads `sec3`). Panels holding a
single section are left alone, so one-section-per-image platforms look
exactly as before.

It also picks the mitochondrial pattern that matches your features. The
loaders default to `"^mt-"` — lowercase, mouse — and
`PercentageFeatureSet()` is case-sensitive, so **human data run through
that default gets `percent.mt` of exactly zero for every cell,
silently.** `AddQCMetrics()` detects the naming, says which pattern it
used, and skips the metric entirely (rather than writing zeros) when
there are no mitochondrial genes to measure. Re-running is safe:
existing columns are left alone unless `overwrite = TRUE`.

### 2.3 `GenerateQCReport()` — the real report

Renders a standalone HTML report and, crucially, writes a **sidecar
CSV** of suggested per-sample, per-metric cutoffs next to it
(`<report>_cutoffs.csv`). That CSV is the input to `ApplyQCFilters()`.

``` r
GenerateQCReport(objs,
                 output_file = "qc/qc_report.html",
                 title       = "Experiment 1 QC",
                 sample_col  = "orig.ident")
```

Arguments worth knowing:

``` r
GenerateQCReport(
  objs,
  output_file      = "qc/qc_report.html",
  metadata_cols    = c("nFeature_RNA", "nCount_RNA",
                       "percent.mt", "percent.rb", "percent.hb"),
  mad_multiplier   = 3,      # width of the suggested interval, in MADs
  log_skewed       = TRUE,   # log-scale metrics whose skew exceeds...
  log_threshold    = 10,     # ...this
  complexity_score = TRUE,   # genes-per-UMI, catches low-complexity barcodes
  doublet_col      = "doublet_finder"
)
```

`mad_multiplier` is the main dial. Cutoffs are median ± *k*·MAD per
sample per metric, so lowering it filters harder. MAD is used rather
than SD because the outliers you are trying to exclude would otherwise
inflate the very statistic defining the threshold.

**Start at the Triage section, not the violins.** With more than a
handful of samples, scrolling violins is not a review. Triage lists only
the samples whose own median sits far from the cohort’s — more than
`mad_multiplier` MADs of the *across-sample* spread, and at least 5% off
the cohort median — so it is the short list to go and look at. An empty
list is the good outcome, and a listed sample is a question rather than
a verdict: a real biological difference between groups lands there too.
It needs at least four samples to have a cohort to compare against.

The report also derives several per-cell metrics you didn’t ask for,
which appear in the violins, densities and cutoff table alongside the
ones you did:

- `log10GenesPerUMI` — genes per UMI, the classic low-complexity
  signature.
- `pct_counts_in_top_N` — share of a cell’s counts in its own top N
  genes (N follows `top_n_genes`). Catches what the complexity score
  misses: that score is a ratio of totals and stays respectable for a
  cell with many genes detected at one count each.
- `percent.blank`, `transcripts_per_volume`, `neighbor_distance` —
  spatial only, see §12.

None of these need an argument; they appear when the data supports them.

## 3. Choosing cutoffs

Open the HTML, then open the CSV. It has one row per (sample, metric):

    sample,metric,suggest_lo,suggest_hi,median,mad,usable,pct_pass
    Alt1,nFeature_RNA,214,3180,641,489,TRUE,0.94
    Alt1,percent.mt,0,8.7,1.2,2.1,TRUE,0.96
    ...

Edit `suggest_lo` / `suggest_hi` freely — extra columns are ignored by
the filter and passed through.

**Read `pct_pass` as a per-metric number, not a cell count.** It is the
share surviving *that one metric*, and nobody filters one metric at a
time: two metrics each keeping 95% of cells keep somewhere between 90%
and 95% jointly, depending on how far their tails overlap. The “Cells
surviving all cutoffs” subsection in the report gives the real number —
the one `ApplyQCFilters()` will produce — and “Which metric is doing the
cutting” says where it went. In that second table, `n_only_this` is the
column that decides anything: a metric failing many cells but almost
none *on its own* is overlapping with another metric, so relaxing it
would get nearly nothing back. A metric with a large `n_only_this` is
the one actually setting your cell count, and is where to spend your
judgement.

Some judgement:

- **`percent.mt` deserves a hard ceiling, not a MAD interval.** If a
  sample is uniformly high-mitochondrial, its median is high and
  MAD-based cutoffs will happily keep dying cells. Set an absolute value
  you’re willing to defend.
- **A lower bound on `nCount_RNA` is doing cell-calling**, which the
  upstream pipeline already did. Be deliberate about overruling it.
- **Degenerate rows are skipped, not applied.** If a metric is constant
  across a sample its suggested quantiles coincide, and
  `suggest_lo == suggest_hi` would keep only cells matching that exact
  value. `ApplyQCFilters()` detects that (and missing or inverted
  bounds) and skips *that metric for that sample*, leaving the others in
  force. The report marks these with `usable = FALSE` so you can see
  them before you run the filter rather than from a message afterwards.
  It usually means the metric is uninformative for that sample.
- **A one-sided row is not degenerate.** With
  `atac_aware_cutoffs = TRUE`, `TSS.enrichment` and `pct_reads_in_peaks`
  come back with `suggest_hi = Inf`, and `nucleosome_signal` /
  `blacklist_ratio` with `suggest_lo = 0`. Those still filter, on the
  bound that remains.

## 4. `ApplyQCFilters()` — applying them

``` r
objs_filt <- ApplyQCFilters(objs, cutoffs = "qc/qc_report_cutoffs.csv")
```

Point it at the `.html` and it finds the sidecar CSV itself. Pass a data
frame instead if you built cutoffs programmatically.

``` r
res <- ApplyQCFilters(
  objs,
  cutoffs         = "qc/qc_report.html",   # sidecar resolved automatically
  metrics         = c("nFeature_RNA", "percent.mt"),  # subset of the table
  override        = list(percent.mt = c(0, 5)),       # beats the table
  filter_doublets = TRUE,
  return_report   = TRUE
)

res$obj        # filtered objects
res$report     # per-sample, per-metric retention
res$cutoffs    # what was actually applied
```

`return_report = TRUE` is worth making a habit. `res$report` gives
`n_before` / `n_after` / `pct_kept` per metric, which is how you notice
that one metric is doing all the filtering.

A single object with multiple samples in one column works too:

``` r
ApplyQCFilters(merged, cutoffs = cut_df, sample_col = "sample")
```

## 5. `QCComparePlots()` — did the filter do what you meant?

Pre/post violins per sample with retention annotated.

``` r
p <- QCComparePlots(objs, objs_filt)
p <- QCComparePlots(objs, objs_filt, metrics = c("nCount_RNA", "percent.mt"))
```

Read it for **shape**, not just counts. A filter that removed a tail is
doing its job; one that shifted the whole distribution removed a cell
population.

Two practical notes:

- Objects in a list may carry per-sample metadata column *names* — most
  often DoubletFinder’s `pANN_<pN>_<pK>_<nExp>`, whose values differ per
  sample. Columns not shared by every object are dropped with a warning,
  which is expected and harmless.
- `counts_size` shrinks the retention labels if they crowd each other on
  a panel with many samples.

## 6. Doublets — `calldoublet()`

A DoubletFinder wrapper. Adds `doublet_finder` (`"Singlet"`/`"Doublet"`)
and `doublet_pANN` (the raw score), and strips its own intermediates on
the way out.

``` r
obj <- calldoublet(obj, samplenameIndex = 1)

# usually run through the loader instead
objs <- CreateRNAObjects(data_dirs,
                         run_doublet_finder = TRUE,
                         doublet_rate       = 0.075)
```

**`doublet_rate` is the argument that matters.** It is the assumed
doublet *formation* rate — the fraction of barcodes expected to be
multiplets given how many cells were loaded — and it sets how many
doublets the classifier looks for. It is deliberately **not** `pK`,
which is the pANN neighborhood size chosen from the data and carries no
information about doublet abundance.

Scale it to your recovery rather than accepting the default. For 10X
Chromium the rate runs at roughly 0.8% per 1,000 cells recovered:

``` r
# ~4,000 cells recovered -> ~3%
objs <- CreateRNAObjects(data_dirs, doublet_rate = 0.03)

# per-sample rates, if recovery varies a lot
objs <- Map(function(o, r) calldoublet(o, doublet_rate = r),
            objs, c(Alt1 = 0.035, Alt2 = 0.05, PBS1 = 0.04))
```

Speed knobs, since the pK sweep dominates the runtime:

``` r
calldoublet(obj,
            pk_sweep_max_cells = 4000,  # estimate pK on a subsample
            sweep_cores        = 1)     # paramSweep's own parallelism
```

Raising `sweep_cores` above 1 while `CreateRNAObjects(workers = n)` is
also parallelizing oversubscribes the CPU; the loader errors up front if
`workers * doublet_sweep_cores` exceeds the core count.

Doublet filtering happens inside `ApplyQCFilters()`
(`filter_doublets = TRUE`) rather than at call time, so labels survive
for review.

## 7. Batch effects — `BatchEffectQC()`

Quantifies how mixed your batches are in a reduction, so “did
integration work” stops being a matter of squinting at a UMAP.

``` r
pre  <- BatchEffectQC(merged, reduction = "pca",     batch_col = "sample")
post <- BatchEffectQC(merged, reduction = "harmony", batch_col = "sample")

pre$summary
post$summary
```

Run it **before and after** integration. The absolute number means
little; the change means everything. With `celltype_col` set you also
get `per_cluster`, which is where over-integration shows up — a cluster
that mixed *too* well may have had a real biological difference erased.

``` r
BatchEffectQC(merged, reduction = "harmony",
              batch_col = "sample", celltype_col = "celltype")
```

## 8. Cell cycle — `assign_cell_cycle_phase()`

UCell-based scoring, then a per-cell phase call. Works on human or mouse
with no species argument — gene symbols are matched to the object’s
features case-insensitively, and the defaults come from
`Seurat::cc.genes.updated.2019`.

``` r
obj <- assign_cell_cycle_phase(obj)
table(obj$Phase)
```

**Read `threshold_quantile` carefully.** A cell is G1 when *both* scores
are at or below their quantile cutoffs, so the default `0.5` calls
roughly 60% of cells “cycling” **on any dataset**, quiescent or not. It
is a within-dataset rank, not an absolute call.

Calibrate it against canonical markers rather than trusting the default:

``` r
mk  <- intersect(c("Mki67", "Top2a", "Ccnb1", "Birc5"), rownames(obj))
det <- Matrix::colSums(LayerData(obj, layer = "counts")[mk, , drop = FALSE] > 0)

for (q in c(0.5, 0.75, 0.9, 0.95)) {
  p <- assign_cell_cycle_phase(obj, threshold_quantile = q)$Phase
  cat(sprintf("q=%.2f  cycling=%5.1f%%  marker+ among cycling=%5.1f%%\n",
              q, 100 * mean(p != "G1"), 100 * mean(det[p != "G1"] > 0)))
}
```

If precision barely improves as you tighten while recall collapses, the
score is only weakly discriminative at your depth — in which case
**don’t discretize**. Regress on the continuous scores instead of the
`Phase` factor:

``` r
obj <- SCTransform(obj, vars.to.regress =
  c("signature_1_S.Score_UCell", "signature_1_G2M.Score_UCell"))
```

## 9. Structural sanity checks

Cheap, and they catch problems that look like biology later.

``` r
# Duplicate gene symbols across a list of objects
check_duplicate_genes(objs)

# Gene ID type (symbol vs Ensembl vs Entrez) -- catches a mismatched reference
check_gene_ids_across_objects(objs)

# Per-cluster summary: sizes, QC metrics, sample composition
CellSuiteSummary(merged, cluster_col = "seurat_clusters", sample_col = "sample")
```

`CellSuiteSummary()` is the fastest way to spot a cluster that is one
sample’s worth of low-quality cells wearing a cluster label.

------------------------------------------------------------------------

# Part II — Spatial QC

## 10. What changes when the data has coordinates

Everything in Part I still applies — a low-count spot is still a
low-count spot. Spatial adds three things it cannot see:

1.  **Position-dependent artifacts.** Tissue edges, FOV boundaries and
    holes produce systematically odd measurements that no per-cell
    metric flags.
2.  **Images that must stay consistent with the cells.** Subsetting a
    spatial object with plain `subset()` can leave `@images` referencing
    cells that no longer exist.
3.  **A spatial coherence question.** Is an annotation spatially
    structured, or scattered like noise?

## 11. Inspecting a spatial object

`SpatialObjectInfo()` returns one row per image — class, cell count,
whether an actual image is attached or only coordinates. Run it first;
most spatial confusion is really confusion about what `@images`
contains.

``` r
vis <- CreateVisiumObjects(data_dirs, file_type = "h5")
SpatialObjectInfo(vis)
```

Coordinates for every image in one data frame, optionally joined to
metadata:

``` r
coords <- get_all_coords(obj, meta_cols = c("seurat_clusters", "nCount_Spatial"))
head(coords)
```

That data frame is the escape hatch — anything the plotting helpers
don’t cover, you can do in `ggplot2` directly from it.

## 12. Metric-based QC still applies

The same report/filter/compare loop works; only the metric names change.

``` r
GenerateQCReport(vis,
                 output_file      = "qc/visium_qc.html",
                 metadata_cols    = c("nFeature_Spatial", "nCount_Spatial",
                                      "percent.mt"),
                 spatial_metrics  = c("nFeature_Spatial", "nCount_Spatial"),
                 spatial_max_cols = 3)

vis_filt <- ApplyQCFilters(vis, cutoffs = "qc/visium_qc_cutoffs.csv")
QCComparePlots(vis, vis_filt,
               metrics = c("nCount_Spatial", "nFeature_Spatial"))
```

`QCComparePlots()` already log-scales `nCount_Spatial` /
`nFeature_Spatial` by default. `spatial_max_cols` controls the report’s
spatial panel grid.

`spatial_metrics` chooses which metrics get a spatial map — one per
metric, each under its own subheading, defaulting to the resolved
`nFeature*` and `nCount*` columns. Each map is a full per-cell scatter
over every FOV, so this is also the lever when a spatial report grows
too large to email. Each map is followed by a **binned** version (median
per tile): once a section holds tens of thousands of cells every point
is sub-pixel, and the per-cell map hides exactly the stripe and block
artifacts that follow the imaging fields. The report also gains a
**QC-failed cells** section showing where the cells outside the
suggested cutoffs sit — failures clustered at a section edge, a fold or
one region mean the cutoffs are catching an artifact rather than bad
cells.

Below the binned maps, a **tile uniformity** table turns those same tile
medians into numbers: spread as inter-quartile range over the median (so
sections of different depth stay comparable) and the share of tiles
below half the section’s own median. A dim quadrant or a dropped imaging
field is then a figure you can sort on rather than something to spot by
eye in a wash of sub-pixel points.

Three per-cell metrics appear automatically on spatial data, and ride
through the violins and cutoff table like any other:

- **`percent.blank`** — share of a cell’s counts from negative-control
  probes (MERFISH `Blank-*`, Xenium `NegControlProbe_*`). Note that
  nothing in this package strips those probes, so if they’re still in
  the matrix they are also inflating `nCount` and riding through
  normalization and clustering. The report says so when it finds them.
- **`transcripts_per_volume`** — `nCount` over segmented cell volume,
  which separates a genuinely small cell from a large badly imaged one.
  It does *not* catch segmentation merges: a cell merged with its
  neighbour has roughly double of both and the ratio looks normal. The
  nCount-vs-volume scatter is what shows those.
- **`neighbor_distance`** — distance to each cell’s 6th-nearest
  neighbour, per image. Implausibly small spacing is over-segmentation
  (one nucleus split into several “cells”, which then share one
  nucleus’s transcripts); large spacing is a tear, a fold edge or
  detached tissue. Neither tail is visible in any count-based metric.
  The units are the coordinates’ own — microns on Xenium/MERSCOPE,
  pixels on Visium — so compare across samples rather than reading
  absolute values. Pass it to `spatial_metrics` to get a map of it. **On
  Visium and Visium HD this metric has no usable cutoff** — spots and
  bins sit on a fixed lattice, so every interior spot has the same
  neighbour distance by construction (on an 8µm HD grid, 99% of bins
  land on exactly `8 * sqrt(2)`), the MAD is zero, and `usable` is
  `FALSE`. The report detects the lattice from the coordinates and
  explains it in a note under QC distributions, so you don’t have to
  work out why the violin is flat. Use the edge and hole sections there
  instead; the metric is doing real work only on segmentation-based
  platforms.

For panel-based platforms there is also a **Negative-control probes**
section, which asks the question `percent.blank` can’t: not how much
noise there is, but whether your panel is above it. Any gene whose mean
counts per cell fall below the 95th percentile of the blank probes’ own
is not distinguishable from a negative control in that section — and
will still be normalized, scaled and clustered on unless you drop it.

One judgement call specific to spatial: a low-count spot at the tissue
edge is usually an artifact, while a low-count spot in the middle of
dense tissue may be a genuinely small or quiescent cell type. Filtering
on counts alone treats them identically, which is the argument for the
next section.

## 13. Spatial artifacts

### 13.1 Visium edge spots — `EdgeDetectionVisium()`

Flags spots at the tissue border, where partial coverage depresses
counts. Note it returns a **data frame**, not a modified object — join
it back yourself.

``` r
edges <- EdgeDetectionVisium(seurat.obj = vis[[1]],
                             search     = "radius",
                             radius_factor = 1.5)
head(edges)   # barcode, coordinates, Filter, Filter2, Filter3, Filter4
```

The four `Filter*` columns are increasingly aggressive definitions of
“edge” (`"Keep"` / `"Filter"`), so you can pick a stringency rather than
accept one:

``` r
vis[[1]]$edge <- edges$Filter2[match(colnames(vis[[1]]), edges$barcode)]
vis_core <- SubsetSpatial(vis[[1]], subset = edge == "Keep")
```

Neighbor search is either `"radius"` (spots within `radius_factor` × the
inferred spot spacing) or a fixed `neighbors` count. Radius is the safer
default on tissue with variable spot density.

### 13.2 Imaging-platform FOV edges — `detect_fov_edges()`

For Xenium/CosMx/MERFISH, where the artifact is the *imaging field*
boundary rather than the tissue border. Returns the object with an
integer `edge_layer` column: how many erosion passes in a cell sits.

``` r
obj <- detect_fov_edges(obj, method = "bbox", n_iterations = 2)
table(obj$edge_layer)

# drop the outermost layer only
obj_core <- SubsetSpatial(obj, subset = edge_layer > 1)
```

`method = "bbox"` peels from the FOV bounding box and suits rectangular
FOVs. `"angular"` flags cells whose neighbors span less than
`gap_threshold` radians — cells on any boundary, including irregular
tissue edges. Use `"angular"` when FOVs are not rectangular or have been
stitched.

### 13.3 Tissue holes — `detect_tissue_holes()`

Finds interior voids — tears, folds, vessel lumens — which read as
low-density regions rather than low-count cells.

``` r
obj <- detect_tissue_holes(obj, min_hole_size = 4, sensitivity = 0.75)
table(obj$hole_layer)
```

Raise `sensitivity` to flag more aggressively. `min_hole_size` guards
against calling every small gap a hole. If a marker reliably marks the
structure you *don’t* want called a hole (a lumen-lining gene, say),
`exclude_gene` keeps it out:

``` r
# One marker is often too sparse to clear the cutoff on every vessel ring;
# several are scored on their per-cell mean, which is more robust.
detect_tissue_holes(obj, exclude_gene = c("Pecam1", "Cdh5"),
                    exclude_gene_threshold = 1)
```

There is deliberately no default marker: the right gene is tissue- and
species-specific, and a wrong one silently keeps real tears while
dropping real anatomy. With `exclude_gene = NULL` every hole is treated
as a tear, so on liver, kidney or anything else with vessel or duct
lumens, set it — or those lumens cost you their border spots.

Both detectors add a label rather than removing cells, deliberately —
inspect the labels spatially before subsetting on them.

### 13.4 Tissue folds — `detect_tissue_folds()`

Where the section folded over on itself, putting two layers of tissue
where there should be one.

``` r
obj <- detect_tissue_folds(obj)                      # fold_layer + fold_ratio
obj <- detect_tissue_folds(obj, fold_ratio = 1.35)   # more sensitive
```

It works by estimating how much tissue is actually in each neighbourhood
— summed cell volume over the area it occupies, which has units of
length and is an **apparent thickness**. A fold roughly doubles it.

**It is deliberately not a density detector**, and that’s the whole
point. Density alone cannot tell a fold from genuinely dense anatomy: a
granule layer or packed grey matter is many *small* cells, so
cells-per-area is high but the tissue present is unremarkable. On
synthetic sections a planted fold reads 2.01× while a region of
identical areal density built from half-sized cells reads 1.08× and is
correctly ignored — even though a density-based detector flags it.

It also doesn’t depend on how segmentation resolves the fold, which you
can’t know in advance. Two layers segmented as separate cells: density
doubles, volume per cell normal. Segmentation merging across z: density
normal, volume doubles. Their product doubles either way.

Three things to keep in mind:

- **Segmentation platforms only.** It needs a per-cell volume, so
  Xenium, MERSCOPE and CosMx. Visium and Visium HD have fixed-size
  spots; the function errors rather than returning zeros that look like
  a clean result.
- **Every call is a candidate.** The threshold is relative to each
  section’s own median with no ground truth behind it, and a tight
  cluster of genuinely large cells will trip it. `fold_ratio` is written
  alongside the label precisely so you can map it and judge: pass it to
  `GenerateQCReport(spatial_metrics = ...)`, or plot it directly.
- **Edges read low, not high.** Near a section boundary the
  neighbourhood extends past the tissue, so apparent thickness is
  underestimated. That’s the safe direction — no false folds at edges —
  but a fold running along one is harder to see.

The report gains a **Tissue folds** section when `fold_layer` is
present, and folded spots join the edge and hole spots in the
survive-every-filter table. If your slides carry several sections each,
set `section_col` on the report call too, so the map tags each section
with its name — otherwise the fold map tells you a slide has a fold
without telling you which section it is in.

## 14. Is the annotation spatially coherent? — `SpatialConcordance()`

Tests whether cells sharing a label sit near each other more than
chance, by permutation. This is the closest thing to an objective check
that a clustering or deconvolution result is spatially real.

``` r
SpatialConcordance(obj, group.by = "seurat_clusters", k = 6, n_perm = 100)
```

One row per image, with `observed` (mean same-label neighbor fraction),
`null_mean`, `z`, `p`, `padj`.

A high `z` says the labels are spatially structured. A `z` near zero
says they’re scattered — which for a tissue-architecture cluster means
the cluster is probably technical. Run it on a shuffled label as a
negative control:

``` r
obj$shuffled <- sample(obj$seurat_clusters)
SpatialConcordance(obj, group.by = "shuffled")   # z should be ~0
```

`exclude` drops labels before scoring — useful for an “Unknown” or
low-quality class that would otherwise dominate.

## 15. Subsetting without corrupting images

**Use `SubsetSpatial()`, not `subset()`.** Plain subsetting can leave
`@images` inconsistent with the cells that remain; `SubsetSpatial()`
subsets every image alongside the expression data and drops images left
with no cells, with a message.

``` r
obj_sub <- SubsetSpatial(obj, subset = celltype == "Hepatocyte")
obj_sub <- SubsetSpatial(obj, cells = keep_barcodes)
obj_sub <- SubsetSpatial(obj, idents = c("0", "3"))
obj_sub <- SubsetSpatial(obj, features = keep_genes)   # images untouched
```

Two related helpers:

``` r
# Images named image, image.1, image.2... -> meaningful names
obj <- RenameSpatialImages(obj, group_col = "sample")
obj <- RenameSpatialImages(obj, new_names = c(image = "slice_A"))

# Shrink an object for sharing: drop images, or keep coordinates only
obj <- DropSpatialImage(obj, mode = "downgrade")   # coords stay, pixels go
obj <- DropSpatialImage(obj, mode = "remove")      # everything goes
```

`mode = "downgrade"` is usually what you want before `saveRDS()` — the
hires image is often most of the file size, and coordinates are what
analysis needs.

## 16. A spatial QC recipe

``` r
# 1. What am I holding?
vis <- CreateVisiumObjects(data_dirs, file_type = "h5")
SpatialObjectInfo(vis)
check_gene_ids_across_objects(vis)

# 2. Standard metric QC
GenerateQCReport(vis, output_file = "qc/visium_qc.html",
                 metadata_cols = c("nFeature_Spatial", "nCount_Spatial",
                                   "percent.mt"))
#    -> edit qc/visium_qc_cutoffs.csv here <-
vis_f <- ApplyQCFilters(vis, cutoffs = "qc/visium_qc_cutoffs.csv",
                        return_report = TRUE)
QCComparePlots(vis, vis_f$obj)

# 3. Spatial artifacts -- label, look, then decide
edges <- EdgeDetectionVisium(seurat.obj = vis_f$obj[[1]])
vis_f$obj[[1]]$edge <- edges$Filter2[match(colnames(vis_f$obj[[1]]),
                                           edges$barcode)]
SpatialDimPlotFixed(vis_f$obj[[1]], group.by = "edge")

# 4. Cluster, then ask whether the clusters are spatially real
merged <- MergeSeurat(vis_f$obj, spatial = "Visium")
SpatialConcordance(merged, group.by = "seurat_clusters")

# 5. Shrink before saving
saveRDS(DropSpatialImage(merged, mode = "downgrade"), "visium_qc.rds")
```

------------------------------------------------------------------------

## See also

- The main [SingleCellTools vignette](SingleCellTools_vignette.html) for
  the full analysis workflow.
- `?GenerateQCReport`, `?ApplyQCFilters`, `?calldoublet` — every
  argument above is documented with its rationale.
