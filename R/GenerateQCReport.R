#' Generate an HTML QC report for a Seurat object or list
#'
#' Builds an \code{rmarkdown} report with a comprehensive set of per-sample
#' single-cell QC plots and diagnostics. Sections that don't apply to the
#' input (cell-cycle phase, spatial maps, edge spots, tissue holes, sample
#' correlation) are silently skipped.
#'
#' \strong{ATAC (Signac) samples}: detected automatically per sample by
#' checking whether the resolved assay is a \code{ChromatinAssay} -- no
#' argument needed. \code{CreateATACObjects()}'s QC columns
#' (\code{TSS.enrichment}, \code{nucleosome_signal}, \code{pct_reads_in_peaks},
#' \code{blacklist_ratio}, \code{peak_region_fragments}) are auto-appended to
#' \code{metadata_cols} whenever present, so they ride through the violin,
#' density, and summary sections the same as any other metric -- no
#' ATAC-specific argument needed for those. The suggested-cutoffs section
#' (see \code{atac_aware_cutoffs}) treats four of these five as one-sided,
#' matching Signac's own vignette convention (\code{TSS.enrichment}/
#' \code{pct_reads_in_peaks}: more is better, lower-bound only;
#' \code{nucleosome_signal}/\code{blacklist_ratio}: less is better,
#' upper-bound only); \code{peak_region_fragments} stays two-sided like
#' \code{nCount}, since both too few and too many fragments are meaningful.
#' Three
#' sections are gene/transcript-shaped and don't have a clean peak-level
#' equivalent, so ATAC samples are excluded from them specifically (an
#' all-ATAC input degrades gracefully to that section's existing
#' not-applicable message, same as e.g. the cell-cycle section already does
#' when no \code{Phase} column exists): top expressed genes, the
#' \code{log10GenesPerUMI} complexity score, and the pseudobulk sample-sample
#' correlation heatmap. A mixed-modality list (some RNA samples, some ATAC)
#' is supported -- those three sections just run on the RNA subset.
#'
#' \strong{Ambient RNA}: if \code{\link{RemoveAmbientRNA}} has already been
#' run on (some of) the input, its \code{decontx_contamination} or
#' \code{soupx_contamination} per-cell metadata column is auto-appended to
#' \code{metadata_cols} whenever present -- same zero-argument detection as
#' the ATAC columns above -- so each sample's estimated ambient-RNA
#' contamination fraction rides through the violin, density, and
#' suggested-cutoffs sections alongside every other metric. Unlike
#' \code{TSS.enrichment}/\code{nucleosome_signal} above, this currently gets
#' the same two-sided \code{median +/- mad_multiplier * MAD} cutoff as
#' \code{nCount}, not a one-sided "less is better" treatment -- so the
#' suggested lower bound isn't meaningful for this metric and can be
#' ignored.
#'
#' Sample identification:
#' \itemize{
#'   \item If \code{obj} is a single Seurat object, the per-cell
#'     \code{sample_col} (default \code{"orig.ident"}) is used as the
#'     sample identifier (one row in the summary per unique value). If
#'     \code{sample_col} is missing from the object, every cell is
#'     treated as the single \code{"sample"}.
#'   \item If \code{obj} is a list of Seurat objects, each list element is
#'     treated as one sample, using the list names (or \code{obj_1},
#'     \code{obj_2}, ... if unnamed). \code{sample_col} is ignored.
#' }
#'
#' \strong{Presentation.} The report renders with a fixed sidebar listing
#' every section, which highlights the one currently in view and jumps to a
#' section when clicked, a header strip carrying the run's timestamp,
#' package version and modality, and a row of summary tiles (samples,
#' cells, features and counts per cell) above the first section. Styling
#' comes from \code{inst/rmd/qc_report.css} in the installed package; if
#' that file can't be found the report still renders, just with
#' \code{rmarkdown}'s stock appearance. The output stays a single
#' self-contained HTML file with no external assets, so it can be emailed
#' or copied to a share as-is, and it has a print stylesheet (the sidebar
#' is dropped, sections avoid page breaks) for saving to PDF.
#'
#' \strong{Many samples.} Figure heights have always scaled with panel
#' count, but the width is fixed, so past about a dozen samples each one
#' gets a quarter inch of a nine-inch axis: rotated names overlap, the
#' leftmost runs off the device and is clipped mid-word, and bar value
#' labels collide. Above 12 samples the report therefore puts samples on
#' the \emph{y} axis in the cell-count and violin sections, giving every
#' name the full width of the column and growing the figure downwards
#' instead; it also drops a prefix shared by every sample name from the
#' axis labels (noted in the figure caption -- tables and the sidecar CSV
#' keep the full names). Above 15 samples the correlation heatmap drops its
#' per-cell numbers, which are unreadable at that size, and orders rows and
#' columns by hierarchical clustering so block structure is visible. All
#' three are automatic; a report with fewer samples is unchanged.
#'
#' \strong{Multiome}: an object carrying both a gene-indexed assay and a
#' \code{ChromatinAssay} is detected per sample, independently of which one
#' is \code{DefaultAssay}. Previously the modality was read off
#' \code{DefaultAssay} alone, so a multiome with \code{DefaultAssay = "ATAC"}
#' had its top-expressed-genes, complexity-score and pseudobulk-correlation
#' sections skipped as though it were a pure ATAC object, even though RNA
#' counts were sitting in another assay; and the \code{nCount*}/
#' \code{nFeature*} resolution took whichever of \code{nCount_RNA} /
#' \code{nCount_ATAC} happened to sort first. Counts-based sections now use
#' the gene-indexed assay whenever there is one, and the gene assay's
#' \code{nCount*}/\code{nFeature*} columns are preferred. An explicit
#' \code{assay} argument still wins outright, and an object whose default is
#' already gene-indexed (ordinary RNA, SCT or spatial) resolves exactly as
#' before. Such objects also get a per-cell \code{nCount_RNA} against
#' \code{nCount_ATAC} scatter, which is the only place a barcode-matching or
#' nuclei-integrity failure shows up -- a cell with healthy RNA and no ATAC
#' passes every single-assay cutoff there is.
#'
#' Sections included:
#' \enumerate{
#'   \item Triage — samples whose own median sits more than
#'     \code{mad_multiplier} MADs from the cohort's, measured in the spread
#'     \emph{across} samples rather than within one, and differing by at
#'     least 5\% of the cohort median as well. Thirty-six violins is not a
#'     review; this is the short list to go and look at. Needs at least four
#'     samples for a cohort median to compare against. A metric where more
#'     than half the samples share one value has a MAD of exactly zero,
#'     which is what a uniform cohort with one bad library looks like, so
#'     the scale falls back to the mean absolute deviation there rather than
#'     dropping the metric and hiding the one sample worth seeing.
#'   \item Overview table — cells, genes, median QC metrics per sample.
#'   \item Cell-count bar plot — quickest possible visual outlier check.
#'   \item Violin distributions of \code{metadata_cols} per sample.
#'   \item Density overlay — same metrics, all samples overlaid in one panel.
#'   \item QC scatters: \code{nCount_RNA} vs \code{nFeature_RNA}, and
#'     \code{percent.mt} vs \code{nFeature_RNA}.
#'   \item QC scatter: cell volume vs \code{nCount} (segmentation-based
#'     platforms only).
#'   \item QC scatter: \code{nCount} RNA vs ATAC (multiome objects only).
#'   \item Top \code{top_n_genes} expressed genes per sample.
#'   \item Suggested filtering cutoffs (median ± \code{mad_multiplier} * MAD)
#'     and the cells that would survive each cutoff. When
#'     \code{atac_aware_cutoffs = TRUE} (default), four of
#'     \code{CreateATACObjects()}'s QC metrics get only the bound that
#'     matches their known "good" direction instead of a two-sided range
#'     (see \code{atac_aware_cutoffs}). When
#'     \code{complexity_score = TRUE} (default), a derived
#'     \code{log10GenesPerUMI} "complexity" metric (see below) rides along
#'     in this table, and in the violin/density sections above, alongside
#'     every real \code{metadata_cols} metric. A \code{usable} column marks
#'     rows whose bounds collapse onto the median (a zero MAD, typically a
#'     metric that holds the same value for nearly every cell): those filter
#'     nothing, and are excluded from the two subsections below exactly as
#'     \code{\link{ApplyQCFilters}} excludes them. The column is also
#'     written to the sidecar CSV; \code{ApplyQCFilters()} reads that file
#'     by column name and ignores it.
#'   \item Cells surviving all cutoffs, and which metric is doing the
#'     cutting. The cutoff table above is one metric at a time, which is not
#'     how anyone filters: two metrics each keeping 95\% of cells keep
#'     between 90\% and 95\% jointly depending on how far their tails
#'     overlap, and a per-metric table cannot distinguish those. These two
#'     subsections give the number \code{\link{ApplyQCFilters}} will
#'     actually produce, per sample, plus how many cells each metric fails
#'     and how many it fails \emph{alone} -- the second being the one that
#'     decides anything, since a metric that never fails a cell on its own
#'     would give nothing back if it were relaxed.
#'   \item Peak-set support (ATAC samples only). Not a per-sample peak
#'     count: \code{\link{CreateATACObjects}} builds one combined peak set
#'     shared by every sample, so that number is identical by construction.
#'     What varies is how much of the shared set a sample has any evidence
#'     for, and in at least 1\% of its cells -- a shallow or
#'     low-complexity library leaves a large share of the common peaks
#'     empty.
#'   \item Negative-control probes (platforms carrying them). How far the
#'     panel sits above the platform's own noise floor, rather than just
#'     how much noise there is: genes whose mean counts per cell fall below
#'     the 95th percentile of the blank probes' own are not distinguishable
#'     from a negative control in that section, yet are still normalized,
#'     scaled and clustered on.
#'   \item Cell-cycle phase breakdown (if a \code{Phase} column exists).
#'   \item Doublet calls (if \code{doublet_col} exists).
#'   \item Edge spots (if \code{edge_col} exists, e.g. from
#'     \code{\link{detect_fov_edges}}): per-sample counts in each edge ring
#'     and the \% flagged, plus a spatial map coloured by ring.
#'   \item Tissue holes (if \code{hole_col} exists, e.g. from
#'     \code{\link{detect_tissue_holes}}): the same table and map for spots
#'     bordering internal gaps, and -- when both columns exist -- how many
#'     spots per sample survive both filters.
#'   \item Sample-sample pseudobulk correlation heatmap (>= 2 samples).
#'   \item Spatial QC maps per FOV (if \code{obj@images} is populated):
#'     one per-cell map and one binned tile map per metric in
#'     \code{spatial_metrics}. The tile map is what reveals stripe and
#'     block artifacts following the imaging fields, which a per-cell map
#'     hides once each cell is sub-pixel. A "tile uniformity" subsection
#'     turns the same tile medians into numbers: spread as inter-quartile
#'     range over the median (scale-free, so sections of different depth
#'     stay comparable) and the share of tiles below half the section's own
#'     median, which is what a dim quadrant or a dropped imaging field
#'     looks like without having to spot it by eye.
#'   \item QC-failed cells: where the cells outside the suggested cutoffs
#'     sit, per sample and on the tissue. Shares one pass with the
#'     joint-survival table above, so the two agree by construction, and
#'     the map now accounts for the derived metrics (\code{percent.blank},
#'     \code{transcripts_per_volume}, the complexity score) that it could
#'     not previously see. Uses the same skip rules as
#'     \code{\link{ApplyQCFilters}}, so a degenerate or missing cutoff
#'     counts as no failure -- but a \emph{one-sided} cutoff is not
#'     degenerate, and is now counted: \code{atac_aware_cutoffs} sets
#'     \code{suggest_hi = Inf} deliberately, and requiring both bounds to
#'     be finite had been silently discarding exactly those four ATAC
#'     metrics.
#'   \item Run parameters — the call that produced the report.
#'   \item Session info appendix.
#' }
#'
#' \strong{Auto-detected extra metrics.} Four more per-cell metrics are
#' derived when the data supports them, and ride through the violin,
#' density and cutoff sections like any other, rather than each getting a
#' section of its own.
#'
#' \code{pct_counts_in_top_N} (scater's metric, with N following
#' \code{top_n_genes}) is the share of a cell's counts held by its own top N
#' genes. The top-expressed-genes section is a sample-level profile: it can
#' show that a library is dominated by a handful of genes but not which
#' cells are responsible. This catches a population
#' \code{log10GenesPerUMI} misses, since that score is a ratio of totals and
#' stays respectable for a cell with many genes detected at one count each.
#' Not computed for ATAC samples.
#'
#' \code{neighbor_distance} is the distance from each cell to its
#' 6th-nearest neighbour, computed per image so cells are never matched
#' across sections. Both tails matter and neither is visible in any
#' count-based metric: implausibly small spacing is over-segmentation (one
#' nucleus split into several "cells" that then share one nucleus's
#' transcripts), while large spacing marks a tear, a fold edge or detached
#' tissue. The units are the coordinates' own -- microns on Xenium or
#' MERSCOPE, pixels on Visium -- so compare across samples rather than
#' reading absolute values. It can also be passed to
#' \code{spatial_metrics} to get a map of it.
#'
#' \strong{On a grid platform this metric has no usable cutoff}, and the
#' report says so rather than leaving a violin with no width in it looking
#' like a failed render. Visium and Visium HD place spots and bins on a
#' fixed lattice, so every interior spot has the same k-th nearest
#' neighbour distance by construction: on an 8um HD grid 99\% of bins sit
#' at exactly \code{8 * sqrt(2)}. The MAD is therefore zero, the suggested
#' cutoff collapses onto that one value, and \code{usable} is \code{FALSE}.
#' The values do still rise at section edges and around tissue holes, where
#' there are fewer neighbours to measure to, but the edge and hole sections
#' identify those directly and more reliably. The lattice is detected from
#' the data -- the share of spots sitting on the modal spacing -- rather
#' than from a platform name the object may not carry, so this is decided
#' by what the coordinates actually look like. A note under the QC
#' distributions section names every metric that is flat on every sample,
#' whichever metric it is, and explains the grid case specifically when
#' \code{neighbor_distance} is one of them.
#'
#' \code{percent.blank} is the
#' share of a cell's counts coming from negative-control probes
#' (MERFISH \code{Blank-*}, Xenium \code{NegControlProbe_*} /
#' \code{NegControlCodeword_*}) -- the platform's own false-positive
#' measure. Nothing in this package strips those probes, so their presence
#' also means they are inflating \code{nCount} and riding through
#' normalization and clustering; a message says so when any are found.
#' \code{transcripts_per_volume} is \code{nCount} divided by the
#' segmented cell volume (or area), which separates a genuinely small cell
#' from a large badly imaged one. Note the volume comes from the same
#' segmentation mask as the counts, so a cell merged with its neighbour has
#' roughly double of both and the ratio looks normal -- that failure shows
#' up in the nCount-vs-volume scatter instead.
#'
#' @param obj A Seurat object or a (optionally named) list of them.
#' @param output_file Path to write the HTML report to. May be relative
#'   (resolved against the current working directory) or absolute.
#' @param title Title for the report.
#' @param metadata_cols Character vector of metadata columns to plot as
#'   violin distributions and use for the cutoff table. Default includes
#'   \code{percent.rb}/\code{percent.hb} (ribosomal / hemoglobin percentage)
#'   alongside \code{percent.mt} -- silently skipped, like any other
#'   requested column, on samples/objects that don't have them (e.g. older
#'   objects built before \code{CreateRNAObjects()} started computing these,
#'   or non-RNA assays). \code{CreateATACObjects()}'s five QC columns
#'   (\code{TSS.enrichment}, \code{nucleosome_signal}, \code{pct_reads_in_peaks},
#'   \code{blacklist_ratio}, \code{peak_region_fragments}), and
#'   \code{\link{RemoveAmbientRNA}}'s \code{decontx_contamination}/
#'   \code{soupx_contamination} column, are always auto-appended when
#'   present in the data, regardless of what's passed here -- no need to
#'   list them explicitly.
#' @param doublet_col Metadata column holding doublet calls. \code{NULL}
#'   skips the doublet section.
#' @param edge_col Metadata column holding edge rings, as written by
#'   \code{\link{detect_fov_edges}} (0 = interior, 1 = outermost ring,
#'   2 = next ring, ...). Default \code{"edge_layer"}, that function's
#'   default \code{label_col}. \code{NULL} skips the section.
#' @param fold_col Metadata column holding fold labels, as written by
#'   \code{\link{detect_tissue_folds}} (0 = single thickness, 1 = fold
#'   core, 2 = margin). Default \code{"fold_layer"}. \code{NULL} skips the
#'   section. Folded spots join the edge and hole spots in the
#'   survive-every-filter table.
#' @param hole_col Metadata column holding hole rings, as written by
#'   \code{\link{detect_tissue_holes}} (0 = not next to a hole, 1 = ring
#'   bordering a hole, ...). Default \code{"hole_layer"}. \code{NULL} skips
#'   the section.
#' @param top_n_genes Number of top-expressed genes per sample to display.
#'   Default 20. Also sets the N in the derived per-cell
#'   \code{pct_counts_in_top_N} metric, so that metric needs no argument of
#'   its own.
#' @param mad_multiplier Multiplier for MAD when suggesting cutoffs.
#'   Default 3 (the typical "outlier" threshold).
#' @param atac_aware_cutoffs Logical; if TRUE (default), the suggested
#'   cutoff for \code{TSS.enrichment} and \code{pct_reads_in_peaks} drops
#'   the upper bound (\code{suggest_hi = Inf}), and for
#'   \code{nucleosome_signal} and \code{blacklist_ratio} drops the lower
#'   bound (\code{suggest_lo = 0}) -- matching Signac's own vignette
#'   convention that these are one-sided quality metrics ("more TSS
#'   enrichment/reads-in-peaks is better", "less nucleosome
#'   signal/blacklist overlap is better"), not two-sided ranges like
#'   \code{nCount}. The bound that remains is still computed the same
#'   data-driven way as every other metric (median ±
#'   \code{mad_multiplier} * MAD off that sample's own distribution) --
#'   this does not substitute Signac's fixed tutorial numbers (e.g.
#'   \code{TSS.enrichment > 4}), which come from one specific PBMC dataset
#'   and won't generally match another chemistry/instrument's baseline.
#'   \code{peak_region_fragments} is left two-sided regardless, since both
#'   too few (empty/low-quality) and too many (potential doublet)
#'   fragments are meaningful. Only affects these four metric names; has
#'   no effect on RNA metadata columns.
#' @param assay Assay to read counts from for top-expressed genes and the
#'   correlation heatmap. Default DefaultAssay of each input.
#' @param sample_col Metadata column used as the sample identifier when
#'   \code{obj} is a single Seurat object. Default \code{"orig.ident"}.
#'   Ignored when \code{obj} is a list (the list names are used instead).
#' @param log_skewed Logical; if TRUE (default), automatically log10-transform
#'   metrics whose distribution has a heavy right tail (e.g.,
#'   \code{nCount_RNA}). A metric is log-transformed when its
#'   \code{max / median > log_threshold}. This now runs after every derived
#'   metric has been computed rather than only over \code{metadata_cols}, so
#'   \code{percent.blank}, \code{transcripts_per_volume},
#'   \code{neighbor_distance} and \code{pct_counts_in_top_N} are considered
#'   too -- they have tails every bit as heavy as \code{nCount}'s and
#'   previously missed the pass entirely. Only the plotted values are
#'   transformed; the cutoff table, the summary table and the sidecar CSV
#'   stay on the raw scale, which is what \code{\link{ApplyQCFilters}} needs.
#' @param log_threshold Ratio threshold for triggering log transformation.
#'   Default 10 (i.e., the metric's max is more than 10x its median).
#' @param spatial_metrics Which metrics to draw spatial maps for, one map
#'   per metric under its own subheading. \code{NULL} (default) uses the
#'   resolved \code{nFeature*} and \code{nCount*} columns -- features
#'   answer \"how much was detected here\" and counts \"how much was
#'   captured here\", and the two disagreeing is itself informative. Pass a
#'   subset (or any other \code{metadata_cols} entry present on the
#'   samples, e.g. \code{\"volume\"} for MERFISH, or the derived
#'   \code{\"neighbor_distance\"}) to change that; names that aren't
#'   present are dropped with a message. Each map is a full
#'   per-cell scatter over every FOV, so each one costs real file size --
#'   this is the lever if a report gets too large to move around.
#' @param section_col Metadata column naming one contiguous piece of
#'   tissue, used to group cells when measuring \code{neighbor_distance}.
#'   Default \code{"section_id"}, which \code{\link{SplitSections}} writes;
#'   \code{NULL}, or a name that isn't present, falls back to grouping by
#'   sample and image. This matters whenever one image holds more than one
#'   piece of tissue -- a slide carrying several serial sections is the
#'   usual case, and is exactly what \code{\link{SplitSections}} exists to
#'   label. Grouping by image there measures across the gap between
#'   sections, so a cell at a section edge finds a neighbour in the next
#'   section and reads as interior, blunting the signal the metric is for.
#'   It also names the sections on the spatial maps: where a panel holds
#'   more than one, each piece gets a small tag above it carrying the part
#'   of its name the panel title doesn't already show, so a flagged section
#'   in the figure can be matched to its row in the tables. Panels holding
#'   one section are left alone, since the strip title already names them.
#'   No other metric is affected; the rest are computed from a single
#'   cell's own counts.
#' @param spatial_max_cols Maximum number of spatial-QC panels per row.
#'   Default 3 — caps facet density to keep panels wide enough that the
#'   FOV/sample names aren't truncated.
#' @param complexity_score Logical; if TRUE (default), derive a
#'   \code{log10GenesPerUMI} "complexity" (a.k.a. novelty) score per cell --
#'   \code{log10(nFeature) / log10(nCount)}, using whichever nFeature*/
#'   nCount* columns were already resolved for the QC scatter plots. Cells
#'   with disproportionately few genes detected for their UMI count (low
#'   complexity) are a classic signature of ambient-RNA-heavy empty
#'   droplets or dying cells. This needs no extra metadata columns, so it's
#'   computed purely from data already present. It's added as an extra
#'   metric in the existing violin/density/cutoffs sections (not a separate
#'   report section) -- set to FALSE to skip it.
#' @return Invisibly, the absolute path of the rendered report.
#' @seealso \code{\link{AddQCMetrics}}, which computes the derived metrics
#'   above and writes them onto the object. Worth running first: the
#'   derived metrics are otherwise computed into this function's working
#'   copy and never written back, so the sidecar CSV names columns that do
#'   not exist in \code{meta.data} and \code{\link{ApplyQCFilters}} skips
#'   each one with \code{metric '<name>' not in metadata; skipping}. Any of
#'   these columns found on the object is used as-is and not recomputed.
#'   \code{\link{ApplyQCFilters}} applies the cutoffs this report suggests.
#' @export
GenerateQCReport <- function(obj,
                             output_file      = "qc_report.html",
                             title            = "Single-cell QC report",
                             metadata_cols    = c("nFeature_RNA",
                                                  "nCount_RNA",
                                                  "percent.mt",
                                                  "percent.rb",
                                                  "percent.hb"),
                             sample_col       = "orig.ident",
                             doublet_col      = "doublet_finder",
                             edge_col         = "edge_layer",
                             hole_col         = "hole_layer",
                             fold_col         = "fold_layer",
                             top_n_genes      = 20,
                             mad_multiplier   = 3,
                             atac_aware_cutoffs = TRUE,
                             assay            = NULL,
                             log_skewed       = TRUE,
                             log_threshold    = 10,
                             spatial_max_cols = 3,
                             spatial_metrics  = NULL,
                             section_col      = "section_id",
                             complexity_score = TRUE) {

  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("Package 'rmarkdown' is required. install.packages('rmarkdown')")
  }
  if (!requireNamespace("knitr", quietly = TRUE)) {
    stop("Package 'knitr' is required. install.packages('knitr')")
  }
  for (nm in c("edge_col", "hole_col")) {
    v <- get(nm)
    if (!is.null(v) && !(is.character(v) && length(v) == 1L && nzchar(v))) {
      stop("`", nm, "` must be a single column name or NULL.")
    }
  }

  # ---- Fail fast if the output file(s) already exist -----------------------
  # rmarkdown::render() (specifically yaml::yaml.load(..., eval.expr = TRUE)
  # inside its own YAML front-matter parsing) has been observed to crash R
  # outright with a native segfault -- not an ordinary, catchable R error --
  # when `output_file` (and/or its sidecar cutoffs CSV, written just below
  # this function's own render() call) already exists on disk. Confirmed
  # empirically: the crash reproduces specifically when these files are
  # already present from a prior run, and not otherwise. Rather than
  # silently overwrite (which wouldn't avoid the crash anyway) or let a
  # segfault take down the whole R session -- along with whatever expensive
  # upstream work produced `obj`, if it wasn't already saved to disk -- check
  # up front and fail with an ordinary error instead.
  resolved_output_file <- normalizePath(output_file, mustWork = FALSE)
  resolved_cutoffs_csv <- paste0(
    sub("\\.html?$", "", resolved_output_file, ignore.case = TRUE),
    "_cutoffs.csv")
  existing_outputs <- c(resolved_output_file, resolved_cutoffs_csv)
  existing_outputs <- existing_outputs[file.exists(existing_outputs)]
  if (length(existing_outputs) > 0) {
    stop(
      "GenerateQCReport() output file(s) already exist -- refusing to ",
      "proceed: ", paste(existing_outputs, collapse = ", "), ". ",
      "Rendering onto an existing output_file/cutoffs CSV has been observed ",
      "to segfault R (a crash inside yaml::yaml.load() during ",
      "rmarkdown::render(), not an ordinary R error) rather than just ",
      "overwriting -- move or delete the existing file(s), or pass a ",
      "different `output_file`, before retrying.")
  }

  call_text <- paste(deparse(match.call(), width.cutoff = 80L),
                     collapse = "\n")

  # ---- Normalize input ---------------------------------------------------
  # samples: named list of lists, each entry { md, counts (sparse), images }
  # n_genes_per_sample: integer vector
  # A ChromatinAssay (Signac) is a peak x cell assay, not gene x cell -- the
  # class name alone tells us this without needing Signac attached, since
  # inherits()/is() only compare against the object's own class attribute.
  # Used below to skip sections whose "counts" semantics don't carry over to
  # peaks (top expressed genes, the complexity/novelty score, pseudobulk
  # correlation) -- everything else (violins, cutoffs, summary table) is
  # metric-name-agnostic and applies to ATAC's own QC columns unchanged.
  # Assay resolution (.is_chromatin_assay / .resolve_assays / .assay_nrow)
  # lives in R/qc-assay-utils.R so AddQCMetrics() resolves assays exactly
  # the same way this does -- the two must agree on which assay counts come
  # from, and on whether an object is gene-indexed, peak-indexed or both.

  if (inherits(obj, "Seurat")) {
    src_obj <- obj
    ra      <- .resolve_assays(src_obj, assay)
    a       <- ra$counts_from
    is_atac <- ra$is_atac
    md_full <- src_obj@meta.data
    if (sample_col %in% colnames(md_full)) {
      split_key <- as.character(md_full[[sample_col]])
    } else {
      if (sample_col != "orig.ident") {
        warning("`sample_col` ('", sample_col, "') not found in metadata; ",
                "treating every cell as one sample.")
      }
      split_key <- rep("sample", nrow(md_full))
    }
    sample_to_cells <- split(rownames(md_full), split_key)
    full_counts <- tryCatch(
      SeuratObject::LayerData(src_obj, assay = a, layer = "counts"),
      error = function(e) NULL
    )
    samples <- lapply(names(sample_to_cells), function(nm) {
      cells <- sample_to_cells[[nm]]
      list(
        name    = nm,
        md      = md_full[cells, , drop = FALSE],
        counts  = if (!is.null(full_counts)) full_counts[, cells, drop = FALSE] else NULL,
        images  = src_obj@images,
        cells   = cells,
        is_atac = is_atac,
        gene_assay = ra$gene,
        atac_assay = ra$atac
      )
    })
    names(samples) <- names(sample_to_cells)
    n_genes_per_sample <- setNames(
      rep(.assay_nrow(src_obj, a), length(samples)), names(samples))
  } else if (is.list(obj) &&
             all(vapply(obj, inherits, logical(1), "Seurat"))) {
    if (is.null(names(obj))) names(obj) <- paste0("obj_", seq_along(obj))
    samples <- lapply(names(obj), function(nm) {
      o  <- obj[[nm]]
      ra <- .resolve_assays(o, assay)
      a  <- ra$counts_from
      list(
        name    = nm,
        md      = o@meta.data,
        counts  = tryCatch(
          SeuratObject::LayerData(o, assay = a, layer = "counts"),
          error = function(e) NULL
        ),
        images  = o@images,
        cells   = colnames(o),
        is_atac = ra$is_atac,
        gene_assay = ra$gene,
        atac_assay = ra$atac,
        n_genes    = .assay_nrow(o, a)
      )
    })
    names(samples) <- names(obj)
    # Seurat v5 note: nrow() on some assay classes returns a `double`, not
    # `integer`, so a strict integer(1) template fails with
    #   "values must be type 'integer', but FUN(X[[1]]) result is type 'double'"
    # Use numeric(1) which accepts both.
    n_genes_per_sample <- vapply(samples, function(s) s$n_genes, numeric(1))
    names(n_genes_per_sample) <- names(obj)
  } else {
    stop("`obj` must be a Seurat object or a list of Seurat objects.")
  }

  # ---- Resolve metadata_cols to actual column names ---------------------
  # Substitute hardcoded nFeature_RNA / nCount_RNA with the first column
  # that matches the pattern in the data, so the report works for Spatial,
  # Xenium, ATAC, etc. without requiring the user to pass metadata_cols.
  all_cols <- unique(unlist(lapply(samples, function(s) colnames(s$md))))

  # On a multiome both nCount_RNA and nCount_ATAC exist, and taking the first
  # grep hit meant the report silently described whichever assay happened to
  # sort first in the metadata -- not a choice anyone made. Prefer the column
  # belonging to the gene-indexed assay counts were read from, falling back
  # to the peak assay only when there is no gene-indexed one.
  gene_assays <- unique(stats::na.omit(vapply(samples,
    function(s) if (is.null(s$gene_assay)) NA_character_ else
      as.character(s$gene_assay)[1], character(1))))
  atac_assays <- unique(stats::na.omit(vapply(samples,
    function(s) if (is.null(s$atac_assay)) NA_character_ else
      as.character(s$atac_assay)[1], character(1))))
  .prefer_assay_col <- function(cands) {
    if (!length(cands)) return(NA_character_)
    prefix <- sub("_.*$", "", cands[1])
    for (a in c(gene_assays, atac_assays)) {
      hit <- cands[cands == paste0(prefix, "_", a)]
      if (length(hit)) return(hit[1])
    }
    cands[1]
  }
  resolve_one <- function(req) {
    if (req %in% all_cols) return(req)
    if (startsWith(req, "nFeature"))
      return(.prefer_assay_col(grep("^nFeature", all_cols, value = TRUE)))
    if (startsWith(req, "nCount"))
      return(.prefer_assay_col(grep("^nCount", all_cols, value = TRUE)))
    NA_character_
  }
  # Segmentation-based platforms (MERFISH/MERSCOPE, Xenium) carry a per-cell
  # volume or area. Nothing in this package strips it, so it is available
  # whenever the loader kept it.
  vol_col <- grep("^(volume|cell_area|area)$", all_cols,
                  value = TRUE, ignore.case = TRUE)[1]

  resolved <- vapply(metadata_cols, resolve_one, character(1))
  resolved <- unique(na.omit(resolved))

  # Auto-surface CreateATACObjects()'s QC columns the same way Phase/
  # doublet_col/edge_col/hole_col are detected below, rather than requiring the
  # caller to pass an ATAC-specific `metadata_cols`. Only appends names that
  # actually appear in at least one sample, so RNA-only input is unaffected.
  atac_metrics <- c("TSS.enrichment", "nucleosome_signal", "pct_reads_in_peaks",
                    "blacklist_ratio", "peak_region_fragments")
  atac_metrics_present <- intersect(atac_metrics, all_cols)
  resolved <- unique(c(resolved, atac_metrics_present))

  # Same auto-surfacing for RemoveAmbientRNA()'s per-cell contamination
  # column, whichever method produced it -- it's named after the method
  # (decontx_contamination / soupx_contamination), so both are checked and
  # whichever is actually present (if either) gets appended. A sample that
  # never had RemoveAmbientRNA() run on it just won't have the column, same
  # as any other metadata_cols entry that doesn't apply to every sample.
  ambient_rna_metrics <- c("decontx_contamination", "soupx_contamination")
  ambient_rna_metrics_present <- intersect(ambient_rna_metrics, all_cols)
  resolved <- unique(c(resolved, ambient_rna_metrics_present))

  # Metrics \code{\link{AddQCMetrics}} may already have written onto the
  # object, auto-surfaced the same zero-argument way as the ATAC and
  # ambient-RNA columns above. This matters beyond saving the recomputation:
  # these metrics used to be derived into this function's working copy and
  # never written back, so the sidecar CSV named columns that did not exist
  # on the object and ApplyQCFilters() skipped every one of them. When the
  # column is present it rides through the violin, density, summary and
  # cutoff sections like any other metric -- and the cutoff it produces is
  # one that can actually be applied. Each derivation below is skipped for a
  # metric already resolved here, so nothing is computed twice.
  qc_derived_metrics <- c("log10GenesPerUMI",
                          sprintf("pct_counts_in_top_%d", top_n_genes),
                          "percent.blank", "transcripts_per_volume",
                          "neighbor_distance")
  qc_derived_present <- intersect(qc_derived_metrics, all_cols)
  if (length(qc_derived_present)) {
    message("--- Using precomputed QC metric(s) from the object: ",
            paste(qc_derived_present, collapse = ", "), " ---")
  }
  resolved <- unique(c(resolved, qc_derived_present))

  if (!identical(resolved, metadata_cols)) {
    message("Resolved metadata_cols to: ",
            paste(resolved, collapse = ", "))
  }
  metadata_cols <- resolved

  # ---- Wide per-cell frame ------------------------------------------------
  # `long_qc` is what the violins plot and may be log-transformed; `cutoffs_df`
  # is per (sample, metric). Neither can answer the question people actually
  # act on -- how many cells survive ALL the cutoffs together -- because that
  # needs every metric for the same cell side by side, on the raw scale the
  # cutoffs were derived on. This frame is that: one row per cell, one column
  # per metric, raw values only. Derived metrics (complexity, percent.blank,
  # transcripts_per_volume, ...) add their own columns as they're computed.
  #
  # `.cid` keys sample + barcode rather than barcode alone: when `obj` is a
  # list of objects, two samples can legitimately carry the same barcode.
  cid <- function(sample, cell) paste0(sample, "\r", cell)
  cell_qc <- do.call(rbind, lapply(samples, function(s) {
    d <- data.frame(.cid   = cid(s$name, rownames(s$md)),
                    sample = s$name,
                    stringsAsFactors = FALSE, row.names = NULL)
    for (mc in metadata_cols) {
      d[[mc]] <- if (mc %in% colnames(s$md))
        suppressWarnings(as.numeric(s$md[[mc]])) else NA_real_
    }
    d
  }))
  put_cell_metric <- function(metric, sample, cell, value) {
    if (is.null(cell_qc)) return(invisible(NULL))
    v  <- rep(NA_real_, nrow(cell_qc))
    ix <- match(cid(sample, cell), cell_qc$.cid)
    ok <- !is.na(ix)
    if (any(ok)) v[ix[ok]] <- as.numeric(value)[ok]
    cell_qc[[metric]] <<- v
    invisible(NULL)
  }

  # ---- Long-format QC frame for violin/density --------------------------
  message("--- Collecting metadata across ", length(samples), " sample(s) ---")
  long_qc <- do.call(rbind, lapply(samples, function(s) {
    cols <- intersect(metadata_cols, colnames(s$md))
    if (!length(cols)) return(NULL)
    do.call(rbind, lapply(cols, function(c) {
      data.frame(sample = s$name, metric = c, value = s$md[[c]],
                 stringsAsFactors = FALSE, row.names = NULL)
    }))
  }))
  if (!is.null(long_qc)) rownames(long_qc) <- NULL

  # NOTE: the log10-skew transform used to run here, which meant it only ever
  # saw the metadata_cols metrics. Every metric derived further down
  # (percent.blank, transcripts_per_volume, ...) was appended afterwards and
  # so was plotted on a linear axis no matter how heavy its tail. The block
  # now runs once, after every metric has been appended -- see
  # "Optionally log10-transform heavy-tailed metrics" below.

  # ---- Summary table -----------------------------------------------------
  summary_df <- data.frame(
    sample  = names(samples),
    n_cells = vapply(samples, function(s) nrow(s$md), numeric(1)),
    n_genes = unname(n_genes_per_sample[names(samples)]),
    stringsAsFactors = FALSE
  )
  for (mc in metadata_cols) {
    summary_df[[paste0("median_", mc)]] <- vapply(samples, function(s) {
      if (mc %in% colnames(s$md)) stats::median(s$md[[mc]], na.rm = TRUE)
      else NA_real_
    }, numeric(1))
  }
  rownames(summary_df) <- NULL

  # ---- Scatter frame: nCount vs nFeature, percent.mt vs nFeature --------
  # Pick the first nFeature* and nCount* columns we can find — works for
  # RNA, Spatial, Xenium, ATAC, etc.
  scatter_df <- do.call(rbind, lapply(samples, function(s) {
    md <- s$md
    feat_col  <- .prefer_assay_col(grep("^nFeature", colnames(md), value = TRUE))
    count_col <- .prefer_assay_col(grep("^nCount",   colnames(md), value = TRUE))
    if (is.na(feat_col) || is.na(count_col)) return(NULL)
    data.frame(
      sample     = s$name,
      cell       = rownames(md),
      nFeature   = md[[feat_col]],
      nCount     = md[[count_col]],
      percent.mt = if ("percent.mt" %in% colnames(md)) md$percent.mt else NA_real_,
      volume     = if (!is.na(vol_col) && vol_col %in% colnames(md))
                     suppressWarnings(as.numeric(md[[vol_col]])) else NA_real_,
      feat_col   = feat_col,
      count_col  = count_col,
      is_atac    = isTRUE(s$is_atac),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }))

  # ---- Top expressed genes per sample -----------------------------------
  # Skipped for ATAC samples -- "expressed" doesn't have a peak-level
  # equivalent as directly interpretable as a gene symbol, so this section
  # only ever reflects RNA (or other gene-indexed) samples in a mixed list.
  top_genes_df <- do.call(rbind, lapply(samples, function(s) {
    if (isTRUE(s$is_atac)) return(NULL)
    if (is.null(s$counts) || nrow(s$counts) == 0) return(NULL)
    means <- Matrix::rowMeans(s$counts)
    top_idx <- order(means, decreasing = TRUE)[seq_len(min(top_n_genes, length(means)))]
    data.frame(
      sample    = s$name,
      gene      = rownames(s$counts)[top_idx],
      mean_expr = as.numeric(means[top_idx]),
      rank      = seq_along(top_idx),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }))

  # ---- Suggested filter cutoffs (median +/- mad_multiplier * MAD) -------
  # Four of CreateATACObjects()'s QC metrics have a known "good" direction
  # rather than being two-sided like nCount/nFeature: TSS.enrichment and
  # pct_reads_in_peaks are "more is better" (Signac's own vignette uses a
  # lower-bound-only cutoff: TSS.enrichment > 4, pct_reads_in_peaks > 40),
  # while nucleosome_signal and blacklist_ratio are "less is better"
  # (upper-bound-only: nucleosome_signal < 4, blacklist_ratio < 0.01).
  # peak_region_fragments stays two-sided, like nCount, since both too few
  # (empty/low-quality) and too many (doublet) fragments are meaningful.
  # atac_aware_cutoffs keeps the existing per-sample data-driven
  # median +/- mad_multiplier*MAD math for whichever bound remains -- it
  # only drops the bound that doesn't apply, rather than substituting
  # Signac's fixed tutorial numbers, so the suggestion stays adaptive to
  # each sample's own distribution.
  .atac_cutoff_direction <- c(
    "TSS.enrichment"     = "min_only",
    "pct_reads_in_peaks" = "min_only",
    "nucleosome_signal"  = "max_only",
    "blacklist_ratio"    = "max_only"
  )
  cutoffs_df <- do.call(rbind, lapply(samples, function(s) {
    do.call(rbind, lapply(intersect(metadata_cols, colnames(s$md)), function(mc) {
      v   <- s$md[[mc]]
      med <- stats::median(v, na.rm = TRUE)
      m   <- stats::mad(v, na.rm = TRUE)
      lo  <- max(0, med - mad_multiplier * m)
      hi  <- med + mad_multiplier * m
      if (isTRUE(atac_aware_cutoffs) && mc %in% names(.atac_cutoff_direction)) {
        direction <- .atac_cutoff_direction[[mc]]
        if (direction == "min_only") hi <- Inf
        if (direction == "max_only") lo <- 0
      }
      n_total <- sum(!is.na(v))
      n_pass  <- sum(v >= lo & v <= hi, na.rm = TRUE)
      data.frame(
        sample      = s$name,
        metric      = mc,
        median      = round(med, 2),
        mad         = round(m,   2),
        suggest_lo  = round(lo,  2),
        suggest_hi  = round(hi,  2),
        usable      = .qc_cutoff_usable(lo, hi),
        n_total     = n_total,
        n_pass      = n_pass,
        pct_pass    = round(100 * n_pass / max(1, n_total), 1),
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    }))
  }))

  # ---- Optional: complexity / novelty score (log10 genes per log10 UMI) ---
  # A cheap, well-known low-complexity-droplet indicator (ambient-RNA-heavy
  # empty droplets / dying cells show disproportionately few genes detected
  # for their UMI count) computed purely from the nFeature/nCount columns
  # already resolved in scatter_df above -- no new metadata columns needed
  # upstream. Appended into long_qc / cutoffs_df as an extra "metric" so it
  # rides along in the existing violin, density, and cutoffs sections with
  # no template changes; not run through the log-skew transform above since
  # a ratio in (0, 1] has no heavy tail to correct for.
  if (isTRUE(complexity_score) && !is.null(scatter_df) &&
      !("log10GenesPerUMI" %in% metadata_cols)) {
    # ATAC rows excluded up front -- "genes detected per UMI" has no
    # equivalent low-quality-droplet interpretation for "peaks per fragment",
    # so this score isn't computed for them at all (not just hidden).
    ok <- !scatter_df$is_atac &
      is.finite(scatter_df$nFeature) & is.finite(scatter_df$nCount) &
      scatter_df$nFeature > 0 & scatter_df$nCount > 1
    if (any(ok)) {
      comp_vals   <- log10(scatter_df$nFeature[ok]) / log10(scatter_df$nCount[ok])
      comp_sample <- scatter_df$sample[ok]

      complexity_long <- data.frame(
        sample = comp_sample,
        metric = "log10GenesPerUMI",
        value  = comp_vals,
        stringsAsFactors = FALSE
      )
      long_qc <- if (is.null(long_qc)) complexity_long else rbind(long_qc, complexity_long)

      split_vals <- split(comp_vals, comp_sample)
      complexity_cutoffs <- do.call(rbind, lapply(names(split_vals), function(nm) {
        v   <- split_vals[[nm]]
        med <- stats::median(v, na.rm = TRUE)
        m   <- stats::mad(v, na.rm = TRUE)
        lo  <- max(0, med - mad_multiplier * m)
        hi  <- med + mad_multiplier * m
        n_total <- length(v)
        n_pass  <- sum(v >= lo & v <= hi, na.rm = TRUE)
        data.frame(
          sample      = nm,
          metric      = "log10GenesPerUMI",
          median      = round(med, 2),
          mad         = round(m,   2),
          suggest_lo  = round(lo,  2),
          suggest_hi  = round(hi,  2),
          usable      = .qc_cutoff_usable(lo, hi),
          n_total     = n_total,
          n_pass      = n_pass,
          pct_pass    = round(100 * n_pass / max(1, n_total), 1),
          stringsAsFactors = FALSE
        )
      }))
      cutoffs_df <- if (is.null(cutoffs_df)) complexity_cutoffs else rbind(cutoffs_df, complexity_cutoffs)
      put_cell_metric("log10GenesPerUMI", comp_sample,
                      scatter_df$cell[ok], comp_vals)
    }
  }

  # ---- Negative-control (Blank) probe rate -------------------------------
  # MERFISH ships Blank-* probes and Xenium NegControlProbe_* /
  # NegControlCodeword_* as a built-in false-positive measure. Nothing in
  # this package strips them, so if they survived the loader they are still
  # in the counts matrix -- which also means they are inflating nCount and
  # riding through normalization, variable-feature selection and clustering.
  # Worth saying out loud once, not just reporting a rate.
  blank_re <- paste0("^(blank|negcontrolprobe|negcontrolcodeword|negprb|",
                     "negative|unassignedcodeword)")
  blank_feats <- unique(unlist(lapply(samples, function(s) {
    if (is.null(s$counts)) return(NULL)
    grep(blank_re, rownames(s$counts), value = TRUE, ignore.case = TRUE)
  })))
  if (length(blank_feats)) {
    message(sprintf(
      "--- %d negative-control probe(s) are still in the counts matrix (e.g. %s) ---",
      length(blank_feats), paste(utils::head(blank_feats, 3), collapse = ", ")))
    message("    Reported below as 'percent.blank'. They also contribute to ",
            "nCount and to everything computed from it.")
    # Only the per-cell rate is skipped when the object already carries it;
    # the limit-of-detection table below is a different statistic and is
    # computed either way.
    blank_long <- if ("percent.blank" %in% metadata_cols) NULL else
      do.call(rbind, lapply(samples, function(s) {
      if (is.null(s$counts)) return(NULL)
      rows <- grep(blank_re, rownames(s$counts), ignore.case = TRUE)
      if (!length(rows)) return(NULL)
      tot <- Matrix::colSums(s$counts)
      bl  <- Matrix::colSums(s$counts[rows, , drop = FALSE])
      ok  <- is.finite(tot) & tot > 0
      if (!any(ok)) return(NULL)
      data.frame(sample = s$name, cell = colnames(s$counts)[ok],
                 metric = "percent.blank",
                 value  = 100 * as.numeric(bl[ok]) / as.numeric(tot[ok]),
                 stringsAsFactors = FALSE)
      }))
    if (!is.null(blank_long) && nrow(blank_long)) {
      put_cell_metric("percent.blank", blank_long$sample, blank_long$cell,
                      blank_long$value)
      blank_cut <- .qc_derived_cutoffs(blank_long$value, blank_long$sample,
                                       "percent.blank", mad_multiplier)
      cutoffs_df <- if (is.null(cutoffs_df)) blank_cut else
        rbind(cutoffs_df, blank_cut)
      blank_long <- blank_long[, c("sample", "metric", "value"), drop = FALSE]
      long_qc <- if (is.null(long_qc)) blank_long else rbind(long_qc, blank_long)
    }
    # How far above the platform's own noise floor the panel actually sits.
    # percent.blank says how much of a cell is noise; it cannot say whether a
    # given gene is distinguishable from that noise. A panel gene whose mean
    # count per cell sits below the blank probes' own mean is not measuring
    # anything in this section, and will still be normalized, scaled and
    # clustered on as though it were.
    blank_lod <- .qc_blank_lod(samples, blank_re)
    if (!is.null(blank_lod)) {
      worst <- blank_lod[which.max(blank_lod$pct_genes_below_floor), ]
      if (worst$n_genes_below_floor > 0) {
        message(sprintf(
          "    Worst section (%s): %d of %d panel genes (%.1f%%) fall below the blank floor.",
          worst$sample, worst$n_genes_below_floor, worst$n_genes,
          worst$pct_genes_below_floor))
      }
    }
    blank_lod_genes <- .qc_blank_lod_genes(samples, blank_re)
  } else {
    blank_lod <- NULL
    blank_lod_genes <- NULL
  }

  # ---- Transcripts per unit volume ---------------------------------------
  # Raw nCount cannot tell a genuinely small cell from a large, badly imaged
  # one; dividing by the segmented volume can. Caveat worth knowing: the
  # volume comes from the same segmentation mask as the counts, so a cell
  # merged with its neighbour has roughly double of both and the ratio looks
  # perfectly normal -- this finds under-filled cells, not merges. The
  # nCount-vs-volume scatter is what shows those.
  if (!is.na(vol_col) && !is.null(scatter_df) &&
      !("transcripts_per_volume" %in% metadata_cols) &&
      any(is.finite(scatter_df$volume))) {
    ok <- is.finite(scatter_df$nCount) & is.finite(scatter_df$volume) &
      scatter_df$volume > 0 & !scatter_df$is_atac
    if (any(ok)) {
      dens_long <- data.frame(
        sample = scatter_df$sample[ok],
        metric = "transcripts_per_volume",
        value  = scatter_df$nCount[ok] / scatter_df$volume[ok],
        stringsAsFactors = FALSE)
      long_qc <- if (is.null(long_qc)) dens_long else rbind(long_qc, dens_long)
      dens_cut <- .qc_derived_cutoffs(dens_long$value, dens_long$sample,
                                      "transcripts_per_volume", mad_multiplier)
      cutoffs_df <- if (is.null(cutoffs_df)) dens_cut else
        rbind(cutoffs_df, dens_cut)
      put_cell_metric("transcripts_per_volume", dens_long$sample,
                      scatter_df$cell[ok], dens_long$value)
    }
  }

  # ---- Share of a cell's counts in its own top genes ---------------------
  # scater's pct_counts_in_top_N, computed per cell. The "Top expressed genes
  # per sample" section below is a sample-level profile: it can show that a
  # library is dominated by a handful of genes, but not WHICH cells are
  # responsible. A cell with most of its counts in twenty genes is an
  # ambient-heavy droplet or a dying cell, and it is a different population
  # from the one log10GenesPerUMI catches (that score is a ratio of totals
  # and stays respectable for a cell with many genes detected at one count
  # each). N follows `top_n_genes` so this needs no new argument. ATAC
  # samples are excluded: "share of fragments in the top twenty peaks" has no
  # comparable reading.
  topn_metric <- sprintf("pct_counts_in_top_%d", top_n_genes)
  topn_long <- if (topn_metric %in% metadata_cols) NULL else
    do.call(rbind, lapply(samples, function(s) {
    if (isTRUE(s$is_atac) || is.null(s$counts) || !nrow(s$counts)) return(NULL)
    fr <- .qc_top_count_fraction(s$counts, top_n_genes)
    if (is.null(fr)) return(NULL)
    ok <- is.finite(fr)
    if (!any(ok)) return(NULL)
    data.frame(sample = s$name, cell = colnames(s$counts)[ok],
               metric = topn_metric, value = fr[ok],
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (!is.null(topn_long) && nrow(topn_long)) {
    put_cell_metric(topn_metric, topn_long$sample, topn_long$cell,
                    topn_long$value)
    topn_cut <- .qc_derived_cutoffs(topn_long$value, topn_long$sample,
                                    topn_metric, mad_multiplier)
    cutoffs_df <- if (is.null(cutoffs_df)) topn_cut else
      rbind(cutoffs_df, topn_cut)
    topn_long <- topn_long[, c("sample", "metric", "value"), drop = FALSE]
    long_qc <- if (is.null(long_qc)) topn_long else rbind(long_qc, topn_long)
  }

  # ---- Shared peak-set support (ATAC) ------------------------------------
  # Not "peaks per sample": CreateATACObjects() deliberately builds ONE
  # combined peak set across samples, so a per-sample peak count is identical
  # by construction and tells you nothing. What does vary is how much of that
  # shared set each sample actually supports -- a shallow or low-complexity
  # library leaves a large share of the common peaks empty, which is a depth
  # problem worth catching before integration rather than after.
  peak_support <- .qc_peak_support(samples)

  # ---- Cell cycle (if Phase column exists in any sample) -----------------
  cc_df <- do.call(rbind, lapply(samples, function(s) {
    if (!"Phase" %in% colnames(s$md)) return(NULL)
    tab <- table(s$md$Phase, useNA = "ifany")
    data.frame(
      sample = s$name,
      phase  = names(tab),
      n      = as.integer(tab),
      prop   = as.numeric(tab) / max(1, sum(tab)),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }))
  if (!is.null(cc_df) && nrow(cc_df) == 0) cc_df <- NULL

  # ---- Doublet summary ---------------------------------------------------
  doublet_summary <- NULL
  if (!is.null(doublet_col)) {
    has_d <- vapply(samples, function(s) doublet_col %in% colnames(s$md),
                    logical(1))
    if (any(has_d)) {
      doublet_summary <- do.call(rbind, lapply(samples[has_d], function(s) {
        tab <- table(s$md[[doublet_col]])
        # Name-based lookup with an explicit 0 fallback -- table()[missing
        # name] returns NA rather than 0, so a sample with e.g. no doublets
        # at all (a "Doublet" level never observed) would otherwise report
        # NA doublets/pct_doublet instead of the correct 0.
        n_singlet <- if ("Singlet" %in% names(tab)) as.integer(tab["Singlet"]) else 0L
        n_doublet <- if ("Doublet" %in% names(tab)) as.integer(tab["Doublet"]) else 0L
        data.frame(
          sample      = s$name,
          singlet     = n_singlet,
          doublet     = n_doublet,
          pct_doublet = round(100 * n_doublet / sum(tab), 2),
          stringsAsFactors = FALSE
        )
      }))
      rownames(doublet_summary) <- NULL
    }
  }

  # ---- Edge spots / tissue holes ----------------------------------------
  # Ring columns from detect_fov_edges() / detect_tissue_holes(): 0 = not
  # flagged, 1 = first ring, 2 = second ring, ...
  edge_summary <- .qc_layer_summary(samples, edge_col, "edge")
  hole_summary <- .qc_layer_summary(samples, hole_col, "hole")
  fold_summary <- .qc_layer_summary(samples, fold_col, "fold")
  keep_summary <- .qc_keep_summary(samples, edge_col, hole_col, fold_col)
  edge_msg <- if (is.null(edge_col)) "Skipped (edge_col = NULL)." else
    sprintf("No '%s' column in any sample. Run detect_fov_edges() to add it (or set edge_col).", edge_col)
  fold_msg <- if (is.null(fold_col)) "Skipped (fold_col = NULL)." else
    sprintf("No %s column in any sample. Run detect_tissue_folds() to add it (or set fold_col).", fold_col)
  hole_msg <- if (is.null(hole_col)) "Skipped (hole_col = NULL)." else
    sprintf("No '%s' column in any sample. Run detect_tissue_holes() to add it (or set hole_col).", hole_col)

  # ---- Pseudobulk sample-sample correlation -----------------------------
  # ATAC samples excluded -- peak coordinates aren't the same genomic unit
  # as genes, and different samples' peak sets (even after CreateATACObjects()'s
  # shared-peak-set construction) aren't guaranteed comparable the same way
  # gene symbols are across arbitrary RNA samples, so this section only ever
  # correlates the RNA (or other gene-indexed) samples in a mixed list.
  cor_mat <- NULL
  rna_samples <- samples[!vapply(samples, function(s) isTRUE(s$is_atac), logical(1))]
  if (length(rna_samples) >= 2) {
    have_counts <- vapply(rna_samples, function(s) !is.null(s$counts), logical(1))
    if (all(have_counts)) {
      gene_sets    <- lapply(rna_samples, function(s) rownames(s$counts))
      common_genes <- Reduce(intersect, gene_sets)
      if (length(common_genes) >= 100) {
        pb <- vapply(rna_samples, function(s) {
          Matrix::rowSums(s$counts[common_genes, , drop = FALSE])
        }, FUN.VALUE = numeric(length(common_genes)))
        colnames(pb) <- names(rna_samples)
        # CPM-like normalization, then log1p
        size_factors <- colSums(pb)
        size_factors[size_factors == 0] <- 1
        pb_norm <- log1p(t(t(pb) / (size_factors / 1e4)))
        cor_mat <- stats::cor(pb_norm, method = "pearson")
      }
    }
  }

  # ---- Spatial QC --------------------------------------------------------
  # Detect whether *any* sample has any spatial images attached. Avoids the
  # `make.unique(NULL)` crash that fires when no sample is spatial.
  spatial_df <- NULL
  has_images <- any(vapply(samples,
                           function(s) length(s$images) > 0,
                           logical(1)))
  if (has_images) {
    spatial_df <- do.call(rbind, lapply(samples, function(s) {
      do.call(rbind, lapply(names(s$images), function(img_name) {
        coords <- tryCatch(
          Seurat::GetTissueCoordinates(s$images[[img_name]], which = "centroids"),
          error = function(e) NULL
        )
        if (is.null(coords)) return(NULL)
        coords <- as.data.frame(coords)
        if (all(c("imagecol", "imagerow") %in% colnames(coords))) {
          coords$x <- coords$imagecol; coords$y <- coords$imagerow
        }
        if (!all(c("x", "y") %in% colnames(coords))) return(NULL)
        if (!"cell" %in% colnames(coords)) coords$cell <- rownames(coords)
        # Only keep cells that belong to this sample
        keep <- coords$cell %in% s$cells
        coords <- coords[keep, c("cell", "x", "y"), drop = FALSE]
        if (!nrow(coords)) return(NULL)
        # Attach QC metrics
        for (mc in intersect(metadata_cols, colnames(s$md))) {
          coords[[mc]] <- s$md[coords$cell, mc]
        }
        # Edge/hole rings under fixed names (NA when the sample lacks the
        # column) so rbind() across samples always sees the same columns.
        for (lc in list(c("qc_edge_layer", edge_col), c("qc_hole_layer", hole_col),
                        c("qc_fold_layer", fold_col))) {
          has <- length(lc) == 2 && lc[2] %in% colnames(s$md)
          coords[[lc[1]]] <- if (has) suppressWarnings(as.integer(s$md[coords$cell, lc[2]])) else NA_integer_
        }
        # What counts as one contiguous piece of tissue, for the spacing
        # metric. A slide carrying several serial sections is one image
        # holding several pieces, so grouping by image would measure across
        # the gaps between them. Falls back to the sample name, which is
        # what the grouping was before.
        coords$qc_section <- if (!is.null(section_col) &&
                                 section_col %in% colnames(s$md))
          as.character(s$md[coords$cell, section_col]) else s$name
        coords$sample <- s$name
        coords$image  <- img_name
        coords
      }))
    }))
    if (!is.null(spatial_df) && nrow(spatial_df) == 0) spatial_df <- NULL
  }

  # ---- Local cell spacing -------------------------------------------------
  # Distance from each cell to its 6th-nearest neighbour, per image. Both
  # tails are informative and neither is visible in any count-based metric:
  # an implausibly small spacing is over-segmentation (one nucleus split into
  # several "cells", which then share one nucleus's transcripts), while a
  # large one marks a tear, a fold edge or detached tissue. RANN is already a
  # hard dependency (detect_fov_edges, detect_tissue_holes), so this costs no
  # new package. Units are whatever the coordinates are in -- microns on
  # Xenium/MERSCOPE, pixels on Visium -- so compare samples, not absolutes.
  spatial_extra <- character(0)
  neighbor_grid <- FALSE
  neighbor_modal_share <- NA_real_
  if (!is.null(spatial_df)) {
    nn_group <- paste(spatial_df$qc_section, spatial_df$image, sep = "\r")
    n_pieces <- length(unique(nn_group))
    if (!("neighbor_distance" %in% metadata_cols) &&
        n_pieces > length(unique(spatial_df$image))) {
      message("--- neighbor_distance: measuring spacing within ", n_pieces,
              " section(s) across ", length(unique(spatial_df$image)),
              " image(s) ---")
    }
    nn_d <- if ("neighbor_distance" %in% metadata_cols) NULL else
      .qc_neighbor_distance(spatial_df, k = 6, group = nn_group)
    if (!is.null(nn_d) && any(is.finite(nn_d))) {
      spatial_df$neighbor_distance <- nn_d
      spatial_extra <- c(spatial_extra, "neighbor_distance")
      # Grid platforms (Visium, Visium HD) place spots or bins on a fixed
      # lattice, so the k-th nearest neighbour is the same distance for
      # every interior spot and the distribution is a spike. Detect that
      # from the data rather than from a platform name: if most values sit
      # on one number, this is a lattice, the MAD is zero, and a MAD-based
      # cutoff on it cannot filter anything. The metric still marks edge
      # and hole-adjacent spots, which have fewer neighbours to measure to
      # -- it is the cutoff that is meaningless, not the values. Say so in
      # the report rather than leaving a flat violin unexplained.
      neighbor_modal_share <- .qc_grid_share(nn_d)
      neighbor_grid <- isTRUE(neighbor_modal_share > 0.4)
      if (neighbor_grid) {
        message(sprintf(
          "--- neighbor_distance: %.0f%% of spots share one spacing (%.3g) ---",
          100 * neighbor_modal_share,
          stats::median(nn_d[is.finite(nn_d)])))
        message("    This is a grid platform (Visium / Visium HD), so the ",
                "metric has no usable cutoff. Use the edge and hole ",
                "sections instead; it is informative on segmentation-based ",
                "platforms (Xenium, MERSCOPE, CosMx).")
      }
      ok <- is.finite(nn_d)
      nn_long <- data.frame(sample = spatial_df$sample[ok],
                            metric = "neighbor_distance",
                            value  = nn_d[ok], stringsAsFactors = FALSE)
      put_cell_metric("neighbor_distance", spatial_df$sample[ok],
                      spatial_df$cell[ok], nn_d[ok])
      nn_cut <- .qc_derived_cutoffs(nn_long$value, nn_long$sample,
                                    "neighbor_distance", mad_multiplier)
      cutoffs_df <- if (is.null(cutoffs_df)) nn_cut else rbind(cutoffs_df, nn_cut)
      long_qc <- if (is.null(long_qc)) nn_long else rbind(long_qc, nn_long)
    }
  }

  # Which metrics get a spatial map. The map used to be hardcoded to
  # intersect(metadata_cols, ...)[1] -- in practice always nFeature -- even
  # though spatial_df already carries every requested metric.
  spatial_metric_list <- character(0)
  if (!is.null(spatial_df)) {
    avail <- intersect(c(metadata_cols, spatial_extra), colnames(spatial_df))
    if (is.null(spatial_metrics)) {
      spatial_metric_list <- c(grep("^nFeature", avail, value = TRUE)[1],
                               grep("^nCount",   avail, value = TRUE)[1])
    } else {
      missing_sm <- setdiff(spatial_metrics, avail)
      if (length(missing_sm)) {
        message("--- Not drawing spatial maps for (not present on these ",
                "samples): ", paste(missing_sm, collapse = ", "), " ---")
      }
      spatial_metric_list <- intersect(spatial_metrics, avail)
    }
    spatial_metric_list <- unique(stats::na.omit(spatial_metric_list))
    # Never end up with nothing to draw when there is spatial data to draw.
    if (!length(spatial_metric_list) && length(avail)) {
      spatial_metric_list <- avail[1]
    }
  }

  # ---- Optionally log10-transform heavy-tailed metrics ------------------
  # Count distributions (nCount_*) routinely span 2-3 orders of magnitude;
  # plotting them on a linear axis squeezes 90 percent of cells into a thin
  # strip at the bottom. Auto-transform any metric whose max/median exceeds
  # `log_threshold`. The metric name is suffixed with " (log10)" so the
  # axis labels reflect what's actually shown.
  #
  # Runs here, after every derived metric has been appended, rather than
  # straight after long_qc is first built: metrics added later
  # (percent.blank, transcripts_per_volume, neighbor_distance,
  # pct_counts_in_top_N) have tails every bit as heavy as nCount's, and used
  # to miss this pass entirely. Only long_qc is touched -- cutoffs_df,
  # summary_df and cell_qc stay on the raw scale, which is what
  # ApplyQCFilters() needs.
  if (isTRUE(log_skewed) && !is.null(long_qc)) {
    metric_skew <- vapply(unique(long_qc$metric), function(m) {
      v <- long_qc$value[long_qc$metric == m]
      v <- v[is.finite(v) & v > 0]
      if (length(v) < 10) return(FALSE)
      med <- stats::median(v)
      if (med <= 0) return(FALSE)
      (max(v) / med) > log_threshold
    }, logical(1))
    metrics_to_log <- names(metric_skew)[metric_skew]
    if (length(metrics_to_log)) {
      message("Log10-transforming heavy-tailed metric(s): ",
              paste(metrics_to_log, collapse = ", "))
      for (m in metrics_to_log) {
        # log10(1+x), not log10(x) restricted to value > 0 -- metrics like
        # percent.hb/percent.rb legitimately have many exact zeros; the old
        # `value > 0` mask log10-transformed only the positive values and
        # left zeros untouched at their original scale, mixing an
        # untransformed 0 in with log10-of-positive values on what's now
        # labeled a "(log10)" axis -- a broken/misleading combined scale.
        # log10(1+0) = 0, so zeros land at a sensible point on the
        # transformed scale too.
        idx <- long_qc$metric == m & long_qc$value >= 0
        long_qc$value[idx] <- log10(1 + long_qc$value[idx])
        long_qc$metric[long_qc$metric == m] <- paste0(m, " (log10)")
      }
    }
  }

  # ---- Joint survival across all cutoffs ---------------------------------
  # cutoffs_df reports pct_pass one metric at a time, but nobody filters one
  # metric at a time. Two metrics each keeping 95% of cells keep anywhere
  # between 90% and 95% jointly depending on how far their tails overlap,
  # and the per-metric table cannot distinguish those. This is the number
  # ApplyQCFilters() will actually produce, plus which metric is doing the
  # cutting -- including how many cells each metric is solely responsible
  # for losing, which is what says whether dropping a cutoff would get
  # anything back.
  fail_all      <- .qc_fail_counts(cell_qc, cutoffs_df)
  survival_df   <- NULL
  waterfall_df  <- NULL
  if (!is.null(fail_all)) {
    survival_df  <- .qc_survival(cell_qc, fail_all)
    waterfall_df <- .qc_waterfall(fail_all, cell_qc)
  }

  # ---- Note for metrics that are flat everywhere --------------------------
  # Built here rather than in the Rmd because the wording depends on which
  # metrics are involved, and because a flat violin with no explanation
  # reads like a broken render rather than a property of the platform.
  flat_metrics <- .qc_flat_metrics(cutoffs_df)
  flat_note <- .qc_flat_note(
    flat_metrics, mad_multiplier,
    neighbor_grid = neighbor_grid,
    modal_share   = neighbor_modal_share,
    spacing       = if (!is.null(spatial_df) &&
                        "neighbor_distance" %in% colnames(spatial_df))
      stats::median(spatial_df$neighbor_distance, na.rm = TRUE) else NA_real_)

  # ---- Per-sample triage --------------------------------------------------
  # Thirty-six violins is not a review, it is a wall. Compare each sample's
  # own median against the cohort's, in MADs of the across-sample spread, and
  # name the ones that stand out. Needs enough samples for a cohort MAD to
  # mean anything, so it is skipped below four.
  triage_df <- .qc_triage(summary_df, metadata_cols, mad_multiplier)

  # ---- Multiome: RNA against ATAC on the same cells -----------------------
  # Only possible when one object carries both assays, and not reachable from
  # any single-assay metric: a cell with healthy RNA and almost no ATAC (or
  # the reverse) is a barcode-matching or nuclei-integrity problem, not a
  # cell that fails any one threshold.
  multiome_df <- .qc_multiome_frame(samples, gene_assays, atac_assays)

  # ---- Compute dynamic figure heights for facetted panels ---------------
  # Each top-genes panel needs enough vertical room to render `top_n_genes`
  # gene labels along the y-axis after coord_flip. Cap panels per row at 3
  # so each panel stays wide enough to read.
  if (!is.null(top_genes_df)) {
    n_smp        <- length(unique(top_genes_df$sample))
    top_ncol     <- min(3, n_smp)
    top_nrow     <- ceiling(n_smp / top_ncol)
    # ~0.18 in per gene label + 0.8 in for axis/title/padding
    # Capped the way the violin, cell-count and correlation figures already
    # are. Without it 36 samples asked for a 52.8-inch figure: three times
    # the height of a window, and a raster that size holding every point in
    # the data is what turns a report into something nobody can open.
    top_genes_fig_h <- max(4, top_nrow * (top_n_genes * 0.18 + 0.8))
    if (top_genes_fig_h > 30) {
      message("--- Top-expressed-genes figure capped at 30in (wanted ",
              sprintf("%.0f", top_genes_fig_h), "in for ", n_smp,
              " samples); gene labels will be dense. Lower `top_n_genes`, ",
              "or split the report, to make it readable. ---")
      top_genes_fig_h <- 30
    }
  } else {
    top_ncol        <- 1
    top_genes_fig_h <- 4
  }

  # QC distribution (violin) and density-overlay panels facet by metric
  # (one panel per metadata_cols entry, plus the complexity score when
  # present) with ncol = 1, so panel count grows with the number of
  # metrics requested -- previously fig.height was fixed (5in / 4in)
  # regardless of that count, so the default 5 metadata_cols plus the
  # auto-added complexity score (6 panels stacked in one column) each got
  # well under 1in of height. Scale height by facet count instead, same
  # approach as top_genes_fig_h/spatial_fig_h above/below; floored at the
  # original fixed values so a report with only a couple of metrics is
  # unaffected.
  n_qc_metrics  <- if (!is.null(long_qc)) length(unique(long_qc$metric)) else 1
  density_fig_h <- max(4, n_qc_metrics * 1.1 + 0.8)

  # ---- Many-sample layout ------------------------------------------------
  # Figure heights above scale with panel count, but the width has always
  # been fixed at fig.width = 9. Past a dozen samples that leaves each one a
  # quarter inch: 45-degree names overlap, the leftmost runs off the left of
  # the device and is clipped mid-word, and bar value labels collide. Past
  # that threshold the sample axis moves to y instead, which gives every
  # name the full width of the column and grows the figure downwards --
  # something the page already scrolls.
  n_samples    <- nrow(summary_df)
  flip_samples <- n_samples > 12

  # Long sample names are usually mostly shared boilerplate
  # ("M303agedfemale1_sec1", "M303youngmale2_sec5"). Dropping the common
  # prefix on the axis buys back real space; the tables keep the full names.
  if (flip_samples) {
    .lab <- .qc_short_labels(summary_df$sample)
    sample_labels  <- .lab$labels
    dropped_prefix <- .lab$dropped
  } else {
    sample_labels  <- stats::setNames(summary_df$sample, summary_df$sample)
    dropped_prefix <- ""
  }
  label_caption <- if (nzchar(dropped_prefix)) {
    sprintf("Sample names shown without their shared prefix \"%s\".", dropped_prefix)
  } else {
    NULL
  }

  # Violin + boxplot needs a bit more room per panel than a density curve
  # (boxplot outliers, per-sample axis category labels). Once flipped, each
  # facet's height is set by the sample count rather than the metric count.
  vln_fig_h <- if (flip_samples) {
    min(40, n_qc_metrics * (n_samples * 0.16 + 1.0) + 0.6)
  } else {
    max(5, n_qc_metrics * 1.4 + 1.0)
  }
  counts_fig_h <- if (flip_samples) {
    min(26, max(3.5, n_samples * 0.22 + 1.2))
  } else {
    3.5
  }

  # Order the correlation heatmap by similarity so any block structure is
  # visible, and drop the per-cell numbers once there are more than can be
  # read: 36 samples is 1296 labels inside a 9-inch figure, which renders as
  # a solid wall of digits.
  cor_show_text <- !is.null(cor_mat) && nrow(cor_mat) <= 15
  cor_fig_h     <- 5
  if (!is.null(cor_mat)) {
    if (nrow(cor_mat) > 2) {
      ord <- tryCatch(stats::hclust(stats::as.dist(1 - cor_mat))$order,
                      error = function(e) seq_len(nrow(cor_mat)))
      cor_mat <- cor_mat[ord, ord, drop = FALSE]
    }
    if (nrow(cor_mat) > 12) cor_fig_h <- min(20, nrow(cor_mat) * 0.25 + 2)
  }

  # Spatial layout: cap columns per row and scale strip text so FOV names
  # don't get truncated when there are many panels. With more panels per
  # row, each strip is narrower, so we shrink the font.
  #
  # Figure height needs to match what `theme(aspect.ratio = 1)` will
  # actually consume — square panels of width fig.width/ncol stacked
  # `nrow` deep, plus a small buffer for the title / legend / strips.
  # Over-allocating fig.height shows up as huge whitespace before/after
  # the figure in the rendered HTML.
  spatial_ncol        <- 1L
  spatial_fig_h       <- 6
  spatial_strip_size  <- 11
  spatial_facet_var   <- NA_character_
  section_labels      <- NULL
  section_label_size  <- 2.4
  fig_w               <- 9   # matches the chunk-level fig.width default
  if (!is.null(spatial_df)) {
    facet_var <- if (length(unique(spatial_df$image)) > 1) "image" else "sample"
    spatial_facet_var <- facet_var
    n_facets  <- length(unique(spatial_df[[facet_var]]))
    spatial_ncol       <- min(spatial_max_cols, max(1L, n_facets))
    spatial_nrow       <- ceiling(n_facets / spatial_ncol)
    # Effective per-panel side after axis/legend overhead (~0.5 in).
    panel_in <- max(2, (fig_w - 0.5) / spatial_ncol)
    # +1.5 in for title + subtitle + legend + strip strip.
    spatial_fig_h      <- panel_in * spatial_nrow + 1.5
    # Same cap, and it matters more here: every metric costs a per-cell map
    # AND a binned map, and the edge, hole and QC-failed maps are the same
    # shape again -- so an uncapped height is paid seven times over.
    if (spatial_fig_h > 30) {
      message("--- Spatial figures capped at 30in (wanted ",
              sprintf("%.0f", spatial_fig_h), "in for ", n_facets,
              " panels at ", spatial_ncol, " per row). Raise ",
              "`spatial_max_cols` for shorter figures with smaller panels, ",
              "or report fewer sections at once. ---")
      spatial_fig_h <- 30
    }
    # Font size: 1 col -> 14pt; each extra col drops 2pt; floor at 7pt.
    spatial_strip_size <- max(7, 16 - 2 * spatial_ncol)
    # Tags naming the individual sections inside a panel. NULL unless some
    # panel holds more than one, so single-section platforms are unchanged.
    section_labels     <- .qc_section_labels(spatial_df, facet_var)
    section_label_size <- max(1.7, 0.22 * spatial_strip_size)
    if (!is.null(section_labels)) {
      message("--- Labelling ", nrow(section_labels), " section(s) inside ",
              length(unique(section_labels$facet)), " ", facet_var, " panel(s) ---")
    }
  }

  # ---- Binned spatial maps and QC-failure map ----------------------------
  spatial_bins <- .qc_spatial_bins(spatial_df, spatial_metric_list)

  # How evenly a metric is spread across one section. A per-cell map at
  # 100k cells is a solid wash of colour and a dim quadrant can hide in it;
  # the tile medians already computed above make the same thing a number.
  # Dispersion is IQR/median across tiles, which is scale-free, so sections
  # with different overall depth stay comparable.
  spatial_uniformity <- .qc_spatial_uniformity(spatial_bins)

  # The QC-failure map now reads its failures from the same cell_qc pass the
  # joint-survival table uses, instead of recomputing them against whichever
  # metrics happened to be columns of spatial_df. The two therefore agree by
  # construction, and the map accounts for derived metrics (percent.blank,
  # transcripts_per_volume, the complexity score) that it previously could
  # not see at all.
  fail_metrics <- 0L
  fail_summary <- NULL
  if (!is.null(spatial_df) && !is.null(fail_all)) {
    ix <- match(cid(spatial_df$sample, spatial_df$cell), cell_qc$.cid)
    nf <- fail_all$n_fail[ix]
    nf[is.na(nf)] <- 0L
    spatial_df$qc_n_fail <- nf
    spatial_df$qc_status <- ifelse(nf > 0L, "Fails >= 1 cutoff", "Passes all")
    fail_metrics <- fail_all$n_metrics
    agg <- stats::aggregate(list(n_fail = nf > 0L),
                            by = list(sample = spatial_df$sample), FUN = sum)
    tot <- stats::aggregate(list(n_cells = nf),
                            by = list(sample = spatial_df$sample), FUN = length)
    fail_summary <- merge(tot, agg, by = "sample")
    fail_summary$pct_failing <- round(
      100 * fail_summary$n_fail / pmax(1, fail_summary$n_cells), 1)
    names(fail_summary)[names(fail_summary) == "n_fail"] <- "n_failing"
    fail_summary <- fail_summary[order(-fail_summary$pct_failing), ]
    rownames(fail_summary) <- NULL
  }

  .lmap <- function(col, legend)
    .qc_layer_map(spatial_df, col, legend, spatial_ncol, spatial_strip_size,
                  labels = section_labels, label_facet = spatial_facet_var,
                  label_size = section_label_size)
  edge_map <- if (!is.null(edge_summary) && !is.null(spatial_df))
    .lmap("qc_edge_layer", "Edge ring")
  hole_map <- if (!is.null(hole_summary) && !is.null(spatial_df))
    .lmap("qc_hole_layer", "Hole ring")
  fold_map <- if (!is.null(fold_summary) && !is.null(spatial_df))
    .lmap("qc_fold_layer", "Fold layer")

  # ---- Report chrome: modality, version, timestamp -----------------------
  # Small facts the report prints in its header strip and KPI row. Computed
  # here rather than in the Rmd because `samples` (with each element's
  # is_atac flag) isn't stashed.
  is_atac_vec <- vapply(samples, function(s) isTRUE(s$is_atac), logical(1))
  # "Multiome" means both assays on the SAME cells; "RNA + ATAC" means a
  # mixed list of separate RNA and ATAC objects. They need different readings
  # and used to be indistinguishable in the header.
  both_vec <- vapply(samples, function(s)
    !isTRUE(s$is_atac) && !is.null(s$atac_assay) && !is.na(s$atac_assay),
    logical(1))
  modality <- if (all(is_atac_vec)) "ATAC" else
    if (any(both_vec)) "Multiome" else
      if (any(is_atac_vec)) "RNA + ATAC" else "RNA"
  pkg_version <- tryCatch(
    as.character(utils::packageVersion("SingleCellTools")),
    error = function(e) NA_character_)
  generated <- format(Sys.time(), "%d %b %Y, %H:%M")

  # ---- Stash inputs for the Rmd ------------------------------------------
  data_path <- tempfile(fileext = ".rds")
  saveRDS(list(
    title            = title,
    call_text        = call_text,
    modality         = modality,
    pkg_version      = pkg_version,
    generated        = generated,
    n_samples        = n_samples,
    flip_samples     = flip_samples,
    sample_labels    = sample_labels,
    label_caption    = label_caption,
    cor_show_text    = cor_show_text,
    metadata_cols    = metadata_cols,
    long_qc          = long_qc,
    summary_df       = summary_df,
    scatter_df       = scatter_df,
    top_genes_df       = top_genes_df,
    top_ncol           = top_ncol,
    cutoffs_df         = cutoffs_df,
    cc_df              = cc_df,
    doublet_summary    = doublet_summary,
    edge_summary       = edge_summary,
    hole_summary       = hole_summary,
    fold_summary       = fold_summary,
    fold_msg           = fold_msg,
    fold_col           = fold_col,
    fold_map           = fold_map,
    keep_summary       = keep_summary,
    edge_msg           = edge_msg,
    hole_msg           = hole_msg,
    edge_col           = edge_col,
    hole_col           = hole_col,
    edge_map           = edge_map,
    hole_map           = hole_map,
    cor_mat            = cor_mat,
    spatial_df         = spatial_df,
    spatial_ncol       = spatial_ncol,
    spatial_metrics    = spatial_metric_list,
    spatial_bins       = spatial_bins,
    fail_metrics       = fail_metrics,
    fail_summary       = fail_summary,
    spatial_strip_size = spatial_strip_size,
    section_labels     = section_labels,
    section_label_facet = spatial_facet_var,
    section_label_size = section_label_size,
    survival_df        = survival_df,
    waterfall_df       = waterfall_df,
    triage_df          = triage_df,
    triage_mult        = mad_multiplier,
    peak_support       = peak_support,
    blank_lod          = blank_lod,
    blank_lod_genes    = blank_lod_genes,
    spatial_uniformity = spatial_uniformity,
    multiome_df        = multiome_df,
    topn_metric        = if (is.null(topn_long)) NULL else topn_metric,
    flat_metrics       = flat_metrics,
    flat_note          = flat_note,
    neighbor_grid      = neighbor_grid,
    neighbor_modal_share = neighbor_modal_share,
    neighbor_spacing   = if (!is.null(spatial_df) &&
                             "neighbor_distance" %in% colnames(spatial_df))
      stats::median(spatial_df$neighbor_distance, na.rm = TRUE) else NA_real_
  ), data_path)

  # ---- Build Rmd ---------------------------------------------------------
  # Backslashes in a double-quoted YAML scalar are escape characters, so a
  # Windows path has to be written with forward slashes or the header fails
  # to parse.
  yaml_path <- function(p) normalizePath(p, winslash = "/", mustWork = FALSE)
  css_path  <- system.file("rmd", "qc_report.css", package = "SingleCellTools")
  css_line  <- if (nzchar(css_path) && file.exists(css_path)) {
    sprintf("    css: \"%s\"", yaml_path(css_path))
  } else {
    # Installed without inst/rmd: the report still renders, but with
    # rmarkdown's stock styling instead of ours -- so the sidebar, header
    # strip and summary tiles are all still in the HTML, just unstyled, and
    # the result looks nothing like a report built where the file is
    # present. Say so rather than failing quietly: the usual cause is a
    # package installed from a source tree that predates inst/rmd, which
    # is invisible from the output alone.
    message("--- qc_report.css not found in the installed package; ",
            "rendering with default rmarkdown styling. ---")
    message("    Reinstall SingleCellTools from a source tree containing ",
            "inst/rmd/qc_report.css to restore the styled report.")
    character(0)
  }

  # One `###` subsection per spatial metric. The TOC is two levels deep, so
  # these don't clutter the sidebar; they still give each map an anchor.
  spatial_chunks <- if (is.null(spatial_df) || !length(spatial_metric_list)) {
    c("```{r spatial, results='asis'}",
      "skipnote('No spatial images found (skip if non-spatial data).')",
      "```")
  } else {
    unlist(lapply(seq_along(spatial_metric_list), function(i) {
      m <- spatial_metric_list[i]
      per_cell <- c(sprintf("### %s", m), "",
        sprintf("```{r spatial_%d, results='asis', fig.height=%.1f}",
                i, spatial_fig_h),
        sprintf("spatial_map(b, %s)", encodeString(m, quote = "\"")),
        "```", "")
      binned <- if (is.null(spatial_bins)) character(0) else c(
        sprintf("### %s, binned", m), "",
        sprintf("```{r spatial_bin_%d, results='asis', fig.height=%.1f}",
                i, spatial_fig_h),
        sprintf("binned_map(b, %s)", encodeString(m, quote = "\"")),
        "```", "")
      c(per_cell, binned)
    }))
  }

  # Sections that only exist when the data supports them. The established
  # sections all render unconditionally and print a skipnote when they have
  # nothing to say, which is right for anything a reader might reasonably
  # expect to find. These four are different: an scRNA report has no business
  # carrying a sidebar entry for peak-set support, and a reader scanning the
  # sidebar of a spatial report should not have to learn that "Multiome
  # coverage" is permanently empty. They are built here and spliced in below,
  # so a report that can't fill them never mentions them.
  uniformity_chunk <- if (is.null(spatial_uniformity)) character(0) else c(
    "### Tile uniformity", "",
    paste("Spread of the tile medians above, per section. `dispersion` is the",
          "inter-quartile range over the median, so sections of different",
          "depth stay comparable; `pct_weak_tiles` is the share of tiles",
          "below half that section's own median -- which is what a dim",
          "quadrant or a dropped imaging field looks like as a number."), "",
    "```{r spatial_uniformity, results='asis'}",
    "kable_html(b$spatial_uniformity)",
    "```", "")

  peak_chunk <- if (is.null(peak_support)) character(0) else c(
    "## Peak-set support", "",
    paste("`CreateATACObjects()` builds one combined peak set shared by every",
          "sample, so a per-sample peak count is identical by construction.",
          "What varies is how much of that set a sample has any evidence for:",
          "a shallow or low-complexity library leaves a large share of the",
          "common peaks empty, and that is worth catching before integration",
          "rather than after."), "",
    "```{r peak_support, results='asis'}",
    "kable_html(b$peak_support)",
    "```", "")

  blank_chunk <- if (is.null(blank_lod)) character(0) else c(
    "## Negative-control probes", "",
    paste("`percent.blank` above says how much of a cell is noise. This says",
          "whether the panel is above that noise: `blank_floor` is the 95th",
          "percentile of the negative-control probes' own mean counts per",
          "cell, and a panel gene below it is not distinguishable from a",
          "negative control in that section -- while still being normalized,",
          "scaled and clustered on as though it were signal."), "",
    "```{r blank_lod, results='asis'}",
    "kable_html(b$blank_lod)",
    "```", "",
    if (is.null(blank_lod_genes)) character(0) else c(
      "The weakest genes below the floor, per section (capped at 15 each).", "",
      "```{r blank_lod_genes, results='asis'}",
      "kable_html(b$blank_lod_genes)",
      "```", ""))

  multiome_chunk <- if (is.null(multiome_df)) character(0) else c(
    "## QC scatter (RNA vs ATAC)", "",
    paste("Both assays on the same cells. A cell with healthy RNA and almost",
          "no ATAC -- or the reverse -- is a barcode-matching or",
          "nuclei-integrity problem rather than a cell that fails any one",
          "threshold, and no single-assay metric can see it: such a cell",
          "passes every RNA cutoff, and the ATAC cutoffs were derived over",
          "the cells that have ATAC at all."), "",
    "```{r multiome_scatter, results='asis', fig.height=5}",
    "d <- b$multiome_df",
    "ggplot2::ggplot(d, ggplot2::aes(x = rna, y = atac)) +",
    "  ggplot2::geom_point(size = 0.2, alpha = 0.3) +",
    "  ggplot2::facet_wrap(~ sample) +",
    "  ggplot2::scale_x_log10() +",
    "  ggplot2::scale_y_log10() +",
    "  SingleCellTools::Ol_Reliable() +",
    "  ggplot2::labs(x = paste0(d$rna_label[1], ' (log10)'),",
    "                y = paste0(d$atac_label[1], ' (log10)'))",
    "```", "")

  rmd <- c(
    "---",
    sprintf("title: \"%s\"", title),
    "output:",
    "  html_document:",
    "    toc: true",
    "    toc_depth: 2",
    "    toc_float:",
    "      collapsed: false",
    "      smooth_scroll: true",
    "    theme: default",
    "    highlight: tango",
    "    self_contained: true",
    css_line,
    "params:",
    sprintf("  data_path: \"%s\"", yaml_path(data_path)),
    "---",
    "",
    "```{r setup, include=FALSE}",
    "knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,",
    "                      fig.width = 9, fig.height = 5)",
    "b <- readRDS(params$data_path)",
    "# Small helpers shared by the asis chunks below.",
    "esc <- function(x) { x <- as.character(x); x <- gsub('&', '&amp;', x, fixed = TRUE)",
    "  x <- gsub('<', '&lt;', x, fixed = TRUE); gsub('>', '&gt;', x, fixed = TRUE) }",
    "nm <- function(x) if (!length(x) || all(is.na(x))) '--' else",
    "  formatC(round(as.numeric(x)), format = 'd', big.mark = ',')",
    "# kable's own HTML rather than a markdown pipe table, so the result can be",
    "# wrapped in a scroll container for tables wider than the column.",
    "kable_html <- function(df) cat('<div class=\"qc-scroll\">',",
    "  paste(knitr::kable(df, row.names = FALSE, format = 'html'), collapse = '\\n'),",
    "  '</div>', sep = '\\n')",
    "# A section with nothing to show says so in a muted dashed panel, rather",
    "# than as bare console output that reads like a failed render.",
    "skipnote <- function(msg) cat(sprintf('<div class=\"qc-skip\">%s</div>', esc(msg)))",
    "# Tags naming the individual sections inside a panel. NULL unless the",
    "# report found a panel holding more than one section, so single-section",
    "# platforms draw exactly what they drew before.",
    "section_tags <- function(b, df, facet_var) {",
    "  lab <- b$section_labels",
    "  if (is.null(lab) || !nrow(lab)) return(NULL)",
    "  if (is.na(b$section_label_facet) ||",
    "      !identical(b$section_label_facet, facet_var)) return(NULL)",
    "  lab <- lab[lab$facet %in% unique(as.character(df[[facet_var]])), , drop = FALSE]",
    "  if (!nrow(lab)) return(NULL)",
    "  lab[[facet_var]] <- lab$facet",
    "  ggplot2::geom_text(data = lab,",
    "                     mapping = ggplot2::aes(x = .data[['x']], y = .data[['y']],",
    "                                            label = .data[['label']]),",
    "                     inherit.aes = FALSE, vjust = -0.9,",
    "                     size = b$section_label_size, colour = 'grey25')",
    "}",
    "# One spatial map, for one metric. Shared by the per-metric chunks the",
    "# Spatial QC section generates.",
    "spatial_map <- function(b, metric) {",
    "  df <- b$spatial_df",
    "  if (is.null(df) || !metric %in% colnames(df)) {",
    "    skipnote(sprintf('%s is not available on these samples.', metric))",
    "    return(invisible(NULL))",
    "  }",
    "  v <- suppressWarnings(as.numeric(df[[metric]]))",
    "  if (!any(is.finite(v))) {",
    "    skipnote(sprintf('No finite values for %s.', metric))",
    "    return(invisible(NULL))",
    "  }",
    "  # Clip to the 1st-99th percentile. A handful of very bright cells",
    "  # otherwise take the whole top of the colour ramp and flatten every",
    "  # real difference into the bottom of it.",
    "  qs <- stats::quantile(v, c(0.01, 0.99), na.rm = TRUE)",
    "  if (!all(is.finite(qs)) || qs[1] == qs[2])",
    "    qs <- range(v, na.rm = TRUE, finite = TRUE)",
    "  df$qc_value <- pmin(pmax(v, qs[1]), qs[2])",
    "  # Clipping leaves no zeros behind when the 1st percentile is above 0,",
    "  # so a log ramp is safe there -- and it is the only way to see",
    "  # structure when the clipped range still spans more than a decade.",
    "  use_log <- is.finite(qs[1]) && qs[1] > 0 && qs[2] / qs[1] > 10",
    "  facet_var <- if (length(unique(df$image)) > 1) 'image' else 'sample'",
    "  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y,",
    "                                        color = .data[['qc_value']])) +",
    "    ggplot2::geom_point(size = 0.3) +",
    "    section_tags(b, df, facet_var) +",
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
    "    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.02)) +",
    "    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.08))) +",
    "    (if (use_log) ggplot2::scale_color_viridis_c(trans = 'log10')",
    "     else ggplot2::scale_color_viridis_c()) +",
    "    ggplot2::theme_void() +",
    "    ggplot2::theme(aspect.ratio = 1,",
    "                   strip.text = ggplot2::element_text(size = b$spatial_strip_size)) +",
    "    ggplot2::labs(color = metric,",
    "                  caption = sprintf('Colour clipped to %s-%s (1st-99th percentile)%s.',",
    "                                    format(signif(qs[1], 3)), format(signif(qs[2], 3)),",
    "                                    if (use_log) ', log scale' else ''))",
    "  print(p)",
    "  invisible(NULL)",
    "}",
    "# Tile map from the pre-binned frame. Same clipping rule as the",
    "# per-cell map so the two are read on comparable colour ramps.",
    "binned_map <- function(b, metric) {",
    "  df <- b$spatial_bins",
    "  if (is.null(df)) { skipnote('Not enough cells per FOV to bin.'); return(invisible(NULL)) }",
    "  df <- df[df$metric == metric, , drop = FALSE]",
    "  if (!nrow(df)) { skipnote(sprintf('No tiles for %s.', metric)); return(invisible(NULL)) }",
    "  qs <- stats::quantile(df$value, c(0.01, 0.99), na.rm = TRUE)",
    "  if (!all(is.finite(qs)) || qs[1] == qs[2])",
    "    qs <- range(df$value, na.rm = TRUE, finite = TRUE)",
    "  df$qc_value <- pmin(pmax(df$value, qs[1]), qs[2])",
    "  use_log <- is.finite(qs[1]) && qs[1] > 0 && qs[2] / qs[1] > 10",
    "  facet_var <- if (length(unique(df$image)) > 1) 'image' else 'sample'",
    "  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y,",
    "                                        fill = .data[['qc_value']])) +",
    "    ggplot2::geom_tile(ggplot2::aes(width = w, height = w)) +",
    "    section_tags(b, df, facet_var) +",
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
    "    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.11))) +",
    "    (if (use_log) ggplot2::scale_fill_viridis_c(trans = 'log10')",
    "     else ggplot2::scale_fill_viridis_c()) +",
    "    ggplot2::theme_void() +",
    "    ggplot2::theme(aspect.ratio = 1,",
    "                   strip.text = ggplot2::element_text(size = b$spatial_strip_size)) +",
    "    ggplot2::labs(fill = sprintf('median\\n%s', metric),",
    "                  caption = sprintf('Median per tile, tiles of at least 3 cells. Colour clipped to %s-%s%s.',",
    "                                    format(signif(qs[1], 3)), format(signif(qs[2], 3)),",
    "                                    if (use_log) ', log scale' else ''))",
    "  print(p)",
    "  invisible(NULL)",
    "}",
    "# Where the cells outside the suggested cutoffs sit.",
    "fail_map <- function(b) {",
    "  df <- b$spatial_df",
    "  if (is.null(df) || !'qc_status' %in% colnames(df)) return(invisible(NULL))",
    "  facet_var <- if (length(unique(df$image)) > 1) 'image' else 'sample'",
    "  # Failures drawn last and larger so they aren't buried under the",
    "  # passing cells, which are the overwhelming majority.",
    "  ok   <- df[df$qc_status == 'Passes all', , drop = FALSE]",
    "  bad  <- df[df$qc_status != 'Passes all', , drop = FALSE]",
    "  p <- ggplot2::ggplot(mapping = ggplot2::aes(x = x, y = y)) +",
    "    ggplot2::geom_point(data = ok, colour = '#d7dae0', size = 0.25) +",
    "    ggplot2::geom_point(data = bad, colour = '#c0392b', size = 0.45) +",
    "    section_tags(b, df, facet_var) +",
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
    "    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.11))) +",
    "    ggplot2::theme_void() +",
    "    ggplot2::theme(aspect.ratio = 1,",
    "                   strip.text = ggplot2::element_text(size = b$spatial_strip_size)) +",
    "    ggplot2::labs(caption = 'Red: outside at least one suggested cutoff. Grey: passes all.')",
    "  print(p)",
    "  invisible(NULL)",
    "}",
    "```",
    "",
    "```{r chrome, results='asis'}",
    "cat('<script>\\n',",
    "    'document.addEventListener(\"DOMContentLoaded\", function () {\\n',",
    "    '  var col = document.querySelector(\".main-container > .row > div:first-child\");\\n',",
    "    '  var toc = document.getElementById(\"TOC\");\\n',",
    "    '  var hdr = document.getElementById(\"header\");\\n',",
    "    '  var meta = document.querySelector(\".qc-meta\");\\n',",
    "    '  if (meta && hdr) hdr.appendChild(meta);\\n',",
    "    '  var foot = document.querySelector(\".qc-footer\");\\n',",
    "    '  var tc = document.querySelector(\".toc-content\");\\n',",
    "    '  if (foot && tc) tc.appendChild(foot);\\n',",
    "    '  if (!col || !toc) return;\\n',",
    "    '  var t = document.querySelector(\"#header h1.title\");\\n',",
    "    '  var brand = document.createElement(\"div\");\\n',",
    "    '  brand.className = \"qc-brand\";\\n',",
    "    '  brand.innerHTML = \"<div class=\\\\\"qc-brand-mark\\\\\">SingleCellTools</div>\" +\\n',",
    "    '    \"<div class=\\\\\"qc-brand-title\\\\\"></div>\" +\\n',",
    "    '    \"<div class=\\\\\"qc-brand-sub\\\\\">Quality control report</div>\";\\n',",
    "    '  brand.querySelector(\".qc-brand-title\").textContent = t ? t.textContent : \"\";\\n',",
    "    '  col.insertBefore(brand, toc);\\n',",
    "    '  var lbl = document.createElement(\"div\");\\n',",
    "    '  lbl.className = \"qc-nav-label\"; lbl.textContent = \"Sections\";\\n',",
    "    '  col.insertBefore(lbl, toc);\\n',",
    "    '});\\n',",
    "    '</script>\\n', sep = '')",
    "chips <- sprintf('<span class=\"qc-chip\">Generated <b>%s</b></span>', esc(b$generated))",
    "if (!is.na(b$pkg_version))",
    "  chips <- c(chips, sprintf('<span class=\"qc-chip\">SingleCellTools <b>v%s</b></span>',",
    "                            esc(b$pkg_version)))",
    "chips <- c(chips, sprintf('<span class=\"qc-chip\">Assay <b>%s</b></span>', esc(b$modality)))",
    "cat('<div class=\"qc-meta\">', paste(chips, collapse = ''), '</div>', sep = '')",
    "```",
    "",
    "```{r kpis, results='asis'}",
    "s <- b$summary_df",
    "kpi <- function(label, value, note = NULL) sprintf(",
    "  '<div class=\"qc-kpi\"><div class=\"qc-kpi-label\">%s</div>",
    "<div class=\"qc-kpi-value\">%s</div>%s</div>',",
    "  esc(label), esc(value),",
    "  if (is.null(note)) '' else sprintf('<div class=\"qc-kpi-note\">%s</div>', esc(note)))",
    "cards <- c(",
    "  kpi('Samples', nrow(s)),",
    "  kpi('Cells', nm(sum(s$n_cells)),",
    "      sprintf('%s median per sample', nm(stats::median(s$n_cells)))),",
    "  # 'Genes' is wrong for a peak-indexed assay.",
    "  kpi(if (identical(b$modality, 'ATAC')) 'Peaks detected' else 'Genes detected',",
    "      nm(stats::median(s$n_genes)), 'median per sample'))",
    "if (!is.null(b$scatter_df)) {",
    "  sc <- b$scatter_df",
    "  cards <- c(cards,",
    "    kpi('Features per cell', nm(stats::median(sc$nFeature, na.rm = TRUE)), 'median'),",
    "    kpi('Counts per cell', nm(stats::median(sc$nCount, na.rm = TRUE)), 'median'))",
    "  if (any(!is.na(sc$percent.mt)))",
    "    cards <- c(cards, kpi('Mito %',",
    "      sprintf('%.1f', stats::median(sc$percent.mt, na.rm = TRUE)), 'median per cell'))",
    "}",
    "cat('<div class=\"qc-kpis\">', paste(cards, collapse = ''), '</div>', sep = '')",
    "```",
    "",
    "## Triage",
    "",
    sprintf(paste("Samples whose own median sits more than %s MADs from the",
                  "cohort's, measured in the spread across samples rather",
                  "than within one. Thirty-six violins is not a review; this",
                  "is the short list to go and look at. An empty list is the",
                  "good outcome, and a flagged sample is a question, not a",
                  "verdict -- a genuine biological difference between groups",
                  "will land here too."), format(mad_multiplier)),
    "",
    "```{r triage, results='asis'}",
    "if (is.null(b$triage_df)) {",
    "  skipnote(paste('Nothing stands out, or there are too few samples',",
    "                 '(fewer than four) for a cohort median to compare against.'))",
    "} else {",
    "  kable_html(b$triage_df)",
    "}",
    "```",
    "",
    "## Overview",
    "",
    "Cells, genes and median QC metrics for every sample in this run.",
    "",
    "```{r overview, results='asis'}",
    "kable_html(b$summary_df)",
    "```",
    "",
    "## Cell counts",
    "",
    "The quickest outlier check: a sample well below the others usually means a failed capture.",
    "",
    sprintf("```{r counts_bar, fig.height=%.1f}", counts_fig_h),
    "# Samples go on y by swapping the aesthetics, NOT via coord_flip():",
    "# geom_* auto-detect their orientation from whichever aesthetic is",
    "# discrete, and coord_flip() interacts badly with facet free scales",
    "# (see the violin chunk below).",
    "if (isTRUE(b$flip_samples)) {",
    "  # Reversed limits put the first sample at the top, where readers",
    "  # expect it, rather than at the bottom.",
    "  p <- ggplot2::ggplot(b$summary_df,",
    "                       ggplot2::aes(x = n_cells, y = sample, fill = sample)) +",
    "    ggplot2::geom_col() +",
    "    ggplot2::geom_text(ggplot2::aes(label = n_cells), hjust = -0.15, size = 2.8) +",
    "    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +",
    "    ggplot2::scale_y_discrete(labels = b$sample_labels,",
    "                              limits = rev(sort(unique(b$summary_df$sample)))) +",
    "    ggplot2::labs(x = 'Number of cells', y = NULL, caption = b$label_caption)",
    "} else {",
    "  p <- ggplot2::ggplot(b$summary_df,",
    "                       ggplot2::aes(x = sample, y = n_cells, fill = sample)) +",
    "    ggplot2::geom_col() +",
    "    ggplot2::geom_text(ggplot2::aes(label = n_cells), vjust = -0.3, size = 3) +",
    "    ggplot2::scale_x_discrete(labels = b$sample_labels) +",
    "    ggplot2::labs(x = NULL, y = 'Number of cells', caption = b$label_caption) +",
    "    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))",
    "}",
    "p + SingleCellTools::Ol_Reliable() + ggplot2::theme(legend.position = 'none')",
    "```",
    "",
    "## QC distributions",
    "",
    "Per-sample violins with an inset boxplot. Look for shifted medians, long tails or bimodality.",
    "",
    sprintf("```{r vln, results='asis', fig.height=%.1f}", vln_fig_h),
    "if (is.null(b$long_qc)) {",
    "  skipnote('No requested metadata columns were found in any object.')",
    "} else {",
    "  # Deliberately NOT coord_flip(): with facet_wrap(scales = 'free_y'),",
    "  # flipping the coordinate system leaves every panel sharing one value",
    "  # range, so a metric on a small scale collapses to a sliver against",
    "  # the largest one. Swapping which aesthetic is discrete keeps the free",
    "  # scale on the value axis, and geom_violin/geom_boxplot pick up their",
    "  # horizontal orientation from that automatically.",
    "  if (isTRUE(b$flip_samples)) {",
    "    p <- ggplot2::ggplot(b$long_qc,",
    "                         ggplot2::aes(x = value, y = sample, fill = sample)) +",
    "      ggplot2::geom_violin(scale = 'width', trim = TRUE, color = NA) +",
    "      ggplot2::geom_boxplot(width = 0.1, outlier.size = 0.2, fill = 'white') +",
    "      ggplot2::facet_wrap(~ metric, scales = 'free_x', ncol = 1) +",
    "      ggplot2::scale_y_discrete(labels = b$sample_labels,",
    "                                limits = rev(sort(unique(b$long_qc$sample))))",
    "  } else {",
    "    p <- ggplot2::ggplot(b$long_qc,",
    "                         ggplot2::aes(x = sample, y = value, fill = sample)) +",
    "      ggplot2::geom_violin(scale = 'width', trim = TRUE, color = NA) +",
    "      ggplot2::geom_boxplot(width = 0.1, outlier.size = 0.2, fill = 'white') +",
    "      ggplot2::facet_wrap(~ metric, scales = 'free_y', ncol = 1) +",
    "      ggplot2::scale_x_discrete(labels = b$sample_labels) +",
    "      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))",
    "  }",
    "  p + SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = NULL, y = NULL, caption = b$label_caption) +",
    "    ggplot2::theme(legend.position = 'none')",
    "}",
    "```",
    "",
    "```{r flatnote, results='asis'}",
    "# A panel with no width in it reads like a failed render. Say what it is.",
    "if (!is.null(b$flat_note))",
    "  cat(sprintf('<div class=\"qc-skip\">%s</div>', b$flat_note))",
    "```",
    "",
    "## QC density overlay",
    "",
    "The same metrics with every sample overlaid, which makes a sample sitting apart from the rest easier to spot.",
    "",
    sprintf("```{r density, fig.height=%.1f}", density_fig_h),
    "if (!is.null(b$long_qc)) {",
    "  p <- ggplot2::ggplot(b$long_qc, ggplot2::aes(x = value, color = sample)) +",
    "    ggplot2::geom_density(linewidth = 0.6) +",
    "    ggplot2::facet_wrap(~ metric, scales = 'free', ncol = 1) +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = NULL, y = 'Density')",
    "  # A legend with one entry per sample takes nearly half the figure",
    "  # width once there are dozens of them, squeezing the panels that carry",
    "  # the signal -- and no reader can match a curve to a name among that",
    "  # many near-identical colours anyway. Drop it and say so.",
    "  if (isTRUE(b$flip_samples)) {",
    "    p <- p + ggplot2::theme(legend.position = 'none') +",
    "      ggplot2::labs(caption = sprintf(",
    "        '%d samples overlaid; individual curves are not labelled. Use the violins above to identify a sample.',",
    "        b$n_samples))",
    "  }",
    "  p",
    "}",
    "```",
    "",
    "## QC scatter (nCount vs nFeature)",
    "",
    "Library size against features detected. Points low and to the right have few features for their depth.",
    "",
    "```{r scatter1, results='asis', fig.height=5}",
    "if (!is.null(b$scatter_df)) {",
    "  feat_lab  <- paste0(unique(b$scatter_df$feat_col),  collapse = ' / ')",
    "  count_lab <- paste0(unique(b$scatter_df$count_col), collapse = ' / ')",
    "  ggplot2::ggplot(b$scatter_df, ggplot2::aes(x = nCount, y = nFeature)) +",
    "    ggplot2::geom_point(size = 0.2, alpha = 0.3) +",
    "    ggplot2::facet_wrap(~ sample) +",
    "    ggplot2::scale_x_log10() +",
    "    ggplot2::scale_y_log10() +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = paste0(count_lab, ' (log10)'),",
    "                  y = paste0(feat_lab,  ' (log10)'))",
    "} else skipnote('No nCount* / nFeature* columns found.')",
    "```",
    "",
    "## QC scatter (percent.mt vs nFeature)",
    "",
    "Features detected against mitochondrial percentage. Cells high in mitochondrial reads and low in features are typically dying.",
    "",
    "```{r scatter2, results='asis', fig.height=5}",
    "if (!is.null(b$scatter_df) && any(!is.na(b$scatter_df$percent.mt))) {",
    "  feat_lab <- paste0(unique(b$scatter_df$feat_col), collapse = ' / ')",
    "  ggplot2::ggplot(b$scatter_df, ggplot2::aes(x = nFeature, y = percent.mt)) +",
    "    ggplot2::geom_point(size = 0.2, alpha = 0.3) +",
    "    ggplot2::facet_wrap(~ sample) +",
    "    ggplot2::scale_x_log10() +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = paste0(feat_lab, ' (log10)'), y = 'percent.mt')",
    "} else skipnote('percent.mt not present.')",
    "```",
    "",
    "## QC scatter (nCount vs volume)",
    "",
    "Segmented cell volume against transcripts captured. Large cells holding few transcripts are segmentation merges or poorly imaged tissue; genuinely small cells sit low on both axes. Raw counts alone can't separate the two.",
    "",
    "```{r scatter3, results='asis', fig.height=5}",
    "if (!is.null(b$scatter_df) && any(is.finite(b$scatter_df$volume))) {",
    "  d <- b$scatter_df[is.finite(b$scatter_df$volume) & b$scatter_df$volume > 0, ]",
    "  ggplot2::ggplot(d, ggplot2::aes(x = volume, y = nCount)) +",
    "    ggplot2::geom_point(size = 0.2, alpha = 0.3) +",
    "    ggplot2::facet_wrap(~ sample) +",
    "    ggplot2::scale_x_log10() +",
    "    ggplot2::scale_y_log10() +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = 'Cell volume (log10)', y = 'Transcripts (log10)')",
    "} else skipnote('No per-cell volume/area column found; segmentation-based platforms only.')",
    "```",
    "",
    multiome_chunk,
    "## Top expressed genes per sample",
    "",
    "A profile dominated by a handful of genes usually points to ambient RNA or a stressed library.",
    "",
    sprintf("```{r top_genes, results='asis', fig.height=%.1f}", top_genes_fig_h),
    "if (!is.null(b$top_genes_df)) {",
    "  ggplot2::ggplot(b$top_genes_df,",
    "                  ggplot2::aes(x = stats::reorder(gene, mean_expr),",
    "                               y = mean_expr, fill = sample)) +",
    "    ggplot2::geom_col() +",
    "    ggplot2::coord_flip() +",
    "    ggplot2::facet_wrap(~ sample, scales = 'free', ncol = b$top_ncol) +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::theme(legend.position = 'none',",
    "                   axis.text.y = ggplot2::element_text(size = 7)) +",
    "    ggplot2::labs(x = NULL, y = 'Mean expression')",
    "} else skipnote('No counts available (or every sample is ATAC); skipping top-gene plot.')",
    "```",
    "",
    "## Suggested filtering cutoffs",
    "",
    sprintf("Median +/- %s x MAD per sample and metric, with the cells each bound would keep. Also written beside this report as a CSV for `ApplyQCFilters()`.", format(mad_multiplier)),
    "",
    "```{r cutoffs, results='asis'}",
    "if (is.null(b$cutoffs_df)) {",
    "  skipnote('No metrics available to derive cutoffs from.')",
    "} else {",
    "  # Tolerate a cutoffs table without the column rather than killing the",
    "  # whole render over a footnote.",
    "  nd <- if ('usable' %in% colnames(b$cutoffs_df))",
    "    sum(!b$cutoffs_df$usable, na.rm = TRUE) else 0L",
    "  if (nd > 0 && length(b$flat_metrics))",
    "    cat(sprintf('<p>Flat on every sample, so never applied: %s. See the note under QC distributions.</p>',",
    "                paste0('<code>', b$flat_metrics, '</code>', collapse = ', ')))",
    "  if (nd > 0) cat(sprintf(",
    "    '<p>%d row(s) have <code>usable = FALSE</code>: the bounds collapse onto the median (a zero MAD, usually a metric that is the same value for nearly every cell), so they filter nothing and are not counted below.</p>', nd))",
    "  kable_html(b$cutoffs_df)",
    "}",
    "```",
    "",
    "### Cells surviving all cutoffs",
    "",
    paste("The table above is one metric at a time, which is not how anyone",
          "filters. Two metrics each keeping 95% of cells keep somewhere",
          "between 90% and 95% jointly, depending on how far their tails",
          "overlap, and a per-metric table cannot tell those apart. This is",
          "the number `ApplyQCFilters()` will actually produce."),
    "",
    "```{r survival, results='asis'}",
    "if (is.null(b$survival_df)) {",
    "  skipnote('No usable cutoffs to apply jointly.')",
    "} else {",
    "  cat(sprintf('<p>Against %d usable cutoff(s) per sample.</p>', b$fail_metrics))",
    "  kable_html(b$survival_df)",
    "}",
    "```",
    "",
    "### Which metric is doing the cutting",
    "",
    paste("`n_only_this` is the column that decides anything: a metric",
          "responsible for many failures but for almost none on its own is",
          "riding along with another metric, so relaxing it would get nearly",
          "nothing back. A metric with a large `n_only_this` is the one",
          "actually setting your cell count."),
    "",
    "```{r waterfall, results='asis'}",
    "if (is.null(b$waterfall_df)) {",
    "  skipnote('No usable cutoffs to attribute failures to.')",
    "} else {",
    "  kable_html(b$waterfall_df)",
    "}",
    "```",
    "",
    peak_chunk,
    "## Cell cycle",
    "",
    "Phase proportions per sample, from a `Phase` column written by cell-cycle scoring.",
    "",
    "```{r ccphase, results='asis', fig.height=3.5}",
    "if (is.null(b$cc_df)) {",
    "  skipnote('No \"Phase\" column found in any sample.')",
    "} else {",
    "  ggplot2::ggplot(b$cc_df, ggplot2::aes(x = sample, y = prop, fill = phase)) +",
    "    ggplot2::geom_col() +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +",
    "    ggplot2::labs(x = NULL, y = 'Proportion', fill = 'Phase')",
    "}",
    "```",
    "",
    "## Doublet calls",
    "",
    "Singlet and doublet counts per sample, from the column named by `doublet_col`.",
    "",
    "```{r doublets, results='asis'}",
    "if (is.null(b$doublet_summary)) {",
    "  skipnote('No doublet_finder column present in any sample.')",
    "} else {",
    "  kable_html(b$doublet_summary)",
    "}",
    "```",
    "",
    "## Edge spots",
    "",
    "Rings from `detect_fov_edges()`: 0 = interior, 1 = outermost ring, 2 = next ring, ...",
    "",
    "```{r edges, results='asis'}",
    "if (is.null(b$edge_summary)) {",
    "  skipnote(b$edge_msg)",
    "} else {",
    "  kable_html(b$edge_summary)",
    "}",
    "```",
    "",
    sprintf("```{r edges_map, fig.height=%.1f}", spatial_fig_h),
    "if (!is.null(b$edge_map)) print(b$edge_map)",
    "```",
    "",
    "## Tissue holes",
    "",
    "Rings from `detect_tissue_holes()`: 0 = not next to a hole, 1 = ring bordering a hole, ...",
    "",
    "```{r holes, results='asis'}",
    "if (is.null(b$hole_summary)) {",
    "  skipnote(b$hole_msg)",
    "} else {",
    "  kable_html(b$hole_summary)",
    "}",
    "```",
    "",
    sprintf("```{r holes_map, fig.height=%.1f}", spatial_fig_h),
    "if (!is.null(b$hole_map)) print(b$hole_map)",
    "```",
    "",
    "## Tissue folds",
    "",
    paste("Where the section folded over on itself, from",
          "`detect_tissue_folds()`: 0 = single thickness, 1 = fold core,",
          "2 = the margin where it tapers back. Found by how much tissue",
          "sits in each neighbourhood -- summed cell volume over area, an",
          "apparent thickness -- which roughly doubles in a fold.",
          "Deliberately not cell density, which cannot tell a fold from a",
          "genuinely dense region: dense anatomy is many *small* cells, so",
          "the tissue present is unchanged. Every call is a candidate",
          "rather than a verdict -- map `fold_ratio` and look before",
          "trusting one."),
    "",
    "```{r folds, results='asis'}",
    "if (is.null(b$fold_summary)) {",
    "  skipnote(b$fold_msg)",
    "} else {",
    "  kable_html(b$fold_summary)",
    "}",
    "```",
    "",
    sprintf("```{r folds_map, fig.height=%.1f}", spatial_fig_h),
    "if (!is.null(b$fold_map)) print(b$fold_map)",
    "```",
    "",
    "```{r keep, results='asis'}",
    "if (!is.null(b$keep_summary)) {",
    "  cols <- Filter(Negate(is.null), list(b$edge_col, b$hole_col, b$fold_col))",
    "  cat(sprintf('<p><b>Spots kept if every spatial filter is applied</b> (%s)</p>',",
    "              paste(sprintf('%s == 0', vapply(cols, esc, character(1))),",
    "                    collapse = ' and ')))",
    "  kable_html(b$keep_summary)",
    "}",
    "```",
    "",
    "## Sample-sample correlation (pseudobulk)",
    "",
    "Pearson correlation between per-sample pseudobulk profiles. Replicates should sit well above unrelated samples.",
    "",
    sprintf("```{r cor, results='asis', fig.height=%.1f}", cor_fig_h),
    "if (is.null(b$cor_mat)) {",
    "  skipnote('Not enough non-ATAC samples (or shared genes) for a correlation heatmap.')",
    "} else {",
    "  cm <- b$cor_mat",
    "  long <- data.frame(",
    "    sample_a = rep(rownames(cm), times = ncol(cm)),",
    "    sample_b = rep(colnames(cm), each  = nrow(cm)),",
    "    value    = as.vector(cm),",
    "    stringsAsFactors = FALSE",
    "  )",
    "  # cor_mat arrives already ordered by hclust, so hold that order.",
    "  long$sample_a <- factor(long$sample_a, levels = rownames(cm))",
    "  long$sample_b <- factor(long$sample_b, levels = rownames(cm))",
    "  p <- ggplot2::ggplot(long, ggplot2::aes(x = sample_a, y = sample_b, fill = value)) +",
    "    ggplot2::geom_tile() +",
    "    ggplot2::scale_fill_gradient2(midpoint = mean(long$value, na.rm = TRUE),",
    "                                  low = 'blue', mid = 'white', high = 'red') +",
    "    ggplot2::scale_x_discrete(labels = b$sample_labels) +",
    "    ggplot2::scale_y_discrete(labels = b$sample_labels) +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +",
    "    ggplot2::labs(x = NULL, y = NULL, fill = 'Pearson r', caption = b$label_caption)",
    "  if (isTRUE(b$cor_show_text))",
    "    p <- p + ggplot2::geom_text(ggplot2::aes(label = sprintf('%.2f', value)), size = 3)",
    "  p",
    "}",
    "```",
    "",
    "## Spatial QC",
    "",
    "One panel per FOV, one map per metric. Colour is clipped to the 1st-99th percentile of each metric so a few very bright cells don't flatten the rest.",
    "",
    spatial_chunks,
    "",
    uniformity_chunk,
    blank_chunk,
    "## QC-failed cells",
    "",
    "Where the cells outside the suggested cutoffs sit. Failures clustered at a section edge, a fold or one region mean the cutoffs are catching an artifact rather than bad cells -- scattered failures are the normal case.",
    "",
    "```{r qc_fail_tbl, results='asis'}",
    "if (is.null(b$fail_summary)) {",
    "  skipnote('Needs both spatial coordinates and suggested cutoffs; one of them is missing.')",
    "} else {",
    "  cat(sprintf('<p>Against %d usable cutoff(s) per sample.</p>', b$fail_metrics))",
    "  kable_html(b$fail_summary)",
    "}",
    "```",
    "",
    sprintf("```{r qc_fail_map, results='asis', fig.height=%.1f}", spatial_fig_h),
    "if (!is.null(b$fail_summary)) fail_map(b)",
    "```",
    "",
    "## Run parameters",
    "",
    "The call that produced this report.",
    "",
    "```{r call, results='asis'}",
    "cat('<pre class=\"qc-call\">', esc(b$call_text), '</pre>', sep = '')",
    "```",
    "",
    "## Session info",
    "",
    "```{r session, comment=''}",
    "utils::sessionInfo()",
    "```",
    "",
    "```{r footer, results='asis'}",
    "cat(sprintf('<div class=\"qc-footer\">Generated by SingleCellTools%s on %s.</div>',",
    "            if (is.na(b$pkg_version)) '' else paste0(' v', esc(b$pkg_version)),",
    "            esc(b$generated)))",
    "```"
  )

  rmd_path <- tempfile(fileext = ".Rmd")
  writeLines(rmd, rmd_path)

  # ---- Render -------------------------------------------------------------
  output_file <- normalizePath(output_file, mustWork = FALSE)
  out_dir  <- dirname(output_file)
  out_name <- basename(output_file)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  # ---- Make sure a bitmap device actually works --------------------------
  # knitr opens png() for every figure. When the default device can't open --
  # headless macOS or an SSH session where neither quartz nor X11 is
  # available -- png() emits a warning and the figures come out through some
  # other path that compresses far worse. The render still succeeds, so the
  # only symptom is the file size: a 36-section spatial report came out at
  # 437 MB instead of ~30 MB, with nothing but
  # "unable to open connection to X11 display ''" to go on. Probe it here
  # and switch to cairo for the duration rather than let that happen
  # silently. The option is restored on exit either way.
  png_ok <- tryCatch({
    tf <- tempfile(fileext = ".png")
    grDevices::png(tf); grDevices::dev.off(); unlink(tf)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!png_ok) {
    if (isTRUE(capabilities("cairo"))) {
      message("--- Default bitmap device could not open; using cairo for ",
              "this render. ---")
      message("    Left alone this still produces a report, but the figures ",
              "compress badly and the file can be an order of magnitude ",
              "larger than it should be.")
      old_bitmap <- getOption("bitmapType")
      on.exit(options(bitmapType = old_bitmap), add = TRUE)
      options(bitmapType = "cairo")
    } else {
      warning("No working bitmap device (and cairo is unavailable), so ",
              "figures may render poorly or the report may be far larger ",
              "than expected. On a headless session try installing a cairo-",
              "capable R, or run where quartz/X11 is available.",
              call. = FALSE)
    }
  }

  message(sprintf("--- Rendering report to %s ---", output_file))
  # Best-effort: activate the `pandoc` R package's own managed pandoc binary
  # for this render, if that package is installed. rmarkdown::render()
  # requires a working pandoc on PATH (or found via RSTUDIO_PANDOC), which
  # often isn't available on an HPC compute node without a system-wide
  # install -- the `pandoc` package can download/manage its own copy
  # independent of that. Guarded behind requireNamespace() since `pandoc`
  # is a Suggests, not a hard dependency: if it's not installed, silently
  # fall back to whatever rmarkdown::render() finds on its own (unchanged
  # prior behavior).
  if (requireNamespace("pandoc", quietly = TRUE)) {
    pandoc::pandoc_activate(rmarkdown = TRUE)
  }
  rmarkdown::render(
    input       = rmd_path,
    output_file = out_name,
    output_dir  = out_dir,
    quiet       = TRUE,
    envir       = new.env()
  )

  if (!file.exists(output_file)) {
    warning("rmarkdown finished but '", output_file, "' is missing.")
  } else {
    message(sprintf("--- Wrote %s (%.1f KB) ---", output_file,
                    file.info(output_file)$size / 1024))
  }

  # ---- Sidecar: machine-readable cutoffs for ApplyQCFilters() -----------
  # Write the suggested-cutoffs table next to the HTML as CSV so it can be
  # loaded programmatically (e.g. by ApplyQCFilters) without parsing the
  # rendered report.
  if (!is.null(cutoffs_df) && nrow(cutoffs_df) > 0) {
    cutoffs_csv <- sub("\\.html?$", "", output_file, ignore.case = TRUE)
    cutoffs_csv <- paste0(cutoffs_csv, "_cutoffs.csv")
    utils::write.csv(cutoffs_df, cutoffs_csv, row.names = FALSE)
    message(sprintf("--- Wrote sidecar cutoffs to %s ---", cutoffs_csv))
  }

  invisible(output_file)
}


# ---- Internal helpers: crowded sample axes -------------------------------

# Longest common prefix of a character vector.
#' @keywords internal
#' @noRd
.qc_common_prefix <- function(x) {
  x <- as.character(x)
  if (length(x) < 2 || anyNA(x)) return("")
  n <- min(nchar(x))
  if (n < 1) return("")
  k <- 0L
  for (i in seq_len(n)) {
    if (length(unique(substr(x, i, i))) == 1L) k <- i else break
  }
  substr(x[1], 1L, k)
}

# Axis labels for a crowded sample axis. Drops a shared prefix when doing so
# leaves every name distinct and still readable, and returns a NAMED vector
# (full name -> label) for scale_*_discrete(labels = ) -- so the data, the
# tables and the sidecar CSV all keep the real sample names, and only the
# axis is shortened. Returns the dropped prefix too, so the figure can say
# what it removed rather than quietly renaming the samples.
#' @keywords internal
#' @noRd
.qc_short_labels <- function(x) {
  x    <- unique(as.character(x))
  same <- stats::setNames(x, x)
  pre  <- .qc_common_prefix(x)
  if (nchar(pre) < 3) return(list(labels = same, dropped = ""))
  short <- substring(x, nchar(pre) + 1L)
  # A prefix that leaves duplicates or near-empty labels is worse than the
  # crowding it was meant to fix.
  if (anyDuplicated(short) || any(nchar(short) < 2)) {
    return(list(labels = same, dropped = ""))
  }
  list(labels = stats::setNames(short, x), dropped = pre)
}

# Short tag for one section, given the facet it is drawn in.
#
# First choice is to drop the facet's own name, because the strip title
# already carries it: inside a panel titled M303agedfemale1, the string
# "M303agedfemale1_sec3" says nothing that "sec3" does not. Falls back to
# whatever prefix the sections share, then to the names themselves. Unlike
# .qc_short_labels() this accepts one-character results ("1".."5"), since a
# tag sits next to the tissue it names rather than alone on an axis.
#' @keywords internal
#' @noRd
.qc_section_short <- function(sections, facet) {
  s <- as.character(sections)
  facet <- as.character(facet)[1]
  if (!is.na(facet) && nchar(facet) > 0L && all(startsWith(s, facet))) {
    cand <- sub("^[._[:space:]-]+", "", substring(s, nchar(facet) + 1L))
    if (!anyDuplicated(cand) && all(nchar(cand) > 0L)) return(cand)
  }
  pre <- .qc_common_prefix(s)
  # Trim the shared prefix back to its last separator, so "brainA_rep1..3"
  # becomes "rep1".."rep3" and not a bare "1".."3". Stripping every shared
  # character maximises brevity and destroys meaning: a tag reading "3"
  # beside a piece of tissue could be anything.
  cut <- regexpr("[._[:space:]-][^._[:space:]-]*$", pre)
  if (cut > 0L) pre <- substr(pre, 1L, cut)
  if (nchar(pre) >= 3L) {
    cand <- substring(s, nchar(pre) + 1L)
    if (!anyDuplicated(cand) && all(nchar(cand) > 0L)) return(cand)
  }
  s
}

# Text tags naming the individual sections inside a spatial facet.
#
# The maps facet by image, and an image is a slide. One section per slide
# and the strip title already names it; several serial sections on one
# slide and the pieces are anonymous -- "the third one down" is not a
# section ID, and the tables above the map are keyed by names the map
# never shows. This returns one row per (facet, section) positioned just
# above that section's bounding box, so the tag sits in the gap between
# pieces and covers no cells.
#
# Returns NULL when no facet holds more than one section, which is every
# one-section-per-image platform (Xenium, Visium, most CosMx) -- those
# reports draw exactly what they drew before. Facets holding more sections
# than `max_per_facet` are skipped too: at that density the tags overlap
# each other and are worse than no tags at all.
#' @keywords internal
#' @noRd
.qc_section_labels <- function(spatial_df, facet_var = "image",
                               max_per_facet = 20L) {
  if (is.null(spatial_df) || !nrow(spatial_df)) return(NULL)
  if (!all(c("qc_section", "x", "y", facet_var) %in% colnames(spatial_df)))
    return(NULL)
  fv  <- as.character(spatial_df[[facet_var]])
  sec <- as.character(spatial_df$qc_section)
  ok  <- !is.na(fv) & !is.na(sec) &
    is.finite(spatial_df$x) & is.finite(spatial_df$y)
  if (!any(ok)) return(NULL)
  fv <- fv[ok]; sec <- sec[ok]
  xx <- spatial_df$x[ok]; yy <- spatial_df$y[ok]
  idx <- split(seq_along(fv), paste(fv, sec, sep = "\r"))
  out <- data.frame(
    facet   = vapply(idx, function(i) fv[i[1]],  character(1), USE.NAMES = FALSE),
    section = vapply(idx, function(i) sec[i[1]], character(1), USE.NAMES = FALSE),
    x       = vapply(idx, function(i) stats::median(xx[i]), numeric(1), USE.NAMES = FALSE),
    y       = vapply(idx, function(i) max(yy[i]),           numeric(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )
  n_per <- table(out$facet)
  keep  <- names(n_per)[n_per > 1L & n_per <= max_per_facet]
  out   <- out[out$facet %in% keep, , drop = FALSE]
  if (!nrow(out)) return(NULL)
  out$label <- out$section
  for (f in unique(out$facet)) {
    i <- which(out$facet == f)
    out$label[i] <- .qc_section_short(out$section[i], f)
  }
  out <- out[order(out$facet, out$section), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The geom_text layer for those tags, or NULL. `df` is whatever frame the
# map is drawing, so a facet missing from it (a metric with no tiles on one
# slide, say) contributes no label and no empty panel.
#' @keywords internal
#' @noRd
.qc_section_label_layer <- function(labels, label_facet, facet_var, df,
                                    size = 2.4) {
  if (is.null(labels) || !nrow(labels)) return(NULL)
  if (is.na(label_facet) || !identical(label_facet, facet_var)) return(NULL)
  lab <- labels[labels$facet %in% unique(as.character(df[[facet_var]])), ,
                drop = FALSE]
  if (!nrow(lab)) return(NULL)
  lab[[facet_var]] <- lab$facet
  ggplot2::geom_text(data = lab,
                     mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                            label = .data$label),
                     inherit.aes = FALSE, vjust = -0.9, size = size,
                     colour = "grey25")
}

# Cutoff rows for a derived per-cell metric, in the same shape the main
# cutoffs table uses so the two rbind cleanly. (The complexity score still
# carries its own copy of this arithmetic -- it predates the helper and is
# left alone rather than refactored under a shipped metric.)
#' @keywords internal
#' @noRd
.qc_derived_cutoffs <- function(values, sample, metric, mad_multiplier) {
  sv <- split(values, sample)
  do.call(rbind, lapply(names(sv), function(nm) {
    v   <- sv[[nm]]
    med <- stats::median(v, na.rm = TRUE)
    m   <- stats::mad(v, na.rm = TRUE)
    lo  <- max(0, med - mad_multiplier * m)
    hi  <- med + mad_multiplier * m
    n_total <- length(v)
    n_pass  <- sum(v >= lo & v <= hi, na.rm = TRUE)
    data.frame(sample = nm, metric = metric,
               median = round(med, 3), mad = round(m, 3),
               suggest_lo = round(lo, 3), suggest_hi = round(hi, 3),
               usable = .qc_cutoff_usable(lo, hi),
               n_total = n_total, n_pass = n_pass,
               pct_pass = round(100 * n_pass / max(1, n_total), 1),
               stringsAsFactors = FALSE)
  }))
}

# Is a suggested cutoff capable of filtering anything? Two ways it isn't:
# a degenerate MAD (every value identical, or a metric that is zero for
# nearly every cell) collapses lo and hi onto the median, and a missing
# bound leaves nothing to compare against. A one-sided cutoff is NOT
# degenerate: atac_aware_cutoffs sets suggest_hi = Inf on purpose, and that
# still filters on the bound that remains. Mirrors ApplyQCFilters()'s own
# skip rules, so the report never promises a filter that won't be applied.
#' @keywords internal
#' @noRd
.qc_cutoff_usable <- function(lo, hi) {
  isTRUE(!is.na(lo) && !is.na(hi) && (is.finite(lo) || is.finite(hi)) && hi > lo)
}

# Metrics with no usable cutoff on ANY sample -- i.e. ones that are flat
# everywhere, not merely degenerate on one sample. These still get plotted,
# so a reader meets a violin with no width in it and deserves to be told
# why rather than left to wonder whether the render broke.
#' @keywords internal
#' @noRd
.qc_flat_metrics <- function(cutoffs_df) {
  if (is.null(cutoffs_df) || !"usable" %in% colnames(cutoffs_df)) return(character(0))
  by_metric <- split(cutoffs_df$usable, cutoffs_df$metric)
  names(by_metric)[!vapply(by_metric, function(u) any(u %in% TRUE), logical(1))]
}

# Share of values sitting on the single most common spacing. On a grid
# platform (Visium, Visium HD) every interior spot has the same k-th nearest
# neighbour distance, so this is near 1; on a segmentation-based platform
# spacing genuinely varies and it is small. Detecting the lattice from the
# data beats keying off a platform name, which the object may not carry.
#' @keywords internal
#' @noRd
.qc_grid_share <- function(values) {
  v <- values[is.finite(values)]
  if (!length(v)) return(NA_real_)
  med <- stats::median(v)
  # Relative tolerance, because the spacing is in the coordinates' own units
  # -- microns, pixels or array indices, differing by orders of magnitude.
  mean(abs(v - med) <= max(1e-9, 1e-3 * abs(med)))
}

# How far a sample's median sits from the cohort's, written the way that
# reads. A percentage is the natural unit for an ordinary difference, but it
# runs away when the cohort median is near zero -- a sample at 5.6%
# hemoglobin against a cohort median of 0.02 is "28100% high", which is
# arithmetically right and useless to read. Past `fold_at` the same number
# is reported as a multiple instead ("282x"), which is what anyone would
# actually say out loud. The unit travels with each value, so a column
# holding both stays unambiguous.
#
# Only the high side switches: percentages below the median are bounded at
# -100% and stay readable all the way down, so "-99.7%" needs no help.
#' @keywords internal
#' @noRd
.qc_vs_cohort <- function(v, med, fold_at = 10) {
  vapply(v, function(x) {
    if (!is.finite(x) || !is.finite(med) || med == 0) return("--")
    r <- x / med
    if (is.finite(r) && r >= fold_at) sprintf("%sx", format(signif(r, 3), trim = TRUE))
    else sprintf("%+.1f%%", 100 * (x - med) / abs(med))
  }, character(1), USE.NAMES = FALSE)
}

# The note shown under the violins when a metric has no usable cutoff
# anywhere. Lives here rather than inline so the wording has one home, and
# so it can be checked without rendering a report.
#' @keywords internal
#' @noRd
.qc_flat_note <- function(flat_metrics, mad_multiplier, neighbor_grid = FALSE,
                          modal_share = NA_real_, spacing = NA_real_) {
  if (!length(flat_metrics)) return(NULL)
  # Worded without pronouns so one metric and several read the same; only
  # the verb has to agree.
  note <- sprintf(
    paste("%s %s no usable cutoff on any sample: the values vary so little",
          "that median +/- %s * MAD collapses onto a single point. The",
          "distribution is still plotted above, but ApplyQCFilters() does not",
          "apply a cutoff that degenerate, and those rows are excluded from",
          "the joint-survival and failure counts below."),
    paste0("<code>", flat_metrics, "</code>", collapse = ", "),
    if (length(flat_metrics) == 1) "has" else "have",
    format(mad_multiplier))
  if (isTRUE(neighbor_grid) && "neighbor_distance" %in% flat_metrics) {
    note <- paste(note, sprintf(
      paste("For <code>neighbor_distance</code> this is expected rather than a",
            "problem with the data: %.0f%% of spots sit at one spacing (%.4g),",
            "which is what a grid platform looks like -- Visium and Visium HD",
            "place spots and bins on a fixed lattice, so every interior spot",
            "has the same neighbour distance by construction. The values do",
            "still rise at section edges and around tissue holes, where there",
            "are fewer neighbours to measure to, but the Edge spots and Tissue",
            "holes sections identify those directly and more reliably. The",
            "metric earns its place on segmentation-based platforms (Xenium,",
            "MERSCOPE, CosMx), where spacing genuinely varies and an",
            "implausibly tight cluster means over-segmentation."),
      100 * modal_share, spacing))
  }
  note
}

# ---- Internal helpers: spatial binning / QC-failure ----------------------

# Bin a spatial frame into square tiles per image and take the median of each
# metric per tile. Once a section holds tens of thousands of cells every
# point is sub-pixel, so a per-cell map hides exactly the artifacts worth
# seeing -- stripes and blocks that follow the imaging fields. A tile map
# makes those obvious, and costs a few hundred tiles instead of 100k points.
# Split on sample+image, not image alone: two samples can both call an image
# "fov1".
#' @keywords internal
#' @noRd
.qc_spatial_bins <- function(spatial_df, metrics, target_bins = 35,
                             min_cells = 3) {
  if (is.null(spatial_df) || !length(metrics)) return(NULL)
  metrics <- intersect(metrics, colnames(spatial_df))
  if (!length(metrics)) return(NULL)
  grp <- paste(spatial_df$sample, spatial_df$image, sep = "\r")
  pieces <- lapply(split(seq_len(nrow(spatial_df)), grp), function(idx) {
    d  <- spatial_df[idx, , drop = FALSE]
    rx <- range(d$x, na.rm = TRUE); ry <- range(d$y, na.rm = TRUE)
    span <- max(diff(rx), diff(ry))
    if (!is.finite(span) || span <= 0) return(NULL)
    w   <- span / target_bins
    key <- paste(floor((d$x - rx[1]) / w), floor((d$y - ry[1]) / w), sep = "_")
    do.call(rbind, lapply(metrics, function(m) {
      v   <- suppressWarnings(as.numeric(d[[m]]))
      med <- tapply(v, key, stats::median, na.rm = TRUE)
      n   <- tapply(v, key, function(z) sum(is.finite(z)))
      # A tile holding one or two cells is noise, not a trend.
      keep <- which(is.finite(med) & n >= min_cells)
      if (!length(keep)) return(NULL)
      parts <- do.call(rbind, strsplit(names(med)[keep], "_", fixed = TRUE))
      data.frame(
        sample = d$sample[1], image = d$image[1], metric = m,
        x = rx[1] + (as.numeric(parts[, 1]) + 0.5) * w,
        y = ry[1] + (as.numeric(parts[, 2]) + 0.5) * w,
        w = w, value = as.numeric(med[keep]), n = as.integer(n[keep]),
        stringsAsFactors = FALSE, row.names = NULL)
    }))
  })
  out <- do.call(rbind, pieces)
  if (is.null(out) || !nrow(out)) NULL else out
}

# How many of the suggested cutoffs each cell fails. Mirrors ApplyQCFilters'
# skip rules deliberately -- a missing, inverted or degenerate cutoff filters
# nothing there, so it must not count as a failure here either, or the map
# would show cells being dropped that filtering would actually keep.
#' @keywords internal
#' @noRd
.qc_fail_counts <- function(cell_df, cutoffs_df) {
  if (is.null(cell_df) || is.null(cutoffs_df)) return(NULL)
  metrics <- intersect(unique(cutoffs_df$metric), colnames(cell_df))
  if (!length(metrics)) return(NULL)
  n_fail     <- integer(nrow(cell_df))
  per_metric <- list()
  for (m in metrics) {
    v     <- suppressWarnings(as.numeric(cell_df[[m]]))
    cut_m <- cutoffs_df[cutoffs_df$metric == m, , drop = FALSE]
    ix    <- match(cell_df$sample, cut_m$sample)
    lo    <- cut_m$suggest_lo[ix]
    hi    <- cut_m$suggest_hi[ix]
    # NOTE: this used to demand is.finite(lo) & is.finite(hi), which quietly
    # discarded every one-sided cutoff -- i.e. exactly the four ATAC metrics
    # atac_aware_cutoffs sets suggest_hi = Inf on. TSS enrichment and
    # reads-in-peaks were therefore never counted as failures on any ATAC
    # report, despite being the two metrics most worth counting there.
    usable <- !is.na(lo) & !is.na(hi) & (is.finite(lo) | is.finite(hi)) & hi > lo
    if (!any(usable, na.rm = TRUE)) next
    fail <- usable & is.finite(v) & (v < lo | v > hi)
    fail <- fail %in% TRUE
    per_metric[[m]] <- fail
    n_fail <- n_fail + as.integer(fail)
  }
  if (!length(per_metric)) return(NULL)
  list(n_fail = n_fail, n_metrics = length(per_metric),
       metrics = names(per_metric), per_metric = per_metric)
}

# Cells surviving every usable cutoff at once, per sample. This is the number
# ApplyQCFilters() will actually produce; cutoffs_df's pct_pass is one metric
# at a time and is always optimistic by comparison.
#' @keywords internal
#' @noRd
.qc_survival <- function(cell_df, fc) {
  if (is.null(cell_df) || is.null(fc)) return(NULL)
  pass <- fc$n_fail == 0L
  tot  <- stats::aggregate(list(n_cells = pass),
                           by = list(sample = cell_df$sample), FUN = length)
  kept <- stats::aggregate(list(n_pass_all = pass),
                           by = list(sample = cell_df$sample), FUN = sum)
  out <- merge(tot, kept, by = "sample")
  out$n_failing    <- out$n_cells - out$n_pass_all
  out$pct_pass_all <- round(100 * out$n_pass_all / pmax(1, out$n_cells), 1)
  out <- out[order(out$pct_pass_all), c("sample", "n_cells", "n_pass_all",
                                        "n_failing", "pct_pass_all")]
  rownames(out) <- NULL
  out
}

# Which metric is doing the cutting. `n_only_this` is the part that decides
# anything: a metric responsible for a large share of failures but for almost
# none on its own is riding along with another metric, and relaxing it would
# get nearly nothing back.
#' @keywords internal
#' @noRd
.qc_waterfall <- function(fc, cell_df) {
  if (is.null(fc) || !length(fc$per_metric)) return(NULL)
  n_cells <- length(fc$n_fail)
  out <- do.call(rbind, lapply(names(fc$per_metric), function(m) {
    f <- fc$per_metric[[m]]
    data.frame(metric       = m,
               n_failing    = sum(f),
               pct_of_cells = round(100 * sum(f) / max(1, n_cells), 2),
               n_only_this  = sum(f & fc$n_fail == 1L),
               stringsAsFactors = FALSE)
  }))
  out <- out[order(-out$n_failing), ]
  rownames(out) <- NULL
  out
}

# Samples whose own median sits far from the cohort's, in MADs of the
# across-sample spread. Needs a cohort to compare against: below `min_samples`
# the across-sample MAD is too unstable to call anything an outlier, and a
# zero MAD (every sample identical) is not a scale at all.
#' @keywords internal
#' @noRd
.qc_triage <- function(summary_df, metadata_cols, mad_multiplier = 3,
                       min_samples = 4, rel_floor = 0.05) {
  if (is.null(summary_df) || nrow(summary_df) < min_samples) return(NULL)
  cols <- intersect(c("n_cells", paste0("median_", metadata_cols)),
                    colnames(summary_df))
  out <- do.call(rbind, lapply(cols, function(cl) {
    v <- suppressWarnings(as.numeric(summary_df[[cl]]))
    if (sum(is.finite(v)) < min_samples) return(NULL)
    med <- stats::median(v, na.rm = TRUE)
    m   <- stats::mad(v, na.rm = TRUE)
    # mad() is exactly 0 whenever more than half the samples share the
    # median -- which is not a rare corner, it is what a uniform cohort with
    # one bad sample looks like (seven libraries at ~5000 cells and one at
    # 50 gives mad = 0, and the one sample worth flagging becomes invisible).
    # Fall back to the mean absolute deviation from the median, which is not
    # robust and is therefore inflated BY the outlier -- conservative, which
    # is what we want for a fallback.
    if (!is.finite(m) || m <= 0) m <- mean(abs(v - med), na.rm = TRUE)
    if (!is.finite(m) || m <= 0) return(NULL)
    z   <- (v - med) / m
    # Statistically unusual is not the same as worth walking over to look at.
    # A tight cohort makes the across-sample MAD tiny, so a sample differing
    # by one percent can sit 14 MADs out and the list fills with noise --
    # which defeats the point of a short list. Require the difference to be
    # at least `rel_floor` of the cohort median as well. A cohort median of
    # zero (percent.hb on clean samples, say) leaves no floor, which is the
    # right behaviour there: any non-zero value is worth seeing.
    hit <- which(is.finite(z) & abs(z) > mad_multiplier &
                   abs(v - med) >= rel_floor * abs(med))
    if (!length(hit)) return(NULL)
    data.frame(sample           = summary_df$sample[hit],
               metric           = sub("^median_", "", cl),
               value            = signif(v[hit], 4),
               cohort_median    = signif(med, 4),
               # Both a size and a rarity, because neither alone reads well.
               # A tight cohort can put a sample hundreds of MADs out, which
               # is true but says nothing about magnitude; vs_cohort says how
               # different it actually is, and the MAD count says whether
               # that difference is unusual for this cohort.
               vs_cohort        = .qc_vs_cohort(v[hit], med),
               mads_from_median = round(z[hit], 1),
               direction        = ifelse(z[hit] > 0, "high", "low"),
               stringsAsFactors = FALSE)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out <- out[order(-abs(out$mads_from_median)), ]
  rownames(out) <- NULL
  out
}

# Per-cell share of counts held by that cell's own top `n` features
# (scater's pct_counts_in_top_N). Works off the dgCMatrix slots directly:
# column j's stored values are x[(p[j]+1):p[j+1]], so one split plus one
# partial sort per cell covers the whole matrix without ever densifying it.
# A partial sort is used because only the SUM of the top n is needed, not
# their order. Returns NULL if the matrix can't be coerced to sparse.
#' @keywords internal
#' @noRd
.qc_top_count_fraction <- function(counts, n = 20L) {
  if (is.null(counts) || !ncol(counts)) return(NULL)
  m <- tryCatch(methods::as(counts, "dgCMatrix"), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  n   <- max(1L, as.integer(n))
  len <- diff(m@p)
  out <- rep(NA_real_, ncol(m))
  if (!any(len > 0)) return(out)
  sp  <- split(m@x, rep.int(seq_along(len), len))
  tot <- vapply(sp, sum, numeric(1))
  top <- vapply(sp, function(v) {
    if (length(v) <= n) sum(v) else -sum(sort.int(-v, partial = n)[seq_len(n)])
  }, numeric(1))
  res <- ifelse(tot > 0, 100 * top / tot, NA_real_)
  out[len > 0] <- res
  out
}

# Distance from each cell to its k-th nearest neighbour, computed per image
# so cells are never matched across sections that happen to share a
# coordinate frame. Both tails matter: implausibly small spacing is
# over-segmentation, large spacing is a tear or a detached edge.
#' @keywords internal
#' @noRd
.qc_neighbor_distance <- function(spatial_df, k = 6L, group = NULL) {
  if (is.null(spatial_df) || !nrow(spatial_df)) return(NULL)
  if (!requireNamespace("RANN", quietly = TRUE)) return(NULL)
  out <- rep(NA_real_, nrow(spatial_df))
  # `group` is what counts as one contiguous piece of tissue. It defaults to
  # sample + image, but an image is not always a piece of tissue: a slide
  # carrying several serial sections is one image holding several, and
  # SplitSections() exists precisely because of that. Measuring across a
  # section boundary finds a neighbour in the next piece of tissue, which
  # makes an edge cell read as an interior one -- blunting exactly the
  # signal this metric is for. Callers that know the section pass it in.
  grp <- if (is.null(group)) paste(spatial_df$sample, spatial_df$image, sep = "\r")
         else as.character(group)
  for (idx in split(seq_len(nrow(spatial_df)), grp)) {
    xy <- as.matrix(spatial_df[idx, c("x", "y"), drop = FALSE])
    ok <- stats::complete.cases(xy)
    if (sum(ok) < 3) next
    # k + 1 because nn2 returns the point itself as its own first neighbour.
    k_use <- min(as.integer(k), sum(ok) - 1L)
    d <- tryCatch(RANN::nn2(xy[ok, , drop = FALSE], k = k_use + 1L)$nn.dists,
                  error = function(e) NULL)
    if (is.null(d)) next
    out[idx[ok]] <- d[, ncol(d)]
  }
  out
}

# How far the panel sits above the platform's own noise floor, per sample.
# percent.blank says how much of a cell is noise; it cannot say whether a
# given gene is measurable. The floor is the 95th percentile of the blank
# probes' own mean counts per cell -- a real gene below it is not
# distinguishable from a negative control in this section, yet still goes
# through normalization and clustering as though it were signal.
#' @keywords internal
#' @noRd
.qc_blank_lod <- function(samples, blank_re) {
  out <- do.call(rbind, lapply(samples, function(s) {
    if (is.null(s$counts) || !nrow(s$counts) || !ncol(s$counts)) return(NULL)
    rows <- grep(blank_re, rownames(s$counts), ignore.case = TRUE)
    if (!length(rows) || length(rows) >= nrow(s$counts)) return(NULL)
    blank_mean <- Matrix::rowMeans(s$counts[rows, , drop = FALSE])
    gene_mean  <- Matrix::rowMeans(s$counts[-rows, , drop = FALSE])
    if (!length(gene_mean)) return(NULL)
    floor_v <- stats::quantile(blank_mean, 0.95, na.rm = TRUE, names = FALSE)
    below   <- gene_mean < floor_v
    data.frame(
      sample                = s$name,
      n_blank_probes        = length(rows),
      n_genes               = length(gene_mean),
      mean_per_blank        = signif(mean(blank_mean, na.rm = TRUE), 3),
      mean_per_gene         = signif(mean(gene_mean, na.rm = TRUE), 3),
      signal_to_noise       = signif(mean(gene_mean, na.rm = TRUE) /
                                       max(mean(blank_mean, na.rm = TRUE),
                                           .Machine$double.eps), 3),
      blank_floor           = signif(floor_v, 3),
      n_genes_below_floor   = sum(below, na.rm = TRUE),
      pct_genes_below_floor = round(100 * mean(below, na.rm = TRUE), 1),
      stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out <- out[order(-out$pct_genes_below_floor), ]
  rownames(out) <- NULL
  out
}

# The genes themselves, for the sections where any fall below the floor.
# Capped, because a badly performing panel can put hundreds here and the
# point is to name the worst, not to print the panel.
#' @keywords internal
#' @noRd
.qc_blank_lod_genes <- function(samples, blank_re, max_genes = 15L) {
  out <- do.call(rbind, lapply(samples, function(s) {
    if (is.null(s$counts) || !nrow(s$counts) || !ncol(s$counts)) return(NULL)
    rows <- grep(blank_re, rownames(s$counts), ignore.case = TRUE)
    if (!length(rows) || length(rows) >= nrow(s$counts)) return(NULL)
    blank_mean <- Matrix::rowMeans(s$counts[rows, , drop = FALSE])
    gene_mean  <- Matrix::rowMeans(s$counts[-rows, , drop = FALSE])
    floor_v <- stats::quantile(blank_mean, 0.95, na.rm = TRUE, names = FALSE)
    below   <- which(gene_mean < floor_v)
    if (!length(below)) return(NULL)
    ord <- below[order(gene_mean[below])][seq_len(min(max_genes, length(below)))]
    data.frame(sample = s$name, gene = names(gene_mean)[ord],
               mean_per_cell = signif(as.numeric(gene_mean[ord]), 3),
               blank_floor   = signif(floor_v, 3),
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out
}

# How much of the shared peak set each ATAC sample actually supports.
# CreateATACObjects() builds one combined peak set for every sample, so a
# per-sample peak COUNT is constant and meaningless; the share of that set a
# sample has any evidence for is not, and it falls with sequencing depth and
# library complexity. Counted off the sparse matrix's row indices rather than
# `counts > 0`, which would materialise a logical matrix the size of the data.
#' @keywords internal
#' @noRd
.qc_peak_support <- function(samples, min_frac = 0.01) {
  out <- do.call(rbind, lapply(samples, function(s) {
    if (!isTRUE(s$is_atac) || is.null(s$counts) || !nrow(s$counts) ||
        !ncol(s$counts)) return(NULL)
    m <- tryCatch(methods::as(s$counts, "dgCMatrix"), error = function(e) NULL)
    cells_per_peak <- if (!is.null(m)) {
      tabulate(m@i + 1L, nbins = nrow(m))
    } else {
      as.integer(Matrix::rowSums(s$counts > 0))
    }
    nc  <- ncol(s$counts)
    thr <- max(1L, ceiling(min_frac * nc))
    data.frame(
      sample                = s$name,
      n_cells               = nc,
      n_peaks_in_set        = nrow(s$counts),
      n_peaks_detected      = sum(cells_per_peak > 0L),
      pct_peaks_detected    = round(100 * mean(cells_per_peak > 0L), 1),
      n_peaks_in_1pct_cells = sum(cells_per_peak >= thr),
      pct_peaks_in_1pct_cells = round(100 * mean(cells_per_peak >= thr), 1),
      stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out <- out[order(out$pct_peaks_detected), ]
  rownames(out) <- NULL
  out
}

# How evenly a metric is spread across a section, from the tile medians
# .qc_spatial_bins() already computed. Dispersion is IQR/median, which is
# scale-free so sections of different depth stay comparable; `pct_weak_tiles`
# is the share of tiles below half the section's own tile median, which is
# what a dim quadrant or a dropped imaging field looks like numerically.
#' @keywords internal
#' @noRd
.qc_spatial_uniformity <- function(spatial_bins, weak_frac = 0.5,
                                   min_tiles = 10L) {
  if (is.null(spatial_bins) || !nrow(spatial_bins)) return(NULL)
  key <- paste(spatial_bins$sample, spatial_bins$image,
               spatial_bins$metric, sep = "\r")
  out <- do.call(rbind, lapply(split(seq_len(nrow(spatial_bins)), key), function(idx) {
    d <- spatial_bins[idx, , drop = FALSE]
    v <- d$value[is.finite(d$value)]
    if (length(v) < min_tiles) return(NULL)
    med <- stats::median(v)
    if (!is.finite(med) || med <= 0) return(NULL)
    qs <- stats::quantile(v, c(0.25, 0.75), names = FALSE)
    data.frame(sample = d$sample[1], image = d$image[1], metric = d$metric[1],
               n_tiles = length(v),
               tile_median = signif(med, 4),
               dispersion = round((qs[2] - qs[1]) / med, 3),
               pct_weak_tiles = round(100 * mean(v < weak_frac * med), 1),
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out <- out[order(-out$pct_weak_tiles, -out$dispersion), ]
  rownames(out) <- NULL
  out
}

# Per-cell RNA against ATAC, for objects carrying both assays on the same
# cells. No single-assay metric can see this failure: a cell with healthy RNA
# and almost no ATAC passes every RNA cutoff and every ATAC cutoff computed
# over the cells that have ATAC at all. Returns NULL unless both columns are
# genuinely present on the same sample.
#' @keywords internal
#' @noRd
.qc_multiome_frame <- function(samples, gene_assays, atac_assays) {
  if (!length(gene_assays) || !length(atac_assays)) return(NULL)
  out <- do.call(rbind, lapply(samples, function(s) {
    if (isTRUE(s$is_atac)) return(NULL)
    if (is.null(s$atac_assay) || is.na(s$atac_assay)) return(NULL)
    rna_col  <- paste0("nCount_", s$gene_assay)
    atac_col <- paste0("nCount_", s$atac_assay)
    if (!all(c(rna_col, atac_col) %in% colnames(s$md))) return(NULL)
    r <- suppressWarnings(as.numeric(s$md[[rna_col]]))
    a <- suppressWarnings(as.numeric(s$md[[atac_col]]))
    ok <- is.finite(r) & is.finite(a) & (r > 0 | a > 0)
    if (!any(ok)) return(NULL)
    data.frame(sample = s$name, rna = r[ok], atac = a[ok],
               rna_label = rna_col, atac_label = atac_col,
               stringsAsFactors = FALSE, row.names = NULL)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  out
}

# ---- Internal helpers: edge / hole sections ------------------------------

# Per-sample summary of a ring column (detect_fov_edges() /
# detect_tissue_holes() output: 0 = not flagged, k = k-th ring). `samples`
# is GenerateQCReport()'s internal list (each element has $name and $md).
# Samples without the column are left out; NULL if none have it (or col is
# NULL). Columns: sample, n_total, ring_1..ring_K, [n_unscored,] n_<what>,
# pct_<what>. n_unscored (NA values) only appears if any sample has NAs.
#' @keywords internal
#' @noRd
.qc_layer_summary <- function(samples, col, what) {
  if (is.null(col)) return(NULL)
  vals <- lapply(samples, function(s) {
    if (!col %in% colnames(s$md)) return(NULL)
    suppressWarnings(as.integer(s$md[[col]]))
  })
  keep <- !vapply(vals, is.null, logical(1))
  if (!any(keep)) return(NULL)
  vals  <- vals[keep]
  smps  <- samples[keep]
  k_max <- max(c(0L, unlist(lapply(vals, function(v) v[!is.na(v)]))))

  out <- do.call(rbind, lapply(seq_along(vals), function(i) {
    v <- vals[[i]]
    n <- length(v)
    flagged <- sum(v > 0, na.rm = TRUE)
    rings <- if (k_max > 0) {
      stats::setNames(as.list(tabulate(v[!is.na(v) & v > 0], nbins = k_max)),
                      paste0("ring_", seq_len(k_max)))
    } else list()
    data.frame(c(list(sample = smps[[i]]$name, n_total = n), rings,
                 list(n_unscored  = sum(is.na(v)),
                      n_flagged   = flagged,
                      pct_flagged = round(100 * flagged / max(1, n), 2))),
               stringsAsFactors = FALSE, check.names = FALSE)
  }))
  if (all(out$n_unscored == 0)) out$n_unscored <- NULL
  names(out)[names(out) == "n_flagged"]   <- paste0("n_", what)
  names(out)[names(out) == "pct_flagged"] <- paste0("pct_", what)
  rownames(out) <- NULL
  out
}

# Spots per sample that survive both filters (edge ring 0 and hole ring 0).
# Only samples that have both columns; NULL if none do.
#' @keywords internal
#' @noRd
.qc_keep_summary <- function(samples, ...) {
  # Variadic so a fourth artifact can be added without another argument:
  # every ring column works the same way, and a spot survives only if it
  # is clear of all of them. NULLs drop out, so passing an unset column
  # is the same as not passing it.
  cols <- unlist(list(...))
  cols <- cols[!vapply(cols, is.null, logical(1))]
  if (length(cols) < 2) return(NULL)
  out <- do.call(rbind, lapply(samples, function(s) {
    if (!all(cols %in% colnames(s$md))) return(NULL)
    rings <- lapply(cols, function(cl) suppressWarnings(as.integer(s$md[[cl]])))
    n  <- length(rings[[1]])
    nk <- sum(Reduce(`&`, lapply(rings, function(v) v == 0)), na.rm = TRUE)
    data.frame(sample = s$name, n_total = n, n_keep = nk,
               pct_keep = round(100 * nk / max(1, n), 2),
               stringsAsFactors = FALSE)
  }))
  if (is.null(out) || !nrow(out)) return(NULL)
  rownames(out) <- NULL
  out
}

# Spatial map of a ring column from GenerateQCReport()'s spatial_df:
# ring 0 in grey, flagged rings in reds (darkest = outermost), flagged spots
# drawn on top. NULL if the column is all NA.
#' @keywords internal
#' @noRd
.qc_layer_map <- function(spatial_df, col, legend, ncol = 3, strip_size = 11,
                          labels = NULL, label_facet = NA_character_,
                          label_size = 2.4) {
  d <- spatial_df[!is.na(spatial_df[[col]]), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  lv <- as.character(sort(unique(d[[col]])))
  d$ring <- factor(as.character(d[[col]]), levels = lv)
  flagged_lv <- setdiff(lv, "0")
  pal <- c("0" = "grey85")
  if (length(flagged_lv)) {
    pal <- c(pal, stats::setNames(
      grDevices::colorRampPalette(c("#B2182B", "#F4A582"))(length(flagged_lv)), flagged_lv))
  }
  d <- d[order(d[[col]] > 0), , drop = FALSE]      # interior first, flagged on top
  facet_var <- if (length(unique(d$image)) > 1) "image" else "sample"
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$ring)) +
    ggplot2::geom_point(size = 0.3) +
    .qc_section_label_layer(labels, label_facet, facet_var, d, label_size) +
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)),
                        scales = "free", ncol = ncol) +
    # Headroom at the top of each panel for the section tags. Harmless
    # when there are none; without it the top tag is clipped.
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.11))) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3))) +
    ggplot2::theme_void() +
    ggplot2::theme(aspect.ratio = 1,
                   strip.text = ggplot2::element_text(size = strip_size)) +
    ggplot2::labs(colour = legend)
}
