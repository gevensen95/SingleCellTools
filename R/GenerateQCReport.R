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
#' Sections included:
#' \enumerate{
#'   \item Overview table — cells, genes, median QC metrics per sample.
#'   \item Cell-count bar plot — quickest possible visual outlier check.
#'   \item Violin distributions of \code{metadata_cols} per sample.
#'   \item Density overlay — same metrics, all samples overlaid in one panel.
#'   \item QC scatters: \code{nCount_RNA} vs \code{nFeature_RNA}, and
#'     \code{percent.mt} vs \code{nFeature_RNA}.
#'   \item QC scatter: cell volume vs \code{nCount} (segmentation-based
#'     platforms only).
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
#'     every real \code{metadata_cols} metric.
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
#'     hides once each cell is sub-pixel.
#'   \item QC-failed cells: where the cells outside the suggested cutoffs
#'     sit, per sample and on the tissue. Uses the same skip rules as
#'     \code{\link{ApplyQCFilters}}, so a degenerate or missing cutoff
#'     counts as no failure.
#'   \item Run parameters — the call that produced the report.
#'   \item Session info appendix.
#' }
#'
#' \strong{Auto-detected extra metrics.} Two more per-cell metrics are
#' derived when the data supports them, and ride through the violin,
#' density and cutoff sections like any other. \code{percent.blank} is the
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
#' @param hole_col Metadata column holding hole rings, as written by
#'   \code{\link{detect_tissue_holes}} (0 = not next to a hole, 1 = ring
#'   bordering a hole, ...). Default \code{"hole_layer"}. \code{NULL} skips
#'   the section.
#' @param top_n_genes Number of top-expressed genes per sample to display.
#'   Default 20.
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
#'   \code{max / median > log_threshold}.
#' @param log_threshold Ratio threshold for triggering log transformation.
#'   Default 10 (i.e., the metric's max is more than 10x its median).
#' @param spatial_metrics Which metrics to draw spatial maps for, one map
#'   per metric under its own subheading. \code{NULL} (default) uses the
#'   resolved \code{nFeature*} and \code{nCount*} columns -- features
#'   answer \"how much was detected here\" and counts \"how much was
#'   captured here\", and the two disagreeing is itself informative. Pass a
#'   subset (or any other \code{metadata_cols} entry present on the
#'   samples, e.g. \code{\"volume\"} for MERFISH) to change that; names
#'   that aren't present are dropped with a message. Each map is a full
#'   per-cell scatter over every FOV, so each one costs real file size --
#'   this is the lever if a report gets too large to move around.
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
                             top_n_genes      = 20,
                             mad_multiplier   = 3,
                             atac_aware_cutoffs = TRUE,
                             assay            = NULL,
                             log_skewed       = TRUE,
                             log_threshold    = 10,
                             spatial_max_cols = 3,
                             spatial_metrics  = NULL,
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
  .is_chromatin_assay <- function(o, a) inherits(o[[a]], "ChromatinAssay")

  if (inherits(obj, "Seurat")) {
    src_obj <- obj
    a       <- if (is.null(assay)) Seurat::DefaultAssay(src_obj) else assay
    is_atac <- .is_chromatin_assay(src_obj, a)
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
        is_atac = is_atac
      )
    })
    names(samples) <- names(sample_to_cells)
    n_genes_per_sample <- setNames(rep(nrow(src_obj), length(samples)),
                                    names(samples))
  } else if (is.list(obj) &&
             all(vapply(obj, inherits, logical(1), "Seurat"))) {
    if (is.null(names(obj))) names(obj) <- paste0("obj_", seq_along(obj))
    samples <- lapply(names(obj), function(nm) {
      o <- obj[[nm]]
      a <- if (is.null(assay)) Seurat::DefaultAssay(o) else assay
      list(
        name    = nm,
        md      = o@meta.data,
        counts  = tryCatch(
          SeuratObject::LayerData(o, assay = a, layer = "counts"),
          error = function(e) NULL
        ),
        images  = o@images,
        cells   = colnames(o),
        is_atac = .is_chromatin_assay(o, a)
      )
    })
    names(samples) <- names(obj)
    # Seurat v5 note: nrow() on some assay classes returns a `double`, not
    # `integer`, so a strict integer(1) template fails with
    #   "values must be type 'integer', but FUN(X[[1]]) result is type 'double'"
    # Use numeric(1) which accepts both.
    n_genes_per_sample <- vapply(obj, nrow, numeric(1))
    names(n_genes_per_sample) <- names(obj)
  } else {
    stop("`obj` must be a Seurat object or a list of Seurat objects.")
  }

  # ---- Resolve metadata_cols to actual column names ---------------------
  # Substitute hardcoded nFeature_RNA / nCount_RNA with the first column
  # that matches the pattern in the data, so the report works for Spatial,
  # Xenium, ATAC, etc. without requiring the user to pass metadata_cols.
  all_cols <- unique(unlist(lapply(samples, function(s) colnames(s$md))))
  resolve_one <- function(req) {
    if (req %in% all_cols) return(req)
    if (startsWith(req, "nFeature")) {
      m <- grep("^nFeature", all_cols, value = TRUE)
      return(if (length(m)) m[1] else NA_character_)
    }
    if (startsWith(req, "nCount")) {
      m <- grep("^nCount", all_cols, value = TRUE)
      return(if (length(m)) m[1] else NA_character_)
    }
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

  if (!identical(resolved, metadata_cols)) {
    message("Resolved metadata_cols to: ",
            paste(resolved, collapse = ", "))
  }
  metadata_cols <- resolved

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

  # ---- Optionally log10-transform heavy-tailed metrics ------------------
  # Count distributions (nCount_*) routinely span 2-3 orders of magnitude;
  # plotting them on a linear axis squeezes 90 percent of cells into a thin
  # strip at the bottom. Auto-transform any metric whose max/median exceeds
  # `log_threshold`. The metric name is suffixed with " (log10)" so the
  # axis labels reflect what's actually shown.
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
    feat_col  <- grep("^nFeature", colnames(md), value = TRUE)[1]
    count_col <- grep("^nCount",   colnames(md), value = TRUE)[1]
    if (is.na(feat_col) || is.na(count_col)) return(NULL)
    data.frame(
      sample     = s$name,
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
  if (isTRUE(complexity_score) && !is.null(scatter_df)) {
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
          n_total     = n_total,
          n_pass      = n_pass,
          pct_pass    = round(100 * n_pass / max(1, n_total), 1),
          stringsAsFactors = FALSE
        )
      }))
      cutoffs_df <- if (is.null(cutoffs_df)) complexity_cutoffs else rbind(cutoffs_df, complexity_cutoffs)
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
    blank_long <- do.call(rbind, lapply(samples, function(s) {
      if (is.null(s$counts)) return(NULL)
      rows <- grep(blank_re, rownames(s$counts), ignore.case = TRUE)
      if (!length(rows)) return(NULL)
      tot <- Matrix::colSums(s$counts)
      bl  <- Matrix::colSums(s$counts[rows, , drop = FALSE])
      ok  <- is.finite(tot) & tot > 0
      if (!any(ok)) return(NULL)
      data.frame(sample = s$name, metric = "percent.blank",
                 value  = 100 * as.numeric(bl[ok]) / as.numeric(tot[ok]),
                 stringsAsFactors = FALSE)
    }))
    if (!is.null(blank_long) && nrow(blank_long)) {
      long_qc <- if (is.null(long_qc)) blank_long else rbind(long_qc, blank_long)
      blank_cut <- .qc_derived_cutoffs(blank_long$value, blank_long$sample,
                                       "percent.blank", mad_multiplier)
      cutoffs_df <- if (is.null(cutoffs_df)) blank_cut else
        rbind(cutoffs_df, blank_cut)
    }
  }

  # ---- Transcripts per unit volume ---------------------------------------
  # Raw nCount cannot tell a genuinely small cell from a large, badly imaged
  # one; dividing by the segmented volume can. Caveat worth knowing: the
  # volume comes from the same segmentation mask as the counts, so a cell
  # merged with its neighbour has roughly double of both and the ratio looks
  # perfectly normal -- this finds under-filled cells, not merges. The
  # nCount-vs-volume scatter is what shows those.
  if (!is.na(vol_col) && !is.null(scatter_df) &&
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
    }
  }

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
  keep_summary <- .qc_keep_summary(samples, edge_col, hole_col)
  edge_msg <- if (is.null(edge_col)) "Skipped (edge_col = NULL)." else
    sprintf("No '%s' column in any sample. Run detect_fov_edges() to add it (or set edge_col).", edge_col)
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
        for (lc in list(c("qc_edge_layer", edge_col), c("qc_hole_layer", hole_col))) {
          has <- length(lc) == 2 && lc[2] %in% colnames(s$md)
          coords[[lc[1]]] <- if (has) suppressWarnings(as.integer(s$md[coords$cell, lc[2]])) else NA_integer_
        }
        coords$sample <- s$name
        coords$image  <- img_name
        coords
      }))
    }))
    if (!is.null(spatial_df) && nrow(spatial_df) == 0) spatial_df <- NULL
  }

  # Which metrics get a spatial map. The map used to be hardcoded to
  # intersect(metadata_cols, ...)[1] -- in practice always nFeature -- even
  # though spatial_df already carries every requested metric.
  spatial_metric_list <- character(0)
  if (!is.null(spatial_df)) {
    avail <- intersect(metadata_cols, colnames(spatial_df))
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

  # ---- Compute dynamic figure heights for facetted panels ---------------
  # Each top-genes panel needs enough vertical room to render `top_n_genes`
  # gene labels along the y-axis after coord_flip. Cap panels per row at 3
  # so each panel stays wide enough to read.
  if (!is.null(top_genes_df)) {
    n_smp        <- length(unique(top_genes_df$sample))
    top_ncol     <- min(3, n_smp)
    top_nrow     <- ceiling(n_smp / top_ncol)
    # ~0.18 in per gene label + 0.8 in for axis/title/padding
    top_genes_fig_h <- max(4, top_nrow * (top_n_genes * 0.18 + 0.8))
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
  fig_w               <- 9   # matches the chunk-level fig.width default
  if (!is.null(spatial_df)) {
    facet_var <- if (length(unique(spatial_df$image)) > 1) "image" else "sample"
    n_facets  <- length(unique(spatial_df[[facet_var]]))
    spatial_ncol       <- min(spatial_max_cols, max(1L, n_facets))
    spatial_nrow       <- ceiling(n_facets / spatial_ncol)
    # Effective per-panel side after axis/legend overhead (~0.5 in).
    panel_in <- max(2, (fig_w - 0.5) / spatial_ncol)
    # +1.5 in for title + subtitle + legend + strip strip.
    spatial_fig_h      <- panel_in * spatial_nrow + 1.5
    # Font size: 1 col -> 14pt; each extra col drops 2pt; floor at 7pt.
    spatial_strip_size <- max(7, 16 - 2 * spatial_ncol)
  }

  # ---- Binned spatial maps and QC-failure map ----------------------------
  spatial_bins <- .qc_spatial_bins(spatial_df, spatial_metric_list)

  fail_metrics <- 0L
  fail_summary <- NULL
  if (!is.null(spatial_df) && !is.null(cutoffs_df)) {
    fc <- .qc_fail_counts(spatial_df, cutoffs_df)
    if (!is.null(fc)) {
      spatial_df$qc_n_fail <- fc$n_fail
      spatial_df$qc_status <- ifelse(fc$n_fail > 0L, "Fails >= 1 cutoff",
                                     "Passes all")
      fail_metrics <- fc$n_metrics
      agg <- stats::aggregate(list(n_fail = fc$n_fail > 0L),
                              by = list(sample = spatial_df$sample),
                              FUN = sum)
      tot <- stats::aggregate(list(n_cells = fc$n_fail),
                              by = list(sample = spatial_df$sample),
                              FUN = length)
      fail_summary <- merge(tot, agg, by = "sample")
      fail_summary$pct_failing <- round(
        100 * fail_summary$n_fail / pmax(1, fail_summary$n_cells), 1)
      names(fail_summary)[names(fail_summary) == "n_fail"] <- "n_failing"
      fail_summary <- fail_summary[order(-fail_summary$pct_failing), ]
      rownames(fail_summary) <- NULL
    }
  }

  edge_map <- if (!is.null(edge_summary) && !is.null(spatial_df))
    .qc_layer_map(spatial_df, "qc_edge_layer", "Edge ring", spatial_ncol, spatial_strip_size)
  hole_map <- if (!is.null(hole_summary) && !is.null(spatial_df))
    .qc_layer_map(spatial_df, "qc_hole_layer", "Hole ring", spatial_ncol, spatial_strip_size)

  # ---- Report chrome: modality, version, timestamp -----------------------
  # Small facts the report prints in its header strip and KPI row. Computed
  # here rather than in the Rmd because `samples` (with each element's
  # is_atac flag) isn't stashed.
  is_atac_vec <- vapply(samples, function(s) isTRUE(s$is_atac), logical(1))
  modality <- if (all(is_atac_vec)) "ATAC" else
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
    spatial_strip_size = spatial_strip_size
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
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
    "    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.02)) +",
    "    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.02)) +",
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
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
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
    "    ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                        scales = 'free', ncol = b$spatial_ncol) +",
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
    "  kpi('Genes detected', nm(stats::median(s$n_genes)), 'median per sample'))",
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
    "  kable_html(b$cutoffs_df)",
    "}",
    "```",
    "",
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
    "```{r keep, results='asis'}",
    "if (!is.null(b$keep_summary)) {",
    "  cat(sprintf('<p><b>Spots kept if both filters are applied</b> (%s == 0 and %s == 0)</p>',",
    "              esc(b$edge_col), esc(b$hole_col)))",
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
               n_total = n_total, n_pass = n_pass,
               pct_pass = round(100 * n_pass / max(1, n_total), 1),
               stringsAsFactors = FALSE)
  }))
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
.qc_fail_counts <- function(spatial_df, cutoffs_df) {
  if (is.null(spatial_df) || is.null(cutoffs_df)) return(NULL)
  metrics <- intersect(unique(cutoffs_df$metric), colnames(spatial_df))
  if (!length(metrics)) return(NULL)
  n_fail <- integer(nrow(spatial_df))
  n_used <- 0L
  for (m in metrics) {
    v     <- suppressWarnings(as.numeric(spatial_df[[m]]))
    cut_m <- cutoffs_df[cutoffs_df$metric == m, , drop = FALSE]
    ix    <- match(spatial_df$sample, cut_m$sample)
    lo    <- cut_m$suggest_lo[ix]
    hi    <- cut_m$suggest_hi[ix]
    usable <- is.finite(lo) & is.finite(hi) & hi > lo
    if (!any(usable, na.rm = TRUE)) next
    n_used <- n_used + 1L
    fail   <- usable & is.finite(v) & (v < lo | v > hi)
    n_fail <- n_fail + as.integer(fail %in% TRUE)
  }
  if (!n_used) return(NULL)
  list(n_fail = n_fail, n_metrics = n_used)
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
.qc_keep_summary <- function(samples, edge_col, hole_col) {
  if (is.null(edge_col) || is.null(hole_col)) return(NULL)
  out <- do.call(rbind, lapply(samples, function(s) {
    if (!all(c(edge_col, hole_col) %in% colnames(s$md))) return(NULL)
    e <- suppressWarnings(as.integer(s$md[[edge_col]]))
    h <- suppressWarnings(as.integer(s$md[[hole_col]]))
    n  <- length(e)
    nk <- sum(e == 0 & h == 0, na.rm = TRUE)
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
.qc_layer_map <- function(spatial_df, col, legend, ncol = 3, strip_size = 11) {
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
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)),
                        scales = "free", ncol = ncol) +
    ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3))) +
    ggplot2::theme_void() +
    ggplot2::theme(aspect.ratio = 1,
                   strip.text = ggplot2::element_text(size = strip_size)) +
    ggplot2::labs(colour = legend)
}
