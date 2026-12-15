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
#' Sections included:
#' \enumerate{
#'   \item Overview table — cells, genes, median QC metrics per sample.
#'   \item Cell-count bar plot — quickest possible visual outlier check.
#'   \item Violin distributions of \code{metadata_cols} per sample.
#'   \item Density overlay — same metrics, all samples overlaid in one panel.
#'   \item QC scatters: \code{nCount_RNA} vs \code{nFeature_RNA}, and
#'     \code{percent.mt} vs \code{nFeature_RNA}.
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
#'   \item Spatial QC maps per FOV (if \code{obj@images} is populated).
#'   \item Run parameters — the call that produced the report.
#'   \item Session info appendix.
#' }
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
  # Violin + boxplot needs a bit more room per panel than a density curve
  # (boxplot outliers, per-sample x-axis category labels).
  vln_fig_h     <- max(5, n_qc_metrics * 1.4 + 1.0)
  density_fig_h <- max(4, n_qc_metrics * 1.1 + 0.8)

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
    "```{r counts_bar, fig.height=3.5}",
    "ggplot2::ggplot(b$summary_df, ggplot2::aes(x = sample, y = n_cells, fill = sample)) +",
    "  ggplot2::geom_col() +",
    "  ggplot2::geom_text(ggplot2::aes(label = n_cells), vjust = -0.3, size = 3) +",
    "  SingleCellTools::Ol_Reliable() +",
    "  ggplot2::theme(legend.position = 'none',",
    "                 axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +",
    "  ggplot2::labs(x = NULL, y = 'Number of cells')",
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
    "  ggplot2::ggplot(b$long_qc, ggplot2::aes(x = sample, y = value, fill = sample)) +",
    "    ggplot2::geom_violin(scale = 'width', trim = TRUE, color = NA) +",
    "    ggplot2::geom_boxplot(width = 0.1, outlier.size = 0.2, fill = 'white') +",
    "    ggplot2::facet_wrap(~ metric, scales = 'free_y', ncol = 1) +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::theme(legend.position = 'none',",
    "                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +",
    "    ggplot2::labs(x = NULL, y = NULL)",
    "}",
    "```",
    "",
    "## QC density overlay",
    "",
    "The same metrics with every sample overlaid, which makes a sample sitting apart from the rest easier to spot.",
    "",
    sprintf("```{r density, fig.height=%.1f}", density_fig_h),
    "if (!is.null(b$long_qc)) {",
    "  ggplot2::ggplot(b$long_qc, ggplot2::aes(x = value, color = sample)) +",
    "    ggplot2::geom_density(linewidth = 0.6) +",
    "    ggplot2::facet_wrap(~ metric, scales = 'free', ncol = 1) +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::labs(x = NULL, y = 'Density')",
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
    "```{r cor, results='asis', fig.height=5}",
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
    "  ggplot2::ggplot(long, ggplot2::aes(x = sample_a, y = sample_b, fill = value)) +",
    "    ggplot2::geom_tile() +",
    "    ggplot2::geom_text(ggplot2::aes(label = sprintf('%.2f', value)), size = 3) +",
    "    ggplot2::scale_fill_gradient2(midpoint = mean(long$value, na.rm = TRUE),",
    "                                  low = 'blue', mid = 'white', high = 'red') +",
    "    SingleCellTools::Ol_Reliable() +",
    "    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +",
    "    ggplot2::labs(x = NULL, y = NULL, fill = 'Pearson r')",
    "}",
    "```",
    "",
    "## Spatial QC",
    "",
    "One panel per FOV, coloured by the first available QC metric.",
    "",
    sprintf("```{r spatial, results='asis', fig.height=%.1f}", spatial_fig_h),
    "if (is.null(b$spatial_df)) {",
    "  skipnote('No spatial images found (skip if non-spatial data).')",
    "} else {",
    "  metric_for_color <- intersect(b$metadata_cols, colnames(b$spatial_df))[1]",
    "  if (is.na(metric_for_color)) {",
    "    skipnote('No metric available to color spatial plot.')",
    "  } else {",
    "    facet_var <- if (length(unique(b$spatial_df$image)) > 1) 'image' else 'sample'",
    "    # NB: dropped coord_equal() because newer ggplot2 refuses to combine",
    "    # fixed aspect ratio with free scales. Within-panel x/y proportions",
    "    # are no longer guaranteed 1:1, but each FOV fills its panel.",
    "    ggplot2::ggplot(b$spatial_df,",
    "                    ggplot2::aes(x = x, y = y, color = .data[[metric_for_color]])) +",
    "      ggplot2::geom_point(size = 0.3) +",
    "      ggplot2::facet_wrap(stats::as.formula(paste('~', facet_var)),",
    "                          scales = 'free', ncol = b$spatial_ncol) +",
    "      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.02)) +",
    "      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.02)) +",
    "      ggplot2::scale_color_viridis_c() +",
    "      ggplot2::theme_void() +",
    "      ggplot2::theme(aspect.ratio = 1,",
    "                     strip.text = ggplot2::element_text(size = b$spatial_strip_size)) +",
    "      ggplot2::labs(color = metric_for_color)",
    "  }",
    "}",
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
