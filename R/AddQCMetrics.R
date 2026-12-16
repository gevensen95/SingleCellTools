#' Compute every QC metric the report uses, and write them onto the object
#'
#' \code{\link{GenerateQCReport}} derives several per-cell metrics while it
#' renders -- \code{log10GenesPerUMI}, \code{pct_counts_in_top_N},
#' \code{percent.blank}, \code{transcripts_per_volume} and
#' \code{neighbor_distance} -- but it derives them into its own working copy
#' and never writes them back. The suggested cutoffs for those metrics
#' therefore reached the sidecar CSV naming columns that did not exist on the
#' object, and \code{\link{ApplyQCFilters}} skipped each one with
#' \code{metric '<name>' not in metadata; skipping}. This function computes
#' the same metrics, using the same internals, and puts them in
#' \code{meta.data}, so the cutoffs the report suggests are cutoffs you can
#' actually apply. It is also useful on its own: the metrics become available
#' to \code{\link{PlotQCMetrics}}, \code{\link{QCComparePlots}}, clustering,
#' and anything else that reads \code{meta.data}.
#'
#' \strong{What gets computed} depends on what the data can support, not on
#' what you ask for. Metrics whose inputs are missing are skipped with a
#' message rather than written as \code{NA}:
#' \itemize{
#'   \item \code{percent.mt}, \code{percent.rb}, \code{percent.hb} -- gene-
#'     indexed assays only, and only when the corresponding genes are
#'     actually in the feature set.
#'   \item \code{log10GenesPerUMI} -- gene-indexed assays only.
#'   \item \code{pct_counts_in_top_N} -- gene-indexed assays only; N follows
#'     \code{top_n_genes}.
#'   \item \code{percent.blank} -- only when negative-control probes are
#'     still in the counts matrix.
#'   \item \code{transcripts_per_volume} -- only when a per-cell volume or
#'     area column exists, i.e. segmentation-based platforms.
#'   \item \code{neighbor_distance} -- only when the object carries
#'     coordinates.
#' }
#'
#' \strong{Species-aware mitochondrial patterns.} The
#' \code{Create*Objects()} loaders all default to \code{"^mt-"}, which is
#' lowercase and therefore mouse. \code{PercentageFeatureSet()} is
#' case-sensitive, so running human data through that default yields
#' \code{percent.mt} of exactly zero for every cell, silently. This function
#' instead looks at the feature names and picks the pattern that matches
#' them, reporting which it chose; if neither matches, \code{percent.mt} is
#' skipped and said so rather than written as a column of zeros. Pass
#' \code{mt_pattern} explicitly to override.
#'
#' \strong{What \code{platform} actually changes.} Detection keys off the
#' data -- the assay's class, whether images are attached, the feature names,
#' the column names -- and not off what the assay is called. An assay named
#' \code{"RNA"} on a Xenium object is detected correctly, because blank
#' probes are found by a regex over feature names and the geometry from the
#' coordinates. \code{platform} is for the cases detection genuinely cannot
#' settle:
#' \itemize{
#'   \item \strong{Nuclei vs whole cells.} Nothing in the data distinguishes
#'     \code{"scRNA"} from \code{"snRNA"}, and it changes how
#'     \code{percent.mt} reads: a nuclei prep should be near zero, so a high
#'     value means cytoplasmic carryover rather than dying cells. Saying
#'     \code{"snRNA"} gets you that interpretation in the messages.
#'   \item \strong{A panel whose controls were stripped.} Without blank
#'     probes in the matrix there is nothing to detect, so a targeted panel
#'     looks like a very small whole-transcriptome experiment.
#'   \item \strong{Grid vs segmented geometry} when no volume column
#'     survived. Detection falls back to measuring spot spacing, which is
#'     reliable but not free; naming the platform skips it.
#' }
#'
#' \strong{On a targeted panel, two of these metrics largely restate
#' sequencing depth.} \code{nFeature} is capped by the panel while
#' \code{nCount} is not, so \code{log10GenesPerUMI} falls as depth rises,
#' and twenty genes hold a large share of a hundred counts almost by
#' construction. Across 36 MERSCOPE sections both tracked
#' \code{transcripts_per_volume} closely (Spearman -0.91 and -0.67), while
#' \code{neighbor_distance} did not (-0.07). Read as independent signals
#' they make one shallow section look like three separate problems -- in
#' the triage list, and again in the joint-survival counts. Prefer
#' \code{nCount} for depth-based filtering and treat the other two as
#' context. A message says this when the platform is a panel.
#'
#' \strong{Multiome} objects are handled by resolving the gene-indexed and
#' peak assays separately, the same way \code{\link{GenerateQCReport}} does.
#' Gene-indexed metrics are computed from the gene assay regardless of which
#' assay is \code{DefaultAssay}, so an object defaulting to \code{"ATAC"}
#' still gets \code{log10GenesPerUMI} and \code{percent.mt}.
#'
#' @param obj A Seurat object, or an (optionally named) list of them.
#' @param platform One of \code{"auto"} (default), \code{"scRNA"},
#'   \code{"snRNA"}, \code{"snATAC"}, \code{"multiome"}, \code{"visium"},
#'   \code{"visium_hd"}, \code{"xenium"}, \code{"merscope"}, \code{"cosmx"}
#'   or \code{"parse"}. \code{"auto"} inspects the object and reports what it
#'   found. See above for what naming a platform actually changes.
#' @param assay Assay to read counts from. Default \code{NULL} resolves it
#'   the same way \code{\link{GenerateQCReport}} does: the default assay when
#'   that is gene-indexed, otherwise the first gene-indexed assay present.
#' @param top_n_genes N for \code{pct_counts_in_top_N}. Default 20, matching
#'   \code{\link{GenerateQCReport}}'s own default so the column it writes is
#'   the column the report expects.
#' @param section_col Metadata column naming one contiguous piece of
#'   tissue, used to group cells when measuring \code{neighbor_distance}.
#'   Default \code{"section_id"}, which \code{\link{SplitSections}} writes;
#'   \code{NULL}, or a name that isn't present, falls back to the image.
#'   One image is not always one piece of tissue -- a slide carrying
#'   several serial sections is one image holding several -- and grouping
#'   by image there measures across the gap between them, so a cell at a
#'   section edge finds a neighbour in the next section and reads as
#'   interior. Only \code{neighbor_distance} is affected; every other
#'   metric comes from a single cell's own counts and is identical however
#'   the object is grouped or split.
#' @param mt_pattern,rb_pattern,hb_pattern Regular expressions for
#'   mitochondrial, ribosomal and haemoglobin genes. \code{NULL} (default)
#'   picks the pattern matching the object's feature naming -- see above.
#' @param overwrite Logical; if \code{FALSE} (default) a metric already
#'   present in \code{meta.data} is left alone, so this is safe to re-run and
#'   will not clobber values a loader or an earlier call computed. \code{TRUE}
#'   recomputes everything.
#' @param verbose Logical; print what was detected, computed and skipped.
#'   Default \code{TRUE}.
#' @return \code{obj} with the computed metrics added to \code{meta.data},
#'   preserving list names and structure.
#' @seealso \code{\link{GenerateQCReport}}, which uses these columns when
#'   they are present and derives them itself when they are not;
#'   \code{\link{ApplyQCFilters}}, which can only filter on metrics that
#'   exist in \code{meta.data}.
#' @export
AddQCMetrics <- function(obj,
                         platform    = c("auto", "scRNA", "snRNA", "snATAC",
                                         "multiome", "visium", "visium_hd",
                                         "xenium", "merscope", "cosmx",
                                         "parse"),
                         assay       = NULL,
                         top_n_genes = 20,
                         mt_pattern  = NULL,
                         rb_pattern  = NULL,
                         hb_pattern  = NULL,
                         section_col = "section_id",
                         overwrite   = FALSE,
                         verbose     = TRUE) {
  platform <- match.arg(platform)

  if (is.list(obj) && !inherits(obj, "Seurat")) {
    if (!all(vapply(obj, inherits, logical(1), "Seurat"))) {
      stop("`obj` must be a Seurat object or a list of Seurat objects.")
    }
    nms <- names(obj)
    out <- lapply(seq_along(obj), function(i) {
      if (verbose) message("--- ", if (is.null(nms)) paste("object", i) else nms[i],
                           " ---")
      AddQCMetrics(obj[[i]], platform = platform, assay = assay,
                   top_n_genes = top_n_genes, mt_pattern = mt_pattern,
                   rb_pattern = rb_pattern, hb_pattern = hb_pattern,
                   section_col = section_col,
                   overwrite = overwrite, verbose = verbose)
    })
    names(out) <- nms
    return(out)
  }
  if (!inherits(obj, "Seurat")) {
    stop("`obj` must be a Seurat object or a list of Seurat objects.")
  }

  say  <- function(...) if (isTRUE(verbose)) message(...)
  cells <- colnames(obj)
  ra    <- .resolve_assays(obj, assay)

  counts <- tryCatch(
    SeuratObject::LayerData(obj, assay = ra$counts_from, layer = "counts"),
    error = function(e) NULL)
  feats  <- if (!is.null(counts)) rownames(counts) else character(0)
  coords <- .qc_coords(obj)
  vol_col <- grep("^(volume|cell_area|area)$", colnames(obj@meta.data),
                  value = TRUE, ignore.case = TRUE)[1]

  spec <- .qc_platform_spec(platform, gene_indexed = !ra$is_atac,
                            coords = coords, has_volume = !is.na(vol_col),
                            features = feats)
  say(sprintf("Platform: %s (%s, %s geometry%s)",
              platform, if (spec$gene_indexed) "gene-indexed" else "peak-indexed",
              spec$geometry,
              if (!is.na(ra$atac) && !ra$is_atac) ", peak assay also present" else ""))
  if (isTRUE(spec$nuclei)) {
    say("  Nuclei prep: percent.mt should be near zero here, so a high ",
        "value means cytoplasmic carryover rather than dying cells.")
  }

  # Writes a metric unless it is already there (and overwrite is FALSE).
  n_added <- 0L
  put <- function(name, values) {
    if (!isTRUE(overwrite) && name %in% colnames(obj@meta.data)) {
      say("  ", name, ": already present, left alone.")
      return(invisible(FALSE))
    }
    if (is.null(values) || !any(is.finite(values))) {
      say("  ", name, ": no finite values, not added.")
      return(invisible(FALSE))
    }
    obj[[name]] <<- unname(values)
    n_added <<- n_added + 1L
    say(sprintf("  %s: added (median %.4g).", name,
                stats::median(values, na.rm = TRUE)))
    invisible(TRUE)
  }

  # ---- percent.mt / rb / hb ----------------------------------------------
  # Computed straight off the counts matrix rather than through
  # Seurat::PercentageFeatureSet(). That function divides by
  # object[[]][["nCount_<assay>"]], so it couples to metadata column naming
  # as well as to a signature that has moved between Seurat versions -- and
  # when it fails there is no useful way to say why. The arithmetic is one
  # line, uses the matrix already loaded above, and matches exactly how
  # percent.blank is computed further down.
  if (spec$gene_indexed && length(feats) && !is.null(counts)) {
    tot  <- Matrix::colSums(counts)
    pats <- list(percent.mt = mt_pattern, percent.rb = rb_pattern,
                 percent.hb = hb_pattern)
    auto <- .qc_feature_patterns(feats)
    for (nm in names(pats)) {
      p <- pats[[nm]]
      if (is.null(p)) p <- auto[[nm]]
      if (is.na(p)) {
        say("  ", nm, ": no matching genes in this feature set, skipped.")
        next
      }
      if (!isTRUE(overwrite) && nm %in% colnames(obj@meta.data)) {
        say("  ", nm, ": already present, left alone."); next
      }
      rows <- grep(p, feats)
      if (!length(rows)) {
        say(sprintf("  %s: pattern '%s' matched no features, skipped.", nm, p))
        next
      }
      sub <- Matrix::colSums(counts[rows, , drop = FALSE])
      v   <- ifelse(is.finite(tot) & tot > 0, 100 * as.numeric(sub) / as.numeric(tot),
                    NA_real_)
      say(sprintf("  %s: pattern '%s' matched %d feature(s).", nm, p, length(rows)))
      put(nm, v)
    }
  } else if (!spec$gene_indexed) {
    say("  percent.mt / rb / hb: peak-indexed assay, not applicable.")
  }

  # ---- Metrics derived from nCount / nFeature ----------------------------
  feat_col  <- grep(paste0("^nFeature_", ra$counts_from, "$"),
                    colnames(obj@meta.data), value = TRUE)[1]
  count_col <- grep(paste0("^nCount_", ra$counts_from, "$"),
                    colnames(obj@meta.data), value = TRUE)[1]
  if (is.na(feat_col))  feat_col  <- grep("^nFeature", colnames(obj@meta.data), value = TRUE)[1]
  if (is.na(count_col)) count_col <- grep("^nCount",   colnames(obj@meta.data), value = TRUE)[1]

  if (spec$gene_indexed && !is.na(feat_col) && !is.na(count_col)) {
    nf <- suppressWarnings(as.numeric(obj@meta.data[[feat_col]]))
    nc <- suppressWarnings(as.numeric(obj@meta.data[[count_col]]))
    comp <- rep(NA_real_, length(cells))
    ok <- is.finite(nf) & is.finite(nc) & nf > 0 & nc > 1
    comp[ok] <- log10(nf[ok]) / log10(nc[ok])
    put("log10GenesPerUMI", comp)
  } else if (!spec$gene_indexed) {
    say("  log10GenesPerUMI: peaks per fragment has no equivalent reading, skipped.")
  }

  # ---- Share of a cell's counts in its own top N genes -------------------
  if (spec$gene_indexed && !is.null(counts) && nrow(counts)) {
    put(sprintf("pct_counts_in_top_%d", top_n_genes),
        .qc_top_count_fraction(counts, top_n_genes))
  }

  # ---- Negative-control probe rate ---------------------------------------
  blank_re <- paste0("^(blank|negcontrolprobe|negcontrolcodeword|negprb|",
                     "negative|unassignedcodeword)")
  if (!is.null(counts)) {
    rows <- grep(blank_re, feats, ignore.case = TRUE)
    if (length(rows) && length(rows) < nrow(counts)) {
      tot <- Matrix::colSums(counts)
      bl  <- Matrix::colSums(counts[rows, , drop = FALSE])
      v   <- ifelse(is.finite(tot) & tot > 0, 100 * as.numeric(bl) / as.numeric(tot),
                    NA_real_)
      say(sprintf("  %d negative-control probe(s) still in the counts matrix; ",
                  length(rows)),
          "they also inflate nCount and everything computed from it.")
      put("percent.blank", v)
    } else if (isTRUE(spec$panel)) {
      say("  percent.blank: no negative-control probes found in the matrix ",
          "(already stripped?), skipped.")
    }
  }

  # ---- Transcripts per unit volume ---------------------------------------
  if (!is.na(vol_col)) {
    vv <- suppressWarnings(as.numeric(obj@meta.data[[vol_col]]))
    nc <- if (!is.na(count_col))
      suppressWarnings(as.numeric(obj@meta.data[[count_col]])) else NULL
    if (!is.null(nc)) {
      v <- ifelse(is.finite(vv) & vv > 0 & is.finite(nc), nc / vv, NA_real_)
      put("transcripts_per_volume", v)
    }
  } else if (identical(spec$geometry, "segmented")) {
    say("  transcripts_per_volume: no volume/area column on this object, skipped.")
  }

  # ---- Local spacing ------------------------------------------------------
  if (!is.null(coords)) {
    # One image is not always one piece of tissue: a slide carrying several
    # serial sections is one image holding several, which is what
    # SplitSections() labels. Group by section where we can, so spacing is
    # never measured across the gap between two pieces of tissue.
    sect <- if (!is.null(section_col) && section_col %in% colnames(obj@meta.data))
      as.character(obj@meta.data[coords$cell, section_col]) else coords$image
    nn_group <- paste(sect, coords$image, sep = "\r")
    say(sprintf("  neighbor_distance: measuring within %d piece(s) of tissue across %d image(s).",
                length(unique(nn_group)), length(unique(coords$image))))
    nd <- .qc_neighbor_distance(coords, k = 6, group = nn_group)
    if (!is.null(nd)) {
      share <- .qc_grid_share(nd)
      if (isTRUE(share > 0.4)) {
        say(sprintf("  neighbor_distance: %.0f%% of spots share one spacing ",
                    100 * share),
            "-- a fixed lattice, so this has no usable cutoff here. It is ",
            "still added; use the edge and hole sections instead.")
      }
      out <- rep(NA_real_, length(cells))
      out[match(coords$cell, cells)] <- nd
      put("neighbor_distance", out)
    }
  } else if (!identical(spec$geometry, "none")) {
    say("  neighbor_distance: no usable coordinates on this object, skipped.")
  }

  # On a targeted panel the two "complexity" metrics are largely restating
  # sequencing depth. nFeature is capped by the panel while nCount is not,
  # so log10GenesPerUMI falls as depth rises, and twenty genes hold a large
  # share of a hundred counts almost by construction. Measured across 36
  # MERSCOPE sections they tracked transcripts_per_volume at rho -0.91 and
  # -0.67. Worth saying, because read as independent signals they make one
  # shallow section look like three separate problems.
  if (isTRUE(spec$panel) && spec$gene_indexed) {
    say("  Note: on a targeted panel, log10GenesPerUMI and ",
        sprintf("pct_counts_in_top_%d ", top_n_genes),
        "move with sequencing depth even when the biology is identical ",
        "(nFeature is capped by the panel, nCount is not). Read them ",
        "alongside transcripts_per_volume rather than as independent ",
        "quality signals, and prefer nCount for depth-based filtering.")
  }

  say(sprintf("--- %d metric(s) added ---", n_added))
  obj
}


# ---- Internal helpers ------------------------------------------------------

# Properties a platform name implies, or that autodetection infers. Two
# axes, deliberately: what the assay counts (gene- vs peak-indexed) and the
# geometry (none / segmented / grid). A single "modality" cannot express
# either a spatial RNA experiment or a multiome, because both are a
# combination rather than a point on one scale.
#' @keywords internal
#' @noRd
.qc_platform_spec <- function(platform, gene_indexed, coords = NULL,
                              has_volume = FALSE, features = character(0)) {
  known <- list(
    scRNA     = list(gene_indexed = TRUE,  geometry = "none",      panel = FALSE, nuclei = FALSE),
    snRNA     = list(gene_indexed = TRUE,  geometry = "none",      panel = FALSE, nuclei = TRUE),
    snATAC    = list(gene_indexed = FALSE, geometry = "none",      panel = FALSE, nuclei = TRUE),
    multiome  = list(gene_indexed = TRUE,  geometry = "none",      panel = FALSE, nuclei = TRUE),
    parse     = list(gene_indexed = TRUE,  geometry = "none",      panel = FALSE, nuclei = FALSE),
    visium    = list(gene_indexed = TRUE,  geometry = "grid",      panel = FALSE, nuclei = FALSE),
    visium_hd = list(gene_indexed = TRUE,  geometry = "grid",      panel = FALSE, nuclei = FALSE),
    xenium    = list(gene_indexed = TRUE,  geometry = "segmented", panel = TRUE,  nuclei = FALSE),
    merscope  = list(gene_indexed = TRUE,  geometry = "segmented", panel = TRUE,  nuclei = FALSE),
    cosmx     = list(gene_indexed = TRUE,  geometry = "segmented", panel = TRUE,  nuclei = FALSE))

  if (!identical(platform, "auto")) {
    spec <- known[[platform]]
    # The object still gets the last word on gene- vs peak-indexed: that is
    # read directly off the assay's class, and a name cannot override what
    # the data demonstrably is.
    spec$gene_indexed <- gene_indexed
    return(spec)
  }
  list(gene_indexed = gene_indexed,
       geometry     = .qc_detect_geometry(coords, has_volume),
       # A targeted panel is a few hundred features, not twenty thousand;
       # control probes settle it outright when they survived.
       panel        = length(features) > 0 &&
         (length(features) < 2000 ||
            any(grepl("^(blank|negcontrolprobe|negcontrolcodeword)",
                      features, ignore.case = TRUE))),
       nuclei       = NA)
}

# none / segmented / grid, from the coordinates themselves. A volume column
# settles it -- only segmentation-based platforms measure one. Otherwise the
# spot spacing does: a lattice puts nearly every spot at the same k-th
# neighbour distance, which .qc_grid_share() measures.
#' @keywords internal
#' @noRd
.qc_detect_geometry <- function(coords, has_volume = FALSE) {
  if (is.null(coords) || !nrow(coords)) return("none")
  if (isTRUE(has_volume)) return("segmented")
  share <- .qc_grid_share(.qc_neighbor_distance(coords, k = 6))
  if (isTRUE(share > 0.4)) "grid" else "segmented"
}

# Mitochondrial / ribosomal / haemoglobin patterns that match THIS feature
# set, rather than a hard-coded default. The loaders all default to "^mt-",
# which is mouse; PercentageFeatureSet() is case-sensitive, so human data run
# through that default gets percent.mt of exactly zero for every cell and
# nothing says so. Returns NA for a class with no matching features, so the
# caller can skip it instead of writing a column of zeros.
#' @keywords internal
#' @noRd
.qc_feature_patterns <- function(features) {
  pick <- function(candidates) {
    for (p in candidates) if (any(grepl(p, features))) return(p)
    NA_character_
  }
  list(percent.mt = pick(c("^MT-", "^mt-", "^Mt-")),
       percent.rb = pick(c("^RP[SL]", "^Rp[sl]", "^rp[sl]")),
       percent.hb = pick(c("^HB[^(P)]", "^Hb[^(p)]", "^hb[^(p)]")))
}

# Minimal cell / x / y / image frame for an object's attached images.
# GenerateQCReport() has a richer inline version that also attaches the QC
# metrics and the edge/hole ring columns to each row; that one is not shared
# here because it cannot be exercised without Seurat in this package's test
# environment, and unifying them blind is a worse risk than the duplication.
# Keep the two in step if either changes.
#' @keywords internal
#' @noRd
.qc_coords <- function(o) {
  imgs <- tryCatch(o@images, error = function(e) NULL)
  if (!length(imgs)) return(NULL)
  cells <- colnames(o)
  out <- do.call(rbind, lapply(names(imgs), function(nm) {
    cd <- tryCatch(
      Seurat::GetTissueCoordinates(imgs[[nm]], which = "centroids"),
      error = function(e) NULL)
    if (is.null(cd)) return(NULL)
    cd <- as.data.frame(cd)
    # VisiumV1 names its columns imagerow / imagecol.
    if (all(c("imagecol", "imagerow") %in% colnames(cd))) {
      cd$x <- cd$imagecol; cd$y <- cd$imagerow
    }
    if (!all(c("x", "y") %in% colnames(cd))) return(NULL)
    if (!"cell" %in% colnames(cd)) cd$cell <- rownames(cd)
    cd <- cd[cd$cell %in% cells, c("cell", "x", "y"), drop = FALSE]
    if (!nrow(cd)) return(NULL)
    cd$sample <- nm
    cd$image  <- nm
    cd
  }))
  if (is.null(out) || !nrow(out)) NULL else out
}
