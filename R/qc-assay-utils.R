# Shared assay resolution for the QC functions. These were local closures
# inside GenerateQCReport(), which meant AddQCMetrics() could not reuse them
# and the two would have drifted apart on exactly the question they most
# need to agree on: which assay counts come from, and whether an object is
# gene-indexed, peak-indexed, or both.

# A ChromatinAssay (Signac) is a peak x cell assay, not gene x cell. The
# class name alone tells us this without needing Signac attached, since
# inherits() only compares against the object's own class attribute.
#' @keywords internal
#' @noRd
.is_chromatin_assay <- function(o, a) {
  if (is.null(a) || is.na(a)) return(FALSE)
  inherits(tryCatch(o[[a]], error = function(e) NULL), "ChromatinAssay")
}

# Which assay counts are read from, and whether the object also carries a
# peak assay alongside. Deciding this from DefaultAssay alone is wrong for a
# multiome: an object with DefaultAssay = "ATAC" has perfectly good RNA
# counts sitting in another assay, yet every gene-indexed metric would be
# skipped as though it were a pure ATAC object. `is_atac` therefore means
# "no gene-indexed assay is available here", not "the default assay happens
# to be peaks".
#
# Deliberately conservative: an explicit `assay` wins outright, and the
# default assay is used whenever it is gene-indexed -- so an ordinary RNA,
# SCT or spatial object resolves exactly as it always did, including keeping
# SCT as the counts source when SCT is the default. Only a default that is
# itself a ChromatinAssay triggers the search for a gene-indexed assay
# elsewhere in the object.
#' @keywords internal
#' @noRd
.resolve_assays <- function(o, assay) {
  av      <- tryCatch(as.character(SeuratObject::Assays(o)),
                      error = function(e) character(0))
  default <- if (!is.null(assay)) assay else
    tryCatch(Seurat::DefaultAssay(o), error = function(e) NA_character_)
  chrom <- if (length(av))
    vapply(av, function(x) .is_chromatin_assay(o, x), logical(1)) else logical(0)
  atac_assay <- if (any(chrom)) av[chrom][1] else NA_character_

  if (!is.null(default) && !is.na(default) && !.is_chromatin_assay(o, default)) {
    return(list(gene = default, atac = atac_assay,
                counts_from = default, is_atac = FALSE))
  }
  # A user who explicitly asked for the peak assay gets the peak assay.
  if (!is.null(assay)) {
    return(list(gene = NA_character_, atac = atac_assay,
                counts_from = assay, is_atac = TRUE))
  }
  gene_pool <- if (length(av)) av[!chrom] else character(0)
  if (length(gene_pool)) {
    pref <- intersect(c("RNA", "Spatial", "Xenium"), gene_pool)
    g    <- if (length(pref)) pref[1] else gene_pool[1]
    return(list(gene = g, atac = atac_assay, counts_from = g, is_atac = FALSE))
  }
  list(gene = NA_character_, atac = atac_assay,
       counts_from = default, is_atac = TRUE)
}

# Feature count of the assay counts were actually read from. `nrow(obj)`
# reports the DEFAULT assay, which on a multiome with an ATAC default is a
# peak count being labelled "Genes detected".
#' @keywords internal
#' @noRd
.assay_nrow <- function(o, a) {
  n <- tryCatch(nrow(o[[a]]), error = function(e) NULL)
  if (is.null(n) || !length(n)) n <- tryCatch(nrow(o), error = function(e) NA_real_)
  as.numeric(n)[1]
}
