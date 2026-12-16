# Tests for AddQCMetrics(): platform resolution on both axes (gene- vs
# peak-indexed, and geometry), species-aware mitochondrial patterns, the
# metrics themselves, and the contract it shares with GenerateQCReport() --
# namely that the columns it writes are the columns the report looks for.
#
# The decision logic lives in pure helpers (.qc_platform_spec,
# .qc_detect_geometry, .qc_feature_patterns) and is tested without building
# a Seurat object; the assembly is tested against small real objects.

# Realistic feature names, because the whole point of the species-aware
# patterns is that "Gene1..GeneN" fixtures never exercise them.
.qc_make_obj <- function(species = c("human", "mouse"), n_cells = 60, seed = 1,
                         feats = NULL) {
  species <- match.arg(species)
  # Features are set at construction rather than renamed afterwards:
  # rownames<- is not reliably supported across assay classes.
  if (is.null(feats)) feats <- if (species == "human")
    c("MT-CO1", "MT-ND1", "MT-CYB", "RPS6", "RPL13A", "HBB", "HBA1",
      paste0("GENE", seq_len(20)))
  else
    c("mt-Co1", "mt-Nd1", "mt-Cytb", "Rps6", "Rpl13a", "Hbb-bs", "Hba-a1",
      paste0("Gene", seq_len(20)))

  set.seed(seed)
  cells  <- paste0("cell", seq_len(n_cells))
  counts <- matrix(stats::rpois(length(feats) * n_cells, lambda = 4),
                   nrow = length(feats), dimnames = list(feats, cells))
  storage.mode(counts) <- "double"
  SeuratObject::CreateSeuratObject(
    counts = methods::as(counts, "CsparseMatrix"), assay = "RNA")
}

.qc_coord_frame <- function(side = 12, pitch = 1, jitter = 0) {
  g <- expand.grid(x = seq_len(side), y = seq_len(side))
  x <- g$x * pitch; y <- g$y * pitch
  if (jitter > 0) { set.seed(7); x <- x + stats::runif(length(x), -jitter, jitter)
                    y <- y + stats::runif(length(y), -jitter, jitter) }
  data.frame(sample = "s", image = "i",
             cell = paste0("c", seq_len(nrow(g))), x = x, y = y,
             stringsAsFactors = FALSE)
}

# ============================================================================
# .qc_platform_spec()
# ============================================================================

test_that(".qc_platform_spec maps each platform name onto both axes", {
  expect_equal(.qc_platform_spec("scRNA", TRUE)$geometry, "none")
  expect_equal(.qc_platform_spec("visium", TRUE)$geometry, "grid")
  expect_equal(.qc_platform_spec("visium_hd", TRUE)$geometry, "grid")
  expect_equal(.qc_platform_spec("xenium", TRUE)$geometry, "segmented")
  expect_true(.qc_platform_spec("xenium", TRUE)$panel)
  expect_false(.qc_platform_spec("visium", TRUE)$panel)
})

test_that(".qc_platform_spec distinguishes nuclei preps, which the data cannot", {
  # The one thing no amount of inspection can settle, and it changes how
  # percent.mt reads: near-zero is expected in nuclei, so a high value means
  # cytoplasmic carryover rather than dying cells.
  expect_false(.qc_platform_spec("scRNA", TRUE)$nuclei)
  expect_true(.qc_platform_spec("snRNA", TRUE)$nuclei)
  expect_true(.qc_platform_spec("snATAC", FALSE)$nuclei)
  expect_true(.qc_platform_spec("multiome", TRUE)$nuclei)
})

test_that(".qc_platform_spec lets the data overrule the name on assay type", {
  # A platform name is a hint about provenance. Whether the assay counts
  # genes or peaks is read off the assay's own class, and a name cannot
  # contradict it.
  expect_false(.qc_platform_spec("scRNA", gene_indexed = FALSE)$gene_indexed)
  expect_true(.qc_platform_spec("snATAC", gene_indexed = TRUE)$gene_indexed)
})

test_that(".qc_platform_spec infers both axes under auto", {
  hd <- .qc_platform_spec("auto", TRUE, coords = .qc_coord_frame(),
                          features = paste0("G", seq_len(18000)))
  expect_equal(hd$geometry, "grid")
  expect_false(hd$panel)

  panel <- .qc_platform_spec("auto", TRUE, coords = .qc_coord_frame(jitter = 0.4),
                             features = c(paste0("Blank-", 1:20), paste0("G", 1:480)))
  expect_equal(panel$geometry, "segmented")
  expect_true(panel$panel)

  # Nothing in the data says whether cells or nuclei were loaded.
  expect_true(is.na(.qc_platform_spec("auto", TRUE)$nuclei))
})

# ============================================================================
# .qc_detect_geometry()
# ============================================================================

test_that(".qc_detect_geometry tells a lattice from segmented cells", {
  .skip_if_missing("RANN")
  expect_equal(.qc_detect_geometry(NULL), "none")
  expect_equal(.qc_detect_geometry(.qc_coord_frame()), "grid")
  expect_equal(.qc_detect_geometry(.qc_coord_frame(jitter = 0.4)), "segmented")
})

test_that(".qc_detect_geometry trusts a volume column over the spacing test", {
  .skip_if_missing("RANN")
  # Only segmentation-based platforms measure a per-cell volume, so its
  # presence settles the question without measuring anything.
  expect_equal(.qc_detect_geometry(.qc_coord_frame(), has_volume = TRUE),
               "segmented")
})

# ============================================================================
# .qc_feature_patterns()
# ============================================================================

test_that(".qc_feature_patterns picks the pattern matching the feature naming", {
  human <- c("MT-CO1", "RPS6", "HBB", "ACTB")
  mouse <- c("mt-Co1", "Rps6", "Hbb-bs", "Actb")
  expect_identical(.qc_feature_patterns(human)$percent.mt, "^MT-")
  expect_identical(.qc_feature_patterns(mouse)$percent.mt, "^mt-")
  expect_identical(.qc_feature_patterns(human)$percent.rb, "^RP[SL]")
  expect_identical(.qc_feature_patterns(mouse)$percent.rb, "^Rp[sl]")
})

test_that(".qc_feature_patterns returns NA rather than a pattern matching nothing", {
  # Regression guard for a real footgun: the Create*Objects() loaders all
  # default to "^mt-", and PercentageFeatureSet() is case-sensitive, so
  # human data run through that default gets percent.mt of exactly zero for
  # every cell with nothing to say so. NA lets the caller skip the metric.
  human <- c("MT-CO1", "MT-ND1", "ACTB")
  expect_equal(sum(grepl("^mt-", human)), 0)         # the silent-zeros case
  expect_identical(.qc_feature_patterns(human)$percent.mt, "^MT-")

  panel <- c("Epcam", "Ptprc", "Cd3e")               # targeted panel, no mito
  expect_true(is.na(.qc_feature_patterns(panel)$percent.mt))
  expect_true(is.na(.qc_feature_patterns(character(0))$percent.mt))
})

# ============================================================================
# AddQCMetrics(): the contract it shares with GenerateQCReport()
# ============================================================================

test_that("AddQCMetrics writes the column name GenerateQCReport looks for", {
  # If these defaults ever drift apart, AddQCMetrics() writes
  # pct_counts_in_top_<a> while the report looks for
  # pct_counts_in_top_<b> -- so the report recomputes it, the sidecar CSV
  # names a column that isn't on the object, and ApplyQCFilters() silently
  # skips it again. That is exactly the gap this function exists to close,
  # and it would reopen without a word.
  expect_identical(formals(AddQCMetrics)$top_n_genes,
                   formals(GenerateQCReport)$top_n_genes)
})

test_that("AddQCMetrics adds the gene-indexed metrics with usable values", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  raw <- .qc_make_obj("human")
  obj <- suppressMessages(AddQCMetrics(raw, verbose = FALSE))
  md  <- obj@meta.data

  expect_true(all(c("percent.mt", "percent.rb", "percent.hb",
                    "log10GenesPerUMI", "pct_counts_in_top_20") %in% colnames(md)))

  # Checked against the counts matrix directly rather than just asserting
  # "greater than zero": a non-zero value can still be the wrong feature
  # set, which is exactly the class of bug this function exists to prevent.
  cm   <- SeuratObject::LayerData(raw, assay = "RNA", layer = "counts")
  mito <- grep("^MT-", rownames(cm))
  expect_length(mito, 3L)
  ref <- 100 * Matrix::colSums(cm[mito, , drop = FALSE]) / Matrix::colSums(cm)
  expect_equal(md$percent.mt, unname(ref), ignore_attr = TRUE)

  expect_true(all(md$percent.mt >= 0 & md$percent.mt <= 100))
  expect_true(all(md$log10GenesPerUMI > 0 & md$log10GenesPerUMI <= 1))
  expect_true(all(md$pct_counts_in_top_20 > 0 & md$pct_counts_in_top_20 <= 100))
})

test_that("AddQCMetrics picks the right mitochondrial pattern for each species", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  for (sp in c("human", "mouse")) {
    raw <- .qc_make_obj(sp)
    res <- suppressMessages(AddQCMetrics(raw, verbose = FALSE))
    expect_true("percent.mt" %in% colnames(res@meta.data), info = sp)
    cm   <- SeuratObject::LayerData(raw, assay = "RNA", layer = "counts")
    mito <- grep(if (sp == "human") "^MT-" else "^mt-", rownames(cm))
    expect_length(mito, 3L)
    ref <- 100 * Matrix::colSums(cm[mito, , drop = FALSE]) / Matrix::colSums(cm)
    expect_equal(res@meta.data$percent.mt, unname(ref), ignore_attr = TRUE)
  }
})

test_that("AddQCMetrics skips percent.mt rather than writing a column of zeros", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  # A targeted panel carries no mitochondrial genes at all, so there is
  # nothing to measure and a column of zeros would be a lie.
  obj <- .qc_make_obj("human", feats = paste0("Panel", seq_len(25)))
  res <- suppressMessages(AddQCMetrics(obj, verbose = FALSE))
  expect_false("percent.mt" %in% colnames(res@meta.data))
  # The metrics that do not depend on gene identity are still computed.
  expect_true("log10GenesPerUMI" %in% colnames(res@meta.data))
})

test_that("AddQCMetrics honours an explicit pattern over detection", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  # Deliberately wrong, but asked for: the ribosomal share under the mito
  # name. An explicit pattern is an instruction, not a hint.
  raw <- .qc_make_obj("human")
  obj <- suppressMessages(AddQCMetrics(raw, mt_pattern = "^RPS", verbose = FALSE))
  cm  <- SeuratObject::LayerData(raw, assay = "RNA", layer = "counts")
  ref <- 100 * Matrix::colSums(cm[grep("^RPS", rownames(cm)), , drop = FALSE]) /
    Matrix::colSums(cm)
  expect_equal(obj@meta.data$percent.mt, unname(ref), ignore_attr = TRUE)

  auto <- suppressMessages(AddQCMetrics(raw, verbose = FALSE))
  expect_false(isTRUE(all.equal(obj@meta.data$percent.mt,
                                auto@meta.data$percent.mt)))
})

test_that("AddQCMetrics leaves existing columns alone unless told otherwise", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  obj <- .qc_make_obj("human")
  obj$percent.mt <- rep(42, ncol(obj))     # full length: Seurat does not recycle
  kept <- suppressMessages(AddQCMetrics(obj, verbose = FALSE))
  expect_true(all(kept@meta.data$percent.mt == 42))

  redone <- suppressMessages(AddQCMetrics(obj, overwrite = TRUE, verbose = FALSE))
  expect_false(all(redone@meta.data$percent.mt == 42))
})

test_that("AddQCMetrics is idempotent", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  once  <- suppressMessages(AddQCMetrics(.qc_make_obj("human"), verbose = FALSE))
  twice <- suppressMessages(AddQCMetrics(once, verbose = FALSE))
  expect_equal(once@meta.data, twice@meta.data)
})

test_that("AddQCMetrics handles a list, keeping names and structure", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  lst <- list(a = .qc_make_obj("human", seed = 1),
              b = .qc_make_obj("mouse", seed = 2))
  res <- suppressMessages(AddQCMetrics(lst, verbose = FALSE))

  expect_named(res, c("a", "b"))
  expect_true(all(vapply(res, inherits, logical(1), "Seurat")))
  expect_true(all(vapply(res, function(o)
    "log10GenesPerUMI" %in% colnames(o@meta.data), logical(1))))
})

test_that("AddQCMetrics rejects input that is neither an object nor a list of them", {
  expect_error(AddQCMetrics(data.frame(a = 1)), "Seurat object")
  expect_error(AddQCMetrics(list(1, 2)), "Seurat object")
})

test_that("AddQCMetrics computes percent.blank only when control probes survive", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  plain <- suppressMessages(AddQCMetrics(.qc_make_obj("human"), verbose = FALSE))
  expect_false("percent.blank" %in% colnames(plain@meta.data))

  obj <- .qc_make_obj("human",
                      feats = c(paste0("Blank-", 1:3), paste0("GENE", 1:22)))
  withblank <- suppressMessages(AddQCMetrics(obj, verbose = FALSE))
  expect_true("percent.blank" %in% colnames(withblank@meta.data))
  expect_true(all(withblank@meta.data$percent.blank >= 0 &
                    withblank@meta.data$percent.blank <= 100))
})

test_that("AddQCMetrics reports what it detected", {
  .skip_if_missing("Seurat", "SeuratObject", "Matrix")
  expect_message(AddQCMetrics(.qc_make_obj("human")), "Platform: auto")
  expect_message(AddQCMetrics(.qc_make_obj("human"), platform = "snRNA"),
                 "Nuclei prep")
})
