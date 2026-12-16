# Tests for the internal helpers behind GenerateQCReport()'s report
# sections: whether a suggested cutoff can filter anything, joint survival
# across all cutoffs at once, the triage short list, the per-cell metrics
# the report derives (top-N count share, neighbour spacing), the
# negative-control limit of detection, ATAC peak-set support, spatial tile
# uniformity, and multiome cross-assay handling.
#
# These are pure functions over data frames and sparse matrices, so nothing
# here builds a Seurat object and the file runs fast. The render path is
# deliberately not exercised (see the note at the top of test-qc.R), and the
# older .qc_layer_summary() / .qc_keep_summary() / .qc_layer_map() helpers
# are tested there rather than here.

# Two samples, two metrics, hand-built so every failure is known by
# inspection: s1 cell 5 is high on A only, s1 cell 1 is high on B only, and
# all of s2 is clean.
.qc_cells_fixture <- function() {
  data.frame(sample = rep(c("s1", "s2"), each = 5),
             A = c(1, 2, 3, 4, 100,  1, 2, 3, 4, 5),
             B = c(9, 2, 2, 2,   2,  2, 2, 2, 2, 2),
             stringsAsFactors = FALSE)
}
.qc_cuts_fixture <- function() {
  data.frame(sample     = c("s1", "s2", "s1", "s2"),
             metric     = c("A", "A", "B", "B"),
             suggest_lo = c(0, 0, 0, 0),
             suggest_hi = c(10, 10, 5, 5),
             stringsAsFactors = FALSE)
}

# ============================================================================
# .qc_cutoff_usable()
# ============================================================================

test_that(".qc_cutoff_usable accepts one-sided cutoffs and rejects degenerate ones", {
  expect_true(.qc_cutoff_usable(1, 10))
  # atac_aware_cutoffs sets suggest_hi = Inf for TSS.enrichment and
  # pct_reads_in_peaks, and suggest_lo = 0 for nucleosome_signal and
  # blacklist_ratio. Both still filter on the bound that remains.
  expect_true(.qc_cutoff_usable(4, Inf))
  expect_true(.qc_cutoff_usable(0, 2))
  # A zero MAD collapses both bounds onto the median, which would keep only
  # cells sitting exactly there. ApplyQCFilters() skips that, so this must.
  expect_false(.qc_cutoff_usable(5, 5))
  expect_false(.qc_cutoff_usable(10, 1))
  expect_false(.qc_cutoff_usable(NA, 10))
  expect_false(.qc_cutoff_usable(1, NA))
})

# ============================================================================
# .qc_fail_counts()
# ============================================================================

test_that(".qc_fail_counts attributes each failure to the right metric and cell", {
  fc <- .qc_fail_counts(.qc_cells_fixture(), .qc_cuts_fixture())

  expect_identical(fc$n_metrics, 2L)
  expect_setequal(fc$metrics, c("A", "B"))
  expect_identical(sum(fc$n_fail > 0L), 2L)
  expect_true(fc$per_metric$A[5] && !fc$per_metric$B[5])
  expect_true(fc$per_metric$B[1] && !fc$per_metric$A[1])
  expect_true(all(fc$n_fail[6:10] == 0L))
})

test_that(".qc_fail_counts counts one-sided cutoffs rather than dropping them", {
  # Regression. The guard used to demand is.finite(lo) & is.finite(hi),
  # which silently discarded every one-sided cutoff -- that is, exactly the
  # four metrics atac_aware_cutoffs creates. An ATAC report therefore
  # counted none of TSS.enrichment, pct_reads_in_peaks,
  # nucleosome_signal or blacklist_ratio as failures while still claiming
  # to show cells failing "at least one cutoff".
  cells <- .qc_cells_fixture()
  names(cells)[names(cells) == "A"] <- "TSS.enrichment"
  cuts <- data.frame(sample = c("s1", "s2"), metric = "TSS.enrichment",
                     suggest_lo = 2, suggest_hi = Inf, stringsAsFactors = FALSE)

  fc <- .qc_fail_counts(cells, cuts)
  expect_false(is.null(fc))
  expect_identical(fc$n_metrics, 1L)
  # The two cells sitting below the lower bound, one in each sample.
  expect_identical(sum(fc$n_fail > 0L), 2L)
})

test_that(".qc_fail_counts ignores a degenerate cutoff entirely", {
  cuts <- data.frame(sample = c("s1", "s2"), metric = "B",
                     suggest_lo = 2, suggest_hi = 2, stringsAsFactors = FALSE)
  expect_null(.qc_fail_counts(.qc_cells_fixture(), cuts))
})

test_that(".qc_fail_counts returns NULL when nothing lines up", {
  expect_null(.qc_fail_counts(NULL, .qc_cuts_fixture()))
  expect_null(.qc_fail_counts(.qc_cells_fixture(), NULL))
  # A cutoff for a metric that isn't a column of the per-cell frame.
  absent <- data.frame(sample = "s1", metric = "nope", suggest_lo = 0,
                       suggest_hi = 1, stringsAsFactors = FALSE)
  expect_null(.qc_fail_counts(.qc_cells_fixture(), absent))
})

# ============================================================================
# .qc_survival() / .qc_waterfall()
# ============================================================================

test_that(".qc_survival reports cells passing every cutoff at once, worst sample first", {
  cells <- .qc_cells_fixture()
  sv <- .qc_survival(cells, .qc_fail_counts(cells, .qc_cuts_fixture()))

  expect_identical(sv$sample[1], "s1")               # worst sorted first
  expect_identical(sv$n_pass_all[sv$sample == "s1"], 3L)
  expect_identical(sv$n_pass_all[sv$sample == "s2"], 5L)
  expect_identical(sv$n_failing[sv$sample == "s1"], 2L)
  expect_equal(sv$pct_pass_all[sv$sample == "s1"], 60)
})

test_that(".qc_survival is stricter than any single metric's pass rate", {
  # The point of the section: two metrics failing different cells lose more
  # jointly than either loses alone, which a per-metric table cannot show.
  cells <- .qc_cells_fixture()
  sv <- .qc_survival(cells, .qc_fail_counts(cells, .qc_cuts_fixture()))
  # A and B each fail one of s1's five cells: 80% apiece, 60% together.
  expect_lt(sv$pct_pass_all[sv$sample == "s1"], 80)
})

test_that(".qc_waterfall separates total failures from failures it alone causes", {
  cells <- .qc_cells_fixture()
  wf <- .qc_waterfall(.qc_fail_counts(cells, .qc_cuts_fixture()), cells)

  expect_setequal(wf$metric, c("A", "B"))
  expect_identical(wf$n_failing[wf$metric == "A"], 1L)
  expect_identical(wf$n_only_this[wf$metric == "A"], 1L)
  expect_equal(wf$pct_of_cells[wf$metric == "A"], 10)
})

test_that(".qc_waterfall credits an overlapping failure to neither metric alone", {
  # One cell failing both metrics must count in n_failing for each and in
  # n_only_this for neither -- that distinction is what says whether
  # relaxing a cutoff would actually return any cells.
  cells <- data.frame(sample = "s1", A = c(1, 100), B = c(1, 99),
                      stringsAsFactors = FALSE)
  cuts <- data.frame(sample = "s1", metric = c("A", "B"),
                     suggest_lo = 0, suggest_hi = 10, stringsAsFactors = FALSE)
  wf <- .qc_waterfall(.qc_fail_counts(cells, cuts), cells)

  expect_true(all(wf$n_failing == 1L))
  expect_true(all(wf$n_only_this == 0L))
})

# ============================================================================
# .qc_triage()
# ============================================================================

.qc_summary_fixture <- function(n_cells = rep(5000, 8),
                                mito = rep(5, 8), ncount = rep(1000, 8)) {
  data.frame(sample = paste0("s", seq_along(n_cells)),
             n_cells = n_cells,
             median_percent.mt = mito,
             median_nCount_RNA = ncount,
             stringsAsFactors = FALSE)
}

test_that(".qc_triage flags a sample that stands apart from the cohort", {
  sm <- .qc_summary_fixture(ncount = c(rep(1000, 7), 4200))
  tri <- .qc_triage(sm, c("percent.mt", "nCount_RNA"), mad_multiplier = 3)

  expect_false(is.null(tri))
  expect_identical(tri$sample[tri$metric == "nCount_RNA"], "s8")
  expect_identical(tri$direction[tri$metric == "nCount_RNA"], "high")
  # A metric identical across every sample has no spread to be unusual in.
  expect_false("percent.mt" %in% tri$metric)
})

test_that(".qc_triage still finds an outlier when the MAD is exactly zero", {
  # Regression. mad() is 0 whenever more than half the samples share the
  # median -- which is precisely what a uniform cohort with one bad library
  # looks like. Dropping the metric there hid the one sample worth seeing.
  sm <- .qc_summary_fixture(n_cells = c(rep(5000, 7), 50))
  expect_equal(stats::mad(sm$n_cells), 0)

  tri <- .qc_triage(sm, c("percent.mt", "nCount_RNA"), mad_multiplier = 3)
  expect_false(is.null(tri))
  expect_true("s8" %in% tri$sample[tri$metric == "n_cells"])
  expect_identical(tri$direction[tri$metric == "n_cells"][1], "low")
})

test_that(".qc_triage ignores a difference too small to be worth walking over", {
  # A tight cohort makes the across-sample MAD tiny, so without a relative
  # floor a sample differing by one percent sits hundreds of MADs out and
  # the short list fills with noise.
  sm <- .qc_summary_fixture(mito = c(rep(5.0, 7), 5.1))
  expect_null(.qc_triage(sm, "percent.mt", mad_multiplier = 3))

  # The same shape at a size that does matter is still caught.
  sm$median_percent.mt <- c(rep(5.0, 7), 7.0)
  tri <- .qc_triage(sm, "percent.mt", mad_multiplier = 3)
  expect_identical(tri$sample[1], "s8")
  expect_identical(tri$direction[1], "high")
})

test_that(".qc_triage needs a cohort before it will call anything an outlier", {
  sm <- .qc_summary_fixture(ncount = c(rep(1000, 7), 4200))
  expect_null(.qc_triage(sm[1:3, ], "nCount_RNA"))
  expect_null(.qc_triage(NULL, "nCount_RNA"))
})

test_that(".qc_triage sorts the most extreme deviation first", {
  sm <- .qc_summary_fixture(n_cells = c(rep(5000, 7), 50),
                            ncount = c(rep(1000, 7), 1400))
  tri <- .qc_triage(sm, "nCount_RNA", mad_multiplier = 3)
  expect_true(all(diff(abs(tri$mads_from_median)) <= 0))
})

# ============================================================================
# .qc_vs_cohort()
# ============================================================================

test_that(".qc_vs_cohort reports an ordinary difference as a signed percentage", {
  expect_identical(.qc_vs_cohort(1200, 1000), "+20.0%")
  expect_identical(.qc_vs_cohort(991.5, 4477), "-77.9%")
  expect_identical(.qc_vs_cohort(10000, 1000), "10x")
})

test_that(".qc_vs_cohort switches to a fold change once a percentage stops reading", {
  # 5.64% haemoglobin against a cohort median of 0.02 is "+28100%", which is
  # arithmetically right and useless to read.
  expect_identical(.qc_vs_cohort(5.64, 0.02), "282x")
  # Either side of the threshold, so the switch point itself is pinned.
  expect_identical(.qc_vs_cohort(9.9, 1), "+890.0%")
  expect_identical(.qc_vs_cohort(10, 1), "10x")
})

test_that(".qc_vs_cohort handles a zero median and missing values without dividing", {
  expect_identical(.qc_vs_cohort(5, 0), "--")
  expect_identical(.qc_vs_cohort(NA_real_, 1), "--")
  expect_identical(.qc_vs_cohort(1, NA_real_), "--")
})

test_that(".qc_vs_cohort is vectorised over samples", {
  expect_identical(.qc_vs_cohort(c(1200, 800, 20000), 1000),
                   c("+20.0%", "-20.0%", "20x"))
})

# ============================================================================
# .qc_grid_share() / .qc_flat_metrics() / .qc_flat_note()
# ============================================================================

test_that(".qc_grid_share separates a lattice from genuinely varied spacing", {
  # Visium and Visium HD put spots on a fixed grid, so nearly every value is
  # the same number; a segmentation-based platform's spacing varies.
  expect_gt(.qc_grid_share(c(rep(11.31, 990), runif(10, 12, 40))), 0.9)
  set.seed(1)
  expect_lt(.qc_grid_share(runif(1000, 5, 50)), 0.1)
  expect_true(is.na(.qc_grid_share(numeric(0))))
  expect_true(is.na(.qc_grid_share(c(NA_real_, NaN))))
})

test_that(".qc_grid_share is scale-free", {
  # Spacing arrives in microns, pixels or array indices, differing by orders
  # of magnitude, so the tolerance has to be relative.
  lattice <- c(rep(8, 95), runif(5, 9, 20))
  expect_equal(.qc_grid_share(lattice), .qc_grid_share(lattice * 1000))
})

test_that(".qc_flat_metrics names metrics unusable on every sample, not merely one", {
  cuts <- data.frame(
    sample = rep(c("s1", "s2"), each = 3),
    metric = rep(c("good", "flat", "mixed"), 2),
    usable = c(TRUE, FALSE, FALSE,
               TRUE, FALSE, TRUE),
    stringsAsFactors = FALSE)
  expect_identical(.qc_flat_metrics(cuts), "flat")
  expect_identical(.qc_flat_metrics(NULL), character(0))
  # A cutoffs table from an older run has no `usable` column at all.
  expect_identical(.qc_flat_metrics(cuts[, c("sample", "metric")]), character(0))
})

test_that(".qc_flat_note explains a flat metric, and says nothing when there is none", {
  expect_null(.qc_flat_note(character(0), 3))

  one <- .qc_flat_note("percent.hb", 3)
  expect_match(one, "percent.hb")
  expect_match(one, "\\bhas\\b")
  several <- .qc_flat_note(c("percent.hb", "blacklist_ratio"), 3)
  expect_match(several, "\\bhave\\b")
})

test_that(".qc_flat_note adds the lattice explanation only for a detected grid", {
  grid <- .qc_flat_note("neighbor_distance", 3, neighbor_grid = TRUE,
                        modal_share = 0.99, spacing = 11.3137)
  expect_match(grid, "fixed lattice")
  expect_match(grid, "99%")
  expect_match(grid, "11.31")

  # Same metric, but spacing genuinely varies: no lattice claim.
  expect_false(grepl("fixed lattice",
                     .qc_flat_note("neighbor_distance", 3, neighbor_grid = FALSE)))
  # A grid was detected, but this metric is not the spacing one.
  expect_false(grepl("fixed lattice",
                     .qc_flat_note("percent.hb", 3, neighbor_grid = TRUE,
                                   modal_share = 0.99, spacing = 11.3)))
})

# ============================================================================
# .qc_top_count_fraction()
# ============================================================================

test_that(".qc_top_count_fraction matches a dense brute-force calculation", {
  .skip_if_missing("Matrix")
  set.seed(4)
  m <- methods::as(Matrix::rsparsematrix(300, 60, density = 0.25,
                                         rand.x = function(n) rpois(n, 4) + 1),
                   "dgCMatrix")
  ref <- apply(as.matrix(m), 2, function(v) {
    s <- sum(v)
    if (s == 0) NA_real_ else 100 * sum(sort(v, decreasing = TRUE)[1:20]) / s
  })
  expect_equal(.qc_top_count_fraction(m, 20), ref, ignore_attr = TRUE)
})

test_that(".qc_top_count_fraction handles the degenerate cells", {
  .skip_if_missing("Matrix")
  one_gene <- methods::as(Matrix::Matrix(c(50, rep(0, 299)), ncol = 1, sparse = TRUE),
                          "dgCMatrix")
  expect_equal(.qc_top_count_fraction(one_gene, 20), 100)

  # An empty cell has no share to report; 0 would read as "no dominance".
  empty <- methods::as(Matrix::Matrix(0, nrow = 300, ncol = 1, sparse = TRUE),
                       "dgCMatrix")
  expect_true(is.na(.qc_top_count_fraction(empty, 20)))

  # Fewer detected genes than N: the whole cell is its own top N.
  few <- methods::as(Matrix::Matrix(c(3, 2, rep(0, 298)), ncol = 1, sparse = TRUE),
                     "dgCMatrix")
  expect_equal(.qc_top_count_fraction(few, 20), 100)
})

# ============================================================================
# .qc_neighbor_distance()
# ============================================================================

.qc_grid_fixture <- function(side = 10, pitch = 1, sample = "s1", image = "i1") {
  g <- expand.grid(x = seq_len(side), y = seq_len(side))
  data.frame(sample = sample, image = image,
             cell = sprintf("%s_%d", sample, seq_len(nrow(g))),
             x = g$x * pitch, y = g$y * pitch, stringsAsFactors = FALSE)
}

test_that(".qc_neighbor_distance measures the k-th neighbour on a known lattice", {
  .skip_if_missing("RANN")
  sp <- .qc_grid_fixture()
  nd <- .qc_neighbor_distance(sp, k = 6)

  # On a unit grid an interior point has four orthogonal neighbours at 1 and
  # four diagonals at sqrt(2), so neighbours five through eight all sit at
  # sqrt(2) and the sixth-nearest is sqrt(2), not 2.
  interior <- sp$x > 2 & sp$x < 9 & sp$y > 2 & sp$y < 9
  expect_equal(nd[interior], rep(sqrt(2), sum(interior)))
  # Edge points have fewer close neighbours, so they read further out --
  # which is what makes the metric mark tears and section edges.
  expect_gt(stats::median(nd[!interior]), stats::median(nd[interior]))
})

test_that(".qc_neighbor_distance scales with spacing and never crosses images", {
  .skip_if_missing("RANN")
  sp <- .qc_grid_fixture()
  nd <- .qc_neighbor_distance(sp, k = 6)
  expect_equal(.qc_neighbor_distance(.qc_grid_fixture(pitch = 0.5), k = 6), nd / 2)

  # Two sections sharing a coordinate frame must be measured separately,
  # otherwise cells match against a different piece of tissue.
  two <- rbind(sp, .qc_grid_fixture(sample = "s2", image = "i2"))
  nd2 <- .qc_neighbor_distance(two, k = 6)
  expect_equal(nd2[1:100], nd2[101:200])
})

test_that(".qc_neighbor_distance measures within the group it is given", {
  .skip_if_missing("RANN")
  # Two sections inside ONE image: a slide carrying serial sections, which
  # is what SplitSections() labels. Placed one pitch apart so cells at the
  # boundary of one find neighbours in the other. The gap has to be smaller
  # than the in-section spacing for grouping to matter at all, which is why
  # this went unnoticed on a real 36-section dataset -- there the sections
  # were far enough apart that it touched 0.018% of cells.
  a <- .qc_grid_fixture(sample = "s1", image = "i1")
  b <- .qc_grid_fixture(sample = "s1", image = "i1")
  b$x <- b$x + 10
  b$cell <- paste0("b", seq_len(nrow(b)))
  two <- rbind(a, b)
  sect <- rep(c("secA", "secB"), each = nrow(a))

  by_image   <- .qc_neighbor_distance(two, k = 6)
  by_section <- .qc_neighbor_distance(two, k = 6, group = sect)

  expect_false(isTRUE(all.equal(by_image, by_section)))
  # Grouping by image reaches into the next piece of tissue, so it can only
  # ever find a CLOSER neighbour -- which makes an edge cell read as an
  # interior one, blunting exactly the signal the metric exists for.
  expect_true(all(by_image <= by_section + 1e-9))
  # And only at the boundary: interior cells have their six nearest within
  # their own section either way.
  expect_lt(sum(abs(by_image - by_section) > 1e-9), nrow(two) / 2)
})

test_that(".qc_neighbor_distance is unchanged when a group adds nothing", {
  .skip_if_missing("RANN")
  # Sections far apart: no cell can reach across, so the grouping is moot.
  a <- .qc_grid_fixture(sample = "s1", image = "i1")
  b <- .qc_grid_fixture(sample = "s1", image = "i1")
  b$x <- b$x + 5000
  b$cell <- paste0("b", seq_len(nrow(b)))
  far  <- rbind(a, b)
  sect <- rep(c("secA", "secB"), each = nrow(a))
  expect_equal(.qc_neighbor_distance(far, k = 6),
               .qc_neighbor_distance(far, k = 6, group = sect))

  # And one section per image resolves exactly as the default did before
  # the `group` argument existed.
  expect_equal(.qc_neighbor_distance(a, k = 6),
               .qc_neighbor_distance(a, k = 6, group = a$sample))
})

test_that(".qc_neighbor_distance declines to guess with too few points", {
  .skip_if_missing("RANN")
  tiny <- .qc_grid_fixture(side = 1)
  expect_true(all(is.na(.qc_neighbor_distance(tiny, k = 6))))
  expect_null(.qc_neighbor_distance(NULL))
})

# ============================================================================
# .qc_blank_lod()
# ============================================================================

# A panel with a known answer: 10 negative-control probes, 40 real genes, of
# which exactly 10 are planted below the blanks' own level.
.qc_blank_fixture <- function(n_cells = 400, seed = 11) {
  set.seed(seed)
  m <- rbind(matrix(rpois(10 * n_cells, 0.10), nrow = 10),
             matrix(rpois(10 * n_cells, 0.02), nrow = 10),
             matrix(rpois(30 * n_cells, 5.00), nrow = 30))
  rownames(m) <- c(paste0("Blank-", 1:10), paste0("Weak", 1:10), paste0("Gene", 1:30))
  colnames(m) <- paste0("cell", seq_len(n_cells))
  list(list(name = "sec1", is_atac = FALSE,
            counts = methods::as(Matrix::Matrix(m, sparse = TRUE), "dgCMatrix")))
}
.qc_blank_re <- paste0("^(blank|negcontrolprobe|negcontrolcodeword|negprb|",
                       "negative|unassignedcodeword)")

test_that(".qc_blank_lod finds the genes sitting below the negative-control floor", {
  .skip_if_missing("Matrix")
  lod <- .qc_blank_lod(.qc_blank_fixture(), .qc_blank_re)

  expect_identical(lod$n_blank_probes, 10L)
  expect_identical(lod$n_genes, 40L)        # blanks excluded from the gene count
  expect_identical(lod$n_genes_below_floor, 10L)
  expect_gt(lod$signal_to_noise, 10)
})

test_that(".qc_blank_lod_genes names only the genes below the floor, capped", {
  .skip_if_missing("Matrix")
  g <- .qc_blank_lod_genes(.qc_blank_fixture(), .qc_blank_re)
  expect_true(all(grepl("^Weak", g$gene)))
  expect_lte(nrow(g), 15L)
  expect_true(all(g$mean_per_cell < g$blank_floor))
})

test_that(".qc_blank_lod returns NULL when there are no control probes", {
  .skip_if_missing("Matrix")
  s <- .qc_blank_fixture()
  rownames(s[[1]]$counts) <- paste0("Gene", seq_len(50))
  expect_null(.qc_blank_lod(s, .qc_blank_re))
  expect_null(.qc_blank_lod(list(list(name = "x", counts = NULL)), .qc_blank_re))
})

# ============================================================================
# .qc_peak_support()
# ============================================================================

test_that(".qc_peak_support measures how much of the shared peak set a sample has", {
  .skip_if_missing("Matrix")
  # CreateATACObjects() builds ONE combined peak set across samples, so a
  # per-sample peak count is constant by construction and says nothing. The
  # share of that set a sample actually supports is what varies with depth.
  mk <- function(nm, supported, n_peaks = 1000L, n_cells = 200L) {
    set.seed(nchar(nm) + supported)
    m <- Matrix::sparseMatrix(i = rep(seq_len(supported), each = 3),
                              j = sample(n_cells, supported * 3, replace = TRUE),
                              x = 1, dims = c(n_peaks, n_cells))
    list(name = nm, is_atac = TRUE,
         counts = methods::as(m, "dgCMatrix"))
  }
  ps <- .qc_peak_support(list(mk("deep", 800), mk("shallow", 300)))

  expect_identical(length(unique(ps$n_peaks_in_set)), 1L)
  expect_identical(ps$n_peaks_detected[ps$sample == "deep"], 800L)
  expect_identical(ps$n_peaks_detected[ps$sample == "shallow"], 300L)
  expect_identical(ps$sample[1], "shallow")       # worst sorted first
})

test_that(".qc_peak_support ignores gene-indexed samples", {
  .skip_if_missing("Matrix")
  expect_null(.qc_peak_support(.qc_blank_fixture()))
  expect_null(.qc_peak_support(list()))
})

# ============================================================================
# .qc_spatial_uniformity()
# ============================================================================

test_that(".qc_spatial_uniformity scores an even section against a patchy one", {
  mk_bins <- function(nm, weak_frac) {
    v <- rep(100, 40)
    if (weak_frac > 0) v[seq_len(round(40 * weak_frac))] <- 20
    data.frame(sample = nm, image = "i1", metric = "nCount", x = seq_along(v),
               y = 1, w = 1, value = v, n = 10, stringsAsFactors = FALSE)
  }
  un <- .qc_spatial_uniformity(rbind(mk_bins("even", 0), mk_bins("dim", 0.25)))

  expect_equal(un$pct_weak_tiles[un$sample == "even"], 0)
  expect_equal(un$pct_weak_tiles[un$sample == "dim"], 25)
  expect_identical(un$sample[1], "dim")           # worst sorted first
  # A handful of tiles is not a trend.
  expect_null(.qc_spatial_uniformity(mk_bins("x", 0)[1:5, ]))
  expect_null(.qc_spatial_uniformity(NULL))
})

# ============================================================================
# .qc_multiome_frame()
# ============================================================================

test_that(".qc_multiome_frame pairs both assays measured on the same cells", {
  md <- data.frame(nCount_RNA = c(100, 200, 300),
                   nCount_ATAC = c(1000, 5, 3000),
                   row.names = paste0("c", 1:3))
  s <- list(list(name = "m1", md = md, is_atac = FALSE,
                 gene_assay = "RNA", atac_assay = "ATAC"))
  mf <- .qc_multiome_frame(s, "RNA", "ATAC")

  expect_identical(nrow(mf), 3L)
  expect_identical(mf$rna_label[1], "nCount_RNA")
  expect_identical(mf$atac_label[1], "nCount_ATAC")
  # The failure this exists to show: healthy RNA, almost no ATAC.
  expect_identical(sum(mf$atac < 100), 1L)
})

test_that(".qc_multiome_frame returns NULL unless both assays are really there", {
  md <- data.frame(nCount_RNA = c(100, 200), row.names = c("c1", "c2"))
  rna_only <- list(list(name = "r1", md = md, is_atac = FALSE,
                        gene_assay = "RNA", atac_assay = NA_character_))
  expect_null(.qc_multiome_frame(rna_only, "RNA", character(0)))
  # An ATAC assay is recorded, but its nCount column isn't in the metadata.
  claimed <- list(list(name = "r1", md = md, is_atac = FALSE,
                       gene_assay = "RNA", atac_assay = "ATAC"))
  expect_null(.qc_multiome_frame(claimed, "RNA", "ATAC"))
})

# ---- Section tags on the spatial maps -----------------------------------

# Fixture: slides carrying several serial sections each, laid out as
# horizontal strips stacked vertically -- the layout SplitSections() leaves
# behind, and the one the maps could not previously identify.
.sec_fixture <- function(img, secs, n = 40) {
  do.call(rbind, lapply(seq_along(secs), function(j) {
    data.frame(image = img, sample = "obj", qc_section = secs[j],
               x = seq(0, 100, length.out = n),
               y = j * 200 + seq(0, 50, length.out = n),
               stringsAsFactors = FALSE)
  }))
}

test_that(".qc_section_labels tags each section and strips the panel's own name", {
  df <- rbind(.sec_fixture("M303agedfemale1", paste0("M303agedfemale1_sec", 1:5)),
              .sec_fixture("M303agedfemale2", paste0("M303agedfemale2_sec", 1:4)))
  lab <- .qc_section_labels(df, "image")

  expect_identical(nrow(lab), 9L)
  expect_identical(sort(lab$label[lab$facet == "M303agedfemale1"]),
                   paste0("sec", 1:5))
  # Every tag sits at the top of its own section and within its x-span, so
  # it lands in the gap above the tissue rather than on top of it.
  for (i in seq_len(nrow(lab))) {
    d <- df[df$image == lab$facet[i] & df$qc_section == lab$section[i], ]
    expect_identical(lab$y[i], max(d$y))
    expect_true(lab$x[i] >= min(d$x) && lab$x[i] <= max(d$x))
  }
})

test_that(".qc_section_labels stays silent when the strip title already names it", {
  # One section per image: Xenium, Visium, most CosMx. A tag here would
  # just repeat the facet title, so these reports must be unchanged.
  one <- rbind(.sec_fixture("xen_A", "xen_A"), .sec_fixture("xen_B", "xen_B"))
  expect_null(.qc_section_labels(one, "image"))
  # Mixed: only the slide holding several sections is tagged.
  mix <- rbind(.sec_fixture("slideA", paste0("slideA_s", 1:3)),
               .sec_fixture("solo", "solo"))
  m <- .qc_section_labels(mix, "image")
  expect_identical(nrow(m), 3L)
  expect_true(all(m$facet == "slideA"))
  expect_identical(m$label, paste0("s", 1:3))
})

test_that(".qc_section_labels declines the degenerate inputs", {
  df <- .sec_fixture("s", paste0("s_", 1:3))
  expect_null(.qc_section_labels(NULL, "image"))
  expect_null(.qc_section_labels(df[0, ], "image"))
  expect_null(.qc_section_labels(df[, c("image", "sample", "x", "y")], "image"))
  # Past the crowding cap the tags overlap each other, so none are drawn.
  big <- .sec_fixture("slideZ", sprintf("slideZ_s%02d", 1:25), n = 4)
  expect_null(.qc_section_labels(big, "image"))
})

test_that(".qc_section_short keeps the part that carries meaning", {
  # The facet's own name goes, separator and all.
  expect_identical(.qc_section_short(paste0("M303a_sec", 1:3), "M303a"),
                   paste0("sec", 1:3))
  # No facet prefix: fall back to the shared prefix, but trimmed to its last
  # separator, so these stay "rep1".."rep3" rather than a bare "1".."3".
  expect_identical(.qc_section_short(paste0("brainA_rep", 1:3), "slide1"),
                   paste0("rep", 1:3))
  # Nothing shared: the names are already as short as they can honestly be.
  expect_identical(.qc_section_short(c("alpha", "beta"), "s"),
                   c("alpha", "beta"))
  # Stripping that would collide must not happen.
  expect_identical(.qc_section_short(c("s_a", "s_a_b"), "zzz"),
                   c("s_a", "s_a_b"))
})

test_that(".qc_section_label_layer draws only facets the map is drawing", {
  skip_if_not_installed("ggplot2")
  df <- rbind(.sec_fixture("slideA", paste0("slideA_s", 1:3)),
              .sec_fixture("slideB", paste0("slideB_s", 1:2)))
  lab <- .qc_section_labels(df, "image")

  full <- .qc_section_label_layer(lab, "image", "image", df)
  expect_s3_class(full, "Layer")
  expect_identical(nrow(full$data), 5L)
  # A metric with no data on slideB must not resurrect an empty panel.
  part <- .qc_section_label_layer(lab, "image", "image",
                                  df[df$image == "slideA", ])
  expect_identical(nrow(part$data), 3L)
  # The map facets by something else than the tags were built for.
  expect_null(.qc_section_label_layer(lab, "sample", "image", df))
  expect_null(.qc_section_label_layer(NULL, "image", "image", df))
})

test_that(".qc_layer_map accepts section tags without disturbing the rings", {
  skip_if_not_installed("ggplot2")
  df <- rbind(.sec_fixture("slideA", paste0("slideA_s", 1:3)),
              .sec_fixture("slideB", paste0("slideB_s", 1:2)))
  df$qc_fold_layer <- 0L
  df$qc_fold_layer[df$qc_section == "slideA_s2"] <- 1L
  lab <- .qc_section_labels(df, "image")

  bare <- .qc_layer_map(df, "qc_fold_layer", "Fold layer")
  tagged <- .qc_layer_map(df, "qc_fold_layer", "Fold layer",
                          labels = lab, label_facet = "image")
  expect_s3_class(bare, "ggplot")
  expect_s3_class(tagged, "ggplot")
  # One extra layer, and the ring layer is untouched.
  expect_identical(length(tagged$layers), length(bare$layers) + 1L)
  expect_identical(nrow(tagged$layers[[2]]$data), 5L)
})
