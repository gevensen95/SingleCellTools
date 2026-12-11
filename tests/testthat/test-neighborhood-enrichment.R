# Tests for the 2.9 additions to NeighborhoodEnrichment(): `strata`,
# `max_dist`, `log2oe`, `per_fov`, `n_cells`, and PlotNeighborhoodEnrichment()'s
# `value` argument. The pre-2.9 behaviour (spatial enrichment recovery, niche
# assignment, input validation, RNG hygiene) is covered in test-spatial.R.

# Two FOVs, each split into a left and a right compartment. With
# planted = TRUE every TypeA cell sits in the left compartment and every
# TypeB in the right, so same-type "enrichment" is nothing but anatomy --
# the case `strata` exists to neutralise. `allone` is a single-valued
# column (one stratum per FOV); `block` carries NAs.
.make_strata_obj <- function(seed = 1, n_per_fov = 120, planted = TRUE,
                             n_na_block = 0) {
  set.seed(seed)
  fov_names <- c("fovA", "fovB")
  n_total <- length(fov_names) * n_per_fov
  ids <- character(n_total); ct <- character(n_total)
  comp <- character(n_total); coords_list <- list()

  for (i in seq_along(fov_names)) {
    fov  <- fov_names[i]
    rows <- ((i - 1) * n_per_fov + 1):(i * n_per_fov)
    x <- stats::runif(n_per_fov, 0, 100); y <- stats::runif(n_per_fov, 0, 100)
    compartment <- ifelse(x < 50, "left", "right")
    celltype <- if (planted) {
      ifelse(compartment == "left", "TypeA", "TypeB")
    } else {
      sample(c("TypeA", "TypeB"), n_per_fov, replace = TRUE)
    }
    ids[rows]  <- paste0(fov, "_c", seq_len(n_per_fov))
    ct[rows]   <- celltype
    comp[rows] <- compartment
    coords_list[[fov]] <- data.frame(x = x, y = y, cell = ids[rows],
                                     stringsAsFactors = FALSE)
  }

  counts <- matrix(stats::rpois(10 * n_total, lambda = 3), nrow = 10,
                   dimnames = list(paste0("Gene", 1:10), ids))
  storage.mode(counts) <- "double"
  block <- rep("b1", n_total)
  if (n_na_block > 0) block[seq_len(n_na_block)] <- NA_character_
  meta <- data.frame(celltype = ct, compartment = comp,
                     allone = "s", block = block,
                     row.names = ids, stringsAsFactors = FALSE)
  obj <- SeuratObject::CreateSeuratObject(
    counts = methods::as(counts, "CsparseMatrix"), meta.data = meta, assay = "RNA")
  for (fov in fov_names) {
    obj[[fov]] <- SeuratObject::CreateFOV(
      coords = list(centroids = SeuratObject::CreateCentroids(coords_list[[fov]])),
      type = "centroids", assay = "RNA", key = paste0(fov, "_"))
  }
  obj
}

# One FOV holding two tissue sections 1,000 units apart, all TypeA on the
# left and TypeB on the right, with few enough cells per section that k
# nearest neighbours has to reach across the gap.
.make_two_section_obj <- function(n_per_section = 6, gap = 1000) {
  set.seed(1)
  n <- 2 * n_per_section
  x <- c(stats::runif(n_per_section, 0, 20),
         stats::runif(n_per_section, gap, gap + 20))
  y <- stats::runif(n, 0, 20)
  ids <- paste0("fov1_c", seq_len(n))
  ct  <- rep(c("TypeA", "TypeB"), each = n_per_section)
  counts <- matrix(stats::rpois(10 * n, lambda = 3), nrow = 10,
                   dimnames = list(paste0("Gene", 1:10), ids))
  storage.mode(counts) <- "double"
  obj <- SeuratObject::CreateSeuratObject(
    counts = methods::as(counts, "CsparseMatrix"),
    meta.data = data.frame(celltype = ct, row.names = ids,
                           stringsAsFactors = FALSE), assay = "RNA")
  obj[["fov1"]] <- SeuratObject::CreateFOV(
    coords = list(centroids = SeuratObject::CreateCentroids(
      data.frame(x = x, y = y, cell = ids, stringsAsFactors = FALSE))),
    type = "centroids", assay = "RNA", key = "fov1_")
  obj
}


test_that("NeighborhoodEnrichment defaults reproduce the v2.8 reference exactly", {
  # The reference is generated once by dev/make_neighborhood_fixture.R,
  # which pulls R/NeighborhoodEnrichment.R straight out of the v2.8 tag and
  # runs it on this same fixture -- the only way to compare against v2.8
  # once the working tree has moved on. Skipped, not failed, when absent.
  .skip_if_missing("Seurat", "SeuratObject")
  path <- testthat::test_path("fixtures", "neighborhood_v28.rds")
  skip_if_not(file.exists(path),
              "v2.8 reference missing -- run: Rscript dev/make_neighborhood_fixture.R")
  ref <- readRDS(path)
  obj <- do.call(.make_spatial_obj, ref$fixture)
  res <- suppressMessages(do.call(NeighborhoodEnrichment, c(list(obj), ref$call)))
  for (nm in names(ref$result)) {
    got  <- res[[nm]]
    want <- ref$result[[nm]]
    if (nm == "results") {
      # `results` gained a log2oe column in 2.9; compare the v2.8 columns.
      got <- got[, colnames(want), drop = FALSE]
      # expand.grid() leaves an "out.attrs" attribute on the data frame, and
      # subsetting the columns above drops it. Clear it on both sides so the
      # comparison is of the numbers, not an artefact of this test's own
      # subsetting.
      attr(got, "out.attrs")  <- NULL
      attr(want, "out.attrs") <- NULL
    }
    expect_equal(got, want, info = nm)
  }
})

test_that("NeighborhoodEnrichment: one stratum per FOV equals strata = NULL", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE)
  args <- list(obj, group.by = "celltype", k = 6, n_perm = 20,
               assign_niches = FALSE, seed = 7)
  plain <- suppressMessages(do.call(NeighborhoodEnrichment, args))
  one   <- suppressMessages(do.call(NeighborhoodEnrichment,
                                    c(args, list(strata = "allone"))))
  expect_equal(one$observed, plain$observed)
  expect_equal(one$expected, plain$expected)
  expect_equal(one$z, plain$z)
  expect_identical(one$strata, "allone")
  expect_null(plain$strata)
})

test_that("NeighborhoodEnrichment stratified permutation never moves a label between strata", {
  # Observable form of "label counts within each stratum are preserved":
  # stratify on the labels themselves and every stratum holds one label, so
  # a correct shuffle is a complete no-op and expected must equal observed
  # to the last count. Any leak across strata would move counts.
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE)
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 20, assign_niches = FALSE,
    strata = "celltype"))
  expect_equal(res$expected, res$observed)
  expect_equal(unname(res$log2oe), matrix(0, nrow = nrow(res$z), ncol = ncol(res$z)))
})

test_that("NeighborhoodEnrichment: strata removes enrichment that is purely compartment", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = TRUE)
  args <- list(obj, group.by = "celltype", k = 6, n_perm = 30,
               assign_niches = FALSE, seed = 3)
  plain <- suppressMessages(do.call(NeighborhoodEnrichment, args))
  strat <- suppressMessages(do.call(NeighborhoodEnrichment,
                                    c(args, list(strata = "compartment"))))
  same <- plain$results$focal == plain$results$neighbor
  expect_true(all(plain$results$z[same] > 0))          # anatomy reads as enrichment
  expect_true(all(abs(strat$z) < 1e-6))                # and vanishes once held fixed
})

test_that("NeighborhoodEnrichment holds NA-stratum cells fixed and reports them", {
  .skip_if_missing("Seurat", "SeuratObject")
  n_per_fov <- 60
  # Every cell's stratum is NA -> nothing is ever shuffled -> the "null" is
  # the observed arrangement itself.
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = n_per_fov,
                          n_na_block = 2 * n_per_fov)
  msgs <- testthat::capture_messages(
    res <- NeighborhoodEnrichment(obj, group.by = "celltype", k = 6,
                                  n_perm = 10, assign_niches = FALSE,
                                  strata = "block"))
  expect_true(any(grepl(sprintf("%d cell\\(s\\) have an NA stratum", 2 * n_per_fov),
                        msgs)))
  expect_equal(res$expected, res$observed)
})

test_that("NeighborhoodEnrichment max_dist stops neighbour pairs crossing a gap", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_two_section_obj()
  args <- list(obj, group.by = "celltype", k = 8, n_perm = 10,
               assign_niches = FALSE, seed = 1)
  far  <- suppressMessages(do.call(NeighborhoodEnrichment, args))
  near <- suppressMessages(do.call(NeighborhoodEnrichment,
                                   c(args, list(max_dist = 100))))
  # Without a cap, kNN reaches across the 1,000-unit gap.
  expect_gt(far$observed["TypeA", "TypeB"], 0)
  expect_equal(far$n_dropped_pairs, 0L)
  # With it, no pair crosses, and the dropped slots are counted.
  expect_equal(unname(near$observed["TypeA", "TypeB"]), 0)
  expect_equal(unname(near$observed["TypeB", "TypeA"]), 0)
  expect_gt(near$n_dropped_pairs, 0)
  # max_dist = Inf is the default path.
  expect_equal(suppressMessages(do.call(NeighborhoodEnrichment,
                                        c(args, list(max_dist = Inf))))$observed,
               far$observed)
})

test_that("NeighborhoodEnrichment max_dist leaves the niche composition usable", {
  # Regression guard: the composition matrix counts neighbour labels with
  # rowSums(), which returns NA for any cell holding a dropped (NA) slot
  # unless na.rm = TRUE -- that would have poisoned the clustering.
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 60)
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 8, n_perm = 5, assign_niches = TRUE,
    n_niches = 2, max_dist = 12))
  expect_gt(res$n_dropped_pairs, 0)
  expect_false(anyNA(res$composition))
  expect_false(anyNA(res$niche))
})

test_that("NeighborhoodEnrichment per_fov results sum back to the pooled matrices", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 80)
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 20, assign_niches = FALSE,
    seed = 11, per_fov = TRUE))
  pf <- res$per_fov_results
  expect_true(all(c("fov", "focal", "neighbor", "observed", "expected", "z",
                    "log2oe", "n_focal", "n_neighbor") %in% colnames(pf)))
  expect_setequal(unique(pf$fov), c("fovA", "fovB"))

  pool <- function(v) {
    s <- tapply(v, paste(pf$focal, pf$neighbor), sum)
    key <- paste(rep(rownames(res$observed), times = ncol(res$observed)),
                 rep(colnames(res$observed), each = nrow(res$observed)))
    matrix(as.numeric(s[key]), nrow = nrow(res$observed),
           dimnames = dimnames(res$observed))
  }
  expect_equal(pool(pf$observed), res$observed)
  expect_equal(pool(pf$expected), res$expected)
  # per_fov = FALSE returns nothing extra.
  expect_null(suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 5,
    assign_niches = FALSE))$per_fov_results)
})

test_that("NeighborhoodEnrichment log2oe is log2((observed + 1) / (expected + 1))", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 60)
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 15, assign_niches = FALSE))
  expect_equal(res$log2oe, log2((res$observed + 1) / (res$expected + 1)))
  expect_equal(res$results$log2oe,
               log2((res$results$observed + 1) / (res$results$expected + 1)))
})

test_that("NeighborhoodEnrichment n_cells counts every non-NA label", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 50)
  obj$celltype[1:10] <- NA                      # dropped from the analysis
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 10, assign_niches = FALSE))
  expect_equal(sum(res$n_cells), sum(!is.na(obj$celltype)))
  expect_setequal(names(res$n_cells), c("TypeA", "TypeB"))
})

test_that("NeighborhoodEnrichment is reproducible at workers > 1 with the new arguments", {
  .skip_if_missing("Seurat", "SeuratObject", "future", "future.apply")
  skip_on_cran()
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 50)
  # Called directly rather than through do.call(): do.call() substitutes the
  # Seurat object itself into the call, and anything downstream that deparses
  # that call then works on a multi-megabyte expression. parallelly's
  # deprecation warner for future::supportsMulticore() does exactly that and
  # dies with "variable names are limited to 10000 bytes". Naming `obj` keeps
  # a symbol in the call instead of the object.
  run <- function() suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 10, assign_niches = FALSE,
    seed = 5, workers = 2, strata = "compartment", max_dist = 60,
    per_fov = TRUE))
  a <- run()
  b <- run()
  expect_equal(a$z, b$z)
  expect_equal(a$per_fov_results, b$per_fov_results)
})

test_that("NeighborhoodEnrichment validates strata, max_dist and per_fov", {
  .skip_if_missing("Seurat", "SeuratObject")
  obj <- .make_strata_obj(planted = FALSE, n_per_fov = 20)
  expect_error(NeighborhoodEnrichment(obj, group.by = "celltype", strata = "nope"),
               "not in metadata")
  expect_error(NeighborhoodEnrichment(obj, group.by = "celltype", strata = 1),
               "character vector")
  expect_error(NeighborhoodEnrichment(obj, group.by = "celltype", max_dist = -5),
               "positive number")
  expect_error(NeighborhoodEnrichment(obj, group.by = "celltype", per_fov = "yes"),
               "TRUE or FALSE")
})


# ---- PlotNeighborhoodEnrichment(value = ) ----------------------------------

test_that("PlotNeighborhoodEnrichment draws z or log2oe and labels the scale", {
  .skip_if_missing("Seurat", "SeuratObject", "ggplot2")
  obj <- .make_strata_obj(planted = TRUE, n_per_fov = 60)
  res <- suppressMessages(NeighborhoodEnrichment(
    obj, group.by = "celltype", k = 6, n_perm = 10, assign_niches = FALSE))

  p_z <- PlotNeighborhoodEnrichment(res)
  p_o <- PlotNeighborhoodEnrichment(res, value = "log2oe")
  expect_s3_class(p_z, "ggplot")
  expect_s3_class(p_o, "ggplot")
  expect_equal(p_z$data$plot_value, res$results$z)
  expect_equal(p_o$data$plot_value, res$results$log2oe)
  expect_error(PlotNeighborhoodEnrichment(res, value = "nope"), "arg")

  # A result from before 2.9 has no log2oe column -- say so plainly.
  old <- res
  old$results$log2oe <- NULL
  expect_error(PlotNeighborhoodEnrichment(old, value = "log2oe"), "older version")
})
