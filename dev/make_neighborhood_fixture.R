#!/usr/bin/env Rscript
#
# Regenerate the v2.8 reference for NeighborhoodEnrichment()'s defaults.
#
# tests/testthat/test-neighborhood-enrichment.R asserts that calling
# NeighborhoodEnrichment() with default arguments returns exactly what v2.8
# returned -- the guarantee the 2.9 additions (`strata`, `max_dist`,
# `per_fov`, `log2oe`, `n_cells`) are supposed to keep. Once the function in
# the working tree has been edited, that output can no longer be produced
# from it, so this script pulls R/NeighborhoodEnrichment.R straight out of
# the git tag, evaluates it into a throwaway environment parented on the
# package namespace (so its internal helpers -- .assert_seurat(),
# .get_fov_coords(), .setup_future_plan() -- still resolve), and runs that
# old copy on the same fixture the test builds.
#
# Run once from the package root:
#
#   Rscript dev/make_neighborhood_fixture.R
#
# It writes tests/testthat/fixtures/neighborhood_v28.rds, which is committed.
# Day-to-day testing never needs this script; re-run it only if the fixture
# object or the reference tag changes. The test skips (it does not fail) when
# the file is absent, so a fresh clone is never blocked by it.

make_neighborhood_fixture <- function(
    tag     = "v2.8",
    out     = file.path("tests", "testthat", "fixtures",
                        "neighborhood_v28.rds"),
    fixture = list(seed = 1, n_per_fov = 150),
    # No `workers` here: it arrived after v2.8 (commit 81df868), so v2.8's
    # signature has no such argument. That commit is the only functional
    # change to this file between v2.8 and the 2.9 work, and at workers = 1
    # its lapply() draws sample(labels) in the same order as the inline loop
    # it replaced -- so the sequential numbers are identical either way and
    # this is still a genuine v2.8 reference.
    call    = list(group.by = "celltype", k = 10, n_perm = 50,
                   assign_niches = FALSE, seed = 1)) {

  if (!file.exists("DESCRIPTION")) {
    stop("Run this from the package root (no DESCRIPTION here).")
  }
  for (pkg in c("devtools", "Seurat", "SeuratObject")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required to build the fixture.")
    }
  }

  # The old source, straight from git -- never from the working tree.
  src <- tryCatch(
    system2("git", c("show", paste0(tag, ":R/NeighborhoodEnrichment.R")),
            stdout = TRUE, stderr = TRUE),
    error = function(e) stop("git show failed: ", conditionMessage(e))
  )
  if (!is.null(attr(src, "status")) && attr(src, "status") != 0) {
    stop("Could not read R/NeighborhoodEnrichment.R at tag '", tag, "':\n",
         paste(src, collapse = "\n"))
  }

  message("--- Loading the package (for the internal helpers the old copy calls) ---")
  devtools::load_all(".", quiet = TRUE)

  old_env <- new.env(parent = asNamespace("SingleCellTools"))
  eval(parse(text = paste(src, collapse = "\n")), envir = old_env)
  old_fn <- get("NeighborhoodEnrichment", envir = old_env)

  # Arguments added after the reference tag can't be passed to it. Drop them
  # and store the trimmed call, so the test drives both versions with exactly
  # the same arguments rather than failing on "unused argument".
  dropped <- setdiff(names(call), names(formals(old_fn)))
  if (length(dropped)) {
    message(sprintf("--- %s has no %s argument(s); dropping from the reference call ---",
                    tag, paste(dropped, collapse = ", ")))
    call <- call[setdiff(names(call), dropped)]
  }

  message(sprintf("--- Building the fixture object (%s) ---",
                  paste(names(fixture), unlist(fixture), sep = " = ",
                        collapse = ", ")))
  source(file.path("tests", "testthat", "helper-spatial.R"), local = TRUE)
  obj <- do.call(.make_spatial_obj, fixture)

  message(sprintf("--- Running %s NeighborhoodEnrichment() ---", tag))
  res <- suppressMessages(do.call(old_fn, c(list(obj), call)))

  # Only the elements the compatibility promise covers. `niche`,
  # `composition` and `obj` are left out: the reference call sets
  # assign_niches = FALSE, and a whole Seurat object has no business in a
  # test fixture.
  keep <- c("z", "p", "padj", "observed", "expected", "results")
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(tag       = tag,
               generated = as.character(Sys.Date()),
               r_version = paste0(R.version$major, ".", R.version$minor),
               fixture   = fixture,
               call      = call,
               result    = res[keep]),
          out)
  message(sprintf("--- Wrote %s (%s) ---", out,
                  format(structure(file.size(out), class = "object_size"),
                         units = "auto")))
  invisible(out)
}

if (identical(environment(), globalenv()) && !interactive()) {
  make_neighborhood_fixture()
}
