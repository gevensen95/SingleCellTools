#' Neighborhood enrichment between cell types across one or many FOVs
#'
#' For each pair of \code{group.by} labels, counts how often they appear as
#' k-nearest neighbors of each other and compares to a random permutation
#' null. Returns z-scores, empirical p-values, BH-adjusted q-values, and
#' the underlying observed / expected count matrices.
#'
#' Neighbors are computed \strong{within each FOV} (cells in different FOVs
#' are never considered neighbors), but observed and null counts are pooled
#' across FOVs before computing the final statistics. This gives a single
#' tissue-level enrichment estimate while respecting FOV boundaries.
#'
#' \strong{Niche designation (optional).} When \code{assign_niches = TRUE},
#' the function also computes a per-cell neighborhood composition vector
#' (the cell-type fractions among each cell's k nearest neighbors),
#' clusters cells across all FOVs into \code{n_niches} groups using the
#' chosen method, and returns the per-cell niche labels in \code{$niche}.
#' If \code{add_to_meta = TRUE} (the default), these labels are also written
#' to \code{obj@meta.data[[niche_col]]} on a copy of \code{obj}, which is
#' returned as \code{$obj} in the result list alongside the stats -- e.g.
#' \code{res <- NeighborhoodEnrichment(combined, ...); combined <- res$obj}.
#' Cells not covered by any requested FOV (or with an \code{NA}
#' \code{group.by} label) get \code{NA} in this column.
#'
#' \strong{Stratified null (optional).} The default null shuffles labels
#' across the whole FOV, so any enrichment that follows anatomy -- grey
#' versus white matter, cortex versus medulla -- shows up as a strong
#' result even when it says nothing about the comparison of interest.
#' Passing \code{strata} restricts each shuffle to cells sharing a stratum,
#' so the null keeps that structure fixed and the test asks only whether
#' cell types sit together \emph{beyond} it. Strata are formed from the
#' interaction of the named metadata columns, within each FOV.
#'
#' \strong{Comparing across samples.} \code{z} grows with the number of
#' cells, so two samples that differ in cell density are not comparable on
#' \code{z} even when their neighbourhoods are identical. \code{log2oe},
#' \code{log2((observed + 1) / (expected + 1))}, does not have that
#' dependence and is the quantity to compare between animals or groups.
#'
#' \strong{P-value calculation.} Two-sided empirical p-value: for each pair
#' (i, j), let \eqn{p_{up} = (1 + \#\{perm_{ij} \ge obs_{ij}\}) /
#' (n\_perm + 1)} and \eqn{p_{down}} symmetrically. The reported p-value is
#' \eqn{2 \cdot \min(p_{up}, p_{down})}, capped at 1.
#'
#' @param obj A Seurat object with spatial coordinates.
#' @param group.by Metadata column with cell-type / cluster labels.
#' @param fovs Character vector of FOV / image names. \code{NULL} (default)
#'   uses every image attached to the object.
#' @param k Number of nearest neighbors per cell. Default 10.
#' @param n_perm Number of permutations for the null. Default 100.
#' @param seed Random seed. Also reset immediately before niche clustering
#'   (when \code{assign_niches = TRUE}), so the niche assignment is
#'   reproducible on its own and doesn't shift when \code{n_perm} changes.
#' @param assign_niches Logical; if TRUE (default), also cluster cells by
#'   their neighborhood composition into \code{n_niches} groups and return
#'   the per-cell niche labels. If \code{FALSE}, only the enrichment stats
#'   are computed/returned.
#' @param n_niches Number of niche clusters to produce when
#'   \code{assign_niches = TRUE}. Default 5.
#' @param niche_method Clustering method: \code{"kmeans"} (default, scales
#'   to large datasets) or \code{"hclust"} (Ward's linkage on Euclidean
#'   distance; quadratic memory, suitable for < ~10k cells).
#' @param niche_prefix String prepended to each numeric cluster id to form
#'   the niche label. Default \code{"niche_"} (e.g. \code{"niche_3"}).
#' @param add_to_meta Logical; if TRUE (default) and \code{assign_niches =
#'   TRUE}, attach a copy of \code{obj} with the per-cell niche labels
#'   written to \code{obj@meta.data[[niche_col]]} as \code{$obj} in the
#'   returned list (see Details). Has no effect if \code{assign_niches =
#'   FALSE}.
#' @param niche_col Name of the metadata column to write niche labels to
#'   when \code{add_to_meta = TRUE}. Default \code{"niche"}.
#' @param workers Number of parallel workers to use (via \code{future.apply})
#'   for the per-permutation counting within each FOV. Default \code{1}
#'   (sequential -- the historical, fully reproducible behavior, unchanged
#'   from before this parameter existed). With \code{workers > 1},
#'   permutations are drawn using \code{future.seed = TRUE} parallel-safe
#'   RNG streams rather than the single sequential stream used at
#'   \code{workers = 1}; results are still reproducible for a fixed
#'   \code{seed} and \code{workers}, but will not match the
#'   \code{workers = 1} values exactly. Only worth raising for large
#'   \code{n_perm} and/or many large FOVs.
#' @param strata Character vector of metadata column names, or \code{NULL}
#'   (the default, which keeps the unstratified null). Within each FOV,
#'   labels are shuffled only among cells sharing a stratum -- the
#'   interaction of these columns. Neighbour indices are unaffected. Cells
#'   whose stratum is \code{NA} in any of the columns keep their label in
#'   every permutation and stay in the neighbour graph; their number is
#'   reported in a message. A stratum holding a single cell is allowed;
#'   that cell keeps its label.
#' @param max_dist Maximum neighbour distance, in the coordinate units of
#'   the images (microns for Xenium / MERSCOPE). \code{Inf} (the default)
#'   keeps every one of the k neighbours. Neighbour slots farther than this
#'   are dropped from both observed and permuted counts, which stops a cell
#'   at the edge of one tissue section counting neighbours on a different
#'   section in the same FOV. Note that a cell all of whose neighbours are
#'   dropped still counts in \code{n_cells} but contributes no pairs; with
#'   \code{assign_niches = TRUE}, its composition is computed from whichever
#'   neighbours survive.
#' @param per_fov Logical; if \code{TRUE}, also return
#'   \code{per_fov_results}, one row per (FOV, focal, neighbor) computed
#'   from that FOV's own observed and permuted counts. The permutations are
#'   the ones already drawn for the pooled statistics, not a second draw.
#'   Default \code{FALSE}. Holding each FOV's permutation matrices costs
#'   roughly \code{n_fov * n_types^2 * n_perm} doubles.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{\code{z}}{Matrix of z-scores: rows = focal cell type,
#'       cols = neighbor cell type.}
#'     \item{\code{p}}{Matrix of two-sided empirical p-values.}
#'     \item{\code{padj}}{BH-adjusted q-values.}
#'     \item{\code{observed}}{Pooled observed neighbor-count matrix.}
#'     \item{\code{expected}}{Pooled permutation-mean count matrix.}
#'     \item{\code{log2oe}}{Matrix of
#'       \code{log2((observed + 1) / (expected + 1))}, same dimnames as
#'       \code{z}. Comparable across samples of different size (see
#'       Details).}
#'     \item{\code{n_cells}}{Named integer vector of cells per label over
#'       the requested FOVs, after dropping \code{NA} labels.}
#'     \item{\code{strata}}{The \code{strata} column names used, or
#'       \code{NULL}.}
#'     \item{\code{n_dropped_pairs}}{Number of neighbour slots dropped by
#'       \code{max_dist} (0 when \code{max_dist = Inf}).}
#'     \item{\code{results}}{Long-form data frame with columns
#'       \code{focal}, \code{neighbor}, \code{observed}, \code{expected},
#'       \code{z}, \code{p}, \code{padj}, \code{log2oe}, sorted by
#'       \code{padj}.}
#'     \item{\code{per_fov_results}}{(only if \code{per_fov = TRUE})
#'       long-form data frame with columns \code{fov}, \code{focal},
#'       \code{neighbor}, \code{observed}, \code{expected}, \code{z},
#'       \code{log2oe}, \code{n_focal}, \code{n_neighbor}. Summing
#'       \code{observed} and \code{expected} over FOVs reproduces the
#'       pooled matrices.}
#'     \item{\code{niche}}{(only if \code{assign_niches = TRUE}) named
#'       character vector of niche labels, one per cell across all FOVs.}
#'     \item{\code{composition}}{(only if \code{assign_niches = TRUE})
#'       cells x cell-type matrix of neighborhood composition fractions
#'       (rows sum to ~1).}
#'     \item{\code{obj}}{(only if \code{assign_niches = TRUE} and
#'       \code{add_to_meta = TRUE}) a copy of the input Seurat object with
#'       the per-cell niche labels written to
#'       \code{obj@meta.data[[niche_col]]} (see Details).}
#'   }
#' @seealso \code{\link{PlotNeighborhoodEnrichment}} for a ready-made
#'   diverging heatmap of the \code{z}/\code{padj} results.
#' @importFrom Seurat GetTissueCoordinates
#' @importFrom RANN nn2
#' @importFrom stats sd p.adjust kmeans dist hclust cutree
#' @export
NeighborhoodEnrichment <- function(obj,
                                   group.by,
                                   fovs          = NULL,
                                   k             = 10,
                                   n_perm        = 100,
                                   seed          = 1,
                                   assign_niches = TRUE,
                                   n_niches      = 5,
                                   niche_method  = c("kmeans", "hclust"),
                                   niche_prefix  = "niche_",
                                   add_to_meta   = TRUE,
                                   niche_col     = "niche",
                                   workers       = 1,
                                   # Appended rather than slotted in beside
                                   # the arguments they relate to, so no
                                   # existing positional call changes meaning.
                                   strata        = NULL,
                                   max_dist      = Inf,
                                   per_fov       = FALSE) {

  niche_method <- match.arg(niche_method)
  .assert_seurat(obj)
  if (is.null(fovs)) fovs <- names(obj@images)
  if (!length(fovs)) stop("No FOVs in obj@images.")
  missing_fovs <- setdiff(fovs, names(obj@images))
  if (length(missing_fovs)) {
    stop("FOV(s) not in obj@images: ", paste(missing_fovs, collapse = ", "))
  }
  if (!group.by %in% colnames(obj@meta.data)) {
    stop("group.by '", group.by, "' not in metadata.")
  }
  if (isTRUE(assign_niches) && n_niches < 2) {
    stop("`n_niches` must be >= 2.")
  }
  if (!is.null(strata)) {
    if (!is.character(strata) || !length(strata) || anyNA(strata) ||
        !all(nzchar(strata))) {
      stop("`strata` must be a character vector of metadata column names, or NULL.")
    }
    missing_strata <- setdiff(strata, colnames(obj@meta.data))
    if (length(missing_strata)) {
      stop("`strata` column(s) not in metadata: ",
           paste(missing_strata, collapse = ", "))
    }
  }
  if (!is.numeric(max_dist) || length(max_dist) != 1 || is.na(max_dist) ||
      max_dist <= 0) {
    stop("`max_dist` must be a single positive number, or Inf.")
  }
  if (!is.logical(per_fov) || length(per_fov) != 1 || is.na(per_fov)) {
    stop("`per_fov` must be TRUE or FALSE.")
  }

  # Save/restore the caller's global RNG state -- this function calls
  # set.seed() below (once for the permutation null, and again before niche
  # clustering) and shouldn't leak a fixed seed into the caller's session.
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  # ---- Optional parallel plan for the per-permutation counting below -----
  # Deliberately not .resolve_workers()/.setup_future_plan()'s usual
  # "defaults to the sample count" convention (workers_utils.R) -- that
  # messaging is written for the per-sample loaders (CreateRNAObjects() and
  # friends), where `workers` defaults to the number of samples. Here
  # `workers` defaults to 1 (sequential, matching this function's behavior
  # before this parameter existed) and parallelizes permutations instead,
  # so a sample-count-flavored error message would be misleading.
  if (!is.numeric(workers) || length(workers) != 1 || is.na(workers) ||
      workers < 1 || workers != as.integer(workers)) {
    stop("`workers` must be a single positive integer.")
  }
  workers <- as.integer(workers)
  if (workers > 1) {
    n_cores <- suppressWarnings(parallel::detectCores())
    if (!is.na(n_cores) && workers > n_cores) {
      stop(sprintf(
        "workers = %d exceeds the %d core(s) available on this machine. Pass workers = %d (or lower).",
        workers, n_cores, n_cores))
    }
    cleanup <- .setup_future_plan(workers)
    on.exit(cleanup(), add = TRUE)
  }

  # ---- Collect coords + labels per FOV (single pass) ---------------------
  # Named `fov_data`, not `per_fov` -- that name is now the argument above.
  fov_data <- vector("list", length(fovs))
  names(fov_data) <- fovs
  n_na_strata <- 0L
  for (fov in fovs) {
    coords_mat <- .get_fov_coords(obj, fov, cells = rownames(obj@meta.data))
    cells_in_fov <- rownames(coords_mat)
    labels <- as.character(obj@meta.data[cells_in_fov, group.by, drop = TRUE])
    keep <- !is.na(labels)
    strata_key <- NULL
    if (!is.null(strata)) {
      sv <- lapply(obj@meta.data[cells_in_fov[keep], strata, drop = FALSE],
                   as.character)
      # One key per cell from the interaction of the strata columns. "\r" is
      # the separator because a metadata value will not contain it, so two
      # different column combinations cannot collide into one stratum.
      strata_key <- do.call(paste, c(sv, list(sep = "\r")))
      # NA anywhere in the interaction makes the whole key NA: paste() would
      # otherwise turn it into the literal string "NA" and silently pool
      # every such cell into one stratum.
      strata_key[Reduce(`|`, lapply(sv, is.na))] <- NA_character_
      n_na_strata <- n_na_strata + sum(is.na(strata_key))
    }
    fov_data[[fov]] <- list(
      coords     = coords_mat[keep, , drop = FALSE],
      labels     = labels[keep],
      strata_key = strata_key
    )
  }
  all_types <- sort(unique(unlist(lapply(fov_data, function(x) x$labels))))
  n_types   <- length(all_types)
  if (!n_types) stop("No non-NA labels across the requested FOVs.")
  if (!is.null(strata) && n_na_strata > 0) {
    message(sprintf(
      "  %d cell(s) have an NA stratum; their labels are held fixed in every permutation.",
      n_na_strata))
  }

  empty_mat <- function() {
    matrix(0, nrow = n_types, ncol = n_types,
           dimnames = list(all_types, all_types))
  }
  # Vectorized cross-tab rather than one table()/factor() call per cell:
  # flattening `neighbor_idx_mat` (n cells x k neighbors) column-major and
  # repeating `focal_lab` once per neighbor column lines each neighbor slot
  # up with its own cell's focal label, so a single 2-D table() over all
  # (cell, neighbor-slot) pairs reproduces exactly what the old per-cell
  # loop accumulated -- just without the per-cell R-level overhead, which
  # matters here since this runs once per permutation (n_perm + 1 times
  # per FOV).
  count_table <- function(focal_lab, neighbor_idx_mat, label_vec) {
    focal_rep     <- rep(focal_lab, times = ncol(neighbor_idx_mat))
    neighbor_flat <- label_vec[as.vector(neighbor_idx_mat)]
    tab <- table(factor(focal_rep,     levels = all_types),
                factor(neighbor_flat, levels = all_types))
    matrix(as.numeric(tab), nrow = n_types, ncol = n_types,
           dimnames = list(all_types, all_types))
  }

  # ---- Observed and per-permutation counts, summed across FOVs -----------
  # When assign_niches = TRUE we also build a per-cell neighborhood
  # composition matrix (cells x cell-type), since the k-NN result we
  # compute for the test is exactly the data the clustering needs.
  set.seed(seed)
  obs <- empty_mat()
  perms_array <- array(0,
                       dim      = c(n_types, n_types, n_perm),
                       dimnames = list(all_types, all_types, NULL))
  per_cell_comp_list <- if (assign_niches) vector("list", length(fovs)) else NULL
  if (assign_niches) names(per_cell_comp_list) <- fovs
  n_dropped_pairs <- 0L
  fov_stats <- if (per_fov) list() else NULL

  for (fov in fovs) {
    coords     <- fov_data[[fov]]$coords
    labels     <- fov_data[[fov]]$labels
    strata_key <- fov_data[[fov]]$strata_key
    if (nrow(coords) < 2) {
      message(sprintf("  '%s': < 2 cells, skipping", fov))
      next
    }
    k_use <- min(k, nrow(coords) - 1)
    nn_res <- RANN::nn2(coords, coords, k = k_use + 1)
    nn <- nn_res$nn.idx[, -1, drop = FALSE]
    # Distance cap: blank the over-distance neighbour slots rather than
    # reshaping the matrix. count_table() needs no change for this --
    # table() drops any (focal, neighbor) pair whose neighbour factor is
    # NA, so an NA slot simply contributes nothing to either the observed
    # or the permuted counts.
    if (is.finite(max_dist)) {
      too_far <- nn_res$nn.dists[, -1, drop = FALSE] > max_dist
      n_dropped_pairs <- n_dropped_pairs + sum(too_far)
      nn[too_far] <- NA_integer_
    }
    obs_fov <- count_table(labels, nn, labels)
    obs <- obs + obs_fov

    # One permutation draw for this FOV. With `strata`, each shuffle stays
    # inside a stratum, so the null preserves whatever structure those
    # columns encode (section, grey/white matter) and the test measures
    # only what sits on top of it. The index sets are built once per FOV,
    # not once per permutation. With strata = NULL this is the same single
    # sample(labels) call the function has always made, in the same place
    # in the RNG stream, which is what keeps default output unchanged.
    strat_sets <- if (is.null(strata_key)) NULL else {
      shuffle_idx <- which(!is.na(strata_key))
      split(shuffle_idx, strata_key[shuffle_idx])
    }
    draw_labels <- if (is.null(strat_sets)) {
      function() sample(labels)
    } else {
      function() {
        shuf <- labels          # NA-stratum cells keep their own label
        for (s in strat_sets) shuf[s] <- sample(labels[s])
        shuf
      }
    }

    # Per-permutation counting is embarrassingly parallel (each permutation
    # only reads `labels`/`nn`, both fixed for this FOV) -- at workers > 1
    # this farms the n_perm draws out via future.apply with
    # future.seed = TRUE for parallel-safe RNG streams, instead of the
    # single sequential RNG stream used at workers = 1 (the default, and
    # the only behavior this function had before `workers` existed).
    perm_mats <- if (workers > 1) {
      future.apply::future_lapply(seq_len(n_perm), function(p) {
        shuf <- draw_labels()
        count_table(shuf, nn, shuf)
      }, future.seed = TRUE)
    } else {
      lapply(seq_len(n_perm), function(p) {
        shuf <- draw_labels()
        count_table(shuf, nn, shuf)
      })
    }
    for (p in seq_len(n_perm)) {
      perms_array[, , p] <- perms_array[, , p] + perm_mats[[p]]
    }
    # Keep this FOV's own counts before they are folded into the pooled
    # totals, so per-FOV statistics come from the same permutations rather
    # than a second draw.
    if (per_fov) {
      fov_stats[[fov]] <- list(
        obs   = obs_fov,
        perms = perm_mats,
        n_lab = table(factor(labels, levels = all_types))
      )
    }

    # Per-cell neighborhood composition for clustering. Vectorized the same
    # way as count_table() above: reshape the looked-up neighbor labels back
    # into an n-cell x k-neighbor matrix, then count matches per type with
    # rowSums() (looping over the -- typically small -- number of types
    # rather than over every cell).
    if (assign_niches) {
      neighbor_lab_mat <- matrix(labels[as.vector(nn)], nrow = nrow(nn))
      comp <- matrix(0, nrow = nrow(coords), ncol = n_types,
                     dimnames = list(rownames(coords), all_types))
      for (t in seq_len(n_types)) {
        # na.rm matters once max_dist is in play: a dropped neighbour slot
        # is NA here, and without it every cell that lost a neighbour would
        # get an all-NA composition row and poison the clustering.
        comp[, t] <- rowSums(neighbor_lab_mat == all_types[t], na.rm = TRUE)
      }
      per_cell_comp_list[[fov]] <- comp
    }
  }

  # ---- Test statistics ---------------------------------------------------
  # Factored into a function so the per-FOV results below run exactly the
  # same arithmetic as the pooled ones rather than a second copy of it that
  # could drift.
  enrich_stats <- function(obs_m, parr) {
    np        <- dim(parr)[3]
    perm_mean <- apply(parr, c(1, 2), mean)
    perm_sd   <- apply(parr, c(1, 2), stats::sd)
    perm_sd_safe <- perm_sd
    perm_sd_safe[perm_sd_safe == 0] <- 1e-9

    obs_expanded <- array(rep(obs_m, np), dim = c(n_types, n_types, np))
    ge <- apply(parr >= obs_expanded, c(1, 2), sum)
    le <- apply(parr <= obs_expanded, c(1, 2), sum)
    p_up   <- (1 + ge) / (np + 1)
    p_down <- (1 + le) / (np + 1)

    list(
      expected = perm_mean,
      z        = (obs_m - perm_mean) / perm_sd_safe,
      p        = pmin(2 * pmin(p_up, p_down), 1),
      # Size-independent effect: unlike z, this does not grow with the
      # number of cells, so it can be compared between samples that differ
      # in density. The +1 on both sides keeps a zero-count pair finite.
      log2oe   = log2((obs_m + 1) / (perm_mean + 1))
    )
  }

  st        <- enrich_stats(obs, perms_array)
  perm_mean <- st$expected
  z         <- st$z
  p_two     <- st$p
  log2oe    <- st$log2oe

  padj <- matrix(stats::p.adjust(as.vector(p_two), method = "BH"),
                 nrow = n_types, ncol = n_types,
                 dimnames = dimnames(obs))

  pairs <- expand.grid(
    focal    = all_types,
    neighbor = all_types,
    stringsAsFactors = FALSE
  )
  pairs$observed <- as.vector(obs)
  pairs$expected <- as.vector(perm_mean)
  pairs$z        <- as.vector(z)
  pairs$p        <- as.vector(p_two)
  pairs$padj     <- as.vector(padj)
  # Appended after padj, not slotted in beside z, so the existing column
  # positions are untouched.
  pairs$log2oe   <- as.vector(log2oe)
  pairs <- pairs[order(pairs$padj, -abs(pairs$z)), ]
  rownames(pairs) <- NULL

  n_cells_tab <- table(factor(
    unlist(lapply(fov_data, function(x) x$labels), use.names = FALSE),
    levels = all_types))

  out <- list(
    z        = z,
    p        = p_two,
    padj     = padj,
    observed = obs,
    expected = perm_mean,
    results  = pairs
  )
  out$log2oe          <- log2oe
  out$n_cells         <- stats::setNames(as.integer(n_cells_tab), all_types)
  out$strata          <- strata
  out$n_dropped_pairs <- n_dropped_pairs

  # ---- Per-FOV statistics (optional) -------------------------------------
  if (per_fov && length(fov_stats)) {
    out$per_fov_results <- do.call(rbind, lapply(names(fov_stats), function(f) {
      fs   <- fov_stats[[f]]
      parr <- array(unlist(fs$perms, use.names = FALSE),
                    dim      = c(n_types, n_types, n_perm),
                    dimnames = list(all_types, all_types, NULL))
      s <- enrich_stats(fs$obs, parr)
      g <- expand.grid(focal = all_types, neighbor = all_types,
                       stringsAsFactors = FALSE)
      data.frame(
        fov        = f,
        focal      = g$focal,
        neighbor   = g$neighbor,
        observed   = as.vector(fs$obs),
        expected   = as.vector(s$expected),
        z          = as.vector(s$z),
        log2oe     = as.vector(s$log2oe),
        n_focal    = as.integer(fs$n_lab[g$focal]),
        n_neighbor = as.integer(fs$n_lab[g$neighbor]),
        stringsAsFactors = FALSE
      )
    }))
    rownames(out$per_fov_results) <- NULL
  }

  # ---- Niche assignment (optional) ---------------------------------------
  if (assign_niches) {
    all_comp <- do.call(rbind, per_cell_comp_list)
    # Normalize each row to fractions so the clustering is over
    # composition, not size.
    row_n <- rowSums(all_comp)
    row_n[row_n == 0] <- 1
    comp_frac <- all_comp / row_n

    # Reset the seed here rather than relying on whatever RNG state the
    # permutation loop above left behind -- otherwise the niche clustering
    # (a logically independent step) would silently change whenever n_perm
    # changes, even with the same `seed`.
    set.seed(seed)
    if (niche_method == "kmeans") {
      km <- stats::kmeans(comp_frac, centers = n_niches, nstart = 25,
                          iter.max = 50)
      niche_int <- km$cluster
    } else {
      hc <- stats::hclust(stats::dist(comp_frac), method = "ward.D2")
      niche_int <- stats::cutree(hc, k = n_niches)
    }
    niche_labels <- paste0(niche_prefix, niche_int)
    names(niche_labels) <- rownames(comp_frac)
    out$niche       <- niche_labels
    out$composition <- comp_frac

    # ---- Optionally attach obj (with niche labels) to the return list ----
    # Cells outside the requested FOV(s), or with an NA `group.by` label
    # (and therefore no neighborhood composition), get NA here.
    if (isTRUE(add_to_meta)) {
      niche_col_vals <- rep(NA_character_, nrow(obj@meta.data))
      names(niche_col_vals) <- rownames(obj@meta.data)
      common <- intersect(names(niche_labels), names(niche_col_vals))
      niche_col_vals[common] <- niche_labels[common]
      obj@meta.data[[niche_col]] <- unname(niche_col_vals)
      out$obj <- obj
    }
  }

  out
}
