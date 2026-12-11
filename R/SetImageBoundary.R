#' Set the default boundary of spatial images
#'
#' Changes the default boundary (e.g. \code{"segmentation"} or
#' \code{"centroids"}) of every FOV image in a spatial Seurat object -- or in
#' every object of a list -- so plotting functions such as
#' \code{ImageDimPlot()} draw that boundary by default.
#'
#' FOVs that don't have the requested boundary are left unchanged, with a
#' warning naming the FOV (and, for a list, the object). Objects without any
#' images are returned unchanged with a warning.
#'
#' @param seurat_obj A spatial Seurat object, or a (optionally named) list of
#'   them (e.g. one per section).
#' @param boundary Boundary name (e.g. \code{"segmentation"} or
#'   \code{"centroids"}). See \code{SeuratObject::Boundaries()} for the
#'   boundaries an image has.
#' @param verbose Message progress. Default \code{TRUE}.
#' @return The Seurat object, or -- when \code{seurat_obj} is a list -- the
#'   list of objects with the same names.
#' @examples
#' \dontrun{
#' xenium <- SetImageBoundary(xenium, "segmentation")
#'
#' # A list of per-section objects
#' sections <- SetImageBoundary(sections, "segmentation")
#' }
#' @export
SetImageBoundary <- function(seurat_obj, boundary, verbose = TRUE) {
  parsed <- .as_seurat_list(seurat_obj, "seurat_obj")
  if (!is.character(boundary) || length(boundary) != 1 || !nzchar(boundary)) {
    stop("`boundary` must be a single non-empty string (e.g. 'segmentation' or 'centroids').")
  }
  objs <- parsed$objs

  if (parsed$was_single) {
    return(.set_image_boundary_one(objs[[1]], boundary, verbose))
  }

  labels <- .list_labels(objs)
  out <- lapply(seq_along(objs), function(i) {
    .set_image_boundary_one(objs[[i]], boundary, verbose,
                            who = paste0("[", labels[i], "] "))
  })
  names(out) <- names(objs)
  out
}

# Single-object worker for SetImageBoundary(). `who` prefixes messages and
# warnings with the object's name when processing a list.
#' @keywords internal
#' @noRd
.set_image_boundary_one <- function(obj, boundary, verbose = TRUE, who = "") {
  fovs <- SeuratObject::Images(obj)
  if (length(fovs) == 0) {
    warning(who, "Object has no images in @images -- nothing to set.", call. = FALSE)
    return(obj)
  }
  if (isTRUE(verbose)) {
    message(sprintf('%s--- Setting default boundary to "%s" across %d FOV(s) ---',
                    who, boundary, length(fovs)))
  }

  for (fov in fovs) {
    img <- obj@images[[fov]]
    available <- SeuratObject::Boundaries(img)
    if (!boundary %in% available) {
      warning(sprintf("%sBoundary '%s' not found in FOV '%s'. Available: %s",
                      who, boundary, fov, paste(available, collapse = ", ")),
              call. = FALSE)
      next
    }
    # The setter is exported by SeuratObject; Seurat only imports it, so
    # Seurat::`DefaultBoundary<-` errors with "not an exported object".
    SeuratObject::DefaultBoundary(img) <- boundary
    obj@images[[fov]] <- img
  }
  obj
}
