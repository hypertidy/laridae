#' Mesh buffers for graphics libraries
#'
#' Flatten a mesh into the plain arrays that graphics libraries take: an
#' interleaved vertex position buffer and a 0-based triangle index buffer, as
#' used by WebGL and WebGPU libraries such as deck.gl and luma.gl, three.js,
#' and glTF. Per-vertex values (a field to colour by, say) come along as
#' separate arrays of the same length as the vertex count.
#'
#' `x` is anything with the vertices / triangles contract: the output of
#' [lari_tables()], [lari_triangulate()], [lari_glyphs()] or [lari_text()].
#' The triangle columns `v0`, `v1`, `v2` are 1-based row numbers of the vertex
#' table; here they become 0-based and interleaved (`v0, v1, v2` for the first
#' triangle, then the second, and so on), so `indices` can be used as it is
#' for an index buffer.
#'
#' By default the coordinates are shifted so the middle of the bounding box is
#' the origin. Single-precision floats (which is what GPUs use) have about
#' seven significant digits, so coordinates in projected metres, with values
#' in the hundreds of thousands, would lose centimetres or more. Add `center`
#' back to the positions to recover the original coordinates, or use it as the
#' position of the mesh when drawing.
#'
#' @param x a mesh with `vertices` and `triangles` tables, see Details
#' @param values per-vertex values to carry along: the names of columns of
#'   `x$vertices`, a function of `(x, y)` returning one value per vertex, or a
#'   numeric vector with one value per vertex. Use a named list to mix these
#'   (a function or vector needs a name that way). Unnamed single arguments
#'   are called `value`.
#' @param z the third coordinate: `NULL` for flat (zero), or anything accepted
#'   by `values` (a column name, a function of `(x, y)`, or a vector). The
#'   values of `z` are not shifted by `center`.
#' @param center `TRUE` to centre the bounding box of x and y on the origin,
#'   `FALSE` to leave the coordinates as they are, or a length-2 numeric to
#'   subtract.
#' @param digits if not `NULL`, round the positions to this many decimal
#'   places, which makes the output (and any JSON made from it) smaller
#' @return a list with
#'   * `positions`: numeric, length `3 * n_vertices`, x, y, z interleaved
#'   * `indices`: integer, length `3 * n_triangles`, 0-based
#'   * `values`: a named list of numeric vectors, one value per vertex (empty if
#'     none were asked for)
#'   * `center`: the x and y offset that was subtracted
#'   * `n_vertices`, `n_triangles`
#' @seealso [lari_glyphs()], [lari_triangulate()]
#' @export
#' @examples
#' r <- lari_triangulate(c(0, 1, 1, 0), c(0, 0, 1, 1),
#'                       s0 = c(1, 2, 3, 4), s1 = c(2, 3, 4, 1), max_area = 0.05)
#' b <- lari_buffers(r, values = function(x, y) sin(3 * x) * y)
#' str(b)
#' ## positions are triples, indices are 0-based triples
#' matrix(b$positions, ncol = 3, byrow = TRUE)[1:3, ]
#' matrix(b$indices, ncol = 3, byrow = TRUE)[1:3, ]
#'
#' ## as JSON, for a web page
#' if (requireNamespace("jsonlite", quietly = TRUE)) {
#'   js <- jsonlite::toJSON(lari_buffers(r, digits = 3), auto_unbox = TRUE, digits = NA)
#'   substr(js, 1, 80)
#' }
lari_buffers <- function(x, values = NULL, z = NULL, center = TRUE, digits = NULL) {
  V <- x$vertices
  T <- x$triangles
  if (!is.data.frame(V) || !all(c("x", "y") %in% names(V)) ||
      !is.data.frame(T) || !all(c("v0", "v1", "v2") %in% names(T))) {
    stop("'x' must have 'vertices' (x, y) and 'triangles' (v0, v1, v2) tables, ",
         "as returned by lari_tables(), lari_triangulate() or lari_glyphs()")
  }
  n <- nrow(V)
  idx <- as.vector(rbind(T$v0, T$v1, T$v2))
  if (length(idx) && (anyNA(idx) || min(idx) < 1L || max(idx) > n)) {
    stop("triangle indices are outside the vertex table")
  }

  one <- function(a, what) {
    if (is.function(a)) a <- a(V$x, V$y)
    else if (is.character(a) && length(a) == 1L) {
      if (!a %in% names(V)) stop("no column '", a, "' in the vertex table")
      a <- V[[a]]
    }
    if (!is.numeric(a) || length(a) != n) {
      stop("'", what, "' must give one numeric value per vertex (", n, ")")
    }
    as.numeric(a)
  }

  vals <- list()
  if (!is.null(values)) {
    if (is.character(values) && is.null(names(values))) {
      values <- stats::setNames(as.list(values), values)
    } else if (!is.list(values)) {
      values <- list(value = values)
    }
    if (is.null(names(values)) || any(!nzchar(names(values)))) {
      stop("'values' must be named when it is a list")
    }
    vals <- Map(one, values, paste0("values$", names(values)))
  }

  if (isTRUE(center)) {
    cen <- c(mean(range(V$x)), mean(range(V$y)))
    if (!n) cen <- c(0, 0)
  } else if (isFALSE(center)) {
    cen <- c(0, 0)
  } else {
    if (!is.numeric(center) || length(center) != 2L) {
      stop("'center' must be TRUE, FALSE or a numeric of length 2")
    }
    cen <- as.numeric(center)
  }
  zz <- if (is.null(z)) rep(0, n) else one(z, "z")

  pos <- as.vector(rbind(V$x - cen[1], V$y - cen[2], zz))
  if (!is.null(digits)) pos <- round(pos, digits)
  list(positions = pos, indices = as.integer(idx - 1L), values = vals,
       center = cen, n_vertices = n, n_triangles = nrow(T))
}
