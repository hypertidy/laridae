#' Locate points in a mesh
#'
#' Find the triangle that holds each point, with the barycentric weights of the
#' triangle's corners. The weights interpolate any value known at the
#' vertices, which is what a graphics card does when it shades a triangle,
#' and the same weights give the error of a mesh as a surface.
#'
#' The search is CGAL's point location on the live triangulation (exact
#' predicates), so nothing is rebuilt between calls. `triangle` is a row of
#' `lari_triangles(m, erase)` for the same `erase`, and `b0`, `b1`, `b2` are
#' the weights of that row's `v0`, `v1` and `v2`, which are rows of
#' `lari_vertices(m)`. They are not negative and sum to 1. A point outside
#' the meshed region (outside the hull, or in a part removed by `erase`) gets
#' `NA`. A point on an edge or vertex is given to one of the triangles that
#' hold it, preferring one that is in the meshed region.
#'
#' @param m a mesh from [lari_new()]
#' @param x,y the points: coordinates `x` and `y`, or `x` alone as a two
#'   column matrix or a list or data frame with `x` and `y`
#' @param erase which part of the mesh is searched, as in [lari_tables()]
#' @return a data frame with one row per point: `triangle` (integer row of the
#'   triangle table, `NA` if none) and `b0`, `b1`, `b2`
#' @seealso [lari_quality()], [lari_tables()]
#' @export
#' @examples
#' m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
#' lari_refine(m, max_area = 0.1)
#' loc <- lari_locate(m, c(0.25, 0.5, 2), c(0.25, 0.5, 2))
#' loc
#'
#' ## a value known at the vertices, interpolated at the points
#' tb <- lari_tables(m)
#' z <- tb$vertices$x + 2 * tb$vertices$y
#' ok <- !is.na(loc$triangle)
#' corners <- as.matrix(tb$triangles[loc$triangle[ok], c("v0", "v1", "v2")])
#' rowSums(as.matrix(loc[ok, c("b0", "b1", "b2")]) * matrix(z[corners], ncol = 3))
lari_locate <- function(m, x, y = NULL, erase = c("outer", "holes", "hull")) {
  check_mesh(m)
  erase <- match.arg(erase)
  if (is.null(y)) {
    if (is.matrix(x) && ncol(x) >= 2L) {
      y <- x[, 2L]; x <- x[, 1L]
    } else if (is.list(x) && all(c("x", "y") %in% names(x))) {
      y <- x$y; x <- x$x
    } else {
      stop("give 'x' and 'y', or a two column matrix, or a list with x and y")
    }
  }
  if (length(x) != length(y)) stop("x and y must be the same length")
  as.data.frame(lari_locate_cpp(m, erase_code(erase), as.double(x), as.double(y)))
}

#' Triangle quality
#'
#' Per-triangle measures of size and shape, computed on request from the
#' vertex and triangle tables.
#'
#' Angles are in degrees. A triangle of zero area has `NA` angles. The
#' smallest angle is what the refinement criterion `min_angle` bounds, and the
#' ratio of the longest to the shortest edge is a simple measure of how
#' elongated a triangle is.
#'
#' @param x a mesh from [lari_new()], or the tables from [lari_tables()],
#'   [lari_triangulate()], [lari_glyphs()] or [lari_text()]
#' @param erase which part of a mesh handle is measured, as in [lari_tables()]
#'   (ignored for tables)
#' @return a data frame with one row per triangle: `area`, `min_angle`,
#'   `max_angle`, `shortest_edge`, `longest_edge`
#' @seealso [lari_locate()]
#' @export
#' @examples
#' r <- lari_triangulate(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L),
#'                       max_area = 0.05, min_angle = 25)
#' q <- lari_quality(r)
#' summary(q$min_angle)
lari_quality <- function(x, erase = c("outer", "holes", "hull")) {
  if (inherits(x, "laridae_mesh")) x <- lari_tables(x, match.arg(erase))
  V <- x$vertices
  T <- x$triangles
  if (!is.data.frame(V) || !all(c("x", "y") %in% names(V)) ||
      !is.data.frame(T) || !all(c("v0", "v1", "v2") %in% names(T))) {
    stop("'x' must be a mesh or tables with 'vertices' (x, y) and 'triangles' (v0, v1, v2)")
  }
  px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2])
  py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
  ## edges opposite each corner: a is v0's opposite (v1-v2), and so on
  a <- sqrt((px[, 3] - px[, 2])^2 + (py[, 3] - py[, 2])^2)
  b <- sqrt((px[, 1] - px[, 3])^2 + (py[, 1] - py[, 3])^2)
  c <- sqrt((px[, 2] - px[, 1])^2 + (py[, 2] - py[, 1])^2)
  area <- abs((px[, 2] - px[, 1]) * (py[, 3] - py[, 1]) - (px[, 3] - px[, 1]) * (py[, 2] - py[, 1])) / 2
  ang <- function(opp, s1, s2) {
    v <- (s1^2 + s2^2 - opp^2) / (2 * s1 * s2)
    acos(pmin(1, pmax(-1, v))) * 180 / pi
  }
  A <- ang(a, b, c); B <- ang(b, c, a); C <- ang(c, a, b)
  mn <- pmin(A, B, C); mx <- pmax(A, B, C)
  flat <- !(area > 0)
  mn[flat] <- NA_real_; mx[flat] <- NA_real_
  data.frame(area = area, min_angle = mn, max_angle = mx,
             shortest_edge = pmin(a, b, c), longest_edge = pmax(a, b, c))
}
