#' Refine a mesh until it represents a surface within a tolerance
#'
#' Refine a mesh where it misrepresents a surface, until the vertical error
#' of the mesh, interpolated linearly from values at its vertices, is within
#' `tol` everywhere it is measured. The triangles go where the surface bends
#' and stay large where it is flat, and constraints (outlines, lines) are
#' honoured as in any refinement.
#'
#' Each pass takes the value of the surface at the vertices, measures the
#' error at sample points located in the mesh with [lari_locate()], and
#' refines the triangles whose largest error is over `tol` by asking for a
#' smaller area for each, with [lari_refine()]'s per-triangle `size`. The
#' area asked for is the triangle's area scaled by `margin * tol / error`
#' (between 0.1 and 0.7 of it).
#'
#' The samples are the grid nodes for a grid `surface`, and seven points
#' inside every triangle for a function. The error is an estimate from those
#' samples, not a bound: between the samples the mesh can be further from
#' the surface than the error reported.
#'
#' Refinement stops when no triangle is over `tol`, when the mesh reaches
#' `max_triangles` (the last pass is given a budget of new vertices so that
#' it stops near it), after `max_iter` passes, or when two passes in a row
#' have not lowered the largest error by 1 per cent (a tolerance below the
#' detail the edge-length floor allows, or below the noise in the data, is
#' never met). The reason is the `"stop"` attribute of the result.
#'
#' The edge-length floor is [lari_refine()]'s default unless
#' `min_edge_length` is given; it follows the smallest area asked for, so a
#' tolerance that the data can meet is met. For noisy data, set
#' `min_edge_length` (about half the grid spacing works well) or
#' `max_triangles`, or both, so a tolerance below the noise does not keep
#' adding triangles.
#'
#' @param m a mesh from [lari_new()], refined in place
#' @param surface the surface: a vectorised `function(x, y)` returning one
#'   value per point, or a regular grid as `list(x, y, z)` in the
#'   [graphics::image()] convention ('x' and 'y' are increasing, evenly spaced
#'   cell centres, 'z' is `length(x)` by `length(y)`), the form [lari_refine()]
#'   takes for `size`. Grid values are interpolated bilinearly at the
#'   vertices; `NA` values (nodata) are not measured, and samples whose
#'   triangle has a vertex in nodata are left out.
#' @param tol the largest vertical error allowed, in the units of the surface
#' @param min_angle,min_edge_length passed to [lari_refine()]
#' @param max_triangles stop when the mesh has this many triangles (`Inf` for
#'   no limit)
#' @param max_iter the largest number of passes
#' @param margin how far below the tolerance each request aims (see Details)
#' @param erase which part of the mesh is refined and measured, as in
#'   [lari_tables()]
#' @return a data frame, one row per pass, with the number of triangles and
#'   the largest and root mean square error at the start of the pass and the
#'   seconds the pass took; the last row is the mesh as it is left. Attribute
#'   `"stop"` is `"tolerance"`, `"max_triangles"`, `"max_iter"` or
#'   `"stalled"`. The mesh `m` is refined in place.
#' @seealso [lari_refine()], [lari_locate()], [lari_quality()]
#' @export
#' @examples
#' ## a function: a bump in the unit square
#' m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
#' bump <- function(x, y) exp(-((x - 0.3)^2 + (y - 0.6)^2) * 30)
#' h <- lari_refine_surface(m, bump, tol = 0.02)
#' h
#' attr(h, "stop")
#'
#' ## a grid: the volcano, in metres
#' v <- list(x = seq(5, by = 10, length.out = nrow(volcano)),
#'           y = seq(5, by = 10, length.out = ncol(volcano)), z = volcano)
#' m <- lari_new(c(0, 870, 870, 0), c(0, 0, 610, 610), 1:4, c(2:4, 1L))
#' lari_refine_surface(m, v, tol = 5, min_angle = 20)
#' nrow(lari_triangles(m))
lari_refine_surface <- function(m, surface, tol, min_angle = NULL, min_edge_length = NULL,
                                max_triangles = Inf, max_iter = 20L, margin = 0.8,
                                erase = c("outer", "holes", "hull")) {
  check_mesh(m)
  erase <- match.arg(erase)
  if (!is.numeric(tol) || length(tol) != 1L || !isTRUE(tol > 0)) stop("'tol' must be a positive number")
  if (!is.numeric(max_triangles) || length(max_triangles) != 1L || !isTRUE(max_triangles > 0)) {
    stop("'max_triangles' must be a positive number (or Inf)")
  }
  if (!is.numeric(margin) || length(margin) != 1L || !isTRUE(margin > 0 && margin <= 1)) {
    stop("'margin' must be a number in (0, 1]")
  }
  s <- surface_sampler(surface)
  w <- rbind(c(1, 1, 1) / 3, c(.6, .2, .2), c(.2, .6, .2), c(.2, .2, .6),
             c(.45, .45, .1), c(.1, .45, .45), c(.45, .1, .45))

  history <- NULL
  stop_reason <- "max_iter"
  for (it in seq_len(max_iter)) {
    t0 <- Sys.time()
    tb <- lari_tables(m, erase)
    V <- tb$vertices
    T <- tb$triangles
    nt <- nrow(T)
    zv <- s$value(V$x, V$y)
    if (is.null(s$nodes)) {
      px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2])
      py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
      sx <- as.vector(px %*% t(w))
      sy <- as.vector(py %*% t(w))
      truth <- s$value(sx, sy)
    } else {
      sx <- s$nodes$x
      sy <- s$nodes$y
      truth <- s$nodes$z
    }
    err <- numeric(nt)
    e <- numeric(0)
    if (nt > 0L) {
      loc <- lari_locate(m, sx, sy, erase)
      hit <- !is.na(loc$triangle)
      tri <- loc$triangle[hit]
      e <- abs(loc$b0[hit] * zv[T$v0[tri]] + loc$b1[hit] * zv[T$v1[tri]] +
                 loc$b2[hit] * zv[T$v2[tri]] - truth[hit])
      ok <- !is.na(e)
      e <- e[ok]
      tri <- tri[ok]
      if (length(e)) {
        worst <- tapply(e, tri, max)
        err[as.integer(names(worst))] <- as.numeric(worst)
      }
    }
    max_err <- if (length(e)) max(e) else 0
    history <- rbind(history, data.frame(
      iteration = it, triangles = nt, max_error = max_err,
      rms_error = if (length(e)) sqrt(mean(e^2)) else 0,
      seconds = as.numeric(Sys.time() - t0, units = "secs")))
    bad <- err > tol
    if (!any(bad)) { stop_reason <- "tolerance"; break }
    if (nt >= max_triangles) { stop_reason <- "max_triangles"; break }
    if (it == max_iter) break
    if (it > 2L && max_err >= 0.99 * history$max_error[it - 2L]) { stop_reason <- "stalled"; break }

    area <- lari_quality(tb)$area
    want <- ifelse(bad, area * pmax(0.1, pmin(0.7, margin * tol / err)), NA_real_)
    ## about two triangles per new vertex
    budget <- if (is.finite(max_triangles)) max(1, ceiling((max_triangles - nt) / 2)) else Inf
    t1 <- Sys.time()
    lari_refine(m, size = want, min_angle = min_angle, min_edge_length = min_edge_length,
                max_steiner = budget, erase = erase)
    history$seconds[it] <- history$seconds[it] + as.numeric(Sys.time() - t1, units = "secs")
  }
  attr(history, "stop") <- stop_reason
  history
}

## value(x, y) for a surface, and the nodes to measure at for a grid
surface_sampler <- function(surface) {
  if (is.function(surface)) {
    probe <- tryCatch(surface(c(0, 1), c(0, 1)), error = function(e) NULL)
    if (!is.numeric(probe) || length(probe) != 2L) {
      stop("a function 'surface' must be vectorised: surface(x, y) gives one number per point")
    }
    return(list(value = surface, nodes = NULL))
  }
  if (!is.list(surface) || !all(c("x", "y", "z") %in% names(surface))) {
    stop("'surface' must be a function(x, y) or a grid list(x, y, z) as for lari_refine(size = )")
  }
  gx <- as.double(surface$x)
  gy <- as.double(surface$y)
  gz <- surface$z
  if (length(gx) < 2L || length(gy) < 2L) stop("a grid 'surface' needs at least two x and two y")
  if (!is.numeric(gz) || !identical(as.integer(dim(gz)), c(length(gx), length(gy)))) {
    stop("surface$z must be a numeric matrix, length(x) by length(y)")
  }
  regular <- function(v) {
    d <- diff(v)
    all(d > 0) && max(abs(d - d[1])) <= 1e-6 * abs(d[1])
  }
  if (!regular(gx) || !regular(gy)) stop("surface$x and surface$y must be increasing and evenly spaced")
  dx <- gx[2] - gx[1]
  dy <- gy[2] - gy[1]
  nx <- length(gx)
  ny <- length(gy)
  value <- function(x, y) {
    fx <- pmin(pmax((x - gx[1]) / dx, 0), nx - 1 - 1e-9)
    fy <- pmin(pmax((y - gy[1]) / dy, 0), ny - 1 - 1e-9)
    i <- floor(fx) + 1
    j <- floor(fy) + 1
    u <- fx - (i - 1)
    v <- fy - (j - 1)
    gz[cbind(i, j)] * (1 - u) * (1 - v) + gz[cbind(i + 1, j)] * u * (1 - v) +
      gz[cbind(i, j + 1)] * (1 - u) * v + gz[cbind(i + 1, j + 1)] * u * v
  }
  nodes <- data.frame(x = rep(gx, times = ny), y = rep(gy, each = nx), z = as.vector(gz))
  nodes <- nodes[!is.na(nodes$z), , drop = FALSE]
  list(value = value, nodes = nodes)
}
