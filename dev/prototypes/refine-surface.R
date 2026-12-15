## Prototype: lari_refine_surface(), refine a mesh until a surface is represented within a tolerance.
## Built on lari_refine(size = <one bound per triangle>), so no sizing grid is needed.
##
## One pass:
##   1. values of the surface at the vertices (the mesh interpolates them linearly);
##   2. sample points located in the mesh with lari_locate(): the grid nodes of a grid surface,
##      or seven points inside every triangle for a function;
##   3. the worst error in each triangle; the ones over the tolerance ask for a smaller area.

lari_refine_surface <- function(m, surface, tol, min_angle = NULL, min_edge_length = NULL,
                                margin = 0.8, max_iter = 20L, erase = c("outer", "holes", "hull"),
                                verbose = FALSE) {
  erase <- match.arg(erase)
  if (!is.numeric(tol) || length(tol) != 1L || !(tol > 0)) stop("'tol' must be a positive number")
  if (is.function(surface)) {
    value_at <- surface
    nodes <- NULL
  } else {
    if (!is.list(surface) || !all(c("x", "y", "z") %in% names(surface))) {
      stop("'surface' must be a function(x, y) or list(x, y, z) as for lari_refine(size = )")
    }
    gx <- as.double(surface$x); gy <- as.double(surface$y); gz <- surface$z
    if (!identical(dim(gz), c(length(gx), length(gy)))) stop("surface$z must be length(x) by length(y)")
    value_at <- function(x, y) {            # bilinear in a regular grid
      fx <- pmin(pmax((x - gx[1]) / (gx[2] - gx[1]), 0), length(gx) - 1 - 1e-9)
      fy <- pmin(pmax((y - gy[1]) / (gy[2] - gy[1]), 0), length(gy) - 1 - 1e-9)
      i <- floor(fx) + 1; j <- floor(fy) + 1; u <- fx - (i - 1); v <- fy - (j - 1)
      gz[cbind(i, j)] * (1 - u) * (1 - v) + gz[cbind(i + 1, j)] * u * (1 - v) +
        gz[cbind(i, j + 1)] * (1 - u) * v + gz[cbind(i + 1, j + 1)] * u * v
    }
    nodes <- cbind(expand.grid(x = gx, y = gy), truth = as.vector(gz))
    nodes <- nodes[!is.na(nodes$truth), , drop = FALSE]     # nodata is not measured
    ## a grid cannot say anything finer than its spacing: do not refine below it
    if (is.null(min_edge_length)) min_edge_length <- min(diff(gx[1:2]), diff(gy[1:2])) / 2
  }
  w <- rbind(c(1, 1, 1) / 3, c(.6, .2, .2), c(.2, .6, .2), c(.2, .2, .6),
             c(.45, .45, .1), c(.1, .45, .45), c(.45, .1, .45))

  history <- NULL
  for (it in seq_len(max_iter)) {
    t_pass <- Sys.time()
    tb <- lari_tables(m, erase)
    V <- tb$vertices; T <- tb$triangles; nt <- nrow(T)
    zv <- value_at(V$x, V$y)
    if (is.null(nodes)) {
      px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2]); py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
      sx <- as.vector(px %*% t(w)); sy <- as.vector(py %*% t(w)); truth <- value_at(sx, sy)
    } else {
      sx <- nodes$x; sy <- nodes$y; truth <- nodes$truth
    }
    loc <- lari_locate(m, sx, sy, erase)
    hit <- !is.na(loc$triangle)
    tri <- loc$triangle[hit]
    e <- abs(loc$b0[hit] * zv[T$v0[tri]] + loc$b1[hit] * zv[T$v1[tri]] + loc$b2[hit] * zv[T$v2[tri]] - truth[hit])
    ok <- !is.na(e)                                        # a vertex in nodata has no value
    e <- e[ok]; tri <- tri[ok]
    err <- numeric(nt)
    worst <- tapply(e, tri, max)
    err[as.integer(names(worst))] <- as.numeric(worst)
    history <- rbind(history, data.frame(iteration = it, triangles = nt, max_error = max(err),
                                         rms_error = sqrt(mean(e^2)),
                                         seconds = as.numeric(Sys.time() - t_pass, units = "secs")))
    if (verbose) message(sprintf("pass %d: %d triangles, max error %.3g", it, nt, max(err)))
    bad <- err > tol
    ## stop when done, out of passes, or when two passes in a row did not lower the largest error
    stalled <- it > 2L && history$max_error[it] >= 0.99 * history$max_error[it - 2L]
    if (!any(bad) || it == max_iter || stalled) break

    area <- lari_quality(tb)$area
    want <- ifelse(bad, area * pmax(0.1, pmin(0.7, margin * tol / err)), NA_real_)
    lari_refine(m, size = want, min_angle = min_angle, min_edge_length = min_edge_length, erase = erase)
  }
  history
}
