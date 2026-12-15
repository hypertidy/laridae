# Terrain, and sizing fields as level of detail

A terrain mesh has one job: stand in for a height grid with far fewer
triangles, at a vertical error you choose. This is a well-worked
problem, and the tools for it in R and in the browser are good. This
article is about where laridae fits next to them, and it is as much
about what laridae does not do as what it does.

The methods fall into two families.

- **Regular hierarchies** such as RTIN, which is what Martini implements
  and what deck.gl’s `TerrainLayer` uses (the layer’s `meshMaxError` is
  the tolerance). They are very fast and need a square grid of size
  2^k + 1.
- **Greedy insertion**: start with two triangles, and keep inserting the
  grid point that is worst approximated until the error is small enough
  or the triangle budget runs out. This is Garland and Heckbert’s 1995
  method, and it is what
  [terrainmeshr](https://github.com/tylermorganwall/terrainmeshr)
  provides on CRAN (via Michael Fogleman’s hmm). It gives very few
  triangles for a given error.

Both take a height grid and nothing else: no outline other than the
grid’s rectangle, no lines the surface must follow. That is where
laridae differs, and it is also where the comparison below starts, so we
begin on the rectangle and then change the question.

## Maungawhau

R’s `volcano` is a 87 by 61 grid at 10 m of Maungawhau (Mt Eden) in
Auckland. Its georeference (from
[mdsumner/volcano](https://github.com/mdsumner/volcano)) is NZMG,
EPSG:27200, with the extent below, so these are coordinates in metres.
The matrix has rows running south to north and columns running east to
west, so it is flipped to put x east and y north.

``` r

volc_extent <- c(2667400, 2668010, 6478700, 6479570)   # xmin, xmax, ymin, ymax
volc_crs <- "EPSG:27200"
Z <- t(volcano)[ncol(volcano):1, ]                      # Z[i, j] is at x[i], y[j]
nx <- nrow(Z); ny <- ncol(Z)
gx <- seq(volc_extent[1] + 5, by = 10, length.out = nx)  # cell centres
gy <- seq(volc_extent[3] + 5, by = 10, length.out = ny)
c(dim = dim(Z), range = range(Z), crs = volc_crs)
#>         dim1         dim2       range1       range2          crs 
#>         "61"         "87"         "94"        "195" "EPSG:27200"
```

``` r

ximage::ximage(t(Z)[ny:1, ], extent = volc_extent, asp = 1, col = hcl.colors(64, "Terrain 2"))
```

![](terrain-lod_files/figure-html/dem-1.png)

(`ximage()` draws in raster order, top row first, hence the transpose
and flip; its extent is the extent of the cells.)

## The baseline: greedy insertion

[`terrainmeshr::triangulate_matrix()`](https://rdrr.io/pkg/terrainmeshr/man/triangulate_matrix.html)
takes the matrix and a maximum error or a triangle budget. Its result is
three rows per triangle, with columns `x` (the matrix row), `y` (the
elevation, y-up) and `z` (the matrix column). That is a convention for
3D drawing, so the helper below maps it back to the georeferenced grid
and to the same `vertices` and `triangles` tables that laridae uses,
with shared vertices merged.

``` r

tm_mesh <- function(...) {
  tr <- terrainmeshr::triangulate_matrix(volcano, ...)
  ix <- tr[, "z"]; iy <- tr[, "x"]                      # this grid is flipped in x
  key <- paste(ix, iy); u <- !duplicated(key)
  V <- data.frame(x = gx[ix[u]], y = gy[iy[u]]); id <- match(key, key[u])
  list(vertices = V, triangles = data.frame(v0 = id[c(TRUE, FALSE, FALSE)],
                                            v1 = id[c(FALSE, TRUE, FALSE)],
                                            v2 = id[c(FALSE, FALSE, TRUE)]))
}
tm <- tm_mesh(maxError = 2)
c(triangles = nrow(tm$triangles), vertices = nrow(tm$vertices))
#> triangles  vertices 
#>       878       454
```

The grid has 5,307 points. A mesh that never differs from the surface by
more than 2 m at any of them needs under nine hundred triangles.

## A measuring stick

To compare meshes we need the same ruler for all of them: the vertical
difference between the mesh surface and the grid, at every grid point.
For that, every grid point is placed in the mesh with
[`cdtr::cdt_locate()`](https://hypertidy.github.io/cdtr/reference/cdt_locate.html),
which takes the vertices and triangles as two matrices (laridae’s tables
fit as they are) and, with `barycentric = TRUE`, returns the triangle
that holds each point and the three weights of its corners. A value
known at the vertices is interpolated with those weights, which is the
linear interpolation a graphics card performs, and the error per
triangle is the worst of the points it holds.

The same measure drives the refinement below: for every triangle over
the tolerance it writes a smaller area into a *sizing grid*, a matrix on
the same grid as the data, which
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)
takes as `size`.

``` r

## vertical position of a surface point, bilinear in the grid
dem <- function(x, y) {
  fx <- pmin(pmax((x - gx[1]) / 10, 0), nx - 1 - 1e-9); fy <- pmin(pmax((y - gy[1]) / 10, 0), ny - 1 - 1e-9)
  i <- floor(fx) + 1; j <- floor(fy) + 1; u <- fx - (i - 1); v <- fy - (j - 1)
  Z[cbind(i, j)] * (1 - u) * (1 - v) + Z[cbind(i + 1, j)] * u * (1 - v) +
    Z[cbind(i, j + 1)] * (1 - u) * v + Z[cbind(i + 1, j + 1)] * u * v
}

## error at every grid point inside the mesh, and per triangle; `want` is a sizing grid that
## asks for smaller triangles (area scaled by tol / error, with a margin) where it is over tol
grid_error <- function(V, T, z, tol = Inf, margin = 0.8) {
  P <- cbind(V$x, V$y); Tm <- cbind(T$v0, T$v1, T$v2)
  nodes <- expand.grid(i = seq_len(nx), j = seq_len(ny))
  loc <- cdtr::cdt_locate(P, Tm, gx[nodes$i], gy[nodes$j], barycentric = TRUE)
  hit <- !is.na(loc$triangle)
  w <- as.matrix(loc[hit, c("b1", "b2", "b3")])
  e <- abs(rowSums(w * matrix(z[Tm[loc$triangle[hit], ]], ncol = 3)) - Z[cbind(nodes$i[hit], nodes$j[hit])])
  tri <- loc$triangle[hit]
  err <- numeric(nrow(T))
  worst <- tapply(e, tri, max); err[as.integer(names(worst))] <- as.numeric(worst)

  want <- matrix(NA_real_, nx, ny)
  bad <- which(err > tol)
  if (length(bad)) {
    area <- abs((V$x[T$v1] - V$x[T$v0]) * (V$y[T$v2] - V$y[T$v0]) -
                (V$x[T$v2] - V$x[T$v0]) * (V$y[T$v1] - V$y[T$v0])) / 2
    shrink <- function(t) area[t] * pmax(0.1, pmin(0.7, margin * tol / err[t]))
    ## the sizing grid is read at triangle centroids, so ask there as well as at the grid
    ## points: a triangle smaller than a cell may hold a point but not the cell its centroid is in
    cx <- (V$x[T$v0[bad]] + V$x[T$v1[bad]] + V$x[T$v2[bad]]) / 3
    cy <- (V$y[T$v0[bad]] + V$y[T$v1[bad]] + V$y[T$v2[bad]]) / 3
    centroid_cell <- cbind(pmin(nx, pmax(1, round((cx - gx[1]) / 10) + 1)),
                           pmin(ny, pmax(1, round((cy - gy[1]) / 10) + 1)))
    in_bad <- which(hit)[err[tri] > tol]
    cells <- rbind(cbind(nodes$i[in_bad], nodes$j[in_bad]), centroid_cell)
    areas <- c(shrink(loc$triangle[in_bad]), shrink(bad))
    o <- order(areas, decreasing = TRUE)         # the smallest request is written last, so it wins
    want[cells[o, , drop = FALSE]] <- areas[o]
  }
  list(error = err, max = max(err), rms = sqrt(mean(e^2)), want = want)
}

## the smallest angle in each triangle, in degrees
min_angle <- function(V, T) {
  px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2]); py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
  len <- cbind(sqrt((px[, 2] - px[, 1])^2 + (py[, 2] - py[, 1])^2),
               sqrt((px[, 3] - px[, 2])^2 + (py[, 3] - py[, 2])^2),
               sqrt((px[, 1] - px[, 3])^2 + (py[, 1] - py[, 3])^2))
  ang <- function(a, b, c) acos(pmin(1, pmax(-1, (b^2 + c^2 - a^2) / (2 * b * c)))) * 180 / pi
  pmin(ang(len[, 1], len[, 2], len[, 3]), ang(len[, 2], len[, 3], len[, 1]), ang(len[, 3], len[, 1], len[, 2]))
}

report <- function(m, label) {
  V <- m$vertices; T <- m$triangles; e <- grid_error(V, T, dem(V$x, V$y)); a <- min_angle(V, T)
  data.frame(mesh = label, triangles = nrow(T), `max error` = e$max, `rms error` = e$rms,
             `% under 10 deg` = 100 * mean(a < 10), `median min angle` = median(a), check.names = FALSE)
}
```

The terrainmeshr mesh checks out against this ruler (its maximum error
is 2, as asked, and a lossless `maxError = 0` gives zero):

``` r

report(tm, "terrainmeshr, maxError = 2")
#>                         mesh triangles max error rms error % under 10 deg
#> 1 terrainmeshr, maxError = 2       878         2 0.7047734       2.277904
#>   median min angle
#> 1         34.69515
```

A mesh is drawn in one
[`polygon()`](https://rdrr.io/r/graphics/polygon.html) call: the three
vertex indices of every triangle are laid out as a matrix, with a row of
`NA` after them, and used to index the vertex coordinates.
[`polygon()`](https://rdrr.io/r/graphics/polygon.html) breaks at an
`NA`, so the triangles come out as separate shapes and `col` is one
colour per triangle.

``` r

plot_mesh <- function(m, col = NA, border = "black", lwd = 0.5, add = FALSE, ...) {
  V <- m$vertices; T <- m$triangles
  if (!add) plot(range(V$x), range(V$y), type = "n", asp = 1, axes = FALSE, xlab = "", ylab = "", ...)
  i <- rbind(T$v0, T$v1, T$v2, NA)
  polygon(V$x[i], V$y[i], col = col, border = border, lwd = lwd)
}
```

## Closing the loop with laridae

laridae refines by area, not by error, and so does not know about the
height grid. But a mesh handle is cheap to refine again, and the sizing
field can be a grid. So the loop is: mesh, measure the error at every
grid point, ask for smaller triangles where it is too large, refine, and
repeat.

``` r

refine_to_tolerance <- function(m, tol, max_iter = 12, min_angle = 25, min_edge = 4) {
  history <- NULL
  for (it in seq_len(max_iter)) {
    tb <- lari_tables(m); V <- tb$vertices; T <- tb$triangles
    e <- grid_error(V, T, dem(V$x, V$y), tol)
    history <- rbind(history, data.frame(iteration = it, triangles = nrow(T), `max error` = e$max,
                                         `rms error` = e$rms, check.names = FALSE))
    if (e$max <= tol || it == max_iter || (it > 1 && nrow(T) == history$triangles[it - 1])) break
    lari_refine(m, size = list(x = gx, y = gy, z = e$want), min_angle = min_angle,
                min_edge_length = min_edge)
  }
  list(mesh = tb, history = history)
}

rx <- range(gx); ry <- range(gy)
m <- lari_new(c(rx[1], rx[2], rx[2], rx[1]), c(ry[1], ry[1], ry[2], ry[2]), 1:4, c(2:4, 1L))
lari_refine(m, max_area = 2e4, min_angle = 25)         # a first coarse mesh
rect <- refine_to_tolerance(m, tol = 2)
rect$history
#>   iteration triangles max error rms error
#> 1         1        39 28.404223 8.8153546
#> 2         2       453  9.978889 1.8158500
#> 3         3      1201  4.067294 0.8675005
#> 4         4      1510  2.947299 0.7133836
#> 5         5      1564  2.739214 0.6968995
#> 6         6      1596  2.164893 0.6940300
#> 7         7      1608  1.996996 0.6912229
```

The first mesh is coarse and the error over the grid is large (tens of
metres); each pass concentrates triangles where the surface bends.
Because the handle is persistent, a pass only splits the triangles that
are still too big, and the rest of the mesh is left alone. The
`min_edge_length` of 4 m, a little under half a grid cell, stops the
refinement from chasing detail the grid cannot hold.

## Side by side

``` r

rbind(report(tm, "terrainmeshr, maxError = 2"),
      report(rect$mesh, "laridae, closed loop, tol = 2"))
#>                            mesh triangles max error rms error % under 10 deg
#> 1    terrainmeshr, maxError = 2       878  2.000000 0.7047734       2.277904
#> 2 laridae, closed loop, tol = 2      1608  1.996996 0.6912229       0.000000
#>   median min angle
#> 1         34.69515
#> 2         43.12646
```

The numbers say what you would expect from the design. For the same
worst-case error, greedy insertion needs about half the triangles,
because every vertex it adds is the single most useful one. The laridae
mesh is refined in patches, so most triangles end up better than they
need to be. What it buys is shape: the smallest angle of every triangle
is bounded (here none is under 10 degrees, where a few percent of the
terrainmeshr triangles are), and the typical triangle is more compact.
Those are the triangles that shading, normals and interpolation prefer.

``` r

op <- par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
plot_mesh(tm, main = sprintf("terrainmeshr: %d triangles", nrow(tm$triangles)))
plot_mesh(rect$mesh, main = sprintf("laridae: %d triangles", nrow(rect$mesh$triangles)))
```

![](terrain-lod_files/figure-html/meshes-1.png)

``` r

par(op)
```

So on a plain rectangular grid, with the error as the only criterion,
terrainmeshr is the better tool, and it is much faster: about two
milliseconds here, against a second or more for the loop (most of that
is the R code that measures the error). That is not where laridae earns
its place.

## What a grid mesher cannot take

Real terrain does not come as a rectangle with nothing special on it. A
coastline or a catchment limit is the edge of the surface, and a road, a
ridge line or a river is a line the surface must follow, with vertices
that other data refers to. In a constrained triangulation both are just
segments.

An irregular outline around the crater, and a line across it (a track,
say) that the mesh must follow exactly:

``` r

cx <- mean(rx); cy <- mean(ry)
th <- seq(0, 2 * pi, length.out = 49)[-49]
rad <- 1 + 0.10 * sin(3 * th + 1) + 0.06 * cos(5 * th)
ox <- cx + 270 * rad * cos(th); oy <- cy + 400 * rad * sin(th)
tt <- seq(0, 1, length.out = 13)
tx <- cx - 150 + 300 * tt + 40 * sin(2 * pi * tt); ty <- cy - 300 + 600 * tt
no <- length(ox); nt <- length(tx)

m2 <- lari_new(c(ox, tx), c(oy, ty),
               s0 = c(1:no, no + seq_len(nt - 1)),
               s1 = c(c(2:no, 1L), no + 1 + seq_len(nt - 1)))
lari_refine(m2, max_area = 2e4, min_angle = 25)
shaped <- refine_to_tolerance(m2, tol = 2)
shaped$history
#>   iteration triangles max error rms error
#> 1         1       150 18.741305 3.8338831
#> 2         2       728  5.343259 1.1128963
#> 3         3      1073  3.459896 0.7964465
#> 4         4      1183  2.808360 0.7486360
#> 5         5      1203  2.186854 0.7451655
#> 6         6      1213  2.292927 0.7448171
#> 7         7      1215  1.999347 0.7444558
```

``` r

V <- shaped$mesh$vertices; T <- shaped$mesh$triangles
z <- dem(V$x, V$y)
zt <- (z[T$v0] + z[T$v1] + z[T$v2]) / 3                  # elevation of each triangle, for its colour
plot_mesh(shaped$mesh, col = hcl.colors(64, "Terrain 2")[cut(zt, 64, labels = FALSE)], border = NA)
lines(c(ox, ox[1]), c(oy, oy[1]), lwd = 1.5)
lines(tx, ty, lwd = 1.5)
```

![](terrain-lod_files/figure-html/shaped-1.png)

The outline is the boundary of the mesh and the track is a chain of mesh
edges, because they were constraints (both are drawn as lines over the
filled triangles). The same error tolerance is met, over the grid points
inside the outline. The sizing grid is in effect only inside the
outline, so no triangles are spent outside it.

To get the same from a grid mesher you triangulate the whole rectangle
and discard what is outside. The edge of the result follows the
triangles, not the outline:

``` r

tm_all <- tm
V <- tm_all$vertices; T <- tm_all$triangles
cen <- cbind(rowMeans(cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2])), rowMeans(cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])))
outline <- sf::st_polygon(list(cbind(c(ox, ox[1]), c(oy, oy[1]))))
keep <- lengths(sf::st_intersects(sf::st_as_sf(as.data.frame(cen), coords = c(1, 2)), outline)) > 0
tm_clipped <- list(vertices = V, triangles = T[keep, ])
tri_poly <- sf::st_union(sf::st_sfc(lapply(which(keep), function(t) {
  k <- c(T$v0[t], T$v1[t], T$v2[t], T$v0[t]); sf::st_polygon(list(cbind(V$x[k], V$y[k])))
})))
mismatch <- 100 * as.numeric(sf::st_area(sf::st_sym_difference(tri_poly, outline))) / as.numeric(sf::st_area(outline))
plot_mesh(tm_clipped)
lines(c(ox, ox[1]), c(oy, oy[1]), col = "firebrick", lwd = 2)
lines(tx, ty, col = "royalblue", lwd = 2)
legend("topright", c("the outline", "the track"), col = c("firebrick", "royalblue"), lwd = 2, bty = "n")
```

![](terrain-lod_files/figure-html/clipped-1.png)

Here the triangles that are kept cover the outline only approximately:
the area that is in one and not the other is 5.5% of the outline’s area,
and the track crosses triangles instead of following edges. For a
picture this does not matter. For a surface that hydrology, a road
design or a cadastre has to be consistent with, it does.

## What this is, and what it is not

- laridae is not an error-bounded terrain mesher, and for a plain height
  grid terrainmeshr (or Martini, in a browser) is the right choice. The
  loop above is a way to get a mesh *like* one, on a domain they cannot
  take.
- The sizing grid is general. Here it is made from the terrain error,
  but it could as well be a distance to a road, an area of interest, or
  the number of pixels a tile covers on screen. The mesh handle keeps
  the work of the previous pass.
- The mesh has the elevations on its vertices. `lari_buffers(z = )`
  turns it into the position buffer for a 3D view, as in [From laridae
  to the
  GPU](https://hypertidy.github.io/laridae/articles/laridae-to-gpu.md);
  the vertices are in metres and want centring (the default) before they
  go to a GPU.
