# Why refine for drawing

A graphics card draws a triangle by taking the values at its three
corners and blending them across the inside. Everything it knows about
the surface is in the vertices. So if you want to show a smoothly
varying field over a polygon, the picture can only be as good as the
vertices you give it, and that is a statement about the *mesh*, not
about the data or the shader.

The usual way to get triangles from a polygon for drawing is ear
clipping, as in [earcut](https://github.com/mapbox/earcut), which is
what browsers do and what R’s `decido` package wraps. It is fast,
forgiving, and it only ever uses the vertices of the polygon outline.
This article draws the same field three ways, to see what that costs:
with earcut’s triangles, with a constrained Delaunay triangulation of
the same vertices (laridae without refinement), and with a refined mesh.
(The first article, [From laridae to the
GPU](https://hypertidy.github.io/laridae/articles/laridae-to-gpu.md),
shows how the arrays get to deck.gl; the live version of these three
meshes is there.)

## The field and the meshes

North Carolina’s counties again, with a smooth made-up field over the
state: a few waves and a bump.

``` r

library(laridae)
nc <- sf::st_transform(sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE), 32119)
rings_df <- function(x) {
  g <- sf::st_cast(sf::st_geometry(x), "MULTIPOLYGON")
  out <- list(); k <- 0L
  for (i in seq_along(g)) for (p in g[[i]]) for (j in seq_along(p)) {
    k <- k + 1L
    out[[k]] <- data.frame(x = p[[j]][, 1], y = p[[j]][, 2], glyph = i, ring = k)
  }
  do.call(rbind, out)
}
d <- rings_df(nc)

ctr <- c(mean(range(d$x)), mean(range(d$y)))
field <- function(x, y) {
  u <- (x - ctr[1]) / 3e5; v <- (y - ctr[2]) / 1.5e5
  sin(3 * u) * cos(4 * v) + 0.5 * exp(-((u - .4)^2 + (v + .3)^2) * 8)
}
```

Earcut, one county at a time (the way a polygon layer does it), with the
vertices and triangles collected into the same two tables laridae uses:

``` r

open1 <- function(r) if (r$x[1] == r$x[nrow(r)] && r$y[1] == r$y[nrow(r)]) r[-nrow(r), ] else r
earcut_mesh <- function(d) {
  V <- list(); I <- list(); off <- 0L
  for (g in split(d, d$glyph)) {
    rings <- lapply(split(g, g$ring), open1)
    pts <- do.call(rbind, rings); m <- cbind(pts$x, pts$y)
    idx <- if (length(rings) > 1) decido::earcut(m, cumsum(vapply(rings, nrow, 1L))[-length(rings)]) else decido::earcut(m)
    V[[length(V) + 1L]] <- pts[, c("x", "y")]
    I[[length(I) + 1L]] <- idx + off
    off <- off + nrow(pts)
  }
  idx <- unlist(I)
  list(vertices = do.call(rbind, V),
       triangles = data.frame(v0 = idx[c(TRUE, FALSE, FALSE)], v1 = idx[c(FALSE, TRUE, FALSE)],
                              v2 = idx[c(FALSE, FALSE, TRUE)]))
}
meshes <- list(
  earcut = earcut_mesh(d),
  cdt = lari_glyphs(d, merge = TRUE, erase = "outer"),
  refined = lari_glyphs(d, merge = TRUE, erase = "outer", max_area = 4e8, min_angle = 25)
)
sapply(meshes, function(m) c(triangles = nrow(m$triangles), vertices = nrow(m$vertices)))
#>           earcut  cdt refined
#> triangles   2164 2205    6617
#> vertices    2421 1255    3643
```

The earcut mesh has nearly twice the vertices of the Delaunay one for
the same outline, because each county is triangulated alone and the
points along a shared border are repeated. It is a set of separate
shapes, not a connected mesh. The unrefined Delaunay triangulation
(`cdt`) is connected, and uses exactly the points of the outlines. The
refined mesh adds points inside, until no triangle has an angle under 25
degrees or an area over 4e8 square metres (a triangle roughly 30 km
across).

``` r

plot_edges <- function(m, main) {
  V <- m$vertices; T <- m$triangles
  plot(range(V$x), range(V$y), type = "n", asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
  i <- rbind(T$v0, T$v1, T$v2, T$v0, NA)
  lines(V$x[i], V$y[i], lwd = 0.3)
}
op <- par(mfrow = c(1, 3), mar = c(0, 0, 1.5, 0))
plot_edges(meshes$earcut, "earcut")
plot_edges(meshes$cdt, "Delaunay, no refinement")
plot_edges(meshes$refined, "refined")
```

![](refine-for-drawing_files/figure-html/edges-1.png)

``` r

par(op)
```

## What a GPU draws

To see what the blending does, here is a small software version of it.
For every pixel,
[`cdtr::cdt_locate()`](https://hypertidy.github.io/cdtr/reference/cdt_locate.html)
finds the triangle that contains it and, with `barycentric = TRUE`, the
weights of the triangle’s three corners (laridae’s tables go in as two
matrices). Blending the corner values with those weights is the same
linear interpolation a graphics card performs, minus the speed.

``` r

raster_mesh <- function(m, value, xr, yr, nx = 360) {
  ny <- round(nx * diff(yr) / diff(xr))
  gx <- seq(xr[1], xr[2], length.out = nx); gy <- seq(yr[1], yr[2], length.out = ny)
  px <- rep(gx, times = ny); py <- rep(gy, each = nx)
  Tm <- cbind(m$triangles$v0, m$triangles$v1, m$triangles$v2)
  loc <- cdtr::cdt_locate(cbind(m$vertices$x, m$vertices$y), Tm, px, py, barycentric = TRUE)
  hit <- !is.na(loc$triangle)
  z <- rep(NA_real_, nx * ny)
  z[hit] <- rowSums(as.matrix(loc[hit, c("b1", "b2", "b3")]) * matrix(value[Tm[loc$triangle[hit], ]], ncol = 3))
  list(x = gx, y = gy, z = matrix(z, nx, ny))
}

xr <- range(d$x); yr <- range(d$y)
shown <- lapply(meshes, function(m) raster_mesh(m, field(m$vertices$x, m$vertices$y), xr, yr))
## the truth, on the same pixels (using the refined mesh to say where the state is)
truth <- shown$refined
truth$z[!is.na(truth$z)] <- field(rep(truth$x, times = length(truth$y)), rep(truth$y, each = length(truth$x)))[!is.na(truth$z)]
```

``` r

pal <- hcl.colors(64, "viridis")
brks <- seq(-1.6, 1.6, length.out = 65)
op <- par(mfrow = c(2, 2), mar = c(0, 0, 1.5, 0))
for (nm in c("truth", "earcut", "cdt", "refined")) {
  s <- if (nm == "truth") truth else shown[[nm]]
  image(s$x, s$y, s$z, col = pal, breaks = brks, asp = 1, axes = FALSE, xlab = "", ylab = "",
        main = c(truth = "the field itself", earcut = "earcut", cdt = "Delaunay, no refinement",
                 refined = "refined")[[nm]])
}
```

![](refine-for-drawing_files/figure-html/fields-1.png)

``` r

par(op)
```

On this scale the differences are subtle, and the numbers below carry
the argument. Look at the highs and lows, and at the creases: with
earcut the bump in the middle is cut by straight seams between boundary
points, and the lows are blunted. The Delaunay triangulation of the same
points is better, because its triangles are the best-shaped ones
available, but it still has nothing to say about the interior. The
refined mesh has points where the field needs them and is hard to tell
from the field itself.

## In numbers

Because the field is known, the error of each picture can be measured.
For every triangle, blend the corner values at seven points inside it
and compare with the true field there; average over the area (weighting
each triangle by its area), and report the worst point as well. The
minimum angle of a triangle says how sliver-like it is.

``` r

## the error of the linear interpolation of the field, from seven points inside each triangle
sample_w <- rbind(c(1, 1, 1) / 3, c(.6, .2, .2), c(.2, .6, .2), c(.2, .2, .6),
                  c(.45, .45, .1), c(.1, .45, .45), c(.45, .1, .45))
tri_error <- function(m) {
  V <- m$vertices; T <- m$triangles
  px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2]); py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
  f <- cbind(field(V$x[T$v0], V$y[T$v0]), field(V$x[T$v1], V$y[T$v1]), field(V$x[T$v2], V$y[T$v2]))
  e <- sapply(seq_len(nrow(sample_w)), function(k) {
    abs(f %*% sample_w[k, ] - field(px %*% sample_w[k, ], py %*% sample_w[k, ]))
  })
  list(max = apply(e, 1, max), mean = rowMeans(e),
       area = lari_quality(m)$area, cx = rowMeans(px), cy = rowMeans(py))
}

tri_stats <- function(m) {
  e <- tri_error(m)
  q <- lari_quality(m)
  ok <- e$area > 0
  c(triangles = nrow(m$triangles), `% min angle < 10` = 100 * mean(q$min_angle[ok] < 10),
    `mean error` = sum(e$mean[ok] * e$area[ok]) / sum(e$area[ok]), `max error` = max(e$max[ok]))
}
signif(t(sapply(meshes, tri_stats)), 3)
#>         triangles % min angle < 10 mean error max error
#> earcut       2160           36.600    0.02650    0.2800
#> cdt          2200           14.600    0.01850    0.1400
#> refined      6620            0.378    0.00325    0.0472
```

The field runs from about -1 to 1.3. Going from earcut to the unrefined
Delaunay mesh cuts the share of sliver triangles by more than half and
the error by about a third, on the same vertices. Refinement then
removes nearly all the slivers and cuts the error by a further factor of
five or so, and it does that with about three times the triangles. That
is the real price: more triangles to store, upload and draw, which for a
mesh this size is nothing, and for a mesh with millions of vertices is
something to budget for.

## Letting the error choose the triangles

The refined mesh above spends its triangles evenly, and most of them are
not there for the field at all. The state’s outline has a vertex every
few kilometres, and a 25 degree bound on every angle makes the mesh
follow that spacing into the interior, whatever the field does. The
field is smooth, so most of those triangles are far more than it needs.

The error is local and can be measured, so the sizing can follow it.
This is the loop from the [terrain
article](https://hypertidy.github.io/laridae/articles/terrain-lod.md)
with a function instead of a height grid as the surface: measure the
error of every triangle (`tri_error()` above), turn the ones over a
tolerance into a smaller triangle area, and refine again. A sizing field
is a function of position, so the request is written onto a grid of
cells, and
[`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md)
finds the triangle that each cell centre is in, so each cell takes the
request of its triangle. Triangles smaller than a cell are asked for at
the cell holding their centroid.

``` r

## a mesh handle for the counties; rings are closed by repeating the first vertex
ring_handle <- function(d) {
  same <- c(FALSE, d$ring[-1] == d$ring[-nrow(d)])
  lari_new(d$x, d$y, s0 = which(same) - 1L, s1 = which(same))
}

cell <- 3000
cx <- seq(min(d$x) + cell / 2, max(d$x), by = cell)
cy <- seq(min(d$y) + cell / 2, max(d$y), by = cell)
cells <- expand.grid(x = cx, y = cy)

refine_to_field <- function(m, tol, min_angle = NULL, max_iter = 20, margin = 0.8) {
  for (it in seq_len(max_iter)) {
    tb <- lari_tables(m)
    e <- tri_error(tb)
    bad <- e$max > tol
    if (!any(bad) || (it > 1 && nrow(tb$triangles) == n_before)) break
    n_before <- nrow(tb$triangles)
    ## the area each bad triangle should shrink to, in each cell its triangle holds
    want <- ifelse(bad, e$area * pmax(0.1, pmin(0.7, margin * tol / e$max)), NA_real_)
    grid <- matrix(want[lari_locate(m, cells$x, cells$y)$triangle], length(cx), length(cy))
    ci <- cbind(pmin(length(cx), pmax(1, round((e$cx[bad] - cx[1]) / cell) + 1)),
                pmin(length(cy), pmax(1, round((e$cy[bad] - cy[1]) / cell) + 1)))
    grid[ci] <- pmin(grid[ci], want[bad], na.rm = TRUE)
    lari_refine(m, size = list(x = cx, y = cy, z = grid), min_angle = min_angle,
                min_edge_length = 500)
  }
  lari_tables(m)
}
```

To see what that buys, here are meshes made two ways: uniformly, over a
range of area bounds (with the 25 degree angle bound), and by the error,
over a range of tolerances, with no angle bound, a 15 degree bound and a
25 degree bound.

``` r

uniform <- do.call(rbind, lapply(c(4e8, 2e8, 1e8, 5e7, 2.5e7), function(a) {
  m <- ring_handle(d); lari_refine(m, max_area = a, min_angle = 25)
  data.frame(method = "uniform", angle = 25, tol = NA, t(tri_stats(lari_tables(m))), check.names = FALSE)
}))
adaptive <- do.call(rbind, lapply(list(NULL, 15, 25), function(ang) {
  do.call(rbind, lapply(c(0.1, 0.05, 0.02), function(tol) {
    m <- ring_handle(d)
    tb <- refine_to_field(m, tol, min_angle = ang)
    data.frame(method = "by error", angle = if (is.null(ang)) 0 else ang, tol = tol,
               t(tri_stats(tb)), check.names = FALSE)
  }))
}))
trade <- rbind(uniform, adaptive)
trade$`max error` <- signif(trade$`max error`, 3)
trade$`mean error` <- signif(trade$`mean error`, 3)
trade$`% min angle < 10` <- round(trade$`% min angle < 10`, 1)
trade
#>      method angle  tol triangles % min angle < 10 mean error max error
#> 1   uniform    25   NA      6617              0.4    0.00325   0.04720
#> 2   uniform    25   NA      6672              0.4    0.00295   0.03520
#> 3   uniform    25   NA      6786              0.4    0.00247   0.02520
#> 4   uniform    25   NA      7544              0.3    0.00181   0.01450
#> 5   uniform    25   NA     10141              0.1    0.00110   0.00931
#> 6  by error     0 0.10      2635             11.8    0.01530   0.09940
#> 7  by error     0 0.05      2786             10.2    0.01090   0.04990
#> 8  by error     0 0.02      3735              5.0    0.00470   0.01980
#> 9  by error    15 0.10      4058              0.1    0.00649   0.05630
#> 10 by error    15 0.05      4172              0.1    0.00555   0.04040
#> 11 by error    15 0.02      4813              0.1    0.00354   0.01980
#> 12 by error    25 0.10      7390              0.1    0.00304   0.04720
#> 13 by error    25 0.05      7453              0.1    0.00273   0.03720
#> 14 by error    25 0.02      7833              0.1    0.00225   0.01790
```

``` r

col <- c(`0` = "firebrick", `15` = "darkorange", `25` = "royalblue")
plot(trade$triangles, trade$`max error`, log = "xy", type = "n",
     ylim = range(trade$`max error`) * c(1, 4),       # room for the legend above the points
     xlab = "triangles", ylab = "largest error")
u <- trade$method == "uniform"
lines(trade$triangles[u], trade$`max error`[u], type = "b", pch = 16)
for (ang in unique(adaptive$angle)) {
  k <- trade$method == "by error" & trade$angle == ang
  lines(trade$triangles[k], trade$`max error`[k], type = "b", pch = 17, col = col[as.character(ang)])
}
legend("topright", c("uniform (25 degrees)", "by error, no angle bound", "by error, 15 degrees",
                     "by error, 25 degrees"), pch = c(16, 17, 17, 17),
       col = c("black", col), lty = 1, bty = "n")
```

![](refine-for-drawing_files/figure-html/tradeoff-plot-1.png)

The error-driven meshes with no angle bound are the cheapest for a given
error, by a wide margin: about 2,800 triangles for a largest error of
0.05 against 6,600 for the uniform mesh, and about 3,700 for 0.02
against 6,800 to 7,600. Their cost is shape: with no bound on the
angles, between 5 and 12 per cent of the triangles are slivers (the
`% min angle < 10` column). With a 15 degree bound the same errors take
about half as many triangles again, and with 25 degrees the angle bound,
not the field, sets the count: the tolerance hardly matters, and the
mesh is no cheaper than the uniform one. Which end is right depends on
what the mesh is for: a picture of a field and an error budget want the
first, a mesh that will be computed on wants the bound.

The two meshes at a largest error of about 0.05, side by side. The mesh
made by error has under half the triangles, and its long, thin ones show
where the field needs nothing finer.

``` r

m <- ring_handle(d)
by_error <- refine_to_field(m, 0.05)
op <- par(mfrow = c(1, 2), mar = c(0, 0, 1.5, 0))
plot_edges(meshes$refined, sprintf("uniform, 25 degrees (%d)", nrow(meshes$refined$triangles)))
plot_edges(by_error, sprintf("by error, no angle bound (%d)", nrow(by_error$triangles)))
```

![](refine-for-drawing_files/figure-html/adaptive-mesh-1.png)

``` r

par(op)
```

## Where the points go

Spending the triangles evenly is not the only option.
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)
takes a `size` argument, the largest area allowed at a position, as a
function or a grid, so a mesh can be dense where a field changes quickly
or where the viewer will look, and coarse elsewhere. Terrain meshers
that work from error bounds on a height grid (such as Martini, which
deck.gl’s `TerrainLayer` uses) do this for a surface they can sample
everywhere; with laridae you say where the triangles go, and the polygon
outline is always honoured exactly.

``` r

## the largest triangle area allowed grows with the squared distance from a point
p0 <- c(ctr[1] + 1.2e5, ctr[2] - 3e4)
sz <- function(x, y) 1e7 + 1.5e-3 * ((x - p0[1])^2 + (y - p0[2])^2)
r <- lari_glyphs(d, merge = TRUE, erase = "outer", min_angle = 25, size = sz)
op <- par(mar = c(0, 0, 1.5, 0))
plot_edges(r, sprintf("a sizing field: fine around one point (%d triangles)", nrow(r$triangles)))
points(p0[1], p0[2], col = "red", pch = 3, cex = 1.5)
```

![](refine-for-drawing_files/figure-html/sizing-1.png)

``` r

par(op)
```

Away from the point the triangles are no larger than the outline allows:
the vertices of the counties’ boundaries are already close together, and
the mesh grades smoothly from them.
