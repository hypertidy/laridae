# Why refine for drawing

A graphics card draws a triangle by taking the values at its three
corners and blending them across the inside. Everything it knows about
the surface is in the vertices. So if you want to show a varying surface
over a polygon, elevation say, the picture can only be as good as the
vertices you give it, and that is a statement about the *mesh*, not
about the data or the shader.

The usual way to get triangles from a polygon for drawing is ear
clipping, as in [earcut](https://github.com/mapbox/earcut), which is
what browsers do and what R’s `decido` package wraps. It is fast,
forgiving, and it only ever uses the vertices of the polygon outline.
This article draws the same surface three ways, to see what that costs:
with earcut’s triangles, with a constrained Delaunay triangulation of
the same vertices (laridae without refinement), and with a refined mesh.
(The first article, [From laridae to the
GPU](https://hypertidy.github.io/laridae/articles/laridae-to-gpu.md),
shows how the arrays get to deck.gl, with a live demo of these three
meshes.)

## The surface and the meshes

North Carolina’s counties again, and the elevation over them: `nc_gebco`
is a subset of the GEBCO 2026 grid at about 1 km, in the same projected
coordinates as the counties (see
[`?nc_gebco`](https://hypertidy.github.io/laridae/reference/nc_gebco.md)).
The state runs from sea level on the coastal plain to almost 1,900 m in
the Blue Ridge, with the detail in the west.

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

## elevation at any point, bilinear between the grid's cell centres
g <- nc_gebco
elevation <- function(x, y) {
  fx <- pmin(pmax((x - g$x[1]) / diff(g$x[1:2]), 0), length(g$x) - 1 - 1e-9)
  fy <- pmin(pmax((y - g$y[1]) / diff(g$y[1:2]), 0), length(g$y) - 1 - 1e-9)
  i <- floor(fx) + 1; j <- floor(fy) + 1; u <- fx - (i - 1); v <- fy - (j - 1)
  g$z[cbind(i, j)] * (1 - u) * (1 - v) + g$z[cbind(i + 1, j)] * u * (1 - v) +
    g$z[cbind(i, j + 1)] * (1 - u) * v + g$z[cbind(i + 1, j + 1)] * u * v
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

op <- par(mfrow = c(1, 3), mar = c(0, 0, 1.5, 0), lwd = 0.4)
ximage::xmesh(meshes$earcut, main = "earcut", asp = 1, axes = FALSE)
ximage::xmesh(meshes$cdt, main = "Delaunay, no refinement", asp = 1, axes = FALSE)
ximage::xmesh(meshes$refined, main = "refined", asp = 1, axes = FALSE)
```

![](refine-for-drawing_files/figure-html/edges-1.png)

``` r

par(op)
```

## What a GPU draws

To see what the blending does,
[`ximage::xmesh()`](https://rdrr.io/pkg/ximage/man/xmesh.html) with
`method = "raster"` works it out for every pixel of the plot: it finds
the triangle that holds the pixel (with
[`cdtr::cdt_locate()`](https://hypertidy.github.io/cdtr/reference/cdt_locate.html))
and blends the triangle’s three corner values with the barycentric
weights of the pixel. That is the same linear interpolation a graphics
card performs, minus the speed. laridae’s tables go in as they are, and
so do earcut’s, because both are vertices and triangles. The first panel
is the grid itself, inside the state, and all four share one colour
scale.

``` r

pal <- hcl.colors(64, "Terrain 2")
zlim <- c(0, 1900)
## the grid inside the state: a node is inside when it is in a triangle of the Delaunay mesh
nodes <- expand.grid(x = g$x, y = g$y)
nodes$z <- as.vector(g$z)
inside <- !is.na(cdtr::cdt_locate(cbind(meshes$cdt$vertices$x, meshes$cdt$vertices$y),
                                  as.matrix(meshes$cdt$triangles[c("v0", "v1", "v2")]),
                                  nodes$x, nodes$y))
zin <- g$z
zin[!inside] <- NA
cell <- c(diff(g$x[1:2]), diff(g$y[1:2]))
op <- par(mfrow = c(2, 2), mar = c(0, 0, 1.5, 0))
ximage::ximage(t(zin)[ncol(zin):1, ], extent = c(range(g$x) + c(-1, 1) * cell[1] / 2,
                                                 range(g$y) + c(-1, 1) * cell[2] / 2),
               zlim = zlim, col = pal, asp = 1, axes = FALSE, main = "GEBCO, 1 km")
panel <- function(m, main) {
  ximage::xmesh(m, value = elevation(m$vertices$x, m$vertices$y), method = "raster",
                zlim = zlim, col = pal, asp = 1, axes = FALSE, main = main)
}
panel(meshes$earcut, "earcut")
panel(meshes$cdt, "Delaunay, no refinement")
panel(meshes$refined, "refined")
```

![](refine-for-drawing_files/figure-html/fields-1.png)

``` r

par(op)
```

All three meshes lose the mountains. Their triangles are tens of
kilometres across in the west, where the ridges and valleys are a few
kilometres apart, so each triangle blends a few vertices on the county
boundaries and the relief between them is gone. The meshes differ in how
they lose it: earcut’s long triangles reaching between distant boundary
points show as straight streaks, and the refined mesh is smoother and
shows the broad shape of the mountains, but none of them resolves the
ridges.

## In numbers

The grid is the truth, so the error of a mesh can be measured at every
grid node inside it: blend the corner values of the triangle that holds
the node and compare with the grid’s value there. The largest error and
the root mean square error over the nodes say how well the mesh stands
in for the grid, the largest per triangle says where it fails, and the
smallest angle of a triangle (from
[`lari_quality()`](https://hypertidy.github.io/laridae/reference/lari_quality.md))
says how sliver-like it is.

``` r

node_error <- function(m) {
  V <- m$vertices
  Tm <- as.matrix(m$triangles[c("v0", "v1", "v2")])
  loc <- cdtr::cdt_locate(cbind(V$x, V$y), Tm, nodes$x, nodes$y, barycentric = TRUE)
  hit <- !is.na(loc$triangle)
  tri <- loc$triangle[hit]
  zv <- elevation(V$x, V$y)
  e <- abs(rowSums(as.matrix(loc[hit, c("b1", "b2", "b3")]) * matrix(zv[Tm[tri, ]], ncol = 3)) -
             nodes$z[hit])
  worst <- numeric(nrow(Tm))
  w <- tapply(e, tri, max)
  worst[as.integer(names(w))] <- as.numeric(w)
  list(triangle = worst, max = max(e), rms = sqrt(mean(e^2)))
}

tri_stats <- function(m) {
  e <- node_error(m)
  q <- lari_quality(m)
  c(triangles = nrow(m$triangles), `% min angle < 10` = 100 * mean(q$min_angle < 10, na.rm = TRUE),
    `rms error (m)` = e$rms, `max error (m)` = e$max)
}
signif(t(sapply(meshes, tri_stats)), 3)
#>         triangles % min angle < 10 rms error (m) max error (m)
#> earcut       2160           36.600          97.1           837
#> cdt          2200           14.600          84.4           717
#> refined      6620            0.378          46.0           581
```

Going from earcut to the unrefined Delaunay mesh, on the same vertices,
cuts the share of slivers to about a third. Uniform refinement then
removes nearly all of them and halves the root mean square error, with
three times the triangles. But the largest error is still hundreds of
metres: refining evenly to a 20 km triangle size cannot resolve relief a
few kilometres across.

## Letting the error choose the triangles

A finer uniform mesh would get there, but it spends its triangles
everywhere, and most of the state is the coastal plain, where a few
large triangles are enough. The error is local and can be measured, so
the sizing can follow it.
[`lari_refine_surface()`](https://hypertidy.github.io/laridae/reference/lari_refine_surface.md)
does exactly that: it measures the error of the mesh at every grid node,
asks for a smaller area for each triangle whose error is over a
tolerance (with
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)’s
per-triangle `size`, so the triangles that replace a triangle keep its
request), and refines again until the tolerance is met. The grid is
`nc_gebco` as it is, and its edge-length floor is laridae’s default,
which follows the smallest area asked for.

``` r

## a mesh handle for the counties; rings are closed by repeating the first vertex
ring_handle <- function(d) {
  same <- c(FALSE, d$ring[-1] == d$ring[-nrow(d)])
  lari_new(d$x, d$y, s0 = which(same) - 1L, s1 = which(same))
}
m <- ring_handle(d)
lari_refine_surface(m, nc_gebco, tol = 100)
#>   iteration triangles max_error rms_error    seconds
#> 1         1      2205 717.48495  84.36250 0.04931068
#> 2         2      4816 643.69469  37.47898 0.07652998
#> 3         3      7690 300.60699  26.42787 0.09552884
#> 4         4      9440 225.20064  23.06200 0.11203957
#> 5         5     10172 154.49411  21.86833 0.10913301
#> 6         6     10324 132.97721  21.70503 0.11407924
#> 7         7     10347 129.45464  21.69515 0.10981512
#> 8         8     10353  99.99723  21.67646 0.07787228
```

Each row is a pass: the error falls as the triangles go where it is, and
the largest error reaches the tolerance in a handful of passes.

Meshes made two ways: uniformly, over a range of area bounds (with the
25 degree angle bound), and by the error, at tolerances of 100, 50 and
25 m, with no angle bound and with a 20 degree bound.

``` r

uniform <- do.call(rbind, lapply(c(4e8, 1e8, 2.5e7, 6e6), function(a) {
  m <- ring_handle(d); lari_refine(m, max_area = a, min_angle = 25)
  data.frame(method = "uniform", angle = 25, tol = NA, t(tri_stats(lari_tables(m))), check.names = FALSE)
}))
adaptive <- do.call(rbind, lapply(list(NULL, 20), function(ang) {
  do.call(rbind, lapply(c(100, 50, 25), function(tol) {
    m <- ring_handle(d)
    lari_refine_surface(m, nc_gebco, tol = tol, min_angle = ang)
    tb <- lari_tables(m)
    data.frame(method = "by error", angle = if (is.null(ang)) 0 else ang, tol = tol,
               t(tri_stats(tb)), check.names = FALSE)
  }))
}))
trade <- rbind(uniform, adaptive)
trade[4:7] <- lapply(trade[4:7], signif, 3)
trade
#>      method angle tol triangles % min angle < 10 rms error (m) max error (m)
#> 1   uniform    25  NA      6620          0.37800         46.00           581
#> 2   uniform    25  NA      6790          0.36800         44.20           581
#> 3   uniform    25  NA     10100          0.13800         38.60           544
#> 4   uniform    25  NA     33600          0.01490         23.30           303
#> 5  by error     0 100     10400          2.18000         21.70           100
#> 6  by error     0  50     25300          0.83900         14.20            50
#> 7  by error     0  25     60400          0.29600          8.90            25
#> 8  by error    20 100     12600          0.03960         19.80           100
#> 9  by error    20  50     27700          0.01080         13.30            50
#> 10 by error    20  25     63900          0.00783          8.51            25
```

``` r

col <- c(`0` = "firebrick", `20` = "royalblue")
plot(trade$triangles, trade$`max error (m)`, log = "xy", type = "n",
     ylim = range(trade$`max error (m)`) * c(1, 3),   # room for the legend above the points
     xlab = "triangles", ylab = "largest error (m)")
u <- trade$method == "uniform"
lines(trade$triangles[u], trade$`max error (m)`[u], type = "b", pch = 16)
for (ang in unique(adaptive$angle)) {
  k <- trade$method == "by error" & trade$angle == ang
  lines(trade$triangles[k], trade$`max error (m)`[k], type = "b", pch = 17, col = col[as.character(ang)])
}
legend("topright", c("uniform (25 degrees)", "by error, no angle bound", "by error, 20 degrees"),
       pch = c(16, 17, 17), col = c("black", col), lty = 1, bty = "n")
```

![](refine-for-drawing_files/figure-html/tradeoff-plot-1.png)

The error-driven meshes meet their tolerance exactly, and the uniform
meshes never get close: the finest uniform mesh here, 33,600 triangles,
still misses by 303 m somewhere, with a root mean square error of 23 m.
The error-driven mesh at a 100 m tolerance does better on both counts
with 10,400 triangles: about a third of the triangles for a third of the
largest error, and a slightly smaller root mean square. The triangles go
where the relief is, in the west, and the coastal plain stays coarse.

An angle bound is cheap here. A 20 degree bound costs about a fifth more
triangles at a 100 m tolerance and less at tighter ones (a tenth at 50
m, 6 per cent at 25 m), and it takes the share of slivers from a few per
cent to almost none. Terrain has detail at small scales nearly
everywhere the error is large, so the triangles the angle bound adds are
mostly ones the error would have asked for anyway. A smooth field is
different, and there an angle bound can cost more than the field does;
it depends on the surface.

The mesh at a 100 m tolerance with the 20 degree bound, and what a
graphics card draws from its vertices:

``` r

m <- ring_handle(d)
invisible(lari_refine_surface(m, nc_gebco, tol = 100, min_angle = 20))
by_error <- lari_tables(m)
op <- par(mfrow = c(1, 2), mar = c(0, 0, 1.5, 0))
par(lwd = 0.3)
ximage::xmesh(by_error, main = sprintf("by error, 100 m, 20 degrees (%d)", nrow(by_error$triangles)),
              asp = 1, axes = FALSE)
par(lwd = 1)
ximage::xmesh(by_error, value = elevation(by_error$vertices$x, by_error$vertices$y), method = "raster",
              zlim = zlim, col = pal, asp = 1, axes = FALSE, main = "drawn from its vertices")
```

![](refine-for-drawing_files/figure-html/adaptive-mesh-1.png)

``` r

par(op)
```

## Where the points go

Spending the triangles evenly is not the only option.
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)
takes a `size` argument, the largest area allowed at a position, as a
function or a grid, so a mesh can be dense where a surface changes
quickly or where the viewer will look, and coarse elsewhere. Terrain
meshers that work from error bounds on a height grid (such as Martini,
which deck.gl’s `TerrainLayer` uses) do this for a surface they can
sample everywhere; with laridae you say where the triangles go, and the
polygon outline is always honoured exactly.

``` r

## the largest triangle area allowed grows with the squared distance from a point
p0 <- c(ctr[1] + 1.2e5, ctr[2] - 3e4)
sz <- function(x, y) 1e7 + 1.5e-3 * ((x - p0[1])^2 + (y - p0[2])^2)
r <- lari_glyphs(d, merge = TRUE, erase = "outer", min_angle = 25, size = sz)
op <- par(mar = c(0, 0, 1.5, 0))
ximage::xmesh(r, main = sprintf("a sizing field: fine around one point (%d triangles)", nrow(r$triangles)), asp = 1, axes = FALSE)
points(p0[1], p0[2], col = "red", pch = 3, cex = 1.5)
```

![](refine-for-drawing_files/figure-html/sizing-1.png)

``` r

par(op)
```

Away from the point the triangles are no larger than the outline allows:
the vertices of the counties’ boundaries are already close together, and
the mesh grades smoothly from them.
