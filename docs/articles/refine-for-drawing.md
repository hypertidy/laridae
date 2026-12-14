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

To see what the blending does, here is a small software version of it:
for every pixel, find the triangle that contains it and blend the corner
values with barycentric weights. That is the same linear interpolation a
graphics card performs, minus the speed.

``` r

raster_mesh <- function(m, value, xr, yr, nx = 360) {
  V <- m$vertices; T <- m$triangles
  ny <- round(nx * diff(yr) / diff(xr))
  gx <- seq(xr[1], xr[2], length.out = nx); gy <- seq(yr[1], yr[2], length.out = ny)
  z <- matrix(NA_real_, nx, ny)
  for (t in seq_len(nrow(T))) {
    a <- T$v0[t]; b <- T$v1[t]; c <- T$v2[t]
    x0 <- V$x[a]; y0 <- V$y[a]; x1 <- V$x[b]; y1 <- V$y[b]; x2 <- V$x[c]; y2 <- V$y[c]
    i <- which(gx >= min(x0, x1, x2) & gx <= max(x0, x1, x2))
    j <- which(gy >= min(y0, y1, y2) & gy <= max(y0, y1, y2))
    if (!length(i) || !length(j)) next
    g <- expand.grid(i = i, j = j)
    px <- gx[g$i]; py <- gy[g$j]
    den <- (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
    if (den == 0) next
    l0 <- ((y1 - y2) * (px - x2) + (x2 - x1) * (py - y2)) / den
    l1 <- ((y2 - y0) * (px - x2) + (x0 - x2) * (py - y2)) / den
    l2 <- 1 - l0 - l1
    inside <- l0 >= -1e-9 & l1 >= -1e-9 & l2 >= -1e-9
    z[cbind(g$i[inside], g$j[inside])] <- l0[inside] * value[a] + l1[inside] * value[b] + l2[inside] * value[c]
  }
  list(x = gx, y = gy, z = z)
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

tri_stats <- function(m) {
  V <- m$vertices; T <- m$triangles
  px <- cbind(V$x[T$v0], V$x[T$v1], V$x[T$v2]); py <- cbind(V$y[T$v0], V$y[T$v1], V$y[T$v2])
  len <- cbind(sqrt((px[, 2] - px[, 1])^2 + (py[, 2] - py[, 1])^2),
               sqrt((px[, 3] - px[, 2])^2 + (py[, 3] - py[, 2])^2),
               sqrt((px[, 1] - px[, 3])^2 + (py[, 1] - py[, 3])^2))
  ang <- function(a, b, c) acos(pmin(1, pmax(-1, (b^2 + c^2 - a^2) / (2 * b * c)))) * 180 / pi
  minang <- pmin(ang(len[, 1], len[, 2], len[, 3]), ang(len[, 2], len[, 3], len[, 1]),
                 ang(len[, 3], len[, 1], len[, 2]))
  f <- cbind(field(V$x[T$v0], V$y[T$v0]), field(V$x[T$v1], V$y[T$v1]), field(V$x[T$v2], V$y[T$v2]))
  w <- rbind(c(1, 1, 1) / 3, c(.6, .2, .2), c(.2, .6, .2), c(.2, .2, .6),
             c(.45, .45, .1), c(.1, .45, .45), c(.45, .1, .45))
  e <- sapply(seq_len(nrow(w)), function(k) abs(f %*% w[k, ] - field(px %*% w[k, ], py %*% w[k, ])))
  area <- abs((px[, 2] - px[, 1]) * (py[, 3] - py[, 1]) - (px[, 3] - px[, 1]) * (py[, 2] - py[, 1])) / 2
  ok <- area > 0
  c(triangles = nrow(T), `% min angle < 10` = 100 * mean(minang[ok] < 10),
    `mean error` = sum(rowMeans(e)[ok] * area[ok]) / sum(area[ok]), `max error` = max(e[ok, ]))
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
