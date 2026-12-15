# Refine a mesh until it represents a surface within a tolerance

Refine a mesh where it misrepresents a surface, until the vertical error
of the mesh, interpolated linearly from values at its vertices, is
within `tol` everywhere it is measured. The triangles go where the
surface bends and stay large where it is flat, and constraints
(outlines, lines) are honoured as in any refinement.

## Usage

``` r
lari_refine_surface(
  m,
  surface,
  tol,
  min_angle = NULL,
  min_edge_length = NULL,
  max_triangles = Inf,
  max_iter = 20L,
  margin = 0.8,
  erase = c("outer", "holes", "hull")
)
```

## Arguments

- m:

  a mesh from
  [`lari_new()`](https://hypertidy.github.io/laridae/reference/lari_new.md),
  refined in place

- surface:

  the surface: a vectorised `function(x, y)` returning one value per
  point, or a regular grid as `list(x, y, z)` in the
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html)
  convention ('x' and 'y' are increasing, evenly spaced cell centres,
  'z' is `length(x)` by `length(y)`), the form
  [`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)
  takes for `size`. Grid values are interpolated bilinearly at the
  vertices; `NA` values (nodata) are not measured, and samples whose
  triangle has a vertex in nodata are left out.

- tol:

  the largest vertical error allowed, in the units of the surface

- min_angle, min_edge_length:

  passed to
  [`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)

- max_triangles:

  stop when the mesh has this many triangles (`Inf` for no limit)

- max_iter:

  the largest number of passes

- margin:

  how far below the tolerance each request aims (see Details)

- erase:

  which part of the mesh is refined and measured, as in
  [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)

## Value

a data frame, one row per pass, with the number of triangles and the
largest and root mean square error at the start of the pass and the
seconds the pass took; the last row is the mesh as it is left. Attribute
`"stop"` is `"tolerance"`, `"max_triangles"`, `"max_iter"` or
`"stalled"`. The mesh `m` is refined in place.

## Details

Each pass takes the value of the surface at the vertices, measures the
error at sample points located in the mesh with
[`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md),
and refines the triangles whose largest error is over `tol` by asking
for a smaller area for each, with
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)'s
per-triangle `size`. The area asked for is the triangle's area scaled by
`margin * tol / error` (between 0.1 and 0.7 of it).

The samples are the grid nodes for a grid `surface`, and seven points
inside every triangle for a function. The error is an estimate from
those samples, not a bound: between the samples the mesh can be further
from the surface than the error reported.

Refinement stops when no triangle is over `tol`, when the mesh reaches
`max_triangles` (the last pass is given a budget of new vertices so that
it stops near it), after `max_iter` passes, or when two passes in a row
have not lowered the largest error by 1 per cent (a tolerance below the
detail the edge-length floor allows, or below the noise in the data, is
never met). The reason is the `"stop"` attribute of the result.

The edge-length floor is
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)'s
default unless `min_edge_length` is given; it follows the smallest area
asked for, so a tolerance that the data can meet is met. For noisy data,
set `min_edge_length` (about half the grid spacing works well) or
`max_triangles`, or both, so a tolerance below the noise does not keep
adding triangles.

## See also

[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md),
[`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md),
[`lari_quality()`](https://hypertidy.github.io/laridae/reference/lari_quality.md)

## Examples

``` r
## a function: a bump in the unit square
m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
bump <- function(x, y) exp(-((x - 0.3)^2 + (y - 0.6)^2) * 30)
h <- lari_refine_surface(m, bump, tol = 0.02)
h
#>   iteration triangles  max_error   rms_error     seconds
#> 1         1         2 0.74048610 0.227109315 0.002176285
#> 2         2        32 0.42029599 0.089385979 0.002301216
#> 3         3       220 0.04788712 0.012501527 0.005585432
#> 4         4       336 0.02614352 0.006385993 0.003396749
#> 5         5       342 0.01846569 0.005988167 0.002396107
attr(h, "stop")
#> [1] "tolerance"

## a grid: the volcano, in metres
v <- list(x = seq(5, by = 10, length.out = nrow(volcano)),
          y = seq(5, by = 10, length.out = ncol(volcano)), z = volcano)
m <- lari_new(c(0, 870, 870, 0), c(0, 0, 610, 610), 1:4, c(2:4, 1L))
lari_refine_surface(m, v, tol = 5, min_angle = 20)
#>   iteration triangles max_error rms_error     seconds
#> 1         1         2 94.172414 39.880680 0.002682686
#> 2         2        30 40.174875 10.538796 0.003088713
#> 3         3       202 12.187506  2.982285 0.003933907
#> 4         4       359  8.481850  1.695401 0.004413128
#> 5         5       393  7.845818  1.598046 0.004554033
#> 6         6       407  4.980340  1.547333 0.003358126
nrow(lari_triangles(m))
#> [1] 407
```
