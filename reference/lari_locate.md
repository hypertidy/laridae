# Locate points in a mesh

Find the triangle that holds each point, with the barycentric weights of
the triangle's corners. The weights interpolate any value known at the
vertices, which is what a graphics card does when it shades a triangle,
and the same weights give the error of a mesh as a surface.

## Usage

``` r
lari_locate(m, x, y = NULL, erase = c("outer", "holes", "hull"))
```

## Arguments

- m:

  a mesh from
  [`lari_new()`](https://hypertidy.github.io/laridae/reference/lari_new.md)

- x, y:

  the points: coordinates `x` and `y`, or `x` alone as a two column
  matrix or a list or data frame with `x` and `y`

- erase:

  which part of the mesh is searched, as in
  [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)

## Value

a data frame with one row per point: `triangle` (integer row of the
triangle table, `NA` if none) and `b0`, `b1`, `b2`

## Details

The search is CGAL's point location on the live triangulation (exact
predicates), so nothing is rebuilt between calls. `triangle` is a row of
`lari_triangles(m, erase)` for the same `erase`, and `b0`, `b1`, `b2`
are the weights of that row's `v0`, `v1` and `v2`, which are rows of
`lari_vertices(m)`. They are not negative and sum to 1. A point outside
the meshed region (outside the hull, or in a part removed by `erase`)
gets `NA`. A point on an edge or vertex is given to one of the triangles
that hold it, preferring one that is in the meshed region.

## See also

[`lari_quality()`](https://hypertidy.github.io/laridae/reference/lari_quality.md),
[`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)

## Examples

``` r
m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
lari_refine(m, max_area = 0.1)
loc <- lari_locate(m, c(0.25, 0.5, 2), c(0.25, 0.5, 2))
loc
#>   triangle        b0        b1        b2
#> 1        4 0.3333333 0.3333333 0.3333333
#> 2        4 0.0000000 1.0000000 0.0000000
#> 3       NA        NA        NA        NA

## a value known at the vertices, interpolated at the points
tb <- lari_tables(m)
z <- tb$vertices$x + 2 * tb$vertices$y
ok <- !is.na(loc$triangle)
corners <- as.matrix(tb$triangles[loc$triangle[ok], c("v0", "v1", "v2")])
rowSums(as.matrix(loc[ok, c("b0", "b1", "b2")]) * matrix(z[corners], ncol = 3))
#>    1    2 
#> 0.75 1.50 
```
