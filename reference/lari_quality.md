# Triangle quality

Per-triangle measures of size and shape, computed on request from the
vertex and triangle tables.

## Usage

``` r
lari_quality(x, erase = c("outer", "holes", "hull"))
```

## Arguments

- x:

  a mesh from
  [`lari_new()`](https://hypertidy.github.io/laridae/reference/lari_new.md),
  or the tables from
  [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  [`lari_triangulate()`](https://hypertidy.github.io/laridae/reference/lari_triangulate.md),
  [`lari_glyphs()`](https://hypertidy.github.io/laridae/reference/lari_glyphs.md)
  or
  [`lari_text()`](https://hypertidy.github.io/laridae/reference/lari_text.md)

- erase:

  which part of a mesh handle is measured, as in
  [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)
  (ignored for tables)

## Value

a data frame with one row per triangle: `area`, `min_angle`,
`max_angle`, `shortest_edge`, `longest_edge`

## Details

Angles are in degrees. A triangle of zero area has `NA` angles. The
smallest angle is what the refinement criterion `min_angle` bounds, and
the ratio of the longest to the shortest edge is a simple measure of how
elongated a triangle is.

## See also

[`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md)

## Examples

``` r
r <- lari_triangulate(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L),
                      max_area = 0.05, min_angle = 25)
q <- lari_quality(r)
summary(q$min_angle)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   40.49   41.16   43.19   43.98   45.00   53.13 
```
