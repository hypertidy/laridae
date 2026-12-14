# Mesh buffers for graphics libraries

Flatten a mesh into the plain arrays that graphics libraries take: an
interleaved vertex position buffer and a 0-based triangle index buffer,
as used by WebGL and WebGPU libraries such as deck.gl and luma.gl,
three.js, and glTF. Per-vertex values (a field to colour by, say) come
along as separate arrays of the same length as the vertex count.

## Usage

``` r
lari_buffers(x, values = NULL, z = NULL, center = TRUE, digits = NULL)
```

## Arguments

- x:

  a mesh with `vertices` and `triangles` tables, see Details

- values:

  per-vertex values to carry along: the names of columns of
  `x$vertices`, a function of `(x, y)` returning one value per vertex,
  or a numeric vector with one value per vertex. Use a named list to mix
  these (a function or vector needs a name that way). Unnamed single
  arguments are called `value`.

- z:

  the third coordinate: `NULL` for flat (zero), or anything accepted by
  `values` (a column name, a function of `(x, y)`, or a vector). The
  values of `z` are not shifted by `center`.

- center:

  `TRUE` to centre the bounding box of x and y on the origin, `FALSE` to
  leave the coordinates as they are, or a length-2 numeric to subtract.

- digits:

  if not `NULL`, round the positions to this many decimal places, which
  makes the output (and any JSON made from it) smaller

## Value

a list with

- `positions`: numeric, length `3 * n_vertices`, x, y, z interleaved

- `indices`: integer, length `3 * n_triangles`, 0-based

- `values`: a named list of numeric vectors, one value per vertex (empty
  if none were asked for)

- `center`: the x and y offset that was subtracted

- `n_vertices`, `n_triangles`

## Details

`x` is anything with the vertices / triangles contract: the output of
[`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
[`lari_triangulate()`](https://hypertidy.github.io/laridae/reference/lari_triangulate.md),
[`lari_glyphs()`](https://hypertidy.github.io/laridae/reference/lari_glyphs.md)
or
[`lari_text()`](https://hypertidy.github.io/laridae/reference/lari_text.md).
The triangle columns `v0`, `v1`, `v2` are 1-based row numbers of the
vertex table; here they become 0-based and interleaved (`v0, v1, v2` for
the first triangle, then the second, and so on), so `indices` can be
used as it is for an index buffer.

By default the coordinates are shifted so the middle of the bounding box
is the origin. Single-precision floats (which is what GPUs use) have
about seven significant digits, so coordinates in projected metres, with
values in the hundreds of thousands, would lose centimetres or more. Add
`center` back to the positions to recover the original coordinates, or
use it as the position of the mesh when drawing.

## See also

[`lari_glyphs()`](https://hypertidy.github.io/laridae/reference/lari_glyphs.md),
[`lari_triangulate()`](https://hypertidy.github.io/laridae/reference/lari_triangulate.md)

## Examples

``` r
r <- lari_triangulate(c(0, 1, 1, 0), c(0, 0, 1, 1),
                      s0 = c(1, 2, 3, 4), s1 = c(2, 3, 4, 1), max_area = 0.05)
b <- lari_buffers(r, values = function(x, y) sin(3 * x) * y)
str(b)
#> List of 6
#>  $ positions  : num [1:75] -0.5 -0.5 0 0.5 -0.5 0 0.5 0.5 0 -0.5 ...
#>  $ indices    : int [1:96] 14 13 19 10 9 17 0 9 10 17 ...
#>  $ values     :List of 1
#>   ..$ value: num [1:25] 0 0 0.141 0 0 ...
#>  $ center     : num [1:2] 0.5 0.5
#>  $ n_vertices : int 25
#>  $ n_triangles: int 32
## positions are triples, indices are 0-based triples
matrix(b$positions, ncol = 3, byrow = TRUE)[1:3, ]
#>      [,1] [,2] [,3]
#> [1,] -0.5 -0.5    0
#> [2,]  0.5 -0.5    0
#> [3,]  0.5  0.5    0
matrix(b$indices, ncol = 3, byrow = TRUE)[1:3, ]
#>      [,1] [,2] [,3]
#> [1,]   14   13   19
#> [2,]   10    9   17
#> [3,]    0    9   10

## as JSON, for a web page
if (requireNamespace("jsonlite", quietly = TRUE)) {
  js <- jsonlite::toJSON(lari_buffers(r, digits = 3), auto_unbox = TRUE, digits = NA)
  substr(js, 1, 80)
}
#> {"positions":[-0.5,-0.5,0,0.5,-0.5,0,0.5,0.5,0,-0.5,0.5,0,-0.5,0,0,0,-0.5,0,0.5, 
```
