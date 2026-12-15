# GEBCO elevation over North Carolina

Elevation and depth over the bounding box of North Carolina, from the
GEBCO 2026 Grid, resampled (bilinear) to cells of about 1 km in NAD83 /
North Carolina (EPSG:32119), the projection the articles use for the
counties of the sf package's `nc` dataset. Values are whole metres above
(positive) or below (negative) sea level; the box includes part of the
Atlantic.

## Usage

``` r
nc_gebco
```

## Format

A list with

- `x`, `y`: increasing cell centre coordinates (metres, EPSG:32119), 807
  and 304 values

- `z`: an integer matrix, `length(x)` by `length(y)`, elevation in
  metres

- `crs`: `"EPSG:32119"`

- `source`: a note of where the values came from

## Source

GEBCO Compilation Group (2026) GEBCO 2026 Grid,
<https://www.gebco.net/data-products/gridded-bathymetry-data>. The GEBCO
Grid is in the public domain. The script that made this subset is
`data-raw/nc_gebco.R` in the package sources.

## Details

It is a grid in the
[`graphics::image()`](https://rdrr.io/r/graphics/image.html) convention,
the same form
[`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md)
takes for a sizing grid: `z[i, j]` is the value at `x[i]`, `y[j]`.

## Examples

``` r
str(nc_gebco)
#> List of 5
#>  $ x     : num [1:807] 124330 125329 126329 127328 128328 ...
#>  $ y     : num [1:304] 15239 16238 17236 18234 19233 ...
#>  $ z     : int [1:807, 1:304] 297 285 290 300 291 281 295 310 298 282 ...
#>  $ crs   : chr "EPSG:32119"
#>  $ source: chr "GEBCO Compilation Group (2026) GEBCO 2026 Grid, bilinear to 1 km in EPSG:32119"
image(nc_gebco$x, nc_gebco$y, nc_gebco$z, asp = 1, col = hcl.colors(64, "Terrain 2"))
```
