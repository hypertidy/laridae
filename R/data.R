#' GEBCO elevation over North Carolina
#'
#' Elevation and depth over the bounding box of North Carolina, from the
#' GEBCO 2026 Grid, resampled (bilinear) to cells of about 1 km in NAD83 / North
#' Carolina (EPSG:32119), the projection the articles use for the counties of
#' the sf package's `nc` dataset. Values are whole metres above (positive) or
#' below (negative) sea level; the box includes part of the Atlantic.
#'
#' It is a grid in the [graphics::image()] convention, the same form
#' [lari_refine()] takes for a sizing grid: `z[i, j]` is the value at `x[i]`,
#' `y[j]`.
#'
#' @format A list with
#'   * `x`, `y`: increasing cell centre coordinates (metres, EPSG:32119), 807
#'     and 304 values
#'   * `z`: an integer matrix, `length(x)` by `length(y)`, elevation in metres
#'   * `crs`: `"EPSG:32119"`
#'   * `source`: a note of where the values came from
#' @source GEBCO Compilation Group (2026) GEBCO 2026 Grid,
#'   <https://www.gebco.net/data-products/gridded-bathymetry-data>. The GEBCO
#'   Grid is in the public domain. The script that made this subset is
#'   `data-raw/nc_gebco.R` in the package sources.
#' @examples
#' str(nc_gebco)
#' image(nc_gebco$x, nc_gebco$y, nc_gebco$z, asp = 1, col = hcl.colors(64, "Terrain 2"))
"nc_gebco"
