## nc_gebco: GEBCO 2026 elevation over North Carolina, 1 km cells in NAD83 / North Carolina
## (EPSG:32119), the CRS the articles use for the sf 'nc' counties.
##
## Source: GEBCO Compilation Group (2026) GEBCO 2026 Grid, read here from the cloud-optimised
## GeoTIFF that sds::gebco() points to (data.source.coop/ausantarctic/gebco). The GEBCO Grid
## is in the public domain; see https://www.gebco.net/data-products/gridded-bathymetry-data
## for the terms of use and how to cite it.
##
## Not a dependency of laridae: run this by hand to rebuild data/nc_gebco.rda (needs sds,
## terra and sf, and network access).

nc <- sf::st_transform(sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE), 32119)
bb <- sf::st_bbox(nc)
src <- sds::gebco()
target <- terra::rast(terra::ext(bb[c("xmin", "xmax", "ymin", "ymax")]), res = 1000, crs = "EPSG:32119")
r <- terra::project(terra::rast(src), target, method = "bilinear")

## image() convention: z[i, j] is at x[i], y[j], x and y increasing cell centres
m <- terra::as.matrix(r, wide = TRUE)                       # rows north to south
nc_gebco <- list(
  x = terra::xFromCol(r, seq_len(ncol(r))),
  y = rev(terra::yFromRow(r, seq_len(nrow(r)))),
  z = matrix(as.integer(round(t(m[nrow(m):1, ]))), ncol(m), nrow(m)),   # whole metres
  crs = "EPSG:32119",
  source = "GEBCO Compilation Group (2026) GEBCO 2026 Grid, bilinear to 1 km in EPSG:32119"
)
stopifnot(identical(dim(nc_gebco$z), c(length(nc_gebco$x), length(nc_gebco$y))))

save(nc_gebco, file = "data/nc_gebco.rda", compress = "xz")
