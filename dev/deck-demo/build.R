## Regenerates pkgdown/assets/deck-demo/ (the live demo in the "Rendering" articles):
## nc.json (three meshes of the NC counties as lari_buffers()) and index.html.
## Run from the package root with laridae (this version), sf, decido and jsonlite.
library(laridae)

nc <- sf::st_transform(sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE), 32119)

## rings of every county: x, y, glyph (feature), ring (global ring id)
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

## the test field: smooth, a few features across the state
ctr <- c(mean(range(d$x)), mean(range(d$y)))
field <- function(x, y) {
  u <- (x - ctr[1]) / 3e5; v <- (y - ctr[2]) / 1.5e5
  sin(3 * u) * cos(4 * v) + 0.5 * exp(-((u - .4)^2 + (v + .3)^2) * 8)
}

## earcut, one county at a time, optionally with the rings densified first
densify <- function(r, h) {
  if (is.null(h)) return(r)
  n <- nrow(r); out <- vector("list", n)
  for (i in seq_len(n)) {
    a <- r[i, ]; b <- r[if (i == n) 1L else i + 1L, ]
    k <- max(1L, ceiling(sqrt((b$x - a$x)^2 + (b$y - a$y)^2) / h))
    s <- seq(0, 1, length.out = k + 1L)[-(k + 1L)]
    out[[i]] <- data.frame(x = a$x + s * (b$x - a$x), y = a$y + s * (b$y - a$y))
  }
  do.call(rbind, out)
}
open1 <- function(r) if (r$x[1] == r$x[nrow(r)] && r$y[1] == r$y[nrow(r)]) r[-nrow(r), ] else r
earcut_mesh <- function(d, h = NULL) {
  V <- list(); I <- list(); off <- 0L
  for (g in split(d, d$glyph)) {
    rings <- lapply(split(g, g$ring), function(r) densify(open1(r), h))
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
  laridae = lari_glyphs(d, merge = TRUE, erase = "outer", max_area = 4e8, min_angle = 25)
)
out <- lapply(meshes, lari_buffers, values = field, center = ctr, digits = 1)
out$range <- c(-1.6, 1.6)
dir.create("pkgdown/assets/deck-demo", recursive = TRUE, showWarnings = FALSE)
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = 4),
           "pkgdown/assets/deck-demo/nc.json")
file.copy("dev/deck-demo/index.html", "pkgdown/assets/deck-demo/index.html", overwrite = TRUE)
sapply(meshes, function(m) c(triangles = nrow(m$triangles), vertices = nrow(m$vertices)))
