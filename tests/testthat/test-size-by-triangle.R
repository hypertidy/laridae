## lari_refine(size = <numeric vector>): a bound for each triangle of the current mesh

coarse_square <- function() {
  m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
  lari_refine(m, max_area = 0.2, min_edge_length = 0)
  m
}

point_in_tri <- function(px, py, ax, ay, bx, by, cx, cy) {
  d <- (by - cy) * (ax - cx) + (cx - bx) * (ay - cy)
  l0 <- ((by - cy) * (px - cx) + (cx - bx) * (py - cy)) / d
  l1 <- ((cy - ay) * (px - cx) + (ax - cx) * (py - cy)) / d
  l0 >= 0 & l1 >= 0 & l0 + l1 <= 1
}

test_that("only the triangles asked for are refined, and their replacements inherit the bound", {
  m <- coarse_square()
  tb <- lari_tables(m)
  n0 <- nrow(tb$triangles)
  q <- lari_quality(tb)
  k <- which.max(q$area)
  want <- rep(NA_real_, n0)
  want[k] <- q$area[k] / 25
  lari_refine(m, size = want, min_edge_length = 0)
  tb2 <- lari_tables(m)
  expect_gt(nrow(tb2$triangles), n0)
  expect_equal(sum(lari_quality(tb2)$area), 1, tolerance = 1e-12)
  ## triangles whose centroid is in the old triangle k are within its bound
  V <- tb$vertices; T <- tb$triangles[k, ]
  V2 <- tb2$vertices; T2 <- tb2$triangles
  cx <- (V2$x[T2$v0] + V2$x[T2$v1] + V2$x[T2$v2]) / 3
  cy <- (V2$y[T2$v0] + V2$y[T2$v1] + V2$y[T2$v2]) / 3
  inside <- point_in_tri(cx, cy, V$x[T$v0], V$y[T$v0], V$x[T$v1], V$y[T$v1], V$x[T$v2], V$y[T$v2])
  expect_true(any(inside))
  expect_lte(max(lari_quality(tb2)$area[inside]), want[k] * (1 + 1e-9))
})

test_that("all NA changes nothing, and the length must match the triangle table", {
  m <- coarse_square()
  n0 <- nrow(lari_triangles(m))
  lari_refine(m, size = rep(NA_real_, n0), min_edge_length = 0)
  expect_equal(nrow(lari_triangles(m)), n0)
  expect_error(lari_refine(m, size = rep(NA_real_, n0 + 1L)), "triangles")
  expect_error(lari_refine(m, size = numeric()), "length 0")
})

test_that("the vector follows erase, as the triangle table does", {
  m <- lari_new(c(0, 3, 3, 0, 1, 1, 2, 2), c(0, 0, 3, 3, 1, 2, 2, 1),
                c(1:4, 5:8), c(2:4, 1L, 6:8, 5L))
  lari_refine(m, max_area = 0.8, min_edge_length = 0)
  n_holes <- nrow(lari_triangles(m, "holes"))
  n_outer <- nrow(lari_triangles(m, "outer"))
  expect_lt(n_holes, n_outer)
  lari_refine(m, size = rep(NA_real_, n_holes), erase = "holes", min_edge_length = 0)
  expect_error(lari_refine(m, size = rep(NA_real_, n_holes), erase = "outer"), "triangles")
})

test_that("it combines with max_area by taking the smaller bound", {
  m <- coarse_square()
  n0 <- nrow(lari_triangles(m))
  lari_refine(m, size = rep(NA_real_, n0), max_area = 0.02, min_edge_length = 0)
  expect_lte(max(lari_quality(m)$area), 0.02 * (1 + 1e-9))
})
