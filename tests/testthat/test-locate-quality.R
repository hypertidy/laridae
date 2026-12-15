## lari_locate() and lari_quality()

nc_square <- function(...) {
  m <- lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))
  lari_refine(m, ...)
  m
}

test_that("locate finds the triangle and weights that reproduce the point", {
  m <- nc_square(max_area = 0.02, min_angle = 25)
  tb <- lari_tables(m)
  set.seed(1)
  x <- runif(200); y <- runif(200)
  loc <- lari_locate(m, x, y)
  expect_named(loc, c("triangle", "b0", "b1", "b2"))
  expect_false(anyNA(loc$triangle))
  expect_equal(rowSums(loc[c("b0", "b1", "b2")]), rep(1, 200), tolerance = 1e-12)
  expect_true(all(loc[c("b0", "b1", "b2")] >= 0))
  T <- tb$triangles[loc$triangle, ]
  V <- tb$vertices
  px <- loc$b0 * V$x[T$v0] + loc$b1 * V$x[T$v1] + loc$b2 * V$x[T$v2]
  py <- loc$b0 * V$y[T$v0] + loc$b1 * V$y[T$v1] + loc$b2 * V$y[T$v2]
  expect_equal(px, x, tolerance = 1e-12)
  expect_equal(py, y, tolerance = 1e-12)
  ## a linear field is reproduced exactly by the weights
  z <- 3 * V$x + 2 * V$y
  zi <- loc$b0 * z[T$v0] + loc$b1 * z[T$v1] + loc$b2 * z[T$v2]
  expect_equal(zi, 3 * x + 2 * y, tolerance = 1e-12)
})

test_that("points outside, on the boundary, or missing", {
  m <- nc_square(max_area = 0.1)
  loc <- lari_locate(m, c(2, 0, 1, 0.5, NA), c(2, 0, 1, 0, 0.5))
  expect_true(is.na(loc$triangle[1]))
  expect_false(anyNA(loc$triangle[2:4]))       # corners and an edge are meshed
  expect_true(is.na(loc$triangle[5]))
  expect_true(all(is.na(loc[c(1, 5), c("b0", "b1", "b2")])))
  expect_equal(nrow(lari_locate(m, numeric(), numeric())), 0L)
})

test_that("input forms: matrix, list, and erase", {
  m <- lari_new(c(0, 3, 3, 0, 1, 1, 2, 2), c(0, 0, 3, 3, 1, 2, 2, 1),
                c(1:4, 5:8), c(2:4, 1L, 6:8, 5L))
  lari_refine(m, max_area = 0.5)
  pts <- cbind(c(0.5, 1.5), c(0.5, 1.5))             # one in the ring, one in the hole
  a <- lari_locate(m, pts)
  b <- lari_locate(m, list(x = pts[, 1], y = pts[, 2]))
  expect_equal(a, b)
  expect_false(is.na(a$triangle[1]))                  # erase = "outer": the hole is meshed too
  expect_false(is.na(a$triangle[2]))
  h <- lari_locate(m, pts, erase = "holes")           # the inner square has depth 2: removed
  expect_false(is.na(h$triangle[1]))
  expect_true(is.na(h$triangle[2]))
  ## the rows are those of the matching triangle table
  tb <- lari_triangles(m, "holes")
  expect_lte(h$triangle[1], nrow(tb))
  expect_error(lari_locate(m, 1:3), "give 'x' and 'y'")
  expect_error(lari_locate(m, 1:3, 1:2), "same length")
})

test_that("locate agrees with cdtr on a refined mesh", {
  skip_if_not_installed("cdtr")
  m <- nc_square(max_area = 0.02, min_angle = 25)
  tb <- lari_tables(m)
  set.seed(2)
  x <- runif(100); y <- runif(100)
  a <- lari_locate(m, x, y)
  b <- cdtr::cdt_locate(cbind(tb$vertices$x, tb$vertices$y),
                        cbind(tb$triangles$v0, tb$triangles$v1, tb$triangles$v2), x, y, barycentric = TRUE)
  ## the same point can be on either side of a shared edge only when it is on the edge
  expect_equal(a$triangle, b$triangle)
  expect_equal(a$b0, b$b1, tolerance = 1e-9)
})

test_that("quality measures a unit right triangle and a refined mesh", {
  tb <- list(vertices = data.frame(x = c(0, 1, 0), y = c(0, 0, 1)),
             triangles = data.frame(v0 = 1L, v1 = 2L, v2 = 3L))
  q <- lari_quality(tb)
  expect_equal(q$area, 0.5)
  expect_equal(q$min_angle, 45)
  expect_equal(q$max_angle, 90)
  expect_equal(q$shortest_edge, 1)
  expect_equal(q$longest_edge, sqrt(2))
  m <- nc_square(max_area = 0.02, min_angle = 25)
  q <- lari_quality(m)
  expect_equal(nrow(q), nrow(lari_triangles(m)))
  expect_gte(min(q$min_angle), 25 - 1e-6)
  expect_equal(sum(q$area), 1, tolerance = 1e-12)
  expect_equal(lari_quality(lari_tables(m)), q)
  ## a flat triangle has no angles
  flat <- list(vertices = data.frame(x = 0:2, y = 0:2), triangles = data.frame(v0 = 1L, v1 = 2L, v2 = 3L))
  expect_true(is.na(lari_quality(flat)$min_angle))
  expect_error(lari_quality(list()), "vertices")
})
