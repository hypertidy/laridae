## lari_refine_surface()

unit_square <- function() lari_new(c(0, 1, 1, 0), c(0, 0, 1, 1), 1:4, c(2:4, 1L))

test_that("a plane is represented exactly, with no refinement", {
  m <- unit_square()
  n0 <- nrow(lari_triangles(m))
  h <- lari_refine_surface(m, function(x, y) 3 * x - 2 * y + 1, tol = 1e-6)
  expect_equal(attr(h, "stop"), "tolerance")
  expect_equal(nrow(h), 1L)
  expect_lt(h$max_error, 1e-9)
  expect_equal(nrow(lari_triangles(m)), n0)
})

test_that("a function surface is refined until the tolerance is met", {
  m <- unit_square()
  bump <- function(x, y) exp(-((x - 0.3)^2 + (y - 0.6)^2) * 30)
  h <- lari_refine_surface(m, bump, tol = 0.02)
  expect_equal(attr(h, "stop"), "tolerance")
  expect_lte(tail(h$max_error, 1), 0.02)
  expect_gt(tail(h$triangles, 1), h$triangles[1])
  expect_named(h, c("iteration", "triangles", "max_error", "rms_error", "seconds"))
  ## the error falls
  expect_lt(tail(h$max_error, 1), h$max_error[1])
  ## an angle bound is honoured
  m2 <- unit_square()
  lari_refine_surface(m2, bump, tol = 0.02, min_angle = 25)
  expect_gte(min(lari_quality(m2)$min_angle), 25 - 1e-6)
})

volcano_grid <- function() {
  list(x = seq(5, by = 10, length.out = nrow(volcano)),
       y = seq(5, by = 10, length.out = ncol(volcano)), z = volcano)
}
volcano_mesh <- function() lari_new(c(0, 870, 870, 0), c(0, 0, 610, 610), 1:4, c(2:4, 1L))

test_that("a grid surface is measured at its nodes and the tolerance is met", {
  g <- volcano_grid()
  m <- volcano_mesh()
  h <- lari_refine_surface(m, g, tol = 5, min_angle = 20)
  expect_equal(attr(h, "stop"), "tolerance")
  expect_lte(tail(h$max_error, 1), 5)
  ## check independently: every node is in the mesh and within the tolerance
  tb <- lari_tables(m)
  bilinear <- function(x, y) {
    fx <- pmin(pmax((x - 5) / 10, 0), nrow(volcano) - 1 - 1e-9); fy <- pmin(pmax((y - 5) / 10, 0), ncol(volcano) - 1 - 1e-9)
    i <- floor(fx) + 1; j <- floor(fy) + 1; u <- fx - (i - 1); v <- fy - (j - 1)
    volcano[cbind(i, j)] * (1 - u) * (1 - v) + volcano[cbind(i + 1, j)] * u * (1 - v) +
      volcano[cbind(i, j + 1)] * (1 - u) * v + volcano[cbind(i + 1, j + 1)] * u * v
  }
  zv <- bilinear(tb$vertices$x, tb$vertices$y)
  nodes <- expand.grid(x = g$x, y = g$y)
  loc <- lari_locate(m, nodes$x, nodes$y)
  expect_false(anyNA(loc$triangle))
  Tr <- tb$triangles[loc$triangle, ]
  zi <- loc$b0 * zv[Tr$v0] + loc$b1 * zv[Tr$v1] + loc$b2 * zv[Tr$v2]
  expect_lte(max(abs(zi - as.vector(volcano))), 5 + 1e-9)
})

test_that("nodata is not measured", {
  g <- volcano_grid()
  far <- outer(g$x, g$y, function(x, y) (x - 435)^2 + (y - 305)^2) > 250^2
  g$z[far] <- NA
  m <- volcano_mesh()
  h <- lari_refine_surface(m, g, tol = 5)
  expect_false(anyNA(h$max_error))
  expect_equal(attr(h, "stop"), "tolerance")
})

test_that("max_triangles stops refinement near the budget", {
  m <- volcano_mesh()
  h <- lari_refine_surface(m, volcano_grid(), tol = 0.5, max_triangles = 500)
  expect_equal(attr(h, "stop"), "max_triangles")
  n <- nrow(lari_triangles(m))
  expect_gte(n, 500)
  expect_lt(n, 700)
})

test_that("an unreachable tolerance stalls instead of running on", {
  set.seed(1)
  g <- volcano_grid()
  g$z <- g$z + matrix(rnorm(length(g$z), sd = 2), nrow(g$z))
  m <- volcano_mesh()
  h <- lari_refine_surface(m, g, tol = 0.5, min_edge_length = 5, max_iter = 30)
  expect_true(attr(h, "stop") %in% c("stalled", "max_iter"))
  expect_lt(nrow(h), 30)
})

test_that("bad input is refused", {
  m <- unit_square()
  f <- function(x, y) x
  expect_error(lari_refine_surface(m, f, tol = 0), "positive")
  expect_error(lari_refine_surface(m, f, tol = 1, max_triangles = 0), "max_triangles")
  expect_error(lari_refine_surface(m, f, tol = 1, margin = 2), "margin")
  expect_error(lari_refine_surface(m, function(x, y) 1, tol = 1), "vectorised")
  expect_error(lari_refine_surface(m, list(x = 1:3), tol = 1), "grid")
  expect_error(lari_refine_surface(m, list(x = c(0, 1, 3), y = 0:2, z = matrix(0, 3, 3)), tol = 1),
               "evenly spaced")
  expect_error(lari_refine_surface(m, list(x = 0:2, y = 0:2, z = matrix(0, 2, 3)), tol = 1),
               "length\\(x\\) by length\\(y\\)")
})
