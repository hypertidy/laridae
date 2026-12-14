## lari_buffers(): flat, 0-based arrays for graphics libraries

square_mesh <- function(...) {
  lari_triangulate(c(0, 1, 1, 0), c(0, 0, 1, 1), s0 = 1:4, s1 = c(2:4, 1L), ...)
}

test_that("positions and indices are interleaved and 0-based", {
  r <- square_mesh(max_area = 0.1)
  b <- lari_buffers(r, center = FALSE)
  nv <- nrow(r$vertices)
  nt <- nrow(r$triangles)
  expect_equal(b$n_vertices, nv)
  expect_equal(b$n_triangles, nt)
  expect_length(b$positions, 3L * nv)
  expect_length(b$indices, 3L * nt)
  expect_type(b$indices, "integer")
  expect_equal(min(b$indices), 0L)
  expect_equal(max(b$indices), nv - 1L)
  p <- matrix(b$positions, ncol = 3L, byrow = TRUE)
  expect_equal(p[, 1], r$vertices$x)
  expect_equal(p[, 2], r$vertices$y)
  expect_true(all(p[, 3] == 0))
  ix <- matrix(b$indices, ncol = 3L, byrow = TRUE)
  expect_equal(ix[, 1] + 1L, r$triangles$v0)
  expect_equal(ix[, 3] + 1L, r$triangles$v2)
  ## the triangles are the same triangles
  expect_equal(p[ix[1, 1] + 1L, 1], r$vertices$x[r$triangles$v0[1]])
})

test_that("centring is by the bounding box and can be undone", {
  r <- lari_triangulate(c(1e6, 1e6 + 4, 1e6 + 4, 1e6), c(5e5, 5e5, 5e5 + 2, 5e5 + 2),
                        s0 = 1:4, s1 = c(2:4, 1L))
  b <- lari_buffers(r)
  expect_equal(b$center, c(1e6 + 2, 5e5 + 1))
  p <- matrix(b$positions, ncol = 3L, byrow = TRUE)
  expect_equal(range(p[, 1]), c(-2, 2))
  expect_equal(p[, 1] + b$center[1], r$vertices$x)
  expect_equal(lari_buffers(r, center = c(1e6, 5e5))$center, c(1e6, 5e5))
  expect_equal(lari_buffers(r, center = FALSE)$center, c(0, 0))
  expect_error(lari_buffers(r, center = 1:3), "center")
})

test_that("values and z take columns, functions and vectors", {
  r <- square_mesh(max_area = 0.1)
  nv <- nrow(r$vertices)
  b <- lari_buffers(r, values = function(x, y) x + y, center = FALSE)
  expect_named(b$values, "value")
  expect_equal(b$values$value, r$vertices$x + r$vertices$y)
  b <- lari_buffers(r, values = c("x", "y"))
  expect_named(b$values, c("x", "y"))
  b <- lari_buffers(r, values = list(a = seq_len(nv), b = "y", c = function(x, y) x * 2))
  expect_named(b$values, c("a", "b", "c"))
  b <- lari_buffers(r, z = function(x, y) x^2, center = FALSE)
  p <- matrix(b$positions, ncol = 3L, byrow = TRUE)
  expect_equal(p[, 3], r$vertices$x^2)
  expect_equal(lari_buffers(r)$values, list())
  expect_error(lari_buffers(r, values = "nope"), "no column")
  expect_error(lari_buffers(r, values = 1:2), "one numeric value per vertex")
  expect_error(lari_buffers(r, values = list(1:nv)), "named")
})

test_that("digits rounds positions", {
  r <- square_mesh(max_area = 0.1)
  b <- lari_buffers(r, digits = 1)
  expect_equal(b$positions, round(b$positions, 1))
})

test_that("it works on glyph meshes and rejects other input", {
  d <- data.frame(x = c(0, 1, 1, 0, 0.3, 0.3, 0.7, 0.7),
                  y = c(0, 0, 1, 1, 0.3, 0.7, 0.7, 0.3), glyph = 1L, ring = rep(1:2, each = 4))
  r <- lari_glyphs(d, max_area = 0.05)
  b <- lari_buffers(r)
  expect_equal(b$n_triangles, nrow(r$triangles))
  expect_equal(max(b$indices), nrow(r$vertices) - 1L)
  expect_error(lari_buffers(list()), "vertices")
  bad <- r
  bad$triangles$v0[1] <- nrow(r$vertices) + 1L
  expect_error(lari_buffers(bad), "outside")
})
