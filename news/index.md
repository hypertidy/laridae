# Changelog

## laridae (development version)

- New
  [`lari_refine_surface()`](https://hypertidy.github.io/laridae/reference/lari_refine_surface.md)
  refines a mesh until it represents a surface (a vectorised function or
  a regular grid, with `NA` nodata) within a vertical tolerance,
  measuring the error at sample points with
  [`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md)
  and asking for smaller triangles where it is over with per-triangle
  `size`. It stops at the tolerance, at a `max_triangles` budget, after
  `max_iter` passes, or when the error stops falling, and returns the
  history of the passes.

- `lari_refine(size = )` also takes a numeric vector with one bound for
  each triangle of `lari_triangles(m, erase)` (`NA` is unbounded). The
  bound applies to the triangles that replace that triangle as it is
  refined, so a measure made on the current mesh (an error against a
  surface, say) can ask for a smaller area exactly where it is needed,
  without a sizing grid.

- New
  [`lari_locate()`](https://hypertidy.github.io/laridae/reference/lari_locate.md)
  finds the triangle that holds each point, with the barycentric weights
  of its corners, by CGAL’s point location on the live mesh (no tables
  are rebuilt). `triangle` is a row of the matching
  [`lari_triangles()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  and the weights interpolate any per-vertex value.

- New
  [`lari_quality()`](https://hypertidy.github.io/laridae/reference/lari_quality.md)
  returns per-triangle area, smallest and largest angle and shortest and
  longest edge, on request, for a mesh or for tables.

- New
  [`lari_buffers()`](https://hypertidy.github.io/laridae/reference/lari_buffers.md)
  flattens a mesh into the arrays graphics libraries take: interleaved
  `positions`, 0-based triangle `indices`, per-vertex `values`, and the
  `center` that was subtracted (single-precision friendly). Two new
  articles, “From laridae to the GPU” and “Why refine for drawing”, show
  it feeding deck.gl.

- [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)
  and
  [`lari_triangulate()`](https://hypertidy.github.io/laridae/reference/lari_triangulate.md)
  return `edge_sources` (mesh spec v0.2), and
  [`lari_edge_sources()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)
  returns it alone: one row per constraint edge and covering input
  segment (`edge`, `segment`, `forward`), from CGAL’s constraint
  contexts, so every coincident or collinear input is listed with its
  direction. `segments$segment` and `segments$count` are the lowest and
  the number of these rows.

- Meshed text:
  [`lari_text()`](https://hypertidy.github.io/laridae/reference/lari_text.md)
  shapes a string in any installed font and meshes its glyphs as
  polygons with holes;
  [`lari_text_outline()`](https://hypertidy.github.io/laridae/reference/lari_text_outline.md)
  returns the glyph rings (via ‘textshaping’ and ‘systemfonts’, both in
  Suggests) and
  [`lari_glyphs()`](https://hypertidy.github.io/laridae/reference/lari_glyphs.md)
  meshes rings from any source, including the output of the
  ‘string2path’ package. New article “Meshed text”.

## laridae 0.1.1

CRAN release: 2026-12-14

- Fixed a crash in refinement that CRAN’s valgrind checks found (test “a
  sharp corner on the hull does not cascade”), thanks to the CRAN team.
  Valgrind ignores the FPU rounding mode that CGAL’s filtered exact
  predicates rely on, so those predicates were not exact there, the
  triangulation became invalid and the mesher read through an unset face
  handle. laridae now builds CGAL with `CGAL_ALWAYS_ROUND_TO_NEAREST`,
  which keeps the predicates exact without changing the rounding mode,
  and the edge conformity test no longer reads a face handle that
  `is_edge()` did not set.

## laridae 0.1.0

CRAN release: 2026-12-12

- First CRAN release.
- Rebuilt from scratch on CGAL 6 (`Constrained_triangulation_plus_2`
  with exact predicates and `Delaunay_mesher_2`) behind a persistent
  cpp11 handle:
  [`lari_new()`](https://hypertidy.github.io/laridae/reference/lari_new.md),
  [`lari_add_points()`](https://hypertidy.github.io/laridae/reference/lari_add_points.md),
  [`lari_add_segments()`](https://hypertidy.github.io/laridae/reference/lari_add_points.md),
  [`lari_remove_points()`](https://hypertidy.github.io/laridae/reference/lari_add_points.md),
  [`lari_remove_segments()`](https://hypertidy.github.io/laridae/reference/lari_add_points.md),
  [`lari_refine()`](https://hypertidy.github.io/laridae/reference/lari_refine.md),
  [`lari_step()`](https://hypertidy.github.io/laridae/reference/lari_step.md),
  and the contract tables
  [`lari_vertices()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  [`lari_triangles()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  [`lari_segments()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  [`lari_depth()`](https://hypertidy.github.io/laridae/reference/lari_tables.md),
  [`lari_counts()`](https://hypertidy.github.io/laridae/reference/lari_counts.md).
- Sizing fields: `lari_refine(size = )` takes a function of position or
  a grid giving the local maximum triangle area. The default edge-length
  floor now accounts for the sizing field, so a `size` argument is
  honoured instead of being capped at the coarse input-edge scale when
  `min_edge_length` is left at its default.
- Hull-edge Steiner points created during refinement now get attributes
  interpolated along the nearest hull edge, rather than copied from the
  single nearest vertex (fixes attribute error at map scale).
- [`lari_triangles()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)
  (and
  [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md))
  gain a `depth_distinct` column: the constraint depth with a doubled
  boundary counted once, matching `cdtr`’s `depth_distinct`.
- [`lari_tables()`](https://hypertidy.github.io/laridae/reference/lari_tables.md)
  and
  [`lari_triangulate()`](https://hypertidy.github.io/laridae/reference/lari_triangulate.md)
  now return a one-row `report` with the backend, laridae and CGAL
  versions, the erase region, the edge floor, and the last refinement’s
  unrefined counts.
- Licence is now GPL (\>= 3), as required by CGAL’s Mesh_2.
- CGAL (\>= 6.0) and Boost headers are supplied by the CRAN packages
  `RcppCGAL` and `BH` via `LinkingTo`, so no system CGAL is required and
  the compiled code passes `R CMD check --as-cran`. For development, set
  `CGAL_INCLUDE_DIR` to build against stock CGAL headers instead (see
  README; that route is not CRAN-clean).
- Builds on macOS and Windows: CGAL 6’s
  `Constrained_triangulation_plus_2` includes
  `boost/stl_interfaces/iterator_interface.hpp`, which BH does not ship,
  so the three Boost.STLInterfaces headers it needs are vendored in
  `src/boost-extra` (Boost Software License). Linux only built before
  because the system Boost filled the gap. Windows also gets a
  `src/Makevars.win`.
- The previous Rcpp/cgalh code is preserved on the `legacy-rcpp` branch.
