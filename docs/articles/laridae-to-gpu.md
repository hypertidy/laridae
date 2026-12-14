# From laridae to the GPU

This article is for people who draw things with WebGL libraries such as
[deck.gl](https://deck.gl) and [luma.gl](https://luma.gl), and who have
met R because somebody handed them a mesh, or because the thing they
want to draw (a polygon with holes, a coverage, a surface) needs a
better triangulation than the browser makes. It shows how a mesh made by
laridae ends up in a deck.gl layer, in about twenty lines.

A mesh, to a GPU, is two typed arrays: a buffer of vertex positions and
a buffer of triangle indices. laridae produces exactly that, with a bit
of care about the layout. It is an R package, so the meshing happens in
R, and the arrays travel as JSON, Arrow, or a file.

## What laridae gives you

laridae triangulates a *planar straight-line graph*: points plus
constraint segments that the triangles must follow. Polygon rings are
just closed chains of segments, so a polygon with holes, a set of
counties, or a glyph outline is all the same kind of input. It uses
CGAL’s constrained Delaunay triangulation and, optionally, Delaunay
refinement: it adds points inside the polygons until every triangle
satisfies a minimum angle and a maximum area, which may vary with
position. Every triangle comes out with a `depth` (how many rings you
cross to reach it from outside), so holes are removed properly whatever
the winding order of the rings.

The tables come out as `vertices` (`x`, `y`) and `triangles` (`v0`,
`v1`, `v2`, row numbers into `vertices`).
[`lari_buffers()`](https://hypertidy.github.io/laridae/reference/lari_buffers.md)
turns them into the flat arrays.

## Why not let deck.gl triangulate?

`SolidPolygonLayer` takes polygons, not triangles. It tessellates in the
browser, every time the data changes, and it does that with the vertices
you gave it: the triangles it returns have no points other than the ring
vertices. That is the right trade for drawing flat-coloured shapes
quickly. It is the wrong one when you want

- a **per-vertex value** (a field, a depth, a temperature) shaded
  smoothly across the shape, because a triangle with three vertices on
  the boundary can only blend those three values; or
- **triangles of a known quality** (no slivers, bounded size) because
  you will compute on the mesh as well as draw it; or
- a **conforming mesh across neighbouring shapes**, so adjacent polygons
  share their boundary vertices and nothing cracks.

For those, the triangles are made up front and handed to a layer that
draws meshes. In deck.gl that is `SimpleMeshLayer`, which takes
`positions`, optional per-vertex `colors`, and `indices`.

## North Carolina

The counties in the sf package’s `nc` dataset, projected to metres (a
state plane CRS), so that the coordinates are plain numbers on a flat
plane.

``` r

library(laridae)
nc <- sf::st_transform(sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE), 32119)

## every ring of every county: x, y, glyph (the feature) and ring (a ring id)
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
```

[`lari_glyphs()`](https://hypertidy.github.io/laridae/reference/lari_glyphs.md)
meshes rings from any source. The name comes from the text meshing it
was written for (see [Meshed
text](https://hypertidy.github.io/laridae/articles/meshed-text.md)), but
all it needs is the rings. With `merge = TRUE` all counties go into one
mesh, so neighbouring counties share their boundary vertices, and
`erase = "outer"` keeps everything inside the state.

``` r

r <- lari_glyphs(d, merge = TRUE, erase = "outer", max_area = 4e8, min_angle = 25)
c(triangles = nrow(r$triangles), vertices = nrow(r$vertices))
#> triangles  vertices 
#>      6617      3643
```

(Without `merge`, each county is meshed on its own. The refinement then
puts different points along a shared border on each side (T-junctions),
which shows as small gaps or steps in colour when a field is drawn with
a smooth gradient. That is fine for flat colours and wrong for a field.)

## The buffers

``` r

ctr <- c(mean(range(d$x)), mean(range(d$y)))
field <- function(x, y) {
  u <- (x - ctr[1]) / 3e5; v <- (y - ctr[2]) / 1.5e5
  sin(3 * u) * cos(4 * v) + 0.5 * exp(-((u - .4)^2 + (v + .3)^2) * 8)
}
b <- lari_buffers(r, values = field, digits = 1)
str(b)
#> List of 6
#>  $ positions  : num [1:10929] -139830 111885 0 -145840 116271 ...
#>  $ indices    : int [1:19851] 1712 1989 3633 2084 2743 2999 1877 1627 2590 2133 ...
#>  $ values     :List of 1
#>   ..$ value: num [1:3643] 0.973 0.993 0.995 0.986 0.946 ...
#>  $ center     : num [1:2] 527174 166498
#>  $ n_vertices : int 3643
#>  $ n_triangles: int 6617
```

- `positions` has x, y and z interleaved for every vertex, ready for a
  `Float32Array`. The z values are all zero, because the mesh is flat;
  give `z =` a column or a function to lift it.
- `indices` is 0-based and interleaved, three per triangle, which is
  what an index buffer wants. In the tables `v0`, `v1` and `v2` are R’s
  1-based row numbers.
- `values` holds one number per vertex for anything you asked for. Here
  it is a made-up smooth function; in real use it is a column of your
  own.
- `center` is the offset that was subtracted. By default the middle of
  the bounding box becomes the origin. This matters more than it looks:
  a GPU works in single precision, with about seven significant digits,
  and coordinates in projected metres are in the hundreds of thousands.
  Without centring you lose centimetres, and for a larger area, metres,
  which shows as jittering vertices. Keep `center` (it is the
  translation back to the real coordinates) and apply it to the layer.

To hand the arrays over as JSON:

``` r

writeLines(jsonlite::toJSON(b, auto_unbox = TRUE, digits = 4), "mesh.json")
```

The output has the same names as the table above, so on the JavaScript
side `m.positions`, `m.indices`, `m.values.value` and `m.center` are all
there.

## In deck.gl

The one thing to do is wrap the arrays in the shape `SimpleMeshLayer`
expects, with per-vertex colours worked out from the values.

``` js
// m is the parsed JSON; ramp(t) maps [0, 1] to [r, g, b] in [0, 1]
function toMesh(m, vmin, vmax) {
  const v = m.values.value, colors = new Float32Array(v.length * 3);
  v.forEach((x, i) => colors.set(ramp((x - vmin) / (vmax - vmin)), i * 3));
  return {
    attributes: {
      positions: {size: 3, value: new Float32Array(m.positions)},
      colors:    {size: 3, value: colors}
    },
    indices: {size: 1, value: new Uint32Array(m.indices)}
  };
}

new deck.Deck({
  views: new deck.OrthographicView({flipY: false}),
  initialViewState: {target: [0, 0, 0], zoom: -10},
  controller: true,
  layers: [new deck.SimpleMeshLayer({
    id: 'mesh',
    data: [{position: [0, 0, 0]}],            // one instance: the whole mesh
    mesh: toMesh(m, -1.6, 1.6),
    coordinateSystem: deck.COORDINATE_SYSTEM.CARTESIAN,
    getPosition: d => d.position,
    getColor: [255, 255, 255],                // leave the vertex colours alone
    material: false                           // no lighting for a flat map
  })]
});
```

Three things in there are worth knowing about `SimpleMeshLayer`:

- The mesh is drawn once per element of `data`; one element is one copy
  of the whole mesh. The `position` of that element is where the origin
  of the mesh goes, so `center` is what you would put there to restore
  the original position (the demo uses the origin).
- Vertex colours are multiplied by `getColor`, so use white to keep
  them.
- Indices are read from the `indices` field of the object, next to
  `attributes`, and have to be unsigned (`Uint32Array`).

Here are the arrays above on a page. The left mesh is the one earcut
makes (see the next article), the right two are laridae’s, without and
with refinement. The views are linked, so they pan and zoom together.

The demo needs WebGL2 and loads deck.gl from a CDN. The page and the
`nc.json` it reads are in the [`deck-demo` directory of the
site](https://hypertidy.github.io/laridae/deck-demo/index.md); the
script that makes them is `dev/deck-demo/build.R` in the repository.

## Notes

- **Where the mesh sits.** The example is in a projected plane with an
  orthographic view, which is the simplest case: the numbers in the
  buffers are the numbers on screen. Placing a mesh on a map (longitude
  and latitude, a globe view) needs a coordinate system decision first,
  and is a topic of its own.
- **Depth.** In a merged mesh of touching shapes `depth` counts the
  constraint crossings from outside and is not a useful label: a
  boundary shared by two counties counts for both. To tell counties
  apart, locate each triangle (its centroid) in the polygons, or mesh
  each county separately if you do not need conformity.
- **Updating.** The mesh is a snapshot. Because the vertices of a
  laridae handle keep their ids as points are added and removed, an edit
  followed by a refinement only changes the neighbourhood of the edit,
  and in principle only that part of a buffer needs to be uploaded
  again. That is for another article.
