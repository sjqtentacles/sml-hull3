# sml-hull3

[![CI](https://github.com/sjqtentacles/sml-hull3/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-hull3/actions/workflows/ci.yml)

3D convex hull computation for Standard ML. Produces a triangulated hull mesh
from an arbitrary set of 3D vertices.

## Algorithm

Uses **brute-force plane enumeration** with fan triangulation:

1. For every triple of vertices (i, j, k), compute the face normal and check
   whether all remaining vertices lie on one side of the plane (within a
   tolerance).
2. Triples that lie on a hull plane already found are skipped.
3. Each hull face's coplanar vertices are sorted by angle around the face
   centre, reduced to the corners of the face (points inside it or along an
   edge are dropped), and fan-triangulated.

Tolerances scale with the model: points within 1e-7 of the bounding-box
diagonal from a plane count as on it. Of coincident vertices only the lowest
index is used.

The result is checked against the exact hull of the same vertices (integer
arithmetic, no tolerance). If points close to the tolerance leave a gap, an
overlap or a missing corner, the exact hull is returned instead, so the result
is always a closed surface. It may then have extra, very thin or nearly
coplanar triangles.

Time complexity: O(n³) vertex triples × O(n) halfspace checks = O(n⁴).
Suitable for meshes with up to ~50 vertices; use an incremental or
divide-and-conquer algorithm for larger inputs.

## API sketch

```sml
(* 3D convex hull of a built-in cube mesh *)
val m : Mesh.mesh = Mesh.cube ()
val tris : Hull3.tri list = Hull3.convexHull m
val () = assert (List.length tris = 12)    (* 6 quads × 2 triangles each *)

(* Each tri is a triple of vertex indices into m.verts *)
val (i, j, k) = List.hd tris
```

## Types

```sml
type tri = int * int * int   (* indices into Mesh.mesh.verts *)
```

## Example

`make example` builds and runs [`examples/demo.sml`](examples/demo.sml), which
computes the Euler characteristic and a face normal of a unit cube, subdivides
it once, and triangulates its convex hull (output is byte-identical under
MLton and Poly/ML):

```
Unit cube mesh:
  euler characteristic = 2
  face count = 6
  normal of first face = (0.0000, 0.0000, ~1.0000)

One level of subdivision:
  euler characteristic = 2
  face count = 24

Convex hull of the cube:
  triangle count = 12
  first triangle = (7, 4, 5)
  all indices in range [0,8): true
```

## Known limitations

- **O(n⁴) complexity**: only practical for small meshes (< ~50 vertices).
  For larger point clouds, use a divide-and-conquer or Quickhull algorithm.
- **Fixed relative tolerance**: features smaller than about 1e-7 of the
  bounding-box diagonal are normally flattened, and vertices that miss their
  common plane by about that much may or may not get triangles of their own.
- **Triangulation only**: output is always a triangle list; quads and n-gon
  faces are fan-triangulated from one of their corners.
- Requires input vertices to not all be coplanar; a degenerate (flat) point
  set produces an empty triangle list.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-hull3
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-hull3/hull3.mlb
```

## Building and testing

```sh
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make clean
```

## Project layout

```
sml.pkg
Makefile
lib/github.com/sjqtentacles/sml-hull3/
  hull3.sig     HULL3 signature
  hull3.sml     brute-force O(n^4) convex hull + fan triangulation
  hull3.mlb
test/
  test.sml      cube, pyramid, coplanar, duplicate, thin and flat input tests
```

## License

MIT. See [LICENSE](LICENSE).
