(* mesh.sig — indexed face-list polygon mesh: construction, topology and
   geometry queries, primitives, editing, linear and Catmull-Clark subdivision.

   A mesh is a vertex array plus a list of faces; a face is a list of vertex
   indices in winding order. Connectivity (edges, boundaries, components) is
   derived from the face list on demand. For stored adjacency see HalfEdge. *)

signature MESH =
sig
  type vertex = { x : real, y : real, z : real }
  type face
  type mesh = { verts : vertex array, faces : face list }

  val cube : unit -> mesh
  val euler : mesh -> int
  val facesOf : mesh -> face list
  val faceNormal : mesh -> face -> vertex
  val subdivide : mesh -> mesh

  (* ---- construction and inspection ---------------------------------- *)

  (* Raised on a malformed argument. Every function below that takes a mesh
     runs check on it first, except
       - numVerts, numFaces, centroid and bbox, which do not look at the
         indices in the faces and so accept a malformed mesh;
       - faceCentroid, faceArea and windingNormal, which check only the face
         they are given.
     The five functions above are unchanged and never raise it. *)
  exception Mesh of string

  (* A face from its vertex indices, in winding order. Raises Mesh when there
     are fewer than 3 indices, an index is negative, or one occurs twice. *)
  val makeFace : int list -> face
  val faceVertices : face -> int list
  val faceDegree : face -> int

  (* fromFaces (vertices, faces) builds a mesh and checks it (see check). *)
  val fromFaces : vertex list * int list list -> mesh

  (* A mesh is well formed when every face has at least 3 indices, all within
     0 .. numVerts - 1, and none repeated within the face. check raises Mesh
     naming the first offending face otherwise. Linear time. *)
  val check : mesh -> unit
  val numVerts : mesh -> int
  val numFaces : mesh -> int

  (* ---- primitives (all closed ones wound counter-clockwise seen from
          outside) ------------------------------------------------------ *)

  val tetrahedron : unit -> mesh   (* 4 of the cube's corners, radius sqrt 3 *)
  val octahedron : unit -> mesh    (* the 6 unit axis points, radius 1 *)
  val icosahedron : unit -> mesh   (* edge length 2 *)
  val dodecahedron : unit -> mesh  (* includes the cube's corners, radius sqrt 3 *)
  (* grid (nx, ny): an open plane of nx by ny unit quads in z = 0, normal +z;
     vertex (i, j) has index j * (nx + 1) + i. Raises Mesh unless both >= 1, or
     when there would be more than 2^30 - 1 vertices; below that the cost is
     time and memory in proportion to nx * ny, with no further guard. *)
  val grid : int * int -> mesh
  (* A torus around the z axis with `major` segments around the axis and
     `minor` around the tube; vertex (i, j) has index i * minor + j. Raises
     Mesh unless both counts are >= 3, or when there would be more than
     2^30 - 1 vertices; time and memory are in proportion to major * minor. *)
  val torus : { major : int, minor : int, R : real, r : real } -> mesh

  (* ---- topology (each checks the mesh first; linear time) ------------- *)

  (* Undirected edges as (smaller index, larger index), sorted. *)
  val edges : mesh -> (int * int) list
  val numEdges : mesh -> int
  (* V - E + F like euler, but in linear time; raises Mesh on a malformed mesh
     where euler does not. *)
  val eulerCharacteristic : mesh -> int
  (* Each edge with the number of faces on it, in the order of edges. *)
  val edgeFaceCounts : mesh -> ((int * int) * int) list
  (* Every edge is on exactly two faces. *)
  val isClosed : mesh -> bool
  (* Every edge is on one or two faces and the faces around every vertex form
     a single fan. Vertices used by no face are ignored. *)
  val isManifold : mesh -> bool
  (* No directed edge occurs twice, so neighbouring faces agree in winding. *)
  val isOriented : mesh -> bool
  (* The boundary (edges on exactly one face) as closed loops of vertex
     indices. A loop starts at the origin of its first boundary half-edge in
     face order and runs in that face's winding direction; loops are listed in
     that order too. Raises Mesh when some vertex is on other than two boundary
     edges. *)
  val boundaryLoops : mesh -> int list list
  (* Connected components of the faces (joined through shared vertices);
     vertices used by no face are not counted. *)
  val components : mesh -> int
  (* Genus of a closed, manifold, orientable mesh, summed over its components
     (from V - E + F = 2c - 2g); NONE for any other mesh. *)
  val genus : mesh -> int option
  (* Reverse every face's winding, keeping its first vertex; fresh array. *)
  val flip : mesh -> mesh
  (* Re-wind faces so neighbours agree: in each component the lowest-numbered
     face keeps its winding. NONE when that is impossible (a Mobius strip) or
     an edge is on more than two faces. Does not decide inside from outside. *)
  val orient : mesh -> mesh option

  (* ---- geometry ------------------------------------------------------ *)

  (* These three take any face whose indices fit the mesh; Mesh otherwise. *)
  val faceCentroid : mesh -> face -> vertex   (* mean of the face's corners *)
  (* Half the length of the face's Newell vector: the area of a planar face,
     convex or not. That length is found by squaring, so edges longer than
     about 1e75 can overflow to an infinite area, and edges shorter than about
     1e~75 lose precision and then give 0.0. area, windingNormal and
     vertexNormals have the same range. *)
  val faceArea : mesh -> face -> real
  (* Unit normal by the right-hand rule from the face's own winding; never
     flipped (unlike faceNormal). The zero vector when the face has no area,
     or when its area underflows to zero or overflows (see faceArea). *)
  val windingNormal : mesh -> face -> vertex
  val area : mesh -> real
  (* Divergence theorem over fan triangles: the enclosed volume of a closed
     mesh wound outward, its negative when wound inward. *)
  val signedVolume : mesh -> real
  (* Mean of all vertices (the point faceNormal orients against). Raises Mesh
     on a mesh with no vertices. *)
  val centroid : mesh -> vertex
  (* Centre of mass of the solid enclosed by a closed mesh; NONE when the
     signed volume is zero or not finite. *)
  val volumeCentroid : mesh -> vertex option
  (* NONE when there are no vertices. NaN coordinates are skipped unless an axis
     has nothing else; of 0.0 and ~0.0 the one met first is returned. *)
  val bbox : mesh -> { min : vertex, max : vertex } option
  (* Per vertex, the unit sum of the area-weighted winding normals of its
     faces; the zero vector for a vertex on no face. *)
  val vertexNormals : mesh -> vertex array

  (* ---- editing (results never share an array with the argument) ------- *)

  val mapVerts : (vertex -> vertex) -> mesh -> mesh
  val translate : vertex -> mesh -> mesh
  (* Per-axis factors; an odd number of negative factors mirrors the mesh, so
     outward windings become inward. *)
  val scale : vertex -> mesh -> mesh
  (* Both meshes side by side; the second one's indices are offset. *)
  val merge : mesh * mesh -> mesh
  (* Drop vertices used by no face and renumber, keeping their order. *)
  val compact : mesh -> mesh
  (* weld tol m: going up the indices, a vertex within distance tol of an
     earlier kept vertex is replaced by the lowest-numbered such vertex.
     Faces are renumbered, repeated neighbours in a face collapse, and a face
     left with fewer than 3 corners or visiting a vertex twice is dropped.
     tol = 0.0 welds exactly equal positions. A vertex with a NaN or infinite
     coordinate is never welded, not even to an equal one. Raises Mesh when
     tol is negative or not finite. O(V log V). *)
  val weld : real -> mesh -> mesh
  (* Fan triangulation from each face's first vertex (for convex faces). *)
  val triangulate : mesh -> mesh
  val triangles : mesh -> (int * int * int) list

  (* ---- subdivision ---------------------------------------------------- *)

  (* subdivideN n m = subdivide applied n times, with the same vertex
     numbering, faces and coordinates, in linear time per level. Raises Mesh
     when n < 0 or the mesh is malformed, or when the result would have more
     than 2^30 - 1 half-edges (face corners). Every level multiplies faces,
     time and memory by about 4, and below that limit nothing stops a level
     count that does not fit in memory. catmullClarkN has the same limit. *)
  val subdivideN : int -> mesh -> mesh
  (* One level of Catmull-Clark subdivision (Catmull and Clark 1978) with the
     usual boundary rules. Connectivity and vertex numbering are those of
     subdivide: old vertices, then one point per edge, then one per face.
     Raises Mesh when an edge is on more than two faces. *)
  val catmullClark : mesh -> mesh
  val catmullClarkN : int -> mesh -> mesh
end
