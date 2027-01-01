(* halfedge.sig — a half-edge view of an oriented manifold Mesh.mesh.

   Half-edge h is the step from one corner of a face to the next. Half-edges
   are numbered face by face in the mesh's face order: face f with k corners
   owns k consecutive numbers starting at faceHalfEdge f, the i-th going from
   the face's i-th vertex to its (i + 1)-th. Everything is stored in int
   arrays built once by fromMesh; every query is constant time, or linear in
   the size of its answer.

   Every function raises Mesh.Mesh on a half-edge, face or vertex number that
   is out of range. *)

signature HALF_EDGE =
sig
  type t

  (* Raises Mesh.Mesh when the mesh is malformed (Mesh.check), an edge is on
     more than two faces, two neighbouring faces disagree in winding, or the
     faces around a vertex do not form a single fan. Linear time. *)
  val fromMesh : Mesh.mesh -> t
  (* The mesh back, with the same vertices, faces and order; fresh array. *)
  val toMesh : t -> Mesh.mesh

  val numVerts : t -> int
  val numFaces : t -> int
  val numHalfEdges : t -> int
  val numEdges : t -> int

  val next : t -> int -> int           (* the following half-edge of the face *)
  val prev : t -> int -> int
  val twin : t -> int -> int option    (* NONE on the boundary *)
  val origin : t -> int -> int         (* vertex the half-edge leaves *)
  val dest : t -> int -> int           (* vertex it arrives at *)
  val faceOf : t -> int -> int
  val isBoundary : t -> int -> bool    (* the half-edge has no twin *)
  (* The half-edge's own face and the face across it, if any. *)
  val edgeFaces : t -> int -> int * int option

  val faceHalfEdge : t -> int -> int   (* first half-edge of a face *)
  val faceDegree : t -> int -> int
  val position : t -> int -> Mesh.vertex

  (* The half-edges leaving a vertex, counter-clockwise for faces wound
     counter-clockwise; at a boundary vertex the walk starts at the boundary
     half-edge. Empty for a vertex on no face. *)
  val outgoing : t -> int -> int list
  (* One of them (the first of outgoing), NONE for a vertex on no face. *)
  val vertexHalfEdge : t -> int -> int option
  (* Neighbouring vertices in the same order; at a boundary vertex both
     boundary neighbours are included, first and last. *)
  val vertexRing : t -> int -> int list
  val vertexFaces : t -> int -> int list
  val valence : t -> int -> int        (* number of edges at the vertex *)
  val isBoundaryVertex : t -> int -> bool
end
