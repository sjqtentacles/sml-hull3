(* mesh.sig — half-edge mesh, normals, subdivision. *)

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
end
