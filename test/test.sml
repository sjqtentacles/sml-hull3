structure Tests = struct open Harness structure H = Hull3

fun run () = let
  val () = section "cube convex hull"
  (* Cube has 8 vertices (±1 on each axis).
     Convex hull = the cube itself: 6 quad faces, each triangulated into 2 = 12 tris. *)
  val cubeMesh = Mesh.cube ()
  val tris = H.convexHull cubeMesh
  val () = checkInt "12 triangles from cube" (12, List.length tris)

  (* All vertex indices must be valid (0..7) *)
  val () = check "valid vertex indices"
             (List.all (fn (a,b,c) =>
               let val n = Array.length (#verts cubeMesh)
               in a >= 0 andalso a < n andalso
                  b >= 0 andalso b < n andalso
                  c >= 0 andalso c < n
               end) tris)

  (* All triangles should have 3 distinct vertices *)
  val () = check "no degenerate tris"
             (List.all (fn (a,b,c) => a <> b andalso b <> c andalso a <> c) tris)

  val () = section "pyramid convex hull"
  (* Pyramid: 4 base corners + 1 apex.  Hull has 4 lateral triangles + 1 quad base
     = 4 + 2 = 6 triangles when base is triangulated. *)
  val pyramidVerts = Array.fromList
    [ { x = ~1.0, y = ~1.0, z = 0.0 }
    , { x =  1.0, y = ~1.0, z = 0.0 }
    , { x =  1.0, y =  1.0, z = 0.0 }
    , { x = ~1.0, y =  1.0, z = 0.0 }
    , { x =  0.0, y =  0.0, z = 2.0 } ]
  val pyramidMesh = { verts = pyramidVerts, faces = [] }
  val pyramidTris = H.convexHull pyramidMesh
  val () = checkInt "6 triangles from pyramid" (6, List.length pyramidTris)
in Harness.run () end end
