(* demo.sml - convex hull of a mesh: face normals, Euler characteristic, and
   one level of subdivision. Deterministic: literal cube geometry only, and
   real output is fixed-precision with negative zero normalized. *)

structure M = Mesh
structure H = Hull3

fun r4 x = Real.fmt (StringCvt.FIX (SOME 4)) (if Real.== (x, 0.0) then 0.0 else x)
fun v3 (v : M.vertex) = "(" ^ r4 (#x v) ^ ", " ^ r4 (#y v) ^ ", " ^ r4 (#z v) ^ ")"

val () = print "Unit cube mesh:\n"
val cube = M.cube ()
val () = print ("  euler characteristic = " ^ Int.toString (M.euler cube) ^ "\n")
val faces = M.facesOf cube
val () = print ("  face count = " ^ Int.toString (List.length faces) ^ "\n")
val f0 = List.hd faces
val () = print ("  normal of first face = " ^ v3 (M.faceNormal cube f0) ^ "\n")

val () = print "\nOne level of subdivision:\n"
val sub = M.subdivide cube
val () = print ("  euler characteristic = " ^ Int.toString (M.euler sub) ^ "\n")
val () = print ("  face count = " ^ Int.toString (List.length (M.facesOf sub)) ^ "\n")

val () = print "\nConvex hull of the cube:\n"
val tris = H.convexHull cube
val () = print ("  triangle count = " ^ Int.toString (List.length tris) ^ "\n")
val (i, j, k) = List.hd tris
val () = print ("  first triangle = (" ^ Int.toString i ^ ", " ^ Int.toString j
                ^ ", " ^ Int.toString k ^ ")\n")
val () =
  print ("  all indices in range [0,8): "
         ^ Bool.toString (List.all (fn (a,b,c) =>
             a >= 0 andalso a < 8 andalso b >= 0 andalso b < 8
             andalso c >= 0 andalso c < 8) tris)
         ^ "\n")
