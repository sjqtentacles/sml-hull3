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

  (* A correct hull uses each edge once in each direction, and its area and
     volume (from vertex 0) are the solid's own.  Returns the triangles. *)
  fun checkSurface name (verts : Mesh.vertex list) (tol, area, volume) =
    let
      val m : Mesh.mesh = { verts = Array.fromList verts, faces = [] }
      val ts = H.convexHull m
      fun p i = let val {x, y, z} = Array.sub (#verts m, i) in (x, y, z) end
      fun sub (i, j) =
        let val (a,b,c) = p i val (d,e,f) = p j in (a-d, b-e, c-f) end
      fun cross ((a,b,c), (d,e,f)) =
        (b*f - c*e, c*d - a*f, a*e - b*d) : real * real * real
      fun dot ((a,b,c), (d,e,f)) = a*d + b*e + c*f : real
      fun triArea (i,j,k) =
        let val c = cross (sub (j, i), sub (k, i))
        in Math.sqrt (dot (c, c)) / 2.0 end
      fun triVol (i,j,k) = dot (sub (i, 0), cross (sub (j, 0), sub (k, 0))) / 6.0
      fun total f = List.foldl (fn (t, s) => f t + s) 0.0 ts
      val edges =
        List.concat (List.map (fn (a,b,c) => [(a,b), (b,c), (c,a)]) ts)
      fun once e = List.length (List.filter (fn e' => e' = e) edges) = 1
      fun near (x, y) = Real.abs (x - y) <= tol * y
    in
      check (name ^ ": closed surface")
        (List.all (fn (a, b) => once (a, b) andalso once (b, a)) edges);
      check (name ^ ": area") (near (total triArea, area));
      check (name ^ ": outward volume") (near (total triVol, volume));
      ts
    end

  (* A box has 12 triangles. *)
  fun checkHull name verts (count, area, volume) =
    checkInt (name ^ ": triangles")
      (count, List.length (checkSurface name verts (1E~6, area, volume)))

  fun vec (x, y, z) : Mesh.vertex = { x = x, y = y, z = z }
  fun box (a, b, c) =
    List.map (fn {x, y, z} => vec (a*x, b*y, c*z))
      (Array.foldr (op ::) [] (#verts (Mesh.cube ())))
  val cube = box (1.0, 1.0, 1.0)
  (* rotation by the 3-4-5 angle about z then x *)
  fun turn ({x, y, z} : Mesh.vertex) =
    let val (x, y) = (0.6*x - 0.8*y, 0.8*x + 0.6*y)
    in vec (x, 0.6*y - 0.8*z, 0.8*y + 0.6*z) end
  fun shift d ({x, y, z} : Mesh.vertex) = vec (x+d, y+d, z+d)
  val subdivided =
    Array.foldr (op ::) [] (#verts (Mesh.subdivide (Mesh.cube ())))

  val () = section "points that are not corners"
  val () = checkHull "face centre" (cube @ [vec (0.0, 0.0, 1.0)]) (12, 24.0, 8.0)
  val () = checkHull "edge midpoint" (cube @ [vec (0.0, ~1.0, 1.0)])
             (12, 24.0, 8.0)
  val () = checkHull "interior point" (cube @ [vec (0.1, 0.2, 0.3)])
             (12, 24.0, 8.0)
  val () = checkHull "subdivided cube" subdivided (12, 24.0, 8.0)
  val () = checkHull "rotated subdivided cube" (List.map turn subdivided)
             (12, 24.0, 8.0)

  (* Vertices moved by up to [2 * d] in each direction, which is about the
     plane tolerance (1e-7 of the diagonal, 3.5E~7 here). *)
  val () = section "points almost on a face"
  fun nudge d (i, {x, y, z} : Mesh.vertex) =
    let fun off k = d * real ((i * k + i * i) mod 5 - 2)
    in vec (x + off 3, y + off 7, z + off 11) end
  fun nudged d vs = ListPair.map (nudge d) (List.tabulate (List.length vs, fn i => i), vs)
  val () =
    List.app (fn k =>
      ignore (checkSurface ("nudged by " ^ Int.toString k ^ "e-7")
                (nudged (real k * 1E~7) subdivided) (1E~5, 24.0, 8.0)))
      [1, 2, 3, 4, 5, 8, 20]

  val () = section "scale"
  val () = checkHull "tiny cube" (box (0.0004, 0.0004, 0.0004))
             (12, 3.84E~6, 5.12E~10)
  val () = checkHull "large cube" (box (1E6, 1E6, 1E6)) (12, 2.4E13, 8E18)
  val () = checkHull "thin plate" (box (1.0, 1.0, 0.00004))
             (12, 8.00064, 3.2E~4)
  val () = checkHull "needle" (box (10.0, 1E~4, 1E~4)) (12, 0.01600008, 8E~7)
  val () = checkHull "far from the origin"
             (List.map (shift 1E6 o turn) cube) (12, 24.0, 8.0)

  val () = section "coincident points"
  val () = checkHull "vertex 0 twice" (cube @ [vec (~1.0, ~1.0, ~1.0)])
             (12, 24.0, 8.0)
  val () = check "the later copy is unused"
             (List.all (fn (a,b,c) => a < 8 andalso b < 8 andalso c < 8)
                (H.convexHull { verts = Array.fromList (cube @ cube),
                                faces = [] }))

  val () = section "flat input"
  fun checkFlat name verts =
    checkInt (name ^ ": empty")
      (0, List.length (H.convexHull { verts = Array.fromList verts, faces = [] }))
  val () = checkFlat "square, crossed order"
             (List.map vec [(0.0,0.0,0.0), (1.0,1.0,0.0), (1.0,0.0,0.0), (0.0,1.0,0.0)])
  val () = checkFlat "square, ring order"
             (List.map vec [(0.0,0.0,0.0), (1.0,0.0,0.0), (1.0,1.0,0.0), (0.0,1.0,0.0)])
  val () = checkFlat "rotated grid"
             (List.concat (List.tabulate (3, fn i => List.tabulate (3, fn j =>
                turn (vec (real i, real j, 0.0))))))
  val () = checkFlat "line"
             (List.tabulate (5, fn i => vec (real i * 0.1, real i * 0.3, real i * 0.7)))
  val () = checkFlat "one point" [vec (1.0, 2.0, 3.0)]
  val () = checkFlat "no points" []
  val nan = 0.0 / 0.0
  val () = check "a coordinate that is not a number does not raise"
             ((ignore (H.convexHull { verts = Array.fromList
                         (cube @ [vec (nan, 0.0, 0.0)]), faces = [] }); true)
              handle _ => false)
in Harness.run () end end
