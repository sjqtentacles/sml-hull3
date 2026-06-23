structure Hull3 :> HULL3 =
struct
  type tri = int * int * int

  fun vx ({x, ...} : Mesh.vertex) = x
  fun vy ({y, ...} : Mesh.vertex) = y
  fun vz ({z, ...} : Mesh.vertex) = z

  fun cross3 (ax,ay,az) (bx,by,bz) =
    (ay*bz - az*by, az*bx - ax*bz, ax*by - ay*bx)

  fun dot3 (ax,ay,az) (bx,by,bz) = ax*bx + ay*by + az*bz

  fun sub3 (ax,ay,az) (bx,by,bz) = (ax-bx, ay-by, az-bz)

  fun len3 (ax,ay,az) = Math.sqrt (ax*ax + ay*ay + az*az)

  fun norm3 v =
    let val l = len3 v
    in if l < 1E~10 then (0.0,0.0,0.0)
       else let val (a,b,c) = v in (a/l, b/l, c/l) end
    end

  val eps = 1E~6

  (* Insertion sort on real keys *)
  fun insSort key [] = []
    | insSort key (x :: xs) =
        let
          val kx = key x
          fun ins [] = [x]
            | ins (y :: ys) = if kx <= key y then x :: y :: ys else y :: ins ys
        in ins (insSort key xs) end

  fun convexHull (mesh : Mesh.mesh) =
    let
      val { verts, ... } = mesh
      val n = Array.length verts

      fun pt i =
        let val v = Array.sub (verts, i) in (vx v, vy v, vz v) end

      (* Centroid of all vertices *)
      val cen =
        let
          val s = Array.foldl (fn (v,(ax,ay,az)) => (ax+vx v, ay+vy v, az+vz v))
                    (0.0,0.0,0.0) verts
          val fn' = real n
        in (#1 s / fn', #2 s / fn', #3 s / fn') end

      (* Returns SOME (outward_unit_normal, plane_offset) if (i,j,k) spans a
         hull face: the plane through the three points with every vertex on or
         below it.  Factored into small helpers that keep only a few
         floating-point temporaries live at once — this avoids a Poly/ML
         code-generator limit ("asFPReg") that a single large FP-heavy function
         would otherwise trigger. *)
      fun faceFlip (nrm, d0) =
        (* orient the normal outward (away from the centroid) *)
        if dot3 nrm cen > d0
        then (case nrm of (a,b,c) => (~a,~b,~c), ~d0)
        else (nrm, d0)

      fun allBelow nrm d =
        let fun below l = dot3 nrm (pt l) <= d + eps * 100.0
        in List.all below (List.tabulate (n, fn l => l)) end

      fun hullFaceNormal i j k =
        let
          val raw = cross3 (sub3 (pt j) (pt i)) (sub3 (pt k) (pt i))
        in
          if len3 raw < eps then NONE
          else
            let
              val (nrm, d) = faceFlip (norm3 raw, dot3 (norm3 raw) (pt i))
            in
              if allBelow nrm d then SOME (nrm, d) else NONE
            end
        end

      (* Collect distinct hull planes: (normal, d, vertex_indices_on_plane) *)
      val planes : ((real*real*real) * real * int list) list ref = ref []

      fun sameNormal (nx1,ny1,nz1) (nx2,ny2,nz2) =
        Real.abs (nx1-nx2) < eps*100.0 andalso
        Real.abs (ny1-ny2) < eps*100.0 andalso
        Real.abs (nz1-nz2) < eps*100.0

      val () =
        List.app (fn i =>
          List.app (fn j =>
            if j <= i then () else
            List.app (fn k =>
              if k <= j then () else
              case hullFaceNormal i j k of
                NONE => ()
              | SOME (nrm, d) =>
                  (* Only add this plane if not already present *)
                  let
                    val dup = List.exists (fn (hn, hd, _) =>
                                sameNormal hn nrm andalso
                                Real.abs (hd - d) < eps * 100.0) (!planes)
                  in
                    if not dup then
                      let
                        val fv = List.filter (fn l =>
                                   Real.abs (dot3 nrm (pt l) - d) < eps * 100.0)
                                 (List.tabulate (n, fn l => l))
                      in
                        planes := (nrm, d, fv) :: !planes
                      end
                    else ()
                  end)
            (List.tabulate (n, fn k => k)))
          (List.tabulate (n, fn j => j)))
        (List.tabulate (n, fn i => i))

      (* Fan-triangulate a convex face (vertices sorted by angle around face center) *)
      fun triangulate nrm fv =
        let
          val m = List.length fv
          val (fcx, fcy, fcz) =
            let
              val s = List.foldl (fn (i,(ax,ay,az)) =>
                        let val (x,y,z) = pt i in (ax+x,ay+y,az+z) end)
                        (0.0,0.0,0.0) fv
            in (#1 s / real m, #2 s / real m, #3 s / real m) end

          (* Two orthonormal basis vectors in the face plane *)
          val (nx,ny,nz) = nrm
          val (ux,uy,uz) =
            if Real.abs nx <= 0.9 then
              let val l = Math.sqrt (ny*ny + nz*nz)
              in if l < eps then (1.0,0.0,0.0) else (0.0, ~nz/l, ny/l) end
            else
              let val l = Math.sqrt (nx*nx + nz*nz)
              in if l < eps then (0.0,1.0,0.0) else (nz/l, 0.0, ~nx/l) end
          val (vvx,vvy,vvz) = cross3 nrm (ux,uy,uz)

          fun angle2d i =
            let val (dx,dy,dz) = sub3 (pt i) (fcx,fcy,fcz)
            in Math.atan2 (dot3 (dx,dy,dz) (vvx,vvy,vvz),
                           dot3 (dx,dy,dz) (ux,uy,uz))
            end

          val sorted = insSort angle2d fv
        in
          (* Fan from first vertex *)
          case sorted of
            hub :: v1 :: rest =>
              let
                fun fan acc prev [] = List.rev acc
                  | fan acc prev (v :: more) =
                      fan ((hub, prev, v) :: acc) v more
              in fan [] v1 rest end
          | _ => []  (* fewer than 3 vertices — degenerate *)
        end

      val tris = List.concat (List.map (fn (nrm, _, fv) => triangulate nrm fv) (!planes))
    in
      tris
    end
end
