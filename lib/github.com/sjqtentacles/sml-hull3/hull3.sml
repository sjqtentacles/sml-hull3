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

  fun scale3 s (ax,ay,az) = (s*ax, s*ay, s*az) : real * real * real

  (* Tolerances, as fractions of the bounding-box diagonal: how far a point may
     be from a plane (or line) and still count as on it, and how long the cross
     product of two edges must be, relative to the diagonal squared, for the
     triple to define a plane. *)
  val planeEps = 1E~7
  val crossEps = 1E~12

  (* Floor for both, as a fraction of the largest coordinate: the rounding
     error already present in the vertices of a small model far from the
     origin. *)
  val roundEps = 1E~14

  (* Insertion sort on real keys *)
  fun insSort key [] = []
    | insSort key (x :: xs) =
        let
          val kx = key x
          fun ins [] = [x]
            | ins (y :: ys) = if kx <= key y then x :: y :: ys else y :: ins ys
        in ins (insSort key xs) end

  (* Is this the surface of one solid: every edge used once in each direction,
     and as many triangles as Euler's formula asks for? *)
  fun consistent (ts : tri list) =
    let
      val edges = List.concat (List.map (fn (a,b,c) => [(a,b), (b,c), (c,a)]) ts)
      fun count (a, b) =
        List.length (List.filter (fn (c, d) => a = c andalso b = d) edges)
      fun addNew (i, seen) =
        if List.exists (fn j => j = i) seen then seen else i :: seen
      val used = List.foldl (fn ((a, _), seen) => addNew (a, seen)) [] edges
    in
      not (List.null ts)
      andalso List.length ts = 2 * List.length used - 4
      andalso List.all (fn (a, b) => count (a, b) = 1 andalso count (b, a) = 1)
                edges
    end

  (* The coordinates as integers: all multiplied by one power of two that makes
     them whole.  Nothing is rounded.  (TO_ZERO, because Poly/ML's TO_NEAREST
     is off by one on odd integers above 2^52.) *)
  fun exactCoords (verts : Mesh.vertex array) =
    let
      fun split r =
        let val {man, exp} = Real.toManExp r
            val m = Real.toLargeInt IEEEReal.TO_ZERO
                      (Real.fromManExp {man = man, exp = 53})
        in (m, if m = 0 then NONE else SOME (exp - 53)) end
      fun least ((_, NONE), e) = e
        | least ((_, SOME e'), e) = Int.min (e', e)
      val parts = Array.foldr (fn (v, ps) =>
                    (split (vx v), split (vy v), split (vz v)) :: ps) [] verts
      val low = List.foldl (fn ((x,y,z), e) => least (x, least (y, least (z, e))))
                  1024 parts
      fun whole (_, NONE) = 0 : IntInf.int
        | whole (m, SOME e) = m * IntInf.pow (2, e - low)
    in
      Vector.fromList
        (List.map (fn (x,y,z) => (whole x, whole y, whole z)) parts)
    end

  (* The hull of the given vertices with no tolerance, one vertex at a time:
     the triangles that the new vertex is strictly outside of are replaced by a
     fan from it to their border.  Exact arithmetic makes the result a closed
     convex surface whatever the input. *)
  fun exactHull verts (idx : int list) : tri list =
    let
      val coords = exactCoords verts
      fun from a b =
        let val (ax,ay,az) = Vector.sub (coords, a)
            val (bx,by,bz) = Vector.sub (coords, b)
        in (bx-ax, by-ay, bz-az) : IntInf.int * IntInf.int * IntInf.int end
      fun normal (a, b, c) =
        let val (ux,uy,uz) = from a b
            val (wx,wy,wz) = from a c
        in (uy*wz - uz*wy, uz*wx - ux*wz, ux*wy - uy*wx) end
      fun side (t as (a, _, _)) p =
        let val (nx,ny,nz) = normal t
            val (x,y,z) = from a p
        in IntInf.sign (nx*x + ny*y + nz*z) end
      fun outside p t = side t p > 0

      fun add (p, tris) =
        let
          val (seen, hidden) = List.partition (outside p) tris
          val edges =
            List.concat (List.map (fn (a,b,c) => [(a,b), (b,c), (c,a)]) seen)
          fun border (a, b) =
            not (List.exists (fn (c, d) => a = d andalso b = c) edges)
        in
          List.map (fn (a, b) => (a, b, p)) (List.filter border edges) @ hidden
        end

      fun first f = List.find f idx
      val a = List.hd idx
      val zero = (0, 0, 0) : IntInf.int * IntInf.int * IntInf.int
    in
      case first (fn p => from a p <> zero) of
        NONE => []
      | SOME b =>
      case first (fn p => normal (a, b, p) <> zero) of
        NONE => []
      | SOME c =>
      case first (fn p => side (a, b, c) p <> 0) of
        NONE => []
      | SOME d =>
          let val (b, c) = if side (a, b, c) d > 0 then (c, b) else (b, c)
          in List.foldl add [(a,b,c), (b,a,d), (c,b,d), (a,c,d)] idx end
    end

  fun convexHull (mesh : Mesh.mesh) =
    let
      val { verts, ... } = mesh

      (* Work relative to the first vertex, so that a model far from the origin
         loses no more precision than its coordinates already have. *)
      val origin =
        if Array.length verts = 0 then (0.0,0.0,0.0)
        else let val v = Array.sub (verts, 0) in (vx v, vy v, vz v) end

      fun pt i =
        let val v = Array.sub (verts, i)
        in sub3 (vx v, vy v, vz v) origin end

      fun range f =
        Array.foldl (fn (v,(lo,hi)) => (Real.min (lo, f v), Real.max (hi, f v)))
          (Real.posInf, Real.negInf) verts
      val (loX,hiX) = range vx
      val (loY,hiY) = range vy
      val (loZ,hiZ) = range vz
      val diag = len3 (hiX-loX, hiY-loY, hiZ-loZ)
      val largest =
        List.foldl (fn (x, m) => Real.max (Real.abs x, m)) 0.0
          [loX, hiX, loY, hiY, loZ, hiZ]
      fun slack rel = Real.max (rel * diag, roundEps * largest)
      val planeTol = slack planeEps
      val crossTol = diag * slack crossEps

      (* Vertices to consider: of coincident ones, only the lowest index. *)
      val idx =
        let
          fun coincide i j = len3 (sub3 (pt i) (pt j)) <= planeTol
          fun add (i, kept) =
            if List.exists (coincide i) kept then kept else i :: kept
        in List.rev (List.foldl add []
                       (List.tabulate (Array.length verts, fn i => i))) end

      (* Do all points lie on one plane (or line, or point)?  Spans the widest
         plane it can from vertex 0, the origin of [pt], and measures the
         largest distance from it. *)
      val flat =
        let
          fun farthest f =
            List.foldl (fn (i, (p, d)) =>
              let val q = pt i val e = f q
              in if e > d then (q, e) else (p, d) end) ((0.0,0.0,0.0), 0.0) idx
          val (a, la) = farthest len3
          val (b, lab) = farthest (fn p => len3 (cross3 a p))
          val nrm = cross3 a b
          val (_, h) = farthest (fn p => Real.abs (dot3 nrm p))
        in
          not (lab > planeTol * la) orelse not (h > planeTol * lab)
        end

      (* Centroid of the vertices *)
      val cen =
        scale3 (1.0 / real (List.length idx))
          (List.foldl (fn (i,(ax,ay,az)) =>
             let val (x,y,z) = pt i in (ax+x, ay+y, az+z) end)
             (0.0,0.0,0.0) idx)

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
        List.all (fn l => dot3 nrm (pt l) <= d + planeTol) idx

      fun hullFaceNormal i j k =
        let
          val raw = cross3 (sub3 (pt j) (pt i)) (sub3 (pt k) (pt i))
          val l = len3 raw
        in
          if l <= crossTol then NONE
          else
            let
              val unit = scale3 (1.0 / l) raw
              val (nrm, d) = faceFlip (unit, dot3 unit (pt i))
            in
              if allBelow nrm d then SOME (nrm, d) else NONE
            end
        end

      (* Collect distinct hull planes: (normal, vertex_indices_on_plane) *)
      val planes : ((real*real*real) * int list) list ref = ref []

      (* Three points of a known face can only give that face again. *)
      fun known i j k =
        List.exists (fn (_, fv) =>
          List.all (fn l => List.exists (fn m => m = l) fv) [i, j, k]) (!planes)

      (* Do the points span a plane, or are they all within planeTol of a line? *)
      fun spread (i :: rest) =
            let
              fun dist a = len3 (sub3 (pt a) (pt i))
              val far = List.foldl (fn (a, b) => if dist a > dist b then a else b)
                          i rest
              fun offLine a =
                len3 (cross3 (sub3 (pt far) (pt i)) (sub3 (pt a) (pt i)))
                > planeTol * dist far
            in List.exists offLine rest end
        | spread [] = false

      (* When coplanar points are off their plane by about planeTol, different
         triples of one face pick up different subsets of it.  Two hull planes
         that share more than an edge are such a face, so join them. *)
      fun addPlane (nrm, fv) =
        let
          fun has xs l = List.exists (fn m => m = l) xs
          fun join ((n1, f1), (fv, others)) =
            if spread (List.filter (has fv) f1)
            then (fv @ List.filter (not o has fv) f1, others)
            else (fv, (n1, f1) :: others)
          val (all, others) = List.foldr join (fv, []) (!planes)
        in planes := (nrm, all) :: others end

      fun tryTriple i j k =
        if known i j k then ()
        else
          case hullFaceNormal i j k of
            NONE => ()
          | SOME (nrm, d) =>
              addPlane
                (nrm, List.filter (fn l =>
                        Real.abs (dot3 nrm (pt l) - d) <= planeTol) idx)

      fun later i = List.filter (fn j => j > i) idx

      val () =
        if flat then ()
        else
          List.app (fn i =>
            List.app (fn j =>
              List.app (fn k => tryTriple i j k) (later j)) (later i)) idx

      (* The corners of a face, given its points in counter-clockwise order
         around an interior point and starting with a corner: a Graham scan that
         drops points inside the face or within planeTol of an edge. *)
      fun corners nrm start rest =
        let
          fun turn a b c =
            dot3 nrm (cross3 (sub3 (pt b) (pt a)) (sub3 (pt c) (pt a)))
          fun slackAlong a c = planeTol * len3 (sub3 (pt c) (pt a))
          fun isCorner a b c = turn a b c > slackAlong a c
          fun push c (b :: a :: below) =
                if isCorner a b c then c :: b :: a :: below
                else push c (a :: below)
            | push c stack = c :: stack
          (* going back to the start checks the last points too *)
          val closed = List.foldl (fn (c, stack) => push c stack) [start]
                         (rest @ [start])
        in List.tl closed end

      (* Fan-triangulate a convex face (corners sorted by angle around face center) *)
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
              in if l < 1E~6 then (1.0,0.0,0.0) else (0.0, ~nz/l, ny/l) end
            else
              let val l = Math.sqrt (nx*nx + nz*nz)
              in if l < 1E~6 then (0.0,1.0,0.0) else (nz/l, 0.0, ~nx/l) end
          val (vvx,vvy,vvz) = cross3 nrm (ux,uy,uz)

          fun angle2d i =
            let val (dx,dy,dz) = sub3 (pt i) (fcx,fcy,fcz)
            in Math.atan2 (dot3 (dx,dy,dz) (vvx,vvy,vvz),
                           dot3 (dx,dy,dz) (ux,uy,uz))
            end

          val sorted = insSort angle2d fv

          (* The point farthest from the centre is a corner; scan from there. *)
          fun radius i = len3 (sub3 (pt i) (fcx,fcy,fcz))
          val start =
            List.foldl (fn (i, best) =>
              if radius i > radius best then i else best) (List.hd sorted) sorted
          fun rotate (seen, []) = List.rev seen
            | rotate (seen, i :: more) =
                if i = start then more @ List.rev seen
                else rotate (i :: seen, more)
          val keep = corners nrm start (rotate ([], sorted))
        in
          (* Fan from first corner *)
          case List.filter (fn i => List.exists (fn c => c = i) keep) sorted of
            hub :: v1 :: rest =>
              let
                fun fan acc prev [] = List.rev acc
                  | fan acc prev (v :: more) =
                      fan ((hub, prev, v) :: acc) v more
              in fan [] v1 rest end
          | _ => []  (* fewer than 3 vertices — degenerate *)
        end

      val tris = List.concat (List.map (fn (nrm, fv) => triangulate nrm fv) (!planes))
      (* Six times the volume inside the triangles, and twice their area. *)
      fun measure ts =
        List.foldl (fn ((a, b, c), (vol, area)) =>
          let val nrm = cross3 (sub3 (pt b) (pt a)) (sub3 (pt c) (pt a))
          in (vol + dot3 nrm (pt a), area + len3 nrm) end) (0.0, 0.0) ts
      fun sameVolume (v1, _) (v2, area) =
        Real.abs (v1 - v2) <= 12.0 * planeTol * area

      (* Points off their plane by about planeTol can be on one face by one
         triple and off it by another, which leaves gaps, overlaps or a missing
         corner.  Then the exact hull is returned instead. *)
      fun checked () =
        let val exact = exactHull verts idx
        in if consistent tris andalso sameVolume (measure tris) (measure exact)
           then tris else exact
        end
    in
      if flat orelse not (List.all (Real.isFinite o len3 o pt) idx) then tris
      else checked ()
    end
end
