structure Mesh :> MESH =
struct
  type vertex = { x : real, y : real, z : real }
  type face = int list
  type mesh = { verts : vertex array, faces : face list }

  fun cube () =
    let
      val vs = Array.fromList
        [ { x = ~1.0, y = ~1.0, z = ~1.0 }, { x = 1.0, y = ~1.0, z = ~1.0 },
          { x = 1.0, y = 1.0, z = ~1.0 }, { x = ~1.0, y = 1.0, z = ~1.0 },
          { x = ~1.0, y = ~1.0, z = 1.0 }, { x = 1.0, y = ~1.0, z = 1.0 },
          { x = 1.0, y = 1.0, z = 1.0 }, { x = ~1.0, y = 1.0, z = 1.0 } ]
      (* every face is wound counter-clockwise seen from outside *)
      val faceList = [ [3,2,1,0], [4,5,6,7], [0,1,5,4], [2,3,7,6], [1,2,6,5], [4,7,3,0] ]
    in { verts = vs, faces = faceList } end

  fun countEdges faceList =
    let
      val edges = List.concat (List.map (fn f =>
        let fun pairs [] = [] | pairs [x] = [] | pairs (a::b::rest) = (Int.min(a,b), Int.max(a,b)) :: pairs (b::rest)
            fun wrap [] = [] | wrap [x] = [] | wrap (fs as h::t) = pairs (fs @ [h])
        in wrap f end) faceList)
      fun cmp ((a,b),(c,d)) = case Int.compare (a,c) of EQUAL => Int.compare (b,d) | ord => ord
      fun ins (x, []) = [x]
        | ins (x, y::ys) = case cmp (x,y) of GREATER => y :: ins (x, ys) | _ => x :: y :: ys
      fun sortEdges [] = [] | sortEdges (x::xs) = ins (x, sortEdges xs)
      val uniq = sortEdges edges
      fun dedup [] = [] | dedup [x] = [x] | dedup (x::y::rest) = if x = y then dedup (y::rest) else x :: dedup (y::rest)
    in List.length (dedup uniq) end

  fun euler (m : mesh) =
    Array.length (#verts m) - countEdges (#faces m) + List.length (#faces m)

  fun facesOf (m : mesh) = #faces m

  (* --- vector helpers --- *)
  fun vsub ({x=x1,y=y1,z=z1}:vertex) ({x=x2,y=y2,z=z2}:vertex) = (x1-x2, y1-y2, z1-z2)
  fun cross (ax,ay,az) (bx,by,bz) = (ay*bz - az*by, az*bx - ax*bz, ax*by - ay*bx)
  fun dot (ax,ay,az) (bx,by,bz) = ax*bx + ay*by + az*bz
  fun len3 (x,y,z) = Math.sqrt (x*x + y*y + z*z)

  fun centroidOf (verts : vertex array) =
    let val n = Array.length verts
        val s = Array.foldl (fn ({x,y,z}, (ax,ay,az)) => (ax+x, ay+y, az+z)) (0.0,0.0,0.0) verts
    in case s of (sx,sy,sz) => (sx/real n, sy/real n, sz/real n) end

  (* avoid returning a negative zero *)
  fun posZero c = if Real.== (c, 0.0) then 0.0 else c

  (* Real face normal: Newell's method over all vertices of the (assumed
     planar, CCW-or-CW) face, taken relative to the first vertex, so collinear
     leading vertices do not matter; oriented to point away from the mesh
     centroid so it is the outward normal of a closed convex mesh. The zero
     vector means the face has no area beyond rounding error. *)
  fun faceNormal (m : mesh) (face : face) : vertex =
    let
      val verts = #verts m
      fun pt i = Array.sub (verts, i)
      val (i0, others) =
        case face of a :: (rest as _ :: _ :: _) => (a, rest)
                   | _ => raise Fail "faceNormal: face needs >= 3 vertices"
      val p0 = pt i0
      val rel = List.map (fn i => vsub (pt i) p0) others
      fun add ((ax,ay,az), (bx,by,bz)) = (ax+bx, ay+by, az+bz)
      fun sumCross (p :: (rest as q :: _), acc) = sumCross (rest, add (acc, cross p q))
        | sumCross (_, acc) = acc
      val raw = sumCross (rel, (0.0, 0.0, 0.0))
      val l = len3 raw
      (* The degeneracy cutoff follows the rounding error of `raw`: the size of
         the face times the size of its coordinates. A fixed cutoff would lose
         small faces, one from the face's size alone long thin ones. *)
      fun longest ps = List.foldl (fn (p, m) => Real.max (len3 p, m)) 0.0 ps
      val size = longest rel
      val reach = longest (List.map (fn i => let val {x,y,z} = pt i in (x,y,z) end) face)
      val (nx, ny, nz) = if l <= 1.0E~14 * size * reach then (0.0, 0.0, 0.0)
                         else case raw of (a,b,c) => (a/l, b/l, c/l)
      val cen = centroidOf verts
      val fromCen = vsub p0 { x = #1 cen, y = #2 cen, z = #3 cen }
      (* flip to point outward (same side as p0 relative to the centroid) *)
      val (nx, ny, nz) =
        if dot (nx,ny,nz) fromCen < 0.0 then (~nx, ~ny, ~nz) else (nx, ny, nz)
    in { x = posZero nx, y = posZero ny, z = posZero nz } end

  (* One level of (linear) Catmull-Clark subdivision: every n-gon face is split
     into n quads using the face centroid and edge midpoints.  Shared edge
     midpoints are de-duplicated so the result is a watertight mesh and the
     Euler characteristic is preserved (2 for the cube: V 8->26, E 12->48,
     F 6->24).  No vertex smoothing is applied (positions are exact midpoints
     and centroids), so the surface is preserved exactly. *)
  fun subdivide (m : mesh) : mesh =
    let
      val verts = #verts m
      val faces = #faces m
      val nV = Array.length verts
      fun pt i = Array.sub (verts, i)

      fun normEdge (a, b) = (Int.min (a, b), Int.max (a, b))

      (* unique edges, in discovery order *)
      val edgeList =
        let
          fun faceEdges f =
            let val k = List.length f
            in List.tabulate (k, fn i => normEdge (List.nth (f, i), List.nth (f, (i + 1) mod k))) end
          val all = List.concat (List.map faceEdges faces)
          fun add (e, acc) = if List.exists (fn x => x = e) acc then acc else acc @ [e]
        in List.foldl add [] all end

      val nE = List.length edgeList
      fun edgeIndex e =
        let val ne = normEdge e
            fun find (i, x :: xs) = if x = ne then i else find (i + 1, xs)
              | find (_, []) = raise Fail "edgeIndex: missing edge"
        in nV + find (0, edgeList) end

      val faceArr = Array.fromList faces
      val nF = Array.length faceArr
      fun faceCentroidIndex fi = nV + nE + fi

      fun midpoint (a, b) =
        let val {x=x1,y=y1,z=z1} = pt a val {x=x2,y=y2,z=z2} = pt b
        in { x = (x1+x2)/2.0, y = (y1+y2)/2.0, z = (z1+z2)/2.0 } end

      fun faceCentroid f =
        let val k = List.length f
            val s = List.foldl (fn (vi, (ax,ay,az)) =>
                      let val {x,y,z} = pt vi in (ax+x, ay+y, az+z) end) (0.0,0.0,0.0) f
        in case s of (sx,sy,sz) => { x = sx/real k, y = sy/real k, z = sz/real k } end

      val newVerts = Array.tabulate (nV + nE + nF, fn i =>
        if i < nV then pt i
        else if i < nV + nE then midpoint (List.nth (edgeList, i - nV))
        else faceCentroid (Array.sub (faceArr, i - nV - nE)))

      val newFaces =
        List.concat (List.tabulate (nF, fn fi =>
          let
            val f = Array.sub (faceArr, fi)
            val k = List.length f
            val fc = faceCentroidIndex fi
          in
            List.tabulate (k, fn i =>
              let
                val vi   = List.nth (f, i)
                val vNext = List.nth (f, (i + 1) mod k)
                val vPrev = List.nth (f, (i + k - 1) mod k)
                val eNext = edgeIndex (vi, vNext)
                val ePrev = edgeIndex (vPrev, vi)
              in [vi, eNext, fc, ePrev] end)
          end))
    in
      { verts = newVerts, faces = newFaces }
    end
end
