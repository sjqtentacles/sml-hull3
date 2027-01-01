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

  (* ==================================================================== *)
  (* Everything below was added after the five functions above and leaves *)
  (* them untouched. New functions validate their input with `check` and  *)
  (* raise `Mesh`; they work on flat arrays, so all are linear in the     *)
  (* size of the mesh (weld: V log V).                                    *)
  (* ==================================================================== *)

  exception Mesh of string

  fun numVerts (m : mesh) = Array.length (#verts m)
  fun numFaces (m : mesh) = List.length (#faces m)
  fun faceVertices (f : face) : int list = f
  fun faceDegree (f : face) = List.length f

  fun for (lo, hi) (f : int -> unit) = if lo >= hi then () else (f lo; for (lo + 1, hi) f)
  fun inc (a, i) = Array.update (a, i, Array.sub (a, i) + 1)
  fun radd (a, i, d : real) = Array.update (a, i, Array.sub (a, i) + d)

  (* Stable bottom-up merge sort of an array. *)
  fun sortArray (le : 'a * 'a -> bool) (a : 'a array) : unit =
    let
      val n = Array.length a
    in
      if n < 2 then ()
      else
        let
          val b = Array.array (n, Array.sub (a, 0))
          fun mergeRun (src, dst, lo, mid, hi) =
            let
              fun go (i, j, k) =
                if k >= hi then ()
                else if i < mid andalso
                        (j >= hi orelse le (Array.sub (src, i), Array.sub (src, j)))
                then (Array.update (dst, k, Array.sub (src, i)); go (i + 1, j, k + 1))
                else (Array.update (dst, k, Array.sub (src, j)); go (i, j + 1, k + 1))
            in go (lo, mid, lo) end
          fun pass (src, dst, w) =
            let
              fun go lo =
                if lo >= n then ()
                else
                  let val mid = Int.min (lo + w, n)
                      val hi = Int.min (mid + w, n)
                  in mergeRun (src, dst, lo, mid, hi); go hi end
            in go 0 end
          fun loop (src, dst, w, inA) =
            if w >= n
            then (if inA then () else Array.copy { src = src, dst = a, di = 0 })
            else (pass (src, dst, w); loop (dst, src, w + w, not inA))
        in loop (a, b, 1, true) end
    end

  fun check (m : mesh) : unit =
    let
      val nV = numVerts m
      val stamp = Array.array (nV, ~1)
      fun bad (fi, msg) = raise Mesh ("face " ^ Int.toString fi ^ ": " ^ msg)
      fun corners (fi, [], k) = if k < 3 then bad (fi, "fewer than 3 vertices") else ()
        | corners (fi, v :: rest, k) =
            if v < 0 orelse v >= nV
            then bad (fi, "vertex index " ^ Int.toString v ^ " out of range")
            else if Array.sub (stamp, v) = fi
            then bad (fi, "vertex index " ^ Int.toString v ^ " repeated")
            else (Array.update (stamp, v, fi); corners (fi, rest, k + 1))
      fun go (_, []) = ()
        | go (fi, f :: fs) = (corners (fi, f, 0); go (fi + 1, fs))
    in go (0, #faces m) end

  fun makeFace (vs : int list) : face =
    let
      val a = Array.fromList vs
      val n = Array.length a
      fun dup i = i < n andalso (Array.sub (a, i - 1) = Array.sub (a, i) orelse dup (i + 1))
    in
      if n < 3 then raise Mesh "makeFace: fewer than 3 vertices"
      else if Array.exists (fn v => v < 0) a then raise Mesh "makeFace: negative vertex index"
      else (sortArray (op <=) a;
            if dup 1 then raise Mesh "makeFace: vertex index repeated" else vs)
    end

  fun fromFaces (vs : vertex list, fs : int list list) : mesh =
    let val m = { verts = Array.fromList vs, faces = fs }
    in check m; m end

  fun copyVerts (m : mesh) =
    let val vs = #verts m in Array.tabulate (Array.length vs, fn i => Array.sub (vs, i)) end

  (* ---- shared connectivity tables -------------------------------------
     Half-edge h is the corner-to-next-corner step of a face; half-edges are
     numbered face by face. Undirected edges are numbered in order of first
     appearance, which is the numbering `subdivide` uses for its midpoints.
     Edges are paired by a two-pass counting sort on (smaller, larger)
     endpoint, so the cost does not depend on vertex valence. *)
  type topo =
    { nV : int, nF : int, nH : int, nE : int
    , start : int array      (* nF + 1: first half-edge of each face *)
    , org : int array        (* nH: origin vertex *)
    , dst : int array        (* nH: destination vertex *)
    , hf : int array         (* nH: face *)
    , he : int array         (* nH: edge *)
    , eLo : int array, eHi : int array   (* nE: endpoints, eLo < eHi *)
    , eCount : int array     (* nE: faces on the edge *)
    , eH1 : int array, eH2 : int array   (* nE: first two half-edges, ~1 if none *)
    , sortedE : int array }  (* nE: edges sorted by (eLo, eHi) *)

  (* stable counting sort of the ids in src by key, keys in 0 .. nKeys - 1 *)
  fun countSort (nKeys, key : int -> int, src : int array) : int array =
    let
      val n = Array.length src
      val cnt = Array.array (nKeys + 1, 0)
      val () = for (0, n) (fn i => inc (cnt, key (Array.sub (src, i)) + 1))
      val () = for (1, nKeys + 1) (fn i =>
                 Array.update (cnt, i, Array.sub (cnt, i) + Array.sub (cnt, i - 1)))
      val out = Array.array (n, 0)
      val () = for (0, n) (fn i =>
                 let val h = Array.sub (src, i)
                     val k = key h
                     val p = Array.sub (cnt, k)
                 in Array.update (out, p, h); Array.update (cnt, k, p + 1) end)
    in out end

  fun build (m : mesh) : topo =
    let
      val () = check m
      val nV = numVerts m
      val faces = #faces m
      val nF = List.length faces
      val nH = List.foldl (fn (f, s) => s + List.length f) 0 faces
      val start = Array.array (nF + 1, 0)
      val org = Array.array (nH, 0)
      val hf = Array.array (nH, 0)
      fun fill (_, _, []) = ()
        | fill (fi, h, f :: fs) =
            let
              fun put (h, []) = h
                | put (h, v :: vs) =
                    (Array.update (org, h, v); Array.update (hf, h, fi); put (h + 1, vs))
              val h' = put (h, f)
            in Array.update (start, fi + 1, h'); fill (fi + 1, h', fs) end
      val () = fill (0, 0, faces)
      val dst = Array.tabulate (nH, fn h =>
        let val f = Array.sub (hf, h)
        in Array.sub (org, if h + 1 < Array.sub (start, f + 1) then h + 1
                           else Array.sub (start, f)) end)
      fun lo h = Int.min (Array.sub (org, h), Array.sub (dst, h))
      fun hi h = Int.max (Array.sub (org, h), Array.sub (dst, h))
      val ord = countSort (nV, lo, countSort (nV, hi, Array.tabulate (nH, fn h => h)))
      (* leader = first half-edge (in face order) of each undirected edge *)
      val leader = Array.array (nH, 0)
      fun lead (i, cur) =
        if i >= nH then ()
        else
          let val h = Array.sub (ord, i)
              val cur = if i > 0 andalso lo h = lo cur andalso hi h = hi cur then cur else h
          in Array.update (leader, h, cur); lead (i + 1, cur) end
      val () = lead (0, 0)
      val he = Array.array (nH, 0)
      fun number (h, n) =
        if h >= nH then n
        else if Array.sub (leader, h) = h
        then (Array.update (he, h, n); number (h + 1, n + 1))
        else (Array.update (he, h, Array.sub (he, Array.sub (leader, h))); number (h + 1, n))
      val nE = number (0, 0)
      val eLo = Array.array (nE, 0)
      val eHi = Array.array (nE, 0)
      val eCount = Array.array (nE, 0)
      val eH1 = Array.array (nE, ~1)
      val eH2 = Array.array (nE, ~1)
      val () = for (0, nH) (fn h =>
        let val e = Array.sub (he, h)
        in (case Array.sub (eCount, e) of
              0 => (Array.update (eLo, e, lo h); Array.update (eHi, e, hi h);
                    Array.update (eH1, e, h))
            | 1 => Array.update (eH2, e, h)
            | _ => ());
           inc (eCount, e)
        end)
      val sortedE = Array.array (nE, 0)
      fun collect (i, k) =
        if i >= nH then ()
        else
          let val h = Array.sub (ord, i)
          in if Array.sub (leader, h) = h
             then (Array.update (sortedE, k, Array.sub (he, h)); collect (i + 1, k + 1))
             else collect (i + 1, k)
          end
      val () = collect (0, 0)
    in
      { nV = nV, nF = nF, nH = nH, nE = nE, start = start, org = org, dst = dst
      , hf = hf, he = he, eLo = eLo, eHi = eHi, eCount = eCount
      , eH1 = eH1, eH2 = eH2, sortedE = sortedE }
    end

  fun prevH (t : topo) h =
    let val f = Array.sub (#hf t, h)
    in if h > Array.sub (#start t, f) then h - 1 else Array.sub (#start t, f + 1) - 1 end

  (* Largest vertex or half-edge count that grid, torus and the level counts
     will try to build: 2^30 - 1. It keeps their arithmetic inside a 32-bit
     Int and makes both compilers refuse the same arguments. *)
  val sizeLimit = 1073741823

  (* ---- primitives ---------------------------------------------------- *)

  fun prim (vs : (real * real * real) list, fs : int list list) : mesh =
    { verts = Array.fromList (List.map (fn (x, y, z) => { x = x, y = y, z = z }) vs)
    , faces = fs }

  fun tetrahedron () =
    prim ( [ (1.0, 1.0, 1.0), (1.0, ~1.0, ~1.0), (~1.0, 1.0, ~1.0), (~1.0, ~1.0, 1.0) ]
         , [ [0,1,2], [0,3,1], [0,2,3], [1,3,2] ] )

  fun octahedron () =
    prim ( [ (1.0, 0.0, 0.0), (~1.0, 0.0, 0.0), (0.0, 1.0, 0.0)
           , (0.0, ~1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, ~1.0) ]
         , [ [0,2,4], [2,1,4], [1,3,4], [3,0,4], [2,0,5], [1,2,5], [3,1,5], [0,3,5] ] )

  (* The three signed arrangements (0, a, b), (a, b, 0), (a, 0, b) of two
     magnitudes, signs in the order ++, +-, -+, --. *)
  fun signed f =
    List.concat (List.map (fn s1 => List.map (fn s2 => f (s1, s2)) [1.0, ~1.0]) [1.0, ~1.0])

  val phi = (1.0 + Math.sqrt 5.0) / 2.0

  (* Vertices (0, +-1, +-phi) and cyclic shifts: the classical coordinates of
     a regular icosahedron with edge 2. The face table was derived for this
     library by listing the vertex triples that are pairwise 2 apart and
     orienting each away from the origin. *)
  fun icosahedron () =
    prim ( signed (fn (a, b) => (0.0, a, b * phi))
           @ signed (fn (a, b) => (a, b * phi, 0.0))
           @ signed (fn (a, b) => (a * phi, 0.0, b))
         , [ [0,2,8], [0,10,2], [0,4,6], [0,8,4], [0,6,10], [1,9,3], [1,3,11]
           , [1,6,4], [1,4,9], [1,11,6], [2,7,5], [2,5,8], [2,10,7], [3,5,7]
           , [3,9,5], [3,7,11], [4,8,9], [5,9,8], [6,11,10], [7,10,11] ] )

  (* Vertices (+-1, +-1, +-1) and (0, +-1/phi, +-phi) with cyclic shifts: a
     regular dodecahedron with edge 2/phi. The face table was derived for this
     library by taking, for each face direction (0, +-phi, +-1) and shifts,
     the five vertices furthest along it, ordered counter-clockwise. *)
  fun dodecahedron () =
    let val q = 1.0 / phi
    in
      prim ( List.concat (List.map (fn a => signed (fn (b, c) => (a, b, c))) [1.0, ~1.0])
             @ signed (fn (a, b) => (0.0, a * q, b * phi))
             @ signed (fn (a, b) => (a * q, b * phi, 0.0))
             @ signed (fn (a, b) => (a * phi, 0.0, b * q))
           , [ [0,8,10,2,16], [0,12,14,4,8], [0,16,17,1,12], [1,9,5,14,12]
             , [1,17,3,11,9], [2,10,6,15,13], [2,13,3,17,16], [3,13,15,7,11]
             , [4,14,5,19,18], [4,18,6,10,8], [5,9,11,7,19], [6,18,19,7,15] ] )
    end

  fun grid (nx : int, ny : int) : mesh =
    if nx < 1 orelse ny < 1 then raise Mesh "grid: both counts must be at least 1"
    else if nx >= sizeLimit orelse ny >= sizeLimit div (nx + 1) then raise Mesh "grid: too large"
    else
      (let
         val w = nx + 1
         val verts = Array.tabulate (w * (ny + 1), fn k =>
           { x = real (k mod w), y = real (k div w), z = 0.0 })
         fun row (j, i, acc) =
           if i < 0 then acc
           else let val a = j * w + i
                in row (j, i - 1, [a, a + 1, a + 1 + w, a + w] :: acc) end
         fun rows (j, acc) = if j < 0 then acc else rows (j - 1, row (j, nx - 1, acc))
       in { verts = verts, faces = rows (ny - 1, []) } end
       handle Overflow => raise Mesh "grid: too large"
            | Size => raise Mesh "grid: too large")

  fun torus { major : int, minor : int, R : real, r : real } : mesh =
    if major < 3 orelse minor < 3 then raise Mesh "torus: both counts must be at least 3"
    else if major > sizeLimit div minor then raise Mesh "torus: too large"
    else
      (let
         val tau = 2.0 * Math.pi
         val verts = Array.tabulate (major * minor, fn k =>
           let val u = tau * real (k div minor) / real major
               val v = tau * real (k mod minor) / real minor
               val d = R + r * Math.cos v
           in { x = d * Math.cos u, y = d * Math.sin u, z = r * Math.sin v } end)
         fun at (i, j) = (i mod major) * minor + (j mod minor)
         fun ring (i, j, acc) =
           if j < 0 then acc
           else ring (i, j - 1, [at (i, j), at (i + 1, j), at (i + 1, j + 1), at (i, j + 1)] :: acc)
         fun rings (i, acc) = if i < 0 then acc else rings (i - 1, ring (i, minor - 1, acc))
       in { verts = verts, faces = rings (major - 1, []) } end
       handle Overflow => raise Mesh "torus: too large"
            | Size => raise Mesh "torus: too large")

  (* ---- topology ------------------------------------------------------ *)

  fun numEdges (m : mesh) = #nE (build m)

  fun eulerCharacteristic (m : mesh) =
    let val t = build m in #nV t - #nE t + #nF t end

  fun edgesOf (t : topo) (f : int -> 'a) : 'a list =
    let
      fun go (i, acc) =
        if i < 0 then acc else go (i - 1, f (Array.sub (#sortedE t, i)) :: acc)
    in go (#nE t - 1, []) end

  fun edges (m : mesh) =
    let val t = build m
    in edgesOf t (fn e => (Array.sub (#eLo t, e), Array.sub (#eHi t, e))) end

  fun edgeFaceCounts (m : mesh) =
    let val t = build m
    in edgesOf t (fn e => ((Array.sub (#eLo t, e), Array.sub (#eHi t, e)), Array.sub (#eCount t, e))) end

  fun allEdges (t : topo) (p : int -> bool) =
    let fun go e = e >= #nE t orelse (p e andalso go (e + 1)) in go 0 end

  fun closedT (t : topo) = allEdges t (fn e => Array.sub (#eCount t, e) = 2)

  fun isClosed (m : mesh) = closedT (build m)

  (* array union-find with path halving *)
  fun ufNew n = Array.tabulate (n, fn i => i)
  fun ufFind (p, i) =
    let val pi = Array.sub (p, i)
    in if pi = i then i
       else let val g = Array.sub (p, pi) in Array.update (p, i, g); ufFind (p, g) end
    end
  fun ufUnion (p, a, b) =
    let val ra = ufFind (p, a) val rb = ufFind (p, b)
    in if ra = rb then () else if ra < rb then Array.update (p, rb, ra) else Array.update (p, ra, rb) end

  (* Around a vertex the incident edges are nodes and the incident face corners
     are links between them; the faces form a single fan exactly when that
     graph is connected. Node (e, v) is 2e, or 2e + 1 when v is the larger end. *)
  fun manifoldT (t : topo) =
    allEdges t (fn e => Array.sub (#eCount t, e) <= 2) andalso
    let
      val nE = #nE t
      fun node (e, v) = if Array.sub (#eLo t, e) = v then 2 * e else 2 * e + 1
      val p = ufNew (2 * nE)
      val () = for (0, #nH t) (fn h =>
        let val v = Array.sub (#org t, h)
        in ufUnion (p, node (Array.sub (#he t, h), v), node (Array.sub (#he t, prevH t h), v)) end)
      val roots = Array.array (#nV t, 0)
      val () = for (0, 2 * nE) (fn n =>
        if ufFind (p, n) = n
        then inc (roots, if n mod 2 = 0 then Array.sub (#eLo t, n div 2)
                         else Array.sub (#eHi t, n div 2))
        else ())
    in Array.all (fn c => c <= 1) roots end

  fun isManifold (m : mesh) = manifoldT (build m)

  fun isOriented (m : mesh) =
    let
      val t = build m
      val fwd = Array.array (#nE t, 0)
      val bwd = Array.array (#nE t, 0)
      val () = for (0, #nH t) (fn h =>
        let val e = Array.sub (#he t, h)
        in if Array.sub (#org t, h) = Array.sub (#eLo t, e) then inc (fwd, e) else inc (bwd, e) end)
    in Array.all (fn c => c <= 1) fwd andalso Array.all (fn c => c <= 1) bwd end

  fun componentsT (t : topo) =
    let
      val p = ufNew (#nV t)
      val used = Array.array (#nV t, false)
      val () = for (0, #nH t) (fn h =>
        (Array.update (used, Array.sub (#org t, h), true);
         ufUnion (p, Array.sub (#org t, h), Array.sub (#dst t, h))))
      fun count (v, n) =
        if v >= #nV t then n
        else count (v + 1, if Array.sub (used, v) andalso ufFind (p, v) = v then n + 1 else n)
    in count (0, 0) end

  fun components (m : mesh) = componentsT (build m)

  fun flipFace (a :: rest) = a :: List.rev rest
    | flipFace [] = []

  fun flip (m : mesh) : mesh =
    (check m; { verts = copyVerts m, faces = List.map flipFace (#faces m) })

  (* Breadth-first over faces across two-face edges. state: 0 unseen, 1 keep,
     2 reverse. Two half-edges of one edge run the same way exactly when they
     share an origin; then the two faces must differ in state. *)
  fun orientT (t : topo) : int array option =
    if not (allEdges t (fn e => Array.sub (#eCount t, e) <= 2)) then NONE
    else
      let
        val nF = #nF t
        val state = Array.array (nF, 0)
        val queue = Array.array (nF, 0)
        fun visit (f, h, hEnd, tail) =      (* SOME new tail, or NONE on a clash *)
          if h >= hEnd then SOME tail
          else
            let
              val e = Array.sub (#he t, h)
              val h1 = Array.sub (#eH1 t, e)
              val other = if h1 = h then Array.sub (#eH2 t, e) else h1
            in
              if other < 0 then visit (f, h + 1, hEnd, tail)
              else
                let
                  val g = Array.sub (#hf t, other)
                  val same = Array.sub (#org t, other) = Array.sub (#org t, h)
                  val sf = Array.sub (state, f)
                  val want = if same then 3 - sf else sf
                  val sg = Array.sub (state, g)
                in
                  if sg = 0
                  then (Array.update (state, g, want); Array.update (queue, tail, g);
                        visit (f, h + 1, hEnd, tail + 1))
                  else if sg = want then visit (f, h + 1, hEnd, tail)
                  else NONE
                end
            end
        fun drain (head, tail) =
          if head >= tail then true
          else
            let val f = Array.sub (queue, head)
            in case visit (f, Array.sub (#start t, f), Array.sub (#start t, f + 1), tail) of
                 NONE => false
               | SOME tail' => drain (head + 1, tail')
            end
        fun seeds f =
          f >= nF orelse
          (if Array.sub (state, f) <> 0 then seeds (f + 1)
           else (Array.update (state, f, 1); Array.update (queue, 0, f);
                 drain (0, 1) andalso seeds (f + 1)))
      in if seeds 0 then SOME state else NONE end

  fun orient (m : mesh) : mesh option =
    case orientT (build m) of
      NONE => NONE
    | SOME state =>
        let
          fun go (_, [], acc) = List.rev acc
            | go (i, f :: fs, acc) =
                go (i + 1, fs, (if Array.sub (state, i) = 2 then flipFace f else f) :: acc)
        in SOME { verts = copyVerts m, faces = go (0, #faces m, []) } end

  fun genus (m : mesh) : int option =
    let val t = build m
    in
      if closedT t andalso manifoldT t andalso isSome (orientT t)
      then
        let
          val used = Array.array (#nV t, false)
          val () = for (0, #nH t) (fn h => Array.update (used, Array.sub (#org t, h), true))
          val v = Array.foldl (fn (u, n) => if u then n + 1 else n) 0 used
          val chi = v - #nE t + #nF t
        in SOME ((2 * componentsT t - chi) div 2) end
      else NONE
    end

  fun boundaryLoops (m : mesh) : int list list =
    let
      val t = build m
      val nV = #nV t
      val b1 = Array.array (nV, ~1)
      val b2 = Array.array (nV, ~1)
      val deg = Array.array (nV, 0)
      fun note (v, e) =
        ((case Array.sub (deg, v) of
            0 => Array.update (b1, v, e)
          | 1 => Array.update (b2, v, e)
          | _ => ());
         inc (deg, v))
      fun isB e = Array.sub (#eCount t, e) = 1
      val () = for (0, #nE t) (fn e =>
        if isB e then (note (Array.sub (#eLo t, e), e); note (Array.sub (#eHi t, e), e)) else ())
      val () = for (0, nV) (fn v =>
        let val d = Array.sub (deg, v)
        in if d = 0 orelse d = 2 then ()
           else raise Mesh ("boundaryLoops: vertex " ^ Int.toString v ^ " is on "
                            ^ Int.toString d ^ " boundary edges")
        end)
      val seen = Array.array (#nE t, false)
      fun walk (a, cur, e, acc) =
        if cur = a then List.rev acc
        else
          let
            val e' = if Array.sub (b1, cur) = e then Array.sub (b2, cur) else Array.sub (b1, cur)
            val () = Array.update (seen, e', true)
            val nxt = if Array.sub (#eLo t, e') = cur then Array.sub (#eHi t, e')
                      else Array.sub (#eLo t, e')
          in walk (a, nxt, e', cur :: acc) end
      fun scan (h, loops) =
        if h >= #nH t then List.rev loops
        else
          let val e = Array.sub (#he t, h)
          in if isB e andalso not (Array.sub (seen, e))
             then (Array.update (seen, e, true);
                   scan (h + 1, walk (Array.sub (#org t, h), Array.sub (#dst t, h), e,
                                      [Array.sub (#org t, h)]) :: loops))
             else scan (h + 1, loops)
          end
    in scan (0, []) end

  (* ---- geometry ------------------------------------------------------ *)

  fun corner (m : mesh) i : vertex =
    let val vs = #verts m
    in if i < 0 orelse i >= Array.length vs
       then raise Mesh ("vertex index " ^ Int.toString i ^ " out of range")
       else Array.sub (vs, i)
    end

  fun add3 ((ax, ay, az), (bx, by, bz)) : real * real * real = (ax + bx, ay + by, az + bz)

  (* Newell's method (Sutherland, Sproull and Schumacker 1974; also Graphics
     Gems III, "Newell's method for computing the plane equation of a
     polygon"), taken relative to the first corner: the sum of the cross
     products of consecutive fan edges, i.e. twice the face's vector area. *)
  (* It is split into an offset pass and a summing pass on purpose: with both in
     one loop, Poly/ML 5.9.2 on arm64 compiles some orders of the operands and
     stops with an internal error on others. *)
  fun offset (m : mesh, p0 : vertex) (i : int) : real * real * real = vsub (corner m i) p0

  (* q is the next offset, p the one before it, acc the sum so far *)
  fun newellStep (q, (p, acc)) = (q, add3 (acc, cross p q))

  fun newell (m : mesh) (f : face) : real * real * real =
    case f of
      a :: b :: (more as _ :: _) =>
        let
          val off = offset (m, corner m a)
          val first = off b
        in #2 (List.foldl newellStep (first, (0.0, 0.0, 0.0)) (List.map off more)) end
    | _ => raise Mesh "face has fewer than 3 vertices"

  fun faceCentroid (m : mesh) (f : face) : vertex =
    let
      fun go ([], k, (sx, sy, sz)) =
            if k = 0 then raise Mesh "face has no vertices"
            else { x = sx / real k, y = sy / real k, z = sz / real k }
        | go (i :: is, k, acc) =
            let val { x, y, z } = corner m i in go (is, k + 1, add3 (acc, (x, y, z))) end
    in go (f, 0, (0.0, 0.0, 0.0)) end

  fun faceArea (m : mesh) (f : face) : real = 0.5 * len3 (newell m f)

  fun unit3 (v as (a, b, c)) : vertex =
    let val l = len3 v
    in if l > 0.0 andalso Real.isFinite l
       then { x = posZero (a / l), y = posZero (b / l), z = posZero (c / l) }
       else { x = 0.0, y = 0.0, z = 0.0 }
    end

  fun windingNormal (m : mesh) (f : face) : vertex = unit3 (newell m f)

  fun area (m : mesh) : real =
    (check m; List.foldl (fn (f, s) => s + faceArea m f) 0.0 (#faces m))

  (* Divergence theorem: a closed surface's volume is the sum over its
     triangles (p, q, r) of p . (q x r) / 6. Each face is cut into a fan. *)
  fun fanFold (m : mesh) (step : vertex * vertex * vertex * 'a -> 'a) (init : 'a) : 'a =
    let
      fun face (f, acc) =
        case f of
          a :: b :: rest =>
            let
              val p0 = corner m a
              fun go (_, [], acc) = acc
                | go (p, i :: is, acc) =
                    let val q = corner m i in go (q, is, step (p0, p, q, acc)) end
            in go (corner m b, rest, acc) end
        | _ => acc
    in List.foldl face init (#faces m) end

  fun triple ({ x = px, y = py, z = pz } : vertex, q : vertex, r : vertex) : real =
    let val (cx, cy, cz) = cross (#x q, #y q, #z q) (#x r, #y r, #z r)
    in px * cx + py * cy + pz * cz end

  fun signedVolume (m : mesh) : real =
    (check m; fanFold m (fn (p, q, r, s) => s + triple (p, q, r)) 0.0 / 6.0)

  fun centroid (m : mesh) : vertex =
    if numVerts m = 0 then raise Mesh "centroid: mesh has no vertices"
    else case centroidOf (#verts m) of (x, y, z) => { x = x, y = y, z = z }

  fun volumeCentroid (m : mesh) : vertex option =
    let
      val () = check m
      fun step (p : vertex, q : vertex, r : vertex, (v, sx, sy, sz)) =
        let val d = triple (p, q, r)
        in ( v + d, sx + d * (#x p + #x q + #x r), sy + d * (#y p + #y q + #y r)
           , sz + d * (#z p + #z q + #z r) ) end
      val (v, sx, sy, sz) = fanFold m step (0.0, 0.0, 0.0, 0.0)
      (* tetrahedron (origin, p, q, r): volume d/6, centroid (p + q + r)/4 *)
      val k = 4.0 * v
    in
      if Real.== (v, 0.0) orelse not (Real.isFinite v) then NONE
      else SOME { x = sx / k, y = sy / k, z = sz / k }
    end

  (* x is the next coordinate, a the running extreme. Written out because
     Real.min and Real.max may return either argument for 0.0 and ~0.0, and
     compilers differ; here the first of equal values stays. NaN is skipped. *)
  fun lower (x : real, a : real) = if x < a orelse Real.isNan a then x else a
  fun upper (x : real, a : real) = if x > a orelse Real.isNan a then x else a

  fun bbox (m : mesh) : { min : vertex, max : vertex } option =
    let val vs = #verts m
    in
      if Array.length vs = 0 then NONE
      else
        let
          val first = Array.sub (vs, 0)
          fun lo ({ x, y, z } : vertex, { x = a, y = b, z = c } : vertex) : vertex =
            { x = lower (x, a), y = lower (y, b), z = lower (z, c) }
          fun hi ({ x, y, z } : vertex, { x = a, y = b, z = c } : vertex) : vertex =
            { x = upper (x, a), y = upper (y, b), z = upper (z, c) }
        in SOME { min = Array.foldl lo first vs, max = Array.foldl hi first vs } end
    end

  fun vertexNormals (m : mesh) : vertex array =
    let
      val () = check m
      val n = numVerts m
      val sx = Array.array (n, 0.0)
      val sy = Array.array (n, 0.0)
      val sz = Array.array (n, 0.0)
      val () = List.app (fn f =>
        let val (a, b, c) = newell m f
        in List.app (fn i => (radd (sx, i, a); radd (sy, i, b); radd (sz, i, c))) f end) (#faces m)
    in Array.tabulate (n, fn i => unit3 (Array.sub (sx, i), Array.sub (sy, i), Array.sub (sz, i))) end

  (* ---- editing ------------------------------------------------------- *)

  fun mapVerts (g : vertex -> vertex) (m : mesh) : mesh =
    let val () = check m
        val vs = #verts m
    in { verts = Array.tabulate (Array.length vs, fn i => g (Array.sub (vs, i))), faces = #faces m } end

  fun translate ({ x = dx, y = dy, z = dz } : vertex) (m : mesh) : mesh =
    mapVerts (fn { x, y, z } => { x = x + dx, y = y + dy, z = z + dz }) m

  fun scale ({ x = kx, y = ky, z = kz } : vertex) (m : mesh) : mesh =
    mapVerts (fn { x, y, z } => { x = x * kx, y = y * ky, z = z * kz }) m

  fun merge (a : mesh, b : mesh) : mesh =
    let
      val () = check a
      val () = check b
      val na = numVerts a
      val nb = numVerts b
      val verts = Array.tabulate (na + nb, fn i =>
        if i < na then Array.sub (#verts a, i) else Array.sub (#verts b, i - na))
      val shifted = List.map (fn f => List.map (fn i => i + na) f) (#faces b)
    in { verts = verts, faces = List.revAppend (List.rev (#faces a), shifted) } end

  (* Keep the vertices flagged in `keep`, renumber the faces through `target`
     (old index -> kept old index) and tidy each face. *)
  fun renumber (m : mesh, keep : bool array, target : int array, tidy : bool) : mesh =
    let
      val nV = numVerts m
      val newIx = Array.array (nV, ~1)
      fun number (i, k) =
        if i >= nV then k
        else if Array.sub (keep, i) then (Array.update (newIx, i, k); number (i + 1, k + 1))
        else number (i + 1, k)
      val nNew = number (0, 0)
      val verts =
        if nNew = 0 then Array.fromList []
        else
          let val out = Array.array (nNew, Array.sub (#verts m, 0))
          in for (0, nV) (fn i =>
               if Array.sub (keep, i)
               then Array.update (out, Array.sub (newIx, i), Array.sub (#verts m, i)) else ());
             out
          end
      fun ix i = Array.sub (newIx, Array.sub (target, i))
      val stamp = Array.array (nNew, ~1)
      (* drop corners equal to their predecessor, cyclically *)
      fun squeeze f =
        case List.map ix f of
          [] => []
        | first :: rest =>
            let
              fun go (_, [], acc) = acc
                | go (p, v :: vs, acc) = if v = p then go (p, vs, acc) else go (v, vs, v :: acc)
            in case go (first, rest, [first]) of
                 (racc as last :: more) =>
                   List.rev (if last = first andalso not (null more) then more else racc)
               | [] => []
            end
      fun sound (fi, f) =
        let
          fun go ([], k) = k >= 3
            | go (v :: vs, k) =
                Array.sub (stamp, v) <> fi andalso (Array.update (stamp, v, fi); go (vs, k + 1))
        in go (f, 0) end
      fun faces (_, [], acc) = List.rev acc
        | faces (fi, f :: fs, acc) =
            if tidy
            then let val g = squeeze f
                 in faces (fi + 1, fs, if sound (fi, g) then g :: acc else acc) end
            else faces (fi + 1, fs, List.map ix f :: acc)
    in { verts = verts, faces = faces (0, #faces m, []) } end

  fun compact (m : mesh) : mesh =
    let
      val () = check m
      val nV = numVerts m
      val keep = Array.array (nV, false)
      val () = List.app (List.app (fn i => Array.update (keep, i, true))) (#faces m)
    in renumber (m, keep, Array.tabulate (nV, fn i => i), false) end

  fun sumSq (dx, dy, dz) : real = dx * dx + dy * dy + dz * dz

  (* Vertices are binned into cubic cells of side 2 tol (for tol = 0, one cell
     per distinct position). A vertex can only be within tol of kept vertices
     in its own or the 26 surrounding cells (the cells are twice as wide as
     they need be, so rounding in the division cannot hide a neighbour), and a
     cell holds a bounded number of kept vertices, since those are pairwise
     more than tol apart. Cells are found by binary search in the sorted cell
     list. A vertex with a NaN or infinite coordinate is never welded.

     When the quotient overflows, tol is so far below the spacing of reals
     near the coordinate that only an equal coordinate is within it, so the
     coordinate itself serves as the cell number. Such a cell may coincide
     with an ordinary one, which is harmless: cells only select candidates. *)
  fun cellKey (tol : real, side : real) (c : real) : real =
    if tol > 0.0
    then let val q = c / side in if Real.isFinite q then Real.realFloor q else c end
    else c

  (* Whether p and q are within tol. The square of a tolerance outside
     1e-150 .. 1e150 could underflow or overflow, so the differences are then
     measured in units of tol. *)
  fun withinTol (tol : real) ({ x = a, y = b, z = c } : vertex, { x, y, z } : vertex) : bool =
    if Real.== (tol, 0.0) orelse (tol >= 1E~150 andalso tol <= 1E150)
    then sumSq (a - x, b - y, c - z) <= tol * tol
    else sumSq ((a - x) / tol, (b - y) / tol, (c - z) / tol) <= 1.0

  fun weld (tol : real) (m : mesh) : mesh =
    let
      val () = if Real.isFinite tol andalso tol >= 0.0 then ()
               else raise Mesh "weld: tolerance must be finite and not negative"
      val () = check m
      val verts = #verts m
      val nV = Array.length verts
      val side = if Real.isFinite (2.0 * tol) then 2.0 * tol else tol
      val cell = cellKey (tol, side)
      val kx = Array.tabulate (nV, fn i => cell (#x (Array.sub (verts, i))))
      val ky = Array.tabulate (nV, fn i => cell (#y (Array.sub (verts, i))))
      val kz = Array.tabulate (nV, fn i => cell (#z (Array.sub (verts, i))))
      fun finite i = Real.isFinite (Array.sub (kx, i)) andalso Real.isFinite (Array.sub (ky, i))
                     andalso Real.isFinite (Array.sub (kz, i))
      (* order of vertex i's cell against the cell (x, y, z) *)
      fun cmp (i, x : real, y : real, z : real) : order =
        let val a = Array.sub (kx, i) val b = Array.sub (ky, i) val c = Array.sub (kz, i)
        in if a < x then LESS else if a > x then GREATER
           else if b < y then LESS else if b > y then GREATER
           else if c < z then LESS else if c > z then GREATER else EQUAL
        end
      fun cmpV (i, j) = cmp (i, Array.sub (kx, j), Array.sub (ky, j), Array.sub (kz, j))
      val nFin = let fun go (i, n) = if i >= nV then n else go (i + 1, if finite i then n + 1 else n)
                 in go (0, 0) end
      val ids = Array.array (nFin, 0)
      val _ = let fun go (i, k) = if i >= nV then k
                       else if finite i then (Array.update (ids, k, i); go (i + 1, k + 1))
                       else go (i + 1, k)
              in go (0, 0) end
      val () = sortArray (fn (a, b) => cmpV (a, b) <> GREATER) ids
      (* one sample vertex per distinct cell, in sorted order *)
      val cellOf = Array.array (nV, ~1)
      val sample = Array.array (nFin, 0)
      fun cells (i, n) =
        if i >= nFin then n
        else
          let
            val v = Array.sub (ids, i)
            val fresh = n = 0 orelse cmpV (Array.sub (sample, n - 1), v) <> EQUAL
            val n = if fresh then (Array.update (sample, n, v); n + 1) else n
          in Array.update (cellOf, v, n - 1); cells (i + 1, n) end
      val nC = cells (0, 0)
      fun findCell (x, y, z) =
        let
          fun go (lo, hi) =
            if lo >= hi then ~1
            else
              let val mid = (lo + hi) div 2
              in case cmp (Array.sub (sample, mid), x, y, z) of
                   LESS => go (mid + 1, hi)
                 | GREATER => go (lo, mid)
                 | EQUAL => mid
              end
        in go (0, nC) end
      val kept = Array.array (nC, [] : int list)
      val target = Array.tabulate (nV, fn i => i)
      val keep = Array.array (nV, true)
      val offs = if tol > 0.0 then [~1.0, 0.0, 1.0] else [0.0]
      val within = withinTol tol
      fun near (i, j) = within (Array.sub (verts, i), Array.sub (verts, j))
      fun best (v, c, b) =
        if c < 0 then b
        else List.foldl (fn (r, b) => if r < b andalso near (v, r) then r else b) b (Array.sub (kept, c))
      fun place v =
        if Array.sub (cellOf, v) < 0 then ()
        else
          let
            val x = Array.sub (kx, v) val y = Array.sub (ky, v) val z = Array.sub (kz, v)
            val b = List.foldl (fn (dx, b) =>
                      List.foldl (fn (dy, b) =>
                        List.foldl (fn (dz, b) => best (v, findCell (x + dx, y + dy, z + dz), b))
                                   b offs) b offs) nV offs
          in
            if b < nV then (Array.update (target, v, b); Array.update (keep, v, false))
            else let val c = Array.sub (cellOf, v)
                 in Array.update (kept, c, v :: Array.sub (kept, c)) end
          end
      val () = for (0, nV) place
    in renumber (m, keep, target, true) end

  fun fanOf (f : int list) (mk : int * int * int -> 'a) (acc : 'a list) : 'a list =
    case f of
      a :: b :: rest =>
        let fun go (_, [], acc) = acc
              | go (p, q :: qs, acc) = go (q, qs, mk (a, p, q) :: acc)
        in go (b, rest, acc) end
    | _ => acc

  fun triangles (m : mesh) : (int * int * int) list =
    (check m; List.rev (List.foldl (fn (f, acc) => fanOf f (fn t => t) acc) [] (#faces m)))

  fun triangulate (m : mesh) : mesh =
    (check m;
     { verts = copyVerts m
     , faces = List.rev (List.foldl (fn (f, acc) => fanOf f (fn (a, b, c) => [a, b, c]) acc)
                                    [] (#faces m)) })

  (* ---- subdivision --------------------------------------------------- *)

  (* The quads of one split: corner, next edge point, face point, previous
     edge point, in the face and corner order `subdivide` uses. *)
  fun splitFaces (t : topo) : face list =
    let
      val nV = #nV t
      val base = nV + #nE t
      fun go (h, acc) =
        if h < 0 then acc
        else go (h - 1, [ Array.sub (#org t, h), nV + Array.sub (#he t, h)
                        , base + Array.sub (#hf t, h), nV + Array.sub (#he t, prevH t h) ] :: acc)
    in go (#nH t - 1, []) end

  fun faceMean (t : topo, verts : vertex array, f : int) : vertex =
    let
      val h0 = Array.sub (#start t, f)
      val h1 = Array.sub (#start t, f + 1)
      fun go (h, (ax, ay, az)) =
        if h >= h1
        then let val k = real (h1 - h0) in { x = ax / k, y = ay / k, z = az / k } end
        else let val { x, y, z } = Array.sub (verts, Array.sub (#org t, h))
             in go (h + 1, (ax + x, ay + y, az + z)) end
    in go (h0, (0.0, 0.0, 0.0)) end

  fun splitOnce (m : mesh) : mesh =
    let
      val t = build m
      val verts = #verts m
      val nV = #nV t
      val nE = #nE t
      fun mid e =
        let val { x = x1, y = y1, z = z1 } = Array.sub (verts, Array.sub (#eLo t, e))
            val { x = x2, y = y2, z = z2 } = Array.sub (verts, Array.sub (#eHi t, e))
        in { x = (x1 + x2) / 2.0, y = (y1 + y2) / 2.0, z = (z1 + z2) / 2.0 } end
    in
      { verts = Array.tabulate (nV + nE + #nF t, fn i =>
          if i < nV then Array.sub (verts, i)
          else if i < nV + nE then mid (i - nV)
          else faceMean (t, verts, i - nV - nE))
      , faces = splitFaces t }
    end

  (* Whether h half-edges stay within sizeLimit when quadrupled n times. *)
  fun levelsFit (n : int, h : int) : bool =
    n = 0 orelse (h <= sizeLimit div 4 andalso levelsFit (n - 1, 4 * h))

  (* A mesh without faces is the same after any number of levels. *)
  fun iterate (name : string) (step : mesh -> mesh) (n : int) (m : mesh) : mesh =
    if n < 0 then raise Mesh (name ^ ": negative level count")
    else
      let
        val () = check m
        val n = if null (#faces m) then 0 else n
        val h = List.foldl (fn (f, s) => s + List.length f) 0 (#faces m)
        fun go (0, m) = m | go (k, m) = go (k - 1, step m)
      in
        if levelsFit (n, h) then go (n, { verts = copyVerts m, faces = #faces m })
        else raise Mesh (name ^ ": too many levels")
      end

  fun subdivideN n m = iterate "subdivideN" splitOnce n m

  (* Catmull and Clark, "Recursively generated B-spline surfaces on arbitrary
     topological meshes", Computer-Aided Design 10(6), 1978:
       face point   = mean of the face's corners
       edge point   = (both ends + both face points) / 4
       vertex point = (F + 2R + (n - 3) P) / n, with F the mean of the n
                      surrounding face points and R the mean of the n
                      surrounding edge midpoints.
     Boundary rules as in DeRose, Kass and Truong, "Subdivision surfaces in
     character animation", SIGGRAPH 1998: a boundary edge point is the edge
     midpoint and a boundary vertex becomes (a + 6P + b) / 8 for its two
     boundary neighbours a and b. A vertex on other than two boundary edges
     stays where it is, as does a vertex on no face. *)
  type acc3 = { ax : real array, ay : real array, az : real array, n : int array }

  fun acc3 k : acc3 =
    { ax = Array.array (k, 0.0), ay = Array.array (k, 0.0), az = Array.array (k, 0.0)
    , n = Array.array (k, 0) }

  fun accAdd (a : acc3, i, { x, y, z } : vertex) =
    (radd (#ax a, i, x); radd (#ay a, i, y); radd (#az a, i, z); inc (#n a, i))

  fun accSum (a : acc3, i) : vertex =
    { x = Array.sub (#ax a, i), y = Array.sub (#ay a, i), z = Array.sub (#az a, i) }

  fun accMean (a : acc3, i) : vertex =
    let val k = real (Array.sub (#n a, i))
    in { x = Array.sub (#ax a, i) / k, y = Array.sub (#ay a, i) / k, z = Array.sub (#az a, i) / k } end

  fun midOf (p : vertex, q : vertex) : vertex =
    { x = (#x p + #x q) / 2.0, y = (#y p + #y q) / 2.0, z = (#z p + #z q) / 2.0 }

  fun ccEdgePoint (p : vertex, q : vertex, s : vertex) : vertex =
    { x = (#x p + #x q + #x s) / 4.0, y = (#y p + #y q + #y s) / 4.0
    , z = (#z p + #z q + #z s) / 4.0 }

  fun ccInterior (n : real, f : vertex, r : vertex, p : vertex) : vertex =
    { x = (#x f + 2.0 * #x r + (n - 3.0) * #x p) / n
    , y = (#y f + 2.0 * #y r + (n - 3.0) * #y p) / n
    , z = (#z f + 2.0 * #z r + (n - 3.0) * #z p) / n }

  fun ccBoundary (s : vertex, p : vertex) : vertex =
    { x = (#x s + 6.0 * #x p) / 8.0, y = (#y s + 6.0 * #y p) / 8.0
    , z = (#z s + 6.0 * #z p) / 8.0 }

  fun ccOnce (m : mesh) : mesh =
    let
      val t = build m
      val verts = #verts m
      val nV = #nV t
      val nE = #nE t
      val nF = #nF t
      fun ends e = (Array.sub (#eLo t, e), Array.sub (#eHi t, e))
      val () = for (0, nE) (fn e =>
        if Array.sub (#eCount t, e) > 2
        then let val (a, b) = ends e
             in raise Mesh ("catmullClark: edge " ^ Int.toString a ^ "-" ^ Int.toString b
                            ^ " is on more than two faces") end
        else ())
      val facePt = Array.tabulate (nF, fn f => faceMean (t, verts, f))
      val edgeF = acc3 nE      (* per edge: sum of its face points *)
      val vertF = acc3 nV      (* per vertex: sum of its face points *)
      val () = for (0, #nH t) (fn h =>
        let val fp = Array.sub (facePt, Array.sub (#hf t, h))
        in accAdd (edgeF, Array.sub (#he t, h), fp); accAdd (vertF, Array.sub (#org t, h), fp) end)
      val vertM = acc3 nV      (* per vertex: sum of its edge midpoints *)
      val vertB = acc3 nV      (* per vertex: sum of its boundary neighbours *)
      val () = for (0, nE) (fn e =>
        let val (a, b) = ends e
            val pa = Array.sub (verts, a)
            val pb = Array.sub (verts, b)
            val mid = midOf (pa, pb)
        in accAdd (vertM, a, mid); accAdd (vertM, b, mid);
           if Array.sub (#eCount t, e) = 1
           then (accAdd (vertB, a, pb); accAdd (vertB, b, pa)) else ()
        end)
      fun edgePt e =
        let val (a, b) = ends e
            val pa = Array.sub (verts, a)
            val pb = Array.sub (verts, b)
        in if Array.sub (#eCount t, e) = 2 then ccEdgePoint (pa, pb, accSum (edgeF, e))
           else midOf (pa, pb)
        end
      fun vertPt v =
        let val p = Array.sub (verts, v)
            val n = Array.sub (#n vertM, v)
            val nb = Array.sub (#n vertB, v)
        in if n = 0 then p
           else if nb = 2 then ccBoundary (accSum (vertB, v), p)
           else if nb > 0 then p
           else ccInterior (real n, accMean (vertF, v), accMean (vertM, v), p)
        end
    in
      { verts = Array.tabulate (nV + nE + nF, fn i =>
          if i < nV then vertPt i
          else if i < nV + nE then edgePt (i - nV)
          else Array.sub (facePt, i - nV - nE))
      , faces = splitFaces t }
    end

  fun catmullClark (m : mesh) : mesh = ccOnce m
  fun catmullClarkN n m = iterate "catmullClarkN" ccOnce n m
end
