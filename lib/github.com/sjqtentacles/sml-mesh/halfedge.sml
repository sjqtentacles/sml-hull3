structure HalfEdge :> HALF_EDGE =
struct
  type t =
    { verts : Mesh.vertex array
    , nV : int, nF : int, nH : int, nE : int
    , start : int array    (* nF + 1 *)
    , org : int array      (* nH *)
    , hf : int array       (* nH *)
    , tw : int array       (* nH, ~1 on the boundary *)
    , out : int array      (* nV, ~1 for a vertex on no face *)
    , val_ : int array     (* nV: edges at the vertex *)
    , bnd : bool array }   (* nV: on the boundary *)

  fun fail msg = raise Mesh.Mesh ("HalfEdge: " ^ msg)
  fun for (lo, hi) (f : int -> unit) = if lo >= hi then () else (f lo; for (lo + 1, hi) f)
  fun inc (a, i) = Array.update (a, i, Array.sub (a, i) + 1)

  fun nextRaw (start, hf) h =
    let val f = Array.sub (hf, h)
    in if h + 1 < Array.sub (start, f + 1) then h + 1 else Array.sub (start, f) end
  fun prevRaw (start, hf) h =
    let val f = Array.sub (hf, h)
    in if h > Array.sub (start, f) then h - 1 else Array.sub (start, f + 1) - 1 end

  (* stable counting sort of the ids in src by key, keys in 0 .. nKeys - 1 *)
  fun countSort (nKeys, key : int -> int, src : int array) : int array =
    let
      val n = Array.length src
      val cnt = Array.array (nKeys + 1, 0)
      val () = for (0, n) (fn i => inc (cnt, key (Array.sub (src, i)) + 1))
      val () = for (1, nKeys + 1) (fn i =>
                 Array.update (cnt, i, Array.sub (cnt, i) + Array.sub (cnt, i - 1)))
      val res = Array.array (n, 0)
      val () = for (0, n) (fn i =>
                 let val h = Array.sub (src, i)
                     val k = key h
                     val p = Array.sub (cnt, k)
                 in Array.update (res, p, h); Array.update (cnt, k, p + 1) end)
    in res end

  fun fromMesh (m : Mesh.mesh) : t =
    let
      val () = Mesh.check m
      val verts = #verts m
      val nV = Array.length verts
      val faces = List.map Mesh.faceVertices (#faces m)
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
      val next = nextRaw (start, hf)
      val prev = prevRaw (start, hf)
      fun dst h = Array.sub (org, next h)
      fun lo h = Int.min (Array.sub (org, h), dst h)
      fun hi h = Int.max (Array.sub (org, h), dst h)
      fun name h = Int.toString (lo h) ^ "-" ^ Int.toString (hi h)
      (* half-edges of one undirected edge become neighbours in ord *)
      val ord = countSort (nV, lo, countSort (nV, hi, Array.tabulate (nH, fn h => h)))
      val tw = Array.array (nH, ~1)
      fun same (i, j) =
        let val a = Array.sub (ord, i) val b = Array.sub (ord, j)
        in lo a = lo b andalso hi a = hi b end
      fun pair (i, nE) =
        if i >= nH then nE
        else if i + 1 < nH andalso same (i, i + 1)
        then
          let val a = Array.sub (ord, i) val b = Array.sub (ord, i + 1)
          in
            if i + 2 < nH andalso same (i, i + 2)
            then fail ("edge " ^ name a ^ " is on more than two faces")
            else if Array.sub (org, a) = Array.sub (org, b)
            then fail ("faces " ^ Int.toString (Array.sub (hf, a)) ^ " and "
                       ^ Int.toString (Array.sub (hf, b)) ^ " disagree in winding on edge " ^ name a)
            else (Array.update (tw, a, b); Array.update (tw, b, a); pair (i + 2, nE + 1))
          end
        else pair (i + 1, nE + 1)
      val nE = pair (0, 0)
      (* per vertex: outgoing count, and the outgoing half-edge to start from *)
      val deg = Array.array (nV, 0)
      val out = Array.array (nV, ~1)
      val bnd = Array.array (nV, false)
      val () = for (0, nH) (fn h =>
        let val v = Array.sub (org, h)
        in inc (deg, v);
           if Array.sub (tw, h) < 0
           then (Array.update (bnd, v, true); Array.update (out, v, h))
           else if Array.sub (out, v) < 0 then Array.update (out, v, h)
           else ()
        end)
      (* the walk around each vertex must meet all of its half-edges; it does
         not when the vertex joins two fans, open or closed *)
      val () = for (0, nV) (fn v =>
        let
          val h0 = Array.sub (out, v)
          fun walk (h, n) =
            let val t = Array.sub (tw, prev h)
            in if t < 0 orelse t = h0 then n else walk (t, n + 1) end
        in
          if h0 < 0 orelse walk (h0, 1) = Array.sub (deg, v) then ()
          else fail ("vertex " ^ Int.toString v ^ " joins more than one fan of faces")
        end)
      val val_ = Array.tabulate (nV, fn v =>
        Array.sub (deg, v) + (if Array.sub (bnd, v) then 1 else 0))
    in
      { verts = Array.tabulate (nV, fn i => Array.sub (verts, i))
      , nV = nV, nF = nF, nH = nH, nE = nE, start = start, org = org, hf = hf
      , tw = tw, out = out, val_ = val_, bnd = bnd }
    end

  fun numVerts (t : t) = #nV t
  fun numFaces (t : t) = #nF t
  fun numHalfEdges (t : t) = #nH t
  fun numEdges (t : t) = #nE t

  fun ckH (t : t) h = if h < 0 orelse h >= #nH t then fail "half-edge number out of range" else ()
  fun ckF (t : t) f = if f < 0 orelse f >= #nF t then fail "face number out of range" else ()
  fun ckV (t : t) v = if v < 0 orelse v >= #nV t then fail "vertex number out of range" else ()

  fun next (t : t) h = (ckH t h; nextRaw (#start t, #hf t) h)
  fun prev (t : t) h = (ckH t h; prevRaw (#start t, #hf t) h)
  fun twin (t : t) h =
    (ckH t h; let val x = Array.sub (#tw t, h) in if x < 0 then NONE else SOME x end)
  fun origin (t : t) h = (ckH t h; Array.sub (#org t, h))
  fun dest (t : t) h = (ckH t h; Array.sub (#org t, nextRaw (#start t, #hf t) h))
  fun faceOf (t : t) h = (ckH t h; Array.sub (#hf t, h))
  fun isBoundary (t : t) h = (ckH t h; Array.sub (#tw t, h) < 0)
  fun edgeFaces (t : t) h =
    (ckH t h;
     ( Array.sub (#hf t, h)
     , let val x = Array.sub (#tw t, h) in if x < 0 then NONE else SOME (Array.sub (#hf t, x)) end ))

  fun faceHalfEdge (t : t) f = (ckF t f; Array.sub (#start t, f))
  fun faceDegree (t : t) f = (ckF t f; Array.sub (#start t, f + 1) - Array.sub (#start t, f))
  fun position (t : t) v = (ckV t v; Array.sub (#verts t, v))

  (* Rotate about the origin of h: the previous half-edge of the face arrives
     at the vertex, and its twin leaves it again in the next face round. *)
  fun outgoing (t : t) v =
    let
      val () = ckV t v
      val h0 = Array.sub (#out t, v)
      val prev = prevRaw (#start t, #hf t)
      fun walk (h, acc) =
        let val x = Array.sub (#tw t, prev h)
        in if x < 0 orelse x = h0 then List.rev (h :: acc) else walk (x, h :: acc) end
    in if h0 < 0 then [] else walk (h0, []) end

  fun vertexHalfEdge (t : t) v =
    (ckV t v; let val h = Array.sub (#out t, v) in if h < 0 then NONE else SOME h end)

  fun vertexRing (t : t) v =
    let
      val () = ckV t v
      val h0 = Array.sub (#out t, v)
      val next = nextRaw (#start t, #hf t)
      val prev = prevRaw (#start t, #hf t)
      fun walk (h, acc) =
        let val acc = Array.sub (#org t, next h) :: acc
            val p = prev h
            val x = Array.sub (#tw t, p)
        in if x < 0 then List.rev (Array.sub (#org t, p) :: acc)
           else if x = h0 then List.rev acc
           else walk (x, acc)
        end
    in if h0 < 0 then [] else walk (h0, []) end

  fun vertexFaces (t : t) v = List.map (fn h => Array.sub (#hf t, h)) (outgoing t v)
  fun valence (t : t) v = (ckV t v; Array.sub (#val_ t, v))
  fun isBoundaryVertex (t : t) v = (ckV t v; Array.sub (#bnd t, v))

  fun toMesh (t : t) : Mesh.mesh =
    let
      fun face (f, h, acc) =
        if h < Array.sub (#start t, f) then acc else face (f, h - 1, Array.sub (#org t, h) :: acc)
      fun faces (f, acc) =
        if f < 0 then acc else faces (f - 1, face (f, Array.sub (#start t, f + 1) - 1, []) :: acc)
      fun verts (i, acc) = if i < 0 then acc else verts (i - 1, Array.sub (#verts t, i) :: acc)
    in Mesh.fromFaces (verts (#nV t - 1, []), faces (#nF t - 1, [])) end
end
