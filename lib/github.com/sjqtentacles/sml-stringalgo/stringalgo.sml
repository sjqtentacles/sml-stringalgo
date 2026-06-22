(* stringalgo.sml - classic string matching/analysis over byte strings.

   Internally uses mutable arrays for preprocessing tables and the
   Aho-Corasick automaton; all of this is hidden behind the sealed structure,
   so every public function is a pure value: same inputs -> same outputs. *)

structure Stringalgo :> STRINGALGO =
struct

  fun ordAt (s, i) = Char.ord (String.sub (s, i))

  (* all positions 0..|text| inclusive: the empty pattern's match set *)
  fun allPositions n = List.tabulate (n + 1, fn i => i)

  (* stable merge sort on lists (basis-only; avoids SML/NJ ListMergeSort) *)
  fun mergeSort cmp xs =
    let
      fun merge ([], ys) = ys
        | merge (xs, []) = xs
        | merge (x :: xs, y :: ys) =
            if cmp (x, y) = GREATER then y :: merge (x :: xs, ys)
            else x :: merge (xs, y :: ys)
      fun split (z :: w :: rest) =
            let val (a, b) = split rest in (z :: a, w :: b) end
        | split rest = (rest, [])
    in
      case xs of
        [] => []
      | [x] => [x]
      | _ => let val (a, b) = split xs in merge (mergeSort cmp a, mergeSort cmp b) end
    end

  (* ---------------------------------------------------------------- *)
  (* Z-function                                                       *)
  (* ---------------------------------------------------------------- *)
  fun z s =
    let
      val n = String.size s
    in
      if n = 0 then []
      else
        let
          val zr = Array.array (n, 0)
          val l = ref 0 and r = ref 0
          fun step i =
            let
              val init = if i < !r then Int.min (!r - i, Array.sub (zr, i - !l)) else 0
              fun grow k = if i + k < n andalso ordAt (s, k) = ordAt (s, i + k)
                           then grow (k + 1) else k
              val zi = grow init
            in
              Array.update (zr, i, zi);
              if i + zi > !r then (l := i; r := i + zi) else ()
            end
          val () = Array.appi (fn (i, _) => if i >= 1 then step i else ()) zr
          val () = Array.update (zr, 0, n)   (* natural value: whole string *)
        in
          Array.foldr (op ::) [] zr
        end
    end

  (* ---------------------------------------------------------------- *)
  (* Knuth-Morris-Pratt                                               *)
  (* ---------------------------------------------------------------- *)
  fun prefixFn pat =
    let
      val m = String.size pat
      val pi = Array.array (m, 0)
      fun loop i =
        if i >= m then ()
        else
          let
            fun back k = if k > 0 andalso ordAt (pat, i) <> ordAt (pat, k)
                         then back (Array.sub (pi, k - 1)) else k
            val k0 = back (Array.sub (pi, i - 1))
            val k = if ordAt (pat, i) = ordAt (pat, k0) then k0 + 1 else k0
          in
            Array.update (pi, i, k); loop (i + 1)
          end
      val () = if m > 0 then loop 1 else ()
    in pi end

  fun kmp pat text =
    let
      val m = String.size pat
      val n = String.size text
    in
      if m = 0 then allPositions n
      else if m > n then []
      else
        let
          val pi = prefixFn pat
          fun scan (i, j, acc) =
            if i >= n then List.rev acc
            else
              let
                fun back k = if k > 0 andalso ordAt (text, i) <> ordAt (pat, k)
                             then back (Array.sub (pi, k - 1)) else k
                val j1 = back j
                val j2 = if ordAt (text, i) = ordAt (pat, j1) then j1 + 1 else j1
              in
                if j2 = m
                then scan (i + 1, Array.sub (pi, j2 - 1), (i - m + 1) :: acc)
                else scan (i + 1, j2, acc)
              end
        in scan (0, 0, []) end
    end

  (* ---------------------------------------------------------------- *)
  (* Boyer-Moore: bad-character + strong good-suffix                  *)
  (* ---------------------------------------------------------------- *)
  fun boyerMoore pat text =
    let
      val m = String.size pat
      val n = String.size text
    in
      if m = 0 then allPositions n
      else if m > n then []
      else
        let
          (* bad character: last index of each byte in pattern, else ~1 *)
          val badc = Array.array (256, ~1)
          fun fillBad i = if i >= m then ()
                          else (Array.update (badc, ordAt (pat, i), i); fillBad (i + 1))
          val () = fillBad 0

          (* strong good-suffix tables (classic 1-indexed bpos/shift) *)
          val shift = Array.array (m + 1, 0)
          val bpos = Array.array (m + 1, 0)
          fun strongSuffix () =
            let
              val i = ref m and j = ref (m + 1)
              val () = Array.update (bpos, m, m + 1)
            in
              while !i > 0 do
                (while !j <= m andalso ordAt (pat, !i - 1) <> ordAt (pat, !j - 1) do
                   (if Array.sub (shift, !j) = 0 then Array.update (shift, !j, !j - !i) else ();
                    j := Array.sub (bpos, !j));
                 i := !i - 1; j := !j - 1;
                 Array.update (bpos, !i, !j))
            end
          val () = strongSuffix ()
          val () =
            let val j = ref (Array.sub (bpos, 0))
            in
              Array.appi
                (fn (i, _) =>
                   (if Array.sub (shift, i) = 0 then Array.update (shift, i, !j) else ();
                    if i = !j then j := Array.sub (bpos, !j) else ()))
                shift
            end

          fun search (s, acc) =
            if s > n - m then List.rev acc
            else
              let
                fun mism j = if j >= 0 andalso ordAt (pat, j) = ordAt (text, s + j)
                             then mism (j - 1) else j
                val j = mism (m - 1)
              in
                if j < 0
                then search (s + Array.sub (shift, 0), s :: acc)
                else
                  let
                    val gs = Array.sub (shift, j + 1)
                    val bc = j - Array.sub (badc, ordAt (text, s + j))
                    val step = Int.max (1, Int.max (gs, bc))
                  in search (s + step, acc) end
              end
        in search (0, []) end
    end

  (* ---------------------------------------------------------------- *)
  (* Rabin-Karp: polynomial rolling hash with verification            *)
  (* ---------------------------------------------------------------- *)
  fun rabinKarp pat text =
    let
      val m = String.size pat
      val n = String.size text
    in
      if m = 0 then allPositions n
      else if m > n then []
      else
        let
          val base = 0w256 : Word.word
          fun hashOf (s, lo, len) =
            let
              fun go (k, h) = if k >= len then h
                              else go (k + 1, h * base + Word.fromInt (ordAt (s, lo + k)))
            in go (0, 0w0) end
          val hp = hashOf (pat, 0, m)
          (* base^(m-1) for removing the leading byte *)
          fun powGo (k, acc) = if k <= 0 then acc else powGo (k - 1, acc * base)
          val highPow = powGo (m - 1, 0w1)
          fun matchAt s =
            let fun go k = if k >= m then true
                           else ordAt (pat, k) = ordAt (text, s + k) andalso go (k + 1)
            in go 0 end
          fun roll (i, h, acc) =
            (* window starts at i; h is hash of text[i..i+m-1] *)
            let
              val acc' = if h = hp andalso matchAt i then i :: acc else acc
            in
              if i = n - m then List.rev acc'
              else
                let
                  val out = Word.fromInt (ordAt (text, i))
                  val inn = Word.fromInt (ordAt (text, i + m))
                  val h' = (h - out * highPow) * base + inn
                in roll (i + 1, h', acc') end
            end
        in roll (0, hashOf (text, 0, m), []) end
    end

  (* ---------------------------------------------------------------- *)
  (* Aho-Corasick multi-pattern matching                              *)
  (* ---------------------------------------------------------------- *)
  fun ahoCorasick pats text =
    let
      val pv = Vector.fromList pats
      val np = Vector.length pv
      val patLen = Vector.map String.size pv
      (* total real nodes bound: 1 + sum of (non-empty) pattern lengths *)
      val maxNodes = Vector.foldl (fn (s, a) => a + String.size s) 1 pv
      val goto = Array.array (maxNodes * 256, ~1)   (* flattened node*256+byte *)
      val fail = Array.array (maxNodes, 0)
      (* output: pattern indices ending exactly at this node *)
      val out = Array.array (maxNodes, [] : int list)
      val nodeCount = ref 1
      fun g (node, c) = Array.sub (goto, node * 256 + c)
      fun setG (node, c, v) = Array.update (goto, node * 256 + c, v)

      fun insert (pIdx, p) =
        if String.size p = 0 then ()   (* ignore empty patterns *)
        else
          let
            fun walk (node, k) =
              if k >= String.size p
              then Array.update (out, node, Array.sub (out, node) @ [pIdx])
              else
                let val c = ordAt (p, k)
                in
                  if g (node, c) = ~1
                  then (setG (node, c, !nodeCount); nodeCount := !nodeCount + 1) else ();
                  walk (g (node, c), k + 1)
                end
          in walk (0, 0) end
      val () = Vector.appi (fn (i, p) => insert (i, p)) pv

      (* BFS to build fail links and merge outputs. The automaton is completed
         to a full goto function: every (node, byte) has a defined successor
         (root self-loops on misses), so scanning never falls off. *)
      val () =
        let
          (* depth-1 nodes fail to root; collect them as the initial frontier *)
          fun initRoot (c, acc) =
            if c >= 256 then List.rev acc
            else
              (case g (0, c) of
                 ~1 => (setG (0, c, 0); initRoot (c + 1, acc))
               | s  => (Array.update (fail, s, 0); initRoot (c + 1, s :: acc)))
          (* process a node: returns the children discovered (next frontier) *)
          fun edges (node, c, kids) =
            if c >= 256 then List.rev kids
            else
              let val s = g (node, c)
              in
                if s = ~1
                then (setG (node, c, g (Array.sub (fail, node), c)); edges (node, c + 1, kids))
                else
                  let val f = g (Array.sub (fail, node), c)
                  in
                    Array.update (fail, s, f);
                    Array.update (out, s, Array.sub (out, s) @ Array.sub (out, f));
                    edges (node, c + 1, s :: kids)
                  end
              end
          fun bfs [] = ()
            | bfs (node :: rest) = bfs (rest @ edges (node, 0, []))
        in bfs (initRoot (0, [])) end

      (* scan text *)
      fun scan (i, node, acc) =
        if i >= String.size text then acc
        else
          let
            val node' = g (node, ordAt (text, i))
            val hits = List.map (fn p => (p, i - Vector.sub (patLen, p) + 1))
                                (Array.sub (out, node'))
          in scan (i + 1, node', hits @ acc) end
      val raw = scan (0, 0, [])
      (* dedupe + sort by (startPos, patternIndex) *)
      fun cmp ((p1, s1), (p2, s2)) =
        case Int.compare (s1, s2) of EQUAL => Int.compare (p1, p2) | o' => o'
      val sorted = mergeSort cmp raw
      fun dedup (x :: y :: rest) = if x = y then dedup (y :: rest) else x :: dedup (y :: rest)
        | dedup xs = xs
    in
      ignore np;
      dedup sorted
    end

  (* ---------------------------------------------------------------- *)
  (* Manacher: longest palindromic substring + radii                 *)
  (* ---------------------------------------------------------------- *)
  fun manacher text =
    let
      val n = String.size text
      val tlen = 2 * n + 1
      (* transform char at transform index k: even -> separator, odd -> text *)
      fun tchar k = if k mod 2 = 0 then ~1 else ordAt (text, (k - 1) div 2)
      val p = Array.array (tlen, 0)
      val center = ref 0 and right = ref 0
      fun step i =
        let
          val mirror = 2 * !center - i
          val init = if i < !right then Int.min (!right - i, Array.sub (p, mirror)) else 0
          fun grow k =
            if i - k - 1 >= 0 andalso i + k + 1 < tlen
               andalso tchar (i - k - 1) = tchar (i + k + 1)
            then grow (k + 1) else k
          val pi = grow init
        in
          Array.update (p, i, pi);
          if i + pi > !right then (center := i; right := i + pi) else ()
        end
      val () = if tlen > 0 then Array.appi (fn (i, _) => step i) p else ()
      (* find earliest center achieving the maximum radius *)
      val (bestC, bestLen) =
        Array.foldli
          (fn (i, pi, (bc, bl)) => if pi > bl then (i, pi) else (bc, bl))
          (0, 0) p
      val start = (bestC - bestLen) div 2
      val longest = if bestLen = 0 then "" else String.substring (text, start, bestLen)
    in
      { longest = longest, start = start, length = bestLen,
        radii = Array.foldr (op ::) [] p }
    end
end
