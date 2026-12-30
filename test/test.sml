(* Tests for sml-stringalgo: KMP / Z / Boyer-Moore / Rabin-Karp exact
   matching, Aho-Corasick multi-pattern search, and Manacher palindromes.
   Reference vectors are classic CLRS/GfG/CP-algorithms examples computed by
   hand; the three single-pattern matchers are also cross-checked against a
   naive scanner on many inputs and against each other. *)

structure Tests =
struct
  open Harness
  structure SA = Stringalgo

  (* ground-truth naive overlapping matcher *)
  fun naive pat text =
    let
      val m = String.size pat and n = String.size text
      fun at s =
        let fun go k = k >= m
                       orelse (String.sub (pat, k) = String.sub (text, s + k)
                               andalso go (k + 1))
        in go 0 end
    in
      if m = 0 then List.tabulate (n + 1, fn i => i)
      else if m > n then []
      else List.filter at (List.tabulate (n - m + 1, fn i => i))
    end

  fun pairToString (p, s) = "(" ^ Int.toString p ^ "," ^ Int.toString s ^ ")"
  fun pairsToString xs = "[" ^ String.concatWith "," (List.map pairToString xs) ^ "]"
  fun checkPairs name (expected, actual) =
    if expected = actual then (check name true)
    else (check (name ^ ": " ^ pairsToString expected ^ " <> " ^ pairsToString actual) false)

  fun runAll () =
    let
      val () = section "KMP: reference vectors"
      val () = checkIntList "AABA in AABAACAADAABAABA"
                 ([0,9,12], SA.kmp "AABA" "AABAACAADAABAABA")
      val () = checkIntList "overlapping aa in aaaa" ([0,1,2], SA.kmp "aa" "aaaa")
      val () = checkIntList "overlapping aaa in aaaaa" ([0,1,2], SA.kmp "aaa" "aaaaa")
      val () = checkIntList "ABAB in ABABAB (overlap)" ([0,2], SA.kmp "ABAB" "ABABAB")
      val () = checkIntList "ABABCABAB self-match" ([0], SA.kmp "ABABCABAB" "ABABCABAB")
      val () = checkIntList "ABABCABAB twice"
                 ([0,9], SA.kmp "ABABCABAB" "ABABCABABABABCABAB")
      val () = checkIntList "empty pattern -> all positions"
                 ([0,1,2,3], SA.kmp "" "abc")
      val () = checkIntList "pattern longer than text" ([], SA.kmp "abc" "ab")
      val () = checkIntList "absent pattern" ([], SA.kmp "xyz" "abcabc")
      val () = checkIntList "single char" ([0,2,4], SA.kmp "a" "ababa")

      val () = section "Z-function: reference vectors"
      val () = checkIntList "z aaabaab" ([7,2,1,0,2,1,0], SA.z "aaabaab")
      val () = checkIntList "z aaaaa" ([5,4,3,2,1], SA.z "aaaaa")
      val () = checkIntList "z abc" ([3,0,0], SA.z "abc")
      val () = checkIntList "z empty" ([], SA.z "")
      val () = checkIntList "z aabaab" ([6,1,0,3,1,0], SA.z "aabaab")
      val () = checkInt "z length = |s|" (11, List.length (SA.z "abracadabra"))

      val () = section "Boyer-Moore: reference vectors"
      val () = checkIntList "AABA in AABAACAADAABAABA"
                 ([0,9,12], SA.boyerMoore "AABA" "AABAACAADAABAABA")
      val () = checkIntList "overlapping aa in aaaa" ([0,1,2], SA.boyerMoore "aa" "aaaa")
      val () = checkIntList "ABAB in ABABAB (overlap)" ([0,2], SA.boyerMoore "ABAB" "ABABAB")
      val () = checkIntList "empty pattern -> all positions"
                 ([0,1,2,3], SA.boyerMoore "" "abc")
      val () = checkIntList "absent pattern" ([], SA.boyerMoore "xyz" "abcabc")
      val () = checkIntList "GCAGAGAG in GCATCGCAGAGAGTATACAGTACG"
                 ([5], SA.boyerMoore "GCAGAGAG" "GCATCGCAGAGAGTATACAGTACG")

      val () = section "Rabin-Karp: reference vectors"
      val () = checkIntList "AABA in AABAACAADAABAABA"
                 ([0,9,12], SA.rabinKarp "AABA" "AABAACAADAABAABA")
      val () = checkIntList "overlapping aa in aaaa" ([0,1,2], SA.rabinKarp "aa" "aaaa")
      val () = checkIntList "empty pattern -> all positions"
                 ([0,1,2,3], SA.rabinKarp "" "abc")
      val () = checkIntList "absent pattern" ([], SA.rabinKarp "xyz" "abcabc")
      val () = checkIntList "single char" ([0,2,4], SA.rabinKarp "a" "ababa")

      val () = section "Cross-check: kmp = boyerMoore = rabinKarp = naive"
      val cases =
        [("ABABCABAB","ABABCABABCABAB"), ("aa","aaaaaa"), ("ab","abababab"),
         ("abc","xxabcxxabcabc"), ("","hello"), ("a","aaaa"), ("zz","abcdz"),
         ("mississippi","mississippimississippi"), ("nan","banana"),
         ("ana","bananaananana"), ("xyz","xyzxyzxyz"), ("aab","aabaabaab"),
         ("longpattern","short"), ("end","the very end is the end"),
         ("\000\001","a\000\001b\000\001"), ("\255","\255\255\000\255")]
      val () =
        List.app
          (fn (p, t) =>
             let
               val g = naive p t
               val k = SA.kmp p t
               val b = SA.boyerMoore p t
               val r = SA.rabinKarp p t
             in
               check ("kmp=naive [" ^ p ^ "]") (k = g);
               check ("bm=naive [" ^ p ^ "]") (b = g);
               check ("rk=naive [" ^ p ^ "]") (r = g)
             end)
          cases

      val () = section "Aho-Corasick: reference vectors"
      val () = checkPairs "she/he/his/hers over ushers"
                 ([(1,1),(0,2),(3,2)],
                  SA.ahoCorasick ["he","she","his","hers"] "ushers")
      val () = checkPairs "single a over aaa"
                 ([(0,0),(0,1),(0,2)], SA.ahoCorasick ["a"] "aaa")
      val () = checkPairs "ab/ba over abab"
                 ([(0,0),(1,1),(0,2)], SA.ahoCorasick ["ab","ba"] "abab")
      val () = checkPairs "nested abc/bc/c over abc"
                 ([(0,0),(1,1),(2,2)], SA.ahoCorasick ["abc","bc","c"] "abc")
      val () = checkPairs "no patterns" ([], SA.ahoCorasick [] "abc")
      val () = checkPairs "absent pattern" ([], SA.ahoCorasick ["x","yz"] "abc")
      val () = checkPairs "empty patterns ignored"
                 ([(1,0)], SA.ahoCorasick ["","ab"] "abc")
      val () = checkPairs "overlapping aba"
                 ([(0,0),(0,2)], SA.ahoCorasick ["aba"] "ababa")

      val () = section "Aho-Corasick cross-check vs naive (per pattern)"
      val acCases =
        [(["he","she","his","hers"], "ushersheishis"),
         (["abc","bca","cab"], "abcabcabc"),
         (["aa","aaa"], "aaaaa")]
      fun naivePairs pats text =
        let
          val idx = List.tabulate (List.length pats, fn i => i)
          val raw =
            List.concat
              (ListPair.map
                 (fn (i, p) => List.map (fn s => (i, s)) (naive p text))
                 (idx, pats))
          (* keep only non-empty patterns, sort by (start, patIdx) *)
          val filtered =
            List.filter (fn (i, _) => String.size (List.nth (pats, i)) > 0) raw
          fun cmp ((p1,s1),(p2,s2)) =
            case Int.compare (s1,s2) of EQUAL => Int.compare (p1,p2) | o' => o'
          fun ins (x, []) = [x]
            | ins (x, y :: ys) = if cmp (x, y) = GREATER then y :: ins (x, ys) else x :: y :: ys
        in List.foldr (fn (x, acc) => ins (x, acc)) [] filtered end
      val () =
        List.app
          (fn (pats, text) =>
             check ("AC=naive over " ^ text)
                   (SA.ahoCorasick pats text = naivePairs pats text))
          acCases

      val () = section "Aho-Corasick: large and generated dictionaries"
      (* a table of 256 entries per pattern byte would need 2^31 slots here *)
      val huge = CharVector.tabulate (8388607, fn _ => #"a")
      val () = check "8388607-byte pattern, empty text"
                 ((SA.ahoCorasick [huge] "" = []) handle _ => false)
      (* linear congruential generator, small enough for a 32-bit int *)
      val seed = ref 1
      fun rand n = (seed := (!seed * 137 + 187) mod 65536; (!seed div 16) mod n)
      fun word (alphabet, len) =
        CharVector.tabulate (len, fn _ => String.sub (alphabet, rand (String.size alphabet)))
      fun generated (count, alphabet, maxLen, textLen) =
        let val pats = List.tabulate (count, fn _ => word (alphabet, rand (maxLen + 1)))
            val text = word (alphabet, textLen)
        in SA.ahoCorasick pats text = naivePairs pats text end
      val () = check "2000 patterns = naive" (generated (2000, "abcd", 8, 300))
      val () = check "duplicates, nesting, empties = naive"
                 (List.all (fn _ => generated (12, "ab", 5, 40)) (List.tabulate (50, fn i => i)))
      val () = check "bytes 0 and 255 = naive"
                 (List.all (fn _ => generated (6, "\000\255\128", 3, 40))
                           (List.tabulate (20, fn i => i)))

      val () = section "Manacher: reference vectors"
      val m1 = SA.manacher "babad"
      val () = checkString "babad longest" ("bab", #longest m1)
      val () = checkInt "babad start" (0, #start m1)
      val () = checkInt "babad length" (3, #length m1)
      val () = checkInt "babad radii length 2n+1" (11, List.length (#radii m1))
      val m2 = SA.manacher "cbbd"
      val () = checkString "cbbd longest" ("bb", #longest m2)
      val () = checkInt "cbbd start" (1, #start m2)
      val () = checkInt "cbbd length" (2, #length m2)
      val m3 = SA.manacher "a"
      val () = checkString "single char longest" ("a", #longest m3)
      val () = checkInt "single char length" (1, #length m3)
      val m4 = SA.manacher ""
      val () = checkString "empty longest" ("", #longest m4)
      val () = checkInt "empty length" (0, #length m4)
      val () = checkIntList "empty radii" ([0], #radii m4)
      val m5 = SA.manacher "abccba"
      val () = checkString "even palindrome whole" ("abccba", #longest m5)
      val () = checkInt "even palindrome length" (6, #length m5)
      val m6 = SA.manacher "forgeeksskeegfor"
      val () = checkString "geeksskeeg" ("geeksskeeg", #longest m6)
      val () = checkInt "geeksskeeg start" (3, #start m6)
      val () = checkInt "geeksskeeg length" (10, #length m6)
      val m7 = SA.manacher "aaaa"
      val () = checkString "aaaa longest" ("aaaa", #longest m7)

      val () = section "Manacher: length = max radius (property)"
      val () =
        List.app
          (fn s =>
             let val r = SA.manacher s
             in check ("max radii = length [" ^ s ^ "]")
                      (List.foldl Int.max 0 (#radii r) = #length r) end)
          ["", "a", "ab", "aba", "abba", "racecar", "banana", "noononon"]
    in
      Harness.run ()
    end

  val run = runAll
end
