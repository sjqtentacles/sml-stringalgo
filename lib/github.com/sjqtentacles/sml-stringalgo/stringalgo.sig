(* stringalgo.sig

   Classic string-matching and string-analysis algorithms over `string`,
   treated as a sequence of bytes (each character compared by `Char.ord`,
   0..255). Pure Standard ML: no FFI, threads, clock or randomness, so the
   same inputs always produce the same outputs under MLton and Poly/ML.

   All indices are 0-based. "Match positions" are the 0-based start indices
   of occurrences of a pattern in a text, in increasing order; overlapping
   occurrences are all reported (e.g. "aa" in "aaaa" -> [0,1,2]).

   The empty pattern is taken to match at every position 0..|text|
   inclusive (|text|+1 occurrences), consistently across `kmp`, `boyerMoore`
   and `rabinKarp`, so the three agree on every input.

   `kmp`, `boyerMoore` and `rabinKarp` are three different exact-matching
   strategies that always return the identical list of match positions. *)

signature STRINGALGO =
sig
  (* Knuth-Morris-Pratt. `kmp pat text` -> all start positions. *)
  val kmp : string -> string -> int list

  (* Z-function of a string: `z s` returns a list `zs` of length |s| where
     zs[i] is the length of the longest substring starting at i that is also
     a prefix of s. By the natural definition zs[0] = |s|. *)
  val z : string -> int list

  (* Boyer-Moore (bad-character + strong good-suffix). Same results as kmp. *)
  val boyerMoore : string -> string -> int list

  (* Rabin-Karp (polynomial rolling hash, every hit verified). Same as kmp. *)
  val rabinKarp : string -> string -> int list

  (* Aho-Corasick multi-pattern search. `ahoCorasick pats text` returns
     (patternIndex, startPos) for every occurrence of every pattern, where
     patternIndex is the 0-based index of the matched pattern in `pats` and
     startPos is its 0-based start in `text`. Results are sorted ascending by
     (startPos, patternIndex). Empty patterns in `pats` are ignored. *)
  val ahoCorasick : string list -> string -> (int * int) list

  (* Manacher's algorithm: a longest palindromic substring plus the per-center
     radii over the standard separator-interleaved transform of length
     2|text|+1. `radii` has length 2|text|+1; radii[i] equals the length of the
     palindrome centered at transform position i (also its radius in the
     transform), and the longest palindrome in `text` has length
     `List.foldl Int.max 0 radii`. `longest` is the earliest longest
     palindromic substring, starting at `start` with the given `length`. *)
  val manacher : string -> { longest : string, start : int, length : int,
                             radii : int list }
end
