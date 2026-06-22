(* demo.sml - exact matching (KMP/Boyer-Moore/Rabin-Karp agree), the
   Z-function, Aho-Corasick multi-pattern search, and Manacher's longest
   palindrome. Deterministic: identical output on every run and both
   compilers. *)

structure SA = Stringalgo

fun ints xs = "[" ^ String.concatWith "," (List.map Int.toString xs) ^ "]"
fun pairs xs =
  "[" ^ String.concatWith ","
          (List.map (fn (a, b) => "(" ^ Int.toString a ^ "," ^ Int.toString b ^ ")") xs)
      ^ "]"

val () = print "Exact matching of \"ana\" in \"bananaananana\":\n"
val pat = "ana" and txt = "bananaananana"
val () = print ("  kmp        = " ^ ints (SA.kmp pat txt) ^ "\n")
val () = print ("  boyerMoore = " ^ ints (SA.boyerMoore pat txt) ^ "\n")
val () = print ("  rabinKarp  = " ^ ints (SA.rabinKarp pat txt) ^ "\n")

val () = print "\nZ-function of \"aaabaab\":\n"
val () = print ("  z = " ^ ints (SA.z "aaabaab") ^ "\n")

val () = print "\nAho-Corasick [\"he\",\"she\",\"his\",\"hers\"] over \"ushers\":\n"
val () = print ("  (patternIndex, startPos) = "
                ^ pairs (SA.ahoCorasick ["he","she","his","hers"] "ushers") ^ "\n")

val () = print "\nManacher longest palindromic substring:\n"
val () =
  List.app
    (fn s =>
       let val r = SA.manacher s
       in print ("  " ^ s ^ " -> \"" ^ #longest r ^ "\" (start "
                 ^ Int.toString (#start r) ^ ", length "
                 ^ Int.toString (#length r) ^ ")\n") end)
    ["babad", "cbbd", "forgeeksskeegfor"]
