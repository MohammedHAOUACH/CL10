/-
What the two GPU companions measure as the internal link group of the root
(`LEAN/remedy_residuals.py`) and as the CP-word and little-group censuses
(`LEAN/limits_residuals.py`) — re-decided here as arithmetic on the booked
integer data, no float and no re-run.

The papers print these readings through the companions; this module adds the
kernel half of the same three facts, on data the books already carry. The
rebuild is the exporter's own: the internal group as the closure of the twenty
signed certified generators (`CL10.Data.rootGroupGensBook`), the CP census as
all words of lengths 1-4 over the ten generators, the little groups as the
stabilizers of the twelve booked face-shell nodes inside the rebuilt `O_h`
table. Every book is asserted by `LEAN/export_data.py` against the archived
artefact before emission and never re-typed here; the theorems below close the
books against the rebuilds (and against each other), the books naming their
naming theorem in their own doc-comment.

Statements that evaluate through the monomial or `Q(sqrt 5)` coordinate layer
run on the compiled evaluator (`native_decide`, the house budget 10 min per
site — the heaviest here are the 2048-element closure and the 11110-word
census); what touches no coordinate arithmetic — the books themselves, read
literally — stays kernel `decide`. The trace of the word layer is the certified
`Phi` embedding's trace, the Gaussian integer whose imaginary part is an
integer, hence decidable.
-/
import CL10.Data
import CL10.Basic
import CL10.Molien
import CL10.Openings

set_option maxRecDepth 60000

namespace CL10.Companions

open CL10.Molien

/-! ## The rebuilt internal link group of the root -/

/-- The twenty signed generators: the ten certified Clifford generators `CL10.Basic.h`,
each taken with both signs (`MonMat.neg`). -/
def signedGens : List MonMat := (List.finRange 10).flatMap fun a => [h a, -h a]

/-- One step of the closure fold: the elements built so far, and each of them
multiplied by the new generator `M`, inserted only when it is new — the insertion
keeps the list `Nodup` by construction. -/
def rootStep (acc : List MonMat) (M : MonMat) : List MonMat :=
  acc.foldl (fun out g => let y := g * M; if y ∈ out then out else y :: out) acc

/-- The internal link group of the root, rebuilt as the multiplicative closure of the
twenty signed generators, folded from the identity: `2048` distinct matrices, the order
`CL10.Data.rootGroupOrderBook` the artefact books. -/
def rootGroup : List MonMat := signedGens.foldl rootStep [1]

/-- `g ^ k` by iterated multiplication of the monomial layer. -/
def rootPow (M : MonMat) : Nat → MonMat
  | 0 => 1
  | k + 1 => M * rootPow M k

/-- The order of one element of the rebuilt group, found by running the power up from
`1` with fuel `4`: the first `k >= 1` with `g ^ k = 1` (the identity has order `1`). -/
def rootOrderSearch : Nat → Nat → MonMat → Nat
  | 0, _, _ => 0
  | f + 1, k, g => if rootPow g k = 1 then k else rootOrderSearch f (k + 1) g

/-- The order of one element of the rebuilt group; the search never runs out on it, the
booked image `[1, 2, 4]` being what `root_group_element_orders_match_the_book` decides. -/
def rootOrder (g : MonMat) : Nat := rootOrderSearch 4 1 g

/-- Insertion into a sorted list of distinct naturals (the house `insPair` shape, on the
orders alone). -/
def insSortedNat : Nat → List Nat → List Nat
  | x, [] => [x]
  | x, p :: t => if x == p then p :: t else if x < p then x :: p :: t else p :: insSortedNat x t

/-- The image of the element-order map on the rebuilt group, sorted. -/
def rootElementOrders : List Nat := (rootGroup.map rootOrder).foldr insSortedNat []

/-! ## The word layer of the CP census

All words of lengths 1, 2, 3 and 4 over the ten certified generators — the census
`LEAN/limits_residuals.py` walks, `10 + 100 + 1000 + 10000` words — with the product of a
word read through the certified monomial layer and its trace through the `Phi` embedding. -/

/-- The letter at index `n` (the ten certified generators, `CL10.Basic.h`). -/
def letterOf (n : Nat) : Fin 10 := ⟨n % 10, Nat.mod_lt _ (by decide)⟩

/-- The words of length `k` over the ten letters, in the census order. -/
def wordsOfLen (k : Nat) : List (List (Fin 10)) :=
  List.ofFn (n := 10 ^ k) fun j =>
    List.ofFn (n := k) fun i => letterOf (((j : Nat) / 10 ^ ((k : Nat) - 1 - (i : Nat))) % 10)

/-- The census: all words of lengths 1, 2, 3 and 4 — `11110` of them, the book
`CL10.Data.cpCensusWordsTestedBook`. -/
def wordsLe4 : List (List (Fin 10)) := (List.range 4).flatMap fun k => wordsOfLen (k + 1)

/-- The product of a word in the certified generators, in the order the word states it
(the shape of `CL10.Limits.prodSub`, over words that may repeat letters). -/
def monoWord (w : List (Fin 10)) : MonMat := w.foldl (fun acc a => acc * h a) 1

/-! ## The little groups of the twelve booked face-shell nodes

The stabilizer, inside the rebuilt `CL10.Data.octahedralMats` table (`CL10.Molien`'s
`Q(sqrt 5)` coordinate layer), of each node of the booked face shell
`CL10.Openings.faceShell` — the twelve nodes of the paper's Table 3, whose `per_node` rows
the artefact books equal. -/

/-- The booked node as a vector over `Q(sqrt 5)`: integer coordinates, zero `sqrt 5` part. -/
def sq5VecOf (t : Int × Int × Int) : List SQ5 := [(t.1, 0), (t.2.1, 0), (t.2.2, 0)]

/-- The matrix-vector action in these coordinates. -/
def sq5MatVec (A : Sq5Tab) (v : List SQ5) : List SQ5 :=
  List.ofFn (n := 3) fun i =>
    (List.ofFn (n := 3) fun k =>
      sq5Mul ((A.getD i []).getD k (0, 0)) (v.getD k (0, 0))).foldr sq5Add (0, 0)

/-- The elements of the booked `O_h` table fixing the booked node `t`: the little group of
the node. -/
def stabOf (t : Int × Int × Int) : List Sq5Tab :=
  octahedralMats.filter fun A => sq5MatVec A (sq5VecOf t) == sq5VecOf t

/-! ## The internal link group: the rebuild against the books -/

/-- The rebuild of the internal link group of the root closes on the booked order —
`CL10.Data.rootGroupOrderBook`, the `2048` the artefact books for the closure of the ten
signed generators (`CL10.Data.rootGroupGensBook`) — with no duplicate element. The
`Q(sqrt 5)`-free monomial layer: the compiled evaluator. -/
theorem root_group_rebuild_card_is_the_book :
    rootGroup.length = rootGroupOrderBook ∧ rootGroup.Nodup := by native_decide

/-- The image of the element-order map on the rebuilt group, sorted, is the booked
`[1, 2, 4]` — `CL10.Data.rootGroupElementOrdersBook`, the reading the artefact books in exact
integers; the orders found on the rebuild by running each element's power up from `1`. -/
theorem root_group_element_orders_match_the_book :
    rootElementOrders = rootGroupElementOrdersBook := by native_decide

/-- No element of the internal link group of the root has order 3 or order 5: the booked
image `[1, 2, 4]` contains neither — the artefact's `has_order_3` and `has_order_5` flags,
decided on the book itself. Kernel `decide`: a three-element list of literals. -/
theorem root_group_no_order_three_no_order_five :
    3 ∉ rootGroupElementOrdersBook ∧ 5 ∉ rootGroupElementOrdersBook := by decide

/-- The octahedral group `O_h` (order 48, `CL10.Molien.octahedral_group_card`) does not divide
the order of the internal link group of the root — so it is no subgroup of it. The
`oh_excluded_by_lagrange` booking of the artefact, decided on the booked order
`CL10.Data.rootGroupOrderBook` against the booked `48` this module's own table carries
(`CL10.Molien.octahedral_group_card`); kernel `decide`. -/
theorem lagrange_excludes_oh_from_root_group : ¬ (48 ∣ rootGroupOrderBook) := by decide

/-- The icosahedral rotation group `I` (order 60, `CL10.Molien.icosahedral_group_card`) does not
divide the order of the internal link group of the root either — the
`ih_excluded_by_lagrange` booking, decided on the booked order; kernel `decide`. -/
theorem lagrange_excludes_ih_from_root_group : ¬ (60 ∣ rootGroupOrderBook) := by decide

/-- The order of the internal link group of the root is `2 ^ 11`: the `is_2_group` booking of
the artefact, decided on the book `CL10.Data.rootGroupOrderBook`; kernel `decide`. -/
theorem root_group_is_two_to_eleven : rootGroupOrderBook = 2 ^ 11 := by decide

/-! ## The CP word census: the whole 11110, not only the 1024 basis words -/

/-- No word of the census carries an imaginary trace: over all `11110` words of lengths 1-4 the
imaginary part of the trace is exactly `0` — the book `CL10.Data.cpCensusImaginaryBook`, the
reading `LEAN/limits_residuals.py` books as `with_imaginary_trace`. It extends
`CL10.Limits.no_imaginary_word_trace`, which decides only the `1024` square-free basis words. -/
theorem cp_word_census_imaginary_zero :
    ∀ w ∈ wordsLe4, (Φ (monoWord w)).trace.im = 0 := by native_decide

/-- The number of census words with nonzero trace is the book
`CL10.Data.cpCensusNonzeroTraceBook` (`290`) — the count `LEAN/limits_residuals.py` reads over
the same `11110` words, recomputed here word by word. -/
theorem cp_word_census_nonzero_trace_is_the_book :
    (wordsLe4.filter fun w => (Φ (monoWord w)).trace ≠ 0).length =
      cpCensusNonzeroTraceBook := by native_decide

/-- The census tests `CL10.Data.cpCensusWordsTestedBook` words — `10 + 100 + 1000 + 10000`, the
book `LEAN/limits_residuals.py` asserts against its own archived reading. -/
theorem cp_word_census_tested_is_the_book :
    wordsLe4.length = cpCensusWordsTestedBook := by decide

/-! ## The little groups of the twelve nodes -/

/-- Each of the twelve booked face-shell nodes has a little group of order
`CL10.Data.littleGroupOrderBook` (`4`) — the `node_order` booking of `LEAN/limits_residuals.py`,
decided node by node on the stabilizer inside the rebuilt `O_h` table. It generalizes
`CL10.Openings.shell_stabilizer_is_4`, which counts the stabilizer of one node through the
orbit. -/
theorem little_group_orders_all_four :
    ∀ t ∈ faceShell, (stabOf t).length = littleGroupOrderBook := by native_decide

/-- The Molien row (degrees 1-8) of the little group of each of the twelve booked nodes is the
booked row `CL10.Data.littleGroupRowBook`, `[1, 3, 3, 6, 6, 10, 10, 15]` — the twelve `per_node`
rows the artefact books equal, recomputed by `CL10.Molien`'s `molienRow` on each node's own
stabilizer. -/
theorem little_group_rows_all_match_the_book :
    ∀ t ∈ faceShell, molienRow (stabOf t) = littleGroupRowBook := by native_decide

/-- The quadratic count at a booked node is three, not one: the degree-2 sector of a face-shell
node is *not* `SO(3)`-unique, so isotropy is not forced at the node — the printed §8 first limit
(`node_quadratic_invariants = 3`, `isotropy_forced = false`), the per-node partner of
`CL10.Molien.first_anisotropic_axis_stabilizer`; kernel `decide` on the book. -/
theorem node_quadratic_count_is_three_not_one :
    littleGroupRowBook.getD 1 0 = 3 ∧ littleGroupRowBook.getD 1 0 ≠ 1 := by decide

/-- The first anisotropic degree at a booked node is the book
`CL10.Data.littleGroupFirstAnisoBook` (`1`), decided by `CL10.Molien`'s `firstAniso` rule on the
decided row of that node's own little group against the `so3Law` reference — the reading
`LEAN/limits_residuals.py` books as `node_first_aniso_degree`. -/
theorem node_first_aniso_degree_is_the_book :
    firstAniso (molienRow (stabOf (1, 1, 0))) = littleGroupFirstAnisoBook := by
  native_decide

end CL10.Companions
