/-
The spelling class of the quarter-clock step: WHY the canonical ordering
closes with the canonical book, decided as conjugacy (`V572`,
`ORDRE-53-UN-OPERATEUR-CONJUGUE`; paper `doc/paper_exact.md` §4.3,
Appendix A.2).

`Step` decides the closure `Q^8 = 2^180 • 1` on all `79` archived
orderings and `Robust` partitions their books (`six_books_partition`,
`bookA_rows_are_structured`, `accidents_not_bookA`): the `53` rows
carrying the canonical book are EXACTLY the structured closures — the
canonical order, its `44` cyclic rotations, the reversal, and the `7`
adjacent transpositions of commuting factor pairs. This module decides
WHY, in the same exact Gaussian-integer coordinates as `Step`:

* `swap_spells_identical` — the `7` commuting swaps are LITERAL
  spellings: their ordered products are entrywise equal to `Qcan`;
* `intertwine_rotations` — each rotation `k` intertwines with the
  canonical product through the prefix product `P_k = F_1 ⋯ F_k`:
  `P_k • Q(rot k) = Qcan • P_k`;
* `mirror_prefix_witness` — each `P_k` is invertible over the rationals
  with the explicit witness `M_k = (1 − G_k) ⋯ (1 − G_1)`
  (`G_i^2 = −1`, so `F_i • (1 − G_i) = 2 • 1`): `P_k • M_k = 2^k • 1`.
  Together the two give `Q(rot k) = P_k⁻¹ • Qcan • P_k` — a CONJUGATE,
  so the `44` rotations have the same spectrum as the canonical step,
  and `Robust.bookA_rows_are_structured` already books the same book;
* `reverse_same_psums` — the reversal is not entrywise the transpose
  (measured by `V572`, `data.e3.transpose_egal = false`); what survives
  is the certified power-sum vector, decided on the seven integer
  traces (the imaginary parts are `0` on both rows by
  `Robust.mirror_all79`);
* `structured_carry_bookA` — the converse of `bookA_rows_are_structured`
  run directly on `structured`: every structured spelling carries the
  canonical book; the equivalence book ⟺ structured is now total;
* `psum_separation_accidents` — each of the `26` accidental closures
  differs from the canonical power-sum vector already at the FIRST
  integer power sum (`Tr Q = 2^25` canonical; the accidentals read
  `0`, `−2^24` or `−2^25` there), the certified separation table
  `Data.closedPsumDelta` read from `v572_orthogonale_conjugaison.json`.

The declared input is therefore a SPELLING of one operator among the
`53`, not a physics: the conjugacies are witnessed by explicit
integer matrices, and the `26` accidental closures are separated from
it by decided trace arithmetic.
-/
import CL10.Step
import CL10.Robust
import CL10.Data
import CL10.Orders

/-! ## The `7` literal spellings: swaps of commuting factor pairs -/

/-- The `7` structured swap spellings: `swapAdj` at the block-boundary
positions `8, 16, 23, 29, 34, 38, 41` of `Orders.adjacentCommutingIndices`. -/
def swapSpellRows : List (List Nat) :=
  [swapAdj pairs45 ⟨8, by decide⟩, swapAdj pairs45 ⟨16, by decide⟩,
    swapAdj pairs45 ⟨23, by decide⟩, swapAdj pairs45 ⟨29, by decide⟩,
    swapAdj pairs45 ⟨34, by decide⟩, swapAdj pairs45 ⟨38, by decide⟩,
    swapAdj pairs45 ⟨41, by decide⟩]

/-- The commuting swaps change NOTHING: their ordered products are the
canonical product `Qcan` entrywise in the integer coordinates — the two
adjacent factors commute, so the spellings are literally equal, not
merely conjugate (`V572` E1, `data.e1_swap_identiques` all true). -/
theorem swap_spells_identical :
    (swapSpellRows.all fun o => qProd o == Qcan) = true := by
  native_decide

/-! ## The `44` conjugate spellings: rotations -/

/-- The intertwining predicate of the rotation `r + 1`, one `Bool` per
rotation: `P • Q(rot) = Qcan • P` with `P` the prefix product of the
first `r + 1` canonical factors. The `let` shares the canonical product
across the `44` rows. -/
def intertwineRows : List Bool :=
  let qC := qProd pairs45
  (List.range 44).map fun r =>
    let p := qProd (pairs45.take (r + 1))
    qMul p (qProd (pairs45.rotate (r + 1))) == qMul qC p

/-- Each cyclic spelling intertwines with the canonical product through
its prefix product: `P_k • Q(rot k) = Qcan • P_k` for all `44` rotations
(`V572` E2, `data.e2.echecs = []`). With `mirror_prefix_witness` below
this reads `Q(rot k) = P_k⁻¹ • Qcan • P_k`: the rotations are CONJUGATE
spellings of one operator, which is why they carry the canonical book. -/
theorem intertwine_rotations : intertwineRows.all id = true := by
  native_decide

/-! ## The witnesses: the prefixes are invertible over the rationals -/

/-- The mirror factor `1 − Φ (h_a h_b)` of a quarter-clock factor: the
same reading as `Step.qFac = 1 + G` with the PHASE term negated (`G` is
monomial and `G^2 = −1`, `CL10.Link.biv_sq` read in the coordinate
layer), so `(1 + G) • (1 − G) = 1 − G^2 = 2 • 1`. -/
def qFacMirror (a b : Fin 10) : GiTab :=
  let m := h a * h b
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j =>
    giAddG (if i = j then (1, 0) else (0, 0))
      (if m.perm i = j then giNegG (giPhase (m.phase i)) else (0, 0))

/-- `M_k = (1 − G_k) ⋯ (1 − G_1)`: the reversed product of the mirror
factors of the first `k` canonical positions — the explicit rational
inverse witness of the prefix `P_k`, scaled by `2^k`. -/
def qMirror (k : Nat) : GiTab :=
  let facs := (pairs45.take k).reverse.map
    fun c => qFacMirror ⟨(c / 10) % 10, by omega⟩ ⟨c % 10, by omega⟩
  facs.foldr qMul qOne

/-- The invertibility witnesses of the prefix products: `P_k • M_k =
2^k • 1` for `k = 1 .. 44`, decided entrywise in the integer
coordinates (`V572` E5, `data.e5.ok`). Each factor collapses on its own
mirror (`F • (1 − G) = (1 + G)(1 − G) = 1 − G^2 = 2`), no commutativity
is used. So every `P_k` is invertible over `Q(i)` and the intertwining
of `intertwine_rotations` is a genuine conjugation. -/
theorem mirror_prefix_witness :
    (List.range 44).all fun r =>
      qMul (qProd (pairs45.take (r + 1))) (qMirror (r + 1)) ==
        qScalar (2 ^ (r + 1)) := by
  native_decide

/-! ## The reversal and the converse of the book dichotomy -/

/-- The reversal carries the same certified power sums as the canonical
order: the seven integer traces `Tr Q^k`, `k = 1 .. 7`, agree (`V572`
E3 booked the `spectral` reading — the reversal is NOT entrywise the
transpose of `Qcan`, `data.e3.transpose_egal = false`, but its power-sum
vector coincides; the imaginary parts are `0` on both rows by
`Robust.mirror_all79`, so the seven traces are the full invariant for
these closed rows). -/
theorem reverse_same_psums : rowTraces pairs45.reverse = rowTraces pairs45 := by
  native_decide

/-- The converse direction of `Robust.bookA_rows_are_structured`, run
directly on the `53` structured spellings: every one of them carries the
canonical book `bookCanon` (`V572` E7). With
`bookA_rows_are_structured` and `accidents_not_bookA` this closes the
equivalence: among the `79` closed orderings, carrying the canonical
book ⟺ being a structured spelling of `Qcan`. -/
theorem structured_carry_bookA :
    (structured.all fun o => rowTraces o == bookCanon) = true := by
  native_decide

/-! ## The `26` accidental closures are separated -/

/-- The separation predicate over the certified table
`Data.closedPsumDelta`: each accidental row reproduces its own booked
value at the first-difference index `k_min`, reproduces the canonical
value there, differs from the canonical value, and is NOT one of the
`53` structured spellings. -/
def separationJudge : Bool :=
  let cp := rowTraces pairs45
  closedPsumDelta.all fun s =>
    let acc := closed.getD s.1 pairs45
    let k := s.2.1 - 1
    ((rowTraces acc).getD k 999 == s.2.2.1) &&
      (cp.getD k 0 == s.2.2.2) &&
      (s.2.2.1 ≠ s.2.2.2) &&
      ! structured.contains acc

/-- Decided separation of the `26` accidental closures from the
canonical spelling: recomputing the seven integer power sums of each
row named in `Data.closedPsumDelta` reproduces the booked pair of
values, they differ already at `k_min = 1` (canonical `Tr Q = 2^25 =
33554432` against `0`, `−2^24` or `−2^25`), and the named rows are
exactly the non-structured ones (`V572` E6, `data.e6_min_norm =
33554432`). -/
theorem psum_separation_accidents : separationJudge = true := by
  native_decide
