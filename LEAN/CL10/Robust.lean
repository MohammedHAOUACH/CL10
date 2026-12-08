/-
Robustness of the closed-clock spectral mirror across the `79` closed
orderings (paper `doc/paper_exact.md` §4.3, Fig. 1(a); census `V556`,
spectral census `V570`).

`CL10.Step` decides the quarter-clock closure `Q^8 = 2^180 • 1` on all
`79` archived orderings (`closure_order_eight_closed79`), the `78/1`
order-`8` / order-`4` split (`closure_order_eight_count`,
`closure_order_four_count`), and the `(10, 6, 10, 6)` multiplicity book
for the CANONICAL ordering alone (`power_sum_values`,
`phase_multiplicities`). This module decides the same reading for the
whole closed family, in the integer coordinates of `CL10.Basic`:

* the spectral MIRROR survives on every one of the `79` rows: all seven
  power sums `Tr(Q^k)`, `k = 1..7`, are real (`mirror_all79`), so the
  spectrum is invariant under `zeta ↦ conjugate` — the `±` pairing of
  Theorem 5, the particle–antiparticle pairing of Fig. 1(a), is robust
  to the model's one combinatorial input;
* the multiplicities are NOT all the canonical book: the `79` rows
  partition into exactly six trace books (`six_books_partition`) of
  sizes `53, 15, 6, 2, 2, 1` (book names here `Canon, Flat, Odd,
  Mixed3, Mixed2, Four`; `V570`'s float census books them as `B_A,
  B_B, B_E, B_C, B_F, B_D`);
* the canonical book is carried by EXACTLY the `53` structured closures
  — the canonical order, its `44` rotations, the reversal, and the `7`
  commuting adjacent transpositions — and by NONE of the `26`
  accidental closures (the `2` stage reversals and the `24` seeded
  shuffles that close): `bookA_rows_are_structured`,
  `accidents_not_bookA`;
* the unique early order-`4` closure (row `56`, the shuffle
  `melange_21`) carries the book `(8, 0, 8, 0, 8, 0, 8, 0)`
  (`order4_book_is_Four`);
* the trace books invert to the multiplicity vectors through the real
  DFT table (`interpret_books`) — the bridge from decided traces to
  the counted multiplicities Fig. 1(a) prints.

Float anchor: `experiments/root_rebuild/V570_census_spectral/results/
v570_census_spectral.json`, status `MIROIR-ROBUSTE-LIVRES-6`.
-/
import CL10.Step
import CL10.Data
import CL10.Orders

/-! ## The seven power sums of a row, in integer coordinates -/

/-- The real parts of `Tr Q, Tr Q², ..., Tr Q⁷` of an ordering, in the
`GiTab` coordinates: `Q = qProd o` once, its powers multiplied with
sharing (`qMul`), the traces read off the diagonal. -/
def rowTraces (o : List Nat) : List Int :=
  let q := qProd o
  let s := qMul q q
  let f := qMul s s
  ([q, s, qMul s q, f, qMul f q, qMul f s, qMul f (qMul s q)].map fun T => (giTrace T).1)

/-- The imaginary parts of the same seven power sums. -/
def rowTracesIm (o : List Nat) : List Int :=
  let q := qProd o
  let s := qMul q q
  let f := qMul s s
  ([q, s, qMul s q, f, qMul f q, qMul f s, qMul f (qMul s q)].map fun T => (giTrace T).2)

/-! ## The mirror is robust: real power sums on all `79` rows -/

/-- The spectral mirror of Theorem 5 holds on EVERY closed ordering: on
all `79` rows of `Data.closed`, all seven power sums `Tr(Q^k)` are real
(integer coordinates, imaginary part `0`). A spectrum whose power sums
are all real is invariant under `zeta ↦ conjugate`: each eigenphase
with its mirror — the `±` pairing of Fig. 1(a), decided on the whole
certified closure family rather than on the canonical row
(`Step.mirror_pairing`). -/
theorem mirror_all79 :
    (closed.all fun o => (rowTracesIm o).all (· = 0)) = true := by
  native_decide

/-! ## The six trace books -/

/-- The canonical book `(0,10,0,6,0,6,0,10)`: the traces match
`Step.power_sum_values` row for row (`2^25, 0, -2^70, -32·2^90,
-2^115, 0, 2^160`), now seen as one of six. -/
def bookCanon : List Int :=
  [33554432, 0, -1180591620717411303424, -39614081257132168796771975168,
    -41538374868278621028243970633760768, 0,
    1461501637330902918203684832716283019655932542976]

/-- The uniform book `(4,4,4,4,4,4,4,4)`: all seven power sums `0` —
every eight class with multiplicity `4`. -/
def bookFlat : List Int := [0, 0, 0, 0, 0, 0, 0]

/-- The book `(0,8,0,8,0,8,0,8)`: only the odd classes, each `8`;
`Tr(S^4) = -32`, so the step has exact order `8`. -/
def bookOdd : List Int := [0, 0, 0, -39614081257132168796771975168, 0, 0, 0]

/-- The book `(4,3,4,5,4,5,4,3)`. -/
def bookMixed3 : List Int :=
  [-16777216, 0, 590295810358705651712, 0, 20769187434139310514121985316880384,
    0, -730750818665451459101842416358141509827966271488]

/-- The book `(4,2,4,6,4,6,4,2)`. -/
def bookMixed2 : List Int :=
  [-33554432, 0, 1180591620717411303424, 0, 41538374868278621028243970633760768,
    0, -1461501637330902918203684832716283019655932542976]

/-- The order-`4` book `(8,0,8,0,8,0,8,0)`: the fourth classes only, each
`8`; `Tr(S^4) = +32` — the early closure. -/
def bookFour : List Int := [0, 0, 0, 39614081257132168796771975168, 0, 0, 0]

/-- The six books of the closed family. -/
def sixBooks : List (List Int) :=
  [bookCanon, bookFlat, bookOdd, bookMixed3, bookMixed2, bookFour]

/-- The books carried by the `79` closed rows, in census order. -/
def closedBooks : List (List Int) := closed.map rowTraces

/-- The closed family partitions into the six books: every row carries
one of the six, each of the six is carried by at least one row, and the
bucket sizes are `53, 15, 6, 2, 2, 1` (`V570`'s float census, books
`B_A, B_B, B_E, B_C, B_F, B_D`). -/
theorem six_books_partition :
    ((closedBooks.all fun b => b ∈ sixBooks) &&
      (sixBooks.all fun b => closedBooks.any fun o => o == b) &&
      (sixBooks.map (fun b => (closedBooks.filter fun o => o == b).length) ==
        [53, 15, 6, 2, 2, 1])) = true := by
  native_decide

/-- The canonical ordering carries the canonical book — consistency with
`Step.power_sum_values`, restated as a membership. -/
theorem canon_row_bookCanon : rowTraces pairs45 = bookCanon := by
  native_decide

/-! ## The structural dichotomy -/

/-- The structured closures: the canonical order, its `44` cyclic
rotations, the reversal, and the `7` adjacent transpositions of
commuting factor pairs (the block-boundary indices `8, 16, 23, 29, 34,
38, 41` of `Orders.adjacentCommutingIndices`) — the `53` closures that
close BY CONSTRUCTION (`V556`'s buckets `[1, 44, 1, 7]`). -/
def structured : List (List Nat) :=
  pairs45 ::
    ((List.range 44).map fun r => pairs45.rotate (r + 1)) ++
      [pairs45.reverse] ++
      [swapAdj pairs45 ⟨8, by decide⟩, swapAdj pairs45 ⟨16, by decide⟩,
        swapAdj pairs45 ⟨23, by decide⟩, swapAdj pairs45 ⟨29, by decide⟩,
        swapAdj pairs45 ⟨34, by decide⟩, swapAdj pairs45 ⟨38, by decide⟩,
        swapAdj pairs45 ⟨41, by decide⟩]

/-- `structured` has `53` rows. -/
theorem structured_length : structured.length = 53 := by decide

/-- All `53` structured rows are among the `79` closed ones. -/
theorem structured_all_closed :
    (structured.all fun o => closed.contains o) = true := by
  set_option maxRecDepth 200000 in decide

/-- The rows carrying the canonical book are EXACTLY the structured
closures: the multiplicity book of Fig. 1(a) survives precisely on the
closures that close by construction. -/
theorem bookA_rows_are_structured :
    (closed.filter fun o => rowTraces o == bookCanon).Perm
      (closed.filter fun o => structured.contains o) := by
  native_decide

/-- The `26` accidental closures: the `2` stage reversals and the `24`
seeded shuffles of the frozen family that close at the quarter clock. -/
theorem accidents_26 :
    (closed.filter fun o => ! structured.contains o).length = 26 := by
  native_decide

/-- No accidental closure carries the canonical book: among the `79`
closed orderings the `(10, 6, 10, 6)` multiplicities never come from a
shuffle or a stage reversal — the book filters the family strictly
harder than the closure does. -/
theorem accidents_not_bookA :
    (closed.filter fun o => ! structured.contains o &&
      rowTraces o == bookCanon).length = 0 := by
  native_decide

/-! ## The unique early closure -/

/-- The unique order-`4` closure of `closure_order_four_count` (row
`56` of `Data.closed`, the shuffle `melange_21` of `V570`) carries the
book `(8,0,8,0,8,0,8,0)`: its step closes at the HALF clock, `S^4 = I`,
with all four quarter classes at multiplicity `8` — while the canonical
row has `Tr(S^4) = -32`. -/
theorem order4_book_is_Four :
    (closed.filter fun o => closes8 o && ! orderEight o).all
      (fun o => rowTraces o == bookFour) = true := by
  native_decide

/-! ## From decided traces to counted multiplicities -/

/-- `cos (pi * m * k / 4)` in the basis `a + b · sqrt 2 / 2`, exact
table arithmetic on `m, k < 8`. -/
def cosTable (m k : Nat) : Int × Int :=
  match (m * k) % 8 with
  | 0 => (1, 0)
  | 1 => (0, 1)
  | 2 => (0, 0)
  | 3 => (0, -1)
  | 4 => (-1, 0)
  | 5 => (0, -1)
  | 6 => (0, 0)
  | _ => (0, 1)

/-- The cleared power sum `Tr(Q^k) = sum_m c_m cos(pi m k / 4) ·
2^(45k/2)` of a multiplicity vector: even `k` carries the factor
`2^(45k/2)` on the integer part (the `sqrt 2` part must vanish); odd
`k` keeps only the `sqrt 2` part, cleared as `2^((45k-1)/2)` — the
integer coordinate form of `Step.phase_multiplicities`'s division by
the eigenvalue scale. -/
def traceOfCounts (c : List Nat) (k : Nat) : Int :=
  let ab := (List.range 8).foldl
    (fun acc m =>
      let t := cosTable m k
      (acc.1 + (c.getD m 0 : Int) * t.1, acc.2 + (c.getD m 0 : Int) * t.2))
    (0, 0)
  if k % 2 = 0 then
    if ab.2 = 0 then ab.1 * (2 : Int) ^ (45 * k / 2) else 0
  else
    if ab.1 = 0 then ab.2 * (2 : Int) ^ ((45 * k - 1) / 2) else 0

/-- The six multiplicity vectors of the partition (`V570`'s books, in
the `rowTraces` letter order). -/
def countsCanon : List Nat := [0, 10, 0, 6, 0, 6, 0, 10]
def countsFlat : List Nat := [4, 4, 4, 4, 4, 4, 4, 4]
def countsOdd : List Nat := [0, 8, 0, 8, 0, 8, 0, 8]
def countsMixed3 : List Nat := [4, 3, 4, 5, 4, 5, 4, 3]
def countsMixed2 : List Nat := [4, 2, 4, 6, 4, 6, 4, 2]
def countsFour : List Nat := [8, 0, 8, 0, 8, 0, 8, 0]

/-- The interpretation table: the cleared power sums of the six
multiplicity vectors are exactly the six decided trace books — the
bridge that turns the decided traces of `six_books_partition` into the
counted multiplicities of Fig. 1(a). Together with the closure law
`Tr(S^8) = 32` (all `79` rows, `closure_order_eight_closed79`) and the
elementary fact that the eight power sums of a multiset over the eight
classes determine it, each closed row's spectrum IS its vector. -/
theorem interpret_books :
    ((List.range 7).all fun j =>
        traceOfCounts countsCanon (j + 1) == bookCanon.getD j 0) &&
      ((List.range 7).all fun j =>
        traceOfCounts countsFlat (j + 1) == bookFlat.getD j 0) &&
      ((List.range 7).all fun j =>
        traceOfCounts countsOdd (j + 1) == bookOdd.getD j 0) &&
      ((List.range 7).all fun j =>
        traceOfCounts countsMixed3 (j + 1) == bookMixed3.getD j 0) &&
      ((List.range 7).all fun j =>
        traceOfCounts countsMixed2 (j + 1) == bookMixed2.getD j 0) &&
      ((List.range 7).all fun j =>
        traceOfCounts countsFour (j + 1) == bookFour.getD j 0) = true := by
  simp only [
    bookCanon, bookFlat, bookFour, bookMixed2, bookMixed3, bookOdd, countsCanon, countsFlat,
    countsFour, countsMixed2, countsMixed3, countsOdd, traceOfCounts
  ]; decide
