/-
What V244 measures as the little-group invariant census of the star-module
gapless loci, decided as arithmetic on the groups themselves.

The consolidated paper prints these counts (and their degree-8 extensions) as
the trade behind F9: the two order-2 axis nodes with row `[1, 4, 4, 9, 9, 16]`,
the icosahedral centre (the order-60 group `I`) with row `[0, 1, 0, 1, 0, 2]`,
the SO(3) reference row `[0, 1, 0, 1, 0, 1]`, the `O_h` control (order 48)
with row `[0, 1, 0, 2, 0, 3]`, and the flags `[false, false, true]`.

This module states them as *decided arithmetic on the rebuilt groups*: `I` as
the 60 det-+1 maps of the 12 vertices (cyclic perms of `(0, ±1, ±φ)`) that
preserve the Gram matrix of a fixed basis triple, `O_h` as the 48 signed
permutation matrices, and the axis stabilizer `C2` as the identity with one
pi-rotation — all over `Q(√5)` in coordinates, the books `CL10.Data` emits.
`LEAN/export_data.py` rebuilds the same three groups in exact rational
arithmetic, asserts closure, the orders, the element-order multisets and the
rows against the booked readings of `V244_icosahedral_node_census`, and books
what the artefact itself books (rows at degrees 1-6, the SO(3) reference, the
flags); the degree-7-8 extensions are Lean-derived, never booked.

Mathlib has no `Qsqrtd`, and its `Zsqrtd` ring instances are noncomputable in
practice (`CL10/Basic.lean` says so of `Zsqrtd (·*· -1)`), hence the
hand-written coordinate layer below — the house pattern (`GIZ`/`giMulG`), over
`Rat × Rat` for the halves the golden ratio brings in. The kernel `decide`
sticks on Rat arithmetic (its normalization runs through the
well-founded `Nat.gcd`), so every statement that *evaluates through* the
coordinate layer closes by the compiled evaluator (`native_decide`: 17 sites
here); the three cardinalities and the flag rule, which touch no Rat
arithmetic, stay kernel `decide`. The power-sum route keeps every check small
(~60k Rat ops at the top degree).

The books are `CL10.Data`'s exported readings (doc-commented per book, never
re-typed); this module adds no numerics of its own except the literal
right-hand sides of the theorems it decides.
-/
import CL10.Data
import Mathlib

namespace CL10.Molien

/-! ## The coordinate layer over Q(√5) -/

/-- An element of `Q(√5)` in coordinates: `(a, b)` is `a + b√5`. -/
abbrev SQ5 := Rat × Rat

/-- A `3 × 3` matrix over `Q(√5)` as a list of rows of coordinate pairs. -/
abbrev Sq5Tab := List (List SQ5)

/-- Addition and multiplication in `Q(√5)` coordinates: the bilinear law of
`√5 · √5 = 5`. -/
def sq5Add (x y : SQ5) : SQ5 := (x.1 + y.1, x.2 + y.2)

def sq5Mul : SQ5 → SQ5 → SQ5
  | (x1, x2), (y1, y2) => (x1 * y1 + 5 * (x2 * y2), x1 * y2 + x2 * y1)

/-- Division by a natural scalar, entrywise: the inverse of `n` in `Q(√5)`. -/
def sq5DivNat (x : SQ5) (n : Nat) : SQ5 := (x.1 / (n : Rat), x.2 / (n : Rat))

/-- Equality of two `3 × 3` tables, entrywise. -/
def sq5TabEq : Sq5Tab → Sq5Tab → Bool
  | [], [] => true
  | a :: x, b :: y => (a == b) && sq5TabEq x y
  | _, _ => false

/-- The `3 × 3` matrix product in these coordinates. -/
def sq5MulTab (A B : Sq5Tab) : Sq5Tab :=
  List.ofFn (n := 3) fun i => List.ofFn (n := 3) fun j =>
    (List.ofFn (n := 3) fun k =>
      sq5Mul ((A.getD i []).getD k (0, 0)) ((B.getD k []).getD j (0, 0))).foldr sq5Add (0, 0)

/-- The identity `3 × 3` table. -/
def sq5One : Sq5Tab := List.ofFn (n := 3) fun i => List.ofFn (n := 3) fun j =>
  if i = j then (1, 0) else (0, 0)

/-- `g ^ k` by iterated multiplication. -/
def sq5Pow (A : Sq5Tab) : Nat → Sq5Tab
  | 0 => sq5One
  | k + 1 => sq5MulTab A (sq5Pow A k)

/-- The diagonal sum: the trace in these coordinates. -/
def sq5Trace (A : Sq5Tab) : SQ5 :=
  sq5Add (sq5Add ((A.getD 0 []).getD 0 (0, 0)) ((A.getD 1 []).getD 1 (0, 0)))
    ((A.getD 2 []).getD 2 (0, 0))

def powerSums (g : Sq5Tab) : Nat → SQ5 := fun k => sq5Trace (sq5Pow g k)

/-- The complete-homogeneous symmetric functions read through Newton's
recurrence, `h 0 = 1`, `h n = (Σ k in 1..n, p k · h (n-k)) / n` — the
Molien summand for degree `n` at the element whose power sums are `p`. -/
def hFromPowerSums (p : Nat → SQ5) : Nat → SQ5
  | 0 => (1, 0)
  | n + 1 =>
      sq5DivNat (((List.range (n + 1)).map fun k =>
        sq5Mul (p (k + 1)) (hFromPowerSums p (n - k))).foldr sq5Add (0, 0)) (n + 1)

/-- The coordinate cast, kept out of the definition body so the patterns
elaborate: on the closed values the exporter asserts, `x = (n, 0)` with `n`
an exact integer. -/
def sq5Nat : SQ5 → Nat
  | (n, d) => if d.den == 1 && d.num == 0 then n.num.natAbs else 0

/-- The Molien row of an exact group table at degrees 1-8: for each degree,
`Σ g, h d g` over the group, divided by the order. Every entry is integral at
the closed values (the exporter asserts integrality row for row); the cast
reads the exact integer the coordinate pair is. -/
def molienRow : List Sq5Tab → List Nat
  | mats => (List.range 8).map fun d =>
    sq5Nat (sq5DivNat ((mats.map fun g =>
      hFromPowerSums (powerSums g) (d + 1)).foldr sq5Add (0, 0)) mats.length)

def orderSearch : Nat → Nat → Sq5Tab → Nat
  | 0, _, _ => 0
  | f + 1, k, g => if sq5TabEq (sq5Pow g k) sq5One then k else orderSearch f (k + 1) g

/-- The order of one element of a table, found by running the power up from
`1` with fuel `60`: the first `k ≥ 1` with `g^k = 1` (the identity has order
`1`). -/
def elementOrder (g : Sq5Tab) : Nat := orderSearch 60 1 g

def addCount : Nat → List (Nat × Nat) → List (Nat × Nat)
  | o, [] => [(o, 1)]
  | o, (p, c) :: t => if p == o then (p, c + 1) :: t else (p, c) :: addCount o t

/-- Insertion into a list of `(order, count)` pairs sorted by order. -/
def insPair : (Nat × Nat) → List (Nat × Nat) → List (Nat × Nat)
  | x, [] => [x]
  | x, p :: t => if x.1 ≤ p.1 then x :: p :: t else p :: insPair x t

/-- The element-order multiset of an exact group table, as `(order, count)`
pairs sorted by order. -/
def orderMultiset : List Sq5Tab → List (Nat × Nat)
  | mats => (mats.map elementOrder).foldr addCount [] |> fun l => l.foldr insPair []

/-- Closure of an exact table under the matrix product (no inverses claimed —
all the books are finite groups, so closure and order decide the group). -/
def closedUnder : List Sq5Tab → Bool
  | mats => mats.all fun a => mats.all fun b => mats.any fun c =>
      sq5TabEq (sq5MulTab a b) c

/-- The first degree where a Molien row strictly beats the SO(3) reference
`so3Law` — the anisotropy reading. The reference is booked at degrees 1-6;
the extension to degrees 7-8 is `[0, 1]`, the SO(3) Molien series of the
vector representation (even degrees only), marked Lean-derived where it is
booked in `CL10.Data`. -/
def so3Full : List Nat := so3Law ++ [0, 1]

def firstAniso (row : List Nat) : Nat :=
  go row 1 where
    go : List Nat → Nat → Nat
      | [], _ => 0
      | r :: t, d => if r > so3Full.getD (d - 1) 0 then d else go t (d + 1)

/-- The flag rule V244 measures: isotropy is forced at a node exactly when
its degree-2 count is the SO(3)-unique one — the count at degree 2 equals 1.
Applied in census order (axis, axis, centre). -/
def forcedFlags : List Bool :=
  [v244AxisRow, v244AxisRow, v244ZoneRow] |>.map fun r => r.getD 1 0 == 1

/-! ## The decided census -/

/-- The order of `I`: `CL10.Data.icosahedralMats` has 60 entries — the book
`CL10.Data.nodeGroupOrder`, the V244 booking `data.group.order = 60`,
re-decided on the rebuilt table (closure: `icosahedral_closed`; multiset:
`icosahedral_order_multiset`). No floats. -/
theorem icosahedral_group_card : icosahedralMats.length = 60 := by decide

/-- The element-order multiset of the rebuilt `I`: `{1:1, 2:15, 3:20, 5:24}` —
the exact-arithmetic reading of the exporter, decided on the book
`CL10.Data.icosahedralOrders`. -/
theorem icosahedral_order_multiset :
    orderMultiset icosahedralMats = [(1, 1), (2, 15), (3, 20), (5, 24)] := by
  native_decide

/-- The rebuilt `I` is closed under the matrix product — with the card, it is
the group whose Molien row V244 books at the icosahedral centre. -/
theorem icosahedral_closed : closedUnder icosahedralMats = true := by
  native_decide

/-- The order of the `O_h` control: 48 signed permutation matrices — the V244
booking `data.oh_control.order = 48`, re-decided on the rebuilt table. -/
theorem octahedral_group_card : octahedralMats.length = 48 := by decide

/-- The element-order multiset of the rebuilt `O_h`:
`{1:1, 2:19, 3:8, 4:12, 6:8}` — the book
`CL10.Data.octahedralOrders`. -/
theorem octahedral_order_multiset :
    orderMultiset octahedralMats = [(1, 1), (2, 19), (3, 8), (4, 12), (6, 8)] := by
  native_decide

/-- The rebuilt `O_h` is closed under the matrix product. -/
theorem octahedral_closed : closedUnder octahedralMats = true := by
  native_decide

/-- The axis stabilizer has order 2: the identity and one pi-rotation — the
little group of the two order-2-starred axis nodes of the V244 census
(booked stabilizer order `2`). -/
theorem pi_rotation_group_card : piRotationMats.length = 2 := by decide

/-- The Molien row of the rebuilt `I` through degree 8 — the booked row
`[0, 1, 0, 1, 0, 2]` of the icosahedral centre with the degree-7-8 extension
`[0, 2]`: the unique quadratic invariant, no invariants at odd degrees through
5, and the first anisotropy at degree 6 against the SO(3) reference. -/
theorem molien_row_icosahedral :
    molienRow icosahedralMats = v244ZoneRow ++ [0, 2] := by native_decide

/-- The Molien row of the rebuilt `O_h` through degree 8 — the booked control
row `[0, 1, 0, 2, 0, 3]` with the degree-7-8 extension `[0, 4]`. -/
theorem molien_row_octahedral :
    molienRow octahedralMats = v244OhRow ++ [0, 4] := by native_decide

/-- The Molien row of the axis stabilizer — `[1, 4, 4, 9, 9, 16]`, the booked
reading of both order-2 axis nodes of the V244 census (the book
`CL10.Data.v244AxisRow`, which the exporter asserts equal to each), with the
degrees 7-8 (`16`, `25`) Lean-derived from the `C2` table. -/
theorem molien_row_axis_stabilizer :
    molienRow piRotationMats = v244AxisRow := by native_decide

/-- The unique quadratic invariant at the icosahedral centre: the degree-2
count of the rebuilt `I` is the SO(3) count 1 — what makes isotropy *forced*
there (`isotropy_forced_flags`). -/
theorem quadratic_unique_at_icosahedral_center :
    (molienRow icosahedralMats).getD 1 0 = 1 := by native_decide

/-- The unique quadratic invariant at the `O_h` control: the degree-2 count 1
— the `quadratic_invariants` booking of the artefact, kept distinct from the
degree-4 count 2, which is the cubic anisotropy F9 measures. -/
theorem quadratic_unique_at_octahedral_control :
    (molienRow octahedralMats).getD 1 0 = 1 := by native_decide

/-- The quadratic count at the axis stabilizer is 4, not 1: the axis nodes'
degree-2 sector is *not* SO(3)-unique, so their anisotropy at degree 1 is not
forced by symmetry — the asymmetry F9 trades on. -/
theorem quadratic_count_at_axis_stabilizer :
    (molienRow piRotationMats).getD 1 0 = 4 := by native_decide

/-- The first anisotropic degree at the icosahedral centre is 6 — the booked
`first_anisotropic_degree` of `CL10.Data.v244FirstAniso`, decided by the
`firstAniso` rule on the decided row and the SO(3) reference. -/
theorem first_anisotropic_icosahedral :
    firstAniso (molienRow icosahedralMats) = 6 := by native_decide

/-- The first anisotropic degree of the `O_h` control is 4 — the cubic
anisotropy (the degree-4 count 2, `A1g + Eg`, is what F9 measures), decided
against the rows; the book `CL10.Data.v244OhFirstAniso`. -/
theorem first_anisotropic_octahedral :
    firstAniso (molienRow octahedralMats) = v244OhFirstAniso := by native_decide

/-- The first anisotropic degree at the axis stabilizer is 1 — booked `[1, 1,
6]` for the three census nodes in `CL10.Data.v244FirstAniso`; the axis rows
beats the SO(3) reference immediately, and the flag rule
(`isotropy_forced_flags`) does not force it. -/
theorem first_anisotropic_axis_stabilizer :
    firstAniso (molienRow piRotationMats) = 1 := by native_decide

/-- The isotropy-forced flags `[false, false, true]` — the booked readings of
V244 (`data.census[*].isotropy_forced`), re-decided by the rule "the degree-2
count equals 1" on the decided rows: the two axis nodes are **not** forced,
the icosahedral centre is. -/
theorem isotropy_forced_flags : forcedFlags = v244IsotropyForced := by decide

/-- Through degree four the icosahedral centre is indistinguishable from
SO(3) (both rows read `[0, 1, 0, 1]`), while the `O_h` control already
differs at degree 4 — the anisotropy the trade prints, row for row. -/
theorem agrees_with_so3_through_degree_four :
    (molienRow icosahedralMats).take 4 = so3Law.take 4 ∧
      (molienRow octahedralMats).take 4 ≠ so3Law.take 4 := by native_decide

/-- The nontrivial element of the axis-stabilizer book (index `0` under the
exporter's canonical sort) has order 2 and trace `-1`: the book really is a
half-turn, pinning the axis rows to a pi-rotation stabilizer as V244 reads
them. -/
theorem pi_rotation_is_a_pi_rotation :
    elementOrder (piRotationMats.getD 0 []) = 2 ∧
      sq5Trace (piRotationMats.getD 0 []) = (-1, 0) := by native_decide

/-- The booked stabilizer orders of the three V244 census nodes, decided against the group
books they are carried by: the two axis rows are the order-`2` little group `C2` and the
centre row is the booked icosahedral group order `I` — the readings the exporter asserts on
the groups it rebuilds in exact `Q(sqrt 5)` arithmetic (closure, orders, element-order
multisets, rows) before booking. Kernel `decide`: both books are `Nat` lists. -/
theorem v244_stab_orders_match_the_group_books :
    v244StabOrders.getD 0 0 = 2 ∧ v244StabOrders.getD 1 0 = 2 ∧
      v244StabOrders.getD 2 0 = nodeGroupOrder := by decide

/-- The element-order multiset of the rebuilt `I` against the exporter's book
`CL10.Data.icosahedralOrders` (the same reading `CL10.Molien.icosahedral_order_multiset`
closes against the literal): the book is the group's own multiset, closed on the book
itself by the compiled evaluator, the `Q(sqrt 5)` coordinate layer. -/
theorem icosahedral_order_multiset_matches_the_book :
    orderMultiset icosahedralMats = icosahedralOrders := by native_decide

/-- The element-order multiset of the rebuilt `O_h` against the book
`CL10.Data.octahedralOrders`, decided on the book itself (the literal twin is
`CL10.Molien.octahedral_order_multiset`). -/
theorem octahedral_order_multiset_matches_the_book :
    orderMultiset octahedralMats = octahedralOrders := by native_decide

/-- The booked first-anisotropic degrees `[1, 1, 6]` of the three V244 census
nodes, in census order (axis, axis, centre), decided by the `firstAniso` rule on the
decided rows and the `so3Law` reference: the two axis rows carry the same booked `C2`
group, so the same decided value `1`, and the centre row is the icosahedral `I` (the
single-node readings are `first_anisotropic_axis_stabilizer` and
`first_anisotropic_icosahedral`). -/
theorem first_aniso_rows_match_the_book :
    [firstAniso (molienRow piRotationMats), firstAniso (molienRow piRotationMats),
      firstAniso (molienRow icosahedralMats)] = v244FirstAniso := by native_decide

end CL10.Molien
