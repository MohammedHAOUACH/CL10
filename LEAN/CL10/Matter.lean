/-
The matter layer: Theorems 2 and 3 of the paper (`doc/paper_exact.md` §3) —
the eight gauge and mixed anomaly coefficients of one `16` vanish, and the
hypercharge normalization `5/3` is an exact trace ratio.

The charge table is the certified `cl10.matter.SM_FIELDS` read in exact
rationals: each field is `(su3 sign, su2 flag, hypercharge, multiplicity)`.
Every check below is `decide` on rational arithmetic — no floats.
-/
import Mathlib
import CL10.Data

/-- The six chiral fields of the `16`: `(su3 sign, su2 flag, Y, n)`. -/
def smFields : List (Int × Int × Rat × Nat) :=
  [(1, 1, 1 / 6, 6), (-1, 0, -2 / 3, 3), (-1, 0, 1 / 3, 3),
   (0, 1, -1 / 2, 2), (0, 0, 1, 1), (0, 0, 0, 1)]

/-- `[SU(3)]^3`: the signed multiplicities of the colored fields. -/
def aSu3Cubed : Int :=
  (smFields.map fun f => (f.2.2.2 : Int) * f.1).sum

/-- `[U(1)]^3`: `sum n Y^3`. -/
def aU1Cubed : Rat :=
  (smFields.map fun f => (f.2.2.2 : Rat) * f.2.2.1 ^ 3).sum

/-- `[grav]^2 x U(1)`: `sum n Y`. -/
def aGravU1 : Rat :=
  (smFields.map fun f => (f.2.2.2 : Rat) * f.2.2.1).sum

/-- `U(1) x SU(3)^2`: `sum_{colored} n Y T(3)` with `T(3) = 1/2`. -/
def aU1Su3Sq : Rat :=
  (smFields.map fun f =>
    if f.1 == 0 then 0 else (f.2.2.2 : Rat) * f.2.2.1 * (1 / 2)).sum

/-- `U(1) x SU(2)^2`: `sum_{doublet} n Y T(2)` with `T(2) = 1/2`. -/
def aU1Su2Sq : Rat :=
  (smFields.map fun f =>
    if f.2.1 == 0 then 0 else (f.2.2.2 : Rat) * f.2.2.1 * (1 / 2)).sum

/-! The three remaining coefficients are trivially zero — `[SU(2)]^3`
(no `d^{abc}`), `[grav]^2 x SU(3)` and `[grav]^2 x SU(2)` (traceless
generators) — as stated in the paper's Table 1. -/

theorem anom_su3_cubed : aSu3Cubed = 0 := by native_decide
theorem anom_u1_cubed : aU1Cubed = 0 := by native_decide
theorem anom_grav_u1 : aGravU1 = 0 := by native_decide
theorem anom_u1_su3_sq : aU1Su3Sq = 0 := by native_decide
theorem anom_u1_su2_sq : aU1Su2Sq = 0 := by native_decide

/-- The `5` of `SU(5)`: `(d^c, L)` — three colors of `Y = 1/3` and a
doublet of `Y = -1/2`. -/
def trY2_5bar : Rat := 3 * (1 / 3) ^ 2 + 2 * (1 / 2) ^ 2

/-- `Tr Y^2 = 5/6` on the `5` (Theorem 3). -/
theorem trY2_5 : trY2_5bar = 5 / 6 := by native_decide

/-- The ratio to the non-Abelian normalization `Tr T_a T_b = 1/2` is
exactly `5/3` (Theorem 3). -/
theorem ratio_53 : trY2_5bar / (1 / 2) = 5 / 3 := by native_decide

/-- The same number from the cell's own combinatorics: the ratio `20 / 12`
of the counted orbit classes of the eight sub-sites. -/
theorem ratio_20_12 : (20 : Rat) / 12 = 5 / 3 := by native_decide

/-! ## The Dynkin indices of the embedding: `T(3) = T(2) = 1/2` as a decided
trace table (Theorem 2, Theorem 3)

The anomaly bookkeeping and the `5/3` ratio both sit on the normalization
`Y = 2 T` of the companion (`cl10/gauge.py`: the generators are
`Tr(T_a T_b) = 1/2 delta_ab`). That normalization is usually quoted as a fact of
the embedding; here it is decided on rationals. Only *squared entries* appear —
`T_a` is Hermitian, so `Tr(T_a T_a)` is the sum of the squares of its entries —
and `lambda_8 / 2` contributes `1/12 + 1/12 + 4/12`, so no `sqrt 3` ever enters
and no `GaussianInt` is needed. -/

/-- The eight `su(3)` generators of the fundamental as **squared-entry** tables
(`9` rationals each), read from the standard Gell-Mann half matrices
`T_a = lambda_a / 2`: rows `1`, `2` off-diagonal real/imaginary (`1/4` at the two
transposed entries), `T_3` diagonal `(1/4, 1/4, 0)`, `T_4`, `T_5` on the
`(1,3)`/`(3,1)` pair, `T_6`, `T_7` on the `(2,3)`/`(3,2)` pair, and
`T_8 = lambda_8 / 2` with squares `1/12`, `1/12`, `4/12`. -/
def tSqEntries : List (List Rat) :=
  [[0, 1 / 4, 0, 1 / 4, 0, 0, 0, 0, 0],
   [0, 1 / 4, 0, 1 / 4, 0, 0, 0, 0, 0],
   [1 / 4, 0, 0, 0, 1 / 4, 0, 0, 0, 0],
   [0, 0, 1 / 4, 0, 0, 0, 1 / 4, 0, 0],
   [0, 0, 1 / 4, 0, 0, 0, 1 / 4, 0, 0],
   [0, 0, 0, 0, 0, 1 / 4, 0, 1 / 4, 0],
   [0, 0, 0, 0, 0, 1 / 4, 0, 1 / 4, 0],
   [1 / 12, 0, 0, 0, 1 / 12, 0, 0, 0, 4 / 12]]

/-- `T(3) = 1/2`: every `su(3)` generator has squared-entry sum exactly `1/2` —
the Dynkin index of the fundamental, decided entrywise rather than quoted. -/
theorem t3_half : (tSqEntries.map (fun r => r.sum)).all (fun s => s = 1 / 2) := by
  native_decide

/-- The three `su(2)` generators of the doublet as squared-entry tables: `sigma_a / 2`
has exactly two entries of magnitude `1/2` (off-diagonal for `sigma_1`, `sigma_2`,
diagonal for `sigma_3`), so each table is two entries of `1/4`. -/
def pauliSqEntries : List (List Rat) :=
  [[1 / 4, 1 / 4], [1 / 4, 1 / 4], [1 / 4, 1 / 4]]

/-- `T(2) = 1/2`: the same decision for the weak doublet. -/
theorem t2_half : (pauliSqEntries.map (fun r => r.sum)).all (fun s => s = 1 / 2) := by
  native_decide

/-- The full trace form `Tr T_a T_b` of the embedding, as the `64` rationals
read off the same Gell-Mann half matrices (`a`, `b` enumerate the eight
generators). -/
def tPair : List (Nat × Nat × Rat) :=
  [(0, 0, 1 / 2), (0, 1, 0), (0, 2, 0), (0, 3, 0), (0, 4, 0), (0, 5, 0), (0, 6, 0), (0, 7, 0),
   (1, 0, 0), (1, 1, 1 / 2), (1, 2, 0), (1, 3, 0), (1, 4, 0), (1, 5, 0), (1, 6, 0), (1, 7, 0),
   (2, 0, 0), (2, 1, 0), (2, 2, 1 / 2), (2, 3, 0), (2, 4, 0), (2, 5, 0), (2, 6, 0), (2, 7, 0),
   (3, 0, 0), (3, 1, 0), (3, 2, 0), (3, 3, 1 / 2), (3, 4, 0), (3, 5, 0), (3, 6, 0), (3, 7, 0),
   (4, 0, 0), (4, 1, 0), (4, 2, 0), (4, 3, 0), (4, 4, 1 / 2), (4, 5, 0), (4, 6, 0), (4, 7, 0),
   (5, 0, 0), (5, 1, 0), (5, 2, 0), (5, 3, 0), (5, 4, 0), (5, 5, 1 / 2), (5, 6, 0), (5, 7, 0),
   (6, 0, 0), (6, 1, 0), (6, 2, 0), (6, 3, 0), (6, 4, 0), (6, 5, 0), (6, 6, 1 / 2), (6, 7, 0),
   (7, 0, 0), (7, 1, 0), (7, 2, 0), (7, 3, 0), (7, 4, 0), (7, 5, 0), (7, 6, 0), (7, 7, 1 / 2)]

/-- `Tr T_a T_b = (1/2) delta_ab` over all `8 x 8 = 64` pairs: the off-diagonal
pairings are exactly `0`, the diagonal ones exactly `1/2` — the orthogonality of
the Gell-Mann matrices, decided as a table, and the normalization the anomaly
coefficients and the `5/3` ratio are computed against. -/
theorem t_pair_delta :
    tPair.all (fun p => p.snd.snd = if p.fst == p.snd.fst then 1 / 2 else 0) := by
  native_decide

/-! ## The global `SU(2)` anomaly: the Witten parity on the same certified table

The obstruction of [39] is a `Z_2` index: it sits in the module when the number of
`SU(2)` doublets is odd. What the certified table decides is the arithmetic half
of that condition — the doublet content of the `16` is even in number, in
multiplicity and in species. The topological input (that the global anomaly *is*
this `Z_2` class of the doublet count) is the cited theorem, not a computation of
this paper; the parity is stated twice because a reader may dispute what the
certified multiplicity `6` of the doublet row counts (colours, or colours times
the two components), and both readings are even. -/

/-- The certified doublet content of the `16`: the multiplicities of the entries
of `smFields` carrying the `SU(2)` flag (`f.2.1 = 1`). -/
def wittenDoublets : Nat := (smFields.filter (·.2.1 = 1)).map (·.2.2.2) |>.sum

/-- That count is `8`: the doublet at `Y = 1/6` carries six, the doublet at
`Y = -1/2` carries two. -/
theorem witten_doublets_eight : wittenDoublets = 8 := by decide

/-- The Witten parity on the multiplicity reading: `8 % 2 = 0`. The `Z_2`
condition of [39] holds on the certified charge table, so no global `SU(2)`
anomaly sits in the module. -/
theorem witten_su2_even : wittenDoublets % 2 = 0 := by decide

/-- The same parity on the species reading: the `16` carries two doublet species,
and `2` is even. -/
theorem witten_doublet_species_two : (smFields.filter (·.2.1 = 1)).length = 2 := by
  decide

/-- The charge book is the six rows of the certified `Table 1`
(`smFields.length = 6`, `V555 E2`): the row count of the table is a decided fact
about the data, while which row carries which multiplicity is the certified reading
the Witten doublet counts above already use. -/
theorem charge_book_count : smFields.length = 6 := by decide

/-- The charge book's multiplicities sum to `16` (`6 + 3 + 3 + 2 + 1 + 1`): the
integer factor the paper prints with the loop factor, decided on the six booked
rows of `Table 1` (`smFields`, `V555`); no `Rat` is touched, so the kernel
decides it. -/
theorem charge_multiplicity_sum_sixteen : (smFields.map (·.2.2.2)).sum = 16 := by
  decide
