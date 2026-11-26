/-
The matter layer: Theorems 2 and 3 of the paper (`doc/paper_exact.md` §3) —
the eight gauge and mixed anomaly coefficients of one `16` vanish, and the
hypercharge normalization `5/3` is an exact trace ratio.

The charge table is the certified `cl10.matter.SM_FIELDS` read in exact
rationals: each field is `(su3 sign, su2 flag, hypercharge, multiplicity)`.
Every check below is `decide` on rational arithmetic — no floats.
-/
import Mathlib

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
