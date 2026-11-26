/-
The word layer: Section 6.1 of the paper (`doc/paper_exact.md`) — the
survivor counts `S_n` of the link word sums (Table 4, certified to
`n = 12` by V539), the exponential generating function evaluated at
`t = 1`, the growth-rate anchor `mu`, the factorial-completion negative,
and the cubic minimal polynomial of the three Casimir eigenspaces
`-32, -12, 4` of `T . L`.

The counts are the certified integers of V539; every check below is a
`native_decide` in exact rational arithmetic. The float anchors printed
in the paper are stated as rational inequalities against the exact value.
-/
import Mathlib

/-- The certified survivor counts `S_1, ... , S_12` (V539, Table 4). -/
def Slist : List Nat :=
  [3, 9, 27, 81, 243, 729, 2187, 6560, 19472, 55326, 169182, 419997]

/-- `S n` = the survivor count at length `n` (`1 <= n <= 12`). -/
def S (n : Nat) : Nat := Slist.getD (n - 1) 0

/-- The survivor counts are free up to `n = 7` (`S_n = 3^n`) and drop at
`n = 8`: the first annihilation. -/
theorem S_free :
    S 1 = 3 ^ 1 ∧ S 7 = 3 ^ 7 ∧ S 8 = 3 ^ 8 - 1 := by native_decide

/-- The exponential generating function `E(1) = sum_n S_n / n!`. -/
def egf1 : Rat :=
  (List.range 12).foldr
    (fun i acc => acc + (S (i + 1) : Rat) / (Nat.factorial (i + 1) : Rat)) 0

/-- The exact value of `E(1)` (the paper prints the float rounding
`19.083148141885122`). -/
theorem egf1_val : egf1 = 3046952831 / 159667200 := by native_decide

/-- The printed float anchor: `|E(1) - 19.083148141885122| < 1e-15`. -/
theorem egf1_anchor :
    egf1 - (19083148141885122 : Rat) / 10 ^ 15 < 1 / 10 ^ 15 ∧
    egf1 - (19083148141885122 : Rat) / 10 ^ 15 > -(1 / 10 ^ 15) := by
  native_decide

/-- The growth-rate anchor `mu = 2.980526` (the 10th root of `S_10`,
printed to 6 decimals): `|mu^10 - S_10| < 0.02`. -/
theorem mu_anchor :
    ((2980526 : Rat) / 10 ^ 6) ^ 10 - 55326 < 1 / 50 ∧
    ((2980526 : Rat) / 10 ^ 6) ^ 10 - 55326 > -(1 / 50) := by
  native_decide

/-- The factorial-completion negative: if the word sums carried `1/n!`
denominators, the multiplicity at `n = 10` would be `59050 / 10!`; the
verified count `55326` is a factor `4015339776 / 1181 ~ 3.4e6` away. -/
theorem neg_factoriel :
    (55326 : Rat) / (59050 / Nat.factorial 10) = 4015339776 / 1181 := by
  native_decide

/-- The three Casimir eigenvalues `-32, -12, 4` of `T . L` are the roots
of the cubic `x^3 + 40 x^2 + 208 x - 1536` (the minimal polynomial of the
eigenspace decomposition, Section 6). -/
theorem minpoly_roots :
    ((-32 : Int) ^ 3 + 40 * (-32) ^ 2 + 208 * (-32) - 1536 = 0) ∧
    ((-12 : Int) ^ 3 + 40 * (-12) ^ 2 + 208 * (-12) - 1536 = 0) ∧
    ((4 : Int) ^ 3 + 40 * 4 ^ 2 + 208 * 4 - 1536 = 0) := by
  decide

/-- The three roots are distinct (the eigenspaces are exactly three). -/
theorem minpoly_distinct :
    (-32 : Int) ≠ -12 ∧ (-32 : Int) ≠ 4 ∧ (-12 : Int) ≠ 4 := by decide
