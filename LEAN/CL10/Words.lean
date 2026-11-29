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

/-! ## 4. The certified moment system and Cramer elimination

The paper recovers the tower multiplicities `32 + 288 + 1120` by "exact
Cramer elimination on the moment system ($\det = -11520$, sum $1440$)"
(`doc/final_publication.md`, Section 6). That sentence is three decidable
integer facts about the certified eigenvalues of `minpoly_roots` above:
the `3 x 3` moment matrix built from `4, -12, -32` has the printed
determinant, the printed triple solves the printed system
(`1440, 0, 92160`), and the determinant is nonzero - so the triple is the
*unique* solution and the multiplicities are forced, not fitted. No
Cramer's rule is needed: a solution of a square system plus a nonzero
determinant is uniqueness. The eigenvalue order below is the sign
convention - the Vandermonde of `[4, -12, -32]` is
`(-12 - 4) * (-32 - 4) * (-32 + 12) = -11520`, the printed digit, so the
ordering is read off the manuscript, not chosen.
-/

open Matrix

/-- The three certified Casimir eigenvalues of `T . L` (`minpoly_roots`,
`minpoly_distinct`) in the order that fixes the printed determinant. -/
def momentLambdas : List Int := [4, -12, -32]

/-- The moment matrix of the tower: row `i` is `(1, λ, λ², λ³)`-prefix
`(1, λ, λ²)` evaluated at the certified eigenvalue `λ_j`, so
`momentMatrix.mulVec m` is `(Σ m_j, Σ λ_j m_j, Σ λ_j² m_j)`. -/
def momentMatrix : Matrix (Fin 3) (Fin 3) Int :=
  fun i j => (momentLambdas.getD j.val 0 : Int) ^ i.val

/-- The printed right-hand side: `Tr I = 1440` on the `32 (x) 45` module,
`Tr (T . L) = 0`, `Tr (T . L)² = 92 160`
(`doc/final_publication.md`, Section 6). -/
def momentRhs : Fin 3 → Int :=
  fun i => ([1440, 0, 92160] : List Int).getD i.val 0

/-- The multiplicities the system forces, ordered as `momentLambdas`. -/
def towerMults : List Int := [1120, 288, 32]

/-- The same triple as a vector. -/
def towerVec : Fin 3 → Int := fun j => towerMults.getD j.val 0

/-- The printed determinant: the moment matrix is the Vandermonde of
`4, -12, -32`, whose determinant is `-11520`. -/
theorem moment_det : momentMatrix.det = -11520 := by
  rw [Matrix.det_apply]
  decide

/-- The moment system is nonsingular: the same determinant, nonzero.
Together with `moment_system` this is uniqueness - the triple
`(1120, 288, 32)` is the *only* solution of the certified system, so the
multiplicities are recovery, not a fit. -/
theorem moment_matrix_nonsing : momentMatrix.det ≠ 0 := by
  rw [moment_det]
  decide

/-- The certified triple solves the certified moment system:
`32 + 288 + 1120 = 1440`, `4 x 1120 - 12 x 288 - 32 x 32 = 0` and
`16 x 1120 + 144 x 288 + 1024 x 32 = 92 160`. -/
theorem moment_system : momentMatrix.mulVec towerVec = momentRhs := by
  ext i
  fin_cases i <;> decide

/-- The fourth datum the system did not need: the same eigenvalues and
multiplicities also reproduce the printed third moment
`Tr (T . L)³ = -1 474 560`. -/
theorem third_moment :
    List.sum ((List.zip momentLambdas towerMults).map fun p => p.1 ^ 3 * p.2) =
      -1474560 := by
  decide

/-- The recovered triple is the one the paper prints and
`CL10.Precision.towerEigs` certifies as partitioning `32 (x) 45 = 1440`:
`[(-32, 32), (-12, 288), (4, 1120)]` (`Precision.tower_partition`,
`Precision.tower_count`). Stated over the literal because
`CL10/Words.lean` imports `Mathlib` only - no dependency edge is added to
the graph. -/
theorem tower_matches_precision :
    (List.zip momentLambdas towerMults).reverse = [(-32, 32), (-12, 288), (4, 1120)] := by
  decide
