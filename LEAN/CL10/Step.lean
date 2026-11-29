/-
The step layer: Theorem 4 of the paper (`doc/paper_exact.md` §4.1) —
unitarity and `det U = 1` for the internal step `U = U(pi/2)` — and the
real form (§4.2): conjugation acts on the module as phase negation, so
the antiunitary `J` is complex conjugation itself and `J^2 = +1`.

Everything is exact: the step is the certified monomial matrix `U2`
(`CL10.Clifford`), its entries are `±1`, `±i`, and the checks are
`native_decide` computations in the monomial layer, not floats.
-/
import CL10.Clifford
import CL10.Data
import CL10.Link
open Matrix
open scoped Kronecker

/-! ## Conjugation and the real form (paper §4.2) -/

/-- Conjugation of `i^k` is `i^(-k)`. -/
lemma star_iPow (p : Fin 4) : star (iPow p) = iPow (-p) := by
  revert p
  decide

/-- Negation of the phase only: the conjugate monomial matrix. -/
def MonMat.conjPhase (M : MonMat) : MonMat where
  perm := M.perm
  phase := fun i => -M.phase i

/-- The entrywise statement of `Φ`. -/
lemma phi_apply (M : MonMat) (i j : Fin 32) :
    Φ M i j = if M.perm i = j then iPow (M.phase i) else 0 := rfl

/-- Conjugation of a certified generator is phase negation: the module is
conjugate to itself, the intertwiner is the identity, `J^2 = +1` (real,
Majorana type — `Cl(10,0) ~ M_32(R)`). -/
theorem conj_h (a : Fin 10) :
    Matrix.map (Φ (h a)) star = Φ (MonMat.conjPhase (h a)) := by
  classical
  funext i j
  by_cases hj : (h a).perm i = j
  · simp [Matrix.map_apply, phi_apply, MonMat.conjPhase, hj, star_iPow]
  · simp [Matrix.map_apply, phi_apply, MonMat.conjPhase, hj, star_zero]

/-- `J^2 = +1`: conjugation twice is the identity. -/
theorem conj_conj (M : Matrix (Fin 32) (Fin 32) GaussianInt) :
    Matrix.map (Matrix.map M star) star = M := by
  funext i j
  simp [Matrix.map_apply, star_star]

/-! ## Unitarity (Theorem 4, first half) -/

/-- `U U† = I` for the internal step, exactly. -/
theorem U2_unitary : (Φ U2).conjTranspose * (Φ U2) = 1 := by
  classical
  native_decide

/-! ## The unit determinant (Theorem 4, second half) -/

/-- The permutation matrix of `σ` over the Gaussian integers. This sits *outside* the
noncomputable section below: its body is computable, so the compiled evaluator can
multiply it natively (`perm_step_unitary`), which is why it is not grouped with the
determinant lemmas. -/
def permMat (σ : Equiv.Perm (Fin 32)) : Matrix (Fin 32) (Fin 32) GaussianInt :=
  Matrix.of fun i j => if σ i = j then 1 else 0

noncomputable section

/-- A monomial matrix is a diagonal times a permutation matrix. -/
lemma phi_eq_diag_mul_perm (M : MonMat) (σ : Equiv.Perm (Fin 32))
    (hσ : σ.toFun = M.perm) :
    Φ M = Matrix.diagonal (fun i => iPow (M.phase i)) * permMat σ := by
  classical
  funext i j
  rw [show Φ M i j = if M.perm i = j then iPow (M.phase i) else 0 from rfl,
    Matrix.mul_apply]
  simp only [Matrix.diagonal_apply, permMat, Matrix.of_apply, ite_mul, mul_ite,
    zero_mul, mul_zero]
  rw [Finset.sum_congr rfl (fun x _ => ite_zero_comm (iPow (M.phase i) * 1)),
    Finset.sum_ite_eq_of_mem Finset.univ i
      (fun k => if σ k = j then iPow (M.phase i) * 1 else 0)
      (Finset.mem_univ _)]
  have hsi : σ i = M.perm i := congrFun hσ i
  by_cases hj : M.perm i = j
  · rw [if_pos hj, if_pos (hsi.trans hj), mul_one]

  · rw [if_neg hj, if_neg (fun h2 => hj (hsi.symm.trans h2))]

/-- The determinant of the permutation matrix is the sign. -/
lemma det_permMat (σ : Equiv.Perm (Fin 32)) :
    (permMat σ).det = (σ.sign : GaussianInt) := by
  classical
  rw [Matrix.det_apply]
  have hprod : ∀ τ : Equiv.Perm (Fin 32),
      (∏ i, (permMat σ) (τ i) i) = if τ = σ.symm then 1 else 0 := by
    intro τ
    by_cases h : τ = σ.symm
    · rw [h]
      have h5 : (∏ i, (permMat σ) (σ.symm i) i) = 1 := by
        rw [Finset.prod_congr rfl (fun i _ => show (permMat σ) (σ.symm i) i = 1
              by simp [permMat, Matrix.of_apply, Equiv.apply_symm_apply])]
        rw [Finset.prod_const_one]
      rw [h5]
      simp
    · by_cases h3 : ∀ i : Fin 32, σ (τ i) = i
      · exfalso
        exact h (Equiv.ext (fun i => by
          rw [← Equiv.symm_apply_apply σ (τ i), h3 i]))
      · obtain ⟨i, hi⟩ := not_forall.mp h3
        rw [if_neg h]
        exact Finset.prod_eq_zero (Finset.mem_univ i)
          (by simp [permMat, Matrix.of_apply, hi] :
            (permMat σ) (τ i) i = 0)
  have hsm : ∀ τ : Equiv.Perm (Fin 32),
      Equiv.Perm.sign τ • ∏ i, (permMat σ) (τ i) i =
        if τ = σ.symm then (τ.sign : GaussianInt) else 0 := by
    intro τ
    rw [hprod τ]
    by_cases h : τ = σ.symm
    · rw [if_pos h, if_pos h]
      simp [Units.smul_def]
    · rw [if_neg h, if_neg h, smul_zero]
  rw [Finset.sum_congr rfl (fun τ _ => hsm τ),
    Finset.sum_ite_eq' Finset.univ σ.symm
      (fun τ => (Equiv.Perm.sign τ : GaussianInt)),
    if_pos (Finset.mem_univ σ.symm)]
  simp [Equiv.Perm.sign_symm]

/-- The determinant of a monomial matrix: sign times entry product. -/
lemma det_MonMat (M : MonMat) (σ : Equiv.Perm (Fin 32))
    (hσ : σ.toFun = M.perm) :
    (Φ M).det = (σ.sign : GaussianInt) * ∏ i : Fin 32, iPow (M.phase i) := by
  rw [phi_eq_diag_mul_perm M σ hσ, Matrix.det_mul, det_permMat σ,
    Matrix.det_diagonal, mul_comm]

end noncomputable section
def stepPermInv (i : Fin 32) : Fin 32 :=
  ((List.ofFn (fun j : Fin 32 => j)).find?
    (fun j => decide (U2.perm j = i))).getD ⟨0, by omega⟩

def stepPerm : Equiv.Perm (Fin 32) where
  toFun := U2.perm
  invFun := stepPermInv
  left_inv := by
    classical
    native_decide
  right_inv := by
    classical
    native_decide

lemma stepPerm_toFun : stepPerm.toFun = U2.perm := rfl

/-- `det U = 1` for the internal step, exactly (Theorem 4). -/
theorem det_U2 : (Φ U2).det = 1 := by
  rw [det_MonMat U2 stepPerm stepPerm_toFun]
  native_decide

/-! ## Why the cell step is unitary: the Kronecker structure (Theorem 4, §4.1)

The full cell step `M` of Theorem 4 is a position part tensored with the internal step,
`M = P ⊗ U ^ 6` on the `36` levels. Its unitarity is then *structural*: the Kronecker
product of two unitary factors is unitary, entrywise over the two index sorts. The
position half is decided on the certified permutation of the internal step. The
`36`-level matrix itself, and the cell-level determinant phase `7.037e-17` the paper
prints, stay with the companion (`V43`): they are measurements of the built cell, not
identities of this kind. -/

/-- The Kronecker product of two unitary factors is unitary: `(A ⊗ₖ B)† (A ⊗ₖ B)` is the
product of the two Gram matrices, `(A† A) ⊗ₖ (B† B)`. So `A† A = I` and `B† B = I` force
`(A ⊗ₖ B)† (A ⊗ₖ B) = I` — the cell step's unitarity is inherited, not measured. -/
theorem kronecker_unitary {n m : Type} [Fintype n] [DecidableEq n] [Fintype m]
    [DecidableEq m] (A : Matrix n n GaussianInt) (B : Matrix m m GaussianInt) :
    (A ⊗ₖ B)ᴴ * (A ⊗ₖ B) = (Aᴴ * A) ⊗ₖ (Bᴴ * B) := by
  rw [conjTranspose_kronecker, ← mul_kronecker_mul]

/-- The position part of the cell step is unitary on the certified permutation:
`P† P = I` for the permutation matrix of the internal step's own permutation. -/
theorem perm_step_unitary :
    (permMat stepPerm).conjTranspose * permMat stepPerm = 1 := by
  classical
  native_decide

/-! ## The quarter clock: exact order `8`, and no selection (Theorem 6, §4.3, §8)

At the closed clock `g = pi/4` each plane factor of the step is
`(1 / sqrt 2) (I - i T_ab)` with `T_ab = i h_a h_b` the certified plane generator
of `CL10.Link` (`biv`, whose square is `1` by `biv_sq`) — that is
`2^(-1/2) (1 + h_a h_b)`, the factor the companion `LEAN/census_order.py` builds
as `c4 • I - i • s4 • T`. The ordered product is `2^(-45/2) Q` with `Q` a
*Gaussian-integer* matrix, genuinely non-monomial: this is the step `CL10.Basic`
points at when it says the matrix layer, not the monomial one, is where such
matrices live. The order is then three decidable integer-matrix facts: for an
integral `Q`, `(2^(-45/2) Q)^(2k) = I` holds exactly when `Q^(2k) = 2^(45k) • 1`,
and `2^(-45/2) Q ≠ 1` since `Q` is integral and `2^(-45/2)` irrational. That is
what the companion prints as the float `err8_canonique = 4.8867655767170405e-15`:
decided here rather than measured, and decided for a certified *non-canonical*
ordering as well, so the closure provably selects nothing.

The product is decided in the `(re, im)` *integer coordinates* of `CL10.Basic`
("Integer coordinates for the matrix layer"): `Mathlib`'s `GaussianInt` ring instances
are noncomputable, so the `45`-factor product of dense `32 × 32` matrices cannot be
compiled and run natively, while the identical arithmetic on a table of integer pairs
is. The table entries are read off the certified factor itself, so nothing is
re-typed: `(1, 0)` is the identity entry and the phase table is the coordinate form of
`iPow`. -/

/-- One quarter-clock factor without its `2^(-1/2)`: `1 + Φ (h_a h_b)`, an integer
table read off the certified generator product `h_a * h_b`. -/
def qFac (a b : Fin 10) : GiTab :=
  let m := h a * h b
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j =>
    giAddG (if i = j then (1, 0) else (0, 0))
      (if m.perm i = j then giPhase (m.phase i) else (0, 0))

/-- The same factor from its code `10 * a + b` of `pairs45`. -/
def qOfCode (c : Nat) : GiTab :=
  qFac ⟨(c / 10) % 10, by omega⟩ ⟨c % 10, by omega⟩

/-- The integer matrix `Q` of an ordering: the ordered product of its `45`
quarter-clock factors. -/
def qProd (ord : List Nat) : GiTab := (ord.map qOfCode).foldr qMul qOne

/-- `Q` at the canonical factor order. -/
def Qcan : GiTab := qProd pairs45

/-- `Q` at a certified non-canonical order, drawn from the archived `79` closed
orderings of `closed` (whose *first* row is the canonical one). -/
def Qwit : GiTab := qProd (closed.getD 1 pairs45)

/-- `Q^2`, `Q^4`, `Q^8`, multiplied in these coordinates. -/
def qSq (A : GiTab) : GiTab := qMul A A

def qFourth (A : GiTab) : GiTab := qMul (qSq A) (qSq A)

def qEighth (A : GiTab) : GiTab := qMul (qFourth A) (qFourth A)

/-- The quarter-clock step has exact order `8` at the canonical order: `Q^8 =
2^180 • 1` closes `2^(-45/2) Q`, while neither its square nor its fourth power is
the matching scalar identity — so the order is neither `2` nor `4` (nor `1`,
`2^(-45/2)` being irrational). This is the canonical instance of
`closure_order_eight_count`; the reason its `qFourth Qcan ≠ qScalar (2 ^ 90)` conjunct
holds is measured by the census below: the canonical row lies in the `59`-row group
with `Q^4 = -(2^90) • 1`, so the normalized step has `S^4 = -I ≠ I`. -/
theorem closure_order_eight :
    qEighth Qcan = qScalar (2 ^ 180) ∧ qFourth Qcan ≠ qScalar (2 ^ 90)
      ∧ qSq Qcan ≠ qScalar (2 ^ 45) := by
  native_decide

/-- The archived witness is a different ordering of the same `45` factors. -/
theorem closure_witness_ne_canonical : closed.getD 1 pairs45 ≠ pairs45 := by decide

/-- Closure does not select the canonical order: a certified non-canonical
re-ordering from the archived `79` closes at the quarter clock with the same exact
order `8`. This is the witness instance of `closure_order_eight_count`; the reason
its `qFourth Qwit ≠ qScalar (2 ^ 90)` conjunct holds is measured by the census below:
this row lies in the `59`-row group with `Q^4 = -(2^90) • 1`, so the normalized step
has `S^4 = -I ≠ I` while `S^8 = I`. -/
theorem closure_not_selecting :
    qEighth Qwit = qScalar (2 ^ 180) ∧ qFourth Qwit ≠ qScalar (2 ^ 90)
      ∧ qSq Qwit ≠ qScalar (2 ^ 45) := by
  native_decide

/-! ### The exact closure census of the whole archived family

`closure_order_eight` and `closure_not_selecting` are two sampled instances. The
archived V556 books themselves — `Data.closed` (the `79` orderings that close at the
quarter clock) and `Data.census` (the `299` of the frozen family) — decide the same
facts for **every** ordering of the certified family: the closure is the exact
unit-free `Q^8 = 2^180 • 1`, `78` of the `79` closed orderings have exact order `8`
and exactly one closes early at order `4`, and none of the `220` destroyed orderings
closes at all.

The normalization is what makes the `Q^4` reading an order statement: the published
step is `S = 2^(-45/2) Q`, so `S^4 = 2^(-90) • Q^4`. `Q^4 = -(2^90) • 1` gives
`S^4 = -I ≠ I` with `S^8 = I` — exact order `8` — while `Q^4 = +(2^90) • 1` gives
`S^4 = I`, an order-`4` step. -/

/-- `Q^2`, `Q^4`, `Q^8` of an ordering, each multiplied once and shared. The naive
`qEighth (qProd o)` recomputes its argument (`qFourth = qMul (qSq A) (qSq A)`,
`qEighth = qMul (qFourth A) (qFourth A)`) and costs `≈ 52` dense `32 × 32`
multiplications per ordering; the predicates over the whole archived list run on
these three shared powers instead, `48` multiplications for the whole census row. -/
def powers8 (o : List Nat) : GiTab × GiTab × GiTab :=
  let p := qProd o
  let s := qMul p p
  let f := qMul s s
  (s, f, qMul f f)

/-- Closure of the quarter clock at this ordering: `Q^8 = 2^180 • 1`. -/
def closes8 (o : List Nat) : Bool := (powers8 o).2.2 == qScalar (2 ^ 180)

/-- Exact order `8` for the step `2^(-45/2) Q`: the eighth power closes and neither
the square nor the fourth power is the matching scalar identity — the predicate of
`closure_order_eight`, now run over the whole archived list. -/
def orderEight (o : List Nat) : Bool :=
  let p := powers8 o
  p.2.2 == qScalar (2 ^ 180) && p.2.1 != qScalar (2 ^ 90) && p.1 != qScalar (2 ^ 45)

/-- Every one of the archived `79` closed orderings satisfies the exact closure at
the quarter clock, with no Gaussian unit in front of the scalar: `Q^8 = 2^180 • 1`
on all `79` rows. This is the general form of `closure_order_eight` and
`closure_not_selecting`, which are its canonical and witness instances. -/
theorem closure_order_eight_closed79 : closed.all closes8 = true := by
  native_decide

/-- `78` of the `79` closed orderings have exact order `8` for the normalized step:
`78` rows in a certified family of permutations of the same `45` quarter-clock
factors, one permutation per row. -/
theorem closure_order_eight_count : (closed.filter orderEight).length = 78 := by
  native_decide

/-- Exactly one of the `79` closed orderings closes early, at order `4`: the row at
index `56` of `Data.closed`, the second of the `24` seeded shuffles that close (the
order-`4` index printed by the interpreted census probe, `closed` filtered by
`qFourth (qProd o) = qScalar (2 ^ 90)` — a single index, `56`). The split is a
property of the certified family: each ordering permutes the `45` plane factors, and
this permutation makes the product close at the half clock. -/
theorem closure_order_four_count :
    (closed.filter (fun o => closes8 o && !orderEight o)).length = 1 := by
  native_decide

/-- The destroyed half of the frozen family is `299 - 79 = 220` orderings: the two
books are disjoint, and this count is exactly the census minus the closed list. The
`decide` is kernel arithmetic on the two books (`299 × 79` rows of `45` codes compared
by list equality), which needs the same raised recursion depth the other book-reading
`decide`s of the kernel use. -/
theorem closure_destroyed_count :
    (census.filter (fun o => !closed.contains o)).length = 220 := by
  set_option maxRecDepth 200000 in decide

/-- None of the `220` destroyed orderings closes at the quarter clock, in the same
exact unit-free form as the closed side: `Q^8 ≠ 2^180 • 1` on every one of them. This
is the exact counterpart of the paper's float criterion for the destroyed rows
(deviation `≥ 0.75` on the closure residual). The destroyed set is *defined* as
census-minus-closed, so the theorem speaks about the certified family of `299`
orderings; the paper's destroyed count is a reading of the `4000`-ordering GPU
sample, not of this list. -/
theorem closure_destroyed_not_closed :
    (census.filter (fun o => !closed.contains o)).all
      (fun o => qEighth (qProd o) != qScalar (2 ^ 180)) = true := by
  native_decide

/-! ## The eigenphase mirror of Theorem 5 as decided trace data (§4.2)

`closure_order_eight` fixes the eigenvalues of the closed-clock step `2^(-45/2) Q` as
eight classes of `8`-th roots of unity, and the paper's Fig. 1(a) prints their
multiplicities `(10, 6, 10, 6)` as a reading of the spectrum. Both halves of that
reading are decided trace arithmetic on the certified product: no characteristic
polynomial, no `GaussianInt` eigen-solver — just the eight power sums of `Q`, computed
in the integer coordinates of `CL10.Basic` and read off the diagonal. -/

/-- `Q ^ 3`, `Q ^ 5`, `Q ^ 6`, `Q ^ 7` in the same coordinates, as top-level definitions
so that the compiled evaluator shares the `45`-factor product of `Qcan` and its squares
instead of rebuilding it at each use. -/
def qCube : GiTab := qMul Qcan (qSq Qcan)

def qFifth : GiTab := qMul (qFourth Qcan) Qcan

def qSixth : GiTab := qMul (qFourth Qcan) (qSq Qcan)

def qSeventh : GiTab := qMul (qFourth Qcan) qCube

/-- The odd power sums of `Q` are integer, not Gaussian: their imaginary part is exactly
`0`. The step's power sums are those integers times the real scalar `2 ^ (-45 k / 2)`, so
they are real — and by the discrete-Fourier characterization of a multiset, a spectrum
whose power sums are all real is invariant under `zeta ↦ zeta⁻¹ = conjugate`. That is the
`±` pairing of Theorem 5 (each eigenphase with its mirror), decided on the certified
closed-clock product rather than read off a computed spectrum. -/
theorem mirror_pairing :
    (giTrace Qcan).2 = 0 ∧ (giTrace qCube).2 = 0 ∧ (giTrace qFifth).2 = 0
      ∧ (giTrace qSeventh).2 = 0 := by
  native_decide

/-- The decided power sums of the closed-clock product, as exact integers: `2 ^ 25` and
`- 2 ^ 70`, `- 2 ^ 115`, `2 ^ 160` at the odd powers, `0` at `2` and `6`, and
`- 32 x 2 ^ 90`, `32 x 2 ^ 180` at `4` and `8` (`closure_order_eight`). Divided by the
step's eigenvalue scale `2 ^ (45 k / 2)`, the odd ones are the `± 4 sqrt 2` of the
`± pi/4`, `± 3pi/4` classes and the even ones the integers `-32` and `32`. -/
theorem power_sum_values :
    giTrace Qcan = (2 ^ 25, 0) ∧ giTrace (qSq Qcan) = (0, 0)
      ∧ giTrace qCube = (-(2 ^ 70), 0)
      ∧ giTrace (qFourth Qcan) = (-(32 * 2 ^ 90), 0)
      ∧ giTrace qFifth = (-(2 ^ 115), 0) ∧ giTrace qSixth = (0, 0)
      ∧ giTrace qSeventh = (2 ^ 160, 0) := by
  native_decide

/-- The cosine of the class `k pi / 4` in the `sqrt 2`-cleared normalization that the
integer power sums above live in: `2 cos (k pi / 4)` at even `k`, `sqrt 2 cos (k pi / 4)`
at odd `k` — for odd `k` the cosine is `± sqrt 2 / 2`, so the cleared value is the sign
`±1`. Exact integers, no trigonometry. -/
def cosCleared : Nat → Rat
  | 0 => 2
  | 1 => 1
  | 2 => 0
  | 3 => -1
  | 4 => -2
  | 5 => -1
  | 6 => 0
  | 7 => 1
  | _ => 0

/-- The same cleared cosine for the conjugate class `3 k pi / 4`. -/
def cosCleared3 : Nat → Rat
  | 0 => 2
  | 1 => -1
  | 2 => 0
  | 3 => 1
  | 4 => -2
  | 5 => 1
  | 6 => 0
  | 7 => -1
  | _ => 0

/-- The cleared power sums of Theorem 5's spectrum are exactly those of the reading Fig.
1(a) prints: the four conjugate classes `± pi/4`, `± 3pi/4` with multiplicities
`10, 10, 6, 6`, whose cleared `k`-th power sum is `10 x cosCleared k + 6 x cosCleared3 k`
(the two `±` pairs contribute the doubled cosine). The left column divides the decided
integers of `power_sum_values` by the exact eigenvalue scale — `2 ^ (45 k / 2)` at even
`k`, `2 ^ ((45 k + 1) / 2)` at odd `k`, the extra factor being the single `sqrt 2` that
scale leaves behind — and the eight power sums of a multiset over eight classes determine
that multiset. So the `(10, 6, 10, 6)` multiplicities are decided arithmetic, not a
measured reading. -/
theorem phase_multiplicities :
    ([ 32, 2 ^ 25 / 2 ^ 23, 0 / 2 ^ 45, -(2 ^ 70) / 2 ^ 68, -(32 * 2 ^ 90) / 2 ^ 90,
        -(2 ^ 115) / 2 ^ 113, 0 / 2 ^ 135, 2 ^ 160 / 2 ^ 158 ] :
      List Rat)
      = (List.range 8).map
        (fun k => (10 : Rat) * cosCleared k + (6 : Rat) * cosCleared3 k) := by
  native_decide

/-! ## The 36-level cell module: `B`-parity, the singlet decoupling, the determinant

The cell of Theorem 4 has `36` levels: the `32` of the internal module plus four
singlet levels. The companion builds it (`cl10/cell.py`: `internal`, `parity_np`,
`gauge_ext_np`), and its only non-exact entries are the two singlet phase angles,
which are ladder numbers (`phase_A`, `phase_B` - the rung phases at the elementary
time). This section puts the exact part of that structure in the kernel: the
`B`-parity `diag (I_32, +1, +1, -1, -1)`, the decoupling of the `45` generators from
the singlet sectors, and the paper's `det M = 1` on the `36` levels - the latter
proved for **any** angles, so the phases stay inputs while the determinant stops
being a measured number (the printed cell-level phase `7.037e-17` of `V43` stays a
measurement of the built cell, not of this law).

The index type is `Fin 32 ⊕ Fin 4` so that `Mathlib`'s `Matrix.fromBlocks` machinery
applies: each proof below rewrites block products (`Matrix.fromBlocks_multiply`) and
then discharges four sign computations on a `Fin 4` diagonal. Nothing is
`native_decide`d on a `36 x 36` `GaussianInt` product - the ring instances of
`GaussianInt` are noncomputable, so such a product cannot be compiled (the note in
`CL10/Basic.lean` on the `GiTab` coordinates) - and no float enters. The
determinant of a *block-diagonal* matrix here uses the triangular block lemma
`Matrix.det_fromBlocks_zero₂₁`; the general Schur-complement law with its
invertibility hypothesis stated is `CL10.Limits.schur_phase_law`.
-/

/-- The identity of the cell as a block-diagonal matrix: what `parityCell_sq` reduces
to once its block products are normalized. -/
private theorem one_fromBlocks :
    (1 : Matrix (Fin 32 ⊕ Fin 4) (Fin 32 ⊕ Fin 4) GaussianInt)
      = Matrix.fromBlocks 1 0 0 1 := by
  refine Matrix.ext (by intro x y; cases x with
    | inl x =>
      cases y with
      | inl y =>
        rw [Matrix.one_apply, Matrix.fromBlocks_apply₁₁, Matrix.one_apply]
        simp only [Sum.inl.injEq]
      | inr y =>
        rw [Matrix.one_apply, Matrix.fromBlocks_apply₁₂, Matrix.zero_apply]
        exact ite_eq_right Sum.inl_ne_inr
    | inr x =>
      cases y with
      | inl y =>
        rw [Matrix.one_apply, Matrix.fromBlocks_apply₂₁, Matrix.zero_apply]
        exact ite_eq_right Sum.inr_ne_inl
      | inr y =>
        rw [Matrix.one_apply, Matrix.fromBlocks_apply₂₂, Matrix.one_apply]
        simp only [Sum.inr.injEq])

/-- The four singlet-sector `B`-parity signs `+1, +1, -1, -1`: the `B`-parity of the
cell is `diag (I_32, +1, +1, -1, -1)`, "exact by construction" (`cl10/cell.py:parity_np`).
The same four signs as a certified list are `CL10.Limits.bParity`, whose
`grading_matches_rungs` pairs them with the rung book. -/
def parityInts : Fin 4 → Int := fun i => ([1, 1, -1, -1] : List Int).getD i.val 0

/-- Each `B`-parity sign squares to `1`; decided on the four-element type - the only
ring computation this section performs. -/
private theorem parityInts_sq (i : Fin 4) : parityInts i * parityInts i = 1 := by
  revert i
  decide

/-- The `B`-parity of the cell as a `36 x 36` matrix: the identity on the `32`
internal levels and the four signs on the singlet levels. -/
def parityCell : Matrix (Fin 32 ⊕ Fin 4) (Fin 32 ⊕ Fin 4) GaussianInt :=
  Matrix.fromBlocks 1 0 0 (Matrix.diagonal fun i => (parityInts i : GaussianInt))

/-- `G = I_36` squared: `B`-parity is an involution on the whole cell - even on the
two `A` levels, odd on the two `B` levels, and the `32` block is untouched. -/
theorem parityCell_sq : parityCell * parityCell = 1 := by
  rw [show parityCell = Matrix.fromBlocks 1 0 0 (Matrix.diagonal
        fun i => (parityInts i : GaussianInt)) from rfl,
    Matrix.fromBlocks_multiply]
  simp only [Matrix.mul_one, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add,
    Matrix.diagonal_mul_diagonal]
  have hd : (fun i => (parityInts i : GaussianInt) * parityInts i)
      = fun _ => (1 : GaussianInt) := by
    funext i
    show ((parityInts i : GaussianInt) * (parityInts i : GaussianInt)) = 1
    rw [← Int.cast_mul, parityInts_sq i, Int.cast_one]
  rw [hd, Matrix.diagonal_one, ← one_fromBlocks]

/-- `det G = 1` on the `36` levels: the block determinant factors (the lower-left
block is `0`), the `32` block contributes `1`, and the four singlet signs multiply to
`(+1)(+1)(-1)(-1) = 1`. Decided integer arithmetic on four signs. -/
theorem parityCell_det : parityCell.det = 1 := by
  rw [show parityCell = Matrix.fromBlocks 1 0 0 (Matrix.diagonal
      fun i => (parityInts i : GaussianInt)) from rfl,
    Matrix.det_fromBlocks_zero₂₁, Matrix.det_one, Matrix.det_diagonal,
    one_mul, Fin.prod_univ_four]
  decide

/-- The `45` internal-plane generators extended to the cell: on `S` they act as
`h_a h_b` (`CL10.Link.biv`, the `16`-dimensional spinor rep of the link algebra) and
as `0` on the singlet sectors - "the singlets are singlets"
(`cl10/cell.py:gauge_ext_np`, which writes zeros into the `32:36` rows and columns). -/
def bivCell (p : Fin 45) : Matrix (Fin 32 ⊕ Fin 4) (Fin 32 ⊕ Fin 4) GaussianInt :=
  Matrix.fromBlocks (Φ (biv p)) 0 0 0

/-- Each extended generator squares to the projection onto `S`: `(h_a h_b)^2 = 1` on
the internal levels (`CL10.Link.biv_sq`) and `0` on the singlets, so
`X_A^2 = diag (I_32, 0, 0, 0, 0)` - not the identity of the cell. -/
theorem bivCell_sq (p : Fin 45) :
    bivCell p * bivCell p = Matrix.fromBlocks 1 0 0 0 := by
  rw [show bivCell p = Matrix.fromBlocks (Φ (biv p)) 0 0 0 from rfl,
    Matrix.fromBlocks_multiply, ← Φ_mul, biv_sq p, Φ_one]
  simp only [Matrix.mul_zero, Matrix.zero_mul, add_zero]

/-- `B`-parity commutes with every extended generator: on `S` the parity is the
identity, on the singlets the generators are `0`, so the two block matrices commute
blockwise. This is the kernel face of "`B` is a symmetry of the internal dynamics" -
the `B`-odd levels are exactly the four singlets the generators never touch. -/
theorem parityCell_comm_bivCell (p : Fin 45) :
    parityCell * bivCell p = bivCell p * parityCell := by
  rw [show parityCell = Matrix.fromBlocks 1 0 0 (Matrix.diagonal
        fun i => (parityInts i : GaussianInt)) from rfl,
    show bivCell p = Matrix.fromBlocks (Φ (biv p)) 0 0 0 from rfl,
    Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
  simp only [Matrix.one_mul, Matrix.mul_one, Matrix.mul_zero, Matrix.zero_mul,
    add_zero]

/-- The first singlet basis vector is in the kernel of every extended generator: the
extended generator is **not** invertible on the cell, which is why the paper's
`det M = 1` is a statement about the step and not about each of the `45` generators. -/
def singletBasis : Fin 32 ⊕ Fin 4 → GaussianInt :=
  fun x => if x = Sum.inr ⟨0, by omega⟩ then 1 else 0

/-- `X_A e_32 = 0`: the extended generator kills the singlet direction. -/
theorem bivCell_kills_singlets (p : Fin 45) : bivCell p *ᵥ singletBasis = 0 := by
  rw [show bivCell p = Matrix.fromBlocks (Φ (biv p)) 0 0 0 from rfl,
    Matrix.fromBlocks_mulVec]
  have h1 : (singletBasis ∘ Sum.inl) = 0 := by
    funext x
    simp [singletBasis]
  simp only [h1, Matrix.mulVec_zero, Matrix.zero_mulVec, zero_add]
  funext i
  cases i <;> rfl

/-- The singlet diagonal of the certified cell step: `e^{+i theta_A}, e^{-i theta_A},
e^{+i theta_B}, e^{-i theta_B}` - each level with its conjugate (`cl10/cell.py:internal`,
entries `U[32,32] .. U[35,35]`). The angles are arguments, not numbers: their values are
ladder facts (`phase_X = rung_X / M_P`), and `Complex.exp` is the analytic exponential,
not a float. -/
noncomputable def phaseEntry (θA θB : ℂ) : Fin 4 → ℂ
  | 0 => Complex.exp (Complex.I * θA)
  | 1 => Complex.exp (-Complex.I * θA)
  | 2 => Complex.exp (Complex.I * θB)
  | 3 => Complex.exp (-Complex.I * θB)
  | _ => 0

/-- The four singlet levels as a diagonal complex matrix, symbolic in the two angles. -/
noncomputable def phaseDiag (θA θB : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  Matrix.diagonal (phaseEntry (θA : ℂ) (θB : ℂ))

/-- The singlet block has determinant `1` for **any** angles: the four exponentials
multiply to `e^{i theta_A} e^{-i theta_A} e^{i theta_B} e^{-i theta_B} = e^0 = 1`
because each level is paired with its conjugate. The phases contribute no determinant
phase at all. -/
theorem phaseDiag_det (θA θB : ℝ) : (phaseDiag θA θB).det = 1 := by
  rw [phaseDiag, Matrix.det_diagonal, Fin.prod_univ_four]
  simp only [phaseEntry, neg_mul, ← Complex.exp_add]
  simp

/-- `det M = 1` on the `36` levels, for any singlet angles: the cell step is block
diagonal (`cl10/cell.py:internal` writes `U32` into the `32` block and the four
phases on the diagonal), so its determinant is the product of the two block
determinants - `1` from the internal step (`det_U2` above, over the Gaussian
integers) and `1` from the conjugate singlet pairs (`phaseDiag_det`). This is the
exact content of the paper's "the cell step is special-unitary": the `36`-level
determinant is a law, not a measurement. Stated over `ℂ` with a hypothesis on the
upper block precisely to avoid a `GaussianInt ->+* ℂ` coercion bridge. -/
theorem det_cell_step (A : Matrix (Fin 32) (Fin 32) ℂ) (hA : A.det = 1)
    (θA θB : ℝ) :
    (Matrix.fromBlocks A 0 0 (phaseDiag θA θB)).det = 1 := by
  rw [Matrix.det_fromBlocks_zero₂₁, phaseDiag_det θA θB, hA, mul_one]

/-! ## The module sizes the paper prints (the books of `Data.lean`)

The `32` of the one-object spectrum, the `36` of the cell module and the real-form
`32 / 1` are booked counts (`V43 one_object.n_levels`, `V196 content.levels`,
`V117 T1.intertwiner_rank` / `intertwiner_nullity`, all entries of `Data.rankBook`).
What the kernel adds is their exact shape: the cardinality of the module they are
read on. The constructions themselves — the `36 x 36` cell matrix, the perturbation
census behind `Q h Q† = h*` at `1.0e-15` (`v117_real_form.json`) — stay `measured`,
not derived; the certified datum is the artefact named here.

**No rank-over-`ℚ` theorem is available for these numbers**, and the reason is in the
artefacts, not in the kernel: `V418 t0_v`, `V78`, `V117 T1` and `V43 one_object` store
the rank *readings* (`numpy.linalg.matrix_rank`) and their float deviations, never the
matrices they were read from — there is no exported integer matrix whose rank could be
taken. The adjoint case is the exception precisely because its shape is reconstructible:
`CL10.Link.adjoint_bivectors_independent` proves the `55` `Λ²`-generators of the eleven
directions ℚ-independent in the free module on their ordered pairs, which is a statement
about a shape, not about a float reading. -/

/-- The one-object module has `32` levels: the cardinality of the spinor module the
step acts on, tied to the booked `V43` level count. That count is a spectral reading
— the number of levels the eigendecomposition of the built one-object matrix reports —
and what this theorem decides is its equality to the exact cardinality, not the
reading. -/
theorem module_dim_32 : Fintype.card (Fin 32) = 32 ∧ rankBook.getD 5 0 = 32 := by decide

/-- The cell module is the `32` spinor levels plus the two neutral singlet pairs of
the declared step: `32 + 2 * 2 = 36`, tied to the booked `V196` level count (the
`36`-level matrix and its determinant phase stay `V43`). -/
theorem cell_levels_36 : 32 + 2 * 2 = 36 ∧ rankBook.getD 6 0 = 36 := by decide

/-- The real-form book: the intertwiner that implements `Q h Q† = h*` has rank `32`
— exactly the cardinality of the module it acts on — and nullity `1` (`V117`). The
`32` is a `numpy.linalg.matrix_rank` reading on a float basis; the equality to the
module cardinality is the exact check of its **shape**, not of the measurement — and no
rank-over-`ℚ` theorem is available for `32 / 1`, because `V117` books the reading and the
float deviation, never the intertwiner matrix itself (see the section above). -/
theorem real_form_book_rank :
    rankBook.getD 3 0 = 32 ∧ rankBook.getD 4 0 = 1 ∧ Fintype.card (Fin 32) = 32 := by
  decide
