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
`2^(-45/2)` being irrational). -/
theorem closure_order_eight :
    qEighth Qcan = qScalar (2 ^ 180) ∧ qFourth Qcan ≠ qScalar (2 ^ 90)
      ∧ qSq Qcan ≠ qScalar (2 ^ 45) := by
  native_decide

/-- The archived witness is a different ordering of the same `45` factors. -/
theorem closure_witness_ne_canonical : closed.getD 1 pairs45 ≠ pairs45 := by decide

/-- Closure does not select the canonical order: a certified non-canonical
re-ordering from the archived `79` closes at the quarter clock with the same exact
order `8`. -/
theorem closure_not_selecting :
    qEighth Qwit = qScalar (2 ^ 180) ∧ qFourth Qwit ≠ qScalar (2 ^ 90)
      ∧ qSq Qwit ≠ qScalar (2 ^ 45) := by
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
