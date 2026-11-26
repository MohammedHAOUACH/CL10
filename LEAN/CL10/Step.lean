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

noncomputable section

/-- The permutation matrix of `σ` over the Gaussian integers. -/
def permMat (σ : Equiv.Perm (Fin 32)) : Matrix (Fin 32) (Fin 32) GaussianInt :=
  Matrix.of fun i j => if σ i = j then 1 else 0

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
