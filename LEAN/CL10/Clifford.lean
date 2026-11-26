/-
The Clifford layer: the ten certified generators, their `Cl(10,0)`
relations, the pseudoscalar and the half-angle product. Everything here is
a decidable computation in the monomial layer of `CL10.Basic` — the kernel
checks the identities of the paper, not a float.

Paper anchors (`doc/paper_exact.md`): Axiom 1 (the module), Theorem 1
(unitarity inputs), the `16 / 16-bar` split, and the ordering statement of
Section 4.3 (the census, V556).
-/
import CL10.Basic


/-! ## The Cl(10,0) relations (Axiom 1, verified exactly) -/

/-- Each generator squares to the identity. -/
theorem h_sq : ∀ a : Fin 10, h a * h a = 1 := by
  native_decide

/-- Any two distinct generators anticommute. -/
theorem h_anti : ∀ a b : Fin 10, a < b → h a * h b = -(h b * h a) := by
  native_decide

/-- The same two facts as matrix identities over the Gaussian integers. -/
theorem h_sq_mat (a : Fin 10) : Φ (h a) * Φ (h a) = 1 := by
  rw [← Φ_mul, h_sq a, Φ_one]

theorem h_anti_mat (a b : Fin 10) (hab : a < b) :
    Φ (h a) * Φ (h b) = -(Φ (h b) * Φ (h a)) := by
  rw [← Φ_mul, h_anti a b hab,
      show (-(h b * h a)) = MonMat.neg (h b * h a) from rfl, Φ_neg, ← Φ_mul]

/-! ## The pseudoscalar: the `16 / 16-bar` split -/

/-- The pseudoscalar `w = h_0 h_1 ... h_9`. -/
def wMon : MonMat :=
  h 0 * h 1 * h 2 * h 3 * h 4 * h 5 * h 6 * h 7 * h 8 * h 9

/-- `w^2 = -I`: the module is of quaternionic type for `w` alone, and the
`±i` eigenspaces of `w` cut the `32` levels into two `16`-plets. -/
theorem w_sq : wMon * wMon = -1 := by
  native_decide

/-- `w` has order `4`. -/
theorem w_pow4 : wMon * wMon * wMon * wMon = 1 := by
  native_decide

/-- The `32` spinor levels are `±`-paired: `w` has trace `0`
(the `16 / 16-bar` split of the paper). -/
theorem w_trace : Matrix.trace (Φ wMon) = 0 := by
  classical
  native_decide

/-! ## The half-angle product and the census of orderings (V556) -/

/-- The `45` plane-rotation factors `h_a h_b` of the canonical ordering. -/
def factors45 : List MonMat := pairs45.map factor

/-- The internal step at the half angle: `U(pi/2) = prod_(a<b) h_a h_b`
(the rotations at `pi/2` are `-i T_ab = h_a h_b` up to the global phase,
which is `1`). -/
def U2 : MonMat := factors45.foldl (fun acc P => acc * P) 1

/-- The identity `U(pi/2) = w` of Theorem 6's proof, exact. -/
theorem U2_eq_w : U2 = wMon := by
  native_decide

/-- The step at the half angle has order `4`. -/
theorem U2_pow4 : U2 * U2 * U2 * U2 = 1 := by
  native_decide

/-- The V556 census: every one of the `299` orderings of the `45` factors
realizes `U(pi/2) = ±w` — the identity is ordering-independent up to sign,
the sign being the parity of the reordering. -/
theorem census_pm_w :
    (census.map prodOrd).all
      (fun P => P = wMon ∨ P = -wMon) = true := by
  native_decide
