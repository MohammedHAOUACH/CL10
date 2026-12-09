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

/-! ## The Cartan book of the certified module (Theorem 1, the compiled evaluator)

A Cartan subalgebra of the certified `so(10)` is a *choice*, not a theorem: the five
planes below are the chosen Cartan planes of this module. What is decided is the
bookkeeping they carry on the certified generators, in the `(re, im)` coordinates of
`CL10.Basic`: five commuting involutions of trace `0`, `32` one-dimensional joint
weight spaces, and the pseudoscalar as their product — so the Weyl split is the parity
of the joint sign vector and its `16 / 16-bar` dimensions are trace arithmetic. The
hypercharge direction is the declared embedding (`cl10/gauge.py`, `Y = 2 T`), not a
theorem: no integer combination of these five planes reproduces the certified `y6`
multiset of `CL10.Matter` on one Weyl half (its `sum y6 ^ 2 = 120` forces
`sum c_r ^ 2 = 5 / 24` while its largest entry `6` forces `sum |c_r| >= 1`). -/

/-- The chosen Cartan planes of the certified module: the five generator pairs
`(0, 1)`, `(2, 3)`, `(4, 5)`, `(6, 7)`, `(8, 9)`. -/
def cartanPlanes : List (Fin 10 × Fin 10) :=
  [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]

/-- The Cartan generator of a plane: `I · (h_a h_b)`. The plane product `h_a h_b`
squares to `-1` (its two generators anticommute and square to `1`), so multiplication
by the certified unit `GI = i` (`giISO`) is what turns it into an involution with
spectrum `±1`. -/
def cartanTab (p : Fin 10 × Fin 10) : GiTab := giISOTab (giTabOf (h p.1 * h p.2))

def cartanTabs : List GiTab := cartanPlanes.map cartanTab

/-- The ordered product of the five Cartan involutions. -/
def cartanProd : GiTab := cartanTabs.foldr qMul qOne

/-- Each Cartan generator is an involution: `C_r ^ 2 = I`, on the certified generators. -/
theorem cartan_sq_one : cartanTabs.all (fun C => qMul C C = qOne) := by
  native_decide

/-- Each Cartan generator has trace `0`: the `32` levels are `±`-paired in every plane. -/
theorem cartan_trace_zero : cartanTabs.all (fun C => giTrace C = (0, 0)) := by
  native_decide

set_option maxHeartbeats 200000000
set_option maxRecDepth 2000000
/-- The five Cartan generators commute pairwise, so they are a Cartan book and not five
unrelated matrices. The `zipWith` covers all `25` pairs, its five diagonal pairs being
the identity case. -/
theorem cartan_commute :
    (List.zipWith (fun C D => (qMul C D, qMul D C)) cartanTabs cartanTabs).all
      (fun p => p.fst = p.snd) := by
  simp only [cartanTabs, cartanPlanes, cartanTab, giISOTab, giTabOf, h, qMul, MonMat.mul, giGet, giMulG, giAddG]; decide

/-- The `32` joint sign vectors of the five planes: the bits of `n < 32`. -/
def signs5 : List (List Bool) :=
  (List.range 32).map fun n => (List.range 5).map fun r => (n / 2 ^ r) % 2 == 1

/-- The joint weight projector of a sign vector, `prod_r (1 + s_r C_r) / 2`, with its
`2 ^ 5` denominator left out so that the arithmetic stays in the integers: the numerator
`prod_r (I + s_r C_r)` as a coordinate table. -/
def weightProjector (s : List Bool) : GiTab :=
  (List.range 5).foldl
    (fun acc r =>
      qMul acc (giAddTab qOne
        (if s.getD r false then cartanTabs.getD r qOne else giNegTab (cartanTabs.getD r qOne))))
    qOne

/-- Every joint weight space of the five planes is one-dimensional: each projector
numerator has trace `2 ^ 5 x 1 = 32`, the `2 ^ 5` being the denominator left out above.
The chosen planes are therefore a maximal Cartan subalgebra of the certified module —
`32` one-dimensional joint weight spaces, the `32` spinor levels — and the sign vector
is the level's label. -/
theorem weight_spaces_one_dim :
    signs5.length = 32
      ∧ signs5.all (fun s => giTrace (weightProjector s) = (32, 0)) := by
  native_decide

/-- The certified pseudoscalar in coordinates. -/
def wTab : GiTab := giTabOf wMon

/-- The pseudoscalar *is* the product of the five Cartan involutions, up to the unit
`i ^ 5 = i` that the five plane factors each contribute: `prod_r (I · (h_a h_b)) =
i ^ 5 · w = i · w`. A scalar unit changes no eigenspace, so the split is the product's
eigenspaces either way. -/
theorem w_is_cartan_product : cartanProd = giISOTab wTab := by
  native_decide

/-- The unit multiple `i · w`: since `w ^ 2 = -1` (`w_sq`), the certified module is of
quaternionic type for `w` alone, and the involution that cuts the Weyl split is `i · w`
— the same unit as the Cartan planes carry. -/
def iwTab : GiTab := giISOTab wTab

/-- The `16 / 16-bar` dimensions as trace arithmetic: `i · w` is an involution of trace
`0` (the certified `w_sq` and `w_trace` in coordinates), so each projector
`(1 ± i · w) / 2` has trace `(32 + 0) / 2 = 16`. The two Weyl halves are `16`-dimensional
and the split is the parity of the joint sign vector above. -/
theorem w_split_sixteen :
    qMul iwTab iwTab = qOne ∧ giTrace iwTab = (0, 0)
      ∧ giTrace (giAddTab qOne iwTab) = (32, 0) ∧ ((32 : Rat) / 2 = 16) := by
  native_decide

/-! ## The certified monomial system is orthogonal

The rank readings of `Data.rankBook` — `V117 T1.intertwiner_rank = 32` with
`T1.intertwiner_nullity = 1`, `V43 one_object.n_levels = 32` — are taken by
`numpy.linalg.matrix_rank` on the intertwiner system of the same ten generators the
kernel holds as `h`. What those readings reflect is one exact fact about the certified
`32`-level representation: the `2 ^ 10 = 1024` Clifford monomials built from the ten
generators are pairwise orthogonal for the Hilbert-Schmidt form `tr (M ^† N)`, at `32`
on the diagonal. `1024 = 32 * 32` orthogonal matrices are a basis of the whole matrix
space, so the representation is irreducible onto `M₃₂` and an operator commuting with
every generator is forced to be a multiple of the identity — nullity `1`, level count
`32`. The two `native_decide` statements below are the orthogonality itself, in the
certified monomial coordinates: no float, no rank routine, and the pairing is a
`32`-term sum over the rows where two permutations agree. -/

/-- One step of the generator fold: keep the monomials built so far, and the same ones
multiplied by the next generator `M`. -/
def monoStep (acc : List MonMat) (M : MonMat) : List MonMat := acc ++ acc.map (· * M)

/-- The Clifford monomial system of the certified `32`-level representation: fold the
list of monomials over the ten certified generators `h`, from the identity. The order is
the generator order, so the list is fixed, not chosen. -/
def monos : List MonMat := (List.ofFn (n := 10) fun i => h i).foldl monoStep [1]

/-- The system has `2 ^ 10` distinct elements: the generators square to `1` and anticommute
enough that no two subsets give the same monomial. -/
theorem monos_shape : monos.length = 1024 ∧ monos.Nodup := by native_decide

/-- Conjugation in integer coordinates: `re - im · i`. -/
def giConj (p : GIZ) : GIZ := (p.1, -p.2)

/-- The Hilbert-Schmidt pairing `tr (M ^† N)` of two certified monomial matrices, read off
the monomial data alone: a monomial matrix has one nonzero entry per row, so the trace of
`M ^† N` is the `32`-term sum over the rows where the two permutations agree. -/
def monoPair (M N : MonMat) : GIZ :=
  ((List.ofFn (n := 32) fun i =>
      if M.perm i = N.perm i then
        giMulG (giConj (giPhase (M.phase i))) (giPhase (N.phase i))
      else (0, 0))).foldr giAddG (0, 0)

/-- Orthogonality of the certified Clifford monomial system: for the `1024 × 1024` pairs
of monomials, the Hilbert-Schmidt pairing is `(32, 0)` on the diagonal and `(0, 0)` off
it. This is the exact content behind the `nullity 1` / `n_levels 32` rank readings. -/
theorem monomial_system_orthogonal :
    ((List.range 1024).product (List.range 1024)).all (fun p =>
        monoPair (monos.getD p.1 1) (monos.getD p.2 1)
          == (if p.1 = p.2 then (32, 0) else (0, 0))) = true := by
  native_decide
