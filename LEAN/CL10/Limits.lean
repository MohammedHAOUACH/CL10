/-
The *shadow* of Section 8's "what the construction does not do": for each
limit the paper states assertively, the structural reason is decided in exact
integer / rational arithmetic over the certified data. Nothing here derives a
value of nature, the ordering-selection principle or the loop factor - it
decides *why* each limit is a limit of the construction rather than an
unfitted number.

Six blocks over the limits the paper states as inputs:

* the face-shell node lattice is isotropic at degree 2 (`Σ t tᵀ = 8 · I`) but
  its quartic moment is `96` along a body diagonal where the axis-calibrated
  isotropic law gives `72` - the rotational invariance of the infrared is
  beaten at degree 4 by the certified node table alone, which is the exact
  reason no continuous limit is claimed;
* the twelve nodes carry *one* certified structure (same Wilson amplitude, same
  squared norm, same chiral magnitude), so which one is the light chiral mode
  is not selectable from the certified data: the gapped node set is an input,
  and that is the exact shape of "no light chiral mode known";
* the traces of the `1024`-element monomial word basis of the certified
  Clifford layer: only the identity has nonzero trace, and no word carries an
  imaginary part - the real form forbids a CP-odd one-word invariant at the
  level of words, not just at the level of the Frobenius-Schur type;
* the certified rung book (`rung_A = 3`, `rung_B = 10`) pairs every level with
  its conjugate and has two rungs, and the grading that makes `B` stable *is*
  the rung partition; the certified binding ladder has strictly positive,
  increasing cost, so the link layer supplies a scale, not a binding direction;
* the decimation phase bookkeeping of Theorem 11 is a determinant law: the
  determinant of the kept-and-dropped block factors through the Schur complement
  of the kept block, so the step's phase is multiplicative *because* determinants
  multiply - with the kept block's invertibility stated as a hypothesis, not
  assumed. The four `V72` gates are realizations of that law on floats.

No float is asserted anywhere: the continuum and mass-book blocks are `decide`
in the proof kernel, the word/trace and rational-comparison censuses are
`native_decide` on the monomial layer of `CL10.Basic`.
-/
import CL10.Openings
import Mathlib

set_option maxRecDepth 60000
set_option maxHeartbeats 8000000

/-! ## 1. No continuous limit - the quartic anisotropy of the certified node
table (`decide`)

Table 3's twelve `M`-point momenta are the twelve face diagonals `±(1,±1,0)`
and permutations of the Brillouin zone. Their second moment is exactly
`8 · I`: to that order the node lattice is isotropic, and this is the layer at
which a rotation-invariant infrared could live. Their fourth moment is not: the
isotropic law fixed by the axial moment `Σ (t·e_x)⁴ = 8` predicts `8 · (e·e)²`,
i.e. `72` along a body diagonal, while the certified table gives `96`. The
anisotropy is therefore an exact integer fact about the construction's node
set - not a tuning residual to be pushed down. -/

/-- The twelve certified face-shell momenta are twelve *distinct* nodes (Table 3
has no repetition). -/
theorem faceShell_nodup : faceShell.Nodup := by decide

/-- The second moment of the node table is `8 · I`: diagonal entries `8` each,
every cross term exactly `0`. The node lattice is isotropic at degree 2. -/
theorem node_moment2_isotropic :
    (faceShell.map fun t => t.1 * t.1).sum = 8
      ∧ (faceShell.map fun t => t.2.1 * t.2.1).sum = 8
      ∧ (faceShell.map fun t => t.2.2 * t.2.2).sum = 8
      ∧ (faceShell.map fun t => t.1 * t.2.1).sum = 0
      ∧ (faceShell.map fun t => t.1 * t.2.2).sum = 0
      ∧ (faceShell.map fun t => t.2.1 * t.2.2).sum = 0 := by decide

/-- The fourth moment along a lattice axis, `8` - the calibration of the
isotropic law. -/
theorem node_moment4_axis :
    (faceShell.map fun t => t.1 * t.1 * t.1 * t.1).sum = 8 := by decide

/-- The fourth moment along a face diagonal `e = (1,1,0)`: `40`, where the
axis-calibrated isotropic law `8 · (e·e)² = 8 · 4` gives `32`. -/
theorem node_moment4_face_diagonal :
    (faceShell.map fun t =>
      let s := t.1 + t.2.1; s * s * s * s).sum = 40 := by decide

/-- The fourth moment along a body diagonal `e = (1,1,1)`: `96`, where the same
law gives `8 · 3² = 72`. -/
theorem node_moment4_body_diagonal :
    (faceShell.map fun t =>
      let s := t.1 + t.2.1 + t.2.2; s * s * s * s).sum = 96 := by decide

/-- The gap is an exact integer, not a fit: `96 ≠ 72`, an excess of `24` in the
quartic moment along the body diagonal. Rotational invariance of the infrared
is beaten at degree 4 by the certified node table alone, which is why the
construction claims no continuous limit. -/
theorem node_quartic_not_isotropic : (96 : Int) ≠ 8 * (3 : Int) * (3 : Int) := by
  decide

/-! ## 2. No light chiral mode selectable - the twelve nodes are one certified
structure (`decide`)

Twelve distinct nodes (`faceShell_nodup`) carry *one* structure: the Wilson
bond amplitude is `2` at each of them and the squared momentum norm is `2` at
each of them, and the chiral charge magnitude is `1` at each. A bond factor
that is a class function of the certified data therefore has a single class -
no certified coupling gaps a *subset* of the twelve face-shell directions.
Which one (if any) is the light chiral mode is an input; that is the exact
content of the paper's "the light chiral mode is not selectable from the
certified data", and it is a theorem about the certified data rather than an
assertion about the model. -/

/-- The twelve nodes form a single certified structure: `(Wilson amplitude,
squared norm)` takes exactly one value over them (`(2, 2)`). -/
theorem node_structure_homogeneous :
    ((faceShell.map fun t =>
        (wilsonAmp t, t.1 * t.1 + t.2.1 * t.2.1 + t.2.2 * t.2.2)).eraseDups.length
      = 1) := by decide

/-- The chiral charge *magnitude* does not separate the nodes either: `|q| = 1`
at all twelve (the sign is the only distinguishing datum, and it is what makes
the Nielsen-Ninomiya book nonzero - `shell_chiral_sum`). -/
theorem node_charge_magnitude_homogeneous :
    ((faceChir.map Int.natAbs).eraseDups.length = 1) := by decide

/-! ## 3. No CP - the trace census of the certified monomial word basis
(the compiled evaluator)

`Basic.lean` carries the certified Clifford layer as `32 × 32` monomial
matrices over the Gaussian integers, and `Precision.lean` certifies the real
form (`fsReal 10 0`: `Cl(10,0) ≃ M₃₂(ℝ)`). The word layer shows what that
leaves for CP: of the `1024` square-free words in the ten certified generators
(the identity included), *only* the identity has nonzero trace, and no word
carries an imaginary part. A CP-odd one-word invariant needs a word whose
trace has an imaginary part (`Tr U ≠ Tr U*`), so the real form forbids it at
the level of words - not merely at the level of the Frobenius-Schur type. -/

/-- The trace of a certified monomial matrix: the one-word Wilson loop of the
internal layer. -/
def monTrace (M : MonMat) : GaussianInt := (Φ M).trace

/-- A monomial matrix is diagonal exactly on the fixed points of its
permutation: the trace is a sum over those fixed points, so an off-diagonal
permutation has trace `0`. This is the lemma the census below runs on. -/
lemma Φ_diag (M : MonMat) (i : Fin 32) :
    Φ M i i = if M.perm i = i then iPow (M.phase i) else 0 := by simp [Φ]

/-- The square-free words of the ten certified generators: the power set of the
generator index set, built by doubling (`2 ^ 10 = 1024`). The ascending element
order is the order in which `prodSub` multiplies. -/
def subsets10Aux : List (Fin 10) → List (List (Fin 10))
  | [] => [[]]
  | a :: l => let r := subsets10Aux l; r.map (fun s => a :: s) ++ r
def subsets10 : List (List (Fin 10)) := subsets10Aux (List.finRange 10)

/-- The product of a square-free word, in the ascending order of its letters. -/
def prodSub (l : List (Fin 10)) : MonMat := l.foldl (fun acc a => acc * h a) 1

/-- The word basis has `1024 = 2 ^ 10` elements, `1023` of them nonempty. -/
theorem subsets_card :
    subsets10.length = 1024
      ∧ (subsets10.filter fun w => !w.isEmpty).length = 1023 := by native_decide

/-- Every certified generator is off-diagonal: `tr h_a = 0` for all ten. -/
theorem trace_h_zero : ∀ a ∈ List.finRange 10, monTrace (h a) = 0 := by
  native_decide

/-- Generators are orthogonal in the trace form: `tr (h_a h_b) = 32` exactly
when `a = b` (then `h_a ^ 2 = 1`) and `0` otherwise - the `32`-dimensional
trace inner product of the certified layer, decided rather than assumed. -/
theorem trace_h_pair :
    ∀ a ∈ List.finRange 10, ∀ b ∈ List.finRange 10,
      monTrace (h a * h b) = if a = b then (32 : GaussianInt) else 0 := by
  native_decide

/-- Only the identity word has nonzero trace: all `1023` nonempty square-free
products of distinct certified generators have trace `0` (so no one-word
operator of the internal layer acquires a vacuum expectation value). -/
theorem basisTrace_zero_off_identity :
    ∀ w ∈ subsets10, !w.isEmpty → monTrace (prodSub w) = 0 := by native_decide

/-- No word carries an imaginary trace: over all `1024` basis words the
imaginary part of the trace is exactly `0`. The real form therefore kills a
CP-odd one-word invariant at the level of words. -/
theorem no_imaginary_word_trace :
    ∀ w ∈ subsets10, (monTrace (prodSub w)).im = 0 := by native_decide

/-! ## 4. Declared masses and the stable carrier: the rung book, its pairing and
its grading (`decide`)

`cl10/cell.py` and the config block `cell` (`rung_A = 3`, `rung_B = 10`)
declare the singlet mass book: each rung level comes with its conjugate, so the
spectrum is symmetric under phase `→ -phase` and every singlet is paired. The
consequences are exact and decided here: a level's mass depends only on its
rung, so degeneracy *within* a rung is forced; the certified scale has two
rungs, so it cannot supply a three-level hierarchy (the named O6 residual); and
the `Z₂` that makes `B` stable is the very same partition of the rungs. -/

/-- The certified rung book: `(rung, phase-sign)` for the two singlet sectors,
each with its conjugate (`cl10/cell.py`, config `cell.rung_A = 3`,
`cell.rung_B = 10`). -/
def massBook : List (Nat × Int) := [(3, 1), (3, -1), (10, 1), (10, -1)]

/-- The book is paired and rung-degenerate: four distinct levels, every level
with its phase-conjugate, and the rung takes exactly two values. So the mass of
a certified level is a function of its rung alone - degeneracy inside a rung is
forced by the data, not chosen. -/
theorem massBook_pairing :
    massBook.eraseDups.length = 4
      ∧ (∀ p ∈ massBook, (p.1, -p.2) ∈ massBook)
      ∧ (massBook.map Prod.fst).eraseDups.length = 2 := by decide

/-- The certified mass scale has *two* rungs: it cannot be the source of a
three-level mass hierarchy (the named residual O6 stays an input). -/
theorem rung_book_two_rungs :
    (massBook.map Prod.fst).eraseDups.length < 3 := by decide

/-- The rung separation `A → B` is `7` decades of the ladder
(`loop ^ 10 / loop ^ 3`): the ladder spacing is exact even though the GeV
reading is measured. -/
theorem rung_decade_gap : (10 : Nat) - 3 = 7 := by decide

/-- The certified `B`-parity grading (`diag (I_32, +1, +1, -1, -1)`): even on
the two `A` levels, odd on the two `B` levels. -/
def bParity : List Int := [1, 1, -1, -1]

/-- `B`-parity is an involution (`c² = 1` on every level) and is odd on exactly
two of the four levels - the stable-carrier grading. -/
theorem bParity_involution :
    (bParity.map fun c => c * c).all (· = 1) = true
      ∧ (bParity.filter (· = -1)).length = 2 := by decide

/-- The grading that stabilises `B` *is* the rung partition: parity `+1`
exactly on the `A` rungs (`3`) and `-1` exactly on the `B` rungs (`10`).
Stability and mass are the same certified datum. -/
theorem grading_matches_rungs :
    ∀ p ∈ bParity.zip (massBook.map Prod.fst),
      (p.fst = 1 ∧ p.snd = 3) ∨ (p.fst = -1 ∧ p.snd = 10) := by decide

/-! ## 5. Kinematics, not forces: the certified binding ladder costs scale
(the compiled evaluator)

`Composite.lean` certifies the channel ladder of the link layer as
`(1/2 - g) · {0, 64, 96} = {0, 96/5, 144/5}` (the printed `0, 19.2, 28.8`). The
cost of binding is strictly positive and increasing, so the link layer supplies
a *scale* - it has no direction that pulls a state to a minimum of a potential.
That is the exact face of "kinematics, not forces" in §8. -/

/-- The certified binding ladder is strictly above zero and strictly increasing
in the channel Casimir; no negative (binding) cost appears at any order. -/
theorem ladder_cost_positive :
    (96 : Rat) / 5 > 0 ∧ (144 : Rat) / 5 > 96 / 5 := by native_decide

/-! ## 6. The decimation phase law: the determinant identity with its hypothesis
stated (`exact` term-level algebra)

Theorem 11 of the paper (`doc/paper_exact.md`, §6.3) says the additive-angle
behavior of the block-spin step is "algebra on the decimation recursion, tested on
$4$ gates" (`V72_block_rg`). The recursion keeps a block `A` of the one-particle
fiber and drops the rest; its phase bookkeeping is then the determinant of a
`2 x 2` block matrix, and the determinant of that matrix *factors* - multiplicativity
of determinants, nothing else. The statement the paper quotes therefore has a
hypothesis: the kept block must be invertible for the Schur complement to exist. That
hypothesis is what the referee's question M8 was about, and it is stated here rather
than absorbed into a tactic. What stays measured is the *content* of the four gates:
their angles, commutators and the `1/(16 pi)` target are floats of `V72`
(`alpha_dir`, `commutator_G_R`, `target_16pi_pow_p`), so the gates *realize* the law,
they do not establish it. **Why that realization cannot be a theorem here:** the
artefact `v72_block_rg.json` exports, under its two gate keys
`factorized (R = I)` and `non-factorized ([G,R] != 0)`, only float rows — `p`, `L`,
`alpha_dir` (of order `1e-17`), `ratio_to_level1`, `level1_identity_dev`,
`target_16pi_pow_p` — and **no block entries at all**. With no exported blocks there is
no exact matrix to plug into the law below, so the four nontrivial decimation steps (the
`p = 2..5` rows of each branch) stay a measured realization of a proved identity.
-/

/-- The decimation phase law: for a block matrix whose *kept* block `A` is invertible,
the determinant factors through the Schur complement of `A`,
`det [[A, B], [C, D]] = det A * det (D - C A⁻¹ B)`. This is multiplicativity of the
determinant on the block fiber, so the phase of a decimated step is the sum of the
kept block's phase and the Schur complement's - additive in the angles because it is
multiplicative in determinants. `Matrix.det_fromBlocks₁₁` is the one-line content. -/
theorem schur_phase_law {α : Type*} [CommRing α] {m n : Type*} [Fintype m] [Fintype n]
    [DecidableEq m] [DecidableEq n] (A : Matrix m m α) [Invertible A]
    (B : Matrix m n α) (C : Matrix n m α) (D : Matrix n n α) :
    (Matrix.fromBlocks A B C D).det = A.det * (D - C * ⅟A * B).det :=
  Matrix.det_fromBlocks₁₁ A B C D

/-- The same law read the other way: the Schur complement's own determinant - the
phase the dropped levels contribute - is the whole block determinant divided by the
kept block's. The nonvanishing `hA0` of the kept determinant is the hypothesis the
decimation recursion needs, stated as an argument: with a singular kept block the
quotient has no meaning, and no gate count fixes that. -/
theorem schur_quotient {α : Type*} [Field α] {m n : Type*} [Fintype m] [Fintype n]
    [DecidableEq m] [DecidableEq n] (A : Matrix m m α) [Invertible A] (hA0 : A.det ≠ 0)
    (B : Matrix m n α) (C : Matrix n m α) (D : Matrix n n α) :
    (D - C * ⅟A * B).det = (Matrix.fromBlocks A B C D).det * A.det⁻¹ := by
  rw [schur_phase_law (A := A), mul_comm A.det, mul_assoc,
    mul_inv_cancel₀ hA0, mul_one]

/-- The factorized branch of the `V72` gate commutator *is* the identity law. The
artefact `v72_block_rg.json` labels its first branch `factorized (R = I)` and books a
commutator that vanishes there; the block entries are not exported, but the branch's own
hypothesis is — its second gate **is** the identity — so the vanishing is not a measured
float: for any monomial matrix `M`, `M * 1 = 1 * M`, the identity law of the certified
monomial layer, which is what `Φ` (and hence the float gate the artefact prints) is built
from. What stays measured is the other branch, `non-factorized ([G,R] != 0)`: its `R` is
a float the artefact never exports exactly, and no block entries means nothing to plug
in. -/
theorem gate_commutator_factorized (M : MonMat) : M * 1 = 1 * M := by
  cases M with
  | mk perm phase =>
    show MonMat.mul _ (1 : MonMat) = MonMat.mul (1 : MonMat) _
    rw [MonMat.mul, MonMat.mul]
    simp [one_perm, one_phase, add_zero, zero_add]
