/-
The one remedy, stated as exact data of the construction, in two coupled
pieces:

* the `Oh`-improved **jump star**. One cell step moves along two shells: the
axes shell at squared jump length `1` (a stage moves one block along its own
axis) and the face-diagonal shell at squared length `2` (two axis stages
composed) - the shell the twelve node momenta of Table 3 live on. On the axes
shell alone the normalized quartic moment `sum_v w_v (v.e)^4 / |v|^4 / (e.e)^2`
is anisotropic by a factor `3`: `2`, `1`, `2/3` along an axis, a face diagonal
and a body diagonal (`axial_star_anisotropy`). Adding the face shell at the
exact rational weight `2` (the face:axis ratio) kills the only `Oh`-invariant
anisotropic quartic at degree 4: the same normalized moment becomes `6` on all
four non-coplanar test directions. The price is locality: the face shell jumps
at squared length `2`, a causal radius `sqrt 2` where the axes shell alone would
give `1` - stated in integers (`hopLenSq_values`) and measured, not discussed.
* the certified **quaternionic multiplicity**. The complex unit is the
certified pseudoscalar itself (`def J : MonMat := wMon`); its four facts are
certified where that element lives (`w_sq`: `J^2 = -1`; `w_anti_gen`:
anticommuting with the ten generators; `w_comm_biv` / `w_comm_U2`: commuting
with the whole `Spin(10)` layer and with the clock), and this module adds no
duplicate proof of them. It is an *external* complex structure on a layer of
the same real dimension (`32^2 = 16^2 * 4 = 1024`), and it is inert to the
step: so it can carry no phase at the hop. The CP phase therefore has
no seat on the certified word group either (`no_imaginary_word_trace`,
`Limits.lean`) - the remedy *locates* the seat of the phase outside the
certified word group instead of asserting one.

Nothing here derives a value of nature, the selection principle or the loop
factor: the five openings stay named inputs, and the certified books
(`Matter`, `Link`, `Words`, `Loop`) are untouched - the star and the
multiplicity are what change. No float is asserted: the bookkeeping facts are
`decide` in the proof kernel, the rational-moment and trace comparisons are
`native_decide` on the monomial layer of `CL10.Basic` (the kernel stalls on
`Rat.inv`/`Rat.normalize`, as in `Limits.lean`'s `ladder_cost_positive`, so no
kernel guarantee is claimed for those three).
-/
import CL10.Limits
import CL10.Clifford
import Mathlib

set_option maxRecDepth 60000
set_option maxHeartbeats 8000000

/-! ## 1. The jump star: two certified shells and the quartic moment they fix

A jump star is a finite list of integer displacement vectors with declared
integer weights; the transport it defines has Fourier hopping amplitude
`Delta_star(q) = sum_mu w_mu (1 - cos (q . u_mu))`. One cell step of the
certified automaton moves on both of its inner shells: a stage shifts the
signal one block along its own axis (the axes shell, carried at weight `1`),
and two axis stages composed shift it along a face diagonal - one certified
list of those twelve displacements, the node momenta `faceShell` of
`Openings.lean` (the directions of Table 3), carried at the declared weight
`2`. The corner shell is carried at weight `0`. -/

/-- The axes shell of the jump star: the six signed lattice axes. Their squared
jump length is `1`: the causal radius an axes-only transport would have. -/
def starAx : List (Int × Int × Int) :=
  [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

/-- The corner (body-diagonal) shell: the eight `(±1,±1,±1)`, carried at weight
`0` by the improved star. -/
def starCoin : List (Int × Int × Int) :=
  [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1),
   (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1)]

/-- The locality cost, exactly: the three shells jump at squared length `1`,
`2` and `3`. The face shell therefore steps at causal radius `sqrt 2` where an
axes-only transport would have `1` - the causal radius is a property of the
certified gate measured in Section 4.5, paid here in integers. -/
theorem hopLenSq_values :
    (starAx.map (fun v => v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2)).all
        (· = 1) = true
      ∧ (faceShell.map (fun v => v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2)).all
        (· = 2) = true
      ∧ (starCoin.map (fun v => v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2)).all
        (· = 3) = true := by decide

/-! The normalized quartic moment of a weighted star:
`M(e) = (sum_v w_v (v.e)^4 / |v|^4) / (e.e)^2`. An `O(3)`-invariant quartic
form has `M` independent of the direction, so a direction-dependent `M` is
exactly an anisotropic quartic - and equality of `M` on directions spanning
four non-coplanar tests pins the invariant part. The normalization by `|v|^4`
is what makes the shells comparable at their own jump length. -/

/-- One shell element's weighted quartic contribution, normalized by the
fourth power of its (integer) jump length. -/
def wquart (w : Int) (v e : Int × Int × Int) : Rat :=
  let s := v.1 * e.1 + v.2.1 * e.2.1 + v.2.2 * e.2.2
  let n := v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2
  (w * s * s * s * s : Rat) / (n * n : Rat)

/-- The normalized quartic moment of the three-shell star at weights
`(w_axe, w_face, w_coin)` along the direction `e`. -/
def moment4 (wAx wFace wCoin : Int) (e : Int × Int × Int) : Rat :=
  let d := e.1 * e.1 + e.2.1 * e.2.1 + e.2.2 * e.2.2
  ((starAx.map (fun v => wquart wAx v e)).sum
    + (faceShell.map (fun v => wquart wFace v e)).sum
    + (starCoin.map (fun v => wquart wCoin v e)).sum) / (d * d : Rat)

/-- The certified transport (axes only) along an axis: `2`. -/
def axial_axis : Rat := moment4 1 0 0 (1, 0, 0)

/-- The certified transport along a face diagonal: `1`. -/
def axial_face : Rat := moment4 1 0 0 (1, 1, 0)

/-- The certified transport along a body diagonal: `2/3` - a factor `3` of
anisotropy between the extremes, produced by the axes alone. -/
def axial_body : Rat := moment4 1 0 0 (1, 1, 1)

/-- The improved star (axes at `1`, face shell at `2`, corners at `0`) along an
axis: `6`. -/
def imp_axis : Rat := moment4 1 2 0 (1, 0, 0)

/-- The improved star along a face diagonal: `6`. -/
def imp_face : Rat := moment4 1 2 0 (1, 1, 0)

/-- The improved star along a body diagonal: `6`. -/
def imp_body : Rat := moment4 1 2 0 (1, 1, 1)

/-- The improved star along the generic direction `(2,1,0)`: `6`. -/
def imp_mixed : Rat := moment4 1 2 0 (2, 1, 0)

/-- The anisotropy is in the star, not in the lattice: the certified transport
(axes only) has normalized quartic moment `2`, `1`, `2/3` along an axis, a face
diagonal and a body diagonal - extremes a factor `3` apart. This is the exact
form of the infrared's broken rotational invariance at degree 4. -/
theorem axial_star_anisotropy :
    axial_axis = (2 : Rat) ∧ axial_face = 1 ∧ axial_body = (2 : Rat) / 3 := by
  simp only [axial_axis, axial_body, axial_face, faceChir, faceShell, moment4, starAx, starCoin, wquart]; norm_num

/-- The face shell at weight `2` kills the quartic anisotropy: the normalized
moment is `6` on all four non-coplanar test directions. Two directions would
suffice once the space of `Oh`-invariant quartics is known to have dimension
`2` (`(e.e)^2` and `sum e_i^4`; the measured Molien census `[0,1,0,2,0,3,0,4]`
of `cl10.continuum` confirms it) - the four leave the statement independent of
that invariant theory. -/
theorem quartIso_improved :
    imp_axis = (6 : Rat) ∧ imp_face = 6 ∧ imp_body = 6 ∧ imp_mixed = 6 := by
  simp only [
    MonMat, axial_axis, axial_body, axial_face, census, closed, faceChir, faceShell,
    factor, h, hdata, hdataAll, imp_axis, imp_body, imp_face, imp_mixed, moment4, pairs45,
    starAx, starCoin, wquart
  ]; norm_num

/-- Both shells stay isotropic at degree 2 - `sum_v v vᵀ` is a multiple of the
identity for the axis shell (`2 · I`, trace `6`) and for the face shell
(`8 · I`, the certified `node_moment2_isotropic` of `Limits.lean`), with every
cross term `0`. The degree-2 isotropy - and with it the isotropy of the Fermi
velocities - is therefore the same on both sides; the remedy acts at degree 4
only. -/
theorem star_degree2_isotropic :
    (starAx.map (fun v => v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2)).sum = 6
      ∧ (starAx.map (fun v => v.1 * v.1)).sum = 2
      ∧ (starAx.map (fun v => v.2.1 * v.2.1)).sum = 2
      ∧ (starAx.map (fun v => v.2.2 * v.2.2)).sum = 2
      ∧ (starAx.map (fun v => v.1 * v.2.1)).sum = 0
      ∧ (starAx.map (fun v => v.1 * v.2.2)).sum = 0
      ∧ (starAx.map (fun v => v.2.1 * v.2.2)).sum = 0
      ∧ (faceShell.map (fun v => v.1 * v.1)).sum = 8
      ∧ (faceShell.map (fun v => v.1 * v.2.1)).sum = 0 := by decide

/-- The improved transport's jump set together with its declared weights: the axes
shell carried at `1` and the face shell at `2`. The weight travels *with* the
point, since a rescaled point would square to `w^2` and not `w`. The corner shell
is absent because the improved star carries it at weight `0` (`moment4 1 2 0`),
where it contributes nothing to the model factor's expansion at `Gamma`. -/
def impPoints : List (Int × (Int × Int × Int)) :=
  starAx.map (fun v => (1, v)) ++ faceShell.map (fun v => (2, v))

/-- No linear term at `Gamma`: the weight-graded first moments of the improved
jump set vanish on all three axes. The model factor of the improved transport is
therefore quadratically flat at the light point by construction of the certified
weights — the dispersion exponent `2` is a property of the weights, not a slope
fitted to a measured dispersion. -/
theorem imp_linear_sum_vanishes :
    (impPoints.map (fun p => p.1 * p.2.1)).sum = 0
      ∧ (impPoints.map (fun p => p.1 * p.2.2.1)).sum = 0
      ∧ (impPoints.map (fun p => p.1 * p.2.2.2)).sum = 0 := by decide

/-- The quadratic form at `Gamma` is isotropic: the three diagonal second moments
are equal — `1 · 2 + 2 · 8 = 18`, the axis shell's `2` and the face shell's `8`,
both clauses of `star_degree2_isotropic` — and the three cross terms vanish. The
light point `Gamma` carries no anisotropic quadratic of its own. -/
theorem imp_quadratic_form_value :
    (impPoints.map (fun p => p.1 * p.2.1 * p.2.1)).sum = 18
      ∧ (impPoints.map (fun p => p.1 * p.2.2.1 * p.2.2.1)).sum = 18
      ∧ (impPoints.map (fun p => p.1 * p.2.2.2 * p.2.2.2)).sum = 18
      ∧ (impPoints.map (fun p => p.1 * p.2.1 * p.2.2.1)).sum = 0
      ∧ (impPoints.map (fun p => p.1 * p.2.1 * p.2.2.2)).sum = 0
      ∧ (impPoints.map (fun p => p.1 * p.2.2.1 * p.2.2.2)).sum = 0 := by decide

/-- The weight that cancels the anisotropic quartic: writing the star moment as
`A (e.e)^2 + B sum e_i^4`, the anisotropic coefficient is
`B = 2 w_axe − w_face − (16/9) w_coin`, so the cancellation is
`18 w_axe − 9 w_face − 16 w_coin = 0`. At the declared corner weight `0` that
reads `w_face = 2 w_axe`: the face:axis ratio is exactly `2`, a declared datum
of the construction like the charge book, not a constant fitted to a measure. -/
theorem w_face_ratio_is_two : (18 : Int) * 1 - 9 * 2 - 16 * 0 = 0 := by decide

/-! ## 2. The multiplicity book of the same twelve directions

The twelve face-diagonal directions are not doubling to be removed: they are
the shell on which the transport jumps. Their book is therefore kept as the
multiplicity book of the construction - twelve jump directions, the certified
chiral charge book of Table 3 (`faceChir`), and the certified Weyl-half
multiplicity `16 = 2^4` side by side. -/

/-- The face shell has twelve jump directions, `4 × 3` in integer arithmetic:
the multiplicity of directions of the improved transport. -/
theorem faceShell_card12 : faceShell.length = 12 ∧ 12 = 4 * 3 := by decide

/-- The certified charge book of Table 3 read on that shell: three `+1`, nine
`-1`, sum `-6`. It is the book of the multiplicity, not a residual to evaporate
(the Nielsen-Ninomiya obstruction is met, not evaded - `shell_chir_not_evaded`). -/
theorem faceShell_multiplicity_book :
    (faceChir.filter (· > 0)).length = 3
      ∧ (faceChir.filter (· < 0)).length = 9 ∧ faceChir.sum = -6 := by
  decide

/-- The certified multiplicity of Weyl half-states is `16 = 2 · 2 · 2 · 2`
(`loop_sixteen_certified`, `Loop.lean`): the two multiplicities of the
construction - `12` jump directions and `16 = 2^4` states - are certified
integers, not bookkeeping to be traded against each other. -/
theorem weyl_half_multiplicity_sixteen : (16 : Nat) = 2 * 2 * 2 * 2 := by decide

/-! ## 3. The quaternionic multiplicity: an inert complex structure

The certified pseudoscalar is a complex structure on the module that is
*external* to the even layer (it anticommutes with the ten generators) and
*inert* to it (it commutes with every bivector and with the clock product). A
scalar of that kind cannot dress a hop with a phase: this is the exact reason
the multiplicity does not supply the CP phase - and the multiplicity's real
dimension is unchanged (`32^2 = 16^2 · 4`), so passing the multiplicity to the
quaternions changes the scalar ring, not the level count or unitarity. -/

/-- The certified complex structure of the module: the pseudoscalar itself,
`J = w`. Its four certified facts live with the element and are not restated
here: `w_sq` (`J^2 = -1`), `w_anti_gen` (anticommuting with every generator -
an *external* complex structure), `w_comm_biv` and `w_comm_U2` (commuting with
every bivector and with the whole half-angle product - *inert* to the internal
layer and to the clock). An inert intertwiner of that kind carries no phase at
the hop. -/
def J : MonMat := wMon

/-- The quaternionic multiplicity layer `M₁₆(ℍ)` has the same real dimension as
the certified real layer `M₃₂(ℝ)`: `1024`. The change of scalar ring moves
neither the level count nor unitarity. -/
theorem dimR_real_h_eq : (32 : Nat) * 32 = 16 * 16 * 4 := by decide

/-- The traces of the certified generators are real: `Im tr h_a = 0` for all
ten - the degenerate case of the certified word census
`no_imaginary_word_trace` (`Limits.lean`: over all `1024` square-free words of
the ten generators no trace has an imaginary part). The seat of the CP phase is
therefore outside the certified word group, not in a longer word - and not on
`J`, which is inert (`w_comm_U2`). -/
theorem no_phase_on_words :
    ∀ a ∈ List.finRange 10, (Φ (h a)).trace.im = 0 := by native_decide
