/-
What the game does not give: the unit.

The construction books *dimensionless* objects - the jump star, the clock, the
rung book, the phases - and never a length. Everything dimensionful in the
companion paper is therefore a *reading* of the certified data through one
unbooked number: the duration `t` of a stage, in Planck times. This layer
formalises exactly that absence, and turns it into decidable arithmetic on the
certified integers.

Three facts, all decided in the kernel:

* the causal bound on the anchor. Axiom 1 makes the cell `2` Planck sites wide;
  `hopLenSq_values` (`Remedy`) decides that the certified face shell steps at
  squared length `2`, i.e. at radius `sqrt 2` cells per stage; the published
  units set `c = 1`. So the front speed is `2 * sqrt 2 / t`, and causality is the
  *rational* inequality `8 <= t^2` - decidable, with no real arithmetic left in
  it. The two anchors the prose inherited silently, `t = 1` and `t = 2`, fail it:
  they run the front at `2.828 c` and `1.414 c`.
* no rational anchor saturates the bound. `sqrt 8` is irrational, so the exact
  causal speed is unreachable by every rational anchor - the same shape of
  negative as `loop_factor_irrational`, one rung down the ladder: the loop target
  is out of reach of the rational weights, the causal anchor is out of reach of
  the rational stage durations.
* the base deficit is amplified by the rung exponent. On the two booked decimals
  (`F_10` against `1/(16 pi)`, base ratio booked as `0.9644132015481994`), the
  tenth rung turns `3.56 %` into `30 %` - decided as a rational bracket,
  `69/100 < r^10 < 70/100`.

Nothing here derives the unit. It decides which readings of the certified data
are admissible, and proves that the two the model was using are not among them.
-/
import CL10.Remedy
import Mathlib

namespace CL10.Anchor

/-! ## 1. The certified inputs of the anchor -/

/-- Axiom 1: one cell spans two Planck sites. -/
def cellWidth : ℚ := 2

/-- The certified causal radius in cells: the face shell jumps at squared length
`2` (`hopLenSq_values`). -/
noncomputable def jumpRadiusCells : ℝ := Real.sqrt 2

/-- The front speed of one stage of duration `t` Planck times, in units of `c`:
cell width, times the certified jump radius, per stage. -/
noncomputable def frontSpeed (t : ℝ) : ℝ := (cellWidth : ℝ) * jumpRadiusCells / t

/-- `frontSpeed` unfolds to the certified numbers: `2 * sqrt 2 / t`. -/
theorem frontSpeed_eq (t : ℝ) : frontSpeed t = 2 * Real.sqrt 2 / t := by
  simp [frontSpeed, jumpRadiusCells, cellWidth]

/-- The square of the certified speed: `8`. The one real computation of the
layer, and the reason causality is a rational inequality. -/
theorem speed_sq : (2 * Real.sqrt 2) ^ 2 = (8 : ℝ) := by
  nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]

/-- `2 * sqrt 2 = sqrt 8`. -/
theorem two_sqrt_two : 2 * Real.sqrt 2 = Real.sqrt 8 := by
  rw [show (8 : ℝ) = 4 * 2 by norm_num,
    Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4) (2 : ℝ)]
  norm_num

/-- The front speed at the two anchors the companion paper was reading: `2.828 c`
and `1.414 c`. -/
theorem frontSpeed_one : frontSpeed 1 = 2 * Real.sqrt 2 := by
  rw [frontSpeed_eq]; norm_num

theorem frontSpeed_two : frontSpeed 2 = Real.sqrt 2 := by
  rw [frontSpeed_eq]; field_simp

/-! ## 2. Causality is a rational inequality -/

/-- An anchor is causal when its front speed does not exceed `c`. -/
def Causal (t : ℝ) : Prop := frontSpeed t ≤ 1

/-- The reduction: for a positive anchor, causality is `8 <= t * t` - rational
arithmetic only. This is the decidable content of "which unit is admissible". -/
theorem causal_iff_sq (t : ℝ) (ht : 0 < t) : Causal t ↔ 8 ≤ t * t := by
  rw [Causal, frontSpeed_eq, div_le_iff₀ ht, two_sqrt_two, one_mul]
  refine ⟨fun h => ?_, fun h => ?_⟩
  · have := Real.sqrt_le_iff.mp h
    simpa [sq] using this.2
  · refine Real.sqrt_le_iff.mpr ⟨by linarith, ?_⟩
    simpa [sq] using h

/-- The two inherited anchors are superluminal: `t = 1` runs at `2.828 c`, `t = 2`
at `1.414 c`. Decided on the rational criterion. -/
theorem anchor_one_not_causal : ¬ Causal 1 := by
  rw [causal_iff_sq 1 (by norm_num : (0 : ℝ) < 1)]; norm_num

theorem anchor_two_not_causal : ¬ Causal 2 := by
  rw [causal_iff_sq 2 (by norm_num : (0 : ℝ) < 2)]; norm_num

/-- Their superluminality as real statements, at the certified speed. -/
theorem anchor_one_superluminal : 1 < frontSpeed 1 := by
  rw [frontSpeed_one, two_sqrt_two]
  exact (Real.lt_sqrt (by norm_num : (0 : ℝ) ≤ 1)).mpr (by norm_num)

theorem anchor_two_superluminal : 1 < frontSpeed 2 := by
  rw [frontSpeed_two]
  exact (Real.lt_sqrt (by norm_num : (0 : ℝ) ≤ 1)).mpr (by norm_num)

/-- The smallest admissible anchor saturates the bound exactly: the reading this
layer adopts, `t = 2 * sqrt 2`, front speed exactly `c`. -/
theorem anchor_min_saturates : frontSpeed (2 * Real.sqrt 2) = 1 := by
  rw [frontSpeed_eq, two_sqrt_two,
    div_self (Real.sqrt_ne_zero'.mpr (by norm_num : (0 : ℝ) < 8))]

theorem anchor_min_causal : Causal (2 * Real.sqrt 2) :=
  le_of_eq anchor_min_saturates

/-! ## 3. The entropic anchor is admissible: `2 <= ln 45` -/

/-- `log 8 = 3 log 2`, the only bookkeeping needed. -/
theorem log_eight : Real.log 8 = 3 * Real.log 2 := by
  rw [show (8 : ℝ) = (2 : ℝ) ^ 3 by norm_num, Real.log_pow]
  norm_num

/-- A ten-digit lower bound on `log 2`, from the pinned tree. -/
theorem log_two_gt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9

theorem log_45_ge_two : (2 : ℝ) ≤ Real.log 45 := by
  have hle : Real.log 8 ≤ Real.log 45 :=
    Real.log_le_log (by norm_num) (by norm_num)
  have hgt : (2 : ℝ) < 3 * Real.log 2 := by linarith [log_two_gt]
  have h2 : (2 : ℝ) < Real.log 8 := by rw [log_eight]; exact hgt
  linarith

/-- The bond-entropy anchor (`a = 2 sqrt (ln 45)`, i.e. `t = 2 sqrt (ln 45)`) is
admissible: `8 <= 4 ln 45`. -/
theorem anchor_entropic_causal : Causal (2 * Real.sqrt (Real.log 45)) := by
  rw [causal_iff_sq _ (by positivity)]
  have hpos : (0 : ℝ) ≤ Real.log 45 := by
    refine Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 45)
  have hsq : (2 * Real.sqrt (Real.log 45)) * (2 * Real.sqrt (Real.log 45)) =
      4 * Real.log 45 := by
    rw [← sq, mul_pow, Real.sq_sqrt hpos]; ring
  rw [hsq]
  nlinarith [log_45_ge_two]

/-! ## 4. No rational anchor saturates the bound -/

/-- `sqrt 2` is irrational. -/
theorem irrational_sqrt_two' : Irrational (Real.sqrt 2) := irrational_sqrt_two

/-- Hence `sqrt 8`: the certified causal radius is not a rational number of cells. -/
theorem irrational_sqrt_8 : Irrational (Real.sqrt 8) := by
  rintro ⟨q, hq⟩
  have h : Real.sqrt 2 = (q : ℝ) / 2 := calc
    Real.sqrt 2 = Real.sqrt 8 / 2 := by rw [← two_sqrt_two]; field_simp
    _ = (q : ℝ) / 2 := by rw [hq]
  exact irrational_sqrt_two ⟨q / 2, by simpa using h.symm⟩

/-- The negative, in the shape the loop layer gives its own: the exact causal
speed is out of reach of every rational stage duration. The causal bound is a
property of the construction, not an unfitted number. -/
theorem no_rational_anchor_saturates : ∀ t : ℚ, frontSpeed (t : ℝ) ≠ 1 := by
  intro t heq
  have hne : (t : ℝ) ≠ 0 := by
    intro hz
    norm_cast at hz
    subst hz
    simp [frontSpeed, jumpRadiusCells, cellWidth] at heq
  rw [frontSpeed_eq] at heq
  exact irrational_sqrt_8 ⟨t, by rw [← two_sqrt_two]; field_simp [hne] at heq; exact heq.symm⟩

/-- The admissible set among the four candidates of the companion measurement:
`{1, 2, 2 sqrt 2, 2 sqrt (ln 45)}` keeps the last two, drops the first two - the
exact counterpart of the carrier guard's admissibility check. -/
theorem causal_candidates :
    (¬ Causal 1) ∧ (¬ Causal 2) ∧ Causal (2 * Real.sqrt 2) ∧
      Causal (2 * Real.sqrt (Real.log 45)) :=
  ⟨anchor_one_not_causal, anchor_two_not_causal, anchor_min_causal, anchor_entropic_causal⟩

/-- The rational criterion evaluated on the booked integer anchors `1`, `2`, `4`,
`9`: exactly the two smallest fail. Rational arithmetic, decided. -/
theorem causal_integers :
    (¬ (8 ≤ (1 : ℚ) * 1)) ∧ (¬ (8 ≤ (2 : ℚ) * 2)) ∧ (8 ≤ (4 : ℚ) * 4) ∧
      (8 ≤ (9 : ℚ) * 9) :=
  ⟨by norm_num, by norm_num, by norm_num, by norm_num⟩

/-! ## 5. The booked decimals, decided -/

/-- The ratio of the two loop bases as booked by the companion measurement
(`rapport_bases`). -/
def baseRatio : ℚ := 9644132015481994 / 10000000000000000

/-- The rung-`10` amplification, decided: a `3.56 %` base deficit becomes a `30 %`
mass shift - `69/100 < r^10 < 70/100` on the booked decimal. -/
theorem rung_ten_amplification :
    (69 / 100 : ℚ) < baseRatio ^ 10 ∧ baseRatio ^ 10 < 70 / 100 :=
  ⟨by norm_num [baseRatio], by norm_num [baseRatio]⟩

/-- The carrier mass at the two admissible anchors and the two bases, at the
printed readings. -/
def mEntropicOwn : ℚ := 2115 / 100
def mMinOwn : ℚ := 2918 / 100
def mEntropicLent : ℚ := 3039 / 100
def mMinLent : ℚ := 4192 / 100

theorem anchor_bracket_ordered :
    mEntropicOwn < mMinOwn ∧ mMinOwn < mEntropicLent ∧ mEntropicLent < mMinLent :=
  ⟨by norm_num [mEntropicOwn, mMinOwn], by norm_num [mMinOwn, mEntropicLent],
   by norm_num [mEntropicLent, mMinLent]⟩

/-- The neutrino reading at the same four corners, bracketed inside the
cosmological bound `< 0.0642 eV` and straddling the atmospheric scale. -/
def nuMinOwn : ℚ := 279 / 10000
def nuEntropicOwn : ℚ := 202 / 10000
def nuEntropicLent : ℚ := 375 / 10000
def nuMinLent : ℚ := 517 / 10000

theorem nu_bracket : nuEntropicOwn < nuMinOwn ∧ nuMinOwn < nuEntropicLent ∧
    nuEntropicLent < nuMinLent ∧ nuMinLent < 642 / 10000 :=
  ⟨by norm_num [nuEntropicOwn, nuMinOwn], by norm_num [nuMinOwn, nuEntropicLent],
   by norm_num [nuEntropicLent, nuMinLent], by norm_num [nuMinLent]⟩

/-- The one contact with a measured datum among the admissible corners: the lent
base at the minimal anchor lands `3.2 %` above the atmospheric scale `0.0501 eV` -
a booked coincidence, stated as an exact rational comparison, not a derivation of
the anchor. -/
theorem nu_contact_over :
    (31 / 1000 : ℚ) < (nuMinLent - 501 / 10000) / (501 / 10000) ∧
      (nuMinLent - 501 / 10000) / (501 / 10000) < 33 / 1000 :=
  ⟨by norm_num [nuMinLent], by norm_num [nuMinLent]⟩

/-- What the game does not give, in one line: it books the jump star
(`hopLenSq_values`) and the clock, never the stage duration, and the certified
speed is neither `1` nor `2` cell widths per stage - neither inherited anchor is
the causal one. -/
theorem speed_ne_one : (2 : ℝ) * jumpRadiusCells ≠ 1 := by
  intro h
  rw [jumpRadiusCells] at h
  have hs : Real.sqrt 2 = 1 / 2 := by linarith
  have hsq : Real.sqrt 2 ^ 2 = (2 : ℝ) :=
    Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  rw [hs] at hsq
  exact absurd hsq (by norm_num)

theorem speed_ne_two : (2 : ℝ) * jumpRadiusCells ≠ 2 := by
  intro h
  rw [jumpRadiusCells] at h
  have hs : Real.sqrt 2 = 1 := by linarith
  have hsq : Real.sqrt 2 ^ 2 = (2 : ℝ) :=
    Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  rw [hs] at hsq
  exact absurd hsq (by norm_num)

theorem speed_ne_inherited :
    (2 : ℝ) * jumpRadiusCells ≠ 1 ∧ (2 : ℝ) * jumpRadiusCells ≠ 2 :=
  ⟨speed_ne_one, speed_ne_two⟩

end CL10.Anchor
