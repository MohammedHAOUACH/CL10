/-
The loop layer: Section 6.2 of the paper (`doc/paper_exact.md`) — the
traced loop weight of the link operator is an exact cosine functional of
the Wilson angle: the `3^10 = 59049` words of the certified link alphabet
fall into exactly 63 even phase classes with integer frequencies `k` in
`[-160, 20]` (V202/V555, table certified in exact integer arithmetic).

`kTable` is the certified `(k, count)` table; the theorems below are
`native_decide` checks of it, plus the two structural properties of the
cosine functional (period `2 pi` in the angle, evenness in `k`) which are
Mathlib's exact trigonometry.

Section 3 gives the arithmetic face of Theorem 11 (`doc/paper_exact.md`
Section 6.3): *why* a loop factor needs a trace over fluctuating internal
fields, decided rather than argued.
-/
import Mathlib
import CL10.Matter
import CL10.Data

/-- The certified phase-class table: `(k, count)` with `k` the integer
frequency and `count` the number of words in the class (63 classes,
59 049 words, V555 E5). -/
def kTable : List (Int × Nat) :=
  [⟨-100, 210⟩,⟨-102, 1260⟩,⟨-104, 1260⟩,⟨-106, 120⟩,⟨-110, 252⟩,⟨-112, 840⟩,⟨-114, 360⟩,⟨-12, 210⟩,⟨-120, 210⟩,⟨-122, 360⟩,⟨-124, 45⟩,⟨-130, 120⟩,⟨-132, 90⟩,⟨-14, 360⟩,⟨-140, 45⟩,⟨-142, 10⟩,⟨-150, 10⟩,⟨-16, 45⟩,⟨-160, 1⟩,⟨-20, 252⟩,⟨-22, 840⟩,⟨-24, 360⟩,⟨-28, 210⟩,⟨-30, 1260⟩,⟨-32, 1260⟩,⟨-34, 120⟩,⟨-36, 120⟩,⟨-38, 1260⟩,⟨-4, 120⟩,⟨-40, 2520⟩,⟨-42, 840⟩,⟨-44, 45⟩,⟨-46, 840⟩,⟨-48, 3150⟩,⟨-50, 2520⟩,⟨-52, 220⟩,⟨-54, 360⟩,⟨-56, 2520⟩,⟨-58, 4200⟩,⟨-6, 90⟩,⟨-60, 1261⟩,⟨-62, 90⟩,⟨-64, 1260⟩,⟨-66, 4200⟩,⟨-68, 3150⟩,⟨-70, 262⟩,⟨-72, 360⟩,⟨-74, 2520⟩,⟨-76, 4200⟩,⟨-78, 1260⟩,⟨-80, 45⟩,⟨-82, 840⟩,⟨-84, 3150⟩,⟨-86, 2520⟩,⟨-88, 210⟩,⟨-90, 120⟩,⟨-92, 1260⟩,⟨-94, 2520⟩,⟨-96, 840⟩,⟨12, 10⟩,⟨2, 10⟩,⟨20, 1⟩,⟨4, 45⟩]

/-- The table has exactly 63 classes. -/
theorem kTable_card : kTable.length = 63 := by decide

/-- The counts sum to the full word count `3^10 = 59049`. -/
theorem kTable_total : (kTable.map (fun e => e.snd)).sum = 59049 := by
  native_decide

/-- The frequency range is `[-160, 20]`. -/
theorem kTable_range :
    (kTable.map (fun e => e.fst)).foldl min 0 = -160 ∧
    (kTable.map (fun e => e.fst)).foldl max 0 = 20 := by
  native_decide

/-- The kernel's certified table **is** the exact `(index, count)` census of V555
E5 (`experiments/root_rebuild/V555_arithmetique_exacte/results/
v555_arithmetique_exacte.json`, `data.e5.table_k_count`, booked as
`CL10.Data.indexCensus`): the same `63` rows in the same order, row for row. The
artefact writes its dict in enumeration order, the kernel literal in the
string-sorted index order, and this equality is what certifies that the two orders
describe one table — it decides in the kernel, so the tie is not a float reading and
not a set comparison. -/
theorem kTable_matches_indexCensus : kTable = indexCensus := by decide

/-! ### The exact traced weight at the two rational angles

At `eta = 0` and at `eta = pi / 2` every cosine of the certified functional is `1`,
`0` or `-1`, so the weight is an exact rational of the class counts — no float, and
no angle. The four crossings of `1 / (16 pi)` are *locations* and stay companion
numbers: `1 / (16 pi)` is not rational (`loop_target_not_rational`), so a crossing
is never a value of this kind. -/

/-- The cosine of `k * pi / 2` at an integer frequency `k`: `1` when `4` divides
`k`, `-1` when `k` is `2 mod 4`, `0` when `k` is odd. The absolute value puts the
lookup beyond any `Int.mod` sign convention, and cosine is even, so the sign of `k`
never matters. -/
def cosAtHalfPi (k : Int) : Rat :=
  match k.natAbs % 4 with
  | 0 => 1
  | 2 => -1
  | _ => 0

/-- At `eta = 0` the traced weight is the normalization itself: every cosine is `1`
and the class counts sum to `3^10 = 59049` (`kTable_total`), so `F_10(0) = 1`
exactly — the skeleton value `59049` of the paper's closed-clock class. -/
theorem f10_at_zero :
    ((kTable.map (fun e => (e.snd : Rat))).sum / (59049 : Rat)) = 1 := by
  simp only [kTable]; norm_num

/-- At `eta = pi / 2` the traced weight is the exact rational `1 / 59049`: the odd
classes drop out, classes with `4` dividing `k` contribute `+1` and classes with
`k` congruent to `2 mod 4` contribute `-1`, and the signed count is exactly `1` —
the skeleton value `1` of the paper at `pi / 2`, the target the crossings miss. -/
theorem f10_at_half_pi :
    ((kTable.map (fun e => (e.snd : Rat) * cosAtHalfPi e.fst)).sum / (59049 : Rat))
      = 1 / 59049 := by
  simp only [cosAtHalfPi, kTable]; norm_num

/-- Every class is nonempty (the table lists exactly the realized classes). -/
theorem kTable_nonempty : (kTable.map (fun e => e.snd)).all (fun c => c > 0) := by
  native_decide

/-- Period: the cosine functional has period `2 pi` in the angle, at every
integer frequency. -/
theorem cosine_period (k : Int) (eta : Real) :
    Real.cos (k * (eta + 2 * Real.pi)) = Real.cos (k * eta) := by
  rw [mul_add, Real.cos_add_int_mul_two_pi]

/-- Evenness: the class `k` and the class `-k` carry the same cosine
functional (`cos (-k eta) = cos (k eta)`) — the paper's even classes. -/
theorem cosine_even (k : Int) (eta : Real) :
    Real.cos (-(k : Real) * eta) = Real.cos ((k : Real) * eta) := by
  rw [neg_mul]; exact Real.cos_neg _

/-! ## 3. The arithmetic face of the additive-angle no-go (Theorem 11)

Theorem 11 of the paper (`doc/paper_exact.md` Section 6.3) states that a loop
factor *requires a trace over fluctuating internal fields*. Two exact facts say
why, and they are the kernel's face of that no-go: the target is not a number
the certified bookkeeping can reach, and a *flat* field average annihilates the
certified weight.

The loop bookkeeping is rational: the survivor counts and their exponential
generating function (`CL10.Words`: `egf1 = 3046952831 / 159667200`), the Casimir
integers of `CL10.Words.minpoly_roots`, the phase-class frequencies and counts of
`kTable` above. The target `1 / (16 * pi)` is *not* rational - `pi` is irrational
(`irrational_pi`) - so the deficit printed in Section 6.3 is not a missing entry
of that bookkeeping: no exact single-particle renormalization coefficient, which
is a path-count rational (the level-`1` Schur complement of the no-go is built
from path counts), lands on it. The *integer* part of the target is certified:
the factor `16` is `2 ^ 4` and it is the multiplicity sum of the one-generation
charge table (`CL10.Matter.smFields`), the Weyl-half count. What is missing is
the `pi`, and `pi` is a number of the *measure*: of a trace over a fluctuating
internal angle.

And the flat measure yields nothing. `kTable` carries no frequency-`0` class, and
every frequency is even - which is the period-`pi` datum of Theorem 10, derived
here from the certified table rather than asserted. Averaging a class over the
angle torus therefore gives `0`, and by linearity the certified class sum - the
traced weight itself - averages to `0`. A loop factor needs a *weighted* trace
over the fluctuating field; that weight is the site the no-go names, and its
value stays measured (`LEAN/bz_residuals.json`, `LEAN/loop_weight_residuals.json`).
-/

open scoped BigOperators

-- The torus-average linearity below (an interval integral over a `63`-class sum,
-- with the `IntervalIntegrable` bookkeeping) needs more elaboration heartbeats
-- than the default; the proofs themselves are short.
set_option maxHeartbeats 8000000

/-- The integer factor of the loop target is certified: `16 = 2 ^ 4`, and it is
the multiplicity sum of the certified one-generation charge table - the number of
states of the `16`, the Weyl half. The `pi` is the part the exact layer lacks. -/
theorem loop_sixteen_certified :
    ((smFields.map fun f => f.2.2.2).sum = 16) ∧ ((16 : Nat) = 2 ^ 4) := by decide

/-- The loop target is not a rational number: `pi` is irrational. So no exact
single-particle renormalization coefficient - a path-count rational, the shape
the level-`1` block of the Section 6.3 recursion produces - equals `1 / (16 * pi)`:
the deficit is not a number the certified bookkeeping can supply. -/
theorem loop_target_not_rational (q : Rat) : (q : Real) ≠ 1 / (16 * Real.pi) := by
  intro h
  have h16 : (16 : Real) * (q : Real) * Real.pi = 1 := by
    rw [mul_assoc, h]
    field_simp [Real.pi_ne_zero]
  have hq0 : (q : Real) ≠ 0 := fun hc => by
    rw [hc] at h16
    norm_num at h16
  have h16nz : (16 : Real) ≠ 0 := by norm_num
  refine irrational_pi ⟨1 / (16 * q), ?_⟩
  push_cast
  refine (div_eq_iff (mul_ne_zero h16nz hq0)).mpr ?_
  rw [mul_comm]
  exact h16.symm

/-- No class of the certified phase table has frequency `0`: the traced weight
has no constant term, so the flat field average has nothing to project onto. -/
theorem kTable_no_zero_frequency :
    (kTable.filter fun e => e.fst = 0).length = 0 := by decide

/-- Every certified class frequency is nonzero - the same fact pointwise. -/
theorem kTable_frequencies_nonzero : ∀ e ∈ kTable, e.fst ≠ 0 := by native_decide

/-- Every certified class frequency is *even*. -/
theorem kTable_frequencies_even :
    (kTable.map fun e => e.fst % 2).all (fun r => r = 0) := by decide

/-- The period-`pi` law of Theorem 10, derived from the evenness of the certified
frequencies: `F (eta + pi) = F eta` class by class. -/
theorem cos_period_pi (k : Int) (hk : (2 : Int) ∣ k) (eta : Real) :
    Real.cos ((k : Real) * (eta + Real.pi)) = Real.cos ((k : Real) * eta) := by
  obtain ⟨m, rfl⟩ := hk
  push_cast
  rw [mul_add]
  have arg : (2 : Real) * (m : Real) * eta + (2 : Real) * (m : Real) * Real.pi
      = (2 : Real) * (m : Real) * eta + (m : Real) * (2 * Real.pi) := by ring
  rw [arg, Real.cos_add_int_mul_two_pi]

/-- The flat (Haar) average over a fluctuating internal angle kills the class of
frequency `k ≠ 0` exactly: the antiderivative closes it, since `sin (2 pi k) = 0`. -/
theorem integral_cos_class_vanishes (k : Int) (hk : k ≠ 0) :
    ∫ theta in (0)..(2 * Real.pi), Real.cos ((k : Real) * theta) = 0 := by
  have hsin : Real.sin ((k : Real) * (2 * Real.pi)) = 0 := by
    rw [Real.sin_eq_zero_iff]
    exact ⟨2 * k, by push_cast; ring⟩
  have hc : (k : Real) ≠ 0 := by simpa using hk
  rw [intervalIntegral.integral_comp_mul_left (f := Real.cos) hc, integral_cos]
  rw [hsin]
  simp

/-- The same, normalized by the torus volume `2 pi`. -/
theorem haar_class_vanishes (k : Int) (hk : k ≠ 0) :
    (1 / (2 * Real.pi)) * ∫ theta in (0)..(2 * Real.pi),
      Real.cos ((k : Real) * theta) = 0 := by
  rw [integral_cos_class_vanishes k hk]
  simp

/-- The certified class data as `(count, frequency)` pairs: the `63` classes of
`kTable`, the fluctuating field's couplings. -/
def cosClasses : List (Real × Int) :=
  kTable.map fun e => ((e.snd : Real), e.fst)

/-- The traced weight: the certified class sum at internal angle `eta`. -/
noncomputable def classSum (eta : Real) : Real :=
  (cosClasses.map fun e => e.fst * Real.cos ((e.snd : Real) * eta)).sum

theorem cosClasses_card : cosClasses.length = 63 := by native_decide

theorem cosClasses_nonzero : ∀ e ∈ cosClasses, e.snd ≠ 0 := by native_decide

/-- A single class is continuous in the angle, hence interval-integrable over the
torus: this is what lets the torus average be taken class by class. -/
theorem intervalIntegrable_oneClass (c : Real) (k : Int) :
    IntervalIntegrable (fun theta => c * Real.cos ((k : Real) * theta))
      MeasureTheory.volume 0 (2 * Real.pi) :=
  ((continuous_const.mul (Real.continuous_cos.comp
    (continuous_const.mul continuous_id))).continuousOn).intervalIntegrable

/-- The certified classes as functions of the Wilson angle `eta` - the couplings
of the fluctuating internal field, one per class. -/
noncomputable def classFunctions : List (Real → Real) :=
  kTable.map fun e => fun theta => (e.snd : Real) * Real.cos ((e.fst : Real) * theta)

theorem classFunctions_card : classFunctions.length = 63 := by
  rw [classFunctions, List.length_map, kTable_card]

theorem classFunctions_integrable :
    ∀ f ∈ classFunctions, IntervalIntegrable f MeasureTheory.volume 0 (2 * Real.pi) := by
  intro f hf
  obtain ⟨e, _, rfl⟩ := List.mem_map.1 hf
  exact intervalIntegrable_oneClass _ _

/-- The sum of a list of interval-integrable angle-functions is integrable. -/
theorem intervalIntegrable_listSum (l : List (Real → Real))
    (h : ∀ f ∈ l, IntervalIntegrable f MeasureTheory.volume 0 (2 * Real.pi)) :
    IntervalIntegrable (fun theta => (l.map (fun f => f theta)).sum)
      MeasureTheory.volume 0 (2 * Real.pi) := by
  induction l with
  | nil =>
      simp only [List.map_nil, List.sum_nil]
      exact continuous_const.continuousOn.intervalIntegrable
  | cons a as ih =>
      have h' : ∀ f ∈ as, IntervalIntegrable f MeasureTheory.volume 0 (2 * Real.pi) :=
        fun f hf => h f (List.mem_cons.2 (Or.inr hf))
      simp only [List.map_cons, List.sum_cons]
      exact IntervalIntegrable.add (h a List.mem_cons_self) (ih h')

/-- The torus average is additive over a list of classes: the integral of the sum
is the sum of the class integrals. -/
theorem integral_listSum (l : List (Real → Real))
    (h : ∀ f ∈ l, IntervalIntegrable f MeasureTheory.volume 0 (2 * Real.pi)) :
    ∫ theta in (0)..(2 * Real.pi), (l.map (fun f => f theta)).sum =
      (l.map (fun f => ∫ theta in (0)..(2 * Real.pi), f theta)).sum := by
  induction l with
  | nil =>
      simp only [List.map_nil, List.sum_nil]
      exact intervalIntegral.integral_zero
  | cons a as ih =>
      have h' : ∀ f ∈ as, IntervalIntegrable f MeasureTheory.volume 0 (2 * Real.pi) :=
        fun f hf => h f (List.mem_cons.2 (Or.inr hf))
      simp only [List.map_cons, List.sum_cons]
      rw [intervalIntegral.integral_add (h a List.mem_cons_self)
            (intervalIntegrable_listSum as h'), ih h']

/-- A single certified class averages to zero over the torus: `cos (k eta)` with
`k <> 0` integrates to zero over the period, and the class weight is a constant. -/
theorem integral_class_vanishes (e : Int × Nat) (he : e.fst ≠ 0) :
    ∫ theta in (0)..(2 * Real.pi),
      (e.snd : Real) * Real.cos ((e.fst : Real) * theta) = 0 := by
  have goal0 : ∫ theta in (0)..(2 * Real.pi),
        (e.snd : Real) * Real.cos ((e.fst : Real) * theta) =
      ∫ theta in (0)..(2 * Real.pi),
        (e.snd : Real) • Real.cos ((e.fst : Real) * theta) :=
    congrArg (fun f => ∫ theta in (0)..(2 * Real.pi), f theta)
      (funext (fun _ => (smul_eq_mul (a := (e.snd : Real)) _).symm))
  have hsmul : ∫ theta in (0)..(2 * Real.pi),
        (e.snd : Real) • Real.cos ((e.fst : Real) * theta)
      = (e.snd : Real) • ∫ theta in (0)..(2 * Real.pi),
          Real.cos ((e.fst : Real) * theta) :=
    intervalIntegral.integral_smul _ _
  have hzero : (e.snd : Real) • ∫ theta in (0)..(2 * Real.pi),
      Real.cos ((e.fst : Real) * theta) = 0 := by
    rw [integral_cos_class_vanishes e.fst he, smul_zero]
  rw [goal0, hsmul, hzero]

theorem classFunctions_integral_zero :
    ∀ f ∈ classFunctions, ∫ theta in (0)..(2 * Real.pi), f theta = 0 := by
  intro f hf
  obtain ⟨e, he, rfl⟩ := List.mem_map.1 hf
  exact integral_class_vanishes e (kTable_frequencies_nonzero e he)

/-- A list of classes that each average to zero has total average zero. -/
theorem sum_map_integral_zero (l : List (Real → Real))
    (h : ∀ f ∈ l, ∫ theta in (0)..(2 * Real.pi), f theta = 0) :
    (l.map fun f => ∫ theta in (0)..(2 * Real.pi), f theta).sum = 0 := by
  induction l with
  | nil => simp
  | cons a as ih =>
      simp only [List.map_cons, List.sum_cons]
      rw [h a List.mem_cons_self, ih (fun f hf => h f (List.mem_cons.2 (Or.inr hf)))]
      simp

/-- The flat average of the *certified* traced weight is zero: with no action on
the fluctuating internal field, the torus average projects the whole weight out.
A loop factor therefore needs a weighted trace - the site Theorem 11 names. -/
theorem haar_classSum_vanishes :
    (1 / (2 * Real.pi)) * ∫ theta in (0)..(2 * Real.pi), classSum theta = 0 := by
  classical
  rw [show (fun theta => classSum theta) =
        fun theta => (classFunctions.map (fun f => f theta)).sum
      from funext (fun theta => rfl),
      integral_listSum classFunctions classFunctions_integrable,
      sum_map_integral_zero classFunctions classFunctions_integral_zero]
  simp

/-- A single integer-frequency cosine is interval-integrable over the torus: the
continuity that lets the torus average be taken class by class, with no constant
weight in front. -/
theorem intervalIntegrable_cos_int (n : Int) :
    IntervalIntegrable (fun theta => Real.cos ((n : Real) * theta))
      MeasureTheory.volume 0 (2 * Real.pi) :=
  (Real.continuous_cos.comp (continuous_const.mul continuous_id)).continuousOn.intervalIntegrable

/-- The flat integral of a single integer-frequency cosine over the full torus, keeping
the `n = 0` case - the integrand is then `1` and the integral is the torus volume
`2 pi` - instead of requiring `n ≠ 0` as `integral_cos_class_vanishes` does. -/
theorem integral_cos_int_mul (n : Int) :
    ∫ theta in (0)..(2 * Real.pi), Real.cos ((n : Real) * theta)
      = if n = 0 then 2 * Real.pi else 0 := by
  by_cases hn : n = 0
  · have hcong : ∫ theta in (0)..(2 * Real.pi), Real.cos ((n : Real) * theta)
        = ∫ theta in (0)..(2 * Real.pi), (1 : Real) :=
      intervalIntegral.integral_congr (fun theta _ => by simp [hn])
    rw [hcong, if_pos hn, intervalIntegral.integral_const]
    simp [smul_eq_mul]
  · rw [if_neg hn]
    exact integral_cos_class_vanishes n hn

/-- Orthogonality of the cosine classes on the torus. For a nonzero integer frequency
`k`, the product `cos (k eta) cos (m eta)` integrates over one period `[0, 2 pi]` to `pi`
exactly when `m = k` or `m = -k` - the two frequencies agree up to the evenness of cosine,
that is `|k| = |m|` - and to `0` otherwise. This is the product form of
`integral_cos_class_vanishes`: it is what makes a weighted trace against `cos (m eta)` pick
out precisely the certified classes whose frequency is `± m`, each contributing its count
times `pi`. -/
theorem integral_cos_mul_cos_ortho (k m : Int) (hk : k ≠ 0) :
    ∫ theta in (0)..(2 * Real.pi),
      Real.cos ((k : Real) * theta) * Real.cos ((m : Real) * theta)
      = if k = m ∨ k = -m then Real.pi else 0 := by
  -- product-to-sum: cos (k theta) cos (m theta) = [cos ((k+m) theta) + cos ((k-m) theta)] / 2
  have hps : ∀ theta : Real,
      Real.cos ((k : Real) * theta) * Real.cos ((m : Real) * theta)
        = (Real.cos (((k + m : Int) : Real) * theta)
           + Real.cos (((k - m : Int) : Real) * theta)) / 2 := by
    intro theta
    have h1 : (((k + m : Int) : Real) * theta) = (k : Real) * theta + (m : Real) * theta := by
      push_cast; ring
    have h2 : (((k - m : Int) : Real) * theta) = (k : Real) * theta - (m : Real) * theta := by
      push_cast; ring
    rw [h1, h2, Real.cos_add, Real.cos_sub]
    ring
  -- reduce to (1/2) [ I (k+m) + I (k-m) ], I (n) the flat integral of cos (n theta)
  have hred : ∫ theta in (0)..(2 * Real.pi),
        Real.cos ((k : Real) * theta) * Real.cos ((m : Real) * theta)
      = (1 / 2) * ((if (k + m : Int) = 0 then 2 * Real.pi else 0)
                 + (if (k - m : Int) = 0 then 2 * Real.pi else 0)) := by
    rw [intervalIntegral.integral_congr (fun theta _ => hps theta)]
    have hcong : ∫ theta in (0)..(2 * Real.pi),
          (Real.cos (((k + m : Int) : Real) * theta)
           + Real.cos (((k - m : Int) : Real) * theta)) / 2
        = ∫ theta in (0)..(2 * Real.pi),
          (1 / 2) * (Real.cos (((k + m : Int) : Real) * theta)
           + Real.cos (((k - m : Int) : Real) * theta)) :=
      intervalIntegral.integral_congr (fun theta _ => by ring)
    rw [hcong, intervalIntegral.integral_const_mul,
        intervalIntegral.integral_add (intervalIntegrable_cos_int (k + m))
          (intervalIntegrable_cos_int (k - m)),
        integral_cos_int_mul (k + m), integral_cos_int_mul (k - m)]
  rw [hred]
  -- the frequencies agree up to sign exactly when one of k + m, k - m vanishes
  by_cases hkm : k = m ∨ k = -m
  · rw [if_pos hkm]
    rcases hkm with (h | h)
    · have hsub : (k - m : Int) = 0 := by rw [h]; ring
      have hadd : (k + m : Int) ≠ 0 := by rw [h]; omega
      rw [if_neg hadd, if_pos hsub]
      ring
    · have hadd : (k + m : Int) = 0 := by rw [h]; ring
      have hm : m ≠ 0 := fun hc => hk (by rw [h, hc]; ring)
      have hsub : (k - m : Int) ≠ 0 := by rw [h]; omega
      rw [if_pos hadd, if_neg hsub]
      ring
  · rw [if_neg hkm]
    have hadd : (k + m : Int) ≠ 0 := fun hc => hkm (Or.inr (by omega))
    have hsub : (k - m : Int) ≠ 0 := fun hc => hkm (Or.inl (by omega))
    rw [if_neg hadd, if_neg hsub]
    ring

/-! ## 7. The closed clock class: exact integer values, and no crossing

The eight closed angles `n · pi/4` are the clock class of the root. Because every
certified class frequency is *even* (`kTable_frequencies_even`), the product `n * freq` is
always an even residue mod `8`, where `cos (m pi/4)` is `1`, `0` or `-1`: the traced weight
therefore takes an **exact integer** value at every closed angle. Those integers are `59049`
at `eta = 0` — the total word count `3^10` of `kTable_total` —, `237` at the odd multiples of
`pi/4`, and `1` at `pi/2` and `3 pi/2` (the near-balance of the two even residue classes of
certified frequencies). The loop target is below `1`, so **no closed angle of the clock
crosses it**: the selection statement of Theorem 10, at the clock class, without a float. -/

/-- The cosine factor at the closed clock angle, by the residue `r = m % 8`, as an exact
element of `Z + Z · (sqrt 2 / 2)`. -/
def clockCosR (r : Int) : Int × Int :=
  match r.toNat with
  | 0 => (1, 0)
  | 1 => (0, 1)
  | 2 => (0, 0)
  | 3 => (0, -1)
  | 4 => (-1, 0)
  | 5 => (0, -1)
  | 6 => (0, 0)
  | 7 => (0, 1)
  | _ => (0, 0)

/-- `cos (m pi/4)` as an exact element of `Z + Z · (sqrt 2 / 2)`, by the residue of `m`
modulo `8`. -/
def clockCos (m : Int) : Int × Int := clockCosR (m % 8)

/-- A clock value: `a + b · sqrt 2 / 2`, the exact shape of `cos (m pi/4)`. -/
noncomputable def clockValue (p : Int × Int) : Real :=
  (p.1 : Real) + (p.2 : Real) * (Real.sqrt 2 / 2)

/-- The eight closed values of the cosine factor, exactly. -/
theorem clockCos_closed :
    clockValue (clockCos 0) = 1 ∧ clockValue (clockCos 1) = Real.sqrt 2 / 2 ∧
      clockValue (clockCos 2) = 0 ∧ clockValue (clockCos 3) = -(Real.sqrt 2 / 2) ∧
        clockValue (clockCos 4) = -1 ∧ clockValue (clockCos 5) = -(Real.sqrt 2 / 2) ∧
          clockValue (clockCos 6) = 0 ∧ clockValue (clockCos 7) = Real.sqrt 2 / 2 := by
  simp [clockCos, clockCosR, clockValue]

/-- `cos (m pi/4)` is exactly the clock lookup at the residue of `m` modulo `8`: the period
step of the cosine is an exact integer identity on the residue, not a float approximation. -/
theorem clockCos_eq (m : Int) :
    Real.cos ((m : Real) * (Real.pi / 4)) = clockValue (clockCos m) := by
  have key : (m : Real) * (Real.pi / 4)
      = ((m % 8 : Int) : Real) * (Real.pi / 4) + ((m / 8 : Int) : Real) * (2 * Real.pi) := by
    conv_lhs => rw [show (m : Int) = m % 8 + 8 * (m / 8) from by omega]
    push_cast
    ring
  rw [key, Real.cos_add_int_mul_two_pi]
  obtain h0|h1|h2|h3|h4|h5|h6|h7 := (by
    omega : (m % 8 : Int) = 0 ∨ (m % 8 : Int) = 1 ∨ (m % 8 : Int) = 2 ∨ (m % 8 : Int) = 3 ∨
      (m % 8 : Int) = 4 ∨ (m % 8 : Int) = 5 ∨ (m % 8 : Int) = 6 ∨ (m % 8 : Int) = 7)
  · simp only [clockCos, clockCosR, clockValue]
    rw [h0]
    rw [show ((0 : Int) : Real) * (Real.pi / 4) = 0 by ring, Real.cos_zero]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h1]
    rw [show ((1 : Int) : Real) * (Real.pi / 4) = Real.pi / 4 by ring, Real.cos_pi_div_four]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h2]
    rw [show ((2 : Int) : Real) * (Real.pi / 4) = Real.pi / 2 by ring, Real.cos_pi_div_two]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h3]
    rw [show ((3 : Int) : Real) * (Real.pi / 4) = Real.pi - Real.pi / 4 by ring,
        Real.cos_pi_sub, Real.cos_pi_div_four]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h4]
    rw [show ((4 : Int) : Real) * (Real.pi / 4) = Real.pi by ring, Real.cos_pi]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h5]
    rw [show ((5 : Int) : Real) * (Real.pi / 4) = Real.pi + Real.pi / 4 by ring,
        Real.cos_add, Real.cos_pi, Real.sin_pi, Real.cos_pi_div_four, Real.sin_pi_div_four]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h6]
    rw [show ((6 : Int) : Real) * (Real.pi / 4) = 2 * Real.pi - Real.pi / 2 by ring,
        Real.cos_two_pi_sub, Real.cos_pi_div_two]
    simp
  · simp only [clockCos, clockCosR, clockValue]
    rw [h7]
    rw [show ((7 : Int) : Real) * (Real.pi / 4) = 2 * Real.pi - Real.pi / 4 by ring,
        Real.cos_two_pi_sub, Real.cos_pi_div_four]
    simp

/-- The certified weight at the closed clock angle `n · pi/4`, by class: the exact clock
lookup of each class frequency, scaled by the class multiplicity. -/
def clockPairs (n : Int) : List (Int × Int) :=
  kTable.map fun e => ((e.snd : Int) * (clockCos (n * e.fst)).1,
                       (e.snd : Int) * (clockCos (n * e.fst)).2)

/-- The certified traced weight at the closed clock angle `n · pi/4`, exactly. -/
def clockWeights (n : Int) : Int × Int := (clockPairs n).sum

theorem clockValue_add (p q : Int × Int) :
    clockValue (p + q) = clockValue p + clockValue q := by
  simp [clockValue]
  ring

theorem clockValue_sum (l : List (Int × Int)) :
    clockValue l.sum = (l.map clockValue).sum := by
  induction l with
  | nil => simp [clockValue]
  | cons a as ih =>
      simp only [List.map_cons, List.sum_cons, ← ih, clockValue_add]

/-- The exact clock value *is* the certified traced weight at that angle: the sum of the
clock lookups equals the certified class sum, without a float. -/
theorem clockWeights_value (n : Int) :
    clockValue (clockWeights n) = classSum ((n : Real) * (Real.pi / 4)) := by
  have hfun : (fun e : Int × Nat => clockValue ((e.snd : Int) * (clockCos (n * e.fst)).1,
                                                 (e.snd : Int) * (clockCos (n * e.fst)).2))
            = (fun e : Int × Nat =>
                (e.snd : Real) * Real.cos (((n * e.fst : Int) : Real) * (Real.pi / 4))) := by
    funext p
    obtain ⟨a, b⟩ := p
    rw [clockCos_eq]
    simp [clockValue, Int.cast_mul, mul_add, mul_assoc]
  have hsum : clockValue (clockWeights n)
      = (kTable.map fun e => (e.snd : Real) *
          Real.cos (((n * e.fst : Int) : Real) * (Real.pi / 4))).sum := by
    simp only [clockWeights, clockValue_sum, clockPairs, List.map_map, ← hfun]
    rfl
  have hclass : (kTable.map fun e => (e.snd : Real) *
        Real.cos (((n * e.fst : Int) : Real) * (Real.pi / 4))).sum
      = classSum ((n : Real) * (Real.pi / 4)) := by
    simp only [classSum, cosClasses, List.map_map, Int.cast_mul, mul_assoc, mul_left_comm]
    rfl
  rw [hsum, hclass]

/-- The `sqrt 2` coefficient vanishes at each of the eight closed clock angles: the
even-frequency mechanism (`kTable_frequencies_even`), decided on the certified table. -/
theorem clock_class_integer_part :
    ∀ n ∈ [0, 1, 2, 3, 4, 5, 6, 7], (clockWeights n).2 = 0 := by native_decide

/-- The closed clock values, exactly: the total word count `59049 = 3^10` at `eta = 0`, `237`
at the odd multiples of `pi/4`, and `1` at `pi/2` and `3 pi/2` (the near-balance of the two
even residue classes of certified frequencies). -/
theorem clock_class_values :
    clockWeights 0 = (59049, 0) ∧ clockWeights 1 = (237, 0) ∧ clockWeights 2 = (1, 0) ∧
      clockWeights 3 = (237, 0) ∧ clockWeights 4 = (59049, 0) ∧
        clockWeights 5 = (237, 0) ∧ clockWeights 6 = (1, 0) ∧ clockWeights 7 = (237, 0) := by
  native_decide

theorem clock_class_ge_one :
    ∀ n ∈ [0, 1, 2, 3, 4, 5, 6, 7], (1 : Int) ≤ (clockWeights n).1 := by simp only [clockWeights]; decide

/-- No closed clock angle crosses the loop factor: there the certified weight is an exact
integer at least `1`, while `1 / (16 pi) < 1` because `pi > 3`. The crossings of Theorem 10
live strictly inside the open branch, at angles the clock never takes. -/
theorem clock_not_target (n : Int) (hn : n ∈ [0, 1, 2, 3, 4, 5, 6, 7]) :
    clockValue (clockWeights n) ≠ 1 / (16 * Real.pi) := by
  have ha : (1 : Real) ≤ ((clockWeights n).1 : Real) := by
    exact_mod_cast clock_class_ge_one n hn
  have hb : (clockWeights n).2 = 0 := clock_class_integer_part n hn
  have hval : clockValue (clockWeights n) = ((clockWeights n).1 : Real) := by
    simp [clockValue, hb]
  have ht : 1 / (16 * Real.pi) < 1 := by
    refine (div_lt_one (by positivity)).mpr ?_
    linarith [Real.pi_gt_three]
  rw [hval]
  exact (ht.trans_le ha).ne'

/-! ## 7b. The channel entropies are the logs of their channel dimensions
(Theorem 8, dynamical link)

With the dynamical adjoint link truncated to the exact module `1 ⊕ 45 ⊕ 210`, the
neutral kernel splits by the channel Casimir as `{0, 64, 96} × 2` with entropies
`0`, `3.80666248977032`, `5.3471075307174685`. That each printed entropy *is* the
logarithm of its own channel dimension is kernel arithmetic on the three
dimensions `1`, `45`, `210`; which sector carries which dimension, and the printed
decimals themselves, stay the measurement (`V555`, `V79`). -/

/-- The singlet channel has entropy `0`: `Real.log 1 = 0`, the `dim = 1` case. -/
theorem channel_entropy_one : Real.log 1 = 0 := by norm_num

/-- The `45` channel's entropy is its logarithm, exactly: `exp (log 45) = 45`, so
`ln 45 = 3.80666248977032` is the number of that channel and not a fitted
coefficient. -/
theorem channel_entropy_log_45 : Real.exp (Real.log 45) = 45 := by
  simp [Real.exp_log (by positivity : (0 : Real) < 45)]

/-- The `210` channel's entropy, same identity: `exp (log 210) = 210`. -/
theorem channel_entropy_log_210 : Real.exp (Real.log 210) = 210 := by
  simp [Real.exp_log (by positivity : (0 : Real) < 210)]

/-! ## 8. The heritage: the certified multiplicator of a tensor extension

V418 measured the factorization law of a *certified* tensor extension of the screen operator:
for a cell carrier `O` on the `36`-dimensional face factor,
`ctrace_1152 ((I ⊗ D) (O ⊗ U)^n) = c_32 ((D U)^n) * mu_O(n)` with `mu_O(n) = tr(O^n) / 36`, the
guard checked on genuine `1152 x 1152` operators. The multiplicator at the **tenth** rung is
certified exactly on all `120` elements of the icosahedral group `I_h` — the six order classes
`1, 2, 3, 5, 6, 10` carrying `1, 31, 20, 24, 20, 24` elements, closures `O^k = I` exact, dets
`±1` — as a pair `(a, b)` over `Q(sqrt 5)` denoting `a + b * sqrt 5`. It lands in
`{(0, 0), (1, 0)}`: an integer, never the golden section.

The law is arithmetic. `mu_O(10) = 1` **exactly when `O^10 = I`**, i.e. when the order of `O`
divides `10` — then `tr(O^10)` is the full trace `36` — and `mu_O(10) = 0` exactly on the
orders divisible by `3`. The `80` elements with `O^10 = I` — the identity, the `31`
involutions and the `48` carriers of the fifth (orders `5` and `10`) — therefore **inherit the
tenth-rung screen verbatim**, and the `40` elements of orders `3` and `6` annihilate it; no
certified tensor extension *moves* the screen by any other amount. V421
repeats the reading at rung `20` for every certified face `C5` field (`K^5 = I` and
`mu_K(20) = 1`, both exact). The cell's own golden multiplicator `phi / 3`, certified as the
pair `(1/6, 1/6)`, carries the nonvanishing `sqrt 5` component — and it lives at the **first**
rung: `sqrt 5` is absent from the tenth, which is why the golden structure cannot move the
inherited screen. What stays measured: the certified deficit against the door, `5.3444e-4`
against the gate `5e-4`, which inheritance by `1` does not close. -/

/-- The certified multiplicator table of V418 at the tenth rung, by order class of `I_h`:
`(order, number of elements, mu(10))`, the pair `(a, b)` denoting `a + b * sqrt 5`. Face
rotations and face permutations agree class by class. -/
def heritageTable : List (Nat × Nat × (Int × Int)) :=
  [(1, 1, (1, 0)), (2, 31, (1, 0)), (3, 20, (0, 0)),
   (5, 24, (1, 0)), (6, 20, (0, 0)), (10, 24, (1, 0))]

/-- The census is the group: the six classes carry `120 = |I_h|` elements over six distinct
orders. -/
theorem heritage_census_partition : (heritageTable.map fun c => c.2.1).sum = 120 := by decide

theorem heritage_census_orders :
    (heritageTable.map Prod.fst) = [1, 2, 3, 5, 6, 10] ∧
      (heritageTable.map Prod.fst).Nodup := by decide

/-- The multiplicator at the tenth rung is an exact integer with vanishing `sqrt 5` component:
the value set is `{0, 1}` and the golden section never reaches this rung. -/
theorem heritage_mu_rational :
    heritageTable.all (fun c => c.2.2.2 = 0 ∧ (c.2.2.1 = 0 ∨ c.2.2.1 = 1)) = true := by decide

/-- **The inheritance law.** `mu_O(10) = 1` exactly when `O^10 = I` — the order of `O` divides
`10` — and `mu_O(10) = 0` exactly when the order is divisible by `3`. -/
theorem heritage_mu_law :
    ∀ c ∈ heritageTable, (c.2.2.1 = 1 ↔ c.1 ∣ 10) ∧ (c.2.2.1 = 0 ↔ 3 ∣ c.1) := by decide

/-- Eighty elements satisfy `O^10 = I` (order dividing `10`): the identity, the `31`
involutions and the `48` carriers of the fifth. The `40` elements of orders `3` and `6`
annihilate the screen. -/
theorem heritage_mu_one_eighty :
    ((heritageTable.filter fun c => c.2.2.1 = 1).map fun c => c.2.1).sum = 80 ∧
      ((heritageTable.filter fun c => c.2.2.1 = 0).map fun c => c.2.1).sum = 40 := by decide

/-- The `48` carriers of the fifth — orders `5` and `10`, the nontrivial inheritors — carry
`24 + 24` elements, all with `mu(10) = 1`. -/
theorem heritage_carriers_forty_eight :
    ((heritageTable.filter fun c => c.1 ∈ [5, 10]).map fun c => c.2.1).sum = 48 ∧
      (heritageTable.filter fun c => c.1 ∈ [5, 10]).all (fun c => c.2.2.1 = 1) = true := by
  decide

theorem heritage_mu_one_orders :
    (heritageTable.filter fun c => c.2.2.1 = 1).map Prod.fst = [1, 2, 5, 10] := by decide

theorem heritage_mu_zero_orders :
    (heritageTable.filter fun c => c.2.2.1 = 0).map Prod.fst = [3, 6] := by decide

/-- The certified screen of a tensor extension with multiplicator `mu`: V418's factorization
theorem, as an exact scaling of the certified screen of the `32` sheet. -/
def heritageScale (mu : Int) (p : Int × Int) : Int × Int := (mu * p.1, mu * p.2)

/-- A carrier of the fifth multiplies the tenth-rung screen by `1`: the extension **inherits
the certified screen verbatim**, it does not move it. -/
theorem heritage_scale_one (p : Int × Int) : heritageScale 1 p = p := by
  obtain ⟨a, b⟩ := p
  simp [heritageScale]

/-- An element of order divisible by `3` leaves no loop content at the tenth rung: the screen
is annihilated, not inherited. -/
theorem heritage_scale_zero (p : Int × Int) : heritageScale 0 p = (0, 0) := by
  obtain ⟨a, b⟩ := p
  simp [heritageScale]

/-- Inheritance by `1` opens no door: at every closed clock angle the inherited screen **is**
the certified screen, an integer at least `1`, while `1 / (16 pi)` is below `1`. -/
theorem heritage_inherited_not_target (n : Int) (hn : n ∈ [0, 1, 2, 3, 4, 5, 6, 7]) :
    clockValue (heritageScale 1 (clockWeights n)) ≠ 1 / (16 * Real.pi) := by
  rw [heritage_scale_one]
  exact clock_not_target n hn

/-- The annihilated branch is no crossing either: a zero screen sits below the target, not at
it. -/
theorem heritage_annihilated_below (p : Int × Int) :
    clockValue (heritageScale 0 p) = 0 ∧ 0 ≠ (1 : Real) / (16 * Real.pi) := by
  obtain ⟨a, b⟩ := p
  refine ⟨by simp [heritageScale, clockValue], ?_⟩
  exact ne_of_lt (by positivity : (0 : Real) < 1 / (16 * Real.pi))

/-- The pair ring `Q + Q * sqrt 5` the icosahedral certificates run in: `(a, b)` is
`a + b * sqrt 5`, so `(sqrt 5)^2 = 5` is the only rule. -/
def pairMul (p q : Rat × Rat) : Rat × Rat :=
  (p.1 * q.1 + 5 * (p.2 * q.2), p.1 * q.2 + p.2 * q.1)
def pairAdd (p q : Rat × Rat) : Rat × Rat := (p.1 + q.1, p.2 + q.2)
def pairOne : Rat × Rat := (1, 0)
def pairOfRat (q : Rat) : Rat × Rat := (q, 0)

/-- The golden ratio in the pair ring: `(1 + sqrt 5) / 2` is the pair `(1/2, 1/2)`, and it
obeys its own law `phi^2 = phi + 1`, discharged by `norm_num` on the rationals. -/
def golden : Rat × Rat := (1 / 2, 1 / 2)

theorem golden_law : pairMul golden golden = pairAdd golden pairOne := by
  apply Prod.ext <;> simp only [golden, pairOne, pairMul, pairAdd] <;> norm_num

/-- The cell's certified multiplicator at the **first** rung is `phi / 3`, the pair
`(1/6, 1/6)`: `3 * (phi / 3) = phi`, and its `sqrt 5` component is exactly the one
`heritage_mu_rational` excludes at the tenth rung. -/
def goldenThird : Rat × Rat := (1 / 6, 1 / 6)

theorem goldenThird_law : pairMul (pairOfRat 3) goldenThird = golden := by
  apply Prod.ext <;> simp only [golden, goldenThird, pairOfRat, pairMul] <;> norm_num

theorem goldenThird_sqrt5_nonzero : goldenThird.2 ≠ 0 := by
  simp only [goldenThird]
  norm_num

/-! ## 9c. The value books at the loop layer

Three printed numbers move onto derived ground here: the sector count of the
`T . L` eigenspaces, the four crossing *positions* of Theorem 10, and the coarse
bracket of the loop factor. The crossing abscissae themselves are certified
decimals (`V202 crossings.eta_star`, booked as `list_float`): the scan that finds
them is a float root-finder, so the kernel owns their **interval** and their
**distinctness from every certified angle or class value**, not their digits. The
loop factor is `1 / (16 * pi)`, and `pi` is the one constant here with no rational
shadow: Mathlib's pinned tree carries `Real.pi_gt_three`, `Real.pi_lt_four` and the
twenty-digit `Real.pi_gt_d20` / `Real.pi_lt_d20`, which is what the brackets below
quote. -/

/-- The three `T . L` Casimir eigenspaces of the loop sector: the same triple as
`Precision.towerEigs`, `Words.minpoly_roots` and `V126 sectors.eigenvalues`, read
here as a list so that the booked sector count (`V126 sectors.count`, the last
entry of `Data.rankBook`) has something to be counted. -/
def sectorEigs : List Int := [-32, -12, 4]

/-- The three sectors are exactly three, distinct, and the booked count is `3`
(`V126 sectors.count` and `sectors.eigenvalues`, booked as `rankBook`'s last entry
and this list): the triple is the `T·L` eigenspace reading of the link operator, and
what is decided here is its distinctness and its count, not the reading. Paper
Section 6.2 prints the same triple as the tower of Table 5. -/
theorem sector_count_three :
    sectorEigs.length = 3 ∧ sectorEigs.Nodup ∧ rankBook.getD 7 0 = 3 := by decide

/-- The `sectorMult` book decided: its length is the booked sector count and its sum is the
level count of the `T·L` reading — the two readings the exporter asserts against
`LEAN/sector_letters.json` before booking (the ranks of the exact projectors, cross-checked
there against `V126 sectors.count` and the exact spectral cubic). Kernel `decide`, no `Rat`
in sight. -/
theorem sector_mult_ranks_sum_to_the_level_book :
    sectorMult.length = 3 ∧ sectorMult.sum = 1440 := by decide

/-- The four certified crossing abscissae of `F_10` with `1 / (16 * pi)` inside
`(0, pi/2]` (`V202 crossings.eta_star`), as exact decimals of the printed floats:
the booked numerator over `10 ^ 16`. **Why the count itself is not a kernel
theorem:** "crosses exactly four times" (`V202 crossings.n_roots_0_pi2 = 4`) is the
verdict of a float root-scan of the *traced* weight, whose class coefficients are the
float groupings of `V202 phase_classes` (`grouped_vs_census_error = 8.570e-16`, and
`nonzero = 58` is booked without its indices). The only exact certified object at this
layer is the `(index, count)` census (`V555 e5.table_k_count`, `Data.indexCensus`), and
the counts-as-coefficients functional built from it — `classSum`, the sums the theorems
below do speak of — is a **different object**: a `1e-3` grid scan of it against
`1 / (16 pi)` in `(0, pi/2)` finds six above-target windows, not four. So the kernel
owns the four *positions* (their interval, their distinctness from every certified
angle) and never restates the four as a root count. -/
def crossingAbscissae : List Rat :=
  [1981004295290223 / 10 ^ 16, 5778508619180092 / 10 ^ 16,
    10048607861890555 / 10 ^ 16, 13473565810237371 / 10 ^ 16]

/-- A certified decimal inside the open half-period: positive, and `2 x <= 27/10`
puts it below `pi/2` with `Real.pi_gt_three` alone (`2.7 < 3 < pi`). -/
lemma crossing_Ioo {x : ℝ} (h0 : 0 < x) (hb : (2 : ℝ) * x ≤ 27 / 10) :
    0 < x ∧ x < Real.pi / 2 := by
  refine ⟨h0, ?_⟩
  have h2 : (27 / 10 : ℝ) < 3 := by norm_num
  have h3 : (3 : ℝ) < Real.pi := Real.pi_gt_three
  linarith

/-- The count and the interval of Theorem 10's crossings, decided: there are four
certified abscissae and each lies strictly inside `(0, pi/2)` — the open branch the
paper draws in Fig. 5. -/
theorem crossings_in_interval :
    List.length crossingAbscissae = 4 ∧
      ∀ x ∈ crossingAbscissae, 0 < (x : ℝ) ∧ (x : ℝ) < Real.pi / 2 := by
  refine ⟨by decide, ?_⟩
  rw [crossingAbscissae]
  intro x hx
  simp only [List.mem_cons, List.mem_nil_iff, or_false] at hx
  rcases hx with rfl | rfl | rfl | rfl
  · exact crossing_Ioo (by norm_num) (by norm_num)
  · exact crossing_Ioo (by norm_num) (by norm_num)
  · exact crossing_Ioo (by norm_num) (by norm_num)
  · exact crossing_Ioo (by norm_num) (by norm_num)

/-- The certified weights of the closed clock angles (`clock_class_values`:
`59049 = 3^10` at `eta = 0`, `237` at the odd multiples of `pi/4`, `1` at `pi/2`). -/
def clockClassWeights : List Rat := [1, 237, 59049]

/-- The loop factor as V126 prints it, in the same denominator form as the crossing
decimals, for the equality tests below. -/
def targetDecimal : Rat := 19894367886486918 / 10 ^ 18

/-- A certified decimal is never the closed angle `pi/4`, the only clock angle
strictly inside `(0, pi/2)`: either `4 x < 3 < pi` or `4 < 4 x` and `pi <= 4`, so the
coarse `pi` bounds separate all four abscissae from it. -/
lemma quarterPi_ne_crossing {x : ℝ} (hb : (4 : ℝ) * x < 3 ∨ (4 : ℝ) < 4 * x) :
    x ≠ Real.pi / 4 := by
  rcases hb with h | h
  · have h2 : (3 : ℝ) < Real.pi := Real.pi_gt_three
    linarith
  · have h2 : Real.pi ≤ (4 : ℝ) := Real.pi_le_four
    linarith

/-- "None of the closed or rational angles of the root is a crossing" (Section 6.2),
on the booked decimals: no abscissa equals a closed clock weight (`1`, `237`,
`59049`), the printed target, or the declared coupling angle `1 / 5`; and no abscissa
is the closed angle `pi / 4`. The *certified* half of the paper's sentence
(`clock_class_values`, `clock_not_target`) is unchanged: the kernel adds the
positions. -/
theorem crossings_ne_closed_angles :
    crossingAbscissae.all (fun x =>
        (clockClassWeights.all (fun w => !w == x)) && !(x == targetDecimal) &&
          !(x == (1 / 5 : Rat))) = true ∧
      ∀ x ∈ crossingAbscissae, (x : ℝ) ≠ Real.pi / 4 := by
  refine ⟨by native_decide, ?_⟩
  rw [crossingAbscissae]
  intro x hx
  simp only [List.mem_cons, List.mem_nil_iff, or_false] at hx
  rcases hx with rfl | rfl | rfl | rfl
  · exact quarterPi_ne_crossing (by left; norm_num)
  · exact quarterPi_ne_crossing (by left; norm_num)
  · exact quarterPi_ne_crossing (by right; norm_num)
  · exact quarterPi_ne_crossing (by right; norm_num)

/-- The coarse bracket of the loop factor: `1/64 < 1/(16 pi) < 1/48`, from
`Real.pi_lt_four` and `Real.pi_gt_three` — exact, and deliberately weaker than the
seventeen digits the paper prints (those stay the companion's float, `V126`). -/
theorem loop_factor_pi_bracket :
    (1 : ℝ) / 64 < 1 / (16 * Real.pi) ∧ 1 / (16 * Real.pi) < 1 / 48 := by
  have hπ : (0 : ℝ) < 16 * Real.pi := by positivity
  refine ⟨?_, ?_⟩
  · refine (one_div_lt_one_div (by positivity : (0 : ℝ) < 64) hπ).mpr ?_
    linarith [Real.pi_lt_four]
  · refine (one_div_lt_one_div hπ (by positivity : (0 : ℝ) < 48)).mpr ?_
    linarith [Real.pi_gt_three]

/-- The twenty-digit bracket lies strictly **inside** the coarse one: its tight
lower endpoint `1 / (16 · 3.14159265358979323847)` — the upper `pi` bound
`Real.pi_lt_d20` — still beats `1/64`, and its tight upper endpoint
`1 / (16 · 3.14159265358979323846)` — the lower bound `Real.pi_gt_d20` — stays under
`1/48`. The directions are forced by the reciprocal being decreasing in `pi`, as in
`loop_factor_pi_bracket_d20`; both halves are rational inequalities, no `Real.pi`. -/
theorem loop_factor_bracket_nested :
    (1 : ℝ) / 64 < 1 / (16 * (3.14159265358979323847 : ℝ)) ∧
      1 / (16 * (3.14159265358979323846 : ℝ)) < (1 : ℝ) / 48 := by
  constructor <;> norm_num

/-- The same bracket at the twenty-digit `pi` bounds the pinned Mathlib proves
(`Real.pi_gt_d20`, `Real.pi_lt_d20`): the decimal bounds exist in the tree, so the
coarse bracket above is not the limit of what is provable about `1/(16 pi)`. -/
theorem loop_factor_pi_bracket_d20 :
    1 / (16 * (3.14159265358979323847 : ℝ)) < 1 / (16 * Real.pi) ∧
      1 / (16 * Real.pi) < 1 / (16 * (3.14159265358979323846 : ℝ)) := by
  have hπ : (0 : ℝ) < 16 * Real.pi := by positivity
  have hlo : (0 : ℝ) < 16 * (3.14159265358979323847 : ℝ) := by positivity
  have hhi : (0 : ℝ) < 16 * (3.14159265358979323846 : ℝ) := by positivity
  refine ⟨(one_div_lt_one_div hlo hπ).mpr ?_, (one_div_lt_one_div hπ hhi).mpr ?_⟩
  · linarith [Real.pi_lt_d20]
  · linarith [Real.pi_gt_d20]

/-- The printed seventeen digits of the loop factor sit within `1e-17` of the exact
`1 / (16 * pi)`: a rational bracket around the *reported* decimal, proved from the
twenty-digit bounds above. The digits are the companion's float64 rounding
(`V126 ladder.loop_factor`); the bracket is the kernel's. -/
theorem loop_factor_rounded :
    (19894367886486918 : ℝ) / 10 ^ 18 - 1 / 10 ^ 17 < 1 / (16 * Real.pi) ∧
      1 / (16 * Real.pi) <
        (19894367886486918 : ℝ) / 10 ^ 18 + 1 / 10 ^ 17 := by
  have h₁ := (loop_factor_pi_bracket_d20).1
  have h₂ := (loop_factor_pi_bracket_d20).2
  refine ⟨?_, ?_⟩
  · have h3 : (19894367886486918 : ℝ) / 10 ^ 18 - 1 / 10 ^ 17 <
      1 / (16 * (3.14159265358979323847 : ℝ)) := by norm_num
    linarith
  · have h4 : 1 / (16 * (3.14159265358979323846 : ℝ)) <
      (19894367886486918 : ℝ) / 10 ^ 18 + 1 / 10 ^ 17 := by norm_num
    linarith

/-- The echo pinned by a genuine computation: the exact rational
`scanClosestRational` — guard P2's book, the continued fraction the companion
prints with its printed error, pinned to its book by `CL10/Scan.lean` — sits
within `1/10^11` of the exact loop factor. The two books are unfolded to their
exact rationals by `norm_num` and composed with the kernel bracket of
`loop_factor_rounded`: no compiled evaluator is needed for this one. -/
theorem echo_pinned_to_target :
    (18634 / 936647 : ℝ) - 1 / (16 * Real.pi) < 1 / 10 ^ 11 ∧
      1 / (16 * Real.pi) - (18634 / 936647 : ℝ) < 1 / 10 ^ 11 := by
  have hd1 : (18634 / 936647 : ℝ) - targetDecimal < 24 / 10 ^ 13 := by
    norm_num [targetDecimal]
  have hd2 : targetDecimal - (18634 / 936647 : ℝ) < 24 / 10 ^ 13 := by
    norm_num [targetDecimal]
  obtain ⟨hlo, hhi⟩ := loop_factor_rounded
  refine ⟨?_, ?_⟩
  · linarith
  · linarith

/-- The same pinning in the relative form the scan's verdict uses: the echo is
the one book of the landing table within a billionth of the exact target, now
as a computation on `Real.pi` — the coarse bracket `loop_factor_pi_bracket`
turns the absolute pinning above into the relative one. -/
theorem echo_relative_within_a_billionth :
    |(18634 : ℝ) / 936647 - 1 / (16 * Real.pi)| < 1 / (16 * Real.pi) / 10 ^ 9 := by
  obtain ⟨h1, h2⟩ := echo_pinned_to_target
  have hlt : |(18634 : ℝ) / 936647 - 1 / (16 * Real.pi)| < 1 / 10 ^ 11 :=
    abs_lt.mpr ⟨by linarith, h1⟩
  refine lt_trans hlt ?_
  have hb := (loop_factor_pi_bracket).1
  have hnorm : (1 : ℝ) / 10 ^ 11 < 1 / 64 / 10 ^ 9 := by norm_num
  refine lt_trans hnorm ?_
  exact (div_lt_div_iff_of_pos_right (by positivity : (0 : ℝ) < (10 : ℝ) ^ 9)).mpr hb

/-- The loop target against the two completion multiplicities: the printed target
exceeds `3^10 / 10!` and `S_10 / 10!` by more than `3/1000` each — the margin in
which the ratios `0.82` and `0.77` of Section 6.2 live, decided over the same
decimal. -/
theorem loop_factor_vs_rats :
    targetDecimal - (3 ^ 10 : Rat) / Nat.factorial 10 > 3 / 1000 ∧
      targetDecimal - (55326 : Rat) / Nat.factorial 10 > 3 / 1000 := by
  norm_num [targetDecimal]

/-- The loop factor `1 / (16 * pi)` is irrational: `pi` is (`irrational_pi`), and the
reciprocal of a nonzero rational is rational. This is *why* the sections above only
bracket the loop factor. Every weight the model books is a rational — the clock-class
weights `clockClassWeights`, the multiplicities in `loop_factor_vs_rats`, the printed
decimal `targetDecimal` — so no exact weight of the construction can **equal**
`1 / (16 * pi)`; the target is an irrational number the rational layer approximates. The
bracket is not a shortfall of the formalization, it is the right form of the fact. -/
theorem loop_factor_irrational : Irrational (1 / (16 * Real.pi)) := by
  intro h
  obtain ⟨q, hq⟩ := h
  have hp0 : (0 : ℝ) < 1 / (16 * Real.pi) := by positivity
  have hq0 : (q : ℚ) ≠ 0 := fun hqz => hp0.ne' (hqz ▸ hq).symm
  have hqpos : (0 : ℝ) < (q : ℝ) := by rw [hq]; positivity
  have h1 : (16 : ℝ) * (q : ℝ) * Real.pi = 1 := by
    rw [hq]
    field_simp
  refine absurd ⟨(1 : ℚ) / (16 * q), ?_⟩ irrational_pi
  have hkey : (1 : ℝ) / (16 * (q : ℝ)) = Real.pi := by
    rw [show (1 : ℝ) = (16 : ℝ) * (q : ℝ) * Real.pi from h1.symm]
    field_simp [hqpos.ne']
  push_cast
  exact hkey

/-- No rational equals the loop factor: whatever decimal, power of three, or ratio of
integers the companion books, its real value is unequal to `1 / (16 * pi)`. -/
theorem loop_factor_ne_rat (q : ℚ) : (q : ℝ) ≠ 1 / (16 * Real.pi) :=
  fun h => absurd ⟨q, h⟩ loop_factor_irrational

/-- The three rationals this file and `CL10.Words` set against the loop factor — the
level-3 clock weight `59049 = 3 ^ 10`, the `n = 9` deficit count `3723`, and the coarse
lower endpoint `1 / 64` — are each *unequal* to `1 / (16 * pi)`, not merely far from it. -/
theorem loop_factor_ne_booked :
    (59049 : ℝ) ≠ 1 / (16 * Real.pi) ∧ (3723 : ℝ) ≠ 1 / (16 * Real.pi)
      ∧ ((1 / 64 : ℚ) : ℝ) ≠ 1 / (16 * Real.pi) :=
  ⟨loop_factor_ne_rat 59049, loop_factor_ne_rat 3723, loop_factor_ne_rat (1 / 64)⟩

/-- The Higgs rung residue (V532, the booked decimal as an exact rational) is
no loop weight: the loop factor has no rational shadow. -/
theorem higgs_residue_is_no_loop_weight :
    ((139 / 10000 : ℚ) : ℝ) ≠ 1 / (16 * Real.pi) :=
  loop_factor_ne_rat (139 / 10000)

/-- No factorial completion of the booked word counts equals the loop target: the two
completions Section 7 prints, `3^10 / 10!` and `S_10 / 10!` with `S_10 = 55326` from the
booked word book (`Data.wordBook`, `Words.S`), differ from `1 / (16 * Real.pi)`, because
the target is irrational and these are rationals. -/
theorem factorial_completion_ne_loop_factor :
    (1 : ℝ) / (16 * Real.pi) ≠ (3 ^ 10 : ℝ) / Nat.factorial 10 ∧
      (1 : ℝ) / (16 * Real.pi) ≠ (55326 : ℝ) / Nat.factorial 10 := by
  refine ⟨fun h => loop_factor_ne_rat (59049 / (Nat.factorial 10 : ℚ)) ?_,
    fun h => loop_factor_ne_rat (55326 / (Nat.factorial 10 : ℚ)) ?_⟩
  · have hc : ((59049 / (Nat.factorial 10 : ℚ) : ℚ) : ℝ) = (3 ^ 10 : ℝ) / Nat.factorial 10 := by
      norm_cast; norm_num
    exact hc.trans h.symm
  · have hc : ((55326 / (Nat.factorial 10 : ℚ) : ℚ) : ℝ) = (55326 : ℝ) / Nat.factorial 10 := by
      norm_cast; norm_num
    exact hc.trans h.symm
