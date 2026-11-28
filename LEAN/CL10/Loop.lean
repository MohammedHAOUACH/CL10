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
