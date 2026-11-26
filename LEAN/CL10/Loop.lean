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
-/
import Mathlib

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
