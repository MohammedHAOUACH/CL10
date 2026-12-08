/-
What the V569 landing scan answers, decided as arithmetic on books.
The scan asks whether the construction fixes the pi of the loop factor: the
answer on record is no (no free parameter). The scan is frozen at its
registration (`review/pre_registrations_root.md`, guards P1-P5 and landings
L0-L8, status `DERIVE-BOUCLE-TOMBE`); the inputs are the official single
artefacts - `LEAN/loop_weight_residuals.json` (the companion of the split,
the measured cross-check), the official V539 word books cross-checked against
the official V126 census, `LEAN/sector_letters.json` (the letter book), the
official V549 guard readings, and the `kTable` parsed from `CL10/Loop.lean`
(the house single source of truth, the same regex the scan uses). Everything
below is booked by `LEAN/export_data.py`, which re-runs every guard on the
official artefacts before emitting - the scan's own run reproduced all of
them; this module restates them as decided arithmetic, exactly the house
pattern. Decidability was tested on this toolchain first: kernel `decide`
gets stuck on `Rat` (well-founded recursion on `Nat.gcd`), so every statement
computing through `Rat` closes by the compiled evaluator (`native_decide`);
only guards on closed literals keep kernel `decide`/`norm_num`. The
pi-containing landings (the L2 family, the L0 split) have no exact rational
landing - the kernel proves no rational equals the target - they stay reported
numbers, never Lean statements, and the float64 V126/V200 digits stay in the
artefacts. No guard is the mechanism: the scan reports the open item.
-/
import CL10.Data
import Mathlib

namespace CL10.Scan

/-! ## The hand-written layer over Q(sqrt 2), mirroring the GIZ idiom -/

abbrev Q2 : Type := Rat × Rat

def q2Add (x y : Q2) : Q2 := (x.1 + y.1, x.2 + y.2)

def q2Mul (x y : Q2) : Q2 := (x.1 * y.1 + 2 * (x.2 * y.2), x.1 * y.2 + x.2 * y.1)

def q2Smul (n : Rat) (x : Q2) : Q2 := q2Mul (n, 0) x

/-- The exact cos sums of the scan's L3: the certified `kTable` classes
against the eight booked values of cos(2 pi k m / 8). -/
def cosSum (m : Nat) : Q2 :=
  (scanKtable.map (fun p => q2Smul (p.snd : Rat) (scanCos8Table.getD (p.fst.natAbs * m % 8) (0, 0)))).foldl q2Add (0, 0)

def scanRatSum (xs : List Rat) : Rat := xs.foldl Rat.add 0

/-- The exact resonance cross terms: the pairs of certified classes sharing
a DFT bin (sum `0` mod the `2^15` window). -/
def scanCrossList : List Rat :=
  ((scanKtable ×ˢ scanKtable).filter (fun p => (p.1.fst < p.2.fst) && ((p.1.fst + p.2.fst) % 32768 == 0))).map (fun p => (p.1.snd : Rat) * (p.2.snd : Rat) / 3486784401)

/-- The survivor count per letter over the booked letter rows. -/
def countNonZero (rows : List (List (Int × Int))) : List Nat :=
  rows.map (fun L => L.foldl (fun acc p => if p = (0, 0) then acc else acc + 1) 0)

/-! ## The guards, decided on the books -/

/-- The exact Parseval mean square of the certified weight, computed from the
`kTable` book: `1/2` the sum of the squared class fractions plus the exact
resonance cross terms (guard P1, frozen at the V569 registration - the
exporter asserts this exact value against the companion's measured
`mean_square` (`0.020175513140366336`) to `1e-15` before booking; the table
read is the table measured). -/
theorem parsevalGridExact :
    scanParsevalGrid =
      (1 / 2) * scanRatSum (scanKtable.map (fun p => ((p.snd : Rat) / 59049) * ((p.snd : Rat) / 59049)))
        + scanRatSum scanCrossList := by
  native_decide

/-- Guard book L3, the eta_0 window (every weight): the exact cos sum is
`59049`, the whole word count - the window that contains everything. -/
theorem clockEta0Exact : cosSum 0 = (59049, 0) := by native_decide

/-- Guard book L3, the pi/4 window: the exact cos sum is `237` (the
multiplicatively-`4` classes contribute `-`, the `0 mod 8` classes `+`, the
rest vanish) - a rational landing on the target. -/
theorem clockPi4Exact : cosSum 1 = (237, 0) := by native_decide

/-- Guard book L3, the pi/2 window: the exact cos sum is `1` - a rational
landing on the target. -/
theorem clockPi2Exact : cosSum 2 = (1, 0) := by native_decide

/-- Guard P2 (frozen at the registration, « reproduce the printed number,
do not re-invent it »): the continued-fraction echo at denominator `10^6` is
the companion's recorded `18634/936647` (the exporter reproduces it and the
printed error `2.3762276868399823e-12` from the official artefact, to `1e-15`,
before booking). An echo is not a measure. -/
theorem closestRationalGuard : scanClosestRational = 18634 / 936647 := by
  native_decide

/-- Guard P3 (frozen at the registration): the booked `wordBook` rows 10, 11,
12 equal the booked counts - `S_10 = 55326`, the official V126 census survivor
count at `n = 10` (cross-checked there, and asserted by the exporter against
both official artefacts before booking). Kernel `decide`, no `Rat` in sight. -/
theorem wordGuardP3 :
    wordBook.getD 9 (0, 0, 0) = (10, 59049, 55326) ∧
    wordBook.getD 10 (0, 0, 0) = (11, 177147, 169182) ∧
    wordBook.getD 11 (0, 0, 0) = (12, 531441, 419997) := by
  decide

/-- Guard P4 (frozen at the registration, strict inequality - the number
stays a declared input): no exact landing on the certified data equals the
target. The kernel proves more - no rational does
(`CL10.Loop.loop_target_not_rational`); the scan reports the open item, it is
not the mechanism. -/
theorem noExactLandingEqualsTarget : ∀ r ∈ scanExactBook, r ≠ scanTarget := by
  native_decide

/-- Guard P5 / L7 on the counts (the letter book, recounted by the exporter
from the official artefact before booking): `32` non-zero Gaussian-integer
projections of the 1024 monomials per letter, rate `1/32`. The weighted mean
is rate times flat average and the flat average vanishes exactly
(`CL10.Loop.haar_classSum_vanishes`, cited, not reproved), so the weighted
average is zero for every weight and the clock landing on the target is an
echo, not a measure. -/
theorem survivalRatesGuardP5 :
    scanSurvivalCounts = [32, 32, 32] ∧
    scanSurvivalCounts.map (fun n => (n : Rat) / 1024) = [1/32, 1/32, 1/32] := by
  simp only [scanSurvivalCounts]; norm_num

/-- Guard P4 on the factorial-completion books (guard readings frozen at the
V549 registration, asserted by the exporter against the official artefact
before booking): `a_10 = 5556`, `b_10 = 5512`, `g_10 = 6`, `s_10 = 11064`.
Kernel `decide` on the booked `Nat` list. -/
theorem burnsideGuardP4 : scanGuardV549 = [5556, 5512, 6, 11064] := by
  decide

/-- The two factorial completions, decided unequal to the target on the books
(guard P4 on books): `59049/3628800` and `S_10/3628800 = 55326/3628800`. -/
theorem completionsNeTarget :
    (59049 / 3628800 : Rat) ≠ scanTarget ∧ (55326 / 3628800 : Rat) ≠ scanTarget := by
  simp only [scanTarget]; norm_num

/-- Guard P5 (frozen at the registration: the landing table equals the frozen
list, no post-hoc addition), decided on the book against the frozen list. -/
theorem guardP5TableComplete :
    scanExactBook =
      [1 / 59049, 8 / 195625, 79 / 19683, 9221 / 604800, 729 / 44800,
       18634 / 936647, 46893275 / 2324522934, 46898443 / 2324522934,
       1 / 32, 1] := by
  native_decide

/-- The scan's verdict on the books, as decided arithmetic: the only entry of
the frozen landing table within relative `1e-9` of the target is the
continued-fraction echo (guard P2), and guard P4's strict inequality stands
for every other exact landing - the answer to the open item, not a mechanism. -/
theorem scanVerdictLanding :
    |scanClosestRational - scanTarget| < scanTarget / 1000000000 ∧
    ∀ r ∈ scanExactBook, r ≠ scanClosestRational → |r - scanTarget| ≥ scanTarget / 1000000000 := by
  native_decide

/-- Guard P1 restated on the books (frozen at the V569 registration, tolerance
`1 / 10 ^ 15` absolute): the exact Parseval read table and the companion's measured
`mean_square` it reproduces are that close - what the exporter asserts against the official
artefact before booking, here decided on the books. Kernel `norm_num` (the `Rat` extensions;
`decide` stalls on `Rat.normalize`, the house boundary). -/
theorem parsevalGuardMatchesTheReadTable :
    |scanParsevalGrid - scanParsevalGuard| < 1 / 10 ^ 15 := by
  norm_num [scanParsevalGrid, scanParsevalGuard]

/-- Guard P2's printed error restated on the books (frozen at the registration, tolerance
`1 / 10 ^ 15`): the echo's exact error against the target is the booked printed error the
exporter asserts before booking - the same reading, decided here. Kernel `norm_num`. -/
theorem echoErrorGuardMatchesThePrintedError :
    |(scanClosestRational - scanTarget) - scanClosestError| < 1 / 10 ^ 15 := by
  norm_num [scanClosestRational, scanTarget, scanClosestError]

/-- The Parseval gap is the cross terms: `scanParsevalTorus` books the continuous-torus mean
square (the diagonal halves alone) and its own doc-comment says the gap to the grid mean
square is exactly the sum of the resonance cross terms - decided here on the booked class
table and its booked resonant pairs. Compiled `native_decide`, the `Rat`-list boundary the
house rule names. -/
theorem parsevalGapIsTheCrossTerms :
    scanParsevalGrid - scanParsevalTorus = scanRatSum scanCrossList := by
  native_decide

/-- The book-to-coordinate coercion of the hand-written `Q(sqrt 2)` layer
(`noncomputable` through `Real.sqrt`, the house `GIZ` idiom's boundary). -/
noncomputable def q2ToReal (x : Q2) : ℝ := (x.1 : ℝ) + (x.2 : ℝ) * Real.sqrt 2

/-- The eight booked values of `CL10.Data.scanCos8Table` read through `q2ToReal`,
against cos(2 pi k / 8) for `k < 8` — exactly the table the exporter asserts to float
before booking, decided here on the exact `Q(sqrt 2)` coordinates and the closed-form
angles (`Real.cos_pi_div_four`, `cos_pi_div_two`, `cos_pi`, `cos_add`); ordinary tactics
on `Rat` casts and the closed numerals, the house boundary the module header names. -/
theorem cos8TableIsExact : ∀ k < (8 : ℕ),
    q2ToReal (scanCos8Table.getD k (0, 0)) = Real.cos (2 * Real.pi * (k : ℝ) / 8) := by
  intro k hk
  interval_cases k
  all_goals unfold q2ToReal scanCos8Table; push_cast
  · rw [show (2 : ℝ) * Real.pi * (0 : ℝ) / 8 = 0 by ring, Real.cos_zero]; norm_num
  · rw [show (2 : ℝ) * Real.pi * (1 : ℝ) / 8 = Real.pi / 4 by ring, Real.cos_pi_div_four];
    norm_num; ring
  · rw [show (2 : ℝ) * Real.pi * (2 : ℝ) / 8 = Real.pi / 2 by ring, Real.cos_pi_div_two]; norm_num
  · rw [show (2 : ℝ) * Real.pi * (3 : ℝ) / 8 = Real.pi - Real.pi / 4 by ring,
      Real.cos_pi_sub, Real.cos_pi_div_four]; norm_num; ring
  · rw [show (2 : ℝ) * Real.pi * (4 : ℝ) / 8 = Real.pi by ring, Real.cos_pi]; norm_num
  · rw [show (2 : ℝ) * Real.pi * (5 : ℝ) / 8 = Real.pi + Real.pi / 4 by ring,
      Real.cos_add, Real.cos_pi, Real.sin_pi, Real.cos_pi_div_four, Real.sin_pi_div_four];
    norm_num; ring
  · rw [show (2 : ℝ) * Real.pi * (6 : ℝ) / 8 = Real.pi + Real.pi / 2 by ring,
      Real.cos_add, Real.cos_pi, Real.sin_pi, Real.cos_pi_div_two, Real.sin_pi_div_two]; norm_num
  · rw [show (2 : ℝ) * Real.pi * (7 : ℝ) / 8 = 2 * Real.pi - Real.pi / 4 by ring,
      Real.cos_two_pi_sub, Real.cos_pi_div_four]; norm_num; ring

end CL10.Scan
