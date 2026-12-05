/-
What the paper prints as laws of nature, decided as arithmetic.

The earlier layers certify the exact-identity world: bookkeeping, anomalies,
the `5/3`, the link algebra, the census, the admissibility of units. They
never state the *phenomenological* laws the consolidated paper prints — the
relic law `Ω h² = C_FI · λ_B²`, the seesaw rung law `2·10 - 3 = 17`, the
value identity `m_ν = m_B²/M_A`, the exclusion of the thermal branch, the
invisibility of the carrier, the odd-grade parity of the Majorana operator.
This module states those laws as *decided arithmetic on literals*.

Every literal is an exported booked reading: `LEAN/export_data.py` reads the
archived result JSONs of V197 (`v197_rung_arithmetic`: the mass ladder), V54
(`v54_dm_wimp`: the observed `Ω h²`), V193 (`v193_freeze_in`: the relic
coefficient, the portal solution, the two branches, the LZ ceiling), V147
(`v147_relic_from_bond`: the bond-candidate relic scan), V136
(`v136_majorana_word`: the Majorana operator and the word spans) and V195
(`v195_cell_redefinition`: the ladder neutrino mass in eV), and books them in
`CL10/Data.lean` as the exact rationals the artefacts are written with.

Laws whose input is a float are stated as *rational brackets*, never as float
claims: an equality the artefact only reaches at float precision becomes a
two-sided rational inequality around the booked decimals, with the bracket
width stated in the theorem. Nothing here measures anything new; it decides
which arithmetic statements the booked readings do and do not support.
-/
import CL10.Data
import Mathlib

namespace CL10.Law

/-! ## 1. The mass ladder: rungs and the quadratic seesaw -/

/-- The rung law `2·10 - 3 = 17`: the top rung of the certified ladder
(V197, `data.ladder_rows`) is twice the dark-matter rung minus the seesaw
rung, read off the booked rung list positionally. -/
theorem rung_law :
    ladderRungs.getD 3 0 = 2 * ladderRungs.getD 2 0 - ladderRungs.getD 1 0 := by
  decide

/-- The booked rungs `0 < 3 < 10 < 17` are strictly increasing: the ladder is
an ordering of scales, not a labelling. -/
theorem rungs_strict : ladderRungs.SortedLT := by decide

/-- The seesaw value law: the booked bare entry `m_D²/M_N` is the booked
`m_B²/M_A` to better than `0.1 %` — both read off the same V197 ladder, as
the exact rationals of the booked decimals. -/
theorem seesaw_value_law :
    let nu := ladderValues.getD 3 0
    let b := ladderValues.getD 2 0
    let a := ladderValues.getD 1 0
    nu - b * b / a < nu / 1000 ∧ b * b / a - nu < nu / 1000 := by
  norm_num [ladderValues, ladderRungs]

/-- The unit-bridge law: the V197 ladder entry, converted from GeV to eV by
the exact factor `10^9`, is the V195 booked ladder mass `0.146248 eV` to
better than `10⁻¹⁶ eV` — the same reading, two artefacts, one arithmetic. -/
theorem gev_to_ev_law :
    ladderValues.getD 3 0 * 10 ^ 9 - mNuEv < 1 / 10 ^ 16 ∧
      mNuEv - ladderValues.getD 3 0 * 10 ^ 9 < 1 / 10 ^ 16 := by
  norm_num [ladderValues, mNuEv]

/-- The bare ladder entry is not the atmospheric mass: the quadratic-through-A
realisation (V195) is the mass law; the bare entry `0.146 eV` differs from the
atmospheric splitting `501/10000 eV` (the literal of `CL10.Anchor`). -/
theorem nu_bare_ne_atm : ladderValues.getD 3 0 * 10 ^ 9 ≠ 501 / 10000 := by
  norm_num [ladderValues]

/-! ## 2. The relic law and the two portal branches -/

/-- The relic law `Ω h² = C_FI · λ_B²`: the booked V193 freeze-in coefficient
times the square of the booked portal solution reproduces the booked observed
Ω h² (V54, `omega_obs = 3/25`) to within `1 %` — a bracket on booked
decimals, not a float equality. -/
theorem omega_law :
    omegaObs - cFi * lambdaFi ^ 2 < omegaObs / 100 ∧
      cFi * lambdaFi ^ 2 - omegaObs < omegaObs / 100 := by
  norm_num [omegaObs, cFi, lambdaFi]

/-- The portal solution is a coupling, not a sign: strictly positive. -/
theorem lambdaFi_positive : (0 : ℚ) < lambdaFi := by norm_num [lambdaFi]

/-- The portal solution is below the booked LZ ceiling: the freeze-in carrier
survives the direct-detection null result by twenty-three orders of
magnitude in the coupling. -/
theorem lambdaFi_below_lz_ceiling : lambdaFi < lzCeiling := by
  norm_num [lambdaFi, lzCeiling]

/-- The thermal branch overcloses: at the thermal coupling the same law would
leave an `Ω h²` of about `1.7 × 10⁸` (V193, `named_points.lambda_thermal`),
over the observed value by the booked factor — the `λ_B ≈ 0.31` branch is
excluded by the relic reading alone. -/
theorem thermal_branch_overcloses : omegaObs < omegaFo := by
  norm_num [omegaObs, omegaFo]

/-- The freeze-in carrier is invisible where the thermal carrier is not: the
thermal-branch cross-section exceeds the freeze-in one by more than `10²⁰`
(V193, `sigma_SI_at_fi_cm2` against `sigma_SI_at_to_cm2`). -/
theorem fi_invisible_vs_thermal : (10 : ℚ) ^ 20 < sigmaThermal / sigmaFi := by
  norm_num [sigmaThermal, sigmaFi]

/-! ## 3. The bond-candidate relic scan is empty in the observed band -/

/-- The booked scan has exactly fifteen candidates (V147, `data.candidates`,
whose own verdict books `n_hits = 0`). -/
theorem relic_band_card : relicOmegaBand.length = 15 := by decide

/-- None of the fifteen booked bond candidates reproduces the observed relic
density: no reading lies in `[0.1195, 0.1205]` — the closed enumeration of
the booked decimals, decided by the compiled evaluator rather than the
kernel, the one compiled site of this layer. -/
theorem relic_band_empty :
    ∀ x ∈ relicOmegaBand, ¬ (1195 / 10000 ≤ x ∧ x ≤ 1205 / 10000) := by
  native_decide

/-! ## 4. The Majorana operator and the odd-grade parity of the link algebra -/

/-- The booked Majorana operator (V136, `data.majorana.grade = 5`) sits at an
odd grade: a mass term of the link algebra is odd, like the vector 10 it is
built from — not a claim about physics, a decided parity of the booked word. -/
theorem majorana_grade_odd : majoranaGrade % 2 = 1 := by decide

/-- Its weight space is one-dimensional: the operator is essentially unique
once the grade is fixed (V136, `weight_space_dim = 1`). -/
theorem majorana_weight_space_one : majoranaDim = 1 := by decide

/-- The odd-grade content of the six booked spans (V136, `data.word.odd_Sk`)
is zero throughout, with one entry per span dim: the link algebra's increasing
spans carry no odd grade at all. -/
theorem span_odd_content_zero :
    spanOddContent = [0, 0, 0, 0, 0, 0] ∧ spanOddContent.length = spanDims.length := by
  decide

/-- The same emptiness positionally: every booked span, read one by one, has
odd content `0`. -/
theorem link_span_carries_no_odd_grade :
    ∀ i < spanOddContent.length, spanOddContent.getD i 1 = 0 := by
  decide

/-- The Majorana operator does not normalise to the Higgs-10 norm: the booked
squared norm `20` (V136, `norm2`, integral to the booked precision) is not
`4²`, the square of the `4` the two-insertion Higgs-10 test would need. -/
theorem higgs10_norm_mismatch : (majoranaNormSq : ℚ) ≠ (4 : ℚ) ^ 2 := by
  norm_num [majoranaNormSq]

/-- The booked two-insertion residual norm (V136, `4.472135954999586`) squares
to the booked `20` to better than `10⁻¹³` — it *is* `2√5` up to the float
slop of the artefact's own `sqrt` (`5.9 × 10⁻¹⁴` on the booked decimal),
stated as a rational bracket. -/
theorem higgs10_residual_squared :
    higgs10Residual ^ 2 - 20 < 1 / 10 ^ 13 ∧ 20 - higgs10Residual ^ 2 < 1 / 10 ^ 13 := by
  norm_num [higgs10Residual]

/-- The vector 10 grades are all odd: every booked grade of the vector 10
(V136, `grades_vector10 = [1, 3, 5, 7, 9]`) is odd — the parity the Majorana
grade inherits. -/
theorem vector10_grades_all_odd : vector10Grades.all (· % 2 = 1) = true := by
  decide

/-! ## 5. The phenomenological readings closed on their books -/

/-- The datum is exactly the declared decimal: `massDatum` is `313/295` read as
an exact string from `v564_splitting_rationnel.json` (`ratio_exact`, the
`125.20/118.00` datum). The certified float64 `datumDyadic` — the
`Fraction strict` of that artefact's own E1 check, denominator `2^51` — is a
rounding of it, never the datum itself: equal as float64, distinct as rationals,
the gap below `10⁻¹⁵`. -/
theorem mass_datum_ne_float :
    massDatum = 313 / 295 ∧ datumDyadic ≠ massDatum
      ∧ |datumDyadic - massDatum| < 1 / 10 ^ 15 := by
  norm_num [massDatum, datumDyadic]

/-- The implemented clock is not the value that would reproduce the datum at
the exponent `3/4`: `clockBooked` is the `1/5` branch of `cl10/config.yaml`,
`clockReproducer` the 50-digit `(313/295)^(-4/3)` of the E2 check record of
`v564_splitting_rationnel.json`. -/
theorem clock_ne_reproducer : clockBooked ≠ clockReproducer := by
  norm_num [clockBooked, clockReproducer]

/-- The contact is inside one sigma of the resolved window: `sigmaContact`
(`ecart_sigma_exact` of `v564_splitting_rationnel.json`, the reading that rounds
to the `0.17359` of `v541_horloge_splitting.json`'s `data.t1.ecart_sigma`) is
below `1`. The archived reserve says *correlation certified, not a derivation*,
and this theorem keeps that wording: a bracket on booked readings. -/
theorem contact_under_one_sigma : sigmaContact < 1 := by
  norm_num [sigmaContact]

/-- No named candidate form reproduces the datum: the best of the nine booked
readings of `ecarts_candidats_rel` of `v564_splitting_rationnel.json`
(`1+3/16pi+3/(16pi)^2`) is a strictly positive relative deviation. -/
theorem named_forms_miss : namedFormBest > 0 := by
  norm_num [namedFormBest]

/-- No candidate of the `6510`-candidate census reproduces the datum: the best
relative deviation, `ratio_dev_vs_313_295` of the `mass_ratio` block of
`LEAN/bz_residuals.json`, is strictly positive. The census as a set stays the
companion's; this is the single point its book pins. -/
theorem census_covers_miss : censusBest > 0 := by norm_num [censusBest]

/-! ## 6. The readings decided on their books -/

/-- The datum written as its own decimal quotient: the paper's `125.20/118.00`
divides exactly to the booked datum (`massDatum`, the `ratio_exact` string of
`v564_splitting_rationnel.json`) — exact rational arithmetic on the two booked
decimals, no float. -/
theorem datum_decimal_quotient : (12520 / 100) / (11800 / 100) = massDatum := by
  norm_num [massDatum]

/-- The plateau-width consign `1/0,0844` (the plateau width) of the
`consignes_structure_non_jugees` block of `v564_splitting_rationnel.json`: its
label is the exact rational `2500/211` (`0,0844` is `211/2500`) and the booked
reading is within `10⁻¹⁵` of it — a bracket on the booked decimal, never a
float equality; the exporter asserts the rounding before booking. -/
theorem consign_plateau_width :
    |consignPlateauWidth - 2500 / 211| < 1 / 10 ^ 15 := by
  norm_num [consignPlateauWidth]

/-- The `12/11,3125` consign (the order on the raw V559 slope) of the same
block: the label is exact (`11.3125` is `181/16`, so the quotient is `192/181`)
and the booked decimal is within `10⁻¹⁵` of it. -/
theorem consign_brute_slope :
    |consignBruteSlope - 192 / 181| < 1 / 10 ^ 15 := by
  norm_num [consignBruteSlope]

/-- The `100/45` consign (edges on the planes) of the same block: label `20/9`,
booked decimal within `10⁻¹⁴` of it. -/
theorem consign_edges_plans :
    |consignEdgesPlans - 20 / 9| < 1 / 10 ^ 14 := by
  norm_num [consignEdgesPlans]

/-- The `20/45` consign (actives on the planes) of the same block: label `4/9`,
booked decimal within `10⁻¹⁴` of it. -/
theorem consign_active_plans :
    |consignActivePlans - 4 / 9| < 1 / 10 ^ 14 := by
  norm_num [consignActivePlans]

/-- The exponent `3/4` closes on the booked decimals: the clock that would
reproduce the datum (`clockReproducer`, the 50-digit E2 record) cubed times the
datum to the fourth is `1` within `10⁻²⁶` — the `c³ · m⁴ = 1` the paper prints,
decided on the two books it is read from. -/
theorem exponent_three_four_closes :
    |clockReproducer ^ 3 * massDatum ^ 4 - 1| < 1 / 10 ^ 26 := by
  norm_num [clockReproducer, massDatum]

/-- V564 and V541 round to the same five-digit sigma: the contact reading
(`sigmaContact`, `ecart_sigma_exact`) and the archived window reading
(`sigmaV541Book`, `data.t1.ecart_sigma` of `v541_horloge_splitting.json`) are
both within half a unit of the `0.17359` either artefact prints — the replay is
the two books agreeing at the printed digits, nothing else. -/
theorem sigma_replay_same_five_digits :
    |sigmaContact - 17359 / 100000| < 1 / 200000 ∧
      |sigmaV541Book - 17359 / 100000| < 1 / 200000 := by
  norm_num [sigmaContact, sigmaV541Book]

/-- The census arithmetic agrees with its book: the booked best deviation
(`censusBest`) is the relative gap between the booked census ratio
(`bestRatioBook`) and the datum — the ratio sits *below* the datum, and the
book reports the gap as the positive deviation the paper prints — within
`10⁻¹⁵`; the float slop of the two readings stays in the exporter. -/
theorem census_arithmetic_agrees :
    |censusBest - (massDatum - bestRatioBook) / massDatum| < 1 / 10 ^ 15 := by
  norm_num [censusBest, bestRatioBook, massDatum]

/-- The printed roundings are the roundings of the books: the census best prints
`0.00039` and the named-form best `0.000138` (`namedFormBest`), each bracketed
around its printed digits — the paper's numbers, decided against the readings
they are read from. -/
theorem printed_roundings_match_books :
    censusBest < 395 / 100000 ∧ censusBest > 385 / 100000 ∧
      namedFormBest < 145 / 1000000 ∧ namedFormBest > 135 / 1000000 := by
  norm_num [censusBest, namedFormBest]

/-- The nine-row named-form table sits above a ten-thousandth: every booked
reading of `ecarts_candidats_rel` (V564, in the artefact's JSON order) is `> 1/10000`
— the closed enumeration of the booked decimals, decided by the compiled
evaluator rather than the kernel, as the relic scan above. -/
theorem named_forms_all_above_a_millionth : ∀ x ∈ namedReadings, x > 1 / 10000 := by
  native_decide

/-- Of the three booked top window hits of `v565_quotients_lectures.json`
(`hits_top3`, the third column of each row) none reproduces the datum — the
closed enumeration of the three books, decided by the compiled evaluator. The
`8` hits the artefact books stay the existing `quotient_hits_eight`. -/
theorem window_hits_none_reproduces :
    ∀ x ∈ windowHitsTop3, x ≠ massDatum := by
  native_decide

/-- The closest of those three booked hits sits above the datum, the gap bracketed
between `18/10^6` and `19/10^6` — the printed closest hit (`1.061035…` against
`313/295`), decided on the booked decimals; the exporter asserts that row `0` is
the closest before booking it. -/
theorem closest_window_hit_above_the_datum :
    windowHitsTop3.getD 0 0 - massDatum > 18 / 10 ^ 6 ∧
      windowHitsTop3.getD 0 0 - massDatum < 19 / 10 ^ 6 := by
  norm_num [windowHitsTop3, massDatum]

/-- The slot census decided: filtering the twelve booked masses (exact eV
integers, `V532`) through the booked slot bounds reproduces the booked member
list — exactly one mass, the Higgs. -/
theorem rung10_slot_membership_decided :
    (rungRulerEeV.filter (fun p => rungSlotBoundsEeV.getD 0 0 ≤ p.snd ∧
      p.snd ≤ rungSlotBoundsEeV.getD 1 0)).map Prod.fst = rungSlotMembers := by
  decide

/-- The Higgs rung residue is the unique smallest of the twelve booked
residues (`V532`, scaled by 10⁴): the ruler resolves exactly one mass. -/
theorem higgs_residue_unique_minimum :
    (rungResiduesScaled.filter (fun p => p.fst ≠ "m_H")).all
      (fun p => 139 < Int.natAbs p.snd) = true := by
  decide

/-- The slot's Higgs-to-carrier ratio is the declared mass datum itself:
`125.2 / 118.0 = 313/295 = Data.massDatum`, exact. -/
theorem rung10_higgs_over_carrier_is_the_datum :
    ((125200000000 : ℚ) / 118000000000) = massDatum := by
  norm_num [massDatum]

end CL10.Law
