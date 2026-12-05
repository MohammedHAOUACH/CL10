/-
What the gravity pass decides on its official artefacts - V129, V208 and V101 -
as arithmetic on the books.
-/
import CL10.Data
import Mathlib

namespace CL10.Gravity

/-- The closed form of `ln 45` behind the booked reading `data.entanglement.ln45`
of `v129_gauged_layer_gap.json` (the reading V208 cross-checks as
`data.newton.bond_entropy_ln45_from_V129`), split as `2 ln 3 + ln 5`. -/
theorem log45_closed_form : Real.log 45 = 2 * Real.log 3 + Real.log 5 := by
  have h45 : (45 : ℝ) = 9 * 5 := by norm_num
  rw [h45, Real.log_mul (by norm_num) (by norm_num)]
  rw [show (9 : ℝ) = (3 : ℝ) ^ 2 by norm_num, Real.log_pow]
  norm_num

/-- The closed form `ln 90 = ln 2 + ln 45` behind V129's booked
`data.entanglement.ln_pair_bound`. -/
theorem log90_closed_form : Real.log 90 = Real.log 2 + Real.log 45 := by
  rw [show (90 : ℝ) = 2 * 45 by norm_num, Real.log_mul (by norm_num) (by norm_num)]

private theorem pin45_lower : (3.8066624893 : ℝ) < Real.log 45 := by
  rw [log45_closed_form]; linarith [Real.log_three_gt_d9, Real.log_five_gt_d9]
private theorem pin45_upper : Real.log 45 < (3.8066624902 : ℝ) := by
  rw [log45_closed_form]; linarith [Real.log_three_lt_d9, Real.log_five_lt_d9]
private theorem pinpi_lower : (3.14159265358979323846 : ℝ) < Real.pi := by
  linarith [Real.pi_gt_d20]
private theorem pinpi_upper : Real.pi < (3.14159265358979323847 : ℝ) := by
  linarith [Real.pi_lt_d20]
private theorem hlog45_pos : (0 : ℝ) < Real.log 45 := by linarith [pin45_lower]

/-- The bracket of the book `CL10.Data.gravityLn45` around `ln 45`: the booked
`data.entanglement.ln45` of `v129_gauged_layer_gap.json`, the reading V208
cross-checks in its own file; tolerance `1/10^9`. -/
theorem bracket_bond_entropy : |(gravityLn45 : ℝ) - Real.log 45| < 1 / 10 ^ 9 := by
  have hb : (gravityLn45 : ℝ) = 3.8066624897703196 := by norm_num [gravityLn45]
  rw [hb, abs_lt]; constructor <;> linarith [pin45_lower, pin45_upper]

/-- The bracket of the book `CL10.Data.gravityLn90Bound` around `ln 90`: V129's
booked `data.entanglement.ln_pair_bound`, closed through the two closed forms
and the nine-digit pins of 2, 3 and 5; tolerance `1/10^8`. -/
theorem bracket_pair_bound : |(gravityLn90Bound : ℝ) - Real.log 90| < 1 / 10 ^ 8 := by
  have hb : (gravityLn90Bound : ℝ) = 4.499809670330265 := by norm_num [gravityLn90Bound]
  have h2 : (0.6931471803 : ℝ) < Real.log 2 ∧ Real.log 2 < (0.6931471808 : ℝ) :=
    ⟨Real.log_two_gt_d9, Real.log_two_lt_d9⟩
  rw [hb, log90_closed_form, log45_closed_form, abs_lt]
  constructor <;> linarith [h2, Real.log_three_gt_d9, Real.log_three_lt_d9,
    Real.log_five_gt_d9, Real.log_five_lt_d9]

/-- The bracket of the book `CL10.Data.gravityNewtonG` around `1/(4 ln 45)`:
V208's booked `data.newton.G_in_cell_units_1_over_4ln45`; tolerance `1/10^10`. -/
theorem bracket_newton : |((1 : ℝ) / (4 * Real.log 45) - gravityNewtonG)| < 1 / 10 ^ 10 := by
  have hb : (gravityNewtonG : ℝ) = 0.06567432775346577 := by norm_num [gravityNewtonG]
  have hpos : (0 : ℝ) < 4 * Real.log 45 := by positivity
  have keylo : (1 : ℝ) / (15.2266499608 : ℝ) < 1 / (4 * Real.log 45) :=
    (one_div_lt_one_div (by norm_num) hpos).mpr (by linarith [pin45_upper])
  have keyhi : 1 / (4 * Real.log 45) < (1 : ℝ) / (15.2266499572 : ℝ) :=
    (one_div_lt_one_div hpos (by norm_num)).mpr (by linarith [pin45_lower])
  rw [hb, abs_lt]; constructor <;> norm_num at keylo keyhi ⊢ <;> linarith

/-- The bracket of the book `CL10.Data.gravitySixteenPiG` around `16 pi G`:
V208's booked `data.newton.sixteen_pi_G`, chained monotone through `4 pi / ln 45`
and the twenty-digit pins of pi; tolerance `1/10^8`. -/
theorem bracket_sixteen_pi_g : |(16 * Real.pi * ((1 : ℝ) / (4 * Real.log 45)) - gravitySixteenPiG)| < 1 / 10 ^ 8 := by
  have hb : (gravitySixteenPiG : ℝ) = 3.301151769595781 := by norm_num [gravitySixteenPiG]
  have hclosed : 16 * Real.pi * ((1 : ℝ) / (4 * Real.log 45)) =
      (4 : ℝ) * Real.pi * (1 / Real.log 45) := by field_simp; norm_num
  have pin_low : (4 : ℝ) * (3.14159265358979323840 : ℝ) < (4 : ℝ) * Real.pi := by linarith [pinpi_lower]
  have pin_up : (4 : ℝ) * Real.pi < (4 : ℝ) * (3.14159265358979323847 : ℝ) := by linarith [pinpi_upper]
  have cp_lo : (0 : ℝ) < 1 / (3.8066624902 : ℝ) := by positivity
  have cp_up : (0 : ℝ) < 1 / (3.8066624893 : ℝ) := by positivity
  have pinpi : (0 : ℝ) < (4 : ℝ) * Real.pi := by positivity
  have od_lo : (1 : ℝ) / (3.8066624902 : ℝ) < 1 / Real.log 45 :=
    (one_div_lt_one_div (by norm_num) hlog45_pos).mpr (by linarith [pin45_upper])
  have od_up : 1 / Real.log 45 < (1 : ℝ) / (3.8066624893 : ℝ) :=
    (one_div_lt_one_div hlog45_pos (by norm_num)).mpr (by linarith [pin45_lower])
  rw [hclosed, hb, abs_lt]
  constructor
  · have h1 : (3.301151769595781 - 1 / 10 ^ 8 : ℝ) <
      (4 : ℝ) * (3.14159265358979323840 : ℝ) * (1 / (3.8066624902 : ℝ)) := by norm_num
    have h2 : (4 : ℝ) * (3.14159265358979323840 : ℝ) * (1 / (3.8066624902 : ℝ)) <
        (4 : ℝ) * Real.pi * (1 / (3.8066624902 : ℝ)) :=
      mul_lt_mul_of_pos_right pin_low cp_lo
    have h3 : (4 : ℝ) * Real.pi * (1 / (3.8066624902 : ℝ)) <
        (4 : ℝ) * Real.pi * (1 / Real.log 45) :=
      mul_lt_mul_of_pos_left od_lo pinpi
    linarith
  · have h1 : (4 : ℝ) * Real.pi * (1 / Real.log 45) <
      (4 : ℝ) * Real.pi * (1 / (3.8066624893 : ℝ)) := mul_lt_mul_of_pos_left od_up pinpi
    have h2 : (4 : ℝ) * Real.pi * (1 / (3.8066624893 : ℝ)) <
        (4 : ℝ) * (3.14159265358979323847 : ℝ) * (1 / (3.8066624893 : ℝ)) :=
      mul_lt_mul_of_pos_right pin_up cp_up
    have h3 : (4 : ℝ) * (3.14159265358979323847 : ℝ) * (1 / (3.8066624893 : ℝ)) <
        (3.301151769595781 + 1 / 10 ^ 8 : ℝ) := by norm_num
    linarith

/-- The bracket of the book `CL10.Data.gravityCellOverPlanck` around
`2 sqrt(ln 45)`: V208's booked `data.newton.cell_over_planck_2_sqrt_ln45`, the
squares taken on exact rationals; tolerance `1/10^8`. -/
theorem bracket_cell : |(2 * Real.sqrt (Real.log 45) - gravityCellOverPlanck)| < 1 / 10 ^ 8 := by
  have hb : (gravityCellOverPlanck : ℝ) = 3.9021340262837305 := by norm_num [gravityCellOverPlanck]
  have hsq_lo : (15.22664988103859712693387899663025 : ℝ) < 4 * Real.log 45 := by linarith [pin45_lower]
  have hsq_up : 4 * Real.log 45 < (15.22665003712395817828309899663025 : ℝ) := by linarith [pin45_upper]
  have sq_lo : ((3.9021340262837305 - 1 / 10 ^ 8 : ℝ))^2 < 4 * Real.log 45 := by
    rw [show ((3.9021340262837305 - 1 / 10 ^ 8 : ℝ))^2 =
      (15.22664988103859712693387899663025 : ℝ) by norm_num]; linarith
  have sq_up : 4 * Real.log 45 < ((3.9021340262837305 + 1 / 10 ^ 8 : ℝ))^2 := by
    rw [show ((3.9021340262837305 + 1 / 10 ^ 8 : ℝ))^2 =
      (15.22665003712395817828309899663025 : ℝ) by norm_num]; linarith
  have apos : (0 : ℝ) ≤ 3.9021340262837305 - 1 / 10 ^ 8 := by norm_num
  have bpos : (0 : ℝ) < 3.9021340262837305 + 1 / 10 ^ 8 := by norm_num
  have two : (2 : ℝ) * Real.sqrt (Real.log 45) = Real.sqrt (4 * Real.log 45) := by
    rw [show (4 : ℝ) * Real.log 45 = (2 : ℝ) ^ 2 * Real.log 45 by ring,
      Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ (2 : ℝ) ^ 2) (Real.log 45),
      Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ (2 : ℝ))]
  rw [hb, two, abs_lt]
  constructor
  · have h := (Real.lt_sqrt apos).mpr sq_lo
    linarith
  · have h := (Real.sqrt_lt' bpos).mpr sq_up
    linarith

/-- The bracket of the book `CL10.Data.gravityDeficitFactor` around `4 ln 45`:
V208's booked `data.newton.bekenstein_deficit_factor_4ln45`, the reading V129
books as `data.entanglement.bekenstein_deficit`; tolerance `1/10^8`. -/
theorem bracket_deficit : |4 * Real.log 45 - gravityDeficitFactor| < 1 / 10 ^ 8 := by
  have hb : (gravityDeficitFactor : ℝ) = 15.226649959081278 := by norm_num [gravityDeficitFactor]
  rw [hb, abs_lt]; constructor <;> linarith [pin45_lower, pin45_upper]

/-- The booked deficit is the reciprocal of `1/(4 ln 45)`: the exact identity
behind V208's `data.newton.bekenstein_deficit_factor_4ln45`. -/
theorem deficit_is_the_reciprocal : 1 / (1 / (4 * Real.log 45)) = 4 * Real.log 45 := by field_simp

/-- The closed form `16 pi G = 4 pi / ln 45` behind V208's booked
`data.newton.sixteen_pi_G`. -/
theorem sixteen_pi_g_closed : 16 * Real.pi * ((1 : ℝ) / (4 * Real.log 45)) = 4 * Real.pi / Real.log 45 := by field_simp; norm_num

/-- The square of `2 sqrt(ln 45)` is the booked deficit `4 ln 45`: the exact
identity behind V208's `data.newton.bekenstein_deficit_factor_4ln45`. -/
theorem cell_square_is_the_deficit : (2 * Real.sqrt (Real.log 45))^2 = 4 * Real.log 45 := by
  have h : (0 : ℝ) ≤ Real.log 45 := by linarith [pin45_lower]
  nlinarith [Real.sq_sqrt h]

/-- The product of the two booked readings is 1 to `1/10^15`: V208's
`data.newton.G_in_cell_units_1_over_4ln45` times
`data.newton.bekenstein_deficit_factor_4ln45`, on the exact rationals of their
books. -/
theorem newton_times_deficit_is_one : |(gravityDeficitFactor * gravityNewtonG - 1 : Rat)| < 1 / 10 ^ 15 := by native_decide

/-- The bond cut saturates the pair bound: V129's booked
`data.entanglement.S_mixture` against `data.entanglement.ln_pair_bound`,
agreeing to `1/10^13` on their books. -/
theorem bond_cut_saturates_pair_bound : |(gravityMixtureSaturated - gravityLn90Bound : Rat)| < 1 / 10 ^ 13 := by native_decide

/-- The cone family is the Jacobian corank on the books:
`data.implemented.covariant_velocity_space_dim` minus
`data.implemented.clifford_constraint_jacobian_rank` equals
`data.implemented.exact_cone_family_dimension`, all three of
`v208_metric_bilinear_cone.json`. -/
theorem cone_family_is_the_jacobian_corank : gravityVelocitySpaceDim - gravityJacobianRank = gravityConeFamilyDim := by decide

/-- The cone subspace is the two branches on the books: V208's
`data.cone.cone_branches_at_plus_1` plus `data.cone.cone_branches_at_minus_1`
equals `data.cone.cone_subspace_dim`. -/
theorem cone_subspace_is_the_two_branches : gravityConeBranchesPlus + gravityConeBranchesMinus = gravityConeSubspaceDim := by decide

/-- The three-site dimension is the two-site one times the adjoint on the
books: V129's `data.two_site.dim` times 45 equals `data.three_site.dim`. -/
theorem three_site_dim_is_two_site_times_adjoint : gravityTwoSiteDim * 45 = gravityThreeSiteDim := by decide

/-- The kernel dimensions cross-check across the two files: V129's
`data.channels.dim_ker_predicted` equals V101's `data.gram_rank`
(`v101_bond_current_ground_state.json`). -/
theorem kernel_dimension_cross_check : gravityDimKerPredicted = gravityGramRank := by decide

/-! ## The gravité ledger (V471–V483; consolidated paper Section 9.5)

The thirteen-experiment gravité series booked what the search for a
dynamical spin-2 carrier found on this crystal; the theorems below close
the arithmetic of the exact integers those artefacts print (the books
are read from the archived JSONs by `export_data.py`). The content of
the ledger is a CERTIFIED ACCOUNT: the positive kinematics (the metric
module, the frame stabiliser) and the booked absences (no carrier
instance, no contact, no band) are integers of the artefacts, and their
identities are kernel arithmetic. -/

/-- The causal-frame stabiliser inside the 45 splits as the Lorentz
block plus the six-planes block, and the gauge coset is the complement:
V211's books `plane_stabiliser_dim = 21`, `lorentz_block_dim = 6`,
`spin6_block_dim = 15`, `coset_dim = 24`, `killing_rank = 45`
(`THE GRAVITATIONAL AND GAUGE STRUCTURES ARE THE STABILISER OF THE
CAUSAL FRAME INSIDE THE 45`). -/
theorem grav_stabiliser_partition :
    gravityStabDim = gravityLorentzDim + gravitySpin6Dim ∧
      gravityKillingRank - gravityStabDim = gravityCosetDim := by
  decide

/-- The five-word census of the mu-5 module closes two ways on the
books: the histogram `m_star` of V474 partitions the `1110` closed
words as `1090 + 20`, and the named-generator grid of length at most 3
on the ten generators counts `10 + 100 + 1000` words
(`v474_gravite_mots_cinq.json`, `data.mots.grille`). -/
theorem grav_mots_cinq_census :
    gravityMotsTraceless + gravityMotsZeta = gravityMotsCinq ∧
      10 + 100 + 1000 = gravityMotsCinq := by
  decide

/-- The carrier register is EMPTY: V472's booked `data.registre_g3.instances`
is `0` — no spin-3/2 or spin-2 instance was registered by any of the
probed module channels (`PORTEUR-GRAVITE-INTROUVABLE`). -/
theorem grav_porteur_registre_zero : gravityPorteurInstances = 0 := by
  decide

/-- The non-abelian-flux crossing ledger: V483 books `3` total crossings
of the flux defect lines and `5` pinned gapless points; `3 + 5 = 8` is
the count closure of the booked pair (`DEFAUT-FLUX-CONSIGNE`). -/
theorem grav_flux_crossings : gravityFluxCrossings + gravityFluxPin = 8 := by
  decide

/-- The six-dimensional bond module of the metric bilinear is a sum of
THREE irreducible `O_h` summands (A1g + Eg + T1u, dimensions 1 + 2 + 3):
the booked multiplicities of `v208_metric_bilinear_cone.json`
(`data.content.bond_module_6`) are all `1`, and their sum is `3`. The
summand dimensions `1, 2, 3` are the `O_h` character table, input
representation theory; the booked content is the multiplicity law. -/
theorem grav_bond_module_summands :
    gravityBond6A1g + gravityBond6Eg + gravityBond6T1u = 3 := by
  decide

/-- The F8 carrier contact misses by six orders, not by rounding: the
booked `|2 g_obs − 1|` of V471 (`data.f8_contact.valeur`,
`0.600004023285`) is above the `10^(-15)` band it was probed against
(`VITES-GRAVITE-VIDE`). -/
theorem grav_contact_hors_bande :
    (gravityContactF8 : ℝ) > 1 / (10 : ℝ) ^ 15 := by
  norm_num [gravityContactF8]

/-- The cubond Wilson engine closes at the float floor: the worst
quarter-clock closure defect booked by V476 (`data.G0_pire_devaut`,
`5.773159728056983e-15`) is below `10^(-14)` — the ENGINE identity is
certified; what fails is the rationality of the angles on the searched
grid (`WILSON-CUBOND-CLOTURE-TRANSSCENDANTE`). -/
theorem grav_cloture_jugee : gravityClotureDefaut < 1 / 10 ^ 14 := by
  norm_num [gravityClotureDefaut]

/-- The cubond-displacement route misses the observed hierarchy
coefficient: the booked baseline reading of V478
(`data.baseline_leafue.coef`, `2.0923727185359837`) exceeds the observed
`2.0766` by more than `1/100` — a structured miss, not a rounding
(`DEPLACEMENT-CUBOND-CLOS-SANS-CONTACT`). -/
theorem grav_deplacement_hors_cible :
    (gravityDeplacementCoef : ℝ) - 2.0766 > 1 / 100 := by
  norm_num [gravityDeplacementCoef]

/-! ## The helicity-2 ledger: content booked, channels closed (V118, V128,
V132, V138, V208, V230, V459; consolidated paper Section 9.5) -/

/-- The character inner product over the five classes `C1, 8C3, 3C2, 6C4,
6C2'` of the cubic group: sizes `[1, 8, 3, 6, 6]` (sum `24` — asserted by
`export_data.py` against the pure character table) pairing the exported rows
of `Data.spin2OhChi`, divided by the group order. -/
def ohInner (a b : List Int) : Int :=
  ((List.range 5).map fun i =>
    spin2OhSizes.getD i 0 * a.getD i 0 * b.getD i 0).sum / 24

/-- The `ell = 2` quintet restricts to `Eg (+) T2g` under the cubic group:
the character inner products of the quintet row with `Eg`, `T2g`, `T1g` are
`1`, `1`, `0` — the quintet is entrywise `Eg (+) T2g` on the five classes,
asserted entry by entry in `export_data.py` on the pure character table
(input representation theory; the V230 `data.content.oh_decomposition` book
agrees). This is the CONTENT half of the ledger: the helicity-2 content
exists, one `T2g` in the quintet (`V230`, `V118`, `V128`). -/
theorem grav_helicity2_restriction :
    ohInner (spin2OhChi.getD 0 []) (spin2OhChi.getD 1 []) = 1 ∧
      ohInner (spin2OhChi.getD 0 []) (spin2OhChi.getD 2 []) = 1 ∧
      ohInner (spin2OhChi.getD 0 []) (spin2OhChi.getD 3 []) = 0 := by
  decide

/-- The booked content multiplicities `[1, 1, 1]` of the quintet's `O_h`
decomposition (`v230_quintet_helicity2_content.json`,
`data.content.oh_decomposition`: `A1g`, `Eg`, `T2g` at `1`, the seven other
irreps at `0`; pinned in `export_data.py`): the sum of the multiplicities is
`3` — dimension-weighted `1 + 2 + 3 = 6` — and the `T2g` multiplicity is `1`.
The content is booked PRESENT (`V230`); what the ledger closes is the
channel. -/
theorem grav_content_has_t2g :
    spin2Content.sum = 3 ∧ spin2Content.getD 2 0 = 1 := by
  decide

/-- All twelve certified cone nodes carry vector-like content —
`data.counts.vector_like` equals `data.counts.nodes` in
`v459_o10_noeuds_qualites_census.json` (`12 = 12`, pinned in
`export_data.py`): no `T2g` among the propagating cones (`V459`,
`O10-CENSUS-SANS-CHIRALITE`). -/
theorem grav_cones_all_vector_like :
    spin2Channels.getD 0 0 = spin2Channels.getD 1 0 := by
  decide

/-- The `pi/4` gapless space at `Gamma` is `64` of `128`
(`v132_gapless_census_pi4.json`, `data.little_group_gamma.gapless_subspace_dim`,
pinned in `export_data.py`): intertwiner-pinned, four `1`-dimensional bond
constituents, no `2`-dimensional irrep and no helicity candidate at the
zone centre (`V132`) — a pinned multiplet, not a cone. -/
theorem grav_gamma_pinned_subspace : spin2Channels.getD 2 0 = 64 := by
  decide

/-- The `T2g` nullity at `Gamma` is a `3`-dimensional kernel carrying one
`T2g` (`v138_gamma_spin2.json`, `data.null_space["pi/8"]`, pinned in
`export_data.py`) whose measured dispersion slopes are `<= 10^(-2)` scale —
subluminal and flat (`data.dispersion`): content, not propagation (`V138`,
V128's zone-centre channel). -/
theorem grav_gamma_t2g_nullity_flat :
    spin2Channels.getD 3 0 = 3 ∧ spin2Channels.getD 4 0 = 1 := by
  decide

/-- The ledger conjunction, per item: the CONTENT is booked present —
multiplicities `[1, 1, 1]` (`spin2Content.sum = 3`; `V230` with V118/V128) —
and every certified gapless CHANNEL is disqualified: `12/12` vector-like
cones (`V459`), `Gamma` pinned to dimension `64` (`V132`), the `3`-dimensional
`T2g` `Gamma` kernel dispersionless (`V138`); `3 + 92 = 95` is the arithmetic
of the two books (`92 = 12 + 12 + 64 + 3 + 1`). The search conclusion — no
certified gapless channel carries the `T2g` content, the Section 9.5 reading —
stays a booked-census statement: nothing here excludes a channel off the
certified census, and O9 stays open. -/
theorem grav_spin2_content_without_channel :
    spin2Content.sum + spin2Channels.sum = 95 := by
  decide

/-- No clock of the closure class puts a helicity-ladder branch at the observed
speed: at `pi/4`, `pi/2`, `3pi/4` the branches are `{0, g, 2g}`, and every
equality to `1` would force `pi = 4`, `pi = 2`, `pi = 1`, `pi = 4/3` or
`pi = 2/3`. -/
theorem no_closed_clock_puts_a_branch_at_c_one :
    (Real.pi / 4 ≠ (1 : ℝ)) ∧ (2 * (Real.pi / 4) ≠ 1) ∧
      (Real.pi / 2 ≠ 1) ∧ (2 * (Real.pi / 2) ≠ 1) ∧
      (3 * Real.pi / 4 ≠ 1) ∧ (2 * (3 * Real.pi / 4) ≠ 1) ∧ (0 : ℝ) ≠ 1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro h; nlinarith [Real.pi_lt_four]
  · intro h; nlinarith [Real.pi_gt_three]
  · intro h; nlinarith [Real.pi_gt_three]
  · intro h; nlinarith [Real.pi_gt_three]
  · intro h; nlinarith [Real.pi_gt_three]
  · intro h; nlinarith [Real.pi_gt_three]
  · norm_num

/-- The clock that would force a branch to the observed speed on a unit
diagonal bond, `g = 1/2`, is outside the closure class `{k*pi/4}`. -/
theorem repair_clock_is_outside_the_closure_class :
    ∀ k : ℤ, (k : ℝ) * Real.pi / 4 ≠ 1 / 2 := by
  intro k h
  have h2 : (k : ℝ) * Real.pi = 2 := by linarith
  have hk : (1 : ℝ) ≤ (k : ℝ) ∨ (k : ℝ) ≤ 0 := by
    have hki : (1 : ℤ) ≤ k ∨ k ≤ 0 := by omega
    exact_mod_cast hki
  cases hk with
  | inl hk => nlinarith [Real.pi_gt_three]
  | inr hk => nlinarith [Real.pi_pos]

end CL10.Gravity
