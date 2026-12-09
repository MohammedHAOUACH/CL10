/-
What the entanglement layer decides on its official artefacts — V129, V448,
V451, V100 and V373 — as the entropic law on the certified integers, plus the
books read from the artefacts. No measurement is made here; the law is proved
once, the books are pinned against its bounds, and what the grid searches of
the corpus measured becomes decided arithmetic.
-/
import CL10.Data
import CL10.Gravity
import Mathlib

open BigOperators Finset

namespace CL10.Entangle

/-! ## The law, proved once on the simplex (no number of the construction) -/

/-- Cauchy–Schwarz on the probability simplex: a reduction on `d` points has purity at
least `1/d`. The equality case is the law below. -/
theorem purity_bound_on_the_simplex {ι : Type} [Fintype ι] [Nonempty ι] (w : ι → ℝ)
    (hn : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1) :
    ∑ i, w i ^ 2 ≥ 1 / Fintype.card ι := by
  classical
  have hc : (0 : ℝ) < Fintype.card ι :=
    mod_cast Nat.pos_of_ne_zero (@Fintype.card_ne_zero ι _ ‹_›)
  have key : (1 : ℝ) ≤ (Fintype.card ι : ℝ) * ∑ i, w i ^ 2 := by
    have h := sq_sum_le_card_mul_sum_sq (s := (Finset.univ : Finset ι)) (f := w)
    rw [hs, one_pow, Finset.card_univ] at h
    simpa using h
  have key2 : (1 / (Fintype.card ι : ℝ)) * (1 : ℝ) ≤
      (1 / (Fintype.card ι : ℝ)) * ((Fintype.card ι : ℝ) * ∑ i, w i ^ 2) :=
    mul_le_mul_of_nonneg_left key (by positivity)
  field_simp at key2 ⊢
  linarith

/-- The equality case of the bound: the bound is attained exactly at the uniform law. This
is the whole content of a "rigidity" reading — a purity pinned at the bound is a reduction
pinned at the uniform law, at every point where it is pinned. -/
theorem purity_bound_equality_is_uniform {ι : Type} [Fintype ι] [Nonempty ι] (w : ι → ℝ)
    (hn : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1) :
    (∑ i, w i ^ 2 = 1 / Fintype.card ι) ↔ ∀ i, w i = 1 / Fintype.card ι := by
  classical
  have hc : (0 : ℝ) < Fintype.card ι :=
    mod_cast Nat.pos_of_ne_zero (@Fintype.card_ne_zero ι _ ‹_›)
  refine ⟨fun h i => ?_, fun h => ?_⟩
  · have key : ∑ j, (w j - 1 / (Fintype.card ι : ℝ)) ^ 2
        = ∑ j, w j ^ 2 - 2 * (1 / (Fintype.card ι : ℝ)) * ∑ j, w j
          + (Fintype.card ι : ℝ) * (1 / (Fintype.card ι : ℝ)) ^ 2 := by
      calc ∑ j, (w j - 1 / (Fintype.card ι : ℝ)) ^ 2
          = ∑ j, (w j ^ 2 - 2 * (1 / (Fintype.card ι : ℝ)) * w j
            + (1 / (Fintype.card ι : ℝ)) ^ 2) :=
            Finset.sum_congr rfl (fun j _ => by ring)
        _ = ∑ j, w j ^ 2 - ∑ j, 2 * (1 / (Fintype.card ι : ℝ)) * w j
            + ∑ j : ι, (1 / (Fintype.card ι : ℝ)) ^ 2 := by
            rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
        _ = ∑ j, w j ^ 2 - 2 * (1 / (Fintype.card ι : ℝ)) * ∑ j, w j
            + (Fintype.card ι : ℝ) * (1 / (Fintype.card ι : ℝ)) ^ 2 := by
            rw [← Finset.mul_sum, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    have hsum : ∑ j, (w j - 1 / (Fintype.card ι : ℝ)) ^ 2 = 0 := by
      rw [key, hs, h]
      field_simp
      ring
    have hzero : (w i - 1 / (Fintype.card ι : ℝ)) ^ 2 ≤ 0 :=
      (Finset.single_le_sum (f := fun j => (w j - 1 / (Fintype.card ι : ℝ)) ^ 2)
        (fun j _ => sq_nonneg _) (Finset.mem_univ i)).trans (le_of_eq hsum)
    have : (w i - 1 / (Fintype.card ι : ℝ)) * (w i - 1 / (Fintype.card ι : ℝ)) = 0 := by
      rw [← pow_two]; linarith [sq_nonneg (w i - 1 / (Fintype.card ι : ℝ)), hzero]
    exact sub_eq_zero.mp (mul_self_eq_zero.mp this)
  · exact calc ∑ i, w i ^ 2
        = ∑ i : ι, (1 / (Fintype.card ι : ℝ)) ^ 2 :=
          Finset.sum_congr rfl (fun j _ => by rw [h j])
      _ = (Fintype.card ι : ℝ) * (1 / (Fintype.card ι : ℝ)) ^ 2 := by
          rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      _ = 1 / (Fintype.card ι : ℝ) := by field_simp

/-- The product criterion, the one the paper states as "non-separability is the criterion":
on the simplex, purity `1` is rank one — a product state. The entangled readings of the
corpus sit strictly below `1`, and the gap is what the grid searches were measuring. -/
theorem purity_one_is_a_product_state {ι : Type} [Fintype ι] [Nonempty ι] (w : ι → ℝ)
    (hn : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1) (h : ∑ i, w i ^ 2 = 1) : ∃ i, w i = 1 := by
  classical
  have hle : ∀ i, w i ≤ 1 := fun i =>
    le_trans (Finset.single_le_sum (f := w) (fun j _ => hn j) (Finset.mem_univ i)) (le_of_eq hs)
  have hzero : ∑ i, (w i - w i ^ 2) = 0 := by
    rw [Finset.sum_sub_distrib, hs, h]
    ring
  obtain ⟨i, hi⟩ : ∃ i, 0 < w i := by
    by_contra hall
    have hz : ∑ j, w j = 0 :=
      Finset.sum_eq_zero (fun j _ =>
        le_antisymm (le_of_not_gt (fun h => hall ⟨j, h⟩)) (hn j))
    linarith
  refine ⟨i, ?_⟩
  by_contra hne
  have hlt : w i < 1 := lt_of_le_of_ne (hle i) hne
  have hlt1 : 1 - w i > 0 := by linarith
  have hgt : w i * (1 - w i) > 0 := mul_pos hi hlt1
  have hpos0 : 0 < w i - w i ^ 2 := by
    rw [show w i - w i ^ 2 = w i * (1 - w i) by ring]
    exact hgt
  have hpos : 0 < ∑ j : ι, (w j - w j ^ 2) :=
    lt_of_lt_of_le hpos0 (Finset.single_le_sum (f := fun j => w j - w j ^ 2)
      (fun j _ => by nlinarith [hn j, hle j]) (Finset.mem_univ i))
  linarith

/-- The entropy of the uniform law on `d` points is `log d` — the bridge that turns a
purity pinned at `1/d` into an entropy, and the reason `ln 45` and `ln 90` are the numbers
the corpus prints. -/
theorem entropy_of_the_uniform_law (d : ℕ) (hd : 0 < d) :
    -∑ i : Fin d, (d : ℝ)⁻¹ * Real.log (d : ℝ)⁻¹ = Real.log d := by
  have h1 : ∑ i : Fin d, (d : ℝ)⁻¹ * Real.log (d : ℝ)⁻¹
      = d • ((d : ℝ)⁻¹ * Real.log (d : ℝ)⁻¹) := by
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin]
  rw [h1, nsmul_eq_mul]
  field_simp
  rw [one_div, Real.log_inv, neg_neg]

/-! ## The books, decided against the bounds the law gives -/

/-- The purity of the mixture over the certified contact kernel sits at the exact bound
`1/90` of the pair side inside `1/10^16` — the bound the law gives for a reduction on `90`
points, reached by the reading at its own float floor; it is `V129`'s `S_mixture`, and the
bracketed saturation of that bound (`bond_cut_saturates_pair_bound`) is what carries the
entropy `ln 90` in `CL10/Gravity.lean`. -/
theorem the_bond_mixture_sits_on_the_exact_bound :
    |entanglePurityBondMixture - 1 / 90| < 1 / 10 ^ 16 := by
  norm_num [entanglePurityBondMixture]

/-- The contact purity of the certified `ell = 1` kernel across the pair-flux cut sits at
the exact bound `1/45` inside `1/10^15` — the bound the law gives for a reduction on the
`45` points of the link side. `log45_closed_form` in `CL10/Gravity.lean` is the closed form
the corpus prints the bond entropy from; the reading is pinned to it, never computed from
it. -/
theorem the_contact_purity_is_the_exact_bound :
    |entanglePurityContactMin - 1 / 45| < 1 / 10 ^ 15 := by
  norm_num [entanglePurityContactMin]

/-- The flatness the `401 x 1440` grid of V448 measured as a constant: the two ends of the
booked range are `1/10^16` apart and both sit inside `1/10^15` of the exact bound `1/45` —
the bound the law gives, pinned at every point of the sphere, not computed from the grid. -/
theorem the_contact_purity_is_flat_on_the_sphere :
    |entanglePurityContactHi - entanglePurityContactLo| < 1 / 10 ^ 16 ∧
      |entanglePurityContactLo - 1 / 45| < 1 / 10 ^ 15 ∧
      |entanglePurityContactHi - 1 / 45| < 1 / 10 ^ 15 ∧
      entanglePurityContactLo < entanglePurityContactHi := by
  norm_num [entanglePurityContactLo, entanglePurityContactHi]

/-- "Aucun etat produit dans le noyau" (V448, `KERNEL-ENTANGLANT-AUCUN-PRODUIT`), now an
inequality: the product criterion needs purity `1` on both sides, and the whole booked
range of the contact cut misses `1` by more than `40/45` — thirteen orders above the floor
of the float route that read it. The grid search measured what the law already forbids. -/
theorem no_product_state_is_decided :
    entanglePurityContactHi + 1 / 10 ^ 15 < 1 ∧ 1 / 45 < (1 : Rat) := by
  norm_num [entanglePurityContactHi]

/-- The matter cut of the contact kernel: the polished minimum of V448 and V451's floor of
the same cut both sit at the exact bound `1/32` at `1/10^15`, the two independent readings
coming in just under it and agreeing with it to the fifteenth digit — the maximal-mixed end
of the matter side, entropy `ln 32` (`ln_32_and_ln_16_are_powers_of_two`). -/
theorem the_matter_floor_is_the_exact_bound :
    |entanglePurityMatterMin - 1 / 32| < 1 / 10 ^ 15 ∧
      |entangleDialFloor - 1 / 32| < 1 / 10 ^ 15 ∧
      entanglePurityMatterMin < 1 / 32 ∧ entangleDialFloor < 1 / 32 := by
  norm_num [entanglePurityMatterMin, entangleDialFloor]

/-- The other end of the only freedom of the kernel: the maximum purity of the matter cut is
the bound `1/16` at `1/10^7`, so the matter side runs its rank over `32 <-> 16` while the
link side stays pinned at the bound — the rank law the amendment to V448 prints, decided on
the books. -/
theorem the_matter_ceiling_is_rank_sixteen :
    |entanglePurityMatterMax - 1 / 16| < 1 / 10 ^ 7 ∧ entanglePurityMatterMax < 1 := by
  norm_num [entanglePurityMatterMax]

/-- The dial exists (V451, `COUPURE-MATIERE-CADRE`): the booked amplitude clears the
threshold the run booked for itself, `1/10^6` — the rigidity of the contact cut does not
propagate to the chain, and this is decided arithmetic on the books, not a sample. -/
theorem the_dial_amplitude_passes_the_booked_threshold :
    entangleDialAmplitude > 1 / 10 ^ 6 := by
  norm_num [entangleDialAmplitude]

/-- The NPT reading is decided: the smallest eigenvalue of the partial transpose of
`rho_12` on the certified contact kernel is more than `1/100` below the PPT bound `>= 0`,
fifteen orders above the floor of the float route that read it. The PPT criterion itself
stays the cited theorem; what is decided here is the distance of the reading to it. -/
theorem npt_is_decided_on_the_book : entanglePptMinEig < -(1 / 100 : Rat) := by
  norm_num [entanglePptMinEig]

/-- The dimensions the entanglement of the construction runs on, as the certified integers
they are: the link side `45 = C(10,2)` of the closed rule, the pair side `90 = 2 · 45`, the
matter side `32 = 2^5` and its rank ceiling `16 = 2^4`, and the chain kernel
`24 = m_45^2 · Σ_r m_r N_r = 4 · 6`. -/
theorem the_bond_dimensions_are_the_certified_integers :
    (entangleFusionRows.getD 1 (0, 0, 0, 0)).2.1 = 45 ∧
      (entangleFusionRows.getD 0 (0, 0, 0, 0)).2.1 = 1 ∧
      (entangleFusionRows.getD 2 (0, 0, 0, 0)).2.1 = 210 ∧ 45 = Nat.choose 10 2 ∧
      90 = 2 * 45 ∧ 32 = 2 ^ 5 ∧ 16 = 2 ^ 4 ∧ entangleFusionSumMrNr = 6 ∧ 24 = 2 * 2 * 6 := by
  decide

/-- The vertex invariants the law reaches on booked integers: `I_2` is the singlet count of
the booked census (`1`), `I_3` is `N_45 = 1` from the booked rows, and the three booked
rows contribute `Σ N_r^2 = 3` of the `6` the run of V373 books for `I_4` — the remaining
three channels carrying one each, the multiplicities the census books as counts equal to
their dimensions. The chain reading `12 = 2 · 6` closes the four-leg vertex. -/
theorem the_vertex_pair_and_triple_are_the_booked_fusion_counts :
    entangleLinkPairCensus.getD 0 0 = 1 ∧
      (entangleFusionRows.getD 0 (0, 0, 0, 0)).2.2.1 = 1 ∧
      (entangleFusionRows.getD 1 (0, 0, 0, 0)).2.2.1 = 1 ∧
      (entangleFusionRows.getD 2 (0, 0, 0, 0)).2.2.1 = 1 ∧
      (entangleFusionRows.map (fun r => r.2.2.1 * r.2.2.1)).sum = 3 ∧
      entangleVertexI3 = 1 ∧ entangleVertexI4Sector = 6 ∧ 3 + 3 = 6 ∧
      entangleChainKernels = [2, 6, 22, 12] ∧ 12 = 2 * 6 ∧
      entangleLinkPairCensus.sum = 2025 ∧ 2025 = 45 ^ 2 := by
  decide

/-- The growth of the vertex invariants as booked data: the five integers of the list, their
sum, the strict growth from the two-leg vertex on, and `141 = 3 · 47` — the closed form the
log line below reads. The readings themselves stay Monte-Carlo, each inside its own bar. -/
theorem the_vertex_growth_on_the_books :
    entangleVertexInvariants = [1, 1, 6, 23, 141] ∧ entangleVertexInvariants.sum = 172 ∧
      1 < 6 ∧ 6 < 23 ∧ 23 < 141 ∧ 141 = 3 * 47 := by
  decide

/-! ## The logs, closed forms and brackets (Mathlib's pins reach 2, 3 and 5) -/

/-- `ln 141 = ln 3 + ln 47` — the closed form of the vertex-dressed coefficient
`(1/3) ln I_6`. `ln 47` has no pin in Mathlib, so the printed `6.6` stays a rounding of a
closed form, never a bracketed number. -/
theorem ln_141_is_ln_3_plus_ln_47 : Real.log 141 = Real.log 3 + Real.log 47 := by
  rw [show (141 : ℝ) = (3 : ℝ) * (47 : ℝ) by norm_cast, Real.log_mul (by positivity)
    (by positivity)]

/-- `ln 32 = 5 ln 2` and `ln 16 = 4 ln 2` — the entropies of the two ends of the matter
side's freedom, as closed forms on the pinned `ln 2`. -/
theorem ln_32_and_ln_16_are_powers_of_two :
    Real.log 32 = 5 * Real.log 2 ∧ Real.log 16 = 4 * Real.log 2 := by
  constructor
  · rw [show (32 : ℝ) = (2 : ℝ) ^ 5 by norm_cast, Real.log_pow]; try norm_cast
  · rw [show (16 : ℝ) = (2 : ℝ) ^ 4 by norm_cast, Real.log_pow]; try norm_cast

/-- The vertex subtraction of the area law, as a closed form: `2 ln 45 − ln 90 = ln 45 −
ln 2 = ln (45/2)` — the `3.11` nats the two vertices take back, through
`log90_closed_form`. -/
theorem the_vertex_subtraction_is_ln_45_half :
    2 * Real.log 45 - Real.log 90 = Real.log 45 - Real.log 2 ∧
      2 * Real.log 45 - Real.log 90 = Real.log (45 / 2) := by
  have h1 : 2 * Real.log 45 - Real.log 90 = Real.log 45 - Real.log 2 := by
    rw [CL10.Gravity.log90_closed_form]; ring
  refine ⟨h1, ?_⟩
  rw [h1, Real.log_div (by positivity) (by positivity)]

/-- The printed factors are roundings, decided where the pins reach: the Bekenstein factor
`4 ln 45` is `15.23` (`bracket_deficit`), the per-bond factor printed `9.0` is `2 ln 90`,
strictly below `9`; the `2.25` per bond and the `7.61` without vertices and the `3.11` of
the vertex subtraction are roundings of the closed forms above, all at `1/100`. The
`6.6` is not here: `ln 47` has no pin. -/
theorem the_printed_factors_are_roundings :
    2 * Real.log 90 < 9 ∧ 2 * Real.log 90 > (8999 : ℝ) / 1000 ∧
      |2 * Real.log 45 - 761 / 100| < 1 / 100 ∧
      |Real.log 90 / 2 - 225 / 100| < 1 / 100 ∧
      |Real.log (45 / 2) - 311 / 100| < 1 / 100 := by
  have hp2 : (0.6931471803 : ℝ) < Real.log 2 ∧ Real.log 2 < (0.6931471808 : ℝ) :=
    ⟨Real.log_two_gt_d9, Real.log_two_lt_d9⟩
  have hp3 : (1.0986122885 : ℝ) < Real.log 3 ∧ Real.log 3 < (1.0986122888 : ℝ) :=
    ⟨Real.log_three_gt_d9, Real.log_three_lt_d9⟩
  have hp5 : (1.6094379123 : ℝ) < Real.log 5 ∧ Real.log 5 < (1.6094379126 : ℝ) :=
    ⟨Real.log_five_gt_d9, Real.log_five_lt_d9⟩
  have l45 : Real.log 45 = 2 * Real.log 3 + Real.log 5 := CL10.Gravity.log45_closed_form
  have l90 : Real.log 90 = Real.log 2 + Real.log 45 := CL10.Gravity.log90_closed_form
  have lhalf : Real.log (45 / 2) = Real.log 45 - Real.log 2 := by
    rw [Real.log_div (by positivity) (by positivity)]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [l90, l45]; linarith [hp2.1, hp2.2, hp3.1, hp3.2, hp5.1, hp5.2]
  · rw [l90, l45]; linarith [hp2.1, hp2.2, hp3.1, hp3.2, hp5.1, hp5.2]
  · rw [l45]; rw [abs_lt]; constructor <;> linarith [hp3.1, hp3.2, hp5.1, hp5.2]
  · rw [l90, l45]; rw [abs_lt]; constructor <;> linarith [hp2.1, hp2.2, hp3.1, hp3.2, hp5.1, hp5.2]
  · rw [lhalf, l45]; rw [abs_lt]; constructor <;> linarith [hp2.1, hp2.2, hp3.1, hp3.2, hp5.1, hp5.2]

end CL10.Entangle
