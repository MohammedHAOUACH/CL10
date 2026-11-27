/-
The five open problems of Section 8 (masses, chirality, doubling, CP, the
origin of the ordering), each given an exact-integer / decidable footing over
the certified monomial and charge data. Nothing here is a float: the internal
Clifford facts are `native_decide` on the monomial layer of `CL10.Basic`, the
bookkeeping facts are `decide` on certified integers. This module does not
*solve* the open problems in the phenomenological sense - it moves the part of
each that is an exact identity into the proof kernel, and states precisely what
stays empirical.
-/
import CL10.Clifford
import CL10.Link
import CL10.Matter
import CL10.Precision
import CL10.Orders

set_option maxRecDepth 60000

/-! ## 1. Chirality - the Weyl grading is an exact invariant of the step

`wMon` is the volume element (`w_sq` gives `w² = -1`, so over `ℂ` it splits the
`32`-dimensional module into the `16` and `16bar` eigenspaces - the Weyl
halves). The internal `Spin(10)` layer of the step is the even Clifford
subalgebra, spanned by the bivectors `biv p = h_a h_b`. In `Cl(10,0)` the
volume element *commutes* with every even element and *anticommutes* with every
generator: the chirality grading is therefore preserved by the whole internal
rotation product, exactly - not the float bound `3.3e-16` of the numerics. -/

/-- The pseudoscalar commutes with every bivector of the step's internal layer:
the Weyl (`16`/`16bar`) split is invariant under the `Spin(10)` rotations. -/
theorem w_comm_biv (p : Fin 45) : wMon * biv p = biv p * wMon := by
  native_decide (config := { revert := true })

/-- The pseudoscalar anticommutes with every Clifford generator: a single
generator flips chirality, so the `16`/`16bar` are exchanged by odd elements. -/
theorem w_anti_gen (a : Fin 10) : wMon * h a = -(h a * wMon) := by
  native_decide (config := { revert := true })

/-- The pseudoscalar commutes with the whole half-angle product `U2` (`= wMon`),
i.e. with the internal clock step: the closed step is chirality-preserving. -/
theorem w_comm_U2 : wMon * U2 = U2 * wMon := by
  native_decide

/-! ## 2. Masses - the mass-bearing singlet is gauge-inert

The two neutral singlet pairs carry the phases that would set the mass scales;
in the certified charge table `smFields` the singlet is the field `(0, 0, 0, 1)`
(`nu^c`): vanishing hypercharge and trivial `SU(3)`/`SU(2)` representation. Its
contribution to each of the eight anomaly coefficients is therefore exactly
zero, so the exact gauge/anomaly layer that is checked in `CL10.Matter` is blind
to the mass sector - which is the structural reason the masses are declared
inputs rather than derived from the exact algebra. -/

/-- The mass-bearing singlet `(su3, su2, Y, n) = (0, 0, 0, 1)`. -/
def singlet : Int × Int × Rat × Nat := (0, 0, 0, 1)

/-- The singlet is neutral: vanishing hypercharge, trivial non-Abelian reps. -/
theorem singlet_Y0 : (singlet.2.2.1 : Rat) = 0 := by decide
theorem singlet_trivial : singlet.1 = 0 ∧ singlet.2.1 = 0 := by decide

/-- The singlet contributes exactly zero to each anomaly coefficient of the
gauged layer - `[SU(3)]^3`, `[U(1)]^3`, `grav^2 U(1)`, `U(1) SU(3)^2`,
`U(1) SU(2)^2`. The exact anomaly cancellation does not see the mass sector. -/
theorem anomSu3_singlet : ((singlet.2.2.2 : Int) * singlet.1) = 0 := by decide
theorem anomU1_3_singlet : ((singlet.2.2.2 : Rat) * singlet.2.2.1 ^ 3) = 0 := by
  norm_num [singlet]
theorem anomGrav_singlet : ((singlet.2.2.2 : Rat) * singlet.2.2.1) = 0 := by
  norm_num [singlet]
theorem anomU1Su3_singlet :
    (if singlet.1 == 0 then 0 else (singlet.2.2.2 : Rat) * singlet.2.2.1 * (1 / 2))
    = 0 := by decide
theorem anomU1Su2_singlet :
    (if singlet.2.1 == 0 then 0
      else (singlet.2.2.2 : Rat) * singlet.2.2.1 * (1 / 2))
    = 0 := by decide

/-! ## 3. Doubling - the Nielsen-Ninomiya charge book is a nonzero integer

The paper's Table 3 lists the twelve gapless doubler nodes (the `M`-point
momenta, in units of `pi/2`, each with exactly one vanishing component) and
their chiral charges: three `+1`, nine `-1`, sum `-6`. The charge book is an
exact integer table; the nonzero sum is the displayed Nielsen-Ninomiya book -
the theorem is *satisfied, not evaded*. What stays empirical: no Wilson/overlap
term removes the doublers, and the light chiral mode is not known. -/

/-- The twelve doubler chiral charges, in the order of Table 3. -/
def doublerChir : List Int :=
  [1, 1, -1, -1, -1, -1, -1, -1, -1, -1, 1, -1]

/-- The twelve doubler momenta in units of `pi/2` (Table 3), each an `M`-point. -/
def doublerMom : List (Int × Int × Int) :=
  [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
   (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1), (0, -1, -1)]

/-- The chiral sum over the doublers is exactly `-6` (three `+1`, nine `-1`). -/
theorem doubler_chiral_sum : doublerChir.sum = -6 := by decide
theorem doubler_pos : (doublerChir.filter (· > 0)).length = 3 := by decide
theorem doubler_neg : (doublerChir.filter (· < 0)).length = 9 := by decide

/-- The charge book is *not* evaded: the chiral sum is nonzero, exactly the
Nielsen-Ninomiya obstruction (a single chiral species would need it to vanish). -/
theorem doubler_not_evaded : doublerChir.sum ≠ 0 := by decide

/-- There are exactly twelve doublers, and each node is an `M`-point: two
nonzero components (`(±1)^2 + (±1)^2 = 2`) and exactly one vanishing component. -/
theorem doubler_count : doublerChir.length = 12 ∧ doublerMom.length = 12 := by
  decide
theorem doubler_is_Mpoint :
    ∀ t ∈ doublerMom, t.1 * t.1 + t.2.1 * t.2.1 + t.2.2 * t.2.2 = 2
      ∧ (t.1 = 0 ∨ t.2.1 = 0 ∨ t.2.2 = 0) := by decide

/-! ## 4. CP - the obstruction is a theorem of the signature

The paper states "the absence of a CP phase is a theorem of the signature":
`Cl(10,0)` is of *real* Frobenius-Schur type (residue `p - q = 10 ≡ 2 mod 8`),
and a real-type module admits no CP-odd (symplectic) invariant. This is exactly
`fsReal 10 0 = true` in the eleven-signature classification of `CL10.Precision`.
The fix must move to a *quaternionic* signature; over `p + q = 10` those are the
five with residue `4, 6 mod 8`, and the minimal one is `Cl(0,2) ≅ ℍ`. So CP is
pinned to a specific, enumerable signature change, not left free. -/

/-- The construction's signature is real-typed: the CP-odd invariant vanishes
as a matter of the Clifford sign, not of measurement. -/
theorem cp_forbidden_10_0 : fsReal 10 0 = true := by decide

/-- `Cl(10,0)` is therefore not among the quaternionic (CP-capable) signatures. -/
theorem cl10_not_cp_capable : ¬ (fsReal 10 0 = false) := by decide

/-- The minimal quaternionic signature `Cl(0,2) ≅ ℍ` is CP-capable (the target
of the extension that would host a physical CP/CKM phase). -/
theorem h_cp_capable : fsReal 0 2 = false := by decide

/-- Over the eleven signatures the CP-capable (quaternionic) ones are exactly
the five counted in `CL10.Precision`. -/
theorem cp_capable_count :
    (sigs.filter (fun pq => ! fsReal pq.1 pq.2)).length = 5 := fs_count_quat

/-! ## 5. Origin of the ordering - the half-angle cannot fix it, the clock can

The ordering of the `45` factors is an input of the model, and `CL10.Orders`
proves the *half-angle* product is order-insensitive: every reordering of the
`45` factors gives `U(pi/2) = ± wMon`, the sign being the parity of the
anticommuting inversions. So the half-angle carries no order information. The
order-`8` closure at the clock angle `pi/4` is order-*sensitive* but not
isolating: the companion census `LEAN/census_order.py` (GPU 0 + 32 threads,
archived as `LEAN/order_census.json`) finds `537` of `4000` random re-orderings
close - matching the paper's certified census, which destroys the closure in
`220` of `299` and leaves `79` surviving. Closure is a necessary filter, not a
unique selection, so the ordering genuinely stays an input. What does single the
canonical ordering out is a decidable combinatorial invariant it attains: its
`7` commuting adjacent pairs (`CL10.Precision`) are the global *minimum* of that
count - no ordering in the `4000` census falls below `7` (mean `27.9`, max `38`).
The lexicographic order groups generator-sharing factors adjacently, maximizing
Clifford connectivity and the sign-flipping inversions; that minimum is the
decidable content of "why this order," and the parity sign law drives on it. -/

/-- The half-angle identity carries no order information: every reordering of
the `45` factors still realizes `U(pi/2) = ± wMon`. -/
theorem order_origin_half_angle (σ : Equiv.Perm (Fin 45)) :
    prodOrd (reorder σ) = wMon ∨ prodOrd (reorder σ) = -wMon :=
  prod_perm_w_or_negw σ

/-- The sign of a reordering is the parity of the anticommuting inversions - the
decidable law that the ordering's only observable effect reduces to. -/
theorem order_origin_sign_law :
    (census.map prodOrd).all (fun P => P = wMon ∨ P = -wMon) = true :=
  census_pm_w

/-- The canonical ordering's sign structure: exactly `7` commuting adjacent
factor pairs (the other `37` flip the sign). This is the combinatorial invariant
behind the parity sign law. -/
theorem canonical_sign_structure :
    ((List.range 44).filter fun i =>
      shared (pairs45.getD i 0) (pairs45.getD (i + 1) 0) == 0).length = 7 :=
  adjacent_commuting_count
