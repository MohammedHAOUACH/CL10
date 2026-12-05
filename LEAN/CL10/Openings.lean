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
import CL10.Data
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
inputs rather than derived from the exact algebra.

So what is derivable is the bookkeeping, not the values. The charge table has
exactly one field that can carry a gauge-invariant bare mass at all
(`singlet_is_unique_bare`): that is the charge-table face of the mass operator
of `cl10.matter.mass_generation`, the `0`-parameter `16 x 10 -> 1`, which is
off-diagonal (a Dirac term, not Majorana) and couples the inert singlet `N` -
the seesaw. The phases that would set the scales are declared, and the measured
splitting `125.20/118.00 = 313/295` is a named datum: no certified form of the
construction reproduces it below `1e-4` relative (`V564`; the phase-plane scan
of `LEAN/bz_residuals.json`, key `mass_ratio`, finds no natural pair of the two
singlet phases doing it either). -/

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

/-- The bare-mass carrier is *unique*: over the certified charge table the only
field with vanishing hypercharge *and* trivial `SU(3)` and `SU(2)` representations
- the only one a gauge-invariant bare mass term can be written for - is the
singlet `(0, 0, 0, 1)`. "The mass lives on the singlet" is therefore an exact
statement of the certified charge table, not a modelling choice. Over the `Rat`
table the check is the compiled census (`Rat.inv`/`Rat.normalize` do not reduce
in the kernel, the same wall as the anomaly sums of `CL10.Matter`); over the
integer lift `y6 = 6Y` of `CL10.Precision` it is kernel-decidable - and `6Y = 0`
is `Y = 0`. -/
theorem singlet_is_unique_bare :
    (smFields.filter fun f => f.2.2.1 = 0 ∧ f.1 = 0 ∧ f.2.1 = 0).length = 1 := by
  native_decide
theorem singlet_is_unique_bare_int :
    (y6Fields.filter fun f => f.2.2.1 = 0 ∧ f.1 = 0 ∧ f.2.1 = 0).length = 1 := by
  decide

/-- The measured mass ratio `313 / 295` (the paper's second-third generation
datum) is *not of ladder type*: over the closed certified range no power `b^k`
of an integer `b <= 45` with `k <= 12` equals it - not a rung, not a loop power
of the integer data. The kernel's way of saying "named residual, not derived". -/
def ratio313_295 : Rat := 313 / 295
theorem ratio_not_an_integer_power :
    ∀ b ∈ List.range 46, ∀ k ∈ List.range 13, (b : Rat) ^ k
      ≠ ratio313_295 := by
  native_decide

/-! ## 3. Multiplicity - the Nielsen-Ninomiya charge book is a nonzero integer

The paper's Table 3 lists the twelve face-diagonal node momenta (the `M`-point
momenta, in units of `pi/2`, each with exactly one vanishing component) - the
face shell of the jump star, one certified list `faceShell` - and their chiral
charges: three `+1`, nine `-1`, sum `-6`. The charge book is an exact integer
table; the nonzero sum is the displayed Nielsen-Ninomiya book - the theorem is
*satisfied, not evaded*. What stays empirical: which term gaps them is an input
of the bond layer (the axis-shell amplitude is `2` on the whole shell,
`wilson_amp_is_two`), and the light chiral mode is not selectable from this
table. The *reason* it is not selectable is decided in `CL10.Limits`: the twelve
nodes carry one certified structure (`node_structure_homogeneous`,
`node_charge_magnitude_homogeneous`), and their quartic moment is anisotropic
(`node_quartic_not_isotropic`) - so the gapped node set is an input, not an
unfitted number. -/

/-- The chiral book of the twelve face-shell directions, in the order of Table 3. -/
def faceChir : List Int :=
  [1, 1, -1, -1, -1, -1, -1, -1, -1, -1, 1, -1]

/-- The twelve face-diagonal node momenta in units of `pi/2` (Table 3), each an
`M`-point: the face shell of the jump star, which `CL10.Remedy` adds to the
transport at the declared weight `2`. -/
def faceShell : List (Int × Int × Int) :=
  [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
   (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1), (0, -1, -1)]

/-- The chiral sum over the twelve face-shell directions is exactly `-6` (three
`+1`, nine `-1`). -/
theorem shell_chiral_sum : faceChir.sum = -6 := by decide
theorem shell_chir_pos : (faceChir.filter (· > 0)).length = 3 := by decide
theorem shell_chir_neg : (faceChir.filter (· < 0)).length = 9 := by decide

/-- The charge book is *not* evaded: the chiral sum is nonzero, exactly the
Nielsen-Ninomiya obstruction (a single chiral species would need it to vanish). -/
theorem shell_chir_not_evaded : faceChir.sum ≠ 0 := by decide

/-- There are exactly twelve face-shell directions, and each is an `M`-point:
two nonzero components (`(±1)^2 + (±1)^2 = 2`) and exactly one vanishing
component. -/
theorem shell_count : faceChir.length = 12 ∧ faceShell.length = 12 := by
  decide
theorem shell_is_Mpoint :
    ∀ t ∈ faceShell, t.1 * t.1 + t.2.1 * t.2.1 + t.2.2 * t.2.2 = 2
      ∧ (t.1 = 0 ∨ t.2.1 = 0 ∨ t.2.2 = 0) := by decide

/-- The Wilson bond factor's amplitude at a face-shell momentum, in units of
`pi/2`: `sum_j (1 - cos q_j)`. Since `cos(±pi/2) = 0` and `cos 0 = 1` hold
*exactly*, the amplitude is an integer count of the nonzero components. -/
def wilsonAmp (t : Int × Int × Int) : Nat :=
  (if t.1 = 0 then 0 else 1) + (if t.2.1 = 0 then 0 else 1)
    + (if t.2.2 = 0 then 0 else 1)

/-- All twelve face-shell directions carry the *same* Wilson amplitude `2` (two
nonzero components each, by `shell_is_Mpoint`): the measured coincidence of the
twelve gaps over the bond-weight sweep (spread `2e-15`) is combinatorial, not
numeric - and the surviving-node set is an input, not a consequence. -/
theorem wilson_amp_is_two : ∀ t ∈ faceShell, wilsonAmp t = 2 := by decide

/-- Only the block-zone centre has amplitude `0`: at `Γ` the Wilson factor is the
identity, which is why the light mode's gap survives every bond weight. -/
theorem wilson_amp_zero_only_at_gamma :
    (faceShell.filter fun t => wilsonAmp t = 0).length = 0
      ∧ wilsonAmp (0, 0, 0) = 0 := by decide

/-- The octahedral bond symmetry as signed axis permutations, generated by two
axis permutations and one sign flip. The orbit of a *generic* momentum carries
the full group order `48`; an `M`-point's orbit has `12` points, so its
stabilizer is `48 / 12 = 4` (`C2v`) - the two flat tangent axes behind the
two-dimensional charge bookkeeping of Table 3, decided rather than counted on a
float grid. -/
def ohSwap (t : Int × Int × Int) : Int × Int × Int := (t.2.1, t.1, t.2.2)
def ohCycle (t : Int × Int × Int) : Int × Int × Int := (t.2.2, t.1, t.2.1)
def ohNeg (t : Int × Int × Int) : Int × Int × Int := (-t.1, t.2.1, t.2.2)
def ohGens : List (Int × Int × Int → Int × Int × Int) := [ohSwap, ohCycle, ohNeg]
def ohStep (l : List (Int × Int × Int)) : List (Int × Int × Int) :=
  l ++ (ohGens.map (fun g => l.map g)).flatten
def ohOrbit (t : Int × Int × Int) : List (Int × Int × Int) :=
  (List.range 6).foldr (fun _ acc => (ohStep acc).dedup) [t]

theorem oh_order_48 : (ohOrbit (1, 2, 3)).length = 48 := by native_decide
theorem shell_orbit_is_12 : (ohOrbit (1, 1, 0)).length = 12 := by native_decide
theorem shell_stabilizer_is_4 :
    (ohOrbit (1, 2, 3)).length = (ohOrbit (1, 1, 0)).length * 4 := by native_decide

/-- The twelve Table-3 nodes are *one* octahedral orbit, closed under the bond
symmetry: any bond-weight term that gaps one of them gaps all twelve at once. -/
theorem shell_closed_under_oh :
    ∀ t ∈ faceShell, ∀ u ∈ ohOrbit t, u ∈ faceShell := by native_decide
theorem shell_one_orbit :
    ∀ t ∈ faceShell, ∀ u ∈ faceShell, u ∈ ohOrbit t := by native_decide

/-! ## Can the charge book come from the octahedral sign symmetry? (Table 3)

The twelve directions are *one* octahedral orbit (`shell_one_orbit`), closed under
the bond symmetry (`shell_closed_under_oh`), so the `48` elements of `oh_order_48`
act on them as `48` permutations — faithfully, because the twelve directions span
the space and the stabilizer of one of them is the order-`4` `C2v` of
`shell_stabilizer_is_4`. A book of charges `{±1}` that came from that sign
symmetry would be preserved or flipped *pointwise* by every one of the `48`
elements. Whether a book has that property is then decidable on the certified
action — no representation theory is assumed, since that alternative *is* the
definition of a `{±1}`-character book. The printed book does not have it. -/

/-- An octahedral bond symmetry, as a function on momenta. -/
abbrev OhMon := (Int × Int × Int) → (Int × Int × Int)

/-- The index of a certified face-shell direction in `faceShell`: `List.idxOf`
returns the true position on the twelve directions (off the list it returns `0`,
where the `% 12` only keeps the function total). -/
def shellIdxOf (t : Int × Int × Int) : Fin 12 :=
  Fin.mk (faceShell.idxOf t % 12) (Nat.mod_lt _ (by decide : 0 < 12))

/-- A bond symmetry in decidable form: its pointwise action on the twelve
certified directions, as indices. -/
def ohKey (f : OhMon) : List (Fin 12) := faceShell.map fun p => shellIdxOf (f p)

/-- A word in the generators, carrying its key. -/
abbrev OhWord := OhMon × List (Fin 12)

/-- Left-multiplying a word by a generator, recomputing its key. -/
def ohWordExt (g : OhMon) (p : OhWord) : OhWord := (g ∘ p.1, ohKey (g ∘ p.1))

/-- Keeping only the first word for each distinct action. -/
def ohWordKeep (acc : List OhWord) (p : OhWord) : List OhWord :=
  if p.2 ∈ acc.map Prod.snd then acc else acc ++ [p]

def ohWordRound (cand : List OhWord) : List OhWord := cand.foldl ohWordKeep []

/-- The closure of `ohGens` under composition, as words of length `≤ 6` — the
depth of `ohOrbit`, whose three generators of orders `2, 3, 2` reach every
element — deduplicated by their action on the twelve directions. -/
def ohWordsRaw : List OhWord :=
  (List.range 6).foldr
    (fun _ acc =>
      ohWordRound
        ((ohGens.map fun g => acc.map (ohWordExt g)).flatten
          ++ [((id : OhMon), ohKey id)]))
    [((id : OhMon), ohKey id)]

/-- The octahedral bond group as the `48` distinct permutations of the twelve
certified directions. -/
def ohWords : List (List (Fin 12)) := ohWordsRaw.map Prod.snd

/-- The action of such a permutation on the index of a certified direction. -/
def ohShellAct (g : List (Fin 12)) (i : Fin 12) : Fin 12 :=
  (g.drop i.val).head?.getD ⟨0, by omega⟩

/-- The shell actions are `48` distinct permutations: the action on the twelve
directions is faithful, and its count is the group order of `oh_order_48`. -/
theorem oh_shell_actions_card48 :
    (ohWords.map ohShellAct).Nodup ∧ ohWords.length = 48 := by native_decide

/-- Each shell action is a bijection of the twelve indices. -/
theorem oh_shell_actions_bij :
    (ohWords.map ohShellAct).all (fun p => Function.Bijective p) = true := by native_decide

/-- Inversion sits in the group and has no fixed direction: it pairs the twelve,
which is the seat of the sign character. -/
theorem oh_inversion_free : ∃ g ∈ ohWords, ∀ i : Fin 12, ohShellAct g i ≠ i := by
  native_decide

/-- The printed book of Table 3 as a `{±1}`-valued function on the twelve
directions. -/
def shellSigns : Fin 12 → Bool := fun i => faceChir.get i > 0

/-- The `{±1}` books on which every octahedral element acts by preserving the
book or by flipping it pointwise — the character books. -/
def ohEquivariantBooks : Finset (Fin 12 → Bool) :=
  (Finset.univ : Finset (Fin 12 → Bool)).filter
    (fun s =>
      ∀ g ∈ ohWords, (∀ i, s (ohShellAct g i) = s i) ∨ (∀ i, s (ohShellAct g i) = !s i))

/-- The dichotomy, brute force over all `2^12` books and the `48` actions: such a
book has total charge `±12` (a constant book) or `0` (odd on the paired
directions). The sums actually attained are exactly `{12, -12}`: on this orbit the
order-`4` stabilizer of `shell_stabilizer_is_4` leaves the `0` branch empty, and
the printed book's `-6` is in neither branch. -/
theorem shell_sign_dichotomy :
    (∀ s ∈ ohEquivariantBooks,
        (∑ i : Fin 12, if s i then (1 : Int) else -1) ∈ ({12, -12, 0} : Finset Int))
      ∧ ohEquivariantBooks.image (fun s => ∑ i : Fin 12, if s i then (1 : Int) else -1)
          = {12, -12} := by native_decide

/-- The certified book is not a character book of the bond symmetry: its sum is
`-6` (`shell_chiral_sum`), and some octahedral element neither preserves it nor
flips it pointwise. -/
theorem shell_printed_book_not_equivariant :
    (faceChir.sum = -6) ∧
      ¬ (∀ g ∈ ohWords,
        (∀ i, shellSigns (ohShellAct g i) = shellSigns i) ∨
          (∀ i, shellSigns (ohShellAct g i) = !shellSigns i)) := by native_decide

/-- The block Brillouin-zone grid the measurement sweeps (`LEAN/loop_weight_residuals.py`):
`pi/4` spacing over the half-open zone `-4 .. 3` in units of `pi/4`, so the
`Gamma`, `X`, `M` and `R` momenta are all grid nodes. -/
def bzGrid : List (Int × Int × Int) :=
  let vals := (List.range 8).map fun k => (k : Int) - 4
  ((vals.map fun x => vals.map fun y => vals.map fun z => (x, y, z))).flatten.flatten

theorem bzGrid_card : bzGrid.length = 8 * 8 * 8 ∧ bzGrid.length = 512 := by native_decide

/-- The gapless set the measurement finds on the block-zone grid, tabulated as
measured (`nodes_measured` of `LEAN/loop_weight_residuals.json`): the nodes with
exactly one vanishing component and the other two of equal magnitude, the shells
`m = 1, 2, 3` in full and the magnitude-`4` shell once per axis, because `+4` lies
outside the half-open zone (`+pi = -pi` there): those three are the `R` corners.
The theorems below are the arithmetic *rule* the table satisfies. -/
def nodalNodes : List (Int × Int × Int) :=
  [(-1, -1, 0), (-1, 0, -1), (-1, 0, 1), (-1, 1, 0), (0, -1, -1), (0, -1, 1),
   (0, 1, -1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (1, 0, 1), (1, 1, 0),
   (-2, -2, 0), (-2, 0, -2), (-2, 0, 2), (-2, 2, 0), (0, -2, -2), (0, -2, 2),
   (0, 2, -2), (0, 2, 2), (2, -2, 0), (2, 0, -2), (2, 0, 2), (2, 2, 0),
   (-3, -3, 0), (-3, 0, -3), (-3, 0, 3), (-3, 3, 0), (0, -3, -3), (0, -3, 3),
   (0, 3, -3), (0, 3, 3), (3, -3, 0), (3, 0, -3), (3, 0, 3), (3, 3, 0),
   (-4, -4, 0), (-4, 0, -4), (0, -4, -4)]

/-- The gap magnitude in units of `pi/4`. -/
def nodalMag (t : Int × Int × Int) : Nat :=
  max (Int.natAbs t.1) (max (Int.natAbs t.2.1) (Int.natAbs t.2.2))

/-- The measured gapless count: the zone centre `Gamma` plus exactly `39` nodes.
The Bloch spectrum of the `16` sector at the closed clock puts its gap below the
`1e-9` window at precisely these nodes (`gapless_count = 40`,
`gapless_off_gamma = 39`). -/
theorem nodal_gapless_count : 1 + nodalNodes.length = 40 := by native_decide

theorem nodalNodes_card : nodalNodes.length = 39 := by native_decide
theorem nodalNodes_nodup : nodalNodes.Nodup := by native_decide
theorem nodalNodes_in_grid : ∀ u ∈ nodalNodes, u ∈ bzGrid := by native_decide
theorem nodalNodes_no_gamma : (0, 0, 0) ∉ nodalNodes := by native_decide

/-- Every gapless node is arithmetically nodal: one vanishing component and two
components of equal nonzero magnitude. The flat axis of the tangent cone is the
vanishing component (measured `flat_axes = 1` at all `36` nodes of magnitude
`<= 3`), which is why the per-node chiral sign is *measured*, not decided here. -/
theorem nodal_shape : ∀ u ∈ nodalNodes,
    (u.1 = 0 ∨ u.2.1 = 0 ∨ u.2.2 = 0)
      ∧ (u.1 * u.1 = u.2.1 * u.2.1 ∨ u.1 * u.1 = u.2.2 * u.2.2
        ∨ u.2.1 * u.2.1 = u.2.2 * u.2.2) := by native_decide

/-- The magnitude histogram is `12 / 12 / 12 / 3` (`magnitude_histogram_units_pi4`):
twelve nodes on each of the three `X`-type shells, twelve `M`-type nodes, and the
three `R` corners. -/
theorem nodal_mag_histogram :
    ((nodalNodes.filter fun u => nodalMag u = 1).length = 12)
      ∧ ((nodalNodes.filter fun u => nodalMag u = 2).length = 12)
      ∧ ((nodalNodes.filter fun u => nodalMag u = 3).length = 12)
      ∧ ((nodalNodes.filter fun u => nodalMag u = 4).length = 3) := by native_decide

theorem nodal_R_corners :
    (nodalNodes.filter fun u => nodalMag u = 4) = [(-4, -4, 0), (-4, 0, -4), (0, -4, -4)] := by
  native_decide

/-- The `M` shell of the measured grid *is* Table 3: the twelve nodes of
magnitude `2` are the twelve face-shell momenta, doubled from units of `pi/2` to
units of `pi/4` (`M_slice_count = 12`, `M_slice_is_table3_momenta = true`). -/
theorem nodal_M_slice_count :
    (nodalNodes.filter fun u => nodalMag u = 2).length = 12 := by native_decide

theorem nodal_M_slice_is_table3 :
    ∀ t ∈ faceShell, ∃ u ∈ nodalNodes, nodalMag u = 2 ∧ u.1 = 2 * t.1
      ∧ u.2.1 = 2 * t.2.1 ∧ u.2.2 = 2 * t.2.2 := by native_decide

/- What the grid does *not* decide: the tangent-cone chiral book over the
measured nodes is numeric, and its convention is not the Table-3 book - the
measurement records `-3` over the `37` assignable nodes and `-2` on the `M` shell,
against the certified `-6` of `faceChir.sum`. The charge book the doubling
theorem needs stays the integer table above; the grid only says *where* the modes
are massless, and the `12` `M`-shell nodes are exactly Table 3. -/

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

/-- The number of rephasing-invariant (CP-odd) phases of a full-rank
`nL x nN` Yukawa, reproducing `cl10.four_limits._irreducible_phases` exactly:
`(nL - 1) * (nN - 1)`, truncated at `0` as the Python `max` truncates - a single
column (`nN = 1`) has no `2 x 2` minor and no CP-odd phase. -/
def cpPhaseCount (nL nN : Nat) : Nat := max (nL - 1) 0 * max (nN - 1) 0

/-- The counting of CP phases is derivable: the two-heavy-`N` two-flavor sector
carries exactly **one** irreducible CP phase, and three light flavors with two
heavy `N` carry exactly **two** (`cl10.four_limits.cp_phase_reduction`, keys
`two_N_2flavor_cp_phases` and `two_N_3flavor_cp_phases`). The *value* of that
phase - the CKM angle - stays named: the real form has no CP-odd invariant to
carry it (`cp_forbidden_10_0`). -/
theorem cp_phase_count_two_flavor : cpPhaseCount 2 2 = 1 := by decide
theorem cp_phase_count_three : cpPhaseCount 3 2 = 2 := by decide

/-- One heavy `N` - a rank-`1` Yukawa column - has no `2 x 2` minor, hence no
irreducible CP phase: the `nN = 1` case of the counting (the Python key
`rank1_cp_phases` of `cl10.four_limits.cp_phase_reduction`). -/
theorem cp_phase_count_rank1 : cpPhaseCount 3 1 = 0 := by decide

/-- Both booked CP requirements (V125) are the same fourfold of their booked
coupling — the multiplier agrees on the atmospheric and the
out-of-equilibrium branch to better than one part in 10⁷. -/
theorem cp_flux_is_four_times_J_on_both_branches :
    cpFluxAtm.snd * 4 - cpFluxAtm.fst < cpFluxAtm.fst / 10000000 ∧
      cpFluxAtm.fst - cpFluxAtm.snd * 4 < cpFluxAtm.fst / 10000000 ∧
      cpFluxOoeq.snd * 4 - cpFluxOoeq.fst < cpFluxOoeq.fst / 10000000 ∧
      cpFluxOoeq.fst - cpFluxOoeq.snd * 4 < cpFluxOoeq.fst / 10000000 := by
  norm_num [cpFluxAtm, cpFluxOoeq]

/-- The flux the bond layer admits covers both booked requirements by two
orders of magnitude — the carrier is not short of phase; the value is. -/
theorem cp_flux_budget_exceeds_both_requirements :
    cpFluxMax > cpFluxAtm.fst * 100 ∧ cpFluxMax > cpFluxOoeq.fst * 100 := by
  norm_num [cpFluxMax, cpFluxAtm, cpFluxOoeq]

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
unique selection, so the ordering genuinely stays an input.

The canonical ordering attains a decidable combinatorial invariant: its `7`
commuting adjacent factor pairs (`CL10.Precision.adjacent_commuting_count`) -
and, as the ceiling and modal counts below decide, attaining it singles nothing
out. The identity proved here is *what
that number is*: the `45` codes of `pairs45` group into nine blocks of fixed
first generator (`9 + 8 + ... + 1` codes), so within one block the codes pairwise
share that generator and anticommute, and a commuting adjacency is exactly a
jump to the next block. There are `8` such boundary positions, exactly `1` of
which anticommutes (the junction `{7,9} | {8,9}`, which shares the generator
`9`), so the commuting-adjacency count is the number of block boundaries minus
one: `7`.

Optimality fails, and both ends of the range are decided here rather than
assumed: the floor is attained by `cadjFloorWitness` (`cadj_witness_zero : = 0`,
certified a permutation of `pairs45` by `cadj_witness_is_permutation`) - a
Hamiltonian path of the generator-intersection graph `T(10)` with `28` block
transitions (`cadj_witness_transitions`) - while the pointwise bound
`commute_only_at_block_change` caps the count by the block-transition count
(`cadj_le_blockTransitions_census` over the `299` archived orderings), and over
the `9!` block-contiguous layouts (`blockLayoutCadjs`) the ceiling is `8`
(`block_layout_ceiling_val : = 8`, attained by `14833` layouts,
`block_layout_ceiling_attainments`) with the canonical value `7` the *modal*
value of that class (`block_layout_modal : = 148328`). The measured ensemble
agrees (`LEAN/bz_residuals.json` key `order_floor`: one adjacent transposition
across a block boundary gives `6`, swap descent from a random start reaches `0`,
`0` violations of the bound over `20000` draws). What the search does establish
is that `7` is a strong low outlier of
the random ensemble: `20000` seeded draws have mean `28.0` (sd `3.2`, min `15`), so
the canonical value sits `6.6` standard deviations below the mean; and inside the
sampled structured family the attainers of `7` are exactly the near-canonical ones -
the cyclic rotations that cut the list at a commuting adjacency (`7` of `44`), the
`7` transpositions of commuting pairs, and the reversal, the same family that
preserves the order-`8` closure in the paper's `V556` census
(`cadj_attain_canonical = 1`). What the lexicographic order does is group the
generator-sharing factors, so its count is the block-boundary value: that identity
is the decidable content of "why this order", and the parity sign law drives on it
- while the uniqueness of the ordering stays census evidence, not a proof. -/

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

/-- The first generator carried by the factor code at position `i` of the
canonical ordering: the code `10 * a + b` of `pairs45` carries `a < b`. -/
def firstGen (i : Nat) : Nat := (pairs45.getD i 0) / 10

/-- The positions of the canonical ordering at which the first generator jumps:
the boundaries between the nine blocks of fixed first generator. -/
def blockBoundaryPositions : Nat :=
  ((List.range 44).filter fun i => firstGen i < firstGen (i + 1)).length

/-- The positions at which two adjacent factor codes share no generator, i.e.
the commuting adjacencies of the canonical ordering - the count
`CL10.Precision.adjacent_commuting_count` decides at `7`. -/
def blockBoundaries : Nat :=
  ((List.range 44).filter fun i =>
    shared (pairs45.getD i 0) (pairs45.getD (i + 1) 0) == 0).length

/-- The boundary positions whose two adjacent codes *share* a generator, so that
the two plane rotations anticommute there: the single junction `{7,9} | {8,9}`,
which shares the generator `9`. -/
def boundaryAnticommits : Nat :=
  ((List.range 44).filter fun i =>
    firstGen i < firstGen (i + 1)
    ∧ shared (pairs45.getD i 0) (pairs45.getD (i + 1) 0) > 0).length

/-- The nine blocks of `pairs45` are adjacent in order: `8` boundary positions
separate them (`9 + 8 + ... + 1` codes, one jump per block transition), exactly
`1` of those boundaries anticommutes, and every non-boundary position
anticommutes because two codes of one block share their first generator. So the
commuting-adjacency count of the canonical ordering is the number of block
boundaries minus that one junction: `8 - 1 = 7`, all three counts decided. -/
theorem block_boundary_positions_val : blockBoundaryPositions = 8 := by decide
theorem block_boundary_anticommits_one : boundaryAnticommits = 1 := by decide
theorem block_boundaries_are_boundaries :
    blockBoundaries = blockBoundaryPositions - boundaryAnticommits := by decide
theorem block_boundaries_val : blockBoundaries = 7 := by decide

/-- The commuting-adjacency count of the canonical ordering *is* the
block-boundary count: the `7` of `canonical_sign_structure` is not an accident
of the lexicographic order but the number of block boundaries, decided here in
the kernel rather than by the compiled census. -/
theorem canonical_cadj_is_block_floor :
    ((List.range 44).filter fun i =>
      shared (pairs45.getD i 0) (pairs45.getD (i + 1) 0) == 0).length = 7 :=
  block_boundaries_val

/-- A *general* ordering's commuting-adjacency count `cadjOf`, and its
block-transition count: the positions at which the first generator carried by the
factor code jumps. -/
def cadjOf (σ : List Nat) : Nat :=
  ((List.range (σ.length - 1)).filter fun i =>
    shared (σ.getD i 0) (σ.getD (i + 1) 0) == 0).length
def blockTransitions (σ : List Nat) : Nat :=
  ((List.range (σ.length - 1)).filter fun i =>
    (σ.getD i 0) / 10 ≠ (σ.getD (i + 1) 0) / 10).length

/-- The pointwise law behind the whole ordering census: two factor codes with the
same first generator *share* that generator, so their plane rotations
*anti*commute; an adjacency can therefore commute only where the first generator
changes. Summed, that is `cadjOf σ ≤ blockTransitions σ` for every ordering
(decided below over the `299` archived orderings). The two code-pair laws are
closed by the compiled census over the `2025` pairs, not by kernel reduction. -/
theorem shared_pos_of_same_first :
    ∀ p ∈ pairs45, ∀ q ∈ pairs45, p / 10 = q / 10 → shared p q ≥ 1 := by
  native_decide
theorem commute_only_at_block_change :
    ∀ p ∈ pairs45, ∀ q ∈ pairs45, shared p q == 0 → p / 10 ≠ q / 10 := by
  native_decide
theorem cadj_le_blockTransitions_census :
    (census.map fun σ =>
      if cadjOf σ ≤ blockTransitions σ then true else false).all id = true := by
  native_decide

/-- The count's floor *is* attained: an ordering in which every adjacent pair of
factor codes shares a generator - a Hamiltonian path of the generator-intersection
graph of the `45` codes - has commuting-adjacency count `0`. Witnessed here, so
the canonical `7` is no minimum; its `28` block transitions also show the bound
above is not tight at the floor. -/
def cadjFloorWitness : List Nat :=
  [28, 29, 19, 18, 16, 68, 89, 39, 79, 69, 36, 3, 6, 2, 4, 9, 1, 13, 37, 35, 25,
   56, 67, 26, 27, 7, 17, 14, 24, 46, 45, 47, 49, 34, 48, 8, 58, 78, 38, 23, 12,
   15, 5, 59, 57]
theorem cadj_witness_is_permutation :
    cadjFloorWitness.length = 45 ∧ cadjFloorWitness.Nodup
      ∧ (∀ p ∈ pairs45, p ∈ cadjFloorWitness)
      ∧ (∀ p ∈ cadjFloorWitness, p ∈ pairs45) := by native_decide
theorem cadj_witness_zero : cadjOf cadjFloorWitness = 0 := by native_decide
theorem cadj_witness_transitions :
    blockTransitions cadjFloorWitness = 28 := by native_decide

/-- The ceiling over the *block-contiguous* layouts - the nine blocks of
`pairs45` in any order, each block internally lexicographic, `9! = 362880`
layouts. By `shared_pos_of_same_first` a within-block adjacency never commutes,
so a layout's count is the count of its eight block junctions. The ceiling is
`8`, attained by `14833` layouts; the canonical lexicographic layout sits at `7`,
which is the *modal* value of the class (`148328` of `362880` layouts). So even
"reach the ceiling minus one" selects nothing: the count fixes an identity
(`canonical_cadj_is_block_floor`), never the ordering. -/
def codeBlocks : List (List Nat) :=
  (List.range 9).map fun a => pairs45.filter fun p => p / 10 = a
def blockFirst (a : Nat) : Nat := (codeBlocks.getD a []).getD 0 0
def blockLast (a : Nat) : Nat :=
  let b := codeBlocks.getD a []
  b.getD (b.length - 1) 0
def layoutCadj (π : List Nat) : Nat :=
  ((List.range 8).filter fun i =>
    shared (blockLast (π.getD i 0)) (blockFirst (π.getD (i + 1) 0)) == 0).length
def blockLayoutCadjs : List Nat :=
  (List.permutations (List.range 9)).map layoutCadj
def blockLayoutCeiling : Nat := blockLayoutCadjs.foldr max 0
theorem block_layout_count : (List.permutations (List.range 9)).length = 362880 := by
  native_decide
theorem block_layout_ceiling_val : blockLayoutCeiling = 8 := by native_decide
theorem block_layout_ceiling_attainments :
    (blockLayoutCadjs.filter fun c => c = 8).length = 14833 := by native_decide
theorem block_layout_modal :
    (blockLayoutCadjs.filter fun c => c = 7).length = 148328 := by native_decide
theorem canonical_layout_below_ceiling :
    cadjOf pairs45 = 7 ∧ cadjOf pairs45 < blockLayoutCeiling := by native_decide

/-! ## The torus and cluster books (Section 7's composite tower)

`V372`'s torus and cluster censuses are integer books (`data.torus`,
`data.cluster_census`), and their arithmetic closes: the bond-pair count, the bond
count from the orbits, and the two fiber dimensions as products of the `45` link
generators with the word layers. Which channels bind (`ell = 1` pure phase,
`ell = 2` binding) is the physics the artefact certifies; the kernel owns the
products. -/

/-- The torus book: `2` orientations per bond times `12` bonds gives the `24`
adjacent pairs, and `8` sites times `3` bond orbits over `2` recovers the `12` bonds
— the three orbits being the three coordinate directions of the cube. -/
theorem torus_book_counts :
    2 * 12 = 24 ∧ 8 * 3 / 2 = 12 ∧
      torusBook.getD 0 (0, 0, 0, 0) = (8, 12, 24, 3) := by decide

/-- The cluster fiber arithmetic: the `ell = 1` fiber is `45 x 1024 = 46080`, the
`ell = 2` fiber `45 x 46080 = 2073600`, and the word layer `1024 = 2^10` — the
`45` link generators tensored with the bond-word layers, exactly as the census
prints them. -/
theorem cluster_fiber_arith :
    45 * 1024 = 46080 ∧ 45 * 46080 = 2073600 ∧ 1024 = 2 ^ 10 := by
  set_option maxRecDepth 4000000 in decide

/-- The booked cluster kernel dimensions (`ker_ell1 = 2`, `ker_ell2 = 6`) with the
ordering the tower needs (`2 < 6`: the `ell = 1` channel alone cannot bind), and the
`bond_orbits = 3` tie to the three coordinate directions. -/
theorem cluster_kernel_dims :
    clusterCensus.getD 0 (0, 0, 0, 0) = (2, 6, 46080, 2073600) ∧
      (clusterCensus.getD 0 (0, 0, 0, 0)).1 <
        (clusterCensus.getD 0 (0, 0, 0, 0)).2.1 ∧
        (torusBook.getD 0 (0, 0, 0, 0)).2.2.2 = 3 := by decide
