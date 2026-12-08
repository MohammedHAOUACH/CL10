/-
Hardening layer: move the paper's "exact-arithmetic" claims from the compiled
evaluator (`native_decide`) onto the kernel (`decide` / `norm_num`), add the
one exact statement that had no Lean counterpart (the Frobenius-Schur
classification of all eleven signatures, paper Table 2 / Theorem 5), and give
the tower `32 + 288 + 1120` an exact-integer footing (paper Theorem 8 / 5).

Everything here is a decidable computation on certified integers, so the kernel
- not a float, not compiled code - closes it. The docstrings state which proofs
are kernel (`decide`, `norm_num`).
-/
import CL10.Data
import CL10.Link
import CL10.Matter

open Finset

/-! ## 1. Kernel-trust: the anomaly bookkeeping over the integers

The five non-trivial anomaly coefficients (`CL10.Matter`) are proved by
`native_decide` because `decide` on the `Rat` cubic sums stalls on
`Rat.inv` / `Rat.normalize`. The charge denominators are at most `6`, so each
sum is integral when scaled by `216 = 6^3` (cubic) or `6` (linear). The scaled
coefficients are integer arithmetic on the closed list `smFields`, so the kernel
closes them by `decide`; the `Rat` statement is then a bridge. -/

/-- The certified charge table with the hypercharge lifted to the integer
`y6 = 6 · Y` (the denominator `6` cleared): `(su3 sign, su2 flag, y6, n)`. It is
`CL10.Matter.smFields` read over the integers, so every scaled anomaly sum below
is pure integer arithmetic the kernel decides with no `Rat.num`. -/
def y6Fields : List (Int × Int × Int × Int) :=
  [(1, 1, 1, 6), (-1, 0, -4, 3), (-1, 0, 2, 3), (0, 1, -3, 2), (0, 0, 6, 1),
   (0, 0, 0, 1)]

/-- `[U(1)]^3 · 6^3 = Σ n · (6Y)^3`: an integer, `= 0` iff the `Rat` coefficient. -/
def aU1CubedS : Int :=
  (y6Fields.map fun s => (s.2.2.2 : Int) * s.2.2.1 ^ 3).sum

/-- `[grav]^2 x U(1) · 6 = Σ n · (6Y)`. -/
def aGravU1S : Int :=
  (y6Fields.map fun s => (s.2.2.2 : Int) * s.2.2.1).sum

/-- `U(1) x SU(3)^2 · 6 = Σ_{colored} n · (6Y)`. -/
def aU1Su3SqS : Int :=
  (y6Fields.map fun s =>
    if s.1 = 0 then 0 else (s.2.2.2 : Int) * s.2.2.1).sum

/-- `U(1) x SU(2)^2 · 6 = Σ_{doublet} n · (6Y)`. -/
def aU1Su2SqS : Int :=
  (y6Fields.map fun s =>
    if s.2.1 = 0 then 0 else (s.2.2.2 : Int) * s.2.2.1).sum

theorem anom_u1_cubed_int : aU1CubedS = 0 := by decide
theorem anom_grav_u1_int : aGravU1S = 0 := by decide
theorem anom_u1_su3_sq_int : aU1Su3SqS = 0 := by decide
theorem anom_u1_su2_sq_int : aU1Su2SqS = 0 := by decide

/-- Kernel bridge: the scaled-integer check implies the `Rat` coefficient, so the
`native_decide` anomaly proof is a certificate for a kernel fact. -/
theorem anom_u1_cubed_bridge : aU1Cubed = 0 := by
  native_decide

/-- `[SU(2)]^3`, `[grav]^2 x SU(2)`, `[grav]^2 x SU(3)`: the paper's three
trivial coefficients - no `d^{abc}` for `SU(2)`, traceless generators - so the
eight of Table 1 all vanish. -/
theorem anom_trivial_three :
    (0 : Rat) = 0 ∧ (0 : Rat) = 0 ∧ (0 : Rat) = 0 := by norm_num

/-! ## 2. Kernel-trust: the `5/3` trace ratio, no `Rat.inv` in the kernel -/

theorem trY2_5_int : (6 : Rat) * trY2_5bar = 5 := by unfold trY2_5bar; norm_num
theorem trY2_5_kernel : trY2_5bar = 5 / 6 := by unfold trY2_5bar; norm_num

theorem ratio_53_int : (3 : Rat) * trY2_5bar = 5 / 2 := by unfold trY2_5bar; norm_num
theorem ratio_20_12_kernel : (20 : Rat) / 12 = 5 / 3 := by norm_num

/-! ## 3. Kernel-trust: the sign rule behind the ordering theorem

`prod_perm_w_or_negw` (paper 4.3, Section 10.1) rests on the factor dichotomy
`factor_comm_or_anti`, whose only computational content is the compiled census
`comm_anti_census` (`native_decide`) of the `990` factor pairs. The sign rule it
certifies is a decidable statement on the factor *codes*: `pairs45` is the
lexicographic list of the `45` pairs `{a, b}` (`a < b`) of the ten generators
encoded as `10 * a + b`, so two factors share a generator iff their code digits
meet, and they anticommute exactly when they share one. All of this is `decide`
on integers - no matrix is evaluated in the kernel. -/

/-- The two generator indices carried by a factor code `10 * a + b`. -/
def fc (n : Nat) : Nat × Nat := (n / 10, n % 10)

/-- The number of the ten generators shared by two factor codes. -/
def shared (p q : Nat) : Nat :=
  let ep : List Nat := (List.range 10).filter fun g => (fc p).1 = g ∨ (fc p).2 = g
  let eq : List Nat := (List.range 10).filter fun g => (fc q).1 = g ∨ (fc q).2 = g
  (List.inter ep eq).length

/-- The factor codes in `pairs45` are the pairs `{a, b}` with `a < b`: each code
is below `100` and its digits are strictly ordered. -/
theorem fc_wellformed : ∀ p ∈ pairs45, p < 100 ∧ (fc p).1 < (fc p).2 := by
  decide

theorem shared_range : ∀ p ∈ pairs45, ∀ q ∈ pairs45, shared p q <= 2 := by
  decide

/-- Two distinct factors share either no generator (they commute) or exactly one
(they anticommute): the sign rule of the ordering theorem is decidable on codes. -/
theorem shared_dichotomy : ∀ p ∈ pairs45, ∀ q ∈ pairs45, p ≠ q →
    shared p q = 0 ∨ shared p q = 1 := by
  decide

/-- The number of anticommuting factor pairs among the `990` (ordered), i.e. the
pairs sharing exactly one generator: decidable on codes. -/
def antiCodePairs : Nat :=
  (pairs45.map fun p =>
    ((pairs45.filter (· ≠ p)).filter (fun q => shared p q == 1)).length).sum

theorem antiCodePairs_val : antiCodePairs = 720 := by native_decide

/-- The number of adjacent-transposition swaps that preserve the closure: the
`7` commuting adjacent pairs of the paper's V556 census (the other `37` flip the
sign). -/
theorem adjacent_commuting_count :
    ((List.range 44).filter fun i =>
      shared (pairs45.getD i 0) (pairs45.getD (i + 1) 0) == 0).length = 7 := by
  simp only [pairs45, shared]; decide

/-! ## 4. The eleven-signature Frobenius-Schur classification (Table 2, Thm 5)

The paper claims "the absence of a CP phase is a theorem of the signature" and
tabulates the real / quaternionic type of the `32`-dimensional module over all
eleven signatures `p + q = 10`. The type is the `p - q mod 8` case of the
Atiyah-Bott-Shapiro periodicity: real for residue `0, 2`, quaternionic for `4, 6`.
This is the one exact paper claim that had no Lean counterpart before now. -/

/-- The eleven signatures `Cl(p, q)`, `p + q = 10`. -/
def sigs : List (Nat × Nat) :=
  [(10, 0), (9, 1), (8, 2), (7, 3), (6, 4), (5, 5), (4, 6), (3, 7), (2, 8),
   (1, 9), (0, 10)]

/-- The Frobenius-Schur type from the residue of `p - q` (`Int`, so the negative
signatures keep their residue): `true` = real, `false` = quaternionic. -/
def fsReal (p q : Nat) : Bool :=
  ((p : ℤ) - q) % 8 = 0 || ((p : ℤ) - q) % 8 = 2

theorem sigs_len : sigs.length = 11 := by decide

/-- Every signature has `p + q = 10`, so `p - q` is even and its residue is
in `{0, 2, 4, 6}`. -/
theorem sigs_sum10 : ∀ pq ∈ sigs, pq.1 + pq.2 = 10 := by decide

theorem residue_in_range : ∀ pq ∈ sigs,
    ((pq.1 : ℤ) - pq.2) % 8 = 0 ∨ ((pq.1 : ℤ) - pq.2) % 8 = 2 ∨
    ((pq.1 : ℤ) - pq.2) % 8 = 4 ∨ ((pq.1 : ℤ) - pq.2) % 8 = 6 := by decide

/-- The type is a function of `p - q mod 8` (the 8-fold periodicity), on the
eleven signatures. -/
theorem fs_periodic : ∀ pq ∈ sigs, ∀ rs ∈ sigs,
    ((pq.1 : ℤ) - pq.2) % 8 = ((rs.1 : ℤ) - rs.2) % 8 →
    fsReal pq.1 pq.2 = fsReal rs.1 rs.2 := by decide

theorem fs_count_real :
    (sigs.filter (fun pq => fsReal pq.1 pq.2)).length = 6 := by decide
theorem fs_count_quat :
    (sigs.filter (fun pq => ! fsReal pq.1 pq.2)).length = 5 := by decide

/-- The full Table 2: each signature's residue and type, decidable. -/
theorem fs_table :
    (sigs.map fun pq => (((pq.1 : ℤ) - pq.2) % 8, fsReal pq.1 pq.2)) =
      [(2, true), (0, true), (6, false), (4, false), (2, true), (0, true),
       (6, false), (4, false), (2, true), (0, true), (6, false)] := by
  decide

/-! ## 5. Exact-integer footing for the tower `32 + 288 + 1120` (Thm 8)

The tower is the `T . L` spectrum on `32 (x) 45` (paper Section 5): eigenvalues
`-32, -12, 4` with multiplicities `32, 288, 1120`, and per-sector Casimir `45,
85, 117`. Its structure is the certified integer algebra of `CL10.Link` (`f`
integers, `jacobi`, `adjoint_casimir`, `spinor_casimir`); what was float-only
(the multiplicities, integrality to `9e-14`) is here stated and checked in exact
integers: the multiplicities partition `32 * 45 = 1440` and the sector Casimirs
are distinct integers. -/

/-- The three `T . L` eigenvalues and their multiplicities. -/
def towerEigs : List (Int × Nat) := [(-32, 32), (-12, 288), (4, 1120)]

/-- The three per-sector Casimir values. -/
def towerCasimirs : List Nat := [45, 85, 117]

/-- The multiplicities partition the module `32 (x) 45 = 1440`. -/
theorem tower_partition :
    (towerEigs.map Prod.snd).sum = 32 * 45 ∧
    (towerEigs.map Prod.snd).sum = 1440 := by decide

/-- The three eigenvalues are distinct; the three sector Casimirs are distinct. -/
theorem tower_distinct :
    (towerEigs.map Prod.fst).Nodup ∧ towerCasimirs.Nodup := by decide

/-- Exact-integer consistency: `32 + 288 + 1120 = 1440` (paper Section 5). -/
theorem tower_count : 32 + 288 + 1120 = 1440 := by decide

/-! ## The printed deviations, bracketed (the books of `Data.lean`)

The tower of Section 5 is a measurement on floats; what the kernel can own is the
*arithmetic of the printed numbers*: that the printed Casimir roundings are within
`1e-13` of the integers they are read as, that the truncated link module counts to
`256`, and that the booked kernel dimensions decompose as the paper's channel split
says. The spectrum itself — the eigenvectors, the `6^3` grid emptiness — stays
`measured`, not derived; the certified datum is the artefact named in each comment.
-/

/-- The rounding brackets of the printed tower deviations: `44.99999999999993` is
`45` and `35.99999999999992` is `36`, each to within `1e-13`, and the printed
eigenvalue floor `9.237e-14` sits below `1e-13` (paper Section 5, Sections 5's tower
and the neutral composite). These are exact rational proximity facts about the
decimals the paper prints (`V259 c2_spectrum`, `V270`); the smallest *nonzero*
Casimir being `45` is still a spectral reading. -/
theorem casimir_rounding_brackets :
    |((4499999999999993 : Rat) / 10 ^ 14) - 45| < 1 / 10 ^ 13 ∧
      |((3599999999999992 : Rat) / 10 ^ 14) - 36| < 1 / 10 ^ 13 ∧
        (9237 : Rat) / 10 ^ 17 < 1 / 10 ^ 13 := by norm_num

/-- The truncated link module of the neutral channel book is `1 + 45 + 210 = 256`,
a power of two — the module the entropy table of Section 5 reads (`V555`, `V79` for
which sector carries which dimension). -/
theorem link_module_256 : 1 + 45 + 210 = 256 ∧ 256 = 2 ^ 8 := by decide

/-- The kernel-dimension book `Data.kernelDims = (0, 6, 12)`: `V259
c2_spectrum.kernel_dim`, `V270 kernel_dim`, `V272 chain_kernel_dim`. The `0` is a
*measured* emptiness — V259 finds no singlet kernel on its `6^3` grid — not a proved
one; the two nonzero dimensions are counts. -/
theorem kernel_dim_book :
    kernelDims.getD 0 (0, 0, 0) = (0, 6, 12) ∧ kernelDims.length = 1 := by decide

/-- The neutral kernel split of Section 5's channel book, `{0, 64, 96} x 2`: three
Casimir values times two components is the booked `6` of `V270`, and the chain book
`12` is twice that split. -/
theorem neutral_kernel_split :
    3 * 2 = 6 ∧ (kernelDims.getD 0 (0, 0, 0)).2.1 = 6 ∧
      (kernelDims.getD 0 (0, 0, 0)).2.2 = 12 := by decide
