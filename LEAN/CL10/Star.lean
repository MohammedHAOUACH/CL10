/-
The moment hierarchy of the certified jump star (paper
`doc/paper_exact.md` §4.5; experiment `V571_etoile_sextique`, status
`ETOILE-SEXTIQUE-CONSIGNEE`).

The star is the certified transport book: the six signed axes at
squared length `1` carried at weight `1`, the twelve face diagonals of
`Openings.faceShell` at squared length `2` carried at weight `2`, and
the eight corners at squared length `3` carried at weight `0`. The
declared weight `2` equalizes the normalized quartic moment
(`Remedy.quartIso_improved`); this module decides where the
directional anisotropy of the transport law actually lands.

Each moment `M_d(e) = (sum_v w_v (v.e)^d / |v|^d) / (e.e)^(d/2)` is
read through a CLEARED-DENOMINATOR integer: the shell values `|v|² ∈
{1, 2, 3}` divide `N_d = 6, 36, 216` for `d = 2, 4, 6`, so

    mom_d e = sum_v w_v (v.e)^d · (N_d / |v|^d)  ∈ ℤ,
    M_d(e) = mom_d e / (N_d · (e.e)^(d/2)),

and every reading below is an exact-integer identity decided by the
kernel — no compiled evaluator, no floats, and no `Rat` division in
the final equalities (kernel `decide` gets stuck on the numerator
accessor of a `Rat` division chain; integer arithmetic does not).

The decided hierarchy:

* degree 2: isotropic — the weighted second-moment tensor is exactly
  `10 δ_ij` (`star_deg2_tensor`), and `mom2` equals `60 · (e.e)` on
  the whole `{0,1,2}³ \ {0}` grid (`star_m2_isotropic`);
* degree 4: isotropic — `mom4` equals `216 · (e.e)²` on the same grid
  (`star_m4_isotropic`); the axes-only star reproduces the companion's
  anisotropic anchor `(2, 1, 2/3)` (`star_m4_axial`);
* degree 6: ANISOTROPIC — the cleared values `864, 8208, 22032,
  120960` (`star_m6_values`), the closed `O_h` identity
  `sum_v w_v (v.e)⁶ / |v|⁶ = 15 (e.e) (sum e_i⁴) - 11 sum e_i⁶` as
  `mom6 e · (e.e)³ = 216 · sexticForm e`, verified on all `26` grid
  points (`star_sextic_identity`), and the anisotropy ratios `18/17`
  (axis over body) and `171/136` (face over body) in cross-multiplied
  integer form (`star_m6_ratios`).

Physics: with weights `(1, 2, 0)` the first direction-dependent
correction to the star's dispersion law is the SIXTH moment — the
Lorentz-anisotropic residual of the transport is suppressed by two
powers of the lattice scale beyond the quartic, with the decided
axis/body ratio `18/17` replacing "isotropic" at that order.

The star reads `Openings.faceShell` itself, so nothing is re-typed
(`star_face_is_faceShell`).
-/
import CL10.Openings

/-! ## The star -/

/-- The six signed axes. -/
def starAx : List (Int × Int × Int) :=
  [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

/-- The eight corners. -/
def starCoin : List (Int × Int × Int) :=
  [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1),
    (-1, 1, 1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1)]

/-- The weighted star: `(v, w)` with the axes at `1`, the face shell of
`Openings.faceShell` at `2`, the corners at `0` — `V571`'s P1 book:
`26` directions, squared-length spectrum `[1, 2, 3]`. -/
def star : List ((Int × Int × Int) × Int) :=
  (starAx.map fun v => (v, 1)) ++
    (faceShell.map fun v => (v, 2)) ++ (starCoin.map fun v => (v, 0))

/-- The star has `26` directions; decided. -/
theorem star_length : star.length = 26 := by decide

/-- The face shell of the star IS `Openings.faceShell` at weight `2` —
the certified twelve-direction list itself, not a retyped copy. -/
theorem star_face_is_faceShell :
    (star.filter fun p => p.2 == 2).map Prod.fst == faceShell := by
  decide

/-- `|v|²`. -/
def lenSq (v : Int × Int × Int) : Int :=
  v.1 * v.1 + v.2.1 * v.2.1 + v.2.2 * v.2.2

/-- `v · e`. -/
def starDot (v e : Int × Int × Int) : Int := v.1 * e.1 + v.2.1 * e.2.1 + v.2.2 * e.2.2

/-- The three coordinates as a list. -/
def coords (v : Int × Int × Int) : List Int := [v.1, v.2.1, v.2.2]

/-- The cleared denominator per shell: `N_d / |v|^d` for `d = 2` —
`6` on the axes, `3` on the faces, `2` on the corners, `0` elsewhere. -/
def mult2 : Int → Int
  | 1 => 6
  | 2 => 3
  | 3 => 2
  | _ => 0

/-- The `d = 4` cleared denominator: `36, 9, 4`. -/
def mult4 : Int → Int
  | 1 => 36
  | 2 => 9
  | 3 => 4
  | _ => 0

/-- The `d = 6` cleared denominator: `216, 27, 8`. -/
def mult6 : Int → Int
  | 1 => 216
  | 2 => 27
  | 3 => 8
  | _ => 0

/-- The cleared degree-2 moment: `6 · (e.e) · M₂(e)`, an integer. -/
def mom2 (e : Int × Int × Int) : Int :=
  (star.map fun p => p.2 * starDot p.1 e * starDot p.1 e * mult2 (lenSq p.1)).sum

/-- The cleared degree-4 moment: `36 · (e.e)² · M₄(e)`. -/
def mom4 (e : Int × Int × Int) : Int :=
  (star.map fun p =>
    let d := starDot p.1 e
    p.2 * d * d * d * d * mult4 (lenSq p.1)).sum

/-- The cleared degree-6 moment: `216 · (e.e)³ · M₆(e)`. -/
def mom6 (e : Int × Int × Int) : Int :=
  (star.map fun p =>
    let d := starDot p.1 e
    p.2 * d * d * d * d * d * d * mult6 (lenSq p.1)).sum

/-- The axes-only cleared degree-4 moment — the companion's anisotropic
reading (`remedy_residuals.py`, `axial_star_anisotropy`). -/
def mom4Axial (e : Int × Int × Int) : Int :=
  (starAx.map fun v =>
    let d := starDot v e
    d * d * d * d * mult4 (lenSq v)).sum

/-- The test-grid of `{0,1,2}³ \ {0}` — `26` points spanning the
`O_h`-invariant forms of each degree. -/
def testGrid : List (Int × Int × Int) :=
  [(1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 2, 0), (0, 0, 1), (0, 0, 2),
    (1, 1, 0), (2, 1, 0), (1, 2, 0), (2, 2, 0),
    (1, 0, 1), (2, 0, 1), (1, 0, 2), (2, 0, 2),
    (0, 1, 1), (0, 2, 1), (0, 1, 2), (0, 2, 2),
    (1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2),
    (2, 2, 1), (2, 1, 2), (1, 2, 2), (2, 2, 2)]

/-! ## The four named test directions -/

def eAxis : Int × Int × Int := (1, 0, 0)
def eFace : Int × Int × Int := (1, 1, 0)
def eBody : Int × Int × Int := (1, 1, 1)
def eMixed : Int × Int × Int := (2, 1, 0)

/-! ## Degree 2: the tensor is exactly `10 δ_ij` -/

/-- The weighted second-moment tensor is `10` on the diagonal and `0`
off it — decided in cleared integer form `Σ_v w_v v_i v_j · (6/|v|²)
= 60 δ_ij`, all 9 entries. -/
theorem star_deg2_tensor :
    (List.range 3).all fun i =>
      (List.range 3).all fun j =>
        ((star.map fun p =>
            (coords p.1).getD i 0 * (coords p.1).getD j 0 * p.2 *
              mult2 (lenSq p.1)).sum) ==
          (if i = j then (60 : Int) else 0) := by
  decide

/-- Degree 2 is isotropic on the whole test grid: `mom2 e = 60 · e.e`,
i.e. `M₂ ≡ 10`, `26` decided checks. -/
theorem star_m2_isotropic :
    testGrid.all fun e => mom2 e == 60 * lenSq e := by
  decide

/-! ## Degree 4: the declared weight `2` equalizes the quartic -/

/-- Degree 4 is isotropic on the whole test grid: `mom4 e = 216 ·
(e.e)²`, i.e. `M₄ ≡ 6` — `Remedy`'s equalized quartic as a
moment-hierarchy statement, `26` decided checks. -/
theorem star_m4_isotropic :
    testGrid.all fun e => mom4 e == 216 * lenSq e * lenSq e := by
  decide

/-- The axes-only star is quartic-anisotropic with the companion's
anchor `(2, 1, 2/3)` (`remedy_residuals.py`, `axial_star_anisotropy`):
the cleared readings `(72, 144, 216, 1224)` on the four test
directions — normalized `(2, 1, 2/3, 34/25)`. -/
theorem star_m4_axial :
    [mom4Axial eAxis, mom4Axial eFace, mom4Axial eBody, mom4Axial eMixed] ==
      [72, 144, 216, 1224] := by
  decide

/-! ## Degree 6: the anisotropy lands here -/

/-- The booked sextic readings in cleared form: `M₆ = (4, 19/4, 34/9,
112/25)` on the four directions (`V571`'s P4 book), as
`mom6 = (864, 8208, 22032, 120960)`. -/
theorem star_m6_values :
    [mom6 eAxis, mom6 eFace, mom6 eBody, mom6 eMixed] ==
      [864, 8208, 22032, 120960] := by
  decide

/-- The closed `O_h` sextic form `15 (e.e) (sum e_i⁴) - 11 sum e_i⁶`. -/
def sexticForm (e : Int × Int × Int) : Int :=
  15 * lenSq e * ((coords e).map (fun x => x * x * x * x)).sum -
    11 * ((coords e).map (fun x => x * x * x * x * x * x)).sum

/-- The sextic identity `Σ_v w_v (v.e)⁶ / |v|⁶ = 15 (e.e)(Σ e⁴) - 11
Σ e⁶` in cleared integer form `mom6 e = 216 · sexticForm e` — a
degree-`6` `O_h` form in the span of `(e.e)(Σ e⁴)` and `Σ e⁶` (the
`(e.e)³` coefficient is exactly `0`), verified on every point of
`{0,1,2}³ \ {0}`: `26` exact integer checks, kernel-decided. -/
theorem star_sextic_identity :
    testGrid.all fun e => mom6 e == 216 * sexticForm e := by
  decide

/-- The booked anisotropy ratios, in cross-multiplied integer form:
`M₆(axis) / M₆(body) = 18/17` (with `(e.e)³`-scales `1` and `27`) and
`M₆(face) / M₆(body) = 171/136` (scales `8` and `27`). The first
direction-dependent correction to the certified transport law is the
sixth moment — and its size is this rational, not an unquantified
remainder. -/
theorem star_m6_ratios :
    17 * mom6 eAxis * 27 == 18 * mom6 eBody ∧
      136 * mom6 eFace * 27 == 171 * mom6 eBody * 8 := by
  decide

/-- The sextic is genuinely anisotropic: the cleared axis and body
readings, rescaled by their `(e.e)³`, differ (`23328 ≠ 22032`). -/
theorem star_m6_anisotropic : mom6 eAxis * 27 ≠ mom6 eBody := by
  decide

/-! ## The certified jump lengths of the star -/

/-- The star's jump lengths are exactly the certified `O_h`-improved
squared lengths `{1, 2, 3}` (`Remedy.hopLenSq_values`): every jump has
squared length `1`, `2` or `3`, and all three occur. -/
theorem star_jump_lengths :
    (star.map fun p => lenSq p.1).all
        (fun n => n == 1 || n == 2 || n == 3) &&
      [1, 2, 3].all (fun n => (star.map fun p => lenSq p.1).contains n) := by
  decide

/-- The counts per shell: `6` axes at squared length `1`, `12` face
diagonals at `2` (the certified `faceShell`), `8` corners at `3`. -/
theorem star_jump_counts :
    [(star.filter fun p => lenSq p.1 == 1).length,
      (star.filter fun p => lenSq p.1 == 2).length,
      (star.filter fun p => lenSq p.1 == 3).length] ==
      [6, 12, 8] := by
  decide
