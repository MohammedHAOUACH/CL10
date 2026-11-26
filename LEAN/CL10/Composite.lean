/-
The composite layer: Theorem 9 of the paper (`doc/paper_exact.md` §5) —
on the neutral kernel the Gauss-preserving composite Hamiltonian
`H = 1/2 C_2,link + g J.L` restricts to `H|ker = (1/2 - g) C_2,l|ker`
exactly, with the certified coupling `g = 1/5` the coefficient is the
printed `0.3`; the channel ladder is `0, 19.2, 28.8`; and on the singlet
pair the bond-current interaction is `-64 I_2` — the Casimir arithmetic
`-(C_2,J + C_2,L)/2 = -(64 + 64)/2 = -64` behind the measured
`-64.00000000000007`.

The measured float identities (defects `1.8e-14`, `8.8e-14`) are certified
by V269/V271; this file states the exact rational arithmetic they measure.
-/
import Mathlib

/-- The certified bond-current coupling `g = 0.2`. -/
def g : Rat := 1 / 5

/-- The restriction coefficient: `1/2 - g = 3/10` (the paper's measured
`0.3000000000000001` against the expected `0.3`). -/
theorem coeff_3_10 : 1 / 2 - g = 3 / 10 := by native_decide

/-- The channel ladder `0, 19.2, 28.8` in exact rationals. -/
theorem ladder_values :
    (96 / 5 : Rat) = 19.2 ∧ (144 / 5 : Rat) = 28.8 := by native_decide

/-- The ladder is `(1/2 - g)` times the channel Casimir ladder
`0, 64, 96` of the dynamical-link kernel (V269: channel Casimirs
`{0, 64, 96}`). -/
theorem ladder_restriction :
    (3 / 10 : Rat) * 0 = 0 ∧ (3 / 10 : Rat) * 64 = 96 / 5 ∧
    (3 / 10 : Rat) * 96 = 144 / 5 := by native_decide

/-- The singlet-pair value of the bond-current interaction:
`W^dagger (J.L) W = -64 I_2`, from the Casimir arithmetic on the singlet
(total spin zero): `J.L = -(C_2,J + C_2,L)/2 = -(64 + 64)/2`. -/
theorem singlet_pair_value :
    -((64 : Int) + 64) / 2 = -64 := by native_decide
