/-
What the ranks pass decides on its official artefacts - the V117 real-form
test and the V418 tensor-extension tribunal - as arithmetic on the books:
the Majorana intertwiner of V117 is a booked monomial with unit entries, it
conjugates every certified generator to its coefficient conjugate, squares
to `+1` and is invertible (the booked intertwiner-rank reading 32), and the
twenty-five Burnside rows of V418 sit exactly on the booked shift pattern
over the fifth roots of unity (the booked Burnside-rank reading 25).
-/
import CL10.Basic
import CL10.Data
import Mathlib

namespace CL10.Ranks

/-- The intertwiner monomial `J` as booked by `intertwinerPerm` and
`intertwinerPhase`: on row `i` the single nonzero entry sits at column
`intertwinerPerm.getD i 0` and is the unit `i ^ (intertwinerPhase.getD i 0)`,
the snapped reshaping of the V117 null vector (house normalization: the row-0
entry is `+1`). -/
def jMon : MonMat where
  perm := fun i => ⟨intertwinerPerm.getD i.1 0, by revert i; decide⟩
  phase := fun i => ⟨intertwinerPhase.getD i.1 0, by revert i; decide⟩

/-- The booked inverse monomial (`intertwinerInvPerm`, `intertwinerInvPhase`):
the inverse permutation with negated phases; it multiplies `jMon` to the
identity on both sides, checked by `intertwiner_rank_matches_the_book`. -/
def jMonInv : MonMat where
  perm := fun i => ⟨intertwinerInvPerm.getD i.1 0, by revert i; decide⟩
  phase := fun i => ⟨intertwinerInvPhase.getD i.1 0, by revert i; decide⟩

/-- Entrywise complex conjugation of a monomial: same permutation, negated
phases - the coefficient law behind `J h J⁻¹ = conj h`, the anti-linear
intertwining of `v117_real_form.json` (`data.T1.J_commutates_with_h` is its
float reading). -/
def conjMon (M : MonMat) : MonMat where
  perm := M.perm
  phase := fun i => -M.phase i

/-- The five fifth roots of unity in integer coordinates on the basis
`(1, ζ, ζ², ζ³)`: `ζᵏ` for `k < 4` is the unit vector at position `k`, and
`ζ⁴` reduces through `Φ₅` to `-1 - ζ - ζ² - ζ³`. This is the coordinate
system of the `burnsideRows` book. -/
def zetaCoord : Nat → List Int
  | 0 => [1, 0, 0, 0]
  | 1 => [0, 1, 0, 0]
  | 2 => [0, 0, 1, 0]
  | 3 => [0, 0, 0, 1]
  | _ => [-1, -1, -1, -1]

/-- The booked intertwiner book is a bijection with legal fourth-root phases:
the exact intertwiner behind the readings `data.T1.intertwiner_rank = 32` and
`data.T1.intertwiner_nullity = 1` of `v117_real_form.json` is a monomial
matrix, one unit per row and column. -/
theorem intertwiner_is_monomial_book :
    intertwinerPerm.length = 32 ∧ intertwinerPhase.length = 32 ∧
      List.Perm (List.range 32) intertwinerPerm ∧
      ∀ x ∈ intertwinerPhase, x < 4 := by decide

/-- The anti-linear law of `v117_real_form.json`: the booked monomial
conjugates every certified generator `h a` (`cl10/clifford.py`, the same ten
rows as `hdataAll`) to its entrywise conjugate, `J h J⁻¹ = conj h`; the
float reading of this law is `data.T1.J_commutates_with_h`. -/
theorem intertwiner_conjuncts_the_ten :
    ∀ a : Fin 10, jMon * h a * jMonInv = conjMon (h a) := by native_decide

/-- The booked square of the intertwiner: the module is of real type, so
`J² = +1` (the archived `data.T1.J2 = 1.0`, `module_type = real`), read on
the booked integers - permutation involution, phase sums zero in `Fin 4`. -/
theorem intertwiner_square_is_one_book :
    (∀ i, jMon.perm (jMon.perm i) = i) ∧
      (∀ i, jMon.phase i + jMon.phase (jMon.perm i) = 0) := by decide

/-- The booked rank reading `data.T1.intertwiner_rank = 32` (`rankBook`'s
`T1.intertwiner_rank` entry) with nullity `1` (`T1.intertwiner_nullity`):
the booked matrix `Φ J` is a unit - its booked inverse multiplies to the
identity on both sides, which is the exact content of rank 32. The nullity
reading stays an artefact reading of the float system, with the booked `J`
exhibited on its kernel by `intertwiner_conjuncts_the_ten` and the book
nonzero by `intertwiner_is_monomial_book`; the system itself is never
booked. -/
theorem intertwiner_rank_matches_the_book :
    IsUnit (Φ jMon) ∧ rankBook.getD 3 0 = 32 ∧ rankBook.getD 4 0 = 1 := by
  refine ⟨?_, rfl, rfl⟩
  exact ⟨⟨Φ jMon, Φ jMonInv,
    by rw [← Φ_mul, (by rw [MonMat.mk.injEq]; refine ⟨?_, ?_⟩ <;> (funext i; revert i; decide) : jMon * jMonInv = (1 : MonMat)), Φ_one],
    by rw [← Φ_mul, (by rw [MonMat.mk.injEq]; refine ⟨?_, ?_⟩ <;> (funext i; revert i; decide) : jMonInv * jMon = (1 : MonMat)), Φ_one]⟩,
    rfl⟩

/-- The Burnside row book of `v418_icosahedral_tensor_extension_tribunal.json`
(`data.t0_v.burnside_rank = 25`, the rank the tribunal re-runs with the
artefact's own float method): the twenty-five rows `Z₅ᵃ S₅ᵇ` of the certified
Weyl pair sit exactly on the shift pattern - row `5a + b`, entry `(i, j)` is
`ζᵇʲ` when `i = j + a mod 5` and zero elsewhere - in the integer coordinates
of `zetaCoord`. The rows group by shift into five blocks on disjoint supports,
each the Vandermonde matrix `ζᵇʲ` of the five distinct nodes `1, ζ, …, ζ⁴`;
the exporter certifies each block's determinant nonzero by its integral norm,
so the rank over `Q(ζ₅)` is `5 · 5 = 25` - exactly the booked reading, with
no extra kernel. -/
theorem burnside_rank_matches_the_book :
    rankBook.getD 1 0 = 25 ∧ burnsideRows.length = 25 ∧
      (∀ r < 25, (burnsideRows.getD r []).length = 25) ∧
      (∀ a < 5, ∀ b < 5, ∀ i < 5, ∀ j < 5,
        ((burnsideRows.getD (5 * a + b) []).getD (5 * i + j) []) =
          if i = (j + a) % 5 then zetaCoord ((b * j) % 5) else [0, 0, 0, 0]) := by
  decide

end CL10.Ranks
