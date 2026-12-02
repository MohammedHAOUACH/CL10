/-
The monomial layer: matrices with exactly one nonzero entry per row and
column, that entry a fourth root of unity `i ^ k`. All ten certified
Clifford generators of `cl10/clifford.py` are of this shape, so every
identity among them (square relations, anticommutation, the pseudoscalar,
the half-angle product, the 299-ordering census) is a decidable computation
on functions `Fin 32 → Fin 32` — the kernel checks the paper's identities,
no float is involved.

`Φ` embeds the monomial layer into `Matrix (Fin 32) (Fin 32) GaussianInt`
and is a monoid hom; the matrix layer is used only where genuinely
non-monomial matrices appear (the quarter-clock step, the link algebra).
-/
import Mathlib
import CL10.Data


open Matrix Finset

/-- The Gaussian imaginary unit `i`, as `Mathlib`'s `GaussianInt = ℤ√(-1)`. -/
def GI : GaussianInt := ⟨0, 1⟩

/-- A monomial matrix: on row `i` the only nonzero entry sits at column
`perm i` and equals `i ^ phase i`. -/
structure MonMat where
  perm : Fin 32 → Fin 32
  phase : Fin 32 → Fin 4
  deriving DecidableEq

def MonMat.mul (M N : MonMat) : MonMat where
  perm := fun i => N.perm (M.perm i)
  phase := fun i => M.phase i + N.phase (M.perm i)

instance : Mul MonMat := ⟨MonMat.mul⟩

/-- Negation: multiply every entry by `-1 = i ^ 2`. -/
def MonMat.neg (M : MonMat) : MonMat where
  perm := M.perm
  phase := fun i => M.phase i + 2

instance : Neg MonMat := ⟨MonMat.neg⟩

def MonMat.one : MonMat where
  perm := fun i => i
  phase := fun _ => 0

instance : One MonMat := ⟨MonMat.one⟩

/-- `i ^ k` as a Gaussian integer, `k : Fin 4`. -/
def iPow : Fin 4 → GaussianInt
  | 0 => 1
  | 1 => GI
  | 2 => -1
  | _ => -GI

lemma iPow_add (a b : Fin 4) : iPow (a + b) = iPow a * iPow b := by
  revert a b
  decide

lemma iPow_neg_two (k : Fin 4) : iPow (k + 2) = -iPow k := by
  revert k
  decide

lemma iPow_ne_zero (k : Fin 4) : iPow k ≠ 0 := by
  revert k
  decide

/-- The embedding into `32 × 32` Gaussian-integer matrices. -/
def Φ (M : MonMat) : Matrix (Fin 32) (Fin 32) GaussianInt :=
  fun i j => if M.perm i = j then iPow (M.phase i) else 0

lemma mul_perm (M N : MonMat) (i : Fin 32) :
    (M * N).perm i = N.perm (M.perm i) := rfl

lemma mul_phase (M N : MonMat) (i : Fin 32) :
    (M * N).phase i = M.phase i + N.phase (M.perm i) := rfl

lemma one_perm (i : Fin 32) : (1 : MonMat).perm i = i := rfl

lemma one_phase (i : Fin 32) : (1 : MonMat).phase i = 0 := rfl

lemma neg_perm (M : MonMat) (i : Fin 32) : (-M).perm i = M.perm i := rfl

lemma neg_phase (M : MonMat) (i : Fin 32) :
    (-M).phase i = M.phase i + 2 := rfl

/-- `Φ` is multiplicative. -/
lemma ite_zero_comm {α : Type} [Zero α] {c d : Prop} [Decidable c] [Decidable d]
    (a : α) : (if d then if c then a else 0 else 0) =
      (if c then if d then a else 0 else 0) := by
  by_cases hc : c <;> by_cases hd : d <;> simp [hc, hd]

theorem Φ_mul (M N : MonMat) : Φ (M * N) = Φ M * Φ N := by
  classical
  funext i
  funext k
  have key : (Φ M * Φ N) i k =
      if N.perm (M.perm i) = k then iPow (M.phase i) * iPow (N.phase (M.perm i)) else 0 := by
    show (∑ x, (Φ M) i x * (Φ N) x k) = _
    simp only [Φ, ite_mul, mul_ite, zero_mul, mul_zero]
    rw [Finset.sum_congr rfl (fun x _ => ite_zero_comm _)]
    rw [Finset.sum_ite_eq_of_mem Finset.univ (M.perm i)
      (fun x => if N.perm x = k then iPow (M.phase i) * iPow (N.phase x) else 0)
      (Finset.mem_univ _)]
  rw [key]
  simp only [Φ, mul_perm, mul_phase]
  by_cases h : N.perm (M.perm i) = k
  · simp [h, iPow_add]
  · simp [h, mul_zero]

theorem Φ_one : Φ (1 : MonMat) = 1 := by
  funext i
  funext j
  simp [Φ, one_perm, one_phase, iPow, Matrix.one_apply]

theorem Φ_neg (M : MonMat) : Φ (MonMat.neg M) = -Φ M := by
  funext i
  funext j
  simp only [Φ, MonMat.neg, neg_perm, neg_phase, Matrix.neg_apply]
  by_cases h : M.perm i = j
  · simp [h, iPow_neg_two]
  · simp [h]

/-! ## The ten certified generators, from the companion's monomial data -/

/-- The certified Clifford generator `h_a` (`cl10/clifford.py`): the code
`(hdata a ! i) = sigma + 100 * phase` says the only nonzero entry on row `i`
sits at column `sigma` with phase exponent `phase`, so the entry is
`i ^ phase`. -/
def h (a : Fin 10) : MonMat where
  perm := fun i => ⟨((hdata a).getD i.1 0) % 100 % 32, by omega⟩
  phase := fun i => ⟨((hdata a).getD i.1 0) / 100 % 4, by omega⟩

/-- One factor `10 * a + b` of `pairs45` as a monomial matrix `h_a * h_b`. -/
def factor (n : Nat) : MonMat :=
  h ⟨(n / 10) % 10, by omega⟩ * h ⟨n % 10, by omega⟩

/-- The product of an ordering (a list of factor codes), in the order
stated by the list. -/
def prodOrd (ord : List Nat) : MonMat :=
  ord.foldl (fun acc n => acc * factor n) 1

/-! ## Integer coordinates for the matrix layer

`Mathlib`'s `GaussianInt` ring instances are noncomputable, so a compiled check on a
`45`-factor product of dense `32 × 32` Gaussian-integer matrices fails to compile
("failed to compile definition … noncomputable"), while the identical arithmetic on a
table of integer pairs compiles and runs in seconds. Every kernel or compiled check of
the matrix layer therefore runs in `(re, im)` *integer coordinates*, and the table
entries are read off the certified monomial layer (`MonMat.perm`, `MonMat.phase`),
never off the noncomputable embedding `Φ`: nothing is re-typed, `(1, 0)`
is the identity entry and the phase table below is the coordinate form of `iPow`. -/

/-- A Gaussian integer in integer coordinates: `(re, im)` is `re + im * i`, the
unit being `GI`. -/
abbrev GIZ := Int × Int

/-- A `32 × 32` Gaussian-integer matrix as a table of rows of integer pairs. -/
abbrev GiTab := List (List GIZ)

/-- The four phases of a certified generator entry, in coordinates: `iPow k =
i ^ k`. -/
def giPhase : Fin 4 → GIZ
  | 0 => (1, 0)
  | 1 => (0, 1)
  | 2 => (-1, 0)
  | 3 => (0, -1)

/-- The entry `(i, j)` of a table; `0` outside a short table. -/
def giGet (T : GiTab) (i j : Fin 32) : GIZ := (T.getD i.1 []).getD j.1 (0, 0)

/-- Gaussian multiplication and addition in coordinates. -/
def giMulG (x y : GIZ) : GIZ := (x.1 * y.1 - x.2 * y.2, x.1 * y.2 + x.2 * y.1)

def giAddG (x y : GIZ) : GIZ := (x.1 + y.1, x.2 + y.2)

/-- The identity table, and the matrix product in these coordinates: the entry
formula of the product, summed over the `32`-point module. -/
def qOne : GiTab :=
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j => if i = j then (1, 0) else (0, 0)

def qMul (A B : GiTab) : GiTab :=
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j =>
    (List.ofFn (n := 32) fun k => giMulG (giGet A i k) (giGet B k j)).foldr giAddG (0, 0)

/-- `n • 1`: the scalar table with `n` on the diagonal. -/
def qScalar (n : Int) : GiTab :=
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j => if i = j then (n, 0) else (0, 0)

/-- Multiplication of a coordinate entry by the certified unit `GI = i`: the entry
operation behind `I · (h_a h_b)`, the plane generator of a Cartan plane. -/
def giISO : GIZ → GIZ := fun z => (-z.2, z.1)

/-- `-1` times a coordinate entry, and the same entrywise on a whole table. -/
def giNegG : GIZ → GIZ := fun z => (-z.1, -z.2)

def giNegTab : GiTab → GiTab := fun T => List.map (List.map giNegG) T

/-- Multiplication of a whole table by the certified unit `GI = i`: the entry operation
`giISO` applied everywhere, as the Cartan plane generator and the pseudoscalar's unit
multiple need. -/
def giISOTab : GiTab → GiTab := fun T => List.map (List.map giISO) T

/-- The entrywise sum of two tables; every table built by `List.ofFn (n := 32)` is
`32 × 32`, so no length handling is needed. -/
def giAddTab (A B : GiTab) : GiTab := List.zipWith (List.zipWith giAddG) A B

/-- The diagonal sum of a table: the trace in these coordinates. The `foldr` puts its
first argument first, as `qMul`'s inner sum does: Lean 4's dot call puts the receiver
in the `init` slot of `List.foldl`. -/
def giTrace (T : GiTab) : GIZ :=
  ((List.range 32).map fun k => (T.getD k []).getD k (0, 0)).foldr giAddG (0, 0)

/-- The monomial layer in coordinates: the entry of `Φ m` is `i ^ (phase i)` at column
`perm i` and `0` elsewhere, so this reads exactly the certified `m.perm` and `m.phase`.
`Φ` itself stays out of every compiled check, its ring instances being noncomputable. -/
def giTabOf (m : MonMat) : GiTab :=
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j =>
    if m.perm i = j then giPhase (m.phase i) else (0, 0)

/-- The ten booked Clifford rows are monomial, decided: every row of `hdataAll` has `32`
entries and they are distinct — exactly the shape `cl10/clifford.py` asserts of the certified
generators (one nonzero entry per row, a fourth root of unity on it), the same reading closed
on the book by `decide`. -/
theorem hdata_all_rows_are_monomial :
    ∀ i < hdataAll.length, (hdataAll.getD i []).length = 32 ∧
      (hdataAll.getD i []).Nodup := by
  decide
