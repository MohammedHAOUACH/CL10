/-
The word layer: Section 6.1 of the paper (`doc/paper_exact.md`) — the
survivor counts `S_n` of the link word sums (Table 4, certified to
`n = 12` by V539), the exponential generating function evaluated at
`t = 1`, the growth-rate anchor `mu`, the factorial-completion negative,
and the cubic minimal polynomial of the three Casimir eigenspaces
`-32, -12, 4` of `T . L`.

The counts are the certified integers of V539; every check below is a
`native_decide` in exact rational arithmetic. The float anchors printed
in the paper are stated as rational inequalities against the exact value.
-/
import Mathlib
import CL10.Data
import CL10.Clifford

/-- The certified survivor counts `S_1, ... , S_12` (V539, Table 4). -/
def Slist : List Nat :=
  [3, 9, 27, 81, 243, 729, 2187, 6560, 19472, 55326, 169182, 419997]

/-- `S n` = the survivor count at length `n` (`1 <= n <= 12`). -/
def S (n : Nat) : Nat := Slist.getD (n - 1) 0

/-- The survivor counts are free up to `n = 7` (`S_n = 3^n`) and drop at
`n = 8`: the first annihilation. -/
theorem S_free :
    S 1 = 3 ^ 1 ∧ S 7 = 3 ^ 7 ∧ S 8 = 3 ^ 8 - 1 := by native_decide

/-- The exponential generating function `E(1) = sum_n S_n / n!`. -/
def egf1 : Rat :=
  (List.range 12).foldr
    (fun i acc => acc + (S (i + 1) : Rat) / (Nat.factorial (i + 1) : Rat)) 0

/-- The exact value of `E(1)` (the paper prints the float rounding
`19.083148141885122`). -/
theorem egf1_val : egf1 = 3046952831 / 159667200 := by native_decide

/-- The printed float anchor: `|E(1) - 19.083148141885122| < 1e-15`. -/
theorem egf1_anchor :
    egf1 - (19083148141885122 : Rat) / 10 ^ 15 < 1 / 10 ^ 15 ∧
    egf1 - (19083148141885122 : Rat) / 10 ^ 15 > -(1 / 10 ^ 15) := by
  native_decide

/-- The growth-rate anchor `mu = 2.980526` (the 10th root of `S_10`,
printed to 6 decimals): `|mu^10 - S_10| < 0.02`. -/
theorem mu_anchor :
    ((2980526 : Rat) / 10 ^ 6) ^ 10 - 55326 < 1 / 50 ∧
    ((2980526 : Rat) / 10 ^ 6) ^ 10 - 55326 > -(1 / 50) := by
  norm_num

/-- The factorial-completion negative: if the word sums carried `1/n!`
denominators, the multiplicity at `n = 10` would be `59050 / 10!`; the
verified count `55326` is a factor `4015339776 / 1181 ~ 3.4e6` away. -/
theorem neg_factoriel :
    (55326 : Rat) / (59050 / Nat.factorial 10) = 4015339776 / 1181 := by
  norm_num

/-- The three Casimir eigenvalues `-32, -12, 4` of `T . L` are the roots
of the cubic `x^3 + 40 x^2 + 208 x - 1536` (the minimal polynomial of the
eigenspace decomposition, Section 6). -/
theorem minpoly_roots :
    ((-32 : Int) ^ 3 + 40 * (-32) ^ 2 + 208 * (-32) - 1536 = 0) ∧
    ((-12 : Int) ^ 3 + 40 * (-12) ^ 2 + 208 * (-12) - 1536 = 0) ∧
    ((4 : Int) ^ 3 + 40 * 4 ^ 2 + 208 * 4 - 1536 = 0) := by
  decide

/-- The three roots are distinct (the eigenspaces are exactly three). -/
theorem minpoly_distinct :
    (-32 : Int) ≠ -12 ∧ (-32 : Int) ≠ 4 ∧ (-12 : Int) ≠ 4 := by decide

/-! ## 4. The certified moment system and Cramer elimination

The paper recovers the tower multiplicities `32 + 288 + 1120` by "exact
Cramer elimination on the moment system ($\det = -11520$, sum $1440$)"
(`doc/final_publication.md`, Section 6). That sentence is three decidable
integer facts about the certified eigenvalues of `minpoly_roots` above:
the `3 x 3` moment matrix built from `4, -12, -32` has the printed
determinant, the printed triple solves the printed system
(`1440, 0, 92160`), and the determinant is nonzero - so the triple is the
*unique* solution and the multiplicities are forced, not fitted. No
Cramer's rule is needed: a solution of a square system plus a nonzero
determinant is uniqueness. The eigenvalue order below is the sign
convention - the Vandermonde of `[4, -12, -32]` is
`(-12 - 4) * (-32 - 4) * (-32 + 12) = -11520`, the printed digit, so the
ordering is read off the manuscript, not chosen.
-/

open Matrix

/-- The three certified Casimir eigenvalues of `T . L` (`minpoly_roots`,
`minpoly_distinct`) in the order that fixes the printed determinant. -/
def momentLambdas : List Int := [4, -12, -32]

/-- The moment matrix of the tower: row `i` is `(1, λ, λ², λ³)`-prefix
`(1, λ, λ²)` evaluated at the certified eigenvalue `λ_j`, so
`momentMatrix.mulVec m` is `(Σ m_j, Σ λ_j m_j, Σ λ_j² m_j)`. -/
def momentMatrix : Matrix (Fin 3) (Fin 3) Int :=
  fun i j => (momentLambdas.getD j.val 0 : Int) ^ i.val

/-- The printed right-hand side: `Tr I = 1440` on the `32 (x) 45` module,
`Tr (T . L) = 0`, `Tr (T . L)² = 92 160`
(`doc/final_publication.md`, Section 6). -/
def momentRhs : Fin 3 → Int :=
  fun i => ([1440, 0, 92160] : List Int).getD i.val 0

/-- The multiplicities the system forces, ordered as `momentLambdas`. -/
def towerMults : List Int := [1120, 288, 32]

/-- The same triple as a vector. -/
def towerVec : Fin 3 → Int := fun j => towerMults.getD j.val 0

/-- The printed determinant: the moment matrix is the Vandermonde of
`4, -12, -32`, whose determinant is `-11520`. -/
theorem moment_det : momentMatrix.det = -11520 := by
  rw [Matrix.det_apply]
  decide

/-- The moment system is nonsingular: the same determinant, nonzero.
Together with `moment_system` this is uniqueness - the triple
`(1120, 288, 32)` is the *only* solution of the certified system, so the
multiplicities are recovery, not a fit. -/
theorem moment_matrix_nonsing : momentMatrix.det ≠ 0 := by
  rw [moment_det]
  decide

/-- The certified triple solves the certified moment system:
`32 + 288 + 1120 = 1440`, `4 x 1120 - 12 x 288 - 32 x 32 = 0` and
`16 x 1120 + 144 x 288 + 1024 x 32 = 92 160`. -/
theorem moment_system : momentMatrix.mulVec towerVec = momentRhs := by
  ext i
  fin_cases i <;> decide

/-- The fourth datum the system did not need: the same eigenvalues and
multiplicities also reproduce the printed third moment
`Tr (T . L)³ = -1 474 560`. -/
theorem third_moment :
    List.sum ((List.zip momentLambdas towerMults).map fun p => p.1 ^ 3 * p.2) =
      -1474560 := by
  decide

/-- The recovered triple is the one the paper prints and
`CL10.Precision.towerEigs` certifies as partitioning `32 (x) 45 = 1440`:
`[(-32, 32), (-12, 288), (4, 1120)]` (`Precision.tower_partition`,
`Precision.tower_count`). Stated over the literal because
`CL10/Words.lean` imports `Mathlib` only - no dependency edge is added to
the graph. -/
theorem tower_matches_precision :
    (List.zip momentLambdas towerMults).reverse = [(-32, 32), (-12, 288), (4, 1120)] := by
  decide

/-! ## 5. The certified value books (the integers of Section 6.1)

The per-level counts are no longer printed in this module: they are read from
`Data.wordBook`, the exporter's copy of V539's `S_n`/`mots_n` tables, cross-checked
by `LEAN/export_data.py` against the independent V126 enumeration for `n = 2..10`.
Everything below is a kernel `decide` over those booked integers, with `norm_num`
where a rational bracket is the content. The *survivor predicate* itself stays a
certified fact of V539's run — its Cartan test is a `1e-13` threshold on
`complex128`, and the smallest true nonzero at `n = 8, 9` is `1.10e-13` / `1.19e-13`,
a knife-edge within twenty per cent of the cut. An exact zero test would need the
angle layer `Q [i] (c, s) / (c^2 + s^2 - 1)` for `CL10_ANGLE = 1/5` (`cos (1/5)` is
transcendental) and ~1e9 rational operations: outside the build budget, so the
kernel inherits the predicate and says so. -/

/-- The free word count on every booked level is `3^n` (`mots n = 3 ^ n`, V539
`mots_n`, V126 `census.words`): twelve rows, decided from the book. -/
theorem word_words_pow : wordBook.all (fun r => r.2.1 = 3 ^ r.1) = true := by decide

/-- The book is the twelve levels `n = 1..12` in order, its survivor column *is*
`Slist`, and `S n` reads it back at every level. This is what makes `S 11 = 169182`
and `S 12 = 419997` derived from the certified book rather than printed: the two
levels beyond V126's `n = 10` come from V539's artefact, and the kernel checks them
against the same list the paper's Table 4 quotes. -/
theorem S_book_matches_Slist :
    wordBook.map Prod.fst = (List.range 12).map (· + 1) ∧
      wordBook.map (fun r => r.2.2) = Slist ∧
        wordBook.all (fun r => S r.1 = r.2.2) = true := by decide

/-- The annihilation deficit `mots n - S n` per booked level (the book's second
column is `3^n` by `word_words_pow`): free up to `n = 7`, then `1` at `n = 8` — the
first dead word — `211`, `3723`, `7965`, `111444`. The collapse of the *distinct*
products per level (`3, 6, 10, 15, 21, 27, 32, 36, 39` at `n = 1..9` in V539's own
run) is what the deficit measures. -/
theorem S_deficit_values :
    wordBook.map (fun r => r.2.1 - r.2.2) =
      [0, 0, 0, 0, 0, 0, 0, 1, 211, 3723, 7965, 111444] := by decide

/-- Five phase-class indices of the certified V555 census (`CL10.Data.indexCensus`),
the shape proposed for the annihilation deficit at the loop level: the classes
`k = -160, -132, -84, -70, -52` carry `1 + 90 + 3150 + 262 + 220 = 3723` words, which
is `59049 - 55326`, the `n = 10` deficit of the survivor count from the full word
count of `S_deficit_values`. Stated plainly: the *identity* of the vanishing weight
classes is certified nowhere — `V202 phase_classes` books `classes = 63` and
`nonzero = 58`, never the indices — and `18` different five-class subsets of the
certified table sum to `3723`. So `deficit_shape_is_five_classes` is a **shape** check
of the deficit, not the survivor predicate; that predicate stays V539's `1e-13`
threshold on `complex128`, exactly as `S_deficit_values`' doc-comment has it. -/
def zeroClassWitness : List Int := [-160, -132, -84, -70, -52]

/-- The shape check itself: five indices, and their certified class counts sum to the
booked `n = 10` annihilation deficit. -/
theorem deficit_shape_is_five_classes :
    zeroClassWitness.length = 5 ∧
      (zeroClassWitness.map fun k =>
        ((indexCensus.filter fun e => e.1 == k).map (·.2)).sum).sum
        = 59049 - 55326 := by decide

/-- The factorial-completion negative, as a booked census: `246` factorial-shaped
forms scanned (`V548 t1_grille`, `t1_grille_n_evalues`), **zero** exact hits — the
`246` forms of Section 6.2 as a decided list property, not a prose count. -/
theorem factorialGrid_neg :
    factorialGrid.length = 246 ∧ factorialGrid.all (fun r => !r.2.2.2) = true := by
  set_option maxRecDepth 100000 in decide

/-- The orbit-count book of the certified survivor family (`V549 t1_comptes`): the
`n` column, `a_10 = 5556`, `b_10 = 5512`, and the extras' `g_10 = 6`. V549's own
verdict is `COMPTE-HORS-BARREAU` with `pass = False` — no count equals its rung —
so these are booked integers under a failing rung clause, not a passing guard. -/
theorem burnside_values :
    burnsideBook.map Prod.fst = [6, 8, 9, 10, 12] ∧
      (burnsideBook.getD 3 (0, 0, 0, 0)).2.1 = 5556 ∧
        (burnsideBook.getD 3 (0, 0, 0, 0)).2.2.1 = 5512 ∧
          (orbitExtras.getD 0 (0, 0, 0, 0)).1 = 6 := by decide

/-- The booked rotation-fixed count `g_10` of V549's orbit extras. -/
def g10 : Nat := (orbitExtras.getD 0 (0, 0, 0, 0)).1

/-- The arithmetic V549's own guard protects (`assert (S_10 - g_10) % 5 == 0`,
`s_10 = (S_10 - g_10) / 5`, script lines 262-283): divisibility by the rotation
order and the orbit count `s_10 = 11064`, decided over the certified `S 10` and the
booked `g 10`. -/
theorem orbit_count_derived :
    5 ∣ S 10 - g10 ∧ (S 10 - g10) / 5 = 11064 := by decide

/-- The reading count of the quotient scan is booked (`V565 n_lectures = 626`) and
its pair count is the exact binomial `Nat.choose 626 2 = 195625` (`V565 n_paires`,
and its own check `E3`) — the product is derived here, not carried in the book. -/
theorem quotient_pairs_choose :
    quotientBook = [626] ∧ Nat.choose 626 2 = 195625 := by
  refine ⟨by decide, ?_⟩
  set_option maxRecDepth 4000 in decide

/-- The booked hit count of the same scan (`V565 n_hits = 8`). -/
theorem quotient_hits_eight : quotientHits = 8 := by decide

/-- The printed growth anchor `mu = 2.981` brackets the certified `S_10`:
`(298/100)^10 < 55326 < (299/100)^10`. A rational bracket of the printed one-decimal
anchor — the anchor's own 10th power is what the inequality decides, so the decimal
stays a *reported* rounding of `S_10^(1/10)`, not a derived constant. -/
theorem mu_bracket_rat :
    (298 / 100 : Rat) ^ 10 < 55326 ∧ (55326 : Rat) < (299 / 100) ^ 10 := by norm_num

/-- The loop factor as printed by V126 (`data.ladder.loop_factor`, the float rounding
of `1 / (16 * pi)`) in exact decimals: the denominator form of the `17` digits. -/
def factorialTarget : Rat := 19894367886486918 / 10 ^ 18

/-- The paper's "ratios `0.82` and `0.77`" (Section 6.2) as decided rational facts:
with the factorial-completion multiplicity `3^10 / 10!` and the certified survivor
count `S_10 / 10!`, both fall strictly below the loop target and their ratios are
`< 41/50` and `< 39/50`. The target itself stays the companion's number
(`V126`); the comparison is arithmetic. -/
theorem factorial_completion_rat :
    ((3 ^ 10 : Rat) / Nat.factorial 10) < factorialTarget ∧
      ((55326 : Rat) / Nat.factorial 10) < factorialTarget ∧
        ((3 ^ 10 : Rat) / Nat.factorial 10) / factorialTarget < 41 / 50 ∧
          ((55326 : Rat) / Nat.factorial 10) / factorialTarget < 39 / 50 := by
  norm_num [factorialTarget]

/-! ## The survivor predicate, read exactly

`V539` decides that a link word *survives* by the float reading
`sum |tr (C_k W)| / 32 > 1e-13` over the five Cartan generators (the predicate behind
`Slist` above and behind `V126`'s `census.surviving`). Those five `C_k` are the
certified Cartan planes of `CL10.Clifford` (`cartanPlanes`, `cartanTabs`). The reading
is a **measurement on the pinned float branch** `CL10_ANGLE = 0.2` (`V539`,
`V126.word_census`), where the letters `W` are float matrices and `1e-13` is a
tolerance. On the certified quarter clock — `eta = pi/4`, the branch of
`CL10.Basic`'s `iPow`, `Phi` and the 45 factors — the same projections of the
certified letters are Gaussian integers, and `LEAN/sector_letters.py` computes them
exactly: they are `0`, the degeneracy `V539`'s own header warns about ("à pi/4 le
recensement dégénère, consigné V126"). What moves to the kernel is therefore not the
archived count but the **shape of the test**: the definitions below state it in
integer coordinates, and `survivor_discrete` is its gap — a word either projects to
`0` or has integer projection size at least `1`, so the test admits no near-zero case
and no tolerance can be tuned against it. What stays the companion's reading is the
completeness of the test (that these five projections are the way a word dies). -/

/-- The five Cartan projections `tr (C_k X)` of a certified word `X`, in Gaussian-integer
coordinates. -/
def cartanProjsW (X : GiTab) : List GIZ := cartanTabs.map fun C => giTrace (qMul C X)

/-- The exact survivor predicate: `X` survives when some Cartan projection is nonzero —
the integer form of `V539`'s `sum |tr (C_k W)| / 32 > 1e-13`. -/
def survivesW (X : GiTab) : Bool := (cartanProjsW X).any fun p => p.1 != 0 || p.2 != 0

/-- The integer size of a word's Cartan projection: the sum of `|re| + |im|` over the
five projections, so a word either projects to `0` or has size at least `1`. -/
def projSizeW (X : GiTab) : ℕ :=
  ((cartanProjsW X).map fun p => p.1.natAbs + p.2.natAbs).sum

/-- Any element of a list of naturals is at most its sum: the one-line arithmetic behind
the gap below. -/
lemma nat_le_sum_of_mem {l : List Nat} (z : Nat) (hz : z ∈ l) : z ≤ l.sum := by
  induction l with
  | nil => exact absurd hz List.not_mem_nil
  | cons a as ih =>
    rw [List.mem_cons] at hz
    cases hz with
    | inl h => rw [← h]; simp [List.sum_cons]
    | inr h => have := ih h; simp [List.sum_cons]; omega

/-- Certified discreteness of the survivor test: a word the exact predicate declares
surviving has Cartan projection of integer size at least `1`. No word sits between `0`
and `1`, so the archived `1e-13` threshold cannot be hiding a near-zero projection: the
survivor census counts a discrete set, it does not round a float. -/
theorem survivor_discrete (X : GiTab) (h : survivesW X = true) : 1 ≤ projSizeW X := by
  rw [survivesW, List.any_eq_true] at h
  obtain ⟨p, hp, hpe⟩ := h
  have hy : (fun p => p.1.natAbs + p.2.natAbs) p
      ∈ ((cartanProjsW X).map fun p => p.1.natAbs + p.2.natAbs) :=
    List.mem_map.mpr ⟨p, hp, rfl⟩
  have hpos : 0 < p.1.natAbs + p.2.natAbs := by
    obtain ⟨a, b⟩ := p
    simp at hpe
    omega
  exact (Nat.succ_le_of_lt hpos).trans (nat_le_sum_of_mem _ hy)

/-- The certified quarter-clock letter `a`, row `i`, column `j`, in Gaussian-integer
coordinates: the integer part `L_a` of the letter
`exp(i (pi/8) ev_a) · L_a / letterDen a` (`Data.lean`, `LEAN/sector_letters.py`). -/
def letterEntry (a i j : Nat) : GIZ :=
  (((letterRows.getD a []).getD i []).getD j (0, 0))

/-- The certified Cartan plane `k`, row `i`, column `j` (`Clifford.cartanTabs`). -/
def cartanEntry (k i j : Nat) : GIZ :=
  (((cartanTabs.getD k []).getD i []).getD j (0, 0))

/-- The Cartan projection `tr (C_k L_a)` of a certified letter, summed over the `32 × 32`
entries in integer coordinates: `Σ i j, (C_k)ᵢⱼ (L_a)ⱼᵢ`. -/
def letterCartanTrace (k a : Nat) : GIZ :=
  (((List.range 32).product (List.range 32)).map (fun p =>
      giMulG (cartanEntry k p.1 p.2) (letterEntry a p.2 p.1))).foldr giAddG (0, 0)

/-- The certified clock degenerates the survivor test: for each of the five Cartan planes
and each of the three certified letters, the projection `tr (C_k L_a)` is exactly `(0, 0)`.
The fifteen integer traces are decided from the booked rows, and they are why the archived
`1e-13` threshold is not a discretized nonvanishing test: on the quarter clock there is no
small projection to threshold, there is only zero, so the survivor census of `V539`/`V126`
is a reading of the pinned float branch `CL10_ANGLE = 0.2` (where the letters carry
`cos (1/5)`, `sin (1/5)`), as `V539`'s own header states. -/
theorem letter_cartan_traces_zero :
    ((List.range 5).product (List.range 3)).all (fun p =>
        letterCartanTrace p.1 p.2 == (0, 0)) = true := by
  native_decide

/-- The letter denominator is the projector law, decided on the books: the bond-trace book
`letterDen` is `45 * den * 2 ^ 45` of the Lagrange-denominator book `projectorDen` (the
eigenvalue gaps of the `T.L` spectrum) for each of the three certified letters — the same law
the exporter asserts on all three letters before emission, read from
`LEAN/sector_letters.json` (`SECTOR-LETTERS-EXACT`, which asserts it there too). Kernel
`decide`: both books are `Int` lists, no `Rat` is computed. -/
theorem letter_denominator_is_the_projector_law :
    letterDen.map Int.natAbs = (projectorDen.map Int.natAbs).map fun d => 45 * d * 2 ^ 45 := by
  decide

/-! ## The closed-clock survivor census, decided

The companion `LEAN/sector_letters.py` books the survivor census at the *certified*
clock: its `censusExact` reports zero survivors at every level `1 … 7`, with
`census_mod` zero through `n = 10` modulo three `~2^19` primes. The reading below does
the same test in Lean, on the booked rows themselves. The discovery that makes it
cheap is that the three letters and the five Cartan planes are *monomial* — exactly
one nonzero entry per row and per column, the letters with no imaginary part, the
Cartan planes carrying `±1, ±i` — so a word product is a permutation walk with
Gaussian-integer values, not a `32³` dense product. `letters_monomial` and
`mono_matches_dense` certify that the monomial form *is* the booked rows,
`word_bridge_dense` ties the monomial word walk to the dense `qMul` walk, and
`quarter_clock_survivors_empty` decides the census on the booked window `1 … 10` — the
`n = 8` edge of Table 4 included; the same check run to the top of the window
(`n = 12`) completes in one file too, at ≈4 h, which is why the depth ladder of this
pass lands at `10`. -/

/-- A signed Gaussian-integer monomial `32 × 32` matrix: one nonzero entry per row, at
column `perm i`, with value `val i`. -/
structure GiMono where
  perm : Fin 32 → Fin 32
  val : Fin 32 → GIZ

/-- The index `i` as a point of `Fin 32` through `i % 32`: the computable form the
checks below use, so no decision procedure has to chase the bounds of booked lists. -/
def fin32 (i : Nat) : Fin 32 := ⟨i % 32, Nat.mod_lt i (by decide)⟩

/-- The unique nonzero column of row `i` of the booked letter `a`, `0` for a zero row:
its uniqueness in the booked letters is `letters_monomial`. -/
def letterNonzeroCol (a i : Nat) : Nat :=
  ((List.range 32).filter fun j => letterEntry a i j != (0, 0)).head?.getD 0

/-- The same for the booked Cartan plane `k`. -/
def cartanNonzeroCol (k i : Nat) : Nat :=
  ((List.range 32).filter fun j => cartanEntry k i j != (0, 0)).head?.getD 0

/-- The booked letter `a` in monomial form: row `i` carries `letterEntry a i c` at
column `c = letterNonzeroCol a i`. -/
def letterMono (a : Nat) : GiMono :=
  { perm := fun i => ⟨letterNonzeroCol a i.val % 32, Nat.mod_lt _ (by decide)⟩
    val := fun i => letterEntry a i.val (letterNonzeroCol a i.val) }

/-- The booked Cartan plane `k` in monomial form. -/
def cartanMono (k : Nat) : GiMono :=
  { perm := fun i => ⟨cartanNonzeroCol k i.val % 32, Nat.mod_lt _ (by decide)⟩
    val := fun i => cartanEntry k i.val (cartanNonzeroCol k i.val) }

/-- A monomial from its two booked rows: the `32` columns `p` and the `32` values `v`,
as flat `getD` lookups — what `giMonoMul` produces at each step, so no later lookup
unravels a chain of closures. -/
def giMonoOfRow (p : List (Fin 32)) (v : List GIZ) : GiMono where
  perm := fun i => p.getD i.1 (⟨0, by decide⟩)
  val := fun i => v.getD i.1 (0, 0)

/-- The product of two monomials, by rows: row `i` of `A * B` is supported at
`B.perm (A.perm i)` and carries `A.val i * B.val (A.perm i)` — the entry formula of
the matrix product with the one surviving summation index written out. The two rows
are read once per product and re-booked through `giMonoOfRow`: a word of length `n`
then costs `n` flat `32`-row products, `~64` integer operations per factor, not a
`32³` dense contraction. -/
def giMonoMul (A B : GiMono) : GiMono :=
  giMonoOfRow
    ((List.range 32).map fun j => B.perm (A.perm (fin32 j)))
    ((List.range 32).map fun j => giMulG (A.val (fin32 j)) (B.val (A.perm (fin32 j))))

/-- The monomial identity: `perm = id`, `val i = (1, 0)`. -/
def monoIdent : GiMono := { perm := id, val := fun _ => (1, 0) }

/-- The three booked letter monomials as a shared book: `native_decide` evaluates closed
terms once, so the word walk below reads flat rows instead of re-deriving each letter's
nonzero columns for every word. -/
def letterMonoBook : List GiMono := (List.range 3).map letterMono

/-- The dense `32 × 32` identity table in the `giGet` coordinates. -/
def giIdentTab : GiTab :=
  (List.range 32).map fun i => (List.range 32).map fun j => if i = j then (1, 0) else (0, 0)

/-- The booked letter `a` as a dense table: the booked integer-part rows read through
`giGet`'s coordinates. -/
def letterTab (a : Nat) : GiTab :=
  (List.range 32).map fun i => (List.range 32).map fun j => letterEntry a i j

/-- A monomial as a dense table: row `i` carries `M.val i` at column `(M.perm i).val`. -/
def GiMono.toTab (M : GiMono) : GiTab :=
  (List.range 32).map fun i =>
    (List.range 32).map fun j =>
      if (M.perm (fin32 i)).val = j then M.val (fin32 i) else (0, 0)

/-- The words of length `n` over the certified letter alphabet `{0, 1, 2}`, the letters
recorded left-to-right as matrix factors; `[[]]` at `n = 0`. -/
def words : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 => (words n).flatMap fun w => [0, 1, 2].map fun a => a :: w

/-- The booked letter product of a word, in monomial form: the fold reads the shared
`letterMonoBook`, so each factor is a flat row, `~64` integer operations per letter. -/
def wordMono : List Nat → GiMono :=
  fun w => w.foldl (fun acc a => giMonoMul acc (letterMonoBook.getD a monoIdent)) monoIdent

/-- The booked letters' dense tables as one shared book. -/
def letterTabBook : List GiTab := (List.range 3).map letterTab

/-- The same product in the dense booked tables with `qMul`, in the same fold order:
the other side of the bridge. -/
def wordTab : List Nat → GiTab :=
  fun w => w.foldl (fun acc a => qMul acc (letterTabBook.getD a giIdentTab)) giIdentTab

/-- The Cartan projection `tr (C_k W)` of a monomial word matrix `W` (row `j` supported
at `p j`), reindexed by rows: `Σ j, (C_k)_{p j, j} · v j`, a `32`-term integer sum; the
row-monomial form needs no permutation inverse. -/
def wordCartanTraceM (k : Nat) (M : GiMono) : GIZ :=
  match M with
  | ⟨p, v⟩ =>
      ((List.range 32).map fun j =>
          giMulG (cartanEntry k (p (fin32 j)).val j) (v (fin32 j))).foldr giAddG (0, 0)

/-- The same, taking the word: the booked letter product of `w` first. -/
def wordCartanTrace (k : Nat) (w : List Nat) : GIZ := wordCartanTraceM k (wordMono w)

/-- The five Cartan projections of a word, in the order of `cartanTabs`: the word's
letter product is computed once and read by all five planes. -/
def wordCartanTraces (w : List Nat) : List GIZ :=
  let M := wordMono w
  (List.range 5).map fun k => wordCartanTraceM k M

/-- The exact integer survivor test on a word at the certified clock: some Cartan
projection of `C_k W` is nonzero in `giGet` coordinates. -/
def survivesMonoWord (w : List Nat) : Bool :=
  (wordCartanTraces w).any fun z => z != (0, 0)

/-- The survivors at length `n`: empty at the certified clock for every `n ≤ 10`. -/
def survivingWords (n : Nat) : List (List Nat) := (words n).filter survivesMonoWord

/-- The number of nonzero entries in row `i` of the booked letter `a`. -/
def rowNonzeroCount (a i : Nat) : Nat :=
  ((List.range 32).filter fun j => letterEntry a i j != (0, 0)).length

/-- The number of nonzero entries in column `j` of the booked letter `a`. -/
def colNonzeroCount (a j : Nat) : Nat :=
  ((List.range 32).filter fun i => letterEntry a i j != (0, 0)).length

/-- The three booked quarter-clock letters are monomial in the strong sense: each of
them carries exactly one nonzero entry per row **and** per column — `6144` entry
checks of the booked rows. This is what turns a word product into `~64` integer
operations instead of a `32³` dense contraction. -/
theorem letters_monomial :
    (List.range 3).all (fun a =>
        ((List.range 32).all (fun i => rowNonzeroCount a i == 1) &&
          (List.range 32).all (fun j => colNonzeroCount a j == 1))) = true := by
  simp only [colNonzeroCount, rowNonzeroCount]; decide

/-- The monomial form *is* the booked rows: for every booked letter and every booked
Cartan plane, `perm` points at the row's nonzero column and `val` carries the booked
entry there — `8192` entry checks of `letterEntry` and `cartanEntry`. -/
theorem mono_matches_dense :
    (((List.range 3).all fun a =>
          (List.range 32).all fun i =>
            ((letterMono a).perm (fin32 i)).val == letterNonzeroCol a i % 32 &&
              (letterMono a).val (fin32 i) == letterEntry a i (letterNonzeroCol a i)) &&
        ((List.range 5).all fun k =>
            (List.range 32).all fun i =>
              ((cartanMono k).perm (fin32 i)).val == cartanNonzeroCol k i % 32 &&
                (cartanMono k).val (fin32 i) ==
                  cartanEntry k i (cartanNonzeroCol k i))) = true := by
  simp only [cartanEntry, cartanMono, cartanNonzeroCol, fin32, letterEntry, letterMono, letterNonzeroCol]; decide

/-- The monomial walk agrees with the dense `qMul` walk over the booked letter rows on
all `39` words of lengths `1 … 3` — `39 × 1024` entry checks. This bridge is the
correctness guarantee that the census below runs on the booked matrices, not on a
private representation. -/
theorem word_bridge_dense :
    ((List.range 3).flatMap (fun i => words (i + 1))).all
      (fun w => (wordMono w).toTab == wordTab w) = true := by
  native_decide

set_option maxHeartbeats 200000000
set_option maxRecDepth 2000000

/-- The certified clock kills the survivor test outright: at the closed clock (`pi/4`,
the `"default_branch": "closed"` of `cl10/config.py`) the exact integer test
annihilates **every** word of the letter algebra at every length `1 … 10` — all
`88 572` words of `Σ_{n ≤ 10} 3^n`, the booked window of Table 4 through `n = 10` — and
not one of them survives. The booked census (`Data.wordBook`, `Words.S`) reads
`S_8 = 6560` of `6561`: that is a reading of the pinned float branch
`CL10_ANGLE = 0.2`, not of the certified clock; on the quarter clock there is no small
projection to threshold at all, only the zeros of `letter_cartan_traces_zero`. So the
archived `1e-13`-threshold census is branch data, not a discretized nonvanishing test. -/
theorem quarter_clock_survivors_empty :
    (List.range 10).all (fun i =>
        (words (i + 1)).all (fun w => survivesMonoWord w = false) = true) = true := by
  native_decide

/-- The census numbers beside the emptiness: the booked window holds `59 049` words
at `n = 10` and `6561` at `n = 8`, and the certified clock leaves none of them alive. -/
theorem quarter_clock_census_is_zero :
    (survivingWords 10).length == 0 ∧ (words 10).length == 59049 ∧
      (words 8).length == 6561 ∧ (survivingWords 8).length == 0 := by
  native_decide
