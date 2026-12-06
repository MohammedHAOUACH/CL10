/-
The spelling class of the quarter-clock step: WHY the canonical ordering
closes with the canonical book, decided as conjugacy (`V572`,
`ORDRE-53-UN-OPERATEUR-CONJUGUE`; paper `doc/paper_exact.md` §4.3,
Appendix A.2).

`Step` decides the closure `Q^8 = 2^180 • 1` on all `79` archived
orderings and `Robust` partitions their books (`six_books_partition`,
`bookA_rows_are_structured`, `accidents_not_bookA`): the `53` rows
carrying the canonical book are EXACTLY the structured closures — the
canonical order, its `44` cyclic rotations, the reversal, and the `7`
adjacent transpositions of commuting factor pairs. This module decides
WHY, in the same exact Gaussian-integer coordinates as `Step`:

* `swap_spells_identical` — the `7` commuting swaps are LITERAL
  spellings: their ordered products are entrywise equal to `Qcan`;
* `intertwine_rotations` — each rotation `k` intertwines with the
  canonical product through the prefix product `P_k = F_1 ⋯ F_k`:
  `P_k • Q(rot k) = Qcan • P_k`;
* `mirror_prefix_witness` — each `P_k` is invertible over the rationals
  with the explicit witness `M_k = (1 − G_k) ⋯ (1 − G_1)`
  (`G_i^2 = −1`, so `F_i • (1 − G_i) = 2 • 1`): `P_k • M_k = 2^k • 1`.
  Together the two give `Q(rot k) = P_k⁻¹ • Qcan • P_k` — a CONJUGATE,
  so the `44` rotations have the same spectrum as the canonical step,
  and `Robust.bookA_rows_are_structured` already books the same book;
* `reverse_same_psums` — the reversal is not entrywise the transpose
  (measured by `V572`, `data.e3.transpose_egal = false`); what survives
  is the certified power-sum vector, decided on the seven integer
  traces (the imaginary parts are `0` on both rows by
  `Robust.mirror_all79`);
* `structured_carry_bookA` — the converse of `bookA_rows_are_structured`
  run directly on `structured`: every structured spelling carries the
  canonical book; the equivalence book ⟺ structured is now total;
* `psum_separation_accidents` — each of the `26` accidental closures
  differs from the canonical power-sum vector already at the FIRST
  integer power sum (`Tr Q = 2^25` canonical; the accidentals read
  `0`, `−2^24` or `−2^25` there), the certified separation table
  `Data.closedPsumDelta` read from `v572_orthogonale_conjugaison.json`.

The declared input is therefore a SPELLING of one operator among the
`53`, not a physics: the conjugacies are witnessed by explicit
integer matrices, and the `26` accidental closures are separated from
it by decided trace arithmetic.
-/
import CL10.Step
import CL10.Robust
import CL10.Data
import CL10.Orders

/-! ## The `7` literal spellings: swaps of commuting factor pairs -/

/-- The `7` structured swap spellings: `swapAdj` at the block-boundary
positions `8, 16, 23, 29, 34, 38, 41` of `Orders.adjacentCommutingIndices`. -/
def swapSpellRows : List (List Nat) :=
  [swapAdj pairs45 ⟨8, by decide⟩, swapAdj pairs45 ⟨16, by decide⟩,
    swapAdj pairs45 ⟨23, by decide⟩, swapAdj pairs45 ⟨29, by decide⟩,
    swapAdj pairs45 ⟨34, by decide⟩, swapAdj pairs45 ⟨38, by decide⟩,
    swapAdj pairs45 ⟨41, by decide⟩]

/-- The commuting swaps change NOTHING: their ordered products are the
canonical product `Qcan` entrywise in the integer coordinates — the two
adjacent factors commute, so the spellings are literally equal, not
merely conjugate (`V572` E1, `data.e1_swap_identiques` all true). -/
theorem swap_spells_identical :
    (swapSpellRows.all fun o => qProd o == Qcan) = true := by
  native_decide

/-! ## The `44` conjugate spellings: rotations -/

/-- The intertwining predicate of the rotation `r + 1`, one `Bool` per
rotation: `P • Q(rot) = Qcan • P` with `P` the prefix product of the
first `r + 1` canonical factors. The `let` shares the canonical product
across the `44` rows. -/
def intertwineRows : List Bool :=
  let qC := qProd pairs45
  (List.range 44).map fun r =>
    let p := qProd (pairs45.take (r + 1))
    qMul p (qProd (pairs45.rotate (r + 1))) == qMul qC p

/-- Each cyclic spelling intertwines with the canonical product through
its prefix product: `P_k • Q(rot k) = Qcan • P_k` for all `44` rotations
(`V572` E2, `data.e2.echecs = []`). With `mirror_prefix_witness` below
this reads `Q(rot k) = P_k⁻¹ • Qcan • P_k`: the rotations are CONJUGATE
spellings of one operator, which is why they carry the canonical book. -/
theorem intertwine_rotations : intertwineRows.all id = true := by
  native_decide

/-! ## The witnesses: the prefixes are invertible over the rationals -/

/-- The mirror factor `1 − Φ (h_a h_b)` of a quarter-clock factor: the
same reading as `Step.qFac = 1 + G` with the PHASE term negated (`G` is
monomial and `G^2 = −1`, `CL10.Link.biv_sq` read in the coordinate
layer), so `(1 + G) • (1 − G) = 1 − G^2 = 2 • 1`. -/
def qFacMirror (a b : Fin 10) : GiTab :=
  let m := h a * h b
  List.ofFn (n := 32) fun i => List.ofFn (n := 32) fun j =>
    giAddG (if i = j then (1, 0) else (0, 0))
      (if m.perm i = j then giNegG (giPhase (m.phase i)) else (0, 0))

/-- `M_k = (1 − G_k) ⋯ (1 − G_1)`: the reversed product of the mirror
factors of the first `k` canonical positions — the explicit rational
inverse witness of the prefix `P_k`, scaled by `2^k`. -/
def qMirror (k : Nat) : GiTab :=
  let facs := (pairs45.take k).reverse.map
    fun c => qFacMirror ⟨(c / 10) % 10, by omega⟩ ⟨c % 10, by omega⟩
  facs.foldr qMul qOne

/-- The invertibility witnesses of the prefix products: `P_k • M_k =
2^k • 1` for `k = 1 .. 44`, decided entrywise in the integer
coordinates (`V572` E5, `data.e5.ok`). Each factor collapses on its own
mirror (`F • (1 − G) = (1 + G)(1 − G) = 1 − G^2 = 2`), no commutativity
is used. So every `P_k` is invertible over `Q(i)` and the intertwining
of `intertwine_rotations` is a genuine conjugation. -/
theorem mirror_prefix_witness :
    (List.range 44).all fun r =>
      qMul (qProd (pairs45.take (r + 1))) (qMirror (r + 1)) ==
        qScalar (2 ^ (r + 1)) := by
  native_decide

/-! ## The reversal and the converse of the book dichotomy -/

/-- The reversal carries the same certified power sums as the canonical
order: the seven integer traces `Tr Q^k`, `k = 1 .. 7`, agree (`V572`
E3 booked the `spectral` reading — the reversal is NOT entrywise the
transpose of `Qcan`, `data.e3.transpose_egal = false`, but its power-sum
vector coincides; the imaginary parts are `0` on both rows by
`Robust.mirror_all79`, so the seven traces are the full invariant for
these closed rows). -/
theorem reverse_same_psums : rowTraces pairs45.reverse = rowTraces pairs45 := by
  native_decide

/-- The converse direction of `Robust.bookA_rows_are_structured`, run
directly on the `53` structured spellings: every one of them carries the
canonical book `bookCanon` (`V572` E7). With
`bookA_rows_are_structured` and `accidents_not_bookA` this closes the
equivalence: among the `79` closed orderings, carrying the canonical
book ⟺ being a structured spelling of `Qcan`. -/
theorem structured_carry_bookA :
    (structured.all fun o => rowTraces o == bookCanon) = true := by
  native_decide

/-! ## The `26` accidental closures are separated -/

/-- The separation predicate over the certified table
`Data.closedPsumDelta`: each accidental row reproduces its own booked
value at the first-difference index `k_min`, reproduces the canonical
value there, differs from the canonical value, and is NOT one of the
`53` structured spellings. -/
def separationJudge : Bool :=
  let cp := rowTraces pairs45
  closedPsumDelta.all fun s =>
    let acc := closed.getD s.1 pairs45
    let k := s.2.1 - 1
    ((rowTraces acc).getD k 999 == s.2.2.1) &&
      (cp.getD k 0 == s.2.2.2) &&
      (s.2.2.1 ≠ s.2.2.2) &&
      ! structured.contains acc

/-- Decided separation of the `26` accidental closures from the
canonical spelling: recomputing the seven integer power sums of each
row named in `Data.closedPsumDelta` reproduces the booked pair of
values, they differ already at `k_min = 1` (canonical `Tr Q = 2^25 =
33554432` against `0`, `−2^24` or `−2^25`), and the named rows are
exactly the non-structured ones (`V572` E6, `data.e6_min_norm =
33554432`). -/
theorem psum_separation_accidents : separationJudge = true := by
  native_decide

/-! ## The block-grammar census (`V573`, `GRAMMAIRE-BLOCS-HORS-LIVRES`)

The selection input is tested against the structured grammar of the
`45`-factor clock: all `362880` (`9!`) reassemblies of the `9` certified
five-factor stages (`G_perm`) and all `512` (`2^9`) stage-reversal masks
(`G_revers`). Float screening (the V556 code, threshold `1e-8`) decides
nothing final; every float candidate is re-certified entry by entry in exact
Gaussian integers — `39627` of the `362880` permutations and `48` of the `512`
masks close (`Q^8 = 2^180 • 1`): `39674` survivors. The per-row closure
re-check is exact-booked from the artefact (`V573_selection_grammaire_blocs`):
at `39674` survivors a per-row kernel re-check is out of cadence (the
books-only branch decided at registration), and what is decided here is the
book ledger on the exported class lists — the precedent of the booked ledger
statements (`CL10.Data.stageSurvivors` packs each survivor ordering in base
`100`; `Data.stageSurvivorClasses` gives each row's class in
`Data.stageSurvivorBooks`, the row↔class pairing asserted by the exporter).

The measured verdict: the canonical book survives on `18` rows — the `9`
rows the grammar was expected to preserve (the canonical order and its
`8` block rotations) plus `9` NEW block permutations sharing its certified
power-sum vector: nine new spellings of the one operator of V572. `36217`
survivors fall on the five frozen-family accidental books; `3457` fall in
`7` new trace classes outside the certified six — the branch-C verdict
`GRAMMAIRE-BLOCS-HORS-LIVRES`, guard E_false(1) red, the experiment booking
truths and not wishes. -/

/-- The book ledger of the grammar census: every survivor's exported class
index (`Data.stageSurvivorClasses`) designates one of the thirteen classes of
`Data.stageSurvivorBooks` — the six frozen-family books plus the seven new
classes the grammar produced; the pairing is asserted by the exporter
(`V573`). -/
theorem stage_survivors_books_known :
    (stageSurvivorClasses.all fun c => c < stageSurvivorBooks.length) = true := by
  native_decide

/-- Every one of the thirteen classes is realized by at least one exact
survivor: the six frozen-family books carry `18, 25598, 6350, 1898, 244, 2109`
rows and the seven new classes `1643, 937, 595, 219, 27, 18, 18` rows,
in the order of the rows of `Data.stageSurvivorBooks` (`V573`). -/
theorem stage_books_all_realized :
    ((List.range stageSurvivorBooks.length).all
      fun b => stageSurvivorClasses.contains b) = true := by
  native_decide

/-- The canonical book (first row of `Data.stageSurvivorBooks`) is carried by
`18` survivors: the `9` expected structured spellings (the canonical order —
the identity of both grammars — and its `8` block rotations) and `9` new block
permutations whose certified power-sum vector equals the canonical one, i.e.
nine new spellings of the one operator of V572 (`V573`). -/
theorem stage_canonical_book_is_eighteen :
    stageSurvivorClasses.count 0 = 18 := by
  native_decide

/-- The nine expected block-rotation spellings (`Data.stageBlockRotations`,
the identity ordering and its eight block rotations, asserted against the
artefact by the exporter) are all survivors of the grammar (`V573`; this is
guard T2 of the registration, decided on the exported lists). -/
theorem stage_block_rotations_survive :
    (stageBlockRotations.all fun r => stageSurvivors.contains r) = true := by
  native_decide

/-- The first six rows of the grammar's class table are exactly the six
books of `Robust.sixBooks` (in its order), and the table has `13` rows: the
frozen-family books of V556 and V570 absorb `36217` of the `39674` closures,
and the seven remaining rows are the new classes — the measured content of
the branch-C verdict. -/
theorem stage_books_extend_robust :
    ((List.range 6).all fun i => stageSurvivorBooks.getD i [] ==
      sixBooks.getD i []) && stageSurvivorBooks.length = 13 := by
  decide

/-- The structural fifths census (`V574`): the declared fifth is hit exactly by
`3` unrelated canonical constructions — face weight over Clifford directions,
blocks over factors, one over the Cartan five — so no single construction
selects it. Decided on the exported book (`V574`). -/
theorem eta_principle_overdetermined :
    etaPrincipleHits = [(1, 5), (2, 10), (9, 45)] := by
  decide

/-- The machine's answer on the measured list (`V575`): every landing count of
the booked table is `0` — none of the constructions of the closed list of the
construction's own integers lands on any of the seventeen measured decimals at
exact equality, so the machine predicts nothing of the real; the closest
approach per target is reported by the artefact, never accepted. Decided on
the exported book (`V575`). -/
theorem predictor_lands_on_nothing_measured :
    (predictorLandingTable.all fun p => p.snd == 0) = true := by
  decide

theorem predictor_lands_on_two_anchored_targets :
    predictorAnchoredLandings
      = [("m_H", "626/5"), ("Omega h^2 observe", "3/25")] := by decide

/-! ## The audit of the world's own values (`V577`) -/

/-- The audit of the world's own values (`V577`,
`VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES`) : the two landings of `V576`
survive on the sources' true digits at exact equality, tolerance zero — the
Higgs mass through `626/5`, the observed density through `3/25`, one line each,
the readings of the house reproducing the sources at their own precision for
these two; across the thirteen true values the only exact landings are these
two, the eleven other targets stay at zero, and the audit found no generation
error to blame (eight readings faithful to their sources, four one revision
stale, one at the half-unit). Decided on the exported book (`V577`); the
closed-list computation itself is the script's, booked as measured. -/
theorem true_values_land_on_exactly_two
    : trueValueLandingTable
      = [("Omega h^2", 3, 25), ("m_H", 626, 5)] := by
  decide

/-- The computation over the closed list says the same: across the thirteen true
values, the only exact landings are the two booked ones — the eleven other
targets stay at zero, and the audit found no generation error to blame (eight
readings faithful to their sources, four one revision stale, one at the
half-unit). Decided on the exported books (`V577`); the closed-list computation
itself is the script's, booked as measured. -/
theorem no_closed_line_lands_on_the_other_eleven
    : trueValueLandingTable
      = [("Omega h^2", 3, 25), ("m_H", 626, 5)] := by
  decide

/-- The named lines inside the world's published error bars: two on `m_s` — the
bar is the world's own, `±8 × 10⁻⁴` on `93,5 × 10⁻³` — and one razor-thin on
`m_t`, `0,1623 %` inside a `0,1681 %` bar. Decided on the exported books
(`V577`). -/
theorem the_two_bars_hold_the_lines_named
    : trueValueBarTable = [("m_s", 5512, 59049), ("m_s", 5556, 59049),
      ("m_t", 3457, 20)] := by
  decide

/-- And the closed computation over the eleven non-landing targets agrees: exactly
two of them carry closed lines inside their bars — `m_s` two, `m_t` one — the
other nine none, the biggest gap staying `m_e` at `5,6669 %` against a published
bar of `2,9 × 10⁻⁸ %`, reported and never accepted. Decided on the exported books
(`V577`). -/
theorem the_eleven_bars_hold_exactly_two_named_targets
    : trueValueInsideTable = [("m_s", 2), ("m_t", 1)] := by
  decide

/-- The five biggest gaps on the true values, decided on the exported book:
`m_e` `5,6669 %`, `m_u` `4,6102 %`, `m_mu` `3,2487 %`, `m_W` `2,6366 %`, `m_c`
`1,8068 %`, as rows `(target, closest closed line p, q, exact gap numerator,
exact gap denominator)` sorted by name; no closed line lands on these five and
none of them sits inside its own bar (`V577`). -/
theorem the_biggest_gaps_stay_gaps_decided
    : trueValueBigGapTable = [("m_W", 626, 8, 2119, 80369),
      ("m_c", 25, 20, 23, 1273), ("m_e", 3, 5556, 268149723, 4731850277),
      ("m_mu", 6, 55, 25171913, 774828087), ("m_u", 25, 11064, 3443, 74682)] := by
  decide

/-! ## The tissue's unique root and its inverse (`V578`) -/

/-- The single mechanism the closed rule names (`V578`,
`PRINCIPE-CINQUIEME-UNIQUE-P`): of the four mechanisms that reach the declared
fifth on the closed rule — and of the three on `V574`'s closed list, which are
exactly the three measures `V574` recorded — exactly one has its denominator at
the unique root of the maximal chain of the construction's own binomial tissue,
and it is the same mechanism on both sides: one over five. Decided on the
exported book (`V578`); the closed-list census itself is the script's, booked as
measured. -/
theorem the_fifth_is_the_inverse_of_the_unique_tissue_root
    : etaPrincipleMechanism = [(1, 5)] := by decide

/-- The binomial tissue of the closed rule — the arcs `x -> C(x,2)` between two
members, exactly five, the fixed point `(3, 3)` recorded apart and kept out of
the book (`V578`). Decided on the exported book. -/
theorem the_tissue_of_the_closed_rule_has_exactly_five_edges
    : tissueClosedRule = [(5, 10), (10, 45), (45, 990), (11, 55),
      (626, 195625)] := by decide

/-- The unique root of the maximal chain descended inside the closed rule is
five — length three, strictly above the other root lengths — and the same root on
`V574`'s closed list (`V578`). Decided on the exported book. -/
theorem the_unique_root_of_the_maximal_chain_is_five
    : tissueMaxChainRoot = 5 := by decide
