#!/usr/bin/env python3
"""Regenerate CL10/Data.lean from the certified companion, the official
V556 census JSON and the archived result JSONs that carry the certified
integer books (V539/V126/V548/V549/V565/V372/V259/V270/V272/V403/V418/V78/
V117/V43/V196/V126). Run from the repository root:

    .venv/bin/python LEAN/export_data.py
"""
import glob
import json
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def generator_data():
    from cl10 import clifford as C
    gs = [np.array(C.E.asnumpy(m)) for m in C.generators()]
    PH = {1: 0, -1: 2, 1j: 1, -1j: 3}
    out = []
    for g in gs:
        rows = []
        for i in range(32):
            nz = np.nonzero(np.abs(g[i]) > 0.5)[0]
            assert len(nz) == 1
            rows.append((int(nz[0]), PH[complex(g[i][nz[0]])]))
        out.append(rows)
    return out


def family():
    """The frozen V556 family, same code path as the experiment."""
    fam = [("canonique", list(range(45)))]
    for r in range(1, 45):
        fam.append(("rotation_%d" % r, list(np.roll(np.arange(45), r))))
    fam.append(("renverse", list(range(44, -1, -1))))
    for i in range(44):
        o = list(range(45))
        o[i], o[i + 1] = o[i + 1], o[i]
        fam.append(("adjacent_%d" % i, o))
    for b in range(9):
        o = list(range(45))
        blk = o[b * 5:(b + 1) * 5]
        o[b * 5:(b + 1) * 5] = blk[::-1]
        fam.append(("etape_%d" % b, o))
    rng = np.random.default_rng(556)
    for j in range(200):
        fam.append(("melange_%d" % j,
                    [int(x) for x in rng.permutation(45)]))
    return fam


def archive_json(family):
    """The official (non-smoke) results JSON of an archived family.

    The family directories sit under different parents
    (`root_rebuild`, `scales_loopfactor`, `dynamics_spectrum`, …), so the
    lookup is a glob over the parent; the results file always carries the
    lowercased family name, which is what separates `v403_run1_SCAFFOLD-BROKEN.json`
    from the official `v403_fifth_division_scaffold.json`.
    """
    hits = sorted(glob.glob(os.path.join(
        ROOT, "archive/experiments/*", family, "results",
        family.lower() + ".json")))
    if len(hits) != 1:
        print("no single certified artefact for %s: %s"
              % (family, [os.path.relpath(h, ROOT) for h in hits]))
        raise SystemExit(1)
    path = os.path.relpath(hits[0], ROOT)
    assert "smoke" not in path, path
    return json.load(open(hits[0]))


def field(doc, *keys):
    cur = doc
    for k in keys:
        cur = cur[k]
    return cur


def ln(xs):
    return "[" + ", ".join(map(str, xs)) + "]"


def ll(xss):
    return "[\n  " + ",\n  ".join(ln(x) for x in xss) + "\n  ]"


def lrows(rows):
    """The multi-line list layout over pre-formatted row strings."""
    return "[\n  " + ",\n  ".join(rows) + "\n  ]"


def lean_tuple(t):
    return "(" + ", ".join("true" if x is True else
                           "false" if x is False else str(x) for x in t) + ")"


def value_books():
    """The certified integer books, read from the archived result JSONs.

    Returns a list of (doc-comment, name, Lean type, Lean value) pairs, in
    emission order. Never a float, never re-typed by hand: every number is
    read off the artefact that the certification script `V554` books.
    """
    v539 = archive_json("V539_mots_ensembles")["data"]
    v126 = archive_json("V126_loop_enumeration")["data"]
    v548 = archive_json("V548_factorielle_des_mots")["data"]
    v549 = archive_json("V549_compte_egal_barreau")["data"]
    v565 = archive_json("V565_quotients_lectures")
    v372 = archive_json("V372_torus_singlet_tower_census")["data"]
    v555 = archive_json("V555_arithmetique_exacte")["data"]
    counts = [archive_json(f) for f in
              ("V259_singlet_kernel_census", "V270_neutral_composite_sector",
               "V272_dynamical_chain")]
    ranks = [archive_json(f) for f in
             ("V403_fifth_division_scaffold",
              "V418_icosahedral_tensor_extension_tribunal",
              "V78_lambda_protection", "V117_real_form", "V43_qca_spectrum",
              "V196_cell_definition")]

    # the certified quarter-clock sector letters: LEAN/sector_letters.py's own
    # JSON, status SECTOR-LETTERS-EXACT
    with open(os.path.join(ROOT, "LEAN/sector_letters.json")) as fh:
        sec = json.load(fh)["data"]
    assert sec["clockBranch"].startswith("certified quarter clock")
    assert len(sec["letters"]) == 3 and all(len(L) == 32 * 32
                                           for L in sec["letters"])
    assert [[round(p[0], 9), round(p[1], 9)] for p in sec["phases"]] == [
        [1.0, 0.0], [0.0, 1.0], [0.0, 1.0]]
    assert sec["sectorMult"] == [32, 288, 1120]
    assert sum(sec["sectorMult"]) == 1440
    for _lam in range(3):
        assert abs(int(sec["letterDen"][_lam])) == (
            45 * abs(int(sec["projectorDen"][_lam])) * 2 ** 45)
    assert max(abs(int(x)) for L in sec["letters"] for x in
               [v for pair in L for v in pair]) < 2 ** 63

    # the word book: V539's per-level counts, cross-checked against V126's
    # independent enumeration for n = 2..10
    levels = list(range(1, 13))
    srow = {n: int(v539["S_n"][str(n)]) for n in levels}
    mrow = {n: int(v539["mots_n"][str(n)]) for n in levels}
    cen = {int(r["n"]): r for r in v126["census"]}
    for n in range(2, 11):
        assert mrow[n] == 3 ** n == cen[n]["words"], n
        assert srow[n] == cen[n]["surviving"], n
    assert field(v126, "sectors", "count") == 3
    word = [(n, mrow[n], srow[n]) for n in levels]

    # the factorial-completion grid: (n, form 1..6, variant, hit)
    FORMS = ["v", "1+v", "1/(1+v)", "ln|v|", "v/(1-v)"]
    grid = v548["t1_grille"]
    assert len(grid) == int(v548["t1_grille_n_evalues"]) == 246
    assert not any(r["hit"] for r in grid)
    grows = []
    for r in grid:
        assert r["forme"] in ("F1", "F2", "F3", "F4", "F5", "F6"), r
        assert r["variante"] in FORMS, r
        grows.append((int(r["n"]), int(r["forme"][1:]),
                      FORMS.index(r["variante"]), bool(r["hit"])))

    # the Burnside-style orbit counts of the certified survivor family
    tc = v549["t1_comptes"]
    burn = [(n, int(tc["a_%d" % n]), int(tc["b_%d" % n]),
             int(tc["f_%d" % n])) for n in (6, 8, 9, 10, 12)]
    extras = [(int(tc["g_10"]), int(tc["h_10"]), int(tc["r_10"]),
               int(tc["s_10"]))]

    torus, cluster = v372["torus"], v372["cluster_census"]

    # the exact phase-class census of V555 E5: the `(index, count)` table,
    # emitted in the *string-sorted key order* so that it is row-for-row the
    # certified `CL10.Loop.kTable` literal (the artefact's own dict order is
    # enumeration order, the same 63 rows written differently)
    icen = {int(k): int(v) for k, v in v555["e5"]["table_k_count"].items()}
    irows = [(k, icen[k]) for k in sorted(icen, key=str)]
    assert len(irows) == 63 and sum(c for _k, c in irows) == 59049
    kdims = (int(field(counts[0], "data", "c2_spectrum", "kernel_dim")),
             int(field(counts[1], "data", "kernel_dim")),
             int(field(counts[2], "data", "chain_kernel_dim")))
    rank = [int(field(ranks[0], "data", "adjoint_table", "basis_rank")),
            int(field(ranks[1], "data", "t0_v", "burnside_rank")),
            int(field(ranks[2], "data", "n_A")),
            int(field(ranks[3], "data", "T1", "intertwiner_rank")),
            int(field(ranks[3], "data", "T1", "intertwiner_nullity")),
            int(field(ranks[4], "data", "one_object", "n_levels")),
            int(field(ranks[5], "data", "content", "levels")),
            int(field(v126, "sectors", "count"))]

    return [
        ("""The word book: the certified free-word and survivor counts per
level, `n = 1..12`, as `(n, 3^n, S_n)`. Source: the `S_n`/`mots_n` tables of
V539 (`v539_mots_ensembles.json`), cross-checked by this exporter against the
independent V126 enumeration (`v126_loop_enumeration.json`, `data.census`,
`n = 2..10`). The survivor predicate is V539's float-thresholded Cartan test on
`complex128`, so the exact zero test is *certified through that run*, not proved
over the angle layer (which carries the transcendental `cos(1/5)`, `sin(1/5)` of
`CL10_ANGLE = 1/5`).""",
         "wordBook", "List (Nat × Nat × Nat)",
         lrows([lean_tuple(t) for t in word])),
        ("""The factorial-completion grid: the 246 factorial-shaped forms
`(n, form 1..6, variant, hit)` scanned by V548 (`t1_grille`,
`t1_grille_n_evalues = 246`), variant index into the frozen order
`v, 1+v, 1/(1+v), ln|v|, v/(1-v)`. Every booked row has `hit = false`; the
exporter asserts both the row count and the emptiness of the hit set.""",
         "factorialGrid", "List (Nat × Nat × Nat × Bool)",
         lrows([lean_tuple(t) for t in grows])),
        ("""The orbit-count book of the certified survivor family:
`(n, a_n, b_n, f_n)` for `n` in `{6, 8, 9, 10, 12}`, from V549
(`t1_comptes`). V549's own verdict is `COMPTE-HORS-BARREAU` with
`pass = False` (no count equals its rung); the integers are booked by V554
and are what this book carries.""",
         "burnsideBook", "List (Nat × Nat × Nat × Nat)",
         lrows([lean_tuple(t) for t in burn])),
        ("""The orbit extras at `n = 10` booked by V549:
`(g_10, h_10, r_10, s_10)`; the script's own guard is
`assert (S_10 - g_10) % 5 == 0` with `s_10 = (S_10 - g_10) / 5`
(script lines 262-283), which `CL10.Words.orbit_count_derived` re-decides over
the certified `S 10`.""",
         "orbitExtras", "List (Nat × Nat × Nat × Nat)",
         lrows([lean_tuple(t) for t in extras])),
        ("""The reading-count book: the `n_lectures = 626` readings of V565
(`n_paires = 195625 = Nat.choose 626 2` is derived in the kernel, not booked
here as a list).""",
         "quotientBook", "List Nat", ln([int(v565["n_lectures"])])),
        ("The booked `n_hits` of the same V565 pair scan.",
         "quotientHits", "Nat", str(int(v565["n_hits"]))),
        ("""The torus composite book: `(sites, bonds, adjacent_pairs,
bond_orbits)` from V372 (`data.torus`) — the 8-site cube with its 12 bonds.""",
         "torusBook", "List (Nat × Nat × Nat × Nat)",
         lrows([lean_tuple((int(torus["sites"]), int(torus["bonds"]),
                         int(torus["adjacent_pairs"]),
                         int(torus["bond_orbits"]))) ])),
        ("""The singlet-cluster census of the same V372 artefact:
`(ker_ell1, ker_ell2, dim_ell1_fiber, dim_ell2_fiber)`.""",
         "clusterCensus", "List (Nat × Nat × Nat × Nat)",
         lrows([lean_tuple((int(cluster["ker_ell1"]), int(cluster["ker_ell2"]),
                         int(cluster["dim_ell1_fiber"]),
                         int(cluster["dim_ell2_fiber"]))) ])),
        ("""The kernel-dimension book: `V259` `c2_spectrum.kernel_dim`,
`V270` `kernel_dim`, `V272` `chain_kernel_dim`. The `0` is a *measured*
emptiness over the `6^3` grid of V259, not a proved one.""",
         "kernelDims", "List (Nat × Nat × Nat)",
         lrows([lean_tuple(kdims)])),
        ("""The rank book: `V403` `adjoint_table.basis_rank`, `V418`
`t0_v.burnside_rank`, `V78` `n_A` (the size of the traceless-Hermitian
perturbation sample), `V117` `T1.intertwiner_rank` and
`T1.intertwiner_nullity`, `V43` `one_object.n_levels`, `V196`
`content.levels`, `V126` `sectors.count`. All eight are ranks or counts taken
by `numpy.linalg.matrix_rank` or by enumeration; the kernel ties each to its
exact shape, not to the measurement.""",
         "rankBook", "List Nat", ln(rank)),
        ("""The exact phase-class census of V555 E5: the `(index, count)` table
`data.e5.table_k_count` of `v555_arithmetique_exacte.json` — the `63` even phase
classes of the `3^10 = 59049` certified link words, with the number of words in each
class — emitted in the string-sorted index order, which is the order of the
certified `CL10.Loop.kTable` literal (the artefact's own dict order is enumeration
order, the same rows written differently). The exporter asserts the `63` rows and
the count-sum `59049`; `CL10.Loop.kTable_matches_indexCensus` decides that the two
tables are the same rows.""",
         "indexCensus", "List (Int × Nat)",
         lrows([lean_tuple(t) for t in irows])),
        ("""The three sector letters of the **certified quarter clock**
(`eta = pi/4`), as Gaussian-integer `32 × 32` rows: `letterRows lam i j = (re, im)`
of the integer letter `L_lam`, where the letter of the chain is
`exp(i (pi/8) ev_lam) * L_lam / letterDen lam` and the three phases are exactly
`(1, i, i)`. Source: `LEAN/sector_letters.py` (`sector_letters.json`, status
`SECTOR-LETTERS-EXACT`), which rebuilds the `T.L` spectral projectors as exact
Lagrange polynomials and `G = 2^(-45/2) * Ghat` from the 45 certified plane factors,
and asserts there the projector law, the identity resolution, the vanishing spectral
cubic, and the letter against its float rebuild (`< 1e-10`). The archived
`V126`/`V539` survivor census runs on the pinned float branch `CL10_ANGLE = 0.2`; at
this quarter clock the five Cartan projections of the letters vanish **exactly** — the
degeneracy V539's own header records (« à pi/4 le recensement dégénère, consigné V126 ») —
decided for
the booked rows by `CL10.Words.letter_cartan_traces_zero`.""",
         "letterRows", "List (List (List (Int × Int)))",
         lrows([lrows([ln([lean_tuple(tuple(pair))
                           for pair in L[k * 32:(k + 1) * 32]])
                       for k in range(32)])
                for L in sec["letters"]])),
        ("""The single denominator of each certified letter:
`45 * den_lam * 2^45` — the bond trace, the Lagrange denominator of the `T.L`
projector (`den` from the eigenvalue gaps of `(-32, -12, 4)`, i.e. `720`, `-320`,
`576`), and the quarter-clock scale of `G = 2^(-45/2) * Ghat`. Read from
`LEAN/sector_letters.json`; the exporter asserts
`|letterDen lam| = 45 * |projectorDen lam| * 2^45`.""",
         "letterDen", "List Int", ln([int(d) for d in sec["letterDen"]])),
        ("""The level split of the three Casimir eigenspaces `-32, -12, 4` of `T.L`
over its `32 x 45 = 1440` levels: `(32, 288, 1120)`, the ranks of the exact
projectors (`LEAN/sector_letters.py`, cross-checked there against `V126
sectors.count = 3` and against the exact spectral cubic, which vanishes in integer
arithmetic). This is the multiplicity reading behind
`CL10.Loop.sector_count_three`, with the projectors' exact ranks attached.""",
         "sectorMult", "List Nat", ln([int(m) for m in sec["sectorMult"]])),
    ]


BUCKETS = ("canonique", "rotation", "renverse", "adjacent", "etape", "melange")


def bucket(name):
    if name == "canonique":
        return "canonique"
    for tag in BUCKETS[1:]:
        if name.startswith(tag):
            return tag
    raise AssertionError(name)


def composition_books(fam, closed_names):
    """The V556 census split by family bucket, and the same split for the
    orderings that keep the order-eight closure at the quarter clock."""
    tags = [bucket(n) for n, _p in fam]
    comp = [tags.count(t) for t in BUCKETS]
    ctags = [bucket(n) for n, _p in fam if n in closed_names]
    ccomp = [ctags.count(t) for t in BUCKETS]
    assert sum(comp) == len(fam) == 299 and sum(ccomp) == len(closed_names) == 79
    return [
        ("""The V556 ordering census split by family bucket — canonical, the 44
nontrivial cyclic rotations, reversal, the 44 adjacent transpositions, the 9
stage reversals, the 200 seeded shuffles. Computed from the frozen family
above, never typed.""",
         "censusComposition", "List Nat", ln(comp)),
        ("""The same buckets restricted to the `79` orderings that keep the
order-eight closure at the quarter clock (`data.fermetures_pi4`): `1` canonical,
`44` rotations, `1` reversal, `7` transpositions of commuting factor pairs, `2`
stage reversals, `24` of the `200` shuffles.""",
         "closedComposition", "List Nat", ln(ccomp)),
    ]


def main():
    hdata = generator_data()
    fam = family()
    cen = archive_json("V556_census_ordres")["data"]["census"]
    closed_names = set(cen["fermetures_pi4"])
    pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]

    def encode(o):
        return [10 * pairs[k][0] + pairs[k][1] for k in o]

    census = [encode(p) for _n, p in fam]
    closed = [encode(p) for n, p in fam if n in closed_names]
    assert len(census) == 299 and len(closed) == 79

    hblock = ("def hdataAll : List (List Nat) :=\n  [\n"
              + ",\n".join("  " + ln([q + r * 100 for q, r in hdata[a]])
                           for a in range(10))
              + "\n  ]\n\n"
              + "def hdata (a : Fin 10) : List Nat := (hdataAll.getD a.val [])\n")
    tail = TAIL % (ln([10 * a + b for a, b in pairs]), ll(census), ll(closed))
    books = ("\n/-! ## The certified value books\n\n"
             "Integers read off the archived result JSONs by "
             "`LEAN/export_data.py`,\nnever re-typed; each book names its "
             "artefact in its own doc-comment.\n-/") + "\n" + "\n".join(
        "/--\n%s\n-/\ndef %s : %s := %s\n" % (doc, name, ty, val)
        for doc, name, ty, val
        in value_books() + composition_books(fam, closed_names))
    with open(os.path.join(ROOT, "LEAN/CL10/Data.lean"), "w") as fh:
        fh.write(HEAD + hblock + tail + books)
    print("wrote LEAN/CL10/Data.lean")


HEAD = """/-
Raw data for the CL10 formalization, copied from the certified companion
(`cl10/clifford.py`) and the official V556 census JSON. Generated by
`LEAN/export_data.py`, never re-typed by hand.
-/
module
import Mathlib

@[expose] public section

set_option maxRecDepth 60000

/-! ## The ten Clifford generators as monomial data

`hdata a ! i = (sigma i, phase i)`: the generator `h_a` has its only nonzero
entry on row `i` at column `sigma i`, equal to `i ^ phase i`, phases in
`{1, i, -1, -i}` (Gaussian integers). -/
"""

TAIL = """
/-! ## The 45 plane-rotation factors and the V556 census of orderings

A factor is encoded as the natural number `10 * a + b` with `a < b`
(`pairs45` is the lexicographic list used by the companion); an ordering is
a list of the 45 factor codes; `census` is the frozen family of 299 orderings
and `closed` the 79 that realize the order-8 closure at the quarter clock. -/
def pairs45 : List Nat := %s

def census : List (List Nat) := %s

def closed : List (List Nat) := %s
"""

if __name__ == "__main__":
    main()
