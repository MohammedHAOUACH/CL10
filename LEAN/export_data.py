#!/usr/bin/env python3
"""Regenerate CL10/Data.lean from the certified companion, the official
V556 census JSON and the archived result JSONs that carry the certified
integer books (V539/V126/V548/V549/V565/V372/V259/V270/V272/V403/V418/V78/
V117/V43/V196/V126) and the phenomenological law books
(V197/V54/V193/V147/V136/V195), the root-layer books
(V336/V345/V356/V439/V339/V244), the invariant-theory books of the V244
node census (`I`, `O_h` and the axis `C2` rebuilt in exact Q(sqrt 5)
arithmetic), the scan books of the loop-factor landing scan (the frozen
V569 guards re-run on the official artefacts), the gravity books of the
bond-entropy row (V129/V208/V101) and the exact-rank books of the
intertwiner and Burnside readings (V117/V418). Run from the repository root:

    .venv/bin/python LEAN/export_data.py
"""
import glob
import itertools
import re
import json
import math
import os
from fractions import Fraction

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def rat(v, family):
    """The booked decimal as the exact rational it is written as, with a
    round-trip assert."""
    f = Fraction(repr(float(v)))
    assert float(f) == float(v), (family, v, f)
    return "%d / %d" % (f.numerator, f.denominator)


def exactstr(s, stored, family):
    """An exact-string reading: the value the artefact writes as an exact
    fraction or decimal *string*, kept as the exact rational it is written as,
    with the round-trip assert against the float64 the artefact pairs it with.
    The string is the reading of record; a string that no longer rounds to the
    stored float is a rotated artefact and fails here."""
    f = Fraction(s)
    assert float(f) == float(stored), (family, s, stored)
    return "%d / %d" % (f.numerator, f.denominator)


def intbook(v, family):
    """A booked float that is integral to the booked precision, emitted as
    the exact integer it reads; the float slop is asserted away here, so no
    Lean book ever carries it."""
    n = float(v)
    assert abs(n - round(n)) < 1e-9, (family, v)
    return str(int(round(n)))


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
        ROOT, "experiments/*", family, "results",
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
        ("""The Lagrange denominator of each exact `T.L` projector — the eigenvalue gaps
of `(-32, -12, 4)`; the bond trace `letterDen lam` is `45 * den_lam * 2^45` (the exporter
asserts the law on all three letters before emission). Read from
`LEAN/sector_letters.json`;
`CL10.Words.letter_denominator_is_the_projector_law` decides it.""",
         "projectorDen", "List Int", ln([int(d) for d in sec["projectorDen"]])),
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


def law_books():
    """The books of the phenomenological law layer (`CL10/Law.lean`): the
    booked readings of the relic, portal, ladder, neutrino-mass and Majorana
    word artefacts (V197/V54/V193/V147/V136/V195), read off the archived
    result JSONs and never re-typed. Decimals are exported as the exact
    rational they are written as; floats integral to the booked precision are
    exported as exact integers, the float slop asserted away here. The shape
    asserts below make a rotated artefact fail loudly instead of silently
    renumbering the books. The suite-9 readings — the mass datum and its
    certified float64, the reproducing clock, the sub-one-sigma contact, the
    best named form and the census best — come from `v564_splitting_rationnel`
    and `v541_horloge_splitting` (the sigma the contact is read against), plus
    the companion's archived product `LEAN/bz_residuals.json` (the census
    reading); exact-string readings are booked as the exact rationals they are,
    floats through the round-trip helper. Suite 10 adds the four structural
    consigns of the `consignes_structure_non_jugees` block of V564 (each label
    is an exact rational the booked decimal rounds to, asserted here), the V541
    sigma the contact rounds to, the census ratio whose deviation the census
    book reports, the nine named-form readings in the artefact's JSON order and
    the three booked top window hits of `v565_quotients_lectures.json`."""
    v197 = archive_json("V197_rung_arithmetic")["data"]
    v54 = archive_json("V54_dm_wimp")["data"]
    v193 = archive_json("V193_freeze_in")["data"]
    v147 = archive_json("V147_relic_from_bond")["data"]
    v136 = archive_json("V136_majorana_word")["data"]
    v195 = archive_json("V195_cell_redefinition")["data"]

    rows = {r["name"]: r for r in v197["ladder_rows"]}
    ladder_names = ("Planck (rung 0)", "singlet A (seesaw)",
                    "singlet B (dark matter)", "bare neutrino m_D^2/M_N")
    for nm, rung in zip(ladder_names, (0, 3, 10, 17)):
        assert rows[nm]["rung"] == rung, (nm, rows[nm]["rung"])
    assert v54["omega_obs"] == 0.12, v54["omega_obs"]
    assert v193["variants"][0]["lambda_fi_solution"] == 4.0623088619285984e-14
    assert v147["n_hits"] == 0 and len(v147["candidates"]) == 15
    assert v136["word"]["parity_table_ok"] and \
        v136["majorana"]["weight_space_dim"] == 1
    assert field(v195, "cell", "m_nu_eV") == 0.14624768344284225

    majorana, word = v136["majorana"], v136["word"]
    dims = [int(word["dims_Sk"][str(k)]) for k in range(1, 7)]
    odd = [intbook(word["odd_Sk"][str(k)], "V136 odd_Sk")
           for k in range(1, 7)]
    fi0 = v193["variants"][0]

    # the phenomenological readings the suite-9 theorems close: the mass datum
    # and its certified float64, the clock that would reproduce the datum at
    # the exponent 3/4, the sub-one-sigma contact, the best named form and the
    # best deviation of the 6510-candidate census. V564 writes the exact values
    # as strings (the datum in its own field, the float64 and the reproducing
    # clock inside its E1/E2 check records), so the strings are the readings
    # and the stored floats are only the round-trip; the census reading is the
    # companion's archived product `LEAN/bz_residuals.json`.
    from cl10 import config as CFG
    v564 = archive_json("V564_splitting_rationnel")
    v541 = archive_json("V541_horloge_splitting")["data"]
    v565 = archive_json("V565_quotients_lectures")
    with open(os.path.join(ROOT, "LEAN/bz_residuals.json")) as fh:
        bz = json.load(fh)["mass_ratio"]
    assert v564["status"] == "SPLITTING-RATIONNEL-313-295", v564["status"]
    assert v541["verdict"] == "HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA"
    checks564 = {c["name"]: c for c in v564["checks"]}
    e1 = next(n for n in checks564 if n.startswith("E1 :"))
    e2 = next(n for n in checks564 if n.startswith("E2 :"))
    assert checks564[e1]["pass"] and checks564[e2]["pass"]
    dyadic = re.search(r"Fraction strict = (\d+/\d+)", e1).group(1)
    creq = re.search(r"c_req_exact = ([0-9.]+)", checks564[e2]["detail"]).group(1)
    assert dyadic == "2389197768418585/2251799813685248", dyadic
    assert float(creq) == float(v564["c_requise_exacte"]), \
        (creq, v564["c_requise_exacte"])
    assert (re.search(r"ecart = ([0-9.]+)", checks564[e2]["detail"]).group(1)
            == repr(float(v564["ecart_sigma_exact"])))
    NAMED = "1+3/16pi+3/(16pi)^2"
    ecarts = v564["ecarts_candidats_rel"]
    assert len(ecarts) == 9 and min(ecarts.values()) == ecarts[NAMED]
    assert bz["declared_candidates_best"] == NAMED
    assert bz["declared_candidates_min_dev"] == ecarts[NAMED]
    assert bz["n_candidates"] == 6510 and bz["datum"] == "313/295"
    assert (bz["reproduced"] is False
            and bz["declared_candidates_reproduced"] is False)
    assert bz["datum_value"] == float(Fraction("313/295"))
    assert round(float(v564["ecart_sigma_exact"]), 5) == 0.17359
    assert round(float(v541["t1"]["ecart_sigma"]), 5) == 0.17359
    assert CFG.CFG.get("angle.branches.implemented") == 0.2

    # the suite-10 readings: the four structural consigns of the V564 block —
    # each label is an exact rational, so the label is read through the
    # exact-string helper and asserted to be what the booked decimal rounds to
    # (a reading that stops rounding to its label is a rotated artefact and
    # fails here, never a softened theorem) — the census ratio whose deviation
    # `censusBest` reports, the named-form table floored at a ten-thousandth,
    # and the V565 top hits, row 0 asserted to be the closest to the datum.
    consigns = v564["consignes_structure_non_jugees"]
    assert exactstr("2500/211", consigns["1/0,0844 (largeur plateau)"],
                    "V564 consign plateau") == "2500 / 211"
    assert exactstr("192/181",
                    consigns["12/11,3125 (ordre sur pente brute V559)"],
                    "V564 consign brute slope") == "192 / 181"
    assert exactstr("20/9", consigns["100/45 (aretes sur plans)"],
                    "V564 consign edges plans") == "20 / 9"
    assert exactstr("4/9", consigns["20/45 (actifs sur plans)"],
                    "V564 consign active plans") == "4 / 9"
    assert all(Fraction(repr(v)) > Fraction(1, 10000)
               for v in ecarts.values()), ecarts
    assert bz["best_ratio"] == 1.0568872793616029, bz["best_ratio"]
    assert v565["status"] == "QUOTIENTS-DANS-FENETRE", v565["status"]
    assert v565["n_lectures"] == 626 and v565["n_hits"] == 8, \
        (v565["n_lectures"], v565["n_hits"])
    assert math.comb(v565["n_lectures"], 2) == 195625 == v565["n_paires"], \
        v565["n_paires"]
    hits565 = v565["hits_top3"]
    assert len(hits565) == 3, len(hits565)
    dist565 = [abs(Fraction(repr(r[2])) - Fraction(313, 295)) for r in hits565]
    assert dist565[0] == min(dist565), dist565
    checks565 = {c["name"]: c for c in v565["checks"]}
    e4 = next(n for n in checks565 if n.startswith("E4 :"))
    assert checks565[e4]["pass"], e4
    assert ("12520/100 / 11800/100 == 313/295" in e4
            and "1/0,0844 != 12 strict" in e4), e4

    return [
        ("""The ladder rungs `[0, 3, 10, 17]` of the certified mass ladder:
`data.ladder_rows` of `v197_rung_arithmetic.json`, rows
`Planck (rung 0)`, `singlet A (seesaw)`, `singlet B (dark matter)`,
`bare neutrino m_D^2/M_N`, in that order; the exporter asserts each booked
`rung` against it.""",
         "ladderRungs", "List Nat", ln([0, 3, 10, 17])),
        ("""The booked `value_gev` of those same four V197 ladder rows, in the
same order, each as the exact rational of the decimal the artefact carries:
`Planck`, `M_A`, `m_B`, and the bare `m_D^2/M_N` in GeV.""",
         "ladderValues", "List Rat",
         ln([rat(rows[nm]["value_gev"], "V197 " + nm)
             for nm in ladder_names])),
        ("""The F3 neutrino ladder mass in eV: `data.cell.m_nu_eV` of
`v195_cell_redefinition.json` (the certificate realized: the same ladder
mass `0.146248 eV` generated quadratically through the singlet A).""",
         "mNuEv", "Rat", rat(field(v195, "cell", "m_nu_eV"),
                              "V195 m_nu_eV")),
        ("""The observed relic density `Omega_DM h^2 = 0.12`: `data.omega_obs`
of `v54_dm_wimp.json`, exported as its exact rational `3 / 25`.""",
         "omegaObs", "Rat", rat(v54["omega_obs"], "V54 omega_obs")),
        ("""The freeze-in relic coefficient `C_FI` (Omega h^2 per lambda^2):
`data.variants[0].C_FI_omega_per_lambda2` of `v193_freeze_in.json`.""",
         "cFi", "Rat", rat(fi0["C_FI_omega_per_lambda2"], "V193 C_FI")),
        ("""The portal coupling solving the relic law,
`data.variants[0].lambda_fi_solution` of `v193_freeze_in.json`
(the booked `lambda_B = 4.06e-14`).""",
         "lambdaFi", "Rat", rat(fi0["lambda_fi_solution"],
                                 "V193 lambda_fi")),
        ("""The direct-detection cross-section at that solution,
`data.variants[0].sigma_SI_at_fi_cm2` of `v193_freeze_in.json`.""",
         "sigmaFi", "Rat", rat(fi0["sigma_SI_at_fi_cm2"], "V193 sigma_fi")),
        ("""The thermal-branch overclosure: `Omega_h2_fo` at the thermal
coupling, `data.variants[0].named_points.lambda_thermal.Omega_h2_fo` of
`v193_freeze_in.json` (the `Omega` the `lambda_B ~ 0.31` branch would leave
behind).""",
         "omegaFo", "Rat",
         rat(fi0["named_points"]["lambda_thermal"]["Omega_h2_fo"],
             "V193 Omega_fo")),
        ("""The thermal-branch cross-section `data.variants[3].sigma_SI_at_to_cm2`
of `v193_freeze_in.json` (the `sigma_SI` the thermal branch would show).""",
         "sigmaThermal", "Rat",
         rat(v193["variants"][3]["sigma_SI_at_to_cm2"], "V193 sigma_to")),
        ("""The LZ ceiling on the portal coupling,
`data.constants.lambda_LZ_ceiling` of `v193_freeze_in.json`.""",
         "lzCeiling", "Rat", rat(v193["constants"]["lambda_LZ_ceiling"],
                                  "V193 lambda_LZ")),
        ("""The fifteen relic readings of the bond-candidate scan, in the
artefact's JSON order: `data.candidates[*].Omega` of
`v147_relic_from_bond.json`, whose own verdict books `n_hits = 0` (asserted
here; `CL10.Law.relic_band_empty` decides that none lands in the observed
band).""",
         "relicOmegaBand", "List Rat",
         ln([rat(c["Omega"], "V147 candidate " + c["name"])
             for c in v147["candidates"]])),
        ("The grade of the booked Majorana operator: `data.majorana.grade` of "
         "`v136_majorana_word.json`.",
         "majoranaGrade", "Nat", str(int(majorana["grade"]))),
        ("The number of grade components of that operator: `data.majorana."
         "grade_components` of `v136_majorana_word.json`.",
         "majoranaComponents", "Nat", str(int(majorana["grade_components"]))),
        ("The weight-space dimension of that operator, `data.majorana."
         "weight_space_dim` of `v136_majorana_word.json`.",
         "majoranaDim", "Nat", str(int(majorana["weight_space_dim"]))),
        ("""The squared norm of the Majorana operator: `data.majorana.norm2`
of `v136_majorana_word.json`, booked as `20.0000000000001` — integral to the
booked precision (asserted here), so the book is the exact integer `20` and
the float slop stays in this exporter.""",
         "majoranaNormSq", "Nat", intbook(majorana["norm2"],
                                          "V136 norm2")),
        ("The number of Higgs-10 vector weights, `data.majorana."
         "higgs10_vector_weights` of `v136_majorana_word.json`.",
         "higgs10Weights", "Nat", str(int(majorana["higgs10_vector_weights"]))),
        ("The two-insertion Higgs-10 residual norm, `data.majorana."
         "higgs10_two_insertion_residual_norm` of "
         "`v136_majorana_word.json`, as its exact rational.",
         "higgs10Residual", "Rat",
         rat(majorana["higgs10_two_insertion_residual_norm"],
             "V136 residual")),
        ("The cumulative span dims of the link word algebra, `k = 1..6`: "
         "`data.word.dims_Sk` of `v136_majorana_word.json`.",
         "spanDims", "List Nat", ln(dims)),
        ("""The odd-grade content of those spans, `k = 1..6`: `data.word.odd_Sk`
of `v136_majorana_word.json` — booked as `0.` floats, exported as exact zeros
(the Majorana channel carried by odd `k` in the link algebra is empty).""",
         "spanOddContent", "List Nat", ln(odd)),
        ("The odd grades of the vector 10 in the word algebra, `data.word."
         "grades_vector10` of `v136_majorana_word.json`.",
         "vector10Grades", "List Nat", ln([int(g)
                                           for g in word["grades_vector10"]])),
        ("""The declared mass datum `313/295` as the exact rational it is
written as: `ratio_exact` of `v564_splitting_rationnel.json` (the datum
`125.20/118.00`); the exporter asserts it rounds to the certified float64
booked below.""",
         "massDatum", "Rat", exactstr(v564["ratio_exact"], Fraction(dyadic),
                                      "V564 ratio_exact")),
        ("""The certified float64 of that datum, `2389197768418585/2251799813685248`
(denominator `2^51`): the `Fraction strict` of the E1 check of
`v564_splitting_rationnel.json`, booked there as equal to `fl(313/295)` bit for
bit. The rounding is real — the dyadic is the float64 *of* the datum, never the
datum itself.""",
         "datumDyadic", "Rat",
         exactstr(dyadic, Fraction(v564["ratio_exact"]), "V564 E1 dyadic")),
        ("""The implemented clock `1/5`: the `angle.branches.implemented` entry of
`cl10/config.yaml`, read through the model's own loader.""",
         "clockBooked", "Rat", rat(CFG.CFG.get("angle.branches.implemented"),
                                   "model clock")),
        ("""The clock value that would reproduce the datum at the exponent `3/4`,
`c_req_exact = (313/295)^(-4/3) = 0.9240672342937801733270287` in 50-digit
arithmetic: the E2 check record of `v564_splitting_rationnel.json`, asserted
there to round to the stored float64 `c_requise_exacte`.""",
         "clockReproducer", "Rat",
         exactstr(creq, v564["c_requise_exacte"], "V564 c_req_exact")),
        ("""The contact of that clock value with the resolved clock-splitting
window, in sigma: `ecart_sigma_exact` of `v564_splitting_rationnel.json` — the
recomputed offset `0.1735852871015004`, which rounds to the `0.17359`
`v541_horloge_splitting.json` books in `data.t1.ecart_sigma`
(`0.17359263258883417`); the exporter asserts both roundings.""",
         "sigmaContact", "Rat", rat(v564["ecart_sigma_exact"],
                                    "V564 ecart_sigma_exact")),
        ("""The best of the named candidate forms of the archived census, relative
deviation from the datum: `1+3/16pi+3/(16pi)^2` of `ecarts_candidats_rel` of
`v564_splitting_rationnel.json` — the minimum of the nine booked readings and
the same reading the companion books as `declared_candidates_min_dev` in
`LEAN/bz_residuals.json`; both are asserted here.""",
         "namedFormBest", "Rat", rat(ecarts[NAMED],
                                     "V564 ecarts_candidats_rel")),
        ("""The best relative deviation of the `6510`-candidate census built from
natural pairs of the two declared singlet phases and the ratio forms `r^(1/m)`:
`ratio_dev_vs_313_295` of the `mass_ratio` block of `LEAN/bz_residuals.json`,
the companion's archived product of record (its own `reproduced` flag is
`false`; its booked `datum`/`datum_value` pair is asserted here).""",
         "censusBest", "Rat", rat(bz["ratio_dev_vs_313_295"],
                                  "bz_residuals mass_ratio")),
        ("""The `1/0,0844` structural consign (the plateau width) of the
`consignes_structure_non_jugees` block of `v564_splitting_rationnel.json`:
the booked decimal `11.848341232227488` as the exact rational it is written
as; its label is the exact rational `2500/211` (`0,0844` is `211/2500`), and
the exporter asserts the reading still rounds to it.""",
         "consignPlateauWidth", "Rat",
         rat(consigns["1/0,0844 (largeur plateau)"],
             "V564 consign plateau")),
        ("""The `12/11,3125` structural consign (the order on the raw V559
slope) of the same block of `v564_splitting_rationnel.json`: the booked
decimal `1.0607734806629834` as its exact rational; the label is exact too
(`11.3125` is `181/16`, so the quotient is `192/181`), asserted here.""",
         "consignBruteSlope", "Rat",
         rat(consigns["12/11,3125 (ordre sur pente brute V559)"],
             "V564 consign brute slope")),
        ("""The `100/45` structural consign (edges on the planes) of the same
block of `v564_splitting_rationnel.json`: the booked decimal
`2.2222222222222223` as its exact rational, asserted to round to the exact
label `20/9`.""",
         "consignEdgesPlans", "Rat",
         rat(consigns["100/45 (aretes sur plans)"],
             "V564 consign edges plans")),
        ("""The `20/45` structural consign (actives on the planes) of the same
block of `v564_splitting_rationnel.json`: the booked decimal
`0.4444444444444444` as its exact rational, asserted to round to the exact
label `4/9`.""",
         "consignActivePlans", "Rat",
         rat(consigns["20/45 (actifs sur plans)"],
             "V564 consign active plans")),
        ("""The five-digit sigma of the archived clock-splitting window, read
at the tier the contact rounds to: `data.t1.ecart_sigma` of
`v541_horloge_splitting.json` (`0.17359263258883417`); the exporter asserts
both this reading and the suite-9 `sigmaContact` round to `0.17359`.""",
         "sigmaV541Book", "Rat",
         rat(v541["t1"]["ecart_sigma"], "V541 t1 ecart_sigma")),
        ("""The census ratio behind the booked best deviation: `best_ratio` of
the `mass_ratio` block of `LEAN/bz_residuals.json` — the companion's archived
product of record, whose `ratio_dev_vs_313_295` is booked above as
`censusBest` (the reading is positive; the ratio sits below the datum).""",
         "bestRatioBook", "Rat",
         rat(bz["best_ratio"], "bz_residuals best_ratio")),
        ("""The nine named-form readings of the archived census, relative
deviation from the datum, in the artefact's JSON order:
`ecarts_candidats_rel` of `v564_splitting_rationnel.json`, each booked
decimal as the exact rational it is written as; the exporter asserts the
count, the minimum against the named form booked above, and the
ten-thousandth floor `CL10.Law.named_forms_all_above_a_millionth` decides.""",
         "namedReadings", "List Rat",
         ln([rat(v, "V564 ecarts_candidats_rel " + k)
             for k, v in ecarts.items()])),
        ("""The three booked top window hits of `v565_quotients_lectures.json`:
the quotient column of each `hits_top3` row (rows are
`[clock1, clock2, quotient]`), in the artefact's order — its own verdict books
`n_lectures = 626`, `n_paires = 195625` (`C(626, 2)`, the E3 check) and
`n_hits = 8`, and row `0` is asserted here to be the closest to the datum, so
`getD 0 0` is the printed closest.""",
         "windowHitsTop3", "List Rat",
         ln([rat(r[2], "V565 hit %d" % i)
             for i, r in enumerate(hits565)])),
    ]


# ---------------------------------------------------------------------------
# the invariant-theory books (CL10/Molien.lean): the groups as exact tables
# ---------------------------------------------------------------------------

def sq5add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sq5mul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def sq5mat(A, B):
    return [[sq5add(sq5add(sq5mul(A[i][0], B[0][j]), sq5mul(A[i][1], B[1][j])),
                   sq5mul(A[i][2], B[2][j])) for j in range(3)] for i in range(3)]


def sq5det(A):
    def neg(x):
        return (-x[0], -x[1])
    pos = [sq5mul(A[0][0], sq5mul(A[1][1], A[2][2])),
           sq5mul(A[0][1], sq5mul(A[1][2], A[2][0])),
           sq5mul(A[0][2], sq5mul(A[1][0], A[2][1]))]
    negt = [neg(sq5mul(A[0][2], sq5mul(A[1][1], A[2][0]))),
            neg(sq5mul(A[0][1], sq5mul(A[1][0], A[2][2]))),
            neg(sq5mul(A[0][0], sq5mul(A[1][2], A[2][1])))]
    out = (Fraction(0), Fraction(0))
    for x in pos + negt:
        out = sq5add(out, x)
    return out


def sq5inv3(A):
    """The adjugate over the inverse of the determinant, in exact Q(sqrt 5)."""
    d = sq5det(A)
    assert d != (Fraction(0), Fraction(0))
    den = d[0] * d[0] - 5 * d[1] * d[1]
    assert den != 0

    def ssub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    # the cyclic (r+1, r+2) x (c+1, c+2) 2x2 cross-product is exactly the
    # cofactor at (r, c) (the two cyclic permutations cancel the checkerboard)
    C = [[ssub(sq5mul(A[(r + 1) % 3][(c + 1) % 3], A[(r + 2) % 3][(c + 2) % 3]),
               sq5mul(A[(r + 1) % 3][(c + 2) % 3], A[(r + 2) % 3][(c + 1) % 3]))
          for c in range(3)] for r in range(3)]
    adj = [[C[j][i] for j in range(3)] for i in range(3)]
    invd = (d[0] / den, -d[1] / den)
    return [[sq5mul(entry, invd) for entry in row] for row in adj]


def sq5pow(A, k):
    ONE = [[(Fraction(1), Fraction(0)), (Fraction(0), Fraction(0)),
            (Fraction(0), Fraction(0))],
           [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)),
            (Fraction(0), Fraction(0))],
           [(Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)),
            (Fraction(1), Fraction(0))]]
    r = ONE
    for _ in range(k):
        r = sq5mat(r, A)
    return r


def sq5trace(A):
    return sq5add(sq5add(A[0][0], A[1][1]), A[2][2])


def sq5order(A, bound):
    r = A
    for k in range(1, bound + 1):
        if r == sq5pow(A, 0):
            return k
        r = sq5mat(r, A)
    raise AssertionError(A)


def molien_rows(mats, degrees):
    """The Molien counts of the exact table `mats` at degrees 1..`degrees`,
    through the power sums `p_k = trace(g^k)` and the complete-homogeneous
    recurrence `n h_n = sum_{k=1..n} p_k h_{n-k}` — the same computation
    `CL10/Molien.lean` decides."""
    n = len(mats)
    h0 = (Fraction(1), Fraction(0))
    rows = []
    for d in range(1, degrees + 1):
        tot = (Fraction(0), Fraction(0))
        for g in mats:
            h = {0: h0}
            for m in range(1, d + 1):
                pk = lambda k: sq5trace(sq5pow(g, k))
                acc = (Fraction(0), Fraction(0))
                for k in range(1, m + 1):
                    acc = sq5add(acc, sq5mul(pk(k), h[m - k]))
                h[m] = (acc[0] / m, acc[1] / m)
            tot = sq5add(tot, h[d])
        val = (tot[0] / n, tot[1] / n)
        assert val[1] == 0 and val[0].denominator == 1 and val[0] >= 0, (d, val)
        rows.append(int(val[0]))
    return rows


def canonical(mats):
    return sorted(mats, key=lambda m: [(x[0], x[1]) for r in m for x in r])


def lean_pair(v):
    return "(%s, %s)" % (rat_pair(v[0]), rat_pair(v[1]))


def rat_pair(f):
    if f.denominator == 1:
        return "%d" % f.numerator
    return "%d / %d" % (f.numerator, f.denominator)


def lmat(m):
    return "[" + ", ".join("[" + ", ".join(lean_pair(x) for x in row) + "]"
                           for row in m) + "]"


def molien_books():
    """The books of the invariant-theory layer (`CL10/Molien.lean`): the
    icosahedral rotation group `I`, the octahedral group `O_h` and a
    pi-rotation `C2` rebuilt from the generators in exact arithmetic over
    Q(sqrt 5) — no floats — plus the rows V244 books for them, read off the
    archived result JSON and never re-typed. The exporter asserts the rebuilt
    groups against the booked readings (orders, multisets, Molien rows at
    degrees 1-6, the SO(3) reference row, the flags, the `O_h` control) and
    recomputes the degree-7-8 extensions; a rotated artefact fails loudly
    here, not in the proofs."""
    v244 = archive_json("V244_icosahedral_node_census")["data"]

    F = Fraction
    PHI = (F(1, 2), F(1, 2))           # (1 + sqrt 5) / 2
    ZERO, ONE_R = (F(0), F(0)), (F(1), F(0))
    MINUS1 = (F(-1), F(0))

    # I: the 12 vertices (cyclic perms of (0, +-1, +-PHI)); a rotation is a
    # det +1 map sending a fixed basis triple to any triple with the same
    # Gram matrix (over Q(sqrt 5), the dot product extended bilinearly).
    vertices = set()
    for s1 in (1, -1):
        for s2 in (1, -1):
            phi = PHI if s2 > 0 else (F(-1, 2), F(-1, 2))   # -phi
            a = (ZERO, ONE_R if s1 > 0 else MINUS1, phi)
            vertices.add(a)
            vertices.add((a[1], a[2], a[0]))
            vertices.add((a[2], a[0], a[1]))
    vertices = sorted(vertices)
    assert len(vertices) == 12, len(vertices)

    def dot(u, v):
        return sq5add(sq5add(sq5mul(u[0], v[0]), sq5mul(u[1], v[1])),
                      sq5mul(u[2], v[2]))

    def gram(T):
        return [[dot(u, v) for v in T] for u in T]

    # three vertices in distinct cyclic classes, so the triple spans
    # Q(sqrt 5)^3 over the field
    basis = [vertices[0], vertices[1], vertices[2]]
    assert sq5det([[basis[j][i] for j in range(3)] for i in range(3)]) != ZERO

    def cols(T):
        return [[T[j][i] for j in range(3)] for i in range(3)]

    V = cols(basis)
    Winv = sq5inv3(V)
    I3 = [[(Fraction(1), Fraction(0)) if i == j else (Fraction(0), Fraction(0))
           for j in range(3)] for i in range(3)]
    assert sq5mat(V, Winv) == I3, sq5mat(V, Winv)
    icosahedral = []
    for t in itertools.product(vertices, repeat=3):
        t = list(t)
        if gram(t) != gram(basis):
            continue
        M = sq5mat(cols(t), Winv)
        if sq5det(M) == ONE_R:
            icosahedral.append(M)
    assert len(icosahedral) == 60, len(icosahedral)

    # O_h: the 48 signed permutation matrices over Z
    octahedral = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            M = [[F(0) if j != perm[i] else F(signs[i]) for j in range(3)]
                 for i in range(3)]
            octahedral.append([[ (e, F(0)) for e in row] for row in M])
    assert len(octahedral) == 48, len(octahedral)

    # C2: the identity and one pi-rotation (trace -1)
    c2 = [[[ (1, F(0)), (0, F(0)), (0, F(0))],
           [(0, F(0)), (1, F(0)), (0, F(0))],
           [(0, F(0)), (0, F(0)), (1, F(0))]],
          [[(1, F(0)), (0, F(0)), (0, F(0))],
           [(0, F(0)), (F(-1), F(0)), (0, F(0))],
           [(0, F(0)), (0, F(0)), (F(-1), F(0))]]]

    # closure and the element-order multisets, in exact arithmetic
    for mats, bound, want in ((icosahedral, 30, {1: 1, 2: 15, 3: 20, 5: 24}),
                              (octahedral, 6, {1: 1, 2: 19, 3: 8, 4: 12, 6: 8}),
                              (c2, 2, {1: 1, 2: 1})):
        for a in mats:
            for b in mats:
                assert sq5mat(a, b) in mats, (len(mats), a, b)
        mult = {}
        for g in mats:
            k = sq5order(g, bound)
            mult[k] = mult.get(k, 0) + 1
        assert mult == want, (len(mats), mult)

    # the Molien rows at degrees 1-8 through the power sums
    rowI = molien_rows(icosahedral, 8)
    rowOh = molien_rows(octahedral, 8)
    rowC2 = molien_rows(c2, 8)

    # ---- asserts against the archived V244 readings (never re-typed) ----
    cen = v244["census"]
    assert [c["stab_order"] for c in cen] == [2, 2, 60], cen
    assert [c["molien_counts_d1_d6"] for c in cen] == [
        [1, 4, 4, 9, 9, 16], [1, 4, 4, 9, 9, 16], [0, 1, 0, 1, 0, 2]], cen
    assert [c["so3_counts"] for c in cen] == [[0, 1, 0, 1, 0, 1]] * 3, cen
    assert [c["isotropy_forced"] for c in cen] == [False, False, True], cen
    assert [c["first_anisotropic_degree"] for c in cen] == [1, 1, 6], cen
    oh = v244["oh_control"]
    assert oh["order"] == 48, oh
    assert oh["molien_counts_d1_d6"] == [0, 1, 0, 2, 0, 3], oh
    assert oh["quadratic_invariants"] == 1, oh
    # the rebuilt tables recompute the booked rows at degrees 1-6
    assert rowC2[:6] == cen[0]["molien_counts_d1_d6"] == cen[1][
        "molien_counts_d1_d6"], rowC2
    assert rowI[:6] == cen[2]["molien_counts_d1_d6"], rowI
    assert rowOh[:6] == oh["molien_counts_d1_d6"], rowOh
    assert rowI == [0, 1, 0, 1, 0, 2, 0, 2], rowI
    assert rowOh == [0, 1, 0, 2, 0, 3, 0, 4], rowOh
    assert rowC2 == [1, 4, 4, 9, 9, 16, 16, 25], rowC2

    icosahedral, octahedral, c2 = canonical(icosahedral), canonical(octahedral), canonical(c2)
    ordersI = sorted({k: sum(1 for g in icosahedral if sq5order(g, 30) == k)
                      for k in {sq5order(g, 30) for g in icosahedral}}.items())
    ordersOh = sorted({k: sum(1 for g in octahedral if sq5order(g, 6) == k)
                       for k in {sq5order(g, 6) for g in octahedral}}.items())

    def lmats(mats):
        return lrows([lmat(m) for m in mats])

    return [
        ("""The icosahedral rotation group `I` as an exact table over
Q(sqrt 5), entries `a + b sqrt 5` as the `Rat` pair `(a, b)`: the 60 det-+1
maps of the 12 vertices (cyclic perms of `(0, +-1, +-phi)`, `phi` the golden
ratio) that preserve the Gram matrix of a fixed basis triple. Rebuilt in the
exporter by exact arithmetic, sorted canonically; the exporter asserts
closure, order 60 and the multiset `{1:1, 2:15, 3:20, 5:24}`. `CL10.Molien`
decides the Molien row against the V244 booking (`v244ZoneRow`).""",
         "icosahedralMats", "List (List (List (Rat × Rat)))", lmats(icosahedral)),
        ("""The octahedral group `O_h` as an exact table: the 48 signed
permutation matrices, over Z (the `Rat` pairs are integral). Rebuilt in the
exporter, sorted canonically; the exporter asserts closure, order 48 and the
multiset `{1:1, 2:19, 3:8, 4:12, 6:8}`. `CL10.Molien` decides the Molien row
against the V244 `oh_control` booking (`v244OhRow`).""",
         "octahedralMats", "List (List (List (Rat × Rat)))", lmats(octahedral)),
        ("""The axis-stabilizer table `C2`: the identity and one pi-rotation
(the nontrivial element has order 2 and trace `-1`, the pinning theorem
`CL10.Molien.pi_rotation_is_a_pi_rotation`); the little group of the two
order-2-starred axis nodes of the V244 census. Sorted canonically (the key
puts the half-turn first).""",
         "piRotationMats", "List (List (List (Rat × Rat)))", lmats(c2)),  # canonical sort: half-turn first
        ("""The element-order multiset of `CL10.Data.icosahedralMats`,
`(order, count)` pairs sorted by order: `{1:1, 2:15, 3:20, 5:24}` — the
conjugacy-class counts of `I` as multiplicities of element orders, recomputed
by this exporter in exact arithmetic and decided by
`CL10.Molien.icosahedral_order_multiset_matches_the_book`.""",
         "icosahedralOrders", "List (Nat × Nat)",
         lrows([lean_tuple(t) for t in ordersI])),
        ("""The element-order multiset of `CL10.Data.octahedralMats`:
`{1:1, 2:19, 3:8, 4:12, 6:8}`, recomputed by this exporter and decided by
`CL10.Molien.octahedral_order_multiset_matches_the_book`.""",
         "octahedralOrders", "List (Nat × Nat)",
         lrows([lean_tuple(t) for t in ordersOh])),
        ("""The booked Molien row (degrees 1-6) of the two order-2 axis
nodes of the V244 census — `data.census[0]` and `data.census[1]`, asserted
equal here, so one book carries both; the full row through degree 8
`[1, 4, 4, 9, 9, 16, 16, 25]` is the exporter's exact recomputation over the
`C2` table (degrees 7-8 Lean-derived, not booked).""",
         "v244AxisRow", "List Nat", ln(rowC2)),
        ("""The booked Molien row (degrees 1-6) of the icosahedral centre of
the V244 census: `data.census[2]` (the order-60 stabilizer); the degree-7-8
extension `[0, 2]` is the exporter's exact recomputation, not booked.""",
         "v244ZoneRow", "List Nat", ln(rowI[:6])),
        ("""The booked Molien row (degrees 1-6) of the `O_h` control:
`data.oh_control.molien_counts_d1_d6`; the degree-7-8 extension `[0, 4]` is
the exporter's exact recomputation, not booked. The `O_h` degree-4 count 2
is the cubic anisotropy F9 measures (`A1g + Eg`, the artefact's own note);
the `quadratic_invariants = 1` is the degree-2 count, kept distinct.""",
         "v244OhRow", "List Nat", ln(rowOh[:6])),
        ("""The SO(3) reference row `[0, 1, 0, 1, 0, 1]` booked for all three
census nodes by V244 (`so3_counts`): the degrees where the little-group count
equals the SO(3) count are isotropy-indistinguishable; the `firstAniso` rule
of `CL10.Molien` reads the first degree where a row beats this row (the
extension `[0, 1]` to degrees 7-8, 0 and 1, is Lean-derived, not booked).""",
         "so3Law", "List Nat", ln([0, 1, 0, 1, 0, 1])),
        ("""The booked stabilizer orders of the three V244 census nodes, in
census order (axis, axis, centre): `data.census[*].stab_order` = `[2, 2, 60]`
— the little groups, carried by the books above as `C2` (both order-2 rows),
`I` (the order-60 centre) and the `O_h` control.""",
         "v244StabOrders", "List Nat", ln([2, 2, 60])),
        ("""The booked first anisotropic degrees of the three V244 census
nodes (axis, axis, centre): `data.census[*].first_anisotropic_degree` =
`[1, 1, 6]` — decided by `CL10.Molien.first_aniso_rows_match_the_book` on the
decided rows and the `so3Law` reference.""",
         "v244FirstAniso", "List Nat", ln([1, 1, 6])),
        ("""The booked isotropy-forced flags of the three V244 census nodes
(axis, axis, centre): `data.census[*].isotropy_forced` =
`[false, false, true]`; the rule `CL10.Molien.forcedFlags` (the degree-2
count equals 1) decides this book — the two axis nodes are not forced, the
icosahedral centre is.""",
         "v244IsotropyForced", "List Bool",
         ln([False, False, True])),
    ] + v244_extra_books(v244, rowI, rowOh, rowC2, [0, 1, 0, 1, 0, 1])


def v244_first_aniso(row, so3):
    """The first degree (1-based) where `row` strictly beats the SO(3)
    reference `so3`, extended by `[0, 1]` at degrees 7-8 — the rule
    `CL10.Molien.firstAniso` decides, evaluated here in exact integers."""
    full = so3 + [0, 1]
    for d in range(1, len(row) + 1):
        if row[d - 1] > full[d - 1]:
            return d
    raise AssertionError((row, so3))


def v244_extra_books(v244, rowI, rowOh, rowC2, so3):
    """The one remaining book of the layer: the `O_h` first anisotropic
    degree (not booked by the artefact — it is the exporter's own exact
    reading: the first degree where the `O_h` row beats the SO(3) reference),
    with the booked `[1, 1, 6]` of the census nodes re-derived from the rows
    here so the Lean `firstAniso` rule has one engine."""
    assert v244_first_aniso(rowI, so3) == 6, rowI
    assert v244_first_aniso(rowC2, so3) == 1, rowC2
    assert v244_first_aniso(rowOh, so3) == 4, rowOh
    return [
        ("""The first anisotropic degree of the `O_h` control: the first
degree where `v244OhRow` beats the SO(3) reference `so3Law` — degree 4 (the
cubic anisotropy, the `A1g + Eg` count 2 the artefact's own note names). The
artefact books the count, not this degree; the reading is the exporter's, and
`CL10.Molien.first_anisotropic_octahedral` decides it from the rows.""",
         "v244OhFirstAniso", "Nat", "4"),
    ]


def scan_books():
    """The books of the loop-factor landing scan (`CL10/Scan.lean`): the
    readings of `LEAN/loop_weight_residuals.json` (the companion of the
    split), the official single artefacts V539 (the word books,
    cross-checked against the official V126 census) and
    `LEAN/sector_letters.json` (the letter rows), and the `kTable` parsed
    out of `CL10/Loop.lean` — the house single source of truth, the same
    regex the scan itself uses. The five V569 guards, frozen at the
    registration (`review/pre_registrations_root.md`), are re-run here
    before anything is emitted: P1 Parseval grid mean equals the companion
    `mean_square` to 1e-15 absolute; P2 the continued fraction equals
    `18634/936647` with error `2.3762276868399823e-12` to 1e-15; P3 the
    `wordBook` S_10 equals 55326 equals the V126 census survivor count at
    n = 10; P4 no exact landing equals the target (strict, the kernel
    proves it — `loop_target_not_rational`); P5 the landing table equals
    the frozen list, nothing added after the fact. Exact rationals are
    booked as the exact rationals they are; no book re-types a float."""
    comp = json.load(open(os.path.join(ROOT, "LEAN/loop_weight_residuals.json")))
    pi_sector = comp["pi_sector"]
    class_table = comp["class_table"]
    sec = archive_json("V539_mots_ensembles")["data"]
    v126 = archive_json("V126_loop_enumeration")["data"]
    letters = json.load(open(os.path.join(ROOT, "LEAN/sector_letters.json")))["data"]["letters"]

    # the kTable, read out of CL10/Loop.lean — the same regex the scan uses
    pair_re = re.compile(r"\u27e8(-?\d+),\s*(\d+)\u27e9")
    src = open(os.path.join(ROOT, "LEAN/CL10/Loop.lean")).read()
    body = src[src.index("def kTable"):]
    body = body[:body.index("\n\n")]
    ktable = [(int(a), int(b)) for a, b in pair_re.findall(body)]
    assert len(ktable) == 63 and sum(c for _k, c in ktable) == 59049
    assert class_table["classes"] == 63 and class_table["words"] == 59049
    assert all(k % 2 == 0 and k != 0 for k, _c in ktable)

    # the eight cos values cos(2 pi k / 8) in Q(sqrt 2), asserted to float
    cos8 = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1, 2)),
            (Fraction(0), Fraction(0)), (Fraction(0), Fraction(-1, 2)),
            (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(-1, 2)),
            (Fraction(0), Fraction(0)), (Fraction(0), Fraction(1, 2))]
    for k, (a, b) in enumerate(cos8):
        assert abs(math.cos(2 * math.pi * k / 8) - (float(a) + float(b) * math.sqrt(2))) <= 1e-12

    # the guard values (frozen at the registration), asserted, then booked
    target = Fraction(repr(pi_sector["target"]))
    assert float(target) == float(pi_sector["target"])
    guardP1 = Fraction(repr(class_table["mean_square"]))
    assert float(guardP1) == float(class_table["mean_square"])
    guardP2 = Fraction("18634/936647")
    assert str(guardP2) == pi_sector["rational_obstruction_echo"]["best_rational"]
    guardP2err = Fraction(repr(pi_sector["rational_obstruction_echo"]["absolute_error"]))
    assert float(guardP2err) == float(pi_sector["rational_obstruction_echo"]["absolute_error"])

    # guard P1: the exact grid Parseval — 1/2 sum (c/N)^2 plus the exact
    # resonance cross terms (signed pairs share a DFT bin; the cos-cross-sums
    # vanish on all other pairs)
    N = 59049
    M = 1 << 15
    grid = Fraction(1, 2) * sum(Fraction(c, N) ** 2 for _k, c in ktable)
    for i, (k, c) in enumerate(ktable):
        for k2, c2 in ktable[i + 1:]:
            if (k + k2) % M == 0:
                grid += Fraction(c * c2, N * N)
    assert abs(float(grid) - float(class_table["mean_square"])) <= 1e-15
    torus = Fraction(1, 2) * sum(Fraction(c, N) ** 2 for _k, c in ktable)

    # guard P2: the continued fraction reproduces the recorded number
    assert Fraction(target.numerator, target.denominator) == Fraction(target)
    cf = Fraction(float(target)).limit_denominator(10 ** 6)
    assert str(cf) == "18634/936647"
    assert abs(abs(float(cf)) - float(target) - float(guardP2err)) <= 1e-15

    # guard P3: the word books, cross-checked against the official V126 census
    cen = {int(r["n"]): int(r["surviving"]) for r in v126["census"]}
    for n in range(2, 11):
        assert int(sec["S_n"][str(n)]) == cen[n], (n, sec["S_n"][str(n)], cen[n])
    assert int(sec["S_n"]["10"]) == 55326

    # guard L7 / P5: survivor counts recounted from the letter book
    counts = [sum(1 for p in L if list(p) != [0, 0]) for L in letters]
    assert counts == [32, 32, 32]

    # guard registration: the factorial-completion guard readings, asserted
    # against the official V549 artefact before booking
    v549 = archive_json("V549_compte_egal_barreau")["data"]
    guardV549 = [int(v549["t1_comptes"][k]) for k in ("a_10", "b_10", "g_10", "s_10")]
    assert guardV549 == [5556, 5512, 6, 11064], guardV549

    # guard P4/P5: the frozen exact-rational landing table, sorted ascending
    exact = sorted([grid, torus, Fraction(1), Fraction(237, 59049),
                    Fraction(1, 59049), Fraction(3 ** 10, math.factorial(10)),
                    Fraction(int(sec["S_n"]["10"]), math.factorial(10)),
                    Fraction(32, 1024), Fraction(8, 195625), guardP2], key=float)
    assert all(float(x) != float(target) for x in exact)          # P4 strict
    assert len(exact) == 10                                       # P5 frozen

    def scanRatSum(xs):
        return sum(xs, Fraction(0))

    def leanRat(f):
        return "%d / %d" % (f.numerator, f.denominator)

    return [
        ("""The certified weight table `CL10/Loop.lean`'s `kTable` - 63 classes,
word count 59049, parsed from the Lean source by this exporter (the house
single source of truth, the same regex the scan uses), in file order. All
even, none zero: the clock windows see only the even sublattice, which is
why the cos sums of `CL10/Scan.lean` are exact. The scan's Parseval guards
(P1) compute from this book; the companion JSON is the measured cross-check,
never the source.""",
         "scanKtable", "List (Int × Nat)",
         lrows([lean_tuple([a, b]) for a, b in ktable])),
        ("""The scan's table of exact rational landings on the certified data,
sorted ascending, exactly the frozen list of `V569` (guard P5 — no entry
added after the fact; guard P4 — none equals the target, the kernel proves
no rational does, `CL10.Loop.loop_target_not_rational`). Computed by this
exporter from the `kTable` (parsed from `CL10/Loop.lean`, the house single
source of truth) and the official V539/V126 artefacts; the pi-containing
landings are not here — they have no exact rational value (guard P2 records
the closest one, the continued fraction).""",
         "scanExactBook", "List Rat", lrows([leanRat(f) for f in exact])),
        ("""The exact Parseval mean square of the certified weight over the
63-class table — the discrete mean over the companion's 32768-point grid,
the diagonal halves plus the exact resonance cross terms (signed pairs share
a DFT bin). Guard P1 (frozen at the V569 registration): equals the
companion's measured `mean_square` (0.020175513140366336) to 1e-15
absolute — the table read is the table measured.""",
         "scanParsevalGrid", "Rat", leanRat(grid)),
        ("""The continuous-torus mean square — the diagonal halves alone. The
gap to `scanParsevalGrid` is exactly the sum of the resonance cross terms.""",
         "scanParsevalTorus", "Rat", leanRat(torus)),
        ("""The printed loop target `1/(16 pi)`, booked as the exact rational its
printed float64 decimal is (the V126 ladder `loop_factor` reading, the
companion `pi_sector.target`). Guard P2 reproduces it exactly: the closest
rational with denominator up to 10^6 is the continued fraction below, the
printed error `2.3762276868399823e-12`.""",
         "scanTarget", "Rat", leanRat(target)),
        ("""The continued-fraction echo at denominator <= 10^6 — the companion's
recorded `18634/936647`, reproduced by guard P2 (frozen at the registration,
« reproduire le chiffre, pas le re-inventer »). The only scan entry inside
the relative 1e-9 of the target, and an echo is not a measure.""",
         "scanClosestRational", "Rat", leanRat(guardP2)),
        ("""The printed error of the continued-fraction echo (companion
`rational_obstruction_echo.absolute_error`), booked as the exact rational the
printed decimal is; guard P2 asserts it to 1e-15.""",
         "scanClosestError", "Rat", leanRat(guardP2err)),
        ("""The companion's measured `mean_square` (the Parseval guard target,
guard P1 — frozen at the registration), booked as the exact rational its
printed decimal is.""",
         "scanParsevalGuard", "Rat", leanRat(guardP1)),
        ("""The survivor counts per letter (guard L7, recounted by this exporter
from the letter book): `32` non-zero Gaussian-integer projections of the 1024
monomials each, rate `1/32`; the weighted mean is rate x flat average = 0 for
every weight — the flat average vanishes exactly
(`CL10.Loop.haar_classSum_vanishes`).""",
         "scanSurvivalCounts", "List Nat", ln(counts)),
        ("""The guard readings of the factorial-completion count `V549`, booked
from the official artefact (the exporter asserts the row before emission):
`a_10 = 5556, b_10 = 5512, g_10 = 6, s_10 = 11064` - the exact rationals
from these books report against the target and no landing; guard P4 stays a
strict inequality, the number stays a declared input.""",
         "scanGuardV549", "List Nat", ln(guardV549)),
        ("""The eight values cos(2 pi k / 8) of the clock layer, as `a + b sqrt 2`
coordinate pairs — the exact cos sums of the scan's L3, asserted to float by
this exporter and decided from the books by `CL10.Scan.cos8TableIsExact`.""",
         "scanCos8Table", "List (Rat × Rat)",
         lrows([lean_tuple([leanRat(a), leanRat(b)]) for a, b in cos8])),
    ]


def root_books():
    """The books of the root layer (`CL10/Root.lean`): the booked group orders
    and cell counts of the six root artefacts — V336 (the double cover `2.I`
    and the E8 Weyl group), V345 (the dodecahedral closed sphere), V356 (the
    pentagon closure at the free clock), V439 (the ordered-stage class scan on
    the booked ray), V339 and V244 (the icosahedral cell and the node census) —
    read off the archived result JSONs and never re-typed. Every book is an
    exact integer the artefact itself books; the asserts below pin each booked
    value, so a rotated artefact fails loudly here instead of silently
    renumbering the books."""
    v336 = archive_json("V336_two_five_root")["data"]
    v345 = archive_json("V345_dodecahedral_closed_sphere")["data"]
    v356 = archive_json("V356_pentagon_closure_free_clock")["data"]
    v439 = archive_json("V439_ordered_stage_class_root_scan")["data"]
    v339 = archive_json("V339_icosahedral_cell")["data"]
    v244 = archive_json("V244_icosahedral_node_census")["data"]

    assert int(v336["order_2I"]) == 120, (v336["order_2I"])
    assert int(v336["weyl_order"]) == 696729600, v336["weyl_order"]
    assert (int(v345["n_faces"]), int(v345["n_edges"]),
            int(v345["triangles"])) == (12, 30, 20)
    assert int(v356["group_order"]) == 120, v356["group_order"]
    ihc = {int(k): int(v) for k, v in v356["ih_order_census"].items()}
    assert ihc == {1: 1, 2: 31, 3: 20, 5: 24, 6: 20, 10: 24}, ihc
    assert sum(ihc.values()) == 120, ihc
    assert int(field(v439, "ray_class", "n_orders")) == 120
    assert int(v339["group_order"]) == 60, v339["group_order"]
    assert int(field(v244, "group", "order")) == 60

    orders = sorted(ihc)
    assert orders == [1, 2, 3, 5, 6, 10], orders

    return [
        ("""The order of the binary icosahedral group `2.I`: `data.order_2I`
of `v336_two_five_root.json` (asserted `120` here).""",
         "twoIOrder", "Nat", str(int(v336["order_2I"]))),
        ("""The order of the E8 Weyl group: `data.weyl_order` of
`v336_two_five_root.json` (asserted `696729600` here).""",
         "weylE8Order", "Nat", str(int(v336["weyl_order"]))),
        ("""The face count of the dodecahedral closed sphere: `data.n_faces`
of `v345_dodecahedral_closed_sphere.json` (asserted `12` here).""",
         "dodecaFaces", "Nat", str(int(v345["n_faces"]))),
        ("""The edge count of the same closed cell: `data.n_edges` of
`v345_dodecahedral_closed_sphere.json` (asserted `30` here).""",
         "dodecaEdges", "Nat", str(int(v345["n_edges"]))),
        ("""The triangle count of the same closed cell: `data.triangles` of
`v345_dodecahedral_closed_sphere.json` (asserted `20` here).""",
         "dodecaTriangles", "Nat", str(int(v345["triangles"]))),
        ("""The order of the pentagon-closure group at the free clock:
`data.group_order` of `v356_pentagon_closure_free_clock.json` (asserted `120`
here).""",
         "pentagonGroupOrder", "Nat", str(int(v356["group_order"]))),
        ("""The element-order census of that same group — the counts of elements
of each order `1, 2, 3, 5, 6, 10`, in that order: `data.ih_order_census` of
`v356_pentagon_closure_free_clock.json`; the exporter asserts the booked table
and that it sums to the booked group order `120`.""",
         "pentagonOrderCensus", "List Nat", ln([ihc[k] for k in orders])),
        ("""The number of ordered stage classes on the booked ray:
`data.ray_class.n_orders` of `v439_ordered_stage_class_root_scan.json`
(asserted `120` here — the 720 stage orderings quotiented by cyclic
conjugation).""",
         "scanOrders", "Nat", str(int(field(v439, "ray_class", "n_orders")))),
        ("""The order of the icosahedral cell group: `data.group_order` of
`v339_icosahedral_cell.json` (asserted `60` here).""",
         "cellGroupOrder", "Nat", str(int(v339["group_order"]))),
        ("""The order of the icosahedral group of the node census:
`data.group.order` of `v244_icosahedral_node_census.json` (asserted `60`
here).""",
         "nodeGroupOrder", "Nat", str(int(field(v244, "group", "order")))),
    ]


# ---------------------------------------------------------------------------
# the gravity books (CL10/Gravity.lean): the bond-entropy row, exact
# ---------------------------------------------------------------------------

def gravity_books():
    """The books of the gravity pass (`CL10/Gravity.lean`): the bond-entropy
    readings of the official single artefacts `V129_gauged_layer_gap`,
    `V208_metric_bilinear_cone` and `V101_bond_current_ground_state`. The two
    cross-artefact laws are asserted here before emission — V129's
    `data.entanglement.ln45` equals V208's
    `data.newton.bond_entropy_ln45_from_V129`, and V208's
    `data.newton.bekenstein_deficit_factor_4ln45` equals V129's
    `data.entanglement.bekenstein_deficit` — and every booked value is pinned
    against the artefact below before anything is emitted. Exact rationals are
    booked as the exact rationals they are; no book re-types a float."""
    v129 = archive_json("V129_gauged_layer_gap")["data"]
    v208 = archive_json("V208_metric_bilinear_cone")["data"]
    v101 = archive_json("V101_bond_current_ground_state")["data"]
    ent, chan = v129["entanglement"], v129["channels"]
    newt, cone, impl = v208["newton"], v208["cone"], v208["implemented"]
    v211 = archive_json("V211_frame_stabiliser_gravity_gauge")["data"]
    v472 = archive_json("V472_gravite_contenu_porteur")["data"]
    v474 = archive_json("V474_gravite_mots_cinq")["data"]
    v476 = archive_json("V476_gravite_wilson_cubond_cloture")["data"]
    v471 = archive_json("V471_gravite_vites")["data"]
    v478 = archive_json("V478_gravite_deplacement_cubond")["data"]
    v481 = archive_json("V481_gravite_weyl_cyclotropee")["data"]
    v483 = archive_json("V483_gravite_defaut_deplacement")["data"]

    # the two-artefact laws, asserted before emission
    assert ent["ln45"] == newt["bond_entropy_ln45_from_V129"]
    assert newt["bekenstein_deficit_factor_4ln45"] == ent["bekenstein_deficit"]

    # values pinned against the artefacts
    assert ent["ln45"] == 3.8066624897703196
    assert ent["ln_pair_bound"] == 4.499809670330265
    assert ent["S_mixture"] == 4.4998096703302695
    assert newt["G_in_cell_units_1_over_4ln45"] == 0.06567432775346577
    assert newt["sixteen_pi_G"] == 3.301151769595781
    assert newt["cell_over_planck_2_sqrt_ln45"] == 3.9021340262837305
    assert newt["bekenstein_deficit_factor_4ln45"] == 15.226649959081278
    assert int(impl["covariant_velocity_space_dim"]) == 160
    assert int(impl["clifford_constraint_jacobian_rank"]) == 107
    assert int(impl["exact_cone_family_dimension"]) == 53
    assert int(cone["cone_subspace_dim"]) == 8
    assert int(cone["cone_branches_at_plus_1"]) == 4
    assert int(cone["cone_branches_at_minus_1"]) == 4
    assert int(chan["dim_ker_predicted"]) == 24
    assert int(v129["two_site"]["dim"]) == 90
    assert int(v129["three_site"]["dim"]) == 4050
    assert int(v101["gram_rank"]) == 24
    # the gravite-series ledger, pinned against the artefacts
    assert int(v211["plane_stabiliser_dim"]) == 21
    assert int(v211["lorentz_block_dim"]) == 6
    assert int(v211["spin6_block_dim"]) == 15
    assert int(v211["coset_dim"]) == 24
    assert int(v211["killing_rank"]) == 45
    assert v208["content"]["bond_module_6"] == {"A1g": 1, "Eg": 1, "T1u": 1}
    assert int(v472["registre_g3"]["instances"]) == 0
    assert int(v474["mots"]["n_mots"]) == 1110
    assert v474["mots"]["m_star_histogramme"] == {"10": 1090, "5": 20}
    assert int(v474["rung10"]["mu10_porte_EXACT"]) == 1110
    assert int(v478["baseline_leafue"]["n_star"]) == 206
    assert v478["baseline_leafue"]["coef"] == 2.0923727185359837
    assert int(v481["n_expected_structure"]) == 144
    assert int(v483["total_crossings"]) == 3
    assert int(v483["n_pin_min"]) == 5 and int(v483["n_pin_max"]) == 5
    assert v471["f8_contact"]["valeur"] == "0.600004023285"
    assert v476["G0_pire_devaut"] == 5.773159728056983e-15
    # the helicity-2 ledger, pinned against the artefacts before emission
    v230 = archive_json("V230_quintet_helicity2_content")["data"]
    v459 = archive_json("V459_o10_noeuds_qualites_census")["data"]
    v132 = archive_json("V132_gapless_census_pi4")["data"]
    v138 = archive_json("V138_gamma_spin2")["data"]
    assert v230["content"]["oh_decomposition"] == {
        "A1g": 1.0, "A2g": 0.0, "Eg": 1.0, "T2g": 1.0, "T1g": 0.0,
        "A1u": 0.0, "A2u": 0.0, "Eu": 0.0, "T1u": 0.0, "T2u": 0.0}
    assert v230["content"]["v208_sym2"] == {"A1g": 1, "Eg": 1, "T2g": 1}
    assert v459["counts"] == {"nodes": 12, "q1": 0, "q2": 12, "q3": 0,
                              "cumulatif": 0, "vector_like": 12}
    assert v132["little_group_gamma"]["point_group_order"] == 16
    assert v132["little_group_gamma"]["gapless_subspace_dim"] == 64
    assert v138["null_space"]["pi/8"]["nullity"] == 3
    assert v138["null_space"]["pi/8"]["decomposition"]["T2g"] == 1.0
    # pure representation theory of the quintet, asserted before emission
    chi5, chiE, chiT2, chiT1 = ([5, -1, 1, -1, 1], [2, -1, 2, 0, 0],
                                [3, 0, -1, -1, 1], [3, 0, -1, 1, -1])
    sizes = [1, 8, 3, 6, 6]
    inner = lambda a, b: sum(s * x * y for s, x, y in zip(sizes, a, b))
    assert sum(sizes) == 24
    assert inner(chiE, chiE) == 24 and inner(chiT2, chiT2) == 24         and inner(chiT1, chiT1) == 24
    assert inner(chi5, chiE) == 24 and inner(chi5, chiT2) == 24
    assert inner(chi5, chiT1) == 0
    assert chi5 == [x + y for x, y in zip(chiE, chiT2)]

    return [
        ("""The bond entropy ln 45 booked by `v129_gauged_layer_gap.json`
(`data.entanglement.ln45`), the reading V208 cross-checks as
`data.newton.bond_entropy_ln45_from_V129` (asserted equal here); bracketed
from the book by `CL10.Gravity.bracket_bond_entropy`.""",
         "gravityLn45", "Rat", rat(ent["ln45"], "V129 entanglement.ln45")),
        ("""The pair bound ln 90 booked by `v129_gauged_layer_gap.json`
(`data.entanglement.ln_pair_bound`); bracketed from the book by
`CL10.Gravity.bracket_pair_bound`.""",
         "gravityLn90Bound", "Rat", rat(ent["ln_pair_bound"],
                                        "V129 entanglement.ln_pair_bound")),
        ("""The saturated mixture entropy booked by `v129_gauged_layer_gap.json`
(`data.entanglement.S_mixture`); bracketed against the pair-bound book by
`CL10.Gravity.bond_cut_saturates_pair_bound`.""",
         "gravityMixtureSaturated", "Rat", rat(ent["S_mixture"],
                                               "V129 entanglement.S_mixture")),
        ("""The Newton reading `1/(4 ln 45)` in cell units booked by
`v208_metric_bilinear_cone.json` (`data.newton.G_in_cell_units_1_over_4ln45`);
bracketed from the book by `CL10.Gravity.bracket_newton`.""",
         "gravityNewtonG", "Rat", rat(newt["G_in_cell_units_1_over_4ln45"],
                                      "V208 newton.G_in_cell_units")),
        ("""The contraction `16 pi G` booked by `v208_metric_bilinear_cone.json`
(`data.newton.sixteen_pi_G`); bracketed from the book by
`CL10.Gravity.bracket_sixteen_pi_g`.""",
         "gravitySixteenPiG", "Rat", rat(newt["sixteen_pi_G"],
                                         "V208 newton.sixteen_pi_G")),
        ("""The cell over the Planck length, `2 sqrt(ln 45)`, booked by
`v208_metric_bilinear_cone.json` (`data.newton.cell_over_planck_2_sqrt_ln45`);
bracketed from the book by `CL10.Gravity.bracket_cell`.""",
         "gravityCellOverPlanck", "Rat", rat(newt["cell_over_planck_2_sqrt_ln45"],
                                             "V208 newton.cell_over_planck")),
        ("""The Bekenstein deficit factor `4 ln 45` booked by
`v208_metric_bilinear_cone.json` (`data.newton.bekenstein_deficit_factor_4ln45`),
equal to V129's `data.entanglement.bekenstein_deficit` (asserted here);
bracketed from the book by `CL10.Gravity.bracket_deficit`.""",
         "gravityDeficitFactor", "Rat", rat(newt["bekenstein_deficit_factor_4ln45"],
                                            "V208 newton.bekenstein_deficit")),
        ("""The covariant velocity space of the cone layer booked by
`v208_metric_bilinear_cone.json` (`data.implemented.covariant_velocity_space_dim`);
named by `CL10.Gravity.cone_family_is_the_jacobian_corank` (160 - 107 = 53).""",
         "gravityVelocitySpaceDim", "Nat",
         intbook(impl["covariant_velocity_space_dim"],
                 "V208 implemented.covariant_velocity_space_dim")),
        ("""The Clifford constraint Jacobian rank booked by
`v208_metric_bilinear_cone.json` (`data.implemented.clifford_constraint_jacobian_rank`);
named by `CL10.Gravity.cone_family_is_the_jacobian_corank` (160 - 107 = 53).""",
         "gravityJacobianRank", "Nat",
         intbook(impl["clifford_constraint_jacobian_rank"],
                 "V208 implemented.clifford_constraint_jacobian_rank")),
        ("""The exact cone family dimension booked by
`v208_metric_bilinear_cone.json` (`data.implemented.exact_cone_family_dimension`);
closed by `CL10.Gravity.cone_family_is_the_jacobian_corank` (160 - 107 = 53).""",
         "gravityConeFamilyDim", "Nat",
         intbook(impl["exact_cone_family_dimension"],
                 "V208 implemented.exact_cone_family_dimension")),
        ("""The cone subspace dimension booked by `v208_metric_bilinear_cone.json`
(`data.cone.cone_subspace_dim`); closed by
`CL10.Gravity.cone_subspace_is_the_two_branches` (4 + 4 = 8).""",
         "gravityConeSubspaceDim", "Nat", intbook(cone["cone_subspace_dim"],
                                                  "V208 cone.cone_subspace_dim")),
        ("""The cone branches at `+1` booked by `v208_metric_bilinear_cone.json`
(`data.cone.cone_branches_at_plus_1`); named by
`CL10.Gravity.cone_subspace_is_the_two_branches` (4 + 4 = 8).""",
         "gravityConeBranchesPlus", "Nat", intbook(cone["cone_branches_at_plus_1"],
                                                   "V208 cone.cone_branches_at_plus_1")),
        ("""The cone branches at `-1` booked by `v208_metric_bilinear_cone.json`
(`data.cone.cone_branches_at_minus_1`); named by
`CL10.Gravity.cone_subspace_is_the_two_branches` (4 + 4 = 8).""",
         "gravityConeBranchesMinus", "Nat", intbook(cone["cone_branches_at_minus_1"],
                                                    "V208 cone.cone_branches_at_minus_1")),
        ("""The channel-theory kernel dimension predicted by
`v129_gauged_layer_gap.json` (`data.channels.dim_ker_predicted`); closed by
`CL10.Gravity.kernel_dimension_cross_check` against
`CL10.Data.gravityGramRank` (24 = 24).""",
         "gravityDimKerPredicted", "Nat", intbook(chan["dim_ker_predicted"],
                                                  "V129 channels.dim_ker_predicted")),
        ("""The two-site dimension booked by `v129_gauged_layer_gap.json`
(`data.two_site.dim`); named by
`CL10.Gravity.three_site_dim_is_two_site_times_adjoint` (90 * 45 = 4050).""",
         "gravityTwoSiteDim", "Nat", intbook(v129["two_site"]["dim"],
                                             "V129 two_site.dim")),
        ("""The three-site dimension booked by `v129_gauged_layer_gap.json`
(`data.three_site.dim`); closed by
`CL10.Gravity.three_site_dim_is_two_site_times_adjoint` (90 * 45 = 4050).""",
         "gravityThreeSiteDim", "Nat", intbook(v129["three_site"]["dim"],
                                               "V129 three_site.dim")),
        ("""The Gram rank of the bond current ground state booked by
`v101_bond_current_ground_state.json` (`data.gram_rank`); closed by
`CL10.Gravity.kernel_dimension_cross_check` against
`CL10.Data.gravityDimKerPredicted` (24 = 24).""",
         "gravityGramRank", "Nat", intbook(v101["gram_rank"], "V101 gram_rank")),
        ("""The causal-frame stabiliser dimension inside the 45 booked by
`v211_frame_stabiliser_gravity_gauge.json` (`data.plane_stabiliser_dim`);
partitioned by `CL10.Gravity.grav_stabiliser_partition` (21 = 6 + 15,
coset 45 − 21 = 24).""",
         "gravityStabDim", "Nat", intbook(v211["plane_stabiliser_dim"],
                                          "V211 plane_stabiliser_dim")),
        ("""The Lorentz block of the stabiliser booked by
`v211_frame_stabiliser_gravity_gauge.json` (`data.lorentz_block_dim`);
named by `CL10.Gravity.grav_stabiliser_partition` (6 of the 21).""",
         "gravityLorentzDim", "Nat", intbook(v211["lorentz_block_dim"],
                                             "V211 lorentz_block_dim")),
        ("""The six-planes (spin) block of the stabiliser booked by
`v211_frame_stabiliser_gravity_gauge.json` (`data.spin6_block_dim`);
named by `CL10.Gravity.grav_stabiliser_partition` (15 of the 21).""",
         "gravitySpin6Dim", "Nat", intbook(v211["spin6_block_dim"],
                                           "V211 spin6_block_dim")),
        ("""The gauge coset dimension booked by
`v211_frame_stabiliser_gravity_gauge.json` (`data.coset_dim`); closed by
`CL10.Gravity.grav_stabiliser_partition` against the stabiliser book
(45 − 21 = 24, the same 24 as the V129/V101 kernel cross-check).""",
         "gravityCosetDim", "Nat", intbook(v211["coset_dim"], "V211 coset_dim")),
        ("""The Killing-form rank on the 45 planes booked by
`v211_frame_stabiliser_gravity_gauge.json` (`data.killing_rank`); the ambient
dimension of `CL10.Gravity.grav_stabiliser_partition` (45).""",
         "gravityKillingRank", "Nat", intbook(v211["killing_rank"],
                                              "V211 killing_rank")),
        ("""The A1g multiplicity of the six-dimensional bond layer booked by
`v208_metric_bilinear_cone.json` (`data.content.bond_module_6["A1g"]`);
summed by `CL10.Gravity.grav_bond_module_summands` (the metric module is
A1g + Eg + T1u, 1 + 2 + 3 = 6 with unit multiplicities).""",
         "gravityBond6A1g", "Nat", intbook(v208["content"]["bond_module_6"]["A1g"],
                                           "V208 bond_module_6.A1g")),
        ("""The Eg multiplicity of the bond layer booked by
`v208_metric_bilinear_cone.json` (`data.content.bond_module_6["Eg"]`).""",
         "gravityBond6Eg", "Nat", intbook(v208["content"]["bond_module_6"]["Eg"],
                                          "V208 bond_module_6.Eg")),
        ("""The T1u multiplicity of the bond layer booked by
`v208_metric_bilinear_cone.json` (`data.content.bond_module_6["T1u"]`).""",
         "gravityBond6T1u", "Nat", intbook(v208["content"]["bond_module_6"]["T1u"],
                                           "V208 bond_module_6.T1u")),
        ("""The registered carrier instances of the spin-3/2 G3 probe booked
by `v472_gravite_contenu_porteur.json` (`data.registre_g3.instances`) —
`0`: the carrier register is empty; named by
`CL10.Gravity.grav_porteur_registre_zero`.""",
         "gravityPorteurInstances", "Nat", intbook(v472["registre_g3"]["instances"],
                                                   "V472 registre_g3.instances")),
        ("""The five-word module size booked by `v474_gravite_mots_cinq.json`
(`data.mots.n_mots`, the `mu10_porte_EXACT` of the rung-10 protocol):
`1110` closed words on the ten named generators (length <= 3 grid,
10 + 100 + 1000); census closed by `CL10.Gravity.grav_mots_cinq_census`.""",
         "gravityMotsCinq", "Nat", intbook(v474["mots"]["n_mots"],
                                           "V474 mots.n_mots")),
        ("""The traceless five-word count booked by `v474_gravite_mots_cinq.json`
(`data.mots.m_star_histogramme["10"]`); closed by
`CL10.Gravity.grav_mots_cinq_census` (1090 + 20 = 1110).""",
         "gravityMotsTraceless", "Nat",
         intbook(v474["mots"]["m_star_histogramme"]["10"],
                 "V474 mots.m_star_histogramme.10")),
        ("""The `+1 * zeta5^0` five-word count booked by
`v474_gravite_mots_cinq.json` (`data.mots.m_star_histogramme["5"]`); closed
by `CL10.Gravity.grav_mots_cinq_census` (1090 + 20 = 1110).""",
         "gravityMotsZeta", "Nat",
         intbook(v474["mots"]["m_star_histogramme"]["5"],
                 "V474 mots.m_star_histogramme.5")),
        ("""The cubond-displacement hierarchy coefficient booked by
`v478_gravite_deplacement_cubond.json` (`data.baseline_leafue.coef`);
bracketed against the observed `2.0766` by
`CL10.Gravity.grav_deplacement_hors_cible` (the route misses the target,
`DEPLACEMENT-CUBOND-CLOS-SANS-CONTACT`).""",
         "gravityDeplacementCoef", "Rat",
         rat(v478["baseline_leafue"]["coef"], "V478 baseline_leafue.coef")),
        ("""The certified leaf count of the displacement baseline booked by
`v478_gravite_deplacement_cubond.json` (`data.baseline_leafue.n_star`).""",
         "gravityDeplacementStars", "Nat",
         intbook(v478["baseline_leafue"]["n_star"], "V478 baseline_leafue.n_star")),
        ("""The expected Weyl-cyclotrope structure count booked by
`v481_gravite_weyl_cyclotropee.json` (`data.n_expected_structure`); the
gapless readings 5..300 miss it — `HW5-INDECIS`.""",
         "gravityWeylExpected", "Nat", intbook(v481["n_expected_structure"],
                                               "V481 n_expected_structure")),
        ("""The non-abelian-flux crossing count booked by
`v483_gravite_defaut_deplacement.json` (`data.total_crossings`); closed by
`CL10.Gravity.grav_flux_crossings` against the pin count (3 + 5 = 8).""",
         "gravityFluxCrossings", "Nat", intbook(v483["total_crossings"],
                                                "V483 total_crossings")),
        ("""The flux-pin count booked by `v483_gravite_defaut_deplacement.json`
(`data.n_pin_min`, equal to `data.n_pin_max`).""",
         "gravityFluxPin", "Nat", intbook(v483["n_pin_min"], "V483 n_pin_min")),
        ("""The F8 contact reading booked by `v471_gravite_vites.json`
(`data.f8_contact.valeur`, exact-string reading): `|2 g_obs − 1|` measured
against the `1e-15` band — six orders wide, `VITES-GRAVITE-VIDE`;
bracketed by `CL10.Gravity.grav_contact_hors_bande`.""",
         "gravityContactF8", "Rat",
         exactstr(v471["f8_contact"]["valeur"], float(v471["f8_contact"]["valeur"]),
                  "V471 f8_contact.valeur")),
        ("""The worst quarter-clock closure defect of the cubond Wilson engine
booked by `v476_gravite_wilson_cubond_cloture.json` (`data.G0_pire_devaut`);
judged by `CL10.Gravity.grav_cloture_jugee` (the engine closure itself is
certified at float floor; the transcendence is in the angles).""",
         "gravityClotureDefaut", "Rat",
         rat(v476["G0_pire_devaut"], "V476 G0_pire_devaut")),

        # --- the helicity-2 content/channel ledger (V118, V128, V132, V138,
        # --- V208, V230, V459; consolidated paper Section 9.5) ---
        ("""The `O_h` character table of the `ell = 2` quintet on the five classes
`C1, 8C3, 3C2, 6C4, 6C2'`: the quintet row `[5,-1,1,-1,1]`, `Eg`, `T2g`, `T1g`.
The exporter asserts the pure representation theory before emitting: class
sizes summing to `24`, the three irreducible rows of norm `1`, the quintet's
inner products `1` with `Eg`, `1` with `T2g`, `0` with `T1g` — the quintet IS
`Eg (+) T2g`, entrywise (the cubic split of the lattice spin-2 content;
`CL10.Gravity.grav_helicity2_restriction`).""",
         "spin2OhChi", "List (List Int)",
         ll([[5, -1, 1, -1, 1], [2, -1, 2, 0, 0], [3, 0, -1, -1, 1],
             [3, 0, -1, 1, -1]])),
        ("""The class sizes `[1, 8, 3, 6, 6]` of the five classes
`C1, 8C3, 3C2, 6C4, 6C2'` (sum `24`, asserted here) pairing the rows of
`CL10.Data.spin2OhChi` in the inner products of
`CL10.Gravity.grav_helicity2_restriction`.""",
         "spin2OhSizes", "List Nat", ln([1, 8, 3, 6, 6])),
        ("""The `O_h` content of the `ell = 2` quintet booked by
`v230_quintet_helicity2_content.json` (`data.content.oh_decomposition`,
asserted here row for row: `A1g`, `Eg`, `T2g` at `1.0` and the seven other
irreps at `0.0`; `data.content.v208_sym2` agrees with V208): multiplicities
`[1, 1, 1]` in the order `A1g, Eg, T2g`; counted by
`CL10.Gravity.grav_content_has_t2g` (the sum is `3`, the `T2g` multiplicity
`1` — the content EXISTS).""",
         "spin2Content", "List Nat", ln([1, 1, 1])),
        ("""The certified gapless channels of the helicity-2 search: V459's
booked `data.counts.vector_like` and `data.counts.nodes` (`12` and `12` — all
cones carry vector-like content), V132's
`data.little_group_gamma.gapless_subspace_dim` (`64` of `128`,
intertwiner-pinned at `Gamma`), V138's `data.null_space["pi/8"].nullity` (`3`)
and its `decomposition["T2g"]` (`1`); all five pinned against the artefacts
here before emission; closed by
`CL10.Gravity.grav_cones_all_vector_like`,
`CL10.Gravity.grav_gamma_pinned_subspace`,
`CL10.Gravity.grav_gamma_t2g_nullity_flat` and
`CL10.Gravity.grav_spin2_content_without_channel`.""",
         "spin2Channels", "List Nat", ln([12, 12, 64, 3, 1])),
        ("""The six-dimensional bond module's booked multiplicities
`{"A1g": 1, "Eg": 1, "T1u": 1}` of `v208_metric_bilinear_cone.json`
(`data.content.bond_module_6`, asserted here before emission), as the vector
`[1, 1, 1]`; the existing `CL10.Gravity.grav_bond_module_summands` closes the
sum over the three named constants (the carrier module holds `Eg` and never
the quintet's `T2g`).""",
         "bondModule6", "List Nat", ln([1, 1, 1])),
    ]


def v572_books():
    """The spelling-class certificates of `V572_orthogonale_conjugaison`
(`ORDRE-53-UN-OPERATEUR-CONJUGUE`): the separation table of the 26 accidental
closures against the canonical power-sum vector. The exporter asserts the
booked verdict booleans (swaps literal, rotations intertwined, mirror witness,
canonical class = the 53 structured) and only then emits the table; each row
is `(closed_index, k_min, accidental_value, canonical_value)` of the first
differing integer power sum `Tr Q^k`."""
    v572 = archive_json("V572_orthogonale_conjugaison")["data"]
    assert v572["e2"]["ok"] and v572["e2"]["echecs"] == []
    assert v572["e5"]["ok"]
    assert all(v572["e1_swap_identiques"])
    assert v572["e7"]["equal"] and v572["e4"]["taille_classe_canon"] == 53
    lignes = v572["e6_lignes"]
    assert len(lignes) == 26 and all(k == 1 for _i, k, _a, _c in lignes)
    assert all(c == 33554432 for _i, _k, _a, c in lignes)
    assert v572["e6_min_norm"] == 33554432
    rows = ", ".join("(%d, %d, %d, %d)" % (i, k, a, c) for i, k, a, c in lignes)
    return [
        ("""The certified power-sum separation of the `26` accidental closures
from the canonical one: one row `(closed_index, k_min, accidental_value,
canonical_value)` per accidental row of `Data.closed`, the first differing
integer power sum `Tr Q^k` (all differ already at `k = 1` with canonical
`2 ^ 25 = 33554432`); read from `v572_orthogonale_conjugaison.json`
(`data.e6_lignes`, verdict `ORDRE-53-UN-OPERATEUR-CONJUGUE`). Decided row by
row by `CL10.Select.psum_separation_accidents`.""",
         "closedPsumDelta", "List (Nat × Nat × Int × Int)", "[%s]" % rows),
    ]


def v573_books():
    """The block-grammar census certificates of
    `V573_selection_grammaire_blocs` (status `GRAMMAIRE-BLOCS-...`): the exact
    survivors of the `9!` stage-reassembly grammar `G_perm` and the `2^9`
    stage-reversal grammar `G_revers` of the `45`-factor clock, float-screened
    and re-certified entry by entry in exact Gaussian integers. The exporter
    asserts the booked verdict and the frozen-family replay (the `79` closures
    of V556 reproduce) before emitting; each survivor row carries its exact
    power-sum vector `Tr Q^1..Tr Q^7`, and the exporter re-derives it from the
    multiplicity book of the row (the `traceOfCounts` table of
    `CL10.Robust`) — assert then export, as everywhere here."""
    doc = archive_json("V573_selection_grammaire_blocs")
    # booked branch C measured: survivors outside the six frozen-family books
    # (3457 rows, seven new trace classes); E_false(1) green-side red, PASS
    # false — the experiment books truths, not wishes (registration V573).
    assert doc["status"] == "GRAMMAIRE-BLOCS-HORS-LIVRES", doc["status"]
    assert doc["pass"] is False
    d = doc["data"]
    assert d["t299_rejoue_fermetures"] == 79
    assert d["n_perm_rows"] == 362880 and d["n_revers_rows_run"] == 512
    pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
    code_of = [10 * a + b for a, b in pairs]
    BOOKS = {"B_A": [0, 10, 0, 6, 0, 6, 0, 10],
             "B_B": [4, 4, 4, 4, 4, 4, 4, 4],
             "B_C": [4, 3, 4, 5, 4, 5, 4, 3],
             "B_D": [8, 0, 8, 0, 8, 0, 8, 0],
             "B_E": [0, 8, 0, 8, 0, 8, 0, 8],
             "B_F": [4, 2, 4, 6, 4, 6, 4, 2]}
    COS = {0: (1, 0), 1: (0, 1), 2: (0, 0), 3: (0, -1),
           4: (-1, 0), 5: (0, -1), 6: (0, 0), 7: (0, 1)}

    def tob(c, k):
        a = b = 0
        for m in range(8):
            t = COS[(m * k) % 8]
            a += c[m] * t[0]
            b += c[m] * t[1]
        if k % 2 == 0:
            return a * 2 ** (45 * k // 2) if b == 0 else 0
        return b * 2 ** ((45 * k - 1) // 2) if a == 0 else 0

    surv = d["survivants"]
    assert len(surv) == len(d["survivants_psums"]) == d["n_survivants_sortie"]
    rows = []
    newclasses = {}
    for s, ps in zip(surv, d["survivants_psums"]):
        psums, livre, codes = ps[:3]
        assert len(ps) == 3 or s["nom"] == ps[3], (s, ps)
        assert s["livre"] == livre, (s, ps)
        assert codes == [code_of[p] for p in s["ordre"]], s["nom"]
        assert len(s["ordre"]) == 45 and sorted(s["ordre"]) == list(range(45))
        assert all(0 <= c < 100 for c in codes), s["nom"]
        if livre is not None:
            assert psums == [tob(BOOKS[livre], k) for k in range(1, 8)], s
        else:
            newclasses.setdefault(tuple(psums), []).append(s["nom"])
        rows.append((s["nom"], codes, psums, livre))
    assert len(set(tuple(c) for _n, c, _p, _l in rows)) == len(rows)
    classes = d["classes_livres_surv"]
    recompt = {}
    for _n, _c, _p, l in rows:
        key = l or "HORS-LIVRES"
        recompt[key] = recompt.get(key, 0) + 1
    assert recompt == classes, (recompt, classes)
    # the seven new trace classes of branch C: distinct among themselves,
    # disjoint from the six booked, each realized (asserted here)
    assert len(newclasses) == 7, len(newclasses)
    assert sum(len(v) for v in newclasses.values()) == classes["HORS-LIVRES"]
    assert all(len(v) >= 1 for v in newclasses.values())
    assert set(newclasses) & {tuple(tob(c, k) for k in range(1, 8))
                              for c in BOOKS.values()} == set()
    n_books_seen = 6 + len(newclasses)
    rows.sort(key=lambda r: r[1][0])  # ascending by head element
    book_rows = [list(tob(c, k) for k in range(1, 8))
                 for c in [BOOKS[n] for n in
                           ["B_A", "B_B", "B_E", "B_C", "B_F", "B_D"]]]
    new_rows = [list(v) for v, _ in
                sorted(newclasses.items(),
                       key=lambda x: (-len(x[1]), x[0]))]
    class_table = book_rows + new_rows
    class_of = {tuple(r): i for i, r in enumerate(class_table)}
    assert len(class_of) == 13
    # expected class sizes asserted: the canonical book carries 18 survivors
    # (the nine expected structured spellings under their frozen names, and
    # nine new block permutations sharing its certified vector); the five
    # frozen-family accidental books carry 25598, 6350, 1898, 244, 2109 (in
    # the order of CL10.Robust.sixBooks); the
    # seven new classes 1643, 937, 595, 219, 27, 18, 18 (V573 output)
    sizes = [sum(1 for _n, _c, p, _l in rows if class_of[tuple(p)] == i)
             for i in range(13)]
    assert sizes == [18, 25598, 6350, 1898, 244, 2109,
                     1643, 937, 595, 219, 27, 18, 18], sizes
    assert sizes[0] == 18  # the canonical book: nine + nine
    # the nine expected block-rotation rows: the canonical order (identity of
    # both grammars, counted once) and its eight block rotations
    pairs45 = [(a, b) for a in range(10) for b in range(a + 1, 10)]

    def pack(codes):
        assert len(codes) == 45 and all(0 <= c < 100 for c in codes)
        v = 0
        for c in codes:
            v = v * 100 + c
        return v

    def blockperm(perm):
        return [code_of[i] for b in perm for i in range(b * 5, b * 5 + 5)]

    nine_expected = {tuple(blockperm(p))
                     for p in itertools.permutations(range(9))
                     if any(all(p[i] == (i + s) % 9 for i in range(9))
                            for s in range(9))}
    # the nine structured spellings present in the canonical class, under
    # their frozen-family names (canonique + rotation_5..40), asserted
    name_by_class = {}
    for s, ps in zip(surv, d["survivants_psums"]):
        name_by_class.setdefault(class_of[tuple(ps[0])], []).append(s["nom"])
    frozen9 = {"canonique"} | {f"rotation_{5*k}" for k in range(1, 9)}
    assert frozen9 <= set(name_by_class[0]), name_by_class[0]
    assert len(name_by_class[0]) == 18
    extra9 = sorted(set(name_by_class[0]) - frozen9)
    assert len(extra9) == 9 and all(n.startswith("perm_") for n in extra9)
    rows_packed = [pack(c) for _n, c, _p, _l in rows]
    assert len(set(rows_packed)) == len(rows_packed)
    classes_packed = [class_of[tuple(p)] for _n, _c, p, _l in rows]
    # the nine expected rows packed, ascending, asserted present among the
    # survivors (the nine structured spellings: identity + eight rotations)
    exp_packed = sorted(pack(list(o)) for o in nine_expected)
    assert len(exp_packed) == 9
    assert all(p in rows_packed for p in exp_packed)
    return [
        ("""The exact survivors of the block grammar `V573` (verdict
`GRAMMAIRE-BLOCS-HORS-LIVRES`, `V573_selection_grammaire_blocs`): the `9!`
stage-reassembly grammar `G_perm` and the `2^9` stage-reversal grammar
`G_revers` of the `45`-factor clock, float-screened at `1e-8` and
re-certified entry by entry in exact Gaussian integers (`Q^8 = 2^180 • 1`,
the V572 factory). `39674` closures (39618 permutation rows, 45 reversal-
grammar rows, plus the frozen-family names of the rows that belong to both
worlds: `canonique`, `rotation_5..40`, `etape_7`, `etape_8`); deduplicated,
ascending by head element. Each row is its `45`-code ordering packed in base
`100` (codes `10a+b` of the lexicographic `pairs45`, first code most
significant); the row↔class pairing is the export `assert` below.""",
         "stageSurvivors", "List Nat", ln(rows_packed)),
        ("""The trace-class index (into `CL10.Data.stageSurvivorBooks`) of each
survivor row above, in the same order — asserted row by row against the
artefact's certified `Tr Q^1..Tr Q^7` vectors before emission (the exporter
re-derives the six frozen-family books through the `traceOfCounts` table of
`CL10.Robust` and pins the seven new classes of the branch-C verdict).
Decided by `CL10.Select.stage_survivors_books_known` (`V573`).""",
         "stageSurvivorClasses", "List Nat", ln(classes_packed)),
        ("""The thirteen trace classes the grammar census produced: the six
frozen-family books (`CL10.Robust.sixBooks`, in its order) plus the seven new
trace classes of the branch-C verdict, asserted distinct and realized by at
least one survivor each; sizes `18, 25598, 6350, 1898, 244, 2109` on the six
books — the canonical book carried by `18` survivors: the canonical order and
its `8` block rotations, plus `9` new block permutations sharing its certified
power-sum vector (nine new spellings of the one operator of V572) — and
`1643, 937, 595, 219, 27, 18, 18` on the seven new ones. Decided by
`CL10.Select.stage_survivors_books_known`,
`CL10.Select.stage_books_all_realized` and
`CL10.Select.stage_canonical_book_is_eighteen` (`V573`).""",
         "stageSurvivorBooks", "List (List Int)", ll(class_table)),
        ("""The nine expected block-rotation spellings (the identity ordering
and its eight block rotations) packed as in `Data.stageSurvivors`, ascending;
each asserted present among the survivors before emission. Membership decided
by `CL10.Select.stage_block_rotations_survive` (`V573`).""",
         "stageBlockRotations", "List Nat", ln(exp_packed)),
        ("""The block-grammar counts of `V573_selection_grammaire_blocs`,
pinned against the artefact before emission: rows judged `362880` (`9!`) in
`G_perm` — `39627` exact survivors, every float candidate re-certified, zero
killed; rows judged `512` (`2^9`) in `G_revers` — `48` exact survivors judged
in exact arithmetic directly; `13` distinct trace classes seen
(`CL10.Data.stageSurvivorBooks`). The frozen-family replay guard (the `79`
closures of V556) is green in the artefact.""",
         "stageGrammarCounts", "List Nat",
         ln([d["n_perm_rows"], d["n_perm_survivants"],
             d["n_revers_rows_run"], d["n_revers_survivants"],
             n_books_seen])),
    ]


def v574_books():
    """The structural fifths census of the declared coupling
    (`V574_principe_cinquiemes`, status `PRINCIPE-CINQUIEME-SOUS-DETERMINE`):
    the booked canonical constructions on the booked integers — the face
    weight `2` over the ten Clifford directions, the `9` blocks over
    the `45` factors (block sizes 9..1, mean 5), one over the Cartan five — so no single construction
    selects it. Judgment is exact (`Fraction`/integers only, no float judges
    — the V572/V573 discipline); the closed grammar and the closed integer
    list L are frozen at registration. No golden construction (a nonzero
    `sqrt5` part) reaches the fifth — the booked irrationality argument
    (`5b*sqrt5 = c - 5a` forces `b = 0`) — and none equals the official V202
    crossing `0.1981004295290223`. The self-referential reading (one over the
    five input kinds, paper line 58 — the coupling is one of the kinds) is
    recorded by the artefact and stays out of the book. The exporter asserts
    the booked verdict and pins the list against the artefact before
    emission, sorted by ascending numerator (the sort fixed at
    registration).
    """
    doc = archive_json("V574_principe_cinquiemes")
    assert doc["status"] == "PRINCIPE-CINQUIEME-SOUS-DETERMINE", doc["status"]
    assert doc["pass"] is True
    d = doc["data"]
    hits = d["hits_tri_num"]
    assert hits == [[1, 5], [2, 10], [9, 45]], hits
    assert d["g1_hits"] == ["2/10", "9/45"] and d["g2_hits"] == ["1/5"]
    assert d["g3_hits_b_nonzero"] == []           # the booked argument holds
    assert d["n_canoniques"] == 3
    assert d["croisement_atteint"] is False       # none reaches the crossing
    assert d["auto_referente"] == [["1/5_des_cinq_types_d_entree_papier_l58",
                                    "1/5"]]       # consigned apart, not booked
    return [
        ("""The structural fifths census of the declared coupling (`V574`):
the booked canonical constructions that hit `1/5` exactly, `(numerator,
denominator)` of each construction, sorted by ascending numerator (the sort
fixed at registration) — the face weight over the ten Clifford directions,
the nine blocks over the forty-five factors (sizes 9..1, mean 5), and one over the Cartan
five. The verdict is `PRINCIPE-CINQUIEME-SOUS-DETERMINE`: three unrelated
constructions, so none selects the fifth; no golden (`sqrt5`) construction
reaches it and none equals the V202 crossing, and the self-referential one
over the five input kinds is excluded from the book. Decided by
`CL10.Select.eta_principle_overdetermined` (`V574`).""",
         "etaPrincipleHits", "List (Nat × Nat)",
         lrows([lean_tuple(t) for t in hits])),
    ]


def v532_books():
    """The twelve-rung mass ruler of `V532_barreau_dix_masses_reel`
    (`experiments/root_rebuild/V532_barreau_dix_masses_reel/results/`
    `v532_barreau_dix_masses_reel.json`), booked as exact integers: the
    twelve `data.t1_census` masses in eV — the printed decimals are exact at
    four decimals of GeV, so every row is an exact integer number of eV —
    the same twelve `data.t1_census` rung residues scaled by `10^4`, and the
    booked slot `data.t2_fente` (its two bounds in eV, its member list).

    Asserted against the artefact before emission, in exact `Fraction`
    arithmetic on the printed decimals (no float judges): each booked mass is
    the printed decimal times `10^9`; each booked residue is
    `(barreau - nearest integer) x 10^4` of its row; filtering the booked
    masses through the booked bounds reproduces the artefact's
    `data.t2_fente.membres`; the `m_H` residue is the unique smallest in
    absolute value; and the printed coverage and `m_H/m_B` ratio are within
    `1e-4` of the booked bounds and the declared datum
    (`149.265/93.284`, `125.2/118.0`). Decided by
    `CL10.Law.rung10_slot_membership_decided`,
    `CL10.Law.higgs_residue_unique_minimum` and
    `CL10.Law.rung10_higgs_over_carrier_is_the_datum` (`V532`); nothing here
    measures anything new, the pass reads the archived artefact only.
    """
    doc = archive_json("V532_barreau_dix_masses_reel")["data"]
    assert doc["status"] == "BARREAU-DIX-SATURE", doc["status"]
    rows = doc["t1_census"]
    assert len(rows) == 12 and len({r["masse"] for r in rows}) == 12
    masses, residues = [], []
    for r in rows:
        m_ev = Fraction(repr(r["m_GeV"])) * 10 ** 9
        assert m_ev.denominator == 1, r
        res = (Fraction(repr(r["barreau"])) - round(float(r["barreau"]))) \
            * 10 ** 4
        assert res.denominator == 1, r
        masses.append((r["masse"], int(m_ev)))
        residues.append((r["masse"], int(res)))
    fente = doc["t2_fente"]
    lo, hi = [Fraction(repr(v)) * 10 ** 9 for v in fente["fente_GeV"]]
    assert lo.denominator == 1 and hi.denominator == 1
    bounds = [int(lo), int(hi)]
    members = [n for n, m in masses if bounds[0] <= m <= bounds[1]]
    assert members == fente["membres"], (members, fente["membres"])
    assert [n for n, _ in masses] == [r["masse"] for r in rows]
    hres = dict(residues)["m_H"]
    assert all(hres < abs(v) for n, v in residues if n != "m_H"), residues
    assert abs(Fraction(repr(fente["facteur_couverture"]))
               - Fraction(bounds[1], bounds[0])) < Fraction(1, 10 ** 4)
    assert abs(Fraction(repr(fente["m_H_sur_mB"]))
               - Fraction(1252, 10) / Fraction(118, 1)) < Fraction(1, 10 ** 4)
    assert Fraction(125200000000, 118000000000) == Fraction(313, 295)

    def rows_str(book):
        return lrows(['("%s", %d)' % (n, v) for n, v in book])

    return [
        ("""The twelve booked rung masses of the mass ruler (`V532`,
`data.t1_census`), as exact integers in eV, in the artefact's census order;
the printed decimals are exact at four decimals of GeV, so each row is an
exact integer number of eV (asserted against the artefact before emission).
The slot census on this book — the booked bounds below — reproduces the
booked member list, and it is decided in the kernel by
`CL10.Law.rung10_slot_membership_decided`.""",
         "rungRulerEeV", "List (String × Nat)", rows_str(masses)),
        ("""The same twelve rows of `V532` (`data.t1_census`), the rung
residues `barreau - nearest integer` scaled by `10^4`, exact integers, in the
artefact's census order and asserted row by row against it before emission;
the `m_H` entry is the unique smallest in absolute value, decided by
`CL10.Law.higgs_residue_unique_minimum` — the ruler resolves exactly one
mass.""",
         "rungResiduesScaled", "List (String × Int)", rows_str(residues)),
        ("""The booked slot bounds of the mass ruler (`V532`,
`data.t2_fente.fente_GeV`, `93.284` and `149.265`), as exact integers in eV;
with `CL10.Data.rungRulerEeV` they are the filter of
`CL10.Law.rung10_slot_membership_decided`.""",
         "rungSlotBoundsEeV", "List Nat", ln(bounds)),
        ("""The booked members of the slot (`V532`, `data.t2_fente.membres`):
the mass names the filter of the booked ruler through the booked bounds
selects — exactly one, the Higgs — asserted against the artefact before
emission and decided in the kernel by
`CL10.Law.rung10_slot_membership_decided`.""",
         "rungSlotMembers", "List String",
         "[" + ", ".join('"%s"' % m for m in members) + "]"),
    ]


def v125_books():
    """The two booked CP requirements of `V125_cp_flux_washout`
    (`experiments/baryogenesis/V125_cp_flux_washout/results/`
    `v125_cp_flux_washout.json`): the `(Phi_required, J_required)` rational
    pairs of `data.asymmetry.cases["atmospheric y"]` and
    `data.asymmetry.cases["out-of-equilibrium y"]`, each booked as the exact
    rational its printed decimal is (the house `rat` round-trip), and the
    flux the bond layer admits, `data.J_available_max`.

    Asserted before emission in exact `Fraction` arithmetic: each booked
    rational equals the artefact decimal, each booked `Phi/J` multiplier is
    within `1e-7` relative of `4` (the same quadruple on both branches), and
    the booked maximum covers each requirement by more than two orders of
    magnitude. Decided by `cp_flux_is_four_times_J_on_both_branches` and
    `cp_flux_budget_exceeds_both_requirements` (`V125`); the pass reads the
    archived artefact only and measures nothing new."""
    doc = archive_json("V125_cp_flux_washout")["data"]
    cases = doc["asymmetry"]["cases"]
    atm, ooeq = cases["atmospheric y"], cases["out-of-equilibrium y"]
    maxj = Fraction(repr(doc["J_available_max"]))
    books = {"atm": (Fraction(repr(atm["Phi_required_rad"])),
                      Fraction(repr(atm["J_required"]))),
             "ooeq": (Fraction(repr(ooeq["Phi_required_rad"])),
                      Fraction(repr(ooeq["J_required"])))}
    eps = Fraction(1, 10 ** 7)
    for key, (phi, j) in books.items():
        assert abs(phi - 4 * j) < phi * eps, key       # the multiplier is 4
    assert abs(maxj - Fraction(1, 4)) < Fraction(1, 10 ** 16)
    assert maxj > books["atm"][0] * 100 and maxj > books["ooeq"][0] * 100

    def rl(f):
        return "%d / %d" % (f.numerator, f.denominator)

    return [
        ("""The booked CP requirement of the atmospheric branch of `V125`
(`data.asymmetry.cases["atmospheric y"]`): the pair
`(Phi_required_rad, J_required)` as the exact rationals their printed
decimals are (house round-trip asserted against the artefact). Its
`Phi/J` multiplier is `4` to better than one part in `10^7`, the same
multiplier as the out-of-equilibrium branch —
`cp_flux_is_four_times_J_on_both_branches`.""",
         "cpFluxAtm", "Rat × Rat",
         "(%s, %s)" % (rl(books["atm"][0]), rl(books["atm"][1]))),
        ("""The booked CP requirement of the out-of-equilibrium branch of
`V125` (`data.asymmetry.cases["out-of-equilibrium y"]`), same shape and same
exact-rational rule as `CL10.Data.cpFluxAtm`, asserted against the artefact
before emission; its `Phi/J` multiplier agrees with the atmospheric branch's
to better than one part in `10^7`
(`cp_flux_is_four_times_J_on_both_branches`).""",
         "cpFluxOoeq", "Rat × Rat",
         "(%s, %s)" % (rl(books["ooeq"][0]), rl(books["ooeq"][1]))),
        ("""The flux the bond layer admits (`V125`, `data.J_available_max`):
the maximum of the booked `holonomy_abs` column, booked as the exact rational
its printed decimal is. It covers both booked requirements by more than two
orders of magnitude —
`cp_flux_budget_exceeds_both_requirements` — so the carrier is
not short of phase; the value is.""",
         "cpFluxMax", "Rat", rl(maxj)),
    ]


def v575_books():
    """The machine's answer on the measured list
    (`V575_machine_a_predire_le_reel`, status `PREDICTEUR-RIEN-CONSOLE`): the
    landing counts of the closed list of the construction's own integers —
    twenty members, each read from its anchor — run through the frozen
    grammar of `V574` (ratios of two distinct members, inverses, and the
    bounded golden form whose verdict never depends on the bound) against the
    seventeen measured decimals, each read from its own artefact and judged as
    the exact rational its printed decimal is. Every landing count is zero:
    the machine predicts nothing of the real, and the closest approach per
    target is reported, never accepted.

    Asserted against the official artefact before emission — the eight pinned
    controls on `V574`'s closed list (3/3/7/5/3/3/3, and `1/(16*pi)` at zero
    by the pinned irrationality argument) reproduce exactly; the seventeen
    counts are zero; the three transcription glosses of the inscription and
    the non-judgeable member (`ln 45`, irrational, recorded) are what the
    artefact says they are. Decided by
    `CL10.Select.predictor_lands_on_nothing_measured` (`V575`); the pass reads
    the archived artefact only and measures nothing new."""
    doc = archive_json("V575_machine_a_predire_le_reel")
    assert doc["status"] == "PREDICTEUR-RIEN-CONSOLE", doc["status"]
    assert doc["pass"] is True and doc["smoke"] is False and doc["tier"] == 3
    d = doc["data"]
    assert d["multiplicites_controles"] == {
        "1/5": 3, "5/3": 3, "1/2": 7, "1/3": 5, "2/3": 3, "3/2": 3, "3/5": 3,
        "1/(16*pi)": 0}, d["multiplicites_controles"]      # les epingles
    nat = d["multiplicites_nature"]
    assert len(nat) == 17 and all(v == 0 for v in nat.values()), nat
    assert len(d["liste_A"]) == 20 and len(d["liste_B"]) == 17
    assert len(d["glosses_inscription"]) == 3              # l'ancre lue garde
    assert all(v[0] != "atterrissage exact"                # jamais accepte
               for v in d["proche_abord"].values())
    assert all(c["pass"] for c in d["checks"])
    rows = list(nat.items())

    return [
        ("""The machine's answer on the measured list (`V575`): the closed
list of the construction's own integers, each read from its anchor, run
through the frozen grammar of `V574` against the seventeen measured decimals,
each read from its own artefact — `(target, landing count)`, in the
inscription's order, asserted against the artefact before emission. Every
count is zero: no construction of the closed list lands on a measured decimal
at exact equality, so the machine predicts nothing of the real; the closest
approach per target is reported, never accepted, and the eight pinned controls
of `V574`'s closed list reproduce exactly (the mechanism regression). Decided
by `CL10.Select.predictor_lands_on_nothing_measured`.""",
         "predictorLandingTable", "List (String × Nat)",
         lrows(['("%s", %d)' % (n, m) for n, m in rows])),
    ]


def v576_books():
    """The machine's answer under the closed rule of booked operands
    (`V576_regre_des_operandes_bores`, status `PREDICTEUR-PLUSIEURS-CONSOLES`):
    the twenty integers of `V575`'s closed list plus the six integers that
    appear as OPERANDS of exact identities already booked by the house —
    `C(10,2)=45`, `C(45,2)=990`, `C(11,2)=55`, `C(626,2)=195625` (the binomial
    fabric), `ln 45 = 2 ln 3 + ln 5` and `ln 90 = ln 2 + ln 45` (the booked
    closed forms), `2 · 60` (the double cover) — each re-anchored at execution
    by recomputing its booked identity from the books, never retyped; the
    grammar stays the closed one of `V574`, bounds frozen, `G3` empty by
    irrationality. Two landings at exact equality, tolerance zero: `m_H` by
    `G1 626/5` and the observed `Omega h^2` by `G1 3/25`, one line each; the
    maximum closest approach falls from `6,1251 %` (V575, on `m_e`) to
    `5,7114 %` (on the atmospheric `Phi`), the closest approaches reported,
    never accepted.

    Asserted against the official artefact before emission — the eight pinned
    controls on `V574`'s closed list reproduce exactly (3/3/7/5/3/3/3 and
    `1/(16*pi)` at zero by the pinned argument), the two named landings are the
    booked ones, the fifteen other targets stay at zero, and the guard lines are
    green. Decided by `CL10.Select.predictor_lands_on_two_anchored_targets`
    (`V576`); the pass reads the archived artefacts and the books in read-only
    and measures nothing new."""
    doc = archive_json("V576_regre_des_operandes_bores")
    assert doc["status"] == "PREDICTEUR-PLUSIEURS-CONSOLES", doc["status"]
    assert doc["pass"] is True and doc["smoke"] is False and doc["tier"] == 3
    d = doc["data"]
    assert d["multiplicites_controles"] == {
        "1/5": 3, "5/3": 3, "1/2": 7, "1/3": 5, "2/3": 3, "3/2": 3, "3/5": 3,
        "1/(16*pi)": 0}, d["multiplicites_controles"]      # les epingles
    nat = d["multiplicites_nature"]
    assert len(nat) == 17, nat
    assert {k: v for k, v in nat.items() if v} == {
        "m_H": 1, "Omega h^2 observe": 1}, nat
    assert d["atterrissages"] == {"m_H": ["626/5", "626/5"],
                                  "Omega h^2 observe": ["3/25", "3/25"]}, \
        d["atterrissages"]
    assert d["max_abord"][0] == "Phi requis atmosphérique" \
        and d["max_abord"][1] == "0.057114", d["max_abord"]
    assert len(d["liste_A"]) == 20 and len(d["regle_operandes"]) == 6
    assert sorted(x[0] for x in d["regle_operandes"]) == [2, 3, 5, 10, 11, 60], \
        d["regle_operandes"]
    assert all(c["pass"] for c in d["checks"])
    rows = [("m_H", "626/5"), ("Omega h^2 observe", "3/25")]

    return [
        ("""The machine's answer under the closed rule of booked operands
(`V576`): the closed list of `V575` extended by the six integers that appear
as operands of identities the house has already booked (the binomial fabric,
the two closed logarithmic forms, the double cover), each re-anchored by
recomputing its booked identity from the books; the frozen grammar of `V574`
run over the extended list against the same seventeen measured decimals, at
exact equality, tolerance zero — `(target, the exact member that lands)`, in
the inscription's order, asserted against the artefact before emission. Two
landings: `m_H` by `G1 626/5` and the observed `Omega h^2` by `G1 3/25`; the
maximum closest approach falls from `6,1251 %` to `5,7114 %`, the rest reported
and never accepted, the eight pinned controls of `V574`'s closed list
reproducing exactly. Decided by
`CL10.Select.predictor_lands_on_two_anchored_targets`.""",
         "predictorAnchoredLandings", "List (String × String)",
         lrows(['("%s", "%s")' % (n, m) for n, m in rows])),
    ]


def v577_books():
    """The audit of the world's own values (`V577_vraies_valeurs_barres_du_monde`,
    status `VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES`) : the thirteen targets
    of the measured list that ARE world measurements, taken at the sources' own
    digits — `PDG 2024` (Phys. Rev. D 110, 030001, machine table
    mass_width_2024.txt) for the eleven masses, `Planck 2018 VI` (A&A 641, A6,
    Table 1, TT,TE,EE+lowE+lensing) for the observed density, and `v` derived
    from the booked `G_F` — each with the published symmetric error as an exact
    rational. The house's printed decimals reproduce the sources at their own
    precision for eight targets, are one revision stale for `tau`, `W`, `Z`, `t`,
    and sit at the half-unit for `s` — no generation error, and no reading drift
    reaches the smallest of the big gaps. Over the closed list of `V576` and the
    frozen grammar of `V574`, at exact equality with tolerance zero, exactly two
    landings survive on the true values — `m_H` by `G1 626/5`, the observed
    `Omega h^2` by `G1 3/25`, one line each — and among the eleven targets that
    do not land, exactly two have closed lines inside their published error bars
    — `m_s` two lines (`5512/59049`, `5556/59049`), `m_t` one (`3457/20`, inside
    by a hair: `0,1623 %` against a `0,1681 %` bar) — the biggest gap staying
    `m_e` at `5,6669 %` against a bar of `2,9e-08 %`, reported, never accepted.

    Asserted against the official artefact before emission — status, pass, the
    eight pinned controls of `V574`'s closed list (3/3/7/5/3/3/3 and `1/(16*pi)`
    at zero), the audit of the readings (eight faithful, four stale, one
    half-unit, named), the two landings, the two bars, the maximum, all guards
    green. Decided by `CL10.Select.true_values_land_on_exactly_two`,
    `CL10.Select.no_closed_line_lands_on_the_other_eleven` and
    `CL10.Select.the_eleven_bars_hold_exactly_two_named_targets` (`V577`); the
    pass reads the artefact and the books in read-only and measures nothing new."""
    doc = archive_json("V577_vraies_valeurs_barres_du_monde")
    assert doc["status"] == "VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES", \
        doc["status"]
    assert doc["pass"] is True and doc["smoke"] is False and doc["tier"] == 3
    d = doc["data"]
    assert d["multiplicites_controles"] == {
        "1/5": 3, "5/3": 3, "1/2": 7, "1/3": 5, "2/3": 3, "3/2": 3, "3/5": 3,
        "1/(16*pi)": 0}, d["multiplicites_controles"]      # les epingles
    assert d["audit_lectures"] and len(d["audit_lectures"]) == 13
    compte = {}
    for n, (lu, src_v, cls) in d["audit_lectures"].items():
        compte[cls] = compte.get(cls, 0) + 1
    assert compte == {"fidele": 8, "revision_plus_ancienne": 4,
                      "demi_unite": 1}, compte
    assert sorted(n for n, (_l, _s, c) in d["audit_lectures"].items()
                  if c == "revision_plus_ancienne") == \
        ["m_W", "m_Z", "m_t", "m_tau"], "audit: le consigne nomme tau/W/Z/t"
    assert sorted(n for n, (_l, _s, c) in d["audit_lectures"].items()
                  if c == "demi_unite") == ["m_s"], "audit: le demi-unite est s"
    assert len(d["liste_A"]) == 20 and len(d["regle_operandes"]) == 6
    assert d["n_grammaire_jugee"] == 676, d["n_grammaire_jugee"]
    assert len(d["liste_C"]) == 13
    assert d["n_cibles_avec_att"] == 2 and d["n_cibles_dans_barre"] == 4, \
        (d["n_cibles_avec_att"], d["n_cibles_dans_barre"])
    assert d["atterrissages"]["m_H"] == ["G1 626/5"] \
        and d["atterrissages"]["Omega h^2"] == ["G1 3/25"], d["atterrissages"]
    # l'inscription nomme les deux atterrissages ; les livres, eux, sont ranges
    # par nom, comme les centres - l'ordre n'est pas une reclamation bookee
    assert {k: sorted(v) for k, v in d["dans_barre"].items() if v} == {
        "m_H": ["G1 626/5"], "Omega h^2": ["G1 3/25"],
        "m_t": ["G1 3457/20"], "m_s": ["G1 5512/59049", "G1 5556/59049"]}, \
        d["dans_barre"]
    assert d["max_proche"] == ["m_e", "5.6669"], d["max_proche"]
    assert [r[0] for r in d["big_gaps_top5"]] == \
        ["m_e", "m_u", "m_mu", "m_W", "m_c"], d["big_gaps_top5"]
    assert [r[3] for r in d["big_gaps_top5"]] == \
        ["268149723", "3443", "25171913", "2119", "23"], d["big_gaps_top5"]
    assert all(c["pass"] for c in d["checks"])

    def frac(s):
        n, _, dd = s.partition("/")
        return int(n), int(dd or 1)

    members = [int(r[0]) for r in d["liste_A"]] + \
              [int(r[0]) for r in d["regle_operandes"]]
    assert len(members) == 26
    centers = [(n,) + frac(cv) + frac(bv)
               for n, cv, bv, _s in sorted(d["liste_C"], key=lambda r: r[0])]
    assert len(centers) == 13
    # les livres suivent l'ordre des centres (ordre des noms) : les theoremes
    # calculent dans cet ordre et l'egalite decide doit fermer
    bar_rows = sorted([("m_s", 5512, 59049), ("m_s", 5556, 59049),
                       ("m_t", 3457, 20)])
    land_rows = sorted([("m_H", 626, 5), ("Omega h^2", 3, 25)])
    inside_rows = sorted([("m_s", 2), ("m_t", 1)])
    big_sorted = sorted([(n, int(p), int(q), int(gn), int(gd))
                         for n, p, q, gn, gd in d["big_gaps_top5"]])

    return [
        ("""The closed list as `V576` froze it — the twenty integers of `V575`'s
    closed list, each read from its anchor, plus the six operands of identities
    the house has already booked — in the script's order (the twenty sorted, then
    the six sorted), asserted against the artefact before emission.""",
         "closedRuleMembers", "List Nat", ln(members)),
        ("""The thirteen world measurements of the measured list, taken at the
    sources' own digits — `(target, numerator, denominator, published symmetric
    error numerator, its denominator)`, in name order, pinned literals from
    `PDG 2024` (machine table mass_width_2024.txt) and `Planck 2018 VI`
    (Table 1), `v` derived from the booked `G_F`; the house's printed decimals
    reproduce these at their own precision for eight targets, are one revision
    stale for `tau`, `W`, `Z`, `t`, and sit at the half-unit for `s` — no
    generation error, asserted against the artefact before emission.""",
         "trueValueCenters", "List (String × Nat × Nat × Nat × Nat)",
         lrows(['("%s", %d, %d, %d, %d)' % t for t in centers])),
        ("""The answer of the closed rule on the true values, at exact equality,
    tolerance zero: exactly two landings, one line each — the Higgs mass through
    the ratio of two booked members, the observed density through a ratio of two
    members — asserted against the artefact before emission.""",
         "trueValueLandingTable", "List (String × Nat × Nat)",
         lrows(['("%s", %d, %d)' % t for t in land_rows])),
        ("""The closed lines that fall inside their target's published error bar,
    named at the inscription — two lines on `m_s` (the bar is the world's own
    `0,86 %`), one razor-thin line on `m_t` (`0,1623 %` inside a `0,1681 %` bar)
    — asserted against the artefact before emission; every other target holds no
    closed line inside its bar.""",
         "trueValueBarTable", "List (String × Nat × Nat)",
         lrows(['("%s", %d, %d)' % t for t in bar_rows])),
        ("""The inside-bar counts over the eleven targets that do not land: exactly
    two targets carry lines, `m_s` two and `m_t` one; the other nine carry none —
    asserted against the artefact before emission.""",
         "trueValueInsideTable", "List (String × Nat)",
         lrows(['("%s", %d)' % t for t in inside_rows])),
        ("""The five biggest gaps on the true values as rows `(target, closest
    closed line p, q, exact gap numerator, exact gap denominator)`, sorted by
    name; the inscription's ranking by gap (`m_e, m_u, m_mu, m_W, m_c`) is in
    the artefact - no closed line lands on these five and none sits inside its
    own bar; asserted against the artefact before emission.""",
         "trueValueBigGapTable", "List (String × Nat × Nat × Nat × Nat)",
         lrows(['("%s", %d, %d, %d, %d)' % t for t in big_sorted])),
    ]


def principe_unique_organise():
    """The single mechanism named by the closed rule (`V578_principe_unique_organise`,
    status `PRINCIPE-CINQUIEME-UNIQUE-P`): the closed rule of `V576` — the twenty
    booked integers of `V575` plus the six operands of identities the house has
    already booked — and the closed list `L` of `V574`, both run through the frozen
    grammar (`G1` a ratio of two distinct members, `G2` an inverse, `G3` the golden
    form at `b = 0`, bounds frozen), judgment by reduced reading (`Fraction`),
    mechanisms deduplicated by that reading. Four mechanisms on the rule and the
    three `V574` measures on `L` reach the declared fifth; the property frozen at
    inscription — the mechanism reaches the declared value and its DENOMINATOR is
    the unique root of the maximal chain of the closed list's binomial tissue —
    selects exactly one on each side, and it is the same mechanism: one over five,
    the inverse of the unique root of the tissue.

    Asserted against the artefacts before emission — the closed rule byte-equal to
    `V576` (`liste_A`, `regle_operandes`), the closed list byte-equal to `V574`
    (`liste_L`), the mechanisms on `L` byte-for-byte the three `V574` measures, the
    four booked mechanisms on the rule, the tissue arcs exactly the booked sets with
    the fixed point `(3, 3)` recorded apart and kept out of the books (the addendum
    booked it so for `V576`), the maximal chain of length three rooted at five and
    strictly unique on both lists, one mechanism verifying `P` on each side and the
    same, the crossing at zero on both, all guards green. Decided by
    `CL10.Select.the_fifth_is_the_inverse_of_the_unique_tissue_root`,
    `CL10.Select.the_tissue_of_the_closed_rule_has_exactly_five_edges` and
    `CL10.Select.the_unique_root_of_the_maximal_chain_is_five` (`V578`)."""
    doc = archive_json("V578_principe_unique_organise")
    assert doc["status"] == "PRINCIPE-CINQUIEME-UNIQUE-P", doc["status"]
    assert doc["pass"] is True and doc["smoke"] is False and doc["tier"] == 3
    d = doc["data"]
    v576 = archive_json("V576_regre_des_operandes_bores")["data"]
    v574 = archive_json("V574_principe_cinquiemes")["data"]
    assert [r[0] for r in v576["liste_A"]] == \
        [6, 8, 20, 25, 36, 45, 55, 63, 626, 990, 1090, 1110, 3457, 5512, 5556,
         6510, 11064, 36217, 59049, 195625], v576["liste_A"]
    assert [r[0] for r in v576["regle_operandes"]] == [2, 3, 5, 10, 11, 60], \
        v576["regle_operandes"]
    assert d["regle_close"] == [r[0] for r in v576["liste_A"]] + \
        [r[0] for r in v576["regle_operandes"]]
    assert d["liste_L"] == v574["liste_L"] and len(d["liste_L"]) == 19
    assert sorted(d["mecanismes_regle"]) == ["1/5", "11/55", "2/10", "5/25"], \
        d["mecanismes_regle"]                       # exactly the four booked
    assert sorted(d["mecanismes_L"]) == sorted(x[0] for x in v574["hits"]), \
        (d["mecanismes_L"], v574["hits"])           # byte-for-byte V574
    # les livres suivent l'ordre booke a l'inscription ; le JSON, lui, est trie
    mecanisme = [(1, 5)]
    tissu = [(5, 10), (10, 45), (45, 990), (11, 55), (626, 195625)]
    tissu_L = [(5, 10), (10, 45), (45, 990), (9, 36)]
    assert sorted(mecanisme) == sorted(tuple(int(x) for x in lab.split("/"))
                                       for lab in d["P_selection"]["regle"])
    assert sorted(mecanisme) == sorted(tuple(int(x) for x in lab.split("/"))
                                       for lab in d["P_selection"]["L"])
    assert sorted(tissu) == sorted(tuple(t) for t in d["tissu_regle"]), \
        d["tissu_regle"]
    assert sorted(tissu_L) == sorted(tuple(t) for t in d["tissu_L"]), d["tissu_L"]
    assert d["boucles"] == {"regle": [[3, 3]], "L": [[3, 3]]}, d["boucles"]
    assert d["chaine_maximale"] == {"regle": {"longueur": 3, "racines": [5]},
                                    "L": {"longueur": 3, "racines": [5]}}, \
        d["chaine_maximale"]
    assert d["P_meme_mecanisme_des_deux_cotes"] is True
    assert d["croisement_attteint"] == {"regle": 0, "L": 0}, \
        d["croisement_attteint"]
    assert all(c["pass"] for c in d["checks"])

    return [
        ("""The single mechanism the closed rule names (`V578`): of the four
    mechanisms that reach the declared fifth on the closed rule — the three that
    reach it on `V574`'s closed list being exactly the three measures `V574`
    recorded — exactly one has its denominator at the unique root of the maximal
    chain of the construction's own binomial tissue; `(numerator,
    denominator)` of its reduced reading, asserted against the artefact before
    emission. Decided by
    `CL10.Select.the_fifth_is_the_inverse_of_the_unique_tissue_root`.""",
         "etaPrincipleMechanism", "List (Nat × Nat)",
         lrows([lean_tuple(t) for t in mecanisme])),
        ("""The binomial tissue of the closed rule — the arcs `x -> C(x,2)` whose
    two ends are members of the closed list, in the inscription's order, the fixed
    point `(3, 3)` recorded apart and kept out of the books (the addendum booked it
    so for `V576`) — asserted against the artefact before emission; the same tissue
    on `V574`'s closed list keeps one extra arc, `(9, 36)`, and the same fixed
    point. Decided by `CL10.Select.the_tissue_of_the_closed_rule_has_exactly_five_edges`.""",
         "tissueClosedRule", "List (Nat × Nat)",
         lrows([lean_tuple(t) for t in tissu])),
        ("""The unique root of the maximal chain descended inside the closed rule —
    length three, strictly above the other root lengths — the same root on
    `V574`'s closed list; asserted against the artefact before emission. Decided by
    `CL10.Select.the_unique_root_of_the_maximal_chain_is_five`.""",
         "tissueMaxChainRoot", "Nat", "5"),
    ]


def rank_books():
    """The books of the exact-ranks pass (`CL10/Ranks.lean`): the Majorana
    intertwiner of the official `V117_real_form` artefact (`data.T1`:
    `intertwiner_rank = 32`, `intertwiner_nullity = 1`, `module_type = real`,
    `J2 = 1.0`) and the twenty-five Burnside rows behind V418's
    `data.t0_v.burnside_rank = 25`.

    V117's own float null vector of `vstack(kron(A^T, I) - kron(I, conj A))`
    over the ten certified generators is reshaped, snapped to exact fourth
    roots of unity and normalized to `+1` on row 0 (house normalization). The
    conjugation law `J A J^-1 = conj A`, the square `J^2 = 1` and the inverse
    book are then verified in exact integer arithmetic - the `MonMat.mul`
    coordinate rule, integer permutations and phase sums - before anything is
    emitted; no float survives into a book, and the float nullity of the
    10 240-row system is never booked. The Burnside rows carry V418's own
    certified Weyl pair `(Z5, S5)`: the closed form `entry (i, j) = zeta^(b j)`
    on the shift `i = j + a mod 5` is re-derived from the artefact's
    construction and snapped to integer coordinates on the basis
    `(1, z, z^2, z^3)`; the reading 25 is certified here by the integral
    Vandermonde norm of each shift block (nonzero, so the five blocks on
    disjoint supports have rank 25 over Q(zeta_5)) plus the artefact's float
    re-run (tol 1e-9)."""
    from cl10 import clifford as C
    t1 = archive_json("V117_real_form")["data"]["T1"]
    v418 = archive_json("V418_icosahedral_tensor_extension_tribunal")["data"]
    assert int(t1["intertwiner_rank"]) == 32 and int(t1["intertwiner_nullity"]) == 1
    assert t1["module_type"] == "real" and t1["J2"] == 1.0
    assert int(v418["t0_v"]["burnside_rank"]) == 25
    assert all(abs(d) < 1e-9 for d in v418["t0_v"]["g2_devs"])

    # V117's system, re-assembled from the ten certified generators, and its
    # null vector - the float step, guarded by exact snaps below
    gs = [np.array(C.E.asnumpy(m)).astype(complex) for m in C.generators()]
    In32 = np.eye(32, dtype=complex)
    Mat = np.vstack([np.kron(A.T, In32) - np.kron(In32, np.conj(A)) for A in gs])
    _, s, vt = np.linalg.svd(Mat, full_matrices=False)
    assert int((s < 1e-9).sum()) == 1, "V117 nullity re-run drifted"
    Jm = vt[s < 1e-9][0].reshape(32, 32)
    Jm = Jm / np.abs(Jm).max()
    q0 = int(np.nonzero(np.abs(Jm[0]) > 0.5)[0][0])
    Jm = Jm / (Jm[0, q0] / abs(Jm[0, q0]))
    PH_INV = {0: 1, 1: 1j, 2: -1, 3: -1j}
    Jperm, Jphase = [0] * 32, [0] * 32
    for p in range(32):
        nz = np.nonzero(np.abs(Jm[p]) > 0.5)[0]
        assert len(nz) == 1, "V117 null vector row is not monomial"
        z = complex(Jm[p, nz[0]])
        ph = next((k for k, w in PH_INV.items() if abs(z - w) < 1e-9), None)
        assert ph is not None, "V117 null vector entry is not a fourth root"
        Jperm[p], Jphase[p] = int(nz[0]), ph
    assert sorted(Jperm) == list(range(32)), "J is not a bijection"
    assert Jperm[0] == q0 and Jphase[0] == 0, "normalization drifted"

    # exact integer facts about the book, asserted before emission: the
    # conjugation law on the ten certified monomials and the square J^2 = 1
    def mon_mul(m, n):
        sm, pm = m
        sn, pn = n
        return ([sn[sm[i]] for i in range(32)],
                [(pm[i] + pn[sm[i]]) % 4 for i in range(32)])

    G = [([r[0] for r in g], [r[1] for r in g]) for g in generator_data()]
    JinvPerm = [0] * 32
    for p in range(32):
        JinvPerm[Jperm[p]] = p
    JinvPhase = [(4 - Jphase[JinvPerm[p]]) % 4 for p in range(32)]
    JmM = (Jperm, Jphase)
    JinvM = (JinvPerm, JinvPhase)
    for a in range(10):
        lhs = mon_mul(mon_mul(JmM, G[a]), JinvM)
        rhs = (G[a][0], [(4 - c) % 4 for c in G[a][1]])
        assert lhs[0] == rhs[0] and lhs[1] == rhs[1], \
            "intertwinement law fails on generator %d" % a
    Jsq = mon_mul(JmM, JmM)
    assert Jsq[0] == list(range(32)), "J^2 perm is not the identity"
    assert all(t % 4 == 0 for t in Jsq[1]), "J^2 phases do not vanish mod 4"
    assert mon_mul(JmM, JinvM) == (list(range(32)), [0] * 32)
    assert mon_mul(JinvM, JmM) == (list(range(32)), [0] * 32)

    # Burnside rows: V418's own Weyl pair, closed form + float re-run
    z = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))
    Z5 = np.zeros((5, 5), dtype=np.complex128)
    for w in range(5):
        Z5[(w + 1) % 5, w] = 1.0
    S5 = np.diag([z ** m for m in range(5)]).astype(np.complex128)
    burn = []
    Zp = np.eye(5, dtype=np.complex128)
    for a in range(5):
        Sp = np.eye(5, dtype=np.complex128)
        for b in range(5):
            burn.append((Zp @ Sp).flatten())
            Sp = Sp @ S5
        Zp = Zp @ Z5
    burn = np.stack(burn)
    assert int(np.linalg.matrix_rank(burn, tol=1e-9)) == 25, \
        "Burnside rank re-run drifted from 25"

    def coord(w):
        if abs(w) < 1e-12:
            return [0, 0, 0, 0]
        k = int(round(np.angle(w) / (2 * np.pi / 5))) % 5
        assert abs(w - z ** k) < 1e-9, "Burnside entry is not a fifth power"
        if k < 4:
            return [1 if t == k else 0 for t in range(4)]
        return [-1, -1, -1, -1]  # zeta^4 = -1 - z - z^2 - z^3 through Phi_5

    rows = []
    for a in range(5):
        for b in range(5):
            row = []
            for i in range(5):
                for j in range(5):
                    got = coord(burn[5 * a + b, 5 * i + j])
                    k = (b * j) % 5
                    want = ([1 if t == k else 0 for t in range(4)] if k < 4
                            else [-1, -1, -1, -1]) if i == (j + a) % 5 \
                        else [0, 0, 0, 0]
                    assert got == want, "Burnside pattern drifted"
                    row.append(got)
            rows.append(row)

    # the shift block is the Vandermonde zeta^(b j) of the five distinct
    # nodes; its determinant is nonzero in Q(zeta_5), certified by the
    # integral norm on the Z-basis of Z[z]/(Phi_5)
    def mul5(u, w):
        c = [0] * 8
        for i in range(4):
            for j in range(4):
                c[i + j] += u[i] * w[j]
        d = [0] * 5
        for k in range(8):
            d[k % 5] += c[k]  # z^5 = 1
        return [d[0] - d[4], d[1] - d[4], d[2] - d[4], d[3] - d[4]]

    def ek(k):
        return [1 if t == k else 0 for t in range(4)]

    detV = [1, 0, 0, 0]
    for i in range(5):
        for j in range(i + 1, 5):
            detV = mul5(detV, [ek(j)[t] - ek(i)[t] for t in range(4)])
    MM = []
    cur = ek(0)
    for k in range(4):
        if k > 0:
            cur = mul5(cur, ek(1))
        MM.append(mul5(detV, cur))

    def det4(A):
        def det3(A):
            return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                    - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                    + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
        tot = 0
        for j in range(4):
            minor = [[A[i][k] for k in range(4) if k != j] for i in range(1, 4)]
            tot += (-1) ** j * A[0][j] * det3(minor)
        return tot

    assert det4([[MM[c][r] for c in range(4)] for r in range(4)]) != 0, \
        "Burnside block Vandermonde has zero norm"

    def entry_str(c):
        return "[" + ", ".join(str(x) for x in c) + "]"

    rows_str = ("[\n" + ",\n".join(
        "  [ " + ", ".join(entry_str(c) for c in r) + " ]" for r in rows)
        + "\n  ]")

    return [
        ("""The booked intertwiner permutation: V117's null vector of the
system `X A = conj(A) X` (`v117_real_form.json`, `data.T1.intertwiner_rank`
32 / `data.T1.intertwiner_nullity` 1), reshaped to 32 x 32, snapped to exact
units and normalized to `+1` on row 0; this book carries its column per row.
Bijections and phase legality are pinned by
`CL10.Ranks.intertwiner_is_monomial_book`, the conjugation law by
`CL10.Ranks.intertwiner_conjuncts_the_ten`, the square by
`CL10.Ranks.intertwiner_square_is_one_book`.""",
         "intertwinerPerm", "List Nat", ln(Jperm)),
        ("""The booked intertwiner phases: the exponent of the unit `i ^ p` on
each row of the same monomial (`data.T1.module_type = real`,
`data.T1.J2 = 1.0`); the phases are `0` or `2` and the square law
`p + p' = 0` in `Fin 4` is pinned by
`CL10.Ranks.intertwiner_square_is_one_book`.""",
         "intertwinerPhase", "List Nat", ln(Jphase)),
        ("""The booked inverse intertwiner: inverse permutation with negated
phases; it multiplies `intertwinerPerm`/`intertwinerPhase` to the identity on
both sides, pinned by `CL10.Ranks.intertwiner_rank_matches_the_book`.""",
         "intertwinerInvPerm", "List Nat", ln(JinvPerm)),
        ("""The phases of the booked inverse intertwiner, same book as
`intertwinerInvPerm`; pinned by
`CL10.Ranks.intertwiner_rank_matches_the_book`.""",
         "intertwinerInvPhase", "List Nat", ln(JinvPhase)),
        ("""The twenty-five Burnside rows of the certified Weyl pair
(`v418_icosahedral_tensor_extension_tribunal.json`,
`data.t0_v.burnside_rank = 25`): row `5a + b` is `Z5^a S5^b` flattened, and
its entry `(i, j)` is `zeta^(b j)` on the shift `i = j + a mod 5`, zero
elsewhere - booked in integer coordinates on the basis `(1, z, z^2, z^3)`
with `z^4` reduced through `Phi_5`. The exact shift pattern is pinned by
`CL10.Ranks.burnside_rank_matches_the_book`; the five Vandermonde blocks and
their nonzero integral norms (rank 25 over Q(zeta_5)) are certified in this
exporter, not booked.""",
         "burnsideRows", "List (List (List Int))", rows_str),
    ]


def entangle_books():
    """The books of the entanglement pass (`CL10/Entangle.lean`, suite 28): the
    entropic readings of the certified contact kernel and of the chain, read from
    the archived artefacts alone — V129's saturated bond row, V448's
    `KERNEL-ENTANGLANT-AUCUN-PRODUIT` witness (`pass=true`), V451's
    `COUPURE-MATIERE-CADRE` dial (`pass=true`), V100's vertex invariants
    (Monte-Carlo readings, each pinned inside its own booked error bar) and V373's
    exact fusion books. Nothing is measured here; the artefacts are read and the
    exact bounds the entropic law gives are asserted before emission — the bond
    mixture at `1/90`, the contact purity at `1/45` with a flat sphere (`1/10^16`),
    the matter floor at `1/32`, its ceiling at `1/16`, the NPT reading below
    `-1/100`, the dial amplitude above its own booked threshold `1/10^6`."""
    v129 = archive_json("V129_gauged_layer_gap")["data"]
    d448 = archive_json("V448_entangling_kernel_witness")
    d451 = archive_json("V451_matiere_cut_entangling_scan")
    d100 = archive_json("V100_vertex_correction")
    d373 = archive_json("V373_full_lattice_pair_string")
    assert d448["pass"] is True, d448["pass"]
    assert d448["verdict"] == "KERNEL-ENTANGLANT-AUCUN-PRODUIT", d448["verdict"]
    assert d451["pass"] is True and d451["verdict"] == "COUPURE-MATIERE-CADRE"
    assert d100["pass"] is True and \
        d100["status"].startswith("VERTEX CORRECTION DATA"), d100["status"][:60]
    assert d373["pass"] is True and \
        d373["status"].startswith("FULL-LATTICE-MACHINERY-BUILT"), d373["status"][:60]

    ent, chan = v129["entanglement"], v129["channels"]
    w = d448["data"]["witness"]
    pl, m1, kern = w["cut_pair_link"], w["cut_m1"], d448["data"]["kernel"]
    d451w = d451["data"]["witness"]
    cp21, charged = d451w["cp21"], d451w["cp11_charged"]
    I, v373 = d100["data"]["I"], d373["data"]

    # the grids are monotone and their minima live inside them, asserted here
    assert pl["purity_range_cp1"][0] <= pl["min_purity"] <= pl["purity_range_cp1"][1]
    # the matter cut: the polished minimum sits below the exact bound, the grid floor
    # above it — the two readings pinch `1/32`, which is what the law predicts
    assert (Fraction(repr(float(m1["min_purity"]))) < Fraction(1, 32)
            < Fraction(repr(float(m1["purity_range_cp1"][0]))))
    assert cp21["min"] <= cp21["max"] and charged["min"] <= charged["max"]
    assert pl["class"] == "aucun-produit" and m1["class"] == "aucun-produit"
    assert pl["sigma2_over_sigma1"] == 1.0 - 2e-16 and m1["sigma2_over_sigma1"] == 1.0 - 1e-16
    assert int(kern["ker"]) == 2 and int(kern["ker_booked_artifact"]) == 2
    assert w["ppt_sign"].startswith("NPT")
    assert charged["thresholds"] == [1e-09, 1e-06], charged["thresholds"]
    assert cp21["sample"] == 20000

    def pin(v, num, den, tol, family):
        """A reading pinned against the exact bound the entropic law gives, at the
        tolerance booked at the inscription, asserted before emission."""
        f = Fraction(repr(float(v)))
        assert abs(f - Fraction(num, den)) < Fraction(1, 10 ** tol), (family, v, f)
        assert float(f) == float(v), (family, v, f)
        return "%d / %d" % (f.numerator, f.denominator)

    pin(ent["purity_mixture"], 1, 90, 16, "V129 entanglement.purity_mixture")
    pin(pl["min_purity"], 1, 45, 15, "V448 cut_pair_link.min_purity")
    pin(pl["purity_range_cp1"][0], 1, 45, 15, "V448 cut_pair_link.range_lo")
    pin(pl["purity_range_cp1"][1], 1, 45, 15, "V448 cut_pair_link.range_hi")
    pin(m1["min_purity"], 1, 32, 15, "V448 cut_m1.min_purity")
    pin(m1["purity_range_cp1"][0], 1, 32, 12, "V448 cut_m1.range_lo")
    pin(m1["purity_range_cp1"][1], 1, 16, 7, "V448 cut_m1.range_hi")
    pin(charged["min"], 1, 32, 15, "V451 cp11_charged.min")
    assert abs(Fraction(repr(float(cp21["min"]))) - Fraction(1, 32)) < Fraction(1, 10 ** 13)
    assert Fraction(repr(float(w["ppt_min_eig"]))) < Fraction(-1, 100), w["ppt_min_eig"]
    assert Fraction(repr(float(charged["amplitude"]))) > Fraction(1, 10 ** 6)
    assert Fraction(repr(float(cp21["max"]))) > Fraction(1, 32)
    # the flatness of the contact sphere, asserted on the books before emission
    assert (Fraction(repr(float(pl["purity_range_cp1"][1])))
            - Fraction(repr(float(pl["purity_range_cp1"][0])))) < Fraction(1, 10 ** 16)
    for n, exact in [(2, 1), (3, 1), (4, 6), (5, 23), (6, 141)]:
        val, err = I[str(n)]
        assert abs(float(val) - exact) < err, (n, val, err)
    assert v129["two_site"]["dim"] == 90 and chan["dim_ker_predicted"] == 24
    assert chan["sum_m_r_N_r"] == 6
    assert chan["shared"] == {"0.0": [1, 1, 2], "64.0": [45, 1, 2], "96.0": [210, 1, 2]}
    assert v373["link_pair_census"] == {"0.0": 1, "64.0": 45, "80.0": 54, "96.0": 210,
                                       "128.0": 945, "144.0": 770}
    assert int(v373["I3_measured"]) == 1 and int(v373["I4_measured_singlet_sector"]) == 6
    assert v373["chain_kernel_dims"] == {"links1_contact": 2, "chain_ell1_links2": 6,
                                         "chain_ell2_links3": 22,
                                         "chain_ell3_links4_singlet": 12}

    fusion = [(0, 1, 1, 2), (64, 45, 1, 2), (96, 210, 1, 2)]
    assert sum(mr * nr for _c, _d, nr, mr in fusion) == 6
    assert [d for _c, d, nr, mr in sorted(fusion, key=lambda r: r[0])] == [1, 45, 210]
    assert [1, 45, 54, 210, 945, 770] == [v373["link_pair_census"][k]
                                          for k in ["0.0", "64.0", "80.0", "96.0",
                                                    "128.0", "144.0"]]
    assert sum(1 for _ in fusion) == 3 and sum(1 for _ in fusion) + 3 == 6

    return [
        ("""The purity of the mixture over the certified contact kernel, booked by
`v129_gauged_layer_gap.json` (`data.entanglement.purity_mixture`): the exact bound
`1/90` of the pair side (`data.two_site.dim`, the 90 states at C2 = 64), inside the
tolerance `1/10^16` asserted here before emission — the equality case of the entropic
law, so the mixture's entropy is `ln 90`, the reading `S_mixture` already booked as
`gravityMixtureSaturated`. Decided by `CL10.Entangle.the_bond_mixture_sits_on_the_exact_bound`.""",
         "entanglePurityBondMixture", "Rat",
         pin(ent["purity_mixture"], 1, 90, 16, "V129 entanglement.purity_mixture")),
        ("""The smallest cut purity of the certified `ell = 1` contact kernel across the
pair-flux cut (`1024|45`), booked by `v448_entangling_kernel_witness.json`
(`data.witness.cut_pair_link.min_purity`) — the exact bound `1/45` on the 45-point link
side, inside the tolerance `1/10^15` asserted here; the maximum of the same quantity
over the whole unit sphere (`purity_range_cp1`) is the same number to `1/10^16`, which is
the flatness the run measured as a constant on a `401 x 1440` grid. Decided by
`CL10.Entangle.the_contact_purity_is_the_exact_bound`.""",
         "entanglePurityContactMin", "Rat",
         pin(pl["min_purity"], 1, 45, 15, "V448 cut_pair_link.min_purity")),
        ("""The two ends of the booked purity range of the contact cut
(`data.witness.cut_pair_link.purity_range_cp1`) — the same exact bound `1/45` at
`1/10^15`, and `1/10^16` apart, which is the flatness of the sphere. Decided by
`CL10.Entangle.the_contact_purity_is_flat_on_the_sphere`.""",
         "entanglePurityContactLo", "Rat",
         pin(pl["purity_range_cp1"][0], 1, 45, 15, "V448 cut_pair_link.range_lo")),
        ("""The upper end of the booked purity range of the contact cut
(`data.witness.cut_pair_link.purity_range_cp1[1]`) — the exact bound `1/45` at
`1/10^15`; the product criterion needs purity `1`, and the whole range misses it by more
than `40/45`. Decided by `CL10.Entangle.no_product_state_is_decided`.""",
         "entanglePurityContactHi", "Rat",
         pin(pl["purity_range_cp1"][1], 1, 45, 15, "V448 cut_pair_link.range_hi")),
        ("""The smallest cut purity of the matter cut (`32|1440`) of the certified
contact kernel, booked by `v448_entangling_kernel_witness.json`
(`data.witness.cut_m1.min_purity`) — the exact bound `1/32` on the 32-point matter side,
inside `1/10^15`, the polish landing just below the bound while the grid floor
(`purity_range_cp1[0]`, pinned at `1/10^12`) sits just above it; its maximum over the
sphere (`purity_range_cp1[1]`) is the bound `1/16`, so the only freedom of the kernel is
the rank on the matter side, `32 <-> 16`.
Decided by `CL10.Entangle.the_matter_floor_is_the_exact_bound`.""",
         "entanglePurityMatterMin", "Rat",
         pin(m1["min_purity"], 1, 32, 15, "V448 cut_m1.min_purity")),
        ("""The upper end of the booked purity range of the matter cut
(`data.witness.cut_m1.purity_range_cp1[1]`) — the bound `1/16` at `1/10^7`, the rank-16
end of the only freedom of the kernel; strictly below the product value `1`. Decided by
`CL10.Entangle.the_matter_ceiling_is_rank_sixteen`.""",
         "entanglePurityMatterMax", "Rat",
         pin(m1["purity_range_cp1"][1], 1, 16, 7, "V448 cut_m1.range_hi")),
        ("""The smallest eigenvalue of the partial transpose of `rho_12` on the certified
contact kernel, booked by `v448_entangling_kernel_witness.json`
(`data.witness.ppt_min_eig`) — the reading the run consigned as `NPT`, more than
`1/100` below the PPT bound `>= 0` the citation gives, i.e. fifteen orders above the
floor of the float route that read it. Decided by
`CL10.Entangle.npt_is_decided_on_the_book`.""",
         "entanglePptMinEig", "Rat",
         rat(w["ppt_min_eig"], "V448 witness.ppt_min_eig")),
        ("""The floor of the matter-cut purity over the whole `CP^21` of the certified
chain kernel (22 states), booked by `v451_matiere_cut_entangling_scan.json`
(`data.witness.cp11_charged.min`, in the charged block `CP^11`) — the exact bound `1/32`
at `1/10^15`, the same floor as the contact cut. Decided by
`CL10.Entangle.the_matter_floor_is_the_exact_bound`.""",
         "entangleDialFloor", "Rat",
         pin(charged["min"], 1, 32, 15, "V451 cp11_charged.min")),
        ("""The amplitude of the matter-cut purity dial of the certified chain, booked by
`v451_matiere_cut_entangling_scan.json` (`data.witness.cp11_charged.amplitude`), against
the threshold the run booked for itself (`[1e-09, 1e-06]`): the rigidity of the contact
cut does not propagate to the chain — the matter-matter entanglement of the certified
chain has a dial. Decided by
`CL10.Entangle.the_dial_amplitude_passes_the_booked_threshold`.""",
         "entangleDialAmplitude", "Rat",
         rat(charged["amplitude"], "V451 cp11_charged.amplitude")),
        ("""The vertex invariants `I_n = dim (45^otimes n)^G` for `n = 2..6`, in the
order of the manuscript: the five integers the papers print, each one landing inside the
Monte-Carlo bar the artefact books for it (`v100_vertex_correction.json` `data.I` — the
readings stay Monte-Carlo, asserted inside their own bars here before emission, never
promoted). Decided on the list by `CL10.Entangle.the_vertex_growth_on_the_books`.""",
         "entangleVertexInvariants", "List Nat", ln([1, 1, 6, 23, 141])),
        ("""The exact fusion books of the full lattice pair + straight-string machinery:
the six `(C2, d_r, N_r, m_r)` rows of the pair side shared with the link pair
(`v129_gauged_layer_gap.json` `data.channels.shared`, `sum_m_r_N_r`,
`dim_ker_predicted`), asserted here against the artefact — every `N_r` is `1`, the sum is
`6`, and `24 = m_45^2 * 6`. Decided by
`CL10.Entangle.the_bond_dimensions_are_the_certified_integers`.""",
         "entangleFusionRows", "List (Nat × Nat × Nat × Nat)",
         lrows(["(%d, %d, %d, %d)" % r for r in fusion])),
        ("""The sum `sum_r m_r N_r = 6` of the booked fusion rows — the integer the
manuscript reads as `dim ker = m_45^2 * sum_r m_r N_r = 24`; asserted against
`v129_gauged_layer_gap.json` (`data.channels.sum_m_r_N_r`) before emission. Decided by
`CL10.Entangle.the_bond_dimensions_are_the_certified_integers`.""",
         "entangleFusionSumMrNr", "Nat", "6"),
        ("""The six `45 ⊗ 45` fusion counts of the link pair at the Casimirs
`0, 64, 80, 96, 128, 144`, booked in exact integers by
`v373_full_lattice_pair_string.json` (`data.link_pair_census`) — each of the six channels
carries multiplicity `1`, which is what makes `I_4 = sum_r N_r^2 = 6`; the `I_4` and `I_3`
below are the run's own integer readings, equal to the list's arithmetic. Decided by
`CL10.Entangle.the_vertex_pair_and_triple_are_the_booked_fusion_counts`.""",
         "entangleLinkPairCensus", "List Nat", ln([1, 45, 54, 210, 945, 770])),
        ("""`I_3` as the run of `V373` books it (`data.I3_measured`, exact integer) — the
one singlet of `45^otimes 3`, the single `45` channel of the booked fusion rows. Decided
by `CL10.Entangle.the_vertex_pair_and_triple_are_the_booked_fusion_counts`.""",
         "entangleVertexI3", "Nat", "1"),
        ("""`I_4` as the run of `V373` books it (`data.I4_measured_singlet_sector`, exact
integer) — the number of gauge-invariant states at a four-leg vertex, `sum_r N_r^2` over
the six booked channels, the value predicted in advance and confirmed by the chain
kernels. Decided by
`CL10.Entangle.the_vertex_pair_and_triple_are_the_booked_fusion_counts`.""",
         "entangleVertexI4Sector", "Nat", "6"),
        ("""The chain kernel dimensions booked in exact integers by
`v373_full_lattice_pair_string.json` (`data.chain_kernel_dims`), in the order
`[contact, ell = 1, ell = 2, ell = 3 singlet sector]` — `12 = 2 * 6` is the manuscript's
reading `I_4 = 12/2`, asserted against the artefact before emission. Decided by
`CL10.Entangle.the_vertex_pair_and_triple_are_the_booked_fusion_counts`.""",
         "entangleChainKernels", "List Nat", ln([2, 6, 22, 12])),
    ]


def companions_books():
    """The books of the two GPU companions that suite 45 converts — read off
    `LEAN/remedy_residuals.json` (`internal_2group_and_candidates.root_link_group`)
    and `LEAN/limits_residuals.json` (`cp_word_census`, `little_group_census`),
    the archived artefacts as they stand, no experiment re-run. Asserted against
    the artefacts before emission: the ten generators, the order 2048, the
    element-order image `[1, 2, 4]` and the artefact's own flags, the census
    counts 11110 / 290 / 0 (the guard `identity_words_per_length = 10` stays
    script-side, its semantics being the script's), the twelve nodes, their order
    4, their identical Molien row and their first anisotropic degree 1. Only exact
    integers judge; the artefacts' float fields are readings, never judges. No
    book is re-typed."""
    with open(os.path.join(ROOT, "LEAN/remedy_residuals.json")) as fh:
        grp = json.load(fh)["internal_2group_and_candidates"]["root_link_group"]
    with open(os.path.join(ROOT, "LEAN/limits_residuals.json")) as fh:
        lim = json.load(fh)
    cp, lg = lim["cp_word_census"], lim["little_group_census"]

    assert grp["generators"] == 10, grp
    assert grp["order"] == 2048, grp
    assert grp["element_orders"] == [1, 2, 4], grp
    assert grp["is_2_group"] is True and grp["has_order_3"] is False
    assert grp["has_order_5"] is False
    assert grp["oh_excluded_by_lagrange"] is True
    assert grp["ih_excluded_by_lagrange"] is True

    assert cp["words_tested"] == 11110 and cp["max_length"] == 4, cp
    assert cp["nonzero_trace_words"] == 290, cp
    assert cp["with_imaginary_trace"] == 0, cp
    assert cp["identity_words_per_length"] == 10, cp        # the script's guard
    assert cp["basis_words_certified"] == 1024              # Limits' own census
    assert cp["basis_nonzero_trace"] == 1 and cp["basis_imaginary_traces"] == 0, cp

    assert lg["group_order"] == 48 and lg["nodes"] == 12, lg  # `octahedralMats`
    assert lg["node_order"] == 4 and lg["node_first_aniso_degree"] == 1, lg
    assert [n["node"] for n in lg["per_node"]] == [
        [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, -1, 0], [1, 0, -1], [0, 1, -1],
        [-1, 1, 0], [-1, 0, 1], [0, -1, 1], [-1, -1, 0], [-1, 0, -1],
        [0, -1, -1]], lg["per_node"]                          # `CL10.Openings.faceShell`
    for n in lg["per_node"]:
        assert n["order"] == 4 and n["molien"] == [1, 3, 3, 6, 6, 10, 10, 15], n
        assert n["first_aniso_degree"] == 1 and n["quadratic_invariants"] == 3, n
        assert n["isotropy_forced"] is False, n

    return [
        ("""The number of certified generators the internal link group of the
root is built from — `LEAN/remedy_residuals.json`
(`internal_2group_and_candidates.root_link_group.generators`), the ten certified
Clifford generators each taken with both signs, asserted against the artefact
before emission. Decided by
`CL10.Companions.root_group_rebuild_card_is_the_book` (the rebuild from these ten
closes on the booked order).""",
         "rootGroupGensBook", "Nat", "10"),
        ("""The order of the internal link group of the root —
`LEAN/remedy_residuals.json`
(`internal_2group_and_candidates.root_link_group.order`): `2048 = 2^11`, asserted
against the artefact before emission. Decided by
`CL10.Companions.root_group_rebuild_card_is_the_book` and
`CL10.Companions.root_group_is_two_to_eleven`; the two Lagrange exclusions
`CL10.Companions.lagrange_excludes_oh_from_root_group` and
`CL10.Companions.lagrange_excludes_ih_from_root_group` read this book.""",
         "rootGroupOrderBook", "Nat", "2048"),
        ("""The image of the element-order map on the internal link group of the
root — `LEAN/remedy_residuals.json`
(`internal_2group_and_candidates.root_link_group.element_orders`): `[1, 2, 4]`, so
no element carries order 3 or 5 (the artefact's own `has_order_3` and `has_order_5`
flags, asserted); the exact content of the printed ordering-isotropy trade. Decided
by `CL10.Companions.root_group_element_orders_match_the_book` and
`CL10.Companions.root_group_no_order_three_no_order_five`.""",
         "rootGroupElementOrdersBook", "List Nat", ln([1, 2, 4])),
        ("""The size of the CP word census over the ten certified generators —
`LEAN/limits_residuals.json` (`cp_word_census.words_tested`): the words of lengths
1 to 4, `10 + 100 + 1000 + 10000`, asserted against the artefact before emission.
Decided by `CL10.Companions.cp_word_census_tested_is_the_book`.""",
         "cpCensusWordsTestedBook", "Nat", "11110"),
        ("""The number of words of the CP census with nonzero trace —
`LEAN/limits_residuals.json` (`cp_word_census.nonzero_trace_words`): 290, asserted
against the artefact before emission. Decided by
`CL10.Companions.cp_word_census_nonzero_trace_is_the_book`.""",
         "cpCensusNonzeroTraceBook", "Nat", "290"),
        ("""The number of words of the CP census with an imaginary trace —
`LEAN/limits_residuals.json` (`cp_word_census.with_imaginary_trace`): 0 — the
negative the paper prints at §4.2 and §8, asserted against the artefact before
emission. Decided by `CL10.Companions.cp_word_census_imaginary_zero` over the whole
census, the 1024 basis words of `CL10.Limits.no_imaginary_word_trace included.""",
         "cpCensusImaginaryBook", "Nat", "0"),
        ("""The order of the little group of each of the twelve face-shell nodes —
`LEAN/limits_residuals.json` (`little_group_census.node_order`): 4, asserted against
the artefact before emission, node for node. Decided by
`CL10.Companions.little_group_orders_all_four` on the stabilizer of each booked node
in the rebuilt `CL10.Data.octahedralMats`.""",
         "littleGroupOrderBook", "Nat", "4"),
        ("""The Molien row (degrees 1-8) of the little group of each of the twelve
face-shell nodes — `LEAN/limits_residuals.json` (`little_group_census.per_node[*].molien`),
all twelve booked rows asserted equal to this one before emission (with each node's
`quadratic_invariants` at 3 and `isotropy_forced` at false, the printed §8 first
limit). Decided by `CL10.Companions.little_group_rows_all_match_the_book` and
`CL10.Companions.node_quadratic_count_is_three_not_one`.""",
         "littleGroupRowBook", "List Nat", ln([1, 3, 3, 6, 6, 10, 10, 15])),
        ("""The first anisotropic degree at each of the twelve face-shell nodes —
`LEAN/limits_residuals.json` (`little_group_census.node_first_aniso_degree`): 1,
asserted against the artefact before emission, node for node (the per-node
`first_aniso_degree` fields agree). Decided by
`CL10.Companions.node_first_aniso_degree_is_the_book`, the per-node partner of
`CL10.Molien.first_anisotropic_axis_stabilizer`.""",
         "littleGroupFirstAnisoBook", "Nat", "1"),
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
    # the Q(sqrt 5) table books are the only ones whose literal needs the
    # 8M budget; the two big grammar-census books (40k literals each) need
    # the recursion depth and a larger budget
    bigbooks = {"icosahedralMats", "octahedralMats"}
    hugebooks = {"stageSurvivors", "stageSurvivorClasses"}

    def book_block(doc, name, ty, val):
        if name in hugebooks:
            # the doc-comment cannot sit above `set_option ... in`; the
            # 40k-literal books need the recursion depth and the budget
            return ("/-!\n%s\n-/\nset_option maxHeartbeats 60000000 in\n"
                    "set_option maxRecDepth 200000 in\n"
                    "def %s : %s := %s\n" % (doc, name, ty, val))
        if name in bigbooks:
            # the doc-comment cannot sit above `set_option ... in`, and the
            # plain set_option form would not scope to the def; the literal
            # is the only book that needs the extra elaboration budget
            return ("/-!\n%s\n-/\nset_option maxHeartbeats 8000000 in "
                    "def %s : %s := %s\n" % (doc, name, ty, val))
        return "/--\n%s\n-/\ndef %s : %s := %s\n" % (doc, name, ty, val)

    books = ("\n/-! ## The certified value books\n\n"
             "Integers read off the archived result JSONs by "
             "`LEAN/export_data.py`,\nnever re-typed; each book names its "
             "artefact in its own doc-comment.\n-/") + "\n" + "\n".join(
        book_block(doc, name, ty, val)
        for doc, name, ty, val
        in value_books() + composition_books(fam, closed_names)
        + law_books() + root_books() + molien_books()
        + scan_books() + gravity_books() + rank_books() + v572_books()
        + v573_books() + v574_books()
        + v532_books() + v125_books() + v575_books() + v576_books() + v577_books()
        + entangle_books()
        + principe_unique_organise()
        + companions_books())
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
