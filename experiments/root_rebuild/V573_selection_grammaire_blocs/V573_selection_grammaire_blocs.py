#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V573 - selection-grammaire-blocs (programme relecture ; 158e
experience ; booking 2026-12-03, ordre auteur « plan approuve : teste la
selection par la grammaire exhaustive des etages et consigne le contenu
helicite-2 face aux canaux » ; reservations
review/pre_registrations_root.md, V573 ; machinerie flottante de V556
et factory exacte de V572 recopiees).

`closure_not_selecting` (CL10/Step.lean) dit qu'aucun principe formalise
ne choisit l'horloge canonique parmi les 79 fermetures ; V572 a reduit
l'input a « quelle famille » sans jamais demander si UN REASSEMBLEMENT
STRUCTURE du clock certifie s'en echappe ou en ajoute. Grammaire figee
a l'inscription (convention `etape_b` de V556, blocs `b*5..b*5+4`) :

G_perm  les 9! = 362 880 reassemblages des 9 etages consecutifs (les
        blocs restent entiers, l'ordre des blocs est permute), ranges
        nommees `perm_<permutation>` ;
G_revers les 2^9 = 512 sous-ensembles de blocs renverses en place,
        ranges nommees `rev_<bit9>` ; le masque 0 EST le canonique
        (deduplique a la sortie).

CRIBLE FLOTTANT (ne juge rien de final) : code de V556 recopie
(cos/sin, g = pi/4, err8 = max|U^8 - I|), backend cupy si disponible,
numpy sinon, batchs de 4096 ranges, produits batchs a droite pas a pas ;
candidate si err8 < 1e-8 (generous : l'erreur flottante croit jusqu'a
~1e-6 avant que le chemin exact la tue). JUGEMENT : re-certification
entiere `Q^8 = 2^180 • I` entree par entree (entiers de Gauss, factory
de V572) ; les 512 ranges G_revers jugees direct en exact, sans flottant.
Chaque survivante exacte : vecteur booke (Tr Q^1..Tr Q^7) et lookup des
six livres de V570 (`BOOKS_ANCRE`) par la table `traceOfCounts` de
Robust.lean ; appartenance a la classe des 53 (`structured`).

Statuts bookes : GRAMMAIRE-BLOCS-SELECTION-53 (toutes les survivantes
exactes sont dans les 53) ; GRAMMAIRE-BLOCS-{k}-CLASSES (survivantes
hors des 53, k >= 1 livres distinctes non canoniques — structure de
classes bookee) ; GRAMMAIRE-BLOCS-HORS-LIVRES (une survivante sans
livre connue — l'experience consigne des verites, pas des souhaits).
Rouge T0-GARDE-ECHEC si le trio T0 echoue.
E_false bookees (attendu FAUX) : (1) une survivante ne correspond a
aucune des six livres bookees ; (2) les 9 ranges recouvreuses attendues
(identite + rotations par blocs de 5 en 5) ne sont pas toutes
survivantes exactes ; (3) aucune inversion de masque hors identite ne
survit ; (4) le jugement exact contredit le crible flottant sur les 18
ranges recouvreuses (les 9 identites/rotations + les 9 etapes seules,
toutes jugees ET par le flottant V556 ET par l'exact).
"""
import itertools
import json
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V573_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

sys.path.insert(0, ROOT)
from cl10 import clifford, engine as E  # noqa: E402

N = 32
SEUIL_CIBLE = 1e-8          # crible flottant, candidat seulement
BATCH = 4096 if not SMOKE else 64
SWAP_POS = [8, 16, 23, 29, 34, 38, 41]  # Orders.adjacentCommutingIndices
BOOKS_ANCRE = {
    "B_A": [0, 10, 0, 6, 0, 6, 0, 10],
    "B_B": [4, 4, 4, 4, 4, 4, 4, 4],
    "B_C": [4, 3, 4, 5, 4, 5, 4, 3],
    "B_D": [8, 0, 8, 0, 8, 0, 8, 0],
    "B_E": [0, 8, 0, 8, 0, 8, 0, 8],
    "B_F": [4, 2, 4, 6, 4, 6, 4, 2],
}
COSTABLE = {0: (1, 0), 1: (0, 1), 2: (0, 0), 3: (0, -1),
            4: (-1, 0), 5: (0, -1), 6: (0, 0), 7: (0, 1)}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V573_selection_grammaire_blocs", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v573_selection_grammaire_blocs%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


# ---------------------------------------------------------------------------
# Machinerie flottante de V556 recopiee (l.79-115) — codes identiques,
# backend numpy ici (cupy seulement pour le grand crible batche).
# ---------------------------------------------------------------------------

I32 = np.eye(32, dtype=np.complex128)


def U_ordered(planes, order, g):
    """Machinerie V131/V556 recopiee : prod (cos g I - i sin g T)."""
    U = I32.copy()
    c, s = math.cos(g), math.sin(g)
    for k in order:
        T = planes[k]
        U = U @ (c * I32 - 1j * s * T)
    return U


def family():
    """Famille figee de V556 (299 ordres), recopiee a l'identique."""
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


# ---------------------------------------------------------------------------
# Arithmetique exacte : matrices 32x32 d'entiers de Gauss, entries (re, im).
# Recopiee de V572 (meme convention que GiTab/qMul de CL10/Basic.lean).
# ---------------------------------------------------------------------------

def eye():
    return [[(1 if i == j else 0, 0) for j in range(N)] for i in range(N)]


def cmul(A, B):
    """Produit de Gauss exact ; A dense, B transposee pour la locality."""
    Bt = list(zip(*B))
    out = []
    for i in range(N):
        rowA = A[i]
        nzA = [(k, re_, im_) for k, (re_, im_) in enumerate(rowA)
               if re_ or im_]
        row = []
        for j in range(N):
            col = Bt[j]
            sr = si = 0
            for k, re_, im_ in nzA:
                cre, cim = col[k]
                if cre or cim:
                    sr += re_ * cre - im_ * cim
                    si += re_ * cim + im_ * cre
            row.append((sr, si))
        out.append(row)
    return out


def cadd_id(A, sign):
    """I + sign • A (A entrees 0/±1/±i) — factor building."""
    return [[(A[i][j][0] + (sign if i == j else 0), A[i][j][1])
             for j in range(N)] for i in range(N)]


def gtrace(A):
    sr = si = 0
    for i in range(N):
        sr += A[i][i][0]
        si += A[i][i][1]
    return (sr, si)


def scalar_is(A, n):
    """A == n • I entree par entree."""
    for i in range(N):
        for j in range(N):
            want = (n, 0) if i == j else (0, 0)
            if A[i][j] != want:
                return False
    return True


def exact_gens():
    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    out = []
    for a in range(10):
        for b in range(a + 1, 10):
            G = gens[a] @ gens[b]
            tab = [[(int(round(G[i][j].real)), int(round(G[i][j].imag)))
                    for j in range(N)] for i in range(N)]
            for i in range(N):
                nz = [(r, m) for j, (r, m) in enumerate(tab[i]) if r or m]
                assert len(nz) == 1 and (abs(nz[0][0]) + abs(nz[0][1])) == 1, \
                    "generateur non monomial exact"
            out.append(tab)
    return out  # 45 tables, index = position lex (a, b)


def build_orders():
    """pairs45 parse de LEAN/CL10/Data.lean (la source que Lean decide)."""
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"def pairs45 : List Nat := \[([0-9, ]+)\]", src)
    pairs45 = [int(x) for x in m.group(1).split(",")]
    assert len(pairs45) == 45, "Data.lean mal parse"
    return pairs45


def structured_rows(pairs45):
    """L'ensemble structured de Robust.lean, en codes (liste de ranges)."""
    rows = [pairs45]
    for k in range(1, 45):
        rows.append(pairs45[k:] + pairs45[:k])
    rows.append(pairs45[::-1])
    for i in SWAP_POS:
        o = list(pairs45)
        o[i], o[i + 1] = o[i + 1], o[i]
        rows.append(o)
    return rows


def row_powers(Q):
    """Q^2..Q^7 avec partage (qMul de Step.lean)."""
    p = {1: Q}
    p[2] = cmul(Q, Q)
    p[3] = cmul(p[2], Q)
    p[4] = cmul(p[2], p[2])
    p[5] = cmul(p[4], Q)
    p[6] = cmul(p[4], p[2])
    p[7] = cmul(p[4], p[3])
    return p


def trace_of_counts(c, k):
    """traceOfCounts de Robust.lean, exact."""
    a = b = 0
    for m in range(8):
        t = COSTABLE[(m * k) % 8]
        a += c[m] * t[0]
        b += c[m] * t[1]
    if k % 2 == 0:
        return a * 2 ** (45 * k // 2) if b == 0 else 0
    return b * 2 ** ((45 * k - 1) // 2) if a == 0 else 0


BOOK_TRACES = {name: [trace_of_counts(c, k) for k in range(1, 8)]
               for name, c in BOOKS_ANCRE.items()}


def book_lookup(psums, imzero):
    """Le livre booke porte par le vecteur exact (Tr Q^1..Tr Q^7)."""
    if not imzero:
        return None
    hits = [name for name, tr in BOOK_TRACES.items() if tr == list(psums)]
    return hits[0] if len(hits) == 1 else None


# ---------------------------------------------------------------------------
# Chemin exact rapide : tables d'action des facteurs monomiaux.
# (I + G) • : out[j] = v[j] + u_j • v[c_j] — G monomiale par colonnes.
# ---------------------------------------------------------------------------

def factor_actions(G):
    acts = {}
    for j in range(N):
        nz = [i for i in range(N) if G[i][j][0] or G[i][j][1]]
        assert len(nz) == 1, "generateur non monomial par colonnes"
        i = nz[0]
        acts[j] = (i, G[i][j])
    return acts


def dense_from_rows(rows):
    return [[rows[i].get(j, (0, 0)) for j in range(N)] for i in range(N)]


def qprod_sparse(order, FACT):
    """Produit exact Q = F_{o0} ... F_{o44} en rows-dicts (rapide), rendu
    dense pour la factory de V572."""
    rows = [{i: (1, 0)} for i in range(N)]
    for f in order:
        acts = FACT[f]
        new = []
        for row in rows:
            d = {}
            for j, (c_j, (ur, ui)) in acts.items():
                v = row.get(j, (0, 0))
                g = row.get(c_j, (0, 0))
                re_ = v[0] + g[0] * ur - g[1] * ui
                im_ = v[1] + g[0] * ui + g[1] * ur
                if re_ or im_:
                    d[j] = (re_, im_)
            new.append(d)
        rows = new
    return dense_from_rows(rows)


def densify(A):
    return [[tuple(x) for x in row] for row in A]


def psum_vector(pows):
    tr = [gtrace(pows[k]) for k in range(1, 8)]
    return [t[0] for t in tr], all(t[1] == 0 for t in tr)


# ---------------------------------------------------------------------------
# Crible flottant batche (cupy si dispo, numpy sinon) — ne juge rien.
# ---------------------------------------------------------------------------

def screen_backend():
    try:
        import cupy as cp
        # la carte avec le plus de memoire libre (V570/engine, choeur du
        # meme geste) ; CUDA_VISIBLE_DEVICES explicite gagne
        if not os.environ.get("CUDA_VISIBLE_DEVICES"):
            best, best_free = None, -1
            for i in range(cp.cuda.runtime.getDeviceCount()):
                try:
                    free = int(cp.cuda.Device(i).mem_info[0])
                except Exception:  # noqa: BLE001
                    continue
                if free > best_free:
                    best, best_free = i, free
            if best is not None:
                cp.cuda.Device(best).use()
        cp.eye(32, dtype=cp.complex128) @ cp.eye(32, dtype=cp.complex128)
        return cp, "cupy"
    except Exception:  # noqa: BLE001
        return np, "numpy"


def screen_batch(xp, rows_idx, MF, c, s):
    """rows_idx : (B,45) indices de facteurs ; A batche, produits a droite
    pas a pas ; puis A^2, A^4, A^8 et err8 = max|A^8 - I| par range
    (code de V556 vectorise)."""
    I32x = xp.asarray(I32)
    A = xp.repeat(I32x[None], rows_idx.shape[0], axis=0)
    for t in range(45):
        M = MF[rows_idx[:, t]]
        A = xp.matmul(A, M)
    A2 = xp.matmul(A, A)
    A4 = xp.matmul(A2, A2)
    A8 = xp.matmul(A4, A4)
    return xp.max(xp.abs(A8 - I32x[None]), axis=(1, 2))


def main():
    pairs45 = build_orders()
    G = exact_gens()
    FACT = [factor_actions(g) for g in G]     # actions des facteurs I + G

    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    planes = [1j * (gens[a] @ gens[b])
              for a in range(10) for b in range(a + 1, 10)]

    # ---- T0a : ancre V556 rejouee au code de V556 (numpy) ----
    v556 = json.load(open(os.path.join(
        ROOT, "experiments", "root_rebuild", "V556_census_ordres",
        "results", "v556_census_ordres.json")))
    an_err8 = v556["data"]["census"]["err8_canonique"]
    an_ferm = v556["data"]["census"]["fermetures_pi4"]
    err8_can = float(np.abs(np.linalg.matrix_power(
        U_ordered(planes, list(range(45)), math.pi / 4), 8) - I32).max())
    ok_t0a = abs(err8_can - an_err8) <= 1e-3 * an_err8
    chk("T0a : le flottant du canonique reproduit l'ancre V556 (%.15e, "
        "attendu %.15e, +/-1e-3 relatif) ? %s"
        % (err8_can, an_err8, "VRAI" if ok_t0a else "FAUX"), ok_t0a)

    # ---- T0b : rejeu des 299 ranges de la famille figee (V556) ----
    fam = dict(family())
    ferm_rejoue = set()
    for name, order in fam.items():
        e8 = float(np.abs(np.linalg.matrix_power(
            U_ordered(planes, order, math.pi / 4), 8) - I32).max())
        if e8 < 1e-9:
            ferm_rejoue.add(name)
    ok_t0b = ferm_rejoue == set(an_ferm) and len(ferm_rejoue) == 79
    chk("T0b : rejeu des 299 ranges au code de V556 — 79 fermetures, aux "
        "noms pres de l'artefact (%d rejouees) ? %s"
        % (len(ferm_rejoue), "VRAI" if ok_t0b else "FAUX"), ok_t0b)
    data["t299_rejoue_fermetures"] = len(ferm_rejoue)

    # ---- T0c : ancres V572 lues de l'artefact ----
    v572 = json.load(open(os.path.join(
        ROOT, "experiments", "root_rebuild", "V572_orthogonale_conjugaison",
        "results", "v572_orthogonale_conjugaison.json")))
    ok_t0c = (v572["status"] == "ORDRE-53-UN-OPERATEUR-CONJUGUE"
              and v572["pass"] is True
              and v572["data"]["e6_min_norm"] == 33554432)
    chk("T0c : ancres V572 lues (statut ORDRE-53-UN-OPERATEUR-CONJUGUE, "
        "pass, e6_min_norm 33554432) ? %s"
        % ("VRAI" if ok_t0c else "FAUX"), ok_t0c)

    if not (ok_t0a and ok_t0b and ok_t0c):
        log("trio T0 rouge — pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- grammairies ----
    st53_codes = set(tuple(r) for r in structured_rows(pairs45))
    if SMOKE:
        perms = list(itertools.islice(itertools.permutations(range(9)), 8))
        masks = [0, 1, 4]
    else:
        perms = list(itertools.permutations(range(9)))
        masks = list(range(512))
    perm_rows = []   # (nom, positions 0..44)
    for p in perms:
        nom = ("perm_identity" if p == tuple(range(9))
               else "perm_" + "".join(str(x) for x in p))
        order = [5 * b + i for b in p for i in range(5)]
        perm_rows.append((nom, order))
    rev_rows = []
    for m in masks:
        nom = "rev_%s" % bin(m)[2:].zfill(9)
        order = []
        for b in range(9):
            blk = list(range(b * 5, b * 5 + 5))
            if m >> b & 1:
                blk = blk[::-1]
            order += blk
        rev_rows.append((nom, order))
    data["n_perm_rows"] = len(perm_rows)
    data["n_revers_rows_run"] = len(rev_rows)

    # noms gelés V556 pour les ranges recouvreuses (18)
    frozen = {}
    for b in range(9):
        order = list(range(45))
        blk = order[b * 5:(b + 1) * 5]
        order[b * 5:(b + 1) * 5] = blk[::-1]
        frozen[tuple(order)] = "etape_%d" % b
    frozen[tuple(range(45))] = "canonique"
    for r in range(1, 45):
        frozen[tuple(int(x) for x in np.roll(np.arange(45), r))] = \
            "rotation_%d" % r

    # ---- crible flottant G_perm ----
    xp, backend = screen_backend()
    log("crible G_perm : %d ranges, backend %s, batch %d"
        % (len(perm_rows), backend, BATCH))
    c, s = math.cos(math.pi / 4), math.sin(math.pi / 4)
    MF_np = np.asarray([c * I32 - 1j * s * T for T in planes])
    MF = xp.asarray(MF_np)
    cands = {}           # nom -> (ordre, err8)
    for lo in range(0, len(perm_rows), BATCH):
        chunk = perm_rows[lo:lo + BATCH]
        idx = np.asarray([o for _, o in chunk], dtype=np.int64)
        errs_gpu = screen_batch(xp, xp.asarray(idx), MF, c, s)
        errs = (errs_gpu.get() if backend == "cupy"
                else np.asarray(errs_gpu))
        for (nom, order), e8 in zip(chunk, errs.tolist()):
            if float(e8) < SEUIL_CIBLE:
                cands[nom] = (order, float(e8))
        if (lo // BATCH) % 8 == 7:
            log("  crible %d/%d, %d candidates"
                % (min(lo + BATCH, len(perm_rows)), len(perm_rows),
                   len(cands)))
    data["n_perm_cribles"] = len(perm_rows)
    data["n_perm_candidates"] = len(cands)
    log("crible G_perm fini : %d candidates (backend %s)"
        % (len(cands), backend))

    # ---- jugement exact : candidates G_perm + les 512 G_revers ----
    exact_verdict = {}    # nom -> ordre (Q^8 == 2^180 I)
    rows_done = 0
    t_exact = time.time()
    judged = ([(nom, order) for nom, (order, _e8) in sorted(cands.items())]
              + list(rev_rows))
    for nom, order in judged:
        Q = qprod_sparse(order, FACT)
        Q2 = cmul(Q, Q)
        Q4 = cmul(Q2, Q2)
        Q8 = cmul(Q4, Q4)
        if scalar_is(Q8, 2 ** 180):
            exact_verdict[nom] = order
        rows_done += 1
        if rows_done % 10000 == 0:
            log("  exact %d ranges jugees, %d survivantes (%.0fs)"
                % (rows_done, len(exact_verdict),
                   time.time() - t_exact))
    log("jugement exact fini : %d survivantes sur %d ranges jugees"
        % (len(exact_verdict), rows_done))

    n_perm_surv = sum(1 for n in exact_verdict if n.startswith("perm_"))
    n_revers_surv = sum(1 for n in exact_verdict if n.startswith("rev_"))
    data["n_perm_survivants"] = n_perm_surv
    data["n_revers_survivants"] = n_revers_surv

    # ---- T1 : accord exact/flottant sur les 18 ranges recouvreuses ----
    # identite = permutation triviale (nommee perm_identity) = rotation_0
    # gelée « canonique » ; rotations par blocs de 5 en 5 = rotation_5k ;
    # masques 1 bit = etape_b — les 18 ranges jugees ET par le flottant
    # (T0b) ET par l'exact.
    perm_pairs = []
    for s_ in range(9):
        p = tuple((s_ + i) % 9 for i in range(9))
        pn = "perm_identity" if s_ == 0 else "perm_" + "".join(
            str(x) for x in p)
        fn = "canonique" if s_ == 0 else "rotation_%d" % (5 * s_)
        perm_pairs.append((pn, fn))
    rev_pairs = [("rev_%s" % bin(1 << b)[2:].zfill(9), "etape_%d" % b)
                 for b in range(9)]
    overlap = []
    for pn, fn in perm_pairs + rev_pairs:
        ok = ((pn in exact_verdict) == (fn in ferm_rejoue))
        overlap.append((pn, fn, pn in exact_verdict, ok))
    ok_t1 = all(o[-1] for o in overlap)
    data["t1_recouvrement"] = [[o[0], o[1], o[2]] for o in overlap]
    chk("T1 : accord exact/flottant sur les %d ranges recouvreuses "
        "(identite, rotations par blocs, etapes seules) ? %s"
        % (len(overlap), "VRAI" if ok_t1 else "FAUX"), SMOKE or ok_t1)

    # ---- livraisons : psums + livres des survivantes ----
    survivors = {}
    for nom, order in exact_verdict.items():
        Q = qprod_sparse(order, FACT)
        pows = row_powers(Q)
        psums, imzero = psum_vector(pows)
        livre = book_lookup(psums, imzero)
        survivors[nom] = {"nom": nom, "ordre": order, "psums": psums,
                          "imzero": imzero, "livre": livre}

    # dedup a la sortie sur la liste d'ordres (le nom canonique est garde
    # au profit du nom gelé V572/V556 quand il existe)
    seen = {}
    for nom, row in survivors.items():
        key = tuple(row["ordre"])
        keep = frozen.get(key, nom) if key in frozen else nom
        if key not in seen:
            seen[key] = (keep, row)
        elif nom.startswith("perm_"):
            seen[key] = (keep, row)
    out_rows = sorted(seen.values(), key=lambda kr: kr[1]["ordre"][0])

    hors53 = []
    classes = {}
    for keep, row in out_rows:
        codes = tuple(pairs45[p] for p in row["ordre"])
        row["codes"] = list(codes)
        if codes not in st53_codes:
            hors53.append(keep)
        classes[row["livre"] or "HORS-LIVRES"] = \
            classes.get(row["livre"] or "HORS-LIVRES", 0) + 1

    data["survivants"] = [{"nom": k, "ordre": r["ordre"], "livre": r["livre"]}
                          for k, r in out_rows]
    data["survivants_psums"] = [[r["psums"], r["livre"], r["codes"], k]
                                for k, r in out_rows]
    data["hors_classe53"] = sorted(hors53)
    data["classes_livres_surv"] = classes

    # ---- T2, T3 ----
    ok_t2 = n_perm_surv >= (1 if SMOKE else 9)
    chk("T2 : n_perm_survivants >= %d (les %d rotations par blocs au moins)"
        % (1 if SMOKE else 9, 1 if SMOKE else 9), SMOKE or ok_t2)
    known = all(r["livre"] is not None for _k, r in out_rows)
    chk("T3 : toute survivante porte une livre des six livres bookees "
        "(%d survivantes, %d livres vues) ? %s"
        % (len(out_rows), len([k for k in classes if k != "HORS-LIVRES"]),
           "VRAI" if known else "FAUX"), known)

    # ---- E_false bookees (attendu FAUX) ----
    hors_livres = [k for k, r in out_rows if r["livre"] is None]
    chk("E_false(1) : une survivante ne correspond a aucune des six livres "
        "bookees ? %s (attendu FAUX)" % ("VRAI" if hors_livres else "FAUX"),
        SMOKE or not hors_livres)
    all_rots = all(pn in exact_verdict for pn, _fn in perm_pairs)
    chk("E_false(2) : les %d ranges recouvreuses attendues (identite + "
        "rotations par blocs) ne sont pas toutes survivantes exactes ? %s "
        "(attendu FAUX)" % (9, "VRAI" if not all_rots else "FAUX"),
        SMOKE or all_rots)
    other_revers = [n for n in exact_verdict
                    if n.startswith("rev_") and n != "rev_000000000"]
    chk("E_false(3) : aucune inversion de masque hors identite ne survit ? "
        "%s (attendu FAUX)" % ("VRAI" if not other_revers else "FAUX"),
        SMOKE or bool(other_revers))
    chk("E_false(4) : le jugement exact contredit le crible flottant sur "
        "les 18 ranges recouvreuses ? %s (attendu FAUX)"
        % ("VRAI" if not ok_t1 else "FAUX"), SMOKE or ok_t1)

    # ---- verdict ----
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif not known:
        status = "GRAMMAIRE-BLOCS-HORS-LIVRES"
    elif not hors53:
        status = "GRAMMAIRE-BLOCS-SELECTION-53"
    else:
        k = len([b for b in classes if b not in ("B_A", "HORS-LIVRES")])
        status = "GRAMMAIRE-BLOCS-%d-CLASSES" % k
    data["backend_crible"] = backend
    data["seuil_crible"] = SEUIL_CIBLE
    data["n_survivants_sortie"] = len(out_rows)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
