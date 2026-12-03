#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V572 - orthogonale-conjugaison-53 (programme relecture ; 157e
experience ; booking 2026-12-03, ordre auteur « trouve le theoreme qui
dit pourquoi l'ordre 53/79 canonique et finalise toute la gravite du
theoreme » ; reservations review/pre_registrations_root.md, V572 ;
machinerie exacte de Step.lean recopiee en Python).

Les 53 fermetures structurelles (Robust.lean : canonique, 44 rotations,
renversement, 7 swaps commutants) sont-elles UN SEUL operateur ? Tout
ici est en entiers de Gauss exacts (paires (re, im) Python, aucune
float ne juge) :

E1  les 7 swaps de paires commutantes donnent le MEME produit Q
    entree par entree ;
E2  P_k • Q(rot_k) = Q(canon) • P_k, P_k = produit prefixe des k
    premiers facteurs — les 44 rotations ;
E3  renversement : egalite a la transposee, sinon egalite du vecteur
    de sommes de puissances (lecture bookee) ;
E4  partition des 79 ranges fermees par (Tr Q^1..Tr Q^7) exact (la
    fermeture Q^8 = 2^180 I rejoue rend les sommes k >= 8 derivees :
    classification complete pour les ranges fermees) ;
E5  witness d'inversibilite P_k • M_k = 2^k • I (M_k = facteurs
    miroirs 1 - G_i a l'envers ; G_i^2 = -1) ;
E6  chaque range accidentelle differe du vecteur canonique a une
    premiere entree k_min <= 7, valeurs bookees (certificat) ;
E7  la classe canonique = exactement l'ensemble structured (53).

E2 + E5 donnent Q(rot_k) = P_k^{-1} Q(canon) P_k sur Q(i) : les 53
ecritures sont une seule ecriture de l'operateur, a conjugaison pres
par witnesses certifies.

Statuts bookes : ORDRE-53-UN-OPERATEUR-CONJUGUE (T0-T6 vertes) ;
ORDRE-53-CLASSES-{n} si T4 echoue ; INDISCERNABILITE-PARTIELLE si T6
echoue ; rouge MESURE-HORS-CADRE si T0/T1 echouent.
"""
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V572_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

sys.path.insert(0, ROOT)
from cl10 import clifford, engine as E  # noqa: E402

N = 32
SWAP_POS = [8, 16, 23, 29, 34, 38, 41]  # Orders.adjacentCommutingIndices


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V572_orthogonale_conjugaison", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v572_orthogonale_conjugaison%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


# ---------------------------------------------------------------------------
# Arithmetique exacte : matrices 32x32 d'entiers de Gauss, entries (re, im).
# Meme convention que GiTab/qMul de CL10/Basic.lean.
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


def cmir(A):
    """I - A — le facteur miroir (attention : cadd_id(A,-1) = A - I)."""
    return [[((1 if i == j else 0) - A[i][j][0], -A[i][j][1])
             for j in range(N)] for i in range(N)]


def transpose(A):
    return [list(row) for row in zip(*A)]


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


# ---------------------------------------------------------------------------
# Tables certifiees : facteurs G_{ab} = h_a h_b exacts (entiers de Gauss),
# dans l'ordre lex des paires (a, b), a < b — le code 10a+b de pairs45.
# ---------------------------------------------------------------------------

def exact_gens():
    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    out = []
    for a in range(10):
        for b in range(a + 1, 10):
            G = gens[a] @ gens[b]
            tab = [[(int(round(G[i][j].real)), int(round(G[i][j].imag)))
                    for j in range(N)] for i in range(N)]
            # monomiale, entrees dans {0, ±1, ±i} : controle
            for i in range(N):
                nz = [(r, m) for j, (r, m) in enumerate(tab[i]) if r or m]
                assert len(nz) == 1 and (abs(nz[0][0]) + abs(nz[0][1])) == 1, \
                    "generateur non monomial exact"
            out.append(tab)
    return out  # 45 tables, index = position lex (a, b)


def build_orders():
    """pairs45 et closed parses de LEAN/CL10/Data.lean (la source que
    Lean decide), et la table index<->code (pairs45 canonique = lex)."""
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"def pairs45 : List Nat := \[([0-9, ]+)\]", src)
    pairs45 = [int(x) for x in m.group(1).split(",")]
    m2 = re.search(r"def closed : List \(List Nat\) := \[\n(.*?)\n  \]", src,
                   re.S)
    rows = re.findall(r"\[([0-9, ]+)\]", m2.group(1))
    closed = [[int(x) for x in r.split(",")] for r in rows]
    return pairs45, closed


def family_names_rows():
    """Famille figee V556 recopiee (indices 0..44) avec noms."""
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


def main():
    # ---- tables certifiees ----
    pairs45, closed = build_orders()
    assert (len(pairs45) == 45 and len(closed) == 79
            and all(len(r) == 45 for r in closed)), "Data.lean mal parse"
    code2idx = {c: i for i, c in enumerate(pairs45)}
    G = exact_gens()
    F = [cadd_id(g, +1) for g in G]     # facteurs 1 + G
    Fm = [cmir(g) for g in G]           # miroirs 1 - G

    def qprod_codes(codes):
        P = eye()
        for c in codes:
            P = cmul(P, F[code2idx[c]])
        return P

    # ---- T0 : ancres ----
    v556 = json.load(open(os.path.join(
        ROOT, "experiments", "root_rebuild", "V556_census_ordres",
        "results", "v556_census_ordres.json")))
    ferms = v556["data"]["census"]["fermetures_pi4"]
    n_ordres = v556["data"]["census"]["n_ordres"]
    chk("T0a : ancres V556 lues (299 ordres, 79 fermetures, canonique "
        "premiere) ? %s" % ("VRAI" if n_ordres == 299 and len(ferms) == 79
                            and ferms[0] == "canonique" else "FAUX"),
        n_ordres == 299 and len(ferms) == 79 and ferms[0] == "canonique")

    Qcan = qprod_codes(pairs45)
    Q2 = cmul(Qcan, Qcan)
    Q4 = cmul(Q2, Q2)
    Q8 = cmul(Q4, Q4)
    ok_closure = scalar_is(Q8, 2 ** 180)
    chk("T0b : fermeture exacte rejouee Q(canon)^8 = 2^180 • I entree par "
        "entree en arithmetique de Gauss ? %s"
        % ("VRAI" if ok_closure else "FAUX"), ok_closure)

    # ---- T1 : ranges fermees = Data.closed, dans l'ordre ----
    fam = family_names_rows()
    closed_names = set(ferms)
    rebuilt = [[pairs45[i] for i in o] for (n, o) in fam if n in closed_names]
    ok_t1 = (rebuilt == closed)
    chk("T1 : les 79 ranges fermees reconstruites (famille figee V556) = "
        "Data.closed parse de Data.lean, ordre compris ? %s"
        % ("VRAI" if ok_t1 else "FAUX"), ok_t1)
    data["t1_ranges_identiques"] = ok_t1

    # Q de chaque range fermee (partage) + puissance/traces
    taches = list(range(len(closed)))
    if SMOKE:
        # canonique, rotations 1..44 (rows 1..44), renversement (row 45),
        # les rotations jugees et leurs miroirs 45-k, deux accidents finaux
        keep = {0, 1, 7, 22, 23, 38, 44, 45, len(closed) - 2, len(closed) - 1}
        taches = sorted(keep)
    Qs = {}
    pows = {}
    for i in taches:
        Qs[i] = qprod_codes(closed[i])
    log("%d ranges fermees : produits Q exacts calcules" % len(taches))
    for i in taches:
        pows[i] = row_powers(Qs[i])
    log("puissances 2..7 calculees (partage)")

    # ---- T2 : miroir exact (parties imaginaires nulles, 7 sommes) ----
    im_zero = all(all(gtrace(p)[1] == 0 for p in pows[i].values())
                  for i in taches)
    chk("T2 : Tr Q^1..Q^7 a partie imaginaire nulle sur chaque range jugee "
        "(miroir de Theoreme 5, exact) ? %s"
        % ("VRAI" if im_zero else "FAUX"), im_zero)
    data["im_zero_toutes_lignes"] = im_zero

    def pvec(i):
        return tuple(gtrace(pows[i][k]) for k in range(1, 8))

    canon_vec = pvec(0)

    # ---- E4 : classes par vecteur de sommes de puissances ----
    classes = {}
    for i in taches:
        classes.setdefault(pvec(i), []).append(i)
    canon_rows = classes[canon_vec]
    autres = [(v, rows) for v, rows in classes.items() if v != canon_vec]
    tailles = sorted(len(rows) for _, rows in classes.items())
    chk("T3 : %d classes de vecteurs de sommes de puissances, tailles triees "
        "%s (attendu 6 et [1,2,2,6,15,53] hors SMOKE) ? %s"
        % (len(classes), tailles,
           "VRAI" if (SMOKE or (len(classes) == 6
                                and tailles == [1, 2, 2, 6, 15, 53]))
           else "FAUX"),
        SMOKE or (len(classes) == 6 and tailles == [1, 2, 2, 6, 15, 53]))

    # ---- E7 / T4 : classe canonique = structured ----
    st = structured_rows(pairs45)
    st_set = set(tuple(r) for r in st)
    canon_set = set(tuple(closed[i]) for i in canon_rows)
    ok_t4 = (SMOKE or (len(st) == 53 and len(canon_rows) == 53
                       and canon_set == st_set))
    chk("T4 : la classe canonique porte par les ranges fermees = exactement "
        "l'ensemble structured (53 ranges : canonique, 44 rotations, "
        "renversement, 7 swaps) ? %s" % ("VRAI" if ok_t4 else "FAUX"), ok_t4)

    # ---- certificats par classe : premiere difference k_min ----
    classe_certs = []
    for v, rows in sorted(autres, key=lambda x: min(x[1])):
        kmin = next(k for k in range(7) if v[k] != canon_vec[k])
        classe_certs.append({"rep_ligne": min(rows), "taille": len(rows),
                             "k_min": kmin + 1,
                             "valeur_canon": canon_vec[kmin][0],
                             "valeur_classe": v[kmin][0],
                             "lignes": sorted(rows)})

    # ---- E1 : swaps litteraux ----
    swap_ok = []
    for pos in SWAP_POS:
        o = list(pairs45)
        o[pos], o[pos + 1] = o[pos + 1], o[pos]
        swap_ok.append(qprod_codes(o) == Qcan)
    chk("T5a : les 7 swaps de paires commutantes donnent le MEME produit "
        "Q entree par entree (%s) ? %s"
        % (swap_ok, "VRAI" if all(swap_ok) else "FAUX"), all(swap_ok))

    # ---- prefixes P_k et miroirs M_k ----
    ks = list(range(1, 45)) if not SMOKE else [1, 7, 23]
    Pk = {}
    Mk = {}
    Pk[0] = eye()
    Mk[0] = eye()
    for k in range(1, max(ks) + 1):
        Pk[k] = cmul(Pk[k - 1], F[code2idx[pairs45[k - 1]]])
        Mk[k] = cmul(Fm[code2idx[pairs45[k - 1]]], Mk[k - 1])
    log("prefixes P_k et miroirs M_k construits (k <= %d)" % max(ks))

    # ---- E2 : entrelacement des rotations ----
    echecs = []
    for k in ks:
        rot = pairs45[k:] + pairs45[:k]
        rot_row = [i for i, r in enumerate(closed) if r == rot]
        if not rot_row:
            echecs.append(k)
            continue
        Qrot = Qs[rot_row[0]]
        if cmul(Pk[k], Qrot) != cmul(Qcan, Pk[k]):
            echecs.append(k)
    chk("T5b : entrelacement P_k • Q(rot_k) = Q(canon) • P_k pour les %d "
        "rotations jugees (%s) ? %s"
        % (len(ks), "aucun echec" if not echecs else "echecs %s" % echecs,
           "VRAI" if not echecs else "FAUX"), not echecs)

    # ---- E5 : witness miroir P_k • M_k = 2^k • I ----
    mir_ok = all(scalar_is(cmul(Pk[k], Mk[k]), 2 ** k) for k in ks)
    chk("T5c : witness d'inversibilite P_k • M_k = 2^k • I pour les %d k "
        "juges ? %s" % (len(ks), "VRAI" if mir_ok else "FAUX"), mir_ok)

    # ---- E3 : renversement — transposee, sinon spectre ----
    rev_idx = [i for i, r in enumerate(closed) if r == pairs45[::-1]]
    Qrev = Qs[rev_idx[0]] if rev_idx else qprod_codes(pairs45[::-1])
    t_equal = (Qrev == transpose(Qcan))
    spec_equal = (not rev_idx) or (pvec(rev_idx[0]) == canon_vec)
    if t_equal:
        e3_reading = "transpose"
    elif spec_equal:
        e3_reading = "spectral"
    else:
        e3_reading = "echec"
    chk("T5d : renversement — transposee entree par entree %s, vecteur de "
        "sommes de puissances egal %s — lecture bookee « %s » ? %s"
        % (t_equal, spec_equal, e3_reading,
           "VRAI" if e3_reading != "echec" else "FAUX"),
        e3_reading != "echec")

    # ---- E6 : separation des accidents, certificat par range ----
    st_all = structured_rows(pairs45)
    st_all_set = set(tuple(r) for r in st_all)
    accidents = [i for i in taches if tuple(closed[i]) not in st_all_set]
    lignes = []
    min_norm = None
    sep_ok = True
    for i in accidents:
        v = pvec(i)
        kmin = next((k for k in range(7) if v[k] != canon_vec[k]), None)
        if kmin is None:
            sep_ok = False
            continue
        cv = canon_vec[kmin][0]
        av = v[kmin][0]
        lignes.append([i, kmin + 1, av, cv])
        n = abs(av - cv)
        min_norm = n if min_norm is None else min(min_norm, n)
    if SMOKE:
        sep_ok = sep_ok and bool(lignes)
    chk("T6 : les %d ranges accidentelles jugees sont separees du vecteur "
        "canonique (premiere difference <= Tr Q^7, min_norm %s >= 1) ? %s"
        % (len(accidents), min_norm, "VRAI" if sep_ok else "FAUX"), sep_ok)
    data["e6_lignes"] = lignes
    data["e6_min_norm"] = min_norm

    # ---- E_false bookees (attendu FAUX) ----
    chk("E_false(1) : une range accidentelle partage le vecteur de sommes "
        "de puissances du canonique ? %s (attendu FAUX)"
        % ("VRAI" if not sep_ok else "FAUX"), sep_ok)
    chk("E_false(2) : un entrelacement de rotation echoue ? %s "
        "(attendu FAUX)" % ("VRAI" if echecs else "FAUX"), not echecs)
    chk("E_false(3) : un swap commutant change le produit ? %s "
        "(attendu FAUX)" % ("VRAI" if not all(swap_ok) else "FAUX"),
        all(swap_ok))
    chk("E_false(4) : un witness miroir P_k • M_k = 2^k • I echoue ? %s "
        "(attendu FAUX)" % ("VRAI" if not mir_ok else "FAUX"), mir_ok)
    hors = canon_set - st_all_set
    chk("E_false(5) : la classe canonique contient une range hors "
        "structured ? %s (attendu FAUX)" % ("VRAI" if hors else "FAUX"),
        not hors)
    chk("E_false(6) : la fermeture exacte du canonique ne se rejoue pas ? "
        "%s (attendu FAUX)" % ("VRAI" if not ok_closure else "FAUX"),
        ok_closure)

    # ---- data block ----
    data["ancres"] = {"v556_n_ordres": n_ordres,
                      "v556_n_fermetures": len(ferms),
                      "v556_err8_canonique":
                          v556["data"]["census"]["err8_canonique"]}
    data["e1_swap_identiques"] = swap_ok
    data["e2"] = {"ok": not echecs, "n": len(ks), "echecs": echecs}
    data["e3"] = {"reading": e3_reading, "transpose_egal": t_equal,
                  "spectral_egal": spec_equal}
    data["e4"] = {"n_classes": len(classes), "tailles": tailles,
                  "taille_classe_canon": len(canon_rows),
                  "lignes_classe_canon": sorted(canon_rows),
                  "classes_autres": classe_certs}
    data["e5"] = {"ok": mir_ok}
    data["e7"] = {"equal": bool(ok_t4)}
    data["structured_n"] = len(st)
    data["vecteur_canon"] = [v[0] for v in canon_vec]

    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif all(c["pass"] for c in checks):
        status = "ORDRE-53-UN-OPERATEUR-CONJUGUE"
    elif not ok_t4 and not sep_ok:
        status = "INDISCERNABILITE-PARTIELLE"
    elif not ok_closure or not ok_t1:
        status = "MESURE-HORS-CADRE"
    elif not ok_t4:
        status = "ORDRE-53-CLASSES-%d" % len(classes)
    else:
        status = "INDISCERNABILITE-PARTIELLE"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status if all(c["pass"] for c in checks) else "T0-GARDE-ECHEC")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
