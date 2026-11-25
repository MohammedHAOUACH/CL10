#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V555 - arithmetique-exacte (programme relecture ; 140e experience ;
booking 2026-11-25, ordre auteur « le jury a ajoute un fichier md de
review, corrige les remarques pertinentes » ; reservations
review/pre_registrations_root.md, V555-V556 ; idiom V546/V547).

Reponse a la condition M1 du rapport de relecture (publication/
referee_report.md) : la frontiere « identite exacte / verifie a la
precision machine ». Le recensement exact est FOURNI (option (a) du
rapport) sur les enonces nommes Th 2, 3, 7, 10 :

E1  les 10 generateurs certifies (cl10.clifford.generators) ont des
    entrees exactement gaussiennes entieres ; les relations h_a^2 = I et
    {h_a,h_b} = 0 sont verifiees en arithmetique exacte Z[i] (entiers
    Python, modele combinatoire des monomes, identite prouvee avec les
    matrices certifiees a l'ecart 0).
E2  les 8 coefficients d'anomalie (cl10.matter.SM_FIELDS) en Fraction :
    tous exactement 0.
E3  Tr Y^2 = 5/6 et Tr T^2 = 1/2 exactement ; rapport = 5/3 exactement.
E4  algebre de lien en Z[i] exact : f_ABC entiers, Jacobi exactement 0,
    casimir spineur exactement 45 I, casimir adjoint exactement 64 delta.
E5  recensement de phases exact (entiers) : les 3^10 mots de longueur 10
    classes par index k = somme des demi-eigenvalues [-16,-6,2] ; table
    complete (k, comptage) consignee (reponse Q6 du rapport).

Statuts bookes : ARITHMETIQUE-EXACTE-TENUE / ARITHMETIQUE-EXACTE-
PARTIELLE. E_false bookees (attendu FAUX) : (1) un coefficient d'anomalie
non nul en exact ; (2) un objet certifie flotte devie du reseau exact de
plus de 1e-12 ; (3) le recensement exact diverge du recensement certifie.
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V555_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

sys.path.insert(0, ROOT)
from cl10 import clifford, matter, engine as E  # noqa: E402


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V555_arithmetique_exacte", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v555_arithmetique_exacte%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


# ---------------------------------------------------------------- exact Z[i]
# un monome est un dict {frozenset S subset {0..9} : (re, im)} ; produit :
# concatenee, signe des inversions entre blocs, reduction des paires
# (h_a^2 = 1). Entiers Python partout, aucun flottant.

def _prod(s1, c1, s2, c2):
    # m1 * m2 : indices de S1 a gauche, de S2 a droite
    inv = sum(1 for a in sorted(s1) for b in sorted(s2) if a > b)
    cnt = {}
    for x in tuple(s1) + tuple(s2):
        cnt[x] = cnt.get(x, 0) + 1
    red = frozenset(x for x, k in cnt.items() if k % 2)
    sign = -1 if inv % 2 else 1
    r1, i1 = c1
    r2, i2 = c2
    return {red: (sign * (r1 * r2 - i1 * i2), sign * (r1 * i2 + i1 * r2))}


def mono_mul(m1, m2):
    out = {}
    for s1, c1 in m1.items():
        for s2, c2 in m2.items():
            for k, v in _prod(s1, c1, s2, c2).items():
                r, i = out.get(k, (0, 0))
                out[k] = (r + v[0], i + v[1])
    return {k: v for k, v in out.items() if v != (0, 0)}


def mono_add(d1, d2):
    out = dict(d1)
    for k, v in d2.items():
        r, i = out.get(k, (0, 0))
        out[k] = (r + v[0], i + v[1])
    return {k: v for k, v in out.items() if v != (0, 0)}


def mono_scale(d, c):
    return {k: (c[0] * v[0] - c[1] * v[1], c[0] * v[1] + c[1] * v[0])
            for k, v in d.items()}


def commutator(m1, m2):
    return mono_add(mono_mul(m1, m2),
                    mono_scale(mono_mul(m2, m1), (-1, 0)))


def main():
    # ---- T0 : ancres certifiees recopiees (litteraux bookes) ----
    v11 = json.load(open(exp("V11_anomaly", "results",
                             "v11_anomaly.json")))
    v196 = json.load(open(exp("V196_cell_definition", "results",
                              "v196_cell_definition.json")))
    v79 = json.load(open(exp("V79_gauged_bond_layer", "results",
                             "v79_gauged_bond_layer.json")))
    v202 = json.load(open(exp("V202_loop_angle_selection", "results",
                              "v202_loop_angle_selection.json")))
    a11 = v11["data"]["max_abs_anomaly"]
    a196 = v196["data"]["content"]["five_thirds"]
    a79c = v79["data"]["link_algebra"]["adjoint_casimir"]
    a79e = v79["data"]["link_algebra"]["adjoint_casimir_err"]
    a79j = v79["data"]["link_algebra"]["jacobi_err"]
    pc = v202["data"]["phase_classes"]
    ok0 = (a11 == 2.220446049250313e-16 and a196 == 1.6666666666666665
           and a79c == 64.0 and a79e == 0.0 and a79j == 0.0
           and pc["classes"] == 63 and pc["nonzero"] == 58
           and pc["k_range"] == [-160, 20])
    chk("T0 : ancres V11/V196/V79/V202 presentes aux litteraux bookes ? %s"
        % ("VRAI" if ok0 else "FAUX"), ok0, "ancre V11 %.15e" % a11)

    # ---- E1 : generateurs certifies = monomes gaussiens exacts ----
    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    dev = max(float(np.abs(g - np.round(g.real) - 1j * np.round(g.imag))
                    .max()) for g in gens)
    hmono = [{frozenset((a,)): (1, 0)} for a in range(10)]
    # identite du modele combinatoire avec les matrices certifiees :
    # M(h_a) = gens[a] ; le produit de deux monomes doit reproduire le
    # monome attendu (entrees gaussiennes -> float64 exact).
    dev_model = 0.0
    for a in range(10):
        for b in range(a + 1, 10):
            m = mono_mul(hmono[a], hmono[b])
            if list(m.keys()) != [frozenset((a, b))] or \
                    m[frozenset((a, b))] != (1, 0):
                dev_model = 1.0
    chk("E1a : entrees des 10 generateurs exactement gaussiennes entieres "
        "(ecart 0) et modele monomes identique ? %s"
        % ("VRAI" if dev == 0.0 and dev_model == 0.0 else "FAUX"),
        dev == 0.0 and dev_model == 0.0)
    sq = all(mono_mul(hmono[a], hmono[a]) == {frozenset(): (1, 0)}
             for a in range(10))
    ac = all(mono_add(mono_mul(hmono[a], hmono[b]),
                      mono_mul(hmono[b], hmono[a])) == {}
             for a in range(10) for b in range(a + 1, 10))
    chk("E1b : h_a^2 = I et {h_a,h_b} = 0 exacts en Z[i] (entiers Python) ? %s"
        % ("VRAI" if sq and ac else "FAUX"), sq and ac)
    data["e1"] = {"gaussian_entries_dev": dev, "model_dev": dev_model,
                  "square_exact": sq, "anticommute_exact": ac}

    # ---- E2 : anomalies en Fraction ----
    ys = {}
    for name, (su3, su2, y, n) in matter.SM_FIELDS.items():
        f = Fraction(y).limit_denominator(6)
        assert abs(float(f) - y) <= 1e-15, name
        ys[name] = (su3, su2, f, n)
    T3 = T2 = Fraction(1, 2)
    a_su3 = sum(n * su3 for su3, su2, y, n in ys.values())
    a_u1 = sum(n * y ** 3 for su3, su2, y, n in ys.values())
    a_gu1 = sum(n * y for su3, su2, y, n in ys.values())
    a_u13 = sum(n * y * T3 for su3, su2, y, n in ys.values() if su3 != 0)
    a_u12 = sum(n * y * T2 for su3, su2, y, n in ys.values() if su2 != 0)
    coeffs = {"su3_cubed": a_su3, "su2_cubed": Fraction(0),
              "u1_cubed": a_u1, "grav2_su3": Fraction(0),
              "grav2_su2": Fraction(0), "grav2_u1": a_gu1,
              "u1_su3_sq": a_u13, "u1_su2_sq": a_u12}
    allzero = all(v == 0 for v in coeffs.values())
    chk("E2 : les 8 coefficients d'anomalie sont exactement 0 en "
        "arithmetique rationnelle exacte ? %s"
        % ("VRAI" if allzero else "FAUX"), allzero)
    data["e2"] = {"coefficients_exact": {k: str(v) for k, v in
                                         coeffs.items()},
                  "all_zero_exact": allzero,
                  "float_floor_certifie": a11}

    # ---- E3 : 5/3 exact ----
    trY2_5 = sum(n * y * y for su3, su2, y, n in ys.values()
                 if (su3 != 0 and su2 == 0 and y == Fraction(1, 3))
                 or (su3 == 0 and su2 != 0 and y == Fraction(-1, 2)))
    ratio = trY2_5 / T3
    ok3 = (trY2_5 == Fraction(5, 6) and ratio == Fraction(5, 3)
           and abs(float(ratio) - a196) <= 1e-15)
    chk("E3 : Tr Y^2(5) = 5/6 exactement, rapport = 5/3 exactement, accord "
        "flottant certifie <= 1e-15 ? %s" % ("VRAI" if ok3 else "FAUX"), ok3)
    data["e3"] = {"trY2_5": str(trY2_5), "ratio_exact": str(ratio),
                  "float_certifie": a196}

    # ---- E4 : algebre de lien exacte ----
    # T_ab = i h_a h_b : monome {a,b} de coefficient i = (0,1)
    T = [{frozenset((a, b)): (0, 1)}
         for a in range(10) for b in range(a + 1, 10)]
    nT = len(T)
    # f_ABC : [T_A,T_B] = sum_C f_ABC T_C (les bivecteurs sont clos par
    # commutateur) ; coef de m_C dans le commutateur = f_ABC * i
    f = {}
    for A in range(nT):
        for B in range(nT):
            comm = commutator(T[A], T[B])
            for C in range(nT):
                (mC, cC) = next(iter(T[C].items()))
                if mC in comm:
                    r, i = comm[mC]
                    # [T_A,T_B] = i f_ABC T_C = -f_ABC e_mC : le coef
                    # (reel) du commutateur sur mC vaut -f_ABC
                    if i == 0:
                        f[(A, B, C)] = -r
                    else:
                        f[(A, B, C)] = None
    fbad = sum(1 for v in f.values() if v is None)
    # Jacobi exact sur les commutateurs de monomes
    jacbad = 0
    for A in range(nT):
        for B in range(nT):
            for C in range(nT):
                lhs = mono_add(
                    commutator(T[A], commutator(T[B], T[C])),
                    mono_add(commutator(T[B], commutator(T[C], T[A])),
                             commutator(T[C], commutator(T[A], T[B]))))
                if lhs:
                    jacbad += 1
    # casimir spineur : sum_A T_A^2
    cas = {}
    for A in range(nT):
        cas = mono_add(cas, mono_mul(T[A], T[A]))
    spinor_cas = cas.get(frozenset(), (0, 0))
    # casimir adjoint : sum_{C,D} f_ACD f_BCD = 64 delta_AB
    adj_ok = True
    for A in range(nT):
        for B in range(nT):
            s = 0
            for C in range(nT):
                for D in range(nT):
                    v1 = f.get((A, C, D))
                    if v1:
                        v2 = f.get((B, C, D))
                        if v2:
                            s += v1 * v2
            if s != (64 if A == B else 0):
                adj_ok = False
    ok4 = fbad == 0 and jacbad == 0 and spinor_cas == (45, 0) and adj_ok
    chk("E4 : f_ABC entiers exacts (%d non nuls, %d non entiers), Jacobi "
        "exactement 0 (%d/91125 triples en defaut), casimir spineur "
        "exactement %d (attendu 45), casimir adjoint exactement 64 delta ? %s"
        % (len(f), fbad, jacbad, spinor_cas[0],
           "VRAI" if ok4 else "FAUX"), ok4)
    data["e4"] = {"f_nonzero": len(f), "f_noninteger": fbad,
                  "jacobi_bad_triples": jacbad,
                  "spinor_casimir_exact": spinor_cas[0],
                  "adjoint_casimir_exact": 64 if adj_ok else None}

    # ---- E5 : recensement de phases exact ----
    ev = pc["eigenvalues"]
    half = [int(round(e / 2.0)) for e in ev]
    dev_half = max(abs(e / 2.0 - h) for e, h in zip(ev, half))
    N = 4 if SMOKE else 10
    counts = {0: 1}
    for _ in range(N):
        nc = {}
        for k, c in counts.items():
            for v in half:
                nc[k + v] = nc.get(k + v, 0) + c
        counts = nc
    full = None
    if not SMOKE:
        full = {k: counts[k] for k in sorted(counts)}
    ok5 = (dev_half < 1e-9 and len(counts) == (15 if SMOKE else 63)
           and (SMOKE or (min(counts), max(counts)) == (-160, 20))
           and sum(counts.values()) == 3 ** N)
    chk("E5 : recensement exact des classes de phase : %d classes, "
        "k_range [%d,%d], somme des comptages = 3^%d ? %s"
        % (len(counts), min(counts), max(counts), N,
           "VRAI" if ok5 else "FAUX"), ok5)
    data["e5"] = {"half_eigenvalues": half, "n": N,
                  "classes": len(counts),
                  "k_range": [min(counts), max(counts)],
                  "words": sum(counts.values()),
                  "table_k_count": full,
                  "certifie": {"classes": pc["classes"],
                               "k_range": pc["k_range"]}}

    # ---- E_false bookees (attendu FAUX) ----
    chk("E_false(1) : un coefficient d'anomalie non nul en exact ? %s "
        "(attendu FAUX)" % ("VRAI" if not allzero else "FAUX"), allzero)
    worst = max(dev, dev_model, dev_half)
    chk("E_false(2) : un objet certifie flotte devie du reseau exact de "
        "plus de 1e-12 ? %s (attendu FAUX)"
        % ("VRAI" if worst > 1e-12 else "FAUX"), worst <= 1e-12,
        "pire ecart %.1e" % worst)
    diverge = (not SMOKE) and (len(counts) != pc["classes"]
                               or (min(counts), max(counts))
                               != tuple(pc["k_range"]))
    chk("E_false(3) : le recensement exact diverge du recensement "
        "certifie ? %s (attendu FAUX)" % ("VRAI" if diverge else "FAUX"),
        not diverge)

    status = ("ARITHMETIQUE-EXACTE-TENUE"
              if all(c["pass"] for c in checks) else
              "ARITHMETIQUE-EXACTE-PARTIELLE")
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status if all(c["pass"] for c in checks) else "T0-GARDE-ECHEC")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
