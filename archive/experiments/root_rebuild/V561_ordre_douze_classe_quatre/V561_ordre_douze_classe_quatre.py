#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V561 - ordre-douze-classe-quatre (booking 2026-11-26, ordre auteur
« fais tout pour une derivation complete, ne t'arrete pas avant de
finir, budget illimite » ; 146e experience ; reservations
review/pre_registrations_root.md, V561).

V560 certifie l'ordre 12 du zero de la charge de Cartan C10(g) =
max_k |Tr(C_k U(g)^10)| a pi/4 au rung 10. Cet ordre est-il une
propriete de la CLASSE DE PERIODE 4 du filtre d'horloge (le « 4 » de
l'exposant 3/4 nomme a V541, classe du centre w V209) - donc 12 = 3 x
4 avec les deux facteurs nommes - ou une propriete du seul rung 10 ?

PILOT consigne a l'inscription : ordre = log2 rapport C(2 delta)/
C(delta) a 1e-4 -> 2e-4 : n = 2 -> 12,000 ; n = 10 -> 11,9999 ; n = 26
-> 11,9994 ; n = 62 -> 11,9963 (classe 2 mod 4) ; controles n = 1, 3,
4, 5, 7, 8, 9, 11, 12 : ordre 0 a 3.

MESURE (figee) : C10_n(pi/4 + delta) en mpmath dps50 (donnees V206
entieres de Gauss), n dans {2, 6, 10, 14, 18, 26, 62} (classe 2 mod
4) et {1, 3, 4, 8, 12} (controles), delta {1e-4, 2e-4} (ordre) et
4e-4 (consigne) ; pairite a n = 10 ; Pool(32).

STATUTS bookes : ORDRE-DOUZE-CLASSE-DE-QUATRE (|ordre_n - 12| <= 0,02
pour tout n congru a 2 modulo 4 ET max(controles) <= 4) ou
ORDRE-CONSIGNE-NON-NOMME (rouge consigne). RESERVE bookee : PAS une
derivation - le « 4 » de l'exposant 3/4 recoit un role structurel
(12 = 3 x 4) ; le splitting n'est pas calcule, 1/5 reste un input.
"""
import importlib.util
import json
import math
import os
import sys
import time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V561_DEV_SMOKE") == "1"
CLASSE = [2, 10] if SMOKE else [2, 6, 10, 14, 18, 26, 62]
CONTROLES = [4] if SMOKE else [1, 3, 4, 8, 12]
DELTAS = [1e-4, 2e-4] if SMOKE else [1e-4, 2e-4, 4e-4]
DPS = 60 if SMOKE else 50
T0 = time.time()
checks = []
data = {}

_spec6 = importlib.util.spec_from_file_location(
    "V206", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor", "V206_clock_tension",
                         "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)

import mpmath as mp


def _gauss(M):
    return [(int(round(M.real[i][j])), int(round(M.imag[i][j])))
            for i in range(32) for j in range(32)]


PG = [_gauss(T) for T in V206.PLANES]
CG = [_gauss(C) for C in V206.CARTAN]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "ECHEC", name))
    return bool(ok)


def _matmul(A, B):
    n = len(A)
    return [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)]
            for i in range(n)]


def cmax_n(g, n, dps):
    """C10_n(g) = max_k |Tr(C_k U(g)^n)| en mpmath dps, donnees entieres."""
    with mp.workdps(dps):
        c, s = mp.cos(g), mp.sin(g)
        U = [[(mp.mpf(1) if i == j else mp.mpf(0)) for j in range(32)]
             for i in range(32)]
        for T in PG:
            M = [[(c if i == j else mp.mpf(0))
                  - 1j * s * (mp.mpf(T[32 * i + j][0])
                              + 1j * mp.mpf(T[32 * i + j][1]))
                  for j in range(32)] for i in range(32)]
            U = _matmul(U, M)
        P = U
        for _ in range(n - 1):
            P = _matmul(P, U)
        mx = mp.mpf(0)
        for C in CG:
            tr = mp.mpf(0)
            for i in range(32):
                for k in range(32):
                    ck = C[32 * i + k]
                    if ck != (0, 0):
                        tr += (mp.mpf(ck[0])
                               + 1j * mp.mpf(ck[1])) * P[k][i]
            mx = max(mx, abs(tr))
        return mx


def eval_point(t):
    g, n, dps = t
    return (g, n, dps, cmax_n(g, n, dps))


def main():
    log("SMOKE=%s DPS=%d CLASSE=%s CONTROLES=%s" % (SMOKE, DPS,
                                                    CLASSE, CONTROLES))
    PI4 = mp.mpf(math.pi) / 4
    pts = []
    for n in CLASSE + CONTROLES:
        for d in DELTAS:
            dd = mp.mpf(repr(d))
            pts.append((PI4 + dd, n, DPS))
    with Pool(32) as pool:
        res = pool.map(eval_point, pts)
    vals = {(n, round(float(abs(g - PI4)), 12)): v
            for (g, n, dps, v) in res}
    data["points"] = [[n, repr(float(g - PI4)), mp.nstr(v, 10)]
                      for (g, n, dps, v) in res]
    # ---- ordre par rung : log2 C(2e-4)/C(1e-4) ----
    ordres = {}
    for n in CLASSE + CONTROLES:
        v1 = vals[(n, round(DELTAS[0], 12))]
        v2 = vals[(n, round(DELTAS[1], 12))]
        ordres[n] = math.log2(float(v2 / v1)) if v1 > 0 else float("inf")
    data["ordres"] = {str(n): round(o, 4) for n, o in ordres.items()}
    for n in CLASSE:
        log("n=%d ordre=%.4f" % (n, ordres[n]))
    for n in CONTROLES:
        log("controle n=%d ordre=%.4f" % (n, ordres[n]))
    # ---- E1 : V560 rejoue (n = 10, fit float64 dps50 petits deltas) ----
    d560 = [1e-3, 2e-3, 3e-3, 4e-3]
    v560 = [float(cmax_n(PI4 + mp.mpf(repr(d)), 10, DPS)) for d in d560]
    A = np.column_stack([np.log(d560), np.ones(4)])
    p560 = np.linalg.lstsq(A, np.log(v560), rcond=None)[0][0]
    chk("E1 : V560 rejoue - fit n=10 delta {1e-3..4e-3} = 11,9787 "
        "+/- 0,02", abs(p560 - 11.9787) <= 0.02, "pente = %.4f" % p560)
    # ---- E2 : pairite a n = 10 ----
    dd = mp.mpf("2e-4")
    vp = cmax_n(PI4 + dd, 10, DPS)
    vm = cmax_n(PI4 - dd, 10, DPS)
    ecart_par = abs(float(vp) - float(vm)) / float(vp)
    data["parite_n10"] = ecart_par
    chk("E2 : pairite C10_10(pi/4 + delta) = C10_10(pi/4 - delta) <= "
        "1e-8 relatif", ecart_par <= 1e-8, "max = %.2e" % ecart_par)
    # ---- E3 : stabilite dps 50 vs 70 a n = 10 delta 2e-4 ----
    v70 = cmax_n(PI4 + mp.mpf("2e-4"), 10, 70)
    v50 = vals[(10, round(2e-4, 12))]
    ecart_stab = abs(float(v70) - float(v50)) / float(v50)
    data["stabilite_dps"] = ecart_stab
    chk("E3 : stabilite dps 50 vs 70 <= 1e-6 relatif (n=10, 2e-4)",
        ecart_stab <= 1e-6, "max = %.2e" % ecart_stab)
    # ---- E4 : zero numerique a pi/4 pour la classe ----
    zeros = {}
    for n in CLASSE:
        zeros[n] = float(cmax_n(PI4, n, DPS))
    data["zero_pi4"] = {str(n): zeros[n] for n in CLASSE}
    chk("E4 : C10_n(pi/4) <= 1e-38 pour tout n congru a 2 modulo 4",
        all(z <= 1e-38 for z in zeros.values()),
        "max = %.2e" % max(zeros.values()))
    # ---- verdict ----
    classe_ok = all(abs(ordres[n] - 12.0) <= 0.02 for n in CLASSE)
    ctrl_ok = all(ordres[n] <= 4.0 for n in CONTROLES)
    status = ("ORDRE-DOUZE-CLASSE-DE-QUATRE" if classe_ok and ctrl_ok
              else "ORDRE-CONSIGNE-NON-NOMME")
    data["reserve"] = ("PAS une derivation : l'ordre elu par la classe "
                       "de periode 4 nomme le « 4 » de l'exposant 3/4 "
                       "comme role structurel (12 = 3 x 4) ; le "
                       "splitting n'est pas calcule, 1/5 reste un input")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v561_ordre_douze_classe_quatre_smoke.json" if SMOKE
          else "v561_ordre_douze_classe_quatre.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
