#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V560 - ordre-exact-plateau-cartan (booking 2026-11-26, ordre
auteur « cherche encore la derivation, révolutionne, tu te rapproches » ;
145e experience ; reservations review/pre_registrations_root.md, V560).

V559 consigne l'ordre du zero de la charge de Cartan C10(g) =
max |Tr(C step(g)^10)| a pi/4 par fit float64 sur delta 0,05-0,09 :
8,63. Pilot mpmath consigne a l'inscription : ordre apparent
11,991 (1e-3 -> 2e-3), 11,964 (2e-3 -> 4e-3), 11,852 (4e-3 -> 8e-3),
11,366 (8e-3 -> 1,6e-2) - convergence vers 12 quand delta -> 0 ; le
8,63 de V559 est un artefact du plancher machine. Question : l'ordre
est-il EXACTEMENT 12 (entier nomme : valeur propre -12 du tower de
Casimir de T.L ([-32, -12, 4]), 12 fermions par generation) ?

MESURE (figee a l'inscription) : C10 en mpmath dps50 (donnees
certifiees V206 : PLANES et CARTAN entiers de Gauss exacts), deltas
{1e-3, 2e-3, 3e-3, 4e-3} des deux cotes de pi/4 (8 points, fit log C10
vs log delta) ; deltas {6e-3, 8e-3, 1,6e-2} consignes hors fit
(contamination superieure) ; stabilite dps 50 vs 70 ; pairite ;
C10(1/5) mpmath vs float64. Pool(32).

STATUTS bookes : ORDRE-DOUZE-CONVERGE (|pente - 12| <= 0,05, stabilite
dps <= 1e-6 relatif, pairite <= 1e-8 relatif) ou ORDRE-CONSIGNE-NON-
ENTIER (rouge consigne). RESERVE bookee : PAS une derivation - l'ordre
nomme qualifie l'extremite de la secante V557, ne calcule pas le
splitting.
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
SMOKE = os.environ.get("V560_DEV_SMOKE") == "1"
FIT_DELTAS = [1e-3, 4e-3] if SMOKE else [1e-3, 2e-3, 3e-3, 4e-3]
CONSIGNE_DELTAS = [8e-3] if SMOKE else [6e-3, 8e-3, 1.6e-2]
DPS = 40 if SMOKE else 50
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


def c10_mp(g, dps):
    """C10(g) en mpmath dps, donnees entieres de Gauss certifiees."""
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
        for _ in range(9):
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
    g, dps = t
    return (g, dps, c10_mp(g, dps))


def main():
    log("SMOKE=%s DPS=%d" % (SMOKE, DPS))
    PI4 = mp.mpf(math.pi) / 4
    pts = []
    for d in FIT_DELTAS + CONSIGNE_DELTAS:
        dd = mp.mpf(repr(d))
        pts.append((PI4 + dd, DPS))
        pts.append((PI4 - dd, DPS))
    with Pool(32) as pool:
        res = pool.map(eval_point, pts)
    vals = {(round(float(g), 12), dps): v for (g, dps, v) in res}
    data["points"] = [[repr(float(g - PI4)), mp.nstr(v, 10)]
                      for (g, dps, v) in res if dps == DPS]
    # ---- E1 : fit log C10 vs log delta (FIT_DELTAS seulement) ----
    xs, ys = [], []
    for (g, dps, v) in res:
        d = abs(float(g - PI4))
        if dps == DPS and v > 0 and any(
                abs(d - fd) <= 1e-9 * fd for fd in FIT_DELTAS):
            xs.append(math.log(d))
            ys.append(math.log(float(v)))
    A = np.column_stack([xs, np.ones(len(xs))])
    (pente, _b) = np.linalg.lstsq(A, ys, rcond=None)[0]
    data["pente_fit"] = round(float(pente), 4)
    data["n_points_fit"] = len(xs)
    log("pente = %.4f sur %d pts (booke 12,00 ; V559 float64 8,63 "
        "etait le plancher)" % (pente, len(xs)))
    # ---- E2 : stabilite dps 50 vs 70 (4 points) ----
    pts70 = [(PI4 + mp.mpf(repr(d)), 70) for d in FIT_DELTAS[:2]]
    pts70 += [(PI4 - mp.mpf(repr(d)), 70) for d in FIT_DELTAS[:2]]
    with Pool(32) as pool:
        res70 = pool.map(eval_point, pts70)
    ecart_stab = 0.0
    for (g, dps, v70) in res70:
        v50 = vals[(round(float(g), 12), DPS)]
        ecart_stab = max(ecart_stab, abs(float(v70) - float(v50))
                         / float(v50))
    data["stabilite_dps"] = ecart_stab
    chk("E2 : stabilite dps 50 vs 70 <= 1e-6 relatif (4 points)",
        ecart_stab <= 1e-6, "max = %.2e" % ecart_stab)
    # ---- E3 : pairite (tous deltas) ----
    ecart_par = 0.0
    for d in FIT_DELTAS + CONSIGNE_DELTAS:
        dd = mp.mpf(repr(d))
        vp = vals[(round(float(PI4 + dd), 12), DPS)]
        vm = vals[(round(float(PI4 - dd), 12), DPS)]
        ecart_par = max(ecart_par, abs(float(vp) - float(vm)) / float(vp))
    data["parite"] = ecart_par
    chk("E3 : pairite C10(pi/4 + delta) = C10(pi/4 - delta) <= 1e-8 "
        "relatif (zero pair, extremum)", ecart_par <= 1e-8,
        "max = %.2e" % ecart_par)
    # ---- E4 : C10(1/5) mpmath vs float64 ----
    v_fifth_mp = float(c10_mp(mp.mpf("0.2"), DPS))
    G = V206.step(0.2)
    M = np.linalg.matrix_power(G, 10)
    v_fifth_f64 = max(abs(np.trace(C @ M)) for C in V206.CARTAN)
    chk("E4 : C10(1/5) mpmath rejoue le float64 <= 1e-10 relatif",
        abs(v_fifth_mp - v_fifth_f64) / v_fifth_f64 <= 1e-10,
        "mp = %.12e f64 = %.12e" % (v_fifth_mp, v_fifth_f64))
    # ---- E5 : V559 rejoue (artefact du plancher) ----
    deltas59 = [0.05, 0.06, 0.07, 0.08, 0.09]
    vals59 = [max(abs(np.trace(C @ np.linalg.matrix_power(
        V206.step(math.pi / 4 + d), 10))) for C in V206.CARTAN)
        for d in deltas59]
    A59 = np.column_stack([np.log(deltas59), np.ones(5)])
    p59 = np.linalg.lstsq(A59, np.log(vals59), rcond=None)[0][0]
    chk("E5 : V559 rejoue - fit float64 [0,05 ; 0,09] = 8,63 +/- 0,02 "
        "(artefact du plancher machine)", abs(p59 - 8.63) <= 0.02,
        "pente = %.3f" % p59)
    # ---- verdict ----
    converge = (abs(pente - 12.0) <= 0.05 and ecart_stab <= 1e-6
                and ecart_par <= 1e-8)
    status = "ORDRE-DOUZE-CONVERGE" if converge else \
        "ORDRE-CONSIGNE-NON-ENTIER"
    data["reserve"] = ("PAS une derivation : l'ordre nomme (12 = "
                       "valeur propre -12 du tower de Casimir de T.L, "
                       "12 fermions par generation) qualifie "
                       "l'extremite de la secante V557 ; il ne "
                       "calcule pas le splitting")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v560_ordre_exact_plateau_smoke.json" if SMOKE
          else "v560_ordre_exact_plateau.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
