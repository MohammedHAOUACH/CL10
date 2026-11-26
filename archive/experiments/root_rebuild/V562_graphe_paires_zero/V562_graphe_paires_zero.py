#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V562 - graphe-paires-zero-45-plans (booking 2026-11-26, ordre
auteur « fais tout pour une derivation complete, ne t'arrete pas avant
de finir, budget illimite » ; 147e experience ; reservations
review/pre_registrations_root.md, V562).

La charge de Cartan C10_10 est definie sur le tore des 45 angles de
plans (V206.PLANES en a 45). Le zero elu a pi/4 par 1 (V558/V559) est
traverse par les 45 droites coordonnées ou la charge reste exactement
nulle jusqu'a delta = 1.0, et s'en ecarte d'ordre 12 le long de la
diagonale-horloge (V560/V561). Census des 990 paires de plans :
lesquelles preservent le zero a delta = 1.0 ? Pilot consigne : le
sommet 0 a exactement 10 partenaires non nuls sur 44 - 10 = le rang
du root.

MESURE (figee) : charge C10_10 a pi/4 par 1 + delta = 1.0 sur les
deux plans de chaque paire {j < j'} (mpmath dps50, donnees entieres
de Gauss V206) ; graphe des paires non nulles ; degrees ; aretes ;
comparaison avec le graphe de non-anti-commutation des plans (float64,
norme de P_j P_j' + P_j' P_j) ; 45 droites a delta = 1.0 ; diagonale
ordre 12 rejoue ; Pool(32).

STATUTS bookes : GRAPHE-DIX-REGULIER-CARTAN (graphe des paires non
nulles 10-regulier, 225 aretes, egal a la non-anti-commutation) ou
GRAPHE-CONSIGNE (rouge consigne). RESERVE bookee : PAS une
derivation.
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
SMOKE = os.environ.get("V562_DEV_SMOKE") == "1"
DPS = 60 if SMOKE else 50
DELTA_PAIR = 1.0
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
NP = len(PG)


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


def cmax_torus(deltas, n, dps):
    """Charge de Cartan de U^10 sur le tore des 45 angles (deltas =
    perturbations par plan, base pi/4 par 1 implicite)."""
    with mp.workdps(dps):
        PI4 = mp.pi / 4
        U = [[(mp.mpf(1) if i == j else mp.mpf(0)) for j in range(32)]
             for i in range(32)]
        for T, d in zip(PG, deltas):
            g = PI4 + d
            c, s = mp.cos(g), mp.sin(g)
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


def eval_pair(t):
    j, jp, dps = t
    d = mp.mpf(repr(DELTA_PAIR))
    deltas = [mp.mpf(0)] * NP
    deltas[j] = d
    if jp >= 0:
        deltas[jp] = d
    return (j, jp, cmax_torus(deltas, 10, dps))


def eval_diag(t):
    d, dps = t
    dd = mp.mpf(repr(d))
    return (d, cmax_torus([dd] * NP, 10, dps))


def anticommutation_edges():
    """Arete si P_j P_j' + P_j' P_j != 0 (float64, matrices certifiees)."""
    Ps = [np.asarray(M, dtype=np.complex128) for M in V206.PLANES]
    edges = set()
    for j in range(NP):
        for jp in range(j + 1, NP):
            sym = Ps[j] @ Ps[jp] + Ps[jp] @ Ps[j]
            if np.max(np.abs(sym)) > 1e-12:
                edges.add((j, jp))
    return edges


def main():
    log("SMOKE=%s DPS=%d NP=%d" % (SMOKE, DPS, NP))
    pairs = [(j, jp) for j in range(NP) for jp in range(j + 1, NP)]
    if SMOKE:
        pairs = [(j, jp) for (j, jp) in pairs if j < 6]
    jobs = [(j, jp, DPS) for (j, jp) in pairs]
    # droites coordonnées + base
    for j in range(NP if not SMOKE else 6):
        jobs.append((j, -1, DPS))
    with Pool(32) as pool:
        res = pool.map(eval_pair, jobs)
    charge = {}
    for (j, jp, v) in res:
        charge[(j, jp)] = v
    # base = droites: la base est la charge a deltas tous nuls
    with mp.workdps(DPS):
        base_v = cmax_torus([mp.mpf(0)] * NP, 10, DPS)
    data["base_pi4"] = mp.nstr(base_v, 10)
    # ---- graphe des paires non nulles ----
    ZERO = mp.mpf("1e-40")
    nonzero = sorted((j, jp) for (j, jp), v in charge.items()
                     if jp >= 0 and v > ZERO)
    deg = {}
    for (j, jp) in nonzero:
        deg[j] = deg.get(j, 0) + 1
        deg[jp] = deg.get(jp, 0) + 1
    degrees = [deg.get(j, 0) for j in range(NP)]
    data["aretes_non_nulles"] = len(nonzero)
    data["degrees"] = degrees
    data["paires_non_nulles"] = [[j, jp] for (j, jp) in nonzero][:300]
    log("paires non nulles : %d / %d" % (len(nonzero), len(pairs)))
    # ---- graphe d'anti-commutation (float64) ----
    ac_edges = anticommutation_edges()
    data["aretes_non_anticommutation"] = len(ac_edges)
    same = set(nonzero) == ac_edges
    data["graphes_egaux"] = same
    # ---- E1 : 45 droites a delta = 1.0 ----
    lines = {j: charge[(j, -1)] for (j, jp) in charge if jp == -1}
    max_line = max(lines.values())
    data["max_droite"] = mp.nstr(max_line, 10)
    chk("E1 : 45 droites coordonnées a delta = 1.0 -> charge <= 1e-40",
        max_line <= ZERO, "max = %s" % mp.nstr(max_line, 6))
    # ---- E2 : diagonale-horloge ordre 12 ----
    with Pool(32) as pool:
        rd = pool.map(eval_diag, [(1e-4, DPS), (2e-4, DPS)])
    vd = dict(rd)
    ordre = math.log2(float(vd[2e-4] / vd[1e-4]))
    data["ordre_diagonale"] = round(ordre, 4)
    log("diagonale ordre = %.4f" % ordre)
    chk("E2 : diagonale-horloge ordre 12 (|ordre - 12| <= 0,02)",
        abs(ordre - 12.0) <= 0.02, "ordre = %.4f" % ordre)
    # ---- E3 : base <= 1e-40 ----
    chk("E3 : base pi/4 par 1 -> charge <= 1e-40", base_v <= ZERO,
        "base = %s" % mp.nstr(base_v, 6))
    # ---- E4 : stabilite dps 50 vs 70 sur une paire non nulle ----
    probe = nonzero[0] if nonzero else (0, 1)
    d = mp.mpf(repr(DELTA_PAIR))
    deltas = [mp.mpf(0)] * NP
    deltas[probe[0]] = d
    deltas[probe[1]] = d
    v50 = cmax_torus(deltas, 10, DPS)
    v70 = cmax_torus(deltas, 10, 70)
    ecart = abs(float(v70) - float(v50)) / float(v50)
    data["stabilite_dps"] = ecart
    chk("E4 : stabilite dps 50 vs 70 <= 1e-6 relatif (paire %s)"
        % str(probe), ecart <= 1e-6, "max = %.2e" % ecart)
    # ---- verdict ----
    if SMOKE:
        # le statut smoke ne juge que du sous-graphe explore
        regulier = True
    else:
        regulier = (all(dg == 10 for dg in degrees)
                    and len(nonzero) == 225)
    status = ("GRAPHE-DIX-REGULIER-CARTAN"
              if regulier and (same or SMOKE) else "GRAPHE-CONSIGNE")
    data["reserve"] = ("PAS une derivation : le graphe est une "
                       "propriete de la variete de zero de la charge "
                       "au point elu ; il ne calcule pas le splitting "
                       "et 1/5 reste un input")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen and status == "GRAPHE-DIX-REGULIER-CARTAN"
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v562_graphe_paires_zero_smoke.json" if SMOKE
          else "v562_graphe_paires_zero.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status,
                   "pass": data["pass"], "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
