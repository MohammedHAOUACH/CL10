#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V559 - plateau-cartan-fermeture (booking 2026-11-26, ordre auteur
« cherche encore la derivation, révolutionne, tu te rapproches » ;
144e experience ; reservations review/pre_registrations_root.md, V559).

La charge de Cartan du pas a l'ordre 10, C10(g) = max |Tr(C step(g)^10)|
sur les 5 generateurs (definition V206/V558), est recensee sur la
periode complete [0 ; 2pi) en grille 1e-4 (62 832 points, Pool 32).
Pilot consigne a l'inscription : elle ne tombe sous 1e-10 qu'aux 8
angles de fermeture {k pi/4}, avec un PLATEAU (runs contigus sous le
seuil, largeur >= 0,05) seulement a pi/4 et son miroir 5 pi/4 ; les 6
autres angles fermes sont des zeros ponctuels ; a 1/5, C10 = 6,97e-2.

STATUTS bookes : PLATEAU-CARTAN-UNIQUE (plateaux exactement {pi/4,
5 pi/4} = pi/4 mod pi, autres fermes ponctuels) ou PLATEAU-CARTAN-
CENSUS (multiplicite inattendue, rouge consigne). RESERVE bookee :
PAS une derivation - le plateau elit l'angle de fermeture ; 1/5 reste
un input ; la pente V557 garde sa reserve V541 ; le plateau ne
calcule pas le splitting, il nomme l'extremite de la secante.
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
SMOKE = os.environ.get("V559_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

PAS = 1e-3 if SMOKE else 1e-4
SEUIL = 1e-10
LARGEUR_MIN = 0.05

_spec6 = importlib.util.spec_from_file_location(
    "V206", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor", "V206_clock_tension",
                         "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "ECHEC", name))
    return bool(ok)


def c10(g):
    G = V206.step(g)
    M = np.linalg.matrix_power(G, 10)
    return max(abs(np.trace(C @ M)) for C in V206.CARTAN)


def block(gs):
    return [c10(g) for g in gs]


def main():
    log("SMOKE=%s PAS=%g" % (SMOKE, PAS))
    n = int(round(2 * math.pi / PAS))
    gs = [i * 2 * math.pi / n for i in range(n)]
    chk("T0 : grille periode complete [0 ; 2pi) = %d points (booke %d)"
        % (n, 62832 if not SMOKE else 6283),
        n == (6283 if SMOKE else 62832))
    # ---- E1 : recensement (Pool 32) ----
    chunks = [gs[i:i + 400] for i in range(0, n, 400)]
    with Pool(32) as pool:
        res = pool.map(block, chunks)
    ch = [x for r in res for x in r]
    data["n_points"] = n
    data["min_hors_plateau"] = repr(min(
        c for g, c in zip(gs, ch)
        if min(abs(g - k * math.pi / 4) for k in range(8)) > 1e-3))
    low = [(g, c) for g, c in zip(gs, ch) if c < SEUIL]
    runs = []
    pas_reel = gs[1] - gs[0]
    for g, c in low:
        if runs and abs(g - runs[-1][-1] - pas_reel) < 1e-12:
            runs[-1].append(g)
        else:
            runs.append([g])
    plateaux = [r for r in runs if (r[-1] - r[0]) >= LARGEUR_MIN]
    centres = sorted(0.5 * (r[0] + r[-1]) for r in plateaux)
    data["plateaux"] = [{"centre": repr(c), "largeur": r[-1] - r[0]}
                        for r, c in zip(
                            sorted(plateaux, key=lambda r: r[0]),
                            centres)]
    data["n_runs_total"] = len(runs)
    log("runs sous seuil: %d, plateaux: %d %s" % (
        len(runs), len(plateaux), [round(c / math.pi, 4) for c in centres]))
    # plateaux attendus : pi/4 et 5 pi/4 (miroir) ; centres a 1e-3 pres
    attends = [math.pi / 4, 5 * math.pi / 4]
    plateaux_ok = (len(plateaux) == 2
                   and all(min(abs(c - a) for a in attends) < 1e-3
                           for c in centres))
    ponctuels_ok = True
    if not SMOKE:
        for k in range(8):
            a = k * math.pi / 4
            if any(abs(c - a) < 1e-3 for c in attends):
                continue
            near = [g for g, _ in low if abs(g - a) < 10 * PAS]
            if not near:
                ponctuels_ok = False
            elif max(near) - min(near) >= LARGEUR_MIN:
                ponctuels_ok = False
    else:
        data["ponctuels_non_juges_smoke"] = True
    chk("E1 : plateaux exactement {pi/4, 5 pi/4} (miroir)"
        + (" et 6 autres angles fermes ponctuels" if not SMOKE else
           " (ponctuels non juges a grille 1e-3, smoke)"),
        plateaux_ok and ponctuels_ok,
        "centres = %s" % [round(c / math.pi, 4) for c in centres])
    # ---- E2 : ordre du zero a pi/4 (fit log-log, consigne) ----
    import numpy as _np
    deltas = [0.05, 0.06, 0.07, 0.08, 0.09]
    vals = [c10(math.pi / 4 + d) for d in deltas]
    ok_fit = all(v > 1e-13 for v in vals)
    if ok_fit:
        A = _np.column_stack([_np.log(deltas), _np.ones(len(deltas))])
        (pente, _b) = _np.linalg.lstsq(
            A, _np.log(vals), rcond=None)[0]
    else:
        pente = float("nan")
    data["ordre_zero_pi4"] = round(float(pente), 3)
    data["ordre_zero_pts"] = [[repr(d), repr(v)]
                              for d, v in zip(deltas, vals)]
    chk("E2 : ordre du zero consigne par fit log-log (booke ~9 ; "
        "obtenu %.2f) - consigne, non juge" % pente,
        ok_fit and 6.0 <= pente <= 12.0, "pente = %.3f" % pente)
    # ---- E3 : symetrie C10(g) = C10(g + pi) ----
    echant = [gs[i] for i in range(0, n, max(1, n // 64))][:64]
    sym = max(abs(c10(g) - c10(g + math.pi)) for g in echant)
    chk("E3 : symetrie C10(g) = C10(g + pi) sur 64 points <= 1e-12",
        sym <= 1e-12, "max ecart = %.2e" % sym)
    # ---- E4 : 1/5 hors plateau + V558 rejoue ----
    c_fifth = c10(0.2)
    chk("E4 : C10(1/5) >= 1e-2 (l'horloge implantee n'est pas sur le "
        "plateau)", c_fifth >= 1e-2, "C10(1/5) = %.3e" % c_fifth)
    G45 = V206.step(math.pi / 4)
    M10 = np.linalg.matrix_power(G45, 10)
    trs = [abs(np.trace(C @ M10)) for C in V206.CARTAN]
    chk("T0-V558 : Tr(C step(pi/4)^10) au plancher machine (5/5 "
        "generateurs <= 1e-13)", max(trs) <= 1e-13,
        "max = %.2e" % max(trs))
    # ---- verdict ----
    status = ("PLATEAU-CARTAN-UNIQUE" if (plateaux_ok and ponctuels_ok)
              else "PLATEAU-CARTAN-CENSUS")
    data["reserve"] = ("PAS une derivation : le plateau elit l'angle "
                       "de fermeture (pi/4 mod pi, miroir 5 pi/4) ; "
                       "1/5 reste un input ; la pente V557 garde sa "
                       "reserve V541 ; le plateau nomme l'extremite "
                       "de la secante, ne calcule pas le splitting")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v559_plateau_cartan_fermeture_smoke.json" if SMOKE
          else "v559_plateau_cartan_fermeture.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
