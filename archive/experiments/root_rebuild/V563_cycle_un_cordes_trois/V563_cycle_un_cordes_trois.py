#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V563 - cycle-un-cordes-trois (booking 2026-11-26, ordre auteur
« fais tout pour une derivation complete, ne t'arrete pas avant de
finir, budget illimite » ; 148e experience ; reservations
review/pre_registrations_root.md, V563).

V562 consigne : le graphe des paires de plans qui rompent le zero de
Cartan a pi/4 (delta = 1.0) est K_10,10 sur 20 plans actifs + 25
isoles. Les 45 plans sont les bivecteurs 1j H_a H_b des 10 directions
Clifford (V206 l.102). Identification (pilote consigne a
l'inscription) : A = cycle hamiltonien d'etape 1 ; B = cordes d'etape
3 modulo 10 ; C = 25 cordes restantes (etapes 2, 4, 5). Le « 3 » de
l'exposant 3/4 (entier de boucle, V541) apparait comme le pas des
cordes B.

MESURE (figee) : identification combinatoire sur donnees certifiees +
json officiel V562 (aucune mesure mpmath nouvelle) ; garde (1) : la
formule des bivecteurs reproduit les 45 matrices PLANES a 1e-12.

STATUTS bookes : CYCLE-UN-CORDES-TROIS ou COMBINATOIRE-CONSIGNE
(rouge consigne). RESERVE bookee : PAS une derivation.
"""
import importlib.util
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V563_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

_spec6 = importlib.util.spec_from_file_location(
    "V206", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor", "V206_clock_tension",
                         "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from cl10 import clifford as CL


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "ECHEC", name))
    return bool(ok)


def main():
    log("SMOKE=%s" % SMOKE)
    jpath = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V562_graphe_paires_zero", "results",
                         "v562_graphe_paires_zero.json")
    v562 = json.load(open(jpath))
    edges = [tuple(e) for e in v562["data"]["paires_non_nulles"]]
    degrees = v562["data"]["degrees"]
    # ---- (a) table des bivecteurs depuis les generateurs certifies ----
    H = [np.asarray(h.get() if hasattr(h, "get") else h,
                     dtype=np.complex128) for h in CL.generators()]
    pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
    biv = [1j * (H[a] @ H[b]) for (a, b) in pairs]
    ecart = max(float(np.max(np.abs(biv[k] - np.asarray(
        V206.PLANES[k], dtype=np.complex128)))) for k in range(45))
    chk("E1 : la formule 1j H_a H_b reproduit les 45 PLANES <= 1e-12",
        ecart <= 1e-12, "max = %.2e" % ecart)
    # ---- (b) classes A, B, C depuis le json officiel V562 ----
    nb = {}
    for (i, j) in edges:
        nb.setdefault(i, set()).add(j)
        nb.setdefault(j, set()).add(i)
    act = sorted(nb)
    A = [i for i in act if i < min(nb[i]) or all(
        j in act and (i < min(nb[i]) or True) for j in nb[i])]
    # 2-coloration BFS du graphe non nul
    color = {}
    stack = [act[0]]
    color[act[0]] = 0
    bip = True
    while stack:
        v = stack.pop()
        for w in nb[v]:
            if w in color:
                if color[w] == color[v]:
                    bip = False
            else:
                color[w] = 1 - color[v]
                stack.append(w)
    A = sorted(v for v in color if color[v] == 0)
    B = sorted(v for v in color if color[v] == 1)
    C = [i for i in range(45) if i not in color]
    data["A"] = [list(pairs[i]) for i in A]
    data["B"] = [list(pairs[i]) for i in B]
    data["C"] = [list(pairs[i]) for i in C]
    log("A = %s" % data["A"])
    log("B = %s" % data["B"])
    # ---- (c) A == cycle etape 1 ; B == cordes etape 3 mod 10 ----
    cyc = {frozenset((i, (i + 1) % 10)) for i in range(10)}
    Ap = {frozenset(pairs[i]) for i in A}
    is_cycle1 = Ap == cyc
    chords3 = {frozenset((i, (i + 3) % 10)) for i in range(10)}
    Bp = {frozenset(pairs[i]) for i in B}
    is_chords3 = Bp == chords3
    steps_C = sorted({min((p[1] - p[0]) % 10, (p[0] - p[1]) % 10)
                      for p in data["C"]})
    data["etapes_C"] = steps_C
    data["A_cycle_etape_1"] = bool(is_cycle1)
    data["B_cordes_etape_3"] = bool(is_chords3)
    # ---- (d) K_10,10 : biparti complet, 100 aretes, 0 triangle ----
    complete = all(w in nb[v] for v in A for w in B)
    n_tri = 0
    for (i, j) in edges:
        n_tri += len(nb[i] & nb[j])
    n_tri //= 6
    k1010 = (bip and complete and len(edges) == 100 and n_tri == 0
             and all(dg in (0, 10) for dg in degrees))
    data["K_10_10"] = bool(k1010)
    chk("E2 : graphe des paires non nulles = K_10,10 (biparti complet, "
        "100 aretes, 0 triangle, degrees 10/0)", k1010,
        "aretes = %d, triangles = %d" % (len(edges), n_tri))
    # ---- gardes bookees ----
    part = (len(A) == 10 and len(B) == 10 and len(C) == 25
            and len(set(A) | set(B) | set(C)) == 45)
    chk("E3 : |A| = |B| = 10, |C| = 25, partition des 45 plans", part)
    dirA = {i: [] for i in range(10)}
    for (a, b) in data["A"]:
        dirA[a].append(b)
        dirA[b].append(a)
    seen = {0}
    stack = [0]
    while stack:
        v = stack.pop()
        for w in dirA[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    connexe = (len(seen) == 10
               and all(len(dirA[v]) == 2 for v in range(10)))
    chk("E4 : A est un cycle hamiltonien sur les 10 directions "
        "(degre 2, connexe)", connexe and is_cycle1)
    trans = chords3 == {frozenset(((i + 1) % 10, ((i + 1) % 10 + 3) % 10))
                        for i in range(10)}
    chk("E5 : B = orbite des cordes d'etape 3 par translation de 1 "
        "modulo 10", trans and is_chords3)
    # ---- verdict ----
    ok_all = (ecart <= 1e-12 and part and connexe and is_cycle1
              and is_chords3 and k1010 and trans)
    status = "CYCLE-UN-CORDES-TROIS" if ok_all else "COMBINATOIRE-CONSIGNE"
    data["reserve"] = ("PAS une derivation : la combinatoire du zero "
                       "est une propriete de la structure au point elu ; "
                       "le splitting n'est pas calcule et 1/5 reste un "
                       "input")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen and ok_all
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v563_cycle_un_cordes_trois_smoke.json" if SMOKE
          else "v563_cycle_un_cordes_trois.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status,
                   "pass": data["pass"], "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
