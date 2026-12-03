#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V570 - spectre-robuste-miroir-79 (ordre auteur « execute le plan
pour arriver a un theoreme qui decrit la physique du monde reel en
LEAN » ; 155e experience ; reservation review/pre_registrations_root.md,
V570 ; machinerie V556 recopiee, aucune GPU).

Le livre spectral de l'horloge fermee (10, 6, 10, 6) est decide au noyau
pour le SEUL ordre canonique (LEAN/CL10/Step.lean, power_sum_values et
phase_multiplicities). Cette experience juge sa robustesse a l'unique
entree combinatoire du modele : sur les 79 fermetures bookees de V556
(`fermetures_pi4`), le miroir `±` (valeur propre avec son image
conjugee — le pair particule-antiparticule du Theoreme 5) tient-il
rangee par rangee, et quelles multiplicites survivent ?

LIVRES BOOKES A L'INSCRIPTION (sonde interpretee 2026-12-03) :
  B_A (0,10,0,6,0,6,0,10)  53 ranges = exactement {canonique} +
      {rotation_1..44} + {renverse} + {adjacent_8,16,23,29,34,38,41}
  B_B (4,4,4,4,4,4,4,4)    15 ranges
  B_C (4,3,4,5,4,5,4,3)     2 (etape_8, melange_73)
  B_D (8,0,8,0,8,0,8,0)     1 (melange_21 — la fermeture anticipee
                               d'ordre 4 de closure_order_four_count)
  B_E (0,8,0,8,0,8,0,8)     6
  B_F (4,2,4,6,4,6,4,2)     2
Aucun melange ferme ne porte B_A ; le miroir ± tient sur les 79.

Statuts bookes : MIROIR-ROBUSTE-LIVRES-6 (six gardes vertes) /
MIROIR-BRISE (T2 echoue — finding majeur consigne) /
MESURE-HORS-CADRE (T1 echoue, la famille ne se rejoue pas, rouge).
E_false bookees (attendu FAUX) : (1) une fermeture brise le miroir ;
(2) un melange ou une etape ferme avec B_A ; (3) les tailles sortent
de [53,15,2,1,6,2] ; (4) plus d'une range d'ordre 4.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V570_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

sys.path.insert(0, ROOT)
from cl10 import clifford, engine as E  # noqa: E402

I32 = np.eye(32, dtype=np.complex128)
Z8 = np.exp(1j * np.pi * np.arange(8) / 4)
STRUCTURED = (["canonique", "renverse"]
              + ["rotation_%d" % r for r in range(1, 45)]
              + ["adjacent_%d" % i
                 for i in (8, 16, 23, 29, 34, 38, 41)])
BOOKS_ANCRE = {
    "B_A": [0, 10, 0, 6, 0, 6, 0, 10],
    "B_B": [4, 4, 4, 4, 4, 4, 4, 4],
    "B_C": [4, 3, 4, 5, 4, 5, 4, 3],
    "B_D": [8, 0, 8, 0, 8, 0, 8, 0],
    "B_E": [0, 8, 0, 8, 0, 8, 0, 8],
    "B_F": [4, 2, 4, 6, 4, 6, 4, 2],
}
SIZES_ANCRE = [53, 15, 2, 1, 6, 2]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V570_census_spectral", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v570_census_spectral%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


def U_ordered(planes, order, g):
    """Machinerie V556 l.79-85 recopiee : prod (cos g I - i sin g T)."""
    U = I32.copy()
    c, s = math.cos(g), math.sin(g)
    for k in order:
        U = U @ (c * I32 - 1j * s * planes[k])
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


def book_of(ev):
    """Multiplicites aux 8 racines (arret |ev - zeta^m| <= 1e-12) :
    retourne (comptes m=0..7, max de l'ecart d'arrondi)."""
    idx = np.abs(ev[:, None] - Z8[None, :]).argmin(axis=1)
    err = float(np.abs(ev - Z8[idx]).max())
    return [int((idx == m).sum()) for m in range(8)], err


def main():
    # ---- T0 : ancres V556 relues de l'artefact officiel ----
    v556 = json.load(open(os.path.join(
        ROOT, "experiments", "root_rebuild",
        "V556_census_ordres", "results", "v556_census_ordres.json")))
    an_ferm = v556["data"]["census"]["fermetures_pi4"]
    an_err8 = v556["data"]["census"]["err8_canonique"]
    chk("T0 : ancres V556 presentes (79 fermetures bookees, "
        "err8_canonique %.15e) ? %s"
        % (an_err8, "VRAI" if (len(an_ferm) == 79 and an_ferm[0]
                               == "canonique"
                               and an_err8 == 4.96228316402096e-15)
           else "FAUX"),
        len(an_ferm) == 79 and an_ferm[0] == "canonique"
        and an_err8 == 4.96228316402096e-15)

    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    planes = [1j * (gens[a] @ gens[b])
              for a in range(10) for b in range(a + 1, 10)]

    fam = dict(family())
    noms = an_ferm if not SMOKE else an_ferm[:8]

    # ---- T1 : l'ensemble des fermetures se rejoue (noms compris) ----
    table = []
    for nm in noms:
        U = U_ordered(planes, fam[nm], math.pi / 4)
        err8 = float(np.abs(np.linalg.matrix_power(U, 8) - I32).max())
        ev = np.linalg.eigvals(U)
        book, err_round = book_of(ev)
        tr4 = complex(np.sum(ev ** 4))
        mirror = all(book[m] == book[(8 - m) % 8] for m in range(8))
        derr = float(abs(np.linalg.det(U) - 1.0))
        order4 = all(m % 2 == 0 or book[m] == 0 for m in range(8))
        table.append({"ordre": nm, "err8": err8, "book": book,
                      "err_round": err_round, "mirror_pm": mirror,
                      "tr_S4_re": tr4.real, "det_err": derr,
                      "ordre4": order4})
    ferme_ok = all(t["err8"] < 1e-9 for t in table)
    chk("T1 : les %d fermetures bookees se rejouent (err8 < 1e-9 "
        "rangee par rangee) ? %s" % (len(table), "VRAI" if ferme_ok
                                     else "FAUX"), ferme_ok)

    # ---- T2 : racines huitiemes + miroir ± rangee par rangee ----
    racines = all(t["err_round"] <= 1e-12 for t in table)
    miroir = all(t["mirror_pm"] for t in table)
    chk("T2 : sur les %d ranges, toute valeur propre est une racine "
        "huitieme a 1e-12 (max %.3e) ET le miroir ± est exact sur les "
        "comptes ? %s" % (len(table),
                          max(t["err_round"] for t in table),
                          "VRAI" if (racines and miroir) else "FAUX"),
        racines and miroir)

    # ---- T3 : six livres, tailles bookees, canonique = B_A ----
    buckets = {}
    for t in table:
        buckets.setdefault(tuple(t["book"]), []).append(t["ordre"])
    sizes = sorted((len(v) for v in buckets.values()), reverse=True)
    canon_book = table[0]["book"] if noms[0] == "canonique" else None
    t3 = (len(buckets) == 6 and sizes == sorted(SIZES_ANCRE, reverse=True)
          and canon_book == BOOKS_ANCRE["B_A"])
    chk("T3 : exactement 6 livres, tailles %s = %s bookees, canonique "
        "= B_A ? %s" % (sizes, SIZES_ANCRE, "VRAI" if t3 else "FAUX"), t3)

    # ---- T4 : B_A = exactement les 53 fermetures structurelles ----
    rows_A = sorted(buckets.get(tuple(BOOKS_ANCRE["B_A"]), []))
    t4 = rows_A == sorted(STRUCTURED)
    chk("T4 : les ranges B_A = exactement {canonique, 44 rotations, "
        "renverse, 7 adjacentes qui commutent} (%d ranges), aucun "
        "melange_/etape_ en B_A ? %s" % (len(rows_A),
                                         "VRAI" if t4 else "FAUX"), t4)

    # ---- T5 : une seule range d'ordre 4, Tr(S^4) = +32 ----
    rows4 = [t for t in table if t["ordre4"]]
    canon_tr4 = table[0]["tr_S4_re"]
    t5 = (len(rows4) == 1 and rows4[0]["ordre"] == "melange_21"
          and abs(rows4[0]["tr_S4_re"] - 32.0) <= 1e-9
          and abs(canon_tr4 + 32.0) <= 1e-9)
    chk("T5 : une seule fermeture anticipee d'ordre 4 (melange_21, "
        "Tr(S^4) = +32 a 1e-9 ; canonique -32) ? %s"
        % ("VRAI" if t5 else "FAUX"), t5)

    # ---- T6 : det = 1 sur les 79 ----
    derr_max = max(t["det_err"] for t in table)
    chk("T6 : |det U - 1| <= 1e-10 sur les %d ranges (max %.3e) ? %s"
        % (len(table), derr_max, "VRAI" if derr_max <= 1e-10 else "FAUX"),
        derr_max <= 1e-10)

    data["fermetures"] = noms
    data["table"] = table
    data["livres"] = [{"book": list(k), "n": len(v), "ranges": v}
                      for k, v in buckets.items()]
    data["tailles"] = sizes
    data["B_A_ranges"] = rows_A
    data["ordre4_range"] = rows4[0]["ordre"] if rows4 else None
    data["err8_max_fermees"] = max(t["err8"] for t in table)
    data["err_round_max"] = max(t["err_round"] for t in table)
    data["det_err_max"] = derr_max

    # ---- E_false bookees (attendu FAUX) ----
    brise = [t["ordre"] for t in table if not t["mirror_pm"]]
    chk("E_false(1) : une fermeture brise le miroir ± ? %s "
        "(attendu FAUX)" % ("VRAI" if brise else "FAUX"), not brise)
    accident_A = [nm for nm in rows_A
                  if nm.startswith("melange_") or nm.startswith("etape_")]
    chk("E_false(2) : un melange ou une etape ferme avec le livre "
        "canonique B_A ? %s (attendu FAUX)"
        % ("VRAI" if accident_A else "FAUX"), not accident_A)
    t3e = (len(buckets) != 6 or sizes != sorted(SIZES_ANCRE, reverse=True))
    chk("E_false(3) : le nombre de livres ou une taille sort du livre "
        "[53,15,2,1,6,2] ? %s (attendu FAUX)" % ("VRAI" if t3e else "FAUX"),
        not t3e)
    t4e = len(rows4) > 1
    chk("E_false(4) : plus d'une range ferme d'ordre 4 ? %s "
        "(attendu FAUX)" % ("VRAI" if t4e else "FAUX"), not t4e)

    status = "MIROIR-ROBUSTE-LIVRES-6"
    if not miroir:
        status = "MIROIR-BRISE"
    if not ferme_ok:
        status = "MESURE-HORS-CADRE"
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status if all(c["pass"] for c in checks) else "T0-GARDE-ECHEC")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
