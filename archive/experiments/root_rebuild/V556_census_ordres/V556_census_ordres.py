#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V556 - census-ordres (programme relecture ; 141e experience ;
booking 2026-11-25, ordre auteur « le jury a ajoute un fichier md de
review, corrige les remarques pertinentes » ; reservations
review/pre_registrations_root.md, V555-V556 ; machinerie V131 recopiee).

Reponse a la condition M3 du rapport de relecture : l'ordre canonique des
45 facteurs, input central, recoit un census. FAMILLE FIGEE A
L'INSCRIPTION (299 ordres) : canonique (1) ; rotations cyclicales (44) ;
renversement (1) ; transpositions adjacentes (44) ; renversements
d'etapes (9 blocs de 5 renverses en interne) ; melanges aleatoires
amores rng(556) (200).

Pour chaque ordre : err8 = max|U(pi/4)^8 - I| (fermeture d'ordre 8),
errw = max|U(pi/2) - w| (identite U(pi/2) = w), err4 = max|U(pi/2)^4 - I|.

CORRECTION consignee a l'inscription : la phrase du papier « the identity
U(pi/2)=w itself fails at 9.797174393178828e-16 under the same shuffles »
est fausse telle quelle — 9,8e-16 est le plancher machine, l'identite
TIENT (V131 ordering_shuffle_max_err). Le census generalise.

Statuts bookes : CENSUS-ORDRE-ISOLE (un seul ordre ferme a pi/4 — le
canonique — et errw <= 1e-9 pour toute la famille) / CENSUS-ORDRE-
FAMILLE (au moins un ordre non canonique ferme a pi/4).
E_false bookees (attendu FAUX) : (1) un ordre non canonique ferme a
pi/4 ; (2) U(pi/2)=w echoue pour un ordre (errw > 1e-9) ; (3) le
canonique ne rejoue pas les ancres V131.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V556_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

sys.path.insert(0, ROOT)
from cl10 import clifford, engine as E  # noqa: E402

I32 = np.eye(32, dtype=np.complex128)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V556_census_ordres", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v556_census_ordres%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


def U_ordered(planes, order, g):
    """Machinerie V131 l.104-110 recopiee : prod (cos g I - i sin g T)."""
    U = I32.copy()
    c, s = math.cos(g), math.sin(g)
    for k in order:
        T = planes[k]
        U = U @ (c * I32 - 1j * s * T)
    return U


def family():
    """Famille figee a l'inscription (299 ordres indexes 0..44)."""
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


def main():
    # ---- T0 : ancres V131 recopiees ----
    v131 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "algebra_root",
        "V131_algebraic_closure", "results",
        "v131_algebraic_closure.json")))
    an_u8 = v131["data"]["quantized_step_pi_4"]["U8_minus_I"]
    an_w = v131["data"]["theorem_U_pi_2_equals_w"]["ordering_shuffle_max_err"]
    an_brk = v131["data"]["quantized_step_pi_4"]["shuffle_breaks_order8_max_err"]
    chk("T0 : ancres V131 presentes (U8_minus_I %.15e, shuffle_w %.15e, "
        "break %.16e) ? %s"
        % (an_u8, an_w, an_brk,
           "VRAI" if an_u8 == 4.96228316402096e-15
           and an_w == 9.797174393178828e-16
           and an_brk == 1.0000000000000009 else "FAUX"),
        an_u8 == 4.96228316402096e-15
        and an_w == 9.797174393178828e-16
        and an_brk == 1.0000000000000009)

    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    planes = [1j * (gens[a] @ gens[b])
              for a in range(10) for b in range(a + 1, 10)]
    w = I32.copy()
    for a in range(10):
        w = w @ gens[a]

    fam = family() if not SMOKE else (
        [("canonique", list(range(45)))]
        + [("rotation_%d" % r, list(np.roll(np.arange(45), r)))
           for r in (1, 7, 23)]
        + [("renverse", list(range(44, -1, -1)))]
        + [("melange_%d" % j, [int(x) for x in
                               np.random.default_rng(556).permutation(45)][:45])
           for j in range(3)])

    table = []
    for name, order in fam:
        U4 = U_ordered(planes, order, math.pi / 2)
        errw = float(np.abs(U4 - w).max())
        err4 = float(np.abs(np.linalg.matrix_power(U4, 4) - I32).max())
        Up = U_ordered(planes, order, math.pi / 4)
        err8 = float(np.abs(np.linalg.matrix_power(Up, 8) - I32).max())
        table.append({"ordre": name, "err8": err8, "errw": errw,
                      "err4": err4})
        if len(table) % 50 == 0:
            log("%d/%d ordres juges" % (len(table), len(fam)))

    canon = table[0]
    ok_c = (canon["err8"] <= an_u8 * (1 + 1e-6) and canon["errw"] <= 1e-9)
    chk("T1 : le canonique rejoue les ancres V131 (err8 %.3e <= %.3e, "
        "errw %.3e) ? %s" % (canon["err8"], an_u8, canon["errw"],
                             "VRAI" if ok_c else "FAUX"), ok_c)

    fermetures = [t["ordre"] for t in table if t["err8"] < 1e-9]
    noncanon = table[1:]
    err8_nc_min = min(t["err8"] for t in noncanon)
    err8_nc_max = max(t["err8"] for t in noncanon)
    errw_max = max(t["errw"] for t in table)
    isole = (fermetures == ["canonique"])
    w_tient = errw_max <= 1e-9
    chk("T2 : un seul ordre ferme a pi/4 (le canonique) sur %d ordres ? %s "
        "(fermetures: %s ; err8 non canonique min %.3e max %.3e)"
        % (len(table), "VRAI" if isole else "FAUX",
           ",".join(fermetures) if fermetures else "aucune",
           err8_nc_min, err8_nc_max), isole)
    chk("T3 : U(pi/2) = w tient pour TOUTE la famille (errw max %.3e <= "
        "1e-9) ? %s" % (errw_max, "VRAI" if w_tient else "FAUX"), w_tient)

    data["census"] = {"n_ordres": len(table),
                      "familles": {"canonique": 1,
                                   "rotations": 44 if not SMOKE else 3,
                                   "renverse": 1,
                                   "adjacentes": 44 if not SMOKE else 0,
                                   "etapes": 9 if not SMOKE else 0,
                                   "melanges": 200 if not SMOKE else 3},
                      "fermetures_pi4": fermetures,
                      "err8_noncanonique_min": err8_nc_min,
                      "err8_noncanonique_max": err8_nc_max,
                      "errw_max_famille": errw_max,
                      "err8_canonique": canon["err8"],
                      "errw_canonique": canon["errw"],
                      "table": table if SMOKE else table}

    # ---- E_false bookees (attendu FAUX) ----
    nc_close = [t for t in noncanon if t["err8"] < 1e-9]
    chk("E_false(1) : un ordre non canonique ferme a pi/4 ? %s "
        "(attendu FAUX)" % ("VRAI" if nc_close else "FAUX"), not nc_close)
    chk("E_false(2) : U(pi/2)=w echoue pour un ordre (errw > 1e-9) ? %s "
        "(attendu FAUX)" % ("VRAI" if not w_tient else "FAUX"), w_tient)
    chk("E_false(3) : le canonique ne rejoue pas les ancres V131 ? %s "
        "(attendu FAUX)" % ("VRAI" if not ok_c else "FAUX"), ok_c)

    status = ("CENSUS-ORDRE-ISOLE" if isole and w_tient
              else "CENSUS-ORDRE-FAMILLE")
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status if all(c["pass"] for c in checks) else "T0-GARDE-ECHEC")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
