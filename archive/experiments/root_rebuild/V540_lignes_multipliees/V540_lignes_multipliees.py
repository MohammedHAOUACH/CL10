#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V540 - lignes-multipliees (programme mecanisme, piste 3/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 125e experience ; reservations
review/pre_registrations_root.md, V540).

§10.1 publié : « the 17 factors of the neutrino ladder are 17 radiative
insertions on different lines, and amplitudes on different lines
multiply ». La structure « 17 lignes qui multiplient » est-elle la
source du splitting m_H/m_B = 1,061017 +- 0,000932 ?

MESURE (liste figée à l'inscription, aucune autre valeur) : L = 17 ;
w dans {F_4, F_8, F_12 (json V209 certified pi/4@1e-8), rho - 1,
1/(16pi), 3/(16pi)} (6 valeurs) ; pour chaque w : (1+w)^L, (1+w)^(-L),
somme_k C(L,k) w^k/k! (k <= L), et C(L,k) w^k pour k <= L ; chaque
valeur enregistrée. Test figé : une valeur dans la fenêtre.
"""
import json
import math
import os
import sys
import time
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V540_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

L = 17
SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA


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
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                  else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["smoke"] = SMOKE
    data["duree_s"] = round(time.time() - T0, 1)
    jn = ("v540_lignes_multipliees_smoke.json" if SMOKE
          else "v540_lignes_multipliees.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- E1 garde : F_4/F_8/F_12 rejoues du json V209 <= 1e-12 ----
    cert = json.load(open(exp("V209_root_clock_degeneracy", "results",
                              "v209_root_clock_degeneracy.json")))
    cert = cert["data"]["certified"]["pi/4@1e-8"]
    F4, F8, F12 = cert["F_4"], cert["F_8"], cert["F_12"]
    e1 = (abs(F4 - 1.8299497975129482) <= 1e-12
          and abs(F8 - 1.6743581307078355) <= 1e-12
          and abs(F12 - 1.5319956611246426) <= 1e-12)
    data["e1_F"] = {"F_4": F4, "F_8": F8, "F_12": F12}
    chk("E1 : F_4 = %.13f, F_8 = %.13f, F_12 = %.13f rejoues du json "
        "V209 (certified pi/4@1e-8) <= 1e-12" % (F4, F8, F12), e1)

    # ---- E2 garde : 17 = exposant certifie du ladder neutrino ----
    ledger = open(os.path.join(ROOT, "doc", "facts_ledger.md"),
                  encoding="utf-8").read()
    lit17 = ("m_\\nu = M_P(1/16\\pi)^{2\\times10-3} = M_P(1/16\\pi)^{17}"
             in ledger)
    j126 = json.load(open(exp("V126_loop_enumeration", "results",
                              "v126_loop_enumeration.json")))
    l17 = j126["data"]["ladder"]["ladder_17_factor"]
    e2 = lit17 and l17 > 0
    data["e2_17"] = {"ledger_litteral_exposant_17": lit17,
                     "v126_ladder_17_factor": l17}
    chk("E2 : 17 certifie — litteral ledger (m_nu = M_P(1/16pi)^17, "
        "entree cl10.neutrino) %s ; champ ladder_17_factor json V126 = "
        "%.4e" % (lit17, l17), e2)

    # ---- E3 garde E_false : (1 + 1/(16pi))^17 hors fenetre ----
    LOOP = 1.0 / (16.0 * math.pi)
    v3 = (1.0 + LOOP) ** L
    e3 = not (FEN_LO <= v3 <= FEN_HI)
    data["e3"] = v3
    chk("E3 : E_false — (1 + 1/(16pi))^17 = %.6f HORS fenetre [%.6f ; "
        "%.6f] — la garde passe si c'est vrai" % (v3, FEN_LO, FEN_HI),
        e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : balayage fige (6 valeurs w, 4 familles de quantites) ----
    rho = json.load(open(exp("V312_quaternionic_loop_ladder", "results",
                             "v312_quaternionic_loop_ladder.json"))
                    )["data"]["ladder_runs"]["0"]["pi*3/4"]["rho"]
    wvals = {"F_4": F4, "F_8": F8, "F_12": F12, "rho-1": rho - 1.0,
             "1/(16pi)": LOOP, "3/(16pi)": 3.0 * LOOP}
    hits = []
    table = {}
    for wn, w in wvals.items():
        row = {}
        row["(1+w)^L"] = (1.0 + w) ** L
        row["(1+w)^-L"] = (1.0 + w) ** (-L)
        row["sum C(L,k) w^k/k!"] = sum(
            comb(L, k) * w ** k / math.factorial(k) for k in range(L + 1))
        row["C(L,k) w^k"] = [comb(L, k) * w ** k for k in range(L + 1)]
        for q, v in row.items():
            vs = v if isinstance(v, list) else [v]
            for k, x in enumerate(vs):
                lab = "%s[%s]" % (wn, q if not isinstance(v, list)
                                  else "%s,k=%d" % (q, k))
                if FEN_LO <= x <= FEN_HI:
                    hits.append({"valeur": lab, "x": x})
        table[wn] = row
        log("%s : (1+w)^17 = %.6f ; (1+w)^-17 = %.6f ; somme = %.6f"
            % (wn, row["(1+w)^L"], row["(1+w)^-L"],
               row["sum C(L,k) w^k/k!"]))
    data["t1_table"] = table
    data["t1_hits"] = hits
    t1 = bool(hits)
    chk("T1 : %d valeur(s) dans la fenetre 1,061017 +- 0,000932 — %s"
        % (len(hits), hits if hits else "AUCUNE"), True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "LIGNES-MULTIPLIEES-DANS-FENETRE" if t1
              else "LIGNES-MULTIPLIEES-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
