#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V534 - signature factorielle du fonctionnel mot (programme mecanisme,
porte 1/3 ; booking 2026-11-23, ordre auteur « construis ce rouage » ;
119e experience ; reservations review/pre_registrations_root.md, V534).

Le rouage cherche doit calculer exp(3/16pi) — une exponentielle exige
des multiplicites factorielles mult(n) ~ c^n/n!. Le seul fonctionnel a
somme de mots certifie (§10.1) a : 3 eigenspaces du Casimir T.L de
32x45 -> 3^n mots ; 55 326 survivants sur 59 049 a n=10 ; mu = 2,981 ;
r = 0,2232. Jugement : croissance libre (puissance) ou factorielle.
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SMOKE = os.environ.get("V534_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

SURV10 = 55326
TOT10 = 3 ** 10
MU = 2.981
R_WORD = 0.2232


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
    jn = ("v534_mot_exponentiation_smoke.json" if SMOKE
          else "v534_mot_exponentiation.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # E1 : ancres rejouees
    e1 = (TOT10 == 59049 and abs(SURV10 / TOT10 - 0.9370) <= 1e-3
          and abs(MU ** 10 - SURV10) / SURV10 <= 0.02)
    data["e1"] = {"mu10": round(MU ** 10, 1), "surv10": SURV10,
                  "frac": round(SURV10 / TOT10, 4)}
    chk("E1 : ancres rejouees — 3^10 = %d ; survie %d/%d = %.4f ; "
        "mu^10 = %.0f vs %d (%.1f %%)"
        % (TOT10, SURV10, TOT10, SURV10 / TOT10, MU ** 10, SURV10,
           100 * abs(MU ** 10 - SURV10) / SURV10), e1)

    # E2 : auto-test du testeur factoriel
    def signature(mult_n, n):
        return (mult_n ** (1.0 / n))  # -> 0 si factorielle, borne sinon
    mult_fact = TOT10 / math.factorial(10)
    sig_f = signature(mult_fact, 10)
    sig_c = signature(SURV10, 10)
    e2 = sig_f < 1.0 < sig_c
    chk("E2 : auto-test — jeu factoriel construit lit %.3f (< 1), jeu "
        "certifie lit %.3f (> 1)" % (sig_f, sig_c), e2)

    # E3 : audit datum sur mu et r
    hits = {}
    with mp.workdps(50):
        for nm, X in (("COEF", "2.076564111174021"),
                      ("REQ_DEF", "0.9638787569864106")):
            for vn, v in (("mu", MU), ("r", R_WORD)):
                rr = mp.pslq([mp.mpf(1), mp.mpf(repr(v)), mp.mpf(X)],
                             tol=mp.mpf("1e-25"), maxcoeff=40)
                if rr and all(c != 0 for c in rr):
                    hits["%s/%s" % (vn, X)] = [int(c) for c in rr]
    chk("E3 : audit datum mu/r : zero hit %s" % (hits or ""), not hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # T1 : jugement factoriel vs puissance
    pred_fact_10 = TOT10 / math.factorial(10)
    facteur_ecart = SURV10 / pred_fact_10
    growth10 = SURV10 ** 0.1
    data["t1"] = {"mult10_factoriel_pred": pred_fact_10,
                  "mult10_certifie": SURV10,
                  "facteur_ecart": round(facteur_ecart, 1),
                  "croissance_10racine": round(growth10, 4),
                  "seuil_factoriel_10racine": round(
                      3.0 / math.factorial(10) ** 0.1, 4)}
    t1 = facteur_ecart > 1e5 and growth10 > 2.0
    chk("T1 : prediction factorielle a n=10 = %.4f mots vs %d certifies "
        "(facteur %.2e) ; 10-racine de la croissance = %.3f (seuil "
        "factoriel %.3f) — signature PUISSANCE"
        % (pred_fact_10, SURV10, facteur_ecart, growth10,
           3.0 / math.factorial(10) ** 0.1), t1)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "MOT-EXPONENTIEL" if not t1 else "MOT-PUISSANCE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
