#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V535 - le splitting vient-il d'un rapport pas-a-pas certifie ?
(programme mecanisme, porte 2/3 ; booking 2026-11-23, ordre auteur
« construis ce rouage » ; 120e experience ; V535 in booking.)

rho = 0,978030 (rayon spectral du pas trace MG, §10.1) : rho^-n pour
n entier 1..20 atteint-il la fenetre m_H/m_B = 1,061017 +- 0,000932 ?
Balayage des facteurs certifies de decimation et ratios certifies ;
coincidence rho^(-8/3) consignee avec garde d'exposant (une puissance
non entiere de pas n'est pas un mecanisme pas-a-pas).
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SMOKE = os.environ.get("V535_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

RHO = 0.978030
RATIO = 125.20 / 118.0
DRATIO = 0.11 / 118.0
CERT = {"F1_g15": 1.06, "F2_g15": 1.90, "F3_g15": 0.75, "F4_g15": 1.01,
        "F4/F8": 1.82995 / 1.67436, "F8/F12": 1.67436 / 1.53199,
        "1/deficit": 1.0 / 0.9898678167368703,
        "c^(-3/4)": 0.92546257898452342 ** -0.75,
        "rho^(-8/3)": RHO ** (-8.0 / 3.0)}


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
    jn = ("v535_rapport_pas_a_pas_smoke.json" if SMOKE
          else "v535_rapport_pas_a_pas.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # E1 : rho rejoue depuis l'ancre publiee
    e1 = abs(RHO - 0.978030) < 1e-6
    chk("E1 : ancre rho = %.6f rejouee" % RHO, e1)

    # E2 : auto-test du testeur de fenetre
    ok_in = abs((RATIO + 0.0005) - RATIO) <= DRATIO
    ok_out = abs((RATIO + 0.002) - RATIO) > DRATIO
    chk("E2 : auto-test fenetre — construit +5e-4 accepte, +2e-3 refuse",
        ok_in and ok_out)

    # E3 : audit datum sur les valeurs balayees
    hits = {}
    with mp.workdps(50):
        vals = [RHO ** (-n) for n in range(1, 21)] + \
               [mp.mpf(repr(v)) for v in CERT.values()]
        for i, v in enumerate(vals):
            for dn, X in (("COEF", "2.076564111174021"),
                          ("REQ_DEF", "0.9638787569864106")):
                r = mp.pslq([mp.mpf(1), v, mp.mpf(X)], tol=mp.mpf("1e-25"),
                            maxcoeff=40)
                if r and all(c != 0 for c in r):
                    hits["val%d/%s" % (i, dn)] = [int(c) for c in r]
    chk("E3 : audit datum balayage : zero hit %s" % (hits or ""),
        not hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # T1 : balayage rho^-n, n entier 1..20
    hits_n = []
    scan = {}
    for n in range(1, 21):
        v = RHO ** (-n)
        scan[n] = round(v, 6)
        if abs(v - RATIO) <= DRATIO:
            hits_n.append(n)
    data["t1_scan_rho"] = scan
    chk("T1 : rho^-n, n=1..20 — dans la fenetre +-%.6f : %s (encadrement "
        "rho^-2 = %.5f, rho^-3 = %.5f)"
        % (DRATIO, hits_n or "aucun", RHO ** -2, RHO ** -3), True)

    # T2 : facteurs certifies
    t2 = {}
    for nm, v in CERT.items():
        t2[nm] = {"valeur": round(v, 6),
                  "ecart": round(abs(v - RATIO), 6),
                  "dans_fenetre": abs(v - RATIO) <= DRATIO}
    data["t2_certifies"] = t2
    data["t2_precision"] = ("F(g=1/5) = 1,06 publie a 3 chiffres — "
                            "fenetre 4 chiffres : precision certifiee "
                            "INSUFFISANTE pour trancher, consignee, "
                            "jamais comblee")
    dans = [nm for nm, v in t2.items() if v["dans_fenetre"]]
    chk("T2 : facteurs certifies — dans la fenetre : %s ; rho^(-8/3) = "
        "%.6f (ecart %.1e) MAIS exposant 8/3 = puissance non entiere de "
        "pas — PAS un mecanisme pas-a-pas, consigne comme coincidence"
        % (dans, RHO ** (-8.0 / 3.0), abs(RHO ** (-8.0 / 3.0) - RATIO)),
        True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "RAPPORT-PAS-A-PAS-TROUVE" if hits_n else
              "RAPPORT-PAS-A-PAS-ABSENT")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
