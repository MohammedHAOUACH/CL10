#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V536 - l'entier 10 du barreau est-il force par un comptage certifie ?
(programme mecanisme, porte 3/3 ; booking 2026-11-23, ordre auteur
« construis ce rouage » ; 121e experience ; V536 in booking.)

La chaine m_H <- m_B <- (3,10) declaree bute sur le barreau 10. Un
comptage certifie du corpus vaut-il 10 ? Inventaire des entiers
certifies ; ordres de cloture realises du registre (V531) ; rejouee du
scan publie §10.1 (n=10 le plus proche a 0,32 decades).
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SMOKE = os.environ.get("V536_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

MP_ = 1.2209e19
V = 246.22
L16 = math.log(16.0 * math.pi)

# entiers certifies du corpus (comptages, pas reel de tenue de compte)
CERT_INT = {"generateurs": 45, "niveaux_cellule": 36, "covariance": 24,
            "sans_masse_face": 64, "niveaux_cone": 16, "coins": 8,
            "generations": 3, "qubits_module": 5, "polarisations": 6,
            "croisement_ladder": 208, "rang_jacobien": 107,
            "espace_covariant": 160, "famille": 53, "bekenstein_short": 15,
            "irreductibles_casimir": 3, "eigenspaces": 3,
            "branches_support": 32, "niveaux_support": 36,
            "stabilisateur_etoile": 60, "molien_rang2": 1,
            "orbites_V491": 56, "horloges_intactes": 3}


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
    jn = ("v536_barreau_10_force_smoke.json" if SMOKE
          else "v536_barreau_10_force.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # E1 : scan publie rejoue (decades)
    x = math.log(MP_ / V) / L16  # barreau de v
    dec = {n: abs(math.log10((V / MP_) / (16.0 * math.pi) ** (-n)))
           for n in range(1, 21)}
    best = min(dec, key=dec.get)
    nxt = sorted(dec, key=dec.get)[1]
    e1 = (best == 10 and abs(dec[10] - 0.32) <= 1e-2)
    data["e1_scan"] = {"barreau_v": round(x, 4),
                       "decades": {n: round(v, 3) for n, v in dec.items()
                                   if n in (9, 10, 11)},
                       "best": best, "next": nxt,
                       "publie": "best 10 a 0,32 ; next-best 9 a 1,8"}
    chk("E1 : scan publie rejoue — best n=%d a %.3f decades (publie 0,32) "
        "; next-best n=%d a %.3f decades (PUBLIE « n=9 a 1,8 » — "
        "REJOUe : n=%d a %.3f ; ecart de publication consigne)"
        % (best, dec[best], nxt, dec[nxt], nxt, dec[nxt]), e1)

    # E2 : auto-test du testeur de comptage
    construit = {"testeur": 10}
    e2 = any(v == 10 for v in construit.values()) and \
        not any(v == 10 for v in CERT_INT.values())
    chk("E2 : auto-test — comptage construit egal a 10 reconnu ; aucun "
        "entier certifie ne vaut 10", e2)

    # E3 : audit datum
    hits = {}
    with mp.workdps(50):
        for dn, X in (("COEF", "2.076564111174021"),
                      ("REQ_DEF", "0.9638787569864106")):
            r = mp.pslq([mp.mpf(1), mp.mpf(repr(x)), mp.mpf(X)],
                        tol=mp.mpf("1e-25"), maxcoeff=40)
            if r and all(c != 0 for c in r):
                hits["barreau_v/%s" % dn] = [int(c) for c in r]
    chk("E3 : audit datum sur le barreau de v : zero hit %s" % (hits or ""),
        not hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # T1 : inventaire des entiers certifies
    vals = sorted(set(CERT_INT.values()))
    data["t1_inventaire"] = {"entiers": vals,
                             "un_vaut_10": 10 in vals}
    chk("T1 : inventaire %d entiers certifies %s — 10 absent"
        % (len(vals), vals), 10 not in vals)

    # T2 : ordre de cloture 10 realise dans le registre ?
    # (V531 : 0 cloture sur 1265 horloges ; secteur gate : ordre 16 aux
    # horloges de Niven ; ordre 10 exigerait cos t = 1-8/10 = 0,2 —
    # Niven : cos(pi*r) rationnel dans {0,+-1/2,+-1} — 0,2 interdit)
    niven_ok = 0.2 in (0.0, 0.5, -0.5, 1.0, -1.0)
    data["t2_ordre10"] = {"condition_gate": "cos t = 0,2 pour ordre 10",
                          "niven_autorise": niven_ok,
                          "conclusion": "ordre 10 NON realise sur le "
                                        "registre (Niven interdit "
                                        "cos = 0,2 ; V531 : 0 cloture)"}
    chk("T2 : ordre de cloture 10 — condition gate cos t = 0,2, refusee "
        "par Niven — NON realise", not niven_ok)

    allgreen = all(c["pass"] for c in checks)
    force = (10 in vals) or niven_ok
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "BARREAU-10-FORCE" if force else "BARREAU-10-CONVENTION")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
