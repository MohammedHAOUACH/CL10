#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V545 - coefficient-208 (programme mecanisme, piste 8/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 130e experience ; reservations
review/pre_registrations_root.md, V545).

Le coefficient publié 2,076564 (résidu +30 % nommé O8) est-il lié au
splitting ?

MESURE (liste figée de 10 relations, aucune autre) :
2,0765641/1,061017 ; 2,0765641 x 1,061017 ; ln(2,0765641)/0,0596831 ;
2,0765641/e^(3/16pi) ; 2,0765641/2 ; (16pi)^(1/10) ; 2,0765641 vs
1 + 1/16 ; 2,0765641 vs rho^(-1/10) ; 2,0765641 vs 9,8135/4,72 ;
2,0765641 vs 17/8,19. Chacune testée contre un entier nommé
{2,3,4,5,8,10,16,208} ou la fenêtre, à 0,05 %.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V545_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

COEF = 2.0765641
SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
ENTIERS = (2, 3, 4, 5, 8, 10, 16, 208)
TOL = 5e-4          # 0,05 %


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
    jn = ("v545_coefficient_208_smoke.json" if SMOKE
          else "v545_coefficient_208.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- E1 garde : 2,0765641 rejoue du ledger (litteral 2,0765641) ----
    ledger = open(os.path.join(ROOT, "doc", "facts_ledger.md"),
                  encoding="utf-8").read()
    e1 = "2.0765641" in ledger
    data["e1_coef_litteral_ledger"] = e1
    chk("E1 : coefficient 2,0765641 rejoue du ledger (litteral "
        "« 2.0765641 » present) ? %s" % e1, e1)

    # ---- E2 garde : splitting 1,061017 rejoue du json V533 ----
    j533 = json.load(open(exp("V533_derivation_splitting_barreau_dix",
                              "results",
                              "v533_derivation_splitting_barreau_dix.json")))
    ratio = j533["data"]["t0_ancres"]["ratio"]
    e2 = abs(ratio - SPLIT) <= 1e-6
    data["e2_splitting_v533"] = ratio
    chk("E2 : splitting 1,061017 rejoue du json V533 (t0_ancres.ratio = "
        "%s) <= 1e-6" % ratio, e2)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- E3 garde E_false : une relation tombe a 0,05 % d'un entier
    # nomme — evaluee apres T1, jugee la-bas ----
    rho = json.load(open(exp("V312_quaternionic_loop_ladder", "results",
                             "v312_quaternionic_loop_ladder.json"))
                    )["data"]["ladder_runs"]["0"]["pi*3/4"]["rho"]
    v536 = json.load(open(exp("V536_barreau_10_force", "results",
                              "v536_barreau_10_force.json")))
    barreau_v = v536["data"]["e1_scan"]["barreau_v"]

    # ---- T1 : les 10 relations bookees ----
    LOOP = 1.0 / (16.0 * math.pi)
    rel = [
        ("coef/split", COEF / SPLIT),
        ("coef*split", COEF * SPLIT),
        ("ln(coef)/0,0596831", math.log(COEF) / (3.0 * LOOP)),
        ("coef/e^(3/16pi)", COEF / math.exp(3.0 * LOOP)),
        ("coef/2", COEF / 2.0),
        ("(16pi)^(1/10)", (16.0 * math.pi) ** 0.1),
        ("coef vs 1+1/16", 1.0 + 1.0 / 16.0),
        ("coef vs rho^(-1/10)", rho ** (-0.1)),
        ("coef vs 9,8135/4,72", barreau_v / 4.72),
        ("coef vs 17/8,19", 17.0 / 8.19),
    ]
    hits = []
    table = {}
    for nm, v in rel:
        best = min(ENTIERS, key=lambda e: abs(v - e) / e)
        d_ent = abs(v - best) / best
        dans_fen = FEN_LO <= v <= FEN_HI
        table[nm] = {"v": v, "entier_le_plus_proche": best,
                     "ecart_rel": d_ent, "dans_fenetre": dans_fen}
        if d_ent <= TOL:
            hits.append({"relation": nm, "entier": best, "v": v})
        log("%s = %.6f ; entier nomme le plus proche %d (ecart %.3f %%) ; "
            "fenetre ? %s" % (nm, v, best, 100 * d_ent, dans_fen))
    data["t1_table"] = table
    data["t1_hits_entiers"] = hits
    t1 = bool(hits)
    chk("T1 : 10 relations bookees — %d relation(s) a <= 0,05 %% d'un "
        "entier nomme : %s" % (len(hits), hits if hits else "AUCUNE"),
        True)

    # ---- E3 juge : une relation a 0,05 % d'un entier nomme ? attendu
    # faux ; la garde E_false passe si c'est faux (si c'etait vrai :
    # frappe T0-GARDE-ECHEC + amendement consigne avant rejoue, et
    # statut TROUVE booke a l'annexe) ----
    e3 = t1
    chk("E3 : E_false — une relation tombe a 0,05 %% d'un entier nomme ? "
        "%s (attendu FAUX, la garde passe si c'est faux)"
        % ("VRAI" if e3 else "FAUX"), not e3)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "COEFFICIENT-LIE-SPLITTING" if t1
              else "COEFFICIENT-INSOUCIANT")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
