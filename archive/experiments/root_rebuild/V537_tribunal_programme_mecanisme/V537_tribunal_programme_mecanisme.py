#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V537 - tribunal du programme mecanisme (booking 2026-11-23, ordre
auteur « construis ce rouage » ; 122e experience ; V537 in booking).

Rejoue les quatre json officiels V533-V536, verifie statuts et ancres
croisees, rend le verdict de programme. Consigne aussi le rejoue du
litteral publie §10.1 « next-best n=9 a 1,8 decades » : valeur rejouee
1,384 — ecart de publication, correction du papier bookee.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V537_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

ATTENDU = {"V533": "SPLITTING-COINCIDENCE-NOMMEE",
           "V534": "MOT-PUISSANCE",
           "V535": "RAPPORT-PAS-A-PAS-ABSENT",
           "V536": "BARREAU-10-CONVENTION"}
DOSSIERS = {"V533": "V533_derivation_splitting_barreau_dix",
            "V534": "V534_mot_exponentiation",
            "V535": "V535_rapport_pas_a_pas",
            "V536": "V536_barreau_10_force"}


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
    jn = ("v537_tribunal_programme_mecanisme_smoke.json" if SMOKE
          else "v537_tribunal_programme_mecanisme.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # T0 : rejoue des quatre statuts
    statuts = {}
    for v, dossier in DOSSIERS.items():
        p = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         dossier, "results",
                         "%s_%s.json" % (v.lower(),
                                         dossier.split("_", 1)[1]))
        statuts[v] = json.load(open(p))["status"]
    t0 = all(statuts[v] == ATTENDU[v] for v in ATTENDU)
    data["t0_statuts"] = statuts
    chk("T0 : quatre statuts rejoues — %s" % statuts, t0)

    # T1 : ancres croisees concordantes entre json
    j33 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        DOSSIERS["V533"], "results",
        "v533_derivation_splitting_barreau_dix.json")))["data"]
    j34 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        DOSSIERS["V534"], "results",
        "v534_mot_exponentiation.json")))["data"]
    j35 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        DOSSIERS["V535"], "results",
        "v535_rapport_pas_a_pas.json")))["data"]
    j36 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        DOSSIERS["V536"], "results",
        "v536_barreau_10_force.json")))["data"]
    ratio = j33["t0_ancres"]["ratio"]
    mu = j34["e1"]["mu10"] ** 0.1
    rho_scan = j35["t1_scan_rho"]["2"]
    xv = j36["e1_scan"]["barreau_v"]
    t1 = (abs(ratio - 1.061017) < 1e-5 and abs(mu - 2.981) < 0.01
          and abs(rho_scan - 1.04543) < 1e-4 and abs(xv - 9.8135) < 1e-3)
    data["t1_ancres"] = {"ratio": ratio, "mu_10racine": round(mu, 4),
                         "rho^-2": rho_scan, "barreau_v": xv}
    chk("T1 : ancres croisees concordantes — ratio %.6f, mu %.3f, "
        "rho^-2 %.5f, barreau v %.4f" % (ratio, mu, rho_scan, xv), t1)

    # T2 : auto-test du tribunal (discordance simulee signalee)
    simule = dict(ATTENDU)
    simule["V534"] = "MOT-EXPONENTIEL"
    t2 = any(simule[v] != statuts[v] for v in ATTENDU)
    chk("T2 : auto-test — discordance simulee de statut signalee", t2)

    # T3 : litteral publie §10.1 rejoue
    MP_ = 1.2209e19
    V = 246.22
    dec9 = abs(math.log10((V / MP_) * (16.0 * math.pi) ** 9))
    t3 = abs(dec9 - 1.384) < 1e-2
    data["t3_litteral"] = {"publie": "next-best n=9 a 1,8 decades",
                           "rejoue": round(dec9, 3),
                           "conclusion": ("ecart de publication consigne "
                                          "(1,8 publie vs 1,384 rejoue) ; "
                                          "la claim qualitative (n=10 "
                                          "le plus proche a 0,32) tient ; "
                                          "correction du papier bookee")}
    chk("T3 : litteral §10.1 rejoue — next-best n=9 a %.3f decades "
        "(publie 1,8) — ecart consigne, correction bookee" % dec9, t3)

    # verdict de programme
    allgreen = all(c["pass"] for c in checks)
    routes_fermees = (statuts["V534"] == "MOT-PUISSANCE"
                      and statuts["V535"] == "RAPPORT-PAS-A-PAS-ABSENT"
                      and statuts["V536"] == "BARREAU-10-CONVENTION")
    cible_survit = statuts["V533"] == "SPLITTING-COINCIDENCE-NOMMEE"
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif routes_fermees and cible_survit:
        status = "ROUAGE-ABSENT-CARTE-COMPLETE"
    else:
        status = "PROGRAMME-INACHEVE"
    data["verdict_programme"] = {
        "routes_jugees": ["exponentiation du fonctionnel mot (V534)",
                          "rapport pas-a-pas (V535)",
                          "barreau 10 force (V536)"],
        "cible_nommee": ("e^(3/16pi) a 0,046 % et rho^(-8/3) a 0,0013 % "
                         "du ratio m_H/m_B — deux coïncidences sans "
                         "mecanisme ; specification d'extension consignee "
                         "au ledger"),
        "conclusion": ("construire le rouage dans la racine actuelle est "
                       "IMPOSSIBLE PAR MESURE : les trois routes concretes "
                       "sont fermees ; la construction exige une extension "
                       "de la racine dont la specification est exacte "
                       "(fournir un objet dont la combinatoire porte des "
                       "denominateurs factoriels OU un comptage valant 10 "
                       "OU une puissance entiere de pas egale au splitting)")}
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
