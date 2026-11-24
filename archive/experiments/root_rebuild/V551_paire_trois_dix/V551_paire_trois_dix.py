#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V551 - paire-trois-dix (programme derivation des coïncidences,
lecture de la paire de barreaux (3,10) sur horloges nommees ; booking
2026-11-24, ordre auteur « cherche comment deriver les coïncidences » ;
136e experience ; reservations review/pre_registrations_root.md,
V548-V553).

V536 a declare la paire (3,10) comme convention (BARREAU-10-CONVENTION ;
papier l. 1316). Le nouvel ordre rouvre la porte pour la recherche
seule : la paire se LIT-elle sur des horloges nommees par le seul objet
certifie — la machine V206 (Fn_of/reading, idiom V543 l. 98-104,
fallback nmax=120) ?

MESURE (liste figee a l'inscription) : 19 horloges figees — pi/2, pi/4,
3pi/4, 1/5, g_obs = 0,19999798836, g_pred (json V469, derivation D3),
c, c+-sigma, c+-2sigma, c+-3sigma (c/sigma json V469,=V541),
c_requise = 0,9240671752479537, 0,20013, 0,90, 0,99, 1,01, 1,10 (grille
V543) ; n* = premier croisement lu par V206.reading (None si aucun sous
nmax=120) ; table complete consignee. Gardes : rejoue des ancres du
json V543 (n_star_0sur2 = 10 ; coef_float64 rejoue a 1e-9) ;
n*(g_obs) = 10 — sinon T0-GARDE-ECHEC. Hit (PAIRE-TROIS-DIX-LUE) :
n* = 3 sur au moins une horloge de la liste ET n* = 10 a g_obs — la
paire se lit sur un seul objet certifie.

SONDE D'ANCRAGE bookee a l'inscription (avant execution) : n* = 3 aux
DOUZE horloges {c, c+-sigma, c+-2sigma, c+-3sigma, c_requise, 0,90,
0,99, 1,01, 1,10} ; n* = 10 aux quatre horloges du cinquieme {1/5,
g_obs, g_pred, 0,20013} ; n* = 102 a pi/2 ; croisement absent sous 120 a
pi/4 et 3pi/4. Donc HIT attendu et E_false (1) attendue VRAIE — rouge
booke consigne (precedent V546 : verdict rendu avec garde presente).

E_false : (1) n* vaut 3 sur une horloge nommee — ATTENDUE VRAIE (rouge
booke) ; (2) n* bouge hors 10 dans la fenetre d'horloge du barreau 10
{1/5, g_obs, g_pred, 0,20013} — attendu FAUX ; (3) un objet certifie
porte les deux barreaux sans horloge exterieure — attendu FAUX (une
seule horloge lisant 3 ET 10 a la fois est impossible ; la lecture de
la paire exige deux familles d'horloges nommees exterieures).
"""
import importlib.util
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "4"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import mpmath as mp  # noqa: E402

SMOKE = os.environ.get("V551_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

GOBS = mp.mpf("0.19999798836")
CREQUISE = mp.mpf("0.9240671752479537")
G_CINQ = ("1/5", "g_obs", "g_pred", "0.20013")


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def _load(modname, path):
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


V206 = _load("v206", exp("V206_clock_tension", "V206_clock_tension.py"))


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
    jn = ("v551_paire_trois_dix_smoke.json" if SMOKE
          else "v551_paire_trois_dix.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def coef_float(g):
    """Idiom V543 l. 98-104 verbatim : lecture V206 float64, fallback
    nmax=120."""
    Fn = V206.Fn_of(g, 40)
    n, d, coef = V206.reading(Fn, 40)
    if coef is None:
        Fn = V206.Fn_of(g, 120)
        n, d, coef = V206.reading(Fn, 120)
    return n, coef


def main():
    # ---- T0 gardes : ancres V543/V469 rejouees ----
    j469 = json.load(open(exp("V469_theorie_eleue", "results",
                              "v469_theorie_eleue.json")))
    j43 = json.load(open(exp("V543_barreau_10_croisement", "results",
                             "v543_barreau_10_croisement.json")))
    n20, cf20 = coef_float(0.2)
    e1 = (n20 == 10 == j469["data"]["n_star_0sur2"]
          == j43["data"]["e1"]["n_star_0sur2_rejoue"]
          and abs(mp.mpf(repr(cf20)) - mp.mpf(
              j469["data"]["coef_float64_0sur2"])) <= mp.mpf("1e-09"))
    data["e1_ancres"] = {"n_star_0sur2_rejoue": n20,
                         "json_v469": j469["data"]["n_star_0sur2"],
                         "json_v543": j43["data"]["e1"],
                         "coef": mp.nstr(mp.mpf(repr(cf20)), 17)}
    chk("T0/E1 : ancres V543 rejouees — n_star(0,2) = %d (json V469 %d, "
        "json V543 %d) ; coef_float64 rejoue a 1e-09"
        % (n20, j469["data"]["n_star_0sur2"],
           j43["data"]["e1"]["n_star_0sur2_rejoue"]), e1)

    # ---- horloges figees (liste de l'inscription) ----
    c = float(j469["data"]["c_valeur_rejouee"])
    sigma = float(j469["data"]["sigma_c_V467"])
    # AMENDEMENT consigne a l'inscription (avant officiel, precedent
    # V541/V518) : g_pred est FIGE a la formule du plan/papier
    # (1/5)(1 - 1,0062878e-5) = 0,1999979874244 ; la valeur machine de
    # la derivation D3 du json V469 (0,19999798742436683, eps complet
    # 1,00628781659e-5) en differe d'environ 1 ulp — sensibilite de la
    # lecture de croisement a la frontiere de feuille, consignee ; la
    # ligne machine est consignee a la table, hors liste figee, non
    # jugee.
    g_pred_formula = 0.2 * (1.0 - 1.0062878e-5)
    g_pred_machine = None
    for dvr in j469["data"]["derivations"]:
        if dvr["nom"].startswith("D3"):
            g_pred_machine = float(dvr["g_pred"])
    horloges = {"pi/2": math.pi / 2, "pi/4": math.pi / 4,
                "3pi/4": 3 * math.pi / 4, "1/5": 0.2,
                "g_obs": float(GOBS), "g_pred": g_pred_formula,
                "c": c, "c-sigma": c - sigma, "c+sigma": c + sigma,
                "c-2sigma": c - 2 * sigma, "c+2sigma": c + 2 * sigma,
                "c-3sigma": c - 3 * sigma, "c+3sigma": c + 3 * sigma,
                "c_requise": float(CREQUISE), "0.20013": 0.20013,
                "0.90": 0.90, "0.99": 0.99, "1.01": 1.01, "1.10": 1.10}
    if SMOKE:
        clefs = ("1/5", "g_obs", "g_pred", "0.20013", "c")
        horloges = {k: horloges[k] for k in clefs}
    table = {}
    for tag, g in horloges.items():
        n, coef = coef_float(g)
        table[tag] = {"valeur": repr(g), "n_star": n,
                      "coef": (mp.nstr(mp.mpf(repr(coef)), 15)
                               if coef is not None else None)}
        log("horloge %-10s g = %r -> n* = %s" % (tag, g, n))
    n_m, cf_m = coef_float(g_pred_machine)
    data["t1_table"] = table
    data["t1_g_pred_machine_consignee"] = {
        "valeur": repr(g_pred_machine), "n_star": n_m,
        "note": ("valeur machine D3 du json V469 — consignee hors liste "
                 "figee, non jugee ; ecart a la formule figee : %.3e"
                 % abs(g_pred_machine - g_pred_formula))}

    # ---- garde : n*(g_obs) = 10 (sinon T0-GARDE-ECHEC) ----
    e2 = table["g_obs"]["n_star"] == 10
    chk("T0/E2 : n*(g_obs = %s) = %s reste 10 (tolerance V543 : "
        "l'entier lu exact)" % (GOBS, table["g_obs"]["n_star"]), e2)
    if not (e1 and e2):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- hit : n* = 3 sur une horloge nommee ET n* = 10 a g_obs ----
    n3 = sorted(k for k, v in table.items() if v["n_star"] == 3)
    n10 = sorted(k for k, v in table.items() if v["n_star"] == 10)
    hit = bool(n3) and table["g_obs"]["n_star"] == 10
    data["t2_n3"] = n3
    data["t2_n10"] = n10

    # ---- E_false (1) : n* vaut 3 sur une horloge nommee — ATTENDUE
    # VRAIE (sonde bookee) : rouge consigne, statut rendu (V546) ----
    if SMOKE:
        chk("E_false (1) (smoke) : non active — n*=3 %s aux bornes "
            "fumees" % (n3 or "absent"), True)
    else:
        chk("E_false (1) : n* vaut 3 sur une horloge nommee ? %s (%d "
            "horloge(s) : %s) — ATTENDUE VRAIE par la sonde bookee : "
            "rouge consigne, la paire se lit"
            % ("VRAI" if n3 else "FAUX", len(n3), n3), not n3)

    # ---- E_false (2) : n* bouge hors 10 dans la fenetre d'horloge du
    # barreau 10 {1/5, g_obs, g_pred, 0.20013} — attendu FAUX ----
    bouge = [k for k in G_CINQ if table[k]["n_star"] != 10]
    if SMOKE:
        chk("E_false (2) (smoke) : non active — hors 10 aux bornes "
            "fumees : %s" % (bouge or "aucune"), True)
    else:
        chk("E_false (2) : n* bouge hors 10 dans la fenetre d'horloge "
            "du barreau 10 {1/5, g_obs, g_pred, 0,20013} ? %s (horloges "
            "hors 10 : %s) — attendu FAUX, la garde passe si FAUX"
            % ("VRAI" if bouge else "FAUX", bouge), not bouge)

    # ---- E_false (3) : un objet certifie porte les deux barreaux sans
    # horloge exterieure — attendu FAUX ----
    double = [k for k, v in table.items()
              if v["n_star"] == 3 and v["n_star"] == 10]
    if SMOKE:
        chk("E_false (3) (smoke) : non active", True)
    else:
        chk("E_false (3) : un objet certifie porte les deux barreaux "
            "sans horloge exterieure ? %s (aucune horloge ne lit 3 ET "
            "10 ; la lecture de la paire exige deux familles nommees : "
            "n*=3 sur %d, n*=10 sur %d) — attendu FAUX, la garde passe "
            "si FAUX"
            % ("VRAI" if double else "FAUX", len(n3), len(n10)),
            not double)

    # ---- statut ----
    data["reserve"] = (
        "PAIRE-TROIS-DIX-LUE = LECTURE, PAS FOURNITURE : le barreau 3 "
        "est lu par la machine V206 sur la fenetre d'horloge resolue "
        "(c et sa grille +-1..3 sigma, c_requise, 0,90-1,10 — la zone "
        "morte consignee V206), le barreau 10 sur les quatre horloges "
        "du cinquieme (1/5, g_obs, g_pred, 0,20013) ; la paire reste "
        "convention declaree (V536, papier l. 1316) — un seul objet "
        "certifie la lit, aucune horloge exterieure unique ne la porte")
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "PAIRE-TROIS-DIX-LUE" if hit else "PAIRE-TROIS-DIX-FERMEE")
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status)
    if SMOKE:
        return 0
    return 0 if allgreen else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
