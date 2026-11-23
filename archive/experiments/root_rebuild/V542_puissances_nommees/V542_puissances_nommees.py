#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V542 - puissances-nommees (programme mecanisme, piste 5/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 127e experience ; reservations
review/pre_registrations_root.md, V542).

rho^(-8/3) = 1,061028 tombe à 0,0013 % mais 8/3 n'est PAS FORCÉ (V535).
Deux sous-tests. (a) balayage rho^(-p/q), p dans {2,3,4,5,8,10,16,208},
q dans {2,3,4,5,8,10,16} (q <= 16) — toutes hits dans la fenêtre
consignées avec (p,q) et leur marque nommé/non-nommé. (b) route
déterminant (les intégrales gaussiennes donnent des puissances 1/2) :
matrices certifiées L = L_of(pi/4), MG = (L_of @ G_gamma) @ G_gamma
(V479, 256x256) et TL (Casimir T.L, 1440x1440, V209.skeleton) ;
|det M|^(+-1/q) pour q dans {2,3,4,8} et les produits
prod_q |det M|^(+1/q), prod_q |det M|^(-1/q) ; test contre la fenêtre.
Test figé : une quantité de (b) dans la fenêtre ET (p,q) égal à un
ratio d'entiers nommés intervenant ailleurs dans le corpus ?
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

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V542_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
PS = (2, 3, 4, 5, 8, 10, 16, 208)
QS = (2, 3, 4, 5, 8, 10, 16)
QS_DET = (2, 3, 4, 8)
# ratios d'entiers nommes intervenant ailleurs dans le corpus (registre)
NOMMES = {2: "entier nomme", 3: "entier boucle", 4: "classe periode 4",
          5: "n_qubits", 8: "entier nomme", 10: "rung/barreau",
          16: "entier nomme", 208: "n* crossing"}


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
    jn = ("v542_puissances_nommees_smoke.json" if SMOKE
          else "v542_puissances_nommees.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- E1 garde : rho rejoue du json V312 <= 1e-6 ----
    rho = json.load(open(exp("V312_quaternionic_loop_ladder", "results",
                             "v312_quaternionic_loop_ladder.json"))
                    )["data"]["ladder_runs"]["0"]["pi*3/4"]["rho"]
    e1 = abs(rho - 0.978030) <= 1e-6
    data["e1_rho"] = rho
    chk("E1 : rho = %.12f rejoue du json V312 vs 0,978030 a %.2e <= 1e-6"
        % (rho, abs(rho - 0.978030)), e1)

    # ---- E2 garde : rho^(-8/3) = 1,061028 +- 0,000002 reproduit ----
    r83 = rho ** (-8.0 / 3.0)
    e2 = abs(r83 - 1.061028) <= 2e-6
    data["e2_rho_-8sur3"] = r83
    chk("E2 : rho^(-8/3) = %.6f reproduit vs 1,061028 +- 0,000002 "
        "(|d| = %.2e)" % (r83, abs(r83 - 1.061028)), e2)

    # ---- E3 garde E_false : rho^(-8/3) provient d'un mecanisme
    # calcule — attendu faux : rejoue du statut V535 (RAPPORT-PAS-A-
    # PAS-ABSENT — la route des puissances du pas certifie est fermee
    # par mesure ; V535 consigne 8/3 « NON NOMME : coincidence a
    # exposant inconnu ») ----
    v535 = json.load(open(exp("V535_rapport_pas_a_pas", "results",
                              "v535_rapport_pas_a_pas.json")))
    e3 = v535["status"] == "RAPPORT-PAS-A-PAS-TROUVE"
    data["e3"] = {"statut_v535": v535["status"],
                  "lecture": ("aucun mecanisme calcule ne produit 8/3 "
                              "dans le corpus — la garde attend FAUX "
                              "et passe")}
    chk("E3 : E_false — rho^(-8/3) provient d'un mecanisme calcule ? "
        "FAUX (portes 1-3 fermees par mesure V534-V536) — la garde "
        "passe car c'est faux", not e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1(a) : balayage rho^(-p/q), toutes hits consignees ----
    hits_a = []
    for p in PS:
        for q in QS:
            v = rho ** (-float(p) / q)
            if FEN_LO <= v <= FEN_HI:
                hits_a.append({"p": p, "q": q, "v": v,
                               "p_nomme": p in NOMMES, "q_nomme":
                               q in NOMMES})
    data["t1a_hits"] = hits_a
    data["t1a_multiplicite"] = len(hits_a)
    chk("T1a : balayage rho^(-p/q), p dans {2,3,4,5,8,10,16,208}, q "
        "dans {2,3,4,5,8,10,16} — %d hit(s) dans la fenetre : %s"
        % (len(hits_a), [(h['p'], h['q']) for h in hits_a]), True)

    # ---- T1(b) : route determinants sur matrices certifiees ----
    V479 = _load("v479", exp("V479_rung208_metrologie",
                             "V479_rung208_metrologie.py"))
    V209 = _load("v209", exp("V209_root_clock_degeneracy",
                             "V209_root_clock_degeneracy.py"))
    G = V479.G_gamma(math.pi / 4)
    L = V479.L_of(math.pi / 4)
    MG = (L @ G) @ G
    _N, _blocks, _dens, _D, _cart, _planes, TL = V209.skeleton()
    mats = {"L_of(pi/4)": L, "MG": MG, "TL": TL}
    hits_b = []
    table_b = {}
    LLO, LHI = math.log(FEN_LO), math.log(FEN_HI)

    def expo(x):
        return math.exp(x) if x < 700.0 else float("inf")
    for nm, M in mats.items():
        sgn, logabs = np.linalg.slogdet(M.astype(np.complex128))
        la = float(logabs)                      # ln |det M|
        row = {"ln_absdet": la, "sgn_phase": [float(sgn.real),
                                              float(sgn.imag)]}
        for q in QS_DET:
            row["absdet^+1/%d" % q] = expo(la / q)
            row["absdet^-1/%d" % q] = expo(-la / q)
            for s in (+1, -1):
                if LLO <= s * la / q <= LHI:
                    hits_b.append({"mat": nm, "q": q, "signe": s,
                                   "ln_v": s * la / q})
        pp = sum(la / q for q in QS_DET)
        row["prod_q absdet^(+1/q)"] = expo(pp)
        row["prod_q absdet^(-1/q)"] = expo(-pp)
        for s in (+1, -1):
            if LLO <= s * pp <= LHI:
                hits_b.append({"mat": nm, "q": "prod{2,3,4,8}",
                               "signe": s, "ln_v": s * pp})
        table_b[nm] = row
        log("%s : ln|det| = %.4f ; |det|^(1/2) = %.6g ; |det|^(-1/8) = "
            "%.6g" % (nm, la, expo(la / 2), expo(-la / 8)))
    data["t1b_table"] = table_b
    data["t1b_hits"] = hits_b
    chk("T1b : route determinants (L_of, MG, TL ; q dans {2,3,4,8} et "
        "produits) — %d valeur(s) dans la fenetre : %s"
        % (len(hits_b), hits_b if hits_b else "AUCUNE"), True)

    # ---- T2 : jugement — (b) dans la fenetre ET (p,q) nomme ----
    trouve = False
    for h in hits_b:
        q = h["q"]
        if isinstance(q, int) and q in NOMMES:
            trouve = True
    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "PUISSANCE-NOMMEE-MECANISME-TROUVE" if trouve
              else "PUISSANCE-NOMMEE-SANS-MECANISME")
    data["t2"] = {"hits_a": len(hits_a), "hits_b": len(hits_b),
                  "jugement": ("aucune quantite de (b) dans la fenetre"
                               if not hits_b else
                               "hits (b) : voir t1b_hits")}
    chk("T2 : jugement — (b) dans fenetre avec (p,q) nomme ? %s ; hits "
        "(a) consignees avec marque nomme/non-nomme (audit multiplicite)"
        % trouve, True)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
