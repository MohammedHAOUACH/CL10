#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V543 - barreau-10-croisement (programme mecanisme, piste 6/8 ;
booking 2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la
solution, budget illimité » ; 128e experience ; reservations
review/pre_registrations_root.md, V543).

V469 contient n_star_0sur2 = 10 (croisement de la dérivation D0 :
eps = x^2, x = M_X/M_P) ; V536 a montré qu'aucun comptage ne vaut 10.
Reste : 10 est-il un croisement ROBUSTE de la dynamique certifiée, pas
une déclaration ?

MESURE (liste figée à l'inscription) : rejoue du json V469 (champs
n_star des 12 derivations D0..D11) ; variations des entrées : x,
g_pred, S2phase (champs disponibles du json), facteurs {0,90, 0,99,
1,01, 1,10} — eps reconstruit par la formule de construction de chaque
dérivation (recopiée de V469), g_pred = 0,2 x (1 - eps), n_star =
coef_float(g_pred) (machine V206 Fn_of/reading, nmax 40 puis 120, idiom
V469) ; comptage des derivations avec n* = 10 par niveau de variation ;
stabilité du croisement consignée. Test figé : n* = 10 sur >= 90 % des
variations +-1 % ?
"""
import importlib.util
import json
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

SMOKE = os.environ.get("V543_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

FACTEURS_1 = (mp.mpf("0.99"), mp.mpf("1.01"))
FACTEURS_10 = (mp.mpf("0.90"), mp.mpf("1.10"))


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
    jn = ("v543_barreau_10_croisement_smoke.json" if SMOKE
          else "v543_barreau_10_croisement.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def coef_float(g):
    """Idiom V469 verbatim : lecture V206 float64, fallback nmax=120."""
    Fn = V206.Fn_of(g, 40)
    n, d, coef = V206.reading(Fn, 40)
    if coef is None:
        Fn = V206.Fn_of(g, 120)
        n, d, coef = V206.reading(Fn, 120)
    return n, coef


def main():
    j469 = json.load(open(exp("V469_theorie_eleue", "results",
                              "v469_theorie_eleue.json")))
    d469 = j469["data"]

    # ---- E1 garde : n_star = 10 rejoue exact (coef_float(0,2) = 10) ----
    n20, cf20 = coef_float(0.2)
    e1 = (n20 == 10 == d469["n_star_0sur2"]
          and abs(mp.mpf(repr(cf20)) - mp.mpf(
              d469["coef_float64_0sur2"])) <= mp.mpf("1e-09"))
    data["e1"] = {"n_star_0sur2_rejoue": n20, "json": d469["n_star_0sur2"],
                  "coef": mp.nstr(mp.mpf(repr(cf20)), 17)}
    chk("E1 : n_star = %d rejoue exact (json V469 n_star_0sur2 = %d) ; "
        "coef_float64(0,2) = %s rejoue a 1e-09"
        % (n20, d469["n_star_0sur2"], mp.nstr(mp.mpf(repr(cf20)), 17)),
        e1)

    # ---- E2 garde : barreau v = 9,8135 rejoue du json V536 <= 1e-4 ----
    j536 = json.load(open(exp("V536_barreau_10_force", "results",
                              "v536_barreau_10_force.json")))
    v536 = j536["data"]["e1_scan"]["barreau_v"]
    e2 = abs(v536 - 9.8135) <= 1e-4
    data["e2_barreau_v"] = v536
    chk("E2 : barreau v = %.4f rejoue du json V536 (e1_scan.barreau_v) "
        "<= 1e-4" % v536, e2)

    # ---- E3 garde E_false : 10 provient d'un comptage — rejoue du
    # statut V536 (BARREAU-10-CONVENTION : aucun comptage certifie ne
    # vaut 10) — attendu faux ----
    e3 = j536["status"] == "BARREAU-10-FORCE"
    data["e3_statut_v536"] = j536["status"]
    chk("E3 : E_false — 10 provient d'un comptage ? statut V536 = %s "
        "(attendu BARREAU-10-CONVENTION, donc FAUX) — la garde passe"
        % j536["status"], not e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- reconstruction des formules eps (recopiees de V469) ----
    phys = _load_config()
    MP = mp.mpf(repr(float(phys.m_planck_gev)))
    MX = mp.mpf("1.8e16")
    x0 = MX / MP
    nq = mp.mpf(int(phys.n_qubits))
    LOOP = mp.mpf(repr(float(phys.loop)))
    mults = d469["spectrale"]["multiplicites"]
    a_m, b_m, c_m = (mp.mpf(mults["4"]), mp.mpf(mults["-12"]),
                     mp.mpf(mults["-32"]))
    S2m = mp.mpf(d469["spectrale"]["S2"])
    S32 = mp.mpf(d469["spectrale"]["S3"]) / S2m      # = -16 exact
    sumdens = a_m + b_m + c_m
    S2p0 = mp.mpf(d469["S2phase"])

    def eps_of(nom, x, S2p):
        if nom.startswith("D0"):
            return x * x
        if nom.startswith("D1"):
            return nq * x * x
        if nom.startswith("D2"):
            return x * x / (4 * mp.pi * LOOP)
        if nom.startswith("D3"):
            return nq * x * x * (1 + mp.pi * S32 * x)
        if nom.startswith("D4"):
            return nq * x * x * (1 - mp.pi * S32 * x)
        if nom.startswith("D5"):
            return nq * x * x / (1 - mp.pi * S32 * x)
        if nom.startswith("D6"):
            return nq * x * x * mp.exp(mp.pi * S32 * x)
        if nom.startswith("D7"):
            return (S2p / S2m) * x * x / (4 * mp.pi)
        if nom.startswith("D8"):
            return (S2m / sumdens) * x * x * mp.log(1 / x) / (4 * mp.pi)
        if nom.startswith("D9"):
            return nq * x * x * (1 + S32 * x)
        if nom.startswith("D10"):
            return nq * x * x * (1 - 4 * mp.pi * x)
        if nom.startswith("D11"):
            return nq * x * x * (1 - 32 * mp.pi * x)
        raise ValueError(nom)

    # ---- T1 : variations figees x, g_pred, S2phase (x12 derivations) ----
    derivs = d469["derivations"]
    if SMOKE:
        derivs = derivs[:3]
    res = {"+-1%": {"n": 0, "n10": 0}, "+-10%": {"n": 0, "n10": 0}}
    detail = []
    for dv in derivs:
        nom = dv["nom"]
        gp_json = mp.mpf(dv["g_pred"])
        for inp in ("x", "g_pred", "S2phase"):
            for fac in FACTEURS_1 + FACTEURS_10:
                cle = "+-1%" if fac in FACTEURS_1 else "+-10%"
                if inp == "x":
                    eps = eps_of(nom, x0 * fac, S2p0)
                    gp = mp.mpf("0.2") * (1 - eps)
                elif inp == "S2phase":
                    eps = eps_of(nom, x0, S2p0 * fac)
                    gp = mp.mpf("0.2") * (1 - eps)
                else:
                    gp = gp_json * fac
                n_star, _cf = coef_float(float(gp))
                res[cle]["n"] += 1
                if n_star == 10:
                    res[cle]["n10"] += 1
                detail.append({"derivation": nom, "entree": inp,
                               "facteur": mp.nstr(fac, 4),
                               "g_pred": mp.nstr(gp, 17),
                               "n_star": n_star})
        log("%s : %d variations rejouees" % (nom, 12))
    data["t1_detail"] = detail
    frac1 = res["+-1%"]["n10"] / res["+-1%"]["n"]
    frac10 = res["+-10%"]["n10"] / res["+-10%"]["n"]
    data["t1_stabilite"] = {"+-1%": res["+-1%"], "+-10%": res["+-10%"],
                            "frac_1pct": frac1, "frac_10pct": frac10}
    t1 = frac1 >= 0.90
    chk("T1 : stabilite du croisement n* = 10 — a +-1 %% : %d/%d = %.1f "
        "%% (test >= 90 %% ? %s) ; a +-10 %% : %d/%d = %.1f %%"
        % (res["+-1%"]["n10"], res["+-1%"]["n"], 100 * frac1, t1,
           res["+-10%"]["n10"], res["+-10%"]["n"], 100 * frac10), True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "BARREAU-10-CROISEMENT-CERTIFIE" if t1
              else "BARREAU-10-CONVENTION-CONFIRMEE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


def _load_config():
    from cl10 import config as _config
    return _config.CFG.physics


if __name__ == "__main__":
    sys.exit(main())
