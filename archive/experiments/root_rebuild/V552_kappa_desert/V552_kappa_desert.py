#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V552 - kappa-desert (programme derivation des coïncidences,
fourniture du rapport desertique x = M_X/M_P derriere le cinquieme
pese ; booking 2026-11-24, ordre auteur « cherche comment deriver les
coïncidences » ; 137e experience ; reservations
review/pre_registrations_root.md, V548-V553).

Le cinquieme pese (§10.5, papier l. 966-1000) c = 1 - 16 pi x =
0,925891875 a 0,053σ de 0,92546257898452342 +- 0,008038381098 — son
rapport desertique x = M_X/M_P est une convention adoptee (M_X adopte,
M_P au face value), falsifiable par la couche de liaison qui le
fournirait (S11.1, F5). V96 a adopte dix vecteurs kappa_s (inputs
ajustes — precedent V105 : non obtenables depuis une algebre on-site).
La question : un kappa CONSTRUIT MECANIQUEMENT sur les entiers certifies
du secteur brise (champs breaking/theta_check du json V96), hors des dix
adoptes, ferme-t-il la rencontre ET place-t-il le rapport resultant
dans la fenetre du cinquieme ? Si oui, le rapport desertique est fourni
sans cadran et le cinquieme est plie comme derivation.

MESURE (liste figee a l'inscription) : machine V96 recopiee
(rencontres lineaires des trois equations, theta epingle a la racine
selective V65 theta* = 1,73078, LP highs pour le rejoue des dix
solutions) ; AMENDEMENTS consignes a l'inscription (avant execution,
precedent V541/V518) : (i) le litteral papier l. 296 « residuals <=
2x10^-14 » est incoherent avec le json officiel V96 (residu maximal
enregistre 4,974e-14 a n=10) — garde de rejouee bookee a <= 5e-14 sur
les residus rejoues, ecart consigne ; (ii) breaking/theta_check ne
portent PAS d'entiers par classe de fragments — candidats BORNES aux
entiers certifies de ces deux champs : tout 6-uplet (kappa_1..kappa_6)
sur l'alphabet {8, 13, 40} (729 candidats x 10 n = 7290 resolutions
lineaires en z0 par moindres carres exacts), les dix vecteurs adoptes
exclus comme inputs (precedent V105). Hit : residu <= 1e-10 ET tous les
seuils dans le desert (0 <= z <= xs) ET |1 - 16 pi x_res -
0,92546257898452342| <= 0,00803838109809, x_res = exp(xs - Z_MAX).

E_false (attendues FAUSSES) : (1) un kappa hors des dix adoptes ferme
la rencontre dans la fenetre ; (2) le rapport desertique est fourni
sans cadran ; (3) le cinquieme est derive.
"""
import importlib.util
import itertools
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
os.environ["CL10_ANGLE"] = "0.2"  # comme V96 : epingle avant que cl10 ne
# lache l'angle (la machinerie desert V65 est sur la branche 1/5)

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V552_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# ancres bookees (lues des jsons ; gardes de reproduction)
THETA_ANCRE = 1.730784
ROOTS_TOTAL, UNBROKEN, ALG_DIM = 40, 8, 13
RESIDU_MAX_ANCRE = 4.973799150320701e-14   # max enregistre json V96 (n=10)
GARDE_RESIDU = 5e-14                      # amendement consigne (litteral
# papier l. 296 : <= 2e-14 — incoherent avec le json officiel)
X_ANCRE = 0.00147433429711
C5_ANCRE = 0.92546257898452342
SIGMA5_ANCRE = 0.00803838109809
ALPHABET = (8, 13, 40)
NS = range(3, 13)
TAU_ANCRE = 1.882e+36

MZ, A_Z, B_SM = None, None, None
INV_A10 = 25.0
TWO_PI = 2.0 * math.pi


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


# V96 en tete (il epingle CL10_ANGLE et importe la machinerie desert)
V96 = _load("v96", exp("V96_kappa_s_bond", "V96_kappa_s_bond.py"))
V65 = _load("v65", exp("V65_wilson", "V65_wilson.py"))
from cl10 import u10pred  # noqa: E402

MZ, A_Z, B_SM = V96.MZ, V96.A_Z, V96.B_SM
M_X_OBS = V96.M_X_OBS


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
    jn = ("v552_kappa_desert_smoke.json" if SMOKE
          else "v552_kappa_desert.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    j96 = json.load(open(exp("V96_kappa_s_bond", "results",
                             "v96_kappa_s_bond.json")))
    d96 = j96["data"]

    # ---- machinerie V96 recopiee (V96.main, l. machine de rencontre) ----
    lam, _off = V65.cartan_weights()
    x_coefs, y_coefs = V65.identify_XY(lam)
    y_coef = y_coefs[0]
    xc_gg = next(xc for xc in x_coefs
                 if V65.physical_su5(lam @ xc, lam @ y_coef))
    xs = math.log(M_X_OBS / MZ)
    Z_MAX = math.log(u10pred.M_PLANCK / MZ)
    keys = [(round(float((lam @ xc_gg)[s]), 6),
             round(float((lam @ y_coef)[s]), 6)) for s in range(16)]
    classes = sorted(set(keys))
    members = {c: [s for s in range(16) if keys[s] == c] for c in classes}
    frs = V65.fragment_table(lam @ xc_gg, lam @ y_coef)
    db_of_key = {(f["X"], f["Y"]): np.array(f["db"]) / f["n"]
                 for f in frs}
    lam_db = np.zeros((3, 16))
    for s in range(16):
        if keys[s] in db_of_key:
            lam_db[:, s] = db_of_key[keys[s]]

    def direction(th):
        return math.cos(th) * xc_gg + math.sin(th) * y_coef

    v65 = json.load(open(exp("V65_wilson", "results", "v65_wilson.json")))
    roots = [r for r in v65["data"]["part_B"]["X_1"]["selective_roots"]
             if r.get("physical")]
    TH_STAR = roots[0]["theta_rad"]

    # ---- T0 gardes : theta*, breaking, x rejoues ; 10 solutions rejouees
    # par LP (linprog highs, idiom V96 verbatim) ----
    e0 = abs(round(TH_STAR, 6) - THETA_ANCRE) <= 1e-6
    dlam_all = np.array([lam[s] - lam[t] for s in range(16)
                         for t in range(s + 1, 16)])
    norm2_all = np.einsum("ij,ij->i", dlam_all, dlam_all)
    root_mask_all = np.abs(norm2_all - 8.0) < 1e-6
    unb = int(np.sum(root_mask_all
                     & (np.abs(dlam_all @ direction(TH_STAR)) < 1e-8)) // 2)
    br96 = d96["breaking"]
    e0 = (e0 and unb == UNBROKEN == br96["unbroken_roots"]
          and int(root_mask_all.sum() // 2) == ROOTS_TOTAL
          == br96["roots_total"]
          and 5 + unb == ALG_DIM == br96["algebra_dim"])
    x_res = math.exp(xs - Z_MAX)
    e0 = e0 and abs(x_res / X_ANCRE - 1.0) <= 1e-9
    data["t0_gardes"] = {"theta_star": TH_STAR, "unbroken_rejoue": unb,
                         "breaking_json": br96,
                         "x_rejoue": x_res, "x_ancre": X_ANCRE,
                         "tau_p_json": d96["tau_p_yr"]}
    chk("T0 : theta* = %.6f rejoue (litteral %s) ; breaking rejouee "
        "(%d racines, %d inchangees, dim %d = json V96) ; x = exp(xs - "
        "Z_MAX) = %.12g au litteral V469 a 1e-9 relatif"
        % (TH_STAR, THETA_ANCRE, int(root_mask_all.sum() // 2), unb,
           5 + unb, x_res), e0)

    from scipy.optimize import linprog
    lp_s = np.array([math.log(max(abs(float(lam[members[cl][0]]
                                        @ direction(TH_STAR))), 1e-12))
                     for cl in classes])
    nk = len(classes)
    w = np.array([len(members[cl]) for cl in classes], dtype=float)
    cls_lam = np.array([lam_db[i, members[cl][0]] for i in range(3)
                        for cl in classes]).reshape(3, nk)
    rejouees = []
    e1 = True
    sols96 = [s for s in d96["solutions"] if "residual" in s]
    for s96 in sols96:
        n = s96["n_nodes"]
        mu = np.array([2.0 * math.cos(2.0 * math.pi * l / n) - 1.0
                       for l in range(n)])
        A_eq = np.zeros((3, 1 + nk))
        b_eq = np.zeros(3)
        for i in range(3):
            li = w * cls_lam[i]
            A_eq[i, 0] = -n / TWO_PI * li.sum()
            A_eq[i, 1:] = n / TWO_PI * li
            b_eq[i] = -(INV_A10 + B_SM[i] * xs / TWO_PI - 1.0 / A_Z[i]) \
                - n / TWO_PI * float(li @ (xs - lp_s))
        A_ub = np.zeros((2 * nk * n, 1 + nk))
        b_ub = np.zeros(2 * nk * n)
        r = 0
        for k in range(nk):
            for l in range(n):
                A_ub[r, 0] = 1.0
                A_ub[r, 1 + k] = mu[l]
                b_ub[r] = xs - lp_s[k]
                A_ub[r + 1, 0] = -1.0
                A_ub[r + 1, 1 + k] = -mu[l]
                r += 2
        res = linprog(np.zeros(1 + nk), A_ub=A_ub, b_ub=b_ub,
                      A_eq=A_eq, b_eq=b_eq,
                      bounds=[(-5.0, xs)] + [(-10.0, 10.0)] * nk,
                      method="highs")
        ok = bool(res.success)
        residu = float("nan")
        if ok:
            z0 = float(res.x[0])
            kap = np.array(res.x[1:])
            zs = lp_s + z0
            allz = [zs[k] + kap[k] * m for k in range(nk) for m in mu]
            F = np.zeros(3)
            for i in range(3):
                li = w * cls_lam[i]
                s = INV_A10 + B_SM[i] * xs / TWO_PI
                s += n / TWO_PI * float(li @ (xs - lp_s + kap - z0))
                F[i] = s - 1.0 / A_Z[i]
            residu = float(np.max(np.abs(F)))
            in_desert = (min(allz) >= -1e-9
                         and max(allz) <= min(xs, Z_MAX) + 1e-9)
            ok = ok and in_desert
        djson = s96["residual"]
        e1 = e1 and ok and residu <= GARDE_RESIDU \
            and abs(residu - djson) <= 1e-12
        rejouees.append({"n": n, "residu_rejoue": residu,
                         "residu_json": djson,
                         "ecart": abs(residu - djson)})
        log("rejouee n=%d : residu %.3e (json %.3e)" % (n, residu, djson))
    data["t0_rejouees"] = rejouees
    data["t0_amendement_residus"] = (
        "le litteral papier l. 296 (residuals <= 2x10^-14) est "
        "incoherent avec le json officiel V96 (max enregistre %.3e a "
        "n=10) — garde bookee <= 5e-14 sur les residus rejoues, ecart "
        "consigne, physique inchangee (amendement inscrit avant "
        "execution)" % RESIDU_MAX_ANCRE)
    chk("T0/E1 : %d solutions V96 rejouees par LP, residus <= 5e-14 et "
        "accord au json a 1e-12 (max rejoue %.3e)"
        % (len(rejouees), max(rr["residu_rejoue"] for rr in rejouees)), e1)
    if not (e0 and e1):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- candidats mecaniques : tout 6-uplet sur {8,13,40} (amendement
    # consigne : seuls entiers certifies des champs breaking/theta_check)
    adoptes = [tuple(s96["kappas"]) for s96 in sols96]
    candidats = [k for k in itertools.product(ALPHABET, repeat=nk)
                 if k not in adoptes]
    if SMOKE:
        candidats = candidats[:8]  # bornes fumees : mecanique verifiee
    fen5 = [C5_ANCRE - SIGMA5_ANCRE, C5_ANCRE + SIGMA5_ANCRE]
    window_ok = abs((1.0 - TWO_PI * 8.0 * x_res) - C5_ANCRE) \
        <= SIGMA5_ANCRE
    data["t1_x_res_mappe"] = {"x_res": x_res,
                              "c_derive": 1.0 - 16.0 * math.pi * x_res,
                              "fenetre_cinquieme": fen5,
                              "dans_fenetre": window_ok}
    hits = []
    resolus = 0
    meilleurs = []
    for kap in candidats:
        kapv = np.array(kap, dtype=float)
        best = None
        for n in NS:
            mu = np.array([2.0 * math.cos(2.0 * math.pi * l / n) - 1.0
                           for l in range(n)])
            # F_i(z0) = a_i z0 + b_i (linearite V96 : somme_l mu_l = -n)
            a = np.zeros(3)
            b = np.zeros(3)
            for i in range(3):
                li = w * cls_lam[i]
                a[i] = -n / TWO_PI * li.sum()
                b[i] = (INV_A10 + B_SM[i] * xs / TWO_PI - 1.0 / A_Z[i]
                        + n / TWO_PI * float(li @ (xs - lp_s + kapv)))
            z0 = float(-(a @ b) / (a @ a))
            F = a * z0 + b
            residu = float(np.max(np.abs(F)))
            zs = lp_s + z0
            allz = [zs[k] + kapv[k] * m for k in range(nk) for m in mu]
            in_desert = min(allz) >= -1e-9 and max(allz) <= xs + 1e-9
            resolus += 1
            if best is None or residu < best[0]:
                best = (residu, n, z0, in_desert)
            if residu <= 1e-10 and in_desert and window_ok:
                hits.append({"kappa": list(kap), "n": n, "z0": z0,
                             "residu": residu, "x_res": x_res,
                             "c_derive": 1.0 - 16.0 * math.pi * x_res,
                             "ecart_sigma": abs((1.0 - 16.0 * math.pi
                                                 * x_res - C5_ANCRE)
                                                / SIGMA5_ANCRE)})
        meilleurs.append(best[0])
    data["t1_candidats"] = len(candidats)
    data["t1_resolutions"] = resolus
    data["t1_adoptes_exclus"] = len(adoptes)
    data["t1_residu_median"] = (float(np.median(meilleurs))
                                if meilleurs else None)
    data["t1_meilleur_residu"] = float(min(meilleurs)) if meilleurs else None
    data["t1_hits"] = hits
    e2 = not hits
    chk("T1 : E_false (1) — un kappa hors des dix adoptes ferme la "
        "rencontre (residu <= 1e-10) dans la fenetre du cinquieme ? %s "
        "(%d candidats x 10 n, meilleur residu %.3e, %d hit(s)) — "
        "attendu FAUX, la garde passe si FAUX"
        % ("VRAI" if hits else "FAUX", len(candidats),
           data["t1_meilleur_residu"] or float("nan"), len(hits)), e2)

    # ---- E_false (2) : rapport desertique fourni sans cadran ----
    fourni = bool(hits)
    data["e_false2_reserve"] = (
        "le rapport x = M_X/M_P reste une convention adoptee (papier "
        "l. 966-1000, falsificateur F5) : les dix vecteurs kappa de V96 "
        "sont des cadran (inputs ajustes, precedent V105) et les "
        "candidats entiers certifies ne closent pas la rencontre")
    chk("T2 : E_false (2) — le rapport desertique est fourni sans "
        "cadran ? %s — attendu FAUX, la garde passe si FAUX"
        % ("VRAI" if fourni else "FAUX"), not fourni)

    # ---- E_false (3) : le cinquieme est derive ----
    derive = bool(hits)
    chk("T3 : E_false (3) — le cinquieme pese est derive ? %s "
        "(c_derive = 1 - 16 pi x = %.9f rejoue a %.4f sigma de la "
        "fenetre, avec x conventionnel) — attendu FAUX, la garde passe "
        "si FAUX"
        % ("VRAI" if derive else "FAUX", 1.0 - 16.0 * math.pi * x_res,
           abs((1.0 - 16.0 * math.pi * x_res - C5_ANCRE)
               / SIGMA5_ANCRE)), not derive)

    # ---- statut ----
    data["jugement"] = (
        "aucun 6-uplet construit mecaniquement sur les entiers certifies "
        "du secteur brise {8, 13, 40}, hors des dix vecteurs adoptes, ne "
        "ferme les trois equations de rencontre (meilleur residu "
        "%s) : le rapport desertique x = M_X/M_P n'est pas fourni — la "
        "fourniture derriere le cinquieme pese est epuisee sans "
        "candidat" % data["t1_meilleur_residu"]
        if not hits else
        "un kappa entier adopte hors des dix ferme la rencontre dans la "
        "fenetre : le rapport desertique est fourni par le secteur brise "
        "certifie et le cinquieme pese est plie comme derivation "
        "(variantes A35 bookees ; rouge consigne)")
    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "KAPPA-NOMME-DANS-FENETRE" if hits else "KAPPA-SANS-CANDIDAT")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
