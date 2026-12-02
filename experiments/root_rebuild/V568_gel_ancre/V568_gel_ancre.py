#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V568 - gel-ancre-resolue (ordre auteur « fait le alors » ; 153e
experience ; reservations review/pre_registrations_root.md, V568 ;
idiom V567, import de V193, aucune GPU).

L'item ouvert nomme par V567 : le `lambda` qui rend `Omega h^2 =
0,120` a une masse deplacee (ancres V566) demande l'integrale de gel
V193 re-evaluee, pas simulee par une loi d'echelle. On re-evalue ici
le mecanisme d'enregistrement de V193 (noyau `K1 p_f`, variante
D-off — la seule solution enregistree sous le plafond LZ) aux 8 coins
ancre x base de V566, grilles figees identiques (table NX=256,
nsub=8000, x lineaire de 1 a 80, trapz — le code de V193 par import,
`M_S` pilote par coin), on resout `lambda_sol(m) = sqrt(0,120 /
C_FI(m))`, on lit la carte V148 au couple re-evalue et au `mu`
recompte, et on verifie que le regime auto-coherent reste le gel a
chaque coin.

Gardes figees a l'inscription : (P1) rejouer le coin booke — C_FI a
1e-3 relatif du booke `7,271690157965049e25`, lambda_sol a 1e-3 du
booke `4,0623088619285984e-14`, sigma a 1e-2 du booke
`6,482041867030838e-71` ; (P2) `M_N` dans [0,90 ; 0,98] GeV par
inversion du `mu_red` booke ; (P3) `lambda_sol <= lambda_th` (regime
gel auto-coherent) aux 8 coins ; (P4) aux ancres admissibles
(`t >= 2 sqrt(2)`), `sigma_SI` au couple re-evalue sous `1e-15` du
plafond LZ ; (P5) `sigma(0,31) > 2 x LZ` aux 8 coins ; (P6) `C_FI`
strictement croissant avec la masse du porteur sur les 8 coins.

Statut booke : `GEL-ANCRE-CONSIGNE` (toutes les gardes vertes),
`GEL-ANCRE-HORS-GARDE` sinon ; rouge `MESURE-HORS-CADRE` si une
entree manque. PAS de re-fit : aucun nombre publie ne bouge.

Self-test : V568_DEV_SMOKE=1 python experiments/root_rebuild/
V568_gel_ancre/V568_gel_ancre.py
"""
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V568_DEV_SMOKE") == "1"
sys.path.insert(0, ROOT)

T0 = time.time()
checks = []
data = {}

# ---- the booked inputs ------------------------------------------------------
def load(rel):
    with open(os.path.join(ROOT, rel)) as fh:
        return json.load(fh)


def load_v193():
    spec = importlib.util.spec_from_file_location(
        "v193", os.path.join(ROOT, "experiments/cosmology_darkmatter/"
                                   "V193_freeze_in/V193_freeze_in.py"))
    v193 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v193)          # main() is guarded; defines only
    return v193


# ---- the frozen assembly (verbatim V193 grids, mass-patched globals) --------
NX, NSUB, XMAX = 256, 8000, 80.0


def cfi_at(v193, m):
    """C_FI at carrier mass m: the recorded mechanism (K1 p_f, D-off)."""
    v193.M_S = m
    xgrid = np.exp(np.linspace(0.0, math.log(XMAX), NX))
    hh = np.array([v193.conv_average(v193.k1_s, v193.M_H, m / x)
                   for x in xgrid])
    xg = np.linspace(1.0, XMAX, NSUB)
    hh_i = np.interp(xg, xgrid, hh)
    integr = hh_i * np.array([v193.n_mb(x, v193.M_H) ** 2
                              / (v193.hubble(x) * x * x) for x in xg])
    return m * v193.S0 * v193._trapz(integr, xg) / v193.RHO_C


def om_eq_at(v193, m):
    v193.M_S = m
    return m * v193.S0 * (v193.n_mb(1.0, m) / v193.s_ent(1.0)) / v193.RHO_C


def main():
    try:
        v193 = load_v193()
        v566 = load("experiments/root_rebuild/V566_ancre_echelle/results/"
                    "v566_ancre_echelle.json")
        v193j = load("experiments/cosmology_darkmatter/V193_freeze_in/"
                     "results/v193_freeze_in.json")
        C = v193j["data"]["constants"]
        MU_BOOKED = float(C["mu_red_GeV"])
        M_S_BOOKED = float(C["M_S_GeV"])
        LZ = float(C["LZ_bound_cm2"])
        BOOKED_CFI = 7.271690157965049e25
        BOOKED_LAM = 4.0623088619285984e-14
        BOOKED_SIG = 6.482041867030838e-71
        OMEGA = float(C.get("Omega_obs_h2", 0.120))
        LAM_THERM = 0.31
        F_N, CM2, M_H = v193.F_N, v193.CM2, v193.M_H
        corners_in = v566["table_ancre_x_base"] \
            if "table_ancre_x_base" in v566 \
            else v566["data"]["table_ancre_x_base"]
        assert len(corners_in) == 8, len(corners_in)
    except Exception as exc:
        data["checks"] = checks
        data["status"] = "MESURE-HORS-CADRE"
        data["detail"] = repr(exc)
        data["duree_s"] = round(time.time() - T0, 1)
        data["smoke"] = SMOKE
        return data

    def log(msg):
        print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)

    def chk(name, ok, detail=""):
        checks.append({"name": name, "pass": bool(ok), "detail": detail})
        log("%-40s %s%s" % (name, "OK" if ok else "FAIL",
                             (" " + detail) if detail else ""))

    # the nucleon mass, inverted from the booked mu (V567 idiom)
    M_NUC = MU_BOOKED * M_S_BOOKED / (M_S_BOOKED - MU_BOOKED)
    log("entrees : mecanisme V193 K1 p_f D-off, M_N recalcule %.6f GeV, "
        "OMEGA %.3f, LZ %.1e cm^2" % (M_NUC, OMEGA, LZ))

    def sigma_si(lam, m_car):
        mu = m_car * M_NUC / (m_car + M_NUC)
        return lam * lam * F_N * F_N * mu * mu / (math.pi * M_H ** 4) * CM2

    chk("P2_masse_nucleon_saine", 0.90 <= M_NUC <= 0.98,
        "M_N = %.6f GeV (inversion du mu_red booke)" % M_NUC)

    rows = []
    for r in corners_in:
        m = float(r["m_B_GeV"])
        cfi = cfi_at(v193, m)
        omeq = om_eq_at(v193, m)
        lam_sol = math.sqrt(OMEGA / cfi)
        lam_th = math.sqrt(omeq / cfi)
        rows.append({
            "ancre": r["ancre"], "t_en_tP": r["t_en_tP"], "base": r["base"],
            "m_B_GeV": m,
            "C_FI_reevalue": cfi,
            "lambda_sol_reevalue": lam_sol,
            "lambda_th": lam_th,
            "regime_auto-coherent": "gel" if lam_sol <= lam_th else "gel-de-gel",
            "sigma_SI_au Couple_reevalue_cm2": sigma_si(lam_sol, m),
            "sigma_SI_0.31_cm2": sigma_si(LAM_THERM, m),
            "sigma_au Couple_sur_LZ": sigma_si(lam_sol, m) / LZ,
            "sigma_0.31_sur_LZ": sigma_si(LAM_THERM, m) / LZ,
        })

    # ---- P1: the booked corner replays on the same footing ------------------
    booked = [r for r in rows if abs(r["m_B_GeV"] - M_S_BOOKED) < 1e-9
              and r["t_en_tP"] == 1.0]
    assert len(booked) == 1, booked
    b = booked[0]
    chk("P1_rejoue_coin_booke",
        abs(b["C_FI_reevalue"] / BOOKED_CFI - 1.0) < 1e-3
        and abs(b["lambda_sol_reevalue"] / BOOKED_LAM - 1.0) < 1e-3
        and abs(b["sigma_SI_au Couple_reevalue_cm2"] / BOOKED_SIG - 1.0) < 1e-2,
        "C_FI %.6e (%.1e rel), lambda %.4e (%.1e rel), sigma %.3e"
        % (b["C_FI_reevalue"], b["C_FI_reevalue"] / BOOKED_CFI - 1.0,
           b["lambda_sol_reevalue"], b["lambda_sol_reevalue"] / BOOKED_LAM - 1.0,
           b["sigma_SI_au Couple_reevalue_cm2"]))

    # ---- P3: regime self-consistency stays freeze-in at every corner --------
    bad = [r["ancre"] + "/" + r["base"] for r in rows
           if r["regime_auto-coherent"] != "gel"]
    chk("P3_regime_gel_partout", not bad,
        "bascule : %s" % (", ".join(bad) if bad else "aucune")
        + " ; lambda_sol <= lambda_th aux 8 coins")

    # ---- P4: invisibility at the admissible anchors, re-evaluated coupling --
    adm = [r for r in rows if r["t_en_tP"] >= 2.0 * math.sqrt(2.0) - 1e-12]
    chk("P4_invisibilite_ancres_admissibles",
        all(r["sigma_au Couple_sur_LZ"] < 1e-15 for r in adm),
        "pire sigma/LZ = %.3e (%d coins admissibles, marge figee 1e-15)"
        % (max(r["sigma_au Couple_sur_LZ"] for r in adm), len(adm)))

    # ---- P5: the thermal branch stays closed everywhere ----------------------
    chk("P5_branche_thermique_close",
        all(r["sigma_0.31_sur_LZ"] > 2.0 for r in rows),
        "min sigma(0,31)/LZ = %.3f" % min(r["sigma_0.31_sur_LZ"] for r in rows))

    # ---- P6: C_FI strictly increasing in the carrier mass --------------------
    by_mass = sorted(rows, key=lambda r: r["m_B_GeV"])
    mono = all(by_mass[i]["C_FI_reevalue"] < by_mass[i + 1]["C_FI_reevalue"]
               for i in range(7))
    chk("P6_CFI_croissant_avec_la_masse", mono,
        "de %s a %s" % ("%.1f" % by_mass[0]["m_B_GeV"],
                        "%.1f" % by_mass[-1]["m_B_GeV"]))

    # ---- the recorded number: the elected corner, integral vs prefactor -----
    elec = [r for r in adm if abs(r["t_en_tP"] - 2.0 * math.sqrt(2.0)) < 1e-9
            and r["base"] == "rendue_par_la_QFT"]
    e = elec[0]
    naive_lam = BOOKED_LAM * math.sqrt(M_S_BOOKED / e["m_B_GeV"])
    data["coinelu"] = {
        "ancre": e["ancre"], "base": e["base"], "m_B_GeV": e["m_B_GeV"],
        "C_FI_reevalue": e["C_FI_reevalue"],
        "lambda_reevalue": e["lambda_sol_reevalue"],
        "lambda_naif_prefacteur_seul": naive_lam,
        "rapport_integrale_sur_naif": e["lambda_sol_reevalue"] / naive_lam,
        "sigma_SI_cm2": e["sigma_SI_au Couple_reevalue_cm2"],
        "remarque": "le rapport n'est pas 1 : l'integrale bouge par le bain "
                    "thermique, pas par le seul prefacteur — c'est le nombre "
                    "que V567 laissait ouvert",
    }
    log("coinelu : lambda re-evalue %.4e vs naif %.4e (rapport %.3f) ; "
        "sigma %.3e cm^2" % (e["lambda_sol_reevalue"], naive_lam,
                              e["lambda_sol_reevalue"] / naive_lam,
                              e["sigma_SI_au Couple_reevalue_cm2"]))

    data["coins"] = rows
    allgreen = all(c["pass"] for c in checks)
    data["status"] = "GEL-ANCRE-CONSIGNE" if allgreen else "GEL-ANCRE-HORS-GARDE"
    log("statut %s ; 8 coins re-evalues ; mecanisme K1 p_f D-off" % data["status"])
    return data


if __name__ == "__main__":
    out = main()
    out["id"] = "V568_gel_ancre"
    out["tier"] = 5
    out["programme"] = "V568"
    out["property"] = ("the booked freeze-in integral, re-evaluated at the "
                       "eight anchor x base corners: the resolved coupling "
                       "at the elected anchor, integral not scaling law")
    out["checks"] = checks
    out["duree_s"] = round(time.time() - T0, 1)
    out["smoke"] = SMOKE
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    path = os.path.join(HERE, "results",
                        "v568_gel_ancre%s.json" % ("_smoke" if SMOKE else ""))
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print("ecrit %s" % path)
    sys.exit(0 if out["status"] == "GEL-ANCRE-CONSIGNE" else 1)
