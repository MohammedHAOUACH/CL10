#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V566 - ancre-de-l-echelle-duree-d-un-clic (ordre auteur « je veux
un automate qui predit le reel » ; 151e experience ; reservations
review/pre_registrations_root.md, V566 ; idiom table+gardes copie de
V565, aucune GPU).

Toute l'echelle du modele tient sur UNE identification jamais nommee :
l'echelle publiee `m = M_P*loop^n` suppose qu'un clic vaut `t_P`
(facteur 1), alors que l'Axiome 1 declare la cellule `a = 2 l_P`
(facteur 2 a vitesse 1), que le rayon causal certifie est `sqrt(2)`
cellules par clic (facteur `2 sqrt(2)` a la borne de vitesse), et que
l'entropie de liaison V101 (`S_bond = ln 45`) donne `G = 1/(4 ln 45)`
done une cellule `a = 2 sqrt(ln 45) = 3,9021 l_P`. Aucun de ces
facteurs n'est libre : chacun est un objet certifie.

Mesure, 4 ancres x 2 bases, sans aucun ajustement : `m_X =
(M_P/t)*base^X` pour le livre de rung booke `{3, 10}`, pour `base` =
`LOOP = 1/(16 pi)` (le facteur que la QFT rend) ou `F_10 =
0,019186391026184534` (le poids que la machine mesure elle-meme,
3,56 % plus bas) ; l'identique see-saw `m_nu = m_B^2/m_A` en eV par
coin ; la gravite derivee de `ln 45`. Statuts boques :
`ANCRE-CONDITIONNELLE` (gardes vertes — l'ancre est encadree,
l'identification manquante est nommee) ou `ANCRE-HORS-GARDE` ; rouge
`MESURE-HORS-CADRE` si une entree manque.

RESERVE : PAS une derivation de l'unite. L'identification manquante
(« une liaison = une aire de Planck ») est nommee ; l'experience
consigne que `118,57` GeV vient de la base rendue par la QFT, pas de
la base mesuree par la machine (`82,53` GeV a l'ancre declaree).

Self-test : V566_DEV_SMOKE=1 python experiments/root_rebuild/
V566_ancre_echelle/V566_ancre_echelle.py
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V566_DEV_SMOKE") == "1"
sys.path.insert(0, ROOT)

T0 = time.time()
checks = []
data = {}

EV_PER_GEV = 1.0e9                       # GeV -> eV
DM2_31_EV = 5.0e-2                       # ancre declaree, sqrt|dm2_31|
SUM_MNU_BOUND_EV = 0.12                  # ancre declaree, cosmologie


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%-34s %s%s" % (name, "OK" if ok else "FAIL", (" " + detail) if detail else ""))


def load(rel):
    with open(os.path.join(ROOT, rel)) as fh:
        return json.load(fh)


def main():
    # ---- entrees bookees : rien n'est recalcule ici ----
    try:
        u10 = __import__("cl10.u10pred", fromlist=["x"])
        cell = __import__("cl10.cell", fromlist=["x"])
        M_P = float(u10.M_PLANCK)
        LOOP_NAT = float(u10.LOOP)
        RUNGS = (int(cell.RUNG_A), int(cell.RUNG_B))
        v101 = load("experiments/gauged_layer/V101_bond_current_ground_state/"
                    "results/v101_bond_current_ground_state.json")
        S_BOND = float(v101["data"]["S_ground"])
        lw = load("LEAN/loop_weight_residuals.json")
        LOOP_OWN = float(lw["class_table"]["F10_anchor_from_the_paper"])
        v133 = load("experiments/couplings_unification/V133_desert_pi64/"
                    "results/v133_desert_pi64.json")
        M_X = float(v133["data"]["control_half_25"]["M_X_GeV"])
    except Exception as exc:                       # entree absente
        data["checks"] = checks
        data["status"] = "MESURE-HORS-CADRE"
        data["detail"] = repr(exc)
        data["duree_s"] = round(time.time() - T0, 1)
        data["smoke"] = SMOKE
        return data

    log("ancres bookees : M_P=%.6e GeV, LOOP=%.17g, F_10=%.17g, ln45=%.16f, M_X=%.6e"
        % (M_P, LOOP_NAT, LOOP_OWN, S_BOND, M_X))

    # ---- gardes d'entree ----
    ln45 = math.log(45.0)
    chk("G1_S_bond_rejoue_ln45", abs(S_BOND - ln45) <= 1e-9,
        "ecart %.3e" % abs(S_BOND - ln45))
    chk("G2_ancre_propre_rejouee", abs(LOOP_OWN - 0.019186391026184534) <= 1e-15)
    chk("G3_loop_nat_rejoue_1_sur_16pi", abs(LOOP_NAT - 1.0 / (16.0 * math.pi)) <= 1e-15)

    # ---- la gravite derivee de ln 45 (nombres de prose, ici rejoues) ----
    G_BOND = 1.0 / (4.0 * ln45)
    a_over_lP_bond = 2.0 * math.sqrt(ln45)
    data["gravite"] = {
        "S_bond_booked": S_BOND, "ln45_exact": ln45,
        "G_1_sur_4ln45": G_BOND, "16piG": 16.0 * math.pi * G_BOND,
        "4ln45": 4.0 * ln45, "a_over_lP": a_over_lP_bond,
    }
    chk("G4_prose_gravite_rejouee",
        abs(4.0 * ln45 - 15.2266) <= 1e-4 and abs(16.0 * math.pi * G_BOND - 3.3012) <= 1e-4,
        "4ln45=%.4f 16piG=%.4f" % (4.0 * ln45, 16.0 * math.pi * G_BOND))
    chk("G5_facteur_cellule_sqrt_ln45", abs(a_over_lP_bond / 2.0 - 3.9021 / 2.0) <= 1e-4,
        "a/l_P=%.4f" % a_over_lP_bond)

    # ---- la table 4 ancres x 2 bases ----
    anchors = [
        ("clic=t_P (convention de la prose)", 1.0,
         "l'echelle publiee m = M_P*loop^n suppose un clic = t_P"),
        ("cellule = 2 l_P (Axiome 1)", 2.0,
         "a vitesse 1, un clic franchit une cellule de 2 l_P"),
        ("borne de vitesse, rayon causal sqrt(2)", 2.0 * math.sqrt(2.0),
         "le pas saute sqrt(2) cellules par clic ; a = 2 l_P"),
        ("cellule = 2 sqrt(ln 45) l_P (V101)", a_over_lP_bond,
         "G = 1/(4 ln 45) : une liaison = une aire de Planck"),
    ]
    bases = [("rendue_par_la_QFT", LOOP_NAT), ("mesuree_par_la_machine", LOOP_OWN)]
    table = []
    for aname, t, why in anchors:
        for bname, base in bases:
            m_a = (M_P / t) * base ** RUNGS[0]
            m_b = (M_P / t) * base ** RUNGS[1]
            m_nu = (m_b * m_b / m_a) * EV_PER_GEV
            table.append({
                "ancre": aname, "t_en_tP": t, "base": bname, "loop": base,
                "m_A_GeV": m_a, "m_B_GeV": m_b, "m_nu_eV": m_nu,
                "coupure_GeV": M_P / t, "justification": why,
                "m_nu_sur_dm2_31": m_nu / DM2_31_EV,
                "sum_mnu_sur_plafond": 3.0 * m_nu / SUM_MNU_BOUND_EV,
            })
    data["rungs_booked"] = list(RUNGS)
    data["table_ancre_x_base"] = table
    data["rapport_bases"] = LOOP_OWN / LOOP_NAT
    data["deficit_pourcent"] = 100.0 * (1.0 - LOOP_OWN / LOOP_NAT)

    # ---- le chiffre phare, et son encadrement d'ancre ----
    flagship = [r for r in table if r["t_en_tP"] == 1.0]
    data["flagship"] = {
        "publie_118_57_rejoue": abs(flagship[0]["m_B_GeV"] - 118.57) <= 5e-3,
        "m_B_base_QFT_GeV": flagship[0]["m_B_GeV"],
        "m_B_base_machine_GeV": flagship[1]["m_B_GeV"],
        "m_A_base_QFT_GeV": flagship[0]["m_A_GeV"],
        "publie_9_6132e13_rejoue": abs(flagship[0]["m_A_GeV"] / 9.6132e13 - 1.0) <= 5e-4,
        "m_B_encadre_GeV": [min(r["m_B_GeV"] for r in table), max(r["m_B_GeV"] for r in table)],
        "m_nu_encadre_eV": [min(r["m_nu_eV"] for r in table), max(r["m_nu_eV"] for r in table)],
    }
    chk("G6_prose_m_B_rejouee", data["flagship"]["publie_118_57_rejoue"],
        "m_B(ancre declaree, base QFT) = %.4f GeV" % flagship[0]["m_B_GeV"])
    chk("G7_prose_m_A_rejoue", data["flagship"]["publie_9_6132e13_rejoue"],
        "m_A = %.6e GeV" % flagship[0]["m_A_GeV"])

    # ---- coherence de coupure : la rencontre doit rester sous la coupure ----
    chk("G8_coupure_dessus_rencontre", all(r["coupure_GeV"] > M_X for r in table),
        "min coupure %.4e vs M_X %.4e GeV" % (min(r["coupure_GeV"] for r in table), M_X))

    # ---- l'identique see-saw est bien m_B^2/m_A ----
    ref = next(r for r in table if r["t_en_tP"] == 1.0 and r["loop"] == LOOP_NAT)
    chk("G9_seesaw_rejoue", abs(ref["m_nu_eV"] - (ref["m_B_GeV"] ** 2 / ref["m_A_GeV"]) * EV_PER_GEV)
        <= 1e-12 * ref["m_nu_eV"], "m_nu = %.6f eV" % ref["m_nu_eV"])

    data["ancre_manquante"] = ("une liaison = une aire de Planck : c'est cette identification "
                               "qui choisirait t = 2 sqrt(ln 45) ; elle est declaree entree du "
                               "secteur gravitationnel, pas derivee du root")
    allgreen = all(c["pass"] for c in checks)
    data["status"] = "ANCRE-CONDITIONNELLE" if allgreen else "ANCRE-HORS-GARDE"
    log("statut %s ; m_B(phare, machine) = %.2f GeV ; encadre %.2f..%.2f GeV"
        % (data["status"], flagship[1]["m_B_GeV"], *data["flagship"]["m_B_encadre_GeV"]))
    return data


if __name__ == "__main__":
    out = main()
    out["checks"] = checks
    out["duree_s"] = round(time.time() - T0, 1)
    out["smoke"] = SMOKE
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    path = os.path.join(HERE, "results", "v566_ancre_echelle%s.json" % ("_smoke" if SMOKE else ""))
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    log("ecrit %s" % path)
    sys.exit(0 if out["status"] == "ANCRE-CONDITIONNELLE" else 1)
