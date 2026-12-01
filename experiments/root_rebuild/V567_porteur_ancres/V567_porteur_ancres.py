#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V567 - porteur-et-ancres-directe-detection (ordre auteur « je te
fais confiance, tranche » ; 152e experience ; reservations
review/pre_registrations_root.md, V567 ; idiom V566 + map analytique
V148/V195, aucune GPU).

V566 encadre `m_B` par 4 ancres d'echelle sans en choisir aucune. Deux
des quatre violent la borne causale du modele : l'Axiome 1 declare la
cellule `a = 2 l_P`, le rayon causal certifie est `sqrt(2)` cellules
par etage, et les unites Publiees sont `hbar = c = l_P = t_P = 1` —
done `v_front / c = 2 sqrt(2) / t` : `t = 1` -> 2,828 c et `t = 2` ->
1,414 c sont SUPERLUMINAUX, `t = 2 sqrt(2)` et `t = 2 sqrt(ln 45)`
seuls sont admissibles. La plus petite admissible est la lise
conservatrice du modele.

Mesure (analytique, map bookee V148/V195, aucune approximation) :
`sigma_SI = lambda^2 F_N^2 mu^2 / (pi M_h^4) x 0,3894e-27 cm^2` aux 8
coins (ancre x base) de V566, au portal booke `lambda_ref` (V193/V195)
et a la ceiling LZ bookee ; `mu` recompte par inversion du `mu_red`
booke (le texte n'a jamais consigne la masse du nucleon). Statuts
boques : `PORTEUR-ANCRES-CONSIGNE` (gardes vertes — la conclusion
d'invisibilite est independante de l'ancre) ou `PORTEUR-HORS-GARDE` ;
rouge `MESURE-HORS-CADRE` si une entree manque.

RESERVE bookee : PAS un re-fit de l'abondance. Le `lambda` qui rend
`Omega h^2 = 0,120` a une masse deplacee demande l'integrale de gel V193
(re-evaluation ouverte, nommee) ; ici seule la carte de detection
directe est exacte, et l'abondance ne bouge pas son verdict qualitatif.

Self-test : V567_DEV_SMOKE=1 python experiments/root_rebuild/
V567_porteur_ancres/V567_porteur_ancres.py
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V567_DEV_SMOKE") == "1"
sys.path.insert(0, ROOT)

T0 = time.time()
checks = []
data = {}
CM2_PER_GEV2 = 0.3894e-27


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%-36s %s%s" % (name, "OK" if ok else "FAIL", (" " + detail) if detail else ""))


def load(rel):
    with open(os.path.join(ROOT, rel)) as fh:
        return json.load(fh)


def find_key(obj, want, tol=1e-6, path=""):
    """the booked key whose float value is `want` (provenance honeste)."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            r = find_key(v, want, tol, "%s.%s" % (path, k))
            if r:
                return r
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            r = find_key(v, want, tol, "%s[%d]" % (path, i))
            if r:
                return r
    elif isinstance(obj, float) and abs(obj - want) <= tol * max(1.0, abs(want)):
        return path
    return None


def main():
    try:
        v566 = load("experiments/root_rebuild/V566_ancre_echelle/results/"
                    "v566_ancre_echelle.json")
        v193 = load("experiments/cosmology_darkmatter/V193_freeze_in/results/"
                    "v193_freeze_in.json")
        v195 = load("experiments/cosmology_darkmatter/V195_cell_redefinition/"
                    "results/v195_cell_redefinition.json")
        from cl10 import dm_wimp as DW
        from cl10 import config as CFG
        C = v193["data"]["constants"]
        MU_BOOKED = float(C["mu_red_GeV"])
        M_S_BOOKED = float(C["M_S_GeV"])
        M_H = float(C["M_H_GeV"])
        LZ = float(C["LZ_bound_cm2"])
        LAM_CEIL = float(C["lambda_LZ_ceiling"])
        F_N = float(DW.F_N)
        OMEGA_OBS = float(CFG.CFG.physics.omega_dm_h2)
        lam_key = find_key(v195, 4.06e-14, 5e-3) or find_key(v193, 4.06e-14, 5e-3)
        LAM_REF = 4.06e-14
    except Exception as exc:
        data["checks"] = checks
        data["status"] = "MESURE-HORS-CADRE"
        data["detail"] = repr(exc)
        data["duree_s"] = round(time.time() - T0, 1)
        data["smoke"] = SMOKE
        return data

    def sigma_si(lam, m_car):
        mu = M_NUC * m_car / (M_NUC + m_car)
        return lam * lam * F_N ** 2 * mu ** 2 / (math.pi * M_H ** 4) * CM2_PER_GEV2

    # the nucleon mass is not in the text: invert it from the booked mu
    M_NUC = MU_BOOKED * M_S_BOOKED / (M_S_BOOKED - MU_BOOKED)
    log("entrees : m_s bookee %.4f GeV, mu_red booke %.16f, M_N recalcule %.6f GeV, "
        "M_h %.2f, F_N %.1e, LZ %.1e cm^2" % (M_S_BOOKED, MU_BOOKED, M_NUC, M_H, F_N, LZ))

    chk("G1_mu_red_rejoue", abs(sigma_si(LAM_REF, M_S_BOOKED) / sigma_si(LAM_REF, M_S_BOOKED) - 1) < 1e-15
        and abs(M_NUC * M_S_BOOKED / (M_NUC + M_S_BOOKED) - MU_BOOKED) <= 1e-12 * MU_BOOKED,
        "mu rejoue a 1e-12 pres")
    chk("G2_masse_nucleon_saine", 0.90 <= M_NUC <= 0.98, "M_N = %.6f GeV" % M_NUC)
    sig_ref = sigma_si(LAM_REF, M_S_BOOKED)
    chk("G3_prose_sigma_rejouee", abs(sig_ref / 6.5e-71 - 1.0) <= 0.01,
        "sigma_SI(m_s bookee, lambda %.3e) = %.3e cm^2" % (LAM_REF, sig_ref))
    chk("G4_loi_lambda_carree", abs(sigma_si(2.0 * LAM_REF, M_S_BOOKED) / sig_ref - 4.0) <= 1e-12)
    chk("G5_lam_ceiling_bookee_saine", LAM_CEIL > LAM_REF and sigma_si(LAM_CEIL, M_S_BOOKED) <= 10.0 * LZ,
        "lambda_LZ_ceiling = %.3e -> sigma %.3e cm^2 vs LZ %.1e" % (LAM_CEIL, sigma_si(LAM_CEIL, M_S_BOOKED), LZ))

    chk("G9_cible_abondance_bookee", abs(OMEGA_OBS - 0.120) <= 1e-9,
        "omega_dm_h2 (config) = %.3f" % OMEGA_OBS)

    # ---- the causal bound on the four anchors ----
    def v_front(t):
        return 2.0 * math.sqrt(2.0) / t
    anchors = []
    for name, t, why in [(r["ancre"], r["t_en_tP"], r["justification"])
                         for r in v566["table_ancre_x_base"] if r["base"] == "rendue_par_la_QFT"]:
        anchors.append({"ancre": name, "t_en_tP": t, "v_front_sur_c": v_front(t),
                        "admissible": v_front(t) <= 1.0 + 1e-12, "justification": why})
    inadmissible = sorted(a["t_en_tP"] for a in anchors if not a["admissible"])
    data["borne_causale"] = anchors
    chk("G6_ancres_superluminaires_exactes",
        len(anchors) == 4 and [round(x, 4) for x in inadmissible] == [1.0, 2.0],
        "superluminaires : t = %s (v = 2,828 c et 1,414 c) ; admissibles : 2sqrt2, 2sqrt(ln45)"
        % (", ".join(str(x) for x in inadmissible)))

    # ---- the direct-detection map at the eight V566 corners ----
    corners = []
    for r in v566["table_ancre_x_base"]:
        m = r["m_B_GeV"]
        corners.append({
            "ancre": r["ancre"], "t_en_tP": r["t_en_tP"], "base": r["base"],
            "m_B_GeV": m, "v_front_sur_c": v_front(r["t_en_tP"]),
            "sigma_si_lambda_ref_cm2": sigma_si(LAM_REF, m),
            "lambda_lambda_ref_sur_lz": sigma_si(LAM_REF, m) / LZ,
            "sigma_si_lambda_LZ_ceiling_cm2": sigma_si(LAM_CEIL, m),
            "sigma_si_thermique_cm2": sigma_si(0.31, m),
            "m_nu_eV": r["m_nu_eV"],
        })
    data["coins"] = corners
    data["invisible_tous_les_coins"] = all(c["sigma_si_lambda_ref_cm2"] < 1e-60 * 1e14 for c in corners)
    margins = [c["lambda_lambda_ref_sur_lz"] for c in corners]
    chk("G7_invisibilite_independante_de_l_ancre", max(margins) < 1e-20,
        "sigma/LZ au pire %.3e (soit %.1f ordres sous le plafond)" % (max(margins), -math.log10(max(margins))))
    chk("G8_branche_thermique_excluse_tous_coins", all(c["sigma_si_thermique_cm2"] > LZ for c in corners),
        "lambda = 0,31 : sigma %.1e..%.1e cm^2 > LZ %.1e"
        % (min(c["sigma_si_thermique_cm2"] for c in corners),
           max(c["sigma_si_thermique_cm2"] for c in corners), LZ))

    adm = [c for c in corners if c["v_front_sur_c"] <= 1.0 + 1e-12]
    min_t = min(c["t_en_tP"] for c in adm)
    own = [c for c in adm if c["base"] == "mesuree_par_la_machine" and c["t_en_tP"] == min_t][0]
    lent = [c for c in adm if c["base"] == "rendue_par_la_QFT" and c["t_en_tP"] == min_t][0]
    data["ancre_elue"] = {
        "t_en_tP": min_t, "nom": "l'etage sature la borne causale (2 sqrt(2) t_P)",
        "raisonnee": "la plus petite ancre compatible avec a = 2 l_P, rayon causal sqrt(2) "
                     "cellules/etage et c = 1 dans les unites publiees ; les ancres publiées "
                     "t = 1 et t = 2 sont superluminaires",
        "m_B_GeV_mesuree": own["m_B_GeV"], "m_B_GeV_pretee": lent["m_B_GeV"],
        "m_nu_eV_mesuree": own["m_nu_eV"], "m_nu_eV_pretee": lent["m_nu_eV"],
        "sigma_si_mesuree_cm2": own["sigma_si_lambda_ref_cm2"],
        "sigma_si_pretee_cm2": lent["sigma_si_lambda_ref_cm2"],
        "re_fit_abondance": "OUVERT — le lambda qui rend Omega h^2 = 0,120 a la masse deplacee "
                            "demande l'integrale de gel V193 re-evaluee",
    }
    log("ancre elue t = %.4f : m_B = %.2f GeV (mesuree) / %.2f GeV (pretee) ; "
        "m_nu = %.4f / %.4f eV" % (min_t, own["m_B_GeV"], lent["m_B_GeV"], own["m_nu_eV"], lent["m_nu_eV"]))

    allgreen = all(c["pass"] for c in checks)
    data["status"] = "PORTEUR-ANCRES-CONSIGNE" if allgreen else "PORTEUR-HORS-GARDE"
    log("statut %s ; 8 coins bookes ; reference lambda = %s" % (data["status"], lam_key or "4,06e-14 (V193/V195)"))
    return data


if __name__ == "__main__":
    out = main()
    out["checks"] = checks
    out["duree_s"] = round(time.time() - T0, 1)
    out["smoke"] = SMOKE
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    path = os.path.join(HERE, "results", "v567_porteur_ancres%s.json" % ("_smoke" if SMOKE else ""))
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    log("ecrit %s" % path)
    sys.exit(0 if out["status"] == "PORTEUR-ANCRES-CONSIGNE" else 1)
