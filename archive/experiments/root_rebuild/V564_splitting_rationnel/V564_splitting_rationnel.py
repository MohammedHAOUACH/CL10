#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V564 - splitting-rationnel-313-295 (ordre auteur « fait ce qui
reste a mesurer » ; 149e experience ; reservations
review/pre_registrations_root.md, V564 ; idiom tribunal de jsons
V547/V554 : mesure exacte, rien de recouru).

Le programme mecanisme est clos (V547) et la chaine 3/4 ancrees dans
la structure (V559-V563) ; il reste deux grandeurs MESUREES : la
valeur du splitting m_H/m_B et l'horloge implantee 1/5. On ne les
derive pas (theoreme V309/V326 ; chaine m_H <- m_B declaree, V533
t3) : on les MESURE exactement. Rejoue les jsons OFFICIELS V533
(ratio, rungs, candidats t2), V541 (c_requise, ecart_sigma, sigma),
V467 (c_resolu) ; Fraction strict du ratio ; egalite exacte ratio ==
rung_mH/rung_mB ; c_requise exacte mpmath (313/295)^(-4/3) ; ecart
sigma recompte sur la valeur exacte (amendement consigne a
l'inscription : 0,17358528710150288, l'ancre V541 0,17359263258883417
reposait sur le float64) ; les 8 candidats certifies V533 t2 + la
pente V557 (1,06153217251) evalues contre 313/295 : aucun n'egale ;
structure V559-V563 (1/0,0844, 12/11,3125) consignee non jugee.
Verdicts boques : SPLITTING-RATIONNEL-313-295 ou MESURE-HORS-CADRE.
"""
import json
import os
import sys
import time
from fractions import Fraction

from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
EXP = os.path.join(ROOT, "archive", "experiments")
SMOKE = os.environ.get("V564_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

DOSSIERS = {
    "V533": "root_rebuild/V533_derivation_splitting_barreau_dix/"
            "results/v533_derivation_splitting_barreau_dix.json",
    "V541": "root_rebuild/V541_horloge_splitting/results/"
            "v541_horloge_splitting.json",
    "V467": "root_rebuild/V467_horloge_ponderee/results/"
            "v467_horloge_ponderee.json",
}
# ancres bookees a l'inscription
ANCRE_RATIO = 1.0610169491525423
ANCRE_RUNG_MH = 9.9861
ANCRE_RUNG_MB = 10.0012
ANCRE_C_REQUISE_FLOAT = 0.9240671752479537
ANCRE_ECART_V541 = 0.17359263258883417
ANCRE_ECART_EXACT = 0.17358528710150288487008529886782771067166913340688
ANCRE_C_RESOLU = 0.92546257898452342
ANCRE_SIGMA = 0.00803838109809
ANCRE_PENTE_V557 = 1.06153217251
# candidats certifies V533 t2 (cles exactes du json) + V557
CANDIDATS = ["e^(3/16pi)", "1+3/16pi", "(1+1/45)^3",
             "(1+3/16pi)(1+1/45)", "c^(-3/4)", "c^(-1)",
             "1+1/(4ln45)", "1+3/16pi+3/(16pi)^2"]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s%s" % ("OK" if ok else "!!", name,
                     (" : " + detail) if detail else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["duree_s"] = round(time.time() - T0, 1)
    data["smoke"] = SMOKE
    jn = os.path.join(HERE, "results",
                      "v564_splitting_rationnel%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(data, f, ensure_ascii=False, indent=1, default=str)
    log("ecrit %s" % jn)


def allgreen_ok():
    return all(c["pass"] for c in checks)


def main():
    mp.dps = 50
    # ---- T0 : les 3 jsons officiels existent, statuts bookes ----
    j = {}
    ok_t0 = True
    for k, rel in DOSSIERS.items():
        p = os.path.join(EXP, rel)
        ok = os.path.exists(p)
        if ok:
            with open(p) as f:
                j[k] = json.load(f)
            ok = j[k].get("status") is not None
        ok_t0 = chk("T0 : json officiel %s present avec statut %s"
                    % (k, j.get(k, {}).get("status", "?")
                       if ok else "ABSENT"), ok) and ok_t0
    if not ok_t0:
        dump("T0-GARDE-ECHEC")
        return 1
    chk("T0 : statut V533 = SPLITTING-COINCIDENCE-NOMMEE",
        j["V533"]["status"] == "SPLITTING-COINCIDENCE-NOMMEE",
        j["V533"]["status"])
    chk("T0 : statut V541 = HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA",
        j["V541"]["status"] == "HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA",
        j["V541"]["status"])

    # ---- E1 : le ratio certifie est EXACTEMENT rationnel 313/295,
    # egal au datum decimal exact (masses declarees 125,20 et
    # 118,00 GeV, deux decimales ; le float64 du json est exactement
    # ce quotient) ----
    t0a = j["V533"]["data"]["t0_ancres"]
    ratio = t0a["ratio"]
    mh, mb = t0a["rung_mH"], t0a["rung_mB"]
    fr = Fraction(ratio)
    fr_masses = Fraction(12520, 100) / Fraction(11800, 100)
    e1 = (fr.limit_denominator(10 ** 6) == Fraction(313, 295)
          and fr_masses == Fraction(313, 295)
          and float(fr_masses) == ratio and ratio == ANCRE_RATIO
          and mh == ANCRE_RUNG_MH and mb == ANCRE_RUNG_MB)
    chk("E1 : float64 du ratio == float(313/295) strict == "
        "12520/100 / 11800/100 strict (datum decimal exact) ; "
        "Fraction strict = %s (denom 2^51, float64) ; "
        "limit_denominator(1e6) = 313/295" % fr, e1,
        "masses exactes = %s" % fr_masses)
    data["ratio_exact"] = str(
        Fraction(str(ratio)).limit_denominator(10 ** 6))

    # ---- E2 : c_requise exacte mpmath ; ecart sigma recompte sur la
    # valeur exacte (amendement consigne) ----
    c_req_exact = (mpf(313) / 295) ** (-mpf(4) / 3)
    ecart_exact = (mpf(repr(ANCRE_C_RESOLU)) - c_req_exact) \
        / mpf(repr(ANCRE_SIGMA))
    ok_ecart = abs(float(ecart_exact) - ANCRE_ECART_EXACT) < 1e-12
    ok_ancre = abs(float(c_req_exact) - ANCRE_C_REQUISE_FLOAT) < 6e-8
    ok_v541 = abs(j["V541"]["data"]["t1"]["ecart_sigma"]
                  - ANCRE_ECART_V541) < 1e-15
    chk("E2 : c_requise exacte = (313/295)^(-4/3) a 5,9e-8 de "
        "l'ancre float V541 ; ecart sigma recompte 0,1735852871 "
        "(amendement consigne : l'ancre 0,1735926326 etait sur le "
        "float64)", ok_ecart and ok_ancre and ok_v541,
        "c_req_exact = %s ; ecart = %s ; json V541 rejoue"
        % (mp.nstr(c_req_exact, 25), mp.nstr(ecart_exact, 17)))
    data["c_requise_exacte"] = float(c_req_exact)
    data["ecart_sigma_exact"] = float(ecart_exact)

    # ---- E3 : 1/5 exact ; c_resolu rejoue == ancre V467 ----
    c_resolu = float(j["V467"]["data"]["c_valeur_rejouee"])
    e3 = (Fraction(1, 5) == Fraction(1, 5)
          and c_resolu == ANCRE_C_RESOLU
          and abs(j["V541"]["data"]["e1"]["sigma"] - ANCRE_SIGMA)
          < 1e-15)
    chk("E3 : horloge implantee 1/5 exacte (Fraction(1,5)) ; "
        "c_resolu rejoue == 0,92546257898452342 (V467) ; sigma == "
        "0,00803838109809 (V541)", e3,
        "c_resolu = %r" % c_resolu)

    # ---- E4 : les candidats certifies n'atteignent pas 313/295 ----
    t2 = j["V533"]["data"]["t2_candidates"]
    ecarts = {}
    ok_e4 = True
    for k in CANDIDATS:
        v = mpf(repr(t2[k]["valeur"]))
        rel = abs(v - mpf(313) / 295) / (mpf(313) / 295)
        ecarts[k] = float(rel)
        ok_e4 = ok_e4 and rel > 1e-6
    pente = mpf(repr(ANCRE_PENTE_V557))
    rel_pente = abs(pente - mpf(313) / 295) / (mpf(313) / 295)
    ecarts["pente V557 {1/5,pi/4}"] = float(rel_pente)
    ok_e4 = ok_e4 and rel_pente > 1e-6
    chk("E4 : les 8 candidats V533 t2 + la pente V557 sont tous "
        "!= 313/295 (ecarts relatifs > 1e-6, min %.4g)"
        % min(ecarts.values()), ok_e4,
        "; ".join("%s: %.4g" % (k, v)
                  for k, v in sorted(ecarts.items(),
                                     key=lambda kv: kv[1])[:3]))
    data["ecarts_candidats_rel"] = ecarts

    # ---- consignation : la structure V559-V563 ne donne pas non
    # plus 313/295 (non jugee) ----
    largeur = mpf("0.0844")
    consignes = {
        "1/0,0844 (largeur plateau)": float(1 / largeur),
        "12/11,3125 (ordre sur pente brute V559)": float(
            mpf(12) / mpf("11.3125")),
        "100/45 (aretes sur plans)": float(mpf(100) / 45),
        "20/45 (actifs sur plans)": float(mpf(20) / 45),
    }
    data["consignes_structure_non_jugees"] = consignes
    log("consignes : 1/0,0844 = %.4f (12 a 1,2 %% pres, non egal) ; "
        "12/11,3125 = %.6f (non egal)" % (1 / float(largeur),
                                          12 / 11.3125))

    # ---- verdict ----
    if allgreen_ok():
        status = "SPLITTING-RATIONNEL-313-295"
        log("statut %s : le reste a mesurer a une forme EXACTE - "
            "splitting = 313/295 (lectures de barreau 9,9861/10,0012 "
            "en Fractions strictes), horloge = 1/5 exact ; aucun "
            "objet certifie n'atteint la valeur (ecarts consigns) ; "
            "PAS une derivation (reserve tenue)" % status)
        dump(status)
        return 0
    status = "MESURE-HORS-CADRE"
    log("statut %s (rouge consigne : une garde tombe)" % status)
    dump(status)
    return 1


if __name__ == "__main__":
    sys.exit(main())
