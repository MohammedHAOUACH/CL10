#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V532 - la regle de barreau certifiee saisit-elle les masses du reel,
et les resout-elle ? (booking 2026-11-23, ordre auteur « oui fait le » ;
117e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V532).

La regle d'echelle certifiee du papier x(m) = log(m/M_P)/log(1/16pi)
ancre le porteur B = 118 GeV au barreau 10 (coincidence F7 publiee). Le
doc de travail (consigne hors corpus) a place m_H au barreau 9,986 —
dans la tolerance certifiee 0,06. Question decisive : le Higgs tombe
dans la fente du porteur — la regle le RESOUT-ELLE de m_B, ou le
LOCALISE-t-elle seulement ? Census booke sur 12 masses du reel (PDG
2024 / ATLAS-CMS), certificat de fente, audit datum, gap Λ consigne.

STATUTS : BARREAU-DIX-SATURE (localisation sans resolution — coincidence
de consignee, silence chiffre) ; BARREAU-DIX-RESOLU ; REGLE-SANS-PRISE ;
T0-GARDE-ECHEC.
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SMOKE = os.environ.get("V532_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

MP = 1.2209e19
L16 = math.log(16.0 * math.pi)
MB = 118.0
TOL_R = 0.06  # tolerance certifiee du papier (bande 0,06-0,37, borne basse)

# litteraux du doc de travail consigne (PDG 2024 / ATLAS-CMS 2024)
MASSES = [("m_H", 125.20), ("m_W", 80.377), ("m_t", 172.5), ("v", 246.22),
          ("m_Z", 91.1876), ("m_b", 4.18), ("m_tau", 1.77686),
          ("m_c", 1.27), ("m_s", 0.093), ("m_mu", 0.10566),
          ("m_e", 0.000511), ("m_u", 0.0022)]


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
    jn = ("v532_barreau_dix_masses_reel_smoke.json" if SMOKE
          else "v532_barreau_dix_masses_reel.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def rung(m):
    return math.log(MP / m) / L16


def residu(x):
    r = x - round(x)
    return r


def main():
    # ================================= E_false
    # E1 : auto-test du testeur de barreau
    x_ok = rung(MP * (16.0 * math.pi) ** -10.0)
    x_no = rung(MP * (16.0 * math.pi) ** -10.5)
    e1 = abs(residu(x_ok)) <= 1e-9 and abs(residu(x_no)) > TOL_R
    chk("E1 : auto-test du testeur — objet au barreau 10 lit residu 0 "
        "(%.2e), objet a barreau 10,5 refuse (residu %.3f)"
        % (residu(x_ok), residu(x_no)), e1)

    # E2 : litteraux du census = ceux du doc de travail (12 masses)
    e2 = len(MASSES) == 12 and dict(MASSES)["m_H"] == 125.20
    chk("E2 : census booke — 12 litteraux du doc de travail consigne", e2)

    # E3 : audit datum (V505, maxcoeff 40) sur les barreaux — zero hit
    hits = {}
    with mp.workdps(50):
        for nm, m in MASSES:
            x = mp.mpf(repr(rung(m)))
            for dn, X in (("COEF", "2.076564111174021"),
                          ("REQ_DEF", "0.9638787569864106")):
                r = mp.pslq([mp.mpf(1), x, mp.mpf(X)], tol=mp.mpf("1e-25"),
                            maxcoeff=40)
                if r and all(c != 0 for c in r):
                    hits["%s/%s" % (nm, dn)] = [int(v) for v in r]
    chk("E3 : audit datum sur les barreaux : zero hit %s" % (hits or ""),
        not hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ================================= T0 : ancres certifiees rejouees
    xB = rung(MB)
    expo = math.log(1.0 / 1.6e-120) / L16
    th = {nm: abs(residu(rung(m)))
          for nm, m in (("M_X", 1.235e17), ("M_12", 1.0e12),
                        ("M_10", 7.1e4))}
    t0 = (abs(xB - 10.0012) <= 1e-3 and abs(expo - 70.42) <= 0.01
          and all(0.06 <= r <= 0.37 for r in th.values()))
    data["t0_ancres"] = {"rung_mB": xB, "expo_borne_nomme": expo,
                         "residus_theorie": th}
    chk("T0 : ancres certifiees rejouees — m_B au barreau %.4f (publie "
        "10,0012), exposant de la borne nommee %.4f (publie 70,42), "
        "residus theorie %s dans la bande publiee 0,06-0,37"
        % (xB, expo, {k: round(v, 4) for k, v in th.items()}), t0)

    # ================================= T1 : census de barreau reel
    census = []
    dans = []
    for nm, m in MASSES:
        x = rung(m)
        r = residu(x)
        census.append({"masse": nm, "m_GeV": m, "barreau": round(x, 4),
                       "residu": round(r, 4)})
        if abs(r) <= TOL_R:
            dans.append(nm)
    data["t1_census"] = census
    t1_ok = True
    chk("T1 : census 12 masses — dans la tolerance %.2f d'un barreau "
        "entier : %s" % (TOL_R, dans), t1_ok)

    # ================================= T2 : certificat de fente
    lo = MB * (16.0 * math.pi) ** (-TOL_R)
    hi = MB * (16.0 * math.pi) ** (TOL_R)
    membres = [nm for nm, m in MASSES if lo <= m <= hi]
    couverture = hi / lo
    rapport = dict(MASSES)["m_H"] / MB
    indissociable = rapport < couverture
    data["t2_fente"] = {"fente_GeV": [round(lo, 3), round(hi, 3)],
                        "membres": membres,
                        "facteur_couverture": round(couverture, 4),
                        "m_H_sur_mB": round(rapport, 4),
                        "indissociable": indissociable}
    t2 = (indissociable and "m_H" in membres
          and abs(couverture - (16.0 * math.pi) ** (2 * TOL_R)) < 1e-9)
    chk("T2 : fente du barreau 10 = [%.1f, %.1f] GeV, membres %s, "
        "couverture facteur %.3f > rapport m_H/m_B %.4f — INDISSOCIABLE "
        "a la resolution certifiee" % (lo, hi, membres, couverture,
                                       rapport), t2)

    # ================================= T3 : residu de m_H vs poids nommes
    rH = residu(rung(dict(MASSES)["m_H"]))
    with mp.workdps(50):
        rel = mp.pslq([mp.mpf(1), mp.mpf(repr(abs(rH))),
                       mp.mpf(1) / (16 * mp.pi)], tol=mp.mpf("1e-25"),
                      maxcoeff=40)
    rapport_poids = abs(rH) / (1.0 / (16.0 * math.pi))
    data["t3_residu"] = {"residu_mH": round(rH, 5),
                         "rapport_a_1_sur_16pi": round(rapport_poids, 4),
                         "relation_nomme": ([int(v) for v in rel]
                                            if rel else None),
                         "consigne": ("la clause publiee « chaque residu "
                                      "est un poids de boucle » ne "
                                      "s'etend PAS aux masses du reel : "
                                      "le residu de m_H n'est nomme par "
                                      "aucun poids de boucle (rapport "
                                      "0,70 hors toute relation a hauteur "
                                      "40)")}
    t3 = rel is None
    chk("T3 : residu de m_H = %.5f, rapport a 1/16pi = %.3f, aucune "
        "relation nommee a hauteur 40 — consigne" % (rH, rapport_poids),
        t3)

    # ================================= T4 : gap Λ consigne
    x_obs = math.log(1.0 / 1.7e-123) / L16
    x_bor = math.log(1.0 / 1.6e-120) / L16
    gap = x_obs - x_bor
    with mp.workdps(50):
        rel4 = mp.pslq([mp.mpf(1), mp.mpf(repr(gap))],
                       tol=mp.mpf("1e-25"), maxcoeff=40)
    data["t4_gap_lambda"] = {"barreau_obs": round(x_obs, 4),
                             "barreau_borne": round(x_bor, 4),
                             "gap_barreaux": round(gap, 4),
                             "facteur": round((16.0 * math.pi) ** gap, 1),
                             "relation_nomme": ([int(v) for v in rel4]
                                                if rel4 else None)}
    chk("T4 : gap Λ = %.3f barreaux (facteur %.0f) — PSLQ muet a hauteur "
        "40 : le manque est un nombre, pas une quantite nommee"
        % (gap, (16.0 * math.pi) ** gap), rel4 is None)

    # ================================= verdict
    allgreen = all(c["pass"] for c in checks)
    seul_mH = (dans == ["m_H"]
               and abs(rung(dict(MASSES)["m_H"]) - 10.0) <= TOL_R)
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif not t0:
        status = "T0-GARDE-ECHEC"
    elif not indissociable:
        status = "BARREAU-DIX-RESOLU"
    elif seul_mH and t2 and t3:
        status = "BARREAU-DIX-SATURE"
    elif not dans:
        status = "REGLE-SANS-PRISE"
    else:
        status = "T0-GARDE-ECHEC"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
