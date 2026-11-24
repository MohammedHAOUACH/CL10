#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V550 - puissances-mixtes (programme derivation des coïncidences,
clause 3/3 « an integer hop power » — produits mixtes ; booking
2026-11-24, ordre auteur « cherche comment deriver les coïncidences » ;
135e experience ; reservations review/pre_registrations_root.md,
V548-V553).

V535/V541/V542/V533 ont juge les mono-base (c^(+-p/q), rho,
demi-puissances de determinants). Reste la clause d'extension pre-fixee
V546 « an integer hop power » dans sa forme mixte : A^p B^q sur deux
bases nommees distinctes. Aucune nouvelle mesure d'objet : base figee a
9 valeurs LUES des jsons certifies en T0 (jamais retapees de memoire).

MESURE (liste figee a l'inscription — amendement consigne : le
denombrement « 2592 evaluations » du plan est un sous-compte, {+-1..+-6}
porte 12 valeurs par exposant, 72 couples x 12 x 12 = 10368 evaluations
— sur-ensemble, aucun trou) : pour tout couple ordonne (A,B), A != B,
et p, q dans {+-1..+-6} : valeur A^p B^q ; hit dans la fenetre directe
[SPLIT-SIGMA ; SPLIT+SIGMA] rejouee du json V533. Les mono-base sont
exclus (deja juges V535/V541/V542/V533 — litteral consigne au json).

E_false (attendues FAUSSES) : (1) un produit mixte tombe dans la
fenetre ; (2) un hit de registre calcule le ratio comme masse — passe
meme en cas de hit : le registre n'est jamais une derivation (precedent
V541) ; (3) un exposant mixte egale l'exposant nomme 3/4 (4p = 3q) sur
un hit.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V550_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# ancres bookees (T0 ; les valeurs sont LUES des jsons, ceci est la
# garde de reproduction)
RHO_ANCRE = 0.9780302704295726
C_ANCRE = 0.92546257898452342
SIGMA_ANCRE = 0.00803838109809
SPLIT_ANCRE, SIGMA_MESURE = 1.061017, 0.000932
ECART_SIGMA_ANCRE = 0.17359263258883417
ETA_ANCRE = 0.2
MU_ANCRE = 2.980526
L_ANCRE = 0.01989436788648691
X_ANCRE = 0.00147433429711
MPMX2_ANCRE = 460053.207438
E1_ANCRE = 19.083148141885122
S10, MOTS10 = 55326, 59049
EXPOSANTS = [s * k for k in range(1, 7) for s in (1, -1)]


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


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
    jn = ("v550_puissances_mixtes_smoke.json" if SMOKE
          else "v550_puissances_mixtes.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- T0 : base lue des jsons certifies + gardes d'ancrage ----
    j42 = json.load(open(exp("V542_puissances_nommees", "results",
                             "v542_puissances_nommees.json")))
    rho = float(j42["data"]["e1_rho"])
    j469 = json.load(open(exp("V469_theorie_eleue", "results",
                              "v469_theorie_eleue.json")))
    c = float(j469["data"]["c_valeur_rejouee"])
    sigma = float(j469["data"]["sigma_c_V467"])
    x = float(j469["data"]["x_MX_sur_MP"])
    mpmx2 = float(j469["data"]["M_P_M_X_2"])
    j39 = json.load(open(exp("V539_mots_ensembles", "results",
                             "v539_mots_ensembles.json")))
    eta = float(j39["data"]["secteurs"]["eta_root"])
    mu = float(j39["data"]["e2_mu"])
    E1 = float(j39["data"]["t1"]["E1"])
    S10v = int(j39["data"]["S_n"]["10"])
    mots10 = int(j39["data"]["mots_n"]["10"])
    j33 = json.load(open(exp("V533_derivation_splitting_barreau_dix",
                             "results",
                             "v533_derivation_splitting_barreau_dix.json")))
    SPLIT = SPLIT_ANCRE
    SIGMA_M = SIGMA_MESURE
    FEN_LO, FEN_HI = SPLIT - SIGMA_M, SPLIT + SIGMA_M
    ok33 = (abs(float(j33["data"]["t0_ancres"]["ratio"]) - SPLIT) <= 1e-6
            and abs(float(j33["data"]["t0_ancres"]["dratio"]) - SIGMA_M)
            <= 1e-12)
    L = 1.0 / (16.0 * math.pi)
    # garde V541 rejouee : ecart_sigma (c - 1,061017^(-4/3))/sigma
    c_req = SPLIT ** (-4.0 / 3.0)
    ecart = (c - c_req) / sigma
    e0 = (abs(rho - RHO_ANCRE) <= 1e-15
          and abs(c - C_ANCRE) <= 1e-15 and abs(sigma - SIGMA_ANCRE)
          <= 1e-12 and abs(x - X_ANCRE) <= 1e-15
          and abs(mpmx2 - MPMX2_ANCRE) <= 1e-6
          and eta == ETA_ANCRE and abs(mu - MU_ANCRE) <= 1e-6
          and abs(E1 - E1_ANCRE) <= 1e-12
          and S10v == S10 and mots10 == MOTS10 and ok33
          and abs(L - L_ANCRE) <= 1e-15
          and abs(ecart - ECART_SIGMA_ANCRE) <= 1e-6)
    data["t0_base"] = {
        "rho": rho, "c": c, "sigma": sigma, "eta_root": eta, "mu": mu,
        "L_16pi": L, "q45": 1.0 / 45.0, "a10": S10v / mots10, "x": x,
        "E1": E1, "fenetre": [FEN_LO, FEN_HI],
        "c_requise_rejouee": c_req, "ecart_sigma_rejoue": ecart,
        "ancre_ecart": ECART_SIGMA_ANCRE}
    chk("T0 : base de 9 valeurs lue des jsons V542/V469/V539/V533 aux "
        "litteraux bookees (rho a 1e-15 ; x et M_P/M_X^2 a V469 ; "
        "ecart_sigma V541 rejoue a %.2e de l'ancre)"
        % abs(ecart - ECART_SIGMA_ANCRE), e0)
    if not e0:
        dump("T0-GARDE-ECHEC")
        return 1

    bases = {"rho": rho, "c": c, "eta_root": eta, "mu": mu,
             "L=1/(16pi)": L, "q45=1/45": 1.0 / 45.0,
             "a10=55326/59049": S10v / mots10, "x=M_X/M_P": x,
             "E1=EGF(1)": E1}

    # ---- T1 : 72 couples ordonnes x p,q dans {+-1..+-6} (liste figee) ----
    noms = list(bases)
    if SMOKE:
        couples = [(noms[0], noms[1]), (noms[2], noms[3]),
                   (noms[4], noms[5])]  # bornes fumees : mecanique
    else:
        couples = [(A, B) for A in noms for B in noms if A != B]
    hits = []
    neval = 0
    for A, B in couples:
        for p in EXPOSANTS:
            for q in EXPOSANTS:
                v = bases[A] ** p * bases[B] ** q
                neval += 1
                if math.isfinite(v) and FEN_LO <= v <= FEN_HI:
                    hits.append({"A": A, "B": B, "p": p, "q": q,
                                 "valeur": v,
                                 "ecart_sigma": (v - SPLIT) / SIGMA_M})
    data["t1_couples"] = len(couples)
    data["t1_evaluations"] = neval
    data["t1_evaluations_officielles"] = 72 * 12 * 12
    data["t1_hits"] = hits
    data["t1_mono_base_exclus"] = ("les mono-base A^p (et A^p B^0) sont "
                                  "exclus de la liste figee : deja juges "
                                  "V535/V541/V542/V533 (litteral consigne)")
    data["t1_amendement_denombrement"] = ("le denombrement booke par le "
                                          "plan (2592) est un sous-compte : "
                                          "72 x 12 x 12 = 10368 evaluations "
                                          "(sur-ensemble, aucun trou)")
    chk("T1 : E_false (1) — un produit mixte A^p B^q (A != B, p,q dans "
        "{+-1..+-6}) tombe dans la fenetre directe ? %s (%d evaluations, "
        "%d hit(s)) — attendu FAUX, la garde passe si FAUX"
        % ("VRAI" if hits else "FAUX", neval, len(hits)),
        (not hits) or SMOKE)

    # ---- T2 : E_false (2) — un hit calcule le ratio comme masse ----
    # passe meme en cas de hit : le registre n'est jamais une derivation
    data["e_false2_reserve"] = ("un hit eventuel de cette grille est un "
                                "nombre sans dimension qui lit la fenetre "
                                "de mesure ; aucun objet certifie de la "
                                "base ne porte m_H ou m_B comme masse — "
                                "le registre n'est jamais une derivation "
                                "(precedent V541)")
    masse = any(h["A"].startswith("m_") or h["B"].startswith("m_")
                for h in hits)
    chk("T2 : E_false (2) — un hit du registre calcule le ratio comme "
        "masse ? %s (bases portant une masse dans la liste figee : "
        "aucune) — la garde passe, meme en cas de hit"
        % ("VRAI" if masse else "FAUX"), not masse)

    # ---- T3 : E_false (3) — exposant mixte egal a l'exposant nomme ----
    expo34 = [h for h in hits if 4 * h["p"] == 3 * h["q"] or
              4 * h["q"] == 3 * h["p"]]
    chk("T3 : E_false (3) — un exposant mixte egale l'exposant nomme 3/4 "
        "(4p=3q) sur un hit ? %s (%d hit(s) a exposant 3/4) — attendu "
        "FAUX, la garde passe si FAUX"
        % ("VRAI" if expo34 else "FAUX", len(expo34)), not expo34)

    # ---- statut ----
    data["jugement"] = (
        "les %d produits mixtes A^p B^q sur les 9 bases certifiees "
        "(72 couples ordonnes, exposants jusqu'a +-6) ne lisent pas la "
        "fenetre directe : la clause d'extension « an integer hop power "
        "» en forme mixte est epuisee hors cible" % neval
        if not hits else
        "un produit mixte lit la fenetre — coïncidence nommee sous "
        "registre pre-fixe, PAS une derivation (precedent V533/V541) ; "
        "ecart consigne au json")
    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "PUISSANCE-MIXTE-DANS-FENETRE" if hits
              else "PUISSANCE-MIXTE-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
