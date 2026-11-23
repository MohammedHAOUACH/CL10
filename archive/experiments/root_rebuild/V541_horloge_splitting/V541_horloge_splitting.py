#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V541 - horloge-splitting (programme mecanisme, piste 4/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 126e experience ; reservations
review/pre_registrations_root.md, V541).

c^(-3/4) = 1,059871 est hors de la fenêtre de MESURE (écart 0,001147 >
0,000932, consigné V535) mais l'horloge résolue a sa propre incertitude
certifiée sigma = 0,00803838109809 (V469/V467). La fenêtre d'horloge
prédit-elle le splitting sous 1 sigma ?

MESURE (liste figée à l'inscription) : c = 0,92546257898452342 (json
V469, n_star_0sur2 = 10 confirmé) ; c_requise = (1,061017)^(-4/3)
recomputée exactement (AMENDEMENT consigné à l'inscription : le compte
booké 0,920057 était un mauvais compte, déjà signalé « à recomputer
exactement ») ; ecart_sigma = (c - c_requise)/sigma au champ
ecart_sigma ; balayage figé p,q dans {2,3,4,5,8,10,16} : c^(-p/q) et
c^(+p/q) dans la fenêtre linéaire — TOUTES les hits consignées avec
(p,q) (audit de multiplicité, précédent V535). Test figé :
|ecart_sigma| <= 1 pour l'exposant nommé 3/4 (3 = entier boucle, 4 =
classe de période 4 du filtre d'horloge, tous deux nommés au corpus).
STATUT ACCORD-SOUS-1SIGMA = corrélation certifiée, PAS dérivation.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V541_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

SPLIT = 1.061017
SIGMA_MESURE = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA_MESURE, SPLIT + SIGMA_MESURE
C_ANCRE = 0.92546257898452342
ENTIERS = (2, 3, 4, 5, 8, 10, 16)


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
    jn = ("v541_horloge_splitting_smoke.json" if SMOKE
          else "v541_horloge_splitting.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- E1 garde : c et sigma rejoues du json V469 <= 1e-12 ----
    j469 = json.load(open(exp("V469_theorie_eleue", "results",
                              "v469_theorie_eleue.json")))
    d469 = j469["data"]
    c = float(d469["c_valeur_rejouee"])
    sigma = float(d469["sigma_c_V467"])
    nstar = d469["n_star_0sur2"]
    e1 = (abs(c - C_ANCRE) <= 1e-12 and abs(sigma - 0.00803838109809)
          <= 1e-12 and nstar == 10)
    data["e1"] = {"c": c, "sigma": sigma, "n_star_0sur2": nstar}
    chk("E1 : c = %.17g et sigma = %.12g rejoues du json V469 <= 1e-12 ; "
        "n_star_0sur2 = %d" % (c, sigma, nstar), e1)

    # ---- E2 garde (AMENDEE a l'annexe, precedent V530-ter) :
    # c^(-3/4) = 1,059817 reproduit <= 1e-6 (valeur officielle json
    # V535, data/t2_certifies/c^(-3/4)/valeur ; le litteral booke
    # 1,059871 est un glissement de publication du ledger) ----
    cm34 = c ** (-0.75)
    v535 = json.load(open(exp("V535_rapport_pas_a_pas", "results",
                              "v535_rapport_pas_a_pas.json")))
    ancre34 = v535["data"]["t2_certifies"]["c^(-3/4)"]["valeur"]
    e2 = abs(cm34 - ancre34) <= 1e-6
    data["e2_c_-3sur4"] = {"recalcule": cm34, "ancre_v535": ancre34}
    chk("E2 (amendee) : c^(-3/4) = %.6f reproduit vs ancre officielle "
        "V535 %.6f (|d| = %.2e <= 1e-6)"
        % (cm34, ancre34, abs(cm34 - ancre34)), e2)

    # ---- E3 garde E_false : c^(-3/4) HORS fenetre de mesure ----
    e3 = not (FEN_LO <= cm34 <= FEN_HI)
    chk("E3 : E_false — c^(-3/4) = %.6f dans la fenetre de mesure "
        "[%.6f ; %.6f] ? %s — attendu HORS, la garde passe si c'est hors"
        % (cm34, FEN_LO, FEN_HI, not e3), e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : c_requise exacte et ecart en sigma ----
    c_req = SPLIT ** (-4.0 / 3.0)
    ecart_sigma = (c - c_req) / sigma
    data["t1"] = {"c_requise": c_req, "ecart_sigma": ecart_sigma,
                  "amendement": ("compte booke 0,920057 = mauvais "
                                 "compte ; valeur exacte recomputee "
                                 "%.6f" % c_req)}
    t1 = abs(ecart_sigma) <= 1.0
    chk("T1 : c_requise = 1,061017^(-4/3) = %.6f ; ecart = (c - "
        "c_requise)/sigma = %.4f sigma ; |ecart| <= 1 ? %s"
        % (c_req, ecart_sigma, t1), True)

    # ---- T2 : balayage fige p,q dans {2,3,4,5,8,10,16}, c^(+-p/q) ----
    hits = []
    for p in ENTIERS:
        for q in ENTIERS:
            for sgn in (-1, 1):
                v = c ** (sgn * p / q)
                if FEN_LO <= v <= FEN_HI:
                    hits.append({"p": p, "q": q, "signe": sgn, "v": v})
    data["t2_hits"] = hits
    data["t2_multiplicite"] = len(hits)
    chk("T2 : balayage c^(+-p/q), p,q dans {2,3,4,5,8,10,16} — %d hit(s) "
        "dans la fenetre lineaire (audit de multiplicite, precedent "
        "V535) : %s" % (len(hits), hits), True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA" if t1
              else "HORLOGE-SPLITTING-HORS-FENETRE")
    if status == "HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA":
        data["reserve"] = ("ACCORD-SOUS-1SIGMA = correlation certifiee "
                          "entre la fenetre d'horloge V467 et le "
                          "splitting mesure, PAS une derivation : "
                          "l'exposant 3/4 est nomme (3 = entier boucle, "
                          "4 = classe de periode 4 du filtre d'horloge) "
                          "mais le rouage qui le produit reste absent ; "
                          "multiplicite des hits consignee (audit "
                          "precedent V535)")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
