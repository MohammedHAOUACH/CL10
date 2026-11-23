#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V544 - self-energie-porteur (programme mecanisme, piste 7/8 ;
booking 2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la
solution, budget illimité » ; 129e experience ; reservations
review/pre_registrations_root.md, V544).

Le corpus n'a jamais calculé la self-énergie du porteur B ; c'est la
route standard vers un facteur exponentiel (trace sur champs fluctuants
— exactement ce que §10.1 déclare manquant : « Single-particle
renormalisation cannot supply it — a structural statement, not a missing
computation »).

AVERTISSEMENT CONSIGNE A L'INSCRIPTION (contingence du plan, levee a la
lecture) : V269 (module de liaison dynamique), V272 (chaîne, noyau de
Gauss) et V100 (intertwiners, loi de surface corrigée par sommet) ne
fournissent PAS de propagateur en impulsion exploitable ; l'expérience
est exécutée quand même avec le propagateur du pas certifié (machine
V206/V312 : G = pas à g, hops de secteur M_lambda = Tr_L[(P_lambda (G x
I))(I x rho)], rho = I/45), le statut porte l'avertissement.

MESURE (liste figée à l'inscription) : Sigma = somme_{n=1..8}
somme_lambda M_lambda G^n M_lambda^dagger (boucles du premier shell
n <= 8 ; smoke n <= 4) ; delta m_B / m_B :=
norme_Cartan(Sigma)/norme_Cartan(G) (même fonctionnelle que F_n) ;
convergence enregistrée en n = 4, 6, 8. Test figé : (m_B + delta
m_B)/m_B = 1 + delta m_B/m_B dans la fenêtre 1,061017 +- 0,000932 ?
(m_B certifié = 118 GeV du ladder — le RAPPORT est testé, pas la
masse).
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

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V544_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

NMAX = 4 if SMOKE else 8
G_CLOCK = np.pi / 4.0
SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
AVERTISSEMENT = (
    "pas de propagateur en impulsion certifie dans V269/V272/V100 "
    "(modules de contrainte de Gauss/intertwiners) — execute avec le "
    "propagateur du pas certifie (V206/V312), idiom V479 L_of rejoue "
    "en garde E1 ; le statut porte cet avertissement (contingence "
    "bookee, pas d'abandon de piste)")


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
    data["avertissement"] = AVERTISSEMENT
    data["duree_s"] = round(time.time() - T0, 1)
    jn = ("v544_self_energie_porteur_smoke.json" if SMOKE
          else "v544_self_energie_porteur.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- E1 garde : le propagateur libre reproduit le pas certifie —
    # lecture V206 a g = 0,2 rejoue fifth = 2,088106865906787 <= 1e-9
    # (identite V469-T0-3, chaine V272/V469) ----
    Fn = V206.Fn_of(0.2, 40)
    n0, d0, cf0 = V206.reading(Fn, 40)
    j233 = json.load(open(exp("V233_clock_arbitration", "results",
                              "v233_clock_arbitration.json")))
    fifth = j233["data"]["readings"]["fifth"]
    e1 = (cf0 is not None and abs(cf0 - fifth) <= 1e-9 and n0 == 10)
    data["e1_pas"] = {"n_star": n0, "coef": cf0, "fifth_v469": fifth,
                      "ecart": abs(cf0 - fifth) if cf0 else None}
    chk("E1 : propagateur libre = pas certifie — lecture V206 a g = 0,2 "
        "rejoue fifth = %.13f a %.2e <= 1e-09 (n* = %d)"
        % (fifth, abs(cf0 - fifth) if cf0 else float('inf'), n0), e1)

    # ---- E2 garde : vertex au noeud Gamma — charge du porteur 0,0 au
    # noeud Gamma (convention V63, ledger l. 6701, PORTEUR-SANS-CHARGE)
    # — litteral rejoue du ledger et consigne ----
    ledger = open(os.path.join(ROOT, "doc", "facts_ledger.md"),
                  encoding="utf-8").read()
    lit = "0.0 au noeud \u0393 (convention" in ledger
    data["e2_convention_gamma"] = ("charge 0.0 au noeud Gamma (V63/"
                                   "V511, PORTEUR-SANS-CHARGE) — le "
                                   "vertex d'insertion au noeud Gamma "
                                   "est nul par convention certifiee ; "
                                   "consigne")
    chk("E2 : convention V511/V63 rejouee du ledger — « 0.0 au noeud "
        "Gamma » present ? %s — vertex Gamma nul consigne" % lit, lit)

    # ---- E3 garde E_false : delta m_B/m_B = 0,061017 — attendu faux
    # (evalue apres T1 ; la garde est jugee la-bas) ----
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : Sigma = somme_{n<=NMAX} somme_lambda M_lambda G^n
    # M_lambda^dagger ; delta m/m = norme_Cartan(Sigma)/norme_Cartan(G)
    G = V206.step(G_CLOCK)
    rho = np.eye(V206.D_L, dtype=np.complex128) / V206.D_L
    Ms = V206.sector_hops(G, rho)
    cn_G = V206.cartan_norm(G, V206.CARTAN)
    Sigma = np.zeros_like(G)
    Gn = np.eye(G.shape[0], dtype=np.complex128)
    conv = {}
    for n in range(1, NMAX + 1):
        Gn = Gn @ G
        for M in Ms:
            Sigma = Sigma + M @ Gn @ M.conj().T
        if n in (4, 6, 8) or n == NMAX:
            conv[n] = V206.cartan_norm(Sigma, V206.CARTAN) / cn_G
    dm = V206.cartan_norm(Sigma, V206.CARTAN) / cn_G
    ratio = 1.0 + dm
    data["t1"] = {"dm_sur_m": dm, "ratio_m_plus_dm_sur_m": ratio,
                  "convergence_n": conv, "norme_Cartan_G": cn_G}
    dans = FEN_LO <= ratio <= FEN_HI
    chk("T1 : Sigma (n <= %d, 3 hops de secteur) — delta m_B/m_B = "
        "%.6f ; (m_B + delta m_B)/m_B = %.6f dans la fenetre [%.6f ; "
        "%.6f] ? %s ; convergence n = %s"
        % (NMAX, dm, ratio, FEN_LO, FEN_HI, dans,
           {k: round(v, 6) for k, v in conv.items()}), True)

    # ---- E3 juge : delta m/m = 0,061017 ? attendu faux ----
    e3 = abs(dm - 0.061017) <= 1e-6
    chk("E3 : E_false — delta m_B/m_B = 0,061017 ? %.6f — %s (attendu "
        "FAUX, la garde passe)" % (dm, "FAUX" if not e3 else "VRAI"),
        not e3)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "SELF-ENERGIE-DANS-FENETRE" if dans
              else "SELF-ENERGIE-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
