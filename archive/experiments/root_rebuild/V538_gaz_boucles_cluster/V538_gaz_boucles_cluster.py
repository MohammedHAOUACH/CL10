#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V538 - gaz-boucles-cluster (programme mecanisme, piste 1/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 123e experience ; reservations
review/pre_registrations_root.md, V538).

Le théorème cluster-lié est la seule route connue vers une exponentielle :
un gaz de boucles fermées sur liaisons distinctes s'exponentie. Le corpus
a les poids de pas (F_n, V209/V206) et le recensement des boucles fermées
traçées (V126). Le gaz de boucles du réseau certifié produit-il
ln Z = 3/(16pi) = 0,0596831 (fenêtre logarithmique [0,058340 ; 0,060118],
splitting 1,061017 +- 0,000932) ?

MESURE (liste figée à l'inscription) : objets V479 (import importlib,
idiom V479) : G = G_gamma(pi/4), L = L_of(pi/4), MG = (L @ G) @ G
(256x256 float64) ; C_n = compte brut des marches fermées de longueur n
sur le graphe de support de MG (Tr A^n, A = support) ; W_n = somme de
poids Tr(MG^n) — PAS le ratio Cartan F_n ; n pair <= 40 (smoke <= 12 ;
les impaires annulent exactement, V209) ; Z par la formule exponentielle
des partitions (Z_0 = 1, Z_n = (1/n) somme_{k pair <= n} k W_k Z_{n-k}) ;
a = ln Z. AMENDEMENT consigné à l'inscription : la table F_n certifiée
est dans le json V209 (data/certified/pi/4@1e-8), non V187.
"""
import cmath
import importlib.util
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V538_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

NMAX = 12 if SMOKE else 40
SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
LOG_LO, LOG_HI = 0.058340, 0.060118
CIBLE = 3.0 / (16.0 * math.pi)
RHO_ANCRE = 0.978030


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
    jn = ("v538_gaz_boucles_cluster_smoke.json" if SMOKE
          else "v538_gaz_boucles_cluster.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    V479 = _load("v479", exp("V479_rung208_metrologie",
                             "V479_rung208_metrologie.py"))
    V209 = _load("v209", exp("V209_root_clock_degeneracy",
                             "V209_root_clock_degeneracy.py"))

    # ---- E1 garde : F_4, F_8, F_20 certifies rejoues (50 chiffres,
    # g = pi/4 + 1e-8) contre le json V209 <= 1e-12 (source corrigee a
    # l'inscription : json V209, pas V187)
    _N, blocks, dens, _D, cart, planes, _TL = V209.skeleton()
    lad = V209.mp_ladder("mp.pi/4 + mp.mpf('1e-8')", 20, 50,
                         planes, blocks, dens, cart)
    cert = json.load(open(exp("V209_root_clock_degeneracy", "results",
                              "v209_root_clock_degeneracy.json")))
    cert = cert["data"]["certified"]["pi/4@1e-8"]
    e1d = {}
    e1 = True
    for k in (4, 8, 20):
        d = abs(float(lad[k]["F"]) - cert["F_%d" % k])
        e1d["F_%d" % k] = d
        e1 = e1 and d <= 1e-12
    data["e1_F_rejoue"] = e1d
    chk("E1 : F_4/F_8/F_20 certifies rejoues par V209.mp_ladder (50 "
        "chiffres, pi/4+1e-8) contre json V209 — ecarts %s <= 1e-12"
        % {k: "%.1e" % v for k, v in e1d.items()}, e1)

    # ---- E2 garde : rho rejoue du json V312 <= 1e-6
    j312 = json.load(open(exp("V312_quaternionic_loop_ladder", "results",
                              "v312_quaternionic_loop_ladder.json")))
    rho = j312["data"]["ladder_runs"]["0"]["pi*3/4"]["rho"]
    e2 = abs(rho - RHO_ANCRE) <= 1e-6
    data["e2_rho"] = rho
    chk("E2 : rho = %.12f rejoue du json V312 vs ancre 0,978030 a "
        "%.2e <= 1e-6" % (rho, abs(rho - RHO_ANCRE)), e2)

    # ---- objets certifies V479 : G, L_of, MG a pi/4
    G = V479.G_gamma(math.pi / 4)
    L = V479.L_of(math.pi / 4)
    MG = (L @ G) @ G
    data["objets"] = {"dim": int(MG.shape[0]),
                      "spec_MG_modulus_min": float(
                          np.abs(np.linalg.eigvals(MG)).min()),
                      "spec_MG_modulus_max": float(
                          np.abs(np.linalg.eigvals(MG)).max())}

    # ---- C_n compte brut (Tr A^n sur le support) et W_n = Tr(MG^n),
    # n pair <= NMAX ; les impaires annulent exactement (V209) — consign
    A = (np.abs(MG) > 0).astype(np.float64)
    C, W = {}, {}
    Xc = np.eye(MG.shape[0])
    Xw = np.eye(MG.shape[0], dtype=np.complex128)
    Wodd = {}
    for n in range(1, NMAX + 1):
        Xc = A @ Xc
        Xw = MG @ Xw
        if n % 2:
            Wodd[n] = complex(np.trace(Xw))
            continue
        C[n] = float(np.trace(Xc))
        W[n] = complex(np.trace(Xw))
    data["C_n"] = {str(k): v for k, v in C.items()}
    data["W_n_re"] = {str(k): W[k].real for k in sorted(W)}
    data["W_n_im"] = {str(k): W[k].imag for k in sorted(W)}
    data["W_impairs_consignes"] = {str(k): [Wodd[k].real, Wodd[k].imag]
                                   for k in sorted(Wodd)}

    # ---- E3 garde E_false : la somme ordinaire somme W_n (sans
    # exponentiation) n'est PAS dans la fenêtre
    somme_ordinaire = sum(W[k] for k in sorted(W))
    e3 = not (FEN_LO <= abs(somme_ordinaire) <= FEN_HI)
    data["e3_somme_ordinaire"] = [somme_ordinaire.real,
                                  somme_ordinaire.imag]
    chk("E3 : E_false — somme ordinaire somme W_n = %.6g (|.| = %.6g) "
        "HORS fenetre [%.6f ; %.6f] — la garde passe si c'est vrai"
        % (abs(somme_ordinaire), abs(somme_ordinaire), FEN_LO, FEN_HI),
        e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : fonction de partition d'ensembles par la formule
    # exponentielle des partitions ; a = ln Z
    Z = {0: complex(1.0, 0.0)}
    for n in range(2, NMAX + 1, 2):
        s = complex(0.0, 0.0)
        for k in range(2, n + 1, 2):
            s += k * W[k] * Z[n - k]
        Z[n] = s / n
    a = cmath.log(Z[NMAX])
    data["Z_n"] = {str(k): [Z[k].real, Z[k].imag] for k in sorted(Z)}
    data["a_lnZ"] = {"re": a.real, "im": a.imag}
    data["a_ecart_cible"] = abs(a.real - CIBLE)
    dans_log = LOG_LO <= a.real <= LOG_HI
    dans_lin = FEN_LO <= abs(Z[NMAX]) <= FEN_HI
    data["test"] = {"a_dans_fenetre_log": dans_log,
                    "Z_dans_fenetre_lineaire": dans_lin,
                    "cible_3sur16pi": CIBLE}
    chk("T1 : a = ln Z_%d = %.6f + %.6fi ; a_re dans [%.6f ; %.6f] ? "
        "%s ; |a_re - 3/(16pi)| = %.6f ; Z dans fenetre lineaire ? %s"
        % (NMAX, a.real, a.imag, LOG_LO, LOG_HI, dans_log,
           abs(a.real - CIBLE), dans_lin), True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "GAZ-BOUCLES-EXPONENTIELLE-DANS-FENETRE"
              if (dans_log or dans_lin) else "GAZ-BOUCLES-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
