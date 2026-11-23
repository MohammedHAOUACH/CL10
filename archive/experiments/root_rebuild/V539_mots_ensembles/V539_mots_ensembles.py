#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V539 - mots-ensembles (programme mecanisme, piste 2/8 ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 124e experience ; reservations
review/pre_registrations_root.md, V539).

V534 a compté les CHAINES de mots (croissance 3,000^n, pas de 1/n!). La
combinatoire factorielle vit dans les ENSEMBLES : la fonction génératrice
exponentielle des mots survivants porte-t-elle le 1/n! manquant ?

MESURE (liste figée à l'inscription) : énumération exacte de
V126_loop_enumeration (eigenspaces Casimir -32, -12, +4 du lien 32x45,
branche épinglée CL10_ANGLE = 0,2 — à pi/4 le recensement dégénère,
consigné V126), survivants S_n pour n <= 12 (smoke n <= 6) ; EGF E(t) =
somme S_n t^n/n! en t = 1 ; a_E = ln E(1) ; rapport E(1)/somme S_n.
AMENDEMENT consigné à l'inscription : le compte booké « S_12 = 496 »
n'a aucune source certifiée (V126 certifie n <= 10) ; la garde devient
S_10 = 55 326, S_9 = 19 472, S_8 = 6 560 exacts (json V126) ; S_11,
S_12 calculés neufs et consignés. Le recensement n <= 12 est calcule en
flux (fichiers memmap, idiom de recalcul precedent V534) pour tenir en
memoire ; la garde (1) prouve l'identite avec le V126 officiel n <= 10.
"""
import importlib.util
import json
import math
import os
import shutil
import sys
import tempfile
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

SMOKE = os.environ.get("V539_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

NMAX = 6 if SMOKE else 12
SPLIT = 1.061017
SIGMA = 0.000932
FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
LOG_LO, LOG_HI = 0.058340, 0.060118
SURV10, SURV9, SURV8 = 55326, 19472, 6560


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


# V126 en tete : son module epingle CL10_ANGLE = 0,2 avant d'importer cl10
V126 = _load("v126", exp("V126_loop_enumeration",
                         "V126_loop_enumeration.py"))
np_ = np
CL = V126.CL
E = V126.E
sm_qca = V126.sm_qca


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
    jn = ("v539_mots_ensembles_smoke.json" if SMOKE
          else "v539_mots_ensembles.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def census_flux(B, cartan, nmax, tmpdir, chunk=4000):
    """Recensement exact des survivants S_n, niveau par niveau, mots en
    fichiers memmap (pic memoire = chunk x 32 x 32 x 16 octets).
    Identique a V126.word_census : enfant = P @ B_lam ; survivant si
    somme |projection de Cartan| > 1e-13."""
    D = B[0].shape[0]
    Cstack = np.stack(cartan)                      # (5, D, D)
    S = {}
    parents = None
    n_parents = 1
    prev_file = None
    for n in range(1, nmax + 1):
        n_children = 3 * n_parents
        fn = os.path.join(tmpdir, "words_n%d.dat" % n)
        mm = np.memmap(fn, dtype=np.complex128, mode="w+",
                       shape=(n_children, D, D))
        surv = 0
        for lo in range(0, n_parents, chunk):
            hi = min(lo + chunk, n_parents)
            if parents is None:
                P = np.eye(D, dtype=np.complex128)[None, :, :]
            else:
                P = parents[lo:hi]
            for lam in range(3):
                ch = P @ B[lam]
                # ecrire les enfants aux indices 3*i+lam (strided)
                mm[3 * lo + lam:3 * hi:3] = ch
                cv = np.einsum("cij,wji->wc", Cstack, ch) / D
                norms = np.abs(cv).sum(axis=1)
                surv += int((norms > 1e-13).sum())
        mm.flush()
        S[n] = {"words": n_children, "surviving": surv}
        log("n=%d : %d mots, %d survivants" % (n, n_children, surv))
        if prev_file:
            del parents
            os.remove(prev_file)
        parents = mm
        prev_file = fn
        n_parents = n_children
    if prev_file:
        del parents
        os.remove(prev_file)
    return S


def main():
    # ---- objets certifies V126 (construction recopiee de V126.main) ----
    G = E.asnumpy(sm_qca.gut_qca_step(sm_qca.plane_generators(),
                                      sm_qca.G10)).astype(np.complex128)
    h = [E.asnumpy(m) for m in CL.generators()]
    cartan = [1j * (h[a] @ h[a + 1]) for a in (0, 2, 4, 6, 8)]
    Ts = V126.root_generators()
    f, _k, _as = V126.structure_constants(Ts)
    Ls = V126.adjoint_link_operators(f)
    TL = sum(np.kron(T, L) for T, L in zip(Ts, Ls))
    P, ev = V126.projectors(TL)
    D_L = V126.D_L
    Gi = np.kron(G, np.eye(D_L, dtype=np.complex128))
    Ma = []
    for Pa in P:
        r = (Pa @ Gi).reshape(32, D_L, 32, D_L)
        Ma.append(np.einsum("ajbj->ab", r) / D_L)
    B = V126.sectors(V126.ETA_ROOT, Ma, ev, G)
    data["secteurs"] = {"eigenvalues": [round(float(e), 6) for e in ev],
                        "eta_root": float(V126.ETA_ROOT)}

    # ---- recensement S_n, n <= NMAX (flux) ----
    tmpdir = tempfile.mkdtemp(prefix="v539_", dir=HERE)
    try:
        S = census_flux(B, cartan, NMAX, tmpdir)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    data["S_n"] = {str(n): S[n]["surviving"] for n in sorted(S)}
    data["mots_n"] = {str(n): S[n]["words"] for n in sorted(S)}

    # ---- E1 garde : S_10, S_9, S_8 exacts (rejoues V126) ----
    if NMAX >= 10:
        e1 = (S[10]["surviving"] == SURV10 and S[9]["surviving"] == SURV9
              and S[8]["surviving"] == SURV8)
        chk("E1 : S_10 = %d, S_9 = %d, S_8 = %d exacts vs json V126 "
            "(%d, %d, %d)" % (S[10]["surviving"], S[9]["surviving"],
                              S[8]["surviving"], SURV10, SURV9, SURV8),
            e1)
        # ---- E2 garde : mu = S_10^(1/10) = 2,981 +- 0,01 ----
        mu = S[10]["surviving"] ** 0.1
        e2 = abs(mu - 2.981) <= 0.01
        data["e2_mu"] = round(mu, 6)
        chk("E2 : mu = S_10^(1/10) = %.4f vs 2,981 +- 0,01" % mu, e2)
    else:
        chk("E1 (smoke, bornes reduites) : S_%d = %d consigne"
            % (NMAX, S[NMAX]["surviving"]), True)
        chk("E2 (smoke) : mu non juge aux bornes fumees", True)

    # ---- E3 garde E_false : E(1) != somme S_n ----
    Sn = [S[n]["surviving"] for n in sorted(S)]
    nn = list(sorted(S))
    E1v = sum(s / math.factorial(n) for s, n in zip(Sn, nn))
    somme_ord = sum(Sn)
    e3 = abs(E1v - somme_ord) > 1e-9
    data["e3"] = {"E1": E1v, "somme_ordinaire": somme_ord}
    chk("E3 : E_false — E(1) = %.4f != somme ordinaire %d (l'EGF differe "
        "de la somme ordinaire — la garde passe si c'est vrai)"
        % (E1v, somme_ord), e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : EGF en t = 1 ; a_E = ln E(1) ; rapport ----
    aE = math.log(E1v)
    rapport = E1v / somme_ord
    dans_lin = FEN_LO <= E1v <= FEN_HI
    dans_log = LOG_LO <= aE <= LOG_HI
    data["t1"] = {"E1": E1v, "a_E": aE, "rapport_EGF_sur_somme": rapport,
                  "fenetre_lineaire": [FEN_LO, FEN_HI],
                  "fenetre_log": [LOG_LO, LOG_HI]}
    chk("T1 : E(1) = %.4f (fenetre lineaire %s ? %s) ; a_E = ln E(1) = "
        "%.4f (fenetre log %s ? %s) ; rapport E(1)/somme = %.2e"
        % (E1v, (FEN_LO, FEN_HI), dans_lin, aE, (LOG_LO, LOG_HI),
           dans_log, rapport), True)

    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "MOTS-ENSEMBLES-DANS-FENETRE" if (dans_lin or dans_log)
              else "MOTS-ENSEMBLES-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
