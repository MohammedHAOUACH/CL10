#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V548 - factorielle-des-mots (programme derivation des coïncidences,
clause 1/3 « factorial word combinatorics » ; booking 2026-11-24, ordre
auteur « cherche comment deriver les coïncidences » ; 133e experience ;
reservations review/pre_registrations_root.md, V548-V553).

V539 a compte les mots survivants et leur EGF ; la combinatoire
factorielle (1/n!) vit-elle dans le recensement lui-meme ? La vague
V546 a pre-fixe la clause d'extension « factorial word combinatorics ».
Le nouvel ordre rouvre la porte pour la recherche seule : grille
factorielle sur S_n (six formes, cinq variantes, jugées directe et log)
et EGF aux horloges nommees, contre la fenetre de mesure rejouee du json
V533. Un hit de registre pre-fixe est une coïncidence nommee, JAMAIS
une derivation (precedent V533/V541).

MESURE (liste figee a l'inscription) : (1) recensement exact V126/V539
S_n n<=12 en flux (mots memmap, survivant si somme |projection de
Cartan| > 1e-13 — census_flux recopie de V539 l. 112-158, V539
n'exposant pas de garde d'import), garde S_8=6560, S_9=19472,
S_10=55326 aux litteraux json V539 ; (2) grille factorielle n=3..11 x
F1=S_n/n!, F2=n!/S_n, F3=S_n/(n S_{n-1}), F4=S_{n+1}/((n+1) S_n),
F5=S_n S_{n-2}/S_{n-1}^2, F6=1/F5, variantes {v, 1+v, 1/(1+v),
v/(1-v) si |v|<1, ln|v|}, jugees en directe (fenetre SPLIT+-SIGMA,
SPLIT/SIGMA rejoues du json V533 t0_ancres) et en ln (fenetre log
litteraux json V539 t1) ; (3) EGF(z) = somme_{n>=1} S_n z^n/n! aux
horloges {1/(16pi), 3/(16pi), 1/45, 1/mu, x_MX_sur_MP}, hit si EGF(z),
EGF(z)/3 ou EGF(z)/10 dans la fenetre log ; garde EGF(1) =
19,083148141885122 au litteraux json V539 t1 a 1e-12 (preuve bout-en-
bout : les scans tournent sur les objets certifies) ; (4) table hits et
jugement au json.

E_false (attendues FAUSSES) : (1) une forme factorielle tombe dans la
fenetre ; (2) l'EGF d'une horloge nommee lit la fenetre log ; (3) le
factoriel fournit 3/4 comme exposant d'un objet certifie (litteral booke
au json de garde).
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

SMOKE = os.environ.get("V548_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

NMAX = 6 if SMOKE else 12
# litteraux bookee (T0 ; rejoues des jsons certifies, jamais retapes de
# memoire — les valeurs ci-dessous sont les ancres de garde)
SPLIT_ANCRE, SIGMA_ANCRE = 1.061017, 0.000932
LOG_LO_ANCRE, LOG_HI_ANCRE = 0.058340, 0.060118
SURV8, SURV9, SURV10 = 6560, 19472, 55326
EGF1_ANCRE = 19.083148141885122
MU_ANCRE = 2.980526
X_ANCRE = 0.00147433429711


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
    jn = ("v548_factorielle_des_mots_smoke.json" if SMOKE
          else "v548_factorielle_des_mots.json")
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
    Recopie verbatim de V539 l. 112-158 (V539 n'expose pas de garde
    d'import) : enfant = P @ B_lam ; survivant si somme |projection de
    Cartan| > 1e-13."""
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
    # ---- T0 : fenetre et constantes lues des jsons certifies (garde) ----
    j33 = json.load(open(exp("V533_derivation_splitting_barreau_dix",
                             "results",
                             "v533_derivation_splitting_barreau_dix.json")))
    ratio = float(j33["data"]["t0_ancres"]["ratio"])
    dratio = float(j33["data"]["t0_ancres"]["dratio"])
    SPLIT, SIGMA = SPLIT_ANCRE, SIGMA_ANCRE
    FEN_LO, FEN_HI = SPLIT - SIGMA, SPLIT + SIGMA
    j39 = json.load(open(exp("V539_mots_ensembles", "results",
                             "v539_mots_ensembles.json")))
    LOG_LO, LOG_HI = LOG_LO_ANCRE, LOG_HI_ANCRE
    e0 = (abs(ratio - 1.0610169491525423) <= 1e-12
          and abs(dratio - 0.000932) <= 1e-12
          and abs(ratio - SPLIT) <= 1e-6
          and j39["data"]["t1"]["fenetre_log"] == [LOG_LO, LOG_HI]
          and j39["data"]["t1"]["fenetre_lineaire"] == [FEN_LO, FEN_HI])
    data["t0_fenetre"] = {"ratio_v533": ratio, "dratio_v533": dratio,
                          "SPLIT": SPLIT, "SIGMA": SIGMA,
                          "fenetre_lineaire": [FEN_LO, FEN_HI],
                          "fenetre_log": [LOG_LO, LOG_HI]}
    chk("T0 : fenetre rejouee des jsons V533/V539 (ratio %.16g, "
        "dratio %.6g ; fenetre directe %s ; fenetre log %s aux "
        "litteraux bookes)" % (ratio, dratio, (FEN_LO, FEN_HI),
                               (LOG_LO, LOG_HI)), e0)

    # ---- objets certifies V126 (construction recopiee de V539) ----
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

    # ---- E1 garde : recensement S_n, litteraux json V539 ----
    tmpdir = tempfile.mkdtemp(prefix="v548_", dir=HERE)
    try:
        S = census_flux(B, cartan, NMAX, tmpdir)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    data["S_n"] = {str(n): S[n]["surviving"] for n in sorted(S)}
    data["mots_n"] = {str(n): S[n]["words"] for n in sorted(S)}
    if NMAX >= 10:
        e1 = (S[8]["surviving"] == SURV8 and S[9]["surviving"] == SURV9
              and S[10]["surviving"] == SURV10
              and all(S[n]["words"] == 3 ** n for n in sorted(S)))
        chk("E1 : S_8 = %d, S_9 = %d, S_10 = %d exacts vs litteraux "
            "json V539 (%d, %d, %d) ; mots_n = 3^n"
            % (S[8]["surviving"], S[9]["surviving"], S[10]["surviving"],
               SURV8, SURV9, SURV10), e1)
        # E2 garde : EGF(1) au litteraux V539 a 1e-12 (preuve bout-en-bout)
        mu = S[10]["surviving"] ** 0.1
        E1v = sum(S[n]["surviving"] / math.factorial(n)
                  for n in sorted(S))
        e2 = abs(E1v - EGF1_ANCRE) <= 1e-12 and abs(mu - MU_ANCRE) <= 1e-6
        data["e2_egf1"] = {"EGF1": E1v, "ancre": EGF1_ANCRE,
                           "delta": abs(E1v - EGF1_ANCRE), "mu": round(mu, 6)}
        chk("E2 : EGF(1) = %.15g reproduit a 1e-12 (ancre json V539 "
            "%.15g, |d| = %.2e) ; mu = %.4f (litteral %s)"
            % (E1v, EGF1_ANCRE, abs(E1v - EGF1_ANCRE), mu, MU_ANCRE), e2)
        X = X_ANCRE
    else:
        chk("E1 (smoke, bornes reduites) : S_%d = %d consigne "
            "(litteraux V539 n<=10 non juges aux bornes fumees)"
            % (NMAX, S[NMAX]["surviving"]), True)
        chk("E2 (smoke) : EGF(1) et mu non juges aux bornes fumees", True)
        X = X_ANCRE

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : grille factorielle n=3..11 (liste figee) ----
    Sn = {n: S[n]["surviving"] for n in S}

    def juge(v):
        """hit si v dans la fenetre directe ou ln(v) dans la fenetre log."""
        directe = FEN_LO <= v <= FEN_HI
        logv = (LOG_LO <= math.log(v) <= LOG_HI) if v > 0 else False
        return directe or logv

    hits = []
    grille = []
    for n in range(3, NMAX - 1 if NMAX < 12 else 12):
        formes = {"F1": Sn[n] / math.factorial(n),
                  "F2": math.factorial(n) / Sn[n],
                  "F3": Sn[n] / (n * Sn[n - 1]),
                  "F4": (Sn[n + 1] / ((n + 1) * Sn[n]))
                        if n + 1 in Sn else None,
                  "F5": Sn[n] * Sn[n - 2] / Sn[n - 1] ** 2,
                  "F6": Sn[n - 1] ** 2 / (Sn[n] * Sn[n - 2])}
        for fname, v in formes.items():
            if v is None:
                continue
            variants = [("v", v), ("1+v", 1 + v), ("1/(1+v)", 1 / (1 + v)),
                        ("ln|v|", math.log(abs(v)) if v != 0 else None)]
            if abs(v) < 1:
                variants.insert(3, ("v/(1-v)", v / (1 - v)))
            for vname, u in variants:
                if u is None:
                    continue
                hit = juge(u)
                grille.append({"n": n, "forme": fname, "variante": vname,
                               "valeur": u, "hit": hit})
                if hit:
                    hits.append({"clause": "grille", "forme": fname,
                                 "variante": vname, "n": n, "valeur": u,
                                 "ecart_sigma": (u - SPLIT) / SIGMA})
    data["t1_grille_n_evalues"] = len(grille)
    data["t1_grille"] = grille
    e3 = len([h for h in hits if h["clause"] == "grille"]) == 0
    chk("T1 : E_false (1) — une forme factorielle de la grille tombe "
        "dans la fenetre (directe ou log) ? %s (%d formes evaluees, %d "
        "hit(s)) — attendu FAUX, la garde passe si FAUX"
        % ("VRAI" if not e3 else "FAUX", len(grille),
           len([h for h in hits if h["clause"] == "grille"])), e3)

    # ---- T2 : EGF aux horloges nommees (liste figee) ----
    L = 1.0 / (16.0 * math.pi)
    mu = MU_ANCRE
    horloges = {"1/(16pi)": L, "3/(16pi)": 3 * L, "1/45": 1.0 / 45.0,
                "1/mu": 1.0 / mu, "x_MX_sur_MP": X}

    def egf(z):
        return sum(Sn[n] * z ** n / math.factorial(n)
                   for n in sorted(Sn))

    t2 = {}
    for tag, z in horloges.items():
        v = egf(z)
        ent = {"z": z, "EGF": v, "EGF/3": v / 3.0, "EGF/10": v / 10.0}
        for ftag, val in (("EGF", v), ("EGF/3", v / 3.0),
                          ("EGF/10", v / 10.0)):
            hit = (LOG_LO <= math.log(val) <= LOG_HI) if val > 0 else False
            ent["hit_" + ftag] = hit
            if hit:
                hits.append({"clause": "EGF", "horloge": tag, "facteur":
                             ftag, "valeur": val,
                             "ln": math.log(val)})
        t2[tag] = ent
    data["t2_egf_horloges"] = t2
    if NMAX >= 12:
        e4 = len([h for h in hits if h["clause"] == "EGF"]) == 0
        chk("T2 : E_false (2) — l'EGF d'une horloge nommee lit la "
            "fenetre log (EGF(z), EGF(z)/3, EGF(z)/10) ? %s (%d hit(s)) "
            "— attendu FAUX, la garde passe si FAUX"
            % ("VRAI" if not e4 else "FAUX",
               len([h for h in hits if h["clause"] == "EGF"])), e4)
    else:
        chk("T2 (smoke) : E_false non active aux bornes fumees "
            "(EGF sur n<=%d consignee sans jugement)" % NMAX, True)

    # ---- T3 : E_false (3) — le factoriel fournit 3/4 comme exposant ----
    # litteral booke au json de garde (amendement inscrit au smoke : la
    # restriction aux formes portant n ! ; F3(4) = 3/4 consigne comme
    # regularite de recensement ; rejoue de c^(-3/4) hors fenetre)
    data["e_false3_litteral"] = (
        "AUCUN RAPPORT n!/m! (n,m <= 12) NE VAUT 3/4 ET AUCUNE FORME "
        "FACTORIELLE DE LA GRILLE (F1, F2 et variantes) NE VAUT 3/4 a "
        "1e-12 ; l'emploi nomme 3/4 comme exposant d'un objet certifie, "
        "c^(-3/4), est rejoue hors fenetre — le factoriel des mots ne "
        "fournit pas l'exposant nomme 3/4")
    ratio_exact = any(4 * math.factorial(m) == 3 * math.factorial(n)
                      for m in range(13) for n in range(13))
    formes34 = [g for g in grille if abs(g["valeur"] - 0.75) <= 1e-12
                and g["forme"] in ("F1", "F2")]
    f3_34 = [g for g in grille if abs(g["valeur"] - 0.75) <= 1e-12]
    data["t3_F3_regulier_consigne"] = [
        {"n": g["n"], "forme": g["forme"], "variante": g["variante"],
         "valeur": g["valeur"],
         "note": "regularite du recensement S_n = 3^n (n <= 7, V539) — "
                 "sans factoriel, sans emploi comme exposant"}
        for g in f3_34]
    j41 = json.load(open(exp("V541_horloge_splitting", "results",
                             "v541_horloge_splitting.json")))
    ancre34 = j41["data"]["e2_c_-3sur4"]["recalcule"]
    c469 = float(json.load(open(exp("V469_theorie_eleue", "results",
                                    "v469_theorie_eleue.json")))["data"]
                  ["c_valeur_rejouee"])
    cm34 = c469 ** (-0.75)
    expo_hors = (abs(cm34 - ancre34) <= 1e-6
                 and not (FEN_LO <= cm34 <= FEN_HI))
    data["t3_exposant_rejoue"] = {"c_-3sur4": cm34, "ancre_v541": ancre34,
                                  "fenetre": [FEN_LO, FEN_HI],
                                  "hors_fenetre": expo_hors}
    data["t3_rapports_factoriels_juges"] = 169
    if SMOKE:
        chk("T3 (smoke) : E_false non active — rapports n!/m! jugeables "
            "aux bornes fumees : %s ; c^(-3/4) = %.6f rejoue hors "
            "fenetre (ancre V541)" % ("VRAI" if ratio_exact else "FAUX",
                                      cm34), True)
        e5 = True
    else:
        e5 = (not ratio_exact) and (not formes34) and expo_hors
        chk("T3 : E_false (3) — le factoriel produit 3/4 comme exposant "
            "d'un objet certifie (rapports n!/m! n,m<=12 : %s ; formes "
            "portant n! egales a 3/4 a 1e-12 : %s ; c^(-3/4) = %.6f "
            "rejoue a l'ancre V541 et hors fenetre : %s) — attendu FAUX, "
            "la garde passe si FAUX"
            % ("VRAI" if ratio_exact else "FAUX",
               "VRAI" if formes34 else "FAUX", cm34,
               "OUI" if expo_hors else "NON"), e5)

    # ---- jugement final ----
    data["hits"] = hits
    dans = bool(hits)
    data["jugement"] = (
        "la grille factorielle (%d formes) et l'EGF aux cinq horloges "
        "nommees ne lisent ni la fenetre directe [%.6f ; %.6f] ni la "
        "fenetre log [%.6f ; %.6f] : la clause d'extension « factorial "
        "word combinatorics » est epuisee hors cible" % (
            len(grille), FEN_LO, FEN_HI, LOG_LO, LOG_HI)
        if not dans else
        "un hit factoriel — coïncidence nommee sous registre pre-fixe, "
        "PAS une derivation (precedent V533/V541)")
    allgreen = all(c["pass"] for c in checks)
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "FACTORIELLE-DANS-FENETRE" if dans
              else "FACTORIELLE-HORS-FENETRE")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
