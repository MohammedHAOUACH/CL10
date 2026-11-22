#!/usr/bin/env python3
r"""V516 - mecanisme-rupture-trace (O1, cle separee).

La fermeture O1 est bookee NON CERTIFIEE : « la rupture de phase de
trace est possible mais aucun mecanisme interne ne la fournit ».
Cette cle ferme la porte par le calcul dans les deux directions :

(a) reproduction de la classe fermee V328 (findpoly, degrees 1..6,
    hauteur <= 20, a 50 dp, en x = eps_crit/LOOP^70 ; recensement
    rationnel p/q <= 5000 contre eps_crit/LOOP^k, k = 1..200), PUIS
    extension de la recherche par la MEME machinerie : findpoly
    degrees 1..8, hauteur <= 40 ; et fractions construites sur les
    entiers nommes du corpus (produits de puissances <= 6 de
    {2, 3, 5, 7} et de 16*pi^2, 16*pi, pi, evaluees a 40 dp, jugees
    au plancher de bruit 1e-14 livre, residu re-verifie a 80 dp si
    hit). Statut booke : « rien » attendu ->
    PAS-D-EQUATION-POLYNOMIALE-POUR-LAMBDA.

(b) le mecanisme : pour quatre objets nommes de rupture - eclatement
    des 12 noeuds (defaut de phase 12*pi, poids de la couche de
    doublers aux 12 sommets SC_M_POINTS), rupture de flux K_s
    (residu de contact min V486 = 1.73e-08, cle min_n3_k0), energie
    de jonction V303 (divergence logarithmique |dE| = ln(1/1e-4) a la
    tranche r = 2 - 1e-4), classe d'horloge n = 4k de l'echelle
    (phase exacte 4k*(pi/2) mod 2pi = 0) - la chaine V78 recopiee
    (U = sm_qca.gut_qca_step(plane_generators(), G10), pente de trace
    S' = 32 reevaluee) convertit chaque defaut en rupture equivalente
    eps_obj = defaut / pente, et le jugement est l'arrivee dans la
    bande bookee |eps/1.6e-120 - 1| < 0.02 (V328 T0). Statut booke :
    aucun objet n'atteint la bande ->
    RUPTURE-SANS-MECANISME-CERTIFIEE.

Hasard consigne : N hypotheses evaluees x 2e-14 (bruit pslq) rapporte
au span 120 decades ; porte du verdict < 1e-10.

Gardes E_false :
  E_false-1 : eps_crit de V78 re-lu == 1.5791367041742974e-120
    (relatif < 1e-14) ET la classe fermee V328 reproduite a l'identique
    (findpoly 1..6/20 : tous None ; 0 contact rationnel) AVANT toute
    extension.
  E_false-2 : coherence interne : statuts parmi les litteraux bookes ;
    si hit polynomial, re-evaluation du residu a 80 dp < 1e-12 exigee.
  E_false-3 : greps papier (section 13, ligne 1240 ; table O1,
    ligne 1251) == 1 chacun ; T0 : 32 threads + CL10_ANGLE=0.2.
"""
import json
import math
import os
import sys
import time
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(_ROOT))
os.environ.setdefault("OMP_NUM_THREADS", "32")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "32")
os.environ.setdefault("MKL_NUM_THREADS", "32")
os.environ["CL10_ANGLE"] = "0.2"

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V516_DEV_SMOKE") == "1"
BASE = Path(__file__).resolve().parent
RESULTS = BASE / "results"

T0 = time.time()
CHECKS = []


def log_check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    print("[%7.1fs] %s %s%s" % (time.time() - T0, "OK  " if ok else "FAIL",
                                name, (" : " + detail) if detail else ""),
          flush=True)


def art(rel):
    import hashlib
    p = _ROOT / "archive" / "experiments" / rel
    with open(p, "rb") as f:
        raw = f.read()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def main():
    RESULTS.mkdir(exist_ok=True)
    data = {}

    v78, h78 = art("algebra_root/V78_lambda_protection/results/"
                   "v78_lambda_protection.json")
    v328, h328 = art("theory_hunt/V328_algebraicity_lambda_cc/results/"
                     "v328_algebraicity_lambda_cc.json")
    v486, h486 = art("root_rebuild/V486_kappas_s_dictionnaire/results/"
                     "v486_kappas_s_dictionnaire.json")
    eps = float(v78["data"]["eps_crit"])
    eps_expect = 1.5791367041742974e-120
    from cl10 import config as _config
    CFG = _config.CFG
    LOOP = float(CFG.physics.loop)          # 1/(16 pi), le facteur booké
    t0 = abs(eps / eps_expect - 1.0)
    log_check("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
              os.environ["OMP_NUM_THREADS"] == "32"
              and os.environ["CL10_ANGLE"] == "0.2")

    # ---- (a) reproduction de la classe fermee V328 ---------------------
    import mpmath
    dmax, hcap = 6, 20
    x0 = eps / LOOP ** 70
    mpmath.mp.dps = 50
    x = mpmath.mpf(repr(x0))
    noise = mpmath.mpf("1e-14")

    def findpoly_scan(xx, deg_max, h):
        out = {}
        for d in range(1, deg_max + 1):
            try:
                rel = mpmath.findpoly(xx, d, maxcoeff=h)
            except ValueError:
                rel = None
            if rel is None:
                out[d] = None
                continue
            coeffs = [int(c) for c in rel]
            res = abs(sum(mpmath.mpf(c) * xx ** k for k, c in
                          enumerate(rel)))
            out[d] = {"coeffs": coeffs,
                      "residual": float(res),
                      "height": max(abs(c) for c in coeffs),
                      "c0_zero": coeffs[0] == 0}
        return out

    closed = findpoly_scan(x, dmax, hcap)
    closed_all_none = all(v is None for v in closed.values())
    rec328 = v328["data"]["findpoly"]["per_degree"]
    repro_f = (rec328 == {str(d): None for d in range(1, 7)})
    rc = v328["data"]["rational_census"]
    bc = rc["verified_best_contact"]
    mpmath.mp.dps = 50
    LOOPM = mpmath.mpf(1) / (16 * mpmath.pi)
    rule = (mpmath.mpf(bc["p"]) / mpmath.mpf(bc["q"])
            * LOOPM ** bc["k"])
    resid = abs(mpmath.mpf(repr(eps)) - rule)
    relv = float(resid / mpmath.mpf(repr(eps)))
    mpmath.mp.dps = 15
    repro_r = (rc["n_hits"] == 5 and rc["verified_rule"] is None
               and (bc["k"], bc["p"], bc["q"]) == (71, 1276, 131)
               and abs(resid / bc["residual_abs_50dp"] - 1) < 1e-9
               and abs(relv - bc["residual_rel"]) < 1e-9 * bc["residual_rel"]
               and relv > 1e-12)
    log_check("E_false-1 : eps_crit re-lu == 1.5791367041742974e-120 et "
              "classe fermee V328 reproduite (findpoly 1..6/20 tous "
              "None : %s ; recensement : 5 hits non verifies, rien de "
              "fourni, meilleur contact (71,1276,131) re-derive : %s)"
              % (closed_all_none and repro_f, repro_r),
              t0 < 1e-14 and closed_all_none and repro_f and repro_r,
              "eps rel drift %.3e ; sha256 V78 %s V328 %s"
              % (t0, h78[:12], h328[:12]))
    if not (t0 < 1e-14 and closed_all_none and repro_f and repro_r):
        print("V516 E_false-1 : la reproduction de la classe fermee "
              "echoue ; rien n'est interprete", flush=True)
        data["status"] = "MACHINERY-DRIFT"
        with open(RESULTS / ("v516_mecanisme_rupture_trace%s.json"
                             % ("_smoke" if SMOKE else "")), "w") as f:
            json.dump({"pass": False, "data": data, "checks": CHECKS},
                      f, indent=1, sort_keys=True)
        return 1

    # extension : findpoly degrees 1..8, hauteur <= 40
    dmax_x = 3 if SMOKE else 8
    hcap_x = 30 if SMOKE else 40
    ext = findpoly_scan(x, dmax_x, hcap_x)
    hit_poly = None
    for d, v in ext.items():
        if v and not v["c0_zero"] and v["residual"] < float(noise):
            mpmath.mp.dps = 80
            x80 = mpmath.mpf(repr(x0))
            res80 = abs(sum(mpmath.mpf(c) * x80 ** k for k, c in
                            enumerate(v["coeffs"])))
            mpmath.mp.dps = 50
            assert float(res80) < 1e-12, \
                "E_false-2 : hit polynomial non confirme a 80 dp"
            hit_poly = {"degree": d, **v, "residual_80dp": float(res80)}
    # fractions sur entiers nommes : p/q, p et q produits de puissances
    # <= 6 de {2,3,5,7} et {pi, 16 pi, 16 pi^2} (40 dp)
    mpmath.mp.dps = 40
    base = ([mpmath.mpf(b) ** e for b in (2, 3, 5, 7) for e in range(1, 7)]
            + [mpmath.pi ** e for e in range(1, 7)]
            + [(16 * mpmath.pi) ** e for e in range(1, 7)]
            + [(16 * mpmath.pi ** 2) ** e for e in range(1, 7)])
    prods = set()
    for a in base:
        prods.add(a)
        for b in base:
            prods.add(a * b)
            if len(prods) > 20000:
                break
    n_forms = 0
    hit_frac = None
    pf = sorted(float(p) for p in prods)
    import bisect
    for m in range(1, 101):
        tgt = eps / LOOP ** m
        if not (1e-8 < tgt < 1e8):
            continue
        for q in pf:
            want = tgt * q
            if not math.isfinite(want) or abs(want) > 1e300:
                continue
            i = bisect.bisect_left(pf, want)
            for j in (i - 1, i):
                if 0 <= j < len(pf):
                    n_forms += 1
                    if abs(pf[j] / want - 1) < 1e-14:
                        hit_frac = {"p": pf[j], "q": q, "loop_pow": m}
                        break
            if hit_frac:
                break
        if hit_frac:
            break
    mpmath.mp.dps = 15
    data["classe_fermee_reproduite"] = {"findpoly_per_degree": {
        str(d): closed[d] for d in closed},
        "rational_census_n_hits_non_verifies": rc["n_hits"]}
    data["extension"] = {"findpoly_degrees": "1..%d" % dmax_x,
                         "height_cap": hcap_x,
                         "per_degree": {str(d): ext[d] for d in ext},
                         "hit": hit_poly,
                         "fractions_entiers_nommes": {
                             "n_formes": n_forms, "hit": hit_frac}}
    astat = ("POLYNOME-FORNE" if (hit_poly or hit_frac)
             else "PAS-D-EQUATION-POLYNOMIALE-POUR-LAMBDA")
    data["statut_attendu_reserve_a"] = "PAS-D-EQUATION-POLYNOMIALE-POUR-LAMBDA"

    # ---- (b) mecanisme : quatre objets de rupture ----------------------
    from cl10 import engine as E
    from cl10 import sm_qca
    U = E.asnumpy(sm_qca.gut_qca_step(sm_qca.plane_generators(),
                                      sm_qca.G10)).astype(np.complex128)
    slope = abs(sum(np.angle(np.linalg.eigvals(
        np.exp(1j * 1e-2) * U)))) / 1e-2
    residu486 = min(float(c["meilleur_ecart"]) for c in v486["data"]["cibles"]
                    if float(c["meilleur_ecart"]) > 0)
    objets = [
        ("eclatement_12_noeuds", 12 * math.pi,
         "12 sommets SC_M_POINTS, defaut de phase 12*pi (poids de la "
         "couche de doublers)"),
        ("rupture_flux_K_s", residu486,
         "residu de contact min V486 (cle min n3_k0)"),
        ("energie_jonction_V303", math.log(1e4),
         "divergence logarithmique |dE| = ln(1/1e-4) a r = 2 - 1e-4 "
         "(tranche amont de la croisee exacte r* = 2)"),
        ("classe_horloge_n4k", 0.0,
         "phase exacte 4k*(pi/2) mod 2pi = 0 sur l'echelle"),
    ]
    mech = {}
    for (nm, defaut, prov) in objets:
        eps_obj = defaut / slope
        ratio = eps_obj / 1.6e-120
        mech[nm] = {"defaut_phase_rad": defaut, "provenance": prov,
                    "eps_equivalent": eps_obj,
                    "rapport_a_1.6e-120": ratio,
                    "dans_bande_0.02": bool(abs(ratio - 1) < 0.02)}
    data["mecanisme"] = {"pente_de_trace_reevaluee": slope,
                         "bande_bookee": "|eps/1.6e-120 - 1| < 0.02 "
                                         "(V328 T0)",
                         "objets": mech}
    any_band = any(m["dans_bande_0.02"] for m in mech.values())
    bstat = ("MECANISME-CERTIFIE" if any_band
             else "RUPTURE-SANS-MECANISME-CERTIFIEE")
    data["statut_attendu_reserve_b"] = "RUPTURE-SANS-MECANISME-CERTIFIEE"

    # hasard consigne
    n_hyp = len(ext) + n_forms + len(objets)
    p_hasard = n_hyp * 2e-14 / 120.0
    data["hasard_consigne"] = {
        "n_hypotheses": n_hyp, "formule": "N * 2e-14 (bruit pslq) / "
        "span 120 decades", "p": p_hasard,
        "porte": "verdict < 1e-10 exigee"}

    coh = (bstat in ("MECANISME-CERTIFIE", "RUPTURE-SANS-MECANISME-CERTIFIEE")
           and astat in ("POLYNOME-FORNE",
                         "PAS-D-EQUATION-POLYNOMIALE-POUR-LAMBDA")
           and p_hasard < 1e-10)
    log_check("a : findpoly 1..%d/%d + %d fractions d'entiers nommes -> "
              "%s" % (dmax_x, hcap_x, n_forms, astat), True,
              "hit_poly=%s hit_frac=%s" % (bool(hit_poly),
                                           bool(hit_frac)))
    for nm in mech:
        log_check("b : %s eps_eq = %.3e (rapport %.3e) %s"
                  % (nm, mech[nm]["eps_equivalent"],
                     mech[nm]["rapport_a_1.6e-120"],
                     "DANS BANDE" if mech[nm]["dans_bande_0.02"]
                     else "hors bande"), True)
    log_check("E_false-2 : coherence des statuts + hasard consigne "
              "p = %.2e < 1e-10" % p_hasard, coh)
    if not coh:
        data["status"] = "GARDE-ROUGE"
        print("V516 GARDE-ROUGE", flush=True)
        with open(RESULTS / ("v516_mecanisme_rupture_trace%s.json"
                             % ("_smoke" if SMOKE else "")), "w") as f:
            json.dump({"pass": False, "data": data, "checks": CHECKS},
                      f, indent=1, sort_keys=True)
        return 1

    # ---- greps papier (cibles figurees a l'inscription) ----------------
    paper = (_ROOT / "doc" / "final_publication.md").read_text()
    g1 = paper.count("The problem is a single named number")
    g2 = paper.count("| **O1** the cosmological constant")
    log_check("E_false-3 : greps papier == 1 chacun (phrase section 13 "
              "(ligne 1175) : %d ; ligne table O1 (ligne 1238) : %d) ; T0"
              % (g1, g2), g1 == 1 and g2 == 1,
              "T0 %.1f s" % (time.time() - T0))
    if not (g1 == 1 and g2 == 1):
        data["status"] = "GARDE-ROUGE"
        print("V516 GARDE-ROUGE : greps papier", flush=True)
        with open(RESULTS / ("v516_mecanisme_rupture_trace%s.json"
                             % ("_smoke" if SMOKE else "")), "w") as f:
            json.dump({"pass": False, "data": data, "checks": CHECKS},
                      f, indent=1, sort_keys=True)
        return 1

    status = "%s | %s" % (astat, bstat)
    data["status"] = status
    with open(RESULTS / ("v516_mecanisme_rupture_trace%s.json"
                         % ("_smoke" if SMOKE else "")), "w") as f:
        json.dump({"pass": all(c["pass"] for c in CHECKS), "data": data,
                   "checks": CHECKS}, f, indent=1, sort_keys=True)
    print("[%7.1fs] V516 %s | %s" % (time.time() - T0, astat, bstat),
          flush=True)
    print("[%7.1fs] ecrit %s" % (
        time.time() - T0,
        RESULTS / ("v516_mecanisme_rupture_trace%s.json"
                   % ("_smoke" if SMOKE else ""))), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
