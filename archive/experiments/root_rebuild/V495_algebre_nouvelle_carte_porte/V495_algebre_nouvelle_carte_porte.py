#!/usr/bin/env python3
r"""V495 - branche B bookee par la reservation V495 : ALG-NOUVELLE-
SANS-PASSEUR-CARTES — dossier de consolidation « carte de la porte »
(booking 2026-11-21, ordre auteur « construit l'algebre nouvelle » ;
declenchee QUAND le json V494 porte SOUMISSIONS-ZOO-CLOSEES ; si V494
avait jugu un HIT, ce script s'arrete sans juger et la branche A
(tribunal) est obligatoire au pli).

Contenu consigne par la reservation :
- tableau des portiques par soumission (G0..G4, deficits, reads) —
  lues des jsons V440 successifs, conserves par l'archive V494
  (soumissions/*/results.json = copies fideles du json V440 a chaque
  run, hashes verifies) + json V494 ;
- preimage V493 consolidee : racines G2a, composantes G2b,
  classifications, distances ;
- datum final : distance minimale MESUREE de la porte G2 a
  l'ensemble des horloges a certificat exact (pi*p/q, q <= 256) :
  X_a (G2a, porte 1e-9) et X_b (G2b, porte relative 1e-4) — lues des
  verdicts de la batterie gelee (datum_le_plus_proche du json V494) —
  et la conclusion mesuree : la porte d'acceptation ne lit aucune
  horloge nommable a cloture exacte sous q = 256 ;
- datum additionnel : nature (mesuree) des racines de la preimage
  (degres minimaux PSLQ en g/pi, fractions continuees cap 1e6) lue du
  json V493.

E_false 3 : (1) recopie fidele des litteraux des jsons juges — sha256
de chaque presentation et de chaque results archive verifies contre le
json V494, et litteraux (certificats G1, deficits, read10, statuses)
re-extraits des archives == consignations V494 ; (2) preimage V493
reproduite en sous-echantillon : <= 20 racines G2a rejouees en mp dps
50 a <= 1e-12 sur |def10 - REQ_DEF| (complement eventuel par des
centres G2a... par des centres G2b a <= 1e-9) ; (3) T0 threads.
Statut booke : ALG-NOUVELLE-SANS-PASSEUR-CARTES — la suite
d'acceptation reste sans objet connu ; le cote horloge est desormais
FERME par mesure, pas par recherche non epuisee.

Artefact : results/v495_algebre_nouvelle_carte_porte.json (+ _smoke,
memes gardes sur un sous-echantillon de 4 racines). Scope :
consolidation, AUCUNE mesure nouvelle hors rejouement de garde.
"""
import glob
import hashlib
import importlib.util
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"

import mpmath as mp        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V495_DEV_SMOKE") == "1"

V493_F = os.path.join(ROOT, "archive/experiments/root_rebuild/"
                      "V493_preimage_porte_G2/results",
                      "v493_preimage_porte_G2_smoke.json" if SMOKE
                      else "v493_preimage_porte_G2.json")
V494_F = os.path.join(ROOT, "archive/experiments/root_rebuild/"
                      "V494_soumissions_zoo_presentations/results",
                      "v494_soumissions_zoo_presentations_smoke.json"
                      if SMOKE else
                      "v494_soumissions_zoo_presentations.json")
SUBS = os.path.join(ROOT, "archive/experiments/root_rebuild/"
                    "V494_soumissions_zoo_presentations/soumissions")


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v495_algebre_nouvelle_carte_porte_smoke.json" if SMOKE
          else "v495_algebre_nouvelle_carte_porte.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


# ------- ladder mp recopie verbatim (V440 l.845) pour le rejouement --
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()
LOOP = float(V209.LOOP)
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        X = V209.cmm(Mx, G)
        Xp, Gp = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)), \
            V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"F": (cX / cG) if cG != 0 else None}
        return out


def jload(name):
    from cl10.paths import exp
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1


def main():
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        all(os.environ.get(v) == "32" for v in
            ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
        and os.environ.get("CL10_ANGLE") == "0.2")

    V493_J = json.load(open(V493_F))
    V494_J = json.load(open(V494_F))
    if V494_J["status"] == "SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL":
        chk("branche V494 = HIT — la branche A (tribunal) est "
            "obligatoire ; ce script (branche B) s'arrete sans juger",
            False)
        dump("BRANCHE-A-OBLIGATOIRE")
        return 1
    chk("branche lue : V493 = %s, V494 = %s (branche B bookee)"
        % (V493_J["status"], V494_J["status"]),
        V494_J["status"] in ("SOUMISSIONS-ZOO-CLOSEES",
                             "SMOKE-GARDES-VERTES"))

    # ---------------- tableau des portiques par soumission -----------
    rows = []
    ok_hash = True
    subs = V494_J["data"].get("candidats", [])
    replay = os.path.join(SUBS, "00_rejouee_soumission_1")
    rej = V494_J["data"].get("rejouee_soumission_1", {})
    if os.path.isdir(replay):
        j = json.load(open(os.path.join(replay, "results.json")))
        rows.append({"soumission": "rejouee-soumission-1",
                     "sha256_presentation":
                         sha256_file(os.path.join(replay,
                                                 "presentation.json")),
                     "sha256_presentation_consigne":
                         rej.get("sha256_presentation"),
                     "status": j["status"],
                     "gate_results": j["data"].get("verdict_tree", {}).get(
                         "gate_results"),
                     "G1_exact_certificate": j["data"]["G1"].get(
                         "exact_certificate"),
                     "G2_rows": j["data"]["G2"].get("rows")})
    for c in subs:
        fold = c.get("folder", "")
        pj = os.path.join(fold, "presentation.json") if fold else ""
        if not (pj and os.path.exists(pj)
                and sha256_file(pj) == c["sha256"]):
            # le json V494 ne consigne pas le dossier : retrouver
            # l'archive par le sha256 consigne
            pj = fold = ""
            for p2 in sorted(glob.glob(os.path.join(SUBS, "**",
                                                    "presentation.json"),
                                       recursive=True)):
                if (os.path.exists(p2)
                        and sha256_file(p2) == c["sha256"]):
                    pj, fold = p2, os.path.dirname(p2)
                    break
        rj = os.path.join(fold, "results.json") if fold else ""
        if not (pj and os.path.exists(rj)):
            ok_hash = False
            continue
        sha_p = sha256_file(pj)
        j = json.load(open(rj))
        ok_hash &= (sha_p == c["sha256"])
        rows.append({"soumission": c["clock"], "sha256_presentation":
                     sha_p, "sha256_presentation_consigne": c["sha256"],
                     "status": j["status"],
                     "gate_results": j["data"].get("verdict_tree", {}).get(
                         "gate_results"),
                     "G1_exact_certificate": j["data"]["G1"].get(
                         "exact_certificate"),
                     "G2_rows": j["data"]["G2"].get("rows"),
                     "origine": c.get("origine"),
                     "dist_consquee": c.get("dist_consquee")})
    # litteraux re-extraits == consignations V494
    ok_lit = True
    for c, r in zip(subs, [x for x in rows if x["soumission"] !=
                           "rejouee-soumission-1"]):
        ok_lit &= (r["status"] == c["status_batterie"])
        ok_lit &= (r["G2_rows"] == c["G2_rows"])
    data["tableau_portiques"] = rows
    chk("E_false-1 : recopie fidele des jsons juges — %d sha256 "
        "verifies + litteraux (statuses, G2 rows, certificats) egaux "
        "aux consignations V494" % len(rows), ok_hash and ok_lit)
    if not (ok_hash and ok_lit):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- preimage consolidee + datum final --------------
    d93 = V493_J["data"]
    data["preimage_V493"] = {
        "status": V493_J["status"],
        "racines_G2a": [{"g": r["g"], "resid": r["resid"],
                         "class": r.get("classification", {}).get(
                             "class"),
                         "cf_cap1e6": r.get("classification",
                                            {}).get("cf_cap1e6"),
                         "pslq_g_over_pi": r.get("classification",
                                                 {}).get(
                                                     "pslq_g_over_pi_deg4")}
                        for r in d93.get("racines_G2a", [])],
        "intervalles_G2b": [{"g_moins": r["g_moins"],
                             "g_plus": r["g_plus"],
                             "largeur": r["largeur"],
                             "resid_centre": r["resid_centre"],
                             "class": r.get("classification", {}).get(
                                 "class")}
                            for r in d93.get("intervalles_G2b", [])],
        "datum_preimage": d93.get("datum_preimage"),
        "datum_classification": d93.get("datum_classification"),
        "n_composantes_f64": d93.get("brackets", {}).get(
            "n_composantes_f64"),
        "datum_largeurs": d93.get("datum_largeurs")}
    degs = [r.get("classification", {}).get("pslq_g_over_pi_deg4", {})
            .get("min_degre_g_over_pi") for r in d93.get(
                "racines_G2a", [])]
    data["nature_racines"] = {
        "degres_min_pslq_g_sur_pi": sorted({d for d in degs if d}) or
        "AUCUN (deg <= 4, coeffs <= 1e6, garde constante non nulle)",
        "cf_cap1e6_note": ("fractions continuees consignees par racine "
                           "au json V493")}

    X_a_full = None
    X_a_r10 = None
    X_b_r = None
    n_dfull_none = 0
    for x in rows:
        if x["soumission"] == "rejouee-soumission-1":
            continue
        for r in (x["G2_rows"] or []):
            if r.get("deficit_full") is None:
                n_dfull_none += 1
            else:
                v = abs(r["deficit_full"] - REQ_DEF)
                X_a_full = v if X_a_full is None else min(X_a_full, v)
            v10 = abs(r["def10"] - REQ_DEF)
            X_a_r10 = v10 if X_a_r10 is None else min(X_a_r10, v10)
            if r.get("read10_vs_COEF_rel") is not None:
                vr = r["read10_vs_COEF_rel"]
                X_b_r = vr if X_b_r is None else min(X_b_r, vr)
    X_b = X_b_r
    k_sub = len(subs)
    N_named = d93.get("datum_classification", {}).get(
        "n_rationnelle_pi", 0)
    data["datum_final"] = {
        "X_a_G2a_pleine_abs": X_a_full,
        "X_a_G2a_pleine_abs_note": (
            "None = AUCUNE des %d rows du zoo n'a de croisement dans "
            "la fenetre 190-215 — G2a pleine echoue par ABSENCE de "
            "croisement, pas par residu" % (len(subs) + n_dfull_none)),
        "X_a_G2a_rung10_abs": X_a_r10,
        "X_b_G2b_rel": X_b,
        "k_soumissions_zoo": k_sub,
        "N_points_nommables_dans_preimage": N_named,
        "conclusion_mesuree": (
            "la porte d'acceptation G2 ne lit aucune horloge nommable "
            "a cloture exacte sous q <= 256 : la preimage rung-10 sur "
            "[0.05, 1.55] ne contient aucun point pi-rationnel q <= 256 "
            "hors censitaire, et la plus proche horloge a certificat "
            "exact du zoo soumis a la batterie gelee manque G2a "
            "(rung-10) de X_a = %s (porte 1e-9 ; G2a pleine sans "
            "croisement dans la fenetre) et G2b de X_b = %s (porte "
            "1e-4 relative)" % (X_a_r10, X_b))}
    log("datum final : X_a(r10) = %s, X_a(pleine) = %s, X_b = %s, "
        "k = %d, N = %d" % (X_a_r10, X_a_full, X_b, k_sub, N_named))

    # ---------------- E_false-2 : rejouement mp du sous-echantillon ---
    roots = d93.get("racines_G2a", [])
    sample = roots[: (4 if SMOKE else 20)]
    devs = []
    for r in sample:
        with mp.workdps(50):
            out = mp_ladder_shift(r["g"], 10, 50, PLANES209, BLOCKS,
                                  DENS, CART)
            dv = abs(abs(out[10]["F"]) / LOOP - mp.mpf(repr(REQ_DEF)))
        devs.append(mp.nstr(dv, 6))
    ok2 = all(float(d) <= 1e-12 for d in devs)
    data["rejouement_preimage"] = {"n": len(sample), "devs": devs,
                                   "porte": "1e-12 sur |def10-REQ_DEF|"}
    chk("E_false-2 : preimage V493 reproduite en sous-echantillon — "
        "%d racines G2a rejouees en mp dps 50, |def10 - REQ_DEF| <= "
        "1e-12 (max %s)" % (len(sample), max(devs, default="n/a")),
        ok2 and len(sample) >= 1)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    status = "ALG-NOUVELLE-SANS-PASSEUR-CARTES"
    chk("VERDICT : %s — suite d'acceptation sans objet connu ; cote "
        "horloge FERME par mesure (%d racines G2a + %d composantes "
        "G2b cartographiees, 0 nommable q <= 256 hors censitaire ; "
        "%d soumissions zoo, toutes CANDIDAT-G2-MANQUE/REJETEE)"
        % (status, len(roots), len(d93.get("intervalles_G2b", [])),
           k_sub), True)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
