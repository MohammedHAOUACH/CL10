#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V557 - pente-derivee-paire-horloges (booking 2026-11-26, ordre
auteur « trouve comment dériver, créatif intuitif comme un grand
physicien sans tricher, utilise les 32 threads » ; 142e experience ;
reservations review/pre_registrations_root.md, V557).

Le splitting mesure 1.0610169491525423 +/- 0.000932 (V533 t0) est a
0,55 sigma de la pente secante certifiee de la lecture V206 entre les
deux horloges nommees {1/5, pi/4} (V466 : 1.06153217251). La pente est
un objet pur de la construction (table d'entiers de classes de phase +
horloges), independant des masses. Question : cette pente est-elle
EPINGLEE par la famille des paires d'horloges nommees, ou generique ?

MESURE (figee a l'inscription) : grille pi*p/q reduites q <= 64 (smoke
q <= 16), g dans [0.05, 1.55], plus 1/5 et pi/4 ; coef(g) verbatim V206
(nmax 40, fallback 120, sans lecture consignee) ; coef(pi/4) = ancre
figee 2.7095258500787756 = 3*DEF_CERT^10 (V209/V233 - la lecture
float64 n'existe pas a pi/4, degenerecence V209) ; pentes secantes sur
toutes les paires (196 878 a q <= 64) ; hits |s - ratio| <= 0.000932.
Pool(32) sur les lectures coef.

STATUTS bookes : FENETRE-EPINGLEE-PAIRES-NOMMEES (hits <= 16) ou
CONSIGNEE-MULTIPLICITE-PAIRES. RESERVE bookee : PAS une derivation -
la rencontre pente/splitting reste une correlation (precedent V541) ;
si la paire adoptee est la seule hit, porte ouverte consignee (paire
choisie, pas elue par la structure).
"""
import importlib.util
import json
import math
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V557_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# ---- ancres bookees ----
RATIO = 1.0610169491525423          # splitting mesure (V533 t0)
DRATIO = 0.000932                   # incertitude (V533 t0)
CF_FIFTH_ANCRE = 2.088106865906787  # coef(1/5) consigne (V233 via V466)
CF_PI4 = 2.7095258500787756         # coef(pi/4) = 3*DEF_CERT^10 (V233)
SLOPE_ANCRE = 1.06153217251         # pente secante {1/5, pi/4} (V466)
QMAX = 16 if SMOKE else 64
HITS_SEUIL = 16                     # statut booke

_spec6 = importlib.util.spec_from_file_location(
    "V206", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor", "V206_clock_tension",
                         "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "ECHEC", name))
    return bool(ok)


def coef(g):
    """Lecture V206 float64 verbatim (idiom coef_float V467) ; renvoie
    None si pas de croisement aux deux nmax."""
    for nmax in (40, 120):
        try:
            Fn = V206.Fn_of(g, nmax)
            _n, _d, c = V206.reading(Fn, nmax)
        except Exception:
            continue
        if c is not None:
            return c
    return None


def label(g, p, q):
    if p is None:
        return "1/5" if abs(g - 0.2) < 1e-15 else "pi/4"
    return "pi*%d/%d" % (p, q)


def grille():
    """(g, p, q) triees ; p=None pour 1/5 et pi/4 (horloges adoptees).
    pi/4 = pi*1/4 est exclu de la grille (ancre figee, lecture float64
    degeneeree V209 - precedent pilot/paire adoptee)."""
    out = []
    for q in range(2, QMAX + 1):
        for p in range(1, q):
            if math.gcd(p, q) == 1:
                g = p * math.pi / q
                if (0.05 <= g <= 1.55
                        and abs(g - math.pi / 4) > 1e-12):
                    out.append((g, p, q))
    out.sort(key=lambda t: t[0])
    return out


def coef_worker(t):
    g, p, q = t
    return (g, p, q, coef(g))


def main():
    log("SMOKE=%s QMAX=%d" % (SMOKE, QMAX))
    # ---- T0 : ancres rejouees ----
    def_cert = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "scales_loopfactor",
        "V209_root_clock_degeneracy", "results",
        "v209_root_clock_degeneracy.json")))["data"]["certified"][
            "pi/4@1e-8"]["deficit"]
    chk("T0 : 3*DEF_CERT^10 = coef(pi/4) ancre rejoue <= 1e-12 "
        "(2.7095258500787756)",
        abs(3.0 * float(def_cert) ** 10 - CF_PI4) <= 1e-12,
        "DEF_CERT = %r" % def_cert)
    # ---- grille + lectures coef (Pool 32) ----
    gs = grille()
    chk("T0 : grille pi*p/q reduite q <= %d dans [0.05, 1.55] = %d "
        "horloges (booke %d)" % (QMAX, len(gs), 38 if SMOKE else 626),
        len(gs) == (38 if SMOKE else 626))
    log("lecture coef sur %d horloges, Pool(32)" % len(gs))
    with Pool(32) as pool:
        res = pool.map(coef_worker, gs, chunksize=8)
    lus = [(g, p, q, c) for (g, p, q, c) in res if c is not None]
    sans = [label(g, p, q) for (g, p, q, c) in res if c is None]
    data["horloges_sans_lecture"] = sans
    log("lu %d, sans lecture %d %s" % (len(lus), len(sans), sans))
    # coef(1/5) recalcule, rejoue contre l'ancre V233
    cf_fifth = coef(0.2)
    chk("E3 : coef(1/5) recalcule rejoue l'ancre V233 <= 1e-12 "
        "(2.088106865906787)",
        cf_fifth is not None
        and abs(cf_fifth - CF_FIFTH_ANCRE) <= 1e-12,
        "recalcule = %r" % cf_fifth)
    if cf_fifth is None:
        chk("E3 bis : coef(1/5) absent - mesure impossible", False)
        cf_fifth = CF_FIFTH_ANCRE
    # ---- pente de la paire adoptee + E1 ----
    s_adoptee = (CF_PI4 - cf_fifth) / (math.pi / 4 - 0.2)
    ecart_sigma = abs(s_adoptee - RATIO) / DRATIO
    chk("E1 : s(1/5, pi/4) rejoue la pente V466 <= 1e-9 "
        "(1.06153217251)", abs(s_adoptee - SLOPE_ANCRE) <= 1e-9,
        "recalculee = %.17g" % s_adoptee)
    chk("E1 bis : s(1/5, pi/4) dans la fenetre 1 sigma du splitting "
        "(ecart %.3f sigma consigne)" % ecart_sigma,
        abs(s_adoptee - RATIO) <= DRATIO)
    data["s_adoptee"] = repr(s_adoptee)
    data["ecart_sigma"] = ecart_sigma
    # ---- toutes les paires (628 lectures) ----
    lectures = [(0.2, None, None, cf_fifth)] + lus + [
        (math.pi / 4, None, None, CF_PI4)]
    lectures.sort(key=lambda t: t[0])
    n = len(lectures)
    hits = []
    n_paires = 0
    hits_gpi4 = 0
    for i in range(n):
        gi, pi_, qi, ci = lectures[i]
        for j in range(i + 1, n):
            gj, pj, qj, cj = lectures[j]
            s = (cj - ci) / (gj - gi)
            n_paires += 1
            if abs(s - RATIO) <= DRATIO:
                hits.append((label(gi, pi_, qi), label(gj, pj, qj), s))
                if pi_ is not None and abs(gj - math.pi / 4) < 1e-15:
                    hits_gpi4 += 1
    data["n_lectures"] = n
    data["n_paires"] = n_paires
    data["n_hits"] = len(hits)
    data["hits"] = [{"paire": [a, b], "pente": repr(s)}
                    for (a, b, s) in hits[:40]]
    chk("E2 : pilot reproduit - 0 hit parmi les paires (g, pi/4) de "
        "la grille (booke 0)", hits_gpi4 == 0,
        "hits (g, pi/4) = %d" % hits_gpi4)
    log("paires %d, hits %d" % (n_paires, len(hits)))
    # ---- verdict ----
    status = ("FENETRE-EPINGLEE-PAIRES-NOMMEES"
              if len(hits) <= HITS_SEUIL else
              "CONSIGNEE-MULTIPLICITE-PAIRES")
    data["reserve"] = ("PAS une derivation : la pente est un objet de "
                       "la construction, sa rencontre avec le "
                       "splitting mesure reste une correlation "
                       "(V541) ; paire adoptee choisie, pas elue")
    data["seuil_hits"] = HITS_SEUIL
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v557_pente_derivee_paire_horloges_smoke.json" if SMOKE
          else "v557_pente_derivee_paire_horloges.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
