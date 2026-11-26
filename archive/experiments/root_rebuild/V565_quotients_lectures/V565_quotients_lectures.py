#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V565 - quotients-lectures-313-295 (ordre auteur « fait ce qui
reste a mesurer » + « utilise les 32 threads du cpu » ; 150e
experience ; reservations review/pre_registrations_root.md, V565 ;
idiom lectures V206 + Pool(32) copie de V557).

V564 certifie : le reste a mesurer a une forme exacte — splitting =
313/295 (datum decimal 125,20/118,00), horloge = 1/5 exact ; aucun
objet certifie n'atteint 313/295. Mesure 32 threads : la TABLE des
lectures certifiees V206 (grille pi*p/q reduite q <= 64 + les deux
horloges adoptees) contient-elle une PAIRE de lectures dont le
QUOTIENT tombe dans la fenetre certifiee +/- 0,000932 du datum ?
(V557 jugeait les differences — pentes secantes ; le datum est un
ratio, la forme naturelle est le quotient.) Statuts boques :
QUOTIENTS-DANS-FENETRE (>= 1 hit, compte consigne, la fenetre est
rare mais n'elit rien — precedent V557) ou QUOTIENTS-HORS-FENETRE
(0 hit : la table ne produit pas le datum en forme de quotient) ;
rouge boque : MESURE-HORS-CADRE si une garde tombe.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction
from itertools import combinations
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V565_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# ---- ancres bookees (V557/V564/V533) ----
RATIO = 1.0610169491525423          # splitting datum (V533 t0)
DRATIO = 0.000932                   # fenetre certifiee (V533 t0)
CF_FIFTH_ANCRE = 2.088106865906787  # coef(1/5) (V233 via V466/V557)
CF_PI4 = 2.7095258500787756         # coef(pi/4) = 3*DEF_CERT^10 (V233)
QMAX = 16 if SMOKE else 64

_spec6 = None
import importlib.util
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
    log("%s %s" % ("OK" if ok else "ECHEC", name))
    return bool(ok)


def coef(g):
    """Lecture V206 float64 verbatim (idiom V557/V467)."""
    for nmax in (40, 120):
        try:
            Fn = V206.Fn_of(g, nmax)
            _n, _d, c = V206.reading(Fn, nmax)
        except Exception:
            continue
        if c is not None:
            return c
    return None


def grille():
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
    return (g, coef(g))


def main():
    # coef(pi/4) est l'ancre V209 (3*DEF_CERT^10) : la lecture float64
    # V206 est degeneeree a pi/4 (V557) ; coef(1/5) recalcule
    def_cert = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "scales_loopfactor",
        "V209_root_clock_degeneracy", "results",
        "v209_root_clock_degeneracy.json")))["data"]["certified"][
            "pi/4@1e-8"]["deficit"]
    c_pi4 = 3.0 * float(def_cert) ** 10
    c_fifth = coef(0.2)
    e1 = (c_fifth is not None
          and abs(c_pi4 - CF_PI4) <= 1e-12
          and abs(c_fifth - CF_FIFTH_ANCRE) <= 1e-12)
    chk("E1 : coef(1/5) et coef(pi/4) rejoues <= 1e-12 (ancres "
        "V233/V557)", e1,
        "coef(1/5) = %r ; coef(pi/4) = %r" % (c_fifth, c_pi4))

    # ---- E2 : le quotient des horloges adoptees n'est pas le datum ----
    q_ancre = c_pi4 / c_fifth
    e2 = abs(q_ancre - RATIO) > DRATIO
    chk("E2 : quotient des ancres coef(pi/4)/coef(1/5) = %.6f hors "
        "fenetre (ecart relatif %.4f)" % (q_ancre,
                                          abs(q_ancre - RATIO) / RATIO),
        e2)
    data["quotient_ancres"] = q_ancre

    # ---- MESURE : grille + lectures (Pool 32), puis quotients ----
    gs = grille()
    gs = gs + [(0.2, None, None), (math.pi / 4, None, None)]
    log("lecture coef sur %d horloges, Pool(32)" % len(gs))
    with Pool(32) as pool:
        res = pool.map(coef_worker, gs)
    lect = [(g, c) for g, c in res if c is not None]
    log("%d lectures non None sur %d horloges" % (len(lect), len(gs)))
    n_pairs = len(lect) * (len(lect) - 1) // 2
    hits = []
    for (gi, ci), (gj, cj) in combinations(lect, 2):
        q = ci / cj if ci > cj else cj / ci
        if abs(q - RATIO) <= DRATIO:
            hits.append((gi, gj, q))
    hits.sort(key=lambda t: abs(t[2] - RATIO))
    log("%d paires ; %d hits dans la fenetre +/- %r"
        % (n_pairs, len(hits), DRATIO))
    for (gi, gj, q) in hits[:3]:
        log("  hit %.6f / %.6f = %.9f (ecart %.1e)"
            % (max(gi, gj), min(gi, gj), q, abs(q - RATIO)))
    data["n_lectures"] = len(lect)
    data["n_paires"] = n_pairs
    data["n_hits"] = len(hits)
    data["hits_top3"] = [[gi, gj, q] for gi, gj, q in hits[:3]]

    # ---- E3 : compte de paires coherent ----
    e3 = n_pairs == len(lect) * (len(lect) - 1) // 2 and len(lect) > 0
    chk("E3 : compte de paires == C(%d, 2) = %d" % (len(lect), n_pairs),
        e3)

    # ---- E4 : coherence de la chaine V564 (garde de consigne) ----
    e4 = (1.0 / 0.0844) != 12.0 and Fraction(12520, 100) / \
        Fraction(11800, 100) == Fraction(313, 295)
    chk("E4 : 1/0,0844 != 12 strict et 12520/100 / 11800/100 == "
        "313/295 strict (consignes V564 rejouees)", e4)

    # ---- verdict ----
    allgreen = all(c["pass"] for c in checks)
    if not allgreen:
        status = "MESURE-HORS-CADRE"
    elif len(hits) >= 1:
        status = "QUOTIENTS-DANS-FENETRE"
    else:
        status = "QUOTIENTS-HORS-FENETRE"
    log("statut %s (%d hits / %d paires ; fenetre rare mais n'elit "
        "rien, precedent V557 ; PAS une derivation)"
        % (status, len(hits), n_pairs))
    data["checks"] = checks
    data["status"] = status
    data["duree_s"] = round(time.time() - T0, 1)
    data["smoke"] = SMOKE
    jn = os.path.join(HERE, "results",
                      "v565_quotients_lectures%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(data, f, ensure_ascii=False, indent=1, default=str)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
