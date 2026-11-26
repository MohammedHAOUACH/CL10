#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V558 - lecture-fermeture-exacte-et-forme-de-pente (booking
2026-11-26, ordre auteur « cherche encore la derivation, révolutionne,
tu te rapproches » ; 143e experience ; reservations
review/pre_registrations_root.md, V558).

Le pas certifie est un produit de rotations planes d'entiers de
frequence ; a l'angle ferme pi/4, chaque facteur est (sqrt2/2)(I - i T)
avec T entier de Gauss - le produit est un entier de Gauss Q fois un
scalaire exact 2^(-45/2), et G_10 = pas^10 = 2^(-225) Q^10. FAIT NOUVEAU
(pilot 2026-11-26) : la norme de Cartan (definition V206, somme des
|Tr(C G_10)|/32 sur les 5 generateurs de Cartan) du pas ferme est
EXACTEMENT NULLE - Tr(C Q^10) = 0 dans les entiers de Gauss pour les 5
generateurs ; le float64 V206 (3,46e-16) est le plancher machine. Le
peigne spectral du pas (gaps multiplies 14x a 1/5, 28x a pi/4) est
consigne generique (phases = +-k*g), non juge.

MESURE (figee a l'inscription) : (1) rejou exact entier de Q, Q^10,
Tr(C Q^10) ; (2) pente V557 rejouee des deux ancres float64 certifiees
(2.7095258500787756, 2.088106865906787) ; ln(pente) float64 ; (3) PSLQ
d'ordre 8 sur la base figee {ln(pente), 1, ln 2, ln 3, ln 5, 1/pi,
ln(16 pi), sqrt2} hauteur 10 000 (mpmath.pslq, precedent V533 t1 muet
a 1e4 sur le ratio).

STATUTS bookes : PENTE-FORME-NOMMEE (relation entiere non triviale,
max |coef| <= 1e4, coefficient de ln(pente) non nul, residu <= 1e-13)
ou PENTE-PSLQ-MUET (rouge consigne). RESERVE bookee : PAS une
derivation (V541/V547) - une forme nommee de la pente serait une
coincidence nommee de plus.
"""
import importlib.util
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V558_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# ---- ancres bookees ----
CF_PI4 = 2.7095258500787756
CF_FIFTH = 2.088106865906787
SLOPE_ANCRE = 1.06153217251
RATIO = 1.0610169491525423
DRATIO = 0.000932
HAUTEUR = 10000
RESIDU_SEUIL = 1e-13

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


def cmatmul(A, B):
    """Produit 32x32 d'entiers de Gauss (paires d'entiers Python)."""
    n = len(A)
    C = [[(0, 0)] * n for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(n):
            a = Ai[k]
            if a == (0, 0):
                continue
            Bk = B[k]
            for j in range(n):
                b = Bk[j]
                if b == (0, 0):
                    continue
                Ci[j] = (Ci[j][0] + a[0] * b[0] - a[1] * b[1],
                         Ci[j][1] + a[0] * b[1] + a[1] * b[0])
    return C


def tr_prod(Cm, Qm):
    """Tr(C Q) exact, C float64 entier de Gauss (rint), Q paires."""
    s = (0, 0)
    for i in range(32):
        for k in range(32):
            c = (int(round(Cm.real[i][k])), int(round(Cm.imag[i][k])))
            if c == (0, 0):
                continue
            q = Qm[k][i]
            if q == (0, 0):
                continue
            s = (s[0] + c[0] * q[0] - c[1] * q[1],
                 s[1] + c[0] * q[1] + c[1] * q[0])
    return s


def main():
    log("SMOKE=%s" % SMOKE)
    # ---- E0 : Q = prod (I - i T) entier de Gauss exact ----
    Q = np.eye(32, dtype=complex)
    for T in V206.PLANES:
        Ti = np.rint(T.real).astype(np.int64)
        Tj = np.rint(T.imag).astype(np.int64)
        Q = Q @ (np.eye(32, dtype=complex) - 1j * (Ti + 1j * Tj))
    gauss_ok = (np.allclose(Q.real, np.rint(Q.real), atol=0)
                and np.allclose(Q.imag, np.rint(Q.imag), atol=0))
    chk("E0 : Q = prod(I - i T) est entier de Gauss exact (max "
        "|Q| = %d)" % int(np.abs(Q).max()), gauss_ok)
    Qint = [[(int(Q.real[i][j]), int(Q.imag[i][j]))
             for j in range(32)] for i in range(32)]
    P10 = Qint
    for _ in range(9):
        P10 = cmatmul(P10, Qint)
    trs = [tr_prod(C, P10) for C in V206.CARTAN]
    data["tr_C_Q10"] = [[t[0], t[1]] for t in trs]
    chk("E0 bis : Tr(C Q^10) = 0 exactement dans les entiers de Gauss "
        "pour les 5 generateurs de Cartan (norme de Cartan du pas "
        "ferme EXACTEMENT NULLE ; float64 V206 = plancher machine)",
        all(t == (0, 0) for t in trs),
        "Tr = %s" % data["tr_C_Q10"])
    cn_f = V206.cartan_norm(
        np.linalg.matrix_power(V206.step(math.pi / 4), 10), V206.CARTAN)
    data["cartan_norm_float64"] = cn_f
    log("cartan_norm float64 (plancher) = %.3e" % cn_f)
    # ---- peigne consigne (garde 3 : jamais juge) ----
    peigne = {}
    for g, name in [(0.2, "1/5"), (math.pi / 4, "pi/4")]:
        ph = np.sort(np.angle(np.linalg.eigvals(V206.step(g))))
        gp = np.diff(ph)
        from collections import Counter
        c = Counter(round(x, 6) for x in gp)
        peigne[name] = c.most_common(1)[0][1]
    data["peigne_multiplicite_max"] = peigne
    chk("E4 : peigne consigne generique (14x a 1/5, 28x a pi/4 booke "
        "pilot)", peigne == {"1/5": 14, "pi/4": 28}, str(peigne))
    # ---- E1 : pente rejouee des ancres ----
    slope = (CF_PI4 - CF_FIFTH) / (math.pi / 4 - 0.2)
    chk("E1 : pente V557 rejouee des ancres <= 1e-9 (1.06153217251)",
        abs(slope - SLOPE_ANCRE) <= 1e-9, "recalculee %.17g" % slope)
    ln_slope = math.log(slope)
    data["ln_pente"] = repr(ln_slope)
    # ---- E2 : PSLQ ordre 8, base figee ----
    import mpmath as mp
    with mp.workdps(30):
        base = [mp.mpf(repr(ln_slope)), mp.mpf(1), mp.log(2), mp.log(3),
                mp.log(5), mp.mpf(1) / mp.pi, mp.log(16 * mp.pi),
                mp.sqrt(2)]
        rel = mp.pslq(base, maxcoeff=HAUTEUR, tol=mp.mpf("1e-25"))
    if rel is None:
        rel = []
    rel = [int(x) for x in rel]
    data["pslq_relation"] = rel
    residu = abs(sum(c * b for c, b in zip(rel, base))) if rel else None
    data["pslq_residu"] = mp.nstr(residu, 8) if rel else None
    nontrivial = (len(rel) == 8 and rel[0] != 0
                  and max(abs(x) for x in rel) <= HAUTEUR
                  and residu is not None and residu <= RESIDU_SEUIL)
    chk("E2 : PSLQ {ln(pente),1,ln2,ln3,ln5,1/pi,ln(16pi),sqrt2} "
        "hauteur 1e4 - relation non triviale ? %s (residu %s)"
        % (bool(rel), data.get("pslq_residu")), True,
        "relation = %s" % rel)
    # ---- verdict ----
    status = "PENTE-FORME-NOMMEE" if nontrivial else "PENTE-PSLQ-MUET"
    data["reserve"] = ("PAS une derivation : une forme nommee de la "
                       "pente serait une coincidence nommee de plus "
                       "tant que le mecanisme de l'exposant reste "
                       "clos (V547) ; reserve V541 applicable")
    allgreen = all(c["pass"] for c in checks)
    data["pass"] = allgreen
    data["wall_time_s"] = round(time.time() - T0, 1)
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    jn = ("v558_lecture_fermeture_exacte_smoke.json" if SMOKE
          else "v558_lecture_fermeture_exacte.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "checks": checks}, fh, indent=1)
    log("ecrit %s" % jn)
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
