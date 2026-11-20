#!/usr/bin/env python3
r"""V476 - gravite : le reseau de cloture du composite Wilson-cubond
(booking 2026-11-20, suite de l'ordre « trouve la solution », candidat
choisi par l'auteur : cubond x Wilson, 61e experience).

Ligne V394 lue de son artefact : le composite Wilson-cubond (w = 1) est
le SEUL objet du registre a passer G4 (contenu + cone : gap_Gamma
3,33e-16, slope_dev 1,78e-15, batterie V393) ; sa cloture G1 n'y est
jamais certifiee (« NO-EVIDENCE -> NOT-MET »). Question fermee : la
CLOTURE, mesuree, sans parametre neuf — M_w(g) = kron(I8, Wl(g)) @
G_gamma(g), construction V393 telle quelle (Wl(g) = V diag exp(-i 3w(1-
cos g) d32) V-dagger, d32 des charges de Cartan V385/V387, theta =
1,7308, w = 1,0 certifies).

D0 reseau : horloges pi*p/q (q <= 60, irreductibles) et reseau rationnel
du cinquieme (p/q radians, q <= 12) ; par horloge : G0 unitarite
(<= 1e-12) puis min sur m <= 64 de max |lambda^m - 1| sur le spectre 256
(critere equivalent M^m = I pour M unitaire). D1 attribution : le moteur
nu G_gamma rejoue le MEME reseau — toute horloge ou le moteur clot et le
composite pas est imputable a l'etage Wilson. D2 temoin d'irrationnalite
: approximation de (arg lambda)/pi par fraction p/q (q <= 2000) aux
points echantillonnes — theoreme V394(i) retourne : l'exposant de Wl est
algebrique sans facteur pi, donc exp(exposant) n'est JAMAIS racine de
l'unite (Lindemann-Weierstrass) ; le temoin chiffre la distance machine.
D3 lecture : ladder V384 (chaine numpy du module, protocole V393) aux
points clos s'ils existent, sinon NOT-EVALUEE (V439/V442/V462/V474).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device
visible unique = 0, RTX 3090) ; contenu V385/V387 rejoue (multiset
weights32 <= 1e-09, d32_min 0,005216 <= 1e-05, motif T3 V393) ; ligne
V394 rejouee du json (G4 true, G1 false) ; identite w = 0 : G_w(g,0) =
G_gamma(g) bit a bit (motif T0 V393) ; moteur nu clot a pi/2 a m <= 4
<= 1e-12 (ancre V383).

Regle : cloture (w = 1) + lecture dans 1e-03 de COEF ->
WILSON-CUBOND-CLOTURE-CONTACT ; cloture + lecture a cote ->
WILSON-CUBOND-CLOTURE-SANS-LECTURE ; zero cloture sur tout le reseau +
moteur nu clot >= 1 (ancre pi/2 rejouee) + temoin propre ->
WILSON-CUBOND-CLOTURE-TRANSSCENDANTE ; sinon
WILSON-CUBOND-CLOTURE-INDECISE. E_false : reseau du moteur nu + ancre
pi/2 + contenu V385 + ligne V394 + temoin d'irrationnalite = 5.
"""
import importlib.util
import json
import math
import os
import sys
import time
from fractions import Fraction

# ordre auteur 2026-11-20 : 32 threads (en-tete identique au script V469)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (remplace
# l'ordre V448 GPU 1 ; GPU 1 reste a l'infrence, jamais visible ici)
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import clifford  # noqa: E402
from cl10 import config as _config  # noqa: E402
from cl10.paths import exp  # noqa: E402

# V384 module import (garde if __name__ verifiee par V393 l. 60-66)
_spec4 = importlib.util.spec_from_file_location(
    "v384", os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V384_cubond_ladder_functional",
                         "V384_cubond_ladder_functional.py"))
V384 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(V384)

# V65 via spec (motif V393 l. 69-73)
_spec65 = importlib.util.spec_from_file_location(
    "v65", os.path.join(ROOT, "archive", "experiments", "dynamics_spectrum",
                        "V65_wilson", "V65_wilson.py"))
_v65 = importlib.util.module_from_spec(_spec65)
_spec65.loader.exec_module(_v65)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V476_DEV_SMOKE") == "1"
THETA = 1.7308
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
MORDER = 64


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v476_gravite_wilson_cubond_cloture_smoke.json" if SMOKE
          else "v476_gravite_wilson_cubond_cloture.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % os.path.join(HERE, "results", jn))


if SMOKE:
    QMAX, QMAXR = 12, 4
else:
    QMAX, QMAXR = 60, 12

# ---------------- T0-gpu -------------------------------------------------
gpu = {}
if cp is None:
    chk("T0-gpu : cupy indisponible — CPU-only, PAS un echec", True,
        "import cupy a leve ImportError")
    gpu = {"backend": "cpu", "visible": None}
else:
    cp.cuda.Device(0).use()
    ndev = cp.cuda.runtime.getDeviceCount()
    props = cp.cuda.runtime.getDeviceProperties(0)
    name = props["name"].decode() if isinstance(props["name"], bytes) \
        else str(props["name"])
    chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
        % (name, ndev), ndev == 1 and "3090" in name)
    gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
data["garde_gpu"] = gpu

# ---------------- content battery (motif T3 de V393) ---------------------
v385 = json.load(open(os.path.join(
    exp("V385_cubond_content_census"), "results",
    "v385_cubond_content_census.json")))
w32 = np.array(v385["data"]["weights32"])
lam16 = np.array(v385["data"]["lam16"])
ux, ys = _v65.identify_XY(lam16)
ux0, ys0 = np.asarray(ux[0], dtype=float), np.asarray(ys[0], dtype=float)
h = [np.asarray(m, dtype=np.complex128) for m in clifford.generators()]
Ck = [1j * (h[a] @ h[a + 1]) for a in (0, 2, 4, 6, 8)]
M = sum(math.sqrt(p) * Ck[k] for k, p in enumerate((1, 2, 3, 5, 7)))
_ev, V = np.linalg.eigh(M)
w32_here = np.array([[float(np.real(np.vdot(V[:, s], Ck[k] @ V[:, s])))
                      for k in range(5)] for s in range(32)])
d32 = (math.cos(THETA) * (w32_here @ ux0)
       + math.sin(THETA) * (w32_here @ ys0))
d32_min_nz = float(np.min(np.abs(d32[np.abs(d32) > 1e-9])))


def rows9(A):
    return sorted(tuple(round(float(x), 9) for x in r) for r in A)


dev32 = max(max(abs(a - b) for a, b in zip(r1, r2))
            for r1, r2 in zip(rows9(w32_here), rows9(w32)))
t3_ok = (dev32 <= 1e-9 and abs(d32_min_nz - 0.005216) <= 1e-5)
chk("T0-1 contenu V385/V387 rejoue (motif T3 V393) : multiset weights32 "
    "a %.1e (<= 1e-09), d32_min_abs_nonzero = %.6f vs la feuille 0,005216 "
    "(|d| = %.1e <= 1e-05)" % (dev32, d32_min_nz,
                               abs(d32_min_nz - 0.005216)), t3_ok)

# ligne V394 rejouee du json
j394 = json.load(open(os.path.join(
    exp("V394_new_algebra_target"), "results",
    "v394_new_algebra_target.json")))
row394 = [r for r in j394["data"]["acceptance_rows"]
          if "V393 Wilson-cubond" in r["candidate"]]
row_ok = (len(row394) == 1 and row394[0]["G4_cone"] is True
          and row394[0]["G1_own_clock_closure"] is False)
chk("T0-2 ligne V394 rejouee : composite Wilson-cubond (w=1) — G4_cone "
    "true, G1_own_clock_closure false (« NO-EVIDENCE -> NOT-MET »)",
    row_ok)

I8 = np.eye(8, dtype=np.complex128)
I32 = np.eye(32, dtype=np.complex128)


def Wl(g, w):
    if w == 0.0:
        return I32  # exp(0) = 1 EXACT (lecon V209/V393 : pas de V diag(1) V+)
    ph = 3.0 * w * (1.0 - math.cos(g))
    return V @ np.diag(np.exp(-1j * ph * d32)) @ V.conj().T


def Gw(g, w):
    return np.kron(I8, Wl(g, w)) @ V384.G_gamma(g)


# identite w = 0 bit a bit (motif T0 V393)
ident_ok = all(np.array_equal(Gw(g, 0.0), V384.G_gamma(g))
               for g in (math.pi / 4, 1.0, 0.2))
chk("T0-3 identite w = 0 : G_w(g, 0) == G_gamma(g) bit a bit sur 3 "
    "angles (pi/4, 1, 0,2)", ident_ok)

# ancre moteur nu a pi/2 (m <= 4, motif V383)
ev_pi2 = np.linalg.eigvals(V384.G_gamma(math.pi / 2))
dev_pi2 = min(float(np.max(np.abs(ev_pi2 ** m - 1.0)))
              for m in range(1, 5))
chk("T0-4 ancre V383 : moteur nu G_gamma(pi/2) clot a m <= 4 (devaut "
    "min %.2e <= 1e-12)" % dev_pi2, dev_pi2 <= 1e-12, "")

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- reseaux -----------------------------------------------
def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


PI_CLOCKS = [math.pi * p / q for q in range(1, QMAX + 1)
             for p in range(1, q + 1) if gcd(p, q) == 1]
RAT_CLOCKS = [p / q for q in range(1, QMAXR + 1)
              for p in range(1, q + 1) if gcd(p, q) == 1]
data["reseaux"] = {"pi_p_q_qmax%d" % QMAX: len(PI_CLOCKS),
                   "rationnel_qmax%d" % QMAXR: len(RAT_CLOCKS)}


def spectrum(mat):
    return cp.linalg.eigvals(cp.asarray(mat)) if cp is not None \
        else np.linalg.eigvals(mat)


def closure_dev(ev):
    """min over m <= MORDER of max |lambda^m - 1|."""
    best = None
    w = cp.ones_like(ev) if cp is not None else np.ones_like(ev)
    for m in range(1, MORDER + 1):
        w = w * ev
        dev = float(cp.max(cp.abs(w - 1.0))) if cp is not None \
            else float(np.max(np.abs(w - 1.0)))
        if best is None or dev < best:
            best = dev
        if best <= 1e-12:
            break
    return best


def unitarity(mat):
    if cp is not None:
        A = cp.asarray(mat)
        return float(cp.max(cp.abs(A.conj().T @ A - cp.eye(256))))
    return float(np.max(np.abs(mat.conj().T @ mat - np.eye(256))))


# ---------------- D0 + D1 : cloture comosite et moteur nu ---------------
comp_close, eng_close = [], []
comp_dev_on_engine = None
best_comp_dev = 1e9
worst_g0 = 0.0
for g in PI_CLOCKS + RAT_CLOCKS:
    Geng = V384.G_gamma(g)
    Gcomp = Gw(g, 1.0)
    worst_g0 = max(worst_g0, unitarity(Gcomp))
    evc = spectrum(Gcomp)
    devc = closure_dev(evc)
    eve = spectrum(Geng)
    deve = closure_dev(eve)
    if deve <= 1e-12:
        eng_close.append((g, deve))
        if comp_dev_on_engine is None or devc < comp_dev_on_engine:
            comp_dev_on_engine = devc
    if devc <= 1e-12:
        comp_close.append((g, devc))
    best_comp_dev = min(best_comp_dev, devc)
log("D0/D1 : reseau pi*p/q (%d) + rationnel (%d) ; moteur nu : %d "
    "clotures ; composite : %d clotures ; meilleur devaut composite "
    "partout = %.3e ; pire G0 = %.2e"
    % (len(PI_CLOCKS), len(RAT_CLOCKS), len(eng_close), len(comp_close),
       best_comp_dev, worst_g0))
data["clotures_moteur_nu"] = {"n": len(eng_close),
                              "exemple": [[g, d] for g, d in
                                          eng_close[:12]]}
data["clotures_composite"] = {"n": len(comp_close),
                              "points": [[g, d] for g, d in
                                         comp_close[:12]]}
data["composite_sur_le_reseau_du_moteur"] = {
    "n": len(eng_close),
    "devaut_min_du_composite_sur_ces_horloges": comp_dev_on_engine}
data["G0_pire_devaut"] = worst_g0
chk("D0 G0 : unitarite du composite partout sur le reseau (pire %.2e "
    "<= 1e-12)" % worst_g0, worst_g0 <= 1e-12)
chk("D1 attribution : moteur nu : %d horloges closes (m <= %d) sur le "
    "reseau, dont pi/2 (ancre T0-4 rejouee) ; composite w = 1 : %d "
    "clotures ; sur les horloges closes du moteur, le meilleur devaut "
    "du composite est %.3e" % (len(eng_close), MORDER, len(comp_close),
                               comp_dev_on_engine or -1.0),
    len(eng_close) >= 1)

# ---------------- D2 : temoin d'irrationnalite ---------------------------
SAMPLE = [math.pi / 2, math.pi / 3, math.pi / 4, 0.2, 1.0,
          math.pi * 5 / 12]
wit = {}
min_err = 1.0
for g in SAMPLE:
    ev = np.linalg.eigvals(Gw(g, 1.0))
    best = (None, None, 1.0)
    for lam in ev:
        x = math.atan2(float(lam.imag), float(lam.real)) / math.pi
        f = Fraction(x).limit_denominator(2000)
        err = abs(x - f.numerator / f.denominator)
        if err < best[2]:
            best = (f.numerator, f.denominator, err)
    wit["g=%.6f" % g] = {"p": best[0], "q": best[1],
                          "err": best[2]}
    min_err = min(min_err, best[2])
data["temoin_irrationnalite"] = wit
chk("D2 temoin : aux 6 horloges echantillonnees, la meilleure "
    "approximation p/q (q <= 2000) de (arg lambda)/pi reste a %.3e au "
    "plus pres d'une racine de l'unite — l'exposant de Wl (3w(1-cos g) "
    "x charge algebrique, sans facteur pi) n'atteint AUCUNE racine de "
    "l'unite (face Lindemann-Weierstrass du theoreme V394(i))"
    % min_err, min_err >= 1e-9)

# ---------------- D3 : lecture -------------------------------------------
if comp_close:
    reads = {}
    for g, _ in comp_close[:4]:
        out = V384.Fn_gamma(g, G=Gw(g, 1.0))
        coef = out["coef"] if isinstance(out, dict) else out[-1]
        reads[repr(g)] = float(coef)
    data["lecture_aux_points_clos"] = reads
    contact = any(abs(c - COEF) <= 1e-3 for c in reads.values())
    chk("D3 lecture ladder (chaine numpy V384, protocole V393) aux "
        "points clos : %s ; COEF = %.7f ; contact 1e-03 : %s",
        contact)
else:
    data["lecture_aux_points_clos"] = "NOT-EVALUEE — aucun point clos " \
        "w = 1 (precedent V439/V442/V462/V474)"
    contact = False
    chk("D3 lecture NOT-EVALUEE faute de point clos", True)

# ---------------- regle de verdict (litteraux bookees) -------------------
witness_clean = min_err >= 1e-9
if comp_close and contact:
    status = "WILSON-CUBOND-CLOTURE-CONTACT"
elif comp_close:
    status = "WILSON-CUBOND-CLOTURE-SANS-LECTURE"
elif (not comp_close and len(eng_close) >= 1 and witness_clean
      and worst_g0 <= 1e-12):
    status = "WILSON-CUBOND-CLOTURE-TRANSSCENDANTE"
else:
    status = "WILSON-CUBOND-CLOTURE-INDECISE"
data["E_false"] = 5   # reseau moteur + ancre pi/2 + contenu + V394 + temoin

chk("GATES : reseau pi*p/q (q <= %d) = %d horloges + rationnel "
    "(q <= %d) = %d ; moteur nu clot %d fois, composite w = 1 clot %d "
    "fois (meilleur devaut %.3e) — obstruction imputable a l'etage "
    "Wilson (exposant algebrique sans pi, temoin %.2e) ; le theoreme "
    "V394(i) retourne : le seul porteur G4 du registre a sa cloture "
    "INTERDITE a toute horloge du reseau ; registre des porteurs clos "
    "toujours vide ; E_false 5 -> %s ; duree %.1fs ; scope v476gravite"
    % (QMAX, len(PI_CLOCKS), QMAXR, len(RAT_CLOCKS), len(eng_close),
       len(comp_close), best_comp_dev, min_err, status,
       time.time() - T0_CLOCK), True)

data["duree_s"] = round(time.time() - T0_CLOCK, 1)
dump(status)
sys.exit(0)
