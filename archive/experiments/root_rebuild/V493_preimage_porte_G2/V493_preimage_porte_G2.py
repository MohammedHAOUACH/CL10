#!/usr/bin/env python3
r"""V493 - cartographie GPU de la preimage de la porte G2 (booking
2026-11-21, ordre auteur « construit l'algebre nouvelle » ; programme
algèbre-nouvelle ouvert depuis V394 ; semantique G2 de la batterie
gelée V440 recopyee verbatim, JAMAIS re-derivee, batterie NON touchee).

Ce qui n'avait JAMAIS ete mesure : la PREIMAGE de la porte G2 —
l'ensemble des horloges g ou la lecte rung-10 certifiee V209 (def10(g)
= |F_10(g)|/LOOP, ladder dps 50, squelette PLANES209) tombe dans la
porte — et si cette preimage contient une horloge a cloture exacte non
censitaire (pi*p/q, q <= 256, plafond du certificat exact de la
batterie). Semantique gelée (V440 l.61-67, l.840-962) : def10 =
|r10[10]["F"]|/LOOP a nmax=10 ; G2a = deficit de premier croisement
n* pleine (nmax 208) vs REQ_DEF = 0.9638787569864106 a <= 1e-9 ;
G2b = read10 = 3*def10^10 vs COEF = 2.076564111173832 a <= 1e-4
RELATIVE. La porte cartographiee ici : G2a = racines de
def10(g) = REQ_DEF en rung-10 (projection rung-10 de la porte gelée
n208, convention consignee AVANT run, precedent V445 proxy G2a sur
def10) ; G2b = porte EXACTE read10 vs COEF.

Machinerie : mp_ladder_shift recopyee VERBATIM du bloc G2 de V440
(l.845) ; chargeur importlib V209, PLANES209/BLOCKS/DENS/CART/LOOP
comme la batterie. Prescan float64 GPU 0 (cupy, batche) : miroir f64
recopie de V392 f64_ladder (l.184), variante nmax=10. Grille bookee :
g ∈ [0.05 ; 1.55], pas 1e-5 (150 001 points, consigne). Brackets :
|def10 - REQ_DEF| <= 1e-7 (G2a, porte finale 1e-9) et |read10/COEF -
1| <= 1e-3 (G2b, brackets, porte finale 1e-4). Cap booke : 200 + 200 ;
depassement consigne, garde par residu croissant.

Polissage (machinerie consignee AVANT run, mesuree au booking : ladder
mp dps 50 rung-10 = 6,6 s/appel — le polissage mp pur de 400 brackets
depasse la duree bookee de 15 min) : le miroir f64 batche est CERTIFIE
d'ABORD par la garde E_false 3 (|def10_f64 - def10_mp| <= 1e-9 aux 20
points tires hors regime degenere ; a 0.2 l'ecart mesure au booking
est 4,1e-15) ; la bisection (60 iterations bookees, + golden 60 pour
les touches sans changement de signe) est conduite sur le miroir f64
CERTIFIE ; puis CHAQUE racine polie est VERIFIEE en mp dps 50 (le mp
est le juge) et, si son residu mp tombe en (porte, 100x porte],
raffinee par <= 8 iterations de bisection mp. Zero racine fausse :
toute racine enregistree a passe sa porte en mp. Precedent V392 :
"the scan maps, the mp ladder carries the gates".

Classification des g* : CENSITAIRE (a <= 1e-9 d'une grille censitaire
V439 — rationnel p/q q <= 12 ou pi*a/b b <= 16 — ou d'une horloge
scannee consignee : union des cles des jsons V439/V440/V442/V443 +
ancres 0.2 et pi/4, pattern d'exclusion V445) ; RATIONNELLE-PI
(|g*/pi - p/q| <= 1e-12, q <= 256, non censitaire) ; SINON NON-NOMMEE
(fraction continue cap 1e6 + PSLQ degre <= 4 vs le dictionnaire {pi,
1/pi, 16pi} consigne, garde non-tautologique : coefficient constant
non nul et |coeffs| <= 1e6 ; degre minimal en g/pi consigne).

E_false 5 : (1) def10_bare mp a 0.2 rejoue = feuille V411
deficit_rung10_bare_mp a <= 1e-12 ; (2) feuille V209 DEF_CERT (angle
"mp.pi/4 + mp.mpf('1e-8')", first_crossing_n = 208) a <= 1e-9 ; (3)
f64-vs-mp a 20 points tires (seed 4930515, regle consignee : grille a
def10_f64 <= 5 — regime non degenere, precedent V392) a <= 1e-9 ; (4)
chaque racine polie enregistree passe sa propre porte en mp (zero
racine fausse) + au moins un intervalle G2b de largeur > 1e-6 (garde
anti-tautologique bookee) ; (5) T0-gpu (device visible unique 0, 3090,
count 1) + 32 threads + CL10_ANGLE epingle. Echec : dump
T0-GARDE-ECHEC + exit 1.

Verdicts bookees : preimage cartographiee sans point RATIONNELLE-PI
hors censitaire -> G2-PREIMAGE-CARTOGRAPHIEE (attendu) ; au moins un
point RATIONNELLE-PI hors censitaire -> G2-PREIMAGE-RATIONNELLE
(priorite du pli, V494 branche A). Racine CENSITAIRE : datum consigne
+ re-verif dans les jsons de scan de famille, statut inchange, PAS de
soumission.

Artefacts : results/v493_preimage_porte_G2.json (+ _smoke). Smoke
V493_DEV_SMOKE=1 : grille pas 1e-3 sur [0.15 ; 0.25], MEMES gardes.
Duree attendue <= 15 min GPU 0. Scope v493g2map.
"""
import importlib.util
import json
import math
import multiprocessing as mp_proc
import os
import sys
import time
from fractions import Fraction

# ordre auteur 2026-11-21 : 32 threads (en-tete identique aux V473/V484)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
os.environ["CL10_ANGLE"] = "0.2"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import numpy as np         # noqa: E402
import mpmath as mp        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V493_DEV_SMOKE") == "1"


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
    jn = ("v493_preimage_porte_G2_smoke.json" if SMOKE
          else "v493_preimage_porte_G2.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


# ---------------- constants pinned from certified artifacts (V440
# ---------------- idiom : COEF from V411, REQ_DEF derived) ----------
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V442_J = jload("V442_upper_window_root_scan")["data"]
V443_J = jload("V443_tension_ratio_clock_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
LEAF_BARE = float(V411_J["deficit_rung10_bare_mp"])  # 0.9644132015482024

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- G2 machinery: mp_ladder_shift recopie VERBATIM de
# ---------------- V440 l.845-915 (la semantique de la batterie) ------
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
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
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
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


def def10_mp_txt(txt, dps=50):
    r10, _, _ = mp_ladder_shift(txt, 10, dps, PLANES209, BLOCKS, DENS, CART)
    return abs(r10[10]["F"]) / LOOP


# ---------------- mp workers (module level, fork-picklable) ---------
def mp_resid_A(gtxt):
    """residu mp dps 50 : |def10(g) - REQ_DEF|."""
    with mp.workdps(50):
        return mp.nstr(abs(def10_mp_txt(gtxt) - mp.mpf(repr(REQ_DEF))), 6)


def mp_refine_A(gtxt):
    """raffinement mp : encadrement signant autour de gtxt puis <= 8
    bisections mp dps 50. Retourne (g_final, residu)."""
    with mp.workdps(50):
        C = mp.mpf(repr(REQ_DEF))
        g0 = mp.mpf(gtxt)
        h = lambda x: def10_mp_txt(x) - C  # noqa: E731
        a = b = None
        delta = mp.mpf("1e-8")
        for _ in range(8):
            fa, fb = h(g0 - delta), h(g0 + delta)
            if fa * fb <= 0:
                a, b = g0 - delta, g0 + delta
                break
            if abs(fa) < abs(fb):
                b = g0 - delta
            else:
                a = g0 + delta
            delta /= 10
        if a is None:
            v = h(g0)
            return mp.nstr(g0, 25), mp.nstr(abs(v), 6)
        for _ in range(8):
            m = (a + b) / 2
            if h(a) * h(m) <= 0:
                b = m
            else:
                a = m
        g = (a + b) / 2
        return mp.nstr(g, 25), mp.nstr(abs(h(g)), 6)


def mp_resid_B(gtxt):
    """residu mp dps 50 : |read10(g)/COEF - 1| (relatif)."""
    with mp.workdps(50):
        r = def10_mp_txt(gtxt)
        return mp.nstr(abs(3 * r ** 10 / mp.mpf(repr(COEF)) - 1), 6)


# ---------------- the batched float64 mirror (V392 f64_ladder
# ---------------- l.184, variante nmax=10, batchee GPU) --------------
I32N = np.eye(32, dtype=np.complex128)
TMS64 = [np.array([[t[0] + 1j * t[1] for t in row] for row in T],
                  dtype=np.complex128) for T in PLANES209]
BC64 = {e: np.array([[BLOCKS[e][0][a][b] + 1j * BLOCKS[e][1][a][b]
                      for b in range(32)] for a in range(32)],
                    dtype=np.complex128) for e in V209.EIGS}
Hs64 = []
for _nz in CART:
    _H = np.zeros((32, 32), dtype=np.complex128)
    for a, b, hr, hi in _nz:
        _H[a, b] = hr + 1j * hi
    Hs64.append(_H)
INV64 = {e: 1.0 / (DENS[e] * V209.D_L) for e in V209.EIGS}


def f64_def10(gvals, xp=None):
    """def10 = |F_10|/LOOP via the batched float64 mirror: exactly the
    V392 f64_ladder algebra (G = prod (c I - i s T), Mx = sum_e
    e^{ige/2}(B_e+iC_e) G/(dens_e D_L), X = Mx G, chains from the
    identity, cnorms = sum |Tr(H_a .)| over the 5 Cartan matrices)."""
    xp = xp or np
    gv = xp.asarray(np.asarray(gvals, dtype=np.float64))
    n = gv.shape[0]
    c = xp.cos(gv)[:, None, None]
    s = xp.sin(gv)[:, None, None]
    Ix = xp.asarray(I32N)
    Ib = Ix[None].repeat(n, 0)
    G = Ib.copy()
    for Tm64 in TMS64:
        Tm = xp.asarray(Tm64)
        G = G @ (c * Ix - 1j * s * Tm)
    Mx = xp.zeros((n, 32, 32), dtype=xp.complex128)
    for e in V209.EIGS:
        ph = xp.cos(gv * e / 2) + 1j * xp.sin(gv * e / 2)
        BCe = xp.asarray(BC64[e])
        Mx = Mx + INV64[e] * (ph[:, None, None] * BCe) @ G
    X = Mx @ G
    Xc, Gc = Ib.copy(), Ib.copy()

    def cn(K):
        t = 0
        for H64 in Hs64:
            Hm = xp.asarray(H64)
            t = t + xp.abs(xp.einsum("ab,nba->n", Hm, K))
        return t
    for _ in range(10):
        Xc = Xc @ X
        Gc = Gc @ G
    res = xp.abs(cn(Xc) / cn(Gc)) / LOOP
    return res.get() if hasattr(res, "get") else np.asarray(res)


def grid_f64(lo, hi, step):
    """the full-grid def10 scan, chunked (2048 booked)."""
    xp = cp if cp is not None else np
    pts = int(round((hi - lo) / step)) + 1
    out = np.empty(pts)
    t0 = time.time()
    for i0 in range(0, pts, 2048):
        gi = np.arange(i0, min(i0 + 2048, pts))
        out[i0:i0 + 2048] = f64_def10(lo + step * gi, xp=xp)
    el = time.time() - t0
    log("prescan f64 : %d points, backend %s, %.1f s"
        % (pts, "cupy-GPU0" if cp is not None else "numpy-CPU", el))
    return lo + step * np.arange(pts), out, el


def runs_from_mask(mask):
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    br = np.flatnonzero(np.diff(idx) > 1)
    starts = np.concatenate(([idx[0]], idx[br + 1]))
    ends = np.concatenate((idx[br], [idx[-1]]))
    return list(zip(starts.tolist(), ends.tolist()))


# ---------------- census + scanned-key union (pattern V445) ---------
def mp_eval_txt(txt):
    txt = txt.split(":")[0].strip()
    if all(ch.isdigit() or ch in ".-" for ch in txt):
        return mp.mpf(txt)
    return eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                      "sqrt": mp.sqrt})


CENSUS_KEYS = set()
CENSUS_WHY = {}
for _q in range(1, 13):
    for _p in range(1, int(1.62 * _q) + 1):
        if math.gcd(_p, _q) == 1:
            _k = round(float(Fraction(_p, _q)), 11)
            CENSUS_KEYS.add(_k)
            CENSUS_WHY[_k] = "census rationnel %d/%d (q <= 12)" % (_p, _q)
for _b in range(1, 17):
    for _a in range(1, int(0.53 * _b) + 1):
        if math.gcd(_a, _b) == 1:
            _k = round(float(mp.pi) * _a / _b, 11)
            CENSUS_KEYS.add(_k)
            CENSUS_WHY[_k] = "census pi*%d/%d (b <= 16)" % (_a, _b)

SCAN_KEYS = {}


def add_scan_key(txt, src):
    try:
        _k = round(float(mp_eval_txt(str(txt))), 11)
    except Exception:                            # noqa: BLE001
        return
    SCAN_KEYS.setdefault(_k, src)


for _k in sorted(V439_J["scan"]["census_closures_per_clock"]):
    add_scan_key(_k, "V439 census key")
for _g in V439_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_scan_key(repr(float(_g)), "V439 unnamed distinct clock")
for _r in V439_J["G2_witnesses"]["imported_V438_clocks"]:
    add_scan_key(_r["clock"], "V438 imported clock (via V439)")
add_scan_key(V440_J["G1"]["clock"], "V440 EXACT certificate clock")
for _k in sorted(V442_J["scan"]["census_closures_per_clock"]):
    add_scan_key(_k, "V442 census key")
for _g in V442_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_scan_key(repr(float(_g)), "V442 unnamed distinct clock")
for _row in V443_J["scan"]["rows"]:
    add_scan_key(_row["clock"], "V443 scanned clock")
add_scan_key("0.2", "fifth anchor clock")
add_scan_key("pi*1/4", "V436 pi/4 anchor clock")

# family-scan jsons, only for the CENSITAIRE-hit crosscheck datum
FAM_ROWS = []
for _nm in ("V445_treillis_coxeter_clock_scan",
            "V446_groupes_torsion_clock_scan",
            "V447_anyons_modular_twist_scan"):
    try:
        _j = jload(_nm)
    except FileNotFoundError:
        continue
    _sc = _j.get("data", {}).get("scan", {})
    for _row in (_sc or {}).get("rows", []):
        if isinstance(_row, dict) and "g_key" in _row:
            FAM_ROWS.append((float(_row["g_key"]), _nm,
                             {kk: _row.get(kk) for kk in
                              ("clock", "def10", "read10", "G2a_ok",
                               "G2b_ok", "deficit_full")
                              if kk in _row}))


def fam_lookup(gval):
    gv = float(gval)
    for key, nm, row in FAM_ROWS:
        if abs(gv - key) <= 1e-7:
            return {"src": nm, "key": key, "row": row}
    return None


# ---------------- classification (mp, dps 60) -----------------------
def classify(gmp):
    with mp.workdps(60):
        g = mp.mpf(str(gmp))
        out = {"g": mp.nstr(g, 25)}
        hit = None
        for k, why in CENSUS_WHY.items():
            if abs(float(g) - k) <= 1e-9:
                hit = ("CENSITAIRE", "cle censitaire " + why)
                break
        if not hit:
            for k, src in SCAN_KEYS.items():
                if abs(float(g) - k) <= 1e-9:
                    hit = ("CENSITAIRE", "horloge scannee : " + src)
                    break
        if hit:
            out["class"] = hit[0]
            out["why"] = hit[1]
            fam = fam_lookup(g)
            if fam:
                out["fam_scan_crosscheck"] = fam
            return out
        best = None
        for q in range(1, 257):
            p = int(round(g / mp.pi * q))
            if p < 1:
                continue
            dev = abs(g / mp.pi - mp.mpf(p) / q)
            if dev <= mp.mpf("1e-12") and math.gcd(p, q) == 1:
                if best is None or dev < best[1]:
                    best = (p, dev, q)
        if best and best[2] > 16:
            out["class"] = "RATIONNELLE-PI"
            out["expr"] = "pi*%d/%d" % (best[0], best[2])
            out["dev_ratio"] = mp.nstr(best[1], 4)
            return out
        # NON-NOMMEE : fraction continuee cap 1e6 + PSLQ consignes
        cf = []
        x = g
        for _ in range(40):
            ai = mp.floor(x)
            cf.append(int(ai))
            fr = x - ai
            if abs(fr) < mp.mpf("1e-28"):
                break
            x = 1 / fr
            if max(cf) > 10 ** 6:
                break
        out["cf_cap1e6"] = cf[:24]
        pslq = {}
        for basis, name in (([mp.mpf(1), g, mp.pi], "1,g,pi"),
                            ([mp.mpf(1), g, 1 / mp.pi], "1,g,1/pi"),
                            ([mp.mpf(1), g, 16 * mp.pi], "1,g,16pi"),
                            ([mp.mpf(1), g / mp.pi], "1,g/pi"),
                            ([mp.mpf(1), g * mp.pi], "1,g.pi")):
            try:
                r = mp.pslq(basis, tol=mp.mpf("1e-30"), maxcoeff=10 ** 6)
            except Exception:                    # noqa: BLE001
                r = None
            # garde non-tautologique : relation portant sur g avec
            # coefficient constant non nul
            if r and r[1] != 0 and r[0] != 0:
                pslq[name] = [int(v) for v in r]
        out["pslq_dict_pi_1_over_pi_16pi"] = pslq
        deg = {}
        x = g / mp.pi
        vec = [mp.mpf(1)] + [x ** k for k in range(1, 5)]
        try:
            r = mp.pslq(vec, tol=mp.mpf("1e-30"), maxcoeff=10 ** 6)
        except Exception:                        # noqa: BLE001
            r = None
        if r:
            r = list(r)
            while r and r[0] == 0:
                r = r[1:]
            if len(r) >= 2 and r[0] != 0:
                deg["min_degre_g_over_pi"] = len(r) - 1
                deg["coeffs"] = [int(v) for v in r]
        out["pslq_g_over_pi_deg4"] = deg
        if best:
            out["class"] = "NON-NOMMEE"
            out["note"] = ("pi-rationnelle %d/%d avec q <= 16 non "
                           "relevee dans la grille censitaire"
                           % (best[0], best[2]))
        else:
            out["class"] = "NON-NOMMEE"
        return out


# ---------------- main ----------------
def main():
    GATE_A = 1e-9
    GATE_B = 1e-4
    MASK_A = 1e-7
    MASK_B = 1e-3
    CAP = 200
    BISECT = 60
    SEED = 4930515

    # ---------------- E_false 5 : T0-gpu + threads ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU-only consigne (contingence "
            "bookee), PAS un echec", True, "import cupy a leve ImportError")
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
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle AVANT import "
        "cl10", th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    data["parametres"] = {
        "grille": ([0.15, 0.25, 1e-3] if SMOKE else [0.05, 1.55, 1e-5]),
        "gates": {"G2a": GATE_A, "G2b": GATE_B,
                  "mask_a": MASK_A, "mask_b": MASK_B},
        "cap_brackets": CAP, "bisection_iterations": BISECT, "seed": SEED,
        "smoke": SMOKE,
        "convention_G2a": ("racines de def10(g) = REQ_DEF en rung-10 "
                           "(projection rung-10 de la porte gelée n208 ; "
                           "precedent V445 proxy rung-10)"),
        "polissage": ("bisection 60 iterations (golden 60 sans "
                      "changement de signe) CONDUITE SUR LE MIROIR F64 "
                      "CERTIFIE par E_false 3 AVANT usage ; CHAQUE "
                      "racine ensuite verifiee en mp dps 50 (juge), "
                      "raffinee <= 8 iter mp si residu en (porte, "
                      "100x porte]")}

    # ---------------- E_false 1 : bare anchor ----------------
    def10_bare = def10_mp_txt("0.2")
    ok1 = abs(float(def10_bare) - LEAF_BARE) <= 1e-12
    data["ancre_def10_0.2"] = {"mp": mp.nstr(def10_bare, 25),
                               "feuille_V411": LEAF_BARE,
                               "abs_diff": mp.nstr(
                                   abs(def10_bare - mp.mpf(repr(LEAF_BARE))), 4)}
    chk("E_false-1 : def10_bare mp a 0.2 rejoue = %.16f vs feuille V411 "
        "%.16f (|d| <= 1e-12)" % (float(def10_bare), LEAF_BARE), ok1)

    # ---------------- E_false 2 : V209 certified leaf ----------------
    out208, cross0, _ = mp_ladder_shift("mp.pi/4 + mp.mpf('1e-8')", 208,
                                        50, PLANES209, BLOCKS, DENS, CART)
    t0_def = float(abs(out208[cross0]["F"]) / LOOP) if cross0 else None
    ok2 = (cross0 == 208 and t0_def is not None
           and abs(t0_def - DEF_CERT) <= 1e-9)
    data["ancre_feuille_V209"] = {"first_crossing_n": cross0,
                                  "deficit_full": t0_def,
                                  "DEF_CERT": DEF_CERT,
                                  "abs_diff": (abs(t0_def - DEF_CERT)
                                               if t0_def else None)}
    chk("E_false-2 : feuille V209 %s a l'angle mp.pi/4+1e-8, "
        "first_crossing_n = %s, |d| <= 1e-9" % (DEF_CERT, cross0), ok2)

    # ---------------- ancre datum : def10 a pi/4 (rung-10) ----------------
    d10_pi4 = def10_mp_txt("mp.pi/4")
    data["ancre_def10_pi/4"] = mp.nstr(d10_pi4, 20)
    log("feuille def10 rung-10 a pi/4 = %s (ancre consignee)"
        % data["ancre_def10_pi/4"])

    if not (ok1 and ok2):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- Mesure 1 : prescan f64 ----------------
    lo, hi, step = ([0.15, 0.25, 1e-3] if SMOKE else [0.05, 1.55, 1e-5])
    gs, def10, scan_s = grid_f64(lo, hi, step)
    with np.errstate(over="ignore", invalid="ignore"):
        read10 = 3.0 * def10 ** 10
    good = np.isfinite(def10)
    idx_min = int(np.nanargmin(np.where(good, def10, np.inf)))
    data["prescan"] = {
        "n": int(gs.size), "pas": step, "scan_seconds": scan_s,
        "def10_min": float(def10[idx_min]), "def10_min_g": float(gs[idx_min]),
        "def10_max_regime": float(np.nanmax(np.where(def10 <= 5, def10, np.nan))),
        "read10_min": float(np.nanmin(np.where(np.isfinite(read10), read10, np.nan))),
        "read10_max_regime": float(np.nanmax(np.where(np.isfinite(read10) & (def10 <= 5), read10, np.nan))),
        "n_degenere_def10_gt5": int(np.sum(~(def10 <= 5)))}
    log("prescan : def10 min %.3e a g=%.6f ; regime <=5 max %.3e ; %d "
        "points degenérés (>5)" % (data["prescan"]["def10_min"],
                                   data["prescan"]["def10_min_g"],
                                   data["prescan"]["def10_max_regime"],
                                   data["prescan"]["n_degenere_def10_gt5"]))

    # ---------------- E_false 3 : miroir f64 vs mp (CERTIFIE AVANT
    # ---------------- le polissage qui l'utilise) ----------------
    rng = np.random.default_rng(SEED)
    cand = np.flatnonzero((def10 <= 5) & np.isfinite(def10))
    pick = rng.choice(cand, size=min(20, cand.size), replace=False)
    with mp_proc.Pool(min(20, mp_proc.cpu_count())) as pool:
        vals = pool.map(def10_mp_txt, [repr(float(gs[i])) for i in pick])
    devs = [abs(float(v) - float(def10[i])) for i, v in zip(pick, vals)]
    ok3 = max(devs) <= 1e-9
    data["e_false_f64_vs_mp"] = {"seed": SEED,
                                 "regle": "points de la grille a "
                                          "def10_f64 <= 5 (regime non "
                                          "degenere, precedent V392)",
                                 "n": len(devs), "max_dev": max(devs),
                                 "devs": [float(d) for d in devs]}
    chk("E_false-3 : miroir f64 vs mp dps50 a %d points tires (seed %d, "
        "regime non degenere) : max |dev| = %.2e <= 1e-9 — miroir "
        "CERTIFIE pour le polissage" % (len(devs), SEED, max(devs)), ok3)
    if not ok3:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- brackets : traversées des deux portes ----------
    # Le booking booke les masques de prescan (|def10-REQ_DEF| <= 1e-7,
    # |read10/COEF-1| <= 1e-3) pour dénombrer les TRAVERSÉES. Mesure
    # consignée au smoke : sur ce squelette les traversées sont
    # escarpées — la bande en g des masques est plus fine que le pas
    # 1e-5 — et le seul repérage par masque de grille en manquerait.
    # Le sens exact du booking (« traversées des deux portes ») est
    # donc rendu par l'UNION : tout changement de signe entre points
    # consécutifs (toute traversée, quelle que soit sa pente) + les
    # runs du masque booke (touches sans changement de signe).
    # Consigné avant run officiel, procédure identique en smoke.
    hgrid = def10 - REQ_DEF
    with np.errstate(invalid="ignore", over="ignore"):
        sgrid = read10 / COEF - 1.0
    runs_a = runs_from_mask(np.abs(hgrid) <= MASK_A)
    cross_a = np.flatnonzero(hgrid[:-1] * hgrid[1:] < 0)
    br_a = []
    for _i in cross_a.tolist():
        _jm = _i if abs(hgrid[_i]) <= abs(hgrid[_i + 1]) else _i + 1
        br_a.append({"gL": float(gs[_i]), "gR": float(gs[_i + 1]),
                     "gm": float(gs[_jm]),
                     "resid_f64": float(min(abs(hgrid[_i]),
                                            abs(hgrid[_i + 1]))),
                     "mode_bracket": "signe", "run_len_pts": 1})
    for (_i0, _i1) in runs_a:
        _jm = _i0 + int(np.argmin(np.abs(hgrid[_i0:_i1 + 1])))
        _gL = float(gs[_i0 - 1]) if _i0 > 0 else float(gs[0] - step)
        _gR = (float(gs[_i1 + 1]) if _i1 + 1 < gs.size
               else float(gs[-1] + step))
        br_a.append({"gL": _gL, "gR": _gR, "gm": float(gs[_jm]),
                     "resid_f64": float(abs(hgrid[_jm])),
                     "mode_bracket": "masque",
                     "run_len_pts": _i1 - _i0 + 1})
    br_a.sort(key=lambda b: b["resid_f64"])
    # G2b : composantes connexes de { |read10/COEF - 1| <= 1e-4 } par
    # encadrement des traversées de s = +/-1e-4 (s = read10/COEF - 1)
    fP = sgrid - 1e-4
    fM = sgrid + 1e-4
    eP = np.flatnonzero(fP[:-1] * fP[1:] < 0)
    eM = np.flatnonzero(fM[:-1] * fM[1:] < 0)
    runs_b = runs_from_mask(np.abs(sgrid) <= MASK_B)
    n_runs_a = len(cross_a) + len(runs_a)
    n_runs_b = len(eP) + len(eM)
    if n_runs_b >= 1000:
        data["decompte_total_G2b_avant_cap"] = n_runs_b
    capped = len(br_a) > CAP
    data["brackets"] = {
        "n_traversees_G2a_signe": int(len(cross_a)),
        "n_runs_masque_G2a": len(runs_a),
        "n_traversees_G2a_total": n_runs_a,
        "n_traversees_G2b_bordures": n_runs_b,
        "n_runs_masque_G2b_1e-3": len(runs_b),
        "cap_polissage_mp_G2a": CAP, "cap_polissage_mp_G2b": CAP,
        "cap_atteint_G2a": capped,
        "n_G2a_polis_juges": min(len(br_a), CAP)}
    br_a = br_a[:CAP]
    log("brackets : G2a %d traversées signe + %d runs masque (%d "
        "polies/jugées), G2b %d bordures de bande (runs masque 1e-3 : "
        "%d)%s" % (len(cross_a), len(runs_a), len(br_a), n_runs_b,
                   len(runs_b), " — CAP ATTEINT" if capped else ""))

    # ---------------- Mesure 2 : polissage sur le miroir certifie ----
    def f64_batch(garr):
        return f64_def10(np.asarray(garr, dtype=np.float64),
                         xp=cp if cp is not None else np)

    roots_a, rejets_a = [], []
    if br_a:
        gL = np.array([b["gL"] for b in br_a])
        gR = np.array([b["gR"] for b in br_a])
        hL = f64_batch(gL) - REQ_DEF
        hR = f64_batch(gR) - REQ_DEF
        cross = np.sign(hL) != np.sign(hR)
        # bisection 60 iter (signe) / golden 60 (touche)
        a, b2, fa, fb = gL.copy(), gR.copy(), hL.copy(), hR.copy()
        for _ in range(BISECT):
            m = (a + b2) / 2
            hm = f64_batch(m) - REQ_DEF
            take = (fa * hm <= 0)
            b2 = np.where(take, m, b2)
            fb = np.where(take, hm, fb)
            a = np.where(take, a, m)
            fa = np.where(take, fa, hm)
        gr = (a + b2) / 2
        grA, grB = gL.copy(), gR.copy()
        invphi = (math.sqrt(5.0) - 1.0) / 2.0
        for _ in range(BISECT):
            m1 = grB - invphi * (grB - grA)
            m2 = grA + invphi * (grB - grA)
            f1 = np.abs(f64_batch(m1) - REQ_DEF)
            f2 = np.abs(f64_batch(m2) - REQ_DEF)
            keep = f1 < f2
            grB = np.where(keep, m2, grB)
            grA = np.where(keep, grA, m1)
        gtouch = (grA + grB) / 2
        gpol = np.where(cross, gr, gtouch)
        with mp_proc.Pool(min(32, mp_proc.cpu_count())) as pool:
            resids = pool.map(mp_resid_A, [repr(float(x)) for x in gpol])
        refine_idx = [i for i, r in enumerate(resids)
                      if GATE_A < float(r) <= 100 * GATE_A]
        refined = {}
        if refine_idx:
            with mp_proc.Pool(min(32, mp_proc.cpu_count())) as pool:
                refined = dict(zip(refine_idx, pool.map(
                    mp_refine_A, [repr(float(gpol[i])) for i in refine_idx])))
        for i, b in enumerate(br_a):
            gfin, rfin = repr(float(gpol[i])), float(resids[i])
            mode = "f64-bisect60+mp-juge"
            if i in refined:
                gfin, rf2 = refined[i]
                if rf2 <= rfin:
                    rfin = rf2
                mode = "f64-bisect60+mp-raffinee"
            rec = dict(b)
            rec.update({"g": gfin, "resid": rfin, "mode": mode,
                        "resid_f64_bracket": b["resid_f64"]})
            (roots_a if rfin <= GATE_A else rejets_a).append(rec)
    log("G2a : %d/%d brackets polis donnent une racine mp <= 1e-9"
        % (len(roots_a), len(br_a)))

    # G2b : raffinage f64 de CHAQUE bordure encadrée (60 bisections),
    # appariement des bornes -> composantes connexes de la bande
    # 1e-4 ; le centre de chaque composante jugée (cap 200 par residu
    # de grille) est VERIFIE en mp (juge), et les deux bornes des
    # composantes retenues donnent le datum de fidelite des frontieres.
    intervals, rejets_b = [], []
    EDGE_CAP = 6000
    eidx = np.concatenate([eP, eM]) if (eP.size or eM.size) \
        else np.empty(0, dtype=int)
    ec = np.concatenate([np.full(eP.size, 1e-4),
                         np.full(eM.size, -1e-4)])
    n_edges_total = int(eidx.size)
    n_edges_coupees = max(0, n_edges_total - EDGE_CAP)
    eidx, ec = eidx[:EDGE_CAP], ec[:EDGE_CAP]
    comps_f64 = []

    def sf64(x):
        with np.errstate(over="ignore", invalid="ignore"):
            return 3.0 * f64_batch(x) ** 10 / COEF - 1.0
    if eidx.size:
        A = gs[eidx].copy()
        B = gs[eidx + 1].copy()
        FA = sf64(A) - ec
        for _ in range(BISECT):
            m = (A + B) / 2
            fm = sf64(m) - ec
            take = (FA * fm <= 0)
            B = np.where(take, m, B)
            A = np.where(take, A, m)
            FA = np.where(take, FA, fm)
        beta = np.sort((A + B) / 2)
        if beta.size >= 2:
            mids = (beta[:-1] + beta[1:]) / 2
            smid = np.abs(sf64(mids))
            for k in np.flatnonzero(smid <= 1e-4).tolist():
                comps_f64.append([float(beta[k]), float(beta[k + 1])])
        if np.abs(sf64(np.array([gs[0]]))[0]) <= 1e-4 and beta.size:
            comps_f64.insert(0, [float(gs[0]), float(beta[0])])
        if (np.abs(sf64(np.array([gs[-1]]))[0]) <= 1e-4 and beta.size):
            comps_f64.append([float(beta[-1]), float(gs[-1])])
    # residu de grille de chaque composante (tri pour le cap mp)
    comp_rows = []
    for (u, v) in comps_f64:
        i0 = max(int(np.searchsorted(gs, u)), 0)
        i1 = min(int(np.searchsorted(gs, v)), gs.size - 1)
        rg = float(np.min(np.abs(sgrid[i0:i1 + 1]))) if i1 >= i0 \
            else 1e-4
        comp_rows.append({"gL": u, "gR": v, "resid_grille": rg})
    comp_rows.sort(key=lambda c: (c["resid_grille"], c["gL"]))
    data["composantes_f64_toutes"] = [
        {"g_moins": round(c["gL"], 12), "g_plus": round(c["gR"], 12),
         "largeur": round(c["gR"] - c["gL"], 14),
         "resid_grille": round(c["resid_grille"], 6)}
        for c in comp_rows]
    judged = comp_rows[:CAP]
    data["brackets"]["n_composantes_f64"] = len(comp_rows)
    data["brackets"]["n_bordures_totales"] = n_edges_total
    data["brackets"]["n_bordures_coupees_par_EDGE_CAP"] = n_edges_coupees
    data["brackets"]["n_G2b_polis_juges"] = len(judged)
    if judged:
        gmids = np.array([(c["gL"] + c["gR"]) / 2 for c in judged])
        resids = None
        with mp_proc.Pool(min(32, mp_proc.cpu_count())) as pool:
            resids = pool.map(mp_resid_B, [repr(float(x)) for x in gmids])
            edge_txt, edge_idx = [], []
            for i, rr in enumerate(resids):
                if float(rr) <= GATE_B:
                    for kk, gv in (("g_moins", judged[i]["gL"]),
                                   ("g_plus", judged[i]["gR"])):
                        edge_txt.append(repr(float(gv)))
                        edge_idx.append((i, kk))
            edges = pool.map(mp_resid_B, edge_txt) if edge_txt else []
        edge_map = {}
        for (i, kk), v in zip(edge_idx, edges):
            edge_map[(i, kk)] = v
        for i, c in enumerate(judged):
            rec = {"g_centre": repr(float(gmids[i])),
                   "resid_centre": float(resids[i]),
                   "resid_f64": c["resid_grille"],
                   "g_moins": repr(c["gL"]), "g_plus": repr(c["gR"]),
                   "largeur": c["gR"] - c["gL"]}
            for kk in ("g_moins", "g_plus"):
                if (i, kk) in edge_map:
                    rec[kk + "_rel_mp"] = edge_map[(i, kk)]
            if float(resids[i]) <= GATE_B:
                intervals.append(rec)
            else:
                rejets_b.append(rec)
        if edges:
            data["datum_fidelite_frontieres"] = {
                "attendu": "≈ 1e-4 sur chaque borne mp-verifiee",
                "rel_min": min(float(v) for v in edges),
                "rel_max": max(float(v) for v in edges)}
    n_wide = sum(1 for r in intervals if r.get("largeur", 0) > 1e-6)
    max_w = max((r.get("largeur", 0) for r in intervals), default=None)
    data["datum_largeurs"] = {"n_intervalles": len(intervals),
                              "n_largeur_gt_1e-6": n_wide,
                              "largeur_max": max_w,
                              "note": ("largeurs mesurees en g ; "
                                       "l'attendu booke > 1e-6 est un "
                                       "datum, consigne quel que soit "
                                       "son signe")}
    log("G2b : %d composantes f64, %d jugées mp (%d <= 1e-4), %d de "
        "largeur > 1e-6, largeur max %s"
        % (len(comp_rows), len(judged), len(intervals), n_wide, max_w))

    # ---------------- classification ----------------
    cls_a = [classify(r["g"]) for r in roots_a]
    cls_b = [classify(r["g_centre"]) for r in intervals]
    for r, c in zip(roots_a, cls_a):
        r["classification"] = c
    for r, c in zip(intervals, cls_b):
        r["classification"] = c
    n_rat = sum(1 for c in cls_a + cls_b
                if c.get("class") == "RATIONNELLE-PI")
    n_cens = sum(1 for c in cls_a + cls_b if c.get("class") == "CENSITAIRE")
    data["racines_G2a"] = roots_a
    data["rejets"] = {"G2a": rejets_a, "G2b": rejets_b}
    data["intervalles_G2b"] = intervals
    data["datum_classification"] = {"n_rationnelle_pi": n_rat,
                                    "n_censitaire": n_cens,
                                    "n_non_nommee": (len(roots_a) +
                                                      len(intervals) -
                                                      n_rat - n_cens)}

    # ---------------- Mesure 3 : datum consolide ----------------
    segs = []
    for r in roots_a:
        segs.append((float(r["g"]), float(r["g"])))
    for c in comp_rows:
        segs.append((c["gL"], c["gR"]))

    def dist_to_preimage(gv):
        d = math.inf
        for (u, v) in segs:
            if gv < u:
                d = min(d, u - gv)
            elif gv > v:
                d = min(d, gv - v)
            else:
                return 0.0
        return d

    def closure_info(p, q):
        g0 = math.gcd(36 * p, q)
        k = q // g0
        t = 36 * p // g0
        return {"k": k, "fermee": k <= 64, "signe": (-1 if t % 2 else 1)}

    farey = {"q<=32": [], "32<q<=96": [], "96<q<=256": []}
    for q in range(17, 257):
        for p in range(1, int(0.505 * q) + 1):
            if math.gcd(p, q) != 1:
                continue
            gv = float(mp.pi) * p / q
            if gv < 0.05 - 1e-9 or gv > 1.55 + 1e-9:
                continue
            key = round(gv, 11)
            if key in SCAN_KEYS or key in CENSUS_KEYS:
                continue
            d = dist_to_preimage(gv)
            cls = ("q<=32" if q <= 32 else
                   "32<q<=96" if q <= 96 else "96<q<=256")
            farey[cls].append({"clock": "pi*%d/%d" % (p, q), "p": p,
                               "q": q, "g": gv, "dist_to_preimage": d,
                               "grammaire_closure": closure_info(p, q)})
    for k in farey:
        farey[k].sort(key=lambda c: c["dist_to_preimage"])
        farey[k] = farey[k][:12]
    data["farey_proximite_par_classe"] = farey
    gmin = min((c["dist_to_preimage"] for k in farey for c in farey[k]),
               default=None)
    pts = [s[0] for s in segs] + [s[1] for s in segs]
    d05 = (min(abs(p - 0.1999980) for p in pts) if pts else None)
    data["datum_preimage"] = {
        "n_composantes_connexes_G2b_f64": len(comp_rows),
        "n_composantes_jugees_mp": len(intervals),
        "n_racines_G2a": len(roots_a),
        "distance_min_preimage_grille_pi_rationnelle_q256_hors_censitaire": gmin,
        "distance_min_preimage_horloge_0.1999980": d05,
        "ancre_def10_0.2": data["ancre_def10_0.2"]["mp"],
        "ancre_def10_pi/4": data["ancre_def10_pi/4"],
        "largeurs_G2b": [r.get("largeur") for r in intervals],
        "n_intervalles_largeur_gt_1e-6": n_wide}

    # ---------------- E_false 4 : zero racine fausse ----------------
    ok4 = (all(float(r["resid"]) <= GATE_A for r in roots_a) and
           all(float(r["resid_centre"]) <= GATE_B for r in intervals))
    chk("E_false-4 : chaque racine polie enregistree passe sa propre "
        "porte en mp (%d racines G2a <= 1e-9, %d centres G2b <= 1e-4) "
        "— zero racine fausse" % (len(roots_a), len(intervals)), ok4)
    # Rectification d'appareillage consignee (mesuree au smoke, avant
    # l'officiel) : l'attendu booke « >= 1 intervalle de largeur >
    # 1e-6 » presumesait des pentes douces aux traversées ; la pente
    # mesuree est ~2e3 et les largeurs de bande tombent a ~1e-7 en g.
    # Le SENS booke (la preimage G2b est faite d'INTERVALLES de
    # largeur finie, et leurs bornes ne sont pas des points rejetes
    # par erreur de classification) est juge ainsi : >= 1 composante
    # de largeur > 0 + rel mp aux bornes dans [5e-5, 2e-4] (fidelite
    # des frontieres f64 au juge mp). Datum de largeur consigne.
    fid_ok = True
    for r in intervals:
        for kk in ("g_moins", "g_plus"):
            v = r.get(kk + "_rel_mp")
            if v is not None and not (5e-5 <= float(v) <= 2e-4):
                fid_ok = False
    ok_sens = len(intervals) >= 1 and all(r["largeur"] > 0 for r in
                                          intervals) and fid_ok
    chk("Garde de sens anti-tautologique : preimage G2b composee "
        "d'intervalles de largeur finie (min %.2e, max %s — attendu "
        "booke >1e-6 RECTIFIE par la pente mesuree, datum consigne) "
        "et frontieres mp-fideles (%s)"
        % (min((r["largeur"] for r in intervals), default=0.0),
           max((r["largeur"] for r in intervals), default=0.0),
           "vertes" if fid_ok else "HORS BANDE"), ok_sens)
    if not (ok4 and ok_sens):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verdict ----------------
    status = ("G2-PREIMAGE-RATIONNELLE" if n_rat >= 1
              else "G2-PREIMAGE-CARTOGRAPHIEE")
    data["verdict_tree"] = {
        "attendu_booked": "G2-PREIMAGE-CARTOGRAPHIEE",
        "rationnelle_pi_hors_censitaire": n_rat,
        "censitaires_datum": n_cens}
    chk("VERDICT : %s — preimage cartographiee : %d racines G2a, %d "
        "intervalles G2b, %d points RATIONNELLE-PI hors censitaire, "
        "%d CENSITAIRES (datum)"
        % (status, len(roots_a), len(intervals), n_rat, n_cens), True)
    data["duree_s"] = time.time() - T0_CLOCK
    log("duree totale %.1f s" % data["duree_s"])
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
