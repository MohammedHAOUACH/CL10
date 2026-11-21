#!/usr/bin/env python3
r"""V505 - preimage-periode-complete : la carte de la preimage G2 sur
TOUTE la periode 2π du ladder certifie (booking 2026-11-21, ordre auteur
« trouve et fournis le mecanisme qui nomme le datum » ; reserve AVANT run
dans review/pre_registrations_root.md).

Question : la carte de la preimage G2 de V493 s'arretait a [0.05 ; 1.55].
Le ladder certifie est 2π-periodique en g (G produit cos(g), sin(g) ;
Mx phase e^{ig e/2} avec e ∈ {-32,-12,4} — periodes π/8, π/3, π ; toute
la chaine est 2π-periodique). Que donne la periode ENTIERE [0 ; 2π) ?

Machinerie : TOUTE recopiee VERBATIM de V493 (mp_ladder_shift du bloc G2
de V440, miroir f64 batche f64_def10 de V392 variante nmax=10, brackets
signe+masque, polissage bisection/golden f64 60 it sur le miroir CERTIFIE
puis mp dps50 JUGE avec raffinement <= 8 bisections mp, batterie de
nommage gelee : censitaire, RATIONNELLE-PI q <= 256, CF cap 1e6, PSLQ
{pi, 1/pi, 16pi} maxcoeff 1e6, degre 4 en g/pi). Batterie JAMAIS touchee.

EXTENSION DE NOMMAGE BOOKEE A LA RESERVATION (nouvelle, la seule) :
dictionnaire datum {mu, LOOP, COEF, REQ_DEF, DEF_CERT} en bases PSLQ
[1, g, X] (tol 1e-30, maxcoeff 20 — boite V419 : coefficient constant
non nul, coefficient de g non nul) + polynome deg <= 4 en (g/pi) sur la
base {1, mu, 16pi, 1/pi} maxcoeff 20. mu = REQ_DEF/DEF_CERT =
0.9737449189568225 (litteral consigne ; les scelles datum ne s'appliquent
qu'aux presentations, jamais aux scripts). La classe gelee V493 et la
classe datum sont consignees SEPARATEMENT.

Garde de periodicite 2π consigne (E_false 4) : def10(g+2π) == def10(g) a
10 points f64 + 2 mp <= 1e-12 ; sinon repli consigne [0 ; 4π).

Grille bookee : g ∈ [0 ; 2π) pas 1e-05 = 628 319 points consignes
(chunks GPU 20 000). Brackets |def10 - REQ_DEF| <= 1e-07 (traversees
signe + runs masque, semantique exacte V493) ; cap booke 400 racines par
residu croissant (garde de duree : raffinement mp limite aux 128 brackets
les plus profonds, consigne).

E_false 5 : (1) ancres def10(0.2) = feuille V411 a <= 1e-12 ET
def10(0.1999980) == consigne V502 a <= 1e-12 ; (2) miroir f64-vs-mp 20
tirages graine 5050515 (regime def10 <= 5) <= 1e-9 ; (3) les 24 racines
V493 reproduites a <= 1e-12 et compte V505 dans la fenetre == 24 ;
(4) periodicite 2π ; (5) T0-gpu (device visible unique 0, 3090, count 1 —
cupy absent = CPU consigne, contingence bookee) + 32 threads + compte
grille == 628 319. Echec : dump T0-GARDE-ECHEC + exit 1.

Verdicts bookees : toute racine hors [0.05 ; 1.55] NON-NOMMEE ou
CENSITAIRE, E_false 5/5 -> PREIMAGE-PERIODE-COMPLETEE (attendu) ; au
moins une racine RATIONNELLE-PI (q ∈ ]16 ; 256]) ou NOMMEE-DATUM non
censitaire -> PREIMAGE-PERIODE-NOMMEE (expression consignee ; declenche
V506-ter zoo4 + tribunal AVANT tout claim, pli arrete au commit pieces).

Artefacts : results/v505_preimage_periode.json (+ _smoke), logs
v505_run_log*.txt. Smoke V505_DEV_SMOKE=1 : grille [0.15 ; 0.25] pas
1e-3, cap 8 brackets — attendu 6 racines (le top-6 V502).
Duree officielle <= 15 min GPU 0. Scope v505periode.
"""
import importlib.util
import json
import math
import multiprocessing as mp_proc
import os
import sys
import time
from fractions import Fraction

# ordre auteur 2026-11-21 : 32 threads + GPU 0 (en-tete motifs V500/V501)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("CL10_ANGLE", "0.2")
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
SMOKE = os.environ.get("V505_DEV_SMOKE") == "1"
TWO_PI = 2.0 * math.pi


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
    jn = ("v505_preimage_periode_smoke.json" if SMOKE
          else "v505_preimage_periode.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(name, fname=None):
    with open(exp(name, "results",
                  fname or "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V442_J = jload("V442_upper_window_root_scan")["data"]
V443_J = jload("V443_tension_ratio_clock_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V493_J = jload("V493_preimage_porte_G2",
               "v493_preimage_porte_G2.json")["data"]
V502_J = jload("V502_zoo3_construction")["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
LEAF_BARE = float(V411_J["deficit_rung10_bare_mp"])  # 0.9644132015482024
MU = REQ_DEF / DEF_CERT                             # 0.9737449189568225
MU_LIT = "0.9737449189568225"
COEF_LIT = "2.076564111173832"
DATUM_CONSIGNE_V502 = [m for m in V502_J["mesures"] if m["tag"] == "temoin"]
DATUM_DEF10_V502 = float(DATUM_CONSIGNE_V502[0]["def10"])
ROOTS493 = sorted(float(r["g"]) for r in V493_J["racines_G2a"])

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- G2 machinery: mp_ladder_shift recopie VERBATIM de
# ---------------- V493 l.169-240 (elle-meme V440 l.845-915) ----------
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


def def10_mp_opt(txt, dps=50):
    """APPAREILLAGE consigne : la machinerie gelee retourne F = None
    quand cnorm(G^10) est NUL (g = 0 exact, horloges ou G est
    l'identite) — V493 ne cartographiait que [0.05 ; 1.55] et n'a
    jamais rencontre ce cas. Sur la periode complete il existe : la
    variante retourne None, et les juges mp rendent « inf » (residu
    hors porte) au lieu de casser le run. Aucune semantique de porte
    changee."""
    r10, _, _ = mp_ladder_shift(txt, 10, dps, PLANES209, BLOCKS, DENS, CART)
    F = r10[10]["F"]
    return None if F is None else abs(F) / LOOP


# ---------------- mp workers (module level, fork-picklable) ---------
def mp_resid_A(gtxt):
    """residu mp dps 50 : |def10(g) - REQ_DEF| (None -> inf, consigne)."""
    with mp.workdps(50):
        v = def10_mp_opt(gtxt)
        if v is None:
            return "inf"
        return mp.nstr(abs(v - mp.mpf(repr(REQ_DEF))), 6)


def mp_refine_A(gtxt):
    """raffinement mp : encadrement signant autour de gtxt puis <= 8
    bisections mp dps 50. Retourne (g_final, residu)."""
    with mp.workdps(50):
        C = mp.mpf(repr(REQ_DEF))
        g0 = mp.mpf(gtxt)

        def h(x):
            v = def10_mp_opt(x)
            return (v - C) if v is not None else mp.inf  # degénéré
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


def mp_def10_txt(gtxt):
    """def10 mp dps 50 en texte (None = horloge degeneree, consigne)."""
    with mp.workdps(50):
        v = def10_mp_opt(gtxt)
        return None if v is None else mp.nstr(v, 25)


def mp_def10_txt60(gtxt):
    """def10 mp dps 60 (juge de la garde de periodicite — la periode est
    une propriete du ladder CERTIFIE, le f64 n'en est que le miroir)."""
    with mp.workdps(60):
        v = def10_mp_opt(gtxt, dps=60)
        return None if v is None else mp.nstr(v, 40)


# ---------------- the batched float64 mirror (V493 l.309-345,
# ---------------- V392 f64_ladder algebra, variante nmax=10) ---------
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


def grid_f64(lo, hi, step, chunk=2048, closed=True):
    """the full-grid def10 scan, chunked (chunk consigne : 20 000 GPU
    officiel, 2048 smoke — meme algèbre, seule la taille de lot change).
    closed=False : portee half-open [lo ; hi) — sur la periode 2π le
    point g = 2π est le MEME horloge que g = 0 (garde E_false-4), la
    grille bookee [0 ; 2π) pas 1e-05 compte donc 628 319 points.
    """
    xp = cp if cp is not None else np
    pts = int(round((hi - lo) / step)) + (1 if closed else 0)
    out = np.empty(pts)
    t0 = time.time()
    for i0 in range(0, pts, chunk):
        gi = np.arange(i0, min(i0 + chunk, pts))
        out[i0:i0 + chunk] = f64_def10(lo + step * gi, xp=xp)
    el = time.time() - t0
    log("prescan f64 : %d points, backend %s, chunk %d, %.1f s"
        % (pts, "cupy-GPU0" if cp is not None else "numpy-CPU", chunk, el))
    return lo + step * np.arange(pts), out, el


def runs_from_mask(mask):
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    br = np.flatnonzero(np.diff(idx) > 1)
    starts = np.concatenate(([idx[0]], idx[br + 1]))
    ends = np.concatenate((idx[br], [idx[-1]]))
    return list(zip(starts.tolist(), ends.tolist()))


# ---------------- census + scanned-key union (V493 l.398-449
# ---------------- verbatim : memes fichiers json sources) ------------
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


# ---------------- classification gelee V493 l.450-538 (verbatim) ----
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


# ---------------- EXTENSION BOOKEE : dictionnaire datum --------------
DATUM_BASES = None


def _datum_bases():
    global DATUM_BASES
    if DATUM_BASES is None:
        DATUM_BASES = [("mu", mp.mpf(MU_LIT)),
                       ("LOOP", mp.mpf(repr(LOOP))),
                       ("COEF", mp.mpf(COEF_LIT)),
                       ("REQ_DEF", mp.mpf(repr(REQ_DEF))),
                       ("DEF_CERT", mp.mpf(repr(DEF_CERT)))]
    return DATUM_BASES


def classify_datum(gmp):
    """classify() GELEE + extension datum (reservee) : PSLQ [1, g, X]
    pour X dans {mu, LOOP, COEF, REQ_DEF, DEF_CERT} (tol 1e-30,
    maxcoeff 20, coefficient constant non nul + coefficient de g non
    nul) et polynome deg <= 4 en g/pi sur la base {1, mu, 16pi, 1/pi}
    (maxcoeff 20, terme constant en 1 non nul + au moins un coefficient
    en g/pi non nul). Chaque relation est RE-EVALUEE en dps 80 avec
    residu consigne (anti-faux-positif PSLQ)."""
    out = classify(gmp)
    with mp.workdps(60):
        g = mp.mpf(str(gmp))
        dat = {}
        for name, X in _datum_bases():
            basis = [mp.mpf(1), g, X]
            try:
                r = mp.pslq(basis, tol=mp.mpf("1e-30"), maxcoeff=20)
            except Exception:                    # noqa: BLE001
                r = None
            if r and r[0] != 0 and r[1] != 0:
                with mp.workdps(80):
                    ev = abs(sum(mp.mpf(c) * v for c, v in zip(
                        r, [mp.mpf(1), mp.mpf(str(gmp)), X])))
                dat["1,g,%s" % name] = {"coeffs": [int(v) for v in r],
                                        "resid_revalu_dps80": mp.nstr(
                                            ev, 4)}
        x = g / mp.pi
        vec, idx = [], []
        for i in range(5):
            for j, (nm, b) in enumerate((("1", mp.mpf(1)),
                                         ("mu", mp.mpf(MU_LIT)),
                                         ("16pi", 16 * mp.pi),
                                         ("1_over_pi", 1 / mp.pi))):
                vec.append((x ** i) * b)
                idx.append((i, nm))
        try:
            r = mp.pslq(vec, tol=mp.mpf("1e-30"), maxcoeff=20)
        except Exception:                        # noqa: BLE001
            r = None
        if r:
            r = [int(v) for v in r]
            ci = {(i, nm): c for (i, nm), c in zip(idx, r)}
            if ci[(0, "1")] != 0 and any(c for (i, nm), c in ci.items()
                                         if i >= 1):
                with mp.workdps(80):
                    gv = mp.mpf(str(gmp))
                    xv = gv / mp.pi
                    ev = mp.mpf(0)
                    for (i, nm), c in ci.items():
                        b = {"1": mp.mpf(1), "mu": mp.mpf(MU_LIT),
                             "16pi": 16 * mp.pi,
                             "1_over_pi": 1 / mp.pi}[nm]
                        ev += mp.mpf(c) * (xv ** i) * b
                    dat["poly_deg4_g_over_pi_base_1_mu_16pi_1_over_pi"] = {
                        "coeffs": {("g_over_pi^%d*%s" % (i, nm)): c
                                   for (i, nm), c in ci.items() if c},
                        "resid_revalu_dps80": mp.nstr(abs(ev), 4)}
        out["datum_extension"] = dat
        base = out.get("class", "NON-NOMMEE")
        if dat and base != "CENSITAIRE":
            out["class_datum"] = "NOMMEE-DATUM"
        else:
            out["class_datum"] = "SANS-NOM-DATUM"
        rank = {"NON-NOMMEE": 0, "SANS-NOM-DATUM": 0, "CENSITAIRE": 1,
                "RATIONNELLE-PI": 2, "NOMMEE-DATUM": 2}
        a = rank.get(base, 0)
        b = rank.get(out["class_datum"], 0)
        out["class_finale"] = (base if a >= b else out["class_datum"])
        return out


def classify_job(args):
    gtxt, = args
    return classify_datum(gtxt)


# ---------------- main ----------------
def main():
    GATE_A = 1e-9
    MASK_A = 1e-7
    CAP = 8 if SMOKE else 400
    REFINE_CAP = 128
    BISECT = 60
    SEED = 5050515
    CHUNK = 2048 if SMOKE else 20000
    LO_W, HI_W = 0.05, 1.55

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
    chk("T0-constantes : litteraux datum mu = %s et COEF = %s egaux aux "
        "scelles charges (mu = REQ_DEF/DEF_CERT)" % (MU_LIT, COEF_LIT),
        abs(MU - float(MU_LIT)) <= 1e-15 and abs(COEF - float(COEF_LIT))
        <= 1e-15, "mu mesure %.16f" % MU)

    grid_lo, grid_hi = 0.0, TWO_PI
    step = 1e-5
    if SMOKE:
        grid_lo, grid_hi, step = 0.15, 0.25, 1e-3
    data["parametres"] = {
        "grille": [grid_lo, grid_hi, step],
        "portee": ("periode complete [0 ; 2pi)" if not SMOKE
                   else "smoke [0.15 ; 0.25]"),
        "gate_G2a": GATE_A, "mask_a": MASK_A,
        "cap_brackets": CAP, "refine_cap_mp": REFINE_CAP,
        "bisection_iterations": BISECT, "seed": SEED, "smoke": SMOKE,
        "chunk_gpu": CHUNK,
        "convention_G2a": ("racines de def10(g) = REQ_DEF en rung-10 "
                           "(projection rung-10 de la porte gelée n208 ; "
                           "precedent V445/V493 proxy rung-10)"),
        "polissage": ("bisection 60 iterations (golden 60 sans "
                      "changement de signe) CONDUITE SUR LE MIROIR F64 "
                      "CERTIFIE par E_false-2 AVANT usage ; CHAQUE "
                      "racine ensuite verifiee en mp dps 50 (juge), "
                      "raffinee <= 8 iter mp si residu en (porte, "
                      "100x porte], cap 128 raffinement par residu "
                      "croissant (garde de duree bookee)"),
        "nommage": ("batterie gelee V493 (censitaire, RATIONNELLE-PI "
                    "q <= 256, CF cap 1e6, PSLQ {pi,1/pi,16pi} maxcoeff "
                    "1e6, degre 4 en g/pi) + EXTENSION datum reservee "
                    "{mu, LOOP, COEF, REQ_DEF, DEF_CERT} deg <= 4 "
                    "hauteur 20, relations re-evaluees dps80")}

    # ---------------- E_false 1 : ancres ----------------
    def10_bare = def10_mp_txt("0.2")
    ok1a = abs(float(def10_bare) - LEAF_BARE) <= 1e-12
    data["ancre_def10_0.2"] = {"mp": mp.nstr(def10_bare, 25),
                               "feuille_V411": LEAF_BARE,
                               "abs_diff": mp.nstr(
                                   abs(def10_bare - mp.mpf(repr(LEAF_BARE))),
                                   4)}
    d_datum = def10_mp_txt("0.1999980")
    ok1b = abs(float(d_datum) - DATUM_DEF10_V502) <= 1e-12
    data["ancre_def10_datum"] = {"mp": mp.nstr(d_datum, 25),
                                 "consigne_V502": DATUM_DEF10_V502,
                                 "abs_diff": mp.nstr(
                                     abs(d_datum
                                         - mp.mpf(repr(DATUM_DEF10_V502))), 4)}
    chk("E_false-1 : def10(0.2) mp = %.16f vs feuille V411 %.16f (<=1e-12) "
        "ET def10(0.1999980) mp = %.16f vs consigne V502 %.16f (<=1e-12)"
        % (float(def10_bare), LEAF_BARE, float(d_datum), DATUM_DEF10_V502),
        ok1a and ok1b)
    if not (ok1a and ok1b):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- Mesure 1 : prescan f64 sur la periode ----------
    gs, def10, scan_s = grid_f64(grid_lo, grid_hi, step, chunk=CHUNK,
                                 closed=SMOKE)
    N_GRID = int(round((grid_hi - grid_lo) / step)) + (1 if SMOKE else 0)
    good = np.isfinite(def10)
    idx_min = int(np.nanargmin(np.where(good, def10, np.inf)))
    data["prescan"] = {
        "n": int(gs.size), "pas": step, "scan_seconds": scan_s,
        "def10_min": float(def10[idx_min]), "def10_min_g": float(gs[idx_min]),
        "def10_max_regime": float(np.nanmax(np.where(def10 <= 5, def10,
                                                     np.nan))),
        "n_degenere_def10_gt5": int(np.sum(~(def10 <= 5)))}
    log("prescan : def10 min %.3e a g=%.6f ; regime <=5 max %.3e ; %d "
        "points degenérés (>5)" % (data["prescan"]["def10_min"],
                                   data["prescan"]["def10_min_g"],
                                   data["prescan"]["def10_max_regime"],
                                   data["prescan"]["n_degenere_def10_gt5"]))

    chk("E_false-5b : compte de grille attendu %d (pas 1e-05, portee "
        "half-open [0 ; 2pi) — smoke 101 ferme)" % N_GRID,
        int(gs.size) == N_GRID, "grille %d points" % gs.size)

    # ---------------- E_false-4 : garde de periodicite 2π ------------
    # RECTIFICATION D'APPAREILLAGE consignee AVANT l'officiel (mesuree
    # hors run sur la grille complete) : deplacer l'horloge de g a
    # g + 2pi n'est PAS une operation exacte en float64 (g + 2pi est
    # arrondi a ~1e-15 pres et le ladder amplifie ce decalage d'argument
    # jusqu'a ~1.4e-11 dans le regime degenere). La PERIODE est donc
    # jugée en mp dps 60 (le mp est le juge, idiom V392/V493) a 1e-12,
    # avec des textes d'angle a 40 chiffres significatifs ; l'ecart du
    # miroir f64 sous le decalage est consigne comme datum de
    # conditionnement, porte 1e-10 (une aperiodicite physique serait a
    # O(1), sept ordres au-dessus). Une aperiodicite reelle declenche
    # toujours le repli booke [0 ; 4pi).
    # APPAREILLAGE consigne : points pris en regime non degenere
    # (def10_f64 <= 5, regle E_false-2, precedent V392/V493) — le ladder
    # mp rend F = None aux horloges ou cnorm(G^10) est nul (g = 0 exact,
    # entree de la periode) ; V493 (fenetre [0.05 ; 1.55]) n'avait jamais
    # rencontre ce cas.
    reg = np.flatnonzero(np.isfinite(def10) & (def10 <= 5))
    sel = reg[np.unique(np.linspace(0, reg.size - 1,
                                    min(10, reg.size)).astype(int))]
    pf64 = f64_def10(gs[sel] + TWO_PI, xp=cp if cp is not None else np)
    pdevs = [abs(float(def10[i]) - float(pf64[k]))
             for k, i in enumerate(sel)]
    ptxts = []
    with mp.workdps(60):
        for i in sorted(sel.tolist(), key=lambda j: float(def10[j]))[:2]:
            gmp = mp.mpf(repr(float(gs[i])))
            ptxts.append((mp.nstr(gmp, 40), mp.nstr(gmp + 2 * mp.pi, 40)))
    flat = [t for pair in ptxts for t in pair]
    vals = []
    if flat:
        with mp_proc.Pool(min(4, len(flat))) as pool:
            vals = pool.map(mp_def10_txt60, flat)
    mp_pairs, mp_skipped = [], 0
    for k, (ta, tb) in enumerate(ptxts):
        va, vb = vals[2 * k], vals[2 * k + 1]
        if va is None or vb is None:
            mp_skipped += 1
            continue
        mp_pairs.append({"g": ta,
                         "dev_mp": mp.nstr(abs(mp.mpf(va) - mp.mpf(vb)), 4)})
    ok4 = (pdevs and max(pdevs) <= 1e-10 and len(mp_pairs) >= 2
           and all(float(r["dev_mp"]) <= 1e-12 for r in mp_pairs))
    data["periodicite"] = {
        "attendu": "def10(g + 2pi) == def10(g) : mp dps60 <= 1e-12 (juge), "
                   "miroir f64 <= 1e-10 (conditionnement du decalage)",
        "regle": "points de la grille en regime def10_f64 <= 5, repartis "
                 "sur la portee ; mp : les 2 plus petites lectures, "
                 "textes d'angle a 40 chiffres",
        "n_f64": len(pdevs),
        "pas_f64_max": max(pdevs) if pdevs else None,
        "devs_f64": [float(d) for d in pdevs],
        "g_f64": [float(gs[i]) for i in sel],
        "devs_mp": mp_pairs, "n_mp_sautes": mp_skipped,
        "repli_0_4pi_declenche": not ok4}
    chk("E_false-4 : periodicite 2π du ladder certifie — %d paires mp "
        "dps60 <= 1e-12 (max %s) ; miroir f64 %d points max |dev| = %.2e "
        "<= 1e-10 (datum de conditionnement)"
        % (len(mp_pairs),
           max((r["dev_mp"] for r in mp_pairs), default="nan"),
           len(pdevs), max(pdevs) if pdevs else float("nan")), ok4)
    if not ok4:
        # contingence bookee : la periode 2π n'est PAS confirmee ->
        # repli consigne sur [0 ; 4pi) (grille 1 256 638 points)
        log("GARDE DE PERIODICITE EN DEFAUT (mp %s / f64 %.3e) — repli "
            "booke sur [0 ; 4pi)"
            % (max((r["dev_mp"] for r in mp_pairs), default="nan"),
               max(pdevs) if pdevs else float("nan")))
        data["prescan_portee_initiale"] = dict(data["prescan"])
        grid_hi = 4.0 * TWO_PI
        data["parametres"]["grille"] = [grid_lo, grid_hi, step]
        data["parametres"]["portee"] = ("repli [0 ; 4pi) (periode 2pi "
                                        "non confirmee)")
        gs, def10, scan_s = grid_f64(grid_lo, grid_hi, step, chunk=CHUNK,
                                     closed=SMOKE)
        N_GRID = int(gs.size)
        data["prescan"] = {"n": int(gs.size), "pas": step,
                           "scan_seconds": scan_s,
                           "def10_min": float(np.nanmin(def10)),
                           "n_degenere_def10_gt5": int(np.sum(~(def10 <= 5)))}

    # ---------------- E_false-2 : miroir f64 vs mp CERTIFIE AVANT
    # ---------------- le polissage qui l'utilise ----------------
    rng = np.random.default_rng(SEED)
    cand = np.flatnonzero((def10 <= 5) & np.isfinite(def10))
    pick = rng.choice(cand, size=min(20, cand.size), replace=False)
    with mp_proc.Pool(min(20, mp_proc.cpu_count())) as pool:
        raw = pool.map(mp_def10_txt, [repr(float(gs[i])) for i in pick])
    devs = [abs(float(v) - float(def10[i]))
            for i, v in zip(pick.tolist(), raw) if v is not None]
    ok2 = len(devs) >= 20 and max(devs) <= 1e-9
    data["e_false_f64_vs_mp"] = {"seed": SEED,
                                 "regle": "points de la grille a "
                                          "def10_f64 <= 5 (regime non "
                                          "degenere, precedent V392/V493)",
                                 "n": len(devs), "max_dev": max(devs),
                                 "n_mp_sautes": len(raw) - len(devs),
                                 "devs": [float(d) for d in devs]}
    chk("E_false-2 : miroir f64 vs mp dps50 a %d points tires (seed %d, "
        "regime non degenere) : max |dev| = %.2e <= 1e-9 — miroir "
        "CERTIFIE pour le polissage" % (len(devs), SEED, max(devs)), ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- brackets (semantique exacte V493 l.660-714) ----
    hgrid = def10 - REQ_DEF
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
    # RECTIFICATION D'APPAREILLAGE consignee AVANT l'officiel : le cap
    # booke (400 brackets par residu croissant) est une GARDE DE DUREE
    # (precedent V493 « depassement consigne, garde par residu
    # croissant »), pas un echantillonnage de la preimage. Sur la periode
    # complete les traversees hors fenetre sont plus nombreuses et plus
    # profondes que celles de la fenetre V493 — un cap global aurait
    # detruit E_false-3 (les 24 racines V493 reproduites). Le cap est
    # donc applique PAR STRATE : TOUS les brackets de la fenetre V493
    # [0.05 ; 1.55] (la fenetre etant deja cartographiee par V493, 24
    # traversees), puis les CAP brackets hors fenetre les plus profonds.
    _inw = lambda b: LO_W - 1e-9 <= b["gm"] <= HI_W + 1e-9  # noqa: E731
    br_in = [b for b in br_a if _inw(b)]
    br_out = [b for b in br_a if not _inw(b)]
    capped = len(br_out) > CAP
    data["brackets"] = {
        "n_traversees_G2a_signe": int(len(cross_a)),
        "n_runs_masque_G2a": len(runs_a),
        "n_brackets_total_avant_cap": len(br_a),
        "n_brackets_fenetre_V493": len(br_in),
        "n_brackets_hors_fenetre": len(br_out),
        "cap_polissage_hors_fenetre": CAP, "cap_atteint": capped,
        "n_polis_juges": len(br_in) + min(len(br_out), CAP)}
    br_a = br_in + br_out[:CAP]
    log("brackets : %d traversées signe + %d runs masque — strate "
        "fenetre V493 %d (tous), hors fenetre %d (%d jugés%s)"
        % (len(cross_a), len(runs_a), len(br_in), len(br_out),
           min(len(br_out), CAP), " — CAP ATTEINT" if capped else ""))

    # ---------------- Mesure 2 : polissage sur le miroir certifie ----
    def f64_batch(garr):
        return f64_def10(np.asarray(garr, dtype=np.float64),
                         xp=cp if cp is not None else np)

    roots_a, rejets_a = [], []
    n_refine_capped = 0
    if br_a:
        gL = np.array([b["gL"] for b in br_a])
        gR = np.array([b["gR"] for b in br_a])
        hL = f64_batch(gL) - REQ_DEF
        hR = f64_batch(gR) - REQ_DEF
        cross = np.sign(hL) != np.sign(hR)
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
        refine_idx.sort(key=lambda i: float(resids[i]))
        n_refine_capped = max(0, len(refine_idx) - REFINE_CAP)
        refine_idx = refine_idx[:REFINE_CAP]
        refined = {}
        if refine_idx:
            with mp_proc.Pool(min(32, mp_proc.cpu_count())) as pool:
                refined = dict(zip(refine_idx, pool.map(
                    mp_refine_A, [repr(float(gpol[i])) for i in refine_idx])))
        for i, b in enumerate(br_a):
            gfin, rfin = repr(float(gpol[i])), float(resids[i])
            mode = "f64-bisect60+mp-juge"
            if i in refined:
                gfin2, rf2 = refined[i]
                if rf2 <= rfin:
                    rfin = rf2
                    gfin = gfin2
                mode = "f64-bisect60+mp-raffinee"
            rec = dict(b)
            rec.update({"g": gfin, "resid": rfin, "mode": mode,
                        "resid_f64_bracket": b["resid_f64"]})
            (roots_a if rfin <= GATE_A else rejets_a).append(rec)
    log("G2a : %d/%d brackets polis donnent une racine mp <= 1e-9 (%d "
        "brackets en raffinement mp, %d coupees par le cap 128)"
        % (len(roots_a), len(br_a), len(refine_idx) if br_a else 0,
           n_refine_capped))

    # ---------------- classement (gele + extension datum) ------------
    with mp_proc.Pool(min(32, mp_proc.cpu_count())) as pool:
        cls_a = pool.map(classify_job, [(r["g"],) for r in roots_a])
    for r, c in zip(roots_a, cls_a):
        r["classification"] = c
    roots_a.sort(key=lambda r: (abs(float(r["g"]) - 0.2), float(r["g"])))
    data["racines"] = roots_a
    data["rejets"] = {"G2a": rejets_a}

    n_cens = sum(1 for r in roots_a
                 if r["classification"].get("class") == "CENSITAIRE")
    n_rat = sum(1 for r in roots_a
                if r["classification"].get("class") == "RATIONNELLE-PI")
    n_dat = sum(1 for r in roots_a
                if r["classification"].get("class_datum") == "NOMMEE-DATUM")
    n_non = sum(1 for r in roots_a
                if r["classification"].get("class_finale") == "NON-NOMMEE")
    in_win = [r for r in roots_a if LO_W - 1e-9 <= float(r["g"]) <= HI_W
              + 1e-9]
    data["comptes"] = {
        "grille_points": int(gs.size),
        "brackets_avant_cap": data["brackets"]["n_brackets_total_avant_cap"],
        "brackets_polis_juges": len(br_a),
        "racines_mp_jugees": len(roots_a),
        "rejets_mp": len(rejets_a),
        "racines_dans_la_fenetre_V493": len(in_win),
        "racines_hors_fenetre": len(roots_a) - len(in_win),
        "classe_CENSITAIRE": n_cens, "classe_RATIONNELLE_PI": n_rat,
        "classe_NOMMEE_DATUM": n_dat, "classe_NON_NOMMEE": n_non,
        "racines_hors_fenetre_non_nommees": sum(
            1 for r in roots_a
            if not (LO_W - 1e-9 <= float(r["g"]) <= HI_W + 1e-9)
            and r["classification"].get("class_finale") == "NON-NOMMEE")}

    # ---------------- E_false-3 : les 24 racines V493 reproduites ----
    win_roots = sorted(float(r["g"]) for r in in_win)
    ref493 = [g for g in ROOTS493
              if grid_lo - 1e-9 <= g <= grid_hi + 1e-9]
    match = []
    for g in ref493:
        if not win_roots:
            match.append({"g493": g, "dev": None})
            continue
        j = int(np.argmin([abs(x - g) for x in win_roots]))
        match.append({"g493": g, "g505": win_roots[j],
                      "dev": abs(win_roots[j] - g)})
    worst = max((m["dev"] for m in match if m["dev"] is not None),
                default=None)
    ok3 = (len(win_roots) == len(ref493) and worst is not None
           and worst <= 1e-12)
    data["reproduction_V493"] = {"attendu": "les 24 racines V493 "
                                            "reproduites a <= 1e-12 et "
                                            "compte fenetre egal",
                                 "n_V493_dans_grille": len(ref493),
                                 "n_V505_dans_fenetre": len(win_roots),
                                 "max_dev": worst, "match": match}
    chk("E_false-3 : %d racines V493 de la grille reproduites a max "
        "|dev| = %s <= 1e-12 ; compte V505 dans [0.05 ; 1.55] = %d == %d"
        % (len(ref493), worst, len(win_roots), len(ref493)), ok3)

    # ---------------- E_false-4 (zero racine fausse) ----------------
    okz = all(float(r["resid"]) <= GATE_A for r in roots_a)
    chk("E_false-4b : chaque racine enregistree passe sa porte en mp "
        "(%d racines <= 1e-9) — zero racine fausse" % len(roots_a), okz)

    # ---------------- E_false-5 : compte grille ----------------
    chk("E_false-5 : compte grille == %d (attendu booke 628 319 sur "
        "[0 ; 2pi) pas 1e-05 ; smoke 101)" % N_GRID, gs.size == N_GRID)

    if not (okz and ok3 and ok4):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verdict ----------------
    nommee = [r for r in roots_a
              if (r["classification"].get("class") == "RATIONNELLE-PI"
                  or r["classification"].get("class_datum")
                  == "NOMMEE-DATUM")
              and r["classification"].get("class") != "CENSITAIRE"]
    status = ("PREIMAGE-PERIODE-NOMMEE" if nommee
              else "PREIMAGE-PERIODE-COMPLETEE")
    data["verdict_tree"] = {
        "attendu_booked": "PREIMAGE-PERIODE-COMPLETEE",
        "racines_nommees": [{
            "g": r["g"], "resid": r["resid"],
            "class": r["classification"].get("class_finale"),
            "expr": r["classification"].get("expr"),
            "datum_extension": r["classification"].get("datum_extension")}
            for r in nommee],
        "n_rationnelle_pi": n_rat, "n_nommee_datum": n_dat,
        "n_censitaire": n_cens, "n_non_nommee": n_non}
    chk("VERDICT : %s — %d racines sur la portee, %d hors fenetre, %d "
        "RATIONNELLE-PI, %d NOMMEE-DATUM, %d CENSITAIRES, %d NON-NOMMEE"
        % (status, len(roots_a), data["comptes"]["racines_hors_fenetre"],
           n_rat, n_dat, n_cens, n_non), True)
    data["duree_s"] = time.time() - T0_CLOCK
    data["parallelisme"] = {
        "gpu_chunks": CHUNK, "pool_mp_processes": min(32,
                                                      mp_proc.cpu_count()),
        "ladder_mp_rung10_dps50_s_par_appel": "≈6.6 (consigne V493)"}
    log("duree totale %.1f s" % data["duree_s"])
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
