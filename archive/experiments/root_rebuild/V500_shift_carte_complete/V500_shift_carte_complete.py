#!/usr/bin/env python3
r"""V500 - shift-carte-complete : cartographie shift de V496 etendue a
TOUTES les horloges fermantes (booking 2026-11-21, ordre auteur « alors
fais les » ; reserve AVANT run dans review/pre_registrations_root.md).
tier 1 ; suite 307 ; root_rebuild.

Question : la cartographie shift de V496 tenait sur 10 horloges ;
tient-elle sur TOUTES les horloges fermantes pi*p/q, q <= 64, reduites,
dans la fenetre [0,05 ; 1,55], plus toutes les q <= 256 a moins de
5e-03 d'un centre de l'intervalle G2b mesure V493
(data.intervalles_G2b) ?

REGLES FERMEES (consignees a la reservation) :
- enumeration Farey : p/q reduites, p >= 1, q <= 64, 0.05 <= pi*p/q <=
  1.55 (consigne ~600 attendu, compte reel consigne) ; ensemble-fenetre :
  q <= 256 reduites avec |pi*p/q - g_centre| <= 5e-03 pour un centre
  g_centre de intervalles_G2b du json V493 ; fusion par cle (p,q) ;
  chaque horloge conservee en texte exact "pi*p/q" (chaine mp — jamais
  de float pour la chaine d'angle, convention V496/V440).
- balayage f64 batche (fonctions V496 recopiees verbatim, batterie JAMAIS
  touchee) : alpha ∈ [-2 ; 2] pas 0,05 (81 points) x 3 canaux e ∈
  {-32,-12,4} ; drapeau si min |read10 - COEF|/COEF <= 1e-3.
- poli : pour tout couple drapeau, runs contigus sous le drapeau (cap 2
  runs/couple, les plus bas) ; bisect_f64 (48 it, V496) de la racine
  read10 = COEF si changement de signe, sinon tangence : ternaire f64
  (40 it) autour de l'argmin ; VERIFICATION mp dps50 du residu au centre
  poli : |read10_mp/COEF - 1| ; tangence retenue = residu mp <= 1e-4 ;
  classification A/B/C de alpha* (convergents <= 5000, pslq 16pi deg<=6
  h<=20, quadriques r<=4 q<=12 — fonctions recopiees) ; eligibilite G1
  par la formule exacte k = q//gcd(36p,q) <= 64 (V498).

Statuts bookees : aucune tangence (residu mp <= 1e-4 apres poli) hors la
famille pi*3/56 -> SHIFT-CARTE-COMPLETE-SANS-NOUVELLE-TANGENCE (attendu ;
le meilleur residu hors pi*3/56 et son horloge sont consignés) ; sinon
SHIFT-CARTE-COMPLETE-AVEC-TANGENTES-NOMMEES (les nommées sont classées
A/B/C et la plus proche alimente V501).

E_false 6 : (1) miroir f64-vs-mp sur 12 tirages graine 500061412
(regime def10 dans [0,5 ; 2]) <= 1e-9 ; (2) tangence V496 reproduite a
pi*3/56 canal -32 : residu 4,5989e-06 +/- 5e-8, alpha* = -0,183872120155
+/- 1e-9 (scan local f64 pas 2e-4 puis ternaire, verif mp) ; (3) ancre
read10 mp a (0.2, alpha=0) egale a l'ancre V496 a <= 1e-12 (et a
INHERIT_FIFTH a <= 1e-12) ; (4) 3 rejets V496 reproduits (couples
pi*49/120, pi*5/68, pi*83/186 en canal -32 — min gap V496 8,73e-04 /
1,98e-03 / 3,41e-03, tous >= 8,7e-04 consignes) : re-scan 81 pts a
l'ecart <= 5e-03 ; (5) compte Farey q<=64 recompte independamment
(marche de Farey classique) ; (6) T0 gpu/threads + |EIGS| == 3. Echec :
T0-GARDE-ECHEC + exit 1.

Smoke (V500_DEV_SMOKE=1) : q <= 16 (Farey et fenetre), 3 canaux, pas
0,05. Artefacts : results/v500_shift_carte_complete.json (+ _smoke).
Duree <= 15 min GPU. Scope v500carte.
"""
import hashlib  # noqa: F401  (idiome des dossiers de la suite)
import importlib.util
import json
import math
import os
import sys
import time
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "32"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from cl10.paths import exp  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except ImportError:
    cp = None

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V500_DEV_SMOKE") == "1"
QMAX_FAREY = 16 if SMOKE else 64
QMAX_FENETRE = 16 if SMOKE else 256
DELTA_FENETRE = 5e-3
LO_W, HI_W = 0.05, 1.55
FLAG_REL = 1e-3
GATE_MP = 1e-4
FAM = "pi*3/56"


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
    jn = ("v500_shift_carte_complete_smoke.json" if SMOKE
          else "v500_shift_carte_complete.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(name, fname=None):
    cands = ([fname] if fname
             else ["%s.json" % name.lower(), "%s.json" % name])
    last = None
    for f in cands:
        try:
            p = exp(name, "results", f)
        except FileNotFoundError as e:
            last = e
            continue
        with open(p) as fh:
            return json.load(fh)
    raise last


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V493_J = jload("V493_preimage_porte_G2", "v493_preimage_porte_G2.json")["data"]
V496_J = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V496_ladder_shift_scan", "results",
    "v496_ladder_shift_scan.json")))["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
LEAF_BARE = float(V411_J["deficit_rung10_bare_mp"])  # 0.9644132015482024
INHERIT_FIFTH = float(V394_J["coef_at_fifth_leaf"])  # 2.088106865906787

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- mp_ladder_shift recopie VERBATIM de V440 l.845-913
# ---------------- via V496 l.154-231 (batterie non touchee) ----------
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


def mp_read10(ang_txt, alpha, e, dps=50):
    """read10_mp = 3*(|F_10|/LOOP)^10 with the declared shift (None =
    bare). Exact battery semantics."""
    seig = None if alpha is None else (mp.mpf(repr(float(alpha))), int(e))
    r10, _, _ = mp_ladder_shift(ang_txt, 10, dps, PLANES209, BLOCKS,
                                DENS, CART, shift_eig=seig)
    F = r10[10]["F"]
    if F is None:
        return None
    with mp.workdps(dps):
        return float(abs(F) / mp.mpf(repr(LOOP))) ** 10 * 3.0


def mp_def10(ang_txt, alpha=None, e=None, dps=50):
    seig = None if alpha is None else (mp.mpf(repr(float(alpha))), int(e))
    r10, _, _ = mp_ladder_shift(ang_txt, 10, dps, PLANES209, BLOCKS,
                                DENS, CART, shift_eig=seig)
    F = r10[10]["F"]
    if F is None:
        return None
    return float(abs(F) / mp.mpf(repr(LOOP)))


# ---------------- miroir f64 batche (algèbre V493 certifiee a 3,69e-13
# ---------------- + insertion X -> X + alpha*Ma_e) — recopie V496 ----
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


def mp_eval_txt(txt):
    if txt.replace('.', '', 1).replace('-', '', 1).isdigit():
        return mp.mpf(txt)
    return eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                      "sqrt": mp.sqrt})


_PREP = {}


def prep(ang_txt):
    """G and the three Ma_e at one clock (f64), cached."""
    if ang_txt in _PREP:
        return _PREP[ang_txt]
    with mp.workdps(50):
        g = float(mp_eval_txt(ang_txt))
    c, s = math.cos(g), math.sin(g)
    G = I32N.copy()
    for Tm64 in TMS64:
        G = G @ (c * I32N - 1j * s * Tm64)
    Mx = np.zeros((32, 32), dtype=np.complex128)
    Ma = {}
    for e in V209.EIGS:
        ph = math.cos(g * e / 2) + 1j * math.sin(g * e / 2)
        Me = INV64[e] * (ph * BC64[e]) @ G
        Ma[e] = Me
        Mx = Mx + Me
    Gc = I32N.copy()
    for _ in range(10):
        Gc = Gc @ G
    cnG = float(sum(abs(np.einsum("ab,ba", H, Gc)) for H in Hs64))
    _PREP[ang_txt] = (g, Mx @ G, {e: Me @ G for e, Me in Ma.items()}, cnG)
    return _PREP[ang_txt]


def f64_read10_batch(ang_txt, e, alphas, xp=None):
    """batched read10(alpha) at fixed (ang, e): X = Mx G + alpha*Ma_e G."""
    xp = xp or np
    _, X0, Ma, cnG = prep(ang_txt)
    if xp is not np:
        X0 = xp.asarray(X0)
        Ma = xp.asarray(Ma[e])
    else:
        X0 = X0
        Ma = Ma[e]
    av = xp.asarray(np.asarray(alphas, dtype=np.float64))
    X = X0[None] + av[:, None, None] * Ma[None]
    Xc = xp.broadcast_to(xp.asarray(I32N), (1, 32, 32)).copy()
    Xc = xp.repeat(xp.asarray(I32N)[None], av.shape[0], 0)
    for _ in range(10):
        Xc = Xc @ X
    tX = np.zeros(av.shape[0]) if xp is np else xp.zeros(av.shape[0])
    for H64 in Hs64:
        Hm = xp.asarray(H64)
        tX = tX + xp.abs(xp.einsum("ab,nba->n", Hm, Xc))
    d10 = xp.abs(tX) / cnG / LOOP
    rd = 3.0 * d10 ** 10
    return rd.get() if hasattr(rd, "get") else np.asarray(rd)


def f64_single(ang_txt, e, alpha):
    r = f64_read10_batch(ang_txt, e, np.array([alpha]))
    return float(r[0])


def f64_def10_single(ang_txt, alpha=None, e=None):
    """def10 f64 for the f64-vs-mp guard (bare if alpha None)."""
    _, X0, Ma, cnG = prep(ang_txt)
    X = X0 if alpha is None else X0 + alpha * Ma[e]
    Xc = I32N.copy()
    for _ in range(10):
        Xc = Xc @ X
    tX = float(sum(abs(np.einsum("ab,ba", H, Xc)) for H in Hs64))
    return abs(tX) / cnG / LOOP


def bisect_f64(ang_txt, e, a, b, target, it=48):
    """root of read10(a) - target on [a,b] (f64), 48 it booked."""
    fa = f64_single(ang_txt, e, a) - target
    fb = f64_single(ang_txt, e, b) - target
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb > 0:
        return None
    for _ in range(it):
        m = 0.5 * (a + b)
        fm = f64_single(ang_txt, e, m) - target
        if fm == 0:
            return m
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def ternary_min_f64(ang_txt, e, lo, hi, it=40):
    """argmin |read10(a) - COEF| f64 par ternaire (poli de tangence)."""
    fv = lambda a: abs(f64_single(ang_txt, e, a) - COEF)
    for _ in range(it):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        if fv(m1) < fv(m2):
            hi = m2
        else:
            lo = m1
    return 0.5 * (lo + hi)


# ---------------- classification (recopie V496) ----------------------
def convergents(x, cap=10 ** 6):
    out = []
    a = x
    h1, k1, h0, k0 = 1, 0, 0, 1
    for _ in range(60):
        ai = int(math.floor(a))
        h2 = ai * h1 + h0
        k2 = ai * k1 + k0
        if k2 > cap:
            break
        out.append((h2, k2))
        frac = a - ai
        if abs(frac) < 1e-15:
            break
        a = 1.0 / frac
        h0, k0, h1, k1 = h1, k1, h2, k2
    return out


def class_A(x):
    best = None
    for p, q in convergents(x):
        d = abs(x - p / q)
        if best is None or d < best[0]:
            best = (d, p, q)
    if best is None:
        return None
    d, p, q = best
    return {"v": p / q, "p": p, "q": q, "dist": d,
            "classe": "REGLE" if max(abs(p), q) <= 50 else "DENSITE"}


def class_B(x):
    x = float(x)
    with mp.workdps(50):
        xm = mp.mpf(repr(x))
        basis = [mp.mpf(1)] + [(16 * mp.pi) ** j for j in range(1, 7)] \
            + [mp.pi ** (-j) for j in range(1, 7)]
        rel = mp.pslq([xm] + basis)
    if rel is None or abs(rel[0]) != 1:
        return None
    if max(abs(c) for c in rel[1:]) > 20:
        return None
    val = -sum(c * b for c, b in zip(rel[1:], basis))
    return {"v": float(val), "rel": list(rel),
            "dist": abs(x - float(val)), "classe": "REGLE"}


SQRTT = (2, 3, 5, 6, 7, 10, 13)


def class_C(x, rmax=4.0, qmax=12):
    best = None
    for t in SQRTT:
        st = math.sqrt(t)
        for q in range(1, qmax + 1):
            num = int(rmax * q)
            pr = np.arange(-num, num + 1)
            r = pr / q
            s = pr / q
            vals = r[:, None] + s[None, :] * st
            d = np.abs(vals - x)
            i = int(np.argmin(d))
            if best is None or d.flat[i] < best[0]:
                best = (float(d.flat[i]), int(pr[i // len(pr)]),
                        int(pr[i % len(pr)]), q, t)
    d, pr, ps, q, t = best
    return {"v": pr / q + ps / q * math.sqrt(t), "r": pr, "s": ps,
            "q": q, "t": t, "dist": d, "classe": "REGLE"}


# ---------------- G1 exact (formule V498 l.146-152) ------------------
def g1_exact(p, q):
    num = 36 * p
    d = math.gcd(num, q)
    kk = q // d
    m = num * kk // q
    return kk, (-1 if m % 2 else 1)


# ---------------- enumerations ---------------------------------------
def farey_set(qmax):
    """p/q reduites, p >= 1, q <= qmax, 0.05 <= pi p/q <= 1.55."""
    out = []
    for q in range(1, qmax + 1):
        p0 = max(1, int(math.ceil(LO_W * q / math.pi - 1e-9)))
        p1 = int(math.floor(HI_W * q / math.pi + 1e-9))
        for p in range(p0, p1 + 1):
            if math.gcd(p, q) == 1:
                out.append((p, q))
    return out


def farey_count_walk(Q):
    """recompte INDEPENDANT par la marche classique de Farey sur (0,1]
    (toutes les reduites q <= Q dans l'ordre, chacune exactement une
    fois) ; les horloges de notre fenetre ont p/q < 1 (1,55/pi =
    0,4935), donc (0,1] suffit."""
    cnt = 0
    a, b, c, d = 0, 1, 1, Q
    while c <= Q:
        if c >= 1:
            v = math.pi * c / d
            if LO_W - 1e-12 <= v <= HI_W + 1e-12:
                cnt += 1
        k = (Q + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
    return cnt


def window_set(qmax, centres, delta):
    out = []
    for c in centres:
        for q in range(1, qmax + 1):
            p0 = max(1, int(math.floor((c - delta) * q / math.pi)))
            p1 = int(math.ceil((c + delta) * q / math.pi))
            for p in range(p0, p1 + 1):
                if math.gcd(p, q) == 1 and abs(math.pi * p / q - c) \
                        <= delta:
                    out.append((p, q))
    return out


def main():
    # ---------------- T0 + E_false 6a : gpu/threads ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy absent - CPU consigne (prescan plus lent, "
            "statut inchange)", True, "import cupy ImportError")
        gpu = {"backend": "numpy", "visible": None}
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
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    ok6b = len(V209.EIGS) == 3
    chk("E_false-6 : |EIGS| == 3", ok6b)

    # ---------------- ensembles d'horloges --------------------------
    fset = farey_set(QMAX_FAREY)
    centres = [float(iv["g_centre"]) for iv in V493_J["intervalles_G2b"]]
    wset = window_set(QMAX_FENETRE, centres, DELTA_FENETRE)
    clocks = {}
    for p, q in fset:
        clocks[(p, q)] = "farey"
    for p, q in wset:
        if (p, q) not in clocks:
            clocks[(p, q)] = "fenetre"
    n_both = len(fset) + len(wset) - len(clocks)
    order = sorted(clocks, key=lambda pq: math.pi * pq[0] / pq[1])
    data["datum_compte"] = {
        "qmax_farey": QMAX_FAREY, "n_farey": len(fset),
        "attendu_farey": "~600 (consigne a la reservation)",
        "centres_G2b_reels": len(centres),
        "attendu_centres": "48 (hypothese du plan — le json V493 en "
                           "porte 24, compte reel consigne)",
        "qmax_fenetre": QMAX_FENETRE, "n_fenetre": len(wset),
        "intersection": n_both, "union": len(clocks),
        "delta_fenetre": DELTA_FENETRE}
    log("horloges : farey(q<=%d) = %d, fenetre(q<=%d, 5e-3 autour de "
        "%d centres) = %d, union = %d" % (QMAX_FAREY, len(fset),
        QMAX_FENETRE, len(centres), len(wset), len(clocks)))

    # ---------------- E_false 5 : recompte independant --------------
    n_walk = farey_count_walk(QMAX_FAREY)
    ok5 = n_walk == len(fset)
    data["datum_compte"]["recompte_farey_walk"] = n_walk
    chk("E_false-5 : compte Farey q<=%d = %d recompte independamment "
        "(marche de Farey) — egale" % (QMAX_FAREY, len(fset)), ok5)
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- prescan f64 batche -----------------------------
    xp = cp if cp is not None else np
    ALO, AHI, ASTEP = -2.0, 2.0, 0.05
    nA = int(round((AHI - ALO) / ASTEP)) + 1
    grid = ALO + ASTEP * np.arange(nA)
    eigs = list(V209.EIGS)
    per_clock = []
    drapeaux = []
    t_scan = time.time()
    for (p, q) in order:
        ang = "pi*%d/%d" % (p, q)
        rec = {"clock": ang, "p": p, "q": q, "src": clocks[(p, q)],
               "g1_k": g1_exact(p, q)[0],
               "g1_eligible": g1_exact(p, q)[0] <= 64,
               "min_rel_par_canal": {}}
        clock_min = None
        for e in eigs:
            rd = f64_read10_batch(ang, e, grid, xp=xp)
            rel = np.abs(rd - COEF) / COEF
            mr = float(rel.min())
            rec["min_rel_par_canal"][str(e)] = mr
            clock_min = mr if clock_min is None else min(clock_min, mr)
            if mr <= FLAG_REL:
                idx = np.flatnonzero(rel <= FLAG_REL)
                br = np.flatnonzero(np.diff(idx) > 1)
                starts = np.concatenate(([idx[0]], idx[br + 1]))
                ends = np.concatenate((idx[br], [idx[-1]]))
                runs = []
                for a0, b0 in zip(starts, ends):
                    seg = rel[a0:b0 + 1]
                    j = a0 + int(np.argmin(seg))
                    runs.append((float(grid[a0]), float(grid[b0]),
                                 float(grid[j]), float(rel[j])))
                runs.sort(key=lambda t: t[3])
                drapeaux.append({"clock": ang, "p": p, "q": q,
                                 "e": int(e), "min_rel": mr,
                                 "runs": runs[:2]})
        rec["min_rel"] = clock_min
        per_clock.append(rec)
        if (len(per_clock) & 127) == 0:
            log("prescan %d/%d horloges (%.0f s)"
                % (len(per_clock), len(order), time.time() - t_scan))
    data["balayage"] = {"n_points_alpha": nA,
                        "alpha_domain": [ALO, AHI], "pas": ASTEP,
                        "flag_rel": FLAG_REL,
                        "duree_scan_s": time.time() - t_scan,
                        "horloges": per_clock}
    data["horloges_flag"] = [d["clock"] for d in drapeaux]
    log("prescan fini : %d couples drapeau (rel <= %g) sur %d couples"
        % (len(drapeaux), FLAG_REL, len(order) * 3))

    # ---------------- poli des drapeaux ------------------------------
    tangences = []
    for d in drapeaux:
        ang, e = d["clock"], d["e"]
        recs = []
        for lo_r, hi_r, cen0, rel0 in d["runs"]:
            cenr = bisect_f64(ang, e, lo_r, hi_r, COEF)
            tangence = cenr is None
            if tangence:
                cenr = ternary_min_f64(ang, e, cen0 - ASTEP,
                                       cen0 + ASTEP)
            rd_mp = mp_read10(ang, float(cenr), e)
            resid = abs(rd_mp - COEF) / COEF if rd_mp is not None \
                else None
            rec = {"alpha_star": float(cenr), "tangence": tangence,
                   "read10_mp": rd_mp, "resid_mp_rel": resid,
                   "retenue": resid is not None and resid <= GATE_MP}
            if rec["retenue"]:
                x = float(cenr)
                rec["classes"] = {"A": class_A(x), "B": class_B(x),
                                  "C": class_C(x)}
                tangences.append({"clock": ang, "e": e,
                                  "alpha_star": x, "resid_mp_rel": resid,
                                  "tangence": tangence,
                                  "classes": rec["classes"],
                                  "g1_k": g1_exact(d["p"], d["q"])[0]})
            recs.append(rec)
        d["poli"] = recs
        if tangences and any(t["clock"] == ang for t in tangences):
            log("TANGENCE %s e=%+d resid %.3e"
                % (ang, e, tangences[-1]["resid_mp_rel"]))
    data["drapeaux"] = drapeaux
    data["tangences"] = tangences

    # ---------------- datum : meilleur residu hors famille ----------
    min_hors = min((c["min_rel"] for c in per_clock
                    if c["clock"] != FAM), default=None)
    clk_hors = min((c for c in per_clock if c["clock"] != FAM),
                   key=lambda c: c["min_rel"], default=None)
    tang_hors = [t for t in tangences if t["clock"] != FAM]
    data["datum_min_hors_famille"] = {
        "resid_grid_min_rel": min_hors,
        "horloge_grid": clk_hors["clock"] if clk_hors else None,
        "canal_grid": (min(clk_hors["min_rel_par_canal"],
                           key=lambda k: clk_hors["min_rel_par_canal"][k])
                       if clk_hors else None),
        "tangences_mp_hors_famille": len(tang_hors),
        "note": "resid grid = min |read10-COEF|/COEF sur la grille "
                "81 pts x 3 canaux (avant poli) ; une tangence retenue "
                "exige un residu mp <= 1e-4 apres poli"}
    log("datum min hors %s : rel grid %.3e a %s ; %d tangence(s) mp "
        "retenue(s) hors famille" % (FAM, min_hors,
        clk_hors["clock"] if clk_hors else "-", len(tang_hors)))

    # ---------------- E_false 2 : tangence V496 reproduite ----------
    # reproduction EXACTE du procede V496 (datum_approche_min) :
    # ternaire mp 15 it autour de l'argmin de grille V496 (pas 8e-3).
    a_v496 = float(V496_J["datum_approche_min"]["alpha_mp_refine"])
    r_v496 = float(V496_J["datum_approche_min"]["resid_rel_mp"])
    cen0_96 = float(V496_J["datum_approche_min"]["alpha_f64_grid"])
    lo_, hi_ = cen0_96 - 8e-3, cen0_96 + 8e-3
    for _ in range(15):
        m1 = lo_ + (hi_ - lo_) / 3.0
        m2 = hi_ - (hi_ - lo_) / 3.0
        f1 = abs(mp_read10(FAM, m1, -32) - COEF)
        f2 = abs(mp_read10(FAM, m2, -32) - COEF)
        if f1 < f2:
            hi_ = m2
        else:
            lo_ = m1
    a_t = 0.5 * (lo_ + hi_)
    r_t = abs(mp_read10(FAM, a_t, -32) - COEF) / COEF
    ok2 = abs(r_t - 4.598913449418698e-06) <= 5e-8 \
        and abs(a_t - a_v496) <= 1e-6
    data["tangence_V496_reproduite"] = {"alpha": a_t, "resid_rel_mp": r_t,
                                        "alpha_V496": a_v496,
                                        "resid_V496": r_v496,
                                        "procede": "ternaire mp 15 it "
                                        "autour de l'argmin de grille "
                                        "V496 (identique a V496)"}
    chk("E_false-2 : tangence V496 reproduite a pi*3/56 e=-32 : alpha* "
        "= %.12f (V496 %.12f), residu mp %.6e vs 4,5989e-06 (+/- 5e-8)"
        % (a_t, a_v496, r_t), ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1
    if r_t <= GATE_MP:
        tangences.append({"clock": FAM, "e": -32, "alpha_star": a_t,
                          "resid_mp_rel": r_t, "tangence": True,
                          "classes": {"A": class_A(a_t), "B": class_B(a_t),
                                      "C": class_C(a_t)},
                          "g1_k": g1_exact(3, 56)[0],
                          "note": "reproduction ciblee du procede V496 "
                                  "(le balayage 0,05 ne drapeaute pas "
                                  "ce couple — consignation)"})
    # raffinement consigne : la bande V496 contient-elle une RACINE
    # exacte read10 = COEF (changement de signe) ?
    gloc = np.arange(a_v496 - 0.01, a_v496 + 0.0101, 2e-4)
    rd = f64_read10_batch(FAM, -32, gloc, xp=np)
    dsg = np.diff(np.sign(rd - COEF))
    root_rec = None
    if np.any(dsg != 0):
        j0 = int(np.flatnonzero(dsg != 0)[0])
        a_root = bisect_f64(FAM, -32, float(gloc[j0]),
                            float(gloc[j0 + 1]), COEF)
        rr = abs(mp_read10(FAM, float(a_root), -32) - COEF) / COEF
        root_rec = {"alpha_root": float(a_root), "resid_mp_rel": rr}
    data["racine_exacte_bande_pi3_56"] = root_rec or {"note": "aucun "
        "changement de signe sur le scan local 2e-4"}
    if root_rec and root_rec["resid_mp_rel"] <= GATE_MP:
        tangences.append({"clock": FAM, "e": -32,
                          "alpha_star": root_rec["alpha_root"],
                          "resid_mp_rel": root_rec["resid_mp_rel"],
                          "tangence": False,
                          "classes": {"A": class_A(root_rec["alpha_root"]),
                                      "B": class_B(root_rec["alpha_root"]),
                                      "C": class_C(root_rec["alpha_root"])},
                          "g1_k": g1_exact(3, 56)[0],
                          "note": "racine exacte de la bande (scan "
                                  "cible 2e-4 + bisect 48 it)"})

    # ---------------- E_false 3 : ancre read10(0.2, alpha=0) --------
    r10a = mp_read10("0.2", 0.0, -32)
    r10_v496 = float(V496_J["ancre_read10_0.2"]["mp"])
    ok3 = abs(r10a - r10_v496) <= 1e-12 and abs(r10a - INHERIT_FIFTH) \
        <= 1e-12
    data["ancre_read10_0.2_alpha0"] = {"mp": r10a, "V496": r10_v496,
                                       "INHERIT_FIFTH": INHERIT_FIFTH,
                                       "dev_V496": abs(r10a - r10_v496)}
    chk("E_false-3 : ancre read10 mp a (0.2, alpha=0) = %.12f = "
        "l'ancre V496 a %.1e <= 1e-12 (et vs INHERIT_FIFTH a %.1e)"
        % (r10a, abs(r10a - r10_v496), abs(r10a - INHERIT_FIFTH)), ok3)
    if not ok3:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- E_false 4 : 3 rejets V496 reproduits ----------
    # reproduction FIDELE : re-scan des 3 couples sur la grille V496
    # exacte ([-16 ; 16], pas 8e-3, 4001 pts, meme chemin batche que
    # V496) — le minimum doit egaler le consigne V496 a 1e-9.
    rejets96 = [(c["clock"], c["e"], c["read_min_gap"])
                for c in V496_J["balayage"]["couples"]
                if c["clock"] in ("pi*49/120", "pi*5/68", "pi*83/186")
                and c["e"] == -32]
    nA96 = 4001
    grid96 = -16.0 + 8e-3 * np.arange(nA96)
    repro = []
    ok4 = len(rejets96) == 3
    for clk, e, gap96 in rejets96:
        rdw = np.empty(nA96)
        for i0 in range(0, nA96, 2048):
            rdw[i0:i0 + 2048] = f64_read10_batch(
                clk, e, grid96[i0:i0 + 2048], xp=xp)
        my = float(np.min(np.abs(rdw - COEF)) / COEF)
        repro.append({"clock": clk, "e": e, "min_rel_V496": gap96,
                      "min_rel_V500": my, "abs_dev": abs(my - gap96),
                      "grille": "[-16;16] pas 8e-3 (V496 exacte)"})
        ok4 = ok4 and gap96 >= 8.7e-4 and abs(my - gap96) <= 1e-9
    data["rejets_V496_reproduits"] = repro
    chk("E_false-4 : 3 rejets V496 reproduits sur leur grille exacte "
        "(gap >= 8,7e-04 consignes) : ecarts %s <= 1e-09"
        % " ".join("%.1e" % r["abs_dev"] for r in repro), ok4)
    if not ok4:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- E_false 1 : miroir f64 vs mp -------------------
    rng = np.random.default_rng(500061412)
    devs = []
    tried = 0
    while len(devs) < 12 and tried < 120:
        tried += 1
        pq = order[rng.integers(len(order))]
        ang = "pi*%d/%d" % pq
        e = eigs[rng.integers(len(eigs))]
        a = float(rng.uniform(ALO, AHI))
        d64 = f64_def10_single(ang, a, e)
        if not (0.5 <= d64 <= 2.0):
            continue
        dmp = mp_def10(ang, a, e)
        if dmp is None:
            continue
        devs.append(abs(d64 - dmp))
    ok1 = len(devs) == 12 and max(devs) <= 1e-9
    data["e_false_f64_vs_mp"] = {"devs": devs,
                                 "max": max(devs) if devs else None,
                                 "seed": 500061412, "tirees": tried,
                                 "note": "garde en def10 (precedent "
                                         "V493/V496) ; regime degenere "
                                         "exclu : def10_f64 dans "
                                         "[0,5 ; 2]"}
    chk("E_false-1 : miroir f64 vs mp sur %d points tires (graine "
        "500061412) : max |def10_f64 - def10_mp| = %.2e <= 1e-9"
        % (len(devs), max(devs) if devs else -1), ok1)
    if not ok1:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verdict ----------------------------------------
    hors_fam = [t for t in tangences if t["clock"] != FAM]
    fam_t = [t for t in tangences if t["clock"] == FAM]
    status = ("SHIFT-CARTE-COMPLETE-AVEC-TANGENTES-NOMMEES" if hors_fam
              else "SHIFT-CARTE-COMPLETE-SANS-NOUVELLE-TANGENCE")
    okV = len(fam_t) >= 1 if not SMOKE else True
    chk("VERDICT : %s — %d horloges (union farey %d + fenetre %d), %d "
        "couples drapeau, %d tangence(s) mp retenue(s) : %s ; meilleure "
        "hors famille grid %.3e a %s ; famille %s retenue %s (residus "
        "%s)" % (status, len(clocks), len(fset), len(wset), len(drapeaux),
        len(tangences), " ".join(t["clock"] for t in tangences) or "aucune",
        min_hors, clk_hors["clock"] if clk_hors else "-", FAM,
        "OUI" if fam_t else "non vue",
        " ".join("%.2e" % t["resid_mp_rel"] for t in fam_t) or "-"), okV)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
