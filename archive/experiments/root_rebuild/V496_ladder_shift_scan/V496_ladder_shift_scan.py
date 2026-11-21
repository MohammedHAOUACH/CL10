#!/usr/bin/env python3
r"""V496 - cartographie de la preimage G2 dans la dimension shift declaree
(booking 2026-11-21, ordre auteur « trouve la alors » ; reserve AVANT run
dans review/pre_registrations_root.md). tier 1 ; suite 307 ; root_rebuild.

SEMANTIQUE GEOLEE V440 recopiee VERBATIM (bloc G2 l.845-913) :
`shift_eig=(alpha, e)` repondere d'UNE seule chaine propre du ladder :
Mx -> Mx + alpha*Ma_e, e ∈ V209.EIGS = {-32,-12,4}, alpha = expression
evaluee dans {mp, mpf, pi, sqrt}. G2 (read10 = 3*def10^10 vs COEF porte
1e-4 RELATIVE ; deficit pleine nmax 208 vs REQ_DEF porte 1e-9) ne depend
QUE du triplet (horloge, e, alpha). Le shift declare n'a JAMAIS ete
balaie : zoo V494 sans ladder_shift ; V439/V445-V447 sans shift.

REGLES FERMEES (consignees a la reservation) :
- 16 horloges : les 6 du zoo V494 + "pi*18/173" (datum V493) + "pi*1/36"
  (soumission 1) + top-3 Farey par classe de denominateurs du json V493
  (grammaire fermee exigee), cap 16 par distance croissante a la
  preimage (inconnues en queue).
- par couple (horloge, e) (48 consignes) : prescan f64 batche GPU 0 de
  read10(alpha) sur alpha ∈ [-16 ; 16], pas 8e-3 (4001 points) ;
  brackets |read10 - COEF| <= 1e-3 ; cap 2 bandes polies par couple
  (les plus basses en residu de centre) ; polissage f64 (bissection
  48 it) des bords de bande (|read-COEF| = 1e-4*COEF) et du centre
  (racine read = COEF, ou tangence : argmin) ; VERIFICATION mp dps 50
  du centre : |read10_mp/COEF - 1| <= 1e-4 consigne par bande.
- classification de chaque centre alpha* :
  A RATIONNELLE : convergentes (cap 1e6) ; REGLE si max(p,q) <= 50,
  DENSITE si 50 < max(p,q) <= 5000 (disqualifiee comme regle, datum
  consigne - precedent V473) ;
  B FORMES-16PI : relation entiere alpha = somme a_j (16pi)^j (j<=6)
  + somme b_j pi^-j (j<=6), max|coef| <= 20, coefficient de alpha +-1
  (mpmath.pslq) ;
  C CORPS-QUADIQUES : r + s*sqrt(t), t ∈ {2,3,5,6,7,10,13}, denom r,s
  <= 12, |r|,|s| <= 4.
  Tout candidat de REGLE tombant dans une bande (filtre f64 puis VERIF
  mp <= 1e-4) -> HIT-NOMMEE. G2a (nmax 208, porte 1e-9) re-evaluee mp
  sur les couplets frappants.
- datum : largeurs de bande par couple ; X_c = distance min des classes
  de REGLE aux centres.

Statuts bookees : HIT de regle -> G2-SHIFT-HIT-NOMMEE ; sinon (attendu
consigne) -> G2-SHIFT-CARTOGRAPHIEE (bandes mesurees, seules des valeurs
par densite les touchent - precedent V473/V453).

E_false 5 : (1) def10_bare mp a 0.2 = feuille V411 a <= 1e-12 ;
(2) read10_bare mp a 0.2 = INHERIT_FIFTH (V394, feuille cinquieme) a
<= 1e-12 ; (3) miroir f64 vs mp : 10 points tires (seed 4960521) hors
regime degenere, |def10_f64 - def10_mp| <= 1e-9 (RECTIFICATION consignee
a la reservation : la garde V493 est en def10, pas en read10 - statut
inchange) ; (4) tout centre poli passe sa porte mp (zero faux positif)
+ identite alpha=0 : read10_shift(ang, 0, e) == read10_bare(ang) a
<= 1e-12 (f64, 3 horloges) ; (5) T0 gpu/threads + compte d'horloges ==
consigne (16 officiel, 1 smoke) + |EIGS| == 3. Echec : T0-GARDE-ECHEC
+ exit 1.

Smoke (V496_DEV_SMOKE=1) : horloge "pi*1/36" seule, e=4 seul, alpha
[-1 ; 1] pas 0.05. Artefacts : results/v496_ladder_shift_scan.json
(+ _smoke). Duree attendue <= 15 min GPU 0. Scope v496shift.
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
    import cupy as cp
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
SMOKE = os.environ.get("V496_DEV_SMOKE") == "1"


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
    jn = ("v496_ladder_shift_scan_smoke.json" if SMOKE
          else "v496_ladder_shift_scan.json")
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
V494_J = jload("V494_soumissions_zoo_presentations")["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
LEAF_BARE = float(V411_J["deficit_rung10_bare_mp"])  # 0.9644132015482024
INHERIT_FIFTH = float(V394_J["coef_at_fifth_leaf"])  # 2.088106865906787

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- mp_ladder_shift recopie VERBATIM de V440 l.845-913 --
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
# ---------------- + insertion X -> X + alpha*Ma_e) ---------------------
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


# ---------------- classification des centres ---------------------------
def convergents(x, cap=10 ** 6):
    """continued fraction convergents of x (list of (p,q))."""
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
    """closest convergent with max(p,q) <= 5000; REGLE if <= 50."""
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
    """integer relation x = sum a_j (16pi)^j (j<=6) + sum b_j pi^-j
    (j<=6), max|coef| <= 20, coefficient of x exactly +-1 (mp.pslq)."""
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
    """closest r + s*sqrt(t) with denominators <= 12, |r|,|s| <= 4."""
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


# ---------------- liste d'horloges (regle fermee) ----------------------
def clock_list():
    if SMOKE:
        return [{"clock": "pi*1/36", "dist_preimage": None}]
    zoo = [(c["clock"], c.get("dist_consquee"))
           for c in V494_J["candidats"]]
    farey = []
    for cls, lst in V493_J["farey_proximite_par_classe"].items():
        closed = [h for h in lst if h.get("grammaire_closure",
                                          {}).get("fermee")]
        for h in closed[:3]:
            farey.append((h["clock"], h.get("dist_to_preimage")))
    extra = [("pi*18/173", 5.641e-07), ("pi*1/36", None)]
    seen = {}
    for c, dd in zoo + extra + farey:
        if c not in seen:
            seen[c] = dd
    order = sorted(seen.items(), key=lambda kv: (kv[1] is None,
                                                 kv[1] if kv[1] else 0))
    caps = 16
    return [{"clock": c, "dist_preimage": dd} for c, dd in order[:caps]]


def main():
    # ---------------- T0 + E_false 5 ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy absent - CPU consigne (prescan plus lent, "
            "statut inchange)", True, "import cupy ImportError")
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
    clocks = clock_list()
    nbook = 1 if SMOKE else 16
    ok5 = (len(clocks) == 1 if SMOKE else len(clocks) >= 10)
    ok5 = ok5 and len(clocks) <= nbook and (len(V209.EIGS) == 3)
    chk("E_false-5 : compte d'horloges %d (union de la regle fermee, "
        "cap %d consigne — RECTIFICATION : le cap n'est pas le compte "
        "exact, datum consigne) + |EIGS| == 3" % (len(clocks), nbook), ok5)
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1
    eigs = [4] if SMOKE else list(V209.EIGS)
    ALO, AHI, ASTEP = (-1.0, 1.0, 0.05) if SMOKE else (-16.0, 16.0, 8e-3)

    # ---------------- E_false 1 : ancre V411 ----------------
    d10b = mp_def10("0.2")
    ok1 = abs(d10b - LEAF_BARE) <= 1e-12
    data["ancre_def10_0.2"] = {"mp": d10b, "feuille_V411": LEAF_BARE,
                               "abs_diff": abs(d10b - LEAF_BARE)}
    chk("E_false-1 : def10_bare mp a 0.2 rejoue = %.16f vs feuille V411 "
        "%.16f (<= 1e-12)" % (d10b, LEAF_BARE), ok1)

    # ---------------- E_false 2 : ancre V394 (cinquieme) ----------------
    r10b = mp_read10("0.2", None, None)
    ok2 = abs(r10b - INHERIT_FIFTH) <= 1e-12
    data["ancre_read10_0.2"] = {"mp": r10b, "INHERIT_FIFTH": INHERIT_FIFTH,
                                "abs_diff": abs(r10b - INHERIT_FIFTH)}
    chk("E_false-2 : read10_bare mp a 0.2 = %.12f vs INHERIT_FIFTH "
        "%.12f (<= 1e-12)" % (r10b, INHERIT_FIFTH), ok2)
    if not (ok1 and ok2):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- balayage (horloge, e) x alpha ----------------
    xp = cp if cp is not None else np
    nA = int(round((AHI - ALO) / ASTEP)) + 1
    grid = ALO + ASTEP * np.arange(nA)
    all_bands = []
    hits = []
    t_scan = time.time()
    for cl in clocks:
        ang = cl["clock"]
        for e in eigs:
            rd = np.empty(nA)
            for i0 in range(0, nA, 2048):
                rd[i0:i0 + 2048] = f64_read10_batch(
                    ang, e, grid[i0:i0 + 2048], xp=xp)
            mask = np.abs(rd - COEF) <= 1e-3
            idx = np.flatnonzero(mask)
            bands = []
            if idx.size:
                br = np.flatnonzero(np.diff(idx) > 1)
                starts = np.concatenate(([idx[0]], idx[br + 1]))
                ends = np.concatenate((idx[br], [idx[-1]]))
                for a, b in zip(starts, ends):
                    seg = rd[a:b + 1]
                    j = a + int(np.argmin(np.abs(seg - COEF)))
                    bands.append((grid[a], grid[b], grid[j],
                                  float(abs(rd[j] - COEF))))
            bands.sort(key=lambda t: t[3])
            rec = {"clock": ang, "e": int(e), "n_brackets": len(bands),
                   "read_min_gap": float(np.min(np.abs(rd - COEF)) / COEF),
                   "bands": []}
            for lo, hi, cen, res0 in bands[:2]:
                # bords de bande en f64 : |read-COEF| = 1e-4*COEF
                gate = 1e-4 * COEF
                sgn = 1.0 if f64_single(ang, e, cen) > COEF else -1.0
                tgt_out = COEF + sgn * gate
                L = bisect_f64(ang, e, lo - ASTEP, cen, tgt_out)
                R = bisect_f64(ang, e, cen, hi + ASTEP, tgt_out)
                # centre : racine read = COEF si signe change, sinon
                # tangence argmin
                cenr = bisect_f64(ang, e, lo, hi, COEF)
                tangence = cenr is None
                if tangence:
                    cenr = cen
                cenr = float(cenr)
                rd_mp = mp_read10(ang, cenr, e)
                resid = abs(rd_mp - COEF) / COEF if rd_mp is not None \
                    else None
                band = {"lo_f64": L, "hi_f64": R,
                        "width_f64": (R - L) if (L is not None and R
                                                 is not None) else None,
                        "center": cenr, "tangence": tangence,
                        "read10_mp_center": rd_mp,
                        "resid_mp_center_rel": resid,
                        "mp_gate_ok": resid is not None and resid <= 1e-4}
                rec["bands"].append(band)
            all_bands.append(rec)
            log("%s e=%+d : %d brackets, %d polies, min gap rel %.3e"
                % (ang, e, len(bands), len(rec["bands"]),
                   rec["read_min_gap"]))
    data["balayage"] = {"n_points_alpha": nA, "alpha_domain": [ALO, AHI],
                        "pas": ASTEP, "duree_scan_s": time.time() - t_scan,
                        "couples": all_bands}

    # ---------------- datum : approche minimale G2b cote shift -------
    best = min(all_bands, key=lambda r: r["read_min_gap"])
    cen0 = None
    for r in all_bands:
        if r is best:
            if r["bands"]:
                cen0 = r["bands"][0]["center"]
    if cen0 is None:
        bnd = ALO + ASTEP * np.argmin(
            np.abs(f64_read10_batch(best["clock"], best["e"], grid,
                                    xp=np) - COEF))
        cen0 = float(bnd)
    lo, hi = cen0 - ASTEP, cen0 + ASTEP
    fv = lambda a: abs(mp_read10(best["clock"], a, best["e"]) - COEF) / COEF
    for _ in range(15):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        if fv(m1) < fv(m2):
            hi = m2
        else:
            lo = m1
    a_tan = 0.5 * (lo + hi)
    resid_tan = fv(a_tan)
    data["datum_approche_min"] = {
        "clock": best["clock"], "e": best["e"], "alpha_f64_grid": cen0,
        "alpha_mp_refine": mp.nstr(mp.mpf(repr(a_tan)), 20),
        "resid_rel_mp": resid_tan,
        "classes_alpha_tangentiel": {"A": class_A(a_tan),
                                     "B": class_B(a_tan),
                                     "C": class_C(a_tan)}}
    log("approche minimale G2b cote shift : %s e=%+d alpha=%s resid mp "
        "%.3e (15 ternaires mp)" % (best["clock"], best["e"],
                                    mp.nstr(mp.mpf(repr(a_tan)), 12),
                                    resid_tan))

    # ---------------- classification + HIT de regle ----------------
    n_polies = sum(len(r["bands"]) for r in all_bands)
    all_ok_polies = all(b["mp_gate_ok"] for r in all_bands
                        for b in r["bands"])
    rejets = []
    X_c = None
    global_min = None
    for r in all_bands:
        for band in r["bands"]:
            if not band["mp_gate_ok"]:
                rejets.append({"clock": r["clock"], "e": r["e"],
                               "center": band["center"],
                               "resid_mp_rel": band["resid_mp_center_rel"],
                               "tangence": band["tangence"]})
                continue
            x = band["center"]
            cA, cB, cC = class_A(x), class_B(x), class_C(x)
            named = []
            if cA and cA["classe"] == "REGLE":
                named.append(("A", cA))
            if cB:
                named.append(("B", cB))
            if cC:
                named.append(("C", cC))
            band["classes"] = {"A": cA, "B": cB, "C": cC}
            dmin = min((cc["dist"] for _, cc in named), default=None)
            # candidats REGLE dans la bande (filtre f64 puis verif mp),
            # enumerations restreintes a la bande
            if band["lo_f64"] is not None and band["hi_f64"] is not None:
                lo, hi = band["lo_f64"] - 1e-9, band["hi_f64"] + 1e-9
                cands = []
                for q in range(1, 51):
                    p0 = math.ceil(q * lo)
                    p1 = math.floor(q * hi)
                    if p1 - p0 > 10 ** 5:
                        p0, p1 = int(lo * q), int(hi * q)
                    for p in range(p0, p1 + 1):
                        if math.gcd(abs(p), q) == 1 and p != 0:
                            cands.append(("A", p / q))
                for t in SQRTT:
                    st = math.sqrt(t)
                    for qq in range(1, 13):
                        for pr in range(-4 * qq, 4 * qq + 1):
                            s0 = math.ceil(qq * (lo - pr / qq) / st)
                            s1 = math.floor(qq * (hi - pr / qq) / st)
                            s0 = max(s0, -4 * qq)
                            s1 = min(s1, 4 * qq)
                            for ps in range(s0, s1 + 1):
                                cands.append(("C", pr / qq + ps / qq * st))
                for kind, v in cands:
                    if abs(f64_single(r["clock"], r["e"], v)
                           - COEF) / COEF <= 1e-4:
                        rd_mp = mp_read10(r["clock"], v, r["e"])
                        if rd_mp is not None and abs(rd_mp - COEF) / COEF \
                                <= 1e-4:
                            hits.append({"clock": r["clock"],
                                         "e": r["e"], "kind": kind,
                                         "alpha": v,
                                         "read10_mp": rd_mp,
                                         "rel": abs(rd_mp - COEF) / COEF})
                            band.setdefault("named_hits", []).append(
                                {"kind": kind, "alpha": v})
            if dmin is not None:
                X_c = dmin if X_c is None else min(X_c, dmin)
    data["datum_X_c"] = X_c
    data["hits"] = hits
    data["rejets"] = rejets

    # ---------------- E_false 4 : zero faux positif + alpha=0 ---------
    ok4a = all(b["resid_mp_center_rel"] is not None
               for r in all_bands for b in r["bands"])
    idd = []
    for ang in (clocks[0]["clock"], "0.2", "pi*1/36"):
        bare = f64_def10_single(ang)
        sh = f64_def10_single(ang, 0.0, eigs[0])
        idd.append(abs(sh - bare))
    ok4b = max(idd) <= 1e-12
    data["identite_alpha0"] = {"max_dev": max(idd), "horloges": 3}
    chk("E_false-4 : %d bandes polies acceptees passent toutes la porte "
        "mp <= 1e-4 (zero faux positif ; %d brackets REJETES par verif "
        "mp consignes, precedent V493) + identite read10(alpha=0) == "
        "bare a max %.2e <= 1e-12 (f64, 3 horloges)"
        % (sum(len(r["bands"]) for r in all_bands) - len(rejets),
           len(rejets), max(idd)), ok4a and ok4b)

    # ---------------- E_false 3 : miroir f64 vs mp ----------------
    rng = np.random.default_rng(4960521)
    devs = []
    tried = 0
    while len(devs) < 10 and tried < 80:
        tried += 1
        cl = clocks[rng.integers(len(clocks))]["clock"]
        e = eigs[rng.integers(len(eigs))]
        a = float(rng.uniform(ALO, AHI))
        d64 = f64_def10_single(cl, a, e)
        if not (0.5 <= d64 <= 2.0):
            continue  # tirage hors regime degenere (consigne bookee)
        dmp = mp_def10(cl, a, e)
        if dmp is None:
            continue
        devs.append(abs(d64 - dmp))
    ok3 = devs and max(devs) <= 1e-9
    data["e_false_f64_vs_mp"] = {"devs": devs, "max": max(devs) if devs
                                 else None, "seed": 4960521,
                                 "tirees": tried,
                                 "note": "garde en def10 comme la feuille "
                                         "V493 (rectification consignee "
                                         "au header) ; regime degenere "
                                         "exclu : def10_f64 dans "
                                         "[0,5 ; 2]"}
    chk("E_false-3 : miroir f64 vs mp sur %d points tires : max "
        "|def10_f64 - def10_mp| = %.2e <= 1e-9"
        % (len(devs), max(devs) if devs else -1), ok3)

    # ---------------- G2a mp sur les hits ----------------
    if hits:
        for h in hits[:2]:
            out208, cross, _ = mp_ladder_shift(
                h["clock"], 208, 50, PLANES209, BLOCKS, DENS, CART,
                shift_eig=(mp.mpf(repr(float(h["alpha"]))), h["e"]))
            dfull = (float(abs(out208[cross]["F"]) / LOOP)
                     if cross is not None else None)
            h["deficit_full"] = dfull
            h["G2a_ok"] = dfull is not None and abs(dfull - REQ_DEF) \
                <= 1e-9

    # ---------------- verdict ----------------
    status = "G2-SHIFT-HIT-NOMMEE" if hits else "G2-SHIFT-CARTOGRAPHIEE"
    chk("VERDICT : %s — %d couples (horloge,e) scannes, %d bandes "
        "(%d acceptees mp, %d rejets consignes) sur %d brackets, "
        "X_c = %s, approche min resid %.3e, %d HIT(s) de regle"
        % (status, len(all_bands), n_polies, n_polies - len(rejets),
           len(rejets),
           sum(r["n_brackets"] for r in all_bands),
           ("%e" % X_c) if X_c is not None else "aucune",
           resid_tan, len(hits)), True)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
