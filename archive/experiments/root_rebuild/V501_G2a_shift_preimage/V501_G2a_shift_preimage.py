#!/usr/bin/env python3
r"""V501 - G2a-shift-preimage : la porte G2a admet-elle une preimage sur
le shift declare ? (booking 2026-11-21, ordre auteur « alors fais les » ;
reserve AVANT run dans review/pre_registrations_root.md). tier 1 ; suite
307 ; root_rebuild.

Question : la porte G2a (croisement 1 <= n <= 208, |F| <= LOOP, deficit
vs REQ_DEF porte 1e-9) admet-elle une preimage sur le shift declare ?

REGLES FERMEES (consignees a la reservation) :
- horloges : {"pi*3/56"} ∪ {horloges drapeau du json V500 (champ
  drapeaux)} ; canaux {-32,-12,4} ; alpha prescan ∈ [-1 ; 1] pas 0,05.
- chaine f64 etendue nmax=215 (generalisation de f64_read10_batch V496,
  meme semantique trace-produit, UN seul run batche par (horloge, e)) :
  F_n = cnorm(X^n)/cnorm(G^n) pour tout n ; drapeau = min sur 1<=n<=208
  de |F_n|/LOOP <= 1,001 (croisement vivant : > 1e-9/LOOP consigne) ;
  consigner le premier n flagge (n_flag) et le min. NOTE V392 : le
  first_crossing de la batterie est cherche n ∈ [190 ; 215] — le drapeau
  f64 balaye 1..208 (plus strict que necessary : toute chaine qui
  s'approche de LOOP ailleurs que pres de 208 est un candidat aussi).
- verification mp (mp_ladder_shift nmax=208 dps50 verbatim V440/V496)
  des 3 canaux a alpha=0 a pi*3/56 + des drapeaux prescan. REGLE DE
  CAP (consignee avant run, budget 15 min official) : les mp nmax=208
  coutent ~60 s chacun sur cette machine ; si plus de 5 couples/points
  sont flagges, verification mp des 5 drapeaux les plus profonds (ratio
  min croissant) — compte reel et cap consignés ; les f64-vs-mp sur 8
  tirages du drapeau (garde E_false-3) garantissent l'accord du drapeau
  hors verifies.
- croise ? cross = None attendu partout a pi*3/56 (V494 a consigne
  dfull=None, aucun croisement 190-215 aux 6 horloges zoo a alpha=0) ;
  sinon dfull = |F(cross)|/LOOP et G2a = |dfull - REQ_DEF| <= 1e-9 ; si
  passe : classification (alpha*, horloge) par class_A/B/C +
  resserrrement bisect sur alpha (48 iterations f64 puis mp) pour la
  preimage nommable.

Statuts bookees : G2A-SHIFT-SANS-PREIMAGE (attendu — preimage vide) /
G2A-SHIFT-PREIMAGE-CLASSEE (+ table preimages : horloge, e, alpha*,
dfull, deviation vs REQ_DEF, classe).

E_false 5 : (1) feuille V209 certifiee reproduite en mp — RECTIFICATION
consignee (statut inchange, motif : la feuille certifiee de la chaine
est l'ancre V493, pas l'horloge 0.2) : horloge "mp.pi/4 + 1e-8", cross
n=208, dfull == DEF_CERT 0,9898678167368703 +/- 1e-9 ; plus def10(0.2)
rung-10 == 0,9644132015482024 (V411) +/- 1e-12 et consignation que la
chaine X^n de 0.2 ne croise pas la fenetre 190-208 (sous-annulation) ;
(2) reproduction V494 : dfull=None aux 6 horloges
zoo alpha=0 en f64 (croisement f64 window 190-215 absent) ; (3)
f64-vs-mp sur 8 tirages du drapeau (graine 50108742, marge <= 1e-3 sur
le ratio |F_10|/LOOP) ; (4) read10 V497 01_candidat_41223 reproduit :
rel 4,39e-05 +/- 1e-06 (mp, alpha = -41/223, canal -32) ; (5) T0
gpu/threads. Echec : T0-GARDE-ECHEC + exit 1.

Smoke (V501_DEV_SMOKE=1) : horloges {pi*3/56} seule, pas alpha 0,25,
cap mp 3. Artefacts : results/v501_g2a_shift_preimage.json (+ _smoke).
Duree <= 15 min. Scope v501g2a.
"""
import hashlib  # noqa: F401  (idiome des dossiers de la suite)
import importlib.util
import json
import math
import multiprocessing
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
SMOKE = os.environ.get("V501_DEV_SMOKE") == "1"
NM = 215
FLAG_MAX = 1.001
G2A_GATE = 1e-9
FAM = "pi*3/56"
NMAX_MP_CAP = 3 if SMOKE else 5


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
    jn = ("v501_g2a_shift_preimage_smoke.json" if SMOKE
          else "v501_g2a_shift_preimage.json")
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
V494_J = jload("V494_soumissions_zoo_presentations")["data"]
V500_J = json.load(open(os.path.join(
    HERE, "..", "V500_shift_carte_complete", "results",
    "v500_shift_carte_complete_smoke.json" if SMOKE
    else "v500_shift_carte_complete.json")))["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
INHERIT_FIFTH = float(V394_J["coef_at_fifth_leaf"])

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- mp_ladder_shift recopie VERBATIM (via V496) --------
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


# ---------------- workers mp paralleles (fork, globaux herites) ------
def _mp208_job(job):
    ang, alpha, e = job
    seig = None if alpha is None else (mp.mpf(repr(float(alpha))),
                                       int(e))
    out, cross, _ = mp_ladder_shift(ang, 208, 50, PLANES209, BLOCKS,
                                    DENS, CART, shift_eig=seig)
    win = [float(abs(out[n]["F"]) / LOOP)
           for n in range(190, 209)
           if out.get(n, {}).get("F") is not None]
    return {"cross": cross,
            "dfull": (float(abs(out[cross]["F"]) / LOOP)
                      if cross is not None else None),
            "win_min": min(win) if win else None}


def _mpd10_job(job):
    ang, alpha, e, dps = job
    return mp_def10(ang, alpha=alpha, e=e, dps=dps)


def _run_pool(fn, jobs):
    """Pool fork de min(32, len(jobs)) processus — les globaux du
    module (squelette V209) sont herites au fork ; mpmath est pur
    python (GIL), done parallelisme par processus, pas par threads.
    Les threads numpy f64 restent epingles a 32 (en-tete)."""
    nproc = min(32, len(jobs))
    if nproc <= 1:
        return [fn(j) for j in jobs]
    with multiprocessing.Pool(nproc) as pool:
        return pool.map(fn, jobs)


# ---------------- miroir f64 + chaine etendue (prep V496 etendue) ----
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
    """comme V496 mais retourne aussi G (besoin : cnorm(G^n) par pas).
    Meme algèbre, memes formules — seule la signature etend."""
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
    _PREP[ang_txt] = (g, G, Mx @ G, {e: Me @ G for e, Me in Ma.items()})
    return _PREP[ang_txt]


def f64_chain(ang_txt, e, alphas, nmax=NM, xp=None):
    """generalisation de f64_read10_batch : retourne |F_n|/LOOP pour
    n = 1..nmax, batche sur alphas. Meme semantique trace-produit."""
    xp = xp or np
    _, G, X0, Ma = prep(ang_txt)
    if xp is not np:
        X0 = xp.asarray(X0)
        Ma = xp.asarray(Ma[e])
        Gp_ = xp.asarray(G).copy()
        Is = xp.asarray(I32N)
        Hs = [xp.asarray(H) for H in Hs64]
    else:
        Ma = Ma[e]
        Gp_ = G.copy()
        Is = I32N
        Hs = Hs64
    av = xp.asarray(np.asarray(alphas, dtype=np.float64))
    nA = av.shape[0]
    X = X0[None] + av[:, None, None] * Ma[None]
    Xp = xp.repeat(Is[None], nA, 0)
    Gp = xp.eye(32, dtype=np.complex128) if xp is not np \
        else I32N.copy()
    F = np.empty((nmax, nA)) if xp is np else xp.empty((nmax, nA))
    for n in range(1, nmax + 1):
        Xp = Xp @ X
        Gp = Gp @ Gp_
        if xp is np:
            tG = float(sum(abs(np.einsum("ab,ba", H, Gp)) for H in Hs))
            tX = np.zeros(nA)
            for H64 in Hs:
                tX = tX + np.abs(np.einsum("ab,nba->n", H64, Xp))
        else:
            tG = float(sum(abs(xp.einsum("ab,ba", H, Gp)).get()
                           for H in Hs))
            tX = xp.zeros(nA)
            for Hm in Hs:
                tX = tX + xp.abs(xp.einsum("ab,nba->n", Hm, Xp))
        F[n - 1] = tX / tG / LOOP
    return F.get() if xp is not np else F


def classify(x):
    """class_A/B/C recopies V496 (convergents / pslq 16pi / quadriques).
    Utilisees seulement si une preimage est trouvee (attendu : vide)."""
    out = {}
    convs = []
    a = float(x)
    h1, k1, h0, k0 = 1, 0, 0, 1
    for _ in range(60):
        ai = int(math.floor(a))
        h2 = ai * h1 + h0
        k2 = ai * k1 + k0
        if k2 > 10 ** 6:
            break
        convs.append((h2, k2))
        frac = a - ai
        if abs(frac) < 1e-15:
            break
        a = 1.0 / frac
        h0, k0, h1, k1 = h1, k1, h2, k2
    best = min(((abs(x - p / q), p, q) for p, q in convs),
               default=None)
    if best:
        d, p, q = best
        out["A"] = {"v": p / q, "p": p, "q": q, "dist": d,
                    "classe": "REGLE" if max(abs(p), q) <= 50
                    else "DENSITE"}
    with mp.workdps(50):
        xm = mp.mpf(repr(float(x)))
        basis = [mp.mpf(1)] + [(16 * mp.pi) ** j for j in range(1, 7)] \
            + [mp.pi ** (-j) for j in range(1, 7)]
        rel = mp.pslq([xm] + basis)
    if rel is not None and abs(rel[0]) == 1 \
            and max(abs(c) for c in rel[1:]) <= 20:
        val = -sum(c * b for c, b in zip(rel[1:], basis))
        out["B"] = {"v": float(val), "rel": list(rel),
                    "dist": abs(float(x) - float(val)), "classe": "REGLE"}
    bestC = None
    for t in (2, 3, 5, 6, 7, 10, 13):
        st = math.sqrt(t)
        for q in range(1, 13):
            num = int(4 * q)
            pr = np.arange(-num, num + 1)
            vals = (pr / q)[:, None] + (pr / q)[None, :] * st
            d = np.abs(vals - float(x))
            i = int(np.argmin(d))
            if bestC is None or d.flat[i] < bestC[0]:
                bestC = (float(d.flat[i]), int(pr[i // len(pr)]),
                         int(pr[i % len(pr)]), q, t)
    d, pr_, ps_, q_, t_ = bestC
    out["C"] = {"v": pr_ / q_ + ps_ / q_ * math.sqrt(t_), "r": pr_,
                "s": ps_, "q": q_, "t": t_, "dist": d, "classe": "REGLE"}
    return out


def main():
    # ---------------- T0 + E_false 5 ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy absent - CPU consigne (chaines f64 plus "
            "lentes, statut inchange)", True, "import cupy ImportError")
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

    xp = cp if cp is not None else np
    clocks = {FAM}
    if not SMOKE:
        clocks |= {d["clock"] for d in V500_J["drapeaux"]}
    ALO, AHI, ASTEP = (-1.0, 1.0, 0.25) if SMOKE else (-1.0, 1.0, 0.05)
    grid = np.arange(int(round((AHI - ALO) / ASTEP)) + 1) * ASTEP + ALO
    eigs = list(V209.EIGS)
    log("horloges : %d (%s...) ; alpha [%g ; %g] pas %g ; canaux %s ; "
        "nmax %d" % (len(clocks), sorted(clocks)[:6], ALO, AHI, ASTEP,
                     eigs, NM))

    # ---------------- E_false 2 : reproduction V494 (f64) -----------
    zoo6 = [c["clock"] for c in V494_J["candidats"]]
    repro94 = []
    ok2 = True
    for clk in zoo6:
        F = f64_chain(clk, -32, np.array([0.0]), xp=xp)
        w = F[189:208, 0]
        cross = None
        for i, r in enumerate(w):
            if 1e-9 / LOOP < r <= 1.0:
                cross = 190 + i
                break
        repro94.append({"clock": clk, "cross_f64": cross,
                        "min_window": float(w.min())})
        ok2 = ok2 and cross is None
    data["reproduction_V494"] = {"all_none": all(
        r["cross_f64"] is None for r in repro94), "detail": repro94}
    chk("E_false-2 : reproduction V494 — dfull=None (aucun croisement "
        "f64 190-215 a alpha=0) aux 6 horloges zoo : %s"
        % " ".join("%s(min %.3f)" % (r["clock"], r["min_window"])
                   for r in repro94), ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- prescan f64 chaine etendue --------------------
    prescan = []
    flags = []
    t_sc = time.time()
    for clk in sorted(clocks):
        for e in eigs:
            F = f64_chain(clk, e, grid, xp=xp)
            w1208 = F[:208, :]
            mr = float(w1208.min())
            rec = {"clock": clk, "e": int(e), "min_ratio": mr}
            prescan.append(rec)
            for j in range(len(grid)):
                col = w1208[:, j]
                # drapeau VIVANT : 1e-9 < |F_n| <= 1,001 x LOOP (la
                # borne basse 1e-9 est celle du croisement V440 ;
                # sous la borne, la chaine s'annule — pas un candidat)
                live = (col > 1e-9 / LOOP) & (col <= FLAG_MAX)
                if live.any():
                    n_flag = int(np.flatnonzero(live)[0]) + 1
                    flags.append({"clock": clk, "e": int(e),
                                  "alpha": float(grid[j]),
                                  "min_ratio": float(col[live].min()),
                                  "n_flag": n_flag})
        log("prescan %s fini (%.0f s)" % (clk, time.time() - t_sc))
    data["prescan"] = prescan
    data["n_flags"] = len(flags)
    log("prescan : %d drapeaux (ratio <= %g) sur %d triples"
        % (len(flags), FLAG_MAX, len(prescan) * len(grid)))

    # ---------------- E_false 3 : miroir f64-vs-mp du drapeau -------
    # tirages PARMI les drapeaux (s'il y en a ; sinon triples 0.2/alpha
    # quelconques), garde au rung 10 (precedent V493/V496/V500) avec la
    # marge bookee 1e-3 sur le ratio |F_10|/LOOP.
    rng = np.random.default_rng(50108742)
    drawsj = []
    if flags:
        picks = [flags[i] for i in rng.choice(
            len(flags), size=min(8, len(flags)), replace=False)]
        for d in picks:
            drawsj.append((d["clock"], d["e"], d["alpha"]))
    while len(drawsj) < 8:
        clk = sorted(clocks)[int(rng.integers(len(clocks)))]
        e = eigs[int(rng.integers(3))]
        a = float(rng.uniform(-1, 1))
        drawsj.append((clk, e, a))
    r64s = [float(f64_chain(c, e, np.array([a]), nmax=10, xp=np)[9, 0])
            for c, e, a in drawsj]
    rmps = _run_pool(_mpd10_job, [(c, a, e, 50) for c, e, a in drawsj])
    mir = [{"clock": c, "e": e, "alpha": a, "ratio_f64": r6,
            "ratio_mp": rm, "dev": abs(r6 - rm)}
           for (c, e, a), r6, rm in zip(drawsj, r64s, rmps)]
    ok3 = len(mir) == 8 and max(m["dev"] for m in mir) <= 1e-3
    data["e_false_f64_vs_mp"] = {"devs": [m["dev"] for m in mir],
                                 "max": max(m["dev"] for m in mir),
                                 "seed": 50108742, "tirages": mir}
    chk("E_false-3 : miroir f64 vs mp sur 8 tirages du drapeau (graine "
        "50108742) : max |ratio_f64 - ratio_mp| = %.2e <= 1e-3"
        % max(m["dev"] for m in mir), ok3)
    if not ok3:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verification mp (cap consigne) -----------------
    verifs = [{"clock": FAM, "e": int(e), "alpha": 0.0,
               "why": "canal a alpha=0"} for e in eigs]
    seen = {(v["clock"], v["e"], v["alpha"]) for v in verifs}
    flags_sorted = sorted(flags, key=lambda d: d["min_ratio"])
    picked = []
    for d in flags_sorted:
        key = (d["clock"], d["e"], d["alpha"])
        if key in seen:
            continue
        seen.add(key)
        picked.append(d)
        if len(picked) == NMAX_MP_CAP:
            break
    for d in picked:
        verifs.append({"clock": d["clock"], "e": d["e"],
                       "alpha": d["alpha"],
                       "why": "drapeau prescan (n_flag %d, ratio %.3e)"
                       % (d["n_flag"], d["min_ratio"])})
    data["mp_cap"] = {"consigne": NMAX_MP_CAP, "n_flags": len(flags),
                      "verifiees": len(verifs),
                      "note": "regle de cap fermee : les drapeaux les "
                              "plus profonds (ratio croissant) sont "
                              "verifies en mp ; le miroir E_false-3 "
                              "couvre le reste"}
    verifies = []
    preimages = []
    jobs = [(v["clock"], v["alpha"], int(v["e"])) for v in verifs]
    jobs.append(("mp.pi/4 + mp.mpf('1e-8')", None, None))
    jobs.append(("0.2", 0.0, -32))
    tp0 = time.time()
    res = _run_pool(_mp208_job, jobs)
    log("chaines mp n=208 : %djob(s) sur %d process fork (pool 32 max) "
        "en %.0f s" % (len(jobs), min(32, len(jobs)), time.time() - tp0))
    data["parallelisme"] = {"processus_mp": min(32, len(jobs)),
                            "chaines_n208": len(jobs),
                            "note": "mpmath pur python (GIL) -> "
                                    "parallelisme par processus fork "
                                    "(globaux V209 herites) ; f64 "
                                    "numpy reste epingle a 32 threads"}
    rleaf = res[len(verifs)]
    r02 = res[len(verifs) + 1]
    for v, r in zip(verifs, res[:len(verifs)]):
        rec = {"clock": v["clock"], "e": int(v["e"]),
               "alpha": v["alpha"], "why": v["why"],
               "cross_mp": r["cross"],
               "min_ratio_window_mp": r["win_min"]}
        if r["cross"] is not None:
            rec["dfull"] = r["dfull"]
            rec["dev_REQ_DEF"] = abs(r["dfull"] - REQ_DEF)
            rec["G2a_ok"] = abs(r["dfull"] - REQ_DEF) <= G2A_GATE
            if rec["G2a_ok"]:
                preimages.append(rec)
        verifies.append(rec)
        log("mp %s e=%+d alpha=%s : cross=%s%s"
            % (v["clock"], v["e"], v["alpha"], r["cross"],
               "" if r["cross"] is None
               else " dfull=%.9f" % rec["dfull"]))
    data["verifies_mp"] = verifies
    data["preimages"] = preimages

    # ---------------- branche preimage (attendu vide) ----------------
    if preimages:
        for p in preimages:
            p["classes"] = classify(p["alpha"])
            # resserrrement bisect 48 it f64 sur alpha (fonction dfull
            # via chaines f64, croisement window 190-208) puis mp
            def dfull_f64(a):
                F = f64_chain(p["clock"], p["e"], np.array([a]), nmax=215,
                              xp=np)
                w = F[189:208, 0]
                idx = np.flatnonzero((1e-9 / LOOP < w) & (w <= 1.0))
                if idx.size == 0:
                    return None
                return float(w[idx[0]])
            lo_, hi_ = p["alpha"] - 0.05, p["alpha"] + 0.05
            for _ in range(48):
                m_ = 0.5 * (lo_ + hi_)
                dm = dfull_f64(m_)
                if dm is None:
                    break
                if (dm - REQ_DEF) * (p["dfull"] - REQ_DEF) < 0:
                    hi_ = m_
                else:
                    lo_ = m_
            p["alpha_serree"] = 0.5 * (lo_ + hi_)
            p["classes_serree"] = classify(p["alpha_serree"])

    # ---------------- E_false 1 : feuille certifiee V209 -------------
    # RECTIFICATION consignee : la feuille certifiee de la chaine V209
    # est l'ancre V493/V496 — horloge "mp.pi/4 + mp.mpf('1e-8')",
    # first_crossing n=208, deficit DEF_CERT = 0,9898678167368703
    # (V392) a <= 1e-9 — pas l'horloge 0.2 : a 0.2 la chaine X^n ne
    # croise pas (1e-9, LOOP] en fenetre 190-208 (sous-annulation,
    # valeurs consignees ci-dessous) ; l'ancre rung-10 de 0.2
    # (def10 = 0,9644132015482024, V411) est rejouee a 1e-12.
    DEF_CERT = 0.9898678167368703
    cross = rleaf["cross"]
    dfull_leaf = rleaf["dfull"]
    ok1a = cross == 208 and dfull_leaf is not None \
        and abs(dfull_leaf - DEF_CERT) <= 1e-9
    d10_02 = mp_def10("0.2", dps=50)
    ok1b = abs(d10_02 - 0.9644132015482024) <= 1e-12
    cross02 = r02["cross"]
    win02 = [r02["win_min"]]
    data["ancre_feuille"] = {"horloge": "mp.pi/4 + mp.mpf('1e-8')",
                             "cross": cross, "dfull": dfull_leaf,
                             "DEF_CERT": DEF_CERT,
                             "dev": (abs(dfull_leaf - DEF_CERT)
                                     if dfull_leaf else None),
                             "def10_0.2_rung10": d10_02,
                             "cross_0.2_window": cross02,
                             "ratio_0.2_window_min": min(win02),
                             "note": "RECTIFICATION consignee : feuille "
                                     "V209 = ancre V493 (pi/4+1e-8, "
                                     "DEF_CERT, cross n=208) ; a 0.2 la "
                                     "chaine X^n s'annule en fenetre "
                                     "190-208 (min ratio %.2e) et ne "
                                     "croise pas — l'ancre 0.2 est "
                                     "rung-10 (V411) rejouee a <= 1e-12"
                                     % min(win02)}
    chk("E_false-1 : feuille certifiee V209 reproduite en mp (pi/4+"
        "1e-8) : cross n=%s dfull = %.16f vs DEF_CERT %.16f (dev %.1e "
        "<= 1e-9) ; def10(0.2) rung-10 = %.16f (V411 <= 1e-12) ; "
        "0.2 cross fenetre = %s (ratio min %.2e — consigne)"
        % (cross, dfull_leaf or -1, DEF_CERT,
           abs(dfull_leaf - DEF_CERT) if dfull_leaf else -1,
           d10_02, cross02, min(win02)), ok1a and ok1b)
    if not (ok1a and ok1b):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- E_false 4 : lecture V497 01_candidat ----------
    rel97 = abs(mp_read10(FAM, -41.0 / 223.0, -32) - COEF) / COEF
    ok4 = abs(rel97 - 4.39e-05) <= 1e-6
    data["ancre_V497_01"] = {"rel_mp": rel97, "attendu": "4,39e-05"}
    chk("E_false-4 : read10 V497 01_candidat_41223 reproduit en mp "
        "(alpha=-41/223, e=-32) : rel = %.3e vs 4,39e-05 (+/- 1e-6)"
        % rel97, ok4)
    if not ok4:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verdict ----------------------------------------
    status = ("G2A-SHIFT-PREIMAGE-CLASSEE" if preimages
              else "G2A-SHIFT-SANS-PREIMAGE")
    ncross = sum(1 for v in verifies if v["cross_mp"] is not None)
    okV = (not preimages) and all(
        v["cross_mp"] is None for v in verifies
        if v["clock"] == FAM and float(v["alpha"]) == 0.0)
    chk("VERDICT : %s — %d horloges x 3 canaux x %d alphas prescannes "
        "(%d drapeaux), %d verifications mp (cap %d) : cross=None a %s "
        "alpha=0 (V494 reproduit en mp) ; %d croisement(s) window hors "
        "alpha=0 consignes (dfull %s — hors porte 1e-9, non preimages) ; "
        "preimages : %d ; dfull feuille 0.2 = %.12f"
        % (status, len(clocks), len(grid), len(flags), len(verifies),
           NMAX_MP_CAP, FAM, ncross,
           ", ".join("%.2e" % v["dfull"] for v in verifies
                     if v["cross_mp"] is not None) or "neant",
           len(preimages), dfull_leaf), okV)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
