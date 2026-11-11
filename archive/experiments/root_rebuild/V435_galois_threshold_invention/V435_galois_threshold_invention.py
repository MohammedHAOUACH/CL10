#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V435 header slice (V424 machinery verbatim: V407 module import,
clocks, fmat, contentf/normcell; V429 pairs + certified face data +
closure replay basis_mats) (booked BEFORE implementation in
review/pre_registrations_root.md, "V435_galois_threshold_invention";
tier 1; category root_rebuild; suite 302; campagne
INVENTION-DE-L-INGREDIENT : premiere construction INVENTEE, non
cartee V430-V433).

THE INVENTION: the certified Q(sqrt5) field of the corpus carries a
NON-TRIVIAL automorphism sigma : sqrt5 -> -sqrt5, which swaps the
certified C5/C5' face classes - the ONLY certified structure never
scanned. Two legs: (A) MIXED CONTENT reading functional: the V424/
V431 content functional (weights Rpk[f][k]) is replayed with the
EXACT blended weights BLD(theta, f) = (1-theta) R_face(f) + theta
sigma(R_face(f)) in the CFIELD exact pairs; theta in the canonical
exact pool {1/2, 1/phi, 1/phi^2, 1/sqrt5, 1/3, 1/6, 1} (AUCUN
cadran), doubling as the kappa coupling of the certified V431
operator X = Bhat (x) I36 + theta . I8 (x) Mhat (3 clocks x 13
fields x 7 theta = 273 chains, same rho_X guard / d10 leg / mp50
candidate extension <= 12 as V431). V429 rigidity argument
(CONSIGNEE): sigma acts on the READING functional, not on the
algebra (Bhat, Mhat, X keep their certified forms). (B) GALOIS
SPECTRAL THRESHOLD: for A in {KE, KS, KA} (I omitted: sigma-
trivial), invertible en exact (sinon consignee), S_A(m) =
tr((A^-1)^m) in exact pairs, m = 2..6 (coupe m dans {2,4} si > 600 s,
consignee); delta_A(m) = S_A(m) - sigma S_A(m) = (0, 2 b sqrt5);
multipliers T = exp(-alpha delta) at dps50 (guard |alpha delta| <=
5), alpha in the canonical {1/2, 1/3, 1/6, 1/phi, 1/phi^2, 1/sqrt5};
singles + products of two + inverses (dedup 12 dec, cap 4186)
applied to the STORED kappa=0 ladder readouts of the ALREADY-CREATED
V432 JSON ONLY (landscape_1_NMAX["10"] and d10; AUCUN recompute des
grilles V431/V432/V433 - JSON relus). rel = abs(v-t)/abs(t) verbatim
V432, five OPEN V419 targets, door 1e-9, NEAR 5e-4 (jambe A, leg
d10 bookee only). Booked chances: leg A 273 chains -> <= 1e-1 per
cible; leg B <= 4186 x 108 x 10 ~ 4.5e6 tests -> <= 1e-2 per cible.
Escalade reservee: hit <= 1e-9 -> the V434_ingredient_tribunal
dossier MUST be BOOKed BEFORE any tribunal measure; this dossier
consigne and stops before any claim. Verdicts booked:
THRESH-GALOIS-READ-<cible> / THRESH-GALOIS-NEAR-<cible> /
THRESH-GALOIS-MAP (the certified C5/C5' content average and the
Galois spectral threshold do not read the door at rung 10). GPU
optional: CL10_V435_GPU=1 + CUDA_VISIBLE_DEVICES=1 (the corpus
chooser stands down before CUDA_VISIBLE_DEVICES, cl10/engine.py
l. 69); fallback numpy consigne "GPU immotive".
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

import numpy as np  # noqa: E402
import importlib.util  # noqa: E402
from cl10 import pentengine as PENT  # noqa: E402

_spec407 = importlib.util.spec_from_file_location(
    "V407mod", os.path.join(ROOT, "archive", "experiments",
                            "root_rebuild",
                            "V407_paritymix_step_ladder",
                            "V407_paritymix_step_ladder.py"))
V407m = importlib.util.module_from_spec(_spec407)
_spec407.loader.exec_module(V407m)
CLOCKZ = {"pi/4+1e-8": math.pi / 4 + 1e-8, "pi/4": math.pi / 4,
          "1/5": 0.2}
CLOCKART = {"pi/4+1e-8": "pi4_p1em8", "pi/4": "pi4", "1/5": "p1em5"}
LOOPF = V407m.LOOP

mp.mp.dps = 60
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


# GPU (jambe A rung-loop only), probe pattern recopiee de
# cl10/engine.py:89-107 (_try_cupy : probe memoire + matmul + inv).
# CUDA_VISIBLE_DEVICES always wins - the corpus chooser (_pick_gpu,
# cl10/engine.py l. 69) stands down before it, and cupy binds to the
# visible card.
USE_GPU = False
if os.environ.get("CL10_V435_GPU") == "1":
    try:
        import cupy as cp
        _p = cp.empty(4096, dtype=cp.float64)
        cp.add(_p[:1], _p[1:2])
        del _p
        _m = cp.eye(64, dtype=cp.complex128)
        cp.matmul(_m, _m)
        _m = cp.linalg.inv(_m)
        del _m
        USE_GPU = True
    except Exception:
        USE_GPU = False
log("backend float64: %s" % ("cupy" if USE_GPU else
                             "numpy (GPU immotive)"))
data["gpu_backend"] = "cupy" if USE_GPU else "numpy (GPU immotive)"


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V435_galois_threshold_invention", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "la moyenne certifiee C5/C5' du contenu "
                       "(fonctionnel de contenu V424 rejoue avec les "
                       "poids exacts melanges BLD(theta,f) = (1-theta) "
                       "R_face + theta sigma(R_face), 273 chaines "
                       "couplees theta du V431 operateur certifie) et "
                       "le multiplicateur de seuil spectral de Galois "
                       "exp(-alpha (S_A(m) - sigma S_A(m))) applique "
                       "aux readouts kappa=0 stockes du JSON V432 "
                       "(JSON relus, aucun recompute) ne lisent la "
                       "porte rung-10 des cinq cibles OPEN V419"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v435_galois_threshold_invention.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- Q(sqrt5) pairs (V429 slice verbatim) ----------------
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pneg(x):
    return (-x[0], -x[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def pscale(x, c):
    return (x[0] * c, x[1] * c)


def pstr(x):
    return "(%s, %s)" % (x[0], x[1])


def psum(it):
    acc = Z
    for e in it:
        acc = padd(acc, e)
    return acc


def fm(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def pm2mp(p):
    return fm(p[0]) + fm(p[1]) * SQ5


def er_pair(x):
    if abs(x) < mp.mpf(10) ** -40:
        return Z
    r = mp.pslq([mp.mpf(1), SQ5, x], tol=1e-40, maxcoeff=10 ** 4)
    if not r or r[2] == 0:
        return None
    pr = (Fraction(-r[0], r[2]), Fraction(-r[1], r[2]))
    if abs(pm2mp(pr) - x) > mp.mpf(10) ** -30:
        return None
    return pr


N = 36


def mm(A, B):
    out = []
    for i in range(len(A)):
        row = []
        for j in range(len(B[0])):
            acc = Z
            for k in range(len(B)):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


# ---------------- certified face data (V429 slice verbatim) --------
vs, edges30 = PENT.face_geometry()
PHI = (Fraction(1, 2), Fraction(1, 2))


def normpair(u):
    out = []
    for a in range(3):
        e = er_pair(mp.mpf(vs[u][a]))
        assert e is not None
        out.append(e)
    return out


NRM = [normpair(u) for u in range(12)]
normsq = [psum(pmul(x, x) for x in nrmv) for nrmv in NRM]
assert all(s == normsq[0] for s in normsq)
PINV = pdiv(ONE, normsq[0])


def dotdir(u, v):
    raw = psum(pmul(a, b) for a, b in zip(NRM[u], NRM[v]))
    return pmul(raw, PINV)


DOT = [[dotdir(u, v) for v in range(12)] for u in range(12)]
NEG_INV5 = (Z[0], Fraction(-1, 5))
POS_INV5 = (Z[0], Fraction(1, 5))
MONE = (Fraction(-1), Fraction(0))
cl_edge = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == POS_INV5]
cl_star = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == NEG_INV5]
cl_anti = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == MONE]
if not chk("FD-i: exact direction classes 60 edge / 60 star / 12 "
           "antipodal ordered pairs, dots in {+1/sqrt5, -1/sqrt5, -1}",
           len(cl_edge) == 60 and len(cl_star) == 60
           and len(cl_anti) == 12
           and len(cl_edge) + len(cl_star) + len(cl_anti) == 132,
           "%d/%d/%d" % (len(cl_edge), len(cl_star), len(cl_anti))):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)
if not chk("FD-ii: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)


def build_field(pairs, kind="rodrigues"):
    M = [[Z for _ in range(N)] for _ in range(N)]
    for (u, v) in pairs:
        if kind == "rodrigues":
            R, _ = PENT._rodriques(PENT._unit(vs[u]), PENT._unit(vs[v]))
            for i in range(3):
                for j in range(3):
                    ex = er_pair(mp.mpf(R[i][j]))
                    assert ex is not None
                    M[3 * u + i][3 * v + j] = ex
        else:
            for i in range(3):
                M[3 * u + i][3 * v + i] = ONE
    return M


Kp = build_field(
    [(u, v) for e in edges30 for (u, v) in ((e[0], e[1]), (e[1], e[0]))],
    "rodrigues")
KS = build_field(cl_star, "rodrigues")
KA = build_field(cl_anti, "perm")


def rot_face_pair(f):
    n = [pm2mp(x) for x in NRM[f]]
    n2 = pm2mp(normsq[f])
    th = 2 * mp.pi / 5
    cc, ss = mp.cos(th), mp.sin(th)
    sq = mp.sqrt(n2)
    cross = {(0, 1): -n[2] / sq, (1, 0): n[2] / sq,
             (0, 2): n[1] / sq, (2, 0): -n[1] / sq,
             (1, 2): -n[0] / sq, (2, 1): n[0] / sq}
    R = [[cc * ((1 if i == j else 0) - n[i] * n[j] / n2)
          + n[i] * n[j] / n2 + ss * cross.get((i, j), mp.mpf(0))
          for j in range(3)] for i in range(3)]
    P = [[er_pair(R[i][j]) for j in range(3)] for i in range(3)]
    for row in P:
        for e in row:
            assert e is not None, "face C5 rotation entry not in Q(sqrt5)"
    return P


CFIELD = [[Z for _ in range(N)] for _ in range(N)]
for f in range(12):
    Q = rot_face_pair(f)
    for i in range(3):
        for j in range(3):
            CFIELD[3 * f + i][3 * f + j] = Q[i][j]

# ---------------- closure replay: the 13 certified basis fields ----
# (V429 tranche verbatim: BasisField, BASG, words depth 2..5,
# basis_mats; the V429 projector-membership leg is not exercised
# here - V431 uses the basis as OPERANDS, consigned deviation)
def flat(A):
    return [A[i][j] for i in range(N) for j in range(N)]


VEC = N * N


class BasisField:
    def __init__(self):
        self.rows = []
        self.dim = 0

    def reduce(self, v):
        for pc, row, _ in self.rows:
            c = v[pc]
            if c != Z:
                f = c
                v = [psub(a, pmul(f, b)) for a, b in zip(v, row)]
        piv = next((i for i in range(VEC) if v[i] != Z), None)
        if piv is None:
            return None, v
        inv = pdiv(ONE, v[piv])
        v = [pmul(e, inv) for e in v]
        return piv, v

    def add(self, v, origin):
        piv, r = self.reduce(v)
        if piv is None:
            return None
        self.rows.append((piv, r, origin))
        self.dim += 1
        return r


def unflat(v):
    return [[v[i * N + j] for j in range(N)] for i in range(N)]


BASG = {"KE": Kp, "KS": KS, "KA": KA,
        "I": [[(ONE if i == j else Z) for j in range(N)]
              for i in range(N)]}
bf = BasisField()
basis_names = []
basis_mats = {}
raw_mats = {}
for nm in ("I", "KE", "KS", "KA"):
    r = bf.add(flat(BASG[nm]), nm)
    if r is not None:
        basis_names.append(nm)
        raw_mats[nm] = BASG[nm]
        basis_mats[nm] = unflat(r)
words = [("KE",), ("KS",), ("KA",)]
for depth in range(2, 5):
    neww = []
    for w in words:
        for g in ("KE", "KS", "KA"):
            w2 = w + (g,)
            Mm = basis_mats[w2[0]]
            for g2 in w2[1:]:
                Mm = mm(Mm, basis_mats[g2])
            nm = "*".join(w2)
            r = bf.add(flat(Mm), nm)
            if r is not None:
                Mr = raw_mats[w2[0]]
                for g2 in w2[1:]:
                    Mr = mm(Mr, BASG[g2])
                basis_names.append(nm)
                raw_mats[nm] = Mr
                basis_mats[nm] = unflat(r)
                neww.append(w2)
    words.extend(neww)
FUS_DIM = bf.dim


def coords_in_basis(M):
    ok, v = bf.reduce(flat(M))
    if ok is not None:
        return None
    coef = {}
    resid = flat(M)[:]
    for pc, row, nm in bf.rows:
        c = resid[pc]
        if c != Z:
            coef[nm] = padd(coef.get(nm, Z), c)
            resid = [psub(a, pmul(c, b)) for a, b in zip(resid, row)]
    if any(e != Z for e in resid):
        return None
    return coef


v421 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V421_golden_cell_superstructure_closure", "results",
    "v421_golden_cell_superstructure_closure.json")))
d421 = v421["data"]
okdim = FUS_DIM == d421["P2_dim"] == 13
okred = True
for k, v in d421["P2_reductions"].items():
    a, b = k.split("*")
    c = coords_in_basis(mm(raw_mats[a], raw_mats[b]))
    if c is None or {bn: pstr(cv) for bn, cv in c.items()} != v:
        okred = False
        break
if not chk("T0-basis: closure replayed from zero - dim %d == V421, "
           "the 6 generator reductions pair-by-pair vs the V421 "
           "JSON artifact" % FUS_DIM, okdim and okred,
           "names=%s" % basis_names):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)

# ---------------- cibles: the five OPEN V419 targets (V428 loader) --
v419 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V419_golden_cell_constant_archaeology", "results",
    "v419_golden_cell_constant_archaeology.json")))
TARGETS = {}
for k, v in v419["data"]["targets"].items():
    if v[1] == "OPEN":
        TARGETS[k] = mp.mpf(v[0])
if not chk("T0-targets: the five OPEN targets read verbatim from "
           "the V419 artifact (%s)" % sorted(TARGETS),
           len(TARGETS) == 5):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)
data["booked_chance_legA_per_cible"] = \
    "273 chaines -> <= 1e-1 par cible (booking V435)"
data["booked_chance_legB_per_cible"] = \
    "<= 4186 x 108 x 10 ~ 4,5e6 tests -> <= 1e-2 par cible " \
    "(booking V435)"
data["suite"] = 302
data["LOOPF"] = repr(LOOPF)

# ---------------- V424 float machinery + INVENTION (jambe A) --------
def fmat(A):
    return np.array([[float(pm2mp(e)) for e in row] for row in A],
                    dtype=np.complex128)


# --- jambe A: the Galois-mixed content weights. sigma : sqrt5 ->
# -sqrt5 swaps the certified C5/C5' face classes; the content
# functional V424 (V431 l. 440) is replayed with the EXACT blended
# weights BLD(theta, f) = (1-theta) R_face(f) + theta sigma(R_face(f))
# in the CFIELD exact pairs (V431 l. 283-288). theta pool canonique
# exact, AUCUN cadran. V429 rigidity: the rigidity bears on the
# algebre (Bhat, Mhat, X); BLD is a weight of READING, not a
# deformation of the algebre - consigne dans le dossier.
def psig(P):                     # sigma: sqrt5 -> -sqrt5 sur une paire
    return (P[0], -P[1])


FR = Fraction
THETA = {"1/2": (FR(1, 2), FR(0)), "1/phi": (FR(-1, 2), FR(1, 2)),
         "1/phi^2": (FR(3, 2), FR(-1, 2)), "1/sqrt5": (FR(0), FR(1, 5)),
         "1/3": (FR(1, 3), FR(0)), "1/6": (FR(1, 6), FR(0)),
         "1": ONE}
THETA0 = Z                       # control blend theta = 0 (identity)
THETA_F = {k: float(pm2mp(v)) for k, v in THETA.items()}
data["theta_pool_pairs"] = {k: pstr(v) for k, v in THETA.items()}
data["theta_pool_float"] = THETA_F


def blend3(th, f):               # 3x3 exact (1-th)R + th sigma(R)
    return [[psub(pmul(psub(ONE, th), CFIELD[3 * f + i][3 * f + j]),
                  pmul(th, psig(CFIELD[3 * f + i][3 * f + j])))
             for j in range(3)] for i in range(3)]


def matpow_pair(M, k):           # puissance k <= 4 par mult 3x3 exactes
    out = [[(ONE if i == j else Z) for j in range(3)] for i in range(3)]
    for _ in range(k):
        out = mm(out, M)
    return out


# consigne: sigma bouge reellement les poids (sigma non trivial sur
# les faces C5) - max |R - sigma R| sur les 12 blocs CFIELD
_sigdev = max(abs(pm2mp(psub(CFIELD[3 * f + i][3 * f + j],
                              psig(CFIELD[3 * f + i][3 * f + j]))))
              for f in range(12) for i in range(3) for j in range(3))
data["blend_sigma_max_entry_dev"] = mp.nstr(_sigdev, 8)

# BLENDP[theta] = 12 faces x 5 puissances exactes (k = 0..4), construit
# UNE fois par theta hors boucle de rung (7 x 12 x 5 matrices, cout
# negligeable - booking); RpkmF = la meme chose en float64 (fmat).
BLENDP = {}
RpkmF = {}
for _tl, _th in list(THETA.items()) + [("0", THETA0)]:
    BLENDP[_tl] = [[matpow_pair(blend3(_th, f), k) for k in range(5)]
                   for f in range(12)]
    RpkmF[_tl] = [[fmat(P) for P in pows] for pows in BLENDP[_tl]]


def contentf_blend(M, Rpkm):     # contentf V431 verbatim, Rpk -> Rpkm
    tot = 0.0
    for k in range(5):
        acc = 0.0 + 0.0j
        for f in range(12):
            acc += np.trace(Rpkm[f][k]
                            @ M[3 * f:3 * f + 3, 3 * f:3 * f + 3])
        tot += abs(acc)
    return tot


def normcell_blend(M, Rpkm):     # normcell V424/V431 verbatim
    tot = 0.0
    for a in range(8):
        for b in range(8):
            tot += contentf_blend(
                M[36 * a:36 * a + 36, 36 * b:36 * b + 36], Rpkm)
    return tot


def ladder_F(X, Rpkm, nmax):
    """F_n = normcell(X^{2n}) / normcell(X^n), n = 1..nmax. Float
    rung-loop V431 verbatim; si USE_GPU, les deux matmuls 288x288
    montent sur la carte (un transfert aller-retour par rung - les
    60 macros 3x3 de normcell/contentf restent numpy, pattern
    cl10/engine.py)."""
    Xp = np.eye(288, dtype=np.complex128)
    Xq = X @ X
    Xqp = np.eye(288, dtype=np.complex128)
    if USE_GPU:
        Xg = cp.asarray(X)
        Xqg = cp.asarray(Xq)
    Fs = {}
    for n in range(1, nmax + 1):
        if USE_GPU:
            Xp = cp.asnumpy(cp.asarray(Xp) @ Xg)
            Xqp = cp.asnumpy(cp.asarray(Xqp) @ Xqg)
        else:
            Xp = Xp @ X
            Xqp = Xqp @ Xq
        den = normcell_blend(Xp, Rpkm)
        num = normcell_blend(Xqp, Rpkm)
        F = (float(num / den) if den > 1e-250 else float("inf"))
        Fs[n] = F
    return Fs


# ---------------- T0: the 3 booked clocks replayed through Bq ------
clocks = {}
for cname in CLOCKZ:
    gz = CLOCKZ[cname]
    Be = V407m.Bq(np.array([gz] * 3), gz)
    rhoB = float(np.max(np.abs(np.linalg.eigvals(Be))))
    clocks[cname] = {"gz": gz, "B": Be / rhoB, "rho_B": rhoB}
    log("clock %s: Bq replayed, rho(B) = %.14f, dev from 1 %.2e"
        % (cname, rhoB, abs(rhoB - 1.0)))
okcl = (all(abs(c["rho_B"] - 1.0) <= 1e-9 for c in clocks.values())
        and all(c["B"].shape == (8, 8) for c in clocks.values())
        and len(clocks) == 3)
if not chk("T0-clocks: the 3 booked V407 clocks replayed through "
           "V407m.Bq (8x8), rhos consigned, all |rho-1| <= 1e-9",
           okcl):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)

# ---------------- T0: the 13 certified basis fields, rhos consignés -
bases = {}
zero_rho = []
for nm in basis_names:
    Mf = fmat(basis_mats[nm])
    rhoM = float(np.max(np.abs(np.linalg.eigvals(Mf))))
    bases[nm] = {"M": Mf / rhoM if rhoM > 0 else Mf, "rho_M": rhoM}
    if rhoM == 0.0:
        zero_rho.append(nm)
    log("basis field %s: rho(M) = %.14f" % (nm, rhoM))
okb = all(nm in bases for nm in basis_names) and len(bases) == 13
data["basis_operands_ok"] = bool(okb and len(basis_names) == 13)
data["basis_operands_rho_consigned"] = {
    nm: bases[nm]["rho_M"] for nm in basis_names}
data["basis_rho_zeros_excluded"] = zero_rho

# ---------------- T0-theta controls: la machinerie de melange ------
# prouvee AVANT la grille. T0-theta0-control (booke verbatim) :
# chaine pi/4|I|k=0 (kappa = 0, ladder pur) rejouee avec le blend
# theta=0 : doit reproduire le d10 STOCKE du JSON V432 a 1e-9 pres.
# ADDENDA V435 : T0-theta1-distinct amende — le ladder pur est
# PROUVE aveugle au blend (factorisation : normcell(B (x) I36) =
# 12 somme_k |tr Rtilde^k| x somme |B^n[a,b]|, le facteur de lecture
# s'annule dans F_10 ; et la multiset {3, phi, phi, -1/phi, -1/phi}
# des |tr| des puissances de rotation est invariante par sigma).
# L'aveuglement est CONSIGNE (dev theta=1 vs stocke, attendu 0), et
# la garde de distinction est rejouee sur la chaine NON factorisee
# pi/4|KE|k=1/2 : blends theta=0 vs theta=1, ecart > 1e-6 exige.
v432j = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V432_verlinde_pinned_census", "results",
    "v432_verlinde_pinned_census.json")))
d432 = v432j["data"]
CTRL_KEY = "pi/4|I|k=0"
CTRL_D10_STORED = float(d432["chains"][CTRL_KEY]["d10"])
log("V432 stored d10 for %s: %.16f" % (CTRL_KEY, CTRL_D10_STORED))
I8 = np.eye(8, dtype=np.complex128)
I36 = np.eye(36, dtype=np.complex128)
Xctrl = np.kron(clocks["pi/4"]["B"], I36)
rho_ctrl = float(np.max(np.abs(np.linalg.eigvals(Xctrl))))
Xctrl2 = (np.kron(clocks["pi/4"]["B"], I36)
          + THETA_F["1/2"] * np.kron(I8, bases["KE"]["M"]))
rho_ctrl2 = float(np.max(np.abs(np.linalg.eigvals(Xctrl2))))
with np.errstate(all="ignore"):
    Fs_t0 = ladder_F(Xctrl, RpkmF["0"], 10)
    Fs_t1 = ladder_F(Xctrl, RpkmF["1"], 10)
    Fs_g0 = ladder_F(Xctrl2, RpkmF["0"], 10)
    Fs_g1 = ladder_F(Xctrl2, RpkmF["1"], 10)
dev0 = abs(Fs_t0[10] - CTRL_D10_STORED)
dev1 = abs(Fs_t1[10] - CTRL_D10_STORED)
deveg = abs(Fs_g0[10] - Fs_g1[10])
data["theta_control"] = {
    "chain": CTRL_KEY, "rho_X": rho_ctrl,
    "d10_theta0_replay": Fs_t0[10], "d10_theta1_replay": Fs_t1[10],
    "d10_stored_V432": CTRL_D10_STORED,
    "dev_theta0": dev0, "dev_theta1": dev1,
    "ladder_kappa0_blend_blindness": "CONSIGNEE (ADDENDA V435) : "
        "le d10 du ladder pur kappa=0 est inchange par le blend "
        "(factorisation du contenu + multiset |tr| invariante par "
        "sigma) - dev theta=1 vs stocke = %.2e" % dev1,
    "guard_chain_amendee": "pi/4|KE|k=1/2", "rho_X_guard": rho_ctrl2,
    "d10_guard_theta0": Fs_g0[10], "d10_guard_theta1": Fs_g1[10],
    "ecart_guard": deveg}
if not chk("T0-theta0-control: chain %s replayed with blend theta=0 "
           "reproduces the V432 STORED d10 %.16f to <= 1e-9 "
           "(dev %.2e) - blend theta=0 == le fonctionnel de contenu "
           "V431 intact" % (CTRL_KEY, CTRL_D10_STORED, dev0),
           dev0 <= 1e-9):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)
if not chk("T0-theta1-distinct (AMENDEE par ADDENDA V435) : chain "
           "non factorisee pi/4|KE|k=1/2 replayee blend theta=0 "
           "(%r) vs blend theta=1 (%r) - ecart %.2e > 1e-6, le "
           "melange C5/C5' change reellement la LECTURE ; "
           "l'aveuglement du ladder pur kappa=0 (dev %.2e) est "
           "CONSIGNE, pas claim" % (Fs_g0[10], Fs_g1[10], deveg,
                                    dev1), deveg > 1e-6):
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)

# ---------------- alpha pool (jambe B) + T0-pool relou --------------
ALPHA = {"1/2": THETA["1/2"], "1/3": THETA["1/3"], "1/6": THETA["1/6"],
         "1/phi": THETA["1/phi"], "1/phi^2": THETA["1/phi^2"],
         "1/sqrt5": THETA["1/sqrt5"]}
data["alpha_pool_pairs"] = {k: pstr(v) for k, v in ALPHA.items()}
CERT_PAIRS = {ONE, THETA["1/2"], THETA["1/3"], THETA["1/6"],
              THETA["1/sqrt5"], THETA["1/phi"], THETA["1/phi^2"]}
okpool = (all(v in CERT_PAIRS for v in THETA.values())
          and all(v in CERT_PAIRS for v in ALPHA.values())
          and pmul(THETA["1/sqrt5"], THETA["1/sqrt5"])
              == (FR(1, 5), FR(0))
          and pmul(THETA["1/phi"], PHI) == ONE
          and pmul(THETA["1/phi^2"], pmul(PHI, PHI)) == ONE)
chk("T0-pool relou: les pools theta (jambe A) et alpha (jambe B) ne "
    "contiennent AUCUNE constante exterieure (ni theoreme ni labo) - "
    "100 % paires exactes du corpus : multiplicateurs des "
    "fonctionnelles de trace 1/2, 1/3, 1/6 ; 1/sqrt5 = dot certifie "
    "des faces non adjacentes (carre = 1/5 en exact) ; 1/phi, "
    "1/phi^2 de la cellule doree (inverses de phi, phi^2 en exact)",
    okpool)

# ---------------- jambe A : les 273 chaines theta (prescan float) ---
# 3 clocks x 13 champs x 7 theta = 273 chaines x 48 rungs, meme
# garde rho_X que V431, meme logique d10/landscape/dec que V431 ;
# le pool theta canonique exact double comme couplage kappa de
# l'operateur certifie (booking : "kappa=theta" dans les chaines).
NMAX = int(os.environ.get("V435_NMAX", "48"))
GRID_BUDGET = 1300.0
grid_mode = "n<=48"
chains = {}
live_float = {tk: None for tk in TARGETS}
live_d10 = {tk: None for tk in TARGETS}
hits = []
np.seterr(all="ignore")
precaution_logged = False
with np.errstate(all="ignore"):
    for cname in CLOCKZ:
        Bh = clocks[cname]["B"]
        for mnm in basis_names:
            if mnm in zero_rho:
                continue
            Mh = bases[mnm]["M"]
            Aterm = np.kron(Bh, I36)
            Bterm0 = np.kron(I8, Mh)
            for thl in THETA:
                key = "%s|%s|k=%s" % (cname, mnm, thl)
                el = time.time() - T0_CLOCK
                if not precaution_logged and el > 900.0:
                    precaution_logged = True
                    log("coupe-precaution: elapsed %.0f s > 900 s "
                        "(grille jambe A en cours)" % el)
                if el > 900.0 + GRID_BUDGET and NMAX == 48:
                    NMAX = 32
                    grid_mode = "n<=32 (booked time contingency, " \
                                "doors unchanged)"
                    log("grille tronquee n<=32 (CONSIGNEE)")
                kap = THETA_F[thl]
                X = Aterm + kap * Bterm0
                rhoX = float(np.max(np.abs(np.linalg.eigvals(X))))
                Fs = ladder_F(X, RpkmF[thl], NMAX)
                bfl = {tk: None for tk in TARGETS}
                for n, F in Fs.items():
                    if np.isfinite(F):
                        for tk, tv in TARGETS.items():
                            rel = abs(F - float(tv)) / abs(float(tv))
                            if bfl[tk] is None or rel < bfl[tk][0]:
                                bfl[tk] = (rel, n)
                d10 = Fs[10]
                win = (np.isfinite(d10) and 1e-9 < abs(d10)
                       <= LOOPF)
                cdat = {"clock": cname, "basis": mnm, "kappa": thl,
                        "theta": thl, "rho_X": rhoX,
                        "d10": (float(d10) if np.isfinite(d10)
                                else None),
                        "d10_in_window_1e9_LOOPF": bool(win),
                        "candidate_0.9_1.001": bool(
                            np.isfinite(d10) and 0.9 < d10 <= 1.001),
                        "best_rel": {tk: (None if bfl[tk] is None
                                          else [bfl[tk][0],
                                               bfl[tk][1]])
                                     for tk in TARGETS},
                        "landscape_1_NMAX": {
                            str(n): (float(Fs[n]) if
                                     np.isfinite(Fs[n]) else None)
                            for n in Fs}}
                d10rel = {tk: (None if bfl[tk] is None else
                               abs(d10 - float(tv)) / abs(float(tv)))
                          for tk, tv in TARGETS.items()}
                cdat["d10_rel_per_cible"] = {
                    tk: (None if d10rel[tk] is None else
                         d10rel[tk]) for tk in TARGETS}
                for tk in TARGETS:
                    if d10rel[tk] is not None and (
                            live_d10[tk] is None
                            or d10rel[tk] < live_d10[tk][0]):
                        live_d10[tk] = (d10rel[tk], key)
                for tk in TARGETS:
                    if bfl[tk] is not None and (
                            live_float[tk] is None
                            or bfl[tk][0] < live_float[tk][0]):
                        live_float[tk] = (bfl[tk][0], bfl[tk][1],
                                          key)
                    if bfl[tk] is not None and bfl[tk][0] <= 5e-4:
                        leg = ("float-d10" if bfl[tk][1] == 10
                               else "landscape-consigne")
                        hits.append((key, bfl[tk][1], tk,
                                     mp.mpf(repr(float(bfl[tk][0]))),
                                     leg))
                cdat["d10_near_gate"] = any(
                    r is not None and r <= 5e-4
                    for r in d10rel.values())
                chains[key] = cdat
        log("grid clock %s done (%d chains so far, %.0fs)"
            % (cname, len(chains), time.time() - T0_CLOCK))
data["grid_mode"] = grid_mode
data["chains"] = chains

# ---------------- exact extension of the candidates (dps50) --------
# X^n = sum_j C(n,j) A^j (x) kappa^{n-j} M^{n-j} (the two kron terms
# commute); operands from the exact pairs at dps50 ; les poids de
# contenu sont les PUISSANCES EXACTES du blend BLENDP[theta] (jambe
# A) - pas les Rpow V431 (supprimes : la lecture melangee est
# l'objet de la jambe A, consigne).


def contentf_mp(M, BP):
    tot = mp.mpf(0)
    for k in range(5):
        acc = mp.mpc(0)
        for f in range(12):
            Rp = BP[f][k]
            blk = [row[3 * f:3 * f + 3] for row in M[3 * f:3 * f + 3]]
            for i in range(3):
                for j in range(3):
                    acc += mp.mpc(pm2mp(Rp[i][j])) * blk[j][i]
        tot += abs(acc)
    return tot


def normcell_mp(M, BP):
    tot = mp.mpf(0)
    for a in range(8):
        for b in range(8):
            tot += contentf_mp([row[36 * b:36 * b + 36]
                                for row in M[36 * a:36 * a + 36]], BP)
    return tot


def cmm_mp(A, B, n):
    out = [[mp.mpc(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Oi = out[i]
        for k in range(n):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(n):
                Oi[j] += a * Bk[j]
    return out


def kron_mp(A, B, na, nb):
    out = [[mp.mpc(0) for _ in range(na * nb)]
           for _ in range(na * nb)]
    for a in range(na):
        for b in range(na):
            c = A[a][b]
            if c == 0:
                continue
            for r in range(nb):
                rowo = out[a * nb + r]
                rowb = B[r]
                for s in range(nb):
                    rowo[b * nb + s] += c * rowb[s]
    return out


cand = []
for key, c in chains.items():
    if (c["candidate_0.9_1.001"] or c.get("d10_near_gate")) and \
            c["d10"] is not None and np.isfinite(c["d10"]):
        d10 = c["d10"]
        near_gap = min(abs(d10 - float(tv)) / abs(float(tv))
                       for tv in TARGETS.values())
        cand.append((near_gap, key))
cand.sort()
cand = cand[:12]
data["candidate_selection"] = {
    "rule": "F_10 in (0.9, 1.001] (booked) or d10 rel <= 5e-4 to "
            "any OPEN target; nearest-target first, cap 12",
    "selected": [(k, mp.nstr(g, 6)) for g, k in cand]}

mp_hits = []
with mp.workdps(50):
    for g, key in cand:
        cname, mnm, kn = key.split("|")
        thl = kn[2:]
        gz = CLOCKZ[cname]
        kap = mp.mpc(pm2mp(THETA[thl]))
        rhoB = mp.mpf(repr(clocks[cname]["rho_B"]))
        rhoM = mp.mpf(repr(bases[mnm]["rho_M"]))
        Aqf = V407m.Aq(np.array([gz] * 3))
        mx = float(np.abs(gz * Aqf).max())
        sb = max(6, int(math.ceil(math.log2(mx + 1.0))))
        Ap = V407m.cmp_expm(
            [[(-1j * gz) * complex(Aqf[a][b]) for b in range(8)]
             for a in range(8)], sb)
        Ap = [[e / rhoB for e in row] for row in Ap]
        Mp = [[mp.mpc(pm2mp(e)) / rhoM for e in row]
              for row in basis_mats[mnm]]
        assert (len(Ap) == 8 and all(isinstance(r, list) and len(r) == 8
                                     for r in Ap)), "Ap shape guard"
        assert (len(Mp) == 36 and all(isinstance(r, list)
                                      and len(r) == 36
                                      for r in Mp)), "Mp shape guard"

        def Xpow_mp(n):
            out = [[mp.mpc(0) for _ in range(288)]
                   for _ in range(288)]
            Apows = [[[mp.mpc(1) if i == j else mp.mpc(0)
                      for j in range(8)] for i in range(8)]]
            Mpows = [[[mp.mpc(1) if i == j else mp.mpc(0)
                      for j in range(36)] for i in range(36)]]
            for _ in range(n):
                Apows.append(cmm_mp(Apows[-1], Ap, 8))
                Mpows.append(cmm_mp(Mpows[-1], Mp, 36))
            for j in range(n + 1):
                coef = mp.mpf(math.comb(n, j)) * kap ** (n - j)
                if coef == 0:
                    continue
                K = kron_mp(Apows[j], Mpows[n - j], 8, 36)
                for i in range(288):
                    oi = out[i]
                    ki = K[i]
                    for t in range(288):
                        oi[t] += coef * ki[t]
            return out

        X10 = Xpow_mp(10)
        X20 = Xpow_mp(20)
        n10 = normcell_mp(X10, BLENDP[thl])
        n20 = normcell_mp(X20, BLENDP[thl])
        F10 = n20 / n10
        cd = chains[key]
        d10mp = abs(F10)
        dev = abs(d10mp - mp.mpf(repr(cd["d10"])))
        cd["mp10"] = mp.nstr(d10mp, 30)
        cd["mp_dev_float_vs_exact_rung10"] = mp.nstr(dev, 6)
        best = {tk: None for tk in TARGETS}
        for tk, tv in TARGETS.items():
            rel = abs(F10 - tv) / abs(tv)
            best[tk] = mp.nstr(rel, 8)
            if rel <= mp.mpf("5e-4"):
                mp_hits.append((key, 10, tk, rel,
                                "mp50-extension"))
        cd["mp_best_rel"] = best
        log("mp ext %s: F10_mp = %s (float dev %s)"
            % (key, mp.nstr(d10mp, 14), mp.nstr(dev, 5)))

hits.extend(mp_hits)
data["closest_rel_gap_per_cible_float_leg"] = {
    tk: (None if live_float[tk] is None else
         [float(live_float[tk][0]), live_float[tk][1],
          live_float[tk][2]])
    for tk in TARGETS}
data["closest_d10_rel_per_cible"] = {
    tk: (None if live_d10[tk] is None else
         [float(live_d10[tk][0]), live_d10[tk][1]])
    for tk in TARGETS}

# ---------------- jambe B : seuil spectral de Galois (EXACT) --------
# JSON relus uniquement - AUCUN recompute des grilles V431/V432/V433.
# Readouts bookes : SEULEMENT les chaines kappa=0 du JSON V432 deja
# cree (ladders purs), valeurs stockees landscape_1_NMAX["10"] ET
# d10 ; les JSON V431/V433 n'ont pas de chaine kappa=0 - VERIFIE a
# l'execution, compte consigne.
legB_t0 = time.time()
legB_mcut = False


def pair_inv(A):               # Gauss-Jordan 36x36 sur paires-Fraction
    n = len(A)
    M = [row[:] + [(ONE if i == j else Z) for j in range(n)]
         for i, row in enumerate(A)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != Z), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        invp = pdiv(ONE, M[col][col])
        M[col] = [pmul(e, invp) for e in M[col]]
        for r in range(n):
            if r != col and M[r][col] != Z:
                fct = M[r][col]
                M[r] = [psub(a, pmul(fct, b))
                        for a, b in zip(M[r], M[col])]
    return [row[n:] for row in M]


def pair_matpow(A, m):         # A^m exact (m <= 6, 36x36)
    n = len(A)
    out = [[(ONE if i == j else Z) for j in range(n)] for i in range(n)]
    for _ in range(m):
        out = mm(out, A)
    return out


legB_sing = []
legB_spec = {}
singles = []
S_KE_2 = None
for nm in ("KE", "KS", "KA"):   # I omis : sigma-trivial (booking)
    Ai = pair_inv(BASG[nm])
    if Ai is None:
        legB_sing.append(nm)
        log("legB: %s SINGULIER en exact - consigne (L1-det)" % nm)
        continue
    P = Ai
    for m in range(2, 7):
        P = mm(P, Ai)          # P = Ai^m invariant, meme si m coupe
        if legB_mcut and m not in (2, 4):
            continue
        if not legB_mcut and time.time() - legB_t0 > 600.0 and \
                m not in (2, 4):
            legB_mcut = True
            log("legB: elapsed > 600 s - coupe consignee m dans {2,4}")
            continue
        S = psum(P[i][i] for i in range(N))
        dlt = psub(S, psig(S))    # = (0, 2 b) en paires = 2 b sqrt5
        assert dlt[0] == FR(0), "delta_A(m) hors sqrt5 pur"
        if nm == "KE" and m == 2:
            S_KE_2 = S
        ent = {"S_pair": pstr(S), "sigma_S_pair": pstr(psig(S)),
               "delta_pair": pstr(dlt), "T": {}}
        for al, ap in ALPHA.items():
            x = pm2mp(pmul(ap, dlt))
            if abs(x) > 5:
                ent["T"][al] = None   # garde |alpha delta| <= 5
                continue
            with mp.workdps(50):
                T = mp.exp(-x)
            ent["T"][al] = mp.nstr(T, 25)
            singles.append(float(T))
        legB_spec["%s|m=%d" % (nm, m)] = ent
chk("L1-det: KE/KS/KA inversibles en exact (Gauss-Jordan 36x36 sur "
    "paires-Fraction)%s" % (" - SINGULIERS CONSIGNES: %s"
                            % legB_sing if legB_sing else ""),
    True, "inversibles=%s singuliers=%s" % (
        [nm for nm in ("KE", "KS", "KA") if nm not in legB_sing],
        legB_sing))
okarith = False
if S_KE_2 is not None:
    KEf = fmat(BASG["KE"])
    with np.errstate(all="ignore"):
        KEinv = np.linalg.inv(KEf)
        ctl = float(np.real(np.trace(KEinv @ KEinv)))
    dev_ar = abs(pm2mp(S_KE_2) - mp.mpf(repr(ctl)))
    okarith = dev_ar <= mp.mpf("1e-10")
    data["L1_arith_detail"] = {"exact_S_KE_2": pstr(S_KE_2),
                               "float_control": ctl,
                               "dev": mp.nstr(dev_ar, 6)}
chk("L1-arith: tr((KE^-1)^2) EXACT en paires == controle float64 "
    "np.trace(inv(KEf)@inv(KEf)) a 1e-10 pres (arithmetique jambe B "
    "saine)", okarith)
if not okarith:
    dump("THRESH-GALOIS-BROKEN", False)
    sys.exit(0)

# --- multiplicateurs : {T} U {T_i T_j} U {1/M}, dedup 12 dec, cap
# 4186 (regle de dedup V432 consignee a nouveau : une valeur par cle
# arrondie a 12 decimales, premiere occurrence conservee)
prods = [singles[i] * singles[j]
         for i in range(len(singles))
         for j in range(i, len(singles))]
allmult = singles + prods + [1.0 / x for x in singles + prods]
seen = set()
MULTS = []
for x in allmult:
    kx = round(x, 12)
    if kx not in seen:
        seen.add(kx)
        MULTS.append(x)
cap_hit = len(MULTS) > 4186
if cap_hit:
    MULTS = MULTS[:4186]
data["legB_multiplier_set"] = {
    "singles": len(singles), "products_of_two": len(prods),
    "with_inverses": len(allmult), "after_dedup_12dec":
        len(seen), "cap_4186_hit": bool(cap_hit),
    "used": len(MULTS)}

# --- readouts : chaines kappa=0 du JSON V432 (aucun recompute) -----
k0 = {k: c for k, c in d432["chains"].items() if c.get("kappa") == "0"}
vals = []
for ck in sorted(k0):
    c = k0[ck]
    vals.append((ck, "d10", float(c["d10"])))
    vals.append((ck, "landscape_1_NMAX[10]",
                 float(c["landscape_1_NMAX"]["10"])))
v431j = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V431_coupled_sum_habitat_ladder", "results",
    "v431_coupled_sum_habitat_ladder.json")))
v433j = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V433_measured_pinned_census", "results",
    "v433_measured_pinned_census.json")))
n0_431 = sum(1 for c in v431j["data"]["chains"].values()
             if c.get("kappa") == "0")
n0_433 = sum(1 for c in v433j["data"]["chains"].values()
             if c.get("kappa") == "0")
data["legB_readout_recount"] = {
    "v432_kappa0_chains": len(k0),
    "booking_wrote": "54 chaines ladders purs (verifie)",
    "VERIFIE": "%d chaines kappa=0 dans le JSON V432 (le booking "
               "ecrivait 54 - compte REEL consigne, honnetete "
               "prime) ; %d x 2 valeurs stockees = %d (land10 et "
               "d10 identiques pour les ladders purs kappa=0, "
               "consigne)" % (len(k0), len(k0), len(vals)),
    "v431_kappa0_chains": n0_431, "v433_kappa0_chains": n0_433}

legB_closest = {tk: None for tk in TARGETS}
tf = {tk: float(tv) for tk, tv in TARGETS.items()}
hitsB = []
for ck, fld, v in vals:
    for Mx in MULTS:
        vm = v * Mx
        for tk, t in tf.items():
            rel = abs(vm - t) / abs(t)
            if legB_closest[tk] is None or rel < legB_closest[tk][0]:
                legB_closest[tk] = (rel, ck, fld, repr(Mx))
            if rel <= 1e-9:
                hitsB.append((ck, 10, tk, mp.mpf(repr(rel)),
                              "legB-threshold"))
data["legB_closest_rel_per_cible"] = {
    tk: (None if legB_closest[tk] is None else
         [float(legB_closest[tk][0]), legB_closest[tk][1],
          legB_closest[tk][2], legB_closest[tk][3]])
    for tk in TARGETS}
data["legB_spectra"] = legB_spec
data["legB_mcut_2_4"] = bool(legB_mcut)

# --- L1-baseline : les 3 gaps porte bookes, relus des JSON ---------
DOOR = "target_insertion_0.96388"
g431 = float(v431j["data"]["closest_d10_rel_per_cible"][DOOR][0])
g432 = float(d432["closest_d10_rel_per_cible"][DOOR][0])
g433 = float(v433j["data"]["closest_d10_rel_per_cible"][DOOR][0])
okbase = (g431 == 0.014712116334798415
          and g432 == 0.012293269663748392
          and g433 == 0.0016970149893692796)
best_before = min(g431, g432, g433)
data["best_door_gap_before"] = 0.0016970149893692796
chk("L1-baseline: les 3 gaps porte bookes relus des JSON V431/V432/"
    "V433 (%r / %r / %r)" % (g431, g432, g433), okbase)

# ---------------- verdict -------------------------------------------
# decision legs bookees : jambe A = mp50-extension + float-d10 (NEAR
# <= 5e-4, leg d10 bookee seulement) ; hit <= 1e-9 (toute jambe) ->
# THRESH-GALOIS-READ-<cible>, tribunal V434_ingredient_tribunal
# OBLIGATOIRE book-avant-mesure, AUCUN claim. NEAR : consignee,
# jamais claim. Sinon THRESH-GALOIS-MAP.
hits.extend(hitsB)
allhits = hits
reads = [h for h in allhits if h[3] <= mp.mpf("1e-9")]
land = [h for h in hits if h[4] == "landscape-consigne"]
data["landscape_hits_le_5e4_other_rungs"] = [
    (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in land]
gapA = live_d10[DOOR][0] if live_d10[DOOR] is not None else None
gapB = legB_closest[DOOR][0] if legB_closest[DOOR] is not None \
    else None
gap_cands = [v for v in (float(best_before),
                         float(gapA) if gapA is not None else None,
                         float(gapB) if gapB is not None else None)
             if v is not None]
best_after = min(gap_cands)
data["best_door_gap_after"] = best_after
data["best_door_gap_note"] = ("after <= before : OUI"
                              if best_after <= best_before else
                              "after > before CONSIGNE tel quel "
                              "(l'honnetete prime, le corpus ne "
                              "trie pas)")
if reads:
    top = sorted(reads, key=lambda h: h[3])
    tk = top[0][2]
    chk("VERDICT: hit <= 1e-9 sur cible %s (rel %s, leg %s) - "
        "AUCUN claim ne sortira du dossier ; tribunal reserve : le "
        "dossier V434_ingredient_tribunal MUST etre BOOKe AVANT "
        "toute mesure (book-avant-mesure, protocole V427) - le "
        "dossier consigne et s'arrete ici"
        % (tk, mp.nstr(top[0][3], 8), top[0][4]), True)
    data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 8), h[4])
                    for h in allhits]
    dump("THRESH-GALOIS-READ-%s" % tk, True)
    sys.exit(0)
decNEAR = [h for h in hits
           if h[4] in ("mp50-extension", "float-d10")
           and h[3] <= mp.mpf("5e-4")]
if decNEAR:
    top = sorted(decNEAR, key=lambda h: h[3])
    tk = top[0][2]
    chk("VERDICT: NEAR jambe A <= 5e-4 sur la leg d10 bookee, cible "
        "%s (rel %s, %s) - CONSIGNEE, jamais claim ; escalation "
        "reservee (tribunal V434 book-avant-mesure)"
        % (tk, mp.nstr(top[0][3], 8), top[0][4]), True)
    data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 8), h[4])
                    for h in allhits]
    dump("THRESH-GALOIS-NEAR-%s" % tk, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: THRESH-GALOIS-MAP - la moyenne certifiee C5/C5' du "
    "contenu (%d chaines de melange theta x %d rungs, grid mode %s, "
    "13 champs certifies, 7 thetas canoniques, %d extensions mp50 "
    "exactes au rung 10) et le multiplicateur spectral de Galois "
    "(%d multiplicateurs exacts x %d readouts kappa=0 relus du JSON "
    "V432, m-cut=%s) ne lisent PAS la porte rung-10 a 1e-9 ni a "
    "5e-4 sur les legs bookes ; gap porte avant %r -> apres %r ; "
    "%d hits landscape consignes (jamais claims)"
    % (len(chains), NMAX, grid_mode, len(cand), len(MULTS), len(vals),
       legB_mcut, best_before, best_after, len(land)), allok)
dump("THRESH-GALOIS-MAP", allok)
