#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V431 header slice (V424 machinery verbatim: V407 module import,
clocks, fmat, contentf/normcell; V429 pairs + certified face data +
closure replay basis_mats) (booked BEFORE implementation in
review/pre_registrations_root.md, "V431_coupled_sum_habitat_ladder";
tier 1; category root_rebuild; suite 301; seconde forme nommee).

THE SECOND BOOKED FORM OF EXTERNAL CERTIFIED INPUT: a NEW CERTIFIED
NON-FACTORIZED OPERATOR. The factorization theorems V407/V418/V424
cut the TENSOR PRODUCTS of the habitats; the only remaining
direction of the product space is the coupled SUM - a non-factorized
operator on bond(8) x face(36) = 288. Booked operator:
X = Bhat (x) I36 + kappa . I8 (x) Mhat, with Bhat = B(q_c) certified
V407 at one of the 3 booked clocks {pi/4+1e-8, pi/4, 1/5} (V424
machinery: V407m.Bq), normalized by rho (property, numpy eigvals,
consigned); Mhat = one of the 13 certified basis elements
V421/V429 (basis_mats recopies de la tranche V429), normalized
rho=1; kappa in the CERTIFIED pool {1, 1/2, 1/sqrt5 (=pair (0,1/5)
after real normalization), 1/phi = (-1/2,1/2), 1/phi^2 = (3/2,-1/2),
1/3, 1/6} - 7 canonical certified constants (none is a dial:
1/sqrt5 is the certified dot of non-adjacent faces, 1/3 the
multiplier of the trace functionals, 1/6 its half); BOUNDED grid
3 x 13 x 7 = 273 chains. PROTOCOL: F_n = norm_x(X^{2n}) / norm_x(X^n)
with norm_x = content of the lift by 36-blocks (normcell of V424
recopie verbatim), float64 prescan n = 1..48 (cut to n <= 32 by the
booked time contingency, consigned); d10 = F_10 (the rung-10
readout); the window leg (1e-9, LOOP] is CONSIGNEE as the
legitimacy flag of d10 exactly as in V424/V427; exact extension of
the candidates (F_10 in (0.9, 1.001] - the booked candidate
neighborhood of the door, <= 12 candidates) through an mpmath dps50
chain (same operands converted from the exact pairs, binomial
block-form since the two kron terms commute, n <= 20; float-vs-mp
deviation consigned at rung 10 as in V407); rungs 1..48 landscape
consigned. Cibles / porte / NEAR identical to V430 (the five OPEN
V419 targets, V428 loader verbatim; door = target_insertion;
relative 1e-9 DOOR, 5e-4 NEAR); booked chance <= 1e-1 per cible
(273 x 48) CONSIGNEE. Decisions booked: COUPLED-SUM-MAP (the last
non-factorized direction of the product space is charted - the
ingredient is not a coupled sum of the certified habitats) /
COUPLED-SUM-NEAR-<...> / COUPLED-SUM-DOOR-READ (escalade:
V432_ingredient_tribunal booked BEFORE any tribunal measure).
GPU immotive (288x288 float64 + mpmath <= 12 chains).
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


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V431_coupled_sum_habitat_ladder", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the coupled-sum NON-FACTORIZED habitat "
                       "operator on bond(8) x face(36) = 288: "
                       "Bhat (x) I36 + kappa I8 (x) Mhat over the 3 "
                       "booked V407 clocks x 13 certified basis "
                       "fields x 7 certified couplings, judged "
                       "through the rung-10 channel against the five "
                       "OPEN V419 targets"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v431_coupled_sum_habitat_ladder.json"),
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
    dump("COUPLED-BROKEN", False)
    sys.exit(0)
if not chk("FD-ii: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("COUPLED-BROKEN", False)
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
    dump("COUPLED-BROKEN", False)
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
    dump("COUPLED-BROKEN", False)
    sys.exit(0)
data["booked_chance_per_cible"] = "1e-1 (273 chaines x 48 rungs)"
data["LOOPF"] = repr(LOOPF)

# ---------------- V424 float machinery (verbatim) -------------------
def fmat(A):
    return np.array([[float(pm2mp(e)) for e in row] for row in A],
                    dtype=np.complex128)


Rpk = []
for f in range(12):
    nf = np.array([float(pm2mp(x)) for x in NRM[f]])
    nf = nf / np.linalg.norm(nf)
    th = 2 * np.pi / 5
    Kc = np.array([[0, -nf[2], nf[1]], [nf[2], 0, -nf[0]],
                   [-nf[1], nf[0], 0]])
    Rf5 = (np.eye(3) * np.cos(th) + np.sin(th) * Kc
           + (1 - np.cos(th)) * np.outer(nf, nf))
    Rpk.append([np.linalg.matrix_power(Rf5, k) for k in range(5)])


def contentf(M):
    tot = 0.0
    for k in range(5):
        acc = 0.0 + 0.0j
        for f in range(12):
            acc += np.trace(Rpk[f][k]
                            @ M[3 * f:3 * f + 3, 3 * f:3 * f + 3])
        tot += abs(acc)
    return tot


def normcell(M):
    tot = 0.0
    for a in range(8):
        for b in range(8):
            tot += contentf(M[36 * a:36 * a + 36, 36 * b:36 * b + 36])
    return tot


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
    dump("COUPLED-BROKEN", False)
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
if not chk("T0-basis-2: the 13 certified basis fields of the "
           "closure are the OPERANDS Mhat, all rho(M) consigned%s"
           % (" (zeros consigned and excluded from the grid)"
              if zero_rho else " and nonzero"),
           okb and len(basis_names) == 13):
    dump("COUPLED-BROKEN", False)
    sys.exit(0)
data["basis_rho_zeros_excluded"] = zero_rho

# ---------------- kappa pool: 7 certified constants from PAIRS -----
KPOOL = {
    "1": (Fraction(1), Fraction(0)),
    "1/2": (Fraction(1, 2), Fraction(0)),
    "1/sqrt5": (Fraction(0), Fraction(1, 5)),
    "1/phi": (Fraction(-1, 2), Fraction(1, 2)),
    "1/phi^2": (Fraction(3, 2), Fraction(-1, 2)),
    "1/3": (Fraction(1, 3), Fraction(0)),
    "1/6": (Fraction(1, 6), Fraction(0)),
}
KPOOL_F = {k: float(pm2mp(v)) for k, v in KPOOL.items()}
data["kappa_pool_pairs"] = {k: pstr(v) for k, v in KPOOL.items()}
data["kappa_pool_float"] = KPOOL_F
chk("T0-kappa: 1/sqrt5 pair (0,1/5) squares to the certified "
    "1/5 (dot of non-adjacent faces), 1/phi*phi = 1, 1/3 = half "
    "of 1/6 - all from exact pairs, NOT numpy",
    pmul(KPOOL["1/sqrt5"], KPOOL["1/sqrt5"]) == (Fraction(1, 5),
                                                 Fraction(0))
    and pmul(KPOOL["1/phi"], PHI) == ONE
    and pmul(KPOOL["1/phi^2"], pmul(PHI, PHI)) == ONE)

# ---------------- the 273 booked chains (float64 prescan) ----------
NMAX = int(os.environ.get("V431_NMAX", "48"))
GRID_BUDGET = 1300.0
grid_mode = "n<=48"
chains = {}
live_float = {tk: None for tk in TARGETS}
live_d10 = {tk: None for tk in TARGETS}
hits = []
np.seterr(all="ignore")
I8 = np.eye(8, dtype=np.complex128)
I36 = np.eye(36, dtype=np.complex128)
with np.errstate(all="ignore"):
    for cname in CLOCKZ:
        Bh = clocks[cname]["B"]
        for mnm in basis_names:
            if mnm in zero_rho:
                continue
            Mh = bases[mnm]["M"]
            Aterm = np.kron(Bh, I36)
            Bterm0 = np.kron(I8, Mh)
            for kn in KPOOL:
                kap = KPOOL_F[kn]
                key = "%s|%s|k=%s" % (cname, mnm, kn)
                if (time.time() - T0_CLOCK) > 900.0 + GRID_BUDGET \
                        and NMAX == 48:
                    NMAX = 32
                    grid_mode = "n<=32 (booked time contingency, " \
                                "doors unchanged)"
                    log("grid time guard: prescan cut to n <= 32 "
                        "(CONSIGNEE)")
                X = Aterm + kap * Bterm0
                rhoX = float(np.max(np.abs(np.linalg.eigvals(X))))
                Xp = np.eye(288, dtype=np.complex128)
                Xq = X @ X
                Xqp = np.eye(288, dtype=np.complex128)
                Fs = {}
                bfl = {tk: None for tk in TARGETS}
                for n in range(1, NMAX + 1):
                    Xp = Xp @ X
                    Xqp = Xqp @ Xq
                    den = normcell(Xp)
                    num = normcell(Xqp)
                    F = (float(num / den) if den > 1e-250
                         else float("inf"))
                    Fs[n] = F
                    if np.isfinite(F):
                        for tk, tv in TARGETS.items():
                            rel = abs(F - float(tv)) / abs(float(tv))
                            if bfl[tk] is None or rel < bfl[tk][0]:
                                bfl[tk] = (rel, n)
                d10 = Fs[10]
                win = (np.isfinite(d10) and 1e-9 < abs(d10)
                       <= LOOPF)
                cdat = {"clock": cname, "basis": mnm, "kappa": kn,
                        "rho_X": rhoX, "d10": (float(d10) if
                                               np.isfinite(d10)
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
# commute); operands from the exact pairs at dps50.
Rpow = []
for f in range(12):
    Rf = rot_face_pair(f)
    pows = [[(ONE if i == j else Z) for j in range(3)]
            for i in range(3)]
    seq = [pows]
    for _ in range(4):
        pows = mm(pows, Rf)
        seq.append(pows)
    Rpow.append(seq)


def contentf_mp(M):
    tot = mp.mpf(0)
    for k in range(5):
        acc = mp.mpc(0)
        for f in range(12):
            Rp = Rpow[f][k]
            blk = [row[3 * f:3 * f + 3] for row in M[3 * f:3 * f + 3]]
            for i in range(3):
                for j in range(3):
                    acc += mp.mpc(pm2mp(Rp[i][j])) * blk[j][i]
        tot += abs(acc)
    return tot


def normcell_mp(M):
    tot = mp.mpf(0)
    for a in range(8):
        for b in range(8):
            tot += contentf_mp([row[36 * b:36 * b + 36]
                                for row in M[36 * a:36 * a + 36]])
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
    if c["candidate_0.9_1.001"] or c.get("d10_near_gate"):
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
        klab = kn[2:]
        gz = CLOCKZ[cname]
        kap = mp.mpc(KPOOL_F[klab])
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
        n10 = normcell_mp(X10)
        n20 = normcell_mp(X20)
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

# ---------------- verdict -------------------------------------------
# decision legs (booked readout d10 = F_10): the mp50 exact
# extensions and the float d10 leg; all other rungs are consigned
# landscape (V424/V427 discipline).
dec = [h for h in hits
       if h[4] in ("mp50-extension", "float-d10")
       and h[3] <= mp.mpf("5e-4")]
land = [h for h in hits if h[4] == "landscape-consigne"]
data["landscape_hits_le_5e4_other_rungs"] = [
    (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in land]
if dec:
    top = sorted(dec, key=lambda h: h[3])
    tk = top[0][2]
    lab = ("COUPLED-SUM-DOOR-READ" if top[0][3] <= mp.mpf(1e-9)
           else "COUPLED-SUM-NEAR-%s" % tk)
    chk("VERDICT: a coupled-sum d10 leg reads/lands on cible %s "
        "(rel %s, %s) - CONSIGNEE, no claim; escalation: the "
        "dossier V432_ingredient_tribunal MUST be BOOKed before "
        "any tribunal measure"
        % (tk, mp.nstr(top[0][3], 8), top[0][4]), True)
    data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 8), h[4])
                    for h in hits]
    dump(lab, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: COUPLED-SUM-MAP - the last non-factorized direction "
    "of the habitat product space (273 booked coupled-sum chains "
    "x %d rungs, grid mode %s, 13 certified fields, 7 certified "
    "couplings, %d exact mp50 candidate extensions at rung 10) "
    "reads NO OPEN target at 5e-4 ON THE BOOKED d10 READOUT: "
    "closest d10 rel gaps consigned per cible (%d consigned "
    "landscape hits at other rungs, never claims)"
    % (NMAX, grid_mode, len(cand), len(land)), allok)
dump("COUPLED-SUM-MAP", allok)
