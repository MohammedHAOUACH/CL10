#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V430 header slice (V429 pairs + certified face data verbatim,
V421 P3 Rodrigues/er_pair machinery verbatim, V423 exact-pair chain
protocol verbatim, V428/V419 target loader verbatim) (booked BEFORE
implementation in review/pre_registrations_root.md,
"V430_character_idempotent_ladder"; tier 1; category root_rebuild;
suite 301; campagne « input exterieur »).

THE FIRST BOOKED FORM OF EXTERNAL CERTIFIED INPUT: the character
idempotents of the icosahedral group algebra C[I_h], built EN PAIRES
EXACTES over Q(sqrt5) - data PINNED by character theory, external to
the closure of the twisted fields V421 (V429 proved no deformation
lives there; the input must come from elsewhere). The group I_h is
replayed by EXACT closure of three rotation generators (C5 about
NRM[0], C2 about MID[0], C3 about VERT[0]) -> 60 distinct 36x36
pair matrices (exact-size guard 60); conjugacy classes by exact
equality (sizes {1,12,12,20,15} consigned); the I_h character table
is CONSIGNEE in pairs (1 / 3 / 3' / 4 / 5 with the booked values),
C5 vs C5' distinguished by the defining-representation trace pair
(1+2cos(2pi/5) = phi vs 1-phi); e_chi = (chi(1)/60) sum_g chi(cl(g))
rho(g) and the class sums kappa_C. T0 booked: (i) 60 distincts,
(ii) class sizes {1,12,12,20,15}, (iii) EXACT idempotence e^2 = e
for the 5, (iv) each kappa_C commutes with all 60 (exact centrality).
BOOKED CHAINS: V423 protocol verbatim (content functional in exact
pairs, X = D U^2, rungs n = 1..248, d10 = F_10), D in {e_1, e_3,
e_3prime, e_4, e_5, kappa_C2, kappa_C3, kappa_C5, kappa_C5prime} (9)
x U in {K, KE} (certified V421) = 18 chains, normalized by
rho(DU^2) = 1 through the exact property power_rho (NOT a dial).
Cibles: the 5 OPEN targets read from the V419 artifact (V428 loader
verbatim); door = target_insertion; porte 1e-9 relatif, NEAR 5e-4;
booked chance <= 1e-2 per cible CONSIGNEE. Decisions booked:
CHARACTER-IDEM-LADDER-MAP (complete map, closest gaps consigned -
the new certified algebra does not read the door) /
CHARACTER-DOOR-READ-<cible> (a reading <= 5e-4: the dossier
V432_ingredient_tribunal MUST be BOOKed before any tribunal
measure - no claim can leave this dossier). GPU consigned immotive
(36x36 pairs).
"""
import itertools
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
from cl10 import pentengine as PENT  # noqa: E402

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
    out = {"id": "V430_character_idempotent_ladder", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the character-idempotent certified EXTERNAL "
                       "input on the certified face module: I_h "
                       "replayed by exact closure, exact-pair "
                       "character idempotents and class sums judged "
                       "through the booked rung-10 channel against "
                       "the five OPEN V419 targets"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v430_character_idempotent_ladder.json"),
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


def mmS(A, B):
    n = len(A)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            acc = Z
            for k in range(n):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def trp(A):
    acc = Z
    for i in range(len(A)):
        acc = padd(acc, A[i][i])
    return acc


# ---------------- certified face data (V429 slice verbatim) --------
vs, edges30 = PENT.face_geometry()
golden_pair = (Fraction(3, 2), Fraction(-1, 2))

# exact direction classes: normals are pairs (unnormalized): (0,+-1,+-phi)-type
PHI = (Fraction(1, 2), Fraction(1, 2))


def normpair(u):
    # face normal as exact pairs: vs[u] entries are mp floats - recover pairs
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
    # normalized normals n_f = v/|v|, |v| = sqrt(s): dot = raw/s exactly
    return pmul(raw, PINV)


DOT = [[dotdir(u, v) for v in range(12)] for u in range(12)]
NEG_INV5 = (Z[0], Fraction(-1, 5))
POS_INV5 = (Z[0], Fraction(1, 5))
MONE = (Fraction(-1), Fraction(0))
# icosahedral adjacency (dodecahedron face edge-classes): normalized
# dot +1/sqrt5; non-adjacent non-opposite: -1/sqrt5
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
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)
if not chk("FD-ii: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("CHARACTER-BROKEN", False)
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
    # V423/V421 verbatim: face C5 rotation recovered as exact pairs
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

# ---------------- V430 body: the icosahedral group by exact closure ---
# certified axis pools (exact pair vectors): C5 axes = the 12 face
# normals NRM; C2 axes = the 30 edge sums NRM[u]+NRM[v] over edges30
# (the 15 icosahedral edge-midpoint axes); C3 axes = the 20 triangle
# sums NRM[u]+NRM[v]+NRM[w] over the pairwise-edge-adjacent face
# triples (the dodecahedral-vertex / icosahedral-face-center axes).
MID = [[padd(NRM[u][a], NRM[v][a]) for a in range(3)]
       for (u, v) in edges30]
ADJ = {(u, v) for (u, v) in cl_edge}
TRI = []
for u, v, w in itertools.combinations(range(12), 3):
    if (u, v) in ADJ and (u, w) in ADJ and (v, w) in ADJ:
        TRI.append((u, v, w))
# order VERT with a triangle through face 0 first: the (2,3,5)
# generating triple r5(NRM[0]) x r3(VERT[0]) needs incidence.
TRI.sort(key=lambda t: (0 if 0 in t else 1, t))
VERT = [[padd(padd(NRM[u][a], NRM[v][a]), NRM[w][a])
         for a in range(3)] for (u, v, w) in TRI]
data["tri_count"] = len(TRI)
data["tri_through_0"] = TRI[0]
if not chk("AX-i: certified axis pools - 12 face (C5) axes, 30 edge-"
           "sum (C2) axes, %d triangle (C3) axes (expected 20 = the "
           "dodecahedron vertices)" % len(TRI), len(TRI) == 20):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)


def rot_pair(axis, th):
    # V421 P3 machinery verbatim: mp Rodrigues, every entry recovered
    # as an exact Q(sqrt5) pair by er_pair (guarded non-None).
    n = [pm2mp(x) for x in axis]
    n2 = pm2mp(psum(pmul(x, x) for x in axis))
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
            assert e is not None, "rotation entry not in Q(sqrt5)"
    return P


def eye3():
    return [[(ONE if i == j else Z) for j in range(3)] for i in range(3)]


def close_group(axes):
    r5 = rot_pair(axes[0], 2 * mp.pi / 5)
    r3 = rot_pair(axes[1], mp.mpf(2) * mp.pi / 3)
    r2 = rot_pair(axes[2], mp.pi)
    for R in (r5, r3, r2):
        assert mmS(R, [[R[j][i] for j in range(3)] for i in range(3)]) \
            == eye3(), "generator not orthogonal (pair-exact)"
    gens = [r5, r3, r2]
    for R in (r5, r3, r2):
        gens.append([[R[j][i] for j in range(3)] for i in range(3)])

    def key(R):
        return tuple(pstr(e) for row in R for e in row)
    elems = [eye3()]
    seen = {key(eye3())}
    changed = True
    while changed:
        changed = False
        for g in list(elems):
            for h in gens:
                p = mmS(g, h)
                k = key(p)
                if k not in seen:
                    seen.add(k)
                    elems.append(p)
                    changed = True
                    if len(elems) > 120:
                        return elems, (r5, r3, r2)
    return elems, (r5, r3, r2)


GRP3, GENS3 = close_group((NRM[0], VERT[0], MID[0]))
if len(GRP3) != 60:
    log("closure with booked axes gave %d - trying the booked "
        "fallback axes (NRM[1], MID[3], VERT[4])" % len(GRP3))
    data["axes_fallback_used"] = True
    GRP3, GENS3 = close_group((NRM[1], VERT[4], MID[3]))
data["axes_fallback_used"] = bool(data.get("axes_fallback_used", False))
if not chk("T0-i: the exact closure of {C5(NRM[0]), C2(MID[0]), "
           "C3(VERT[0])} and inverses has EXACTLY 60 distinct 3x3 "
           "pair matrices (the icosahedral rotation group)",
           len(GRP3) == 60, "size=%d" % len(GRP3)):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)

# rho(g) on the 36-dim face module: R on each coordinate block, then
# the 12 face blocks permuted exactly by where R sends each NRM.
def rho36(R3):
    M = [[Z for _ in range(N)] for _ in range(N)]
    for u in range(12):
        img = [psum(pmul(R3[a][b], NRM[u][b]) for b in range(3))
               for a in range(3)]
        v = [w for w in range(12) if NRM[w] == img]
        assert len(v) == 1, "exact normal permutation failed"
        for i in range(3):
            for j in range(3):
                M[3 * v[0] + i][3 * u + j] = R3[i][j]
    return M


RHO = [rho36(R3) for R3 in GRP3]


def matkey(M):
    return tuple(pstr(e) for row in M for e in row)


if not chk("T0-i-b: the 60 rho(g) are 60 DISTINCT 36x36 pair matrices",
           len({matkey(M) for M in RHO}) == 60):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)

# homomorphism guard on generators (rho(g) rho(h) = rho(gh) exact)
r5p, r3p, r2p = GENS3
okhom = True
for Ra, Rb in ((r5p, r5p), (r5p, r3p), (r3p, r2p)):
    prod = mm(rho36(Ra), rho36(Rb))
    ab = mmS(Ra, Rb)
    if matkey(prod) != matkey(rho36(ab)):
        okhom = False
chk("T0-i-c: rho is an exact homomorphism on the generator pairs "
    "(rho(a)rho(b) = rho(ab) pair-for-pair)", okhom)

# ---------------- classes + characters (booked table) ----------------
def conj_class_sizes():
    idx = {k: i for i, k in enumerate(map(tuple_key, GRP3))}
    cls = []
    unassigned = set(range(60))
    invs = [[[R3[j][i] for j in range(3)] for i in range(3)]
            for R3 in GRP3]
    for g in sorted(unassigned):
        if g not in unassigned:
            continue
        c = set()
        for h in range(60):
            x = mmS(mmS(GRP3[h], GRP3[g]), invs[h])
            c.add(idx[tuple_key(x)])
        cls.append(c)
        unassigned -= c
    return cls


def tuple_key(R3):
    return tuple(pstr(e) for row in R3 for e in row)


CLASSES = conj_class_sizes()
CSIZES = sorted(len(c) for c in CLASSES)
data["class_sizes"] = CSIZES
# label by size and the defining 3x3 trace pair (booked: C5 is the
# class whose trace pair equals 1+2cos(2pi/5) = phi, C5' the one at
# 1-phi = the 4pi/5 rotations)
LABELS = {}
trace_pairs = {}
for c in CLASSES:
    g0 = next(iter(c))
    tr3 = trp(GRP3[g0])
    trace_pairs[len(c)] = trace_pairs.get(len(c), []) + [tr3]
    if len(c) == 1:
        LABELS["C1"] = c
    elif len(c) == 15:
        LABELS["C2"] = c
    elif len(c) == 20:
        LABELS["C3"] = c
    elif tr3 == (Fraction(1, 2), Fraction(1, 2)):
        LABELS["C5"] = c
    else:
        LABELS["C5p"] = c
c5tr = trp(GRP3[next(iter(LABELS["C5"]))])
c5ptr = trp(GRP3[next(iter(LABELS["C5p"]))])
data["c5_trace_pair"] = pstr(c5tr)
data["c5prime_trace_pair"] = pstr(c5ptr)
oklab = (len(CLASSES) == 5 and CSIZES == [1, 12, 12, 15, 20]
         and set(LABELS) == {"C1", "C2", "C3", "C5", "C5p"}
         and c5tr == PHI and c5ptr == psub(ONE, PHI))
if not chk("T0-ii: conjugacy classes by exact equality - sizes "
           "{1,12,12,20,15} AND C5/C5' distinguished by the defining "
           "trace pair (phi = %s vs 1-phi = %s)"
           % (pstr(PHI), pstr(psub(ONE, PHI))), oklab,
           "sizes=%s" % CSIZES):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)

# booked character table, class order (1, C2, C3, C5, C5'):
# 1:(1,1,1,1,1); 3:(3,-1,0,phi,1-phi); 3':(3,-1,0,1-phi,phi);
# 4:(4,0,1,-1,-1); 5:(5,1,-1,0,0)
HALF = Fraction(1, 2)
def pp(a, b=0):
    return (Fraction(a), Fraction(b))


CHI = {
    "1": [pp(1), pp(1), pp(1), pp(1), pp(1)],
    "3": [pp(3), pp(-1), pp(0), PHI, psub(ONE, PHI)],
    "3p": [pp(3), pp(-1), pp(0), psub(ONE, PHI), PHI],
    "4": [pp(4), pp(0), pp(1), pp(-1), pp(-1)],
    "5": [pp(5), pp(1), pp(-1), pp(0), pp(0)],
}
CLS_ORDER = ["C1", "C2", "C3", "C5", "C5p"]
data["chi_table_pairs"] = {
    nm: [pstr(v) for v in row] for nm, row in CHI.items()}

CLASS_OF = {}
CLASSES = [LABELS[cn] for cn in CLS_ORDER]
for ci, cn in enumerate(CLS_ORDER):
    for g in CLASSES[ci]:
        CLASS_OF[g] = ci


def build_e_chi(name):
    chi1 = CHI[name][0][0]
    M = [[Z for _ in range(N)] for _ in range(N)]
    for g in range(60):
        cv = CHI[name][CLASS_OF[g]]
        coef = pscale(cv, Fraction(int(chi1), 60))
        for i in range(N):
            row = M[i]
            Rg = RHO[g][i]
            for j in range(N):
                row[j] = padd(row[j], pmul(coef, Rg[j]))
    return M


def build_kappa(cname):
    ci = CLS_ORDER.index(cname)
    M = [[Z for _ in range(N)] for _ in range(N)]
    for g in CLASSES[ci]:
        for i in range(N):
            row = M[i]
            Rg = RHO[g][i]
            for j in range(N):
                row[j] = padd(row[j], Rg[j])
    return M


E_IDEM = {nm: build_e_chi(nm) for nm in ("1", "3", "3p", "4", "5")}
KAPPA = {cn: build_kappa(cn) for cn in ("C2", "C3", "C5", "C5p")}

idem_ok = True
for nm, e in E_IDEM.items():
    if mm(e, e) != e:
        idem_ok = False
        log("idempotence FAILED for e_%s" % nm)
if not chk("T0-iii: EXACT idempotence e^2 = e for all five e_chi "
           "(pair-for-pair, 36x36) - the NEW certified algebra's "
           "entry gate", idem_ok):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)

cent_ok = True
nchk = 0
for cn, kp in KAPPA.items():
    for g in range(60):
        if mm(kp, RHO[g]) != mm(RHO[g], kp):
            cent_ok = False
            nchk += 1
chk("T0-iv: each class sum kappa_C commutes with ALL 60 rho(g) "
    "(exact centrality, 4 x 60 double checks, %d failures)" % nchk,
    cent_ok)
if not cent_ok:
    dump("CHARACTER-BROKEN", False)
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
if not chk("T0-v: the five OPEN targets read verbatim from the V419 "
           "artifact (%s)" % sorted(TARGETS), len(TARGETS) == 5):
    dump("CHARACTER-BROKEN", False)
    sys.exit(0)
LOOPM = mp.mpf(1) / (16 * mp.pi)
data["booked_chance_per_cible"] = "1e-2 (18 chaines x 248 rungs, densite de fenetre)"
data["LOOPM"] = mp.nstr(LOOPM, 20)

# ---------------- power_rho (V423 l.472, verbatim) ------------------
def to_mpmat(A):
    return [[pm2mp(e) for e in row] for row in A]


def power_rho(M, iters=4000, tail=2500, dps=60):
    n = len(M)
    Mm = to_mpmat(M)
    with mp.workdps(dps):
        v = [mp.mpf(j + 1) for j in range(n)]
        nv = mp.sqrt(sum(e * e for e in v))
        v = [e / nv for e in v]
        logs = []
        for _ in range(iters):
            w = [sum(Mm[i][j] * v[j] for j in range(n))
                 for i in range(n)]
            s = mp.sqrt(sum(e * e for e in w))
            if s == 0:
                return mp.mpf(0)
            logs.append(mp.log(s))
            v = [e / s for e in w]
        tl = logs[-tail:]
        return mp.e ** (sum(tl) / len(tl))


def mm_i(A, B):
    # pair matmul in PURE integers (the exact-chain ladder never
    # touches Fraction gcds; entries stay exact pairs of ints)
    out = []
    for i in range(len(A)):
        row = []
        for j in range(len(B[0])):
            a0 = a1 = 0
            for k in range(len(B)):
                x0, x1 = A[i][k]
                y0, y1 = B[k][j]
                a0 += x0 * y0 + 5 * x1 * y1
                a1 += x0 * y1 + x1 * y0
            row.append((a0, a1))
        out.append(row)
    return out


def content_pair_i(M):
    # content_pair verbatim shape, integer accumulators
    t0 = t1 = 0
    for k in range(5):
        a0 = a1 = 0
        for f in range(12):
            Rp = Rpow[f][k]
            b = [[M[3 * f + j][3 * f + i] for i in range(3)]
                 for j in range(3)]
            s0 = s1 = 0
            for i in range(3):
                for j in range(3):
                    r0, r1 = Rp[i][j]
                    b0, b1 = b[j][i]
                    s0 += r0 * b0 + 5 * r1 * b1
                    s1 += r0 * b1 + r1 * b0
            a0 += s0
            a1 += s1
        acc = (a0, a1)
        s = sign_pair(acc)
        if s > 0:
            t0 += a0
            t1 += a1
        else:
            t0 -= a0
            t1 -= a1
    return (t0, t1)


# ---------------- content_pair functional (V423 verbatim) ----------
Rpow = []
for f in range(12):
    Rf = rot_face_pair(f)
    pows = [[(ONE if i == j else Z) for j in range(3)]
            for i in range(3)]
    seq = [pows]
    for _ in range(4):
        pows = mmS(pows, Rf)
        seq.append(pows)
    Rpow.append(seq)


def sign_pair(x):
    a, b = x[0], x[1]
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    # opposite signs: sign of a + b*sqrt5 = sign of (a^2 - 5 b^2)
    # taken with sign of the dominant term
    d = a * a - 5 * b * b
    if a > 0:
        return 1 if d >= 0 else -1
    return -1 if d >= 0 else 1


def content_pair(M):
    tot = Z
    for k in range(5):
        acc = Z
        for f in range(12):
            Rp = Rpow[f][k]
            blk = [[M[3 * f + j][3 * f + i] for i in range(3)]
                   for j in range(3)]
            t = Z
            for i in range(3):
                for j in range(3):
                    t = padd(t, pmul(Rp[i][j], blk[j][i]))
            acc = padd(acc, t)
        s = sign_pair(acc)
        tot = padd(tot, acc if s > 0 else pneg(acc))
    return tot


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


# ---------------- the 18 booked chains ------------------------------
D_OPS = [("e_1", E_IDEM["1"]), ("e_3", E_IDEM["3"]),
         ("e_3prime", E_IDEM["3p"]), ("e_4", E_IDEM["4"]),
         ("e_5", E_IDEM["5"]),
         ("kappa_C2", KAPPA["C2"]), ("kappa_C3", KAPPA["C3"]),
         ("kappa_C5", KAPPA["C5"]), ("kappa_C5prime", KAPPA["C5p"])]
U_OPS = [("K", CFIELD), ("KE", Kp)]
RNG = int(os.environ.get("V430_RNG", "248"))
RHO_ITERS = int(os.environ.get("V430_RHO_ITERS", "2000"))
RHO_TAIL = int(os.environ.get("V430_RHO_TAIL", "1200"))
data["power_rho_params"] = {"iters": RHO_ITERS, "tail": RHO_TAIL,
                            "dps": 50,
                            "note": "V423 function verbatim shape, "
                                    "precision params consigned "
                                    "(18 calls)"}


def power_rho_c(X):
    return power_rho(X, iters=RHO_ITERS, tail=RHO_TAIL, dps=50)
LADDER_BUDGET = 420.0
LADDER_MIN = 24
chains = {}
ladder_total = 0.0
hits = []          # rel <= 5e-4 readings (exact legs)
exact_mode = "primary"   # -> "contingence-bookee" on time overrun


def exact_ladder(X, rho, rung_cap, tmax_left):
    # exact-pair chain through an integer common-denominator ladder:
    # X = numX/q, X^n = num_n/q^n with num_n PURE int pairs,
    # F_n = content(num_n)/(q rho)^n/LOOP
    q = 1
    for row in X:
        for e in row:
            q = math.lcm(q, e[0].denominator, e[1].denominator)
    numX = [[(int(e[0] * q), int(e[1] * q)) for e in row] for row in X]
    num = [[((1, 0) if i == j else (0, 0)) for j in range(N)]
           for i in range(N)]
    Fs = {}
    Dn = 1
    t0 = time.time()
    for n in range(1, rung_cap + 1):
        num = mm_i(num, numX)
        Dn *= q
        cont = pm2mp(content_pair_i(num))
        F = abs(cont) / mp.mpf(Dn) / (rho ** n) / LOOPM
        Fs[n] = F
        if n >= 10:
            el = time.time() - t0
            if el / n * (rung_cap - n) > tmax_left:
                break
    return Fs, q, (time.time() - t0)


live_exact = {tk: None for tk in TARGETS}
live_float = {tk: None for tk in TARGETS}
live_d10 = {tk: None for tk in TARGETS}
np.seterr(all="ignore")
with np.errstate(all="ignore"):
    for dn, D in D_OPS:
        for un, U in U_OPS:
            nm = "%s*%s^2" % (dn, un)
            X = mm(D, mm(U, U))
            rho = power_rho_c(X)
            cdat = {"D": dn, "U": un,
                    "rho": mp.nstr(rho, 25)}
            if rho == 0:
                cdat["note"] = "rho(X) = 0 exact: nilpotent chain, " \
                               "F_n = 0 for large n, no reading"
                chains[nm] = cdat
                continue
            cap = LADDER_MIN if exact_mode == "contingence-bookee" \
                else RNG
            Fs, q, dt = exact_ladder(
                X, rho, cap, max(5.0, (LADDER_BUDGET - ladder_total)))
            ladder_total += dt
            cdat["ladder_q"] = str(q)
            cdat["ladder_rungs"] = max(Fs)
            cdat["ladder_secs"] = round(dt, 1)
            if max(Fs) < RNG and exact_mode == "primary":
                exact_mode = "contingence-bookee"
                log("chain %s: ladder time %.1fs -> "
                    "BOOKED contingency: exact pairs n <= %d + "
                    "float64 prescan n <= %d (doors unchanged)"
                    % (nm, dt, LADDER_MIN, RNG))
            # rel gaps per target over the exact legs
            best = {k: None for k in TARGETS}
            for n, F in Fs.items():
                for tk, tv in TARGETS.items():
                    rel = abs(F - tv) / abs(tv)
                    if best[tk] is None or rel < best[tk][0]:
                        best[tk] = (rel, n)
                    if rel <= mp.mpf("5e-4"):
                        hits.append((nm, n, tk, rel, "exact-ladder"))
            cdat["d10"] = (mp.nstr(Fs[10], 30) if 10 in Fs
                           else None)
            if 10 in Fs:
                d10rel = {tk: mp.nstr(abs(Fs[10] - tv) / abs(tv), 8)
                          for tk, tv in TARGETS.items()}
                cdat["d10_rel_per_cible"] = d10rel
                for tk in TARGETS:
                    r10 = abs(Fs[10] - TARGETS[tk]) / abs(TARGETS[tk])
                    if live_d10[tk] is None or r10 < live_d10[tk][0]:
                        live_d10[tk] = (r10, nm)
            cdat["exact_best_rel"] = {
                tk: (None if best[tk] is None
                     else [mp.nstr(best[tk][0], 6), best[tk][1]])
                for tk in TARGETS}
            cdat["F_exact_sample"] = {
                str(n): mp.nstr(Fs[n], 12)
                for n in sorted(Fs)[:14]}
            for tk in TARGETS:
                if best[tk] is not None and (
                        live_exact[tk] is None
                        or best[tk][0] < live_exact[tk][0]):
                    live_exact[tk] = (best[tk][0], best[tk][1], nm)
            # float64 prescan leg (V423 contentf, all rungs 1..248)
            Xf = fmat(X) / float(rho)
            Xp = np.eye(N, dtype=np.complex128)
            fl = {}
            bfl = {k: None for k in TARGETS}
            for n in range(1, RNG + 1):
                Xp = Xp @ Xf
                F = float(abs(contentf(Xp))) / float(LOOPM)
                fl[n] = F
                for tk, tv in TARGETS.items():
                    rel = abs(F - float(tv)) / abs(float(tv))
                    if bfl[tk] is None or rel < bfl[tk][0]:
                        bfl[tk] = (rel, n)
            cdat["d10_float"] = fl[10]
            cdat["float_best_rel"] = {
                tk: [bfl[tk][0], bfl[tk][1]] for tk in TARGETS}
            for tk in TARGETS:
                if bfl[tk] is not None and (
                        live_float[tk] is None
                        or bfl[tk][0] < live_float[tk][0]):
                    live_float[tk] = (bfl[tk][0], bfl[tk][1], nm)
            cdat["d10_dev_float_vs_exact"] = (
                None if 10 not in Fs
                else mp.nstr(abs(Fs[10] - mp.mpf(repr(fl[10]))), 4))
            # float NEAR hits on rungs beyond the exact ladder:
            # extension leg - re-run exact up to that rung if <= 40
            for tk, (rel, n) in bfl.items():
                if rel <= 5e-4 and n not in Fs and n <= 40:
                    Fx, _, _ = exact_ladder(X, rho, n, 600.0)
                    F = Fx[n]
                    relx = abs(F - TARGETS[tk]) / abs(TARGETS[tk])
                    hits.append((nm, n, tk, relx,
                                 "exact-extension(float n=%d)" % n))
                elif rel <= 5e-4 and n not in Fs and n > 40:
                    hits.append((nm, n, tk, mp.mpf(repr(rel)),
                                 "float-only(n=%d>40, tribunal leg)"
                                 % n))
            cdat["F_float_sample"] = {str(n): fl[n]
                                      for n in (1, 2, 5, 10, 20,
                                                40, 100, 200, 248)
                                      if n in fl}
            chains[nm] = cdat
            log("chain %s: rho %s, ladder rungs %s, d10 %s"
                % (nm, mp.nstr(rho, 8), max(Fs),
                   cdat.get("d10", "n/a")))

data["ladder_mode"] = exact_mode
data["chains"] = chains

# ---------------- verdict --------------------------------------------
data["closest_d10_rel_per_cible"] = {
    tk: (None if live_d10[tk] is None else
         [mp.nstr(live_d10[tk][0], 10), live_d10[tk][1]])
    for tk in TARGETS}
data["closest_rel_gap_per_cible"] = {
    tk: (None if live_exact[tk] is None else
         [mp.nstr(live_exact[tk][0], 10), live_exact[tk][1],
          live_exact[tk][2]])
    for tk in TARGETS}
data["closest_rel_gap_per_cible_float_leg"] = {
    tk: (None if live_float[tk] is None else
         [float(live_float[tk][0]), live_float[tk][1],
          live_float[tk][2]])
    for tk in TARGETS}

door = [h for h in hits if h[3] <= mp.mpf(1e-9)]
near = [h for h in hits if mp.mpf(1e-9) < h[3] <= mp.mpf("5e-4")]
data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 6), h[4])
                for h in hits]
if door:
    tk = door[0][2]
    chk("VERDICT: a character-idempotent chain READS cible %s at the "
        "1e-9 door (%s) - NO claim can leave this dossier; the "
        "V432_ingredient_tribunal booking is REQUIRED before any "
        "tribunal measure" % (tk, door[0][0]), True,
        "rel %s at rung %d" % (mp.nstr(door[0][3], 8), door[0][1]))
    dump("CHARACTER-DOOR-READ-%s" % tk, True)
    sys.exit(0)
if near:
    tk = near[0][2]
    chk("VERDICT: a character-idempotent chain lands NEAR cible %s "
        "(rel %s <= 5e-4) - CONSIGNEE without claim; escalation: "
        "V432_ingredient_tribunal MUST be booked before any tribunal "
        "measure" % (tk, mp.nstr(near[0][3], 6)), True)
    dump("CHARACTER-DOOR-READ-%s" % tk, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: CHARACTER-IDEM-LADDER-MAP - the certified icosahedral "
    "character-idempotent input (5 exact idempotents, 4 class sums, "
    "18 exact-pair chains x 248 rungs, ladder mode %s) reads NO "
    "OPEN target at 5e-4: closest rel gaps consigned per cible; "
    "the booked input form NOUVELLE ALGEBRE CERTIFIEE is charted "
    "closed - it does not open the door" % exact_mode, allok)
dump("CHARACTER-IDEM-LADDER-MAP", allok)
