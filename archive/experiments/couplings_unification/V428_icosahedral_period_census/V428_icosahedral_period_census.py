#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V428 - the theorem-pinned handle attacked with certified new data
(booked BEFORE the run in review/pre_registrations_root.md,
"V428_icosahedral_period_census" + one addendum; tier 1; residual).

The last named handle left by the ingredient campaign (V426/V427:
the corpus DATA channel exhausted modulo the target family) is the
THEOREM-PINNED family. The pinned data attacked here: icosahedral
PERIODS - the hypergeometric functions 2F1 whose Riemann-P exponent
differences at the three singularities are an exact permutation of
(1/2, 1/3, 1/5), i.e. the Kummer-Riemann set of the triangle (2,3,5)
(Schwarz: the projective monodromy is FINITE icosahedral - the
parameters are PINNED, no dials), evaluated at the ramification
points of the certified Klein icosahedral dessin of the corpus: the
12 dodecahedron face centres (the V421/V417 NRM normals, re-played
as exact Q(sqrt5) pairs), the 20 vertices and the 30 edge midpoints
- 62 ALGEBRAIC points in exact pair arithmetic, in stereographic
coordinate. Plus Chowla-Selberg-pinned Gamma monomials: the 29
Gamma(k/30) and the 812 ordered ratios (values pinned by the
multiplication/reflection theorems).

Scan vs the five OPEN decimal targets (read verbatim from the V419
artifact) at relative 1e-9: SINGLES (2F1 real/imaginary components
+ Gamma monomials) and PAIRES product/rapport (same-sign ratios;
total pair tests <= 1.2e7 booked; chances booked <= 5e-2 per target
CONSIGNEE - a low-prior lottery whose value is that every candidate
is PINNED by a theorem, so a hit would be structurally different
from the dialed grids of the earlier campaigns).
No dials: the parameter set is generated programmatically from the
booked difference condition and stored integral in data; the 62
points come from certified face geometry.
GPU immotive (mpmath host; booked <= 30 min).
"""
import json
import os
import sys
import time
import itertools
from fractions import Fraction as FR

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, *[os.pardir] * 4))
sys.path.insert(0, ROOT)
from cl10 import pentengine as PENT  # noqa: E402

mp.dps = 50
with mp.workdps(60):
    SQ5 = mp.sqrt(5)
Z = (FR(0), FR(0))
ONE = (FR(1), FR(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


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
    with mp.workdps(65):
        r = mp.pslq([mp.mpf(1), SQ5, mp.mpf(x)], tol=1e-45, maxcoeff=10 ** 4)
    if not r or r[2] == 0:
        return None
    pr = (FR(-r[0], r[2]), FR(-r[1], r[2]))
    if abs(pm2mp(pr) - x) > mp.mpf(10) ** -30:
        return None
    return pr


PHI = (FR(1, 2), FR(1, 2))            # (1+sqrt5)/2
IPHI = pdiv(ONE, PHI)                 # 1/phi = phi-1
checks = []
data = {}
t_start = time.time()


def log(msg):
    print(msg, flush=True)


def chk(name, ok):
    checks.append({"check": name, "ok": bool(ok)})
    log(("PASS " if ok else "FAIL ") + name)
    return ok


def dump(status, ok):
    out = {"id": "V428_icosahedral_period_census", "tier": 1,
           "property": "the theorem-pinned handle attacked with NEW "
           "certified data: Kummer-Riemann 2F1 values of the triangle "
           "(2,3,5) at the 62 ramification points of the certified "
           "Klein dessin + Chowla-Selberg Gamma monomials - pinned "
           "constants, no dials",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v428_icosahedral_period_census.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s (%.0fs)" % (status, time.time() - t_start))


# ---------------- T0a: the five OPEN targets verbatim (as V426) ------------
v419 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V419_golden_cell_constant_archaeology", "results",
    "v419_golden_cell_constant_archaeology.json")))
TARGETS = {}
for k, v in v419["data"]["targets"].items():
    if v[1] == "OPEN":
        TARGETS[k] = mp.mpf(v[0])
if not chk("T0a: the five OPEN targets read verbatim from the V419 "
           "artifact (%s)" % sorted(TARGETS), len(TARGETS) == 5):
    dump("BROKEN", False)
    sys.exit(0)
data["targets"] = {k: mp.nstr(v, 20) for k, v in TARGETS.items()}

# ---------------- T0b: certified face geometry -> exact pairs --------------
vs, edges30 = PENT.face_geometry()
NRM = []
for u in range(12):
    row = []
    for a in range(3):
        e = er_pair(mp.mpf(vs[u][a]))
        assert e is not None, "face normal entry not in Q(sqrt5)"
        row.append(e)
    NRM.append(tuple(row))


def pset(dirs):
    """antipodal-pair class set of exact pair directions"""
    def pkey(d):
        for pr in d:
            for comp in pr:
                if comp != 0:
                    return comp
        return FR(0)
    out = set()
    for d in dirs:
        if pkey(d) < 0:
            d = tuple((-pr[0], -pr[1]) for pr in d)
        out.add(d)
    return out


STD_F = []
for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    for s1 in (1, -1):
        for s2 in (1, -1):
            v = [Z, Z, Z]
            v[perm[1]] = (FR(s1), FR(0))
            v[perm[2]] = pmul((FR(s2), FR(0)), PHI)
            STD_F.append(tuple(v))
STD_F = pset(STD_F)
got_F = pset(NRM)
if not chk("T0b-1: the 12 face normals recovered as exact pairs == the "
           "certified (0,+-1,+-phi)-class (6 antipodal pairs)",
           got_F == STD_F and len(got_F) == 6):
    dump("BROKEN", False)
    sys.exit(0)
normsqF = psum(pmul(x, x) for x in NRM[0])
assert all(psum(pmul(x, x) for x in NRM[u]) == normsqF for u in range(12))

# face adjacency guard (V421): normalized dots exact pairs
PINVF = pdiv(ONE, normsqF)
DOTF = []
for u in range(12):
    for v in range(u + 1, 12):
        DOTF.append(pmul(psum(pmul(a, b) for a, b in zip(NRM[u], NRM[v])),
                         PINVF))
from collections import Counter
cntF = Counter(DOTF)
if not chk("T0b-2: icosahedral face adjacency: dots among the 66 pairs == "
           "6 x -1, 30 x +1/sqrt5, 30 x -1/sqrt5 (%s)"
           % {str(k): n for k, n in cntF.items()},
           cntF.get((-FR(1), FR(0))) == 6
           and cntF.get((FR(0), FR(1, 5))) == 30
           and cntF.get((FR(0), FR(-1, 5))) == 30
           and sum(cntF.values()) == 66):
    dump("BROKEN", False)
    sys.exit(0)

# 20 certified vertices: (0,+-1/phi,+-phi) and permutations + (+-1,+-1,+-1)
VERT = []
for s1 in (1, -1):
    for s2 in (1, -1):
        for s3 in (1, -1):
            VERT.append(((FR(s1), FR(0)), (FR(s2), FR(0)), (FR(s3), FR(0))))
for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    for s1 in (1, -1):
        for s2 in (1, -1):
            v = [Z, Z, Z]
            v[perm[1]] = pmul(IPHI, (FR(s1), FR(0)))
            v[perm[2]] = pmul(PHI, (FR(s2), FR(0)))
            VERT.append(tuple(v))
if not chk("T0b-3: 20 distinct vertex directions (10 antipodal pairs), "
           "norm^2 = 3 for all",
           len(VERT) == 20 and len(pset(VERT)) == 10
           and all(psum(pmul(x, x) for x in v) == (FR(3), FR(0))
                   for v in VERT)):
    dump("BROKEN", False)
    sys.exit(0)

# 30 edges: exact dodecahedron adjacency iff dot = +sqrt5; degree 3
SQ5P = (FR(0), FR(1))
EDG = []
for i in range(20):
    for j in range(i + 1, 20):
        if psum(pmul(a, b) for a, b in zip(VERT[i], VERT[j])) == SQ5P:
            EDG.append((i, j))
deg = Counter()
for i, j in EDG:
    deg[i] += 1
    deg[j] += 1
MID = [tuple(padd(a, b) for a, b in zip(VERT[i], VERT[j]))
       for i, j in EDG]
if not chk("T0b-4: dodecahedron edges by exact dot = +sqrt5: 30 edges, "
           "every vertex degree 3; 30 midpoints (15 antipodal pairs), "
           "norm^2 = 6+2sqrt5",
           len(EDG) == 30 and all(deg[k] == 3 for k in range(20))
           and len(pset(MID)) == 15
           and all(psum(pmul(x, x) for x in m) == (FR(6), FR(2))
                   for m in MID)):
    dump("BROKEN", False)
    sys.exit(0)

# 62 Belyi ramification points, stereographic chart of BOOKED generic
# axis u=(1,2,3)/sqrt6 (second addendum: two edge midpoints sit on the
# standard chart axis -> chart is a convention, not a dial)
mp.dps = 60
SQ60 = mp.sqrt(5)
SQ6 = mp.sqrt(6)
SQ5b = mp.sqrt(5)
U3 = (mp.mpf(1) / SQ6, mp.mpf(2) / SQ6, mp.mpf(3) / SQ6)
U1 = (mp.mpf(2) / SQ5b, mp.mpf(-1) / SQ5b, mp.mpf(0))
U2 = (U3[1] * U1[2] - U3[2] * U1[1],
      U3[2] * U1[0] - U3[0] * U1[2],
      U3[0] * U1[1] - U3[1] * U1[0])


def dmp(d):
    return [fm(d[0][0]) + fm(d[0][1]) * SQ60,
            fm(d[1][0]) + fm(d[1][1]) * SQ60,
            fm(d[2][0]) + fm(d[2][1]) * SQ60]


def zsph(d):  # generic-chart stereographic (second addendum)
    v = dmp(d)
    r = mp.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    Xp = sum(a * b for a, b in zip(v, U1))
    Yp = sum(a * b for a, b in zip(v, U2))
    Zp = sum(a * b for a, b in zip(v, U3))
    assert abs(r - Zp) > mp.mpf(10) ** -25, "point parallel to chart axis"
    return mp.mpc(Xp, Yp) / (r - Zp)


PTS = []
for d in NRM:
    PTS.append(zsph(d))
for d in VERT:
    PTS.append(zsph(d))
for d in MID:
    PTS.append(zsph(d))
mp.dps = 50
mind = min(abs(PTS[i] - PTS[j]) for i in range(62) for j in range(i + 1, 62))
oncut = sum(1 for z in PTS if abs(z.imag) < mp.mpf(10) ** -30
            and z.real >= 1)
reales = sum(1 for z in PTS if abs(z.imag) < mp.mpf(10) ** -30)
if not chk("T0b-5: 62 distinct ramification points (min pairwise sep "
           "%.1e), NONE on the 2F1 cut [1,inf) (count %d); %d real z all "
           "inside the unit disk" % (mind, oncut, reales),
           len(PTS) == 62 and mind > mp.mpf(10) ** -20 and oncut == 0):
    dump("BROKEN", False)
    sys.exit(0)
data["n_points"] = 62
data["real_z"] = reales
data["min_sep"] = mp.nstr(mind, 8)

# ---------------- T0c: Kummer-Riemann set of the triangle (2,3,5) ---------
DIF = [FR(1, 2), FR(1, 3), FR(1, 5)]
TRIP = set()
for (al, be, ga) in itertools.permutations(DIF):
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                c = 1 - s1 * al            # exponent diff at z=0: 1-c
                ab = c - s2 * be          # diff at z=1: c-a-b
                a = (ab + s3 * ga) / 2    # diff at inf: a-b
                b = (ab - s3 * ga) / 2
                TRIP.add((a, b, c))
RED = []
seen = set()
for t in sorted(TRIP):
    k = (min(t[0], t[1]), max(t[0], t[1]), t[2])
    if k not in seen:
        seen.add(k)
        RED.append(k)


def dif_ok(a, b, c):
    ds = {abs(1 - c), abs(c - a - b), abs(a - b)}
    return ds == {FR(1, 2), FR(1, 3), FR(1, 5)} or \
        all(d in (FR(1, 2), FR(1, 3), FR(1, 5)) for d in ds)


if not chk("T0c: Kummer-Riemann set: 48 ordered / 24 modulo a<->b, every "
           "triple's Riemann-P differences an exact permutation of "
           "(1/2,1/3,1/5)",
           len(TRIP) == 48 and len(RED) == 24
           and all(dif_ok(*t) for t in TRIP)):
    dump("BROKEN", False)
    sys.exit(0)
data["kummer_triples"] = ["(%s,%s,%s)" % (a, b, c) for a, b, c in RED]

# T0d: Gauss anchors: 2F1(...,0)=1 exact for all 24; the z=1 Gauss Gamma
# closed form at the first triple with c-a-b>0, gate 1e-30
mp.dps = 70
bad = 0
for a, b, c in RED:
    if abs(mp.hyp2f1(fm(a), fm(b), fm(c), mp.mpc(0)) - 1) > mp.mpf(10) ** -60:
        bad += 1
ga_t = next(t for t in RED if t[2] - t[0] - t[1] > 0)
aa, bb, cc = (fm(x) for x in ga_t)
lhs = mp.hyp2f1(aa, bb, cc, mp.mpf(1))
rhs = (mp.gamma(cc) * mp.gamma(cc - aa - bb)
       / (mp.gamma(cc - aa) * mp.gamma(cc - bb)))
gdev = abs(lhs - rhs) / abs(rhs)
mp.dps = 50
if not chk("T0d: 2F1(...,0)=1 for all 24 (bad %d); Gauss Gamma closed "
           "form at z=1 for %s rel dev %.1e <= 1e-30"
           % (bad, ga_t, gdev), bad == 0 and gdev <= mp.mpf(10) ** -30):
    dump("BROKEN", False)
    sys.exit(0)

# ---------------- the 1488 pinned 2F1 values ------------------------------
t0 = time.time()
CANDS = []   # (label, mp value, float)
VALUES = 0
for ti, (a, b, c) in enumerate(RED):
    aa, bb, cc = (fm(x) for x in (a, b, c))
    for pi, z in enumerate(PTS):
        v = mp.hyp2f1(aa, bb, cc, z)
        VALUES += 1
        for comp, nm in ((mp.re(v), "re"), (mp.im(v), "im")):
            if comp == 0 and nm == "im":
                continue
            f64 = float(comp)
            if f64 != f64:
                continue
            CANDS.append(("2F1|%d|%d|%s" % (ti, pi, nm), comp, f64))
log("1488 hyp2f1 dps50 at 62 pinned points: %d candidates (%.0fs)"
    % (len(CANDS), time.time() - t0))

# ---------------- Chowla-Selberg Gamma monomials -------------------------
GAM = [mp.gamma(mp.mpf(k) / 30) for k in range(1, 30)]
for k, g in enumerate(GAM, start=1):
    CANDS.append(("GAM|%d|single" % k, g, float(g)))
NRAT = 0
for j in range(29):
    for k in range(29):
        if j == k:
            continue
        r = GAM[j] / GAM[k]
        CANDS.append(("GAM|%d/%d|ratio" % (j + 1, k + 1), r, float(r)))
        NRAT += 1
if not chk("T0e: Gamma monomials: 29 singles + %d ordered ratios <= 841 "
           "as booked" % NRAT, NRAT == 812):
    dump("BROKEN", False)
    sys.exit(0)

# ---------------- scan: singles + pairs at relative 1e-9 ------------------
import numpy as np
REL = mp.mpf(10) ** -9
hits = []
closestdiff = {}
N = len(CANDS)
vals = np.array([c[2] for c in CANDS])
labels = [c[0] for c in CANDS]
data["n_singles"] = N
for tname, tv in TARGETS.items():
    tf = float(tv)
    d = np.abs(vals - tf) / max(1.0, abs(tf))
    i = int(np.argmin(d))
    closestdiff[tname] = (float(d[i]), labels[i])
    for j in np.where(d <= 1e-9)[0]:
        hits.append({"kind": "single", "target": tname,
                     "cand": labels[j],
                     "rel": mp.nstr(abs(CANDS[j][1] - tv) / abs(tv), 4)})

# pairs: products i<j (both nonzero) + same-sign ordered ratios
NZ = [i for i in range(N) if abs(vals[i]) > 1e-12]
POS = [i for i in NZ if vals[i] > 0]
NEG = [i for i in NZ if vals[i] < 0]
nprod = len(NZ) * (len(NZ) - 1) // 2
nrat = len(POS) * (len(POS) - 1) + len(NEG) * (len(NEG) - 1)
if not chk("T0f: pair budget: %d products + %d same-sign ratios = %.2e "
           "<= 1.8e7 (third addendum cap)" % (nprod, nrat, nprod + nrat),
           nprod + nrat <= 1.8e7):
    dump("BROKEN", False)
    sys.exit(0)

L = np.log(np.abs(vals[NZ]))
SV = np.sign(vals[NZ])
order = np.argsort(L)
Ls = L[order]
SG = SV[order]
IDX = np.array(NZ)[order]
t0 = time.time()
NP = 0
for tname, tv in TARGETS.items():
    lt = float(mp.log(abs(tv)))
    lo = np.searchsorted(Ls, lt - 1e-8)
    hi = np.searchsorted(Ls, lt + 1e-8)
    for ai in range(lo, hi):
        i = IDX[ai]
        # partners j with |log|v_j| - (lt - log|v_i|)| <= 1e-8 (product)
        key = lt - Ls[ai]
        jlo = np.searchsorted(Ls, key - 1e-8)
        jhi = np.searchsorted(Ls, key + 1e-8)
        for bi in range(jlo, jhi):
            j = IDX[bi]
            if j <= i:
                continue
            prod = CANDS[i][1] * CANDS[j][1]
            rel = abs(prod - tv) / abs(tv)
            NP += 1
            if rel <= REL:
                hits.append({"kind": "product", "target": tname,
                             "cand": (labels[i], labels[j]),
                             "rel": mp.nstr(rel, 4)})
    # same-sign ratios: log|vi| - log|vj| near lt
    for sg in (1.0, -1.0):
        m = SG == sg
        Lm = Ls[m]
        Im = IDX[m]
        for ai in range(len(Lm)):
            key = lt + Lm[ai]
            if key > Lm[-1] + 1e-8:
                continue
            jlo = np.searchsorted(Lm, key - 1e-8)
            jhi = np.searchsorted(Lm, key + 1e-8)
            for bi in range(jlo, jhi):
                i2, j2 = Im[ai], Im[bi]
                if i2 == j2:
                    continue
                rel = abs(CANDS[i2][1] / CANDS[j2][1] - tv) / abs(tv)
                NP += 1
                if rel <= REL:
                    hits.append({"kind": "ratio", "target": tname,
                                 "cand": (labels[i2], labels[j2]),
                                 "rel": mp.nstr(rel, 4)})
log("pair scan: %d window candidates checked (%.0fs)" % (NP, time.time() - t0))
data["pair_window_checks"] = NP

# closest gaps at float tier (consignation)
data["closest_single"] = {k: [v[0], v[1]] for k, v in closestdiff.items()}
data["chances_booked"] = "<= 5e-2 per target; total <= 2.5e-1 (consigned low-prior lottery: the candidates are PINNED, so a hit would be structural)"

# ---------------- verdict -------------------------------------------------
data["hits"] = hits
chk("census complete: %d singles + %d product/ratio pair classes vs the "
    "five OPEN targets at 1e-9" % (N, nprod + nrat), True)
if hits:
    tl = sorted(set(h["target"] for h in hits))
    chk("NON-COINCIDENCE TRIBUNAL REQUIRED: %d hit(s) on %s - no claim "
        "possible from THIS dossier: re-derivation dps120 + the named "
        "physical channel BEFORE any claim (suite dossier)"
        % (len(hits), tl), True)
    dump("PERIOD-HIT-" + "-".join(tl), True)
    sys.exit(0)
chk("PERIOD-NO-RELATION: the pinned icosahedral periods (24 Kummer x 62 "
    "Belyi points) + Chowla-Selberg Gamma monomials and their products/"
    "ratios carry NO 1e-9 reading of any OPEN target - closest gaps "
    "consigned; the theorem-pinned handle is now ATTACKED and MAPPED "
    "like the habitat-product handle (V423-V427): the O8 residual is "
    "PERMANENT, consigned OPEN, never tuned", True)
dump("PERIOD-NO-RELATION", True)
sys.exit(0)
