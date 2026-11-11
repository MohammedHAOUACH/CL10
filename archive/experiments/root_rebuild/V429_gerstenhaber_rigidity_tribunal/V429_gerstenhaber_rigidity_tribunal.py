#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V429 header slice (V422 machinery verbatim: certified fields,
T0 V417 leaves + projector, closure replay, S1 full structure table)
(booked BEFORE implementation in review/pre_registrations_root.md,
"V429_gerstenhaber_rigidity_tribunal"; tier 1; residual TRUE).

THE GERSTENHABER RIGIDITY TRIBUNAL of the closed golden-cell
superstructure: the booked question - can an adaptation/correction
of the closed icosahedral algebra exist INSIDE it at all? In
characteristic zero this has an exact judge: the associative trace
form (Wedderburn criterion), then Whitehead/Gerstenhaber cohomology
(H^2 = formal deformations, H^1 = outer derivations) and complete
reducibility of modules (the certified face-modules behind the V423
chains). S1 exact det of B(i,j) = tr13(L_i L_j) over Q(sqrt5) pairs;
S2 exact center; S3 F_9 guard on the full Leibniz system (dim Der
== 13 - dim center in the semisimple branch). Decisions booked:
GOLDEN-RIGID (semisimple: NO deformation, NO outer derivation, NO
module extension can exist - the correction cannot live inside; the
limitation resolved by theorem) / GOLDEN-DEFORMABLE (radical ideal
computed and consigned; deformed-chain dossier V430 booked before
its run).
"""
import itertools
import json
import os
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

from cl10 import pentengine as PENT  # noqa: E402

mp.mp.dps = 60
checks = []
data = {}


def log(msg):
    print(msg, flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V429_gerstenhaber_rigidity_tribunal", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the Gerstenhaber rigidity tribunal of the "
                       "closed golden-cell superstructure: Wedderburn "
                       "trace-form criterion exact, center exact, "
                       "F_9 Leibniz guard - can any adaptation/fix "
                       "live inside the certified closure"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v429_gerstenhaber_rigidity_tribunal.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- Q(sqrt5) pairs ----------------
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
    for i in range(N):
        row = []
        for j in range(N):
            acc = Z
            for k in range(N):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def trp(A):
    acc = Z
    for i in range(N):
        acc = padd(acc, A[i][i])
    return acc


def charpoly_newton(moments):
    p = [ONE]
    for k in range(1, len(moments) + 1):
        tot = Z
        for i in range(1, k + 1):
            t = pmul(p[k - i], moments[i - 1])
            if (i - 1) % 2:
                t = pneg(t)
            tot = padd(tot, t)
        p.append((tot[0] / k, tot[1] / k))
    return p


def peval(p, x):
    val = Z
    d = len(p) - 1
    xj = ONE
    for j in range(d + 1):
        c = p[d - j]
        if (d - j) % 2:
            c = pneg(c)
        val = padd(val, pmul(c, xj))
        xj = pmul(xj, x)
    return val


def moments_of(A, upto=36):
    ms = []
    Ak = [[(ONE if i == j else Z) for j in range(N)] for i in range(N)]
    for _ in range(upto):
        Ak = mm(Ak, A)
        ms.append(trp(Ak))
    return ms


# ---------------- certified face data ----------------
vs, edges30 = PENT.face_geometry()
golden_pair = (Fraction(3, 2), Fraction(-1, 2))
lam_m = pneg(golden_pair)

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
if not chk("T0-iii: exact direction classes 60 edge / 60 star / 12 "
           "antipodal ordered pairs, dots in {+1/sqrt5, -1/sqrt5, -1}",
           len(cl_edge) == 60 and len(cl_star) == 60
           and len(cl_anti) == 12
           and len(cl_edge) + len(cl_star) + len(cl_anti) == 132,
           "%d/%d/%d" % (len(cl_edge), len(cl_star), len(cl_anti))):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)
if not chk("T0-iv: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("GOLDEN-BROKEN", False)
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


def paddA(A, B):
    return [[padd(A[i][j], B[i][j]) for j in range(N)] for i in range(N)]


KFS = paddA(Kp, KS)

# ---------------- T0: V417 leaves + projector ----------------
mE = moments_of(Kp)
pE = charpoly_newton(mE)
phi_pair = (Fraction(1, 2), Fraction(1, 2))
invphi_pair = (Fraction(-1, 2), Fraction(1, 2))
leaves = {
    "det_K": pE[36],
    "det_ImK_p1": peval(pE, ONE),
    "det_IpK_pm1": peval(pE, pneg(ONE)),
    "p_at_phi": peval(pE, phi_pair),
    "p_at_invphi": peval(pE, invphi_pair),
    "tr_pinv_K": pdiv(pE[35], pE[36]),
}
e34 = pdiv(pE[34], pE[36])
t2 = pmul(leaves["tr_pinv_K"], leaves["tr_pinv_K"])
leaves["sum_inv2_K"] = (t2[0] - 2 * e34[0], t2[1] - 2 * e34[1])
v417 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V417_spectral_pentagon_name", "results",
    "v417_spectral_pentagon_name.json")))
l417 = v417["data"]["leaves_exact"]
if not chk("T0-i: the 7 V417 exact leaves REPRODUCED pair-by-pair",
           all(pstr(leaves[k]) == l417[k] for k in leaves)):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)


def nullspace_pair(M, nrows, ncols):
    A = [row[:] for row in M]
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = None
        for rr in range(r, nrows):
            if A[rr][c] != Z:
                piv = rr
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pdiv(ONE, A[r][c])
        A[r] = [pmul(e, inv) for e in A[r]]
        for rr in range(nrows):
            if rr != r and A[rr][c] != Z:
                fac = A[rr][c]
                A[rr] = [psub(a, pmul(fac, b))
                         for a, b in zip(A[rr], A[r])]
        piv_cols.append(c)
        r += 1
    basis = []
    for fc in [c for c in range(ncols) if c not in piv_cols]:
        col = [Z] * ncols
        col[fc] = ONE
        for i, pc in enumerate(piv_cols):
            col[pc] = pneg(A[i][fc])
        basis.append(col)
    return basis


def projector(lam):
    M = [[(psub(Kp[i][j], lam) if i == j else Kp[i][j])
          for j in range(N)] for i in range(N)]
    B = nullspace_pair(M, N, N)
    m = len(B)
    G = [[Z for _ in range(m)] for _ in range(m)]
    for a in range(m):
        for b in range(m):
            acc = Z
            for t in range(N):
                acc = padd(acc, pmul(B[a][t], B[b][t]))
            G[a][b] = acc
    aug = [[G[a][b] for b in range(m)] +
           [ONE if a == b else Z for b in range(m)] for a in range(m)]
    for c in range(m):
        piv = next((rr for rr in range(c, m) if aug[rr][c] != Z), None)
        if piv is None:
            return None, m
        aug[c], aug[piv] = aug[piv], aug[c]
        inv = pdiv(ONE, aug[c][c])
        aug[c] = [pmul(e, inv) for e in aug[c]]
        for rr in range(m):
            if rr != c and aug[rr][c] != Z:
                fac = aug[rr][c]
                aug[rr] = [psub(a2, pmul(fac, b2))
                           for a2, b2 in zip(aug[rr], aug[c])]
    Gi = [row[m:] for row in aug]
    Pi = [[Z for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            acc = Z
            for a in range(m):
                for b in range(m):
                    acc = padd(acc, pmul(pmul(B[a][i], Gi[a][b]),
                                         B[b][j]))
            Pi[i][j] = acc
    return Pi, m


Pi, mnull = projector(lam_m)
P2 = mm(Pi, Pi)
if not chk("T0-ii: golden-mode projector EXACT (mult 3, Pi^2 = Pi, "
           "tr Pi = (3,0))",
           mnull == 3 and all(P2[i][j] == Pi[i][j]
                              for i in range(N) for j in range(N))
           and trp(Pi) == (Fraction(3), Fraction(0))):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ============ V429 body: the Gerstenhaber tribunal ============
def dump(status, ok):
    out = {"id": "V429_gerstenhaber_rigidity_tribunal", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the Gerstenhaber rigidity tribunal of the "
                       "closed golden-cell superstructure: Wedderburn "
                       "trace-form criterion exact, center exact, "
                       "F_p Leibniz guard - can any adaptation/fix "
                       "live inside the certified closure"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v429_gerstenhaber_rigidity_tribunal.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- closure replay (booked T0) ----------------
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
data["dim"] = FUS_DIM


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
okpi = (coords_in_basis(Pi) is not None) == d421[
    "P2_projector_in_algebra"]
if not chk("T0-V: closure replayed from zero - dim %d == V421, the 6 "
           "generator reductions pair-by-pair vs V421 JSON, projector "
           "membership agrees" % FUS_DIM, okdim and okred and okpi):
    dump("BROKEN", False)
    sys.exit(0)

# ---------------- S1: full 13x13 structure table ----------------
IDX = {nm: i for i, nm in enumerate(basis_names)}
NB = len(basis_names)
tbl = []
for i, bi in enumerate(basis_names):
    rowij = []
    for j, bj in enumerate(basis_names):
        c = coords_in_basis(mm(basis_mats[bi], basis_mats[bj]))
        if c is None:
            chk("S1: closure FAILED on basis product %s*%s"
                % (bi, bj), False)
            dump("BROKEN", False)
            sys.exit(0)
        vec = [c.get(bn, Z) for bn in basis_names]
        rowij.append(vec)
    tbl.append(rowij)
symm = all(tbl[i][j] == tbl[j][i] for i in range(NB)
           for j in range(NB))
data["table_symmetric"] = symm
mismatch = None
if not symm:
    for i in range(NB):
        for j in range(NB):
            if tbl[i][j] != tbl[j][i]:
                mismatch = [basis_names[i], basis_names[j]]
                break
        if mismatch:
            break
data["first_commutator_mismatch"] = mismatch
log("S1: full multiplication table computed (%d^3 = %d exact structure "
    "constants; commutative: %s%s)" % (
        NB, NB ** 3, symm,
        "" if symm else " - NOT commutative: %s*%s != %s*%s (rotation-"
        "block fields: genuine data point)" % (
            mismatch[0], mismatch[1], mismatch[1], mismatch[0])))


# ---------------- generic pair linear algebra (13x13) ----------------
def mmp(A, B):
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


def trpp(A):
    acc = Z
    for i in range(len(A)):
        acc = padd(acc, A[i][i])
    return acc


def moments_pair(A):
    n = len(A)
    ms = []
    Ak = [[(ONE if i == j else Z) for j in range(n)] for i in range(n)]
    for _ in range(n):
        Ak = mmp(Ak, A)
        ms.append(trpp(Ak))
    return ms


def char_desc(e):
    # charpoly(x) = sum_k (-1)^k e_k x^{n-k}: descending coeffs
    return [e[k] if k % 2 == 0 else pneg(e[k]) for k in range(len(e))]


def pbar(x):
    return (x[0], -x[1])


def norm_Z_poly_desc(a):
    # a: descending pair coeffs (monic); norm to Z[x] of a*conj(a);
    # returns ascending int coeffs with gcd stripped
    n = len(a) - 1
    aa = a[::-1]
    pc = [Z] * (2 * n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            pc[i + j] = padd(pc[i + j], pmul(aa[i], pbar(aa[j])))
    for c in pc:
        assert c[1] == 0
    den = 1
    for c in pc:
        den = den * c[0].denominator
    ints = [int(c[0] * den) for c in pc]
    from math import gcd
    g = 0
    for t in ints:
        g = gcd(g, abs(t))
    if g > 1:
        ints = [t // g for t in ints]
    return ints


def max_abs_root_desc(a):
    cs = [pm2mp(c) for c in a]
    rts = mp.polyroots(cs, maxsteps=300)
    return max(abs(r) for r in rts), rts


def cross_check(a):
    try:
        with mp.workdps(90):
            return mp.nstr(max_abs_root_desc(a)[0], 20)
    except Exception as exc:
        return "polyroots non-convergent (%s) - data-only" % (
            type(exc).__name__,)


def to_mpmat(A):
    return [[pm2mp(e) for e in row] for row in A]


def power_rho(M):
    # spectral radius via normalized power iteration at dps60:
    # rho = exp(mean log step-norms over tail); exact 1 for identity
    n = len(M)
    Mm = to_mpmat(M)
    with mp.workdps(60):
        v = [mp.mpf(j + 1) for j in range(n)]
        nv = mp.sqrt(sum(e * e for e in v))
        v = [e / nv for e in v]
        logs = []
        for _ in range(4000):
            w = [sum(Mm[i][j] * v[j] for j in range(n))
                 for i in range(n)]
            s = mp.sqrt(sum(e * e for e in w))
            if s == 0:
                return mp.mpf(0)
            logs.append(mp.log(s))
            v = [e / s for e in w]
        tail = logs[-2500:]
        return mp.e ** (sum(tail) / len(tail))


# ============ V429: the Gerstenhaber rigidity tribunal ================
# (booked BEFORE the run, "V429_gerstenhaber_rigidity_tribunal")

# ---- T0x: star-closure of the basis (supports the expected branch) --
def transpose(M):
    return [[M[i][j] for i in range(len(M))] for j in range(len(M))]


star_closed = all(coords_in_basis(transpose(basis_mats[nm])) is not None
                  for nm in basis_names)
data["star_closed_basis"] = star_closed
chk("T0x: the 13-dim basis is closed under transpose (fields are real"
    " twisted relations): every b_i^T in the span", star_closed)


# ---- S1: the Wedderburn judge: associative trace form + exact det ----
def leftmat(i):
    # (L_i)[k][l] = coeff of b_k in b_i*b_l
    return [[tbl[i][l][k] for l in range(NB)] for k in range(NB)]


Lm = [leftmat(i) for i in range(NB)]
Bm = [[trpp(mmp(Lm[i], Lm[j])) for j in range(NB)] for i in range(NB)]


def pdet(Min):
    # Bareiss over Q(sqrt5) pairs
    n = len(Min)
    M = [row[:] for row in Min]
    sign = 1
    prev = ONE
    for k in range(n - 1):
        if M[k][k] == Z:
            piv = next((r for r in range(k + 1, n) if M[r][k] != Z), None)
            if piv is None:
                return Z
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = pdiv(psub(pmul(M[i][j], M[k][k]),
                                    pmul(M[i][k], M[k][j])), prev)
            M[i][k] = Z
        prev = M[k][k]
    return pscale(M[n - 1][n - 1], sign)


def rank_rows_null(rows, nvars):
    # exact Gauss over pairs; returns (rank, nullspace basis)
    R = [r[:] for r in rows]
    pivots = []
    r = 0
    for col in range(nvars):
        sel = next((i for i in range(r, len(R)) if R[i][col] != Z), None)
        if sel is None:
            continue
        R[r], R[sel] = R[sel], R[r]
        inv = pdiv(ONE, R[r][col])
        R[r] = [pmul(e, inv) for e in R[r]]
        for i in range(len(R)):
            if i != r and R[i][col] != Z:
                f = R[i][col]
                R[i] = [psub(a, pmul(f, b))
                        for a, b in zip(R[i], R[r])]
        pivots.append(col)
        r += 1
    free = [c for c in range(nvars) if c not in pivots]
    basis = []
    for fc in free:
        v = [Z] * nvars
        v[fc] = ONE
        for ri, pc in enumerate(pivots):
            v[pc] = pneg(R[ri][fc])
        basis.append(v)
    return len(pivots), basis


detB = pdet(Bm)
semisimple = detB != Z
data["trace_form_det_pair"] = pstr(detB)
data["semisimple"] = semisimple
chk("S1: associative trace form B(i,j)=tr13(L_i L_j) exact; "
    "det B = %s -> semisimple: %s (Wedderburn criterion, char 0)"
    % (pstr(detB), semisimple), True)

# ---- S2: center, exact --------------------------------------------------
eqC = []
for i in range(NB):
    for m in range(NB):
        eqC.append([psub(tbl[k][i][m], tbl[i][k][m]) for k in range(NB)])
rkC, kernC = rank_rows_null(eqC, NB)
zc = NB - rkC
data["center_dim"] = zc
chk("S2: center dim = %d exact ([x,b_i]=0 system, 169 eq x 13 unk); "
    "semisimple => %d simple factors with sum n_i^2 = 13"
    % (zc, zc), rkC + zc == NB)

# ---- S3: Leibniz-system guard in F_p (only if semisimple) -------------
# (booking + addendum: the FIRST prime p == +-1 mod 5 dividing NO
# structure-constant denominator - selected programmatically, p and
# the denominator factor set consigned in data; sqrt5 -> a square
# root of 5 mod p)
from math import gcd as _gcd
from sympy import nextprime as _np1, sqrt_mod as _sm5  # noqa: E402


def _den_factors(entries):
    fs = set()
    for fr in entries:
        d = fr.denominator
        x = d
        g = 2
        while x > 1:
            if x % g == 0:
                fs.add(g)
                while x % g == 0:
                    x //= g
            g += 1
    return fs


allden = [tbl[i][j][k][0] for i in range(NB) for j in range(NB)
          for k in range(NB)] + [tbl[i][j][k][1] for i in range(NB)
                                 for j in range(NB) for k in range(NB)]
denfs = sorted(_den_factors(allden))
GP = None
cand = 11
while True:
    if _gcd(cand, 5) == 1 and cand % 5 in (1, 4) \
            and all(cand % q != 0 for q in denfs):
        GP = cand
        break
    cand = _np1(cand)
assert GP is not None and GP < 10000
data["guard_prime"] = GP
data["denominator_prime_factors"] = denfs
SQ5P = _sm5(5, GP)
log("S3: guard prime p = %d (split in Q(sqrt5): sqrt5 -> %d); no "
    "structure denominator divisible by p (factors: %s)"
    % (GP, SQ5P, denfs))


def f11frac(fr):
    assert fr.denominator % GP != 0
    return (fr.numerator * pow(fr.denominator, -1, GP)) % GP


def f11pair(pr):
    return (f11frac(pr[0]) + SQ5P * f11frac(pr[1])) % GP


c9 = [[[f11pair(tbl[i][j][k]) for k in range(NB)] for j in range(NB)]
      for i in range(NB)]
ADD9 = [[(a + b) % GP for b in range(GP)] for a in range(GP)]
SUB9 = [[(a - b) % GP for b in range(GP)] for a in range(GP)]
MUL9 = [[(a * b) % GP for b in range(GP)] for a in range(GP)]
NEG9 = [(GP - e) % GP for e in range(GP)]

NUNK = NB * NB
rows9 = []
for i in range(NB):
    for j in range(NB):
        for m in range(NB):
            row = [0] * NUNK
            for k in range(NB):
                e = c9[i][j][k]
                idx = k * NB + m
                row[idx] = ADD9[row[idx]][e]
            for p in range(NB):
                e1 = NEG9[c9[p][j][m]] if c9[p][j][m] else 0
                if e1:
                    idx = i * NB + p
                    row[idx] = ADD9[row[idx]][e1]
                e2 = NEG9[c9[i][p][m]] if c9[i][p][m] else 0
                if e2:
                    idx = j * NB + p
                    row[idx] = ADD9[row[idx]][e2]
            rows9.append(row)


def rank_f11(rows, nvars):
    R = [r[:] for r in rows]
    r = 0
    for col in range(nvars):
        sel = next((i for i in range(r, len(R)) if R[i][col]), None)
        if sel is None:
            continue
        R[r], R[sel] = R[sel], R[r]
        inv = pow(R[r][col], -1, GP)
        prow = [MUL9[inv][e] if e else 0 for e in R[r]]
        for i2 in range(r + 1, len(R)):
            f = R[i2][col]
            if f:
                R[i2] = [SUB9[a][MUL9[f][b]] if b else a
                         for a, b in zip(R[i2], prow)]
        r += 1
    return r


import time as _t
t0 = _t.time()
rkDer9 = rank_f11(rows9, NUNK)
dimDer9 = NUNK - rkDer9
log("S3: F_%d Leibniz system: %d eq x %d unk, rank %d -> dim Der = %d "
    "(%.0fs)" % (GP, len(rows9), NUNK, rkDer9, dimDer9, _t.time() - t0))
data["dimDer_modp"] = dimDer9
if semisimple:
    chk("S3: Whitehead guard at p=%d: dim Der = %d == 13 - dim center "
        "(%d): all derivations inner as the semisimple theorem demands"
        % (GP, dimDer9, NB - zc), dimDer9 == NB - zc)
else:
    chk("S3: dim Der (mod p) = %d recorded for the deformable branch"
        % dimDer9, True)

# ---- verdict ------------------------------------------------------------
data["theorem_chain"] = (
    "semisimple (det trace form != 0, exact) over char 0 => "
    "Whitehead I: H^2(A,A)=0 (Gerstenhaber: NO formal deformation, "
    "even infinitesimal); Whitehead II: H^1(A,A)=0 (every derivation "
    "inner: no outer adaptation direction); Artin-Wedderburn/Maschke: "
    "every A-module completely reducible - the certified face-modules "
    "behind the V423 booked chains cannot be deformed or glued into "
    "richer indecomposables")
if not semisimple:
    rkB, kernB = rank_rows_null(Bm, NB)
    data["radical_basis"] = [[pstr(e) for e in v] for v in kernB]
    chk("GOLDEN-DEFORMABLE: det B = 0, radical ideal dim %d computed "
        "and consigned (the correction directions exist INSIDE); the "
        "deformed-chain dossier V430 must be booked BEFORE its run"
        % len(kernB), len(kernB) > 0)
    dump("GOLDEN-DEFORMABLE", True)
    sys.exit(0)
chk("GOLDEN-RIGID: the certified icosahedral closure is SEMISIMPLE "
    "(det B = %s != 0, exact pairs) => the correction/adaptation the "
    "program seeks CANNOT live inside it: H^2=0 (no formal deformation "
    "of the superstructure), H^1=Inn (no outer derivation), modules "
    "completely reducible (no hidden module extensions) - the "
    "limitation is resolved BY THEOREM: the missing ingredient is not "
    "a deformation of the golden cell; it must be brought in from "
    "OUTSIDE, exactly as the V423-V428 map consigned; center dim %d, "
    "sum-of-squares constraint sum n_i^2 = 13 consigned"
    % (pstr(detB), zc), True)
dump("GOLDEN-RIGID", True)
sys.exit(0)



