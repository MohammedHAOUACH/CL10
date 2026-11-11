#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V432 header slice (booked BEFORE implementation in
review/pre_registrations_root.md, "V432_verlinde_pinned_census"
(+ ADDENDA 2026-11-11, consumed before run); tier 1; category
root_rebuild; suite 301; campagne « input exterieur » : TROISIEME
forme nommee - CONSTANTE EPINGLEE PAR THEOREME).

THE THIRD BOOKED FORM OF EXTERNAL INPUT, FIRST VERSENT: data pinned
by a theorem, from OUTSIDE the corpus. The Kac-Peterson/WZW theorem
pins the modular data of SU(2)_10 (level k = 10 FIXED by the
icosahedral E8 datum of the corpus, NOT a dial): quantum dimensions
d_j = sin(pi(j+1)/12)/sin(pi/12) (primaries j = 0..10, 11 primaries
- addendum (i)), modular S_jk = sqrt(1/6) sin(pi(j+1)(k+1)/12),
conformals h_j = j(j+2)/48, total quantum dimension D with
D^2 = somme_j d_j^2 = 6/sin^2(pi/12), c = 3k/(k+2) = 5/2. ALL these
values live in the real quartic subfield Q(2cos(pi/12)) =
Q(sqrt2,sqrt3), minimal polynomial x^4 - 4x^2 + 1 - STRICTLY BIGGER
than the Q(sqrt5) of the V421/V430 closure: the input is genuinely
external (witnessed: d_1 = t is NOT a Q(sqrt5) pair - pslq guard).
Exact arithmetic by modular polynomials over Q (Fraction, basis
1,t,t^2,t^3, t = 2cos(pi/12), reduction t^4 = 4t^2 - 1) - NO float
enters the pinned values. T0 GUARDS (the theorem as a guard-rail):
(i) exact identity somme_j d_j^2 = 6/sin^2(pi/12) (the j = 11 term
is zero, sum over the 11 primaries is the booked identity verbatim);
(ii) the fusion matrices computed by VERLINDE (N_a)_{bc} =
somme_x S_ax S_bx S_cx / S_0x (addendum (ii): exponent 1, not 2)
from the EXACT S are EXACTLY the tridiagonal adjacency of the
fusion graph (path on 11 nodes - addendum (i)) for a = 1, and
N_a = U_a(N_1/2) (Chebyshev 2nd kind) for every a, with truncation
U_11(N_1/2) = 0 EXACT - the theorem verifies itself in exact;
(iii) S symmetric, S^2 = C (addendum: C = I for SU(2), all
primaries self-conjugate) EXACT, S S^dag = I at dps60.
LEGENDE 1 (census): the pinned constants (d_j, ratios S_0j = d_j/D,
lambda_1^(a) = 2cos(pi(a+1)/12 the spectrum of N_1, h_j rationals,
D, c = 5/2) and their products, quotients, sums, differences of
pairs and triples - V419/V420 protocol verbatim (singles, pairs,
triples, dedup by exact value, tol max(1e-9, 1e-9*|target|)) on
the five OPEN targets. Booked chance <= 1e-2 per cible CONSIGNEE.
LEGENDE 2 (operator): the booked lambda_1^(a) >= 0 (a = 0..5:
2cos(pi/12), sqrt3, sqrt2, 1, 2cos(5pi/12), 0 - SIX values,
addendum (iv)) enter as kappa in the CERTIFIED non-factorized
operator of V431: X = Bhat (x) I36 + kappa I8 (x) Mhat (V431
machinery recopiee verbatim: clocks, basis_mats, normcell, and the
CORRECTED commuting binomial X^n = somme_j C(n,j) kappa^(n-j)
A^j (x) M^(n-j) for the exact dps50 extension), 3 booked clocks
x 13 certified fields x 6 kappa = 234 chains (booked text said
"441" - addendum (iv): 3 x 13 = 39 per kappa; the booked chance
<= 1e-1 per cible stays CONSERVATIVE), float64 prescan n = 1..48,
exact dps50 extension for candidates F_10 in (0.9, 1.001], <= 12,
float-vs-exact deviation consigned at rung 10. Booked readout
d10 = F_10; DOOR 1e-9 relative, NEAR 5e-4. Decisions booked:
VERLINDE-CENSUS-MAP / VERLINDE-READ-<target> (hit <= 1e-9: the
dossier V434_ingredient_tribunal is OBLIGATORY and MUST be BOOKed
BEFORE any tribunal measure, V427 protocol) / VERLINDE-NEAR-<...>
on the leg-2 readout (escalade reserved, idem V431). NO claim can
leave this dossier without the tribunal. GPU consigne immotive
(field arithmetic + 11x11 + 288x288 float64 + mpmath <= 12).
Provenance externe verifiee le jour du booking: web search of the
door decimals (0.96387...) - ZERO hit toward any published known
constant (consigned in data).
"""
import json
import math
import os
import sys
import time
import itertools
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
    out = {"id": "V432_verlinde_pinned_census", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the theorem-pinned SU(2)_10 modular-data "
                       "census (quantum dimensions, modular S, "
                       "conformals, D, c over the exact quartic "
                       "field Q(2cos pi/12), self-verified by the "
                       "Verlinde formula) plus the same pinned "
                       "lambda >= 0 couplings fed through the "
                       "certified non-factorized habitat operator "
                       "of V431, judged through the rung-10 channel "
                       "against the five OPEN V419 targets"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v432_verlinde_pinned_census.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- exact arithmetic in Q(t), t = 2cos(pi/12) --------
# basis 1,t,t^2,t^3 of Fractions, reduction t^4 = 4t^2 - 1
# (minimal polynomial x^4 - 4x^2 + 1, irreducible - guard below).
# No float enters the pinned values.
F0 = Fraction(0)
F1 = Fraction(1)
FZ = (F0, F0, F0, F0)
FONE = (F1, F0, F0, F0)


def fadd(x, y):
    return tuple(a + b for a, b in zip(x, y))


def fsub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def fneg(x):
    return tuple(-a for a in x)


def fscale(x, c):
    return tuple(a * c for a in x)


def fmul(x, y):
    c = [F0] * 7
    for i in range(4):
        if x[i] == 0:
            continue
        for j in range(4):
            c[i + j] += x[i] * y[j]
    # t^4 = 4t^2 - 1 ; t^5 = 4t^3 - t ; t^6 = 15t^2 - 4
    r0 = c[0] - c[4] - 4 * c[6]
    r1 = c[1] - c[5]
    r2 = c[2] + 4 * c[4] + 15 * c[6]
    r3 = c[3] + 4 * c[5]
    return (r0, r1, r2, r3)


def _finv(x):
    # inverse by Gauss-Jordan on the 4x4 multiplication matrix of x
    # over Q (irreducible polynomial => every non-zero is invertible)
    Amat = [[F0] * 5 for _ in range(4)]
    for b in range(4):
        col = fmul(x, tuple(F1 if k == b else F0 for k in range(4)))
        for i in range(4):
            Amat[i][b] = col[i]
    for b in range(4):
        Amat[b][4] = F1 if b == 0 else F0
    for col in range(4):
        piv = next((r for r in range(col, 4) if Amat[r][col] != 0),
                   None)
        if piv is None:
            raise ZeroDivisionError("zero divisor in Q(t)")
        Amat[col], Amat[piv] = Amat[piv], Amat[col]
        inv = 1 / Amat[col][col]
        Amat[col] = [e * inv for e in Amat[col]]
        for r in range(4):
            if r != col and Amat[r][col] != 0:
                f = Amat[r][col]
                Amat[r] = [a - f * b for a, b in zip(Amat[r],
                                                     Amat[col])]
    return tuple(Amat[i][4] for i in range(4))


def fdiv(x, y):
    return fmul(x, _finv(y))


def fconj(x):
    # Galois automorphism t -> -t (fixes t^2, i.e. sqrt3; flips
    # sqrt2 and sqrt6)
    return (x[0], -x[1], x[2], -x[3])


def fstr(x):
    return "(%s, %s, %s, %s)" % x


def feval(x, tv):
    acc = mp.mpf(0)
    pw = mp.mpf(1)
    for i in range(4):
        acc += mp.mpf(x[i].numerator) / mp.mpf(x[i].denominator) * pw
        pw *= tv
    return acc


TT = (F0, F1, F0, F0)                    # t itself
T2 = fmul(TT, TT)                        # t^2 = 2 + sqrt3
S3 = fsub(T2, fscale(FONE, 2))           # sqrt3
S2 = fsub(fmul(T2, TT), fscale(TT, 3))   # sqrt2
C30 = fscale(S3, Fraction(1, 2))         # cos(pi/6) = sqrt3/2


def fmm(A, B):
    n = len(A)
    out = [[FZ for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            a = A[i][k]
            if a == FZ:
                continue
            for j in range(n):
                if B[k][j] != FZ:
                    out[i][j] = fadd(out[i][j], fmul(a, B[k][j]))
    return out


# guard: t satisfies x^4 - 4x^2 + 1 = 0 EXACTLY, and the polynomial
# is irreducible over Q (no rational root; no quadratic factorization
# (x^2+a x+b)(x^2-a x+d): a(d-b)=0, bd=1, b+d-a^2=-4 -> a=0 forces
# b+d=-4,bd=1 (b,d = -2+-sqrt3 not rational), b=d forces b^2=1 and
# a^2 = 2b+4 in {2,6}, not a rational square).
okpol = fadd(fsub(fmul(T2, T2), fscale(T2, 4)), FONE) == FZ


def _poly_val(coeffs, r):
    acc = F0
    for c in reversed(coeffs):
        acc = acc * r + c
    return acc


# rational roots of x^4-4x^2+1 must fail (candidates +-1)
okirr = all(_poly_val([1, 0, -4, 0, 1], r) != 0 for r in (F1, -F1))
# quadratic factorization over Q: x^4-4x^2+1 = (x^2+a x+b)(x^2-a x+d)
# requires a(d-b)=0, bd=1, b+d-a^2=-4; with a=0: b,d roots of
# Z^2+4Z+1 (discriminant 12, not a square); with b=d: b^2=1 and
# a^2 = 4+2b in {2, 6}, neither a square.
okirr = (okirr and math.isqrt(12) ** 2 != 12 and
         math.isqrt(2) ** 2 != 2 and math.isqrt(6) ** 2 != 6)
if not chk("FIELD-irr: t = 2cos(pi/12) satisfies x^4 - 4x^2 + 1 = 0 "
           "EXACTLY and the polynomial is irreducible over Q "
           "(no rational root, no quadratic factorization - field "
           "arithmetic with exact inverses is valid)",
           okpol and okirr):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# pinned field elements + booked factor assert sqrt(1/6) = s2*s3/6
# (addendum (iii): the booked /12 fails the booked assert (^2=1/6))
SFAC = fscale(fmul(S2, S3), Fraction(1, 6))     # sqrt(1/6)
okpin = (fmul(S3, S3) == (F1 + F1 + F1, F0, F0, F0)
         and fmul(S2, S2) == (F1 + F1, F0, F0, F0)
         and fmul(C30, C30) == (Fraction(3, 4), F0, F0, F0)
         and fmul(SFAC, SFAC) == (Fraction(1, 6), F0, F0, F0))
# consign the addendum witness: the booked /12 factor squares to
# 1/24, NOT 1/6 - the booked assert itself condemns the /12 slip
SFAC_SLIP = fscale(fmul(S2, S3), Fraction(1, 12))
data["addendum_iii_witness"] = {
    "s2s3_over_6_sq": fstr(fmul(SFAC, SFAC)),
    "s2s3_over_12_sq": fstr(fmul(SFAC_SLIP, SFAC_SLIP))}
if not chk("FIELD-pin: exact pins s3 = t^2 - 2 with s3^2 = 3, "
           "s2 = t^3 - 3t with s2^2 = 2, c30 = s3/2, and the booked "
           "assert (s2*s3/6)^2 = 1/6 for sqrt(1/6) - ADDENDA "
           "(iii): /12 fails the booked assert, /6 passes it", okpin):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# ---------------- exact cos/sin tables at multiples of pi/12 -------
# COS[m] = cos(m*pi/12), m = 0..12, Chebyshev recurrence
# C_{m+1} = t*C_m - C_{m-1} with C_0 = 1, C_1 = t/2.
COS = [FZ] * 13
COS[0] = FONE
COS[1] = fscale(TT, Fraction(1, 2))
for m in range(1, 12):
    COS[m + 1] = fsub(fmul(TT, COS[m]), COS[m - 1])


def SINM(m):
    """exact sin(pi*m/12) for any integer m, via period 24 and
    antisymmetry, sin(pi*m/12) = cos(pi*(6-m)/12) for 0 <= m <= 12."""
    m = m % 24
    if m > 12:
        return fneg(SINM(24 - m))
    if m == 0:
        return FZ
    return COS[abs(6 - m)]


TV60 = None
with mp.workdps(50):
    TV50 = 2 * mp.cos(mp.pi / 12)
oktrig = True
for m in range(13):
    if abs(feval(COS[m], TV50) - mp.cos(mp.pi * m / 12)) > mp.mpf(
            10) ** -45:
        oktrig = False
for m in range(25):
    if abs(feval(SINM(m), TV50) - mp.sin(mp.pi * m / 12)) > mp.mpf(
            10) ** -45:
        oktrig = False
if not chk("TRIG-table: the 13 exact cos(m pi/12) by Chebyshev and "
           "25 exact sin(pi m/12) by period-24 reduction agree with "
           "mp.cos/mp.sin at 50 dps (deviation < 1e-45)", oktrig):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# ---------------- SU(2)_10 modular data, exact ---------------------
K_LV = 10          # level FIXED by the icosahedral E8 datum (booking)
NP = K_LV + 1      # primaries j = 0..10 (addendum (i))
DIM = NP
d = [fdiv(SINM(j + 1), SINM(1)) for j in range(NP)]
S = [[fmul(SFAC, SINM((j + 1) * (k + 1))) for k in range(NP)]
     for j in range(NP)]
D2 = FZ
for j in range(NP):
    D2 = fadd(D2, fmul(d[j], d[j]))
SIN2_12 = fscale(fsub(FONE, C30), Fraction(1, 2))   # sin^2(pi/12)
D2_BOOK = fdiv((F1 + F1 + F1 + F1 + F1 + F1, F0, F0, F0), SIN2_12)
DV = fadd((F1 * 6, F0, F0, F0), fscale(S3, 2))      # D = 6 + 2 sqrt3
okt01 = (D2 == D2_BOOK and fmul(DV, DV) == D2)
data["T0-i_detail"] = {
    "sum_dj_sq": fstr(D2), "booked_6_over_sin2": fstr(D2_BOOK),
    "D_exact": fstr(DV), "D_nstr": mp.nstr(feval(DV, TV50), 16),
    "note": "the booked sum over j = 0..11 carries the zero term "
            "j = 11; the identity is the booked one verbatim"}
if not chk("T0-i: exact identity somme_j d_j^2 = 6/sin^2(pi/12) "
           "(11 primaries; D = 6 + 2*sqrt3 is an exact square root "
           "of D^2 in the field)", okt01):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# d_1 = t EXACTLY and NOT a Q(sqrt5) pair: the externality of the
# input is TESTED, not assumed (plan check 2).
okext = (d[1] == TT)
with mp.workdps(80):
    _tval = 2 * mp.cos(mp.pi / 12)
    _r = mp.pslq([mp.mpf(1), mp.sqrt(5), _tval], tol=1e-70,
                 maxcoeff=10 ** 8)
    _sq5 = mp.sqrt(5)
    okext = okext and (_r is None)
    _min = None
    for _a in range(-200, 201):
        for _b in range(-200, 201):
            v = abs(_tval - (_a + _b * _sq5))
            if _min is None or v < _min:
                _min = v
okext = okext and _min > mp.mpf(10) ** -8
data["EXT-witness"] = {
    "d1_equals_t_exact": str(d[1] == TT),
    "pslq_1_sqrt5_t_no_relation_maxcoeff_1e8": str(_r is None),
    "closest_pair_a_plus_b_sqrt5_|ab|<=200": mp.nstr(_min, 6)}
if not chk("EXT-Q5: d_1 = 2cos(pi/12) is EXACTLY t and is NOT a "
           "pair a + b*sqrt5 (pslq at 80 dps, maxcoeff 1e8: no "
           "relation; closest bounded pair off by > 1e-8) - the "
           "pinned input lives STRICTLY OUTSIDE the Q(sqrt5) "
           "closure of V421/V430", okext):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# T0-ii: VERLINDE (exponent 1 per addendum (ii)) vs exact
# tridiagonal adjacency; N_a = U_a(N_1/2) for every a; U_11(N_1/2)=0.
NVER = []
okt02 = True
for a in range(NP):
    Ma = [[FZ for _ in range(NP)] for _ in range(NP)]
    for b in range(NP):
        for c in range(NP):
            acc = FZ
            for x in range(NP):
                if S[0][x] == FZ:
                    okt02 = False
                    continue
                acc = fadd(acc, fdiv(fmul(fmul(S[a][x], S[b][x]),
                                          S[c][x]), S[0][x]))
            if acc[1:] != (F0, F0, F0):
                okt02 = False
            Ma[b][c] = acc[0]
    NVER.append(Ma)
NPATH = [[(F1 if abs(i - j) == 1 else F0) for j in range(NP)]
         for i in range(NP)]
okt02 = okt02 and NVER[1] == NPATH
# U_a(N_1/2) matrix recurrence: M_0 = I, M_1 = N_1,
# M_{a+1} = N_1 M_a - M_{a-1}   (i.e. U_a(N_1/2) with 2x -> N_1)
IDENT = [[(F1 if i == j else F0) for j in range(NP)]
         for i in range(NP)]


def _mmq(A, B):
    n = len(A)
    return [[sum((A[i][k] * B[k][j] for k in range(n)), F0)
             for j in range(n)] for i in range(n)]


# Chebyshev 2nd kind evaluated on the exact adjacency:
# M_a = U_a(NPATH/2): M_0 = I, M_1 = NPATH,
# M_{a+1} = NPATH M_a - M_{a-1}   (2x -> NPATH)
Ms = [IDENT, NPATH]
for aa in range(1, 11):
    P = _mmq(NPATH, Ms[aa])
    Ms.append([[x - y for x, y in zip(rp, rq)]
               for rp, rq in zip(P, Ms[aa - 1])])
# compare Verlinde N_a with U_a(N_1/2) = Ms[a] for every primary
for a in range(NP):
    if NVER[a] != Ms[a]:
        okt02 = False
# booked truncation: U_11(N_1/2) = 0 EXACT (Cayley-Hamilton for
# the path on 11 nodes, char poly U_11(x/2))
okt02 = okt02 and all(all(e == 0 for e in row) for row in Ms[11])
if not chk("T0-ii: the fusion matrices from VERLINDE (N_a)_{bc} = "
           "sum_x S_ax S_bx S_cx / S_0x (addendum (ii)) on the "
           "EXACT S equal EXACTLY the path adjacency (a = 1) and "
           "N_a = U_a(N_1/2) for ALL 11 a; truncation U_11(N_1/2) "
           "= 0 EXACT - the Kac-Peterson theorem verifies itself "
           "in exact", okt02):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# T0-iii: S symmetric; S^2 = C = I EXACT (addendum (i): SU(2)
# primaries are self-conjugate); S S^dag = I at dps60.
oks3 = all(S[j][k] == S[k][j] for j in range(NP) for k in range(NP))
S2M = fmm(S, S)
oks3 = oks3 and all(
    S2M[j][k] == (FONE if j == k else FZ)
    for j in range(NP) for k in range(NP))
with mp.workdps(60):
    tm = 2 * mp.cos(mp.pi / 12)
    Smp = [[feval(S[j][k], tm) for k in range(NP)]
           for j in range(NP)]
    dev60 = max(
        abs(sum(Smp[j][x] * Smp[x][k] for x in range(NP))
            - (1 if j == k else 0))
        for j in range(NP) for k in range(NP))
oks3 = oks3 and dev60 < mp.mpf(10) ** -50
data["T0-iii_dev_dps60"] = mp.nstr(dev60, 6)
if not chk("T0-iii: S symmetric, S^2 = I EXACT in the field "
           "(C = conjugaison = identity for SU(2), addendum (i)), "
           "S S^dag = I at dps60 (dev %s)" % data["T0-iii_dev_dps60"],
           oks3):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)
data["pinned_pool"] = {
    "d_j": [mp.nstr(feval(v, TV50), 14) for v in d],
    "S_0j": [mp.nstr(feval(S[0][j], TV50), 14) for j in range(NP)],
    "lambda_spectre_N1": [
        mp.nstr(2 * mp.cos(mp.pi * m / 12), 14)
        for m in range(1, NP + 1)],
    "h_j": [str(Fraction(j * (j + 2), 48)) for j in range(NP)],
    "D": mp.nstr(feval(DV, TV50), 14), "c": "5/2"}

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
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)
data["booked_chance_per_cible"] = (
    "census: <= 1e-2; operator: <= 1e-1 (234 chaines x 48 rungs "
    "reelles, addendum (iv) - grille reelle STRICTEMENT plus "
    "petite que la grille bookee, chance conservante)")
data["LOOPF"] = repr(LOOPF)
data["web_provenance"] = (
    "web search 2026-11-11 (jour du booking) des decimales de la "
    "porte 0.9638787569864106 / 0.96387875 : ZERO hit vers une "
    "constante publiee connue (consigne)")

# ---------------- LEGENDE 1: census of the pinned constants -------
# V419/V420 protocol verbatim: singles, pairs, triples, dedup by
# exact value, tol max(1e-9, 1e-9*|target|), sign +- tests.
POOL = {}


def _add(name, v):
    POOL[name] = v


for j in range(NP):
    _add("d%d" % j, d[j])
for j in range(NP):
    _add("S0_%d" % j, S[0][j])           # S_0j = d_j/D
for m in range(1, NP + 1):
    _add("lam%d" % m, fscale(COS[m], 2))  # lambda_1^(m-1) = 2cos
for j in range(NP):
    _add("h%d" % j, (Fraction(j * (j + 2), 48), F0, F0, F0))
_add("D", DV)
_add("c", (Fraction(5, 2), F0, F0, F0))
# Galois conjugates t -> -t (conjugation leg of the booking pool)
_seen = {}
for nm, v in list(POOL.items()):
    if v not in _seen:
        _seen[v] = nm
for nm in list(POOL):
    cv = fconj(POOL[nm])
    if cv not in _seen:
        _seen[cv] = nm + "~"
        POOL[nm + "~"] = cv
npool = len(POOL)
core_names = ([("d%d" % j) for j in range(NP)] +
              [("S0_%d" % j) for j in range(NP)] +
              [("lam%d" % m) for m in range(1, NP + 1)] +
              ["D", "c"])

exprs = {}


def add(v, name):
    if v is not None:
        exprs.setdefault(v, name)


names = sorted(POOL)
for a, b in itertools.combinations(names, 2):
    add(fadd(POOL[a], POOL[b]), "%s + %s" % (a, b))
    add(fmul(POOL[a], POOL[b]), "%s * %s" % (a, b))
for a, b in itertools.permutations(names, 2):
    add(fsub(POOL[a], POOL[b]), "%s - %s" % (a, b))
    if POOL[b] != FZ:
        add(fdiv(POOL[a], POOL[b]), "%s / %s" % (a, b))
for a, b in itertools.combinations_with_replacement(core_names, 2):
    for c in core_names:
        if POOL[c] != FZ:
            add(fdiv(fmul(POOL[a], POOL[b]), POOL[c]),
                "(%s * %s) / %s" % (a, b, c))
            add(fdiv(fadd(POOL[a], POOL[b]), POOL[c]),
                "(%s + %s) / %s" % (a, b, c))
data["census_pool_names"] = npool
data["n_distinct_values"] = len(exprs)
if not chk("CENSUS-expr: %d pinned values (pool + conjugees t->-t), "
           "%d distinct exact expressions within booked bound "
           "(<= 1200000)" % (npool, len(exprs)),
           len(exprs) <= 1200000):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

chits = []
best = {k: (None, mp.inf) for k in TARGETS}
ntests = 0
with mp.workdps(40):
    tv40 = 2 * mp.cos(mp.pi / 12)
    for vval, name in exprs.items():
        mv = feval(vval, tv40)
        for tname, tv in TARGETS.items():
            for sgn in (1, -1):
                ntests += 1
                dd = abs(sgn * mv - tv)
                tol = max(mp.mpf(10) ** -9,
                          mp.mpf(10) ** -9 * abs(tv))
                if dd <= tol:
                    chits.append([name, fstr(vval), tname,
                                  mp.nstr(dd, 3)])
                if dd < best[tname][1]:
                    best[tname] = (name, dd)
data["census_scan"] = {
    "ntests": ntests,
    "hits": chits,
    "best_per_target": {k: [best[k][0], mp.nstr(best[k][1], 4),
                            mp.nstr(best[k][1] / abs(TARGETS[k]), 6)]
                        for k in TARGETS},
    "chance_booked": "<= 1e-2 par cible (singles+paires+triples, "
                     "bandes 1e-9 relatif) CONSIGNEE"}
if not chk("CENSUS-scan: %d tests executed (booked bound "
           "2 x 10^6), %d hits at 1e-9" % (ntests, len(chits)),
           ntests <= 2000000):
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)
census_reads = list(chits)
data["census_best_rel_per_cible"] = {
    k: (None if best[k][0] is None else
        [best[k][0], mp.nstr(best[k][1] / abs(TARGETS[k]), 8)])
    for k in TARGETS}
log("census: %d tests, %d hits; closest rel gap %s"
    % (ntests, len(chits),
       mp.nstr(min(best[k][1] / abs(TARGETS[k])
                   for k in TARGETS), 4)))

# ---------------- certified face data (V429/V431 slice verbatim) --
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def pstr(x):
    return "(%s, %s)" % x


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
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)
if not chk("FD-ii: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("VERLINDE-BROKEN", False)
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


# ---------------- closure replay: the 13 certified basis fields ----
# (V431/V429 tranche verbatim - the OPERANDS Mhat of the operator
# leg; the V429 projector-membership leg is not exercised)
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

v421 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V421_golden_cell_superstructure_closure", "results",
    "v421_golden_cell_superstructure_closure.json")))
d421 = v421["data"]
okdim = FUS_DIM == d421["P2_dim"] == 13
okred = True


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
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# ---------------- V424 float machinery (V431 verbatim) -------------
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
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)

# ---------------- T0: the 13 certified basis fields, rhos consignes -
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
    dump("VERLINDE-BROKEN", False)
    sys.exit(0)
data["basis_rho_zeros_excluded"] = zero_rho

# ---------------- kappa pool: the booked lambda >= 0 from EXACT ----
KPOOL = {
    "2cos(pi/12)": fscale(COS[1], 2),
    "sqrt3": fscale(COS[2], 2),
    "sqrt2": fscale(COS[3], 2),
    "1": fscale(COS[4], 2),
    "2cos(5pi/12)": fscale(COS[5], 2),
    "0": fscale(COS[6], 2),
}
with mp.workdps(50):
    _kmap = {k: feval(v, TV50) for k, v in KPOOL.items()}
KPOOL_F = {k: float(_kmap[k]) for k in KPOOL}
KPOOL_MP = {k: _kmap[k] for k in KPOOL}
data["kappa_pool_exact"] = {k: fstr(v) for k, v in KPOOL.items()}
data["kappa_pool_float"] = KPOOL_F
chk("T0-kappa: the 6 booked lambda_1^(a) >= 0 (a = 0..5, addendum "
    "(iv)) are the EXACT field values 2cos(m pi/12), m = 1..6, "
    "from the same Chebyshev table the Verlinde guard verified - "
    "AUCUN cadran",
    all(KPOOL[k] == fscale(COS[m], 2)
        for k, m in (("2cos(pi/12)", 1), ("sqrt3", 2), ("sqrt2", 3),
                     ("1", 4), ("2cos(5pi/12)", 5), ("0", 6)))
    and KPOOL["sqrt3"] == S3 and KPOOL["sqrt2"] == S2
    and KPOOL["0"] == FZ and KPOOL["1"] == FONE)

# ---------------- the 234 booked chains (float64 prescan) ----------
NMAX = int(os.environ.get("V432_NMAX", "48"))
GRID_BUDGET = 1300.0
grid_mode = "n<=48"
hits = []
chains = {}
live_float = {tk: None for tk in TARGETS}
live_d10 = {tk: None for tk in TARGETS}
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
data["chains_built"] = len(chains)
data["chains"] = chains

# ---------------- exact extension of the candidates (dps50) --------
# V431 CORRECTED machinery verbatim: X^n = sum_j C(n,j) kappa^(n-j)
# A^j (x) kappa-free M^(n-j) (the two kron terms commute); operands
# from the exact pairs / exact field polynomials at dps50.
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
cand_all = list(cand)
# CONSIGNEE rule refinement (cap 12 unchanged): candidates are
# DEDUPLICATED by their d10 value (relative 1e-12). kappa = 0 kills
# the Mhat term (X = Bhat (x) I36): the 13 field copies of that
# chain are ONE operator with ONE d10 value; without dedup the
# booked cap would be spent on 12 copies of one object and could
# squeeze out distinct candidates. Dedup keeps the booked cap and
# maximizes distinct-operator coverage.
ded = []
seen_vals = []
for g, k in cand_all:
    v = chains[k]["d10"]
    if any(abs(v - w) <= 1e-12 * max(1.0, abs(w)) for w in seen_vals):
        continue
    seen_vals.append(v)
    ded.append((g, k))
cand = ded[:12]
data["candidate_selection"] = {
    "rule": "F_10 in (0.9, 1.001] (booked) or d10 rel <= 5e-4 to "
            "any OPEN target; nearest-target first, cap 12; "
            "CONSIGNEE dedup by d10 value (kappa=0 degenerates "
            "the 13 fields to one operator)",
    "selected": [(k, mp.nstr(g, 6)) for g, k in cand],
    "candidates_before_dedup": len(cand_all),
    "distinct_d10_values": len(ded)}

mp_hits = []
with mp.workdps(50):
    for g, key in cand:
        cname, mnm, kn = key.split("|")
        klab = kn[2:]
        gz = CLOCKZ[cname]
        kap = mp.mpc(KPOOL_MP[klab])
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
        bestc = {tk: None for tk in TARGETS}
        for tk, tv in TARGETS.items():
            rel = abs(F10 - tv) / abs(tv)
            bestc[tk] = mp.nstr(rel, 8)
            if rel <= mp.mpf("5e-4"):
                mp_hits.append((key, 10, tk, rel,
                                "mp50-extension"))
        cd["mp_best_rel"] = bestc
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
# decision legs: the census hits at 1e-9 (LEGENDE 1, the booked
# tribunal trigger) and the d10 readout legs of the operator
# (LEGENDE 2: mp50-extension and float-d10, V424/V427/V431
# discipline; all other rungs consigned landscape).
door_reads = [(h[0], h[2], "census-1e-9") for h in census_reads]
for h in hits:
    if h[3] <= mp.mpf(1e-9) and h[4] in ("mp50-extension",
                                         "float-d10"):
        door_reads.append((h[0], h[2], h[4]))
dec = [h for h in hits
       if h[4] in ("mp50-extension", "float-d10")
       and h[3] <= mp.mpf("5e-4")]
land = [h for h in hits if h[4] == "landscape-consigne"]
data["landscape_hits_le_5e4_other_rungs"] = [
    (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in land]
if door_reads:
    tk = door_reads[0][1]
    chk("VERDICT: a pinned-constant leg reads/lands on cible %s "
        "(%s) at 1e-9 - CONSIGNEE, no claim; the dossier "
        "V434_ingredient_tribunal is OBLIGATORY and MUST be BOOKed "
        "BEFORE any tribunal measure (V427 protocol: re-derivation "
        "dps120 + construction audit, famille vs independant)"
        % (tk, door_reads[0][2]), True)
    data["hits"] = [(h[0], h[2], h[1]) for h in census_reads] + [
        (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in hits]
    dump("VERLINDE-READ-%s" % tk, True)
    sys.exit(0)
if dec:
    top = sorted(dec, key=lambda h: h[3])
    tk = top[0][2]
    chk("VERDICT: a pinned-kappa d10 leg lands on cible %s "
        "(rel %s, %s) - CONSIGNEE, no claim; escalade reservee "
        "idem V431 (the dossier V434_ingredient_tribunal MUST be "
        "BOOKed before any tribunal measure)"
        % (tk, mp.nstr(top[0][3], 8), top[0][4]), True)
    data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 8), h[4])
                    for h in hits]
    dump("VERLINDE-NEAR-%s" % tk, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: VERLINDE-CENSUS-MAP - the theorem-pinned constants "
    "(%d exact values + conjugees, %d distinct exact singles/pairs/"
    "triples, %d tests at 1e-9) and the pinned lambda >= 0 couplings "
    "fed through the certified non-factorized operator (%d chains "
    "x %d rungs, grid mode %s, %d exact mp50 candidate extensions "
    "at rung 10) read NO OPEN target: closest census rel gaps and "
    "closest d10 rel gaps consigned per cible (%d consigned "
    "landscape hits at other rungs, never claims)"
    % (npool, len(exprs), ntests, len(chains), NMAX, grid_mode,
       len(cand), len(land)), allok)
dump("VERLINDE-CENSUS-MAP", allok)
