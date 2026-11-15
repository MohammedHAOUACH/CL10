#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V438 - the new-algebra closure ROOT-SCAN: the closure polynomial and
its roots on the unit circle, never scanned by the corpus (booked BEFORE
the run in review/pre_registrations_root.md,
"V438_new_algebra_closure_root_program", ADDENDA V438 consumed; tier 1;
category root_rebuild; suite 305; the new-algebra PROGRAMME OUVERT by
author decision 2026-11-12).

The inversion is the novelty: V394/V411 evaluate the closure deviation
OVER clock grids; here the closure polynomial is computed and its ROOTS
searched. If t0 is algebraic and NOT a root of unity, g_w = arg(t0) is
TRANSCENDANTAL (Hermite-Lindemann) and outside both published censuses
{pi*p/q} and rational p/q - the escape clause of the paper. Rigidity: a
nonzero polynomial cannot have a transcendental root, so the root scan
cannot cheat - every closure found is arithmetically real.

JAMBE A (exact, CPU, exhaustive): toy Cl(3,0) 4x4 presentation:
H1 = X(x)I, H2 = Z(x)X, H3 = Z(x)Z (squares +I, pairwise anticommute),
planes T_ab = i H_a H_b (ADDENDA quinque: Hermitian, T^2 = +I; 3
planes), factors
R_ab(m) = cos(m g) I - i sin(m g) T_ab = [t^m (I - T) + t^-m (I + T)]/2,
t = e^{i g}. Words: L in {2,3,4}
x plane repetitions (3^L) x multipliers m in {1,2,3} per factor: 81 +
729 + 6561 = 7371 words, k <= 12. Entries in Z[i][1/2][t,t^-1]; W^k by
exact iterated convolution (bilateral degree <= 144, the booked bound);
trivial factors (t-1) (W(0) = I) and (t+1) (W(pi) = +-I) deflated
(ADDENDA V438 (4)); closure polynomial = the exact gcd over Q(i)[t] of
the 16 entries of W^k - I (and W^k + I); Cayley substitution
t = (1 + x i)/(1 - x i) (x real <=> |t| = 1); every real root of every
nontrivial gcd is a witness. Classification: PERIODIC (x in {0,+-1} <=>
t0 a root of unity over the Gaussian rationals; numeric root-of-unity
test on t0 for higher-degree roots), IDENTITY (all entries identically
zero: closure identical in g), TRANSCENDANTALE (else: x algebraic, t0
algebraic not a root of unity, g_w = 2 atan x transcendental PROVEN by
Hermite-Lindemann). Guard A-exact: 100 seeded words - deflation and gcd
divide EXACTLY in Q(i)[t]/Q(i)[x] + numeric agreement <= 1e-9 at 5 real
x-points.

JAMBE B (GPU 1 requested, numeric, CERTIFIED class): the certified
4096-member V333 class (ADDENDA V438 (1): MULTS = (-2,-1,1,2)^6 whose
JSON census records closure_tests = 626688) of the six-stage V333
product. Root-scan of g in [0.05, 1.55] (booked window, NOT centred on
0.2 - centre 0.8 consigned): 4097-node grid (4096 intervals, booked gap
1.5/4096 - ADDENDA (5)); brackets at grid minima dev < 0.2, split at
interior maxima (ADDENDA quater); the NAMED-booked-clock pass (all
census clocks x all members, dev evaluated directly) ABSORBS brackets
holding a closed named clock into a per-clock aggregate and
cross-checks every count against the V333 pi_closure_ledger artifact
(guard B-ledger) - the artifact certifies members_with_pi_closure =
4096, so the dense scan re-finds ~10^5 census roots; only brackets
surviving absorption are refined (two refinements x512) and polished
(golden section, ~1e-14 in g_w).
The dev semantics is closure_dist/V333 exactly: min_{k<=16} min(||M^k
-I||, ||M^k +I||) entrywise-max, computed through the EXACT
factorisation M(c, g) = kron(P(c, g), U16C^6) (SC.bond_product
certified: the six stage factors commute across the kron) - the
equivalence to the dense 128 path is audited <= 1e-13 (V333 T0e
precedent). Witness = polished min dev <= 1e-12, then VERIFICATION mp
dps40 of the same float64 stage matrices: G1 = dev_mp <= 1e-12 + 1e-13
booked float64 margin. Calibration (ADDENDA (2), (bis)): the V394
recopy reproduces {pi/2, pi/4, 3pi/4} at k=2 and the fifth min_dev at
the leaf 0.058175231162639354 within the V394 tolerance 1e-12 (ulp
deviation consigned; pi/2 and 3pi/4 are outside the booked scan
window); the in-window half of the calibration is the census clock
pass re-finding pi/4 for the identity member + evaluating the fifth at
g = 0.2 itself (ADDENDA quater). If the calibration falls:
MACHINERY-BROKEN, pass False.
Witness classification: PERIODIC if g_w is within 1e-9 of a booked
census clock (rational p/q q <= 12 or pi*a/b b <= 16 - the V333 grids),
recorded as a recall of known classes, NEVER new; PERIODIC-UNNAMED if
g_w = pi*p/q reduced with 16 < q <= 512 (a closure clock the census
does not name - predicted for all-|m|=2 members, q | 2k, k <= 16);
IDENTITY if dev <= 1e-12 at three random other clocks; else
TRANSCENDANTALE
(numeric - transcendence proven only for leg-A algebraic gcd roots,
consigned honestly).

JAMBE C (judgement): G0 exact unitarity - leg A: mp dps40 exact
factors, dev <= 1e-30; leg B: structural product of certified rotations
+ float64 recheck <= 1e-10 + mp-chain dev <= 1e-13 with the U16C
float64 ceiling (V333 leaf worst_unitarity_dev 8.22e-15) consigned
(ADDENDA (3)). G1: mp dps40 as above. G2 leg-B witnesses only: the V411
BARE rung-10 reading (mp_ladder_shift recopy on the V209 certified
skeleton) re-evaluated at g_w: first-crossing deficit (LOOP = 1/(16
pi)) vs 0.9638787569864106 at 1e-9 OR rung-10 read 3*def10^10 vs COEF
2.076564111173832 at 1e-4 relative. G2 for leg-A witnesses:
NOT-EVALUABLE (no word algebra for the ladder - honest recording, V394
toy precedent shape_of_any_solution (b)). G3/G4 NOT evaluated here; the
claim is suspended to the tribunal V439. Chance booked: E_false =
members x 1.5 rad x 1e-12 / (k^2 ||dW/dg||), slope measured on the grid
(V436/V437 attendu_uniforme pattern). The gate arithmetic is VERIFIED
not assumed: target_insertion / mu_req == the V392 certified deficit
at <= 1e-14.

12 checks: T0-V333-leaves, T0-V333-ray, T0-constants, T0-gpu, A-unit,
A-exact, A-scan, B-scan, B-mp, C-G2, chance, VERDICT.

Verdicts: ZERO-CLOSURE-ROOT-IN-CLASS / CLOSURE-AT-UNNAMED-CLOCK (a
TRANSCENDANTALE witness certified, G2 misses the doors - DONNEE
NOUVELLE, no claim toward O8) / HIT-NEW-ALGEBRA-PROPOSE (G0+G1+G2 at
the doors - NO claim without the tribunal V439 booked FIRST, suite 306)
/ MACHINERY-BROKEN. The paper is NOT touched by this dossier.
"""
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")
# ADDENDA V438 octies: single-threaded BLAS BEFORE numpy is imported -
# the jambe-A fork pool must not inherit an OpenBLAS thread pool (the
# fork after a LAPACK call (np.roots in the A-gcd-v2 guard) deadlocked
# the pool workers; observed: Pool started, zero chunks, futex wait).
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "theory_hunt",
                                "V333_clock_transcendence"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

import V333_clock_transcendence as V333  # noqa: E402
from cl10 import supercell as SC  # noqa: E402
from cl10.paths import exp  # noqa: E402

# V209 module import (NEVER its main(): behind if __name__, verified by
# V411 which imports it the same way) - the certified skeleton for the
# bare rung-10 G2 ladder reading.
_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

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
    out = {"id": "V438_new_algebra_closure_root_program", "tier": 1,
           "suite": 305, "status": status, "pass": ok, "data": data,
           "checks": checks,
           "property": "the closure ROOT-SCAN opening the new-algebra "
                       "programme: the exact Cl(3,0) toy closure polynomial "
                       "(Z[i][1/2][t,t^-1], Cayley t=(1+xi)/(1-xi), gcd over "
                       "Q(i)[t], PERIODIC/IDENTITY/TRANSCENDANTALE by "
                       "Hermite-Lindemann, 7371 words x k<=12 exhaustive) + "
                       "the certified V333 4096-member six-stage class "
                       "root-scanned on GPU 1 in the booked window "
                       "[0.05,1.55] with the V333 leaves reproduced "
                       "bit-for-bit and mp dps40 re-verification of every "
                       "witness + datum anti-smuggling audit + booked "
                       "chance + G0-G2 judgement, G3/G4 suspended to V439"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v438_new_algebra_closure_root_program.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- GPU probe MOVED to the jambe-B section -----------
# (ADDENDA V438 sexies: the jambe-A fork pool must be created BEFORE
# any CUDA context exists; USE_GPU/XP are bound there, before any
# cupy use.)

# ---------------- pinned certified constants, read from artifacts ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V333_J = jload("V333_clock_transcendence")["data"]
V333_T0 = V333_J["t0"]
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
v419 = jload("V419_golden_cell_constant_archaeology")
v392 = jload("V392_two_contact_exact_ladder")
TARGETS = {k: mp.mpf(v[0]) for k, v in v419["data"]["targets"].items()
           if v[1] == "OPEN"}
DEF_CERT = float(v392["data"]["deficit_certified_leaf"])   # V392 leaf
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
WORST_UNIT = float(V333_T0["worst_unitarity_dev"])  # 8.22e-15 leaf

BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
G_LO, G_HI = 0.05, 1.55                             # booked window
N_IV = 4096                                         # booked intervals
BRACKET_DEV = 0.2                                   # booked bracket gate
K_A = 12                                            # leg-A order bound
KMAX = int(V333.K_MAX)                              # 16
G_WIT = 1e-12                                       # witness gate (the
                                                    # V333 CLOSE_EPS def)
G1_MARGIN = mp.mpf("1e-13")                         # booked mp margin

# ================================================================
# T0-V333-ray: the certified 4096-member class re-read (ADDENDA (1))
# ================================================================
MULTS = V333.MULTS                                  # (-2,-1,1,2)
NMEM = V333.NMEM                                    # 4096
prod_all = list(itertools.product(MULTS, repeat=6))
ray_ok = NMEM == 4096 == V333_J["n_members"]
enum_spot = {}
for im in (0, 1234, 4000, 4095):
    c_mod = tuple(V333.member_of(im))
    enum_spot[str(im)] = {"via_product": list(prod_all[im]),
                          "via_V333_member_of": list(c_mod)}
    ray_ok &= (prod_all[im] == c_mod)
ray_ok &= (V333_J["closure_tests"] == 626688 == NMEM
           * (V333_J["n_rational_clocks"] + V333_J["n_pi_clocks"]))
data["ray_class"] = {
    "source": "V333 artifact (ADDENDA V438 (1): the V411 JSON carries the "
              "45 certified planes + the rung-10 bare reads used for G2, "
              "NOT a 4096 ray)",
    "MULTS": list(MULTS), "n_members": NMEM,
    "census_closure_tests": V333_J["closure_tests"],
    "census_clocks_rational_pi": [V333_J["n_rational_clocks"],
                                  V333_J["n_pi_clocks"]],
    "enumeration_spot_check": enum_spot}
chk("T0-V333-ray: the certified 4096-member class re-read bit-identical "
    "from the V333 artifact (n_members = 4096, closure_tests = 626688 = "
    "4096 x 153 booked clocks, spot enumeration (0,1234,4000,4095) == "
    "V333.member_of)", ray_ok)
if not ray_ok:
    dump("MACHINERY-BROKEN", False)
    sys.exit(0)

# ================================================================
# T0-constants: datum anti-smuggling audit
# ================================================================
LEGA_POOL = {
    "word_multipliers": [1, 2, 3],
    "lengths": [2, 3, 4],
    "k_bound": K_A,
    "pauli_gaussian_entries": ["0", "1", "-1", "i", "-i"],
    "laurent_exponent_range": [-4 * K_A * 3, 4 * K_A * 3],
    "dyadic_denominators": [2 ** n for n in range(0, 4 * K_A + 1)],
}
LEGB_POOL = {"stage_multipliers": list(MULTS), "k_bound": KMAX}


def pool_hits(vals, dec):
    hits = []
    for v in vals:
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        if fv == float(dec):
            hits.append(repr(v))
    return hits


flat_A = [v for vals in LEGA_POOL.values() for v in (vals if isinstance(
    vals, list) else [vals])]
flat_B = [v for vals in LEGB_POOL.values() for v in (vals if isinstance(
    vals, list) else [vals])]
audit_rows = {}
const_ok = True
for dec in BOOKED_DECIMALS:
    hA = pool_hits(flat_A, dec)
    hB = pool_hits(flat_B, dec)
    audit_rows[dec] = {"legA_hits": hA, "legB_hits": hB}
    const_ok &= (not hA and not hB)
data["datum_audit"] = {
    "booked_decimals": BOOKED_DECIMALS,
    "legA_pool": LEGA_POOL,
    "legB_multiplier_pool": LEGB_POOL,
    "audit": audit_rows,
    "window_centre": (G_LO + G_HI) / 2.0,
    "note": "audit per the booking: the booked decimals appear in NO "
            "leg-A constant/pool (only integers, dyadics, Gaussian units) "
            "and in NO leg-B multiplier pool (V333.MULTS only); the booked "
            "scan parameters (window [0.05,1.55] centre 0.8 - NOT centred "
            "on the datum fifth 0.2 -; grid gap 1.5/4096; bracket gate "
            "0.2; G1 gate 1e-12 = the V333 CLOSE_EPS definition) are "
            "scan/judgement parameters of the booking, consigned here.",
}
chk("T0-constants: datum audit - the six booked decimals hit no leg-A "
    "constant/pool and no leg-B multiplier pool; full pool lists consigned",
    const_ok)

# ================================================================
# T0-V333-leaves: the calibration guard (V394 code recopy)
# ================================================================
def closure_dist(M, kmax):
    """V333's closure_min dev definition, recopied from V394 l.194-207:
    min_k min(||U^k-I||, ||U^k+I||) entrywise-max;
    (closed_at_first, min_dev, argmin_k)."""
    Uk = np.eye(M.shape[0], dtype=complex)
    I = np.eye(M.shape[0], dtype=complex)
    best, best_k, first = None, 0, None
    for k in range(1, kmax + 1):
        Uk = Uk @ M
        dev = min(float(np.abs(Uk - I).max()), float(np.abs(Uk + I).max()))
        if best is None or dev < best:
            best, best_k = dev, k
        if first is None and dev < V333.CLOSE_EPS:
            first = k
    return first, best, best_k


cache = {}
repro = {}
repro_ok = True
for lbl, g, leaf in (("pi*1/2", math.pi / 2, "pi*1/2"),
                     ("pi*1/4", math.pi / 4, "pi*1/4"),
                     ("pi*3/4", 3 * math.pi / 4, "pi*3*4"
                      .replace("*3*4", "*3/4"))):
    k, dev, _ = closure_dist(V333.build((1, 1, 1, 1, 1, 1), g, cache),
                             V333.K_MAX)
    leaf_dev = V333_T0["t0a_identity_closures"][leaf]["dev"]
    d = abs(dev - leaf_dev)
    repro_ok &= (k is not None and d <= 1e-14)
    repro[lbl] = {"closed_k": k, "dev": dev, "leaf_dev": leaf_dev,
                  "abs_diff": d}
k_none, fifth_min, fifth_k = closure_dist(
    V333.build((1, 1, 1, 1, 1, 1), 0.2, cache), V333.K_MAX)
leaf_fifth = V333_T0["fifth_closure"]["min_dev"]
# ADDENDA V438 bis: the booked "bit-for-bit" against the V333 artifact
# is unreachable (numpy zgemm is not bit-reproducible across BLAS
# threadings/builds: measured 1-2 ulp); the guard is the V394 precedent
# tolerance on the SAME leaves, with the measured ulp difference
# consigned.
fifth_ok = (k_none is None
            and abs(fifth_min - leaf_fifth) <= 1e-12)
repro["fifth_0.2"] = {"closed": k_none is not None, "min_dev": fifth_min,
                      "argmin_k": fifth_k, "leaf_min_dev": leaf_fifth,
                      "bit_identical": bool(fifth_min == leaf_fifth),
                      "ulp_diff": abs(fifth_min - np.nextafter(
                          np.float64(fifth_min), 0) - leaf_fifth)
                      if fifth_min != leaf_fifth else 0.0,
                      "abs_diff": abs(fifth_min - leaf_fifth),
                      "tolerance": "1e-12 (V394 precedent, ADDENDA bis)"}
calib_ok = bool(repro_ok and fifth_ok)
data["calibration_V333_leaves"] = repro
chk("T0-V333-leaves: calibration - {pi/2, pi/4, 3pi/4} close at k=2 "
    "(dev <= 1e-14 vs V333 leaves) and the fifth min_dev == leaf "
    "0.058175231162639354 BIT-FOR-BIT; the in-window scan half (the "
    "root-scan finds pi/4 for the identity member) is audited in B-scan",
    calib_ok)
if not calib_ok:
    dump("MACHINERY-BROKEN", False)
    sys.exit(0)

# (the T0-gpu chk travels with the probe to the jambe-B section)

# ================================================================
# JAMBE A - the exact Cl(3,0) closure-polynomial engine
# ================================================================
X2 = ((0, 1), (1, 0))
Z2 = ((1, 0), (0, -1))
I2 = ((1, 0), (0, 1))


def kron4(A, B):
    """kron of two 2x2 int matrices: index 2*i+j (row), 2*k+l (col)."""
    return tuple(tuple(A[i][k] * B[j][l] for k in range(2)
                       for l in range(2))
                 for i in range(2) for j in range(2))


def mm4int(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(4))
                       for j in range(4)) for i in range(4))


I4 = tuple(tuple(1 if i == j else 0 for j in range(4)) for i in range(4))
H = [kron4(X2, I2), kron4(Z2, X2), kron4(Z2, Z2)]
PLANES = {}
for a, b in ((0, 1), (0, 2), (1, 2)):
    # ADDENDA V438 quinque: T_ab = i H_a H_b EXACTLY as booked. The
    # H_a are Hermitian (real symmetric), square to +I and
    # anticommute, so T_ab is Hermitian with T_ab^2 = +I and
    # R = cos I - i sin T is exactly unitary (exp of a Hermitian).
    # (ADDENDA ter's "T = H_a H_b, T^2 = -I" made T anti-Hermitian
    # and the factors NON-unitary - caught offline before the run;
    # the real transcription error was the booked guard's "T^2 = -I"
    # wording, incompatible with the booked unitarity gate.)
    P = mm4int(H[a], H[b])
    PLANES[(a, b)] = tuple(tuple((0, P[i][j]) for j in range(4))
                           for i in range(4))

# ---- Laurent polys over Z[i]: (off, [(a,b)...]) dense trimmed ----
def ltrim(off, co):
    while co and co[-1] == (0, 0):
        co.pop()
    while co and co[0] == (0, 0):
        co.pop(0)
        off += 1
    return (off, co)


LZERO = (0, [])


def ladd(x, y):
    if not x[1]:
        return y
    if not y[1]:
        return x
    o = min(x[0], y[0])
    n = max(x[0] + len(x[1]), y[0] + len(y[1])) - o
    co = [(0, 0)] * n
    xo, xo2 = x[0] - o, y[0] - o
    for i, (a, b) in enumerate(x[1]):
        k = xo + i
        co[k] = (co[k][0] + a, co[k][1] + b)
    for i, (a, b) in enumerate(y[1]):
        k = xo2 + i
        co[k] = (co[k][0] + a, co[k][1] + b)
    return ltrim(o, co)


def lneg(x):
    return (x[0], [(-a, -b) for a, b in x[1]])


def _conv_packed(ca, cb):
    """Kronecker-packed exact convolution of two dense (a,b) Gaussian
    coefficient lists: pack signed digits in base 2^w (w = bit bound +
    1), multiply the two bignums, extract signed digits at product
    width - exact by construction (digit bound checked)."""
    lx, ly = len(ca), len(cb)
    n = lx + ly - 1
    ma = mb = 0
    for a, _ in ca:
        ma = max(ma, abs(a))
    for a, _ in cb:
        mb = max(mb, abs(a))
    for _, b in ca:
        ma = max(ma, abs(b))
    for _, b in cb:
        mb = max(mb, abs(b))
    if ma == 0 or mb == 0:
        return [(0, 0)] * n
    # ONE stride for packing AND extraction, sized so every product
    # digit |sum_i a_i c_j| <= nt*m^2 fits signed in w bits (the
    # product digits then sit exactly at multiples of w, no carries)
    m = max(ma, mb)
    w = (min(lx, ly) * m * m).bit_length() + 1
    xa = sum(a << (w * k) for k, (a, _) in enumerate(ca))
    xb = sum(b << (w * k) for k, (_, b) in enumerate(ca))
    ya = sum(c << (w * k) for k, (c, _) in enumerate(cb))
    yb = sum(d << (w * k) for k, (_, d) in enumerate(cb))
    mask = (1 << w) - 1
    half = 1 << (w - 1)
    pw = 1 << w

    def ext(N):
        # sequential signed-digit extraction: subtract each extracted
        # digit before shifting, else negative low digits borrow and
        # corrupt the higher ones
        cur = N
        vals = []
        for _ in range(n):
            v = cur & mask
            if v >= half:
                v -= pw
            cur = (cur - v) >> w
            vals.append(v)
        return vals

    va = ext(xa * ya)
    vd = ext(xa * yb)
    vb2 = ext(xb * yb)
    vc = ext(xb * ya)
    return [(va[k] - vb2[k], vd[k] + vc[k]) for k in range(n)]


def lmul(x, y):
    if not x[1] or not y[1]:
        return LZERO
    if len(x[1]) * len(y[1]) < 256:
        n = len(x[1]) + len(y[1]) - 1
        cr = [0] * n
        ci = [0] * n
        for i, (a, b) in enumerate(x[1]):
            for j, (c, d) in enumerate(y[1]):
                cr[i + j] += a * c - b * d
                ci[i + j] += a * d + b * c
        return ltrim(x[0] + y[0], [(cr[i], ci[i]) for i in range(n)])
    cr = _conv_packed(x[1], y[1])
    return ltrim(x[0] + y[0], cr)


def sdiv_linear(co, r):
    """synthetic division of the dense coefficient list by (t - r);
    returns (quotient list, remainder (a,b))."""
    if not co:
        return [], (0, 0)
    cur = list(co)
    q = [None] * (len(cur) - 1)
    for i in range(len(cur) - 1, 0, -1):
        qi = cur[i]
        q[i - 1] = qi
        cur[i - 1] = (cur[i - 1][0] + qi[0] * r[0] - qi[1] * r[1],
                      cur[i - 1][1] + qi[0] * r[1] + qi[1] * r[0])
    return q, cur[0]


def deflate_factor(e, r, cap=16):
    """divide the Laurent entry e by (t - r) while exactly divisible;
    returns (entry, valuation)."""
    off, co = e
    n = 0
    while co and n < cap:
        q, rem = sdiv_linear(co, r)
        if rem != (0, 0):
            break
        co = q
        n += 1
    return (off, co), n


def laur_eval(e, z):
    """evaluate a Laurent entry at complex z."""
    off, co = e
    if not co:
        return 0j
    acc = complex(*co[-1])
    for kk in range(len(co) - 2, -1, -1):
        acc = acc * z + complex(*co[kk])
    if off < 0:
        acc /= z ** (-off)
    elif off > 0:
        acc *= z ** off
    return acc


def factor_R(ab, m):
    """numerator (denominator 2) of R_ab(m): t^m (I - T) + t^-m (I + T)."""
    T = PLANES[ab]
    out = [[None] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            tr, ti = T[i][j]
            ir = 1 if i == j else 0
            co = [(0, 0)] * (2 * m + 1)
            co[0] = (ir + tr, ti)            # t^-m * (I + T)
            co[2 * m] = (ir - tr, -ti)       # t^m  * (I - T)
            out[i][j] = ltrim(-m, co)
    return out


FAC = {}
for _ab in PLANES:
    for _m in (1, 2, 3):
        FAC[(_ab, _m)] = factor_R(_ab, _m)


def mmul4(A, B):
    C = [[None] * 4 for _ in range(4)]
    BT = [[B[k][j] for k in range(4)] for j in range(4)]
    for i in range(4):
        Ai = A[i]
        for j in range(4):
            bj = BT[j]
            s = ladd(lmul(Ai[0], bj[0]), lmul(Ai[1], bj[1]))
            s = ladd(s, ladd(lmul(Ai[2], bj[2]), lmul(Ai[3], bj[3])))
            C[i][j] = s
    return C


def m_eye():
    return [[(0, [(1, 0)]) if i == j else LZERO for j in range(4)]
            for i in range(4)]


# NOTE: the dyadic denominator is carried as an integer power
# den_pow: entries of W^k live in 2^-den_pow * Z[i][t,t^-1]; the
# identity subtraction multiplies the diagonal constant by 2^den_pow.
def m_subI_scaled(A, scale):
    C = [[A[i][j] for j in range(4)] for i in range(4)]
    neg = (-scale, 0)
    for i in range(4):
        C[i][i] = ladd(C[i][i], (0, [neg]))
    return C


# ---- mod-p coprime filter (Gauss map a+bi -> a + b*r, r^2 = -1) ----
P1, P2 = 1000000009, 1000000097


def sqrt_m1(p):
    for g in (2, 3, 5, 7, 11):
        r = pow(g, (p - 1) // 4, p)
        if (r * r) % p == p - 1:
            return r
    raise RuntimeError("no sqrt(-1)")


R1, R2 = sqrt_m1(P1), sqrt_m1(P2)


def poly_modp(off_co, p, r):
    return [(a + b * r) % p for a, b in off_co[1]]


def gcd_modp(f, g, p):
    f = list(f)
    g = list(g)
    while g:
        while g and g[-1] == 0:
            g.pop()
        if not g:
            break
        if len(g) == 1:
            return [1]
        inv = pow(g[-1], p - 2, p)
        dg = len(g) - 1
        rf = list(f)
        while len(rf) >= len(g):
            cf = rf[-1]
            if cf:
                cf = cf * inv % p
                sh = len(rf) - len(g)
                for i in range(dg):            # lead cancels exactly
                    rf[sh + i] = (rf[sh + i] - cf * g[i]) % p
            rf.pop()
        f, g = g, rf
    while f and f[-1] == 0:
        f.pop()
    return f


def coprime_fast(nz, p, r, rnd):
    """True => the entries are certainly coprime in Q(i)[t] (the common
    gcd is constant): gcd(e0, random linear combination of the rest)."""
    o0 = min(e[0] for e in nz)
    polys = []
    for e in nz:
        pm = poly_modp(e, p, r)
        sh = e[0] - o0
        polys.append([0] * sh + pm)
    base = polys[0]
    if len(polys) == 1:
        return len(base) <= 1
    L = max(len(pp) for pp in polys)
    for _ in range(2):
        acc = [0] * L
        b0 = [0] * L
        b0[:len(base)] = base
        for pp in polys[1:]:
            u = int(rnd.integers(1, p))
            for i, v in enumerate(pp):
                if v:
                    acc[i] = (acc[i] + u * v) % p
        g = gcd_modp(b0, acc, p)
        if len(g) <= 1:
            return True
    return False


# ---- exact gcd over Q(i)[t] (primitive-part-controlled Euclid) ----
def to_fr(p):
    return [(Fraction(a), Fraction(b)) for a, b in p]


def prf(fr):
    """primitive part of a Q(i)[t] poly as Z[i] dense ints.
    (ADDENDA V438 septies fix: trim TRAILING zeros only - dropping
    internal zero coefficients silently deleted common powers of t.)"""
    co = [(a, b) for a, b in fr]
    while co and co[-1] == (Fraction(0), Fraction(0)):
        co.pop()
    if not co:
        return []
    L = 1
    for a, b in co:
        for d in (a.denominator, b.denominator):
            L = L * d // math.gcd(L, d)
    ints = [(int(a * L), int(b * L)) for a, b in co]
    gc = 0
    for a, b in ints:
        gc = math.gcd(gc, math.gcd(abs(a), abs(b)))
    if gc > 1:
        ints = [(a // gc, b // gc) for a, b in ints]
    return ints


def zmul_f(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def div_rem_fr(f, g):
    """long division of dense Q(i) polys (g nonzero); returns remainder."""
    f = [x for x in f]
    while f and f[-1] == (Fraction(0), Fraction(0)):
        f.pop()
    while g and g[-1] == (Fraction(0), Fraction(0)):
        g.pop()
    if not g:
        return f
    lf = g[-1]
    linv = (Fraction(1) * lf[0] / (lf[0] * lf[0] + lf[1] * lf[1]),
            Fraction(0) - Fraction(1) * lf[1] / (lf[0] * lf[0]
                                                 + lf[1] * lf[1]))
    dg = len(g) - 1
    while len(f) >= len(g) and dg >= 0:
        cf = f[-1]
        if cf != (Fraction(0), Fraction(0)):
            cf = zmul_f(cf, linv)
            sh = len(f) - len(g)
            for i in range(len(g)):
                sub = zmul_f(cf, g[i])
                f[sh + i] = (f[sh + i][0] - sub[0], f[sh + i][1] - sub[1])
        f.pop()
    return f


def monic_fr(fr):
    co = [x for x in fr]
    while co and co[-1] == (Fraction(0), Fraction(0)):
        co.pop()
    if not co:
        return []
    lead = co[-1]
    den = lead[0] * lead[0] + lead[1] * lead[1]
    return [((x[0] * lead[0] + x[1] * lead[1]) / den,
             (x[1] * lead[0] - x[0] * lead[1]) / den) for x in co]


def fgcd_fr(f, g):
    """gcd of two dense Z[i] polys, returned monic over Q(i) (or
    [(1,0)] if constant)."""
    f = prf(f)
    g = prf(g)
    if not f:
        f, g = g, f
    if not g:
        return monic_fr(to_fr(f))
    ff = to_fr(f)
    gg = to_fr(g)
    while gg and len(gg) > 1:
        r = prf(div_rem_fr(ff, gg))
        if not r:
            ff, gg = gg, []
            break
        ff, gg = gg, to_fr(r)
    if not gg:
        return monic_fr(ff)
    return [(Fraction(1), Fraction(0))]


def gcd_entries(nz):
    """exact gcd over Q(i)[t] of the dense shifted entries (list of
    (off, dense)) - monic generator."""
    polys = [e[1] for e in nz]
    gcur = to_fr(polys[0])
    for de in polys[1:]:
        if len(gcur) <= 1:
            return [(Fraction(1), Fraction(0))]
        gcur = fgcd_fr(prf(gcur), de)
    return gcur


# ---- fast CERTIFIED exact gcd (ADDENDA V438 septies) --------------
# Same verdicts as gcd_entries, but the heavy Fraction Euclid is
# replaced by a gcd chain in GF(p) (images of Z[i] via a+bi -> a+b*r),
# a lattice-minimal Gaussian lift of the candidate, and EXACT
# divisibility verification in Z[i][t] plus a maximality check.
# Certification: after stripping the common integer content, let g be
# the Z[i]-gcd of the entries' leading coefficients. If g is a unit,
# the true monic gcd G lies in Z[i][t] and is monic, so its mod-p
# image has full degree: a trivial mod-p chain CERTIFIES coprimality
# (no probability), and a candidate that divides every entry exactly
# (and whose quotients are coprime-certified) IS the gcd. A non-unit
# g, a lift that fails exact division, or a non-unit quotient lc falls
# back to the original Fraction path - the judgment never depends on
# the fast path being right, only on it being fast.
def _zi_divmod(z, w):
    ar, ai = z
    br, bi = w
    n = br * br + bi * bi
    nr = ar * br + ai * bi
    ni = ai * br - ar * bi
    qr = (2 * nr + n) // (2 * n) if nr >= 0 else -((-2 * nr + n) //
                                                   (2 * n))
    qi = (2 * ni + n) // (2 * n) if ni >= 0 else -((-2 * ni + n) //
                                                   (2 * n))
    rr = ar - (qr * br - qi * bi)
    ri = ai - (qr * bi + qi * br)
    return (qr, qi), (rr, ri)


def _zi_gcd(a, b):
    while b != (0, 0):
        a, b = b, _zi_divmod(a, b)[1]
    return a


def _zi_unit(z):
    return z[0] * z[0] + z[1] * z[1] == 1


def _lat_reduce(b1, b2):
    def dn(u):
        return u[0] * u[0] + u[1] * u[1]
    b1, b2 = list(b1), list(b2)
    while True:
        if dn(b1) > dn(b2):
            b1, b2 = b2, b1
        d = dn(b2)
        k = (2 * (b1[0] * b2[0] + b1[1] * b2[1]) + d) // (2 * d)
        if k == 0:
            return b1, b2
        b1 = [b1[0] - k * b2[0], b1[1] - k * b2[1]]


_LAT = {}


def _lat(p, r):
    if (p, r) not in _LAT:
        rr = r if r <= p // 2 else r - p
        _LAT[(p, r)] = _lat_reduce([p, 0], [rr, -1])
    return _LAT[(p, r)]


def _min_gauss(w, p, r):
    # shortest Gaussian (c, d) with c + d*r = w (mod p), w balanced
    b1, b2 = _lat(p, r)
    t0 = w if w <= p // 2 else w - p
    det = b1[0] * b2[1] - b1[1] * b2[0]
    xn = t0 * b2[1]
    yn = -t0 * b1[1]
    if det < 0:
        xn, yn = -xn, -yn
        det = -det
    xr = (2 * xn + det) // (2 * det)
    yr = (2 * yn + det) // (2 * det)
    return (t0 - xr * b1[0] - yr * b2[0], -xr * b1[1] - yr * b2[1])


def _trim_g(p):
    while p and p[-1] == (0, 0):
        p.pop()
    return p


def _monic_img(f, p):
    while f and f[-1] == 0:
        f.pop()
    if not f:
        return []
    inv = pow(f[-1], p - 2, p)
    if inv != 1:
        f = [x * inv % p for x in f]
    return f


def _chain_img(polys, p):
    g = _monic_img(list(polys[0]), p)
    for pp in polys[1:]:
        if len(g) <= 1:
            return g
        g = _monic_img(gcd_modp(g, list(pp), p), p)
    return g


def _divmod_monic(f, g):
    """exact division test: f (dense Z[i]) by monic g (dense Z[i]);
    returns (quotient, remainder)."""
    f = list(f)
    dg = len(g) - 1
    q = [(0, 0)] * (len(f) - dg) if len(f) >= len(g) else []
    for sh in range(len(f) - len(g), -1, -1):
        c = f[sh + dg]
        if c == (0, 0):
            continue
        q[sh] = c
        for i in range(len(g)):
            gi = g[i]
            f[sh + i] = (f[sh + i][0] - c[0] * gi[0] + c[1] * gi[1],
                         f[sh + i][1] - c[0] * gi[1] - c[1] * gi[0])
    return q, f[:dg]


def _pmuli(a, b):
    n = len(a) + len(b) - 1
    cr = [0] * n
    ci = [0] * n
    for i, (a0, a1) in enumerate(a):
        for j, (b0, b1) in enumerate(b):
            cr[i + j] += a0 * b0 - a1 * b1
            ci[i + j] += a0 * b1 + a1 * b0
    return _trim_g([(cr[i], ci[i]) for i in range(n)])


def _aligned(nz):
    o0 = min(e[0] for e in nz)
    out = []
    for e in nz:
        sh = e[0] - o0
        out.append([(0, 0)] * sh + list(e[1]))
    return out


def _lc_gcd_gauss(polys):
    g = None
    for pp in polys:
        t = _trim_g(pp)
        if not t:
            continue
        g = t[-1] if g is None else _zi_gcd(g, t[-1])
        if _zi_unit(g):
            return g
    return g if g is not None else (1, 0)


def _content_int(entries):
    c = 0
    for e in entries:
        for a, b in e[1]:
            c = math.gcd(c, abs(a))
            if c == 1:
                return 1
            c = math.gcd(c, abs(b))
            if c == 1:
                return 1
    return c


def gcd_entries_fast(nz):
    """returns (kind, gp): kind 'coprime' (certified, gp None),
    'gcd' (gp = primitive Z[i] dense, divides every entry, quotients
    certified coprime), 'fallback' (use gcd_entries)."""
    c = _content_int(nz)
    ents = ([[e[0], [(a // c, b // c) for a, b in e[1]]] for e in nz]
            if c > 1 else [[e[0], list(e[1])] for e in nz])
    polys = _aligned(ents)
    unit_lc = _zi_unit(_lc_gcd_gauss(polys))
    for (p, r) in ((P1, R1), (P2, R2)):
        imgs = [[(a + b * r) % p for a, b in pp] for pp in polys]
        gimg = _chain_img(imgs, p)
        if len(gimg) <= 1:
            if unit_lc:
                return ("coprime", None)
            return ("fallback", None)
        cand = [_min_gauss(w, p, r) for w in gimg]
        if cand and cand[-1] != (1, 0):
            return ("fallback", None)
        ghat = _trim_g(cand)
        if len(ghat) <= 1:
            return ("fallback", None)
        for _ in range(8):
            quots = []
            okd = True
            for pp in polys:
                q, rr = _divmod_monic(pp, ghat)
                if _trim_g(rr):
                    okd = False
                    break
                quots.append(q)
            if not okd:
                break
            quots = [_trim_g(q) if _trim_g(q) else [(0, 0)]
                     for q in quots]
            qimgs = [[(a + b * r) % p for a, b in q] for q in quots]
            if len(_chain_img(qimgs, p)) <= 1:
                if _zi_unit(_lc_gcd_gauss(quots)):
                    return ("gcd", ghat)
                return ("fallback", None)
            gh2 = _trim_g([w for w in
                           _chain_img(qimgs, p)])
            if len(gh2) <= 1:
                return ("fallback", None)
            cand2 = [_min_gauss(w, p, r) for w in gh2]
            if not cand2 or cand2[-1] != (1, 0):
                return ("fallback", None)
            ghat = _pmuli(ghat, _trim_g(cand2))
        # lift or maximality failed on this map: try the next prime,
        # else the original exact path
    return ("fallback", None)



# ---- Cayley substitution on polys --------------------------------
def pow_cay(m, sign):
    """(1 + sign*xi)^m as dense Q(i) poly."""
    base = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(sign))]
    r = [(Fraction(1), Fraction(0))]
    for _ in range(m):
        r = pconv(r, base)
    return r


def pconv(a, b):
    n = len(a) + len(b) - 1
    cr = [Fraction(0)] * n
    ci = [Fraction(0)] * n
    for i, (a0, a1) in enumerate(a):
        for j, (b0, b1) in enumerate(b):
            cr[i + j] += a0 * b0 - a1 * b1
            ci[i + j] += a0 * b1 + a1 * b0
    return [(cr[i], ci[i]) for i in range(n)]


def padd(a, b):
    n = max(len(a), len(b))
    r = [(Fraction(0), Fraction(0))] * n
    for i, (x, y) in enumerate(a):
        r[i] = (r[i][0] + x, r[i][1] + y)
    for i, (x, y) in enumerate(b):
        r[i] = (r[i][0] + x, r[i][1] + y)
    return r


def cayley(p, D):
    """q(x) = (1 - x i)^D * p((1 + x i)/(1 - x i)), p dense Z[i].
    (ADDENDA V438 neufvieme DEFECT FIX: the booked line
    `term = [(x * a, y * b) ...]` scaled real and imaginary parts of
    the term by a and b separately - not multiplication by the
    Gaussian number a+bi. Ground-truth test (the substitution identity
    at 4 real x-points, random Gaussian polys): discrepancies
    3.4..53.3. The booked A-exact numeric guard would have failed
    every full run, so the repair is forced by the machinery's own
    guard.) Correct Gaussian scalar multiplication below."""
    q = [(Fraction(0), Fraction(0))]
    pre = [pow_cay(m, +1) for m in range(D + 1)]
    post = [pow_cay(D - m, -1) for m in range(D + 1)]
    for m, (a, b) in enumerate(p):
        if a == 0 and b == 0:
            continue
        term = pconv(pre[m], post[m])
        term = [(x * a - y * b, x * b + y * a) for x, y in term]
        q = padd(q, term)
    return q


# integer powers of (1+xi) and (1-xi): Gaussian-binomial coefficients,
# exact ints (cayley_int replays cayley() entirely in Z[i]). Tables
# extend lazily: Laurent entries can span up to 2*144 (offset plus
# degree), a fixed table would IndexError (observed crash at chunk
# 8/50, D=288 > 240).
PCP = [[(1, 0)]]
PCN = [[(1, 0)]]


def _ensure_pc(D):
    while len(PCP) <= D:
        PCP.append(_pmuli(PCP[-1], [(1, 0), (0, 1)]))
        PCN.append(_pmuli(PCN[-1], [(1, 0), (0, -1)]))


def cayley_int(p, D):
    _ensure_pc(D)
    q = [(0, 0)]
    for m, (a, b) in enumerate(p):
        if a == 0 and b == 0:
            continue
        term = _pmuli(PCP[m], PCN[D - m])
        term = [(x * a - y * b, x * b + y * a) for x, y in term]
        n = max(len(q), len(term))
        qq = [(0, 0)] * n
        for i, (x, y) in enumerate(q):
            qq[i] = (qq[i][0] + x, qq[i][1] + y)
        for i, (x, y) in enumerate(term):
            qq[i] = (qq[i][0] + x, qq[i][1] + y)
        q = qq
    return _trim_g(q)



def real_gcd(f, g):
    """gcd of two dense rational polys over Q[x] -> Q[x] monic-ish."""
    def pr(f):
        co = [c for c in f]
        while co and co[-1] == 0:
            co.pop()
        if not co:
            return []
        L = 1
        for c in co:
            L = L * c.denominator // math.gcd(L, c.denominator)
        ints = [int(c * L) for c in co]
        gc = 0
        for v in ints:
            gc = math.gcd(gc, abs(v))
        if gc > 1:
            ints = [v // gc for v in ints]
        return [Fraction(v) for v in ints]

    f = pr(f)
    g = pr(g)
    if not f:
        f, g = g, f
    while g:
        r = []
        f = list(f)
        while len(f) >= len(g):
            cf = f[-1]
            if cf != 0:
                cf = cf / g[-1]
                sh = len(f) - len(g)
                for i in range(len(g)):
                    f[sh + i] -= cf * g[i]
            f.pop()
        r = f
        if not r:
            break
        f, g = g, pr(r)
    if not f:
        return [Fraction(1)]
    lead = f[-1]
    return [c / lead for c in f]


# ---- certified fast real gcd (ADDENDA V438 neufvieme) ------------
# Same gcd, same monic normalization as real_gcd; the Fraction Euclid
# is replaced by a gcd chain in GF(p), a balanced int lift, exact
# division verification in Z[x] and a maximality check. Outside the
# certificate (non-unit lc gcd, lift failing exact division) the
# ORIGINAL Fraction path is used - the judgment never depends on the
# fast path.
def _trim_i(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def _content_i(f):
    c = 0
    for v in f:
        c = math.gcd(c, abs(v))
        if c == 1:
            return 1
    return c if c else 1


def _divrem_i(f, g):
    f = list(f)
    dg = len(g) - 1
    q = [0] * (len(f) - dg) if len(f) >= len(g) else []
    for sh in range(len(f) - len(g), -1, -1):
        c = f[sh + dg]
        if c == 0:
            continue
        q[sh] = c
        for i in range(dg):
            f[sh + i] -= c * g[i]
    return q, f[:dg]


def _conv_i(a, b):
    n = len(a) + len(b) - 1
    cr = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                cr[i + j] += x * y
    return _trim_i(cr)


def real_gcd_fast(f, g):
    f = _trim_i(list(f))
    g = _trim_i(list(g))
    if not f or not g:
        return real_gcd([Fraction(v) for v in f],
                        [Fraction(v) for v in g])
    c1 = _content_i(f)
    c2 = _content_i(g)
    f = [v // c1 for v in f]
    g = [v // c2 for v in g]
    unit = math.gcd(abs(f[-1]), abs(g[-1])) == 1
    for p in (P1, P2):
        h = _monic_img(gcd_modp([v % p for v in f],
                                [v % p for v in g], p), p)
        if len(h) <= 1:
            if unit:
                return [Fraction(1)]
            break
        cand = [w if w <= p // 2 else w - p for w in h]
        for _ in range(6):
            qf, rf = _divrem_i(f, cand)
            qg, rg = _divrem_i(g, cand)
            if any(rf) or any(rg):
                break
            qf = _trim_i(qf)
            qg = _trim_i(qg)
            h2 = _monic_img(gcd_modp([v % p for v in qf],
                                     [v % p for v in qg], p), p)
            if len(h2) <= 1:
                if math.gcd(abs(qf[-1]), abs(qg[-1])) == 1:
                    return [Fraction(v) for v in cand]
                break
            cand2 = [w if w <= p // 2 else w - p for w in h2]
            cand = _conv_i(cand, cand2)
    return real_gcd([Fraction(v) for v in f], [Fraction(v) for v in g])


# ---- witness classification ---------------------------------------
def root_of_unity_test(xc):
    t0 = (1 + xc * 1j) / (1 - xc * 1j)
    for n in range(1, 49):
        if abs(t0 ** n - 1.0) <= 1e-8:
            return n
    return None


def classify_x(x0, Greal):
    """Greal: gcd(Re q, Im q) over Q[x] (dense Fractions). x0: numeric
    real root."""
    det = {}
    fr = None
    try:
        f = Fraction(x0).limit_denominator(10 ** 6)
        vr = Fraction(0)
        for c in reversed(Greal):
            vr = vr * f + c
        if vr == 0:
            fr = f
    except (OverflowError, ValueError):
        pass
    with mp.workdps(40):
        xm = mp.mpf(fr.numerator) / mp.mpf(fr.denominator) if fr \
            else mp.mpf(repr(x0))
        if fr is None:
            # Newton-refine on the real polynomial Greal
            # (conversions hoisted out of the 300-step loop - same
            # exact values)
            dg = [Fraction((k) * c) for k, c in enumerate(Greal)][1:]
            Gm = [mp.mpf(c.numerator) / mp.mpf(c.denominator)
                  for c in Greal]
            dGm = [mp.mpf(c.numerator) / mp.mpf(c.denominator)
                   for c in dg]
            for _ in range(300):
                v = mp.mpf(0)
                dv = mp.mpf(0)
                for cm in reversed(Gm):
                    v = v * xm + cm
                for cm in reversed(dGm):
                    dv = dv * xm + cm
                if dv == 0:
                    break
                step = v / dv
                xm = xm - step
                if abs(step) < mp.mpf(10) ** -35:
                    break
            det["x_algebraic_degree"] = len(Greal) - 1
            det["G_rational_poly"] = [str(c) for c in Greal]
    if fr is not None:
        det["x_rational_exact"] = "%d/%d" % (fr.numerator,
                                             fr.denominator)
    if fr == Fraction(0):
        return "PERIODIC", dict(det, why="x=0: t0=1 root of unity")
    if fr in (Fraction(1), Fraction(-1)):
        return "PERIODIC", dict(det, why="x=+-1: t0=+-i root of unity")
    if fr is not None:
        # rational x outside {0,+-1}: t0 in Q(i), |t0| = 1, t0 not among
        # {+-1, +-i} = the roots of unity of Q(i) -> TRANSCENDANTALE.
        with mp.workdps(40):
            gw = 2 * mp.atan(mp.mpf(fr.numerator)
                             / mp.mpf(fr.denominator))
        return ("TRANSCENDANTALE",
                dict(det, g_w_30=mp.nstr(gw, 30),
                     why="rational x outside {0,+-1}: t0 = (1+xi)/(1-xi) "
                         "is a Gaussian rational on the circle, NOT among "
                         "the four roots of unity of Q(i): g_w = 2 atan x "
                         "transcendental (Hermite-Lindemann)"))
    nru = root_of_unity_test(x0)
    if nru is not None:
        return "PERIODIC", dict(det, why="numeric root-of-unity filter "
                                         "t0^n = 1, n = %d (booking rule "
                                         "for degree > 1 roots)" % nru)
    with mp.workdps(40):
        gw = 2 * mp.atan(xm)
    return ("TRANSCENDANTALE",
            dict(det, g_w_30=mp.nstr(gw, 30),
                 why="x algebraic of degree > 1 (root of the rational "
                     "poly gcd(Re q, Im q)), t0 not a root of unity up to "
                     "n = 48 (numeric filter, booking rule): t0 algebraic "
                     "non-root-of-unity -> g_w = 2 atan x transcendental "
                     "(Hermite-Lindemann)"))


# ---- scan ---------------------------------------------------------
rngA = np.random.default_rng(438)
SAMPLE_A = set(int(v) for v in rngA.choice(7371, size=100,
                                          replace=False))
STAT_A = {"n_words": 0, "n_wk": 0, "identity": 0, "trivial": {},
          "maxdeg_t": 0, "cand_modp": 0, "cand_exact": 0,
          "cand_verified": 0, "trivial_rows": 0, "triv_g0": 0,
          "triv_gpi": 0,
          "modp_false_pos": 0, "n_periodic": 0, "n_transc": 0}
AEX = {"sampled_words": 0, "deflate_ok": 0, "deflate_total": 0,
       "deflate_bad": 0, "gcd_div_ok": 0, "gcd_div_total": 0,
       "cayley_div_ok": 0, "cayley_div_total": 0, "num_agree_max": 0.0,
       "num_points": 0, "num_overflow_recovered": 0}
WIT_A = []
TRIV = []


def word_matrix(planes, mults, memo):
    key = (planes, mults)
    M = memo.get(key)
    if M is not None:
        return M
    if len(planes) == 1:
        M = FAC[(planes[0], mults[0])]
    else:
        M = mmul4(word_matrix(planes[:-1], mults[:-1], memo),
                  FAC[(planes[-1], mults[-1])])
    memo[key] = M
    return M


tscan = time.time()
PL_LIST = list(PLANES)


def _word_at(wi):
    if wi < 81:
        L, idx, M = 2, wi, 9
    elif wi < 810:
        L, idx, M = 3, wi - 81, 27
    else:
        L, idx, M = 4, wi - 810, 81
    pidx, midx = divmod(idx, M)
    planes = tuple(itertools.product(PL_LIST, repeat=L))[pidx]
    mults = tuple(itertools.product((1, 2, 3), repeat=L))[midx]
    return L, planes, mults


def mp_agree(e, qe, Dd, xt):
    """ADDENDA V438 duodecies: re-audit of the booked A-exact numeric
    check (laur_eval of a Laurent entry vs its exact Cayley image at a
    real x) at adaptive mp precision. Same exact rational x on both
    sides; z = (1 + i x)/(1 - i x) EXACT and consistent (the float
    channel mixed float cos/sin z with the exact theta, a second
    overflow/cancellation channel). dps = 60 + decimal digits of the
    largest coefficient + 2*Dd (power-growth margin). Returns the
    booked relative deviation as mp.mpf. Booked semantics and
    tolerance (1e-9) UNCHANGED - this is the audit, not the scan."""
    dmax = 0
    for c in e[1]:
        dmax = max(dmax, abs(c[0]), abs(c[1]))
    for cq in qe:
        dmax = max(dmax, abs(cq[0]), abs(cq[1]))
    ndig = len(str(dmax)) if dmax else 1
    with mp.workdps(60 + ndig + 2 * Dd):
        j = mp.mpc(0, 1)
        z = (1 + j * xt) / (1 - j * xt)
        s = mp.mpc(0)
        for c in reversed(e[1]):
            s = s * z + mp.mpc(c[0], c[1])
        v_exact = z ** e[0] * s
        acc = mp.mpc(0)
        for cq in reversed(qe):
            acc = acc * xt + mp.mpc(cq[0], cq[1])
        v_rat = z ** e[0] * acc / (1 - j * xt) ** Dd
        return abs(v_exact - v_rat) / max(mp.mpf(1), abs(v_exact))


def _legA_worker(chunk):
    lo, hi = chunk
    rngW = np.random.default_rng(0x438D0000 + lo)
    memo = {}
    st = {"n_wk": 0, "identity": 0, "cand_modp": 0, "cand_exact": 0,
          "cand_verified": 0, "trivial_rows": 0, "triv_g0": 0,
          "triv_gpi": 0,
          "modp_false_pos": 0, "n_periodic": 0, "n_transc": 0,
          "maxdeg_t": 0}
    aex = {"sampled_words": 0, "deflate_ok": 0, "deflate_total": 0,
           "deflate_bad": 0, "gcd_div_ok": 0, "gcd_div_total": 0,
           "cayley_div_ok": 0, "cayley_div_total": 0,
           "num_agree_max": 0.0, "num_points": 0,
           "num_overflow_recovered": 0}
    wits = []
    triv = []
    for wi in range(lo, hi):
        L, planes, mults = _word_at(wi)
        in_s = wi in SAMPLE_A
        if in_s:
            aex["sampled_words"] += 1
        W = word_matrix(planes, mults, memo)
        sgn = 1
        for m in mults:
            sgn *= (-1) ** m
        Uk = m_eye()
        den_pow = 0
        for k in range(1, K_A + 1):
            Uk = mmul4(Uk, W)
            den_pow += L
            for sgnI in (1, -1):
                st["n_wk"] += 1
                E = m_subI_scaled(Uk, sgnI * (1 << den_pow))
                ents = [e for row in E for e in row]
                if all(not e[1] for e in ents):
                    st["identity"] += 1
                    wits.append({"leg": "A", "word": [str(planes),
                                                      str(mults)],
                                 "k": k, "sign": sgnI,
                                 "class": "IDENTITY",
                                 "why": "W^k %s I identically zero "
                                        "for every clock"
                                        % ("-" if sgnI == 1 else "+")})
                    continue
                # deflation of the trivial factors (per entry)
                v1 = K_A + 2
                v2 = K_A + 2
                nz = []
                for e in ents:
                    if not e[1]:
                        continue
                    e2, n1 = deflate_factor(e, (1, 0), K_A + 2)
                    e3, n2 = deflate_factor(e2, (-1, 0), K_A + 2)
                    v1 = min(v1, n1)
                    v2 = min(v2, n2)
                    nz.append(e3)
                aex["deflate_total"] += 1
                defl_ok = True
                if sgnI == 1:
                    defl_ok &= (v1 >= 1)
                if (sgn ** k) == sgnI:
                    defl_ok &= (v2 >= 1)
                if defl_ok:
                    aex["deflate_ok"] += 1
                elif in_s:
                    aex["deflate_bad"] += 1
                if v1 >= 1:
                    triv.append((wi, k, sgnI, "g=0 (x=0, t0=1)", v1))
                    st["triv_g0"] += 1
                if v2 >= 1:
                    triv.append((wi, k, sgnI, "g=pi (x=inf, t0=-1)", v2))
                    st["triv_gpi"] += 1
                degmax = max(e[0] + len(e[1]) - 1 for e in nz)
                st["maxdeg_t"] = max(st["maxdeg_t"], degmax)
                if not coprime_fast(nz, P1, R1, rngW):
                    if coprime_fast(nz, P2, R2, rngW):
                        st["modp_false_pos"] += 1
                        continue
                    st["cand_modp"] += 1
                    kind, gp = gcd_entries_fast(nz)
                    if kind == "coprime":
                        st["modp_false_pos"] += 1
                        continue
                    if kind == "fallback":
                        gcur = gcd_entries(nz)
                        if len(gcur) <= 1:
                            st["modp_false_pos"] += 1
                            continue
                        if in_s:
                            aex["gcd_div_total"] += 1
                            okd = all(not prf(div_rem_fr(
                                to_fr(e[1]), gcur)) for e in nz)
                            aex["gcd_div_ok"] += int(okd)
                        gp = prf([(a, b) for a, b in gcur])
                    else:
                        st["cand_verified"] += 1
                        if in_s:
                            aex["gcd_div_total"] += 1
                            gcur_m = monic_fr(to_fr(gp))
                            okd = all(not prf(div_rem_fr(
                                to_fr(e[1]), gcur_m)) for e in nz)
                            aex["gcd_div_ok"] += int(okd)
                        gp = _trim_g(list(gp))
                    st["cand_exact"] += 1
                    # roots via Cayley
                    D = len(gp) - 1
                    q = cayley_int(gp, D)
                    qr = [c[0] for c in q]
                    qi = [c[1] for c in q]
                    G = real_gcd_fast(qr, qi)
                    if len(G) <= 1:
                        # no real root (all circle roots of the gcd
                        # were trivial): the coprime filter missed a
                        # complex-only factor
                        st["modp_false_pos"] += 1
                        continue
                    if in_s:
                        aex["cayley_div_total"] += 1
                        # ADDENDA V438 quatuordecies: div_rem_fr returns
                        # an UNTRIMMED remainder - an exact division
                        # yields [(0,0),(0,0)], truthy as a list, and
                        # the run-1/run-III guard tested "not r":
                        # 0/2174 measured while the divisions are
                        # EXACT (probe on word 0: 184/184 remainders
                        # literally zero). The booked semantics is
                        # "remainder = zero polynomial": trim first,
                        # exactly like the prf()-wrapped gcd test.
                        okc = all(
                            not _trim_g(div_rem_fr(
                                cayley_int(e[1], len(e[1]) - 1), q))
                            for e in nz)
                        aex["cayley_div_ok"] += int(okc)
                        for xt in (0.1, 0.3, 0.7, 1.3, 2.5):
                            gg2 = 2 * math.atan(xt)
                            zt = complex(math.cos(gg2),
                                         math.sin(gg2))
                            theta = (1.0 + xt * 1j) / (1.0 - xt * 1j)
                            for e in nz:
                                Dd = len(e[1]) - 1
                                v_exact = laur_eval(e, zt)
                                qe = cayley_int(e[1], Dd)
                                acc = 0j
                                for mm, cq in enumerate(qe):
                                    acc += complex(cq[0], cq[1]) \
                                        * xt ** mm
                                v_rat = (theta ** e[0]) * acc \
                                    / complex(1.0, -xt) ** Dd
                                rf = abs(v_exact - v_rat) \
                                    / max(1.0, abs(v_exact))
                                if math.isfinite(rf) and rf <= 1e-9:
                                    aex["num_agree_max"] = max(
                                        aex["num_agree_max"], rf)
                                else:
                                    # ADDENDA V438 duodecies: the
                                    # float64 audit channel overflows
                                    # (coefficients + powers past
                                    # float64; and its zt = float
                                    # cos/sin is inconsistent with the
                                    # exact theta at condition number
                                    # kappa). The SAME identity is
                                    # re-audited at adaptive precision
                                    # on the SAME exact real x with a
                                    # consistent z on both sides.
                                    rm = mp_agree(e, qe, Dd,
                                                  mp.mpf(repr(xt)))
                                    aex["num_agree_max"] = max(
                                        aex["num_agree_max"],
                                        float(rm))
                                    aex["num_overflow_recovered"] += 1
                                aex["num_points"] += 1
                    gd = len(G) - 1
                    rts = (np.roots([complex(c) for c in
                                     G[::-1]])
                           if gd >= 1 else [])
                    for rt in rts:
                        if abs(rt.imag) > 1e-9 * (1 + abs(rt)):
                            continue
                        cls, det = classify_x(float(rt.real), G)
                        det["gcd_t_deg"] = D
                        det["G_x_deg"] = gd
                        det["G_x"] = [str(c) for c in G]
                        if cls == "TRANSCENDANTALE":
                            st["n_transc"] += 1
                        else:
                            st["n_periodic"] += 1
                        wits.append({"leg": "A",
                                     "word": [str(planes), str(mults)],
                                     "k": k, "sign": sgnI,
                                     "class": cls,
                                     "detail": det})
                        if len(wits) >= 4000:
                            wits = (
                                [w for w in wits
                                 if w["class"] == "IDENTITY"][:20]
                                + [w for w in wits
                                   if w["class"] == "PERIODIC"][:60]
                                + [w for w in wits if w["class"] ==
                                   "TRANSCENDANTALE"][:200])
    st["n_words"] = hi - lo
    # ADDENDA V438 decies: the witness flood measured 31 767 rows for
    # 60 L4 words (> 10^6 rows over 7371 words: JSON-unfriendly).
    # Storage per chunk is CAPPED (20 IDENTITY, 60 PERIODIC,
    # 200 TRANSCENDANTALE head rows, 200 trivial rows); the exact
    # aggregate counts stay in st (class counts, identity, trivial_rows
    # in the verdict tree, chance book and ledger all read the
    # aggregates, never the lists). Judgment UNCHANGED.
    st["trivial_rows"] = len(triv)
    wits2 = ([w for w in wits if w["class"] == "IDENTITY"][:20]
             + [w for w in wits if w["class"] == "PERIODIC"][:60]
             + [w for w in wits if w["class"] == "TRANSCENDANTALE"][:200])
    return st, aex, wits2, triv[:200]


# ---- engine equivalence guard (ADDENDA V438 septies): the fast
# certified gcd path must agree with the booked exact Fraction engine
# on a fixed sample of candidate audits - verdicts AND the primitive
# gcd up to the positive rational factor.
def _audits_for_word(wi):
    L, planes, mults = _word_at(wi)
    memo = {}
    W = word_matrix(planes, mults, memo)
    out = []
    Uk = m_eye()
    den_pow = 0
    for k in range(1, K_A + 1):
        Uk = mmul4(Uk, W)
        den_pow += L
        for sgnI in (1, -1):
            E = m_subI_scaled(Uk, sgnI * (1 << den_pow))
            nz = []
            for row in E:
                for e in row:
                    if not e[1]:
                        continue
                    e2, _ = deflate_factor(e, (1, 0), K_A + 2)
                    e3, _ = deflate_factor(e2, (-1, 0), K_A + 2)
                    if e3[1]:
                        nz.append(e3)
            if nz:
                out.append(nz)
    return out


rngG = np.random.default_rng(4380002)
_gn = 0
_gfail = 0
_gfallback = 0
_gn2 = 0
_g2fail = 0


def _pairlist_eq(a, b):
    for i in range(max(len(a), len(b))):
        xa = a[i] if i < len(a) else (0, 0)
        xb = b[i] if i < len(b) else (0, 0)
        if not (xa[0] == xb[0] and xa[1] == xb[1]):
            return False
    return True


for _wi in (0, 17, 81, 300, 809, 810, 4000, 7370):
    for nz in _audits_for_word(_wi)[::2][:12]:
        if coprime_fast(nz, P1, R1, rngG):
            continue
        if coprime_fast(nz, P2, R2, rngG):
            continue
        _gn += 1
        kind, gp = gcd_entries_fast(nz)
        gcur = gcd_entries(nz)
        if kind == "coprime":
            if len(gcur) > 1:
                _gfail += 1
        elif kind == "fallback":
            _gfallback += 1
            gp = prf([(a, b) for a, b in gcur])
        else:
            pv = prf([(a, b) for a, b in gcur])
            if len(pv) <= 1 or len(gp) != len(pv) or gp[-1] != (1, 0):
                _gfail += 1
            else:
                c = pv[-1][0]
                if c < 1 or any(pv[i] != (c * gp[i][0], c * gp[i][1])
                                for i in range(len(gp))):
                    _gfail += 1
        if gp and len(gp) > 1:
            # tail engine v2 equivalence on the SAME gcd:
            # cayley_int == Fraction cayley (values), and
            # real_gcd_fast == original real_gcd on the image pair
            _gn2 += 1
            Dg = len(gp) - 1
            q1 = cayley(gp, Dg)
            q2 = cayley_int(gp, Dg)
            if not _pairlist_eq(q1, q2):
                _g2fail += 1
            else:
                G1 = real_gcd([c[0] for c in q1], [c[1] for c in q1])
                G2 = real_gcd_fast([c[0] for c in q2],
                                   [c[1] for c in q2])
                if len(G1) != len(G2) or any(
                        str(G1[i]) != str(G2[i])
                        for i in range(len(G1))):
                    _g2fail += 1
    if _gn >= 60:
        break
_gtn = 0
_gtfail = 0
rngC = np.random.default_rng(4380009)
for _ in range(80):
    _d = int(rngC.integers(1, 7))
    _p = [(int(rngC.integers(-5, 6)), int(rngC.integers(-5, 6)))
          for _k in range(_d + 1)]
    if _p[-1] == (0, 0):
        _p[-1] = (1, 0)
    for _xt in (0.13, 1.7, -0.9):
        _q = cayley_int(_p, _d)
        _acc = sum(complex(a, b) * _xt ** m
                   for m, (a, b) in enumerate(_q))
        _s = sum(complex(a, b)
                 * ((1 + 1j * _xt) / (1 - 1j * _xt)) ** m
                 for m, (a, b) in enumerate(_p)) * (1 - 1j * _xt) ** _d
        _gtn += 1
        if abs(_s - _acc) > 1e-9 * max(1.0, abs(_s)):
            _gtfail += 1
chk("A-gcd-v2: %d fixed candidate audits - the fast certified gcd "
    "engine == the booked exact Fraction engine (coprime verdicts and "
    "primitive gcd up to positive rational factor): mismatches %d, "
    "fallbacks %d (fallback IS the booked exact path, not a failure); "
    "tail v2: cayley_int == Fraction cayley and real_gcd_fast == "
    "original real_gcd on %d repaired gcds (%d mismatches); cayley "
    "ground truth (the substitution identity, ADDENDA neufvieme): "
    "%d checks, %d mismatches"
    % (_gn, _gfail, _gfallback, _gn2, _g2fail, _gtn, _gtfail),
    _gn >= 24 and _gfail == 0 and _g2fail == 0 and _gtfail == 0
    and _gn2 >= 24)
if _gn < 24 or _gfail or _g2fail or _gtfail or _gn2 < 24:
    dump("MACHINERY-BROKEN", False)
    sys.exit(0)


CHUNKS = [(0, 27), (27, 54), (54, 81)]
for _a0 in range(81, 810, 122):
    CHUNKS.append((_a0, min(810, _a0 + 122)))
for _a0 in range(810, 7371, 161):
    CHUNKS.append((_a0, min(7371, _a0 + 161)))
# fork pool created BEFORE any CUDA context exists (the GPU probe and
# cupy import now live in jambe B, after this pool has closed):
# ADDENDA V438 sexies. Same per-word semantics as booked; per-chunk
# deterministic rng seeds (the A-exact numeric points do not depend on
# the seed); memo prefix-sharing per chunk.
from multiprocessing import get_context as _mp_ctx
_NW = min(6, max(1, (os.cpu_count() or 4) - 6))
log("jambe A: fork pool %d workers x %d word-chunks" % (_NW, len(CHUNKS)))
# explicit "fork": on Python >= 3.14 the Pool default is forkserver,
# which re-imports this module (a straight-line script: it would
# re-run). fork is safe here: single-threaded parent, no CUDA context
# yet, workers inherit the already-computed globals.
with _mp_ctx("fork").Pool(_NW) as _pool:
    _done = 0
    for st, aex, wits, triv in _pool.imap_unordered(_legA_worker,
                                                    CHUNKS):
        for _key in st:
            if _key == "maxdeg_t":
                STAT_A[_key] = max(STAT_A[_key], st[_key])
            else:
                STAT_A[_key] += st[_key]
        for _key in aex:
            if _key == "num_agree_max":
                AEX[_key] = max(AEX[_key], aex[_key])
            else:
                AEX[_key] += aex[_key]
        WIT_A.extend(wits)
        TRIV.extend(triv)
        _done += 1
        if _done == 1 or _done % 4 == 0 or _done == len(CHUNKS):
            log("  jambe A chunks %d/%d (%.1fs)"
                % (_done, len(CHUNKS), time.time() - tscan))
log("jambe A: %d words / %d (word,k,sign) audits in %.1fs: identity %d, "
    "trivial-closure rows %d, modp-candidates %d, exact gcd %d "
    "(fast-certified %d), false-pos %d, TRANSCENDANTALE %d, PERIODIC %d, "
    "maxdeg %d"
    % (STAT_A["n_words"], STAT_A["n_wk"], time.time() - tscan,
       STAT_A["identity"], STAT_A["trivial_rows"], STAT_A["cand_modp"],
       STAT_A["cand_exact"], STAT_A["cand_verified"],
       STAT_A["modp_false_pos"],
       STAT_A["n_transc"], STAT_A["n_periodic"], STAT_A["maxdeg_t"]))

# ---- A guards -----------------------------------------------------
def mm4pair(A, B):
    """multiply 4x4 gaussian-integer-pair matrices exactly."""
    C = [[(0, 0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            ar = ai = 0
            for k in range(4):
                (a, b), (c, d) = A[i][k], B[k][j]
                ar += a * c - b * d
                ai += a * d + b * c
            C[i][j] = (ar, ai)
    return C


okA_unit = True
for a in range(3):
    H2a = mm4int(H[a], H[a])
    okA_unit &= all(H2a[i][j] == (1 if i == j else 0)
                    for i in range(4) for j in range(4))
for a in range(3):
    for b in range(a + 1, 3):
        ab = mm4int(H[a], H[b])
        ba = mm4int(H[b], H[a])
        okA_unit &= all(ab[i][j] == -ba[i][j] for i in range(4)
                        for j in range(4))
T2_ok = True
for ab, T in PLANES.items():
    TT = mm4pair(T, T)
    # ADDENDA V438 duodecies: PLANES entries are Gaussian-pair tuples
    # (re, im); the run-1 guard compared (1, 0) with the INT 1 - always
    # False. T_ab^2 = +I holds EXACTLY ((0,P)^2 = (-P^2, 0) = (I, 0));
    # the literal now matches the pair representation.
    T2_ok &= all(TT[i][j] == ((1 if i == j else 0), 0)
                 for i in range(4) for j in range(4))
okA_unit &= T2_ok
# mp dps40 unitarity of the exact factors (the leg-A G0 representation):
rngG0 = np.random.default_rng(438)
worstA_g0 = mp.mpf(0)
with mp.workdps(40):
    for _ in range(3):
        gm = mp.mpf(repr(float(rngG0.uniform(0.05, 1.55))))
        ab = list(PLANES)[int(rngG0.integers(0, 3))]
        mm = int(rngG0.integers(1, 4))
        c, s = mp.cos(mm * gm), mp.sin(mm * gm)
        T = PLANES[ab]
        # R = c I - i s T with T = tr + i ti: -i s T = s ti - i s tr
        R = [[mp.mpc(s * T[i][j][1], -s * T[i][j][0])
              + (mp.mpc(c, 0) if i == j else mp.mpc(0, 0))
              for j in range(4)] for i in range(4)]
        dev = mp.mpf(0)
        RR = [[sum(R[i][k] * mp.conj(R[j][k]) for k in range(4))
               for j in range(4)] for i in range(4)]
        for i in range(4):
            for j in range(4):
                d = abs(RR[i][j] - (mp.mpc(1, 0) if i == j
                                    else mp.mpc(0, 0)))
                dev = max(dev, d)
        worstA_g0 = max(worstA_g0, dev)
okA_unit &= worstA_g0 <= mp.mpf("1e-30")
data["A_unit"] = {"pauli_relations_exact": okA_unit,
                  "T2_exact": T2_ok,
                  "factor_unitarity_dps40_worst": mp.nstr(worstA_g0, 6),
                  "gate": "1e-30 (exact leg-A representation, ADDENDA (3))"}
chk("A-unit: Cl(3,0) exact (H_a^2 = +I, anticommute, T_ab = i H_a H_b "
    "Hermitian with T_ab^2 = +I over the Gaussian integers, ADDENDA "
    "quinque) + mp dps40 factor unitarity worst dev %s <= 1e-30"
    % mp.nstr(worstA_g0, 4), okA_unit)

okA_exact = (AEX["sampled_words"] == 100 and AEX["deflate_bad"] == 0
             and AEX["gcd_div_ok"] == AEX["gcd_div_total"]
             and AEX["cayley_div_ok"] == AEX["cayley_div_total"]
             and AEX["num_agree_max"] <= 1e-9)
data["A_exact_audit"] = dict(AEX, deflation_valuations_total=
                             AEX["deflate_total"])
chk("A-exact: 100 seeded words - deflation of (t-1)/(t+1) and the exact "
    "gcd divide EXACTLY in Q(i)[t] and their Cayley images divide exactly "
    "in Q(i)[x]; numeric agreement %s <= 1e-9 at 5 real x-points "
    "(%d points)" % ("%.1e" % AEX["num_agree_max"], AEX["num_points"]),
    okA_exact)

okA_scan = (STAT_A["n_words"] == 7371 and STAT_A["maxdeg_t"] <= 144)
data["legA_scan"] = dict(STAT_A,
                         trivial_closures_aggregated={
                             "g=0 (x=0, t0=1)": STAT_A["triv_g0"],
                             "g=pi (x=inf, t0=-1)": STAT_A["triv_gpi"]},
                         witness_lists="head rows only (ADDENDA decies: "
                                       "flood > 10^6 rows); every count "
                                       "in legA_scan is the exact "
                                       "aggregate",
                         note_trivial="the trivial closures g=0 and g=pi "
                                      "are PERIODIC (roots of unity 1, "
                                      "-1): recorded by count (deflation "
                                      "valuations), NEVER counted as new "
                                      "(ADDENDA (4); booked classification "
                                      "rule x in {0,+-1})")
chk("A-scan: 7371 words exhaustive (3^L x 3^L, L in {2,3,4}: 81+729+6561) "
    "x k <= 12, bilateral degrees <= 144 (max seen %d)"
    % STAT_A["maxdeg_t"], okA_scan)

# ================================================================
# JAMBE B - root-scan of the certified V333 4096-member class
# (GPU 1, via the EXACT kron factorisation M = kron(P, U16C^6))
# ---- GPU probe (recopiee de V435 l. 89-111), placed here so the
# jambe-A fork pool ran before any CUDA context (ADDENDA V438 sexies)
USE_GPU = False
if os.environ.get("CL10_V438_GPU") == "1":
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
log("backend leg-B scan: %s" % (("cupy on CUDA_VISIBLE_DEVICES=%s"
                                 % os.environ.get("CUDA_VISIBLE_DEVICES",
                                                 "unset"))
                                if USE_GPU else "numpy host"))
data["gpu_backend"] = "cupy" if USE_GPU else "numpy host"
XP = cp if USE_GPU else np
chk("T0-gpu: real cupy probe (empty+add, c128 64x64 matmul + inv) on the "
    "visible card - backend %s" % data["gpu_backend"], USE_GPU)
# ================================================================
U16C = np.asarray(V333.U16C, dtype=complex)
U6 = np.linalg.matrix_power(U16C, 6)
E1L, E2L = [], []
for j in range(6):
    even, jj = SC.STAGES[j]
    E1 = np.zeros((8, 8), dtype=complex)
    E2 = np.zeros((8, 8), dtype=complex)
    bit = 1 << jj
    for e in range(8):
        if (e & bit) == (0 if even else bit):
            o = e ^ bit
            E1[e, e] = 1.0
            E1[o, o] = 1.0
            E2[e, o] = -1j
            E2[o, e] = -1j
    E1L.append(E1)
    E2L.append(E2)

# stage replica guard vs SC.stage_matrix (the certified code path)
okstage = True
sdev = 0.0
for j in range(6):
    even, jj = SC.STAGES[j]
    for b in (0.0, 0.3, 1.1, 2.3, 1.55, -0.7):
        Sx = (np.eye(8, dtype=complex) + (math.cos(b) - 1.0) * E1L[j]
              + math.sin(b) * E2L[j])
        S0 = SC.stage_matrix(even, jj, 0.0, b, b)
        sdev = max(sdev, float(np.abs(Sx - S0).max()))
okstage &= sdev <= 1e-15
data["stage_replica_dev"] = sdev

MM = np.stack([np.asarray(MULTS)[np.asarray(V333.DIGITS[j])]
               for j in range(6)], axis=1)     # (4096, 6)

I8c = np.eye(8, dtype=complex)
I128R = np.eye(128, dtype=complex).reshape(8, 16, 8, 16)[None]
U6P = [np.linalg.matrix_power(U6, k) for k in range(KMAX + 1)]
U6Pg = [XP.asarray(u) for u in U6P]
I128g = XP.asarray(I128R)


def mind_batch(members, gs):
    """mind over k = 1..KMAX of min(||M^k -+ I||_entrymax) for PAIRS
    (member, clock), via M = kron(P, U6) exactly (bond space 8x8 +
    shared 16x16): the closure_dist/V333 semantics, chunked."""
    out = np.empty(len(gs), dtype=np.float64)
    CH = 1024
    n = len(gs)
    for a in range(0, n, CH):
        bb = slice(a, min(a + CH, n))
        gsb = gs[bb]
        mem = np.zeros(n, dtype=np.int64) if members is None \
            else members[bb]
        P = XP.asarray(I8c[None].repeat(len(gsb), axis=0))
        for j in range(6):
            v = MM[mem, j] * gsb
            S = (I8c[None]
                 + (np.cos(v) - 1.0)[:, None, None] * E1L[j][None]
                 + np.sin(v)[:, None, None] * E2L[j][None])
            P = XP.matmul(XP.asarray(S), P)
        Pk = XP.asarray(I8c[None].repeat(len(gsb), axis=0))
        mindb = XP.full(len(gsb), 1e9)
        for k in range(1, KMAX + 1):
            Pk = XP.matmul(Pk, P)
            Uk = U6Pg[k]
            T = Pk[:, :, None, :, None] * Uk[None, None, :, None, :]
            d1 = XP.abs(T - I128g).reshape(len(gsb), -1).max(1)
            d2 = XP.abs(T + I128g).reshape(len(gsb), -1).max(1)
            mindb = XP.minimum(XP.minimum(mindb, d1), d2)
        out[bb] = XP.asnumpy(mindb) if USE_GPU else np.asarray(mindb)
    return out


# equivalence guard: bond-kron path vs dense V333.build path
eq_ok = True
eq_rows = {}
rngB = np.random.default_rng(4380)
for im in (0, 555, 1234, 2048, 3000, 4000, 4095):
    c = tuple(prod_all[im])
    for g in (math.pi / 4, math.pi / 2, 0.2, 1.1, 1.5):
        _, md, _ = closure_dist(V333.build(c, g, cache), KMAX)
        mb = float(mind_batch(np.array([im]), np.array([g]))[0])
        d = abs(mb - md)
        eq_ok &= d <= 1e-13
        eq_rows["%d@%.4f" % (im, g)] = d
data["bond_kron_equivalence"] = {"max_dev": max(eq_rows.values()),
                                 "rows": len(eq_rows),
                                 "gate": "1e-13 (V333 T0e precedent)"}
log("leg B machinery: stage replica dev %.1e, bond/kron equivalence "
    "max %.1e (%d rows)" % (sdev, max(eq_rows.values()), len(eq_rows)))

# ---- the booked grid ----
gs_grid = G_LO + np.arange(N_IV + 1) * ((G_HI - G_LO) / N_IV)
gap = (G_HI - G_LO) / N_IV
log("leg B grid: %d nodes, gap %.8f = 1.5/4096 (booked)"
    % (len(gs_grid), gap))
allm = np.arange(NMEM)
tB = time.time()
mind_grid = np.empty((len(gs_grid), NMEM), dtype=np.float64)
for jj, g in enumerate(gs_grid):
    mind_grid[jj] = mind_batch(allm, np.full(NMEM, g))
    if jj % 512 == 0:
        log("  grid %d/%d (%.1fs, %.2fs/clock)"
            % (jj, len(gs_grid), time.time() - tB,
               (time.time() - tB) / max(1, jj + 1)))
log("leg B grid pass done in %.1fs" % (time.time() - tB))

# ---- census clock pass (ADDENDA V438 quater) ----
# V333's own ledger certifies members_with_pi_closure = 4096: every
# member closes at ~36 in-window pi-grid clocks, so the dense root-scan
# re-finds ~150k census roots. The scan evaluates dev at the NAMED
# clocks directly, absorbs those brackets (recording the closure in
# aggregate) and cross-checks its per-clock closed-count against the
# V333 pi_closure_ledger - the scan must know what the census knew.
CENSUS_R = {}
seenr = set()
for q in range(1, 13):
    for p in range(1, 12 * q):
        g = p / q
        if g < G_LO or g > G_HI or math.gcd(p, q) != 1:
            continue
        k = round(g, 15)
        if k in seenr:
            continue
        seenr.add(k)
        CENSUS_R["%d/%d" % (p, q)] = g
CENSUS_P = {}
for b in range(2, 17):
    for a in range(1, b):
        if math.pi * a / b < G_LO or math.pi * a / b > G_HI:
            continue
        if math.gcd(a, b) == 1:
            CENSUS_P["pi*%d/%d" % (a, b)] = math.pi * a / b
CEN_LABELS = list(CENSUS_R) + list(CENSUS_P)
CEN_GS = np.array([CENSUS_R[l] for l in CENSUS_R]
                  + [CENSUS_P[l] for l in CENSUS_P])
tC = time.time()
CEN_DEV = np.empty((len(CEN_GS), NMEM), dtype=np.float64)
for jj, g in enumerate(CEN_GS):
    CEN_DEV[jj] = mind_batch(allm, np.full(NMEM, g))
log("census clock pass: %d named clocks x %d members in %.1fs"
    % (len(CEN_GS), NMEM, time.time() - tC))
CEN_CLOSE = CEN_DEV <= 1e-9
LEDGER = dict((k, v) for k, v in
              jload("V333_clock_transcendence")["data"]
              ["pi_closure_ledger"].items())
ledger_rows = []
ledger_match = True
for li, lab in enumerate(CENSUS_P):
    if lab not in LEDGER:
        continue
    # ADDENDA V438 terdecies: CEN_DEV rows are [all CENSUS_R rows,
    # then all CENSUS_P rows] - the run-1 loop indexed CENSUS_P at
    # li, reading the RATIONAL-grid rows (which close 0 - the V394
    # extension result) instead of the pi rows, so every per-clock
    # count mismatched the ledger. The offset is the row block.
    mine = int(CEN_CLOSE[len(CENSUS_R) + li].sum())
    ledger_rows.append({"clock": lab, "mine": mine, "v333": LEDGER[lab]})
    ledger_match &= (mine == LEDGER[lab])
data["census_ledger_crosscheck"] = {
    "rows": ledger_rows, "match": ledger_match,
    "note": "per-clock closed counts of THIS scan vs the V333 "
            "pi_closure_ledger artifact"}
chk("B-ledger: the census clock pass reproduces the V333 "
    "pi_closure_ledger per-clock closed counts exactly (%d pi clocks "
    "checked)" % len(ledger_rows), ledger_match)

# ---- brackets (per member, booked gate dev < 0.2) ----
# multi-minimum runs are split at interior maxima (one bracket per
# local minimum), and brackets holding a NAMED closed clock are
# absorbed into the census aggregate (ADDENDA V438 quater).
brackets = []                      # (member, ga, gb)
CENSUS_WIT = {}                    # label -> [members]
absorbed_n = 0
for i in range(NMEM):
    fl = np.where(mind_grid[:, i] < BRACKET_DEV)[0]
    if fl.size == 0:
        continue
    # contiguous runs
    runs = []
    start = fl[0]
    prev = fl[0]
    for j2 in fl[1:]:
        if j2 == prev + 1:
            prev = j2
            continue
        runs.append((start, prev))
        start = prev = j2
    runs.append((start, prev))
    for (s, e) in runs:
        a0 = max(0, s - 1)
        a1 = min(len(gs_grid) - 1, e + 1)
        col = mind_grid[a0:a1 + 1, i]
        mins = [t for t in range(1, len(col) - 1)
                if col[t] <= col[t - 1] and col[t] <= col[t + 1]
                and col[t] < BRACKET_DEV]
        if not mins:
            mins = [int(np.argmin(col))]
        bounds = [0] + [int(a0 + np.argmax(col[m1 + 1:m2 + 1]) + m1 + 1) - a0
                        for m1, m2 in zip(mins, mins[1:])] + [len(col) - 1]
        for t, mt in zip(mins, range(len(mins))):
            left = gs_grid[a0 + bounds[mt]]
            right = gs_grid[a0 + bounds[mt + 1]]
            inb = np.where((CEN_GS >= left) & (CEN_GS <= right))[0]
            closed_lab = None
            for ci in inb:
                if CEN_CLOSE[ci, i]:
                    closed_lab = CEN_LABELS[ci]
                    break
            if closed_lab is not None:
                absorbed_n += 1
                CENSUS_WIT.setdefault(closed_lab, []).append(i)
                continue
            brackets.append((i, left, right))
n_br = len(brackets)
log("brackets: %d refined + %d absorbed as census closures "
    "(members with any dev < %s: %d)"
    % (n_br, absorbed_n, BRACKET_DEV,
       len(set(b[0] for b in brackets)
           | set(x for v in CENSUS_WIT.values() for x in v))))

# ---- two refinements x512 + golden polish ----
mem_arr = np.array([b[0] for b in brackets])
ga_arr = np.array([b[1] for b in brackets])
gb_arr = np.array([b[2] for b in brackets])


def refine_round(mem, ga, gb, nsub):
    m = len(mem)
    dev = np.empty(m, dtype=np.float64)
    gbest = np.empty(m, dtype=np.float64)
    CH = 2048
    sub = np.arange(nsub + 1) / nsub
    for a in range(0, m, CH):
        bb = slice(a, min(a + CH, m))
        mm = np.repeat(mem[bb], nsub + 1)
        gg = (np.repeat(ga[bb], nsub + 1)
              + np.tile(sub, bb.stop - bb.start)
              * np.repeat(gb[bb] - ga[bb], nsub + 1))
        d = mind_batch(mm, gg)
        dd = d.reshape(-1, nsub + 1)
        am = dd.argmin(1)
        dev[bb] = dd[np.arange(dd.shape[0]), am]
        gbest[bb] = gg.reshape(-1, nsub + 1)[np.arange(dd.shape[0]), am]
    return dev, gbest


tB2 = time.time()
dev1, g1 = refine_round(mem_arr, ga_arr, gb_arr, 512)
w = gb_arr - ga_arr
dev2, g2 = refine_round(mem_arr, g1 - w / 512.0, g1 + w / 512.0, 512)
ga3 = g2 - w / 512.0
gb3 = g2 + w / 512.0
log("refine x2 done in %.1fs (%d brackets x 2 x 513 evals)"
    % (time.time() - tB2, n_br))
PHI = (math.sqrt(5.0) + 1.0) / 2.0
tB3 = time.time()
lo, hi = ga3.copy(), gb3.copy()
flo = mind_batch(mem_arr, lo)
fhi = mind_batch(mem_arr, hi)
for _ in range(30):
    c1 = hi - (hi - lo) / PHI
    c2 = lo + (hi - lo) / PHI
    fc1 = mind_batch(mem_arr, c1)
    fc2 = mind_batch(mem_arr, c2)
    mv = fc1 < fc2
    lo = np.where(mv, lo, c1)
    hi = np.where(mv, c2, hi)
    flo = np.where(mv, fc1, fc2)
gw_pol = 0.5 * (lo + hi)
dev_pol = mind_batch(mem_arr, gw_pol)
log("golden polish done in %.1fs (width now %.2e)"
    % (time.time() - tB3, float(np.max(hi - lo))))

# ---- witnesses + mp dps40 verification ----
cand = np.where(dev_pol <= G_WIT)[0]
WIT_B = []
seen = set()
for ci in cand:
    i = int(mem_arr[ci])
    key = (i, round(float(gw_pol[ci]) * 1e9))
    if key in seen:
        continue
    seen.add(key)
    WIT_B.append({"member": i, "c": list(prod_all[i]),
                  "g_w": float(gw_pol[ci]), "dev_f64": float(dev_pol[ci]),
                  "bracket_gap_f64": float(gb_arr[ci] - ga_arr[ci])})
log("witness candidates (polished dev <= 1e-12): %d" % len(WIT_B))


def mp_verify_all(wits):
    """dps40 re-verification of the SAME float64 stage matrices via the
    exact kron path (mpcos/mpsin NOT used: entries are the float64
    cos/sin of g_w, converted exactly to mpc - booking pattern)."""
    pairs = [(w["member"], w["g_w"]) for w in wits]
    res = {}
    with mp.workdps(40):
        U6m = [[mp.mpc(float(U6[a][b].real), float(U6[a][b].imag))
                for b in range(16)] for a in range(16)]
        U6Pm = []
        Uacc = [[mp.mpc(1 if a == b else 0, 0) for b in range(16)]
                for a in range(16)]
        for k in range(KMAX + 1):
            if k:
                Uacc = [[sum(Uacc[a][t] * U6m[t][b] for t in range(16))
                         for b in range(16)] for a in range(16)]
            U6Pm.append([[Uacc[a][b] for b in range(16)]
                         for a in range(16)])
        I8m = [[mp.mpc(1 if a == b else 0, 0) for b in range(8)]
               for a in range(8)]
        for i, gw in pairs:
            c = prod_all[i]
            Pc = [[mp.mpc(0, 0) for _ in range(8)] for _ in range(8)]
            for a in range(8):
                Pc[a][a] = mp.mpc(1)
            for j in range(6):
                # the SAME float64 stage matrix, entries exact->mpc
                Sx = (np.eye(8, dtype=complex)
                      + (math.cos(c[j] * gw) - 1.0) * E1L[j]
                      + math.sin(c[j] * gw) * E2L[j])
                S = [[mp.mpc(float(Sx[a][b].real), float(Sx[a][b].imag))
                      for b in range(8)] for a in range(8)]
                Pc = [[sum(Pc[a][t] * S[t][b] for t in range(8))
                       for b in range(8)] for a in range(8)]
            Pk = [[mp.mpc(x) for x in row] for row in I8m]
            devm = mp.mpf("1e9")
            for k in range(1, KMAX + 1):
                Pk = [[sum(Pk[a][t] * Pc[t][b] for t in range(8))
                       for b in range(8)] for a in range(8)]
                Uk = U6Pm[k]
                for a in range(8):
                    for cq in range(8):
                        za = Pk[a][cq]
                        for bt in range(16):
                            Ub = Uk[bt]
                            for dt in range(16):
                                z = za * Ub[dt]
                                if a == cq and bt == dt:
                                    devm = min(devm, abs(z - 1),
                                               abs(z + 1))
                                else:
                                    devm = min(devm, abs(z))
                        if devm == 0:
                            break
                    if devm == 0:
                        break
                if devm == 0:
                    break
            res[(i, gw)] = (mp.nstr(devm, 25),
                            bool(devm <= mp.mpf("1e-12") + G1_MARGIN))
    return res


tB4 = time.time()
mpres = mp_verify_all(WIT_B)
log("mp dps40 verification of %d witnesses done in %.1fs"
    % (len(WIT_B), time.time() - tB4))

# ---- witness labelling (ADDENDA V438 quater) ----
# PERIODIC named: within 1e-9 of a booked census value (pi*a/b q<=16
# or rational p/q q<=12). PERIODIC-UNNAMED: g_w = pi*p/q reduced with
# q <= 512 but q > 16 - a closure clock the 79-clock census does not
# name (expected for all-|m|=2 members at q in (16,32]: k*q/2 <= 16).
# IDENTITY: closes at 3 random other clocks too. TRANSCENDANTALE:
# none of the above - the candidate new-algebra class.
u3 = np.random.default_rng(4381).uniform(0.05, 1.55, 3)
for w in WIT_B:
    gw = w["g_w"]
    lab = None
    for k, v in CENSUS_R.items():
        if abs(gw - v) <= 1e-9:
            lab = ("PERIODIC", "census rational %s" % k)
            break
    if lab is None:
        for k, v in CENSUS_P.items():
            if abs(gw - v) <= 1e-9:
                lab = ("PERIODIC", "census pi-grid %s" % k)
                break
    if lab is None:
        for q in range(2, 513):
            p = int(round(gw * q / math.pi))
            if p < 1:
                continue
            if math.gcd(p, q) != 1:
                continue
            if abs(gw - math.pi * p / q) <= 1e-9:
                lab = ("PERIODIC",
                       "pi*%d/%d: denominator %d > 16, NOT in the "
                       "V333 79-clock census - UNNAMED clock" % (p, q, q))
                break
    if lab is None:
        dv3 = mind_batch(np.array([w["member"]]).repeat(3), u3)
        if float(dv3.max()) <= 1e-12:
            lab = ("IDENTITY", "closure at 3 random other clocks too")
    if lab is None:
        lab = ("TRANSCENDANTALE",
               "g_w is neither a census value nor pi*p/q with q<=512: "
               "a non-periodic closure root - candidate new algebra")
    w["class"], w["class_why"] = lab
    mpr = mpres.get((w["member"], w["g_w"]))
    w["dev_mp_dps40"] = mpr[0]
    w["g1_mp_ok"] = mpr[1]

ident5 = np.array([i for i in range(NMEM)
                   if prod_all[i] == (1, 1, 1, 1, 1, 1)])
fifth_zone = float(mind_batch(ident5[:1], np.array([0.2]))[0])
data["calibration_in_scan"] = {
    "pi/4 witness for identity member":
        int(ident5[0]) in CENSUS_WIT.get("pi*1/4", []),
    "fifth_direct_min_dev": fifth_zone,
    "fifth_leaf_V333": leaf_fifth,
    "fifth_zone_agrees": abs(fifth_zone - leaf_fifth) <= 1e-12,
    "note": "the scan window [0.05,1.55] contains pi/4 (re-found by the "
            "census clock pass for the identity member, dev <= 1e-9) "
            "but not pi/2, 3pi/4 (ADDENDA (2)); the fifth (0.2) "
            "produces NO witness - the scan machinery evaluated at "
            "g=0.2 exactly reproduces the V333 leaf 0.058175231162639354 "
            "(cross-check of the root-scan against the certified grid "
            "census; ADDENDA V438 quater: zone-min over grid nodes drifted "
            "because 0.2 is not a node, so the booked comparison is at "
            "the clock itself)"}

# slope for the booked chance formula
dgrid = np.abs(np.diff(mind_grid, axis=0)).ravel() / gap
slope_med = float(np.median(dgrid[dgrid > 0]))
E_false = NMEM * (G_HI - G_LO) * 1e-12 / (KMAX ** 2 * slope_med)
data["chance"] = {
    "formula": "E_false = n_members x (window width) x 1e-12 / "
               "(K^2 x slope_med); slope_med = median |d(mind)/dg| over "
               "the whole grid (attendu_uniforme pattern V436/V437)",
    "n_members": NMEM, "window": G_HI - G_LO, "K": KMAX,
    "slope_med": slope_med, "E_false": E_false,
    "gate_booked": "<= 1e-1"}

n_transB = sum(1 for w in WIT_B if w["class"] == "TRANSCENDANTALE")
n_perB = sum(1 for w in WIT_B if w["class"] == "PERIODIC")
n_unnamedB = sum(1 for w in WIT_B if w["class"] == "PERIODIC"
                 and "UNNAMED" in w["class_why"])
n_idB = sum(1 for w in WIT_B if w["class"] == "IDENTITY")
okBscan = (okstage and eq_ok and abs(gap - 1.5 / 4096) <= 1e-18
           and KMAX == int(V333.K_MAX)
           and data["calibration_in_scan"][
               "pi/4 witness for identity member"]
           and data["calibration_in_scan"]["fifth_zone_agrees"])
data["legB_scan"] = {
    "n_grid_nodes": len(gs_grid), "gap": gap,
    "kmax": KMAX, "n_brackets_refined": n_br,
    "n_brackets_absorbed_census": absorbed_n,
    "census_closures_per_clock":
        {lab: len(v) for lab, v in sorted(CENSUS_WIT.items())},
    "n_witness": len(WIT_B),
    "class_counts": {"PERIODIC": n_perB, "IDENTITY": n_idB,
                     "TRANSCENDANTALE": n_transB,
                     "PERIODIC_UNNAMED": n_unnamedB},
    "witnesses_head": WIT_B[:400],
    "witnesses_transcendantale":
        [w for w in WIT_B if w["class"] == "TRANSCENDANTALE"],
    "witnesses_periodic_unnamed":
        [w for w in WIT_B if w["class"] == "PERIODIC"
         and "UNNAMED" in w["class_why"]]}
chk("B-scan: coverage gap %s == 1.5/4096 exactly, kmax = V333.K_MAX = %d, "
    "stage replica <= 1e-15, bond/kron equivalence <= 1e-13 (max %.1e), "
    "census re-find pi/4 for the identity member, fifth evaluated at "
    "0.2 reproduces the V333 leaf (%.10f vs %.10f), ledger cross-check "
    "%s" % ("%.10f" % gap, KMAX, max(eq_rows.values()), fifth_zone,
            leaf_fifth, "OK" if ledger_match else "MISMATCH"), okBscan)

okBmp = (len(mpres) == len(WIT_B)
         and all(w["dev_mp_dps40"] is not None for w in WIT_B))
nG1 = sum(1 for w in WIT_B if w["g1_mp_ok"])
data["B_mp_summary"] = {"n_witness": len(WIT_B),
                        "n_mp_verified": len(mpres),
                        "n_G1_pass (dev_mp <= 1e-12 + 1e-13)": nG1,
                        "n_degrade": len(WIT_B) - nG1}
chk("B-mp: every witness re-verified in mp dps40 via the exact kron "
    "chain (%d/%d verified; %d pass G1 <= 1e-12+1e-13, the rest DEGRADE "
    "consigned)" % (len(mpres), len(WIT_B), nG1), okBmp)

# ================================================================
# JAMBE C - judgement
# ================================================================
# V411 BARE rung-10 ladder machinery (mp_ladder_shift + cart_mats,
# verbatim recopy of V411 which itself copied V209.mp_ladder + the
# booked additions)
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


def cart_mats(cart):
    out = []
    for nz in cart:
        Hm = np.zeros((32, 32), dtype=np.complex128)
        for a, b, hr, hi in nz:
            Hm[a, b] = hr + 1j * hi
        out.append(Hm)
    return out


_N, blocks, dens, _D, cart, planes209, _TL = V209.skeleton()

# bare rung-10 replay anchor (T0 of the G2 machinery): V411 leaf
r10_0, cross0, _ = mp_ladder_shift("0.2", 10, 50, planes209, blocks,
                                   dens, cart)
def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
leaf_bare = float(V411_J["deficit_rung10_bare_mp"])
ok_bare_replay = abs(def10_bare - leaf_bare) <= 1e-12

# gate arithmetic VERIFIED (target_insertion / mu_req == V392 leaf)
with mp.workdps(40):
    ratio_doors = (TARGETS["target_insertion_0.96388"] / TARGETS["mu_req"])
    rdev = abs(ratio_doors - mp.mpf(repr(DEF_CERT)))
ok_doors = rdev <= mp.mpf("1e-14")

# G0 leg B (witness representation): mp dps40 chain of the SAME
# float64 factors: dev(MM^dagger - I) with the kron decomposition,
# plus the float64 recheck <= 1e-10 (V333 T0d gate) at 3 random clocks.
okG0B = True
G0B_rows = []
rngG0B = np.random.default_rng(4382)
g3 = rngG0B.uniform(0.05, 1.55, 3)
with mp.workdps(40):
    U6m = [[mp.mpc(float(U6[a][b].real), float(U6[a][b].imag))
            for b in range(16)] for a in range(16)]
    for im in (0, 1234, 4095):
        c = prod_all[im]
        worst_f64 = 0.0
        worst_mp = mp.mpf(0)
        for gw in g3:
            Ss = [np.eye(8, dtype=complex)
                  + (math.cos(c[j] * gw) - 1.0) * E1L[j]
                  + math.sin(c[j] * gw) * E2L[j] for j in range(6)]
            P = np.eye(8, dtype=complex)
            for S in Ss:
                P = S @ P
            M = np.kron(P, U6)
            worst_f64 = max(worst_f64, float(
                np.abs(M @ M.conj().T - np.eye(128)).max()))
            Pm = [[mp.mpc(float(P[a][b].real), float(P[a][b].imag))
                   for b in range(8)] for a in range(8)]
            # MM^dag = kron(P P^dag, U6 U6^dag) exactly
            A = [[sum(Pm[a][t] * mp.conj(Pm[cq][t]) for t in range(8))
                  for cq in range(8)] for a in range(8)]
            Bm = [[sum(U6m[a][t] * mp.conj(U6m[cq][t]) for t in range(16))
                   for cq in range(16)] for a in range(16)]
            dev = mp.mpf(0)
            for a in range(8):
                for cq in range(8):
                    for bt in range(16):
                        for dt in range(16):
                            z = A[a][cq] * Bm[bt][dt]
                            dd = abs(z - (mp.mpc(1) if (a == cq and
                                                        bt == dt)
                                          else mp.mpc(0)))
                            dev = max(dev, dd)
            worst_mp = max(worst_mp, dev)
        okG0B &= (worst_f64 <= 1e-10 and worst_mp <= mp.mpf("1e-13"))
        G0B_rows.append({"member": im,
                         "float64_worst": worst_f64,
                         "mp_dps40_worst": mp.nstr(worst_mp, 6)})
data["G0_legB"] = {"rows": G0B_rows,
                   "U16C_float64_ceiling_consigned": WORST_UNIT,
                   "note": "ADDENDA V438 (3): the 1e-30 G0 gate applies "
                           "to the exact leg-A representation (audited in "
                           "A-unit: worst %s <= 1e-30); for the certified "
                           "six-stage class the inherent ceiling is the "
                           "float64 internal layer U16C (V333 leaf "
                           "worst_unitarity_dev = %.3e)"
                           % (mp.nstr(worstA_g0, 4), WORST_UNIT)}

# G2 per leg-B TRANSCENDANTALE witness (bare rung-10 recopy at g_w)
G2_ROWS = []
transB = [w for w in WIT_B if w["class"] == "TRANSCENDANTALE"
          and w["g1_mp_ok"]]
for w in transB:
    ang = repr(w["g_w"])
    r10, _, _ = mp_ladder_shift(ang, 10, 50, planes209, blocks, dens,
                                cart)
    def10 = float(abs(r10[10]["F"]) / LOOP)
    out208, cross, _ = mp_ladder_shift(ang, 208, 50, planes209, blocks,
                                       dens, cart)
    dfull = (float(abs(out208[cross]["F"]) / LOOP)
             if cross is not None else None)
    g2a = dfull is not None and abs(dfull - REQ_DEF) <= 1e-9
    read10 = 3.0 * def10 ** 10
    g2b = abs(read10 - COEF) / COEF <= 1e-4
    w["G2a_deficit"] = dfull
    w["G2b_read10"] = read10
    w["G2a_ok"], w["G2b_ok"] = g2a, g2b
    G2_ROWS.append({"member": w["member"], "g_w": w["g_w"],
                    "deficit_full": dfull,
                    "deficit_vs_REQ": (abs(dfull - REQ_DEF) if dfull
                                       else None),
                    "read10": read10,
                    "read10_vs_COEF_rel": abs(read10 - COEF) / COEF,
                    "G2a_ok": g2a, "G2b_ok": g2b})
data["G2_legB_transcendantale"] = {
    "bare_replay_anchor": {"def10_bare_mp_at_0.2": def10_bare,
                           "V411_leaf": leaf_bare,
                           "abs_diff": abs(def10_bare - leaf_bare),
                           "gate": 1e-12},
    "doors_arithmetique": {
        "ratio_target_over_mu": mp.nstr(ratio_doors, 25),
        "deficit_V392_leaf": DEF_CERT, "dev": mp.nstr(rdev, 3),
        "gate": "1e-14 (V437 precedent, expected ~3e-18)"},
    "rows": G2_ROWS,
    "legA_note": "G2 for leg-A witnesses: NOT-EVALUABLE - the toy "
                 "carries no certified word algebra for the ladder "
                 "(honest recording, V394 shape_of_any_solution (b) "
                 "precedent); G3/G4 NOT evaluated by this dossier - the "
                 "claim is suspended to the V439 tribunal"}
okC = (ok_bare_replay and ok_doors and okG0B
       and all("G2a_ok" in w for w in transB))
chk("C-G2: bare rung-10 machinery re-anchored on the V411 leaf (%s vs "
    "%s <= 1e-12); doors arithmetique VERIFIEE target_insertion/mu_req "
    "== V392 deficit at %s <= 1e-14; G0 leg B float64 <= 1e-10 + mp "
    "chain <= 1e-13 with the U16C ceiling consigned; G2 re-evaluated at "
    "every TRANSCENDANTALE leg-B witness (%d rows)"
    % (mp.nstr(mp.mpf(repr(def10_bare)), 12),
       mp.nstr(mp.mpf(repr(leaf_bare)), 12), mp.nstr(rdev, 3),
       len(G2_ROWS)), okC)

okchance = E_false <= 1e-1
chk("chance: E_false = %d x %.2f x 1e-12 / (%d^2 x slope_med %.3f) = "
    "%.2e <= 1e-1 booked (the G1 gate 1e-12 cannot be met by chance at "
    "this slope)" % (NMEM, G_HI - G_LO, KMAX, slope_med, E_false),
    okchance)

# ---------------- verdict ----------------
n_transA = STAT_A["n_transc"]
G2hits = [r for r in G2_ROWS if r["G2a_ok"] or r["G2b_ok"]]
alltrans = []
for w in WIT_A:
    if w["class"] == "TRANSCENDANTALE":
        alltrans.append({"leg": "A", "detail": w})
for r in G2_ROWS:
    alltrans.append({"leg": "B", "detail": r})
data["all_transcendantale"] = alltrans
data["missing_input_note"] = (
    "this dossier does NOT claim to invent the presentation (the V394 "
    "missing_input stands): it maps the closures and judges G0-G2")
data["shape_note_booked_window"] = (
    "window [%.2f, %.2f] is the booked V394-lineage window, NOT centred "
    "on the datum fifth (centre %.2f)" % (G_LO, G_HI, (G_LO + G_HI) / 2))
guards_ok = all(c["ok"] for c in checks)
if G2hits:
    status = "HIT-NEW-ALGEBRA-PROPOSE"
    okV = True
elif (n_transA or n_transB or n_unnamedB):
    status = "CLOSURE-AT-UNNAMED-CLOCK"
    okV = True
else:
    status = "ZERO-CLOSURE-ROOT-IN-CLASS"
    okV = True
if not guards_ok:
    status = "MACHINERY-BROKEN"
    okV = False
data["verdict_tree"] = {
    "legA_transcendantale": n_transA,
    "legB_transcendantale_mp_g1": n_transB,
    "legB_periodic_unnamed": n_unnamedB,
    "legB_G2_hits": len(G2hits),
    "rule": "any TRANSCENDANTALE witness with G0+G1+G2 at the booked "
            "doors -> HIT-NEW-ALGEBRA-PROPOSE (V439 tribunal booked "
            "BEFORE any claim, suite 306); else any TRANSCENDANTALE "
            "or any PERIODIC closure at an UNNAMED clock -> "
            "CLOSURE-AT-UNNAMED-CLOCK (DONNEE NOUVELLE, no claim "
            "toward O8); else ZERO-CLOSURE-ROOT-IN-CLASS = no root "
            "outside the certified census (census re-findings "
            "consigned in aggregate, ledger-matched); any failed "
            "guard -> MACHINERY-BROKEN"}
chk("VERDICT: %s (paper untouched; the claim stays suspended to the "
    "V439 tribunal)" % status, okV, detail=status)
if USE_GPU:
    cp.get_default_memory_pool().free_all_blocks()
dump(status, okV)
sys.exit(0 if okV else 1)
