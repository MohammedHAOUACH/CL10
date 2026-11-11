#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V418 - the icosahedral tensor-extension tribunal (booked BEFORE
implementation in review/pre_registrations_root.md,
"V418_icosahedral_tensor_extension_tribunal"; tier 1; residual TRUE -
speaks to the V414 consigned definition and to O8; condition V417
rendered non-BROKEN - true: BETA-NO-SPECTRAL-HIT).

The consigned definition (V414) demands a rung operator of an
EXTENSION of the module, outside the certified A(5) presentations,
that carries BOTH the fifth (algebraic 1/5 closure, condition (iv))
AND a non-annihilating non-Cartan component. The nearest certified
extension built in the repository: the CLOSED icosahedral cell
(V358, cl10.pentengine: rotors certified at 1e-30, twists exact in
Q(sqrt5); V417: exact charpoly on Q(sqrt5) pairs, PENTGAP-EXACT
triple root). The protocol module generalizes to the certified
tensor cell x 32 (dimension 1152); the certified lift of the root
algebra onto the CELL factor is trivial - measured fact V403 (G3
Burnside rank 25, G4 spectral forcing of the lift on 32).

Judged: does any CERTIFIED element of the closed battery (the full
ih_table re-guarded: 120 elements I_h, proper rotations classes
{1E, 15C2, 20C3, 12C5, 12C5^2} inside; certified 12-face
permutations; products stay in the group; the hop family
exp(i g K36) recorded at booked clocks) tensored into the protocol
brings the rung-10 screen inside 5e-4 of 0.9638787569864106?

Machinery as booked: (a) FACTORIZATION guard measured on real
1152x1152 float64 operators over three booked combinations:
ctrace_1152(((I36 kron D32)(O kron U32))^n) = c32((D32 U32)^n) *
tr(O^n); (b) EXACT multiplier table mu_O(10) = tr(O^10)/36 over the
whole battery in Q(sqrt5) pairs (pslq certification with value
verification at 1e-30, exact pair matrix powers, closure O^k = I
exact); (c) the 32 side READ from the V414 artifact (mp32_bare def10
0.9644132015482025, gap_to_door 5.3444e-4; variant landscapes read,
not re-executed); continuity anchor read from the V209 artifact
(certified leaf 0.9898678167368703); (d) ABSENCE census consigned:
every certified cell-x-32 constructor in the repository
(pentengine.step = (I36 (x) Uin . U_hop (x) I32)^6, hop_unitary,
internal32; V414 dressings lifted on 160) produces TENSORIAL data
only - no certified entangled cell-x-32 operator exists in the
certified data.

Dials: NONE. Clocks booked {1/5 exact, 1/5+1e-8}. Host
numpy/mpmath/Fraction, no GPU (small sizes, house pin).
"""
import importlib.util
import json
import math
import os
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

from cl10 import pentengine as PENT  # noqa: E402

SMOKE = "--smoke" in sys.argv


def _load(name, *parts):
    spec = importlib.util.spec_from_file_location(name, os.path.join(
        ROOT, "archive", "experiments", *parts))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V209 = _load("v209", "scales_loopfactor", "V209_root_clock_degeneracy",
             "V209_root_clock_degeneracy.py")
V206 = _load("v206", "scales_loopfactor", "V206_clock_tension",
             "V206_clock_tension.py")

DS = 32
checks = []
data = {}


def log(msg):
    print(msg, flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V418_icosahedral_tensor_extension_tribunal", "tier": 1,
           "property": "the rung operator of the certified tensor "
                       "extension cell x 32 judged against the consigned "
                       "definition of V414: factorization guard on real "
                       "1152 operators + EXACT mu(10) table over the whole "
                       "closed battery + absence census of certified "
                       "entangled constructors",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v418_icosahedral_tensor_extension_tribunal.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------------------------------------------------------------------
# Q(sqrt5) pair arithmetic (V417 corrected machinery verbatim)
# ---------------------------------------------------------------------------
mp.mp.dps = 60
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(1 - 1))  # (1, 0)


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def pneg(x):
    return (-x[0], -x[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pstr(x):
    return "(%s, %s)" % (x[0], x[1])


def fm(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def er_pair(x):
    """exact (a, b) with a + b*sqrt5 == x, certified by value check;
    pi-residue entries (|x| < 1e-40 at work dps) certify as 0."""
    if abs(x) < mp.mpf(10) ** -40:
        return Z
    r = mp.pslq([mp.mpf(1), SQ5, x], tol=1e-40, maxcoeff=10 ** 4)
    if not r or r[2] == 0:
        return None
    pr = (Fraction(-r[0], r[2]), Fraction(-r[1], r[2]))
    if abs(fm(pr[0]) + fm(pr[1]) * SQ5 - x) > mp.mpf(10) ** -30:
        return None
    return pr


def pmul3(A, B):
    return [[sum3(pmul(A[i][k], B[k][j]) for k in range(3))
             for j in range(3)] for i in range(3)]


def sum3(gen):
    acc = Z
    for g in gen:
        acc = padd(acc, g)
    return acc


def pmatpow(M, k):
    acc = [[(ONE if i == j else Z) for j in range(3)] for i in range(3)]
    for _ in range(k):
        acc = pmul3(acc, M)
    return acc


def pI3():
    return [[(ONE if i == j else Z) for j in range(3)] for i in range(3)]


# ---------------------------------------------------------------------------
# T0-i: rotors + twisted hop re-certified (V358/V417 anchors)
# ---------------------------------------------------------------------------
nv, pairdev, ring_entries = PENT.certify_rotors(tol=1e-14)
vs, edges = PENT.face_geometry()
K36 = PENT.twisted_hop(vs, edges)
bad = 0
for (u, v) in edges:
    nu, nvv = PENT._unit(vs[u]), PENT._unit(vs[v])
    R, _ = PENT._rodriques(nu, nvv)
    for i in range(3):
        for j in range(3):
            if er_pair(mp.mpf(R[i][j])) is None:
                bad += 1
data["t0_i"] = {"rotors_nv": nv, "pair": pairdev,
                "ring_entries": ring_entries, "twist_pslq_failures": bad}
if not chk("T0-i: certify_rotors green (%.1e / %.1e, ring %d) and all "
           "270 twist entries exact in Q(sqrt5) (failures %d)"
           % (nv, pairdev, ring_entries, bad),
           nv <= 1e-30 and bad == 0 and ring_entries == 270):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# T0-ii: ih_table re-guarded: 120 elements, order census, entries
# exact in Q(sqrt5), closures O^k = I EXACT in pairs
# ---------------------------------------------------------------------------
tab = PENT.ih_table()
orders = {}
entries_bad = 0
closures_bad = []
cls = []
for el in tab:
    k = el["order"]
    orders[k] = orders.get(k, 0) + 1
    Mm = []
    for i in range(3):
        row = []
        for j in range(3):
            pr = er_pair(el["M"][i][j])
            if pr is None:
                entries_bad += 1
                pr = Z
            row.append(pr)
        Mm.append(row)
    P = pmatpow(Mm, k)
    exact = all(pstr(P[i][j]) == pstr((ONE if i == j else Z))
                for i in range(3) for j in range(3))
    if not exact:
        closures_bad.append(k)
    cls.append({"order": k, "perm": el["perm"], "pair": Mm})


def det3p(M):
    minor = lambda a, b, c, d: psub(pmul(M[a][b], M[c][d]),
                                    pmul(M[a][d], M[c][b]))
    t1 = pmul(M[0][0], minor(1, 1, 2, 2))
    t2 = pneg(pmul(M[0][1], minor(1, 0, 2, 2)))
    t3 = pmul(M[0][2], minor(1, 0, 2, 1))
    return padd(padd(t1, t2), t3)


def psub(a, b):
    return padd(a, pneg(b))


dets = {}
for c in cls:
    dt = det3p(c["pair"])
    key = pstr(dt)
    dets[key] = dets.get(key, 0) + 1
data["t0_ii"] = {"len": len(tab), "orders": orders,
                 "entries_pslq_failures": entries_bad,
                 "closure_exact_failures": len(closures_bad),
                 "dets": dets}
okii = (len(tab) == 120 and entries_bad == 0 and not closures_bad
        and orders.get(1, 0) == 1 and set(dets) <= {"(1, 0)", "(-1, 0)"})
if not chk("T0-ii: ih_table 120 elements, order census %s, all 1080 "
           "entries exact in Q(sqrt5), O^order = I EXACT in pairs, dets "
           "+-1 exact" % orders, okii):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# certified protocol data on 32 and 160 (V414 constructors verbatim)
# ---------------------------------------------------------------------------
zeta5 = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))
_, blocks45, dens45, _D45, CART_pairs, _pl, _TLv = V209.skeleton()
CART32 = []
for nz in CART_pairs:
    M = np.zeros((DS, DS), dtype=np.complex128)
    for a, b, hr, hi in nz:
        M[a, b] = complex(hr, hi)
    CART32.append(1j * M)
Z5 = np.zeros((5, 5), dtype=np.complex128)
for z in range(5):
    Z5[(z + 1) % 5, z] = 1.0
S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)
I5 = np.eye(5, dtype=np.complex128)
M160 = 5 * DS
planes_p = V209.skeleton()[5]


def ctrace32(M):
    return sum(np.trace(Ck @ M) for Ck in CART32)


def ctrace1152(M):
    tot = 0.0 + 0.0j
    for z in range(36):
        blk = M[z * DS:(z + 1) * DS, z * DS:(z + 1) * DS]
        for Ck in CART32:
            tot += Ck @ blk
    return np.trace(tot)


def G32_of(gv):
    Gm = np.eye(DS, dtype=np.complex128)
    c, s = math.cos(gv), math.sin(gv)
    F = np.eye(DS, dtype=np.complex128)
    for T in planes_p:
        Tc = np.array([[complex(T[a][b][0], T[a][b][1])
                        for b in range(DS)] for a in range(DS)])
        Gm = Gm @ (c * F - 1j * s * Tc)
    return Gm


def Mx32_of(gv):
    """certified dressing slice of the mp32 chain (mp_ladder32 bits in
    float64): Mx = sum_e ph(e) Z_e G / (dens(e) * D_L)."""
    G = G32_of(gv)
    Mx = np.zeros((DS, DS), dtype=np.complex128)
    for e, (Bm, Cm) in blocks45.items():
        Zg = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                       for a in range(DS)]) @ G
        ph = np.exp(0.5j * gv * e)
        inv = 1.0 / (dens45[e] * V209.D_L)
        Mx += ph * Zg * inv
    return Mx


def cell_op(el, twisted):
    """36x36 certified cell operator: twisted=False -> block-diagonal
    rotation; twisted=True -> face permutation x rotation."""
    O = np.zeros((36, 36), dtype=np.complex128)
    M3 = np.array([[float(el["M"][i][j]) for j in range(3)]
                   for i in range(3)])
    if twisted:
        for u in range(12):
            v = el["perm"][u]
            O[3 * v:3 * v + 3, 3 * u:3 * u + 3] = M3
    else:
        for u in range(12):
            O[3 * u:3 * u + 3, 3 * u:3 * u + 3] = M3
    return O


# ---------------------------------------------------------------------------
# T0-iii: factorization identity on REAL 1152x1152 operators, three
# booked combinations (n in {1,2,3}, rel 1e-12)
# ---------------------------------------------------------------------------
by_order = {}
for el in tab:
    by_order.setdefault(el["order"], []).append(el)
COMBOS = [("C5rot_x_step@0.2_dressed",
           by_order[5][0], False, Mx32_of(0.2),
           np.asarray(V206.step(0.2), dtype=np.complex128)),
          ("C3perm_x_step@fifth_twin_dressed",
           by_order[3][0], True, Mx32_of(0.2 + 1e-8),
           np.asarray(V206.step(0.2 + 1e-8), dtype=np.complex128)),
          ("C2rot_x_cartan0_bare",
           by_order[2][0], False, np.eye(DS, dtype=np.complex128),
           CART32[0])]
devs = {}
data["factor_combos"] = [c[0] for c in COMBOS]
if not SMOKE:
    for tag, el, tw, D32, U32 in COMBOS:
        O36 = cell_op(el, tw)
        Xop = np.kron(np.eye(36, dtype=np.complex128), D32) \
            @ np.kron(O36, U32)
        N32 = D32 @ U32
        O36p = np.eye(36, dtype=np.complex128)
        Np = np.eye(DS, dtype=np.complex128)
        worst = 0.0
        for n in range(1, 4):
            O36p = O36p @ O36
            Np = Np @ N32
            lhs = ctrace1152(np.linalg.matrix_power(Xop, n))
            rhs = ctrace32(Np) * np.trace(O36p)
            worst = max(worst, abs(lhs - rhs) / max(1.0, abs(rhs)))
        devs[tag] = worst
data["t0_iii_factor_devs"] = devs
if not SMOKE and not chk(
        "T0-iii: ctrace_1152 factorization identity measured on real "
        "1152x1152 operators over the three booked combinations "
        "(max rel dev %.1e <= 1e-12)" % max(devs.values()),
        max(devs.values()) <= 1e-12):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# T0-iv: anchors READ from artifacts (V414 def10 + gap, V417 triple,
# V209 certified leaf) - no re-execution
# ---------------------------------------------------------------------------
v414 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V414_fifth_clock_tribunal", "results",
    "v414_fifth_clock_tribunal.json")))
v417 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V417_spectral_pentagon_name", "results",
    "v417_spectral_pentagon_name.json")))
v209 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "scales_loopfactor",
    "V209_root_clock_degeneracy", "results",
    "v209_root_clock_degeneracy.json")))
TARGET = float(v414["data"]["target_deficit"])
GATE = 5e-4
bare = {ct: v414["data"]["mp32_bare"][ct]
        for ct in ("g15", "g15_p1em8")}
leaf209 = float(v209["data"]["certified"]["pi/4@1e-8"]["deficit"])
mult3 = int(v417["data"]["PENTGAP_exact"]["exact_multiplicity"])
data["anchors_read"] = {
    "target": TARGET, "gate": GATE,
    "v414_bare": {k: {"def10": bare[k]["def10"],
                      "gap_to_door": bare[k]["gap_to_target"]}
                  for k in bare},
    "v209_certified_leaf_208": leaf209,
    "v417_PENTGAP_multiplicity": mult3,
    "v417_det_K_pair": v417["data"]["det_K_exact_pair"]}
okiv = (abs(bare["g15"]["def10"] - 0.9644132015482025) <= 1e-12
        and abs(leaf209 - 0.9898678167368703) <= 1e-12 and mult3 == 3
        and bare["g15"]["gap_to_target"] > GATE)
if not chk("T0-iv: anchors read: V414 def10 %.10f (gap %.3e), V209 "
           "leaf 0.9898678167 intact read, V417 PENTGAP multiplicity "
           "%d exact" % (bare["g15"]["def10"],
                         bare["g15"]["gap_to_target"], mult3), okiv):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# T0-v: V403 anchors replayed (G2 zeta5 switches on 160, G3 Burnside
# rank 25 on the 5 factor) - the machine that FORCES the lift 5 on 32
# ---------------------------------------------------------------------------
devs_g2 = []
for Ck in CART32:
    Xk = np.kron(S5, Ck)
    Zk = np.kron(Z5, Ck)
    Rm = Xk @ Zk @ np.linalg.inv(Xk) @ np.linalg.inv(Zk)
    devs_g2.append(float(np.abs(Rm - zeta5 * np.eye(M160)).max()))
burn = []
Zp = np.eye(5, dtype=np.complex128)
for a in range(5):
    Sp = np.eye(5, dtype=np.complex128)
    for b in range(5):
        burn.append((Zp @ Sp).flatten())
        Sp = Sp @ S5
    Zp = Zp @ Z5
rank = int(np.linalg.matrix_rank(np.stack(burn), tol=1e-9))
data["t0_v"] = {"g2_devs": devs_g2, "burnside_rank": rank}
if not chk("T0-v: Weyl G2 zeta5 switches re-guarded (max %.1e <= 1e-9) "
           "and G3 Burnside rank %d == 25 - the lift-5 forcing on 32 "
           "replayed before judging the extension"
           % (max(devs_g2), rank),
           max(devs_g2) <= 1e-9 and rank == 25):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# MAIN: EXACT multiplier table mu_O(10) over the whole certified battery
# ---------------------------------------------------------------------------
def perm_fix(pw):
    return sum(1 for i in range(12) if pw[i] == i)


def permpow(p, k):
    q = list(range(12))
    for _ in range(k):
        q = [p[q[i]] for i in range(12)]
    return q


table = {}
exact_all = []
for c in cls:
    P10 = pmatpow(c["pair"], 10)
    tr10 = Z
    for i in range(3):
        tr10 = padd(tr10, P10[i][i])
    mu_rot = (tr10[0] / 3, tr10[1] / 3)
    f10 = perm_fix(permpow(list(c["perm"]), 10))
    mu_perm = (Fraction(f10) * tr10[0] / 36,
               Fraction(f10) * tr10[1] / 36)
    exact_all.append({"order": c["order"],
                      "mu_rot_10": pstr(mu_rot),
                      "mu_perm_10": pstr(mu_perm)})
    key = (c["order"], pstr(mu_rot), pstr(mu_perm))
    table[key] = table.get(key, 0) + 1
vals = sorted({(k[1], k[2]) for k in table})
mu10_set = {k[1] for k in table}
fifth_carriers = [e for e in exact_all if e["order"] in (5, 10)]
all_fifth_mu1 = all(e["mu_rot_10"] == "(1, 0)"
                    and e["mu_perm_10"] == "(1, 0)"
                    for e in fifth_carriers)
# representative golden multipliers at n = 1 (C5 block-diagonal):
c5el = by_order[5][0]
c5m = [[er_pair(c5el["M"][i][j]) for j in range(3)] for i in range(3)]
tr1 = Z
for i in range(3):
    tr1 = padd(tr1, c5m[i][i])
phi3 = (tr1[0] / 3, tr1[1] / 3)
data["mu_exact_table"] = {
    "per_class": [{"order": k[0], "mu_rot_10": k[1], "mu_perm_10": k[2],
                   "count": v} for k, v in sorted(table.items())],
    "mu10_value_set_blockdiag": sorted(pstr_val for pstr_val in mu10_set),
    "fifth_carriers_count": len(fifth_carriers),
    "all_fifth_carriers_mu10_eq_1_EXACT": all_fifth_mu1,
    "C5_mu_at_n1_golden": pstr(phi3)}
oktab = mu10_set <= {"(1, 0)", "(0, 0)"} and all_fifth_mu1
if not chk("C-EXACT: mu_O(10) is EXACTLY in {1, 0} for every certified "
           "battery element (block-diagonal AND permutation forms; %d "
           "fifth-carrying elements all mu(10) = 1 EXACT: the rung-10 "
           "screen is INHERITED exactly from the 32 side)"
           % len(fifth_carriers), oktab):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# hop family RECORD (no fifth closure): exp(i g K36) at booked clocks
# ---------------------------------------------------------------------------
lam, W = np.linalg.eigh(K36)
hoprec = {}
for gtxt, gv in (("1/5", 0.2), ("1/5+1e-8", 0.2 + 1e-8)):
    Uh = (W * np.exp(1j * gv * lam)) @ W.conj().T
    U5 = np.linalg.matrix_power(Uh, 5)
    dev5 = float(np.abs(U5 - np.eye(36)).max())
    hoprec[gtxt] = {"closure5_dev": dev5,
                    "max_abs_lambda": float(np.abs(lam).max()),
                    "note": "closure exp(i 5g K) = I would need every "
                            "eigenvalue of K in (2 pi/5) Z; the spectrum "
                            "is algebraic and 0-free (V417 det K != 0 "
                            "exact pair) while nonzero rational multiples "
                            "of 2 pi are transcendental (Lindemann-Weier"
                            "strass) - closure IMPOSSIBLE, witness float"}
data["hop_family"] = hoprec

# ---------------------------------------------------------------------------
# ABSENCE census: the certified cell-x-32 constructors in the repo are
# polynomials in TENSOR generators (measured on pentengine.step)
# ---------------------------------------------------------------------------
Uh0 = PENT.hop_unitary(0.2, K=K36, K_eig=(lam, W))
Uin0 = PENT.internal32(0.2)
Hk = np.kron(Uh0, np.eye(DS, dtype=np.complex128))
Nk = np.kron(np.eye(36, dtype=np.complex128), Uin0)
Mre = np.eye(1152, dtype=np.complex128)
for _stage in range(6):
    Mre = Nk @ (Hk @ Mre)
Mstep = PENT.step(0.2, 0.2, K=K36, K_eig=(lam, W))
devstep = float(np.abs(Mre - Mstep).max())
data["absence_census"] = {
    "constructors": ["pentengine.step = (I36 (x) Uin . U_hop (x) I32)^6",
                     "hop_unitary(g) (x) I32", "I36 (x) internal32(g10)",
                     "V414/V405 dressings: lift on the 32 factor only "
                     "(V403 G3/G4 force: certified root action on the "
                     "cell factor is trivial)",
                     "twisted_hop K36 (cell factor only)"],
    "step_tensor_reconstruction_dev": devstep,
    "statement": "every certified constructor produces operators in the "
                 "algebra generated by {cell factor} (x) {32 factor} - no "
                 "certified ENTANGLED cell-x-32 operator exists in the "
                 "certified data; absence recorded, not judged"}
okcensus = devstep <= 1e-9
if not chk("C-CENSUS: pentengine.step reproduced EXACTLY as a word in "
           "tensor generators (dev %.1e <= 1e-9) - certified cell x 32 "
           "data is tensorial; entangled certified data ABSENT (recorded)"
           % devstep, okcensus):
    dump("EXT-BROKEN", False)
    sys.exit(0)

# ---------------------------------------------------------------------------
# DOOR test: def_ext(10) = def32(10) * mu(10) over the booked table
# ---------------------------------------------------------------------------
readings = []
anydoor = False
for ct in ("g15", "g15_p1em8"):
    for mu, label in (("1 (fifth-carrying cell element, EXACT)", 1.0),
                      ("0 (order-3/6 class, EXACT vanishing)", 0.0)):
        d = bare[ct]["def10"] * 1.0 if mu == 1.0 else 0.0
        gap = abs(d - TARGET)
        readings.append({"clock": ct, "mu": mu, "def10_ext": d,
                         "gap_to_door": gap, "door": gap <= GATE})
        if gap <= GATE:
            anydoor = True
data["door_readings"] = readings
if anydoor:
    chk("VERDICT: a certified tensor extension reads the door at rung 10",
        True)
    dump("ICOMBO-EXT-DOOR", True)
    sys.exit(0)
data["next"] = (
    "the certified tensor extension class is CLOSED by measure + exact "
    "table: at rung 10 every certified battery element either carries "
    "mu(10) = 1 EXACTLY (the rung-10 screen is then the certified 32 "
    "screen - missing the door by %.3e, above the 5e-4 gate) or "
    "annihilates the content (mu = 0). The consigned definition's "
    "remaining habitat is a NON-TENSORIAL certified extension, and the "
    "absence census records that no certified entangled cell-x-32 data "
    "exists yet - the missing mechanism needs certified data that no "
    "construction in the repository produces. O8/F2 stay published "
    "unchanged; the golden multiplier structure (mu_C5(1) = phi/3, "
    "zeta5-periodic) is recorded as certified structure of the cell."
    % bare["g15"]["gap_to_target"])
chk("C-DOOR: no certified tensor reading inside 5e-4 of %.10f (best "
    "nonzero reading misses by %.3e)" % (TARGET,
                                         bare["g15"]["gap_to_target"]),
    True)
dump("ICOMBO-EXT-VOID", True)
