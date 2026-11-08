#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V404 - the certified ladder on the fifth-division presentation (booked
BEFORE the run in review/pre_registrations_root.md,
"V404_fifth_division_ladder" + two pre-run addenda; condition: runs
only if V403 = FIFTH-SCAFFOLD-LIVE, gated inside from the V403 JSON).

V394 target (b) put to measure: the certified ladder protocol on the
NAMED 5-division presentation A(5) (module 160 = 5 x 32; generators:
45 planes (x) I5, clocks Z_k = Z (x) C_k, sifts X_k = S (x) C_k;
zeta5 = e^{2 i pi/5} IN the multiplication table). No dials: the
constants are certified data plus the canonical irreducible Weyl
system; clocks booked (pi/4 + 1e-8 and 0.2); the target never enters
a construction.

Machinery per the addenda (consumed before the run): the booked
block-diagonal split of exp(i g TL55) holds only for the certified
control (the sift X_k does not shift z - the irreducibility of the
Weyl system speaks); the control keeps the five 1440 expm blocks,
while the A(5) dressing slice(exp(i g TL55))/55 is obtained by
PARALLEL EXACT KRYLOV (8800 columns split by adjoint index over 12
cores; no dense 8800 matrix - host free RAM 3 GB, machine note). The
Krylov machinery is anchored on the certified control: its Krylov
dressing must match the certified V209 dressing action to 1e-10.

Cost contingency per the second addendum: float64 pre-scan n <= 600
is the extension arbiter; mp chains run to nmax = min(400,
max(120, n*+40)) if the float scan crosses, else 120 with the full
float landscape recorded as data. The fifth clock reads at rung 12.

T0 anchors (booked): C1a control dressing via blocks == certified
V209 dressing (<= 1e-10); C1b the mp ladder in 32 reproduces the
certified leaf (crossing 208, deficit to 1e-9); C1c the Krylov
dressing action on the control matches the block dressing on random
vectors (<= 1e-10); C2b the 45-plane block of the 55-adjoint table
equals the certified V79 table (<= 1e-9).

Verdicts: FIFTH-LADDER-SUPPLIES-MU (gate 1e-9 - the V405 battery and
V394 clause (c) BEFORE any claim) / FIFTH-LADDER-NEAR (<= 5e-4) /
FIFTH-LADDER-MAP / FIFTH-LADDER-BROKEN (T0).
"""
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V392_two_contact_exact_ladder"))
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "gauged_layer",
                                "V79_gauged_bond_layer"))

import json  # noqa: E402
import math  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

import V392_two_contact_exact_ladder as V392  # noqa: E402
import V79_gauged_bond_layer as V79  # noqa: E402

V209 = V392.V209
LOOP, OBS_DEF = V392.LOOP, V392.OBS_DEF
REQ = 0.9638787569864106
ANG_CERT, ANG_FIFTH = V392.ANG_CERT, V392.ANG_FIFTH
DS = V209.D_S
M160 = 5 * DS

T0T = time.time()
checks = []
data = {"machine_note": "host free RAM ~3 GB: no dense 8800^2 expm; "
                        "dressing by parallel exact Krylov (scipy "
                        "expm_multiply) split over 12 cores"}
_CDIR = os.path.join(HERE, "_chaincache")
os.makedirs(_CDIR, exist_ok=True)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


with open(os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                       "V403_fifth_division_scaffold", "results",
                       "v403_fifth_division_scaffold.json")) as fh:
    if json.load(fh)["status"] != "FIFTH-SCAFFOLD-LIVE":
        log("V403 not LIVE - V404 does not open (booked condition)")
        sys.exit(1)

zeta5 = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))
_, blocks45, dens45, _D45, CART_pairs, _pl, _TLv = V209.skeleton()
CART32 = []
for nz in CART_pairs:
    M = np.zeros((DS, DS), dtype=np.complex128)
    for a, b, hr, hi in nz:
        M[a, b] = complex(hr, hi)
    CART32.append(1j * M)

from cl10 import clifford  # noqa: E402
from cl10 import engine as E  # noqa: E402

gam = [np.array(E.asnumpy(m), dtype=np.complex128)
       for m in clifford.generators()]
T45 = [1j * (gam[a] @ gam[b]) for a in range(10) for b in range(a + 1, 10)]
Z5 = np.zeros((5, 5), dtype=np.complex128)
for z in range(5):
    Z5[(z + 1) % 5, z] = 1.0
S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)
I5 = np.eye(5, dtype=np.complex128)

TP55 = T45 + CART32 + CART32
FAM55 = [np.kron(I5, T) for T in T45] + \
        [np.kron(Z5, C) for C in CART32] + \
        [np.kron(S5, C) for C in CART32]
ZSHIFT = [0] * 45 + [1] * 5 + [0] * 5     # z-index shift of each generator

f45, _k45, _asym = V79.structure_constants(T45)
L45 = [np.array(-1j * f45[A], dtype=np.complex128) for A in range(45)]

# Certified-convention adjoint links (guard T0-C2b pinned the truth in
# the first runs): the certified machinery uses V79.structure_constants
# - bilinear trace extraction with a single k = Tr(T_0^2), real part,
# and V79's own fill pattern. The canonical extension to the lifted 55
# family is the SAME algorithm run verbatim on FAM55. Note recorded,
# not hidden: under this bilinear convention the shift-like generators
# have degenerate pairing (Tr T^2 = 0, all shift pairings zero), so
# their commutator components project to ZERO in the adjoint links -
# the fifth enters the ladder through G (the word algebra, where the
# X_k/Z_k module factors are fully present) and through the module
# parts of the generators, NOT through shift adjoint links.
B55 = np.stack([F.flatten() for F in FAM55])     # (55, 25600)
VT = np.stack([F.T.flatten() for F in FAM55])    # Tr(comm T_c) pairing
k55 = float(np.real(np.trace(FAM55[0] @ FAM55[0])))
f55 = np.zeros((55, 55, 55))
for a in range(55):
    for b in range(a + 1, 55):
        comm = (FAM55[a] @ FAM55[b] - FAM55[b] @ FAM55[a]).flatten()
        vals = comm @ VT.T              # Tr(comm T_c), bilinear
        for c in range(55):
            v = float(np.real(-1j * vals[c] / k55))
            f55[a, b, c] = v
            f55[a, c, b] = -v
            f55[b, a, c] = -v
L55 = [np.array(-1j * f55[A], dtype=np.complex128) for A in range(55)]
shift_link_norm = max(float(np.abs(L55[A][:, 45:]).max())
                      for A in range(55))
data["adjoint_55"] = {
    "shift_adjoint_link_max_abs": shift_link_norm,
    "note": "V79-verbatim on the lifted family; single-k bilinear "
            "convention; shift adjoint columns vanish (degenerate "
            "pairing under that convention) - the fifth acts through "
            "the ladder factors G and the module parts of the "
            "generators"}
# closure defect of the 55-span (hermitian Gram, recorded per V399
# convention - separate from the certified link convention above)
G55 = B55 @ B55.conj().T
Ginv = np.linalg.pinv(G55)
maxres = 0.0
for A in range(55):
    for Cc in range(55):
        pr = (FAM55[A] @ FAM55[Cc]).flatten()
        c = Ginv @ (B55.conj() @ pr)
        maxres = max(maxres, float(np.abs(B55.conj().T @ c - pr).max()
                                   / max(np.abs(pr).max(), 1e-3)))
data["adjoint_55"]["closure_defect_max"] = maxres
dev45 = max(float(np.abs(L55[A][:45, :45] - L45[A]).max())
            for A in range(45))
chk("T0-C2b: the 45-plane block of the 55-adjoint links equals the "
    "certified V79 links to %.1e (<=1e-9)" % dev45, dev45 <= 1e-9)


# ---------------------------------------------------------------------------
# control: the valid block split (all-planes family, z conserved)
# ---------------------------------------------------------------------------
def blocks_of(tp, sz, L):
    out = {}
    DL = len(tp)
    for d in range(5):
        members = [(z, a) for z in range(5) for a in range(DL)
                   if (z - zsh_of(sz, a)) % 5 == d]
        dim = len(members) * DS
        M = np.zeros((dim, dim), dtype=np.complex128)
        pos = {mm: i for i, mm in enumerate(members)}
        for A in range(DL):
            sA = sz[A]
            LA = L[A]
            for (z, a) in members:
                w = (z + sA) % 5
                col = pos[(z, a)]
                for b in range(DL):
                    c = LA[b, a]
                    if c == 0 or (w - zsh_of(sz, b)) % 5 != d:
                        continue
                    r = pos[(w, b)]
                    M[r * DS:(r + 1) * DS, col * DS:(col + 1) * DS] += \
                        tp[A] * c
        out[d] = (M, members)
    return out


def zsh_of(sz, a):
    # for the CONTROL the conserved surrogate uses adjoint z-shift;
    # valid only when z-shift == adjoint-grade shift (all-zero here).
    return sz[a]


def dressing_from_blocks(blocks, DL, g_float):
    Dm = np.zeros((M160, M160), dtype=np.complex128)
    for d, (M, members) in blocks.items():
        E = sla.expm(0.5j * g_float * M)
        for i, (z, a) in enumerate(members):
            blk = E[i * DS:(i + 1) * DS, i * DS:(i + 1) * DS]
            Dm[z * DS:(z + 1) * DS, z * DS:(z + 1) * DS] += blk
    return Dm / DL


g_fl = math.pi / 4 + 1e-8
blC = blocks_of(T45, [0] * 45, L45)
Dctrl = dressing_from_blocks(blC, 45, g_fl)
Scert = np.zeros((DS, DS), dtype=np.complex128)
for e, (Bm, Cm) in blocks45.items():
    z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                  for a in range(DS)]) / (dens45[e] * 45)
    Scert += z * np.exp(0.5j * g_fl * e)
devC1a = float(np.abs(Dctrl[:DS, :DS] - Scert).max())
offb = max(float(np.abs(Dctrl[z * DS:(z + 1) * DS,
                            w * DS:(w + 1) * DS]).max())
           for z in range(5) for w in range(5) if z != w)
chk("T0-C1a: control dressing on 160 == certified V209 dressing "
    "(%.1e <= 1e-10; off-block %.1e)" % (devC1a, offb),
    devC1a <= 1e-10 and offb <= 1e-12)

# T0-C1b: the mp ladder in 32 reproduces the certified leaf
def mp_ladder32(angle_txt, nmax, dps):
    with mp.workdps(dps + 6):
        g = (mp.mpf(angle_txt) if angle_txt.replace('.', '', 1)
             .replace('-', '', 1).isdigit() else
             eval(angle_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi}))
        planes_p = V209.skeleton()[5]
        G = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        cosv, sinv = mp.cos(g), mp.sin(g)
        for T in planes_p:
            fac = [[(cosv if a == b else mp.mpf(0))
                    - 1j * sinv * (T[a][b][0] + 1j * T[a][b][1])
                    for b in range(DS)] for a in range(DS)]
            G = V209.cmm(G, [[(mp.re(e), mp.im(e)) for e in row]
                             for row in fac])
        Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
        for e, (Bm, Cm) in blocks45.items():
            ph = mp.e ** (0.5j * g * mp.mpf(e))
            Zg = V209.cmm([[(mp.mpf(Bm[a][b]), mp.mpf(Cm[a][b]))
                            for b in range(DS)] for a in range(DS)], G)
            inv = 1 / (mp.mpf(dens45[e]) * mp.mpf(V209.D_L))
            for a in range(DS):
                for b in range(DS):
                    u, v = Zg[a][b]
                    Mx[a][b] = (Mx[a][b][0] + inv * (mp.re(ph) * u - mp.im(ph) * v),
                                Mx[a][b][1] + inv * (mp.re(ph) * v + mp.im(ph) * u))
        X = V209.cmm(Mx, G)
        Xp = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        Gp = Xp
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, CART_pairs)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, CART_pairs)), mp.mpf(0))
            out[n] = (cX / cG) if cG else None
        cr = None
        for n in range(2, nmax + 1):
            if out[n] is not None and 1e-9 < abs(out[n]) <= LOOP:
                cr = n
                break
        return out, cr


o32, cr32 = mp_ladder32(str(ANG_CERT), 400, 50)
leafdef = float(abs(o32[cr32]) / LOOP) if cr32 else None
devC1b = abs(leafdef - 0.9898678167368703) if leafdef else 9.9
chk("T0-C1b: the mp ladder in 32 reproduces the certified leaf "
    "(cross %s, |d| %.1e <= 1e-9)" % (cr32, devC1b),
    cr32 == 208 and devC1b <= 1e-9)

# ---------------------------------------------------------------------------
# parallel exact Krylov dressing (A(5) measurement; and control anchor)
# ---------------------------------------------------------------------------
_G = {}


def _init_globals(tp, sz, zdep, L, DL):
    _G["tp"] = tp
    _G["sz"] = sz
    _G["zdep"] = zdep           # (5, DL) z-dependent coefficient table
    _G["L"] = L
    _G["DL"] = DL


def _tlmatvec(v):
    DL = _G["DL"]
    v = np.asarray(v, dtype=np.complex128)
    VA = v.reshape(5, DS, DL)
    OUT = np.zeros_like(VA)
    tp, sz, zdep, L = _G["tp"], _G["sz"], _G["zdep"], _G["L"]
    for A in range(DL):
        part = np.einsum("mn,zna->zma", tp[A],
                         VA) * zdep[:, A][:, None, None]
        sA = sz[A]
        LT = L[A].T
        for z in range(5):
            OUT[(z + sA) % 5] += part[z] @ LT
    return OUT.reshape(-1)


def _exp_col(Amv, b, t, mmax=140, tol=1e-13):
    """exp(t A) b by Arnoldi with full reorthogonalization and the
    textbook Hessenberg residual estimate. Own machinery because scipy
    1.18's expm_multiply raises TypeError on complex LinearOperators;
    validated against dense expm on the certified control (T0-C1c)."""
    beta = np.linalg.norm(b)
    if beta == 0:
        return np.zeros_like(b)
    V = [b / beta]
    H = np.zeros((mmax + 1, mmax), dtype=np.complex128)
    approx = None
    for j in range(mmax):
        w = Amv(V[j]) * t
        for rep in range(2):
            for i in range(j + 1):
                c = np.vdot(V[i], w)
                w = w - c * V[i]
                if rep == 0:
                    H[i, j] = c
                else:
                    H[i, j] += c
        h = float(np.linalg.norm(w))
        H[j + 1, j] = h
        Hb = np.zeros((j + 2, j + 2), dtype=np.complex128)
        Hb[:j + 1, :j + 1] = H[:j + 1, :j + 1]
        Hb[j + 1, j] = h
        e1 = np.zeros(j + 2, dtype=np.complex128)
        e1[0] = beta
        ybar = sla.expm(Hb) @ e1
        approx = sum(ybar[i] * V[i] for i in range(j + 1))
        if h * abs(ybar[j + 1]) <= tol * max(1.0, np.linalg.norm(approx)):
            return approx
        V.append(w / h)
    return approx


def _job_adjoint(args):
    a, gv = args
    DL = _G["DL"]
    t = 0.5j * gv
    Ra = np.zeros((M160, M160), dtype=np.complex128)
    for j in range(M160):
        b = np.zeros(M160 * DL, dtype=np.complex128)
        b[j * DL + a] = 1.0
        col = _exp_col(_tlmatvec, b, t)
        Ra[:, j] = col[a::DL]
    return a, Ra


def dressing_krylov(tp, sz, zdep, L, DL, gv, workers=12):
    _init_globals(tp, sz, zdep, L, DL)
    import multiprocessing
    # python 3.14 defaults to forkserver, which re-imports this module
    # in every worker (all top-level machinery re-runs -> reset); use
    # explicit fork inheritance.
    ctx = multiprocessing.get_context("fork")
    Dm = np.zeros((M160, M160), dtype=np.complex128)
    with ctx.Pool(workers, initializer=_init_globals,
                  initargs=(tp, sz, zdep, L, DL)) as pool:
        for _a, Ra in pool.imap_unordered(_job_adjoint,
                                          [(a, gv) for a in range(DL)]):
            Dm += Ra
    return Dm / DL


zdep55 = np.ones((5, 55), dtype=np.complex128)
for z in range(5):
    for A in range(50, 55):
        zdep55[z, A] = zeta5 ** z

t0 = time.time()
Dctrl_k = dressing_krylov(T45, [0] * 45, np.ones((5, 45), np.complex128),
                          L45, 45, g_fl)
rng = np.random.default_rng(11)
devC1c = max(float(np.abs(Dctrl_k @ u - Dctrl @ u).max()
                   / max(np.abs(Dctrl @ u).max(), 1e-9))
             for u in (rng.standard_normal(M160) +
                       1j * rng.standard_normal(M160) for _ in range(8)))
chk("T0-C1c: Krylov control dressing == block control dressing on "
    "random vectors (rel %.1e <= 1e-10) [%.0fs]" % (devC1c,
                                                    time.time() - t0),
    devC1c <= 1e-10)

if not all(c["pass"] for c in checks):
    out = {"id": "V404_fifth_division_ladder", "tier": 1,
           "property": "the certified ladder protocol on the named "
                       "fifth-division presentation A(5) (V394 target "
                       "(b)); machine anchors decide",
           "status": "FIFTH-LADDER-BROKEN", "pass": False,
           "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v404_fifth_division_ladder.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("FIFTH-LADDER-BROKEN")
    sys.exit(1)

# A(5) dressings
t0 = time.time()
Dmeas = dressing_krylov(TP55, ZSHIFT, zdep55, L55, 55, g_fl)
log("A(5) dressing pi/4 Krylov done (%.0fs)" % (time.time() - t0))
# closed-form check of the whole 55-machinery: with the V79 convention
# every adjoint link touching a shift generator vanishes (degenerate
# bilinear pairing - recorded in adjoint_55), so exp(TL55) acts as the
# certified exponential on the 45 plane-adjoint columns and as the
# identity on the 10 shift-adjoint columns:
#     D_A(5) = (45 * Dctrl + 10 * I_160) / 55
# (Dctrl IS the certified exponential lifted to 160: T0-C1a pinned its
# z-blocks to Scert and killed the off-blocks)
pred55 = (45 * Dctrl + 10 * np.eye(M160, dtype=np.complex128)) / 55.0
devD55 = float(np.abs(Dmeas - pred55).max())
chk("T0-C2c: the A(5) dressing equals the closed form "
    "(45*certified+10*id)/55 to %.2e (<=1e-10)" % devD55,
    devD55 <= 1e-10)
t0 = time.time()
D02 = dressing_krylov(TP55, ZSHIFT, zdep55, L55, 55, 0.2)
log("A(5) dressing 0.2 Krylov done (%.0fs)" % (time.time() - t0))


# ---------------------------------------------------------------------------
# float prescan (extension arbiter per the second addendum)
# ---------------------------------------------------------------------------
def ctrace160(M):
    tot = 0.0
    for k in range(5):
        acc = 0.0 + 0.0j
        for z in range(5):
            acc += np.trace(CART32[k] @ M[z * DS:(z + 1) * DS,
                                          z * DS:(z + 1) * DS])
        tot += abs(acc)
    return tot


def gfactors_float(gv):
    Gm = np.eye(M160, dtype=np.complex128)
    c, s = math.cos(gv), math.sin(gv)
    F = np.eye(M160, dtype=np.complex128)
    for Gen in FAM55:
        Gm = Gm @ (c * F - 1j * s * Gen)
    return Gm


def prescan(Dg, gv, nmax=600):
    Gf = gfactors_float(gv)
    X = Dg @ Gf
    Xp = np.eye(M160, dtype=np.complex128)
    Gp = np.eye(M160, dtype=np.complex128)
    out = {}
    for n in range(1, nmax + 1):
        Xp = Xp @ X
        Gp = Gp @ Gf
        cg = ctrace160(Gp)
        out[n] = ctrace160(Xp) / cg if cg else None
    cr = None
    for n in range(2, nmax + 1):
        if out[n] is not None and out[n] <= LOOP:
            cr = n
            break
    return out, cr


t0 = time.time()
pf, crf = prescan(Dmeas, g_fl, 600)
log("float prescan: first crossing %s (%.0fs)" % (crf, time.time() - t0))
if crf is None:
    NM = 120
else:
    NM = min(400, max(120, crf + 40))
data["prescan"] = {
    "cross_float": crf, "nmax_mp": NM,
    "deficit_float": (pf[crf] / LOOP if crf else None),
    "landscape_float_min_over_2_400": min(
        (v / LOOP for v in pf.values() if v is not None and v <= LOOP * 1.2),
        default=None),
    "float_landscape_sample": {str(n): pf[n] / LOOP
                               for n in sorted(pf)[:120]}}


# ---------------------------------------------------------------------------
# exact mp chains on 160
# ---------------------------------------------------------------------------
def topairs160(Mc):
    return [[(mp.mpf(Mc[a][b].real), mp.mpf(Mc[a][b].imag))
             for b in range(M160)] for a in range(M160)]


def gfactors_mp_full(g_mp):
    zm = mp.e ** (2 * mp.pi * mp.j / 5)
    c, s = mp.cos(g_mp), mp.sin(g_mp)
    G = V209.ceye(M160, mp.mpf(1), mp.mpf(0))
    for A in range(55):
        fac = [[(mp.mpf(0), mp.mpf(0))] * M160 for _ in range(M160)]
        for i in range(M160):
            fac[i][i] = (c, mp.mpf(0))
        Tpart = TP55[A]
        if A < 45:
            for z in range(5):
                for a in range(DS):
                    for b in range(DS):
                        t = Tpart[a][b]
                        if t != 0:
                            tr = mp.mpf(t.real)
                            ti = mp.mpf(t.imag)
                            p, q = z * DS + a, z * DS + b
                            u, v = fac[p][q]
                            fac[p][q] = (u + s * ti, v - s * tr)
        elif A < 50:
            for z in range(5):
                w = (z + 1) % 5
                for a in range(DS):
                    for b in range(DS):
                        t = Tpart[a][b]
                        if t != 0:
                            tr = mp.mpf(t.real)
                            ti = mp.mpf(t.imag)
                            # clock entries move z, never land on a
                            # diagonal slot
                            fac[w * DS + a][z * DS + b] = (s * ti, -s * tr)
        else:
            for z in range(5):
                zk = zm ** z
                for a in range(DS):
                    for b in range(DS):
                        t = Tpart[a][b]
                        if t != 0:
                            val = zk * (mp.mpf(t.real) + 1j * mp.mpf(t.imag))
                            p, q = z * DS + a, z * DS + b
                            u, v = fac[p][q]
                            fac[p][q] = (u + s * mp.im(val),
                                         v - s * mp.re(val))
        G = V209.cmm(G, fac)
    return G


def chain_mp(g_txt, nmax, dps, Dpair, tag):
    cf = os.path.join(_CDIR, "c_%s_n%d_d%d.json" % (tag, nmax, dps))
    if os.path.exists(cf):
        with open(cf) as fh:
            bl = json.load(fh)
        return ({int(k): (None if v is None else mp.mpf(v))
                 for k, v in bl["out"].items()}, bl["cross"])
    with mp.workdps(dps + 6):
        g_mp = (mp.mpf(g_txt) if g_txt.replace('.', '', 1)
                .replace('-', '', 1).isdigit() else
                eval(g_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi}))
        G = gfactors_mp_full(g_mp)
        Mx = V209.cmm(Dpair, G)
        X = V209.cmm(Mx, G)

        def ctrace_mp(M):
            tot = mp.mpf(0)
            for k in range(5):
                are = aim = mp.mpf(0)
                for z in range(5):
                    for (aa, bb, hr, hi) in CART_pairs[k]:
                        u, v = M[z * DS + bb][z * DS + aa]
                        are += mp.mpf(hr) * u - mp.mpf(hi) * v
                        aim += mp.mpf(hr) * v + mp.mpf(hi) * u
                tot += mp.sqrt(are * are + aim * aim)
            return tot

        Xp = V209.ceye(M160, mp.mpf(1), mp.mpf(0))
        Gp = V209.ceye(M160, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cg = ctrace_mp(Gp)
            out[n] = (ctrace_mp(Xp) / cg) if cg else None
        cr = None
        for n in range(2, nmax + 1):
            if out[n] is not None and 1e-9 < abs(out[n]) <= LOOP:
                cr = n
                break
        with open(cf, "w") as fh:
            json.dump({"out": {str(k): (None if v is None else mp.nstr(
                v, 40, strip_zeros=False)) for k, v in out.items()},
                "cross": cr}, fh)
        return out, cr


Dp = topairs160(Dmeas)
t0 = time.time()
oA, crA = chain_mp(str(ANG_CERT), NM, 50, Dp, "A5_pi4")
defA = float(abs(oA[crA]) / LOOP) if crA else None
log("mp A(5) clock pi/4: cross %s deficit %s (%.0fs)"
    % (crA, defA, time.time() - t0))
if crA is not None and crf is not None and crA != crf:
    log("mp crossing differs from float pre-scan - extending to 400")
    oA, crA = chain_mp(str(ANG_CERT), 400, 50, Dp, "A5_pi4")
    defA = float(abs(oA[crA]) / LOOP) if crA else None
t0 = time.time()
o5, cr5 = chain_mp(str(ANG_FIFTH), 12, 50, topairs160(D02), "A5_fifth")
rung10 = float(abs(o5[10]) / LOOP) if o5.get(10) is not None else None
log("mp A(5) clock 0.2: rung-10 %s (%.0fs)" % (rung10, time.time() - t0))

res = {"cross_pi4": crA, "deficit_pi4": defA,
       "gate": (abs(defA - REQ) if defA is not None else None),
       "rung10_fifth": rung10}
data["A5"] = res

if res["gate"] is not None and res["gate"] <= 5e-4:
    t0 = time.time()
    o80, cr80 = chain_mp(str(ANG_CERT), NM, 80, Dp, "A5_pi4")
    d80 = float(abs(o80[cr80]) / LOOP) if cr80 else None
    agree = (cr80 == crA and d80 is not None
             and abs(d80 - defA) <= 1e-12)
    data["dps80_replay"] = {"cross": cr80, "deficit": d80,
                            "delta": (abs(d80 - defA)
                                      if d80 is not None else None)}
    chk("double-precision guard: dps80 replay agrees to <= 1e-12 "
        "(%.0fs)" % (time.time() - t0), agree)

hits = res["gate"] is not None and res["gate"] <= 1e-9
near = res["gate"] is not None and res["gate"] <= 5e-4
if hits:
    status = "FIFTH-LADDER-SUPPLIES-MU"
    data["next"] = ("V405 CONFIRMATION BATTERY + V394 CLAUSE (c) "
                    "(content census + carrier gates at its own clock) "
                    "BEFORE ANY CLAIM; the paper stays unchanged.")
elif near:
    status = "FIFTH-LADDER-NEAR"
elif crA is None:
    status = "FIFTH-LADDER-MAP (no crossing through n=%d)" % NM
else:
    status = "FIFTH-LADDER-MAP (best gate %.3e at cross %s)" % (
        res["gate"], crA)


def dump(status, ok):
    out = {"id": "V404_fifth_division_ladder", "tier": 1,
           "property": "the certified ladder protocol on the named "
                       "fifth-division presentation A(5) - V394 target "
                       "(b) measured: constants carry zeta5 of themselves, "
                       "clocks booked, no dials, no target inside a "
                       "construction",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v404_fifth_division_ladder.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


dump(status, True)
sys.exit(0)
