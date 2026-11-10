#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V416 - the certified Weyl PRODUCT as rung operator (booked BEFORE
implementation in review/pre_registrations_root.md,
"V416_weyl_product_rung_operator").

The certified Weyl system {X_k = S5 (x) C_k, Z_k = Z5 (x) C_k} generates
three non-trivial monomial families as rung operators: DIAGONAL (X_k -
judged V414: mod-5 nullity of content), PERMUTATION (Z_k - judged
V415: content vanishes exactly on the closure class n = 0 mod 5), and
the WEIGHTED PRODUCT W_k = X_k Z_k = (S5 Z5) (x) I32 - NEVER JUDGED.
The product of a diagonal cycle and a permutation is a WEIGHTED SHIFT:
(S5 Z5)^5 = c I with |c| = 1 - the closure of the fifth AT PHASE
(the closest form of condition (iv) of the consigned definition; the
phase c is a power of zeta5, readable and consigned).

Question: does the factorized chain with U = W_k (k = 1..5, fixed by
the module, zero dial) at the clocks {1/5, 1/5+1e-8} cross (deficit >
1e-3) and read the O8 door 0.9638787569864106 inside 5e-4? Note the
structural degeneracy the booking names and this run MEASURES: the
32-factor of W_k is the IDENTITY and the certified Cartan generators
are TRACELESS, so ctrace160(W_k^n) - the kron-exact rung denominator -
is ZERO on the only class where it is not already zero by the shift
structure: the Weyl product is either outside the protocol domain
(denominator identically zero, no rung defined) or read through the
mp pairs exactly. Either way the verdict closes the sweep of the
certified Weyl GENERATOR CLASSES (diagonal, permutation, weighted).

Extra consigned anchors (booked): the closure phase of W_k^5 (|c| = 1
at 1e-12, W^5 = c I, arg(c) a multiple of 2 pi/5 at 1e-9) and the
COLLAPSE of the five W_k to bit-identical operators (C_k C_k = I -
recorded, not assumed).

Machinery: VERBATIM copy of the V415 engine (= V414 = V410). THE ONLY
CHANGE: U = np.kron(S5 @ Z5, I32) for k = 1..5. Dressings and bare
mp32 leaves RELOADED from V414's cache (sha256 recorded).

Decisions (booked): WRUNG-DOOR (reads inside 5e-4: PAPIER-A-REVISER
consigned, physical contact battery BEFORE any claim, no paper edit
here) / WRUNG-NEAR (gap in (5e-4, 2e-3]) / WRUNG-VOID (crosses but
misses, or crushed, or no crossing: the sweep of the certified Weyl
generator classes is then COMPLETE and the certified rung-operator
sweep is CLOSED inside the existing presentations; paper unchanged)
/ WRUNG-BROKEN (T0 fails).
"""
import cmath
import hashlib
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np

# threading: the Krylov float64 bits are threading-sensitive (V410
# note); this dossier does NOT anchor on any computed Krylov bit at
# the OLD clock - it RELOADS V410's own cached dressing - so the BLAS
# default threading stands, as booked.
import scipy.linalg as sla  # noqa: E402
import mpmath as mp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")
CACHE = os.path.join(HERE, "_chaincache")
os.makedirs(CACHE, exist_ok=True)

_BACKEND = "numpy"
try:
    if os.environ.get("CL10_FORCE_NUMPY"):
        raise ImportError("numpy fallback forced")
    import cupy as _cp
    _cp.arange(8).sum()
    _GPU_NAME = _cp.cuda.runtime.getDeviceProperties(0)["name"]
    _BACKEND = "cupy (CUDA_VISIBLE_DEVICES=%s)" % os.environ.get(
        "CUDA_VISIBLE_DEVICES", "unset")
except Exception:
    _cp = None
    _GPU_NAME = None

SMOKE = "--smoke" in sys.argv


def _load(name, *parts):
    spec = importlib.util.spec_from_file_location(name, os.path.join(
        ROOT, "archive", "experiments", *parts))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


V206 = _load("v206", "scales_loopfactor", "V206_clock_tension",
             "V206_clock_tension.py")
V209 = _load("v209", "scales_loopfactor", "V209_root_clock_degeneracy",
             "V209_root_clock_degeneracy.py")
V79 = _load("v79", "gauged_layer", "V79_gauged_bond_layer",
            "V79_gauged_bond_layer.py")
V407m = _load("v407", "root_rebuild", "V407_paritymix_step_ladder",
              "V407_paritymix_step_ladder.py")

LOOP = V206.LOOP
DS = 32
M160 = 160
NS = 8
COEF = float(__import__("cl10.config", fromlist=["CFG"]).CFG
             .physics.hierarchy_coefficient_observed)
TARGET_DEF = (COEF / 3.0) ** 0.1
G0 = math.pi / 4
G0E8 = G0 + 1e-8
# the booked new clocks: the rational fifth, exact, and its twin
G5 = 0.2
G5E8 = 0.2 + 1e-8
NEWCLK = (("g15", G5), ("g15_p1em8", G5E8))
DEF10_ANCHOR = 0.9644132015            # V411 leaf (float64, 10 digits)
LEAF208 = 0.9898678167368703           # certified V209 mp leaf
LOG = []
checks = []
data = {"conventions": "identical to V415 (= V414 = V410 engine: A(5) "
        "dressing V79-verbatim bilinear per V404, content ctrace160 "
        "certified, crans (L5 S5 S5) denominator ctrace160(U^n) via the "
        "kron-exact cmp_ctrace_kron with Sn = (S5 Z5)^n, bond factor "
        "|B^2n|_1/|B^n|_1 with q_c = (g,g,g), window (1e-9, LOOP], mp "
        "dps56 on certified float64 pairs 160x160, prescan n <= 600, "
        "nmax = min(400, max(120, n*+40)), crush := min window deficit "
        "<= 1e-3 or vanishing rungs). RUNG OPERATOR CHANGED vs V415: "
        "the certified Weyl PRODUCTS W_k = X_k Z_k = kron(S5 Z5, I32) "
        "(weighted shift, W^5 = c I at consigned phase) replace the "
        "clocks Z_k for k = 1..5; the five W_k collapse to one operator "
        "(T0-iv-ter, measured); clocks, dressings and bare mp32 leaves "
        "RELOADED from V414's own cache (bit-identical); the old-clock "
        "crush anchor reuses V410's cached dressing bits; no angle "
        "added, no rung operator tuned",
        "target_deficit": TARGET_DEF, "coef_runtime": COEF, "loop": LOOP,
        "clocks_new": [c for c, _ in NEWCLK], "backend": _BACKEND,
        "gpu": _GPU_NAME, "smoke": SMOKE}


def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)
    LOG.append(line)


def dump(status, ok):
    out = {"id": "V416_weyl_product_rung_operator", "tier": 1,
           "property": "the certified Weyl PRODUCTS W_k = X_k Z_k = "
           "(S5 Z5) (x) I32 as RUNG OPERATORS (weighted shift, fifth "
           "closure at phase c) on the living factorized chain at the "
           "fifth clocks: does the third certified generator class "
           "read the O8 door",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v416_weyl_product_rung_operator.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    with open(os.path.join(resdir, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL",
                   name + ((" " + detail) if detail else "")))
    if not ok:
        dump("WRUNG-BROKEN", False)
        sys.exit(0)


# ---------------------------------------------------------------------------
# A(5) presentation (V404/V410 verbatim)
# ---------------------------------------------------------------------------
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
W5 = S5 @ Z5  # the certified Weyl-product 5-factor (weighted shift)

TP55 = T45 + CART32 + CART32
FAM55 = [np.kron(I5, T) for T in T45] + \
        [np.kron(Z5, C) for C in CART32] + \
        [np.kron(S5, C) for C in CART32]
ZSHIFT = [0] * 45 + [1] * 5 + [0] * 5

f45, _k45, _asym = V79.structure_constants(T45)
L45 = [np.array(-1j * f45[A], dtype=np.complex128) for A in range(45)]

VT = np.stack([F.T.flatten() for F in FAM55])
k55 = float(np.real(np.trace(FAM55[0] @ FAM55[0])))
f55 = np.zeros((55, 55, 55))
for a in range(55):
    for b in range(a + 1, 55):
        comm = (FAM55[a] @ FAM55[b] - FAM55[b] @ FAM55[a]).flatten()
        vals = comm @ VT.T
        for c in range(55):
            v = float(np.real(-1j * vals[c] / k55))
            f55[a, b, c] = v
            f55[a, c, b] = -v
            f55[b, a, c] = -v
L55 = [np.array(-1j * f55[A], dtype=np.complex128) for A in range(55)]
dev45 = max(float(np.abs(L55[A][:45, :45] - L45[A]).max())
            for A in range(45))
shift_link_norm = max(float(np.abs(L55[A][:, 45:]).max())
                      for A in range(55))


def zsh_of(sz, a):
    return sz[a]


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


def dressing_from_blocks(blocks, DL, g_float):
    Dm = np.zeros((M160, M160), dtype=np.complex128)
    for d, (M, members) in blocks.items():
        Mx = sla.expm(0.5j * g_float * M)
        for i, (z, a) in enumerate(members):
            blk = Mx[i * DS:(i + 1) * DS, i * DS:(i + 1) * DS]
            Dm[z * DS:(z + 1) * DS, z * DS:(z + 1) * DS] += blk
    return Dm / DL


_G = {}


def _init_globals(tp, sz, zdep, L, DL):
    _G["tp"] = tp
    _G["sz"] = sz
    _G["zdep"] = zdep
    _G["L"] = L
    _G["DL"] = DL


def _tlmatvec(v):
    DL = _G["DL"]
    v = np.asarray(v, dtype=np.complex128)
    VA = v.reshape(5, DS, DL)
    OUT = np.zeros_like(VA)
    tp, sz, zdep, L = _G["tp"], _G["sz"], _G["zdep"], _G["L"]
    for A in range(DL):
        part = np.einsum("mn,zna->zma", tp[A], VA) * zdep[:, A][:, None, None]
        sA = sz[A]
        LT = L[A].T
        for z in range(5):
            OUT[(z + sA) % 5] += part[z] @ LT
    return OUT.reshape(-1)


def _exp_col(Amv, b, t, mmax=140, tol=1e-13):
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
    import multiprocessing
    ctx = multiprocessing.get_context("fork")
    _init_globals(tp, sz, zdep, L, DL)
    Dm = np.zeros((M160, M160), dtype=np.complex128)
    with ctx.Pool(workers, initializer=_init_globals,
                  initargs=(tp, sz, zdep, L, DL)) as pool:
        for _a, Ra in pool.imap_unordered(_job_adjoint,
                                          [(a, gv) for a in range(DL)]):
            Dm += Ra
    return Dm / DL


def ctrace160(M):
    tot = 0.0
    for k in range(5):
        acc = 0.0 + 0.0j
        for z in range(5):
            acc += np.trace(CART32[k] @ M[z * DS:(z + 1) * DS,
                                          z * DS:(z + 1) * DS])
        tot += abs(acc)
    return tot


# ---------------------------------------------------------------------------
# mp pieces (V407 verbatim, sizes to 160) + ctrace160 at mp
# ---------------------------------------------------------------------------
def topairs(M, dps):
    mp.mp.dps = dps
    return [[mp.mpc(complex(M[a][b])) for b in range(len(M))]
            for a in range(len(M))]


def cmm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = [[mp.mpc(0) for _ in range(p)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(p):
                out[i][j] += a * Bk[j]
    return out


def cnorm1(M):
    return sum(abs(e) for row in M for e in row)


def cmp_ctrace160(Y):
    tot = mp.mpf(0)
    for k in range(5):
        Ck = CART32[k]
        acc = mp.mpc(0)
        for z in range(5):
            for a in range(DS):
                s = mp.mpc(0)
                for b in range(DS):
                    c = Ck[b, a]
                    if c != 0:
                        s += mp.mpc(complex(c)) * Y[z * DS + a][z * DS + b]
                acc += s
        tot += abs(acc)
    return tot


def cmp_expm(Mp, scale_bits):
    n = len(Mp)
    Ns = [[e / (2 ** scale_bits) for e in row] for row in Mp]
    E = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
         for i in range(n)]
    Tm = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
          for i in range(n)]
    for t in range(1, 30):
        Tm = cmm(Tm, Ns)
        f = mp.mpf(1) / mp.factorial(t)
        for i in range(n):
            for j in range(n):
                E[i][j] += f * Tm[i][j]
    for _ in range(scale_bits):
        E = cmm(E, E)
    return E


def cmp_ctrace_kron(Sn, Bn32):
    tr5 = sum(Sn[i][i] for i in range(5))
    tot = mp.mpf(0)
    for k in range(5):
        Ck = CART32[k]
        acc = mp.mpc(0)
        for a in range(DS):
            for b in range(DS):
                c = Ck[a, b]
                if c != 0:
                    acc += mp.mpc(complex(c)) * Bn32[b][a]
        tot += abs(tr5 * acc)
    return tot


def _iid(n):
    return [[(mp.mpc(1) if i == j else mp.mpc(0))
            for j in range(n)] for i in range(n)]


_CH = {}


def _chain_worker(i):
    """one mp chain (variant, NEW clock) in a fork-inherited worker."""
    spec = _CH["specs"][i]
    kk, ctag, gv, NM = spec["kk"], spec["ctag"], spec["gv"], spec["NM"]
    tag = "k%d" % kk
    mp.mp.dps = 56
    D = _CH["Dmeas_by"][ctag]
    if kk == 0:
        U = np.kron(I5, np.asarray(V206.step(gv), dtype=np.complex128))
    else:
        U = np.kron(W5, np.eye(32, dtype=np.complex128))
    N = D @ U @ U
    Np = topairs(N, 56)
    Sp5 = topairs(I5 if kk == 0 else W5, 56)
    Bp32 = topairs(np.asarray(V206.step(gv), dtype=np.complex128)
                   if kk == 0 else np.eye(32, dtype=np.complex128), 56)
    Aqm = V407m.Aq(np.array([gv, gv, gv]))
    maxabs = float(np.abs(gv * Aqm).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * gv) * complex(Aqm[a][b])
                    for b in range(NS)] for a in range(NS)], s_bits)
    Xp2, Bn, B2n = _iid(M160), _iid(NS), _iid(NS)
    Sn, Bn32 = _iid(5), _iid(32)
    B2 = cmm(Bp, Bp)
    t0w = time.time()
    minval, minrung, crushed_at = None, None, None
    land, brat = {}, {}
    vanish = 0
    logs = []
    for n in range(1, NM + 1):
        Xp2 = cmm(Xp2, Np)
        Sn = cmm(Sn, Sp5)
        Bn32 = cmm(Bn32, Bp32)
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
        den = cnorm1(Bn) * cmp_ctrace_kron(Sn, Bn32)
        if den == 0:
            continue
        brat[n] = float(cnorm1(B2n) / cnorm1(Bn))
        num = cnorm1(B2n) * cmp_ctrace160(Xp2)
        F = num / den
        d = abs(F) / LOOP
        land[n] = float(d)
        if d <= 1e-9 / LOOP:
            vanish += 1
        if 1e-9 < abs(F) <= LOOP:
            if minval is None or d < minval:
                minval, minrung = float(d), n
            if d <= 1e-3:
                crushed_at = n
                logs.append("  mp %s/%s: CRUSH established at rung %d "
                            "(%.3e), chain stops (nmax_eff %d)"
                            % (tag, ctag, n, d, n))
                break
        if n % 40 == 0:
            logs.append("  mp %s/%s rung %d F/LOOP=%.6e (%.0fs)"
                        % (tag, ctag, n, d, time.time() - t0w))
    return {"i": i, "minval": minval, "minrung": minrung,
            "crushed_at": crushed_at, "nmax_eff": max(land) if land else 0,
            "landscape": land, "vanish_rungs": vanish,
            "bond_at_min": (brat.get(minrung) if minrung else None),
            "mod5_at_min": (minrung % 5 if minrung else None),
            "logs": logs}


# ---------------------------------------------------------------------------
# bare mp32 chain (V404 mp_ladder32 verbatim) with V414's own cache
# ---------------------------------------------------------------------------
def mp_ladder32(angle_txt, nmax, dps, ctag):
    # the bare mp32 chains are RELOADED from V414's cache (same
    # construction per the booking - the leaves are read, not recomputed)
    cf = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                      "V414_fifth_clock_tribunal", "_chaincache",
                      "c32_%s_n%d_d%d.json" % (ctag, nmax, dps))
    if os.path.exists(cf):
        with open(cf) as fh:
            j = json.load(fh)
        return {int(k): (None if v is None else mp.mpf(v))
                for k, v in j["out"].items()}, j["cross"]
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
                    Mx[a][b] = (Mx[a][b][0] + inv * (mp.re(ph) * u
                                                     - mp.im(ph) * v),
                                Mx[a][b][1] + inv * (mp.re(ph) * v
                                                     + mp.im(ph) * u))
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
    with open(cf, "w") as fh:
        json.dump({"angle_txt": angle_txt, "nmax": nmax, "dps": dps,
                   "cross": cr,
                   "out": {str(k): (None if v is None else mp.nstr(
                       v, 30, strip_zeros=False))
                       for k, v in out.items()}}, fh)
    return out, cr


def main():
    t0 = time.time()
    log("V414: fifth-clock tribunal; backend %s" % _BACKEND)
    data["t0"] = time.strftime("%Y-%m-%d %H:%M")

    # ---- T0-(i): the certified control dressing anchor (V410 T0-C1a)
    gfl = G0
    blC = blocks_of(T45, [0] * 45, L45)
    Dctrl = dressing_from_blocks(blC, 45, gfl)
    Scert = np.zeros((DS, DS), dtype=np.complex128)
    for e, (Bm, Cm) in blocks45.items():
        z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                      for a in range(DS)]) / (dens45[e] * 45)
        Scert += z * np.exp(0.5j * gfl * e)
    devC1a = float(np.abs(Dctrl[:DS, :DS] - Scert).max())
    offb = max(float(np.abs(Dctrl[z * DS:(z + 1) * DS,
                                w * DS:(w + 1) * DS]).max())
               for z in range(5) for w in range(5) if z != w)
    chk("T0-i: control dressing on 160 == certified V209 dressing "
        "(%.1e <= 1e-10; off-block %.1e <= 1e-12)" % (devC1a, offb),
        devC1a <= 1e-10 and offb <= 1e-12)

    # ---- T0-(v)+(vi): the bare mp32 chain anchors FIRST (cheap, and
    # they gate the judge's own scale: the certified leaf at pi/4+1e-8
    # and V411's def10 anchor at 1/5+1e-8)
    o32c, cr32c = mp_ladder32("mp.pi/4 + mp.mpf('1e-8')",
                              6 if SMOKE else 400, 50, "pi4_p1em8")
    leafdef = (float(abs(o32c[cr32c]) / LOOP)
               if (cr32c and not SMOKE) else None)
    if SMOKE:
        chk("T0-v smoke: mp32 chain at pi/4+1e-8 ran (short)",
            leafdef is None and cr32c is None)
    else:
        chk("T0-v: the bare mp32 chain at pi/4 + 1e-8 reproduces the "
            "certified V209 leaf (cross %s == 208, |deficit - %.16f| = "
            "%.1e <= 1e-9)" % (cr32c, LEAF208,
                               abs(leafdef - LEAF208)),
            cr32c == 208 and abs(leafdef - LEAF208) <= 1e-9)
    mp32 = {}
    for ctag, atxt in (("g15", "0.2"), ("g15_p1em8",
                                        "0.2 + mp.mpf('1e-8')")):
        if SMOKE:
            mp32[ctag] = {"smoke": True}
            continue
        o32, cr32 = mp_ladder32(atxt, 400, 50, ctag)
        row = {"cross": cr32,
               "deficit": (float(abs(o32[cr32]) / LOOP)
                           if (cr32 and not SMOKE) else None),
               "def10": (float(abs(o32[10]) / LOOP)
                         if (not SMOKE and 10 in o32 and o32[10]
                             is not None) else None),
               "nmax": 6 if SMOKE else 400}
        if row["deficit"] is not None:
            row["gap_to_target"] = abs(row["deficit"] - TARGET_DEF)
        mp32[ctag] = row
        log("mp32 bare chain clock %s: cross %s deficit %s def10 %s "
            "(%.0fs)" % (ctag, cr32,
                         "%.10f" % row["deficit"]
                         if row["deficit"] is not None else "None",
                         "%.10f" % row["def10"]
                         if row["def10"] is not None else "None",
                         time.time() - t0))
    data["mp32_bare"] = mp32
    if not SMOKE:
        # AVENANT ANCRE (consumed before re-run): V411's anchor was
        # measured at the FIFTH EXACT ("pinned to the fifth"), so the
        # 1e-9 anchor gate sits on the g15 chain; the +1e-8 twin is
        # recorded as the sensitivity leg of the door to clock
        # regularization (data, not a guard).
        a = mp32["g15"]
        chk("T0-vi (avenant): the bare mp32 chain at 1/5 EXACT re-derives "
            "V411's def10 anchor %.10f to %.1e relative (<= 1e-9)"
            % (DEF10_ANCHOR, abs(a["def10"] - DEF10_ANCHOR)
               / DEF10_ANCHOR),
            abs(a["def10"] - DEF10_ANCHOR) / DEF10_ANCHOR <= 1e-9)
        twin = mp32["g15_p1em8"]
        data["door_clock_sensitivity"] = {
            "def10_fifth_exact": a["def10"],
            "def10_fifth_plus1em8": twin["def10"],
            "rel_shift_for_1em8": abs(twin["def10"] - a["def10"])
                                   / a["def10"],
            "note": "d(def)/dg ~ 0.27 per radian: the door is sensitive "
                    "to clock regularization at 2.66e-6 relative per "
                    "1e-8 of clock - consigned sensitivity leg, not a "
                    "gate (AVENANT ANCRE)"}
        bare_gap = abs(mp32["g15"]["def10"] - TARGET_DEF)
        data["o8_bare_near_miss"] = {
            "def10_fifth_exact": mp32["g15"]["def10"],
            "gap_to_door": bare_gap,
            "note": "the consigned O8 signature: the BARE chain at the "
                    "rational fifth misses the door by ~5.3e-4 (the "
                    "relpush band); the tribunal asks whether ANY "
                    "certified living geometry at that clock closes it"}
        log("bare mp32 at 1/5 EXACT: def10 = %.10f, door miss %.3e "
            "(the booked near-miss signature)"
            % (mp32["g15"]["def10"], bare_gap))

    # ---- T0-(ii): OLD-clock crush anchor on V410's OWN cached
    # dressing bits at pi/4 EXACT (bit-safe reload; V410's T0-ii used
    # Dmeas_by["pi4"]; AVENANT TROIS semantics: rungs 1 and 3 are the
    # bit-robust anchors vs V404's cached 40-digit map, rungs 2/6 are
    # recorded bit-lottery). The apparatus must re-find the crush at
    # the old clock before judging the new one.
    v410dress = os.path.join(ROOT, "archive", "experiments",
                             "root_rebuild", "V410_uncrushed_fifth_division",
                             "_chaincache", "dress_pi4_npi4.tag.npz")
    Dold = np.load(v410dress)["_D"]
    blkold = dressing_from_blocks(blC, 45, G0)
    predold = (45 * blkold + 10 * np.eye(M160, dtype=np.complex128)) / 55.0
    devold = float(np.abs(Dold - predold).max())
    chk("T0-ii-guard: the RELOADED V410 dressing at pi/4 equals the "
        "certified closed form (45*certified+10*id)/55 to %.2e <= 1e-10"
        % devold, devold <= 1e-10)
    data["dold_bits_sha256"] = hashlib.sha256(
        np.ascontiguousarray(Dold).tobytes()).hexdigest()
    if not SMOKE:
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
                                    fac[w * DS + a][z * DS + b] = (s * ti,
                                                                   -s * tr)
                else:
                    for z in range(5):
                        zk = zm ** z
                        for a in range(DS):
                            for b in range(DS):
                                t = Tpart[a][b]
                                if t != 0:
                                    val = zk * (mp.mpf(t.real)
                                                + 1j * mp.mpf(t.imag))
                                    p, q = z * DS + a, z * DS + b
                                    u, v = fac[p][q]
                                    fac[p][q] = (u + s * mp.im(val),
                                                 v - s * mp.re(val))
                G = V209.cmm(G, fac)
            return G

        NM_ii = 6
        mp.mp.dps = 56
        with mp.workdps(56):
            gmp = mp.pi / 4  # the pi/4 clock of the booked anchor
            Gmp = gfactors_mp_full(gmp)
            Gp0 = [[mp.mpc(e[0], e[1]) for e in row] for row in Gmp]
        Dp = topairs(Dold, 56)
        Xa = cmm(cmm(Dp, Gp0), Gp0)
        Xp, Gp = _iid(M160), _iid(M160)
        oii = {}
        for n in range(1, NM_ii + 1):
            Xp = cmm(Xp, Xa)
            Gp = cmm(Gp, Gp0)
            cg = cmp_ctrace160(Gp)
            oii[n] = (cmp_ctrace160(Xp) / cg) if cg else None
            log("  T0-ii mp rung %d |F|=%.6e (%.0fs)"
                % (n, abs(oii[n]) if oii[n] is not None else 0.0,
                   time.time() - t0))
        data["t0_ii_chain_raw"] = {str(n): (None if oii[n] is None else
                                            mp.nstr(oii[n], 40,
                                                   strip_zeros=False))
                                   for n in oii}
        cf404 = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                             "V404_fifth_division_ladder", "_chaincache",
                             "c_A5_pi4_n120_d50.json")
        with open(cf404) as fh:
            bl404 = json.load(fh)
        dev1 = abs(float(bl404["out"]["1"]) / float(oii[1]) - 1.0)
        dev3 = abs(float(bl404["out"]["3"]) / float(oii[3]) - 1.0)
        data["t0_ii_rung2_bitlottery"] = {
            "v404_bits": float(bl404["out"]["2"]),
            "v414_bits": float(oii[2]),
            "note": "bit-lottery recorded, not guarded (AVENANT TROIS "
                    "profile: the rung-2 crushed digit is a float64 "
                    "noise-floor amplification)"}
        chk("T0-ii (bit-robustness): the reloaded-bit mp chain at the "
            "OLD clock pi/4 matches V404's cached 40-digit map at rungs "
            "1 and 3 (rel %.1e and %.1e <= 1e-6) - the apparatus "
            "re-finds the crush at the old clock before judging the "
            "fifth" % (dev1, dev3), dev1 <= 1e-6 and dev3 <= 1e-6)

    # ---- T0-(iv): Weyl switches re-guarded (V403 G2 replay)
    devs = []
    for Ck in CART32:
        Xk = np.kron(S5, Ck)
        Zk = np.kron(Z5, Ck)
        Rm = Xk @ Zk @ np.linalg.inv(Xk) @ np.linalg.inv(Zk)
        devs.append(float(np.abs(Rm - zeta5 * np.eye(M160)).max()))
    data["weyl_ratio_devs"] = devs
    chk("T0-iv: the Weyl switches X_k Z_k X_k^-1 Z_k^-1 = zeta5 I "
        "re-guarded for all five certified C_k (max dev %.1e <= 1e-9); "
        "|1 - zeta5| = %.6f != 0" % (max(devs), abs(1 - zeta5)),
        max(devs) <= 1e-9 and abs(1 - zeta5) > 1e-12)

    # ---- T0-(iv-bis) (V416 booking): closure phase of W^5 and the
    # collapse of the five W_k (C_k C_k = I) - recorded, not assumed
    W5pow = np.linalg.matrix_power(W5, 5)
    cph = complex(W5pow[0, 0])
    devW5 = float(np.abs(W5pow - cph * np.eye(5)).max())
    argq = (cmath.phase(cph) / (2 * np.pi / 5))
    data["weyl_product_closure"] = {
        "c": [cph.real, cph.imag], "abs_c": abs(cph),
        "W5_minus_cI_max": devW5,
        "arg_c_over_2pi_over_5": argq,
        "arg_closest_integer": round(argq),
        "c_is_zeta5_power": abs(argq - round(argq)) <= 1e-9}
    chk("T0-iv-bis: the certified weighted shift satisfies W^5 = c I "
        "with |c| = 1 to %.1e (<= 1e-12) and arg(c) a multiple of "
        "2 pi/5 to %.1e (<= 1e-9); c = %.15f%+.15fj (c == 1 to %.1e)"
        % (abs(abs(cph) - 1), abs(argq - round(argq)), cph.real,
           cph.imag, abs(cph - 1)),
        abs(abs(cph) - 1) <= 1e-12 and abs(argq - round(argq)) <= 1e-9
        and devW5 <= 1e-12)
    Wk_list = [np.kron(S5, Ck) @ np.kron(Z5, Ck) for Ck in CART32]
    collapse_dev = max(float(np.abs(Wk - np.kron(W5, np.eye(32))).max())
                       for Wk in Wk_list)
    data["weyl_product_collapse_dev"] = collapse_dev
    chk("T0-iv-ter: the five certified products W_k = X_k Z_k COLLAPSE "
        "to bit-identical (S5 Z5) (x) I32 (C_k C_k = I): max dev "
        "%.1e <= 1e-12 (measured, not assumed)" % collapse_dev,
        collapse_dev <= 1e-12)

    # ---- dressings at the NEW clocks (Krylov exact, own cache, closed
    # -form guard per clock)
    zdep55 = np.ones((5, 55), dtype=np.complex128)
    for z in range(5):
        for A in range(50, 55):
            zdep55[z, A] = zeta5 ** z
    Dmeas_by = {}
    for ctag, gv in NEWCLK:
        dfile = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                             "V414_fifth_clock_tribunal", "_chaincache",
                             "dress_%s.tag.npz" % ctag)
        Dmeas_by[ctag] = np.load(dfile)["_D"]
        log("A(5) dressing %s RELOADED from V414's cache (bit-identical, "
            "no recomputation)" % ctag)
        Dblk = dressing_from_blocks(blC, 45, gv)
        pred55 = (45 * Dblk + 10 * np.eye(M160, dtype=np.complex128)) / 55.0
        devD55 = float(np.abs(Dmeas_by[ctag] - pred55).max())
        chk("T0-C2c: the A(5) dressing at %s equals the closed form "
            "(45*certified+10*id)/55 to %.2e (<=1e-10) under the "
            "V79-verbatim convention (shift adjoint links max %.1e)"
            % (ctag, devD55, shift_link_norm), devD55 <= 1e-10)
        data["dmeas_bits_sha256_" + ctag] = hashlib.sha256(
            np.ascontiguousarray(Dmeas_by[ctag]).tobytes()).hexdigest()
    chk("T0-C2b: the 45-plane block of the 55-adjoint links equals the "
        "certified V79 links to %.1e (<=1e-9)" % dev45, dev45 <= 1e-9)

    # ---- T0-(iii): V191 anchor (artifact-anchored) + two-norm
    # factorization guarded on the tensor engine at the new clock
    v191p = os.path.join(ROOT, "archive", "experiments", "alt_step",
                         "V191_parity_dirac_cone", "results",
                         "v191_parity_dirac_cone.json")
    with open(v191p) as fh:
        v191 = json.load(fh)
    lv = {n: V407m.LV[n] for n in ("A1g", "T1u", "T2g", "A2u")}
    art_lv = v191["data"]["construction"]["levels"]
    art_T = float(v191["data"]["construction"]["T"])
    art_tt = [float(x) for x in
              v191["data"]["linear_coupling"]["A1g/T1u"]["TTdag"]]
    wnz = [(int(i), float(V407m.WPM[i]))
           for i in np.nonzero(np.abs(V407m.WPM) > 0)[0]]
    chk("T0-iii-V191: the V407 module matches the V191 artifact - levels "
        "%.3f/%.3f/%.3f/%.3f, T = %.3f (artifact %.3f), TTdag within "
        "1e-6 of 16 (%s), pair (14,50) weights (-24,+8): %s"
        % (lv["A1g"], lv["T1u"], lv["T2g"], lv["A2u"],
           V407m.TSCALE, art_T, art_tt, wnz),
        all(abs(lv[n] - art_lv[n]) <= 1e-9 for n in lv)
        and abs(lv["A1g"] + 192) <= 1e-9 and abs(lv["T1u"] + 192) <= 1e-9
        and abs(lv["T2g"] - 192) <= 1e-9 and abs(lv["A2u"] - 192) <= 1e-9
        and abs(V407m.TSCALE - art_T) <= 1e-9 and abs(art_T - 96) <= 1e-9
        and max(abs(x - 16) for x in art_tt) <= 1e-6
        and V407m.PAIR == (14, 50)
        and [i for i, _ in wnz] == [14, 50]
        and abs(wnz[0][1] + 24) <= 1e-9 and abs(wnz[1][1] - 8) <= 1e-9)

    CART160 = [np.kron(I5, C) for C in CART32]

    def norm_x_tensor(M8, Y):
        X = np.kron(M8, Y)
        X4 = X.reshape(NS, M160, NS, M160)
        tot = 0.0
        for Ci in CART160:
            co = np.einsum("qp,apbq->ab", Ci, X4)
            tot += float(np.abs(co).sum())
        return tot

    Dmeas = Dmeas_by["g15"]
    Bqc = V407m.Bq(np.array([G5, G5, G5]), G5)
    Mk = np.eye(NS, dtype=np.complex128)
    clos = None
    for k in range(1, 25):
        Mk = Mk @ Bqc
        e = min(float(np.abs(Mk - np.eye(NS)).max()),
                float(np.abs(Mk + np.eye(NS)).max()))
        if e <= 1e-8:
            clos = k
            break
    data["bond_closure_g15_cap24"] = clos
    Bm = np.eye(NS, dtype=np.complex128)
    U1 = np.kron(W5, np.eye(32, dtype=np.complex128))
    N1 = Dmeas @ U1 @ U1
    Nn = np.eye(M160, dtype=np.complex128)
    devs3 = []
    for n in range(1, 4):
        Bm = Bm @ Bqc @ Bqc
        Nn = Nn @ N1
        lhs = norm_x_tensor(Bm, Nn)
        rhs = float(np.abs(Bm).sum()) * ctrace160(Nn)
        devs3.append(abs(lhs - rhs) / max(abs(lhs), 1.0))
    data["twonorm_rungs123_devs"] = devs3
    chk("T0-iii: the two-norm factorization of the 8 x 160 tensor engine "
        "holds at rungs 1..3 UNDER THE FIFTH CLOCK (relative devs %s "
        "<= 1e-9, floor 1); B(q_c) closure %s (consignation)"
        % (["%.1e" % d for d in devs3], clos), max(devs3) <= 1e-9)

    # ------------------------------------------------------------------
    # MESURE: six variantes x the TWO NEW CLOCKS; float prescan (n <=
    # 600, GPU pinned) as the extension arbiter + landscape; twelve mp
    # chains on six fork workers; early stop at the first living
    # crossing (V410 semantics).
    # ------------------------------------------------------------------
    PMAX = 30 if SMOKE else 600
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    rows = {}
    specs = []
    for kk in range(6):
        tag = "k%d" % kk
        for ctag, gv in NEWCLK:
            D = Dmeas_by[ctag]
            if kk == 0:
                U = np.kron(I5, np.asarray(V206.step(gv),
                                          dtype=np.complex128))
            else:
                U = np.kron(W5, np.eye(32, dtype=np.complex128))
            N = D @ U @ U
            Bqmv = V407m.Bq(np.array([gv, gv, gv]), gv)
            if _cp is not None:
                Cst = _cp.array(np.stack(CART32))
                Xf, Gf2 = _cp.array(N), _cp.array(U)
                Xp = _cp.eye(M160, dtype=_cp.complex128)
                Gp = _cp.eye(M160, dtype=_cp.complex128)
                pf = {}
                for n in range(1, PMAX + 1):
                    Xp = Xp @ Xf
                    Gp = Gp @ Gf2
                    Xd = _cp.moveaxis(_cp.diagonal(
                        Xp.reshape(5, 32, 5, 32), offset=0,
                        axis1=0, axis2=2), 2, 0)
                    Gd = _cp.moveaxis(_cp.diagonal(
                        Gp.reshape(5, 32, 5, 32), offset=0,
                        axis1=0, axis2=2), 2, 0)
                    cx = _cp.abs(_cp.einsum("kab,zba->k", Cst,
                                            Xd)).sum()
                    cg = _cp.abs(_cp.einsum("kab,zba->k", Cst,
                                            Gd)).sum()
                    pf[n] = float(cx / cg) if float(abs(cg)) else None
            else:
                pf = {}
                Xp = np.eye(M160, dtype=np.complex128)
                Gp = np.eye(M160, dtype=np.complex128)
                for n in range(1, PMAX + 1):
                    Xp = Xp @ N
                    Gp = Gp @ U
                    cg = ctrace160(Gp)
                    pf[n] = ctrace160(Xp) / cg if cg else None
            cr = next((n for n in range(2, PMAX + 1)
                       if pf[n] is not None and 1e-9 < abs(pf[n]) <= LOOP),
                      None)
            minin = min((abs(v) for v in pf.values()
                         if v is not None and 1e-9 < abs(v) <= LOOP * 1.2),
                        default=None)
            br = V407m.bondrat_float(Bqmv, cr if cr else 2)
            row = {"cross_float": cr,
                   "deficit_float": (abs(pf[cr]) / LOOP if cr else None),
                   "bond_ratio_at_cross_float": (br[cr] if cr else None),
                   "min_in_window_float": (minin / LOOP if minin else None),
                   "landscape_float": {str(n): abs(pf[n]) / LOOP
                                       for n in pf if pf[n] is not None}}
            log("variant %s clock %s: float cross %s def %s "
                "min-in-window %s" % (tag, ctag, cr,
                                      "%.3e" % row["deficit_float"]
                                      if row["deficit_float"] is not None
                                      else "None",
                                      "%.3e" % row["min_in_window_float"]
                                      if row["min_in_window_float"]
                                      is not None else "None"))
            crf = next((n for n in range(2, PMAX + 1)
                        if pf[n] is not None and abs(pf[n]) <= LOOP),
                       None)
            NM = 6 if SMOKE else (120 if crf is None else
                                  min(400, max(120, crf + 40)))
            row["cross_float_rule"] = crf
            row["nmax_mp"] = NM
            row["mp_run"] = True
            rows[(kk, ctag)] = row
            specs.append({"kk": kk, "ctag": ctag, "gv": gv, "NM": NM})
    _CH["specs"] = specs
    _CH["Dmeas_by"] = Dmeas_by
    log("launching the twelve mp chains on six fork workers (%.0fs)"
        % (time.time() - t0))
    import multiprocessing
    ctxm = multiprocessing.get_context("fork")
    results = {}
    with ctxm.Pool(6) as poolm:
        for res in poolm.imap_unordered(_chain_worker, range(len(specs))):
            for line in res["logs"]:
                log(line)
            sp = specs[res["i"]]
            results[(sp["kk"], sp["ctag"])] = res
            log("chain k%d/%s done: min-crossing %s def %s crushed_at "
                "%s nmax_eff %s (pool %.0fs)"
                % (sp["kk"], sp["ctag"], res["minrung"],
                   "%.8f" % res["minval"] if res["minval"] is not None
                   else "None", res["crushed_at"], res["nmax_eff"],
                   time.time() - t0))
            with open(os.path.join(HERE, "results",
                                   "v416_partial.json"), "w") as fh:
                json.dump({"chains_done": sorted(
                    "k%d|%s" % k for k in results),
                    "t_elapsed_s": time.time() - t0}, fh, indent=1,
                    default=str)
    variants = {}
    for kk in range(6):
        tag = "k%d" % kk
        vdata = {}
        for ctag, _gv in NEWCLK:
            row = rows[(kk, ctag)]
            res = results[(kk, ctag)]
            row["nmax_effective"] = res["nmax_eff"]
            row["crushed_rung"] = res["crushed_at"]
            row["cross_mp"] = res["minrung"]
            row["deficit_mp"] = res["minval"]
            row["vanish_rungs"] = res["vanish_rungs"]
            row["cross_mod5_class"] = res["mod5_at_min"]
            row["landscape_mp"] = {str(n): v for n, v in
                                   sorted(res["landscape"].items())}
            if res["minrung"] is not None:
                row["bond_ratio_at_cross_mp"] = res["bond_at_min"]
                row["gap_to_target"] = abs(res["minval"] - TARGET_DEF)
            vdata[ctag] = row
        variants[tag] = vdata
    data["variants"] = variants

    # GATE (booked): candidates = non-crushed (deficit > 1e-3) variants
    # k != 0 at either new clock; DOOR 5e-4, NEAR 2e-3, VOID otherwise.
    cands, crushed, nocross = [], [], []
    for tag in ("k1", "k2", "k3", "k4", "k5"):
        for ctag, r in variants[tag].items():
            d = r.get("deficit_mp")
            if d is not None and d > 1e-3:
                cands.append((r["gap_to_target"], tag, ctag, d))
            elif d is not None:
                crushed.append((d, tag, ctag))
            elif r.get("vanish_rungs", 0) > 0:
                crushed.append((0.0, tag, ctag))
            else:
                nocross.append((tag, ctag))
    data["noncrushed_candidates"] = [
        {"variant": t, "clock": c, "deficit_mp": d, "gap_to_target": g,
         "cross_mod5_class": variants[t][c]["cross_mod5_class"]}
        for g, t, c, d in sorted(cands)]
    data["crushed_readings"] = [
        {"variant": t, "clock": c, "min_deficit_or_vanish": d}
        for d, t, c in sorted(crushed)]
    data["no_crossing_readings"] = [
        {"variant": t, "clock": c} for t, c in nocross]
    if cands:
        gap, tag, ctag, d = min(cands)
        log("best non-crushed candidate %s/%s: deficit %.8f, gap %.4f, "
            "cross mod5 class %s (%.0fs)"
            % (tag, ctag, d, gap, variants[tag][ctag]["cross_mod5_class"],
               time.time() - t0))
        if gap <= 5e-4:
            data["PAPIER_A_REVISE"] = (
                "WRUNG-DOOR: the fifth clock (variant %s, clock "
                "%s) closes the O8 door: living non-crushed crossing "
                "deficit %.10f, inside 5e-4 of %.10f, crossing in the "
                "mod-5 rung class %s. Flag consigned per the booking: "
                "physical contact battery BEFORE any claim; errata "
                "protocol opens; no paper edit in this dossier."
                % (tag, ctag, d, TARGET_DEF,
                   variants[tag][ctag]["cross_mod5_class"]))
            dump("WRUNG-DOOR", True)
            sys.exit(0)
        if gap <= 2e-3:
            data["nearest_named"] = (
                "WRUNG-NEAR: %s/%s deficit %.10f, gap %.4f in "
                "(5e-4, 2e-3]; named and consigned; battery NOT "
                "triggered; all other readings in data"
                % (tag, ctag, d, gap))
            dump("WRUNG-NEAR", True)
            sys.exit(0)
        data["supplies_gate"] = (
            "non-crushed variants exist and read: "
            + ", ".join("%s/%s deficit %.8f" % (t, c, dd)
                        for _, t, c, dd in sorted(cands))
            + "; the door (5e-4 around %.10f) is missed by %.4f at best"
            % (TARGET_DEF, gap))
        dump("WRUNG-VOID", True)
        sys.exit(0)
    k0 = variants["k0"]
    k0def = {c: (("%.6e" % r["deficit_mp"]
                  if r.get("deficit_mp") is not None else
                  ("vanish x%d" % r.get("vanish_rungs", 0)
                   if r.get("vanish_rungs", 0) else "no-crossing")))
             for c, r in k0.items()}
    data["next"] = (
        "the certified Weyl PRODUCT rung (W_k = X_k Z_k = (S5 Z5) (x) "
        "I32, W^5 = c I at the consigned phase, the five W_k collapsed "
        "to one operator) does NOT read the O8 door: %d crushed, %d "
        "no-crossing, living 0 - and where the kron-exact denominator "
        "vanishes identically (identity 32-factor against traceless "
        "Cartan) the rung itself is undefined for the certified "
        "protocol (recorded per-cell). The sweep of the certified Weyl "
        "GENERATOR CLASSES as rung operators is COMPLETE: diagonal "
        "(V414 nullity), permutation (V415 evanescence), weighted "
        "product (this dossier). The bare mp32 near-miss stays at %s. "
        "Per the booking the certified rung-operator sweep is CLOSED "
        "inside the existing presentations; the remaining habitat of "
        "the definition is extensions OUTSIDE them. Control k=0: %s."
        % (len(crushed), len(nocross),
           json.dumps(data.get("o8_bare_near_miss")), k0def))
    dump("WRUNG-VOID", True)
    sys.exit(0)


if __name__ == "__main__":
    main()
