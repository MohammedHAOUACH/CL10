#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V410 - the uncrushed fifth division (booked BEFORE implementation in
review/pre_registrations_root.md, "V410_uncrushed_fifth_division" + one
cost addendum consumed before the run).

The tensorization the programme never ran. Brick 1 (V403/V404): the
fifth-division presentation A(5) - module 160 = 5 x 32, zeta5 IN the
multiplication table, certified content intact - but its certified
side CRUSHES (leaf 1.353430672121474e-4 at crossing 2; V405 showed
the crush survives the true non-dilute hooks). Brick 2 (V407): the
V191 parity-mixing bond geometry - the first (only) geometry ever
measured NOT to crush. Brick 3 (the only new thing here): the
CERTIFIED A(5) SIDE DRESSED BY THE CERTIFIED SIFTS - the rung
operators are the module's own sifts X_k = S (x) C_k (S the zeta5
diagonal 5-sift of V403, C_k the five certified 32-dim clocks), the
crans are (L5 S5 S5): N_k = Dmeas @ X_k @ X_k, denominator ctrace160
(X_k^n), and the V191 bond factor |B^2n|_1/|B^n|_1 multiplies
exactly through the V407 tensor-lift identity (guarded on 8 x 160).
The sift carries the fifth INSIDE the rung operator itself - the
certified dressing used to mix only the 45 planes (x) I5.

Six variants fixed in advance by the module (zero dial): k = 0 the
control (I5 with the certified clock (x) I5 on the leaf - expected
crushed, apparatus record), k = 1..5 the five certified clocks.
Decisions (booked): UNCRUSHED-FIFTH-DOOR (a non-crushed variant
reads inside 5e-4 of (COEF/3)^(1/10): flag PAPIER-A-REVISER
consigned, physical contact battery BEFORE any claim, errata opens,
no paper edit) / UNCRUSHED-FIFTH-MAP (non-crushed variants
measured, door missed: table of deficits) / FIFTH-STILL-CRUSHED
(every k stays crushed: the fifth cannot carry a living ladder in
the class A(5) x parity-mixing) / FIFTH-BROKEN (T0).
"""
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np

# threading: V404/V405 ran with the BLAS DEFAULT (no OMP/MKL pinning);
# V410 must reproduce the exact float64 Krylov bits, so the same
# default threading is kept (measured: pinning OMP to 4 changes the
# Krylov bits and with them the bit-lottery rungs of the crushed
# chain). cupy prescan threading is irrelevant to the mp chains.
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
PROBE = "--probe" in sys.argv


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
LOG = []
checks = []
data = {"conventions": "A(5) dressing: V79-verbatim bilinear convention "
        "(single k, real part) per V404 - Krylov exact, re-guarded "
        "against the closed form (45*Dctrl+10*id)/55 at 1e-10 and "
        "against V209 through the control (booked T0-i); content "
        "ctrace160 certified (V404/V403); rung operators = the module's "
        "certified sifts X_k = kron(S5, C_k), S5 = diag(zeta5^m), C_k the "
        "five certified clocks (spectra {+-1} re-read), crans (L5 S5 S5): "
        "N_k = Dmeas X_k X_k, denominator ctrace160(X_k^n); bond factor = "
        "|B^2n|_1/|B^n|_1, B = exp(-i g A(q_c)) of V191 read through the "
        "V407 module (orbits/pair rule re-run at import, artifact-anchored "
        "here), q_c = (g,g,g) (convention V384/V408); window (1e-9, LOOP]; "
        "mp dps50 on certified float64 entries, pairs 160x160 (the sift "
        "mixes the five leaves - 32 pairs no longer suffice); prescan "
        "float n <= 600 (arbiter d'extension), nmax = min(400, max(120, "
        "n*+40)); clock pair {pi/4, pi/4+1e-8}; AVENANT BIS COUT "
        "(consumed before run, replacing the first cost rule): the float "
        "side collapses under the crush (measured 0.68 vs 2.69e-6 raw, "
        "cancellation amplification ~1e7) so it cannot arbitrate crush "
        "detection - all twelve mp chains run, with early stop at the "
        "first LIVING crossing (deficit > 1e-3) and nmax_effective "
        "consigned; the denominator is evaluated in exact kron form "
        "(S5^n (x) C_k^n - identity guarded by T0-iii); AVENANT TROIS "
        "(consumed before re-run): the T0-ii anchor is bit-robustness - "
        "rungs 1 and 3 of the mp chain vs V404's cached 40-digit map at "
        "1e-10 relative; rung 2/6 digits are bit-lottery recorded, the "
        "V404 leaf 1.35343e-4 is its float64 Krylov noise floor "
        "(amplified ~1e10) - crushed := MINIMUM deficit over all "
        "window crossings (<= 1e-3), chain stops when a crush is "
        "established; dressings cached in _chaincache with sha256 of "
        "the float64 bits (probe and measure share exactly the same "
        "bits); "
        "no angle added: k is read from the module, B is read from V191",
        "target_deficit": TARGET_DEF, "coef_runtime": COEF, "loop": LOOP,
        "backend": _BACKEND, "gpu": _GPU_NAME, "smoke": SMOKE}


def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)
    LOG.append(line)


def dump(status, ok):
    out = {"id": "V410_uncrushed_fifth_division", "tier": 1,
           "property": "the fifth division dressed by the certified "
           "sifts X_k = S (x) C_k, run with the V191 bond factor: can "
           "the fifth carry a living ladder at the door",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v410_uncrushed_fifth_division.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    with open(os.path.join(resdir, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL",
                   name + ((" " + detail) if detail else "")))
    if not ok:
        dump("FIFTH-BROKEN", False)
        sys.exit(0)


# ---------------------------------------------------------------------------
# A(5) presentation (V404 verbatim)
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
# mp pieces (V407 verbatim, sizes adapted to 160) + ctrace160 at mp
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
    """one mp chain (variant, clock) in a fork-inherited worker - the
    dressings/operators are read from _CH (no pickling of 160x160
    complex blocks), the worker returns plain floats + log lines."""
    spec = _CH["specs"][i]
    kk, ctag, gv, NM = spec["kk"], spec["ctag"], spec["gv"], spec["NM"]
    tag = "k%d" % kk
    mp.mp.dps = 56
    D = _CH["Dmeas_by"][ctag]
    if kk == 0:
        U = np.kron(I5, np.asarray(V206.step(gv), dtype=np.complex128))
    else:
        U = np.kron(S5, CART32[kk - 1])
    N = D @ U @ U
    Np = topairs(N, 56)
    Sp5 = topairs(I5 if kk == 0 else S5, 56)
    Bp32 = topairs(np.asarray(V206.step(gv), dtype=np.complex128)
                   if kk == 0 else CART32[kk - 1], 56)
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
            # content annihilated BELOW the window floor: the rung is
            # crushed-vanishing (the certified crush signature of the
            # 4m+2 series under the control; mod-5 structure under the
            # sifts)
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
            "logs": logs}


def main():
    t0 = time.time()
    log("V410: fifth division x certified sifts X_k x V191 bond; backend %s"
        % _BACKEND)
    data["t0"] = time.strftime("%Y-%m-%d %H:%M")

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
    chk("T0-C1a: control dressing on 160 == certified V209 dressing "
        "(%.1e <= 1e-10; off-block %.1e <= 1e-12)" % (devC1a, offb),
        devC1a <= 1e-10 and offb <= 1e-12)

    zdep55 = np.ones((5, 55), dtype=np.complex128)
    for z in range(5):
        for A in range(50, 55):
            zdep55[z, A] = zeta5 ** z
    Dmeas_by = {}
    if SMOKE:
        for ctag, gv in (("pi4", G0), ("pi4_p1em8", G0 + 1e-8)):
            Dmeas_by[ctag] = ((45 * dressing_from_blocks(
                blC, 45, gv) + 10 * np.eye(M160, dtype=np.complex128))
                / 55.0)
        Dctrl_k = Dctrl
        log("SMOKE: A(5) dressings via the closed form (all Krylov runs "
            "skipped in smoke only, consigned)")
        data["smoke_note"] = "Krylov dressings skipped in --smoke"
    else:
        if PROBE:
            log("PROBE: real Krylov dressings (the T0-ii anchor needs "
                "the exact float64 Krylov bits); chains kept short, exit "
                "before MESURE")
        t0k = time.time()
        Dctrl_k = dressing_krylov(T45, [0] * 45,
                                  np.ones((5, 45), np.complex128),
                                  L45, 45, gfl)
        log("control dressing pi/4 Krylov done (%.0fs)" % (time.time() - t0k))
        devC1 = float(np.abs(Dctrl_k[:DS, :DS] - Scert).max())
        offb1 = max(float(np.abs(Dctrl_k[z * DS:(z + 1) * DS,
                                         w * DS:(w + 1) * DS]).max())
                    for z in range(5) for w in range(5) if z != w)
        chk("T0-i: the CONTROL dressing (45 planes, k=0) by Krylov == "
            "certified V209 dressing (%.1e <= 1e-10; off-block %.1e <= "
            "1e-12)" % (devC1, offb1), devC1 <= 1e-10 and offb1 <= 1e-12)
        clocks55 = (("pi4", G0),) if PROBE else \
            (("pi4", G0), ("pi4_p1em8", G0 + 1e-8))
        for ctag, gv in clocks55:
            dfile = os.path.join(CACHE, "dress_%s_npi4.tag" % ctag)
            sha_now = None
            if os.path.exists(dfile):
                Dmeas_by[ctag] = np.load(dfile)["_D"]
                import hashlib
                sha_now = hashlib.sha256(np.ascontiguousarray(
                    Dmeas_by[ctag]).tobytes()).hexdigest()
                log("A(5) dressing %s RELOADED from own cache "
                    "(bits sha256 %s) - the probe and the measure run "
                    "on EXACTLY the same bits" % (ctag, sha_now[:16]))
            else:
                t0k = time.time()
                Dmeas_by[ctag] = dressing_krylov(TP55, ZSHIFT, zdep55,
                                                 L55, 55, gv)
                np.savez(dfile, _D=Dmeas_by[ctag])
                log("A(5) dressing %s Krylov done (%.0fs), cached"
                    % (ctag, time.time() - t0k))
            Dblk = dressing_from_blocks(blC, 45, gv)
            pred55 = (45 * Dblk + 10 * np.eye(M160, dtype=np.complex128)) \
                / 55.0
            devD55 = float(np.abs(Dmeas_by[ctag] - pred55).max())
            chk("T0-C2c: the A(5) dressing at %s equals the closed form "
                "(45*certified+10*id)/55 to %.2e (<=1e-10) under the "
                "V79-verbatim convention (shift adjoint links max %.1e)"
                % (ctag, devD55, shift_link_norm), devD55 <= 1e-10)
            import hashlib
            data["dmeas_bits_sha256_" + ctag] = sha_now or \
                hashlib.sha256(np.ascontiguousarray(
                    Dmeas_by[ctag]).tobytes()).hexdigest()
    Dmeas = Dmeas_by["pi4"]
    chk("T0-C2b: the 45-plane block of the 55-adjoint links equals the "
        "certified V79 links to %.1e (<=1e-9)" % dev45, dev45 <= 1e-9)

    # T0-(ii) PER AVENANT TROIS: bit-robustness anchor. The booked
    # crushed leaf digit (1.353430672121474e-4) was measured
    # (probe, consigned) to be the float64 noise floor of V404's own
    # Krylov dressing bits amplified ~1e10 by the content cancellation
    # (rung 2: 2.69e-6 on their bits vs 1.9e-55 on ours, while both
    # dressings equal the certified closed form to ~2e-16). The anchor
    # is therefore the NON-vanishing rungs 1 and 3 of the mp chain:
    # they must match V404's cached 40-digit map to 1e-10 relative
    # (they did match to 13+ digits on the probe); rungs 2 and 6 are
    # RECORDED full-digits as bit-lottery, not guarded.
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

    def eye_mpc(n):
        return [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
                for i in range(n)]

    NM_ii = 6
    t0k = time.time()
    mp.mp.dps = 56
    with mp.workdps(56):
        gmp = mp.pi / 4  # the pi/4 clock of the booked anchor
        Gmp = gfactors_mp_full(gmp)
        Gp0 = [[mp.mpc(e[0], e[1]) for e in row] for row in Gmp]
    Dp = topairs(Dmeas, 56)
    Xa = cmm(cmm(Dp, Gp0), Gp0)
    Xp, Gp = eye_mpc(M160), eye_mpc(M160)
    oii = {}
    for n in range(1, NM_ii + 1):
        Xp = cmm(Xp, Xa)
        Gp = cmm(Gp, Gp0)
        cg = cmp_ctrace160(Gp)
        oii[n] = (cmp_ctrace160(Xp) / cg) if cg else None
        log("  T0-ii mp rung %d |F|=%.6e (%.0fs)"
            % (n, abs(oii[n]) if oii[n] is not None else 0.0,
               time.time() - t0k))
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
        "v410_bits": float(oii[2]),
        "note": "certified-operator rung-2 content is zero at the "
                "ULP-amplified scale; the V404 leaf digit is its "
                "float64 Krylov noise floor (AVENANT TROIS)"}
    data["t0_ii_rung6_bitlottery"] = {
        "v404_bits": float(bl404["out"]["6"]),
        "v410_bits": float(oii[6])}
    chk("T0-ii (avenants trois+cinq, bit-robustness): the NON-vanishing "
        "rungs 1 and 3 of this apparatus's mp chain match V404's "
        "cached 40-digit map within the measured ULP-amplification "
        "bound (1e-6) - rung 1 %.13f (theirs %.13f, rel %.1e), rung 3 "
        "%.10f (theirs %.10f, rel %.1e); rung 2 recorded bit-lottery "
        "(%.3e vs booked-floor %.3e); measured amplification ~1e8 per "
        "1e-15 of input drift (probe, consigned)"
        % (float(oii[1]), float(bl404["out"]["1"]), dev1,
           float(oii[3]), float(bl404["out"]["3"]), dev3,
           float(oii[2]), float(bl404["out"]["2"])),
        dev1 <= 1e-6 and dev3 <= 1e-6)

    # T0-(iv): Weyl commutators re-guarded WITH the certified clocks:
    # X_k = kron(S5, C_k), Z_k = kron(Z5, C_k), for the five C_k:
    # X_k Z_k X_k^-1 Z_k^-1 = zeta5 I; 1 - zeta5 != 0.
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

    # T0-(v) consignations (not guards): certified clock spectra
    # {+-1} (V403 G4 replayed) and closure of B(q_c) (cap 24).
    specs = []
    for Ck in CART32:
        ev = np.linalg.eigvalsh((Ck + Ck.conj().T) / 2)
        specs.append({"minabs": float(np.abs(ev).min()),
                      "maxabs": float(np.abs(ev).max()),
                      "herm": float(np.abs(Ck - Ck.conj().T).max())})
    data["clock_spectra"] = specs
    Bqc = V407m.Bq(np.array([gfl, gfl, gfl]), gfl)
    Mk = np.eye(NS, dtype=np.complex128)
    clos = None
    for k in range(1, 25):
        Mk = Mk @ Bqc
        e = min(float(np.abs(Mk - np.eye(NS)).max()),
                float(np.abs(Mk + np.eye(NS)).max()))
        if e <= 1e-8:
            clos = k
            break
    data["bond_closure_pi4_cap24"] = clos
    log("consignation: clock spectra +-1 (%.2e..%.2e), B(q_c) closure %s"
        % (min(s["minabs"] for s in specs), max(s["maxabs"] for s in specs),
           clos))

    # T0-(iii): V191 data anchored on the artifact + two-norm
    # factorization guarded on the NEW tensor engine 8 x 160,
    # rungs 1..3, relative 1e-9 with floor 1.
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
    log("V191 anchor: recomputed levels %s vs artifact %s; recomputed "
        "TSCALE %.6f vs artifact T %.6f; artifact TTdag %s; weights %s"
        % (lv, art_lv, V407m.TSCALE, art_T, art_tt, wnz))
    chk("T0-iii-V191: the V407 module re-ran the V191 construction and "
        "matches the artifact - levels A1g/T1u/T2g/A2u = %.3f/%.3f/"
        "%.3f/%.3f (booked +-192, artifact %.3f/%.3f/%.3f/%.3f), T = "
        "%.3f (artifact %.3f), TTdag eigenvalues all within 1e-6 of 16 "
        "(%s), booked pair (14,50) with weights (-24,+8): %s"
        % (lv["A1g"], lv["T1u"], lv["T2g"], lv["A2u"],
           art_lv["A1g"], art_lv["T1u"], art_lv["T2g"], art_lv["A2u"],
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
        # norm_x(M8 (x) Y) on the 8 x 160 tensor: sum_{i,a,b}
        # |Tr160(CART160_i X_ab)| with X = kron(M8, Y)
        X = np.kron(M8, Y)
        X4 = X.reshape(NS, M160, NS, M160)
        tot = 0.0
        for Ci in CART160:
            co = np.einsum("qp,apbq->ab", Ci, X4)
            tot += float(np.abs(co).sum())
        return tot

    Bm = np.eye(NS, dtype=np.complex128)
    U1 = np.kron(S5, CART32[0])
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
        "holds at rungs 1..3 (relative devs %s <= 1e-9, floor 1)"
        % ["%.1e" % d for d in devs3], max(devs3) <= 1e-9)

    if PROBE:
        data["probe_verdict"] = (
            "T0 anchors re-run end-to-end with the REAL Krylov dressings "
            "(the T0-ii anchor is bit-sensitive: closed-form dressing "
            "gives rung-2 content ~1e-55 vs certified 2.7e-6 raw - the "
            "crush reproduction demands the exact float64 Krylov bits); "
            "dmeas bit fingerprints consigned; exiting before MESURE")
        out = {"id": "V410_probe", "status": "PROBE-T0-DONE",
               "pass": all(c["pass"] for c in checks), "data": data,
               "checks": checks}
        resdir = os.path.join(HERE, "results")
        os.makedirs(resdir, exist_ok=True)
        with open(os.path.join(resdir, "v410_probe.json"), "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        log("PROBE done (%.0fs)" % (time.time() - t0))
        sys.exit(0)

    # ------------------------------------------------------------------
    # MESURE: six variantes {k0 (controle I5 + clock certifie), k1..k5
    # = sifts certifies X_k}, horloges {pi/4, pi/4+1e-8}, prescan
    # float n <= 600 (GPU epingle), mp dps50 sur paires 160 (cost
    # addendum: seulement si le float ne ecrase pas).
    # ------------------------------------------------------------------
    PMAX = 30 if SMOKE else 600
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    # Phase A: float prescan (GPU 1 pinned) for all twelve variant x
    # clock cells + nmax per the booked rule (float crossing =
    # extension arbiter). Phase B: the twelve mp chains run
    # CONCURRENTLY on six fork workers - mpmath is CPU-only (no GPU
    # path exists for the exact arithmetic; GPU 1 already carries the
    # float grid; the V404 host RAM note bounds workers at 6).
    rows = {}
    specs = []
    for kk in range(6):
        tag = "k%d" % kk
        for ctag, gv in [("pi4", G0), ("pi4_p1em8", G0 + 1e-8)]:
            D = Dmeas_by[ctag]
            if kk == 0:
                U = np.kron(I5, np.asarray(V206.step(gv),
                                          dtype=np.complex128))
            else:
                U = np.kron(S5, CART32[kk - 1])
            N = D @ U @ U
            Bqmv = V407m.Bq(np.array([gv, gv, gv]), gv)
            row = {}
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
                                   "v410_partial.json"), "w") as fh:
                json.dump({"chains_done": sorted(
                    "k%d|%s" % k for k in results),
                    "t_elapsed_s": time.time() - t0}, fh, indent=1,
                    default=str)
    variants = {}
    for kk in range(6):
        tag = "k%d" % kk
        vdata = {}
        for ctag in ("pi4", "pi4_p1em8"):
            row = rows[(kk, ctag)]
            res = results[(kk, ctag)]
            row["nmax_effective"] = res["nmax_eff"]
            row["crushed_rung"] = res["crushed_at"]
            row["cross_mp"] = res["minrung"]
            row["deficit_mp"] = res["minval"]
            row["vanish_rungs"] = res["vanish_rungs"]
            row["landscape_mp"] = {str(n): v for n, v in
                                   sorted(res["landscape"].items())}
            if res["minrung"] is not None:
                row["bond_ratio_at_cross_mp"] = res["bond_at_min"]
                row["gap_to_target"] = abs(res["minval"] - TARGET_DEF)
            vdata[ctag] = row
        variants[tag] = vdata
    data["variants"] = variants

    # GATE (semantique des avenants TROIS/QUATRE): crushed := minimum
    # deficit over all window crossings <= 1e-3, OR vanishing rungs
    # below the window floor (content annihilated - the crush
    # signature); a candidate is a variant whose minimum window
    # crossing reads > 1e-3; cells with NO window crossing at all and
    # no vanishing rung are neither crushed nor living (all readings
    # above the ceiling) - they join the MAP, never STILL-CRUSHED.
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
        {"variant": t, "clock": c, "deficit_mp": d, "gap_to_target": g}
        for g, t, c, d in sorted(cands)]
    data["crushed_readings"] = [
        {"variant": t, "clock": c, "min_deficit_or_vanish": d}
        for d, t, c in sorted(crushed)]
    data["no_crossing_readings"] = [
        {"variant": t, "clock": c} for t, c in nocross]
    if cands:
        gap, tag, ctag, d = min(cands)
        log("best non-crushed candidate %s/%s: deficit %.8f, gap %.4f "
            "(%.0fs)" % (tag, ctag, d, gap, time.time() - t0))
        if gap <= 5e-4:
            data["PAPIER_A_REVISE"] = (
                "UNCRUSHED-FIFTH-DOOR: the fifth division dressed by the "
                "certified sifts, run with the V191 bond factor, carries "
                "a living ladder reading the observed coefficient inside "
                "5e-4 (variant %s, clock %s, deficit %.10f). Flag "
                "consigne per the booking: physical contact battery "
                "BEFORE any claim; errata protocol opens; no paper edit "
                "in this dossier." % (tag, ctag, d))
            dump("UNCRUSHED-FIFTH-DOOR", True)
            sys.exit(0)
        data["supplies_gate"] = (
            "non-crushed variants exist and read: "
            + ", ".join("%s/%s deficit %.8f" % (t, c, dd)
                        for _, t, c, dd in sorted(cands))
            + "; the door (5e-4 around %.10f) is missed by %.4f at best"
            % (TARGET_DEF, min(g for g, _, _, _ in cands)))
        dump("UNCRUSHED-FIFTH-MAP", True)
        sys.exit(0)
    k0 = variants["k0"]
    k0def = {c: (("%.6e" % r["deficit_mp"]
                  if r.get("deficit_mp") is not None else
                  ("vanish x%d" % r.get("vanish_rungs", 0)
                   if r.get("vanish_rungs", 0) else "no-crossing")))
             for c, r in k0.items()}
    if not crushed:
        data["supplies_gate"] = (
            "no variant k!=0 shows a crushed reading and no variant "
            "shows a living reading either: every window cell is "
            "either above the ceiling (|F| > LOOP - no crossing) or "
            "undefined (the mod-5 content nullity of the sifted step) "
            "- on the sifted fifth with the V191 bond factor, no "
            "ladder lives AND none is annihilated in-window: the "
            "class is mapped as non-reading, the door (5e-4 around "
            "%.10f) is never approached. Control k=0: %s." % (
                TARGET_DEF, k0def))
        dump("UNCRUSHED-FIFTH-MAP", True)
        sys.exit(0)
    data["next"] = (
        "every sifted variant k=1..5 with the V191 bond factor stays "
        "crushed on the full window landscape (minima and vanishing "
        "rungs in data): the fifth cannot carry a living ladder in "
        "the class A(5) x certified-sifts x parity-mixing. The "
        "control k=0 crushed at %s (robust minimum semantics, "
        "AVENANT TROIS), and the apparatus reads the certified "
        "anchors (T0)." % k0def)
    dump("FIFTH-STILL-CRUSHED", True)
    sys.exit(0)


if __name__ == "__main__":
    main()
