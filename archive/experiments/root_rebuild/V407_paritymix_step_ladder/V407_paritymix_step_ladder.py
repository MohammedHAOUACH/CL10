#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V407 - the certified ladder on the parity-mixing step (booked
BEFORE the run in review/pre_registrations_root.md,
"V407_paritymix_step_ladder").

V191 established the parity no-go and its ONLY named escape: a
reducible, parity-mixing gapless space - O_h-invariant hopping
orbits #14 and #50 with weights -24 and +8 put A1g = T1u = -192
(T2g = A2u = +192), |T| = 96, TT^dag = 16 I (isotropy forced by
Schur), equivariant to 1.23e-14, cone anisotropy 1.04e-15. The
step P(q) = exp(-i g A(q)) is OUTSIDE the automaton's finite-depth
circuit class. Its scale has never been run: V407 gives it.

Engine: G = B(q_c, g) (x) V206.step(g) on bond(8) x internal(32)
= 256, q_c = (g,g,g) (the V384 cubic-symmetric momentum). Ladder:
the V384 forced blockwise lift (dressing L(g) = sum_lambda
e^{i(g/2)E_lambda}(I_8 (x) A_lambda); Cartan norm per bond block
/256). Because the engine is TENSOR and the lift is I_8 (x) L,
the functional factors EXACTLY (guarded to 1e-12 on rungs 1..3
before use):
    F_n = (|B^{2n}|_1 / |B^n|_1) * F_n^{cert-32}(g),
so the mp chain runs at cost 32 (V405 convention: exact mp dps50
on certified float64 entries) plus a trivial 8x8 mp chain. The
bond ratio |B^{2n}|_1/|B^n|_1 IS the displacement the
parity-mixing bond geometry sends through the certified reading.

GATE (after T0): |deficit_mp - (COEF/3)^(1/10)| <= 5e-4, COEF
read from the config at runtime. Booked clocks:
pi/4+1e-8, pi/4, 1/5. Window (1e-9, LOOP]. Float prescan n <= 600
on GPU 1 (cupy, CUDA_VISIBLE_DEVICES=1 pinned; numpy fallback
recorded); full grid map consigned; extension rule as V404.

Verdicts: PARITYMIX-SUPPLIES-MU / PARITYMIX-MAP / STEP-BROKEN.
"""
import os
import sys
import time

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")
os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import importlib.util  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from cl10 import config as _config  # noqa: E402
from cl10.altcell import FactorizedCore  # noqa: E402

BACKEND = "numpy"
try:
    import cupy as cp  # noqa: E402
    cp.zeros(1)  # touch: raises if no usable GPU
    BACKEND = "cupy:GPU1 (CUDA_VISIBLE_DEVICES=%s)" % os.environ.get(
        "CUDA_VISIBLE_DEVICES", "default")
except Exception as _e:  # noqa: BLE001
    BACKEND = "numpy (cupy unavailable: %s)" % _e

_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)

T0 = time.time()
checks = []
SMOKE = "--smoke" in sys.argv


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append((text, bool(ok)))
    log(("ok " if ok else "FAIL ") + text[:150])


LOOP = V206.LOOP
D_L = V206.D_L
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
REQ = (COEF / 3.0) ** 0.1
REQ_BOOKED = 0.9638787569864106
NS = 8
GAM = np.zeros(3)

# ---------------------------------------------------------------------------
# V191 machinery (verbatim: group, characters, projectors, orbits, the -24/+8
# construction) — recomputed, then ANCHORED on the V191 artifact.
# ---------------------------------------------------------------------------
C = FactorizedCore((2, 2, 2), "baseline")
assert C.nsub == NS

G48 = []
for _perm in itertools.permutations(range(3)):
    for _sg in itertools.product((1, -1), repeat=3):
        R3 = np.zeros((3, 3))
        for i, (p, s) in enumerate(zip(_perm, _sg)):
            R3[i, p] = s
        G48.append(R3)


def _perm_of(R3):
    out = []
    for e in range(NS):
        x = np.array([2 * C.c["digit"](e, j) - 1.0 for j in range(3)])
        y = R3 @ x
        out.append(C.c["site_index"]((int(round((y[0] + 1) / 2)),
                                      int(round((y[1] + 1) / 2)),
                                      int(round((y[2] + 1) / 2)))))
    return np.array(out)


PERM = [_perm_of(R3) for R3 in G48]
W48 = []
for P in PERM:
    W = np.zeros((NS, NS))
    for e in range(NS):
        W[P[e], e] = 1.0
    W48.append(W)


def class_of(R3):
    tr, det = round(np.trace(R3)), int(round(np.linalg.det(R3)))
    if det > 0:
        if tr == 3:
            return "E"
        if tr == 0:
            return "C3"
        if tr == 1:
            return "C4"
        w, vecs = np.linalg.eigh(R3)
        ax = vecs[:, int(np.argmax(w))]
        return "C2p" if sum(abs(x) > 1e-9 for x in ax) == 1 else "C2"
    if tr == -3:
        return "i"
    if tr == 0:
        return "S6"
    if tr == -1:
        return "S4"
    w, vecs = np.linalg.eigh(R3)
    nm = vecs[:, int(np.argmin(w))]
    return "sh" if sum(abs(x) > 1e-9 for x in nm) == 1 else "sd"


CLS = [class_of(R3) for R3 in G48]
CHAR = {
    "A1g": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=1, S6=1, sd=1, sh=1, S4=1),
    "A2g": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=1, S6=1, sd=-1, sh=1, S4=-1),
    "Eg": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=2, S6=-1, sd=0, sh=2, S4=0),
    "T1g": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=3, S6=0, sd=-1, sh=-1, S4=1),
    "T2g": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=3, S6=0, sd=1, sh=-1, S4=-1),
    "A1u": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=-1, S6=-1, sd=-1, sh=-1, S4=-1),
    "A2u": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=-1, S6=-1, sd=1, sh=-1, S4=1),
    "Eu": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=-2, S6=1, sd=0, sh=-2, S4=0),
    "T1u": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=-3, S6=0, sd=1, sh=1, S4=-1),
    "T2u": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=-3, S6=0, sd=-1, sh=1, S4=1),
}


def projector(name):
    d = CHAR[name]["E"]
    P = np.zeros((NS, NS), dtype=complex)
    for k in range(48):
        P += CHAR[name][CLS[k]] * W48[k]
    return d * P / 48


chi_site = [int(np.trace(W)) for W in W48]
mult = {n: sum(CHAR[n][CLS[k]] * chi_site[k] for k in range(48)) / 48
        for n in CHAR}
present = {n: m for n, m in mult.items() if abs(m) > 1e-9}
proj = {}
idem = 0.0
for n in present:
    proj[n] = projector(n)
    idem = max(idem, float(np.abs(proj[n] @ proj[n] - proj[n]).max()))
comp = list(present)
basis = {}
for n in comp:
    w, v = np.linalg.eigh(proj[n].real)
    basis[n] = v[:, w > 0.5]

terms = [(i, j, v) for i in range(NS) for j in range(NS)
         for v in itertools.product((-1, 0, 1), repeat=3)]


def key(t):
    i, j, v = t
    best = None
    for R3, P in zip(G48, PERM):
        vv = tuple(int(round(x)) for x in R3 @ np.array(v))
        k = (int(P[i]), int(P[j]), vv)
        if best is None or k < best:
            best = k
    return best


orbs = {}
for t in terms:
    orbs.setdefault(key(t), []).append(t)
orb_list = sorted(orbs.values(), key=lambda m: key(m[0]))


def bloch(mem, q):
    M = np.zeros((NS, NS), dtype=complex)
    for (i, j, v) in mem:
        M[i, j] += np.exp(1j * np.dot(q, v))
    return M + M.conj().T


lam = {n: np.array([np.trace(basis[n].conj().T @ bloch(m, GAM) @ basis[n]).real
                    / basis[n].shape[1] for m in orb_list]) for n in comp}

# the booked pair (14, 50) with weights (-24, +8) — recomputed by the V191
# best-pair rule, then anchored on the artifact (guard T0-i).
best = None
for a in range(len(orb_list)):
    for b in range(a + 1, len(orb_list)):
        dd = lam["T1u"][a] - lam["A1g"][a]
        ee = lam["T1u"][b] - lam["A1g"][b]
        if abs(dd - ee) < 1e-9:
            continue
        w = np.zeros(len(orb_list))
        w[a], w[b] = ee, -dd
        lv = {n: float(w @ lam[n]) for n in comp}
        sep = min(abs(lv[n] - lv["A1g"]) for n in comp
                  if n not in ("A1g", "T1u"))
        if sep < 0.5:
            continue
        dA = [np.zeros((NS, NS), dtype=complex) for _ in range(3)]
        for k in range(3):
            for x in (a, b):
                for (i, j, vv) in orb_list[x]:
                    dA[k][i, j] += w[x] * 1j * vv[k]
        T = np.stack([basis["A1g"].conj().T @ dd2 @ basis["T1u"]
                      for dd2 in dA]).reshape(3, 3)
        ev = np.linalg.eigvalsh(T @ T.conj().T)
        if ev.mean() <= 1e-6:
            continue
        iso = float(np.abs(ev - ev.mean()).max() / ev.mean())
        if ev.mean() > 1e-6 and (best is None
                                 or ev.mean() / (1 + 10 * iso) > best[0]):
            best = (float(ev.mean() / (1 + 10 * iso)), w, lv, iso,
                    float(np.sqrt(ev.mean())), (a, b))
score, WPM, LV, ISO, TSCALE, PAIR = best


def Aq(q):
    o = np.zeros((NS, NS), dtype=complex)
    for x in np.nonzero(np.abs(WPM) > 0)[0]:
        o += WPM[x] * bloch(orb_list[x], q)
    return o


import scipy.linalg as sla  # noqa: E402


def Bq(q, g):
    return sla.expm(-1j * g * Aq(q))


def equiv_defect(g):
    d = 0.0
    for R3, W in zip(G48, W48):
        for q in ([0.3, -0.2, 0.7], [0.9, 0.9, 0.1], [0.1, 0.4, -0.6]):
            qq = np.array(q)
            d = max(d, float(np.abs(W @ Bq(qq, g) @ W.T - Bq(R3 @ qq, g)).max()))
    return d


# ---------------------------------------------------------------------------
# V384 certified lift (verbatim data objects): ALS, KLAM dressing, CARTAN.
# ---------------------------------------------------------------------------
ALS = []
for Pa in V206.P:
    Ar = Pa.reshape(32, D_L, 32, D_L)
    ALS.append(np.einsum("ajbj->ab", Ar) / D_L)
CSTACK = np.stack(V206.CARTAN)  # (5, 32, 32)


def Lc32(g):
    L = np.zeros((32, 32), dtype=np.complex128)
    for lam_i in range(3):
        L += np.exp(1j * (g / 2) * V206.EV[lam_i]) * ALS[lam_i]
    return L


def csum(Y):
    # Cartan content sum: sum_i |sum_{j,k} CSTACK[i,k,j] Y[j,k]|
    return float(np.abs(np.einsum("ikj,jk->i", CSTACK, Y)).sum())


def phi_fact(Mb, Y):
    # norm_x(Mb (x) Y) = |Mb|_1 * csum(Y) / 256
    return float(np.abs(Mb).sum()) * csum(Y) / 256.0


def cert_float(g, nmax):
    """certified 32-dim factor csum((L S^2)^n)/csum(S^n) (q-independent)."""
    S = np.asarray(V206.step(g), dtype=np.complex128)
    M32 = Lc32(g) @ S @ S
    Y = np.eye(32, dtype=np.complex128)
    Wm = np.eye(32, dtype=np.complex128)
    out = {}
    for n in range(1, nmax + 1):
        Y = Y @ M32
        Wm = Wm @ S
        out[n] = csum(Y) / csum(Wm)
    return out


def bondrat_float(Bq_, nmax):
    out = {}
    B2 = Bq_ @ Bq_
    Bn = np.eye(NS, dtype=np.complex128)
    B2n = np.eye(NS, dtype=np.complex128)
    for n in range(1, nmax + 1):
        Bn = Bn @ Bq_
        B2n = B2n @ B2
        out[n] = float(np.abs(B2n).sum()) / float(np.abs(Bn).sum())
    return out


def Fn_float(g, nmax, q=None):
    """factored float chain: F_n = (|B^{2n}|_1/|B^n|_1) * F_n^{cert-32}(g)."""
    q = np.array([g, g, g]) if q is None else np.asarray(q, float)
    cert = cert_float(g, nmax)
    ratio = bondrat_float(Bq(q, g), nmax)
    return {n: ratio[n] * cert[n] for n in cert}, None


def read_win(Fn, nmax, lo=1e-9):
    for n in range(2, nmax + 1):
        v = Fn.get(n)
        if v is not None and lo < abs(v) <= LOOP:
            return n, abs(v) / LOOP
    return None, None


def read_v384(Fn, nmax):
    # V384 anchor convention (window 1e-12): coef = 3 d^10
    for n in range(2, nmax + 1):
        v = Fn.get(n)
        if v is not None and 1e-12 < abs(v) < LOOP:
            d = abs(v) / LOOP
            return n, d, 3.0 * d ** 10
    return None, None, None


# ---------------------------------------------------------------------------
# exact mp chains (V405 convention: mp dps50 on certified float64 entries)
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


def cmp_csum(Y):
    tot = mp.mpf(0)
    for i in range(CSTACK.shape[0]):
        s = mp.mpc(0)
        Ci = CSTACK[i]
        for j in range(32):
            for k in range(32):
                c = Ci[k, j]
                if c != 0:
                    s += mp.mpc(complex(c)) * Y[j][k]
        tot += abs(s)
    return tot


def cmp_expm(Mp, scale_bits):
    # exp(Mp) via taylor + 2^s squaring on mpc entries (8x8, trivial)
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


def chain_mp(g, nmax, dps, q=None):
    """exact mp factored chain; returns {n: F_n} at dps."""
    mp.mp.dps = dps + 6
    q = np.array([g, g, g]) if q is None else np.asarray(q, float)
    Aqf = Aq(q)
    maxabs = float(np.abs(g * Aqf).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * g) * complex(Aqf[a][b]) for b in range(NS)]
                   for a in range(NS)], s_bits)
    Sp = topairs(np.asarray(V206.step(g), dtype=np.complex128), dps)
    Lp = topairs(Lc32(g), dps)
    M32 = cmm(cmm(Lp, Sp), Sp)
    Y = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
         for i in range(32)]
    Wm = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
          for i in range(32)]
    Bn = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    B2 = cmm(Bp, Bp)
    B2n = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
           for i in range(NS)]
    LOOPmp = None  # noqa: F841  (window applies on the float64 side)
    out = {}
    for n in range(1, nmax + 1):
        Y = cmm(Y, M32)
        Wm = cmm(Wm, Sp)
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
        num = cnorm1(B2n) * cmp_csum(Y)
        den = cnorm1(Bn) * cmp_csum(Wm)
        out[n] = complex(num / den)
    return {str(n): out[n] for n in out}


# ---------------------------------------------------------------------------
def closure_k(M, cap=24, tol=1e-8):
    Mk = np.eye(M.shape[0], dtype=np.complex128)
    for k in range(1, cap + 1):
        Mk = Mk @ M
        e = min(float(np.max(np.abs(Mk - np.eye(M.shape[0])))),
                float(np.max(np.abs(Mk + np.eye(M.shape[0])))))
        if e <= tol:
            return k
    return None


def gamma_gap(g):
    """gap at Gamma between bond phases of P(Gamma,g) and internal phases of
    V206.step(g) (V191 convention)."""
    phb = np.angle(np.linalg.eigvals(Bq(GAM, g)))
    phi = np.angle(np.linalg.eigvals(
        np.asarray(V206.step(g), dtype=np.complex128)))
    return float(np.abs(phb[:, None] + phi[None, :]).min())


def main():
    data = {"backend": BACKEND, "COEF_runtime": COEF,
            "REQ_runtime": REQ, "REQ_booked": REQ_BOOKED}
    t0_ok = True

    # ---- T0 (i): V191 artifact READ + recomputation anchored ----------------
    v191 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "alt_step",
        "V191_parity_dirac_cone", "results",
        "v191_parity_dirac_cone.json")))
    art = v191["data"]["construction"]
    dev_pair = int(PAIR != tuple(art["orbits"]))
    dev_w = max(abs(WPM[art["orbits"][0]] - art["weights"][0]),
                abs(WPM[art["orbits"][1]] - art["weights"][1]))
    dev_lv = max(abs(LV[n] - art["levels"][n]) for n in comp)
    dev_T = abs(TSCALE - art["T"])
    eqd = equiv_defect(0.7)
    dev_eq = abs(eqd - art["equivariance_defect"])
    dev_iso = abs(ISO - art["isotropy_defect"])
    site_ok = (all(present.get(n, 0) == 1 for n in
                   ("A1g", "T2g", "A2u", "T1u")) and idem <= 1e-9
               and len(present) == 4)
    rho = v191["rho_comm"]
    cone = v191["cone_anisotropy"]
    t0_ok &= (dev_pair == 0 and dev_w <= 1e-9 and dev_lv <= 1e-9
              and dev_T <= 1e-9 and dev_eq <= 2e-14 and dev_iso <= 1e-14
              and site_ok and abs(rho - 1 / math.sqrt(2)) <= 1e-12
              and cone <= 1e-12)
    chk("T0-i: V191 anchors READ from its artifact (orbits %s weights %s "
        "levels %s T=%.1f; rho_comm %.6f; cone anisotropy %.2e) and the "
        "V191 construction RECOMPUTED agrees (max dev levels %.1e, weights "
        "%.1e, T %.1e, equivariance %.1e, isotropy %.1e; site module "
        "A1g+T2g+A2u+T1u x1, projector idempotence %.1e)"
        % (art["orbits"], art["weights"], art["levels"], TSCALE, rho, cone,
           dev_lv, dev_w, dev_T, dev_eq, dev_iso, idem),
        dev_pair == 0 and dev_w <= 1e-9 and dev_lv <= 1e-9 and dev_T <= 1e-9
        and dev_eq <= 2e-14 and dev_iso <= 1e-14 and site_ok
        and abs(rho - 1 / math.sqrt(2)) <= 1e-12 and cone <= 1e-12)
    data["v191_anchors"] = {"orbits": art["orbits"], "weights": art["weights"],
                            "levels": art["levels"], "T": TSCALE,
                            "equivariance_recomputed": eqd,
                            "isotropy_recomputed": ISO, "site_idem": idem}

    # ---- T0 (ii): the V384 lift anchor on the PUBLISHED engine --------------
    v206 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "scales_loopfactor",
        "V206_clock_tension", "results", "v206_clock_tension.json")))
    anc_ok = True
    anchors = {}
    for tag, g in [("pi/2", math.pi / 2), ("pi/4", math.pi / 4),
                   ("3pi/4", 3 * math.pi / 4), ("1/5rad", 0.2)]:
        # the PUBLISHED lifted engine is G = I_8 (x) step(g): the bond
        # ratio of the factored chain is 1 - the cert factor alone is F_n
        Fn = cert_float(g, 600)
        n, d, coef = read_v384(Fn, 600)
        ref = float(v206["data"]["closure_class"][tag]["coef"]) \
            if tag != "1/5rad" else \
            float(v206["data"]["data_clock"]["coef_at_fifth"])
        dd = abs(coef - ref)
        lim = 1e-8 if tag == "1/5rad" else 5e-3
        anc_ok &= dd < lim
        anchors[tag] = {"coef": coef, "v206": ref, "detune": dd, "n_star": n}
        log("lift anchor %s: n*=%s coef=%.9f detune=%.1e (< %.0e)"
            % (tag, n, coef, dd, lim))
    t0_ok &= anc_ok
    chk("T0-ii: V384 lift anchor re-anchored on the published engine — the "
        "factored chain (bond factor = I8 identity) reproduces coef_at_fifth "
        "to %.1e (<1e-8) and the three closure_class readings to max %.1e "
        "(<5e-3)" % (anchors["1/5rad"]["detune"],
                     max(anchors[t]["detune"]
                         for t in ("pi/2", "pi/4", "3pi/4"))), anc_ok)

    # ---- T0 (iii): factorization guard, 256 tensor vs 32x8 factored ---------
    fg = math.pi / 4 + 1e-8
    Bt = Bq(np.array([fg, fg, fg]), fg)
    St = np.asarray(V206.step(fg), dtype=np.complex128)
    Gt = np.kron(Bt, St)
    Lt = np.kron(np.eye(NS), Lc32(fg))
    MGt = (Lt @ Gt) @ Gt
    GnT = np.eye(Gt.shape[0], dtype=np.complex128)
    B2nF = np.eye(NS, dtype=np.complex128)
    BnF = np.eye(NS, dtype=np.complex128)
    YF = np.eye(32, dtype=np.complex128)
    WF = np.eye(32, dtype=np.complex128)
    MGs = Lc32(fg) @ St @ St
    dev_f = 0.0

    def norm_x_tensor(Xm):
        Xr = Xm.reshape(NS, 32, NS, 32)
        co = np.einsum("ikj,ajbk->abi", CSTACK, Xr)
        return float(np.abs(co).sum() / 256.0)

    Yt = np.eye(Gt.shape[0], dtype=np.complex128)
    dev_f = 0.0
    for n in range(1, 4):
        Yt = Yt @ MGt
        GnT = GnT @ Gt
        YF = YF @ MGs
        WF = WF @ St
        B2nF = B2nF @ Bt @ Bt
        BnF = BnF @ Bt
        # the identity is checked on the two norms THEMSELVES (numerator and
        # denominator), with an absolute floor: at the booked clock the
        # Cartan content of S^2 vanishes (the 4k+2 rungs of the certified
        # ladder), so comparing the F RATIO there would compare float noise
        # with float noise - the ratio is amplified by a cancelled
        # denominator (consigned: F_2 ~ 1.5e10 at pi/4+1e-8)
        a = norm_x_tensor(Yt)
        b = phi_fact(B2nF, YF)
        dev_f = max(dev_f, abs(a - b) / max(abs(a), abs(b), 1.0))
        a = norm_x_tensor(GnT)
        b = phi_fact(BnF, WF)
        dev_f = max(dev_f, abs(a - b) / max(abs(a), abs(b), 1.0))
    t0_ok &= dev_f <= 1e-9
    chk("T0-iii: the exact factorization norm_x(M (x) Y) = |M|_1 csum(Y)/256 "
        "matches the 256-dim tensor definition on BOTH norms (LG G)^n and "
        "G^n, rungs 1..3, relatively to %.1e (<= 1e-9; near-zero rungs "
        "checked absolutely with floor 1 - the F-ratio there is a cancelled "
        "denominator, consigned: F_2 ~ 1.5e10 at the booked clock)" % dev_f,
        dev_f <= 1e-9)
    Fm1 = chain_mp(fg, 1, 50)
    Ff1 = Fn_float(fg, 1)[0][1]
    dev_mf = abs(Fm1["1"] - Ff1)
    t0_ok &= dev_mf <= 1e-10
    chk("T0-iii-b: the exact mp chain at dps50 (taylor+squaring mp expm of "
        "B(q_c,g)) matches the float64 chain at rung 1 to %.1e (<= 1e-10)"
        % dev_mf, dev_mf <= 1e-10)

    if not t0_ok:
        data["next"] = "STEP-BROKEN: T0 failed - no physics decided."
        out = {"id": "V407_paritymix_step_ladder", "tier": 1,
               "status": "STEP-BROKEN", "pass": False, "data": data,
               "checks": checks}
        os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
        with open(os.path.join(HERE, "results",
                               "v407_paritymix_step_ladder.json"), "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        log("STEP-BROKEN")
        return 1

    # ---- T0 (iv): closure and Gamma-gap consignments ------------------------
    cons = {}
    for tag, g in [("pi4_p1em8", fg), ("pi4", math.pi / 4), ("p1em5", 0.2)]:
        qc = np.array([g, g, g])
        cons[tag] = {"closure_order_B_qc": closure_k(Bq(qc, g)),
                     "closure_order_B_Gamma": closure_k(Bq(GAM, g)),
                     "gamma_gap": gamma_gap(g)}
        log("T0-iv consign %s: closure B(q_c)=%s, B(Gamma)=%s, gap_Gamma=%.3e"
            % (tag, cons[tag]["closure_order_B_qc"],
               cons[tag]["closure_order_B_Gamma"], cons[tag]["gamma_gap"]))
    data["clock_consignments"] = cons

    if SMOKE:
        log("SMOKE: T0 all ok; short mp chain follows")

    # ---- float prescan (booked clocks, n <= 600) + grid map (GPU) -----------
    PMAX = 20 if SMOKE else 600
    clocks = {"pi4_p1em8": fg, "pi4": math.pi / 4, "p1em5": 0.2}
    pre = {}
    for tag, g in clocks.items():
        Fn, _ = Fn_float(g, PMAX)
        cr, d = read_win(Fn, PMAX)
        pre[tag] = {"cross": cr, "deficit": d,
                    "sample": {str(n): Fn[n] for n in sorted(Fn)[:60]}}
        log("float prescan %s: cross %s deficit %s" % (tag, cr, d))
    data["prescan_float"] = {t: {k: v for k, v in pre[t].items()
                                 if k != "sample"} for t in pre}

    if not SMOKE:
        t0g = time.time()
        dirs = [(1, 0, 0), (1, 1, 0)]
        gs = [0.05 + (1.60 - 0.05) * i / 95.0 for i in range(96)]
        kappas = [0.02 + (math.pi / 2 - 0.02) * i / 39.0 for i in range(40)]
        qs = [kap * np.array(d3, float) for d3 in dirs for kap in kappas]
        hits, nearest = [], (None, 1e9)
        XP = cp if BACKEND.startswith("cupy") else np
        for g in gs:
            cert = cert_float(g, PMAX)
            Bq_c = Bq(np.array([g, g, g]), g)
            rat_c = bondrat_float(Bq_c, PMAX)
            Fn = {n: rat_c[n] * cert[n] for n in cert}
            cr, d = read_win(Fn, PMAX)
            if d is not None:
                if abs(d - REQ) < nearest[1]:
                    nearest = ((g, "q_c", cr, d), abs(d - REQ))
                if abs(d - REQ) <= 1e-3:
                    hits.append({"g": g, "q": "q_c", "n": cr, "deficit": d,
                                 "closure": closure_k(Bq_c, g)})
            # other momenta: the cert factor is q-INDEPENDENT, only the
            # 8x8 bond ratio chain moves with q - batched on the pinned GPU
            Bs = XP.stack([XP.asarray(Bq(qv, g)) for qv in qs])
            B2s = Bs @ Bs
            I8t = XP.tile(XP.eye(NS), (len(qs), 1, 1))
            Bn, B2n = I8t.copy(), I8t.copy()
            done = np.zeros(len(qs), dtype=bool)
            for n in range(2, PMAX + 1):
                Bn = Bn @ Bs
                B2n = B2n @ B2s
                Fv = np.asarray((XP.abs(B2n).sum(axis=(1, 2))
                                 / XP.abs(Bn).sum(axis=(1, 2)))
                                * cert[n])
                inw = (~done) & (np.abs(Fv) > 1e-9) & (np.abs(Fv) <= LOOP)
                for qi in np.nonzero(inw)[0]:
                    done[qi] = True
                    dq = float(abs(Fv[qi])) / LOOP
                    if abs(dq - REQ) < nearest[1]:
                        nearest = ((g, list(qs[qi]), int(n), dq),
                                   abs(dq - REQ))
                    if abs(dq - REQ) <= 1e-3:
                        hits.append({"g": g, "q": [float(x) for x in qs[qi]],
                                     "n": int(n), "deficit": dq,
                                     "closure": closure_k(Bq(qs[qi], g), g)})
        data["grid_scan"] = {"points": 96 * (1 + 2 * 40),
                             "band_hits": hits[:50],
                             "n_hits": len(hits),
                             "nearest_deficit_to_REQ": nearest[1],
                             "nearest_point": nearest[0]}
        log("grid scan: %d points on %s, %d near-band hits, nearest deficit "
            "to door %.4e (%.0fs)" % (data["grid_scan"]["points"], BACKEND,
                                      len(hits), nearest[1],
                                      time.time() - t0g))

    # ---- exact mp chains at the booked clocks -------------------------------
    res = {}
    gate_pass = False
    for tag, g in clocks.items():
        crf = pre[tag]["cross"]
        df = pre[tag]["deficit"]
        NM = 20 if SMOKE else (min(400, max(120, crf + 40)) if crf else 120)
        t0c = time.time()
        Fm = chain_mp(g, NM, 50)
        cr, d = None, None
        for n in range(2, NM + 1):
            v = abs(Fm[str(n)])
            if 1e-9 < v <= LOOP:
                cr, d = n, v / LOOP
                break
        # booked extension rule (second addendum): divergence of the float
        # and mp readings - different crossing, or deficit disagreeing
        # beyond the float64 ladder noise (1e-7) - extends the mp chain to
        # 400 exactly as V404/V405.
        diverge = ((cr is None) != (crf is None)
                   or (cr is not None and crf is not None and cr != crf)
                   or (d is not None and df is not None
                       and abs(d - df) > 1e-7))
        if diverge and not SMOKE and NM < 400:
            log("mp reading differs from float (cr %s vs %s, deficit %s vs "
                "%s) - extending to 400" % (cr, crf, d, df))
            NM = 400
            t0c = time.time()
            Fm = chain_mp(g, NM, 50)
            for n in range(2, NM + 1):
                v = abs(Fm[str(n)])
                if 1e-9 < v <= LOOP:
                    cr, d = n, v / LOOP
                    break
        gate = None if d is None else abs(d - REQ)
        if gate is not None and gate <= 5e-4:
            gate_pass = True
        res[tag] = {"g": g, "cross_mp": cr, "deficit_mp": d,
                    "gate_vs_runtime": gate, "nmax_mp": NM,
                    "deficit_float": pre[tag]["deficit"],
                    "landscape_mp_sample": {k: Fm[k] for k in
                                            sorted(Fm, key=int)[:120]}}
        log("mp %s (dps50, n<=%d, %.0fs): cross %s deficit %s gate %s"
            % (tag, NM, time.time() - t0c, cr, d,
                               "None" if gate is None else "%.6f" % gate))
    data["mp_read"] = res

    gapped = all(cons[t]["gamma_gap"] > 1e-8 for t in cons)
    if gate_pass:
        status = ("PARITYMIX-SUPPLIES-MU (a booked clock passes the 5e-4 "
                  "door on the parity-mixing step)%s - confirmation battery "
                  "BEFORE any claim; paper UNCHANGED"
                  % (" - ENGINE GAPPED at the booked clocks (gap consigned): "
                     "the claim is conditional on the gapless engine"
                     if gapped else ""))
        data["next"] = ("battery (V404 pattern): independent replay dps80, "
                        "second lift convention, content census on the "
                        "parity-mixing engine, BEFORE any paper contact")
    else:
        near = min((r["gate_vs_runtime"] for r in res.values()
                    if r["gate_vs_runtime"] is not None), default=None)
        ngrid = data.get("grid_scan", {}).get("nearest_deficit_to_REQ")
        status = ("PARITYMIX-MAP (the parity-mixing step of V191, put to the "
                  "certified ladder through the forced lift: %s; nearest "
                  "booked-clock deficit-to-door %s, nearest grid point %s; "
                  "the bond ratio |B^2n|_1/|B^n|_1 never carries the -2.6%% "
                  "displacement at the booked clocks; paper UNCHANGED)"
                  % ("no crossing in the mp window"
                     if all(r["cross_mp"] is None for r in res.values())
                     else "crossings found with deficits "
                     + ", ".join("%s" % r["deficit_mp"]
                                 for r in res.values()
                                 if r["deficit_mp"] is not None),
                     near, ngrid))
    ok = all(c[1] for c in checks)
    out = {"id": "V407_paritymix_step_ladder", "tier": 1,
           "property": "the certified ladder (V384 forced lift, exact "
                       "tensor factorization) on the V191 parity-mixing "
                       "hopping step - the only step class named by the "
                       "parity theorem - V405/V406 constraint 2 (no "
                       "crushing) tested off the automaton's circuit class",
           "status": status, "pass": ok, "data": data, "checks": checks}
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results",
                           "v407_paritymix_step_ladder.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status[:200])
    return 0


if __name__ == "__main__":
    sys.exit(main())
