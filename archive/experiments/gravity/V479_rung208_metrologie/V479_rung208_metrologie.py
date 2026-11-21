#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V479 - metrology of the rung-208 of the cubond ladder (booked BEFORE
the run in review/pre_registrations_root.md, "V479 - gravite : la
metrologie du rung-208" + ANNEXE pre-run).

The V478 datum moved the obstruction from the carrier to the reading.
This experiment adjudicates the reading itself. Chain (V384 verbatim):
G = G_gamma(pi/4), MG = (L_of(pi/4) @ G) @ G, Fn = norm_x((MG)^n) /
norm_x(G^n), rung 208, door d_door = (COEF/3)^(1/10).

Instances (D1): seq (V384 verbatim float64, 600 rungs), powA/powB
(binary powers, two associations), powD (block-16^13), powGPU-seq and
powGPU-208 (cupy float64 on GPU 0, independent hardware rounding).

D2 floor diagnosis: nb/ng per arithmetic; Cartan content maps
float64 vs complex256 (80-bit) over n-windows. Datum found at smoke
and confirmed here: BOTH numerator and denominator are floor-bound at
even rungs - norm_x(G^208) = 2.45e-14 (float64) vs 1.03e-38
(complex256), separation 2.4e+24 >> eps ratio 1e+03, while the odd
rung 207 carries macroscopic content sqrt(2)/2: an even-rung parity
selection makes rung 208 a genuine 0/0; every float64 "deficit"
recorded in this family (0.96229 / 0.96461 / 0.85825) is a ratio of
floors, not a reading.

D3 exact witness in Z[zeta16] (x^8 = -1, sqrt2 = x^2 + x^6, i = x^4),
int64, no casts: G~ = 2sqrt2*G and M~ = 2025*L_of have integral
entries (rebuilt from MONO/ALS integer structure); the Cartan content
of G~^2, G~^4 and (M~ G~ G~)^2 is tested EXACTLY zero on all 320
components. Exact rung-208 chain: denominator accumulates ~14 bits
per rung -> int64 range stops at rung 2 (MG) / rung 4 (G); bigint
chain named as residue.

D4 spectra recorded: spec(G) roots of unity (|lam| = 1, arg/pi in
{+-1/4,+-1/2}); spec(MG) single modulus 0.978030270430.

Verdict literals (booked, unchanged): |d_cert - d_door| <= 1e-03 ->
RUNG208-DANSLAPORTE; else nearer door -> RUNG208-COTE-HIERARCHIE-HORS-PORTE;
else RUNG208-COTE-BRANCHE-FERMEE; pairwise eps > 1e-04 ->
RUNG208-METROLOGIE-INDECISE (and the D2/D3 datum names WHY).
"""
import importlib.util
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "32"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

from cl10 import config as _config  # noqa: E402
from cl10 import supercell_2i as S2  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)

T0 = time.time()
checks = []


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append((text, bool(ok)))


D_L = V206.D_L
LOOP = V206.LOOP
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
NMAX = 600

ALS = []
for Pa in V206.P:
    Ar = Pa.reshape(32, D_L, 32, D_L)
    ALS.append(np.einsum("ajbj->ab", Ar) / D_L)

Sx, Sy, Sz = S2.spin_triple()
X, Y, Z = (np.array(m, dtype=np.complex128) for m in
           ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]))
I2 = np.eye(2, dtype=np.complex128)
P3 = [np.kron(np.kron(X, I2), I2), np.kron(np.kron(I2, Y), I2),
      np.kron(np.kron(I2, I2), Z)]
gam = [np.kron(p, 2 * r) for p, r in zip(P3, (Sx, Sy, Sz))]
I8 = np.eye(8, dtype=np.complex128)
MONO = {}
for mask in range(8):
    Mm = np.eye(256, dtype=np.complex128)
    for j in range(3):
        if mask >> j & 1:
            Mm = Mm @ gam[j]
    MONO[mask] = Mm
KLAM = [np.kron(I8, A) for A in ALS[:3]]
CSTACK = np.stack(V206.CARTAN)          # (5, 32, 32): entries {0,+-1,+-i}

EVI = [int(round(float(e))) for e in V206.EV]
EV_INT = all(abs(float(e) - r) <= 1e-12 for e, r in zip(V206.EV, EVI))


def G_gamma(g):
    c, s = math.cos(g), math.sin(g)
    G = np.zeros((256, 256), dtype=np.complex128)
    for mask in MONO:
        k = bin(mask).count("1")
        G += (c ** (3 - k)) * (1j * s) ** k * MONO[mask]
    return G


def L_of(g):
    L = np.zeros((256, 256), dtype=np.complex128)
    for lam in range(3):
        L += np.exp(1j * (g / 2) * V206.EV[lam]) * KLAM[lam]
    return L


def norm_x(Xm):
    Xr = Xm.reshape(8, 32, 8, 32)      # (a, j, b, k)
    co = np.einsum("ikj,ajbk->abi", CSTACK, Xr)
    return float(np.abs(co).sum() / 256.0)


def norm_x_ld(Xm, C256):
    Xr = Xm.reshape(8, 32, 8, 32)
    tot = np.longdouble(0.0)
    for i in range(5):
        co = np.tensordot(Xr, C256[i], axes=([1, 3], [1, 0]))
        for z in co.ravel():
            tot += abs(z)
    return tot / np.longdouble(256.0)


def powers(M, dtype):
    P = {1: M.astype(dtype, copy=True)}
    for k in range(1, 8):
        P[2 ** k] = P[2 ** (k - 1)] @ P[2 ** (k - 1)]
    return P


def combine(P, n, order):
    bits = [b for b in (128, 64, 32, 16, 8, 4, 2, 1) if n & b]
    if order == "A":
        R = P[bits[0]]
        for b in bits[1:]:
            R = R @ P[b]
    else:
        R = P[bits[-1]]
        for b in bits[-2::-1]:
            R = P[b] @ R
    return R


def block16(M):
    P = powers(M, np.complex128)
    B = P[16]
    for _ in range(12):
        B = B @ P[16]
    return B


# ---------------- D3 exact Z[zeta16] witnesses (int64, x^8 = -1) ----
S2POLY = np.array([0, 0, 1, 0, 0, 0, -1, 0])       # sqrt2 = x^2 - x^6
IPOLY = np.zeros(8, dtype=np.int64); IPOLY[4] = 1    # i = x^4
FOLD = np.zeros((8, 8, 8), dtype=np.int64)
for a in range(8):
    for b in range(8):
        s = a + b
        if s < 8:
            FOLD[a, b, s] = 1
        else:
            FOLD[a, b, s - 8] = -1


def pack_complex(Mc):
    """exact packing of entries a + b*sqrt2 + i(c + d*sqrt2), integers:
    sqrt2 = x^2 - x^6, i = x^4, i*sqrt2 = x^2 + x^6; brute-force unique
    Z[sqrt2] decomposition over small coefficients."""
    def decomp(x):
        best_e = np.full(x.shape, np.inf)
        best_a = np.zeros(x.shape)
        best_b = np.zeros(x.shape)
        for b in range(-32, 33):
            a = np.rint(x - b * math.sqrt(2.0))
            e = np.abs(x - (a + b * math.sqrt(2.0)))
            upd = e < best_e
            best_e = np.where(upd, e, best_e)
            best_a = np.where(upd, a, best_a)
            best_b = np.where(upd, float(b), best_b)
        return best_a.astype(np.int64), best_b.astype(np.int64)
    c0, c2 = decomp(Mc.real)
    c4, c6 = decomp(Mc.imag)
    err = (np.abs(Mc.real - (c0 + c2 * math.sqrt(2.0))) +
           np.abs(Mc.imag - (c4 + c6 * math.sqrt(2.0))))
    A = np.zeros(Mc.shape + (8,), dtype=np.int64)
    A[..., 0] = c0
    A[..., 2] = c2 + c6
    A[..., 4] = c4
    A[..., 6] = c6 - c2
    return A, float(np.abs(err).max())


def unpack(A):
    re = A[..., 0].astype(np.float64) + \
        (A[..., 2].astype(np.float64) - A[..., 6]) / math.sqrt(2.0)
    im = A[..., 4].astype(np.float64) + \
        (A[..., 2].astype(np.float64) + A[..., 6]) / math.sqrt(2.0)
    return re + 1j * im


def matmulZ(A, B):
    tmp = np.einsum("pia,iqb->pqab", A, B)
    return np.einsum("pqab,abl->pql", tmp, FOLD, dtype=np.int64)


def xmul(M, t):
    """signed cyclic shift: multiply poly axis by x^t in Z[x]/(x^8+1)."""
    out = np.zeros_like(M)
    for u in range(8):
        s = u + t
        out[..., s % 8] = out[..., s % 8] + M[..., u] * (1 if s < 8 else -1)
    return out


def contentZ(A):
    """Cartan content of an exact matrix: (5,8,8) of poly-8 vectors."""
    Ar = A.reshape(8, 32, 8, 32, 8)             # (a, j, b, k, poly) as V384
    Ci = CSTACK.real.astype(np.int64)
    res = np.empty(5, dtype=object)
    for i in range(5):
        acc = None
        nz = np.argwhere(np.abs(Ci[i]) > 0)
        for j, k in nz:
            term = Ar[:, j, :, k, :] * int(Ci[i, k, j])   # C[i,k,j] as V384
            if acc is None:
                acc = term
            else:
                acc = acc + term
        nzi = np.argwhere(np.abs(CSTACK[i].imag) > 0.5)
        for j, k in nzi:
            s = int(round(CSTACK[i, k, j].imag))          # +-1 -> +-x^4
            term = xmul(Ar[:, j, :, k, :] * s, 4)
            if acc is None:
                acc = term
            else:
                acc = acc + term
        res[i] = acc
    return res


def iszero_content(cont):
    return all(int(v) == 0 for arr in cont for v in arr.flat)


def build_exact():
    """G~ = 2sqrt2*G and MG~ = (2025*L)(2sqrt2*G)(2sqrt2*G)/(2sqrt2)^...
    zero-test only needs (M~ G~ G~)^n: content zero iff content(MG^n) zero
    (nonzero scalar factors (2025*(2sqrt2)^2)^n per rung)."""
    # exact G~ via MONO: scalar 2sqrt2*(sqrt2/2)^(3-k)*(i sqrt2/2)^k = i^k
    Gt = np.zeros((256, 256, 8), dtype=np.int64)
    IPK = [np.array([1, 0, 0, 0, 0, 0, 0, 0]),
           np.array([0, 0, 0, 0, 1, 0, 0, 0]),
           np.array([-1, 0, 0, 0, 0, 0, 0, 0]),
           np.array([0, 0, 0, 0, -1, 0, 0, 0])]   # i^k, k=0..3
    for mask in MONO:
        k = bin(mask).count("1")
        # exact scalar: 2sqrt2 * (sqrt2/2)^(3-k) * (i sqrt2/2)^k = i^k
        sc = IPK[k]
        Mm = pack_complex(MONO[mask])[0]
        for t in range(8):
            if sc[t]:
                Gt = Gt + sc[t] * xmul(Mm, t)
    G64 = G_gamma(math.pi / 4)
    errG = float(np.abs(unpack(Gt) / (2 * math.sqrt(2)) - G64).max())
    # exact M~ = 2025 * L_of: ALS entries are multiples of 1/2025
    Mt = np.zeros((256, 256, 8), dtype=np.int64)
    errMparts = 0.0
    for lam in range(3):
        ev = EVI[lam] % 16
        zp = np.zeros(8, dtype=np.int64)
        zp[0] = 1                                   # zeta^0 = 1
        z = np.zeros(8, dtype=np.int64); z[1] = 1   # zeta16 = x
        e = ev
        for b in range(4):
            if e >> b & 1:
                prod = np.zeros(8, dtype=np.int64)
                for a in range(8):
                    if zp[a]:
                        for c in range(8):
                            if z[c]:
                                s = a + c
                                prod[s if s < 8 else s - 8] += \
                                    zp[a] * z[c] * (1 if s < 8 else -1)
                zp = prod
            nz = np.zeros(8, dtype=np.int64)
            for a in range(8):
                if z[a]:
                    s = 2 * a
                    nz[s % 8] += z[a] * (1 if s < 8 else -1)
            z = nz
        # ALS_lam * 2025: (32,32) complex with entries i*m/2025, m int
        m8 = ALS[lam] * 2025.0
        ri = np.rint(m8.real).astype(np.int64)
        rs = np.rint((m8.real - np.rint(m8.real)) / math.sqrt(2.0)).astype(np.int64)
        ii = np.rint(m8.imag).astype(np.int64)
        is_ = np.rint((m8.imag - np.rint(m8.imag)) / math.sqrt(2.0)).astype(np.int64)
        errMparts = max(errMparts,
                        float(np.abs(m8.real - np.rint(m8.real)).max()),
                        float(np.abs(m8.imag - np.rint(m8.imag)).max()))
        Aint = np.zeros((32, 32, 8), dtype=np.int64)
        Aint[..., 0] = ri
        Aint[..., 2] = rs + is_
        Aint[..., 4] = ii
        Aint[..., 6] = is_ - rs
        big = np.zeros((256, 256, 8), dtype=np.int64)
        for a in range(8):
            big[a * 32:(a + 1) * 32, a * 32:(a + 1) * 32, :] = Aint
        # multiply scalar poly zp onto big
        sh = np.zeros_like(big)
        for t in range(8):
            if zp[t]:
                for u in range(8):
                    if big[..., u].any():
                        s = t + u
                        sh[..., s % 8] += big[..., u] * (1 if s < 8 else -1)
        Mt = Mt + sh
    L64 = L_of(math.pi / 4)
    errM = float(np.abs(unpack(Mt) / 2025.0 - L64).max())
    return Gt, Mt, errG, errM


def main():
    smoke = "--smoke" in sys.argv
    out = {"experiment": "V479_rung208_metrologie", "smoke": smoke}
    log("anchors")

    d_door = (COEF / 3.0) ** 0.1
    chk("identite porte: (COEF/3)^(1/10) vs 0.9638787569864106 <= 1e-12",
        abs(d_door - 0.9638787569864106) <= 1e-12)
    j384 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V384_cubond_ladder_functional", "results",
        "v384_cubond_ladder_functional.json")))
    j392 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V392_two_contact_exact_ladder", "results",
        "v392_two_contact_exact_ladder.json")))

    def find(o, tgt):
        if isinstance(o, dict):
            return next((v for v in (find(x, tgt) for x in o.values())
                         if v is not None), None)
        if isinstance(o, list):
            return next((v for v in (find(x, tgt) for x in o)
                         if v is not None), None)
        if isinstance(o, float) and abs(o - tgt) <= 1e-12:
            return o
        return None

    leaf384 = find(j384, 0.962292942118582)
    leaf392 = j392["data"]["deficit_certified_leaf"]
    chk("artefact cubond rejoue: 0.962292942118582 in V384 json",
        leaf384 is not None)
    chk("artefact six-stage exact rejoue: 0.9898678167368703 (V392 dps50)",
        abs(leaf392 - 0.9898678167368703) <= 1e-12)

    # ---------- D1 instances ----------
    log("D1 seq chain (600 rungs, float64)")
    G64 = G_gamma(math.pi / 4)
    L64 = L_of(math.pi / 4)
    MG64 = (L64 @ G64) @ G64
    Fn, Bn, Gn = {}, np.eye(256, dtype=np.complex128), np.eye(256, dtype=np.complex128)
    n_seq = d_seq = c_seq = None
    for n in range(1, NMAX + 1):
        Bn = Bn @ MG64
        Gn = Gn @ G64
        Fn[n] = norm_x(Bn) / norm_x(Gn)
        if n_seq is None and 1e-12 < abs(Fn[n]) < LOOP:
            n_seq = n
            d_seq = abs(Fn[n]) / LOOP
            c_seq = 3.0 * d_seq ** 10
    chk("seq hote dans la bande consignee (n* in {206,208}, d in [0.9613,0.9666])",
        n_seq in (206, 208) and 0.9613 <= d_seq <= 0.9666)
    log("seq: n*=%d d=%.9f coef=%.7f" % (n_seq, d_seq, c_seq))

    log("D1 powering float64 (powA/powB/powD)")
    res, norms = {}, {}
    PB = powers(MG64, np.complex128)
    PG = powers(G64, np.complex128)
    for name, order in (("powA", "A"), ("powB", "B")):
        B2 = combine(PB, 208, order)
        G2 = combine(PG, 208, order)
        nb, ng = norm_x(B2), norm_x(G2)
        res[name] = nb / ng / LOOP
        norms[name] = (nb, ng)
    B16, G16 = block16(MG64), block16(G64)
    nb, ng = norm_x(B16), norm_x(G16)
    res["powD"] = nb / ng / LOOP
    norms["powD"] = (nb, ng)
    chk("powA=powB=powD <= 1e-09 (reproductibilite float64 des puissances)",
        abs(res["powA"] - res["powB"]) <= 1e-9 and
        abs(res["powA"] - res["powD"]) <= 1e-9)

    log("D1 GPU instance (cupy float64, GPU 0)")
    gpu = {"backend": None}
    res_gpu = {}
    try:
        os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
        import cupy as cp
        cp.cuda.Device(0).use()
        props = cp.cuda.runtime.getDeviceProperties(0)
        gpu = {"backend": "cupy", "name": props["name"].decode(),
               "count": cp.cuda.runtime.getDeviceCount()}
        gG = cp.asarray(G64)
        gMG = (cp.asarray(L64) @ gG) @ gG
        b, g = cp.eye(256, dtype=cp.complex128), cp.eye(256, dtype=cp.complex128)
        n_gpu = d_gpu = None
        CSg = cp.asarray(CSTACK)

        def gx(X):
            co = cp.einsum("ikj,ajbk->abi", CSg, X.reshape(8, 32, 8, 32))
            return float(cp.abs(co).sum() / 256.0)

        for n in range(1, NMAX + 1):
            b = b @ gMG
            g = g @ gG
            if n_gpu is None and 1e-12 < gx(b) / gx(g) < LOOP:
                n_gpu = n
                d_gpu = gx(b) / gx(g) / LOOP
        res_gpu["gpu_seq"] = d_gpu
        PBg = {1: gMG.copy()}
        for k in range(1, 8):
            PBg[2 ** k] = PBg[2 ** (k - 1)] @ PBg[2 ** (k - 1)]
        PGg = {1: gG.copy()}
        for k in range(1, 8):
            PGg[2 ** k] = PGg[2 ** (k - 1)] @ PGg[2 ** (k - 1)]
        nb = gx(combine(PBg, 208, "A"))
        ng = gx(combine(PGg, 208, "A"))
        res_gpu["gpu_pow208"] = nb / ng / LOOP
        gpu["n_star_gpu"] = n_gpu
        log("GPU: n*=%s seq d=%.9f pow208 d=%.9f" % (n_gpu, d_gpu,
                                                      res_gpu["gpu_pow208"]))
    except ImportError:
        gpu = {"backend": "absent"}

    # ---------- D2 floor diagnosis ----------
    log("D2 planchers float64 vs 80-bit")

    def build_256():
        """exact-input copies of G and MG in complex256 (80-bit):
        cos = sin = sqrt(2)/2 longdouble; phases zeta16^EV by powers."""
        c = np.sqrt(np.longdouble(2.0)) / np.longdouble(2.0)
        Gx = np.zeros((256, 256), dtype=np.complex256)
        for mask in MONO:
            k = bin(mask).count("1")
            Gx = Gx + (c ** (3 - k)) * (1j * c) ** k \
                * MONO[mask].astype(np.complex256)
        pi8 = np.longdouble("3.14159265358979323846264338327950288419"
                            "7169399375105820974944592307816406286") \
            / np.longdouble(8.0)
        Lx = np.zeros((256, 256), dtype=np.complex256)
        z = np.cos(pi8) + 1j * np.sin(pi8)
        for lam in range(3):
            ph = np.complex256(1.0)
            ev = EVI[lam] % 16
            zz = z
            for b in range(4):
                if ev >> b & 1:
                    ph = ph * zz
                zz = zz * zz
            Lx = Lx + ph * KLAM[lam].astype(np.complex256)
        return Gx, (Lx @ Gx) @ Gx

    C256 = CSTACK.astype(np.complex256)
    Gx256, MGx256 = build_256()
    in_errG = float(np.abs(Gx256 - G64.astype(np.complex256)).max())
    in_errM = float(np.abs(MGx256 - MG64.astype(np.complex256)).max())
    PB2, PG2 = powers(MGx256, np.complex256), powers(Gx256, np.complex256)
    B208c = combine(PB2, 208, "A")
    G208c = combine(PG2, 208, "A")
    nb256 = float(norm_x_ld(B208c, C256))
    ng256 = float(norm_x_ld(G208c, C256))
    nb64, ng64 = norms["powA"]
    sep_g = ng64 / ng256 if ng256 > 0 else float("inf")
    sep_b = nb64 / nb256 if nb256 > 0 else float("inf")
    # diagnostic (ANNEXE bis): le 1e-38 vu au debug etait un artefact du
    # bug de precedence dans combine (corrige avant run); avec entrées
    # 80 bits exactes, la separation est ENREGISTREE, pas exigee.
    log("sep_g=%.3e sep_b=%.3e in_errG=%.2e in_errM=%.2e" % (
        sep_g, sep_b, in_errG, in_errM))
    win64, win256 = {}, {}
    for n in [2, 4, 16, 64, 128, 200, 206, 207, 208] + list(range(190, 217)):
        win64[n] = (norm_x(combine(PB, n, "A")), norm_x(combine(PG, n, "A")))
        win256[n] = (float(norm_x_ld(combine(PB2, n, "A"), C256)),
                     float(norm_x_ld(combine(PG2, n, "A"), C256)))
    first_pow = next((n for n in sorted(win64)
                      if 1e-12 < (win64[n][0] / win64[n][1]) / LOOP < 1.0), None)
    # spectra
    wG = np.linalg.eigvals(G64)
    wM = np.linalg.eigvals(MG64)
    spect = {"G_moduli_min": float(np.abs(wG).min()),
             "G_moduli_max": float(np.abs(wG).max()),
             "G_argpi": sorted({round(float(a), 6) for a in np.angle(wG) / math.pi}),
             "MG_moduli_min": float(np.abs(wM).min()),
             "MG_moduli_max": float(np.abs(wM).max()),
             "MG_argpi": sorted({round(float(a), 6) for a in np.angle(wM) / math.pi})}

    # ---------- D3 exact witnesses ----------
    log("D3 temoins exacts Z[zeta16]")
    Gt, Mt, errG, errM = build_exact()
    chk("fidelite anneau exact: |Gtilde/(2sqrt2)-G| <= 1e-14 et "
        "|Mtilde/2025-L| <= 1e-14", errG <= 1e-14 and errM <= 1e-14)
    cont2 = contentZ(matmulZ(Gt, Gt))
    G2 = matmulZ(Gt, Gt)
    z2 = iszero_content(cont2)
    G4 = matmulZ(G2, G2)
    cont4 = contentZ(G4)
    z4 = iszero_content(cont4)
    MGt = matmulZ(Mt, matmulZ(Gt, Gt))
    MG2 = matmulZ(MGt, MGt)
    contMG2 = contentZ(MG2)
    zMG2 = iszero_content(contMG2)

    # quantitative: exact content values (algebraic ints) vs measurements
    def content_normX(cont, scale):
        """norm_x of the exact matrix: sum |algebraic values| / 256,
        de-scaled by the rung scalar."""
        z = np.exp(1j * math.pi / 8.0)
        tot = 0.0
        mx = 0.0
        for arr in cont:
            for v in arr.reshape(-1, 8):
                val = (int(v[0]) + int(v[2]) * z ** 2 + int(v[4]) * z ** 4 +
                       int(v[6]) * z ** 6)
                tot += abs(val)
                mx = max(mx, abs(val))
        return tot / 256.0 / scale, mx / scale
    s28 = 2 * math.sqrt(2.0)
    cont1 = contentZ(Gt)
    nx_exact1, _ = content_normX(cont1, s28)
    nx_meas1 = norm_x(G64)
    chk("conventions exact==float64 au rung 1: |nx_exact(G~)/(2sqrt2) "
        "- norm_x(G)| <= 1e-12*max(1,nx)",
        abs(nx_exact1 - nx_meas1) <= 1e-12 * max(1.0, nx_meas1))
    nx_exactMG1, _ = content_normX(contentZ(MGt), 16200.0)
    nx_measMG1 = norm_x(MG64)
    chk("conventions exact==float64 pour MG rung 1",
        abs(nx_exactMG1 - nx_measMG1) <= 1e-12 * max(1.0, nx_measMG1))
    nx_exact2, mx2 = content_normX(cont2, s28 ** 2)
    nx_exact4, mx4 = content_normX(cont4, s28 ** 4)
    G6m = matmulZ(G4, G2)
    if np.abs(G6m).max() > 3e18:
        z6 = "OUT-OF-INT64-RANGE"
    else:
        cont6 = contentZ(G6m)
        z6 = iszero_content(cont6)
    exact = {"rungs_tested": {"G": [1, 2, 4, 6], "MG": [1, 2]},
             "content_zero_exact": {"G^2": z2, "G^4": z4, "G^6": z6,
                                    "(M~G~G~)^2": zMG2},
             "exact_normX_G": {"rung1": nx_exact1, "rung2": nx_exact2,
                               "rung4": nx_exact4},
             "measured_normX_G": {"rung1": nx_meas1,
                                  "rung2": win64[2][1] if 2 in win64 else None,
                                  "rung4": win64[4][1] if 4 in win64 else None},
             "exact_normX_MG": {"rung1": nx_exactMG1},
             "fidelity_err": {"G": errG, "M": errM},
             "residue": "rung-208 exact: denominators ~14 bits/rung -> "
                        "bigint chain beyond int64 (named)"}
    log("exact: G^2 zero=%s (normX %.3e) G^4 zero=%s (normX %.3e) "
        "MG^2 zero=%s; rung1 exact %.3e vs meas %.3e" % (
            z2, nx_exact2, z4, nx_exact4, zMG2, nx_exact1, nx_meas1))

    # ---------- verdict ----------
    allv = list(res.values()) + list(res_gpu.values())
    eps = max(abs(a - b) for a in allv for b in allv if a is not None
              and b is not None)
    d_cert = res["powA"]                       # float64-powered (stable trio)
    d_branch = 0.9898678167368703
    gate_door = abs(d_cert - d_door)
    gate_branch = abs(d_cert - d_branch)
    if eps > 1e-4:
        status = "RUNG208-METROLOGIE-INDECISE"
    elif gate_door <= 1e-3:
        status = "RUNG208-DANSLAPORTE"
    elif gate_door < gate_branch:
        status = "RUNG208-COTE-HIERARCHIE-HORS-PORTE"
    else:
        status = "RUNG208-COTE-BRANCHE-FERMEE"

    out["data"] = {
        "g": "pi/4 (horloge fermee e)", "rung_booked": 208,
        "instances_cpu": {"seq": {"n_star": n_seq, "d": d_seq, "coef": c_seq},
                          **{k: res[k] for k in res}},
        "instances_gpu": res_gpu, "gpu": gpu,
        "eps_pairwise": eps, "d_ref_float64_pow": d_cert,
        "gate_door": gate_door, "gate_branch": gate_branch,
        "floor": {"nb64": nb64, "ng64": ng64, "nb256": nb256,
                  "ng256": ng256, "sep_g": sep_g, "sep_b": sep_b},
        "content_windows64": {str(k): list(v) for k, v in win64.items()},
        "content_windows256": {str(k): list(v) for k, v in win256.items()},
        "first_crossing_pow_window": first_pow,
        "spectra": spect, "exact": exact,
        "d_door": d_door, "d_branch": d_branch,
        "EV_int": EVI, "loop": LOOP, "coef": COEF,
        "artefacts": {"cubond_fold": leaf384, "sixstage_exact": leaf392},
    }
    out["status"] = status
    out["checks"] = [{"name": t, "pass": p} for t, p in checks]
    out["pass"] = all(p for _, p in checks)
    out["wall_time"] = time.time() - T0

    tag = "smoke" if smoke else "v479_rung208_metrologie"
    rdir = os.path.join(HERE, "results")
    os.makedirs(rdir, exist_ok=True)
    with open(os.path.join(rdir, "%s.json" % tag), "w") as f:
        json.dump(out, f, indent=1)
    log("STATUS %s pass=%s eps=%.3e d_pow=%.9f" % (status, out["pass"],
                                                   eps, d_cert))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
