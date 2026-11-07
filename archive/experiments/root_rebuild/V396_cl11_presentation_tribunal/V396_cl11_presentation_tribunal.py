#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V396 - the Cl(11,0) presentation tribunal: construct and judge the
named candidate presentation V394's target demanded (booked BEFORE the
run in review/pre_registrations_root.md, "V396_cl11_presentation_tribunal").

The candidate: Cl(11,0) on the SAME certified 32-module, with the new
generator h_11 = i W (W = the Cl(10,0) volume element, W^2 = -I - a
published fact). The 55 spin(11) bivectors T_ab = i h_a h_b (45
certified planes) and T_a,11 = i h_a h_11 = -(H_a W) (10 mixed,
T^2 = +I) form the complete bivector set of Spin(11): a LEGITIMATE
Lie-admissible circuit class, unlike Hodge-dual "higher-form" planes
(rank 8/9/10), which this dossier also kills on the machine: their
cos/sin factor is not the exponential (hyperbolic mismatch, dev 0.090
at the booked g = 0.3, 0.811 at 0.9). Internal layer unchanged: same module, same 5 Cartan
generators, same 16 certified weights.

Judged gates: G0 unitarity (55 involutions + 55-factor product to
1e-12); G1 closure (pi*p/q grid q <= 60 + distance at the fifth,
k <= 64); G2 the EXACT ladder with the 55-plane G and the rebuilt
exact skeleton at 55 (structure constants via V79, TL on 32 x 55,
DERIVED EIGS11 with a half-integer guard and an EXACT Fraction check
that the Lagrange blocks resolve the identity on the 32-module,
Lagrange blocks with D_L = 55): chains at pi/4@1e-8 and at 1/5,
nmax 400, crossing floor 1e-9. SUPPLY GATE:
|deficit - 0.9638787569864106| <= 1e-9 at the Cl11 first crossing.
T0: the certified 45-plane nude ladder reproduces the V209 leaf
(deficit 0.9898678167368703 to 1e-9, crossing 208) through V392's
imported chain (V392/V209 main() never executed).

Verdicts: CL11-SUPPLIES-MU (battery V397 before ANY claim) /
CL11-NEAR / CL11-NO-CONTACT / PRESENTATION-BROKEN.
"""
import importlib.util
import json
import math
import os
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V392_two_contact_exact_ladder"))
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "gauged_layer",
                                "V79_gauged_bond_layer"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
import scipy.sparse as sps  # noqa: E402
from scipy.linalg import expm  # noqa: E402

import V392_two_contact_exact_ladder as V392  # noqa: E402
import V79_gauged_bond_layer as V79  # noqa: E402

V209 = V392.V209
LOOP, COEF, OBS_DEF = V392.LOOP, V392.COEF, V392.OBS_DEF
ANG_CERT, ANG_FIFTH = V392.ANG_CERT, V392.ANG_FIFTH
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as _fh:
    _LEAF = json.load(_fh)["data"]["certified"]["pi/4@1e-8"]
DEF_CERT, CROSS_CERT = _LEAF["deficit"], _LEAF["first_crossing_n"]

T0T = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:100])


# ---------------------------------------------------------------------------
# mp ladder: VERBATIM copy of V392.mp_ladder_shift with the marked changes:
# (c1) eigs is a parameter (EIGS11), (c2) DL is a parameter (55),
# (c3) the crossing window is [2,400] (the certified [190,215] belongs to
# the 45-plane combinatorics; a candidate presentation gets its OWN first
# crossing), (c4) eigs arrive x2-scaled (half-integer guard) so the phase
# uses e/2. The floor 1e-9 is V209's certified crossing floor, unchanged.
# The G cache key carries len(planes) (45 vs 55).
# ---------------------------------------------------------------------------
_GC96 = {}


def mp_ladder_cl(angle_expr, nmax, dps, planes, blocks, dens, eigs, cart, DL):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1).isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps, len(planes))                      # (c3') cache key
        if key not in _GC96:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0)) - sinv * t[0])
                       for b, t in enumerate(row)] for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC96[key] = G0
        G = _GC96[key]
        DS = V209.D_S
        Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
        for e in eigs:                                     # (c1)
            e_mp = mp.mpf(e) / 2                           # (c4) eigs scaled x2
            pc, ps = mp.cos(g / 2 * e_mp), mp.sin(g / 2 * e_mp)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b], pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(DS)] for a in range(DS)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * DL)                       # (c2)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(DS)] for a in range(DS)]
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(DS)] for a in range(DS)]
        X = V209.cmm(Mx, G)
        Xp, Gp = V209.ceye(DS, mp.mpf(1), mp.mpf(0)), V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"F": (cX / cG) if cG != 0 else None}
        first_crossing = None                              # (c3) window [2,400]
        for n in range(2, min(400, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing


def pairmat(M):
    """exact (re, im) integer pair matrix from an exact-entry complex matrix."""
    out, dev = [], 0.0
    for a in range(M.shape[0]):
        row = []
        for b in range(M.shape[1]):
            z = M[a, b]
            dev = max(dev, abs(z.real - round(z.real)), abs(z.imag - round(z.imag)))
            row.append((int(round(z.real)), int(round(z.imag))))
        out.append(row)
    return out, dev


def main():
    # ---- certified 45-plane layer (read from the published modules) ----
    from cl10 import clifford
    from cl10 import engine as E
    gam = [np.array(E.asnumpy(m), dtype=np.complex128)
           for m in clifford.generators()]          # the 10 certified gammas
    W = np.eye(32, dtype=np.complex128)
    for a in range(10):
        W = W @ gam[a]
    w2dev = float(np.abs(W @ W + np.eye(32)).max())
    chk("volume element W of Cl(10,0): W^2 = -I (dev %.1e, published fact "
        "re-checked)" % w2dev, w2dev <= 1e-12)
    h11 = 1j * W
    Ts45 = [np.asarray(T, dtype=np.complex128) for T in V79.root_generators()]
    Tmix = [1j * (gam[a] @ h11) for a in range(10)]
    Ts55 = Ts45 + Tmix
    inv_dev = max(float(np.abs(T @ T - np.eye(32)).max()) for T in Ts55)
    chk("G0a: all 55 spin(11) planes are involutions T^2 = +I (max dev "
        "%.1e <= 1e-12)" % inv_dev, inv_dev <= 1e-12)
    anticomm = max(float(np.abs(h11 @ gam[a] + gam[a] @ h11).max())
                   for a in range(10))
    chk("h_11 = i W anticommutes with all ten h_a (max dev %.1e <= 1e-12)"
        % anticomm, anticomm <= 1e-12)

    angs = [math.pi / 4, 0.2, 1.0 / 6, 1.0 / 7, math.pi / 6, 0.3]
    uni = 0.0
    for g in angs:
        U = np.eye(32, dtype=np.complex128)
        I32 = np.eye(32, dtype=np.complex128)
        for T in Ts55:
            U = U @ (math.cos(g) * I32 - 1j * math.sin(g) * T)
        uni = max(uni, float(np.abs(U.conj().T @ U - I32).max()))
    chk("G0b: the 55-factor product is unitary to %.1e (<= 1e-12) at 6 angles"
        % uni, uni <= 1e-12)

    # ---- G1: closure of the 55-plane step (32-dim) ----
    def step55(g):
        U = np.eye(32, dtype=np.complex128)
        I32 = np.eye(32, dtype=np.complex128)
        for T in Ts55:
            U = U @ (math.cos(g) * I32 - 1j * math.sin(g) * T)
        return U

    def closeness(g, kmax=64):
        lam = np.linalg.eigvals(step55(g))
        ph = np.angle(lam) / (2 * math.pi)
        best, bk = None, 0
        for k in range(1, kmax + 1):
            dev = float(np.abs(np.exp(2j * math.pi * k * ph) - 1).max())
            if best is None or dev < best:
                best, bk = dev, k
            if dev <= 1e-12:
                return True, k, dev
        return False, bk, best

    closed55, scanned = {}, 0
    for q in range(1, 61):
        for p in range(1, 2 * q):
            if math.gcd(p, q) != 1:
                continue
            scanned += 1
            cl, k, dev = closeness(math.pi * p / q)
            if cl:
                closed55["pi*%d/%d" % (p, q)] = {"k": k, "dev": dev}
    cl5, k5, dev5 = closeness(0.2)
    # reference: the 45-plane step at pi/4 (published closure)
    def step45(g):
        U = np.eye(32, dtype=np.complex128)
        I32 = np.eye(32, dtype=np.complex128)
        for T in Ts45:
            U = U @ (math.cos(g) * I32 - 1j * math.sin(g) * T)
        return U
    lam45 = np.linalg.eigvals(step45(math.pi / 4))
    ph45 = np.angle(lam45) / (2 * math.pi)
    dev45 = min(float(np.abs(np.exp(2j * math.pi * k * ph45) - 1).max())
                for k in range(1, 65))
    data["g1"] = {"n_scanned": scanned, "n_closed55": len(closed55),
                  "closed55": closed55, "fifth55": {"closed": cl5, "k": k5,
                                                    "min_dev": dev5},
                  "pi4_45plane_reference_dev": dev45}
    chk("G1: pi/4 closes the CERTIFIED 45-plane step (dev %.1e <= 1e-12) - "
        "reference anchor; closure set of the 55-plane step recorded (%d/%d "
        "grid clocks close)" % (dev45, len(closed55), scanned), dev45 <= 1e-12)

    # ---- higher-form kill (booked item 5) ----
    kills = []
    for tag, R in (("rank8 dual h2..h9", np.linalg.multi_dot(gam[2:10])),
                   ("rank10 volume W", W)):
        sq = float(np.abs(R @ R - np.eye(32)).max()) if tag.startswith("rank8") \
            else float(np.abs(R @ R + np.eye(32)).max())
        entry = {"representative": tag,
                 "R^2 dev from +I(-I for W)": sq}
        for gg in (0.3, 0.9):
            lhs = expm(gg * R)                    # exp(-i g (i R)) = exp(g R)
            rhs = math.cos(gg) * np.eye(32, dtype=complex) \
                - 1j * math.sin(gg) * (1j * R)    # booked cos/sin factor
            entry["expm_vs_cossin_dev_at_g%.1f" % gg] = \
                float(np.abs(lhs - rhs).max())
        kills.append(entry)
    kf = kills[0]["expm_vs_cossin_dev_at_g0.3"]
    data["higher_form_kill"] = kills
    data["higher_form_note"] = ("the kill is the R^2 = +I family (rank-8/9 "
                                "Hodge duals): the booked cos/sin factor is "
                                "the hyperbolic mismatch (dev 0.090 at the "
                                "booked g = 0.3, 0.811 at 0.9). The rank-10 "
                                "volume W has W^2 = -I, so its factor IS the "
                                "exponential (dev 1e-16) - but it is a "
                                "CENTRAL scalar phase: it cancels identically "
                                "in the content ratio F = cX/cG and adds no "
                                "word combinatorics. Either way the higher-"
                                "form family supplies no admissible circuit "
                                "planes beyond Spin(11).")
    chk("higher-form family KILLED as booked at g = 0.3: the cos/sin factor "
        "of iR is NOT the exponential for R^2 = +I (rank-8 dual dev %.4f = "
        "O(1e-1)) - Lie inadmissibility" % kf, kf >= 1e-2)

    # ---- rebuild the EXACT skeleton at 55 ----
    log("structure constants of the 55 planes (V79 protocol)...")
    f, kform, antisym = V79.structure_constants(Ts55)
    chk("structure constants antisymmetry guard %.1e <= 1e-9 (n = 55, k = %.1f)"
        % (antisym, kform), antisym <= 1e-9)
    Ls = [np.asarray(L) for L in V79.adjoint_link_operators(f)]
    TL = np.zeros((32 * 55, 32 * 55), dtype=np.complex128)
    for T, L in zip(Ts55, Ls):
        TL += np.kron(T, L)
    herm = float(np.abs(TL - TL.conj().T).max())
    ev = np.linalg.eigvalsh((TL + TL.conj().T) / 2)
    eigs_int = sorted({round(2 * float(x)) / 2 for x in ev})
    half_dev = max(abs(float(x) - round(2 * x) / 2) for x in ev)
    chk("TL(55) Hermitian %.1e; spectrum half-integer (max dev %.1e <= 1e-6); "
        "EIGS11 = %s" % (herm, half_dev, eigs_int), herm <= 1e-9 and half_dev <= 1e-6)
    R2 = sps.csr_matrix(np.rint(2 * TL.real).astype(np.int64))
    I2 = sps.csr_matrix(np.rint(2 * TL.imag).astype(np.int64))
    n2 = 32 * 55
    eigs2 = sorted({int(round(2 * x)) for x in eigs_int})

    def lagrange_blocks(e2):
        ar = sps.identity(n2, format="csr", dtype=np.int64)
        ai = sps.csr_matrix((n2, n2), dtype=np.int64)
        den = 1
        for e3 in eigs2:
            if e3 == e2:
                continue
            dr = R2 - e3 * sps.identity(n2, format="csr", dtype=np.int64)
            ar, ai = ar @ dr - ai @ I2, ar @ I2 + ai @ dr
            den *= (e2 - e3)
        Rd, Id = ar.toarray(), ai.toarray()
        B = np.zeros((32, 32), dtype=object)
        C = np.zeros((32, 32), dtype=object)
        for j in range(55):
            B = B + Rd[j::55, j::55]
            C = C + Id[j::55, j::55]
        return (B, C), den

    blocks11, dens11 = {}, {}
    for e2 in eigs2:
        blocks11[e2], dens11[e2] = lagrange_blocks(e2)
    # EXACT check: the Lagrange blocks resolve the identity on the 32-module.
    # The blocks SUM the 55 adjoint-diagonal slices of the projector, so the
    # exact identity on blocks is sum B_e/den_e = D_L * I_32 - the same D_L
    # the certified chain compensates with inv = 1/(dens[e]*D_L).
    bad = 0
    for a in range(32):
        for b in range(32):
            s = sum(Fraction(int(blocks11[e2][0][a][b]), dens11[e2])
                    for e2 in eigs2)
            if s != (55 if a == b else 0):
                bad += 1
    lag_ok = bad == 0
    chk("EXACT Lagrange identity on the 32-module (sum B_e/den_e = 55*I_32 "
        "in Fractions): %d/1024 entries disagree" % bad, lag_ok)
    data["eigs11_half"] = eigs_int
    data["eigs11_scaled"] = eigs2
    data["dens11"] = {str(k): int(v) for k, v in dens11.items()}

    planes55, dev55 = _pairs(Ts55)
    data["planes55_exact_dev"] = dev55

    def dump(status, passed):
        out = {"id": "V396_cl11_presentation_tribunal", "tier": 1,
               "property": "the named candidate presentation Cl(11,0) = "
                           "Cl(10,0) + h_11 = iW on the certified 32-module: "
                           "55 Spin(11) bivector planes, rebuilt exact "
                           "skeleton at 55 (derived EIGS11, exact Lagrange "
                           "identity), judged on G0/G1/G2 of the V394 "
                           "acceptance suite; higher-form families killed "
                           "on the machine",
               "status": status, "pass": passed, "data": data,
               "checks": checks}
        resdir = os.path.join(HERE, "results")
        os.makedirs(resdir, exist_ok=True)
        with open(os.path.join(resdir,
                               "v396_cl11_presentation_tribunal.json"),
                  "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        log("%s" % status)
        return 0 if passed else 1

    # ---- T0: the certified 45-plane nude ladder reproduces V209 ----
    log("T0 (45-plane nude ladder via V392's chain)...")
    _N, blocks45, dens45, _D, cart, planes45, _TL = V209.skeleton()
    out0, cross0, _ = V392.mp_ladder_shift(ANG_CERT, 208, 50, planes45,
                                           blocks45, dens45, cart)
    t0def = float(abs(out0[cross0]["F"]) / LOOP) if cross0 else None
    t0ok = (cross0 == CROSS_CERT and t0def is not None
            and abs(t0def - DEF_CERT) <= 1e-9)
    chk("T0: nude certified ladder reproduces the V209 leaf (crossing %s, "
        "deficit %.16f, |d| %.1e <= 1e-9)"
        % (cross0, t0def or 0.0, abs((t0def or 0) - DEF_CERT)), t0ok)
    if not (t0ok and lag_ok and dev55 <= 1e-12):
        return dump("PRESENTATION-BROKEN", False)

    # ---- G2: the Cl11 ladder, both clocks ----
    ladder = {}
    for tag, ang in (("pi4@1e-8", ANG_CERT), ("fifth", ANG_FIFTH)):
        log("G2 ladder cl11 n<=400 at %s..." % tag)
        oo, cross = mp_ladder_cl(ang, 400, 50, planes55, blocks11, dens11,
                                 eigs2, cart, 55)
        d10 = (float(abs(oo[10]["F"]) / LOOP) if oo[10]["F"] is not None
               else None)
        dcr = (float(abs(oo[cross]["F"]) / LOOP) if cross is not None
               else None)

        def coef(d):
            if d is None or not math.isfinite(d):
                return None            # deficit beyond float: no coefficient
            try:
                return 3.0 * d ** 10
            except OverflowError:
                return None            # deficit beyond float: no coefficient
        ladder[tag] = {"first_crossing": cross, "deficit": dcr,
                       "gate_abs": (abs(dcr - OBS_DEF) if dcr is not None
                                    else None),
                       "read_3d10": coef(dcr),
                       "deficit_rung10": d10,
                       "coef_at_rung10": coef(d10)}
        log("  -> crossing %s deficit %s gate %s" % (
            cross, dcr, ladder[tag]["gate_abs"]))
    data["ladder_cl11"] = ladder
    g4 = ladder["pi4@1e-8"]["gate_abs"]
    hit = g4 is not None and g4 <= 1e-9
    near = g4 is not None and g4 <= 5e-4
    chk("G2: Cl11 first crossing at pi/4: n* = %s, deficit %s, gate %s "
        "(supply gate 1e-9; NEAR 5e-4)"
        % (ladder["pi4@1e-8"]["first_crossing"],
           ladder["pi4@1e-8"]["deficit"],
           ("%.3e" % g4) if g4 is not None else None), True)

    if hit:
        status = "CL11-SUPPLIES-MU"
        data["next"] = ("V397-CONFIRMATION-BATTERY REQUIRED BEFORE ANY "
                        "CLAIM: [dps 60 re-run; fifth-clock crossing must "
                        "also carry the target; rung arithmetic reproduced; "
                        "content census on the Cl11 module (16 weights, "
                        "anomalies); cone test of the 55-plane engine at "
                        "Gamma]")
    elif near:
        status = "CL11-NEAR (gate %s)" % ("%.3e" % g4)
    else:
        status = "CL11-NO-CONTACT (gate %s)" % ("%.3e" % g4
                                                if g4 is not None else "no crossing")
    return dump(status, True)


def _pairs(Ts):
    out, dev = [], 0.0
    for T in Ts:
        pm, d = pairmat(T)
        dev = max(dev, d)
        out.append(pm)
    return out, dev


if __name__ == "__main__":
    sys.exit(main())
