#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V392 - the two-contact theorem on the EXACT ladder (booked BEFORE
the run in review/pre_registrations_root.md, "V392_two_contact_exact_ladder").

For a dressing of the stage M' = M + alpha J (NOT the one-loop sum -
the fully dressed ladder, resummation included), the exact rung-10
fifth-read condition pins alpha at g = 1/5; the then-adjustment-free
prediction of the deficit at the certified pi/4 crossing (n = 208) -
is it exactly 0.9638787569864106? V390 (one-loop) gave 48.6%; the
question is whether the exact structure (resummation + the
cancellation-rung knife) closes the 2.06 factor.

Machine: the certified exact ladder of V209 (module import; the
mp_ladder body copied-and-extended as mp_ladder_shift - additions
(a) Mx += alpha x shift after the EIGS loop, (b) first_crossing in
the booked window; the certified skeleton dens - the rho = I/D_L
normalization is already the inv = 1/(dens[e] * D_L) factor of
V209); certification angle "mp.pi/4 + mp.mpf('1e-8')"; dps 50; nmax
208. Canonical class of 8 members: I; the eigenspace-channel terms
J_Ae = acc_e G inv (the exposed Mx terms, EIGS); step(pi/4);
step(1/5); PLANES[0]; PLANES[13] (the parity-preserving plane of the
V390 probe). alpha per member by mp bissection (30 it, booked tree
[-0.05,0.05], x2 expansions recorded up to [-0.4,0.4]) on
deficit_10 := 16 pi |F~_10(1/5)| = (COEF/3)^(1/10) (the readJ = COEF
condition of V390 at rung 10, well conditioned: bare 0.96441 vs
target 0.96388; the booked equation F~_10 x 16pi read in this
deficit form, as in V390). Crossing at pi/4: first n* in [190,215]
with |F~_n*|/LOOP <= 1; deficit := |F~_n*|/LOOP.
T0: the nude ladder reproduces the V209 certified leaf
0.9898678167368703 to 1e-9 and first_crossing_n = 208.
Float64 pre-scan (GPU 1, cupy, batched (64,32,32) chains over alpha
in [-0.05,0.05] step 1e-3) maps deficit(alpha) and checks the mp
tree is not widened by the resummation (the pi/4 float64 residues
are the floors V209 itself measured - the scan maps, the mp gates).

Verdicts: TWO-CONTACT-SUPPLIES-MU / TWO-CONTACT-NEAR /
TWO-CONTACT-VOID / LADDER-BROKEN.
"""
import importlib.util
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V350_backreaction_fixed_point"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

from cl10 import config as _config  # noqa: E402
from cl10.paths import exp  # noqa: E402
import V350_backreaction_fixed_point as V350  # noqa: E402

# V209 module import (NEVER its main(): behind if __name__, verified l. 553)
_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})


LOOP = float(V209.LOOP)
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
with open(exp("V209_root_clock_degeneracy", "results",
              "v209_root_clock_degeneracy.json")) as fh:
    DEF_CERT = float(json.load(fh)["data"]["certified"]["pi/4@1e-8"]["deficit"])
OBS_DEF = (COEF / 3.0) ** 0.1            # required deficit at BOTH contacts
ANG_CERT = "mp.pi/4 + mp.mpf('1e-8')"
ANG_FIFTH = "0.2"

# ---------------------------------------------------------------------------
# mp_ladder_shift: VERBATIM copy of V209.mp_ladder (scales_loopfactor/V209,
# l. 191-228) with exactly two marked additions, the Mterms exposure the
# booking requires ("termes de Mx deja construits"), and a pure
# engineering cache of the angle-dependent G construction (G is a
# function of the angle string and dps only - no semantic change).
# ---------------------------------------------------------------------------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    """Cartan-content ladder F_n at an arbitrary angle in dps digits.
    VERBATIM V209.mp_ladder body + booked additions (a)/(b)."""
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1).isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0)) - sinv * t[0])
                       for b, t in enumerate(row)] for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b], pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)] for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma                      # exposed: J_Ae per booking
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        # ---- addition (a): dressing of the STAGE, M' = M + alpha J -------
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
        # ---- end addition (a) --------------------------------------------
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
        # ---- addition (b): first crossing in the booked window -----------
        # the floor 1e-9 is V209's certified crossing floor: at the
        # detuned root clock the ODD-rung ratio is the identically-vanishing
        # side of the 0/0 structure (exactly zero in exact arithmetic),
        # never a crossing; V209's certified first_crossing_n = 208 is
        # defined with this same floor (T5: 1e-9 < F < LOOP).
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


# ---------------------------------------------------------------------------
# float64 mirror of the certified ladder - scan geometry only: the pi/4
# float64 residues are the floors V209 itself measured; the scan maps
# deficit(alpha) and brackets the rung-10 root (g = 1/5 is the stable
# open branch), the mp ladder carries the gates.
# ---------------------------------------------------------------------------
def f64_ladder(g, planes, blocks, dens):
    c, s = math.cos(g), math.sin(g)
    I32 = np.eye(32, dtype=np.complex128)
    G = I32.copy()
    for T in planes:
        Tm = np.array([[T[a][b][0] + 1j * T[a][b][1] for b in range(32)]
                       for a in range(32)], dtype=np.complex128)
        G = G @ (c * I32 - 1j * s * Tm)
    Mx = np.zeros((32, 32), dtype=np.complex128)
    M64 = {}
    for e in V209.EIGS:
        Bm = np.array([[blocks[e][0][a][b] for b in range(32)]
                       for a in range(32)], dtype=np.float64)
        Cm = np.array([[blocks[e][1][a][b] for b in range(32)]
                       for a in range(32)], dtype=np.float64)
        acc = (math.cos(g / 2 * e) + 1j * math.sin(g / 2 * e)) * (Bm + 1j * Cm)
        Ma = (1.0 / (dens[e] * V209.D_L)) * (acc @ G)
        M64[e] = Ma
        Mx = Mx + Ma
    return G, Mx @ G, M64


def cart_mats(cart):
    out = []
    for nz in cart:
        Hm = np.zeros((32, 32), dtype=np.complex128)
        for a, b, hr, hi in nz:
            Hm[a, b] = hr + 1j * hi
        out.append(Hm)
    return out


def main():
    data["coef"] = COEF
    data["deficit_certified_leaf"] = DEF_CERT
    data["required_deficit_both_contacts"] = OBS_DEF
    data["loop"] = LOOP

    log("skeleton (the exact certified integers of V209)...")
    _N, blocks, dens, _D, cart, planes, _TL = V209.skeleton()
    Hs = cart_mats(cart)

    # ---- calibration of the mp ring (booked contingency switch) ----------
    tc = time.time()
    with mp.workdps(56):
        A0 = [[(mp.mpf((k * 7 + j) % 7) + 1, mp.mpf((k * 3 + j) % 5))
               for j in range(32)] for k in range(32)]
        for _ in range(10):
            A0 = V209.cmm(A0, A0)
    cmm10 = time.time() - tc
    mp_all = cmm10 <= 30.0
    DPS = 50 if mp_all else 40
    data["cmm10_calibration_s"] = cmm10
    data["contingency_dps40_three_nearest"] = not mp_all
    log("calibration: 10 cmm at dps 50 in %.2f s -> dps %d, mp members: %s"
        % (cmm10, DPS, "all 8" if mp_all else "3 nearest (booked)"))

    # ---- T0 first: the nude certified ladder reproduces the V209 leaf ----
    out0, cross0, _ = mp_ladder_shift(ANG_CERT, 208, DPS, planes, blocks,
                                      dens, cart)
    t0_def = float(abs(out0[cross0]["F"]) / LOOP) if cross0 is not None else None
    t0_gate = 1e-9 if mp_all else 1e-7
    t0_ok = (cross0 == 208 and t0_def is not None
             and abs(t0_def - DEF_CERT) <= t0_gate)
    chk("T0 nude certified ladder (dps %d): first_crossing_n = %s (leaf "
        "208) and deficit %s vs leaf %.16f (|d| = %.2e <= %.0e)"
        % (DPS, cross0, ("%.16f" % t0_def) if t0_def else None, DEF_CERT,
           abs((t0_def or 0.0) - DEF_CERT), t0_gate), t0_ok)

    def dump(status, passed):
        out = {"id": "V392_two_contact_exact_ladder", "tier": 1,
               "property": "two-contact theorem on the exact certified "
                           "ladder: does the alpha pinned by the rung-10 "
                           "fifth read (M' = M + alpha J, full resummation) "
                           "predict the certified n=208 deficit exactly?",
               "status": status, "pass": passed, "data": data,
               "checks": checks}
        resdir = os.path.join(HERE, "results")
        os.makedirs(resdir, exist_ok=True)
        with open(os.path.join(resdir,
                               os.path.basename(HERE).lower() + ".json"),
                  "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        log("%s" % status)
        return 0 if passed else 1

    if not t0_ok:
        return dump("LADDER-BROKEN", False)
    bare208 = t0_def

    r10_0, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks, dens,
                                  cart)
    def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
    data["deficit_rung10_bare_mp"] = def10_bare

    # ---- float64 GPU pre-scan (booked batched chains) --------------------
    try:
        import cupy as cp
        backend = "cupy (CUDA_VISIBLE_DEVICES set by the launcher)"
    except Exception:                                   # noqa: BLE001
        cp = np
        backend = "numpy (GPU unavailable - scan on host, recorded)"
    data["backend_note"] = backend
    G5, X05, M64_5 = f64_ladder(0.2, planes, blocks, dens)
    G4, X04, M64_4 = f64_ladder(math.pi / 4 + 1e-8, planes, blocks, dens)
    Hs64 = [cp.asarray(H) for H in Hs]

    def chain_batch(X_alphas, Gm, nmax):
        """Batched chains: returns F at n = 10 and n = nmax for each alpha
        (X^1, X^2, ... from the identity, exactly as V209's ladder)."""
        B = X_alphas.shape[0]
        Ib = cp.eye(32, dtype=cp.complex128)[None].repeat(B, 0)
        Gb = cp.asarray(Gm)[None].repeat(B, 0)
        Xc, Gc = Ib.copy(), Ib.copy()

        def cn(K):
            s = 0
            for H in Hs64:
                s = s + cp.abs(cp.einsum("ab,nba->n", H, K))
            return s
        got = {}
        for n in range(1, nmax + 1):
            Xc = cp.matmul(Xc, X_alphas)
            Gc = cp.matmul(Gc, Gb)
            if n in (10, nmax):
                got[n] = cn(Xc) / cn(Gc)
        return got

    alphas = np.arange(-0.05, 0.0501, 1e-3)          # 101 grid points
    members = [("J_Ae-e%+d" % e, ("eig", e)) for e in V209.EIGS]
    members += [
        ("I-identity", ("mat", np.eye(32, dtype=np.complex128))),
        ("step-pi4", ("mat", V350.step(math.pi / 4))),
        ("step-fifth", ("mat", V350.step(0.2))),
        ("plane-00", ("mat", V350.PLANES[0])),
        ("plane-13", ("mat", V350.PLANES[13])),
    ]

    def shift_of(sel, kind, al, M64):
        base = M64[sel][None] if kind == "eig" else sel[None]
        return base.repeat(len(al), 0) * al[:, None, None]

    def batched(X0m, Gm, S, nmax):
        outs = []
        for i0 in range(0, S.shape[0], 64):           # booked (64,32,32)
            chunk = cp.asarray(X0m)[None] + cp.asarray(S[i0:i0 + 64])
            outs.append(chain_batch(chunk, Gm, nmax))
        return {n: cp.concatenate([o[n] for o in outs]) for n in outs[0]}

    scans = {}
    for tag, (kind, sel) in members:
        tree = 0
        al = alphas
        while True:
            S5 = shift_of(sel, kind, al, M64_5)
            d10 = np.abs(cp.asnumpy(batched(X05, G5, S5, 10)[10])) / LOOP
            S4 = shift_of(sel, kind, al, M64_4)
            d208 = np.abs(cp.asnumpy(batched(X04, G4, S4, 208)[208])) / LOOP
            d208 = np.where(np.isfinite(d208), d208, 9e9)
            br = np.where(np.diff(np.sign(d10 - OBS_DEF)) != 0)[0]
            if len(br) or tree >= 3:
                break
            tree += 1
            al = np.arange(-0.05 * 2 ** tree, 0.05 * 2 ** tree + 1e-9, 1e-3)
            log("scan %s: rung-10 bracket not in the tree - widened x2 to "
                "+-%.3f (recorded)" % (tag, 0.05 * 2 ** tree))
        scans[tag] = {"tree_expansions": tree,
                      "alpha_grid": [float(al[0]), float(al[-1])],
                      "deficit10_curve": [round(float(v), 10) for v in d10],
                      "deficit208_curve": [round(float(min(v, 9e9)), 10)
                                           for v in d208],
                      "float64_rung10_brackets":
                          [[float(al[int(i)]), float(al[int(i) + 1])]
                           for i in br] if len(br) else [],
                      "float64_rung10_bracket":
                          [float(al[int(br[0])]), float(al[int(br[0]) + 1])]
                          if len(br) else None}
        data["scan_" + tag] = scans[tag]
        log("scan %s: tree %d bracket %s d10(0) %.6f d208(0) %.6f"
            % (tag, tree, scans[tag]["float64_rung10_bracket"],
               d10[len(d10) // 2], d208[len(d208) // 2]))

    mp_members = members
    if not mp_all:
        near = sorted(
            ((t, abs((sc["float64_rung10_bracket"][0]
                      + sc["float64_rung10_bracket"][1]) / 2)
              if sc["float64_rung10_bracket"] else 9.9)
             for t, sc in scans.items()), key=lambda z: z[1])
        keep = {t for t, _ in near[:3]}
        mp_members = [m for m in members if m[0] in keep]
    data["mp_members"] = [m[0] for m in mp_members]

    # ---- mp: bissection of alpha at rung 10, then the 208 prediction -----
    def def10(a, kind, sel):
        kw = ({"shift_term": (a, sel)} if kind == "mat"
              else {"shift_eig": (a, sel)})
        oo, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks,
                                   dens, cart, **kw)
        return float(abs(oo[10]["F"]) / LOOP) - OBS_DEF

    results = {}
    hits, near_g = [], []
    for tag, (kind, sel) in mp_members:
        # booked tree [-0.05,0.05], x2 recorded up to [-0.4,0.4]. The
        # ladder is NOT monotone in alpha (the float64 map shows multiple
        # fifth-read roots per member): the bissection is seeded at the
        # scan bracket CLOSEST TO ALPHA = 0 (the branch continuous with
        # the bare ladder), the bracket is re-verified in mp, and every
        # recorded bracket stays in data.
        brackets = scans[tag]["float64_rung10_brackets"]
        seeds = sorted(brackets, key=lambda b: abs(0.5 * (b[0] + b[1])))
        lo = hi = flo = None
        for b in seeds:
            f0, f1 = def10(b[0], kind, sel), def10(b[1], kind, sel)
            if f0 * f1 < 0:
                lo, hi, flo = b[0], b[1], f0
                break
        if lo is None:
            # mp did not confirm any float64 bracket: 41-point mp scan of
            # the booked tree, then the booked x2 widenings (recorded)
            for mult in (1.0, 2.0, 4.0, 8.0):
                h = 0.05 * mult
                g41 = np.linspace(-h, h, 41)
                vs = [def10(float(x), kind, sel) for x in g41]
                found = False
                for i in range(40):
                    if vs[i] == 0.0:
                        lo = hi = float(g41[i])
                        found = True
                        break
                    if (vs[i] < 0) != (vs[i + 1] < 0):
                        lo, hi, flo = float(g41[i]), float(g41[i + 1]), vs[i]
                        found = True
                        break
                if found:
                    data.setdefault("tree_expansions_mp", {})[tag] = mult - 1.0
                    log("%s: mp 41-point scan found the root at tree +-%.2f"
                        % (tag, h))
                    break
        if lo is None:
            results[tag] = {"status": "NO-FIFTH-READ-SOLUTION-mp"}
            log("%s: no fifth-read solution in the booked tree" % tag)
            continue
        if lo != hi:
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                fm = def10(mid, kind, sel)
                if fm == 0.0:
                    lo = hi = mid
                    break
                if (fm < 0) == (flo < 0):
                    lo, flo = mid, fm
                else:
                    hi = mid
            a_mp = 0.5 * (lo + hi)
        else:
            a_mp = lo
        kw = ({"shift_term": (mp.mpf(a_mp), sel)} if kind == "mat"
              else {"shift_eig": (mp.mpf(a_mp), sel)})
        oo4, cross, _ = mp_ladder_shift(ANG_CERT, 208, DPS, planes, blocks,
                                        dens, cart, **kw)
        oo5, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks,
                                    dens, cart, **kw)
        d10 = float(abs(oo5[10]["F"]) / LOOP)
        deficit = (float(abs(oo4[cross]["F"]) / LOOP)
                   if cross is not None else None)
        r_exact = ((deficit - bare208) / (d10 - def10_bare)
                   if deficit is not None and (d10 - def10_bare) else None)
        gate = (abs(deficit - OBS_DEF) if deficit is not None else None)
        results[tag] = {"alpha_mp": a_mp, "deficit_rung10": d10,
                        "n_cross": cross, "deficit": deficit,
                        "r_exact": r_exact, "gate_abs": gate,
                        "status": "OK"}
        log("%s: alpha %.6e d10 %.12f n* %s deficit %s gate %.3e r_exact %s"
            % (tag, a_mp, d10, cross,
               ("%.12f" % deficit) if deficit is not None else None,
               gate if gate is not None else 9.9, r_exact))
        if gate is not None and gate <= 1e-9:
            hits.append(tag)
        elif gate is not None and gate <= 5e-4:
            near_g.append(tag)

    data["members"] = results
    okres = [r for r in results.values() if r["status"] == "OK"]
    chk("T1 exact two-contact evaluation on the canonical 8 (mp members "
        "%d/%d at dps %d, rung-10 read solved for %d): closest "
        "|deficit - observed_deficit| = %.3e (gate 1e-9); r_exact = "
        "displacement ratio 208/10 in mp: %s"
        % (len(mp_members), len(members), DPS, len(okres),
           min((r["gate_abs"] for r in okres), default=9.9),
           {k: (round(v["r_exact"], 4)
                if v.get("r_exact") is not None else None)
            for k, v in results.items() if v["status"] == "OK"}), True)

    if hits:
        status = "TWO-CONTACT-SUPPLIES-MU:" + ",".join(hits)
        passed = True
        data["next"] = ("V394-CONFIRMATION-BATTERY REQUIRED BEFORE ANY "
                        "CLAIM: [V355-battery clocks birth/read/gcross "
                        "<= 1e-9 ; rung-3 and rung-17 ladder reads "
                        "reproduits ; spectre contenu 32 deplacement "
                        "enregistre ; regle impaire exacte ; dps 60]")
    elif near_g:
        status = "TWO-CONTACT-NEAR:" + ",".join(near_g)
        passed = True
    else:
        status = "TWO-CONTACT-VOID"
        passed = True
    return dump(status, passed)


if __name__ == "__main__":
    sys.exit(main())
