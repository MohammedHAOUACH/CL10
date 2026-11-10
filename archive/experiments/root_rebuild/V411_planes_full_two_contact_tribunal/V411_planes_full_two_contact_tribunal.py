#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V411 - the FULL certified-planes class judged at the exact two-contact
tribunal (booked BEFORE the run in review/pre_registrations_root.md,
"V411_planes_full_two_contact_tribunal").

V392 called only PLANES[0] (r_exact = 33.069, deficit 0.972194360417 at
n* = 197 - the record outside the killed classes) and PLANES[13] (no
root to +-0.4, widenings recorded). V395 closed the eigenvalue-channel
pairs (the bracket is not path-connected). The required r_req =
47.37768624778425 (V391, printed BEFORE measurement, never inside a
construction) lives BETWEEN 33.069 (plane-00) and 76.577 (channel e-12,
overshot low at 0.94894). The 45 certified planes are the last NAMED
complete class never judged at the exact two-contact tribunal. Question:
does a certified plane J = PLANES[k], k = 0..44, pinned at the fifth,
read the certified crossing exactly?

Protocol per member: V392 VERBATIM - alpha resolved in mp by bissection
(30 it, booked tree [-0.05,0.05], x2 widenings recorded up to
[-0.4,0.4]) on deficit_10 := 16 pi |F~_10(1/5)| = OBS_DEF at 1e-12;
then the EXACT ladder at "mp.pi/4 + mp.mpf('1e-8')", dps 50, nmax 208:
first crossing n* in [190,215] (floor 1e-9, |F~|/LOOP <= 1),
deficit := |F~_{n*}|/LOOP. Parity lifts (n* outside the window, the
raised side of the cancellation knife - homologue of V390's +9.2e8)
are RECORDED as lifts, not faults.

T0: (a) the nude ladder reproduces the V209 leaf 0.9898678167368703 at
1e-9, first_crossing_n = 208; (b) PLANES[0] replays the V392 leaf
0.972194360417 (n* = 197) at 1e-12 - the plane-channel machinery
anchored on the certified; (c) the 8 simple V392 leaves are READ from
its JSON (no re-run), recorded.

Float64 pre-scan (booked): copy of V392's f64 machinery, full chain
n <= 208 per member, brackets deficit(alpha) / n* / root presence in
the tree; the mp tree never widens without recording.

Candidates frozen NOW: 45 members, the certified plane family of
V350.PLANES (the exact convention V392 used for plane-00/plane-13),
never reordered. NO occurrence of COEF, OBS_DEF or r_req inside the
candidate construction - judgement only.

Gate: |deficit - OBS_DEF| <= 1e-9 for a NAMED channel; NEAR <= 5e-4.
r_exact := (deficit - bare208)/(d10 - def10_bare) recorded per member
(the complete 45-point r landscape sorted by |deficit - target| -
structural datum, not a dial).

Verdicts: PLANES-SUPPLIES-MU (a channel passes 1e-9: the V396 battery
booked by V392 is MANDATORY before any claim, paper unchanged here) /
PLANES-NEAR (a channel <= 5e-4 named + battery) / PLANES-VOID (the
full landscape recorded; the certified-planes class is then JUDGED like
the eigenvalue channels were by V395: complete judgement, not one more
null) / LADDER-BROKEN (T0 fails).

Contingency: mp dps 50 CPU (the pin uses only the n = 10 chain; then
one full n = 208 chain per solved member); the 45 members run in a
fork Pool of 6 workers (V410 precedent: mpmath has no GPU path; host
RAM bounded - 32-dim mp pairs); float64 scan: cupy if the launcher
pins a GPU card, else host numpy (recorded). No re-run of past
dossiers - their JSONs are read; paper unchanged in this dossier.
"""
import importlib.util
import json
import math
import os
import sys
import time
import multiprocessing  # noqa: E402

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V350_backreaction_fixed_point"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

import V350_backreaction_fixed_point as V350  # noqa: E402
from cl10 import config as _config  # noqa: E402
from cl10.paths import exp  # noqa: E402

# V209 module import (NEVER its main(): behind if __name__, verified)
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
with open(exp("V392_two_contact_exact_ladder", "results",
              "v392_two_contact_exact_ladder.json")) as fh:
    V392J = json.load(fh)
OBS_DEF = (COEF / 3.0) ** 0.1            # required deficit at BOTH contacts
ANG_CERT = "mp.pi/4 + mp.mpf('1e-8')"
ANG_FIFTH = "0.2"
DPS = 50

# ---------------------------------------------------------------------------
# mp_ladder_shift: VERBATIM copy of V392.mp_ladder_shift (itself a verbatim
# copy of V209.mp_ladder + the two booked additions). Engineering cache
# of the angle-dependent G (function of the angle string and dps only).
# ---------------------------------------------------------------------------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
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
            Mterms[e] = Ma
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
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


def f64_ladder(g, planes, blocks, dens):
    c, s = math.cos(g), math.sin(g)
    I32 = np.eye(32, dtype=np.complex128)
    G = I32.copy()
    for T in planes:
        Tm = np.array([[T[a][b][0] + 1j * T[a][b][1] for b in range(32)]
                       for a in range(32)], dtype=np.complex128)
        G = G @ (c * I32 - 1j * s * Tm)
    Mx = np.zeros((32, 32), dtype=np.complex128)
    for e in V209.EIGS:
        Bm = np.array([[blocks[e][0][a][b] for b in range(32)]
                       for a in range(32)], dtype=np.float64)
        Cm = np.array([[blocks[e][1][a][b] for b in range(32)]
                       for a in range(32)], dtype=np.float64)
        acc = (math.cos(g / 2 * e) + 1j * math.sin(g / 2 * e)) * (Bm + 1j * Cm)
        Ma = (1.0 / (dens[e] * V209.D_L)) * (acc @ G)
        Mx = Mx + Ma
    return G, Mx @ G


def cart_mats(cart):
    out = []
    for nz in cart:
        Hm = np.zeros((32, 32), dtype=np.complex128)
        for a, b, hr, hi in nz:
            Hm[a, b] = hr + 1j * hi
        out.append(Hm)
    return out


log("skeleton (the exact certified integers of V209)...")
_N, blocks, dens, _D, cart, planes, _TL = V209.skeleton()
Hs = cart_mats(cart)

# ---------------------------------------------------------------------------
# T0 (a): nude certified ladder == V209 leaf, first_crossing_n = 208.
# ---------------------------------------------------------------------------
out0, cross0, _ = mp_ladder_shift(ANG_CERT, 208, DPS, planes, blocks, dens,
                                  cart)
bare208 = float(abs(out0[cross0]["F"]) / LOOP) if cross0 is not None else None
t0_ok = (cross0 == 208 and bare208 is not None
         and abs(bare208 - DEF_CERT) <= 1e-9)
chk("T0a nude certified ladder (dps %d): first_crossing_n = %s, leaf %s vs "
    "%.16f (|d| = %.2e <= 1e-9)" % (DPS, cross0,
                                    ("%.16f" % bare208) if bare208 else None,
                                    DEF_CERT, abs((bare208 or 0) - DEF_CERT)),
    t0_ok)
r10_0, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks, dens, cart)
def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
data["deficit_rung10_bare_mp"] = def10_bare
data["coef"] = COEF
data["deficit_certified_leaf"] = DEF_CERT
data["required_deficit_both_contacts"] = OBS_DEF
data["r_req_V391"] = 47.37768624778425
data["v392_simple_leaves"] = {k: v for k, v in
                              (V392J.get("data", {}).get("members") or {}).items()}

if not t0_ok:
    data["members"] = {}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v411_planes_full_two_contact_tribunal.json"),
              "w") as fh:
        json.dump({"id": "V411_planes_full_two_contact_tribunal", "tier": 1,
                   "status": "LADDER-BROKEN", "pass": False,
                   "data": data, "checks": checks}, fh, indent=1, default=str)
    log("LADDER-BROKEN")
    sys.exit(1)

# ---------------------------------------------------------------------------
# Candidates frozen NOW: the 45 certified planes, V350.PLANES convention
# (exactly what V392 used for plane-00/plane-13), never reordered.
# ---------------------------------------------------------------------------
assert len(V350.PLANES) == 45
members = [("plane-%02d" % k, V350.PLANES[k]) for k in range(45)]
if os.environ.get("V411_SMOKE"):   # smoke: the plane-00 anchor only (V410 pattern)
    members = members[:1]

# ---------------------------------------------------------------------------
# Float64 pre-scan (booked): full chains n <= 208 per member, brackets of
# deficit(alpha), n* proxies and root presence in the booked tree.
# ---------------------------------------------------------------------------
try:
    import cupy as cp
    backend = "cupy (GPU pinned by the launcher)"
except Exception:                                   # noqa: BLE001
    cp = np
    backend = "numpy (GPU unavailable - scan on host, recorded)"
data["backend_note"] = backend
log("float64 pre-scan on %s ..." % backend)
G5, X05 = f64_ladder(0.2, planes, blocks, dens)
G4, X04 = f64_ladder(math.pi / 4 + 1e-8, planes, blocks, dens)
Hs64 = [cp.asarray(H) for H in Hs]


def chain_batch(X_alphas, Gm, nmax):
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
        if n in (10, 208):
            got[n] = cn(Xc) / cn(Gc)
    return got


def batched(X0m, Gm, S):
    outs = []
    for i0 in range(0, S.shape[0], 64):
        chunk = cp.asarray(X0m)[None] + cp.asarray(S[i0:i0 + 64])
        outs.append(chain_batch(chunk, Gm, 208))
    return {n: cp.concatenate([o[n] for o in outs]) for n in outs[0]}


alphas = np.arange(-0.05, 0.0501, 1e-3)
scans = {}
t_scan = time.time()
for tag, Pm in members:
    tree = 0
    al = alphas
    while True:
        S5 = al[:, None, None] * Pm[None]
        d10 = np.abs(cp.asnumpy(batched(X05, G5, S5)[10])) / LOOP
        S4 = al[:, None, None] * Pm[None]
        d208 = np.abs(cp.asnumpy(batched(X04, G4, S4)[208])) / LOOP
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
    if not (tag == "plane-00"):
        log("scan %s: tree %d bracket %s d10(0) %.6f d208(0) %.6f"
            % (tag, tree, scans[tag]["float64_rung10_bracket"],
               d10[len(d10) // 2], d208[len(d208) // 2]))
log("float64 pre-scan done in %.0fs" % (time.time() - t_scan))

# ---------------------------------------------------------------------------
# mp per member (fork Pool of 6, V410 precedent): bisection of alpha at
# rung 10 (n = 10 chain only), then one full n = 208 chain.
# ---------------------------------------------------------------------------
def def10(a, mat):
    oo, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks, dens, cart,
                               shift_term=(mp.mpf(a), mat))
    return float(abs(oo[10]["F"]) / LOOP) - OBS_DEF


def worker(job):
    tag, mat, brackets = job
    seeds = sorted(brackets, key=lambda b: abs(0.5 * (b[0] + b[1])))
    lo = hi = flo = None
    mp_tree = None
    for b in seeds:
        f0, f1 = def10(b[0], mat), def10(b[1], mat)
        if f0 * f1 < 0:
            lo, hi, flo = b[0], b[1], f0
            break
    if lo is None:
        for mult in (1.0, 2.0, 4.0, 8.0):
            h = 0.05 * mult
            g41 = np.linspace(-h, h, 41)
            vs = [def10(float(x), mat) for x in g41]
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
                mp_tree = mult - 1.0
                break
    if lo is None:
        return tag, {"status": "NO-FIFTH-READ-SOLUTION-mp"}
    if lo != hi:
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            fm = def10(mid, mat)
            if fm == 0.0:
                lo = hi = mid
                break
            if (fm < 0) == (flo < 0):
                lo, flo = mid, fm
            else:
                hi = mid
    a_mp = 0.5 * (lo + hi)
    oo4, cross, _ = mp_ladder_shift(ANG_CERT, 208, DPS, planes, blocks, dens,
                                    cart, shift_term=(mp.mpf(a_mp), mat))
    oo5, _, _ = mp_ladder_shift(ANG_FIFTH, 10, DPS, planes, blocks, dens,
                                cart, shift_term=(mp.mpf(a_mp), mat))
    d10 = float(abs(oo5[10]["F"]) / LOOP)
    deficit = (float(abs(oo4[cross]["F"]) / LOOP)
               if cross is not None else None)
    r_exact = ((deficit - bare208) / (d10 - def10_bare)
               if deficit is not None and (d10 - def10_bare) else None)
    # booked parity-lift recording: the crossing outside the window, or on
    # the raised side of the cancellation knife, is a recorded LIFT.
    lift = cross is None
    gate = (abs(deficit - OBS_DEF) if deficit is not None else None)
    res = {"alpha_mp": a_mp, "deficit_rung10": d10, "n_cross": cross,
           "deficit": deficit, "r_exact": r_exact, "gate_abs": gate,
           "parity_lift_recorded": lift, "status": "OK"}
    if mp_tree is not None:
        res["tree_expansions_mp"] = mp_tree
    return tag, res


log("mp phase: %d members on a fork Pool of 6 (pin at rung 10, full n=208 "
    "chain per resolved member)" % len(members))
jobs = [(tag, Pm, scans[tag]["float64_rung10_brackets"]) for tag, Pm in members]
results = {}
hits, near_g = [], []
resdir = os.path.join(HERE, "results")
os.makedirs(resdir, exist_ok=True)
t_pool = time.time()
with multiprocessing.get_context("fork").Pool(6) as pool:
    for tag, res in pool.imap_unordered(worker, jobs):
        results[tag] = res
        done = len(results)
        if res["status"] == "OK":
            g = res["gate_abs"]
            if g is not None and g <= 1e-9:
                hits.append(tag)
            elif g is not None and g <= 5e-4:
                near_g.append(tag)
            log("%s (%d/45): alpha %.6e d10 %.12f n* %s deficit %s gate %.3e "
                "r_exact %s%s" % (tag, done, res["alpha_mp"],
                                  res["deficit_rung10"], res["n_cross"],
                                  ("%.12f" % res["deficit"])
                                  if res["deficit"] is not None else None,
                                  g if g is not None else 9.9, res["r_exact"],
                                  "  [PARITY-LIFT RECORDED]"
                                  if res["parity_lift_recorded"] else ""))
        else:
            log("%s (%d/45): %s" % (tag, done, res["status"]))
        with open(os.path.join(resdir, "v411_partial.json"), "w") as fh:
            json.dump({"done": done, "results": results}, fh, default=str)
log("mp phase done in %.0fs" % (time.time() - t_pool))

# ---------------------------------------------------------------------------
# T0 (b): plane-00 replays the V392 leaf (0.972194360417 at n* = 197).
# ---------------------------------------------------------------------------
leaf00 = V392J["data"]["members"]["plane-00"]
p00 = results.get("plane-00", {})
anch_ok = (p00.get("status") == "OK"
           and p00.get("n_cross") == leaf00["n_cross"]
           and p00.get("deficit") is not None
           and abs(p00["deficit"] - float(leaf00["deficit"])) <= 1e-12)
chk("T0b plane-00 replays the V392 certified leaf (n* = %s, deficit %.12f "
    "vs leaf %.12f, |d| = %.2e <= 1e-12)"
    % (p00.get("n_cross"), p00.get("deficit") or -1,
       float(leaf00["deficit"]),
       abs((p00.get("deficit") or 9) - float(leaf00["deficit"]))), anch_ok)

# ---------------------------------------------------------------------------
# The landscape: 45 r values / gates sorted by |deficit - target|.
# ---------------------------------------------------------------------------
okres = [r for r in results.values() if r.get("status") == "OK"
         and r.get("gate_abs") is not None]
ladder_ok = anch_ok
data["members"] = results
land = sorted(((t, r["gate_abs"], r["r_exact"], r["deficit"], r["n_cross"])
               for t, r in results.items()
               if r.get("status") == "OK" and r.get("gate_abs") is not None),
              key=lambda z: z[1])
data["landscape_sorted"] = [{"tag": t, "gate": g, "r_exact": rr,
                             "deficit": d, "n_star": n}
                            for t, g, rr, d, n in land]
noroot = sorted(t for t, r in results.items()
                if r.get("status") == "NO-FIFTH-READ-SOLUTION-mp")
lifts = sorted(t for t, r in results.items()
               if r.get("status") == "OK" and r.get("parity_lift_recorded"))
data["no_fifth_read_mp"] = noroot
data["parity_lifts_recorded"] = lifts
best = land[0] if land else None
log("landscape: %d solved / %d no-root / %d lifts; closest gate %s (%s)"
    % (len(okres), len(noroot), len(lifts),
       ("%.3e" % best[1]) if best else None, best[0] if best else None))

if not ladder_ok:
    status, passed = "LADDER-BROKEN", False
elif hits:
    status = "PLANES-SUPPLIES-MU"
    passed = True
    chk("HIT gate 1e-9: %s - V396 battery booked by V392 is MANDATORY "
        "before any claim; paper unchanged in this dossier" % hits, True)
elif near_g:
    status = "PLANES-NEAR"
    passed = True
    chk("NEAR <= 5e-4: %s recorded (battery booked)" % near_g, True)
else:
    status = "PLANES-VOID"
    passed = True
    chk("T1 full-class judgement on the 45 certified planes at dps 50 "
        "(solved %d, no-fifth-read %d, recorded lifts %d): closest gate "
        "%s - the class is JUDGED as the eigenvalue channels were by V395; "
        "complete judgement, not one more null"
        % (len(okres), len(noroot), len(lifts),
           ("%.3e" % best[1]) if best else "no gate"), True)

out = {"id": "V411_planes_full_two_contact_tribunal", "tier": 1,
       "property": "the FULL certified-planes class (45 named channels) at "
                   "the exact two-contact tribunal: alpha pinned at the "
                   "fifth rung-10 read, prediction-free deficit at the "
                   "certified 208 crossing; gate 1e-9",
       "status": status, "pass": passed, "data": data, "checks": checks}
with open(os.path.join(resdir, "v411_planes_full_two_contact_tribunal.json"),
          "w") as fh:
    json.dump(out, fh, indent=1, default=str)
log("%s" % status)
sys.exit(0 if passed else 1)
