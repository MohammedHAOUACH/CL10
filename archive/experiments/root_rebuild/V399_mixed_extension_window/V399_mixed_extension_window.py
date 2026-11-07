#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V399 - the mixed-extension window (booked BEFORE the run in
review/pre_registrations_root.md, "V399_mixed_extension_window").

V398 recorded the structural datum: at FULL links the deficit slides
from 0.9898678 (0 mixed planes, S45) to 0.909873830 (10 mixed, S55) -
the target 0.9638787569864106 is BRACKETED, interpolated ~3.25 mixed
planes. Do the named intermediate extensions 45+m (m = 1..9, canonical
MIX prefix, full links) pass the 1e-9 supply gate?

10 booked candidates, frozen now: C45m1..C45m9 (stage T45 then
MIX[0:m]; for m < 10 these are NOT Lie-closed - [T_ab, h_c W] leaves
the prefix - words algebras with the projected link, defect recorded,
not hidden) + C21 (15 Cl6 planes + MIX[0:6], the only named CLOSED
sub-extension, defect 0 expected).

Machinery: verbatim copy of V398 (parameterized exact skeleton -
V79 structure constants, generic adjoint links range(n), derived
half-integer spectrum, exact Fractions Lagrange identity, exact mp
ladder dps50 at both clocks nmax 400, crossing window [2,400] - plus
the rescaled float64 proxy for the landscape). The target coefficient
appears ONLY in the judgment.

T0: S45 reproduces the V209 leaf to 1e-9 AND S55 reproduces the
full-links leaf published by V398 (56 / 0.9098738297317309, read from
the artifact) to 1e-9.

Verdicts: MIXED-WINDOW-HIT (battery V400 mandatory before ANY claim)
/ MIXED-WINDOW-NEAR / MIXED-WINDOW-MAP (measured landscape) /
PRESENTATION-GUARD-FAIL (T0).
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
from fractions import Fraction  # noqa: E402

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sps  # noqa: E402

import V392_two_contact_exact_ladder as V392  # noqa: E402
import V79_gauged_bond_layer as V79  # noqa: E402

V209 = V392.V209
LOOP, OBS_DEF = V392.LOOP, V392.OBS_DEF
ANG_CERT, ANG_FIFTH = V392.ANG_CERT, V392.ANG_FIFTH
DS = V209.D_S

T0T = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


# --- certified building blocks ONLY (construction inputs; NEVER the target)
from cl10 import clifford  # noqa: E402
from cl10 import engine as E  # noqa: E402

gam = [np.array(E.asnumpy(m), dtype=np.complex128)
       for m in clifford.generators()]
W = np.eye(32, dtype=np.complex128)
for a in range(10):
    W = W @ gam[a]
h11 = 1j * W
T45 = [1j * (gam[a] @ gam[b]) for a in range(10) for b in range(a + 1, 10)]
MIX = [1j * (gam[a] @ h11) for a in range(10)]
PL6 = [1j * (gam[a] @ gam[b]) for a in range(6) for b in range(a + 1, 6)]
data["construction_inputs"] = [
    "the 10 certified gammas, W, h_11 = i W, the public clocks; the "
    "target COEF/deficit appears ONLY in the judgment (gate)"]


def pairmat(T):
    out, dev = [], 0.0
    for a in range(T.shape[0]):
        row = []
        for b in range(T.shape[1]):
            z = T[a, b]
            dev = max(dev, abs(z.real - round(z.real)),
                      abs(z.imag - round(z.imag)))
            row.append((int(round(z.real)), int(round(z.imag))))
        out.append(row)
    return out, dev


# --- skeleton machinery: verbatim V398 copy (generic links, DL-generic)
def adjoint_links(f, n):
    return [np.array(-1j * f[A], dtype=np.complex128) for A in range(n)]


def skeleton_for(name, Ts):
    f, k, antisym = V79.structure_constants(Ts)
    DL = len(Ts)
    defect = 0.0
    for a in range(DL):
        for b in range(a + 1, DL):
            comm = Ts[a] @ Ts[b] - Ts[b] @ Ts[a]
            pr = sum(1j * f[a, b, c] * Ts[c] for c in range(DL))
            defect = max(defect, float(np.abs(comm - pr).max()))
    Ls = adjoint_links(f, DL)
    TL = np.zeros((DS * DL, DS * DL), dtype=np.complex128)
    for A in range(DL):
        TL += np.kron(Ts[A], Ls[A])
    herm = float(np.abs(TL - TL.conj().T).max())
    ev = np.linalg.eigvalsh((TL + TL.conj().T) / 2)
    eigs_int = sorted({round(2 * float(x)) / 2 for x in ev})
    half = max(abs(float(x) - round(2 * x) / 2) for x in ev)
    R2 = sps.csr_matrix(np.rint(2 * TL.real).astype(np.int64))
    I2 = sps.csr_matrix(np.rint(2 * TL.imag).astype(np.int64))
    n2 = DS * DL
    eigs2 = sorted({int(round(2 * x)) for x in eigs_int})

    def lag(e2):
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
        B = np.zeros((DS, DS), dtype=object)
        C = np.zeros((DS, DS), dtype=object)
        for j in range(DL):
            B = B + Rd[j::DL, j::DL]
            C = C + Id[j::DL, j::DL]
        return (B, C), den

    blocks, dens = {}, {}
    for e2 in eigs2:
        blocks[e2], dens[e2] = lag(e2)
    bad = 0
    for a in range(DS):
        for b in range(DS):
            s = sum(Fraction(int(blocks[e2][0][a][b]), dens[e2])
                    for e2 in eigs2)
            if s != (DL if a == b else 0):
                bad += 1
    chk("skeleton %s: antisym %.1e, Lie-defect %.1e, TL herm %.1e, "
        "half-int %.1e (eigs %s), EXACT Lagrange %d/1024 bad"
        % (name, antisym, defect, herm, half, eigs2, bad),
        antisym <= 1e-9 and herm <= 1e-9 and half <= 1e-6 and bad == 0)
    return {"name": name, "DL": DL, "eigs2": eigs2, "blocks": blocks,
            "dens": dens, "defect": defect}


# --- rescaled float64 proxy: verbatim V398 copy
CART = V209.skeleton()[4]


def cfloat(K):
    tot = 0.0
    for nz in CART:
        A = B = 0.0
        for (a, b, hr, hi) in nz:
            kc = K[b][a]
            kr, ki = kc.real, kc.imag
            A += hr * kr - hi * ki
            B += hr * ki + hi * kr
        tot += math.hypot(A, B)
    return tot


def proxy_chain(skel, planes, g):
    I32 = np.eye(DS, dtype=np.complex128)
    cosv, sinv = math.cos(g), math.sin(g)
    G = I32.copy()
    for T in planes:
        G = G @ (cosv * I32 - 1j * sinv * T)
    Mx = np.zeros((DS, DS), dtype=np.complex128)
    for e2 in skel["eigs2"]:
        e = e2 / 2.0
        pc, ps = math.cos(g / 2 * e), math.sin(g / 2 * e)
        Bm, Cm = skel["blocks"][e2]
        Bf = np.array([[float(x) for x in row] for row in Bm])
        Cf = np.array([[float(x) for x in row] for row in Cm])
        acc = (pc * Bf - ps * Cf) + 1j * (pc * Cf + ps * Bf)
        Mx += (acc @ G) / (skel["dens"][e2] * skel["DL"])
    X = Mx @ G
    Xp, Gp = I32.copy(), I32.copy()
    lX = lG = 0.0
    out, cross = {}, None
    for n in range(1, 401):
        Xp = Xp @ X
        sX = float(np.abs(Xp).max()) or 1e-300
        Xp = Xp / sX
        lX += math.log(sX)
        Gp = Gp @ G
        sG = float(np.abs(Gp).max()) or 1e-300
        Gp = Gp / sG
        lG += math.log(sG)
        F = math.exp(lX - lG) * cfloat(Xp) / cfloat(Gp)
        out[n] = F
        if cross is None and 1e-9 < abs(F) <= LOOP:
            cross = n
    return cross, out


# --- exact mp chain: verbatim V398 copy (cache keyed on candidate tag)
_GC99 = {}


def mp_chain(tag, angle_expr, nmax, dps, planes_pair, skel):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1).isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (tag, txt, dps)
        if key not in _GC99:
            G0 = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
            for T in planes_pair:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0)) - sinv * t[0])
                       for b, t in enumerate(row)] for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC99[key] = G0
        G = _GC99[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
        for e in skel["eigs2"]:
            e_mp = mp.mpf(e) / 2
            pc, ps = mp.cos(g / 2 * e_mp), mp.sin(g / 2 * e_mp)
            Bm, Cm = skel["blocks"][e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(DS)] for a in range(DS)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (skel["dens"][e] * skel["DL"])
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(DS)] for a in range(DS)]
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(DS)] for a in range(DS)]
        X = V209.cmm(Mx, G)
        Xp = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        Gp = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, CART)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, CART)), mp.mpf(0))
            out[n] = (cX / cG) if cG != 0 else None
        cross = None
        for n in range(2, min(400, nmax) + 1):
            Fn = out.get(n)
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                cross = n
                break
        return out, cross


# ---------------------------------------------------------------------------
# the booked candidate list (frozen now; the target is nowhere here)
# ---------------------------------------------------------------------------
SK = {}
CANDS = []

SK["S45"] = skeleton_for("S45", T45)
SK["S55"] = skeleton_for("S55", T45 + MIX)
add_tag = CANDS.append
add_tag({"tag": "S45", "skel": "S45", "planes": T45})
add_tag({"tag": "S55", "skel": "S55", "planes": T45 + MIX})
for m in range(1, 10):
    nm = "C45m%d" % m
    SK[nm] = skeleton_for(nm, T45 + MIX[:m])
    add_tag({"tag": nm, "skel": nm, "planes": T45 + MIX[:m]})
SK["C21"] = skeleton_for("C21", PL6 + MIX[:6])
add_tag({"tag": "C21", "skel": "C21", "planes": PL6 + MIX[:6]})

# proxies (landscape only; the gate is mp)
prox = {}
for c in CANDS:
    c1, o1 = proxy_chain(SK[c["skel"]], c["planes"], math.pi / 4 + 1e-8)
    prox[c["tag"]] = {"cross_pi4": c1,
                      "deficit_pi4": (abs(o1[c1]) / LOOP if c1 else None),
                      "gate": (abs(abs(o1[c1]) / LOOP - OBS_DEF)
                               if c1 else None)}
    log("proxy %-7s gate %s" % (
        c["tag"], ("%.3e" % prox[c["tag"]]["gate"])
        if prox[c["tag"]]["gate"] is not None else "no-cross"))
data["proxy"] = prox

# ---------------------------------------------------------------------------
# the exact mp phase: both clocks, nmax 400
# ---------------------------------------------------------------------------
results = {}
for c in CANDS:
    tag, skel = c["tag"], SK[c["skel"]]
    planes_pair, dev = [], 0.0
    for T in c["planes"]:
        pm, d = pairmat(T)
        dev = max(dev, d)
        planes_pair.append(pm)
    r = {"exact_pair_dev": dev, "defect": skel["defect"]}
    t0 = time.time()
    o1, x1 = mp_chain(tag, ANG_CERT, 400, 50, planes_pair, skel)
    r["cross_pi4"] = x1
    d1 = float(abs(o1[x1]) / LOOP) if x1 is not None else None
    r["deficit_pi4"] = d1
    r["gate"] = abs(d1 - OBS_DEF) if d1 is not None else None
    o2, x2 = mp_chain(tag + "|5", ANG_FIFTH, 400, 50, planes_pair, skel)
    r["cross_fifth"] = x2
    r["deficit_rung10"] = (float(abs(o2[10]) / LOOP)
                           if o2[10] is not None else None)
    results[tag] = r
    log("mp %-7s cross %s deficit %s gate %s defect %.1e (%.0fs)" % (
        tag, x1, d1, ("%.3e" % r["gate"]) if r["gate"] is not None
        else "no-cross", skel["defect"], time.time() - t0))

# T0 double (leaves read from artifacts, not transcribed)
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as fh:
    L209 = json.load(fh)["data"]["certified"]["pi/4@1e-8"]
with open(os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                       "V398_fifth_word_presentation_census", "results",
                       "v398_fifth_word_presentation_census.json")) as fh:
    L55 = json.load(fh)["data"]["erratum"]["s55_full"]
t0a = (results["S45"]["cross_pi4"] == L209["first_crossing_n"]
       and abs(results["S45"]["deficit_pi4"] - L209["deficit"]) <= 1e-9)
t0b = (results["S55"]["cross_pi4"] == L55["cross"]
       and abs(results["S55"]["deficit_pi4"] - L55["deficit"]) <= 1e-9)
chk("T0a: S45 reproduces the V209 leaf (cross %s, |d| %.1e <= 1e-9)"
    % (results["S45"]["cross_pi4"],
       abs((results["S45"]["deficit_pi4"] or 0) - L209["deficit"])), t0a)
chk("T0b: S55 reproduces the V398 full-links leaf (cross %s, |d| %.1e "
    "<= 1e-9)" % (results["S55"]["cross_pi4"],
                  abs((results["S55"]["deficit_pi4"] or 0)
                      - L55["deficit"])), t0b)
data["results"] = results

# measured window: deficit vs m landscape + interpolation from MEASURED
# endpoints only (S45 and S55 read above; no target inside)
mdef = [(0, results["S45"]["deficit_pi4"]), (10, results["S55"]["deficit_pi4"])]
mid = [(m, results["C45m%d" % m]["deficit_pi4"]) for m in range(1, 10)]
data["window"] = {"endpoints": mdef, "intermediate": mid,
                  "c21": {"deficit": results["C21"]["deficit_pi4"],
                          "cross": results["C21"]["cross_pi4"],
                          "gate": results["C21"]["gate"]}}
slo = (mdef[1][1] - mdef[0][1]) / 10.0
data["window"]["slope_per_mixed_plane_measured"] = slo
data["window"]["interpolated_m_for_target"] = (
    (OBS_DEF - mdef[0][1]) / slo)

gates = {t: r["gate"] for t, r in results.items() if r["gate"] is not None}
best_tag = min(gates, key=gates.get) if gates else None
data["best"] = {"tag": best_tag, "gate": gates.get(best_tag)}
data["landscape_sorted"] = sorted(
    [{"tag": t, "deficit": r["deficit_pi4"], "gate": r["gate"],
      "cross": r["cross_pi4"], "rung10": r["deficit_rung10"],
      "defect": r["defect"]}
     for t, r in results.items() if r["deficit_pi4"] is not None],
    key=lambda d: d["gate"])


def dump(status, passed):
    out = {"id": "V399_mixed_extension_window", "tier": 1,
           "property": "the bracket recorded by V398 tested by MEASUREMENT: "
                       "named 45+m mixed extensions (full links, m=1..9) + "
                       "the closed C21 control, exact two-clock ladders, the "
                       "1e-9 supply gate; the target never enters a "
                       "construction",
           "status": status, "pass": passed, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v399_mixed_extension_window.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)
    return 0 if passed else 1


if not (t0a and t0b):
    sys.exit(dump("PRESENTATION-GUARD-FAIL", False))
hits = [t for t, g in gates.items() if g <= 1e-9]
near = [t for t, g in gates.items() if g <= 5e-4]
if hits:
    status = "MIXED-WINDOW-HIT (%s)" % hits
    data["next"] = ("V400-CONFIRMATION-BATTERY MANDATORY BEFORE ANY CLAIM "
                    "(booked 2026-11-07): B1 dps 30/50/80 at 1e-12; B2 "
                    "regularization 1e-6..1e-10 at 1e-9; B3 rung-3/17 reads "
                    "+ parity rule exact at rungs 6/10/14; B4 content 32 "
                    "weights = certified+mirror; B5 exact guards replayed; "
                    "B6 independent path; B7 no-COEF audit.")
elif near:
    status = "MIXED-WINDOW-NEAR (%s)" % near
else:
    status = "MIXED-WINDOW-MAP (best %s gate %s)" % (
        best_tag, "%.3e" % gates[best_tag] if gates else "no-cross")
sys.exit(dump(status, True))
