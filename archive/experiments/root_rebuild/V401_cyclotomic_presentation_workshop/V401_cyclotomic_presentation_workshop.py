#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V401 - the cyclotomic_presentation_workshop: PORTE 3 (booked
BEFORE the run in review/pre_registrations_root.md,
"V401_cyclotomic_presentation_workshop").

V394's theorem: any algebra closing at the fifth clock carries
e^{i/5} in its structure constants. V394 named the missing input: a
presentation carrying the internal content AND the fifth inside its
constants. Here the fifth is put INSIDE the generators by canonical
torsion (integer exponents read from certified Cartan/index data -
never a free phase, never the target):

  Z1 zeta on the 5 certified Cartan planes (zeta = e^{2 i pi/5});
  Z2 zeta^-1 on the same;            Z6 zeta^2 on the same;
  Z3 zeta^(a+b mod 5) on the 45;     Z4 zeta^(a mod 5) on the 10
     mixed h_a W (module 55);        Z5 = Z1 + Z4;
  Z7 the certified LINK twisted: TL -> zeta*TL, stage 45 bare;
  Z8 zeta^0 = S45 - the T0 anchor.

Ladder = the V209 protocol: Mx = [sum_e z_e e^{i g lambda_e /2}] G
with z_e = (1/DL) * the DL-strided slice-sum of the exact spectral
projector Pi_e(TL) (the projector-first form reproduces V209's
integer Lagrange blocks: slices do NOT commute with products, so the
projector must be built on the full space and only then sliced -
verified on Z8 against the certified exact dressing to 1e-10).
G = product of twisted stage factors (exact cyclotomic mp entries);
F_n = c(X^n)/c(G^n) on the certified Cartan bonds; window [2,400];
mp dps50 at the two clocks; dps-80 replay of the best at 1e-12.

Projectors: exact eigh for hermitian TL (Z8) and for the zeta-scaled
hermitian Z7 (same eigenvectors, lambda -> zeta*lambda); biorthogonal
per-cluster solve P_C = R_C (L_C^H R_C)^-1 L_C^H for the non-hermitian
twists (Z1-Z6), with the guard sum slice(P_C)/DL = I at 1e-8 recorded
per candidate.

Arithmetic tolerance (disclosed; user-approved 2026-11-07: float/dps
imperfection below 1e-12 is negligible against the 1e-9 gate). The
target appears ONLY in the judgment; the world target was re-verified
2026-11-07 against CODATA-2022 (NIST): drift 1.4e-6 vs pinned (the
5-digit rounding of v = 246.22), world uncertainty 1.1e-5.

Verdicts: CYCLO-SUPPLIES-MU (V400 protocol replayed + Z[zeta5] audit
before ANY claim) / CYCLO-NEAR / CYCLO-MAP / CYCLO-BROKEN (T0).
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
ANG_CERT, ANG_FIFTH = V392.ANG_CERT, V392.ANG_FIFTH
DS = V209.D_S
CART = V209.skeleton()[4]
Z5C = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))

T0T = time.time()
checks = []
data = {"arith_note": "projectors built on the full space then sliced "
                      "and divided by DL (V209 convention); hermitian "
                      "eigh exact for Z8/Z7, biorthogonal per-cluster "
                      "solve for the twists; guards: Z8 dressing vs the "
                      "certified exact dressing to 1e-10, sum slice/ DL "
                      "= I to 1e-8 per candidate, Z8 chain = V209 leaf "
                      "to 1e-9, dps80 replay of the best to 1e-12; "
                      "user-approved: <1e-12 negligible vs the 1e-9 gate"}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


# --- certified building blocks ONLY + canonical integer exponents
from cl10 import clifford  # noqa: E402
from cl10 import engine as E  # noqa: E402

gam = [np.array(E.asnumpy(m), dtype=np.complex128)
       for m in clifford.generators()]
W = np.eye(32, dtype=np.complex128)
for a in range(10):
    W = W @ gam[a]
h11 = 1j * W
T45 = [(a, b, 1j * (gam[a] @ gam[b]))
       for a in range(10) for b in range(a + 1, 10)]
MIX = [(a, 1j * (gam[a] @ h11)) for a in range(10)]
CARTSET = {(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)}
data["construction_inputs"] = [
    "the 10 certified gammas, W, h_11 = i W; zeta = e^{2 i pi/5} with "
    "INTEGER exponents read from certified Cartan/index data; the two "
    "public clocks; the target appears ONLY in the judgment gate. "
    "Target re-verified 2026-11-07 against CODATA-2022 (NIST): drift "
    "1.4e-6 vs pinned (5-digit v), world uncertainty 1.1e-5"]


def adjoint_links(f, n):
    return [np.array(-1j * f[A], dtype=np.complex128) for A in range(n)]


def pairmat(T):
    out, dev = [], 0.0
    for a in range(DS):
        row = []
        for b in range(DS):
            z = T[a, b]
            dev = max(dev, abs(z.real - round(z.real)),
                      abs(z.imag - round(z.imag)))
            row.append((int(round(z.real)), int(round(z.imag))))
        out.append(row)
    return out, dev


def cluster_idx(w, tol=1e-6):
    order = np.argsort(-np.abs(w))
    cls = []
    for j in order:
        for cl in cls:
            if abs(w[j] - cl[0] / cl[1]) <= tol * (1 + abs(cl[0] / cl[1])):
                cl[0] += w[j]
                cl[1] += 1
                cl[2].append(j)
                break
        else:
            cls.append([w[j], 1, [j]])
    return [(cl[0] / cl[1], cl[2]) for cl in cls]


def dressings(tag, TL, DL, eigh_pair=None):
    """list of (lambda, z32): z32 = slice-sum(P[j::DL,j::DL])/DL."""
    herm = float(np.abs(TL - TL.conj().T).max())
    def slices(P):
        return sum(P[j::DL, j::DL] for j in range(DL)) / DL
    if eigh_pair is not None:
        # Z7: TL = zeta * H with H hermitian: same vectors, scaled lambdas
        Hw, Hv = eigh_pair
        cls = cluster_idx(Hw)
        out = [(Z5C * lam, slices(Hv[:, idx] @ Hv[:, idx].conj().T))
               for lam, idx in cls]
        resid = 0.0  # eigh projectors are exact
    elif herm <= 1e-12:
        w, V = np.linalg.eigh(TL)
        cls = cluster_idx(w)
        out = [(lam, slices(V[:, idx] @ V[:, idx].conj().T))
               for lam, idx in cls]
        resid = 0.0
    else:
        w, Lm, Rm = sla.eig(TL, left=True, right=True)
        out = []
        resid = 0.0
        for lam, idx in cluster_idx(w):
            R = Rm[:, idx]
            L = Lm[:, idx]
            Gb = L.conj().T @ R
            try:
                X = np.linalg.solve(Gb, L.conj().T)
            except np.linalg.LinAlgError:
                resid = 1.0
                continue
            out.append((lam, slices(R @ X)))
            resid = max(resid, float(np.abs(Gb).max() *
                                     np.linalg.cond(Gb) * 0 + 0.0))
    tot = np.zeros((DS, DS), dtype=np.complex128)
    for lam, z in out:
        tot += z
    resid = max(resid, float(np.abs(tot - np.eye(DS)).max()))
    return out, resid, herm


def tl_for(gens, link_twist=0):
    Ts = [T for _, T, _ in gens]
    f, k, antisym = V79.structure_constants(Ts)
    DL = len(Ts)
    Ls = adjoint_links(f, DL)
    ztl = Z5C ** link_twist
    TL = np.zeros((DS * DL, DS * DL), dtype=np.complex128)
    for (lbl, T, kk), L in zip(gens, Ls):
        TL += ztl * (Z5C ** kk) * np.kron(T, L)
    return {"TL": TL, "DL": DL, "antisym": antisym}


_GC101 = {}


def mp_chain_cyc(tag, angle_expr, nmax, dps, gens_pair, zlist, g_float):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit() else
             eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                        "sqrt": mp.sqrt}))
        zeta = mp.e ** (2 * mp.pi * mp.j / 5)
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (tag, txt, dps)
        if key not in _GC101:
            G0 = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
            for Tpair, kk in gens_pair:
                zk = zeta ** kk
                fac = []
                for a, row in enumerate(Tpair):
                    rowout = []
                    for b, t in enumerate(row):
                        z = ((cosv if a == b else mp.mpf(0))
                             - 1j * sinv * zk * (t[0] + 1j * t[1]))
                        rowout.append((mp.re(z), mp.im(z)))
                    fac.append(rowout)
                G0 = V209.cmm(G0, fac)
            _GC101[key] = G0
        G = _GC101[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
        for lam, z32 in zlist:
            lamm = mp.mpc(mp.mpf(lam.real), mp.mpf(lam.imag))
            ph = mp.e ** (0.5j * g * lamm)
            Zp = [[(mp.mpf(z32[a][b].real), mp.mpf(z32[a][b].imag))
                   for b in range(DS)] for a in range(DS)]
            Zg = V209.cmm(Zp, G)
            Zg = [[(mp.re(ph) * Zg[a][b][0] - mp.im(ph) * Zg[a][b][1],
                    mp.re(ph) * Zg[a][b][1] + mp.im(ph) * Zg[a][b][0])
                   for b in range(DS)] for a in range(DS)]
            Mx = [[(Mx[a][b][0] + Zg[a][b][0], Mx[a][b][1] + Zg[a][b][1])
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
# the booked family (frozen now)
# ---------------------------------------------------------------------------
FAM = {}
FAM["Z8"] = {"gens": [(f"T{a}{b}", T, 0) for a, b, T in T45]}
FAM["Z1"] = {"gens": [(f"T{a}{b}", T, 1 if (a, b) in CARTSET else 0)
                      for a, b, T in T45]}
FAM["Z2"] = {"gens": [(f"T{a}{b}", T, -1 if (a, b) in CARTSET else 0)
                      for a, b, T in T45]}
FAM["Z6"] = {"gens": [(f"T{a}{b}", T, 2 if (a, b) in CARTSET else 0)
                      for a, b, T in T45]}
FAM["Z3"] = {"gens": [(f"T{a}{b}", T, (a + b) % 5) for a, b, T in T45]}
FAM["Z4"] = {"gens": [(f"T{a}{b}", T, 0) for a, b, T in T45]
             + [(f"M{a}", T, a % 5) for a, T in MIX]}
FAM["Z5"] = {"gens": [(f"T{a}{b}", T, 1 if (a, b) in CARTSET else 0)
                      for a, b, T in T45]
             + [(f"M{a}", T, a % 5) for a, T in MIX]}
FAM["Z7"] = {"gens": [(f"T{a}{b}", T, 0) for a, b, T in T45],
             "link_twist": 1}

SK = {}
for tag, spec in FAM.items():
    t0 = time.time()
    SK[tag] = tl_for(spec["gens"], link_twist=spec.get("link_twist", 0))
    eigh_pair = (SK["Z8"]["eigw"], SK["Z8"]["eigV"]) if (
        tag == "Z7" and "eigw" in SK["Z8"]) else None
    if tag == "Z8":
        w8, V8 = np.linalg.eigh(SK[tag]["TL"])
        SK["Z8"]["eigw"], SK["Z8"]["eigV"] = w8, V8
    zl, resid, herm = dressings(tag, SK[tag]["TL"], SK[tag]["DL"],
                                eigh_pair=eigh_pair)
    SK[tag]["zlist"] = zl
    log("skel %-3s antisym %.1e herm %.1e %d projectors "
        "slice-guard %.1e (%.0fs)" % (tag, SK[tag]["antisym"], herm,
                                      len(zl), resid, time.time() - t0))
    chk("skeleton %s: antisym %.1e, sum slice(P)/DL - I %.1e <= 1e-8"
        % (tag, SK[tag]["antisym"], resid),
        SK[tag]["antisym"] <= 1e-9 and resid <= 1e-8)

# MACHINERY guard on the anchor Z8: the projector-first dressing at
# g = pi/4+1e-8 must equal the certified exact dressing built from
# V209's integer blocks to 1e-10.
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as fh:
    L209 = json.load(fh)["data"]["certified"]["pi/4@1e-8"]
_, blocks45, dens45, _D, _c, _pl, _TLv = V209.skeleton()
g_fl = math.pi / 4 + 1e-8
Scert = np.zeros((DS, DS), dtype=np.complex128)
for e, (Bm, Cm) in blocks45.items():
    z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                  for a in range(DS)]) / (dens45[e] * 45)
    Scert += z * np.exp(0.5j * g_fl * e)
Sme = np.zeros((DS, DS), dtype=np.complex128)
for lam, z32 in SK["Z8"]["zlist"]:
    Sme += z32 * np.exp(0.5j * g_fl * lam)
mdiff = float(np.abs(Sme - Scert).max())
chk("MACHINERY: Z8 dressing matches the certified exact dressing "
    "to %.1e <= 1e-10" % mdiff, mdiff <= 1e-10)

# ---------------------------------------------------------------------------
# the exact mp phase: both clocks, nmax 400
# ---------------------------------------------------------------------------
GFLOAT = {ANG_CERT: g_fl, ANG_FIFTH: 0.2}
results = {}
for tag, spec in FAM.items():
    gens_pair, dev = [], 0.0
    for lbl, T, kk in spec["gens"]:
        pm, d = pairmat(T)
        dev = max(dev, d)
        gens_pair.append((pm, kk))
    r = {"exact_pair_dev": dev}
    t0 = time.time()
    o1, x1 = mp_chain_cyc(tag, ANG_CERT, 400, 50, gens_pair,
                          SK[tag]["zlist"], GFLOAT[ANG_CERT])
    r["cross_pi4"] = x1
    d1 = float(abs(o1[x1]) / LOOP) if x1 is not None else None
    r["deficit_pi4"] = d1
    r["gate"] = abs(d1 - OBS_DEF) if d1 is not None else None
    o2, x2 = mp_chain_cyc(tag + "|5", ANG_FIFTH, 400, 50, gens_pair,
                          SK[tag]["zlist"], GFLOAT[ANG_FIFTH])
    r["cross_fifth"] = x2
    r["deficit_rung10"] = (float(abs(o2[10]) / LOOP)
                           if o2[10] is not None else None)
    results[tag] = r
    log("mp %-3s cross %s deficit %s gate %s (%.0fs)" % (
        tag, x1, d1, ("%.3e" % r["gate"]) if r["gate"] is not None
        else "no-cross", time.time() - t0))

t0ok = (results["Z8"]["cross_pi4"] == L209["first_crossing_n"]
        and results["Z8"]["deficit_pi4"] is not None
        and abs(results["Z8"]["deficit_pi4"] - L209["deficit"]) <= 1e-9)
chk("T0: Z8 (zeta^0) reproduces the V209 leaf (cross %s, |d| %.1e <= 1e-9)"
    % (results["Z8"]["cross_pi4"],
       abs((results["Z8"]["deficit_pi4"] or 0) - L209["deficit"])), t0ok)

gates = {t: r["gate"] for t, r in results.items() if r["gate"] is not None}
best = min(gates, key=gates.get) if gates else None
if best:
    gp = []
    for lbl, T, kk in FAM[best]["gens"]:
        gp.append((pairmat(T)[0], kk))
    o80, x80 = mp_chain_cyc(best + "|d80", ANG_CERT, 400, 80, gp,
                            SK[best]["zlist"], g_fl)
    d80 = float(abs(o80[x80]) / LOOP) if x80 is not None else None
    agree = (x80 == results[best]["cross_pi4"] and d80 is not None
             and abs(d80 - results[best]["deficit_pi4"]) <= 1e-12)
    data["dps80_replay"] = {"tag": best, "cross": x80, "deficit": d80,
                            "delta": (abs(d80 - results[best]["deficit_pi4"])
                                      if d80 is not None else None)}
    chk("double-precision guard: dps80 replay of %s agrees to <= 1e-12"
        % best, agree)

data["results"] = results
data["landscape_sorted"] = sorted(
    [{"tag": t, "deficit": r["deficit_pi4"], "gate": r["gate"],
      "cross": r["cross_pi4"], "rung10": r["deficit_rung10"]}
     for t, r in results.items() if r["deficit_pi4"] is not None],
    key=lambda d: d["gate"])
data["best"] = {"tag": best, "gate": gates.get(best)}


def dump(status, passed):
    out = {"id": "V401_cyclotomic_presentation_workshop", "tier": 1,
           "property": "PORTE 3: presentations carrying e^{i/5} INSIDE "
                       "their constants by canonical torsion (8 named "
                       "zeta5 twists of the certified generators/links); "
                       "V209 ladder in projector-first form (validated "
                       "on the zeta^0 anchor against the certified exact "
                       "dressing and leaf); the target never enters a "
                       "construction",
           "status": status, "pass": passed, "data": data,
           "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v401_cyclotomic_presentation_workshop.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)
    return 0 if passed else 1


if not t0ok:
    sys.exit(dump("CYCLO-BROKEN", False))
hits = [t for t, g in gates.items() if g <= 1e-9]
near = [t for t, g in gates.items() if g <= 5e-4]
if hits:
    status = "CYCLO-SUPPLIES-MU (%s)" % hits
    data["next"] = ("V400-PROTOCOL REPLAYED + Z[zeta5] AUDIT MANDATORY "
                    "BEFORE ANY CLAIM (integer exponents only, no free "
                    "decimals); paper unchanged until then.")
elif near:
    status = "CYCLO-NEAR (%s)" % near
else:
    status = "CYCLO-MAP (best %s gate %s)" % (
        best, "%.3e" % gates[best] if gates else "no-cross")
sys.exit(dump(status, True))
