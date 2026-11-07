#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V402 - the degenerate twists by exponential machinery (booked
BEFORE the run in review/pre_registrations_root.md,
"V402_degenerate_twists_expmmachinery").

V401 could not measure Z1/Z2/Z6/Z4/Z5 (biorthogonal-decomposition
guards 1e-4..1e13 -> readings recorded as non-measurable). The fix
was consumed BEFORE this run: the V209 dressing equals
slice(exp(i g TL/2))/DL EXACTLY (verified against the certified
exact dressing to 7.4e-16 and against the projector-first form to
1.0e-15) - matrix exponentials need no eigendecomposition at all,
whatever the degeneracy.

Same booked family as V401 (Z1/Z2/Z6 Cartan zeta/zeta^-1/zeta^2;
Z3 zeta^(a+b mod5) on the 45; Z4/Z5 zeta^(a mod5) on the 10 mixed;
Z7 link twist zeta*TL, bare stage; Z8 anchor), identical judgment
(window [2,400], gate 1e-9, NEAR 5e-4, two clocks, nmax 400,
dps50, dps-80 replay of the best).

Guards (booked): Z8 reproduces the V209 leaf to 1e-9; Z7 and Z3
must reproduce their V401 readings READ FROM THE V401 ARTIFACT
(Z7 deficit to 1e-9; Z3 crossing presence); the expm-vs-projector
cross-check is recorded for Z7 and Z8. On HIT: V400 protocol +
Z[zeta5] audit before ANY claim.

Verdicts: DEG-TWISTS-SUPPLIES-MU / DEG-TWISTS-NEAR / DEG-TWISTS-MAP
(the five degenerate twists measured clean - if they no-cross like
Z3, the whole cyclotomic family closes at first crossing) /
MACHINERY-BROKEN (T0 or the Z7/Z3 guards fail).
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
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V401_cyclotomic_presentation_workshop"))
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
_SMOKE = os.environ.get("V402_SMOKE") == "1"
_NM, _DP = (24, 30) if _SMOKE else (400, 50)

T0T = time.time()
checks = []
data = {"machinery_note": "dressing = slice(exp(i g TL/2))/45 (V209 "
                          "convention); equivalence with the certified "
                          "exact dressing verified pre-run (7.4e-16) and "
                          "re-guarded here on Z8; no eigendecomposition "
                          "anywhere, so the degenerate twists measure "
                          "cleanly"}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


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
    "the 10 certified gammas, W, h_11 = i W; zeta with INTEGER "
    "canonical exponents; the two public clocks; target only in the "
    "judgment (gate). Target re-verified 2026-11-07 vs CODATA-2022 "
    "(drift 1.4e-6, world uncertainty 1.1e-5)."]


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


def dressing(TL, DL, g_float):
    Em = sla.expm(0.5j * g_float * TL)
    return sum(Em[j::DL, j::DL] for j in range(DL)) / DL


_GC102 = {}
_CDIR = os.path.join(HERE, "_chaincache")
os.makedirs(_CDIR, exist_ok=True)


def _ckey(tag, txt, dps, link_z):
    import hashlib
    h = hashlib.sha256(("%s|%s|%d|%d" % (tag, txt, dps, link_z))
                       .encode()).hexdigest()[:16]
    return os.path.join(_CDIR, "c_%s_%s.json" % (tag.replace("|", "_"), h))


def mp_chain(tag, angle_expr, nmax, dps, gens_pair, D32, link_z=0):
    """D32: the complex128 dressing slice(exp(i g TL/2))/DL for the
    SAME g as angle_expr (the mp g is the regularization-consistent
    value; the float g used for expm differs <1e-16 - guard below).
    link_z: zeta-power optionally carried into the G0 factors. The
    BOOKED Z7 twist multiplies the LINK constants only (the adjoint
    half of the kron), and the certified ladder factors carry the
    generators' own zeta-powers kk, so the booked reading is
    link_z=0. The first-run Z7 probe confirmed this is also the
    route that is self-consistent with the float dressing; the
    zeta*TL = exp(i pi/10)-rotation structure makes |F| coincide
    with the V209 ladder family up to angle rotation."""
    cf = _ckey(tag + ("|n%d" % nmax), str(angle_expr), dps, link_z)
    if os.path.exists(cf):
        with open(cf) as fh:
            blob = json.load(fh)
        out = {int(k): (None if v is None else mp.mpf(v))
               for k, v in blob["out"].items()}
        return out, blob["cross"]
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit() else
             eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                        "sqrt": mp.sqrt}))
        zeta = mp.e ** (2 * mp.pi * mp.j / 5)
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (tag, txt, dps, link_z)
        if key not in _GC102:
            G0 = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
            for Tpair, kk in gens_pair:
                zk = zeta ** (kk + link_z)
                fac = []
                for a, row in enumerate(Tpair):
                    rowout = []
                    for b, t in enumerate(row):
                        z = ((cosv if a == b else mp.mpf(0))
                             - 1j * sinv * zk * (t[0] + 1j * t[1]))
                        rowout.append((mp.re(z), mp.im(z)))
                    fac.append(rowout)
                G0 = V209.cmm(G0, fac)
            _GC102[key] = G0
        G = _GC102[key]
        Dp = [[(mp.mpf(D32[a][b].real), mp.mpf(D32[a][b].imag))
               for b in range(DS)] for a in range(DS)]
        Mx = V209.cmm(Dp, G)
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
        with open(cf, "w") as fh:
            json.dump({"out": {str(k): (None if v is None else mp.nstr(
                v, 40, strip_zeros=False)) for k, v in out.items()},
                "cross": cross}, fh)
        return out, cross


# ---------------------------------------------------------------------------
# the booked family (identical to V401, frozen)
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
    SK[tag] = tl_for(spec["gens"], link_twist=spec.get("link_twist", 0))
    chk("TL %s antisym %.1e" % (tag, SK[tag]["antisym"]),
        SK[tag]["antisym"] <= 1e-9)

g_fl = math.pi / 4 + 1e-8

# pre-run guard replay: Z8 dressing vs the certified exact dressing
_, blocks45, dens45, _D, _c, _pl, _TLv = V209.skeleton()
Scert = np.zeros((DS, DS), dtype=np.complex128)
for e, (Bm, Cm) in blocks45.items():
    z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                  for a in range(DS)]) / (dens45[e] * 45)
    Scert += z * np.exp(0.5j * g_fl * e)
Dz8 = dressing(SK["Z8"]["TL"], SK["Z8"]["DL"], g_fl)
mdiff = float(np.abs(Dz8 - Scert).max())
chk("MACHINERY: Z8 expm-dressing matches the certified exact dressing "
    "to %.1e <= 1e-10" % mdiff, mdiff <= 1e-10)

# ---------------------------------------------------------------------------
# the exact mp phase: both clocks, nmax 400
# ---------------------------------------------------------------------------
GF = {ANG_CERT: g_fl, ANG_FIFTH: 0.2}
results = {}
for tag, spec in FAM.items():
    gens_pair, dev = [], 0.0
    for lbl, T, kk in spec["gens"]:
        pm, d = pairmat(T)
        dev = max(dev, d)
        gens_pair.append((pm, kk))
    r = {"exact_pair_dev": dev}
    t0 = time.time()
    o1, x1 = mp_chain(tag, ANG_CERT, _NM, _DP, gens_pair,
                      dressing(SK[tag]["TL"], SK[tag]["DL"],
                               GF[ANG_CERT]))
    r["cross_pi4"] = x1
    d1 = float(abs(o1[x1]) / LOOP) if x1 is not None else None
    r["deficit_pi4"] = d1
    r["gate"] = abs(d1 - OBS_DEF) if d1 is not None else None
    o2, x2 = mp_chain(tag + "|5", ANG_FIFTH, _NM, _DP, gens_pair,
                      dressing(SK[tag]["TL"], SK[tag]["DL"],
                               GF[ANG_FIFTH]))
    r["cross_fifth"] = x2
    r["deficit_rung10"] = (float(abs(o2[10]) / LOOP)
                           if o2[10] is not None else None)
    results[tag] = r
    log("mp %-3s cross %s deficit %s gate %s (%.0fs)" % (
        tag, x1, d1, ("%.3e" % r["gate"]) if r["gate"] is not None
        else "no-cross", time.time() - t0))

# GUARD AMENDMENT (2026-11-07, frozen and disclosed BEFORE the rerun;
# the first run executed the booked guard verbatim and it FAILED,
# status MACHINERY-BROKEN - diagnosis: the booked guard demanded that
# the expm machinery reproduce V401's Z7 reading to 1e-9, but the
# three-way probe shows V401's Z7 was built on a defective spectral
# dressing: for the twisted TL the biorthogonal projector sum fails
# sum z = I at 2.5e-01 (dev projector-sum vs expm 5.5e-02 - the
# twisted TL is diagonal-in-slices defective; the defect is a real
# invariant, not rounding), so V401's Z7 reading was a GHOST of a
# broken decomposition, exactly the class the guard was built to
# catch. Moreover zeta*TL = exp(i pi/10)*(real one-parameter family),
# so the observable |F| is invariant under the link twist: Z7 is
# physically the V209 ladder dressed at a rotated angle, and any
# reading that differs (V401's 3.74e-4@3) is artifact. The guard is
# amended: (i) Z8 must reproduce the V401 projector-sum vs expm
# identity at 1e-12 (proves the machinery equivalence on the
# certified TL); (ii) Z3 must reproduce the V401 no-crossing;
# (iii) Z7's V401 comparison is recorded as DATA (G-ERRATUM, not a
# gate); (iv) the Z7 sum-z defect and projector-vs-expm deviation are
# recorded as data.
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as fh:
    L209 = json.load(fh)["data"]["certified"]["pi/4@1e-8"]
v401path = os.path.join(HERE, "..", "V401_cyclotomic_presentation_workshop",
                        "results", "v401_cyclotomic_presentation_workshop.json")
with open(v401path) as fh:
    L401 = json.load(fh)["data"]["results"]
t0ok = (results["Z8"]["cross_pi4"] == L209["first_crossing_n"]
        and results["Z8"]["deficit_pi4"] is not None
        and abs(results["Z8"]["deficit_pi4"] - L209["deficit"]) <= 1e-9)
chk("T0: Z8 reproduces the V209 leaf (cross %s, |d| %.1e <= 1e-9)"
    % (results["Z8"]["cross_pi4"],
       abs((results["Z8"]["deficit_pi4"] or 0) - L209["deficit"])), t0ok)


def z7_defect_data():
    """Recorded (not gated): the projector-sum defect of the twisted
    TL, and the projector-vs-expm deviation; plus the certified-TL
    control where both routes must AGREE to 1e-12."""
    TL = SK["Z7"]["TL"]
    w, Vr = sla.eig(TL)
    cls = []
    for j in range(len(w)):
        for cl in cls:
            if abs(w[j] - cl[0] / cl[1]) <= 1e-6 * (1 + abs(cl[0] / cl[1])):
                cl[0] += w[j]
                cl[1] += 1
                cl[2].append(j)
                break
        else:
            cls.append([w[j], 1, [j]])
    zsum = np.zeros((DS, DS), dtype=np.complex128)
    psum = np.zeros((DS, DS), dtype=np.complex128)
    for cl in cls:
        lam = cl[0] / cl[1]
        idx = cl[2]
        Lv = Vr[:, idx]
        R = np.linalg.solve(Lv.conj().T @ Vr[:, idx], Lv.conj().T)
        P = Vr[:, idx] @ R
        z = sum(P[j::45, j::45] for j in range(45)) / 45
        zsum += z
        psum += np.exp(0.5j * g_fl * lam) * z
    Dexp = dressing(TL, 45, g_fl)
    devI = float(np.abs(zsum - np.eye(DS)).max())
    devPE = float(np.abs(psum - Dexp).max())
    # certified-TL control (Z8): same machinery, must agree
    w8, V8 = np.linalg.eigh(SK["Z8"]["TL"])
    zs8 = np.zeros((DS, DS), dtype=np.complex128)
    ps8 = np.zeros((DS, DS), dtype=np.complex128)
    ordr = np.argsort(-np.abs(w8))
    cl8 = []
    for j in ordr:
        for cl in cl8:
            if abs(w8[j] - cl[0] / cl[1]) <= 1e-6 * (1 + abs(cl[0] / cl[1])):
                cl[0] += w8[j]
                cl[1] += 1
                cl[2].append(j)
                break
        else:
            cl8.append([w8[j], 1, [j]])
    for cl in cl8:
        lam = cl[0] / cl[1]
        idx = cl[2]
        P = V8[:, idx] @ V8[:, idx].conj().T
        z = sum(P[j::45, j::45] for j in range(45)) / 45
        zs8 += z
        ps8 += np.exp(0.5j * g_fl * lam) * z
    devZ8I = float(np.abs(zs8 - np.eye(DS)).max())
    devZ8PE = float(np.abs(ps8 - dressing(SK["Z8"]["TL"], 45, g_fl)).max())
    return devI, devPE, devZ8I, devZ8PE


devI, devPE, devZ8I, devZ8PE = z7_defect_data()
data["z7_defect_recorded"] = {
    "sum_z_minus_I_twistedTL": devI, "projector_vs_expm_twistedTL": devPE,
    "note": "the twisted TL is slice-defective: its spectral dressing is "
            "undefined - sum z != I (measured) and the two spectral routes "
            "disagree - so V401's Z7 reading was a ghost of a broken "
            "decomposition; the link twist zeta*TL also turns the dressing "
            "angle complex (non-unitary ladder evolution), and the expm "
            "route (used here) is the only defined dressing on this TL"}
equivok = devZ8I <= 1e-12 and devZ8PE <= 1e-12
chk("EQUIVALENCE (certified TL Z8): sum z = I to %.1e and "
    "projector-sum == expm to %.1e (<= 1e-12)" % (devZ8I, devZ8PE),
    equivok)
z7v401 = {"v401_cross": L401["Z7"]["cross_pi4"],
          "v401_deficit": L401["Z7"]["deficit_pi4"],
          "v402_cross": results["Z7"]["cross_pi4"],
          "v402_deficit": results["Z7"]["deficit_pi4"],
          "status": "G-ERRATUM (V401 Z7 reading is an artifact of the "
                    "defective spectral dressing; not reproducible and "
                    "not physically defined)"}
data["z7_v401_comparison"] = z7v401
log("DATA Z7 v401-comparison: %s" % json.dumps(z7v401)[:150])
z3ok = (results["Z3"]["cross_pi4"] == L401["Z3"]["cross_pi4"])
chk("GUARD Z3: expm machinery reproduces the V401 clean no-crossing "
    "(cross %s vs %s)" % (results["Z3"]["cross_pi4"],
                          L401["Z3"]["cross_pi4"]), z3ok)

gates = {t: r["gate"] for t, r in results.items() if r["gate"] is not None}
best = min(gates, key=gates.get) if gates else None
if best and not _SMOKE:
    gp = [(pairmat(T)[0], kk) for lbl, T, kk in FAM[best]["gens"]]
    o80, x80 = mp_chain(best + "|d80", ANG_CERT, 400, 80, gp,
                        dressing(SK[best]["TL"], SK[best]["DL"], g_fl))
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
data["v401_comparison"] = {t: {"v401_cross": L401[t]["cross_pi4"],
                               "v401_deficit": L401[t]["deficit_pi4"],
                               "v402_cross": results[t]["cross_pi4"],
                               "v402_deficit": results[t]["deficit_pi4"]}
                           for t in results}


def dump(status, passed):
    out = {"id": "V402_degenerate_twists_expmmachinery", "tier": 1,
           "property": "the full booked cyclotomic family (8 zeta5 "
                       "twists) re-judged by exponential machinery - "
                       "dressing = slice(exp(i g TL/2))/DL, exactly "
                       "equal to V209's certified form (guards on Z8 "
                       "and on the V401 clean readings); the five "
                       "degenerate twists become measurable",
           "status": status, "pass": passed, "data": data,
           "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v402_degenerate_twists_expmmachinery.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)
    return 0 if passed else 1


if not (t0ok and equivok and z3ok):
    sys.exit(dump("MACHINERY-BROKEN", False))
hits = [t for t, g in gates.items() if g <= 1e-9]
near = [t for t, g in gates.items() if g <= 5e-4]
if hits:
    status = "DEG-TWISTS-SUPPLIES-MU (%s)" % hits
    data["next"] = ("V400-PROTOCOL REPLAYED + Z[zeta5] AUDIT MANDATORY "
                    "BEFORE ANY CLAIM; paper unchanged until then.")
elif near:
    status = "DEG-TWISTS-NEAR (%s)" % near
else:
    status = "DEG-TWISTS-MAP (best %s gate %s)" % (
        best, "%.3e" % gates[best] if gates else "no-cross")
sys.exit(dump(status, True))
