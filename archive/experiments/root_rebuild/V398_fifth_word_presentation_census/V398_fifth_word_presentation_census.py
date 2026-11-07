#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V398 - the fifth-word presentation census: PORTE 1 (V397) taken
to its end (booked BEFORE the run in review/pre_registrations_root.md,
"V398_fifth_word_presentation_census").

The only remaining route to the hierarchy coefficient is a NAMED
presentation (generators + relations) of a word algebra carrying
e^{i/5} inside its constants (V394 theorem). Such candidates are
not enumerable - but every presentation nameable today on the
certified 32-module is enumerated here and judged by the machine
test in one run. 13 booked candidates, frozen BEFORE measurement:
S45 (T0), S55 (T0b), S_mix10/S_mix4/S_mix6 (Cl11-mixed named
subsets; S_mix10 carries an O(1) Lie-closure defect - it is a
WORDS algebra with the projected link), S_Cl6, S_Cl4, S_cart
(named Clifford subalgebras), W1..W5 (canonical stage WORDS on
the S45/S55 skeletons). Each candidate gets its own rebuilt exact
skeleton (projected structure constants V79 protocol, TL, derived
half-integer spectrum, integer Lagrange blocks + the exact
Fractions identity), a float64 proxy of both chains, then the
EXACT mp chain (dps 50, nmax 400) at the two booked clocks
("mp.pi/4 + mp.mpf('1e-8')" then "0.2").

Discipline: candidates are built ONLY from the certified gammas,
W, h_11 = i W and the public clocks; the target COEF/deficit
appears ONLY in the judgment.

Gate: |deficit - 0.9638787569864106| <= 1e-9 at the candidate's
first pi/4 crossing (NEAR 5e-4). Verdicts: WORD-CLASS-SUPPLIES-MU
(battery V399 before ANY claim) / WORD-CLASS-NEAR / WORD-CLASS-MAP
(landscape + mixed-axis extrapolation recorded) /
PRESENTATION-GUARD-FAIL (T0/T0b fail).

RUN-TIME ADDITION (disclosed): V79.adjoint_link_operators is
hard-coded range(45) - V396's Cl11 skeleton had its adjoint link sum
silently truncated to the certified 45 planes (zip over the 45-link
list). T0b therefore reproduces the published V396 leaf through that
NAMED truncated operator (diagnosis guard), while the booked S55
candidate is judged as the FULL 55-link skeleton - the corrected
Cl11 reading, recorded with an erratum line in the data.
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
                                "V396_cl11_presentation_tribunal"))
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


# ---------------------------------------------------------------------------
# the certified building blocks ONLY (construction inputs, booked inventory:
# gammas, W, h_11 = iW, the public clocks; NEVER the target coefficient)
# ---------------------------------------------------------------------------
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
PAIRS = {(a, b): T45[9 * a - (a * (a - 1)) // 2 + (b - a - 1)]
         for a in range(10) for b in range(a + 1, 10)}
CARTAN_PL = [PAIRS[(0, 1)], PAIRS[(2, 3)], PAIRS[(4, 5)],
             PAIRS[(6, 7)], PAIRS[(8, 9)]]
data["construction_inputs"] = [
    "the 10 certified gammas (clifford.generators, via V350 engine view)",
    "W = the Cl(10,0) volume (W^2 = -I, published)",
    "h_11 = i W",
    "public clocks pi/4 (+1e-8 regularization) and 1/5 - JUDGMENT uses "
    "OBS_DEF only; no COEF/target token enters any candidate"]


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


# ---------------------------------------------------------------------------
# rebuilt skeleton per plane set (V396 protocol, DL-generic)
# ---------------------------------------------------------------------------
# generic adjoint links: copy of V79.adjoint_link_operators with (g1)
# range(n) instead of the hard-coded 45 (V79 is the certified-algebra
# module: its function is n=45-specific; the diagnosis is guarded below
# as G-ERRATUM, which reproduces the published V396 leaf through the
# 45-truncated link sum - proving V396's skeleton was TL over the 45
# certified links in the 55-dim adjoint representation).
def adjoint_links(f, n):
    return [np.array(-1j * f[A], dtype=np.complex128) for A in range(n)]


def skeleton_for(name, Ts, link_subset=None):
    f, k, antisym = V79.structure_constants(Ts)
    DL = len(Ts)
    # Lie closure defect (booked for S_mix10: words algebra, projected link)
    defect = 0.0
    for a in range(DL):
        for b in range(a + 1, DL):
            comm = Ts[a] @ Ts[b] - Ts[b] @ Ts[a]
            pr = sum(1j * f[a, b, c] * Ts[c] for c in range(DL))
            defect = max(defect, float(np.abs(comm - pr).max()))
    Ls = adjoint_links(f, DL)
    idx = range(DL) if link_subset is None else link_subset
    TL = np.zeros((DS * DL, DS * DL), dtype=np.complex128)
    for A in idx:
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
            "dens": dens, "defect": defect, "eigs_int": eigs_int,
            "ok": antisym <= 1e-9 and herm <= 1e-9 and half <= 1e-6
                  and bad == 0}


# ---------------------------------------------------------------------------
# float64 proxy chain (32-dim; V204 precedent: the float64 ladder reads
# the pi/4 class to ~1e-3 - used to RANK and record, the gate is mp)
# ---------------------------------------------------------------------------
CART = V209.skeleton()[4]


def cfloat(K):
    """float64 replica of V209.tr_AB + sum of moduli."""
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
    # per-rung rescaling with log tracking: c(.) is a sum of moduli
    # (scale-equivariant, no cancellation), the raw ladder transiently
    # reaches ~1e27 and float64 matrices would overflow.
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


def proxy_read(skel, planes):
    c1, o1 = proxy_chain(skel, planes, math.pi / 4 + 1e-8)
    c2, o2 = proxy_chain(skel, planes, 0.2)
    d1 = abs(o1[c1]) / LOOP if c1 else None
    return {"cross_pi4": c1, "deficit_pi4": d1,
            "gate": (abs(d1 - OBS_DEF) if d1 is not None else None),
            "cross_fifth": c2,
            "deficit_rung10": (abs(o2[10]) / LOOP
                               if o2[10] is not None else None)}


# ---------------------------------------------------------------------------
# exact mp chain: VERBATIM copy of V396.mp_ladder_cl with changes (c1) eigs
# param, (c2) DL param, (c3) window [2,400], (c4) eigs x2-scaled, and
# (c5) the G cache is keyed on the BOOKED CANDIDATE TAG (word variants
# share lengths and skeletons; the product order differs).
# ---------------------------------------------------------------------------
_GC98 = {}


def mp_chain(tag, angle_expr, nmax, dps, planes_pair, skel):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1).isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (tag, txt, dps)                                # (c5)
        if key not in _GC98:
            G0 = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
            for T in planes_pair:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0)) - sinv * t[0])
                       for b, t in enumerate(row)] for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC98[key] = G0
        G = _GC98[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
        for e in skel["eigs2"]:
            e_mp = mp.mpf(e) / 2                             # (c4)
            pc, ps = mp.cos(g / 2 * e_mp), mp.sin(g / 2 * e_mp)
            Bm, Cm = skel["blocks"][e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(DS)] for a in range(DS)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (skel["dens"][e] * skel["DL"])         # (c2)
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
        cross = None                                         # (c3)
        for n in range(2, min(400, nmax) + 1):
            Fn = out.get(n)
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                cross = n
                break
        return out, cross


def closeness(planes, g, kmax=64):
    U = np.eye(DS, dtype=np.complex128)
    I32 = np.eye(DS, dtype=np.complex128)
    for T in planes:
        U = U @ (math.cos(g) * I32 - 1j * math.sin(g) * T)
    ph = np.angle(np.linalg.eigvals(U)) / (2 * math.pi)
    best = min((float(np.abs(np.exp(2j * math.pi * k * ph) - 1).max()), k)
               for k in range(1, kmax + 1))
    return best


# ---------------------------------------------------------------------------
# the booked candidate list (frozen now; the target is nowhere here)
# ---------------------------------------------------------------------------
CANDS = []


def add(tag, skel_name, planes):
    CANDS.append({"tag": tag, "skel": skel_name, "planes": planes})


SK = {}
SK["S45"] = skeleton_for("S45", T45)
SK["S55"] = skeleton_for("S55", T45 + MIX)
SK["S_mix10"] = skeleton_for("S_mix10", MIX)
SK["S_mix4"] = skeleton_for("S_mix4", MIX[6:10])
SK["S_mix6"] = skeleton_for("S_mix6", MIX[0:6])
SK["S_Cl6"] = skeleton_for("S_Cl6", [PAIRS[(a, b)] for a in range(6)
                                     for b in range(a + 1, 6)])
SK["S_Cl4"] = skeleton_for("S_Cl4", [PAIRS[(a, b)] for a in range(4)
                                     for b in range(a + 1, 4)])
SK["S_cart"] = skeleton_for("S_cart", CARTAN_PL)
# diagnostic skeleton (NOT a 14th candidate): the 45-truncated link sum
# in the 55-dim adjoint representation - the operator V396 actually
# computed. The G-ERRATUM guard below reproduces the published V396 leaf
# through it, proving the diagnosis; the booked S55 candidate is judged
# as the FULL 55-link skeleton (its numbers are the corrected Cl11
# reading; an erratum line will record the difference).
SK["S55cl"] = skeleton_for("S55cl", T45 + MIX, link_subset=range(45))

add("S45", "S45", T45)
add("S55", "S55", T45 + MIX)
add("S_mix10", "S_mix10", MIX)
add("S_mix4", "S_mix4", MIX[6:10])
add("S_mix6", "S_mix6", MIX[0:6])
add("S_Cl6", "S_Cl6", [PAIRS[(a, b)] for a in range(6)
                       for b in range(a + 1, 6)])
add("S_Cl4", "S_Cl4", [PAIRS[(a, b)] for a in range(4)
                       for b in range(a + 1, 4)])
add("S_cart", "S_cart", CARTAN_PL)
add("W1", "S45", list(reversed(T45)))
add("W2", "S45", [T for (a, b), T in PAIRS.items() if a % 2 == 0]
    + [T for (a, b), T in PAIRS.items() if a % 2 == 1])
add("W3", "S45", T45 + T45)
add("W4", "S55", list(reversed(T45 + MIX)))
add("W5", "S55",
    [PAIRS[p] for p in sorted(((a, b) for a in range(10)
                               for b in range(a + 1, 10)),
                              key=lambda ab: (ab[0] // 2, ab[1] // 2,
                                             ab[0], ab[1]))] + MIX)

# proxies + closure landscape (host, seconds)
prox = {}
for c in CANDS:
    skel = SK[c["skel"]]
    prox[c["tag"]] = proxy_read(skel, c["planes"])
    cl_pi4 = closeness(c["planes"], math.pi / 4)
    cl_02 = closeness(c["planes"], 0.2)
    closed = {}
    for q in range(1, 25):
        for p in range(1, 2 * q):
            if math.gcd(p, q) != 1:
                continue
            dev, k = closeness(c["planes"], math.pi * p / q)
            if dev <= 1e-12:
                closed["pi*%d/%d" % (p, q)] = k
    prox[c["tag"]]["closure"] = {"n_closed": len(closed),
                                 "closed": closed,
                                 "min_dev_pi4": cl_pi4[0],
                                 "min_dev_fifth": cl_02[0]}
    log("proxy %-8s gate %s  closed %d/560" % (
        c["tag"],
        ("%.3e" % prox[c["tag"]]["gate"])
        if prox[c["tag"]]["gate"] is not None else "no-cross",
        len(closed)))
data["proxy"] = {t: {k: v for k, v in d.items() if k != "closure"}
                 for t, d in prox.items()}
data["closure"] = {t: d["closure"]["closed"] for t, d in prox.items()}

# ---------------------------------------------------------------------------
# the exact mp phase: all 13 candidates, two clocks, nmax 400
# ---------------------------------------------------------------------------
results = {}
for c in CANDS:
    tag, skel = c["tag"], SK[c["skel"]]
    planes_pair, dev = [], 0.0
    for T in c["planes"]:
        pm, d = pairmat(T)
        dev = max(dev, d)
        planes_pair.append(pm)
    r = {"exact_pair_dev": dev}
    t0 = time.time()
    o1, x1 = mp_chain(tag, ANG_CERT, 400, 50, planes_pair, skel)
    r["cross_pi4"] = x1
    d1 = float(abs(o1[x1]) / LOOP) if x1 is not None else None
    r["deficit_pi4"] = d1
    r["gate"] = abs(d1 - OBS_DEF) if d1 is not None else None
    o2, x2 = mp_chain(tag + "|5", ANG_FIFTH, 400, 50, planes_pair, skel)
    r["cross_fifth"] = x2
    d10 = float(abs(o2[10]) / LOOP) if o2[10] is not None else None
    r["deficit_rung10"] = d10
    results[tag] = r
    log("mp %-8s cross %s deficit %s gate %s (%.0fs)" % (
        tag, x1, d1, ("%.3e" % r["gate"]) if r["gate"] is not None
        else "no-cross", time.time() - t0))

# T0 / T0b anchors (leaves read from artifacts, not transcribed)
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as fh:
    L209 = json.load(fh)["data"]["certified"]["pi/4@1e-8"]
with open(os.path.join(HERE, "..", "V396_cl11_presentation_tribunal",
                       "results", "v396_cl11_presentation_tribunal.json")
          ) as fh:
    L55 = json.load(fh)["data"]["ladder_cl11"]["pi4@1e-8"]
t0ok = (results["S45"]["cross_pi4"] == L209["first_crossing_n"]
        and abs(results["S45"]["deficit_pi4"] - L209["deficit"]) <= 1e-9)
# T0b (G-ERRATUM): the published V396 leaf must be reproduced EXACTLY by
# the 45-truncated-link skeleton S55cl - diagnosing V396's skeleton as
# TL over the certified 45 links in the 55-dim adjoint rep.
pp55 = [pairmat(T)[0] for T in T45 + MIX]
oc, xc = mp_chain("S55cl", ANG_CERT, 400, 50, pp55, SK["S55cl"])
dcl = float(abs(oc[xc]) / LOOP) if xc is not None else None
t0bok = (xc == L55["first_crossing"]
         and dcl is not None and abs(dcl - L55["deficit"]) <= 1e-9)
data["erratum"] = {
    "finding": "V79.adjoint_link_operators is hard-coded range(45); "
               "V396's zip(Ts55, Ls45) silently truncated the adjoint "
               "link sum to the 45 certified planes (in the 55-dim "
               "adjoint rep). V396's leaf (cross %s, deficit %s) is "
               "that NAMED variant's value, reproduced here by S55cl "
               "to <=1e-9; the full 55-link Cl11 reading is in "
               "results['S55']." % (L55["first_crossing"],
                                    L55["deficit"]),
    "s55cl_reproduced": {"cross": xc, "deficit": dcl},
    "s55_full": {"cross": results["S55"]["cross_pi4"],
                 "deficit": results["S55"]["deficit_pi4"],
                 "gate": results["S55"]["gate"]}}
chk("T0: S45 reproduces the V209 leaf (cross %s, |d| %.1e <= 1e-9)"
    % (results["S45"]["cross_pi4"],
       abs((results["S45"]["deficit_pi4"] or 0) - L209["deficit"])), t0ok)
chk("T0b G-ERRATUM: S55cl reproduces the V396 leaf (cross %s, |d| %.1e "
    "<= 1e-9)" % (xc, abs((dcl or 0) - L55["deficit"])), t0bok)
agree = all(abs(prox[t]["deficit_pi4"] - results[t]["deficit_pi4"])
            <= 2e-3 for t in results
            if prox[t]["deficit_pi4"] is not None
            and results[t]["deficit_pi4"] is not None)
chk("proxy-vs-exact agreement <= 2e-3 wherever both crossed", agree)

data["results"] = results
gates = {t: r["gate"] for t, r in results.items() if r["gate"] is not None}
best_tag = min(gates, key=gates.get) if gates else None
data["best"] = {"tag": best_tag, "gate": gates.get(best_tag)}
chk("GATE check: best %s gate %s (1e-9 supply gate, 5e-4 NEAR)"
    % (best_tag, "%.3e" % (gates.get(best_tag) or -1)), True)

# mixed-axis structure (booked extrapolation): deficit vs #mixed planes
pts = [(0, results["S45"]["deficit_pi4"]),
       (4, results["S_mix4"]["deficit_pi4"]),
       (6, results["S_mix6"]["deficit_pi4"]),
       (10, results["S55"]["deficit_pi4"])]
pts = [(x, d) for (x, d) in pts if d is not None]
if len(pts) >= 2:
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    slope = (sum((x - mx) * (y - my) for x, y in pts)
             / sum((x - mx) ** 2 for x in xs))
    need = ((results["S45"]["deficit_pi4"] or 0) - OBS_DEF) / slope
    data["mixed_axis"] = {"points": pts, "slope_per_mixed_plane": slope,
                          "mixed_planes_needed_for_target": need,
                          "max_mixed_planes_on_this_module": 10}

data["landscape_sorted"] = sorted(
    [{"tag": t, "deficit": r["deficit_pi4"], "gate": r["gate"],
      "cross": r["cross_pi4"], "rung10": r["deficit_rung10"]}
     for t, r in results.items() if r["deficit_pi4"] is not None],
    key=lambda d: d["gate"])


def dump(status, passed):
    out = {"id": "V398_fifth_word_presentation_census", "tier": 1,
           "property": "PORTE 1 to its end: every presentation nameable "
                       "today on the certified 32-module (13 booked: "
                       "Clifford subalgebras, named Cl11-mixed subsets, "
                       "canonical stage words), each with its own rebuilt "
                       "exact skeleton and its exact two-clock ladder; the "
                       "1e-9 supply gate judged; the target never enters a "
                       "construction",
           "status": status, "pass": passed, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v398_fifth_word_presentation_census.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)
    return 0 if passed else 1


if not (t0ok and t0bok):
    sys.exit(dump("PRESENTATION-GUARD-FAIL", False))
hits = [t for t, g in gates.items() if g <= 1e-9]
near = [t for t, g in gates.items() if g <= 5e-4]
if hits:
    status = "WORD-CLASS-SUPPLIES-MU (%s)" % hits
    data["next"] = ("V399-CONFIRMATION-BATTERY REQUIRED BEFORE ANY CLAIM: "
                    "[dps 60 re-run; fifth-clock crossing carries the "
                    "target too; rung parity rules reproduced; content "
                    "census of the candidate skeleton (weights under the 5 "
                    "Cartan); cone test of the candidate step at Gamma]")
elif near:
    status = "WORD-CLASS-NEAR (%s)" % near
else:
    status = "WORD-CLASS-MAP (best %s gate %s)" % (
        best_tag, "%.3e" % gates[best_tag] if gates else "no-cross")
sys.exit(dump(status, True))
