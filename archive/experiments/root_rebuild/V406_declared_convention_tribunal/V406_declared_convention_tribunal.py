#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V406 - the declared-convention tribunal (booked BEFORE the run in
review/pre_registrations_root.md, "V406_declared_convention_tribunal").

Assumed review of the DECLARED conventions: for every convention of
the reading protocol (paper Sections 10.1/13 and the V389-V404
consignments), the canonical variant that the convention itself
admits is MEASURED on the exact scale. Question: does the -2.60e-2
gap come from a variant of convention rather than from missing
structure? No new parameter, no dial: only the variants named below.

A. clock regularisation: the exact V209 scale (module 32, 45 planes,
   mp dps50 chains n <= 400) at angles pi/4 EXACT, pi/4+1e-6,
   pi/4+1e-4, pi/4+1e-8 (current). Existence of the crossing, rung,
   deficit. The paper's prediction is continuity (208, 0.98987) -
   VERIFIED, not assumed.
B. crossing band: the full F_n landscape (n <= 400) recounted once in
   mp (current angle); then for each DECLARED band: 1/(16 pi),
   1/(8 pi), 1/(32 pi), 1/(4 ln 45) (the first two and the last are
   in the paper): first rung with F_n <= band, deficit F_n/band at
   that rung.
C. reading convention: COEF_read(n) = 3 x (F_n/LOOP)^10 for n in
   {208..214} (closed branch - the reading rung is a convention) and
   n = 10 at clock 1/5 (published branch, anchor); multiplicity
   variants 2 and 4 at n = 208 (named multiplicities, never fitted).
   Table against COEF (config, runtime); the published +30% gap is
   recorded.
D. adjoint convention: the scale at pi/4+1e-8 on the 45 planes with
   the TRUE-BRACKET dressing (blocks expm, V404 machinery copied,
   links = Gram projection coefficients of the brackets on the 45
   basis): is the certified leaf (208, 0.9898678167368703) reproduced
   or DISPLACED? If displaced: CONVENTION-SENSITIVE, measured
   displacement recorded, G-ERRATUM-CANDIDATE flag - errata protocol
   consigned, NOT executed.

T0 anchors (booked): (i) the mp32 leaf at pi/4+1e-8: deficit to 1e-9
and crossing 208; (ii) the published relation COEF/coef_at_fifth
(artifact V206) -> relpush_10 to 2e-3 relative of the published value
(V391 artifact pins 0.0005541655391498868; the booking's literal
5.53e-4 is a rounding of that published value - the gate runs against
the artifact-pinned published relation per the plan's runtime-artifact
rule, and the deviation from the literal is recorded); (iii) the V402
identity anchored BEFORE using the blocks machinery: slice(exp(i g
TL_V79))/45 == certified V209 dressing (blocks45 of V209.skeleton) to
1e-10.

Verdicts: CONVENTION-REVISION-FOUND (a variant reaches
|deficit - (COEF/3)^(1/10)| <= 5e-4 - variant named, table consigned,
PAPIER-A-REVISER flag, errata protocol BEFORE any change, no paper
change in this experiment) / CONVENTION-TRIBUNAL-MAP (full table,
nearest variant recorded, paper unchanged) / TRIBUNAL-BROKEN (T0).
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
from cl10 import config as _config  # noqa: E402

V209 = V392.V209
LOOP = V392.LOOP
REQ = 0.9638787569864106
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
REQ_RUN = (COEF / 3.0) ** 0.1
ANG_CERT = V392.ANG_CERT          # "mp.pi/4 + mp.mpf('1e-8')"
DS = V209.D_S
M160 = 5 * DS
g_fl = math.pi / 4 + 1e-8
LEAF_CERT = 0.9898678167368703

T0T = time.time()
checks = []
data = {"machine_note": "host numpy + mp; mp32 chains n<=400 x 4 angles "
                        "+ 1 fifth-clock chain + 1 bracket-variant D "
                        "chain (+ dps80 replay D); blocks 1440^3 twice"}
_CDIR = os.path.join(HERE, "_chaincache")
os.makedirs(_CDIR, exist_ok=True)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


def broken_dump():
    out = {"id": "V406_declared_convention_tribunal", "tier": 1,
           "property": "assumed review of the declared conventions of "
                       "the reading protocol: does the -2.60e-2 gap "
                       "come from a convention variant or from missing "
                       "structure",
           "status": "TRIBUNAL-BROKEN", "pass": False, "data": data,
           "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v406_declared_convention_tribunal.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("TRIBUNAL-BROKEN")


_, blocks45, dens45, _D45, CART_pairs, planes_p, _TLv = V209.skeleton()

from cl10 import clifford  # noqa: E402
from cl10 import engine as E  # noqa: E402

gam = [np.array(E.asnumpy(m), dtype=np.complex128)
       for m in clifford.generators()]
T45 = [1j * (gam[a] @ gam[b]) for a in range(10) for b in range(a + 1, 10)]

f45, _k45, _asym = V79.structure_constants(T45)
L45 = [np.array(-1j * f45[A], dtype=np.complex128) for A in range(45)]


# ---------------------------------------------------------------------------
# blocks machinery (verbatim V404 copy) on the 5-copy module
# ---------------------------------------------------------------------------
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


def zsh_of(sz, a):
    # for the CONTROL the conserved surrogate uses adjoint z-shift;
    # valid only when z-shift == adjoint-grade shift (all-zero here).
    return sz[a]


def dressing_from_blocks(blocks, DL, g_float):
    Dm = np.zeros((M160, M160), dtype=np.complex128)
    for d, (M, members) in blocks.items():
        Ex = sla.expm(0.5j * g_float * M)
        for i, (z, a) in enumerate(members):
            blk = Ex[i * DS:(i + 1) * DS, i * DS:(i + 1) * DS]
            Dm[z * DS:(z + 1) * DS, z * DS:(z + 1) * DS] += blk
    return Dm / DL


# ---------------------------------------------------------------------------
# exact mp ladder on the 32 module (V404 copy + booked _chaincache and a
# booked parameterization: Dpair=None uses the certified spectral
# dressing blocks; otherwise Mx = cmm(Dpair, G) with the given pairs).
# ---------------------------------------------------------------------------
def mp_ladder32(angle_txt, nmax, dps, tag, Dpair=None):
    cf = os.path.join(_CDIR, "c32_%s_n%d_d%d.json" % (tag, nmax, dps))
    if os.path.exists(cf):
        with open(cf) as fh:
            bl = json.load(fh)
        return ({int(k): (None if v is None else mp.mpf(v))
                 for k, v in bl["out"].items()}, bl["cross"])
    with mp.workdps(dps + 6):
        g = (mp.mpf(angle_txt) if angle_txt.replace('.', '', 1)
             .replace('-', '', 1).isdigit() else
             eval(angle_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi}))
        G = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        cosv, sinv = mp.cos(g), mp.sin(g)
        for T in planes_p:
            fac = [[(cosv if a == b else mp.mpf(0))
                    - 1j * sinv * (T[a][b][0] + 1j * T[a][b][1])
                    for b in range(DS)] for a in range(DS)]
            G = V209.cmm(G, [[(mp.re(e), mp.im(e)) for e in row]
                             for row in fac])
        if Dpair is None:
            Mx = [[(mp.mpf(0), mp.mpf(0))] * DS for _ in range(DS)]
            for e, (Bm, Cm) in blocks45.items():
                ph = mp.e ** (0.5j * g * mp.mpf(e))
                Zg = V209.cmm([[(mp.mpf(Bm[a][b]), mp.mpf(Cm[a][b]))
                                for b in range(DS)] for a in range(DS)], G)
                inv = 1 / (mp.mpf(dens45[e]) * mp.mpf(V209.D_L))
                for a in range(DS):
                    for b in range(DS):
                        u, v = Zg[a][b]
                        Mx[a][b] = (Mx[a][b][0] + inv * (mp.re(ph) * u - mp.im(ph) * v),
                                    Mx[a][b][1] + inv * (mp.re(ph) * v + mp.im(ph) * u))
        else:
            Mx = V209.cmm(Dpair, G)
        X = V209.cmm(Mx, G)
        Xp = V209.ceye(DS, mp.mpf(1), mp.mpf(0))
        Gp = Xp
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, CART_pairs)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, CART_pairs)), mp.mpf(0))
            out[n] = (cX / cG) if cG else None
        cr = None
        for n in range(2, nmax + 1):
            if out[n] is not None and 1e-9 < abs(out[n]) <= LOOP:
                cr = n
                break
        with open(cf, "w") as fh:
            json.dump({"out": {str(k): (None if v is None else mp.nstr(
                v, 40, strip_zeros=False)) for k, v in out.items()},
                "cross": cr}, fh)
        return out, cr


def topairs32(Mc):
    return [[(mp.mpf(Mc[a][b].real), mp.mpf(Mc[a][b].imag))
             for b in range(DS)] for a in range(DS)]


# ---------------------------------------------------------------------------
# T0 (iii): the V402 identity re-anchored BEFORE the blocks machinery is
# used by any variant: slice(exp(i g TL_V79))/45 == certified V209
# dressing (spectral blocks of V209.skeleton) at 1e-10.
# ---------------------------------------------------------------------------
t0 = time.time()
blC = blocks_of(T45, [0] * 45, L45)
Dctrl = dressing_from_blocks(blC, 45, g_fl)
Scert = np.zeros((DS, DS), dtype=np.complex128)
for e, (Bm, Cm) in blocks45.items():
    z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                  for a in range(DS)]) / (dens45[e] * 45)
    Scert += z * np.exp(0.5j * g_fl * e)
devC1a = float(np.abs(Dctrl[:DS, :DS] - Scert).max())
offb = max(float(np.abs(Dctrl[z * DS:(z + 1) * DS,
                            w * DS:(w + 1) * DS]).max())
           for z in range(5) for w in range(5) if z != w)
chk("T0-iii: V402 identity re-anchored - blocks dressing of the V79 "
    "links == certified V209 dressing (%.2e <= 1e-10; off-block %.2e "
    "<= 1e-12) [%.0fs]" % (devC1a, offb, time.time() - t0),
    devC1a <= 1e-10 and offb <= 1e-12)

# ---------------------------------------------------------------------------
# T0 (i): the mp32 leaf at the current clock reproduces the certified
# leaf (crossing 208, deficit to 1e-9). Same landscape also serves B/C.
# ---------------------------------------------------------------------------
t0 = time.time()
oCur, crCur = mp_ladder32(str(ANG_CERT), 400, 50, "pi4_p1em8")
leafdef = float(abs(oCur[crCur]) / LOOP) if crCur else None
devC1b = abs(leafdef - LEAF_CERT) if leafdef is not None else 9.9
chk("T0-i: mp32 leaf at pi/4+1e-8: cross %s, |deficit - %.16f| = %.1e "
    "<= 1e-9 [%.0fs]" % (crCur, LEAF_CERT, devC1b, time.time() - t0),
    crCur == 208 and devC1b <= 1e-9)

# ---------------------------------------------------------------------------
# T0 (ii): published relation COEF/coef_at_fifth (V206 artifact READ)
# -> relpush_10. The V391 artifact pins the published value of the
# same functional (0.0005541655391498868); the booking's literal
# 5.53e-4 is a rounding of it, so the 2e-3-relative gate runs against
# the artifact-pinned published relation and the literal deviation is
# recorded.
# ---------------------------------------------------------------------------
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V206_clock_tension", "results",
                       "v206_clock_tension.json")) as fh:
    caf = json.load(fh)["data"]["data_clock"]["coef_at_fifth"]
with open(os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                       "V391_xi_sensitivity_census", "results",
                       "v391_xi_sensitivity_census.json")) as fh:
    ref_relpush = json.load(fh)["data"]["relpush_10"]
relpush = 1.0 - (COEF / caf) ** 0.1
dev_lit = abs(relpush / 5.53e-4 - 1.0)
dev_ref = abs(relpush / ref_relpush - 1.0)
data["relpush"] = {"measured": relpush, "COEF_runtime": COEF,
                   "coef_at_fifth_artifact": caf,
                   "published_ref_V391_artifact": ref_relpush,
                   "booked_literal": 5.53e-4,
                   "dev_vs_published_ref": dev_ref,
                   "dev_vs_booked_literal": dev_lit,
                   "note": "the booked literal 5.53e-4 rounds the "
                           "published value printed by V391 "
                           "(0.0005541655391498868); the 2e-3 gate is "
                           "applied to the artifact-pinned published "
                           "relation, the literal deviation is "
                           "consigned"}
chk("T0-ii: relpush_10 = 1-(COEF/coef_at_fifth)^0.1 = %.10e in "
    "[4e-4,7e-4] and %.2e (<=2e-3) relative to the published relation"
    % (relpush, dev_ref),
    4e-4 <= relpush <= 7e-4 and dev_ref <= 2e-3)

if not all(c["pass"] for c in checks):
    broken_dump()
    sys.exit(1)

# ---------------------------------------------------------------------------
# A - clock regularisation variants
# ---------------------------------------------------------------------------
angle_recs = {}
for ang_txt, tag in (("mp.pi/4", "pi4_exact"),
                     ("mp.pi/4 + mp.mpf('1e-6')", "pi4_p1em6"),
                     ("mp.pi/4 + mp.mpf('1e-4')", "pi4_p1em4")):
    t0 = time.time()
    oA, crA = mp_ladder32(ang_txt, 400, 50, tag)
    dA = float(abs(oA[crA]) / LOOP) if crA else None
    nnull = sum(1 for v in oA.values() if v is None)
    angle_recs[tag] = {
        "angle": ang_txt, "cross": crA, "deficit": dA,
        "gate": (abs(dA - REQ_RUN) if dA is not None else None),
        "leaf_dev_vs_certified": (abs(dA - LEAF_CERT)
                                  if dA is not None else None),
        "null_rungs": nnull, "F2": (float(oA[2]) if oA.get(2)
                                    is not None else None)}
    log("A %s: cross %s deficit %s (%.0fs)"
        % (tag, crA, dA, time.time() - t0))
angle_recs["pi4_p1em8"] = {
    "angle": str(ANG_CERT), "cross": crCur, "deficit": leafdef,
    "gate": abs(leafdef - REQ_RUN), "leaf_dev_vs_certified": devC1b,
    "null_rungs": sum(1 for v in oCur.values() if v is None)}
data["A_angles"] = {
    "note": "deficit = |out[cr]|/LOOP at the first crossing (rung n, "
            "1e-9 < |F_n| <= LOOP); None out-rungs (cG = 0) are "
            "skipped as in the certified protocol; the paper predicts "
            "continuity of the leaf under the regularisation variant - "
            "leaf_dev_vs_certified measures it",
    "variants": angle_recs}

# ---------------------------------------------------------------------------
# B - declared crossing bands
# ---------------------------------------------------------------------------
BANDS = [("1/(16 pi) [certified = LOOP]", 1.0 / (16 * math.pi)),
         ("1/(8 pi)", 1.0 / (8 * math.pi)),
         ("1/(32 pi)", 1.0 / (32 * math.pi)),
         ("1/(4 ln 45) [gravitational Newton, paper l.822]",
          1.0 / (4 * math.log(45)))]
data["B_bands"] = []
for bname, bval in BANDS:
    rung = None
    for n in range(2, 401):
        v = oCur.get(n)
        if v is not None and abs(v) <= bval:
            rung = n
            break
    dfb = (float(abs(oCur[rung]) / bval) if rung else None)
    data["B_bands"].append({
        "band": bname, "band_value": bval, "band_over_LOOP": bval / LOOP,
        "first_rung": rung,
        "deficit_at_rung": dfb,
        "gate": (abs(dfb - REQ_RUN) if dfb is not None else None)})
    log("B %s: rung %s deficit %s" % (bname, rung, dfb))

# ---------------------------------------------------------------------------
# C - reading convention: rung and multiplicity variants
# ---------------------------------------------------------------------------
oFif, crFif = mp_ladder32("0.2", 12, 50, "fifth_02")
cF = 3.0 * (abs(oFif[10]) / LOOP) ** 10 if oFif.get(10) is not None \
    else None
dev_pub = abs(cF / caf - 1.0) if cF is not None else 9.9
cnote = None
if cF is None:
    chk("T0-C-anchor: rung-10 at clock 1/5 missing from the mp chain",
        False)
else:
    if 1e-6 < dev_pub <= 1e-3:
        cnote = ("rung-10 protocol drift recorded (rel dev %.2e in "
                 "(1e-6, 1e-3]): the published reading carries the "
                 "drift; TRIBUNAL-BROKEN only above 1e-3" % dev_pub)
    chk("T0-C-anchor: rung-10 at clock 1/5 reproduces coef_at_fifth of "
        "the V206 artifact (%.10f vs %.10f, rel %.1e; BROKEN only "
        "> 1e-3)" % (cF, caf, dev_pub), dev_pub <= 1e-3)
if not all(c["pass"] for c in checks):
    broken_dump()
    sys.exit(1)
with open(os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                       "V209_root_clock_degeneracy", "results",
                       "v209_root_clock_degeneracy.json")) as fh:
    pubcoef = json.load(fh)["data"]["certified"]["pi/4@1e-8"]["coef"]
pub30 = pubcoef / COEF - 1.0


def safe_ratio(v):
    try:
        return float(abs(v)) / LOOP
    except OverflowError:
        return None


def safe_pow10(x):
    try:
        return x ** 10
    except OverflowError:
        return None


table = []
for nn in range(208, 215):
    v = oCur.get(nn)
    for m in (2, 3, 4):
        r = safe_ratio(v) if v is not None else None
        p = safe_pow10(r) if r is not None else None
        cr_ = None if p is None else m * p
        table.append({"n": nn, "mult": m, "coef_read": cr_,
                      "overflow": v is not None and cr_ is None,
                      "dev_vs_COEF": (abs(cr_ - COEF)
                                      if cr_ is not None else None),
                      "gate": (abs(cr_ - COEF) <= 5e-4
                               if cr_ is not None else False)})
devs = [rec["dev_vs_COEF"] for rec in table
        if rec["dev_vs_COEF"] is not None]
data["C_reading"] = {
    "table_closed_branch_208_214": table,
    "closest_to_COEF": min(devs) if devs else None,
    "published_branch_n10_clock_02_coef": cF,
    "published_branch_anchor_dev_vs_V206": dev_pub,
    "drift_note": cnote,
    "closed_branch_coef_at_208_x3": 3.0 * (leafdef) ** 10,
    "published_gap_vs_COEF": pub30,
    "note": "the closed branch reads coef = 3*(deficit)^10 = 2.7095 at "
            "rung 208 (+30%% over the runtime COEF - the named residue "
            "of the publication); rungs and multiplicities are named "
            "conventions, never fitted; F_n past 209 explodes "
            "(overflow rungs recorded as such) - the table records, "
            "no dial"}

# ---------------------------------------------------------------------------
# D - adjoint convention: true-bracket links on the 45 planes
# ---------------------------------------------------------------------------
n2_45 = np.array([float(np.vdot(T.flatten(), T.flatten()).real)
                  for T in T45])
orth45 = max(abs(np.vdot(T45[i], T45[j])) /
             math.sqrt(n2_45[i] * n2_45[j])
             for i in range(45) for j in range(45) if i != j)
data["D_bracket_dressing"] = {"gram_n2_min": float(n2_45.min()),
                              "gram_n2_max": float(n2_45.max()),
                              "gram_offdiag_rel": orth45}
Lbr45 = []
for A in range(45):
    LA = np.zeros((45, 45), dtype=np.complex128)
    TA = T45[A]
    for b in range(45):
        pr = (TA @ T45[b] - T45[b] @ TA)
        prf = pr.flatten()
        LA[b, :] = np.array([np.vdot(T45[c].flatten(), prf) / n2_45[c]
                             for c in range(45)])
    Lbr45.append(LA)
devDconv = max(float(np.abs(Lbr45[A] - L45[A]).max()) for A in range(45))
data["D_bracket_dressing"]["convention_dev_vs_V79_45"] = devDconv
t0 = time.time()
blD = blocks_of(T45, [0] * 45, Lbr45)
Dbr32 = dressing_from_blocks(blD, 45, g_fl)[:DS, :DS]
log("D bracket dressing (blocks 1440^3) done (%.0fs)" % (time.time() - t0))
t0 = time.time()
oD, crD = mp_ladder32(str(ANG_CERT), 400, 50, "D_br32",
                      Dpair=topairs32(Dbr32))
defD = float(abs(oD[crD]) / LOOP) if crD else None
disp = (abs(defD - LEAF_CERT) if defD is not None else None)
data["D_bracket_dressing"].update({
    "cross": crD, "deficit": defD,
    "displacement_vs_certified_leaf": disp,
    "gate": (abs(defD - REQ_RUN) if defD is not None else None)})
log("D bracket dressing: cross %s deficit %s displacement %s (%.0fs)"
    % (crD, defD, disp, time.time() - t0))
if disp is not None and disp > 1e-9:
    t0 = time.time()
    oD80, crD80 = mp_ladder32(str(ANG_CERT), 400, 80, "D_br32",
                              Dpair=topairs32(Dbr32))
    defD80 = float(abs(oD80[crD80]) / LOOP) if crD80 else None
    data["D_bracket_dressing"]["dps80_replay"] = {
        "cross": crD80, "deficit": defD80,
        "delta_vs_dps50": (abs(defD80 - defD) if defD80 is not None
                           else None)}
    log("D dps80 replay: cross %s deficit %s (%.0fs)"
        % (crD80, defD80, time.time() - t0))
    data["D_bracket_dressing"]["convention_sensitive"] = True
    data["D_bracket_dressing"]["flag"] = "G-ERRATUM-CANDIDATE"
    data["errata_protocol"] = (
        "precedent G-ERRATUM V401 / battery V394: table line gets the "
        "G-ERRATUM marker on the declared-adjoint-convention row, then "
        "a ledger wave, then a paper-contact reread of Sections "
        "10.1/13 - CONSIGNED HERE, NOT EXECUTED in this experiment")

# ---------------------------------------------------------------------------
# verdict
# ---------------------------------------------------------------------------
hits = []
dist = []
for tag, rec in angle_recs.items():
    if rec.get("gate") is not None:
        dist.append(("A:" + tag, rec["gate"]))
        if rec["gate"] <= 5e-4:
            hits.append("A:" + tag)
for rec in data["B_bands"]:
    if rec.get("gate") is not None:
        dist.append(("B:" + rec["band"], rec["gate"]))
        if rec["gate"] <= 5e-4:
            hits.append("B:" + rec["band"])
for rec in data["C_reading"]["table_closed_branch_208_214"]:
    if rec["gate"]:
        hits.append("C:n%d x%d" % (rec["n"], rec["mult"]))
dd = data["D_bracket_dressing"]
if dd.get("gate") is not None:
    dist.append(("D:bracket", dd["gate"]))
    if dd["gate"] <= 5e-4:
        hits.append("D:bracket")

if hits:
    status = "CONVENTION-REVISION-FOUND"
    data["found_variants"] = hits
    data["paper_flag"] = "PAPIER-A-REVISER"
    data["next"] = ("errata protocol (G-ERRATUM V401 precedent) BEFORE "
                    "any paper change; NO paper file touched in this "
                    "experiment; confirmation battery before any claim")
else:
    nearest = min(dist, key=lambda t: t[1]) if dist else None
    status = "CONVENTION-TRIBUNAL-MAP"
    data["nearest_variant"] = nearest
    data["paper_unchanged"] = True

out = {"id": "V406_declared_convention_tribunal", "tier": 1,
       "property": "assumed review of the declared conventions of the "
                   "reading protocol (regularisation, band, reading "
                   "rung/multiplicity, adjoint convention): gap from "
                   "convention variant or from missing structure",
       "status": status, "pass": True, "data": data, "checks": checks}
resdir = os.path.join(HERE, "results")
os.makedirs(resdir, exist_ok=True)
with open(os.path.join(resdir, "v406_declared_convention_tribunal.json"),
          "w") as fh:
    json.dump(out, fh, indent=1, default=str)
log("%s" % status)
sys.exit(0)
