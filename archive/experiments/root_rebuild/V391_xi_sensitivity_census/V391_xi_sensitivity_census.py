#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V391 - the xi-sensitivity census (booked BEFORE the run in
review/pre_registrations_root.md, "V391_xi_sensitivity_census").

Which CANONICAL operator of the certified algebra has the required
rung-208/rung-10 sensitivity ratio? V390 certified: the scalar family
has r = 23.0 = 207/9 exactly (48.6% of the requirement); non-scalar
members lift the even-rung cancellation (r explodes). The requirement
is r_req = (1 - mu)/relpush_10 with relpush_10 = 1 -
(COEF/coef_at_fifth)^(1/10), computed from the pinned leaves BEFORE
any measurement (this script prints it first).

Machine: the NAMED canonical class of 69 elements (45 PLANES, 5
CARTAN, 10 gammas H, 3 hop ALS (einsum of V206.P as V384),
step(pi/4), step(1/5), I, 5I, 45I, sum of the 45 planes); the fifth
read solved per member (tree [-0.5,0.5], expansions x2 recorded up
to 64 as V390); relative pi/4 displacement at n = 206/208/210
(rung median, 15% coherence guard, V390 protocol); r(J) =
median_208/relpush_10 measured.
T0: J1 = I reproduces the V355 alpha_elect leaf to 1e-12 AND the V390
median relative displacement -1.2746e-2 to 2e-3 relative.
GATE: |shift(J) - requis_abs| <= 5e-3 (float64 floor of the
cancellation-rung proxy; requis_abs = (mu-1) x V209 leaf).

Verdicts: XI-CENSUS-HIT:<names> / XI-CENSUS-MAP / XI-CENSUS-BROKEN.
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
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V352_oneloop_external_backreaction"))

import numpy as np  # noqa: E402

from cl10.paths import exp  # noqa: E402
import V350_backreaction_fixed_point as V350  # noqa: E402
import V352_oneloop_external_backreaction as V352  # noqa: E402

# V206 imported as a fact (the V384 pattern: spec_from_file_location)
_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)

T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})


def art(name, key):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        j = json.load(fh)
    for part in key.split("."):
        j = j[part]
    return j


LOOP = float(V352.LOOP)
COEF = float(V352.COEF_OBS)
I32 = np.eye(32, dtype=np.complex128)
ZEROJ = np.zeros((32, 32), dtype=np.complex128)
FIFTH = 0.2
PI4 = math.pi / 4.0
MU = float(art("V325_channel_triple_f208", "data.certified.mu_req"))
ALPHA_PUB = float(art("V355_elect_one_dial", "data.alpha_elect"))
COEF_AT_FIFTH = float(art("V206_clock_tension", "data.data_clock.coef_at_fifth"))
with open(exp("V209_root_clock_degeneracy",
              "results", "v209_root_clock_degeneracy.json")) as fh:
    DEF_CERT = float(json.load(fh)["data"]["certified"]["pi/4@1e-8"]["deficit"])
V390_LEAF = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V390_dressed_class_rigidity", "results",
    "v390_dressed_class_rigidity.json")))
MED_LEAF = sorted(V390_LEAF["data"]["rel_shift_J1-identity"]["rungs"])[1]

# the required sensitivity ratio - computed and recorded BEFORE measures
REL_PUSH10 = 1.0 - (COEF / COEF_AT_FIFTH) ** 0.1
R_REQ = (1.0 - MU) / REL_PUSH10
REQUIRED_SHIFT = (MU - 1.0) * DEF_CERT
data["relpush_10"] = REL_PUSH10
data["r_req"] = R_REQ
data["requis_abs_shift"] = REQUIRED_SHIFT
data["deficit_certified_leaf"] = DEF_CERT
data["coef_at_fifth_leaf"] = COEF_AT_FIFTH
log("relpush_10 = %.10e  r_req = %.6f  requis_abs = %.6f"
    % (REL_PUSH10, R_REQ, REQUIRED_SHIFT))


def readJ(g, a, Ju, n=10):
    return 3.0 * (abs(V352.Fn_corr(g, a * Ju)(n)) / LOOP) ** 10


def solve(Ju, tag):
    """Solve readJ(1/5; alpha J) = COEF by bisection; tree [-0.5,0.5],
    expand x2 (recorded) if the bracket holds no sign change (V390)."""
    def C(a):
        return readJ(FIFTH, a, Ju) - COEF
    half, expl = 0.5, 0
    while True:
        xs = np.linspace(-half, half, 101)
        vs = [C(float(x)) for x in xs]
        ints = [i for i in range(100) if vs[i] == 0.0 or
                (vs[i] < 0) != (vs[i + 1] < 0)]
        if ints:
            best = min(ints, key=lambda i: 0.5 * abs(xs[i] + xs[i + 1]))
            lo, hi = float(xs[best]), float(xs[best + 1])
            if vs[best] == 0.0:
                return lo, expl
            break
        half *= 2.0
        expl += 1
        if expl > 6:
            return None, expl
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if C(mid) * C(lo) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), expl


def Xval(Ju, a, n=208):
    """16 pi x dressed F_n at pi/4 (V390 protocol)."""
    return 16.0 * math.pi * abs(V352.Fn_corr(PI4, a * Ju, nmax=n)(n))


def main():
    # ALS: the certified sector hops, verbatim V384 pattern
    ALS = []
    for Pa in V206.P:
        Ar = Pa.reshape(32, V206.D_L, 32, V206.D_L)
        ALS.append(np.einsum("ajbj->ab", Ar) / V206.D_L)

    classJ = []
    for i in range(45):
        classJ.append(("plane-%02d" % i, V350.PLANES[i]))
    for i in range(5):
        classJ.append(("cartan-%d" % i, V350.CARTAN[i]))
    for i in range(10):
        classJ.append(("gamma-%02d" % i, V350.H[i]))
    for i in range(3):
        classJ.append(("hop-ALS%d" % i, ALS[i]))
    classJ.append(("step-pi4", V350.step(PI4)))
    classJ.append(("step-fifth", V350.step(FIFTH)))
    # scalars at the end of the list
    classJ.append(("J1-identity", I32))
    classJ.append(("J2-5I", 5.0 * I32))
    classJ.append(("J3-45I", 45.0 * I32))
    classJ.append(("J4-sum-planes", sum(V350.PLANES)))
    assert len(classJ) == 69, len(classJ)
    data["class_size"] = len(classJ)

    # bare anchors cached (V390 recomputed them; identical values)
    bare = {nr: Xval(ZEROJ, 0.0, nr) for nr in (206, 208, 210)}
    d0 = bare[208]
    data["X208_undressed"] = d0
    data["deficit_undressed_float64"] = d0 / LOOP

    sol = {}
    for tag, Ju in classJ:
        a, expl = solve(Ju, tag)
        sol[tag] = a
        data["alpha_" + tag] = a
        data["bracket_expansions_" + tag] = expl

    # ---- T0 machine guard: identity reproduces the published leaves ----
    a_id = sol["J1-identity"]
    rel_id = []
    if a_id is not None:
        for nr in (206, 208, 210):
            rel_id.append((Xval(I32, a_id, nr) - bare[nr]) / bare[nr])
    rmed_id = sorted(rel_id)[1] if rel_id else None
    spread_id = ((max(rel_id) - min(rel_id)) / abs(rmed_id)
                 if rmed_id else 9.9)
    data["rel_shift_J1-identity"] = {"rungs": rel_id, "spread": spread_id}
    t0_alpha = a_id is not None and abs(a_id - ALPHA_PUB) <= 1e-12
    t0_shift = (rmed_id is not None and
                abs(rmed_id - MED_LEAF) <= 2e-3 * abs(MED_LEAF))
    t0_ok = t0_alpha and t0_shift and spread_id <= 0.15
    chk("T0 identity anchor: alpha_I = %.16f reproduces the V355 leaf "
        "%.16f (|d| = %.1e <= 1e-12) AND the median pi/4 displacement "
        "%.6e reproduces the V390 leaf %.6e (rel dev %.1e <= 2e-3); rung "
        "spread %.1f%% <= 15%%"
        % (a_id or 0.0, ALPHA_PUB, abs((a_id or 0.0) - ALPHA_PUB),
           rmed_id if rmed_id is not None else 0.0, MED_LEAF,
           abs((rmed_id or 0.0) - MED_LEAF) / abs(MED_LEAF),
           100.0 * spread_id), t0_ok)

    # ---- the census: rung-consistent shift and r(J) per member ---------
    landscape = []
    hits = []
    for tag, Ju in classJ:
        ent = {"member": tag, "alpha": sol[tag]}
        if sol[tag] is None:
            # recorded (decoupling), out of the gates (V390 probe protocol)
            ent["status"] = "NO-SOLUTION"
            ent["probe_shift"] = Xval(Ju, a_id) - d0
            data["probe_shift_" + tag] = ent["probe_shift"]
            landscape.append(ent)
            continue
        rel = []
        for nr in (206, 208, 210):
            rel.append((Xval(Ju, sol[tag], nr) - bare[nr]) / bare[nr])
        rmed = sorted(rel)[1]
        spread = (max(rel) - min(rel)) / abs(rmed) if rmed else 9.9
        shift = rmed * d0
        r = abs(rmed) / REL_PUSH10
        gap = abs(shift - REQUIRED_SHIFT)
        ent.update(rungs=rel, rmed=rmed, spread=spread, shift_208=shift,
                   r=r, gate_gap=gap,
                   status=("RUNG-INCONSISTENT" if spread > 0.15 else "OK"))
        landscape.append(ent)
        if spread <= 0.15 and gap <= 5e-3:
            hits.append(tag)
            log("HIT %s: alpha %.6e shift %.6e r %.3f gap %.1e"
                % (tag, sol[tag], shift, r, gap))

    data["landscape"] = sorted(landscape,
                               key=lambda e: abs(e.get("r", 9e9) - R_REQ))
    top20 = data["landscape"][:20]
    data["hits"] = hits
    no_sol = [e["member"] for e in landscape if e["status"] == "NO-SOLUTION"]
    lifted = [e["member"] for e in landscape
              if e["status"] == "OK" and e["r"] > 100.0]
    data["no_solution"] = no_sol
    data["lifted_r_gt_100"] = lifted
    scalar_block = [e for e in landscape if e["member"].startswith("J")
                    and e["status"] == "OK"]
    data["scalar_block_r"] = {e["member"]: e["r"] for e in scalar_block}

    chk("T1 census emitted over all 69 named members (%d solved, %d without "
        "fifth-read solution, %d rung-inconsistent, %d with r > 100): top-20 "
        "by |r - r_req|: %s - scalar block r: %s (certified V390 value 23.0)"
        % (sum(1 for e in landscape if e["status"] != "NO-SOLUTION"),
           len(no_sol),
           sum(1 for e in landscape if e["status"] == "RUNG-INCONSISTENT"),
           len(lifted),
           ["%s r=%.3f gap=%.1e" % (e["member"], e.get("r", 9e9),
                                    e.get("gate_gap", 9e9)) for e in top20],
           {k: round(v, 6) for k, v in data["scalar_block_r"].items()}),
        len(landscape) == 69)

    # ---- decision -------------------------------------------------------
    if not t0_ok:
        status = "XI-CENSUS-BROKEN"
        passed = False
    elif hits:
        status = "XI-CENSUS-HIT:" + ",".join(hits)
        passed = True
        data["next"] = ("feed the mp ladder of V392: add the hit members to "
                        "the canonical 8 by name (same booked bissection)")
    else:
        status = "XI-CENSUS-MAP"
        passed = True
        nearest = min((e.get("gate_gap", 9e9) for e in landscape
                       if e["status"] == "OK"), default=9e9)
        data["nearest_gate_gap"] = nearest

    out = {
        "id": "V391_xi_sensitivity_census",
        "tier": 2,
        "property": "which canonical operator of the certified algebra has "
                    "the required rung208/rung10 sensitivity ratio r_req "
                    "~ 47.3 (scalar family certified 23.0)",
        "status": status,
        "pass": passed,
        "data": data,
        "checks": checks,
    }
    log("%s | solved %d/69 | hits %s | scalar r %s"
        % (status, sum(1 for e in landscape if e["status"] != "NO-SOLUTION"),
           hits or "none", {k: round(v, 4)
                            for k, v in data["scalar_block_r"].items()}))
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           os.path.basename(HERE).lower() + ".json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
