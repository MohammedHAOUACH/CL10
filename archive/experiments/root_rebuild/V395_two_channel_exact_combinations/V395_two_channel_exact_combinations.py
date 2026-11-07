#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V395 - two-channel exact combinations: is the required r_req BRACKET
of V392 ATTAINED by a canonical combination of certified channels on the
exact dressed ladder (booked BEFORE the run in review/
pre_registrations_root.md, "V395_two_channel_exact_combinations").

V392 certified single-channel exact ratios r_exact = -0.3939 (eigenspace
e = -32), 76.577 (e = -12), 17.382 (e = +4), 33.069 (plane-00): the
required 47.377686 (V391) lies BETWEEN eigenspaces without being reached
by one channel. This dossier tests whether a CANONICAL combination
J = a J_Ae(e_a) + b J_Ae(e_b) with NAMED small-integer weights (no dial)
attains the two-contact target exactly: alpha pinned by the exact rung-10
fifth read (same bisection protocol as V392), then the deficit at the
first crossing of the exact pi/4@1e-8 ladder. GATE: |deficit -
(COEF/3)^0.1| <= 1e-9 for a NAMED combination.

Machinery: V392's module is imported (its main() is behind if __name__,
verified l. 496; NEVER executed). Its mp_ladder_shift is copied here
VERBATIM with exactly ONE new marked addition: (a') shift_comb - a dict
{eigenspace: integer weight} dressing the stage by the mp-exact
combination alpha x sum w_e Mterms[e]. The float64 scan reuses V392's
f64_ladder and cart_mats. Guards: (a) empty shift reproduces the V209
leaf (deficit 1e-9, crossing 208); (b) the single channel e = +4 through
the COMBINATION machinery reproduces the V392 leaf deficit 0.980577965...
to 1e-12. The eight V392 single leaves are READ from its JSON, not
re-run.

Verdicts: TWO-CHANNEL-SUPPLIES-MU (battery V396 booked before any
claim) / TWO-CHANNEL-NEAR / TWO-CHANNEL-VOID / LADDER-BROKEN.
"""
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
                                "V392_two_contact_exact_ladder"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

from cl10.paths import exp  # noqa: E402
import V392_two_contact_exact_ladder as V392  # noqa: E402

V209 = V392.V209
LOOP, COEF = V392.LOOP, V392.COEF
DEF_CERT, OBS_DEF = V392.DEF_CERT, V392.OBS_DEF
ANG_CERT, ANG_FIFTH = V392.ANG_CERT, V392.ANG_FIFTH

T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})


_GC = {}


def mp_ladder_comb(angle_expr, nmax, dps, planes, blocks, dens, cart,
                   shift_comb=None):
    """VERBATIM copy of V392.mp_ladder_shift (itself V209.mp_ladder +
    marked additions a/b) with ONE new marked addition (a'): exact
    combination weights. Additions (a)/(b) kept as in V392 but only the
    booked paths used here."""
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
        # ---- addition (a'): NAMED-WEIGHT COMBINATION of certified channels
        if shift_comb is not None:
            alpha, weights = shift_comb
            Mx = [[(Mx[a][b][0] + alpha * sum(
                        mp.mpf(w) * Mterms[e][a][b][0] for e, w in weights.items()),
                    Mx[a][b][1] + alpha * sum(
                        mp.mpf(w) * Mterms[e][a][b][1] for e, w in weights.items()))
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        # ---- end addition (a') ------------------------------------------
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
        # ---- addition (b): booked crossing window with V209's 1e-9 floor
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


def main():
    data["coef"] = COEF
    data["required_deficit_both_contacts"] = OBS_DEF
    data["deficit_certified_leaf"] = DEF_CERT
    data["loop"] = LOOP

    log("skeleton + V392 single leaves (read, not re-run)...")
    _N, blocks, dens, _D, cart, planes, _TL = V209.skeleton()
    with open(exp("V392_two_contact_exact_ladder", "results",
                  "v392_two_contact_exact_ladder.json")) as fh:
        v392m = json.load(fh)["data"]["members"]
    data["v392_singles_reference"] = {t: {"deficit": r.get("deficit"),
                                          "n_cross": r.get("n_cross"),
                                          "r_exact": r.get("r_exact")}
                                      for t, r in v392m.items()}

    # ---- calibration (V392's booked contingency switch) ----
    tc = time.time()
    with mp.workdps(56):
        A0 = [[(mp.mpf((k * 7 + j) % 7) + 1, mp.mpf((k * 3 + j) % 5))
               for j in range(32)] for k in range(32)]
        for _ in range(10):
            A0 = V209.cmm(A0, A0)
    cmm10 = time.time() - tc
    DPS = 50 if cmm10 <= 30.0 else 40
    data["cmm10_calibration_s"] = cmm10
    log("calibration: 10 cmm at dps 50 in %.2f s -> dps %d" % (cmm10, DPS))

    # ---- guard (a): empty shift reproduces the V209 leaf ----
    out0, cross0, _ = mp_ladder_comb(ANG_CERT, 208, DPS, planes, blocks,
                                     dens, cart)
    bare208 = float(abs(out0[cross0]["F"]) / LOOP) if cross0 else None
    guard_a = (cross0 == 208 and bare208 is not None
               and abs(bare208 - DEF_CERT) <= 1e-9)
    chk("T0a guard: empty shift reproduces the V209 certified leaf "
        "(crossing %s, deficit %s, |d| %.2e <= 1e-9)"
        % (cross0, bare208, abs((bare208 or 0.0) - DEF_CERT)), guard_a)

    def dump(status, passed):
        out = {"id": "V395_two_channel_exact_combinations", "tier": 1,
               "property": "does a NAMED-WEIGHT combination of two certified "
                           "eigenspace channels on the exact dressed ladder "
                           "attain the two-contact deficit 0.9638787569864106 "
                           "exactly (gate 1e-9), with alpha pinned by the "
                           "exact rung-10 fifth read?",
               "status": status, "pass": passed, "data": data,
               "checks": checks}
        resdir = os.path.join(HERE, "results")
        os.makedirs(resdir, exist_ok=True)
        with open(os.path.join(resdir, "v395_two_channel_exact_combinations.json"),
                  "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        log("%s" % status)
        return 0 if passed else 1

    if not guard_a:
        return dump("LADDER-BROKEN", False)

    r10_0, _, _ = mp_ladder_comb(ANG_FIFTH, 10, DPS, planes, blocks, dens, cart)
    def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
    data["deficit_rung10_bare_mp"] = def10_bare

    # ---- combination set (NAMED weights only; no dial) ----
    PAIRS = ((-32, -12), (-32, 4), (-12, 4))
    WEIGHTS = ((1, 1), (1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2))
    combos = []
    for (e1, e2) in PAIRS:
        for (w1, w2) in WEIGHTS:
            combos.append(("comb-e%d-e%d-w%d-%d" % (e1, e2, w1, w2),
                           {e1: w1, e2: w2}))
    combos.append(("comb-triple-w1-1-1", {-32: 1, -12: 1, 4: 1}))
    combos.append(("guard-single-e+4", {4: 1}))

    # ---- float64 pre-scan: rung-10 brackets + pi/4 record ----
    Hs = V392.cart_mats(cart)
    G5, X05, M64_5 = V392.f64_ladder(0.2, planes, blocks, dens)
    G4, X04, M64_4 = V392.f64_ladder(math.pi / 4 + 1e-8, planes, blocks, dens)

    def f64_run(X0, M64s, Gm, weights, alphas, nmax):
        """chain for each alpha on the grid; returns list of dicts with
        F10 and the first window crossing (float64 floors - recorded)."""
        W = sum(w * M64s[e] for e, w in weights.items())
        res = []
        for a in alphas:
            X = X0 + a * W
            Xp, Gp = np.eye(32, dtype=complex), np.eye(32, dtype=complex)
            F = {}
            for n in range(1, nmax + 1):
                Xp = Xp @ X
                Gp = Gp @ Gm
                cG = sum(abs(np.trace(Gp @ H)) for H in Hs)
                cX = sum(abs(np.trace(Xp @ H)) for H in Hs)
                if n in (10,) or n >= 190:
                    F[n] = (cX / cG) if cG > 0 else None
            cross = None
            for n in range(190, nmax + 1):
                if F.get(n) is not None and 1e-9 < abs(F[n]) <= LOOP:
                    cross = n
                    break
            res.append({"alpha": float(a), "F10_over_LOOP":
                        abs(F.get(10) or 0.0) / LOOP, "cross64": cross,
                        "def64": (abs(F[cross]) / LOOP) if cross else None})
        return res

    grid5 = np.linspace(-0.05, 0.05, 101)
    grid4 = np.linspace(-0.05, 0.05, 21)
    scans = {}
    for tag, w in combos:
        r5 = f64_run(X05, M64_5, G5, w, grid5, 10)
        brackets = []
        for i in range(len(r5) - 1):
            f0 = r5[i]["F10_over_LOOP"] - OBS_DEF
            f1 = r5[i + 1]["F10_over_LOOP"] - OBS_DEF
            if f0 == 0.0:
                brackets.append((r5[i]["alpha"], r5[i]["alpha"]))
            elif (f0 < 0) != (f1 < 0):
                brackets.append((r5[i]["alpha"], r5[i + 1]["alpha"]))
        r4 = f64_run(X04, M64_4, G4, w, grid4, 215)
        scans[tag] = {"brackets": brackets, "pi4_map": r4}
    data["float64_brackets"] = {t: scans[t]["brackets"] for t in scans}
    log("float64 pre-scan: %d combos, brackets %s"
        % (len(combos), {t: len(scans[t]["brackets"]) for t in scans}))

    # ---- mp protocol, verbatim from V392 ----
    def def10(a, weights):
        oo, _, _ = mp_ladder_comb(ANG_FIFTH, 10, DPS, planes, blocks, dens,
                                  cart, shift_comb=(a, weights))
        return float(abs(oo[10]["F"]) / LOOP) - OBS_DEF

    results = {}
    hits, near_g = [], []
    PART = os.path.join(HERE, "results", "_v395_partial.json")
    os.makedirs(os.path.dirname(PART), exist_ok=True)
    done = {}
    if os.path.exists(PART):
        with open(PART) as fh:
            done = json.load(fh)
        log("checkpoint: %d members already solved, reusing" % len(done))
    for tag, w in combos:
        if tag in done:
            results[tag] = done[tag]
            r = done[tag]
            if r["status"] == "OK" and r.get("gate_abs") is not None:
                if tag == "guard-single-e+4":
                    leaf = v392m["J_Ae-e+4"]["deficit"]
                    chk("T0b guard: single channel e=+4 through the "
                        "COMBINATION machinery reproduces the V392 leaf "
                        "deficit %.16f (|d| %.2e <= 1e-12)"
                        % (leaf, abs(r["deficit"] - leaf)),
                        abs(r["deficit"] - leaf) <= 1e-12)
                elif r["gate_abs"] <= 1e-9:
                    hits.append(tag)
                elif r["gate_abs"] <= 5e-4:
                    near_g.append(tag)
            continue
        brackets = scans[tag]["brackets"]
        seeds = sorted(brackets, key=lambda b: abs(0.5 * (b[0] + b[1])))
        lo = hi = flo = None
        for b in seeds:
            f0, f1 = def10(b[0], w), def10(b[1], w)
            if f0 * f1 < 0:
                lo, hi, flo = b[0], b[1], f0
                break
        if lo is None:
            for mult in (1.0, 2.0, 4.0, 8.0):
                h = 0.05 * mult
                g41 = np.linspace(-h, h, 41)
                vs = [def10(float(x), w) for x in g41]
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
            results[tag] = {"weights": w,
                            "status": "NO-FIFTH-READ-SOLUTION-mp"}
            with open(PART, "w") as fh:
                json.dump(results, fh, default=str)
            log("%s: no fifth-read solution in the booked tree" % tag)
            continue
        if lo != hi:
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                fm = def10(mid, w)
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
        oo4, cross, _ = mp_ladder_comb(ANG_CERT, 208, DPS, planes, blocks,
                                       dens, cart,
                                       shift_comb=(mp.mpf(a_mp), w))
        oo5, _, _ = mp_ladder_comb(ANG_FIFTH, 10, DPS, planes, blocks, dens,
                                   cart, shift_comb=(mp.mpf(a_mp), w))
        d10 = float(abs(oo5[10]["F"]) / LOOP)
        deficit = (float(abs(oo4[cross]["F"]) / LOOP)
                   if cross is not None else None)
        r_exact = ((deficit - bare208) / (d10 - def10_bare)
                   if deficit is not None and (d10 - def10_bare) else None)
        gate = abs(deficit - OBS_DEF) if deficit is not None else None
        results[tag] = {"weights": {str(k): v for k, v in w.items()},
                        "alpha_mp": a_mp, "deficit_rung10": d10,
                        "n_cross": cross, "deficit": deficit,
                        "r_exact": r_exact, "gate_abs": gate,
                        "status": "OK"}
        with open(PART, "w") as fh:
            json.dump(results, fh, default=str)
        log("%s: alpha %.6e d10 %.12f n* %s deficit %s gate %.3e r_exact %s"
            % (tag, a_mp, d10, cross,
               ("%.12f" % deficit) if deficit is not None else None,
               gate if gate is not None else 9.9, r_exact))

        if tag == "guard-single-e+4":
            leaf = v392m["J_Ae-e+4"]["deficit"]
            gb = abs(deficit - leaf) <= 1e-12
            chk("T0b guard: single channel e=+4 through the COMBINATION "
                "machinery reproduces the V392 leaf deficit %.16f (|d| "
                "%.2e <= 1e-12)" % (leaf, abs(deficit - leaf)), gb)
        elif gate is not None and gate <= 1e-9:
            hits.append(tag)
        elif gate is not None and gate <= 5e-4:
            near_g.append(tag)

    data["combinations"] = results
    okres = [r for r in results.values() if r["status"] == "OK"]
    best = min((r for r in okres if r["gate_abs"] is not None),
               key=lambda r: r["gate_abs"], default=None)
    data["landscape_sorted"] = sorted(
        [(t, r["gate_abs"], r["deficit"], r["r_exact"], r["n_cross"])
         for t, r in results.items() if r["status"] == "OK"
         and r["gate_abs"] is not None], key=lambda z: z[1])
    chk("T1 exact combination evaluation: %d/%d combos solved at fifth, "
        "closest gate_abs %s (%s)"
        % (len(okres), len(combos),
           ("%.3e" % best["gate_abs"]) if best else None,
           min(hits, key=lambda t: results[t]["gate_abs"]) if hits else
           (best and "no hit")), True)

    if hits:
        status = "TWO-CHANNEL-SUPPLIES-MU:" + ";".join(hits)
        data["next"] = ("V396-CONFIRMATION-BATTERY REQUIRED BEFORE ANY CLAIM: "
                        "[dps 60 re-solve; rung-3 and rung-17 ladder reads "
                        "reproduced; both fifth/pi4 contacts at <= 1e-9 with "
                        "the SAME weights; crossing must be 208 (not a "
                        "parity jump); V391 r-ratio consistency check]")
    elif near_g:
        status = "TWO-CHANNEL-NEAR:" + ";".join(near_g)
    elif best is not None:
        status = "TWO-CHANNEL-VOID (closest %s at %s)" % (
            min((t for t, r in results.items()
                 if r["status"] == "OK" and r["gate_abs"] is not None),
                key=lambda t: results[t]["gate_abs"]), best["gate_abs"])
    else:
        status = "TWO-CHANNEL-VOID (no combination solved at fifth)"
    return dump(status, True)


if __name__ == "__main__":
    sys.exit(main())
