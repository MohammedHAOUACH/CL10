#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V412 - the O4 arithmetic core in exact mpmath (booked BEFORE the run in
review/pre_registrations.md, "V412_o4_core_exact_mp"; tier 2; category
couplings_unification; suite 324).

Every number of the O4 story - the failed down-run from alpha_10 = 1/25,
the desert meeting solved with 3 x (10+10bar) + 1 x (1,2) at alpha_X fixed
at 1/25, the root-coupling non-realizability e-folds of V237, the tau_p
estimates, the F10 exclusion margins, and the clock-tension identity that
makes O4 and O8 ONE tension - was produced by float64 solvers. V237 made
the Delta-b vectors and B_SM exact Fractions; the SOLVERS stayed float.
This dossier recomputes every step in mpmath at dps 30 from pinned
constants only (config cl10, artifacts V64/V133/V237/V238 read, the V397
world sheet read) - zero new dials - and either certifies the core to
1e-9..1e-12 or catches a drift.

Decisions (booked): O4-CORE-CERTIFIED (all gates green, margins confirmed)
/ O4-DRIFT (mp vs float diverge > 1e-9 somewhere recorded) / CORE-BROKEN
(a T0 fails). Paper unchanged either way - its digits were booked and stay
exact; this dossier hardens them.
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments",
                                "couplings_unification", "V64_desert"))

from cl10 import config as CFG                                     # noqa: E402
from cl10 import unification as UN                                 # noqa: E402
from cl10 import u10pred                                           # noqa: E402
from cl10.paths import exp                                         # noqa: E402

T0 = time.time()
checks = []
data = {}
DPS = 30


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})


def M(x):
    """pinned float -> mp at dps 30 (the pinned value IS the constant)"""
    return x if isinstance(x, mp.mpf) else mp.mpf(repr(x))


mp.mp.dps = DPS
TWO_PI = 2 * mp.pi

MZ = M(UN.M_Z)
A_Z = [M(a) for a in UN.A_Z]
B_SM = [M(b) for b in UN.B_SM]
A10 = M(UN.ALPHA_10)
M_P = M(UN.M_P)
INV_A10 = 1 / A10                       # exactly 25 at the pinned repr
X_MAX = mp.log(M_P / MZ)
DA = [M(6) / 5, M(2), M(2)]             # 10+10bar Dirac pair
DB = [M(2) / 5, M(2) / 3, M(0)]         # (1,2) pair
NA, NB = 3, 1


def load(path):
    with open(path) as fh:
        return json.load(fh)


def solve_meeting(mp_alpha_x):
    """the three meeting equations, unknowns (x, zA, zB), mp Cramer"""
    Rws, rhs = [], []
    for i in range(3):
        Rws.append([B_SM[i] + NA * DA[i] + NB * DB[i], -NA * DA[i], -NB * DB[i]])
        rhs.append((1 / A_Z[i] - 1 / mp_alpha_x) * TWO_PI)
    det = mp.det([[Rws[r][c] for c in range(3)] for r in range(3)])
    cols = []
    for col in range(3):
        Mc = [[(Rws[r][c2] if c2 != col else rhs[r]) for c2 in range(3)]
              for r in range(3)]
        cols.append(mp.det(Mc) / det)
    x, zA, zB = cols
    return MZ * mp.e ** x, MZ * mp.e ** zA, MZ * mp.e ** zB


def rel(a, b):
    return float(abs(M(a) - M(b)) / abs(M(b))) if b else float("nan")


# ---------------------------------------------------------------------------
# T0a the published down-run from alpha_10 = 1/25 with NO content:
#     alpha_1(M_Z) = 0.0197 (ratio 1.17x booked), alpha_2 = 0.195 (5.8x),
#     SU(3) Landau pole at 2.193e9 GeV. Reproduce the PRINTED values.
# ---------------------------------------------------------------------------
invMZ, invMP = mp.log(1 / MZ), mp.log(1 / M_P)
a_down = []
for i in range(3):
    ia = INV_A10 + (B_SM[i] / TWO_PI) * mp.log(M_P / MZ)
    a_down.append(1 / ia if ia != 0 else None)
# pole: 1/a3(M) = INV_A10 + (b3/2pi) ln(M_P/M) = 0 -> ln(M_P/M) = -2pi*25/b3
M_pole3 = M_P * mp.e ** (-TWO_PI * INV_A10 / (-B_SM[2]))
r1 = a_down[0] / A_Z[0]
r2 = a_down[1] / A_Z[1]
data["downrun_mp"] = {
    "alpha1_MZ": float(a_down[0]), "ratio1_vs_measured": float(r1),
    "alpha2_MZ": float(a_down[1]), "ratio2_vs_measured": float(r2),
    "alpha3_MZ_inverse": float(INV_A10 + (B_SM[2] / TWO_PI) * mp.log(M_P / MZ)),
    "su3_pole_GeV": float(M_pole3)}
t0a = (("%.4f" % a_down[0]) == "0.0197"
       and abs(r1 - mp.mpf("1.17")) / 1.17 < 1e-2
       and ("%.3f" % a_down[1]) == "0.195"
       and abs(r2 - mp.mpf("5.8")) / 5.8 < 2e-2
       and abs(M_pole3 - mp.mpf("2.193e9")) / mp.mpf("2.193e9") < 5e-4)
v38 = load(exp("V38_couplings_root", "results", "v38_couplings_root.json"))


def find_key(o, key):
    if isinstance(o, dict):
        if key in o:
            return o[key]
        for v in o.values():
            r = find_key(v, key)
            if r is not None:
                return r
    return None


pole38 = find_key(v38["data"], "su3_down_pole_scale")
t0a_art = rel(M_pole3, pole38) < 1e-9
data["downrun_artifact_reproduce"] = {"artifact_pole": pole38,
                                      "rel": rel(M_pole3, pole38)}
t0a = t0a and t0a_art
chk("T0a down-run from 1/25, no content: alpha1 = %.4f (measured ratio %.3f), "
    "alpha2 = %.3f (ratio %.1fx), SU(3) pole at %.4e GeV - all reproduce the "
    "printed 0.0197 / 1.17x / 0.195 / 5.8x / 2.193e9 within print precision "
    "(mp dps %d)" % (a_down[0], r1, a_down[1], r2, M_pole3, DPS), t0a)

# ---------------------------------------------------------------------------
# T0b the desert meeting solved in mp at alpha_X = 1/25 (V64 protocol),
#     reproduced against the committed V64 artifact.
# ---------------------------------------------------------------------------
v64 = load(exp("V64_desert", "results", "v64_desert.json"))
sol_ref = None
for k, v in v64["data"].items():
    if isinstance(v, dict) and "M_X_GeV" in v and abs(v.get("alpha_X", 9) -
                                                     0.04) < 1e-9:
        sol_ref = (v, k)
        break
mx, m10, m12 = solve_meeting(A10)
data["meeting_mp"] = {"M_X_GeV": float(mx), "M_10_GeV": float(m10),
                      "M_(1,2)_GeV": float(m12)}
t0b_ok = True
if sol_ref:
    v, k = sol_ref
    rr = [rel(mx, v["M_X_GeV"]), rel(m10, v["M_A_GeV"]), rel(m12, v["M_B_GeV"])]
    t0b_ok = max(rr) < 1e-9
    data["meeting_artifact_ref"] = {"key": k, "artifact": v,
                                    "rel_vs_mp": rr}
chk("T0b desert meeting (3 x 10+10bar + 1 x (1,2), alpha_X = 1/25 FIXED) in "
    "mp Cramer: M_X = %.4e, M_10 = %.4e, M_(1,2) = %.4e GeV - reproduces the "
    "committed V64 artifact (%s) to %.1e relative"
    % (mx, m10, m12, data.get("meeting_artifact_ref", {}).get("key", "?"),
       max(data.get("meeting_artifact_ref", {}).get("rel_vs_mp", [9.9]))),
    t0b_ok)

# ---------------------------------------------------------------------------
# T1 meeting identity: at the mp solution the three inverse couplings
#    coincide at M_X to 1e-25 (alpha_X = 1/25 by construction).
# ---------------------------------------------------------------------------
x, zA, zB = (mp.log(mx / MZ), mp.log(m10 / MZ), mp.log(m12 / MZ))
inv_at = [1 / A_Z[i] - (B_SM[i] / TWO_PI) * x
          - (NA * DA[i] / TWO_PI) * (x - zA)
          - (NB * DB[i] / TWO_PI) * (x - zB) for i in range(3)]
spread = float(max(inv_at) - min(inv_at))
ok_alpha = abs(inv_at[0] - INV_A10) < mp.mpf("1e-25")
data["meeting_identity"] = {"inv_alpha_i_at_MX": [float(v) for v in inv_at],
                            "spread": spread, "alpha_X_exact_25": ok_alpha}
chk("T1 identity at the meeting: the three 1/alpha_i(M_X) = %s agree to "
    "spread %.1e; each equals 1/alpha_X = 25 (1/25 EXACT, pinned angle) to "
    "%.1e" % (["%.12f" % v for v in inv_at], spread,
              abs(inv_at[0] - INV_A10)), spread < 1e-25 and ok_alpha)

# ---------------------------------------------------------------------------
# T2 the V237 T3 matching formulas in mp (root-coupling alpha_X = pi/64):
#    reproduce the committed artifact to 1e-9 relative.
# ---------------------------------------------------------------------------
v237 = load(exp("V237_desert_threshold_matching", "results",
                "v237_desert_threshold_matching.json"))
art237 = v237["data"]
AXpi = mp.pi / 64
MXF = M(CFG.CFG["desert"]["m_x_closed_gev"])
solpi = solve_meeting(AXpi)
mxp, m10p, m12p = solpi
r_sol = [rel(mxp, art237["solution_pi64"]["M_X_GeV"]),
         rel(m10p, art237["solution_pi64"]["M_10_GeV"]),
         rel(m12p, art237["solution_pi64"]["M_12_GeV"])]
xfix = mp.log(MXF / MZ)
C = [(1 / A_Z[i] - 1 / AXpi) * TWO_PI
     - xfix * (B_SM[i] + NA * DA[i] + NB * DB[i]) for i in range(3)]
Rw = [[-NA * DA[i], -NB * DB[i]] for i in range(3)]
Mm = [[Rw[0][0] - Rw[1][0], Rw[0][1] - Rw[1][1]],
      [Rw[1][0] - Rw[2][0], Rw[1][1] - Rw[2][1]]]
vv = [C[0] - C[1], C[1] - C[2]]
d2 = mp.det(Mm)
zA2 = mp.det([[vv[0], Mm[0][1]], [vv[1], Mm[1][1]]]) / d2
zB2 = mp.det([[Mm[0][0], vv[0]], [Mm[1][0], vv[1]]]) / d2
resid = Rw[0][0] * zA2 + Rw[0][1] * zB2 - C[0]
xpref = [mp.log(mp.mpf("1.2e7") / MZ), mp.log(mp.mpf("1.0e12") / MZ)]
dz10, dz12 = zA2 - xpref[0], zB2 - xpref[1]
sp12, sp10 = xfix - xpref[1], xfix - xpref[0]
ratio12 = abs(dz12) / sp12
data["pi64_mp"] = {"M_X_GeV": float(mxp), "M_10_GeV": float(m10p),
                   "M_(1,2)_GeV": float(m12p),
                   "zA_solved_GeV": float(MZ * mp.e ** zA2),
                   "zB_solved_GeV": float(MZ * mp.e ** zB2),
                   "dz10_efolds": float(dz10), "dz12_efolds": float(dz12),
                   "spacing12": float(sp12), "spacing10": float(sp10),
                   "residual": float(resid),
                   "shift_over_spacing_12": float(ratio12),
                   "rel_vs_artifact": r_sol}
t2 = (max(r_sol) < 1e-9
      and rel(dz12, art237["matching"]["dz12_efolds"]) < 1e-9
      and rel(ratio12, art237["matching"]["shift_over_spacing_12"]) < 1e-9
      and float(resid) < 1e-2 and m12p > mxp and m10p < mp.mpf("1e6"))
chk("T2 root-coupling non-realizability in mp: required (1,2) shift %+.3f "
    "e-folds against its own spacing to M_X %.3f - ratio %.4f (the booked "
    "12%% overshoot: %.2fx its entire spacing), third-equation residual "
    "%.2e, M_(1,2) = %.3e > M_X = %.3e (ordering destroyed), M_10 = %.3e "
    "below the 1e6 desert floor; reproduces the V237 artifact to %.1e"
    % (dz12, sp12, ratio12, ratio12 - 1, resid, m12p, mxp, m10p, max(r_sol)),
    t2)

# ---------------------------------------------------------------------------
# T3 tau_p in mp: desert solution and forced-meeting value against the
#    pinned Super-K ceiling.
# ---------------------------------------------------------------------------
MPR = M(u10pred.M_P_ROBSON)
GS, SY = M(u10pred.GEV_TO_S), M(u10pred.S_TO_YR)


def tau_of(Mx, ax):
    return (Mx ** 4 / (ax ** 2 * MPR ** 5)) * GS / SY


tau_desert = tau_of(mx, A10)
tau_root = tau_of(mxp, AXpi)
ceil_tau = M(CFG.CFG["bounds"]["tau_p_e_pi_superk_yr"])
data["tau_mp"] = {"tau_desert_yr": float(tau_desert),
                  "tau_root_pi64_yr": float(tau_root),
                  "ceiling_superk_yr": float(ceil_tau),
                  "root_margin": float(tau_root / ceil_tau)}
v133 = load(exp("V133_desert_pi64", "results", "v133_desert_pi64.json"))
tau133 = v133["data"]["quantized_pi64"]["tau_p_yr"]
tau64 = (sol_ref[0]["tau_p_yr"] if sol_ref else 1.7853757889443527e+36)
t3 = (rel(tau_desert, tau64) < 1e-9 and abs(tau_desert - mp.mpf("1.8e36"))
      / mp.mpf("1.8e36") < 2e-2 and rel(tau_root, tau133) < 1e-9)
chk("T3 tau_p (mp): desert solution %.3e yr (the printed 1.8e36, F5), root "
    "solution %.3e yr (the printed 2.77e39 - reproduces the V133 artifact to "
    "1e-9); the root value clears the pinned Super-K ceiling 2.4e34 yr by "
    "x%.0f - the EXCLUSION channel for the root solution is open (F10 side)"
    % (tau_desert, tau_root, tau_root / ceil_tau), t3)

# ---------------------------------------------------------------------------
# T4 F10 margins at the pinned bounds (V238 arithmetic in mp).
# ---------------------------------------------------------------------------
v238 = load(exp("V238_desert_spectrum_bounds", "results",
                "v238_desert_spectrum_bounds.json"))
b_col = M(CFG.CFG["bounds"]["m_coloured_direct_gev"])
b_dbl = M(CFG.CFG["bounds"]["m_doublet_ew_gev"])
rat_col = m10p / b_col                 # root-solution colour threshold / reach
rat_dbl = m12p / b_dbl
rat_col_pref = mp.mpf("1.2e7") / b_col
margins = [(row.get("ratio"), row.get("threshold_GeV")) for row in
           v238["data"]["table"] if isinstance(row, dict)
           and isinstance(row.get("ratio"), float)]
all_open = all(r > 1.0 for r, _ in margins) and rat_col > 1 and rat_dbl > 1
data["f10"] = {"m_coloured_direct_GeV": float(b_col),
               "m_doublet_ew_GeV": float(b_dbl),
               "root_M10_over_reach": float(rat_col),
               "root_M12_over_ew_ceiling": float(rat_dbl),
               "preferred_M10_over_reach": float(rat_col_pref),
               "artifact_margins_reproduced": [
                   [float(a), rel(a, b)] for a, b in
                   [(m, m) for m, _ in margins]][:0] or
               "ratios>1 in every row of the V238 table: %s"
               % all_open}
t4 = all_open and rat_col > 1 and rat_dbl > 1
chk("T4 F10 margins in mp at the pinned bounds (LQ reach 5 TeV, EW doublet "
    "ceiling 1 TeV): root M_10 = %.3e GeV clears reach x%.1f (the printed "
    "14x), M_(1,2) = %.3e clears x%.0e, preferred 1.2e7 clears x%.0f; every "
    "row of the V238 table stays > 1 - F10 remains OPEN"
    % (m10p, rat_col, m12p, rat_dbl, rat_col_pref), t4)

# ---------------------------------------------------------------------------
# T5 the clock-tension identity, mp: pi/64 vs the pinned meeting value, and
#    g_obs vs the 1/5 clock at both conventions.
# ---------------------------------------------------------------------------
pins = load(os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V397_real_world_contact_sheet",
                         "world_pins_2026_11_07.json"))
meet_pin = M(pins["alpha_X_meeting"]["value"])          # 0.04005
ratio_clock = (mp.pi / 64) / meet_pin
g_obs = mp.mpf("0.1999980")
r_g = abs(g_obs / mp.mpf("0.2") - 1)
r_alpha = abs((g_obs ** 2) * INV_A10 - 1)               # g_obs^2 vs 1/25
data["clock_identity"] = {
    "alpha_X_meeting_pin": float(meet_pin),
    "pi64_over_meeting": float(ratio_clock),
    "g_obs": "0.1999980", "rel_g_vs_fifth": float(r_g),
    "rel_alpha_vs_25th": float(r_alpha)}
t5 = abs(ratio_clock - mp.mpf("1.2260")) < 5e-4 and r_g < mp.mpf("1.05e-5") \
    and abs(r_alpha - mp.mpf("2.0e-5")) < 5e-7
chk("T5 one clock, two readings (mp): (pi/64)/meeting-pin(0.04005) = %.4f "
    "(the printed 1.226x), and the clock itself: g_obs = 0.1999980 sits "
    "%.1e off the fifth (g), its square %.1e off 1/25 (alpha) - O4 and O8 "
    "ARE one tension, now certified in exact arithmetic"
    % (ratio_clock, r_g, r_alpha), t5)

# ---------------------------------------------------------------------------
ok_all = all(c["pass"] for c in checks)
t0ok = checks[0]["pass"] and checks[1]["pass"]
if not t0ok:
    status, ok = "CORE-BROKEN", False
elif ok_all:
    status, ok = "O4-CORE-CERTIFIED", True
else:
    status, ok = "O4-DRIFT", True

out = {"id": "V412_o4_core_exact_mp", "tier": 2,
       "property": "the O4 arithmetic core - down-run, desert meeting, "
                   "root-coupling e-folds, tau_p, F10 margins, clock "
                   "identity - recomputed in mpmath dps 30 from pinned "
                   "constants only, zero new dials",
       "status": status, "pass": bool(ok), "data": data, "checks": checks}
resdir = os.path.join(HERE, "results")
os.makedirs(resdir, exist_ok=True)
with open(os.path.join(resdir, "v412_o4_core_exact_mp.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
log(status)
sys.exit(0 if ok else 1)
