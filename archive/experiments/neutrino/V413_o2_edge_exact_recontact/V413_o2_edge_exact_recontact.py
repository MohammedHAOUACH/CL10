#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V413 - the O2 falsifiable contacts in exact arithmetic, re-scored at
dated 2026-11-10 world pins (booked BEFORE the run in
review/pre_registrations.md, "V413_o2_edge_exact_recontact"; tier 2;
category neutrino; suite 325).

The published O2 face - the edge sum 0.0573 eV at 10.7% under the ceiling,
the window r > 1.278, the atmospheric selection r = 1.92, the -2.7%
atmospheric residual, the m_bbeta O(2) envelope - was float64 arithmetic
on a 201-point grid (V305). This dossier recomputes every contact in
mpmath dps 30 from the pinned ladder and pinned world data, and re-scores
against PDG-2026 oscillation pins (Table 14.7 NO, the V397 column choice;
the pins file pins_o2_2026_11_10.json, retrieved and dated before the run)
and BOTH cosmological ceilings (the config tight 0.0642 and the V397
conservative 0.077). The drift in the selected point and the residual is
recorded data, never a dial.

Decisions (booked): O2-CONTACTS-CERTIFIED (reproduction at 1e-12, every
contact held at both ceilings, drift recorded) / EDGE-EXCLUDED-BY-CEILING
(the edge sum exceeds a pinned ceiling - the published contact falls,
F3 branch, paper to correct) / CONTACTS-BROKEN (T0 fails).
"""
import glob
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import config as _config                                 # noqa: E402
from cl10 import u10pred                                           # noqa: E402
from cl10.paths import exp                                         # noqa: E402

T0 = time.time()
checks = []
data = {}
DPS = 30
mp.mp.dps = DPS


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})


def P(x):
    return x if isinstance(x, mp.mpf) else mp.mpf(repr(x))


def art(name):
    hits = glob.glob(os.path.join(exp(name, "results"), "*.json"))
    with open(hits[0]) as fh:
        return json.load(fh)


def rel(a, b):
    b = P(b)
    return float(abs(P(a) - b) / abs(b)) if b else float("nan")


# ---------------------------------------------------------------------------
# pinned ladder constant (config reprs are the constants), dps 30
# ---------------------------------------------------------------------------
M_P = P(u10pred.M_PLANCK)
LOOP = P(float(_config.CFG.physics.loop))
EV = P(float(_config.CFG.units.ev_per_gev))
S17 = M_P * LOOP ** 17 * EV
S17_exact = M_P / (16 * mp.pi) ** 17 * EV
data["ladder"] = {"S17_eV": float(S17),
                  "S17_exact_16pi_eV": float(S17_exact),
                  "rel_floatpin_vs_exact16pi": float(abs(S17 - S17_exact)
                                                     / S17_exact)}
t0ladder = abs(S17 - mp.mpf("0.14624768344284225")) / S17 < mp.mpf("1e-15")
chk("T0-ladder S17 = M_P x loop^17 in mp = %.17f eV (the committed V305 leaf "
    "0.14624768344284225); the exact (16 pi)^-17 variant differs by %.1e "
    "relative (the pinned float loop constant, recorded, never used as a "
    "dial)" % (S17, abs(S17 - S17_exact) / S17_exact), t0ladder)

# ---------------------------------------------------------------------------
# T0 reproduce V305 at the CONFIG pins, mp vs the artifact to 1e-12
# ---------------------------------------------------------------------------
m_atm = P(float(_config.CFG.neutrino.m_atm_ev))
m_sol = P(float(_config.CFG.neutrino.m_sol_ev))
ceil_t = P(float(_config.CFG.neutrino.sum_mnu_max_ev))
v305 = art("V305_onset_neutrino_contacts")
r_atm_c = S17 / m_atm - 1
edge_m3 = S17 / 3                              # m_3(r* = 2)
edge_sum = m_sol + edge_m3
atm_sum = m_sol + S17 / (1 + r_atm_c)
rreps = [rel(r_atm_c, v305["data"]["spectra"]["atm_point"]["r"]),
         rel(edge_sum, v305["data"]["spectra"]["selected"]["sum_eV"]),
         rel(atm_sum, v305["data"]["spectra"]["atm_point"]["sum_eV"]),
         rel(S17, v305["data"]["bare_ladder"]["S17_eV"])]
margin_t = 1 - edge_sum / ceil_t
data["reproduction"] = {"r_atm_config": float(r_atm_c),
                        "edge_sum_eV": float(edge_sum),
                        "atm_point_sum_eV": float(atm_sum),
                        "margin_vs_tight_ceiling": float(margin_t),
                        "rel_vs_v305_artifact": rreps[1:]}
t0 = max(rreps[1:]) < 1e-12 and abs(margin_t - mp.mpf("0.1066")) < 2e-3
chk("T0 V305 reproduced in mp: r_atm(config) = %.5f, edge sum = %.7f eV, "
    "margin vs the 0.0642 ceiling = %.2f%% (the printed 10.7%%), atmospheric-"
    "point sum %.7f eV - all match the committed artifact to %.1e relative"
    % (r_atm_c, edge_sum, 100 * margin_t, atm_sum, max(rreps[1:])), t0)
if not t0ladder or not t0:
    status, ok = "CONTACTS-BROKEN", False
    out = {"id": "V413_o2_edge_exact_recontact", "tier": 2, "status": status,
           "pass": False, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v413_o2_edge_exact_recontact.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log(status)
    sys.exit(1)

# ---------------------------------------------------------------------------
# T1 re-contact at the dated PDG-2026 pins (the pins file, retrieved and
#    pinned BEFORE this run)
# ---------------------------------------------------------------------------
pins = json.load(open(os.path.join(HERE, "pins_o2_2026_11_10.json")))
dm2_21 = P(pins["dm2_21_ev2"]["value"])
dm2_32 = P(pins["dm2_32_ev2"]["value"])
dm2_3l = dm2_32 + dm2_21                        # exact NO identity
m_sol_26 = mp.sqrt(dm2_21)
m_3l_26 = mp.sqrt(dm2_3l)
r_atm_26 = S17 / m_3l_26 - 1
resid_edge = edge_m3 / m_3l_26 - 1
resid_edge_cfg = edge_m3 / m_atm - 1
edge_sum_26 = m_sol_26 + edge_m3
ceil_c = P(pins["sum_mnu_max_ev_conservative"]["value"])
marg_t26 = 1 - edge_sum_26 / ceil_t
marg_c26 = 1 - edge_sum_26 / ceil_c
f3_t = bool(edge_sum_26 > ceil_t)               # bare ladder: S17 alone
f3_c = bool(S17 > ceil_c)
excluded_edge_t = bool(edge_sum_26 > ceil_t)
excluded_edge_c = bool(edge_sum_26 > ceil_c)
data["recontact_2026"] = {
    "dm2_3l_identity_eV2": float(dm2_3l), "m_sol_26_eV": float(m_sol_26),
    "m_3l_26_eV": float(m_3l_26), "r_atm_2026": float(r_atm_26),
    "r_atm_config": float(r_atm_c),
    "atmospheric_residual_at_edge_config": float(resid_edge_cfg),
    "atmospheric_residual_at_edge_2026": float(resid_edge),
    "edge_sum_2026_eV": float(edge_sum_26),
    "margin_tight_0p0642": float(marg_t26),
    "margin_conservative_0p077": float(marg_c26),
    "F3_bare_excluded_tight": bool(S17 > ceil_t),
    "F3_bare_excluded_conservative": f3_c}
t1 = (abs(r_atm_26 - mp.mpf("1.9054")) < 1e-3
      and abs(resid_edge + mp.mpf("0.0315")) < 2e-3
      and abs(resid_edge_cfg + mp.mpf("0.027")) < 2e-3
      and not excluded_edge_t and not excluded_edge_c
      and marg_t26 > 0 and marg_c26 > 0)
chk("T1 re-contact (PDG-2026 pins, NO, Ref.[193] w/o SK-ATM & IC24): "
    "dm2_3l = dm2_32 + dm2_21 = %.5e eV2 (identity), m_3l = %.7f eV, "
    "m_sol = %.7f eV; the selected point MOVES r = 1.91912 -> %.5f and the "
    "atmospheric residual at the edge MOVES %.2f%% -> %.2f%% (drift "
    "recorded, no dial); the edge sum = %.7f eV survives BOTH ceilings by "
    "%.2f%% (0.0642) and %.2f%% (0.077); F3 excludes the bare ladder "
    "(0.14625 eV) at both ceilings"
    % (dm2_3l, m_3l_26, m_sol_26, r_atm_26, 100 * resid_edge_cfg,
       100 * resid_edge, edge_sum_26, 100 * marg_t26, 100 * marg_c26), t1)

# ---------------------------------------------------------------------------
# T2 laboratory contacts: measured read, O(2) envelope EXACT (bb is linear
#    in s13), scored against the KLZ 0.036 eV mass-band edge and KATRIN.
# ---------------------------------------------------------------------------
v45 = art("V45_yukawa_matrix")
o2 = [P(x) for x in v45["data"]["mixing"]["sin2_13_O2_range"]]
s12h = P(pins["sin2theta12"]["value"])
s13h = P(pins["sin2theta13"]["value"])
m2, m3 = m_sol_26, edge_m3


def beta(s12, s13):
    return mp.sqrt(s12 * (1 - s13) * m2 ** 2 + s13 * m3 ** 2)


def bb(s12, s13):
    a = s12 * (1 - s13) * m2
    b = s13 * m3
    return abs(a - b), a + b


meas_beta = beta(s12h, s13h)
meas_lo, meas_hi = bb(s12h, s13h)
env_c = [bb(mp.mpf(1) / 3, s) for s in o2]      # linearity: endpoints exact
env_lo = min(min(c) for c in env_c)
env_hi = max(max(c) for c in env_c)
bmax = max(beta(mp.mpf(1) / 3, s) for s in o2)  # beta^2 linear: endpoint
klz = P(pins["m_bb_klz_half_life_yr"]["value"])
katrin = P(pins["mbeta_katrin"]["value"])
bb_edge_mass = mp.mpf("0.036")                  # NME band edge, recorded
data["lab"] = {"measured_m_beta_eV": float(meas_beta),
               "measured_m_bbeta_interval_eV": [float(meas_lo),
                                                float(meas_hi)],
               "O2_envelope_eV": [float(env_lo), float(env_hi)],
               "sin2_13_O2_range_booked": [float(o2[0]), float(o2[1])],
               "m_beta_max_O2_eV": float(bmax),
               "envelope_hi_vs_KLZ_mass_band_edge_0p036":
                   "UNDER by %.4f eV" % (bb_edge_mass - env_hi)
                   if env_hi < bb_edge_mass else
                   "OVER by %.4f eV" % (env_hi - bb_edge_mass),
               "m_beta_max_vs_KATRIN_0p45_margin": float(katrin - bmax)}
t2 = (env_hi < bb_edge_mass and bmax < katrin)
chk("T2 laboratory (mp, 2026 mixings): m_beta = %.5f eV, m_bbeta interval "
    "[%.5f, %.5f] eV under measured mixing; the model O(2) envelope is "
    "EXACT [%.5f, %.5f] eV (bb linear in the booked s13 range [%s, %s] - "
    "the 201-point grid of V305 is replaced by its exact endpoints); the "
    "envelope edge sits UNDER the KamLAND-Zen mass-band edge 0.036 eV "
    "(NME-dependent, band recorded); m_beta max %.5f eV clears KATRIN "
    "0.45 eV"
    % (meas_beta, meas_lo, meas_hi, env_lo, env_hi, o2[0], o2[1], bmax), t2)

# ---------------------------------------------------------------------------
# T3 the window in exact arithmetic at both ceilings
# ---------------------------------------------------------------------------
rmin_t = S17 / ceil_t - 1
rmin_c = S17 / ceil_c - 1
data["window"] = {"r_min_tight": float(rmin_t),
                  "r_min_conservative": float(rmin_c),
                  "r_atm_in_window_config": bool(rmin_t < r_atm_c),
                  "r_atm_in_window_2026": bool(rmin_t < r_atm_26
                                               and rmin_c < r_atm_26),
                  "edge_r2_in_window": bool(rmin_t < 2),
                  "paper_width_claim_1p72_endpoint": float(rmin_t + 1.72)}
t3 = (abs(rmin_t - mp.mpf("1.2781")) < 1e-3 and rmin_c < r_atm_c
      and rmin_t < r_atm_c and rmin_t < 2)
chk("T3 window (exact): r_min = S17/ceiling - 1 = %.4f (0.0642, the printed "
    "1.278) and %.4f (0.077); r_atm (config %.4f AND 2026 %.4f) and the "
    "onset edge r* = 2 all sit INSIDE at both ceilings; the paper's booked "
    "width 1.72 ends the window at %.3f"
    % (rmin_t, rmin_c, r_atm_c, r_atm_26, rmin_t + 1.72), t3)

# ---------------------------------------------------------------------------
ok_all = all(c["pass"] for c in checks)
if excluded_edge_t or excluded_edge_c:
    status, ok = "EDGE-EXCLUDED-BY-CEILING", True
elif ok_all:
    status, ok = "O2-CONTACTS-CERTIFIED", True
else:
    status, ok = "CONTACTS-BROKEN", False

out = {"id": "V413_o2_edge_exact_recontact", "tier": 2,
       "property": "the O2 falsifiable contacts recomputed in mpmath dps 30 "
                   "and re-scored at dated PDG-2026 pins against BOTH "
                   "cosmological ceilings - drift recorded, zero dials",
       "status": status, "pass": bool(ok), "data": data, "checks": checks}
resdir = os.path.join(HERE, "results")
os.makedirs(resdir, exist_ok=True)
with open(os.path.join(resdir, "v413_o2_edge_exact_recontact.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=str)
log(status)
sys.exit(0 if ok else 1)
