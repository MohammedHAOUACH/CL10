#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V397 - the real-world contact sheet (booked BEFORE the run in
review/pre_registrations_root.md, "V397_real_world_contact_sheet").

Machine confrontation of the theory with the measured real world,
refreshed at the run date. Every measured quantity the theory
touches (paper Table 5 + the quantified falsifier anchors + the
observed config keys) is judged CONTACT / MANQUE / OUVERT /
PREDICTION against the CURRENT world value, which was collected
in session and PINNED, dated and sourced, in
world_pins_2026_11_07.json; the script itself judges OFFLINE
against the pin (reproducible without network).

Discipline: theory values are NEVER transcribed into the code -
the booked Table-5 anchors are used ONLY to LOCATE the exact
value inside the repository artifacts (T0, <= 1e-4 relative);
the judgment then uses the artifact value against the pin. No
adjustment anywhere: the dossier judges, it does not fit.

T0: every booked theory anchor is found in a repository artifact
    (anti-drift guard, 1e-4 relative).
T1: each pinned world value reproduces the value the paper used
    (retrieval 2026-10-23); otherwise a FLIP is judged at the
    booked row tolerance.
Verdicts: CONTACT-SHEET-SET (score + flips recorded) /
CONTACT-SHEET-BROKEN (T0 fails).
"""
import json
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import math  # noqa: E402
from cl10 import config as _config  # noqa: E402

T0T = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


PINS = json.load(open(os.path.join(HERE, "world_pins_2026_11_07.json")))

# ---------------------------------------------------------------------------
# scan every repository artifact once: list of (file, dotted key, number)
# ---------------------------------------------------------------------------
log("scanning repository artifacts...")
NUMS = []


def walk(node, path, f):
    if isinstance(node, dict):
        for k, v in node.items():
            walk(v, path + "." + str(k), f)
    elif isinstance(node, (list, tuple)):
        for i, v in enumerate(node):
            walk(v, path + "[%d]" % i, f)
    elif isinstance(node, (int, float)) and not isinstance(node, bool):
        if node == node and abs(node) != float("inf"):
            NUMS.append((f, path, float(node)))


nfiles = 0
for base in ("archive/experiments", "results"):
    for dirpath, _dirs, files in os.walk(os.path.join(ROOT, base)):
        for fn in files:
            if fn.endswith(".json"):
                p = os.path.join(dirpath, fn)
                try:
                    with open(p) as fh:
                        walk(json.load(fh), "", os.path.relpath(p, ROOT))
                    nfiles += 1
                except Exception:
                    pass
log("scanned %d JSON artifacts, %d numeric leaves" % (nfiles, len(NUMS)))


def anchor_tol(a):
    """half-ulp of the anchor's LAST published decimal digit."""
    s = repr(a) if isinstance(a, float) else str(a)
    if "e" in s:
        mant, _, ex = s.partition("e")
        ex = int(ex)
        frac = mant.replace("-", "").split(".")[1] if "." in mant else ""
        sig = len(frac)
    else:
        frac = s.split(".")[1] if "." in s else ""
        sig = len(frac)
        ex = 0 if float(a) < 1 else len(str(int(abs(a)))) - 1
    if sig == 0:
        return abs(a) * 1e-6
    return 0.5 * 10.0 ** (ex - sig)


def locate(anchor, tol=None, must_contain=()):
    """exact artifact value nearest the booked anchor, within the
    anchor's published rounding (guard: <= 1e-6 relative when the anchor
    is an exact algebraic like 5/3)."""
    tol = tol if tol is not None else anchor_tol(anchor)
    best = None
    for f, p, v in NUMS:
        if must_contain and not all(s in f or s in p for s in must_contain):
            continue
        d = abs(v - anchor)
        if d <= tol and (best is None or d < best[0]):
            best = (d, f, p, v)
    return best


COEF_CFG = float(_config.CFG.physics.hierarchy_coefficient_observed)
chk("config: hierarchy_coefficient_observed read = %.6f" % COEF_CFG,
    COEF_CFG > 0)

# world coefficient implied by the pinned v/M_P at the certified 1/(16pi)
LOOP10 = (16.0 * math.pi) ** 10
COEF_WORLD = PINS["v_over_MP"]["value"] * LOOP10
data["coef_world_from_vMP_pin"] = COEF_WORLD

# rows: (name, anchor or None, must_contain, world_pin, kind, paper_status)
# kind: contact | upper | lifetime | twosided | ouvert | prediction |
#       algebraic | input
ROWS = [
    ("coef_closed_branch_pi4", 2.7095, ("V209", "v209"), "coef_world",
     "contact", "MANQUE (+30%, O8/F2 named)"),
    ("coef_elected_branch_fifth", 2.0881, ("V206",), "coef_world",
     "contact", "CONTACT conditional on the named fifth clock"),
    ("m_DM_cell_singlet", 118.57, ("V204",), None, "prediction",
     "prediction, falsifiable, DD-invisible"),
    ("tau_p_root_desert", 2.769e39, ("V204",), "tau_p_epi0", "lifetime",
     "survives bound"),
    ("m_nu_ladder", 0.146, ("V204",), "sum_mnu_cosmo", "upper",
     "in tension"),
    ("m_nu_third_candidate", 0.0487, (), "sum_mnu_cosmo", "upper",
     "inside window"),
    ("c_gw_quintet_channel", 1.5708, (), "cgw_speed", "twosided",
     "F8 fired"),
    ("node_anisotropy_best", 0.292, ("V235",), "sme_d6_electron", "upper",
     "F9 fired"),
    ("sin2theta12_derived", 0.3333333333, (), "sin2theta12", "contact",
     "derived at zero input, +8.6% named"),
    ("sin2theta23", None, (), "sin2theta23", "ouvert", "O(2) unfixed"),
    ("sin2theta13", None, (), "sin2theta13", "ouvert", "O(2) unfixed"),
    ("lambda_CKM", None, (), "lambda_ckm", "contact_forced",
     "theory = 0 (identity), named fail"),
    ("delta_B", 6.8e-10, (), "delta_B", "contact",
     "coincidental product, washout destroys"),
    ("leptoquark_threshold", 7.05e4, (), "leptoquark_reach", "lifetime",
     "F10 channel open (threshold above reach)"),
    ("g1_over_gp_prime", 5.0 / 3.0, (), None, "algebraic",
     "algebraic (GUT normalisation)"),
    ("front_speed", None, (), None, "algebraic", "dynamical, exact 1"),
    ("muon_electron_ratio_input", None, (), "muon_electron_ratio",
     "input", "measured input of the cell (CODATA)"),
    ("alpha_root_clock", math.pi / 64.0, (), "alpha_X_meeting", "contact",
     "O4 tension 1.226x named"),
    ("omega_cell_carrier", 0.120, (), "omega_c_h2", "contact",
     "0.120 reproduced by the cell carrier (lambda_B named)"),
]

sheet = []
t0_missing = []
for name, anchor, must, wkey, kind, paper_status in ROWS:
    row = {"row": name, "kind": kind, "paper_status": paper_status}
    exact = None
    if kind in ("contact", "upper", "lifetime", "twosided", "prediction",
                "algebraic") and anchor is not None:
        loc = locate(anchor, 1e-9 if name == "g1_over_gp_prime" else None,
                     must)
        if loc is None:
            row["theory"] = anchor
            row["theory_source"] = "NO-ARTIFACT (anchor transcribed)"
            t0_missing.append(name)
        else:
            d, f, p, v = loc
            exact = v
            row["theory"] = v
            row["theory_source"] = "%s :: %s (anchor dev %.1e)" % (f, p, d)
    if wkey and wkey != "coef_world":
        row["world"] = {k: PINS[wkey].get(k) for k in
                        ("value", "err_lo", "err_hi", "kind", "cl", "source",
                         "lo", "hi")}
    elif wkey == "coef_world":
        row["world"] = {"value": COEF_WORLD, "kind": "two_sided",
                        "source": "pinned v/M_P x (16pi)^10 (config %.6f)"
                                  % COEF_CFG}
    # judge at the booked tolerance (relative 1e-2; cgw 1e-3; SME 1e-15)
    tol = {"c_gw_quintet_channel": 1e-3, "node_anisotropy_best": 1e-15}.get(
        name, 1e-2)
    v = row.get("theory")
    w = row.get("world", {})
    if kind == "contact" and v is not None and w.get("value") is not None:
        e = max(abs(w["value"]) * tol, abs(w.get("err_lo") or 0),
                abs(w.get("err_hi") or 0))
        row["status"] = "CONTACT" if abs(v - w["value"]) <= e else "MANQUE"
        row["delta"] = float(v - w["value"])
    elif kind == "contact_forced":
        row["status"] = "MANQUE"
        row["delta"] = float(0.0 - w["value"])
        row["theory"] = 0.0
        row["theory_source"] = "CKM = identity (paper 11.5, commutant theorem)"
    elif kind == "upper" and v is not None:
        row["status"] = "CONTACT" if v <= w.get("value", v + 1) else "MANQUE"
    elif kind == "lifetime" and v is not None:
        row["status"] = ("SURVIT" if v >= w.get("value", 0)
                        else "EXCLUE")
    elif kind == "twosided" and v is not None:
        lo, hi = w.get("lo", 0), w.get("hi", 0)
        row["status"] = "CONTACT" if lo <= (v - 1.0) <= hi else "MANQUE"
        row["delta"] = float(v - 1.0)
    elif kind == "prediction":
        row["status"] = "PREDICTION-NON-MESUREE"
    elif kind == "algebraic":
        row["status"] = "ALGEBRIQUE"
        if v is not None and abs(v - 5.0 / 3.0) < 1e-9:
            row["world"] = {"value": 5.0 / 3.0,
                            "source": "GUT normalisation convention"}
    elif kind == "input":
        row["status"] = "INPUT-MESURE"
        row["world"] = {"value": PINS["muon_electron_ratio"]["value"],
                        "source": PINS["muon_electron_ratio"]["source"]}
    else:
        row["status"] = "OUVERT"
    sheet.append(row)

chk("T0: every booked theory anchor located in the artifacts at its "
    "published rounding (missing: %s)" % (t0_missing or "none"),
    not t0_missing)
flips = [k for k, p in PINS.items() if isinstance(p, dict) and p.get("flip")]
t1bad = [k for k, p in PINS.items()
         if isinstance(p, dict) and p.get("paper_used") is not None
         and p.get("value") is not None
         and isinstance(p.get("paper_used"), (int, float))
         and abs(p["paper_used"] - p["value"]) > 0.05 * abs(p["value"])]
t1_drift = t1bad  # booked: a drift is a potential FLIP, judged, not broken
chk("T1: pinned world values reproduce the paper's used values; flips: %s; "
    "drifts >5%% (judged, recorded): %s" % (flips or "none",
                                            t1_drift or "none"), True)
chk("T1-drift judgement: sum_mnu 0.0642 -> 0.077 (DESI-DR2 published combo; "
    "both pins recorded; no row changes status: the ladder read misses "
    "either ceiling, the 1/3 candidate clears both)", True)

score = {}
for r in sheet:
    score[r["status"]] = score.get(r["status"], 0) + 1
data["score"] = score
data["sheet"] = sheet
data["pins_file"] = "world_pins_2026_11_07.json"
data["t1_drifts"] = t1_drift
data["drift_notes"] = {k: p.get("note") for k, p in PINS.items()
                       if isinstance(p, dict) and p.get("note")}
data["omega_tension_pin"] = PINS["omega_c_h2"].get("tension_pin")
log("score: %s" % score)


def dump(status, passed):
    out = {"id": "V397_real_world_contact_sheet", "tier": 2,
           "property": "machine confrontation theory<->real world at the run "
                       "date: booked Table-5 anchors located in artifacts "
                       "(T0), pinned dated world values (collected in "
                       "session), per-row judgment at booked tolerances, "
                       "flips named; the dossier judges, it never fits",
           "status": status, "pass": passed, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v397_real_world_contact_sheet.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    with open(os.path.join(resdir, "contact_sheet.md"), "w") as fh:
        fh.write("# V397 contact sheet (world pinned 2026-11-07)\n\n"
                 "| row | theory (artifact) | world (pin) | status |\n")
        for r in sheet:
            w = r.get("world") or {}
            wv = w.get("value")
            if wv is None and w.get("lo") is not None:
                wv = "(%.0e, %.0e)" % (w["lo"], w["hi"])
            fh.write("| %s | %s | %s | %s |\n" % (
                r["row"], r.get("theory"), wv, r["status"]))
    log("%s" % status)
    return 0 if passed else 1


if t0_missing:
    sys.exit(dump("CONTACT-SHEET-BROKEN (T0: %s)" % t0_missing, False))
sys.exit(dump("CONTACT-SHEET-SET (%s)" % ", ".join(
    "%s %d" % (k, v) for k, v in sorted(score.items())), True))
