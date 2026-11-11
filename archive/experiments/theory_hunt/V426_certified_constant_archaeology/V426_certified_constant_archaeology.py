#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V426 - global archaeology of certified constants (booked BEFORE
the run in review/pre_registrations_root.md,
"V426_certified_constant_archaeology"; tier 1; category theory_hunt;
campaign "ingredient", handle 1).

Question: does the corpus ALREADY contain the intricated certified
data? Every PASS dossier's data blob and check sentences are parsed
for decimal numbers (provenance dossier+json-path kept), filtered by
BOOKED rules, and scanned against the five OPEN decimal targets read
verbatim from the V419 artifact, at relative tolerance 1e-9, in
three bounded levels: (i) singles (all values); (ii) pairs product
and ratio over TIER-A values (numbers PRINTED in check sentences,
i.e. number_audit-gated) of the O8 arc (root_rebuild,
scales_loopfactor, couplings_unification + the booked mu-supply /
contact dossier ids), cap 10000 values, booked chance <= 1e-2;
(iii) triples a*b/c over a core list of engine constants (booked
dossier list), cap 600 values, booked chance <= 2e-2.

Exclusions BOOKED: the five targets and their obvious products and
rational powers (p <= 3, 1/p), the COEF config family, LOOP and
1/LOOP, the certified leaf 0.9898678167368703, integers,
powers of ten, counts. A hit opens the booked non-coincidence
tribunal (independent re-derivation + named physical channel) -
NEVER a claim.

Decisions: ARCHAEO-HIT-<target> / ARCHAEO-NO-RELATION (fortress
consigned: the corpus's certified data alone does not read the five
targets - the handle demands NEW certified data or the
theorem-pinned family; OPEN, never tuned).
"""
import glob
import json
import math
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import config as _config  # noqa: E402

os.environ.setdefault("CL10_BACKEND", "numpy")

mp.mp.dps = 40
checks = []
data = {}


def log(msg):
    print("%s" % msg, flush=True)


def chk(text, ok):
    checks.append({"name": text, "ok": bool(ok)})
    log("%s %s" % ("OK " if ok else "FAIL", text))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V426_certified_constant_archaeology", "tier": 1,
           "property": "global archaeology of every certified decimal "
                       "in every PASS dossier of the corpus vs the "
                       "five OPEN targets at 1e-9, singles/pairs/"
                       "triples with booked caps and chances - does "
                       "the intricated certified data already exist?",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v426_certified_constant_archaeology.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- T0: targets verbatim from the V419 artifact ----------------
v419 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V419_golden_cell_constant_archaeology", "results",
    "v419_golden_cell_constant_archaeology.json")))
TARGETS = {}
for k, v in v419["data"]["targets"].items():
    if v[1] == "OPEN":
        TARGETS[k] = mp.mpf(v[0])
if not chk("T0: the five OPEN targets read verbatim from the V419 "
           "artifact (%s)" % sorted(TARGETS), len(TARGETS) == 5):
    dump("BROKEN", False)
    sys.exit(0)
data["targets"] = {k: mp.nstr(v, 20) for k, v in TARGETS.items()}

COEF = mp.mpf(repr(float(_config.CFG.physics.hierarchy_coefficient_observed)))
LOOP = mp.mpf(1) / (16 * mp.pi)
LEAF = mp.mpf("0.9898678167368703")
EXCL_BASE = list(TARGETS.values()) + [COEF, COEF / 3, LOOP, 1 / LOOP,
                                      LEAF, mp.mpf("3.0"), mp.mpf("2.0")]
EXCL = []
for e in EXCL_BASE:
    for p in (1, 2, 3, 0.5):
        try:
            EXCL.append(e ** p if p != int(p) else e ** int(p))
        except Exception:
            pass
        EXCL.append(e ** int(p))
    EXCL.append(1 / e)


def is_excluded(v):
    if v == int(v) and abs(v) < 10 ** 9:
        return True
    m = abs(mp.log10(abs(v)))
    if abs(m - round(m)) < 1e-12:
        return True
    av = abs(v)
    for e in EXCL:
        if e == 0:
            continue
        if abs(av - abs(e)) <= mp.mpf("1e-12") * abs(e):
            return True
    return False


# ---------------- extraction ----------------
NUMRE = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+\.\d*")
vals = {}     # value-str -> dict(v, tier, dossier, path, n)
O8CATS = ("root_rebuild", "scales_loopfactor", "couplings_unification")
O8IDS = {"V305", "V309", "V310", "V319", "V325", "V326", "V333", "V335"}


def walk(node, path, did, tier_default):
    if isinstance(node, dict):
        for k, v in node.items():
            walk(v, path + "/" + str(k), did, tier_default)
    elif isinstance(node, list):
        for i, v in enumerate(node):
            walk(v, path + "/%d" % i, did, tier_default)
    elif isinstance(node, bool):
        pass
    elif isinstance(node, (int, float)):
        if isinstance(node, int):
            return
        if node != 0 and 1e-6 <= abs(node) < 1e8:
            add(mp.mpf(repr(node)), tier_default, did, path)
    elif isinstance(node, str):
        for m in NUMRE.finditer(node):
            s = m.group(0)
            try:
                v = mp.mpf(s)
            except Exception:
                continue
            if v != 0 and 1e-6 <= abs(v) < 1e8:
                add(v, tier_default, did, path)


def add(v, tier, did, path):
    if is_excluded(v):
        return
    key = mp.nstr(v, 17)
    r = vals.get(key)
    if r is None:
        vals[key] = {"v": v, "tier": tier, "dossier": did,
                     "path": path, "n": 1}
    else:
        r["n"] += 1
        if tier == "A":
            r["tier"] = "A"


n_json = 0
for jp in sorted(glob.glob(os.path.join(ROOT, "archive", "experiments",
                                        "*", "*", "results", "*.json"))):
    try:
        d = json.load(open(jp))
    except Exception:
        continue
    if not d.get("pass"):
        continue
    did = d.get("id") or jp.split("/")[-3]
    n_json += 1
    tier_a = set()
    for c in d.get("checks", []):
        nm = c["name"] if isinstance(c, dict) else str(c)
        tier_a |= set(NUMRE.findall(nm))
    for s in tier_a:
        try:
            v = mp.mpf(s)
            if v != 0 and 1e-6 <= abs(v) < 1e8:
                add(v, "A", did, "checks")
        except Exception:
            pass
    walk(d.get("data", {}), "data", did, "B")
data["n_pass_dossiers"] = n_json
data["n_distinct_values"] = len(vals)
log("T0: %d PASS dossiers parsed, %d distinct kept values"
    % (n_json, len(vals)))
if not chk("T0: extraction produced a non-trivial value set (%d)"
           % len(vals), len(vals) >= 20000):
    dump("BROKEN", False)
    sys.exit(0)


CATMAP = {}
for g in glob.glob(os.path.join(ROOT, "archive", "experiments", "*",
                                "V*")):
    if os.path.isdir(g):
        CATMAP[os.path.basename(g).split("_")[0]] = g.split("/")[-2]


def in_o8(did):
    p = did.split("_")[0]
    return CATMAP.get(p) in O8CATS or p in O8IDS


def bisect_mpf(a, x):
    lo, hi = 0, len(a)
    while lo < hi:
        m = (lo + hi) // 2
        if a[m] < x:
            lo = m + 1
        else:
            hi = m
    return lo


# ---------------- level (i): singles ----------------
allv = sorted(vals.values(), key=lambda r: r["v"])
vs = [r["v"] for r in allv]
hits = {"singles": [], "pairs": [], "triples": []}
for tk, t in TARGETS.items():
    w = mp.mpf("1e-9") * abs(t)
    lo, hi = t - w, t + w
    i = bisect_mpf(vs, lo)
    j = bisect_mpf(vs, hi)
    for r in allv[i:j]:
        hits["singles"].append({
            "target": tk, "value": mp.nstr(r["v"], 20),
            "rel_dev": mp.nstr(abs(r["v"] - t) / abs(t), 6),
            "tier": r["tier"], "dossier": r["dossier"],
            "path": r["path"], "n_occ": r["n"]})


# ---------------- level (ii): pairs (O8 arc, tier A, cap 10000) -----------
o8A = [r for r in vals.values() if r["tier"] == "A" and in_o8(r["dossier"])]
pos = [r for r in o8A if r["v"] > 0]
pos.sort(key=lambda r: abs(mp.log(r["v"])))
data["n_o8_tierA"] = len(o8A)
CAP2 = 10000
o8A = pos[:CAP2]
data["pair_cap_used"] = CAP2
Lv = [(float(mp.log(r["v"])), r) for r in o8A]
Lv.sort()
Ls = [e[0] for e in Lv]
NP = len(Ls)


def bisect_f(a, x):
    import bisect
    return bisect.bisect_left(a, x)


def pair_rec(op, tk, ra, rb):
    return {"target": tk, "op": op,
            "a": mp.nstr(ra["v"], 20), "a_dossier": ra["dossier"],
            "a_path": ra["path"],
            "b": mp.nstr(rb["v"], 20), "b_dossier": rb["dossier"],
            "b_path": rb["path"]}


for tk, t in TARGETS.items():
    lt = math.log(float(abs(t)))
    w = 1e-9  # log-window (relative tol on the value)
    for i in range(NP):
        li = Ls[i]
        # product: lj in [lt-li-w, lt-li+w]
        a = bisect_f(Ls, lt - li - w)
        b = bisect_f(Ls, lt - li + w)
        for j in range(a, b):
            if j <= i:
                continue
            hits["pairs"].append(pair_rec("product", tk, Lv[i][1],
                                          Lv[j][1]))
        # ratio: lj = li - (lt +- w)  => v_i / v_j = t
        a = bisect_f(Ls, li - lt - w)
        b = bisect_f(Ls, li - lt + w)
        for j in range(a, b):
            if j == i:
                continue
            hits["pairs"].append(pair_rec("ratio", tk, Lv[i][1],
                                          Lv[j][1]))


# ---------------- level (iii): triples a*b/c (core cap 600) -------
CORE_IDS = ["V206", "V209", "V309", "V325", "V335", "V404", "V405",
            "V407", "V417", "V419", "V420", "V421", "V422", "V423",
            "V424", "V425"]
core = []
for r in vals.values():
    did = r["dossier"].split("_")[0]
    if did in CORE_IDS and r["tier"] == "A" and r["v"] > 0:
        core.append(r)
core.sort(key=lambda r: abs(mp.log(r["v"])))
CAP3 = 600
core = core[:CAP3]
data["core_used"] = len(core)
import bisect as _bs
import numpy as _np
L3 = _np.array([float(mp.log(r["v"])) for r in core])
S = _np.sort(_np.add.outer(L3, L3).ravel())
for tk, t in TARGETS.items():
    lt = math.log(float(abs(t)))
    for ci in range(len(core)):
        lc = L3[ci]
        a = _np.searchsorted(S, lt + lc - 1e-9)
        b = _np.searchsorted(S, lt + lc + 1e-9)
        for k in range(a, b):
            hits["triples"].append({
                "target": tk, "op": "a*b/c", "c": mp.nstr(core[ci]["v"], 20),
                "c_dossier": core[ci]["dossier"], "pair_sum_index": int(k),
                "note": "pair (a,b) recoverable from the core list"})
for lvl in hits:
    data["n_hits_" + lvl] = len(hits[lvl])
    data["hits_" + lvl] = hits[lvl][:200]
    log("%s hits: %d" % (lvl, len(hits[lvl])))

# ---------------- verdict ----------------
data["chances_booked"] = {
    "singles": "n_values x 2e-9 per target ~ 1e-2",
    "pairs": "cap 10000 -> 1e8 pairs x ~1e-10 density <= 1e-2",
    "triples": "cap 600 -> 2.2e8 x ~1e-10 <= 2e-2",
    "total": "<= 5e-2"}
nhit = sum(len(h) for h in hits.values())
if nhit:
    chk("VERDICT: ARCHAEO-HIT - %d candidate coincidences at 1e-9 in "
        "the corpus's own certified data (provenance consigned); the "
        "booked follow-up is OBLIGATORY before any claim: "
        "non-coincidence tribunal = independent re-derivation + named "
        "physical channel" % nhit, True)
    dump("ARCHAEO-HIT", True)
    sys.exit(0)
chk("VERDICT: ARCHAEO-NO-RELATION - the certified data of the whole "
    "corpus, alone, in pairs and in bounded triples, does not read "
    "the five OPEN targets at 1e-9 (chances booked <= 5e-2 total): "
    "the 'intricated data' handle demands data that DOES NOT YET "
    "EXIST in the corpus - the remaining named handles stand: a NEW "
    "certified structure/data input, or the theorem-pinned family; "
    "consigned OPEN, never tuned", True)
data["next"] = ("the ingredient is not hidden in the corpus; it is "
                "either new certified data (new theorem/computation "
                "input) or a theorem-pinned continuous family; the "
                "two handles are now both attacked: crossing products "
                "(V423-V425) and corpus-wide data archaeology (this "
                "dossier) - consigned")
dump("ARCHAEO-NO-RELATION", True)
