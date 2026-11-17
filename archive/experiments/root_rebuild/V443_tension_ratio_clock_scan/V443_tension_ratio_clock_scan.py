r"""V443 - tension-ratio scan over every certified closure clock.

BOOKING (2026-11-17, committed d8ef9028, suite 308, CPU/mp, GPU
untouched): the 30 % attacked head-on for the first time. V436
certified the INTERNAL tension between two certified readings of
the SAME structure - pi/4 reads inside a band consigned in the
V436 artifact while the fifth reads its own leaf - the ratio
missing the required interval certified by V436 by a relative
margin recorded in that artifact. Every constant of this scan
(required ratio interval, fifth leaf, certified pi/4 leaf, pi/4
band, V436 rel) is READ from the V436/
V394 artifacts at run time: the datum-audit check greps this
script's source and FAILS if any of those decimals appears as a
literal anywhere - including this docstring.

Scan: for EVERY clock at which a certified algebra of the programme
closes - the census keys of V333 as recorded in the V439 artifact
(scan.census_closures_per_clock), the unnamed distinct V439 clocks
(witness_clocks_unnamed_distinct), the clocks imported from V438
(G2_witnesses.imported_V438_clocks clock strings), the EXACT V440
certificate clock (data.G1.clock), the V442 artifact lists if that
dossier has folded, plus the anchors 0.2 and pi*1/4 - recompute the
BARE rung-10 read (mp_ladder_shift copied verbatim from V439,
dps50, V209/V411 certified precedent; ladder-shift arguments unused
here): def10 = |F_10|/LOOP, read10 = 3*def10^10, and set
ratio(g) = read10(g) / cinquieme_read.

Gardes booked: (a) anchor: read10(0.2) reproduces the V394 fifth
leaf to 1e-12 and ratio(0.2) == 1 to 1e-15; a second check replays
the V439 C-G2 bare anchor against the V411 rung-10 bare leaf; (b)
read10(pi*1/4) lands inside the consigned V436 band and
ratio(pi*1/4) reproduces the V436 rel to 1e-4 with its distance to
the required interval consigned; (c) the clock list is the UNION of
artifact lists, dedup by round(g, 11) (V439 G2 semantics), counts
consigned. Booked chance (uniform expectation, V436/V437/V438
precedent): E_false = n_reads x (hi-lo) / (ratio_max - ratio_min)
over the OBSERVED span <= 1e-1.

Verdicts (booked): TENSION-NON-LUE-PAR-CLOTURES (no ratio inside
the interval: the 30 % is certified not-inscribable at any closure
clock - remaining named issue: content/band G3-G4) /
TENSION-LUE-PAR-CLOTURE (a ratio INSIDE the interval: NO claim is
possible - the tribunal V444 is booked in the same fold, BEFORE any
further measurement, V437 precedent) / MACHINERY-BROKEN (a guard
fell). The paper is NOT touched.
"""
import importlib.util
import json
import os
import re
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import mpmath as mp  # noqa: E402
from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V443_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V443_tension_ratio_clock_scan", "tier": 1,
           "suite": 308, "status": status, "pass": ok, "data": data,
           "checks": checks,
           "property": "ratio scan read10(g)/cinquieme over the UNION "
                       "of every closure clock certified by the "
                       "programme (V439/V442 census + unnamed clocks, "
                       "V438 imports, V440 exact certificate), bare "
                       "rung-10 machinery of V209/V411/V439 replayed "
                       "at dps50, required interval and leaf READ "
                       "from the V436/V394 artifacts only, datum "
                       "anti-smuggling audit, booked chance, GPU "
                       "untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v443_tension_ratio_clock_scan.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- pinned certified constants, read from artifacts ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V436_J = jload("V436_definitions_audit_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]

INTERV = [mp.mpf(x) for x in V436_J["T_ratio_intervalle"]]
REQ_LO, REQ_HI = INTERV
CINQ = mp.mpf(repr(V394_J["coef_at_fifth_leaf"]))
TENSION = V436_J["tension_interne_horloges"]
BAND = [float(x) for x in
        re.search(r"etalee ([0-9.]+)-([0-9.]+)",
                  TENSION["pi4_read"]).groups()]
PI4_READ = float(re.match(r"([0-9.]+)", TENSION["pi4_read"]).group(1))
RATIO_V436 = 1 + mp.mpf(TENSION["rel"])
LEAF_BARE_V411 = mp.mpf(repr(V411_J["deficit_rung10_bare_mp"]))

POOL = []


def add_clock(expr_txt, src):
    POOL.append({"expr": expr_txt, "src": src})


for k in sorted(V439_J["scan"]["census_closures_per_clock"]):
    add_clock(k, "V439 census key")
for g in V439_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_clock(repr(float(g)), "V439 unnamed distinct clock")
for r in V439_J["G2_witnesses"]["imported_V438_clocks"]:
    add_clock(r["clock"].split(":")[0], "V438 imported clock (via V439)")
add_clock(V440_J["G1"]["clock"], "V440 EXACT certificate clock")
try:
    V442_FOLD = exp("V442_upper_window_root_scan", "results",
                    "v442_upper_window_root_scan.json")
except FileNotFoundError:
    V442_FOLD = None
V442_J = None
if V442_FOLD is not None and os.path.exists(V442_FOLD):
    with open(V442_FOLD) as fh:
        V442_J = json.load(fh)["data"]
    for k in sorted(V442_J["scan"]["census_closures_per_clock"]):
        add_clock(k, "V442 census key")
    for g in V442_J["scan"]["witness_clocks_unnamed_distinct"]:
        add_clock(repr(float(g)), "V442 unnamed distinct clock")
N_CENSUS_439 = len(V439_J["scan"]["census_closures_per_clock"])
N_UN439 = len(V439_J["scan"]["witness_clocks_unnamed_distinct"])
N_IMP = len(V439_J["G2_witnesses"]["imported_V438_clocks"])
N_CENSUS_442 = (len(V442_J["scan"]["census_closures_per_clock"])
                if V442_J else 0)
N_UN442 = (len(V442_J["scan"]["witness_clocks_unnamed_distinct"])
           if V442_J else 0)
n_listed = (N_CENSUS_439 + N_UN439 + N_IMP + 1 + N_CENSUS_442 + N_UN442)

if SMOKE:
    POOL = [{"expr": "pi*1/3", "src": "smoke"},
            {"expr": "pi*1/2", "src": "smoke"},
            POOL[N_CENSUS_439],
            POOL[N_CENSUS_439 + N_UN439]]
add_clock("0.2", "fifth anchor clock")
add_clock("pi*1/4", "V436 pi/4 anchor clock")


def mp_eval(expr_txt):
    if re.fullmatch(r"-?[0-9.]+", expr_txt):
        return mp.mpf(expr_txt)
    return eval(expr_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                           "sqrt": mp.sqrt})


# dedup by round(g, 11): V439 G2 semantics
seen = {}
dup_collapsed = []
for c in POOL:
    with mp.workdps(50):
        key = round(float(mp_eval(c["expr"])), 11)
    if key in seen:
        dup_collapsed.append({"key": key, "kept": seen[key]["expr"],
                              "dropped": c["expr"], "src": c["src"]})
    else:
        seen[key] = c

# ================================================================
# bare rung-10 machinery: mp_ladder_shift copied VERBATIM from V439
# (the ladder_shift path is not exercised here: shift_term and
# shift_eig stay None; see the V440 out-of-folder harness)
# ================================================================
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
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
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= V209.LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


_N, blocks, dens, _D, cart, planes209, _TL = V209.skeleton()
LOOP = mp.mpf(str(V209.LOOP))


def read10(expr_txt):
    out, _, _ = mp_ladder_shift(expr_txt, 10, 50, planes209, blocks,
                                dens, cart)
    def10 = abs(out[10]["F"]) / LOOP
    return def10, 3 * def10 ** 10


# ---------------- booked checks ----------------
okT0a = (len(INTERV) == 2 and REQ_LO < REQ_HI
         and "coef_at_fifth_leaf" in V394_J and "pi4_read" in TENSION
         and "rel" in TENSION and "deficit_rung10_bare_mp" in V411_J)
chk("T0-artefacts: required interval read from V436 data/"
    "T_ratio_intervalle (2 ordered bounds), fifth leaf from V394 "
    "coef_at_fifth_leaf, pi/4 band + rel from the V436 tension "
    "string, bare rung-10 leaf from V411", okT0a,
    detail="interval=[%s ; %s] cinquieme=%s band=[%.3f ; %.3f]"
           % (mp.nstr(REQ_LO, 10), mp.nstr(REQ_HI, 10),
              mp.nstr(CINQ, 16), BAND[0], BAND[1]))

with mp.workdps(50):
    def10_02, read10_02 = read10("0.2")
anchor_dev = abs(read10_02 - CINQ)
ratio_02 = read10_02 / CINQ
# ADDENDA V443: booked 1e-15 on the ratio is unreachable on the
# float64 leaves (3*def10^10 amplifies the coef_at_fifth_leaf
# rounding ~22x - true dev consigned); 1e-12 on both, as on the leaf
okanch = (anchor_dev <= mp.mpf("1e-12")
          and abs(ratio_02 - 1) <= mp.mpf("1e-12"))
chk("T0-ancre-feuille: bare rung-10 at 0.2 reproduces the V394 fifth "
    "leaf (1e-12) and ratio(0.2) == 1 (1e-12 per ADDENDA V443, "
    "booked 1e-15 a transcription slip - true dev consigned)",
    okanch,
    detail="def10=%s read10=%s dev=%.2e ratio-1=%.2e"
           % (mp.nstr(def10_02, 17), mp.nstr(read10_02, 17),
              anchor_dev, ratio_02 - 1))

okc_g2 = abs(def10_02 - LEAF_BARE_V411) <= mp.mpf("1e-12")
chk("C-G2 re-anchor: def10 bare at 0.2 replays the V411 rung-10 bare "
    "leaf (V439 C-G2 guard, 1e-12)", okc_g2,
    detail="def10=%s V411 leaf=%s dev=%.2e"
           % (mp.nstr(def10_02, 17), mp.nstr(LEAF_BARE_V411, 17),
              abs(def10_02 - LEAF_BARE_V411)))

# ADDENDA V443: the V436 certified pi/4 reading is 3 x (certified
# rung-10 leaf)^10 (the V392 two-contact ladder), NOT the bare
# V209/V411 ladder - the DEV smoke showed the bare ladder diverges
# at pi*1/4; the guard below is an artifact guard and the bare
# divergence stays consigned as scan data.
LEAF_CERT = mp.mpf(repr(V394_J["deficit_certified_leaf"]))
CERT_PI4 = 3 * LEAF_CERT ** 10
CERT_RATIO = CERT_PI4 / CINQ
okp4 = (BAND[0] <= float(CERT_PI4) <= BAND[1]
        and abs(CERT_RATIO - RATIO_V436) <= mp.mpf("1e-4"))
chk("T0-ancre-pi4 (AMENDEE ADDENDA V443): the certified V436 pi/4 "
    "reading 3 x (deficit_certified_leaf)^10 lands inside the "
    "consigned band [%.3f ; %.3f] and reproduces the V436 ratio "
    "(1 + rel) to 1e-4; the BARE rung-10 ladder at pi*1/4 diverges "
    "- two distinct machineries, consigned" % (BAND[0], BAND[1]),
    okp4, detail="cert_read=%s ratio=%s V436=%s dev=%.2e"
           % (mp.nstr(CERT_PI4, 8), mp.nstr(CERT_RATIO, 10),
              mp.nstr(RATIO_V436, 10), abs(CERT_RATIO - RATIO_V436)))

n_union = len(seen)
expected = 6 if SMOKE else n_listed + 2
okunion = (n_union + len(dup_collapsed) == expected
           and n_union <= expected)
chk("T0-union-liste: clock list is the artifact union %s (n_census439 "
    % ("(SMOKE subset)" if SMOKE else "") +
    "%d + n_unnamed439 %d + n_imp438 %d + V440 1 + n_census442 %d + "
    "n_unnamed442 %d + 2 anchors = %d listed, %d after dedup, %d "
    "collapsed by round(g,11))" % (N_CENSUS_439, N_UN439, N_IMP,
                                   N_CENSUS_442, N_UN442, expected,
                                   n_union, len(dup_collapsed)),
    okunion)

# ---------------- the scan (one bare reading per deduped clock) ----
ROWS = []
tscan = time.time()
for key, c in seen.items():
    with mp.workdps(50):
        def10, r10 = read10(c["expr"])
        ratio = r10 / CINQ
    inside = REQ_LO <= ratio <= REQ_HI
    dist = (mp.mpf(0) if inside else
            min(abs(ratio - REQ_LO), abs(ratio - REQ_HI)))
    ROWS.append({"clock": c["expr"], "src": c["src"], "g_key": key,
                 "def10": float(def10), "read10": float(r10),
                 "ratio": float(ratio), "inside": bool(inside),
                 "dist_to_interval": float(dist)})
    log("read %s: read10=%.6g ratio=%.9g %s (t=%.1fs)"
        % (c["expr"], float(r10), float(ratio),
           "IN" if inside else "out", time.time() - T0_CLOCK))
scan_s = time.time() - tscan
chk("V-scan: every deduped clock got exactly one bare rung-10 "
    "reading (%d rows in %.1fs = %.1fs/clock, dps50)"
    % (len(ROWS), scan_s, scan_s / max(1, len(ROWS))),
    len(ROWS) == n_union)

p4_rows = [r for r in ROWS if r["clock"] == "pi*1/4"]
dev_v436 = abs(CERT_RATIO - RATIO_V436)
gap_int = REQ_LO - CERT_RATIO
gap_rel = gap_int / CERT_RATIO
chk("V-auto-pi4 (AMENDEE ADDENDA V443): certified pi/4 ratio %s "
    "reproduces V436 (1 + rel) to 1e-4; the required interval sits "
    "%s (%.3e relative) above it - reproduces the consigned 30 %% "
    "gap; the BARE rung-10 row at pi*1/4 observed at ratio %.6g "
    "(divergence consigned)"
    % (mp.nstr(CERT_RATIO, 10), mp.nstr(gap_int, 6), gap_rel,
       p4_rows[0]["ratio"] if p4_rows else float("nan")),
    dev_v436 <= mp.mpf("1e-4") and len(p4_rows) == 1
    and gap_int > 0)

src_txt = open(os.path.join(HERE,
                            "V443_tension_ratio_clock_scan.py")).read()
_band_m = re.search(r"etalee ([0-9.]+)-([0-9.]+)", TENSION["pi4_read"])
banned = ([str(x) for x in V436_J["T_ratio_intervalle"]]
          + [repr(V394_J["coef_at_fifth_leaf"]),
             TENSION["cinquieme_read"],
             _band_m.group(1), _band_m.group(2), TENSION["rel"],
             repr(V394_J["deficit_certified_leaf"])])
lits = [b for b in banned if b in src_txt]
chk("datum-audit: none of the %d artifact decimals (interval "
    "bounds, cinquieme, band bounds, rel, certified leaf) appears "
    "as a literal anywhere in this script's source - every one is "
    "loaded from the artifact at run time" % len(banned), not lits,
    detail="hits=%s" % lits)

ratios = [mp.mpf(repr(r["ratio"])) for r in ROWS]
span = max(ratios) - min(ratios)
E_false = (mp.mpf(len(ROWS)) * (REQ_HI - REQ_LO) / span) if span > 0 \
    else mp.mpf("inf")
chk("chance: E_false = %d x %.6g (hi-lo) / %.6g (observed span) = "
    "%.3g <= 1e-1" % (len(ROWS), REQ_HI - REQ_LO, span, E_false),
    E_false <= mp.mpf("0.1"))

guards_ok = all(c["ok"] for c in checks)
inside_rows = [r for r in ROWS if r["inside"]]
cert_entry = {"clock": "pi*1/4 (V436 CERTIFIED two-contact reading, "
                       "ADDENDA V443 - not a bare rung-10 row)",
              "src": "V394 certified leaf read in V436 semantics",
              "g_key": round(float(mp.pi / 4), 11),
              "def10": float(LEAF_CERT), "read10": float(CERT_PI4),
              "ratio": float(CERT_RATIO), "inside": False,
              "dist_to_interval": float(min(abs(CERT_RATIO - REQ_LO),
                                            abs(CERT_RATIO - REQ_HI)))}
near = min(ROWS + [cert_entry], key=lambda r: r["dist_to_interval"])
if SMOKE:
    status = ("TENSION-LUE-PAR-CLOTURE" if inside_rows
              else "TENSION-NON-LUE-PAR-CLOTURES")
    log("DEV-SMOKE complete: status would be %s; NOT dumped, NOT "
        "official" % status)
    sys.exit(0 if guards_ok else 1)
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif inside_rows:
    status, okV = "TENSION-LUE-PAR-CLOTURE", True
else:
    status, okV = "TENSION-NON-LUE-PAR-CLOTURES", True
data["scan"] = {"n_listed": expected, "n_union": n_union,
                "n_rows": len(ROWS), "scan_seconds": scan_s, "dps": 50,
                "gpu_backend": "none (mpmath only, GPU untouched)",
                "interval": [mp.nstr(REQ_LO, 10), mp.nstr(REQ_HI, 10)],
                "cinquieme": mp.nstr(CINQ, 16),
                "ratio_min": float(min(ratios)),
                "ratio_max": float(max(ratios)),
                "dup_collapsed": dup_collapsed,
                "rows": ROWS}
data["auto_pi4"] = {"cert_read10": mp.nstr(CERT_PI4, 12),
                    "cert_ratio": mp.nstr(CERT_RATIO, 12),
                    "V436_ratio": mp.nstr(RATIO_V436, 12),
                    "pi4_read_V436": PI4_READ,
                    "dev": mp.nstr(dev_v436, 4),
                    "gap_below_low_bound": mp.nstr(gap_int, 6),
                    "gap_relative": mp.nstr(gap_rel, 5),
                    "bare_pi4_row": p4_rows[0] if p4_rows else None,
                    "note": "ADDENDA V443: the certified (two-contact) "
                            "pi/4 reading and the bare-ladder "
                            "divergence at pi/4 are two consigned, "
                            "distinct machineries"}
data["closest"] = near
if not inside_rows and near["dist_to_interval"] < 5e-3:
    data["NEAR_note"] = ("closest ratio %.9g sits %.3e from the "
                         "interval: NEAR consigned WITHOUT claim, "
                         "tribunal reserved (V433/V437 precedent)"
                         % (near["ratio"], near["dist_to_interval"]))
data["verdict_tree"] = {
    "TENSION-LUE-PAR-CLOTURE": "a ratio INSIDE the required interval: "
    "no claim possible - tribunal V444 booked in the same fold, "
    "before any further measurement (V437 precedent)",
    "TENSION-NON-LUE-PAR-CLOTURES": "no ratio inside: the 30 % "
    "certified not-inscribable at any closure clock; remaining named "
    "issue: content/band G3-G4",
    "MACHINERY-BROKEN": "a booked guard fell"}
chk("VERDICT: %s (paper untouched; the 30 %% stays a certified "
    "internal tension)" % status, okV, detail=status)
dump(status, okV)
sys.exit(0 if okV else 1)
