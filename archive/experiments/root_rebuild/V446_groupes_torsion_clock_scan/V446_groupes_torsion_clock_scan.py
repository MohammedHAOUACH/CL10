r"""V446 - structural group (torsion) clocks scanned on the frozen
battery's G2 gates.

BOOKING (2026-11-17, committed d9dfbe34, suite 311, root_rebuild,
tier 1, CPU/mp, GPU immotive): same protocol as V445 (10 checks,
same G2b / NEAR-zone G2a gates, exclusion by key round(g, 11)
against the scanned union, structural ladder_shift variant, booked
chance, datum-audit) - GROUPES face: the torsion clocks enumerated
by finite group theory itself. Cyclic C_q (3 <= q <= 64): 2*pi/q;
dihedral D_q (3 <= q <= 32): rotation angles 2*pi/q; polyhedral
T/O/I: standard rotation angles (T: 2*pi/3, pi ; O: pi/2, 2*pi/3,
pi ; I: 2*pi/5, 4*pi/5, 2*pi/3, pi) - the classical finite-subgroups
of SO(3) table (Klein, Lectures on the Icosahedron ; standard
ledger-B provenance); symmetric S_n (3 <= n <= 10): element orders m
CALCULATED in-script as the lcm of cycle lengths over ALL
permutations (exact by definition), clocks 2*pi/m for m > 2,
deduped. Structural alpha = 2*pi/q (resp. 2*pi/m) of the family's
own torsion; shift_eig eig = smallest pinned element of V209.EIGS.
NO decimal transcription - every clock is rebuilt in-program as an
exact pi-rational expression.

Exclusion : any clock whose key round(g, 11) belongs to the already
scanned union (V439 census + V439 unnamed + V438 imports + V440
EXACT certificate + V442 lists + anchors 0.2 and pi/4, keys rebuilt
from the artifacts exactly as V443 rebuilt its pool) is NOT
replayed; counts n_new / n_excluded / n_dup consigned.

Variant per clock: bare + structural ladder_shift (shift_eig =
(min(V209.EIGS), alpha) path of the battery: eig = SMALLEST pinned
element of V209.EIGS, alpha = 2*pi/h - the family's own phase,
never tuned toward any gate). Gates (battery semantics, l. 940-975):
G2b = read10 = 3*def10^10 vs COEF (V411 artifact) at 1e-4; proxy
G2a def10 vs (COEF/3)^(1/10) at 3,3e-6 (consigned, never a hit);
the TRUE G2a (dfull = |F_cross|/LOOP at rung-208 first-crossing)
replayed ONLY on the NEAR zone (|read10 - COEF|/COEF <= 1e-3),
consigned. Anchors are replay guards (hors essais): read10(0.2)
reproduces the V394 fifth leaf to 1e-12; the V438/V440 doors guard
TARGETS[insertion]/TARGETS[mu_req] reproduces the V392 certified
leaf to 1e-14. Booked chance: E_false = 2 x n_new x (2e-4 x COEF) /
(read10max - read10min) <= 1e-1 (pattern V436/V438/V443).
Datum-audit: every >= 9-digit codon of COEF, REQ_DEF, DEF_CERT,
the V394 fifth leaf and the V436 required interval bounds is READ
at run time - zero literal in this source (the anchor expression
"0.2" is legal here per the V443 precedent: the ban on "0.2" targets
presentations submitted to the battery, not scans).

Verdicts (booked): FAMILLE-SANS-HIT-GROUPES (paper NOT touched) /
HIT-G2-STRUCTUREL-GROUPES (measurements stop at the fold; tribunal
V441 activated in the same commit - its V440 reservation is in
force; no claim before its deliberation) / MACHINERY-BROKEN (a
guard fell, including a ladder_shift ledger of all-zero differences
- the path must show it is alive). The paper is NOT touched.
"""
import importlib.util
import json
import os
import re
import sys
import time
from fractions import Fraction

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
SMOKE = os.environ.get("V446_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


# ---------------- pinned certified constants, read from artifacts ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V436_J = jload("V436_definitions_audit_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
V419_J = jload("V419_golden_cell_constant_archaeology")
TARGETS = {k: mp.mpf(v[0]) for k, v in V419_J["data"]["targets"].items()
           if v[1] == "OPEN"}

# battery G2 semantics, verbatim constant block (V440 l. 185-191):
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1
LOOP = float(V209.LOOP)
CINQ = mp.mpf(repr(V394_J["coef_at_fifth_leaf"]))
EIG_MIN = min(V209.EIGS)   # smallest pinned element, never retuned

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- exclusion pool: exactly V443's scanned pool -------
POOL443 = []


def add_clock(expr_txt, src):
    POOL443.append({"expr": expr_txt, "src": src})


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
add_clock("0.2", "fifth anchor clock")
add_clock("pi*1/4", "V436 pi/4 anchor clock")


def mp_eval(expr_txt):
    if re.fullmatch(r"-?[0-9.]+", expr_txt):
        return mp.mpf(expr_txt)
    return eval(expr_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                           "sqrt": mp.sqrt})


with mp.workdps(50):
    SCANNED_KEYS = {round(float(mp_eval(c["expr"])), 11)
                    for c in POOL443}
    SCANNED_KEYS.add(round(float(mp.mpf("0.2")), 11))
    SCANNED_KEYS.add(round(float(mp.pi / 4), 11))
N_SCANNED_KEYS = len(SCANNED_KEYS)

# ---------------- the family pool: torsion data, in-script --------
GROUP_CLOCKS = ([("C_%d" % q, "pi*2*1/%d" % q) for q in range(3, 65)]
                + [("D_%d" % q, "pi*2*1/%d" % q) for q in range(3, 33)]
                + [("T", "pi*2*1/3"), ("T", "pi*2*1/2"),
                   ("O", "pi*2*1/4"), ("O", "pi*2*1/3"), ("O", "pi*2*1/2"),
                   ("I", "pi*2*1/5"), ("I", "pi*2*2/5"),
                   ("I", "pi*2*1/3"), ("I", "pi*2*1/2")])


def sn_orders(n):
    from itertools import permutations
    from math import gcd
    o = set()
    for p in permutations(range(n)):
        seen = [False] * n
        l = []
        for i in range(n):
            if not seen[i]:
                c = 0
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    c += 1
                l.append(c)
        m = 1
        for c in l:
            m = m * c // gcd(m, c)
        o.add(m)
    return sorted(o)


POOLNEW = []
for name, expr in GROUP_CLOCKS:
    q = int(expr.split("/")[1])          # denominator = order q
    POOLNEW.append({"expr": expr, "src": "%s torsion 2*pi/%d" % (name, q),
                    "alpha": "pi*2*1/%d" % q})
for n in range(3, 11):
    for m in sn_orders(n):
        if m > 2:
            POOLNEW.append({"expr": "pi*2*1/%d" % m,
                            "src": "S_%d ordre %d" % (n, m),
                            "alpha": "pi*2*1/%d" % m})
N_LISTE = len(POOLNEW)

seen = {}
dup_collapsed = []
excluded = []
new_pool = []
for c in POOLNEW:
    with mp.workdps(50):
        key = round(float(mp_eval(c["expr"])), 11)
    if key in SCANNED_KEYS:
        excluded.append({"key": key, "expr": c["expr"], "src": c["src"]})
    elif key in seen:
        dup_collapsed.append({"key": key, "kept": seen[key]["expr"],
                              "dropped": c["expr"], "src": c["src"]})
    else:
        seen[key] = c
        c["g_key"] = key
        new_pool.append(c)
POOLNEW = new_pool
N_EXCL = len(excluded)
N_DUP = len(dup_collapsed)
N_NEW = len(POOLNEW)
if SMOKE:
    POOLNEW = POOLNEW[:3]
log("pool: %d listees (C_q q<=64, D_q q<=32, T/O/I, S_n n<=10 ordres "
    "in-script), %d exclues (union scannee), %d dup internes, "
    "n_new = %d x 2 variantes = %d essais"
    % (N_LISTE, N_EXCL, N_DUP, N_NEW, 2 * len(POOLNEW)))

# ================================================================
# rung-10 machinery: mp_ladder_shift copied VERBATIM from V443
# (itself verbatim V439/battery); the shift_eig path IS exercised
# here - first in-dossier scan of that declared variant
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


def fnum(x):
    try:
        return float(x)
    except (OverflowError, ValueError):
        return float("inf")


def read10_mp(expr_txt, seig=None):
    out, _, _ = mp_ladder_shift(expr_txt, 10, 50, PLANES209, BLOCKS,
                                DENS, CART, shift_eig=seig)
    def10 = abs(out[10]["F"]) / mp.mpf(repr(LOOP))
    return def10, 3 * def10 ** 10


# ---------------- booked checks 1-4 (T0) ----------------
ok_backend = (os.environ.get("CL10_BACKEND") == "numpy"
              and "cupy" not in sys.modules and "torch" not in sys.modules)
chk("T0-backend: numpy seul (CL10_BACKEND=numpy), aucun cupy/torch "
    "importe - GPU immotive", ok_backend,
    detail="CL10_BACKEND=%s cupy=%s torch=%s"
           % (os.environ.get("CL10_BACKEND"), "cupy" in sys.modules,
              "torch" in sys.modules))

chk("T0-pool-exclusion: arithmetique de la famille consignee - %d "
    "listees (C_q 3<=q<=64, D_q 3<=q<=32, T/O/I standard, S_n "
    "3<=n<=10 ordres CALCULES in-script) = %d nouvelles + %d exclues "
    "par cle round(g,11) dans l'union scannee (%d cles) + %d dup "
    "internes"
    % (N_LISTE, N_NEW, N_EXCL, N_SCANNED_KEYS, N_DUP),
    N_LISTE == N_NEW + N_EXCL + N_DUP,
    detail="n_new=%d n_excluded=%d n_dup=%d" % (N_NEW, N_EXCL, N_DUP))

with mp.workdps(50):
    def10_02, read10_02 = read10_mp("0.2")
anchor_dev = abs(read10_02 - CINQ)
chk("T0-anchor-cinquieme: read10 bare a l'ancre 0,2 reproduit la "
    "feuille V394 a <= 1e-12 (replay d'ancre, hors essais)",
    anchor_dev <= mp.mpf("1e-12"),
    detail="def10=%s read10=%s dev=%.2e"
           % (mp.nstr(def10_02, 17), mp.nstr(read10_02, 17), anchor_dev))

with mp.workdps(40):
    ratio_doors = (TARGETS["target_insertion_0.96388"]
                   / TARGETS["mu_req"])
    rdev = abs(ratio_doors - mp.mpf(repr(DEF_CERT)))
chk("T0-anchor-doors: garde C-G2 de V438 (batterie l. 905-912) - "
    "TARGETS[target_insertion_0.96388]/TARGETS[mu_req] reproduit la "
    "feuille certifiee V392 a <= 1e-14", rdev <= mp.mpf("1e-14"),
    detail="ratio=%s DEF_CERT=%s dev=%.2e"
           % (mp.nstr(ratio_doors, 12), DEF_CERT, rdev))

# ---------------- the scan: bare + structural ladder_shift ----------
ROWS = []
tscan = time.time()
for c in POOLNEW:
    seig = (mp_eval(c["alpha"]), EIG_MIN)
    for tag in ("bare", "shift"):
        use = None if tag == "bare" else seig
        with mp.workdps(50):
            r10, _, _ = mp_ladder_shift(c["expr"], 10, 50, PLANES209,
                                        BLOCKS, DENS, CART,
                                        shift_eig=use)
            def10 = fnum(abs(r10[10]["F"]) / LOOP)
            read10 = 3.0 * def10 ** 10
            rel = abs(read10 - COEF) / COEF
        row = {"expr": c["expr"], "src": c["src"], "alpha": c["alpha"],
               "variant": tag, "g_key": c["g_key"], "def10": def10,
               "read10": read10, "rel_to_COEF": rel,
               "G2b_ok": rel <= 1e-4,
               "proxy_g2a_ok": abs(def10 - REQ_DEF) <= 3.3e-6,
               "near": rel <= 1e-3, "cross": None, "dfull": None,
               "G2a_ok": False}
        if row["near"]:
            with mp.workdps(50):
                out208, cross, _ = mp_ladder_shift(c["expr"], 208, 50,
                                                   PLANES209, BLOCKS,
                                                   DENS, CART,
                                                   shift_eig=use)
            dfull = (fnum(abs(out208[cross]["F"]) / LOOP)
                     if cross is not None else None)
            row["cross"] = cross
            row["dfull"] = dfull
            row["G2a_ok"] = (dfull is not None
                             and abs(dfull - REQ_DEF) <= 1e-9)
        ROWS.append(row)
        log("read %s [%s]: def10=%.6g read10=%.6g rel=%.3e %s%s%s "
            "(t=%.1fs)" % (c["expr"], tag, def10, read10, rel,
                           "G2b-HIT" if row["G2b_ok"] else "",
                           "NEAR" if row["near"] else "",
                           "G2a-HIT" if row["G2a_ok"] else "",
                           time.time() - T0_CLOCK))
scan_s = time.time() - tscan
chk("scan-g2b: %d lignes = 2 x %d horloges nouvelles, chaque horloge "
    "jugee bare + ladder_shift structurel (eig=%s, alpha de la "
    "famille) aux portes G2 de la batterie, dps50, %.1fs "
    "(%.1fs/essai)" % (len(ROWS), N_NEW, EIG_MIN, scan_s,
                       scan_s / max(1, len(ROWS))),
    len(ROWS) == 2 * len(POOLNEW))

near_rows = [r for r in ROWS if r["near"]]
if near_rows:
    chk("g2a-near-replay: %d lignes NEAR (rel <= 1e-3 a COEF) "
        "rejouees au rung-208 first-crossing (semantique batterie) - "
        "cross/dfull consignees" % len(near_rows),
        all(r["dfull"] is not None or r["cross"] is None
            for r in near_rows),
        detail="; ".join("%s[%s] cross=%s dfull=%s vs REQ_DEF %s dev=%s"
                         % (r["expr"], r["variant"], r["cross"],
                            r["dfull"], REQ_DEF,
                            "n/a" if r["dfull"] is None
                            else "%.2e" % abs(r["dfull"] - REQ_DEF))
                         for r in near_rows))
else:
    chk("g2a-near-replay: aucune zone NEAR (0 lignes a rel <= 1e-3 a "
        "COEF) - consigne, rien a rejouer au rung-208", True,
        detail="0 NEAR")

per = {}
for r in ROWS:
    per.setdefault(r["g_key"], {})[r["variant"]] = r["def10"]
diffs = [abs(v["shift"] - v["bare"]) for v in per.values()
         if "shift" in v and "bare" in v]
maxdiff = max(diffs) if diffs else 0.0
if len(POOLNEW) == 0:
    chk("ladder-shift-ledger: 0 horloge nouvelle - vacuite consignee",
        True, detail="0 paires")
else:
    chk("ladder-shift-ledger: max |def10_shift - def10_bare| = %.3e > "
        "0 sur %d horloges - le variant ladder_shift (jamais scanne "
        "par aucune experience) est EVALUE in-dossier, chemin vivant"
        % (maxdiff, len(diffs)), maxdiff > 0,
        detail="EIG_MIN=%s, %d paires" % (EIG_MIN, len(diffs)))

# ---------------- datum-audit (codons lus runtime, motif V444) ------
src_txt = open(os.path.join(
    HERE, "V446_groupes_torsion_clock_scan.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


for val in (COEF, REQ_DEF, DEF_CERT, float(V394_J["coef_at_fifth_leaf"])):
    add_codons(repr(val))
for x in V436_J["T_ratio_intervalle"]:
    add_codons(x)
hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) de COEF (V411), REQ_DEF "
    "(calcule), DEF_CERT (V392), feuille du cinquieme (V394) et "
    "bornes de l'intervalle V436 : ZERO litterale dans la source, "
    "tous lus runtime (l'ancre 0,2 est une expression, precedente "
    "V443)" % len(codons), not hits, detail="hits=%s" % hits)

# ---------------- booked chance -------------------------------------
n_trials = 2 * len(POOLNEW)
if n_trials == 0:
    chk("chance: 0 essais - vacuite consignee", True,
        detail="E_false consigne 0 (0 horloge nouvelle)")
    E_false = 0.0
else:
    read10s = [r["read10"] for r in ROWS]
    span = max(read10s) - min(read10s)
    E_false = (n_trials * (2e-4 * COEF) / span) if span > 0 \
        else float("inf")
    chk("chance: E_false = %d essais x 2e-4 x COEF / (%.6g - %.6g) = "
        "%.3g <= 1e-1 (formule bookee pattern V436/V438/V443)"
        % (n_trials, max(read10s), min(read10s), E_false),
        E_false <= 0.1)

# ---------------- verdict -------------------------------------------
guards_ok = all(c["ok"] for c in checks)
hit_rows = [r for r in ROWS if r["G2b_ok"] or r["G2a_ok"]]
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif hit_rows:
    status, okV = "HIT-G2-STRUCTUREL-GROUPES", True
else:
    status, okV = "FAMILLE-SANS-HIT-GROUPES", True


def dump(status, ok):
    out = {"id": "V446_groupes_torsion_clock_scan", "tier": 1,
           "suite": 311,
           "status": ["done", "done", "done",
                      "broken" if status == "MACHINERY-BROKEN" else "okV"],
           "paper": False, "verdict": status,
           "gpu_backend": "cpu/mpmath (GPU immotive)",
           "checks": checks, "pass": ok,
           "ledger_B": {
               "torsion_data": ("donnees standard de torsion : C_q "
                                "ordre q (3<=q<=64) horloge 2*pi/q ; "
                                "D_q rotations 2*pi/q (3<=q<=32) ; "
                                "T (tetraedrique) ordres 2,3 : 2*pi/3, "
                                "pi ; O (octaedrique) ordres 2,3,4 : "
                                "pi/2, 2*pi/3, pi ; I (icosaedrique) "
                                "ordres 2,3,5 : 2*pi/5, 4*pi/5, 2*pi/3, "
                                "pi ; S_n (3<=n<=10) ordres d'elements "
                                "= lcm des longueurs de cycles, "
                                "CALCULES in-script sur TOUTES les "
                                "permutations (exact par definition)"),
               "provenance": ("table classique des sous-groupes finis "
                              "de SO(3) : Klein, Lectures on the "
                              "Icosahedron ; Bourbaki Ch. V §15 ; "
                              "ordres de S_n : theoreme elementaire "
                              "(lcm du type de cycle) - horloges "
                              "reconstruites par programme en rationnels "
                              "exactes de pi"),
               "eig_shift": "shift_eig eig = min(V209.EIGS) = %s "
                            "(EIGS=%s, plus petit element epingle)"
                            % (EIG_MIN, tuple(V209.EIGS))},
           "data": data,
           "property": "structural-clock scan: group torsion clocks "
                       "(finite group theory's own enumeration: C_q, "
                       "D_q, T/O/I, S_n orders computed in-script) "
                       "outside the scanned "
                       "windows, bare + structural ladder_shift, "
                       "replayed against the frozen battery's G2 gates "
                       "(read-only semantics), exclusion by round(g,11) "
                       "against the already-scanned union, anchors as "
                       "guards, datum-audit, booked chance, GPU "
                       "untouched, paper untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    name = ("v446_groupes_torsion_clock_scan%s.json"
            % ("_smoke" if SMOKE else ""))
    with open(os.path.join(resdir, name), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


data["pool"] = {"n_liste": N_LISTE, "n_new": N_NEW,
                "n_excluded": N_EXCL, "n_dup_interne": N_DUP,
                "n_scanned_keys": N_SCANNED_KEYS,
                "excluded_sample": excluded[:12],
                "dup_collapsed": dup_collapsed[:12]}
data["anchors"] = {"def10_02": mp.nstr(def10_02, 17),
                   "read10_02": mp.nstr(read10_02, 17),
                   "anchor_dev_vs_V394": mp.nstr(anchor_dev, 3),
                   "ratio_doors": mp.nstr(ratio_doors, 12),
                   "doors_dev_vs_V392": mp.nstr(rdev, 3)}
data["scan"] = {"n_trials": n_trials, "dps": 50,
                "scan_seconds": scan_s, "rows": ROWS,
                "near_rows": near_rows,
                "read10_min": min([r["read10"] for r in ROWS] or [0.0]),
                "read10_max": max([r["read10"] for r in ROWS] or [0.0])}
data["ladder_ledger"] = {"max_abs_def10_shift_minus_bare": maxdiff,
                         "n_pairs": len(diffs),
                         "eig": int(EIG_MIN)}
data["chance"] = {"E_false": E_false, "n_trials": n_trials,
                  "gate_window": 2e-4}
data["hits"] = hit_rows
data["verdict_tree"] = {
    "FAMILLE-SANS-HIT-GROUPES": "aucune horloge de la famille ne lit "
    "G2a/G2b : le papier n'est pas touche",
    "HIT-G2-STRUCTUREL-GROUPES": "une ligne aux portes G2 : arret des "
    "mesures au pli, tribunal V441 active dans le meme commit (sa "
    "reservation V440 en vigueur), aucun claim avant delibere",
    "MACHINERY-BROKEN": "une garde bookee est tombee (y compris un "
    "ledger ladder_shift identiquement nul)"}
chk("VERDICT: %s - papier NON touche" % status, okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
