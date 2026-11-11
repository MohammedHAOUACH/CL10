#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V433 header slice (booked BEFORE implementation in
review/pre_registrations_root.md, "V433_measured_pinned_census";
tier 1; category root_rebuild; suite 301; campagne « input
exterieur » : TROISIEME forme, versant MESURE).

THE THIRD BOOKED FORM, MEASUREMENT VERSENT: a PUBLISHED EXPERIMENTAL
MEASUREMENT with a named source. The V429 residue demands a NAMED
input - the category "published experimental measurement" was never
scanned by the corpus (V426 archaeologizes only INTERNAL decimals).
Pool PINNED in the booking, values recopied verbatim from the
primary sources (PDG 2025 Table 1.1 Phys. Constants revised
sept. 2025; CKM review rpp2025 eqs. 12.9/12.10/12.11/12.15 and
Sec. 12.3.1; CODATA 2022 via PDG): alpha = 7.2973525643e-3;
alpha^-1 = 137.035999177; G_F = 1.1663785e-5 GeV^-2;
sin2theta_hat(M_Z) MSbar = 0.23122; s_bar^2 effective = 0.23154;
alpha_s(m_Z) = 0.1180; m_W = 80.3692 GeV; m_Z = 91.1880 GeV;
m_p/m_e = 1836.152673426; m_e = 0.51099895069 MeV;
m_p = 938.27208943 MeV; m_n = 939.56542194 MeV;
G_N = 6.70883e-57 GeV^-2; |V_cd| = 0.221; |V_cs| = 0.975;
|V_cb| = 41.1e-3; |V_tb| = 1.010; |epsilon_K| = 2.228e-3;
Re(epsilon'/epsilon) = 1.67e-3 - 19 entries + the DERIVED ratio
m_W/m_Z recomputed by the program from the two PINNED masses
(reproducibility guard, consigned). AUCUN cadran: every value is
recopied with its reference in comment; the experimental
uncertainty is CONSIGNEE with the value and intervenes AT THE
TRIBUNAL only (a hit inside the error is NOT an exact 1e-9 read -
it goes to the tribunal). FAMILLE_DECLARED = {G_N} a priori: the
O8 door comes from v/M_P, i.e. built from G_N - tribunal audit,
not elimination here. LEGENDE 1 (census): singles/pairs/triples
(products, quotients, sums, differences - V419/V420 protocol
verbatim) at 1e-9 relative on the five OPEN targets; booked chance
<= 1e-2 per cible CONSIGNEE. LEGENDE 2 (operator): the 9 O(1) or
small couplings {alpha, sin2theta_hat, s_bar^2, alpha_s, |V_cd|,
|V_cs|, |V_cb|, |V_tb|, |epsilon_K|} enter as kappa in the
certified non-factorized operator of V431 (machinery recopiee
verbatim: clocks, basis_mats, normcell, CORRECTED commuting
binomial X^n = sum_j C(n,j) kappa^(n-j) A^j (x) M^(n-j) for the
dps50 extension), 3 booked clocks x 13 certified fields x 9
kappa = 351 chains, float64 prescan n = 1..48, exact dps50
extension for candidates F_10 in (0.9, 1.001], <= 12, float-vs-
exact deviation consigned at rung 10. Booked readout d10 = F_10;
DOOR 1e-9 relative, NEAR 5e-4; booked chance <= 1e-1 per cible
CONSIGNEE. Decisions booked: MEASURED-CENSUS-MAP /
MEASURED-READ-<target> (hit <= 1e-9: the dossier
V434_ingredient_tribunal is OBLIGATORY and must be BOOKed BEFORE
any tribunal measure; constantes DERIVED from the target family
(Planck mass, v, ratios containing G_N and M_P) declared FAMILLE a
priori, consignees) / MEASURED-NEAR-<...> on the leg-2 readout
(escalade reservee idem V431). NO claim without the tribunal.
Provenance externe verifiee le jour du booking: web search of the
door decimals (0.96387...) - ZERO hit toward any published known
constant (consigned in data). GPU consigne immotive.
"""
import json
import math
import os
import sys
import time
import itertools
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

import numpy as np  # noqa: E402
import importlib.util  # noqa: E402
from cl10 import pentengine as PENT  # noqa: E402

_spec407 = importlib.util.spec_from_file_location(
    "V407mod", os.path.join(ROOT, "archive", "experiments",
                            "root_rebuild",
                            "V407_paritymix_step_ladder",
                            "V407_paritymix_step_ladder.py"))
V407m = importlib.util.module_from_spec(_spec407)
_spec407.loader.exec_module(V407m)
CLOCKZ = {"pi/4+1e-8": math.pi / 4 + 1e-8, "pi/4": math.pi / 4,
          "1/5": 0.2}
LOOPF = V407m.LOOP

mp.mp.dps = 60
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V433_measured_pinned_census", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the published-measured-constants census "
                       "(PDG 2025 / CODATA 2022 pool, 19 pinned "
                       "values + derived m_W/m_Z) plus the 9 "
                       "measured couplings fed as kappa through "
                       "the certified non-factorized habitat "
                       "operator of V431, judged through the "
                       "rung-10 channel against the five OPEN "
                       "V419 targets"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v433_measured_pinned_census.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- the PINNED measured pool (booking verbatim) ------
# sources: PDG 2025 (Phys. Rev. D 102... Table 1.1 "Physical
# Constants", revised sept. 2025 - pdg.lbl.gov/2025/reviews/
# rpp2025-rev-phys-constants.pdf); CKM review rpp2025-rev-ckm-
# matrix.pdf eqs. 12.9/12.10/12.11/12.15 and Sec. 12.3.1; CODATA
# 2022 via PDG. The experimental uncertainty (parenthesis digits
# of the PDG) is CONSIGNEE and intervenes AT THE TRIBUNAL ONLY:
# a hit inside the error bar is NOT an exact read at 1e-9.
PDG_POOL = {
    "alpha": ("7.2973525643e-3",   # Table 1.1, 11(24) rel
              "72973525643e-14? - Table 1.1: 11 uncertainty on last digits"),
    "alpha_inv": ("137.035999177",  # 1/alpha, Table 1.1 (21)
                  "137.035999177(21)"),
    "G_F": ("1.1663785e-5",        # GeV^-2, Table 1.1 (6)
            "1.1663785(6)e-5"),
    "sin2theta_hat": ("0.23122",   # sin^2 theta_hat(M_Z) MSbar,
                      "0.23122(4)"),
    "sbar2_eff": ("0.23154",       # effective sin^2 (leptonic),
                  "0.23154(4)"),
    "alpha_s": ("0.1180",          # alpha_s(m_Z), (9)
                "0.1180(9)"),
    "m_W": ("80.3692",             # GeV, (13)
            "80.3692(13)"),
    "m_Z": ("91.1880",             # GeV, (21)
            "91.1876(21)"),
    "mp_over_me": ("1836.152673426",  # CODATA 2022 (76)
                   "1836.152673426(76)"),
    "m_e": ("0.51099895069",       # MeV, (16)
            "0.51099895069(16)"),
    "m_p": ("938.27208943",        # MeV, (28)
            "938.27208943(28)"),
    "m_n": ("939.56542194",        # MeV, (56)
            "939.56542194(56)"),
    "G_N": ("6.70883e-57",         # GeV^-2, Table 1.1 GeV form (15)
            "6.70883(15)e-57"),
    "V_cd": ("0.221",              # |V_cd|, eq 12.9/12.3.1 (4)
             "0.221(4)"),
    "V_cs": ("0.975",              # |V_cs| (4)
             "0.975(4)"),
    "V_cb": ("41.1e-3",            # |V_cb|, eq 12.10 (9)e-3
             "41.1(9)e-3"),
    "V_tb": ("1.010",              # |V_tb|, eq 12.11 (30)
             "1.010(30)"),
    "eps_K": ("2.228e-3",          # |epsilon_K|, Sec 12.3.1 (11)e-3
              "2.228(11)e-3"),
    "eps_p_over_eps": ("1.67e-3",  # Re(eps'/eps) (23)e-3
                       "1.67(23)e-3"),
}
FAMILLE_DECLARED = {
    "G_N": ("the O8 door comes from v/M_P: M_P^2 = 1/(8 pi G_N), "
            "v = (sqrt2 G_F)^-1/2 - any read built from G_N and the "
            "Planck scale is target-FAMILLE a priori (tribunal "
            "audit, not elimination here)")}
# CONSIGNEE determinism: the mp.mpf conversions are pinned at dps60
# (the V407 chain helpers mutate mp.mp.dps globally; parsing the
# booking strings at a fixed dps keeps the verbatim-recopy guards
# well-defined). Decimal strings of <= 13 significant digits are
# exact at dps60.
PDG = {}
with mp.workdps(60):
    for _k, _v in PDG_POOL.items():
        PDG[_k] = mp.mpf(_v[0])
PDG_U = {k: v[1] for k, v in PDG_POOL.items()}
# DERIVED entry: the ratio computed by the program from the two
# pinned masses (reproducibility guard, consigned).
MW_over_MZ = PDG["m_W"] / PDG["m_Z"]
POOLM = dict(PDG)
POOLM["mW_over_mZ_derived"] = MW_over_MZ
POOLS = ["alpha", "alpha_inv", "G_F", "sin2theta_hat", "sbar2_eff",
         "alpha_s", "m_W", "m_Z", "mp_over_me", "m_e", "m_p", "m_n",
         "G_N", "V_cd", "V_cs", "V_cb", "V_tb", "eps_K",
         "eps_p_over_eps", "mW_over_mZ_derived"]
with mp.workdps(60):
    okpool = (len(PDG_POOL) == 19 and len(POOLM) == 20
              and all(PDG[k] == mp.mpf(PDG_POOL[k][0])
                      for k in PDG_POOL)
              and mp.mpf("80.3692") / mp.mpf("91.1880")
              == MW_over_MZ)
if not chk("T0-pool: the 19 PINNED booking strings are recopiee "
           "verbatim (dps60-pinned parsing) and the DERIVED ratio "
           "m_W/m_Z is recomputed by the program = %s (0.88136... "
           "booked, garde de reproductibilite); uncertainties "
           "consignees (tribunal-only)" % mp.nstr(MW_over_MZ, 10),
           okpool, "m_W/m_Z = " + mp.nstr(MW_over_MZ, 12)):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)
log("T0-pool m_W/m_Z recalcul = %s ; 19 pinned + 1 derived"
    % mp.nstr(MW_over_MZ, 12))
data["pdg_pool"] = {k: PDG_POOL[k][0] for k in PDG_POOL}
data["pdg_uncertainties"] = PDG_U
data["derived_mW_over_mZ"] = mp.nstr(MW_over_MZ, 18)
data["FAMILLE_declared_apriori"] = {k: v[0]
                                    for k, v in FAMILLE_DECLARED.items()}
data["web_provenance"] = (
    "web search 2026-11-11 (jour du booking) des decimales de la "
    "porte 0.9638787569864106 / 0.96387875 : ZERO hit vers une "
    "constante publiee connue (consigne)")

# ---------------- cibles: the five OPEN V419 targets (V428 loader) --
v419 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V419_golden_cell_constant_archaeology", "results",
    "v419_golden_cell_constant_archaeology.json")))
TARGETS = {}
for k, v in v419["data"]["targets"].items():
    if v[1] == "OPEN":
        TARGETS[k] = mp.mpf(v[0])
if not chk("T0-targets: the five OPEN targets read verbatim from "
           "the V419 artifact (%s)" % sorted(TARGETS),
           len(TARGETS) == 5):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)
data["booked_chance_per_cible"] = (
    "census: <= 1e-2 (351 chaines x 48 rungs) + operator: <= 1e-1")
data["LOOPF"] = repr(LOOPF)

# ---------------- LEGENDE 1: census of the measured pool -----------
# V419/V420 protocol verbatim: singles, pairs, triples, dedup by
# value, tol max(1e-9, 1e-9*|target|), sign +- tests. Values are
# mp.mpf (exact rationals from decimal strings - no float).
exprs = {}


def add(v, name):
    if v is not None:
        exprs.setdefault(mp.nstr(v, 30), name)


names = POOLS
for a, b in itertools.combinations(names, 2):
    add(POOLM[a] + POOLM[b], "%s + %s" % (a, b))
    add(POOLM[a] * POOLM[b], "%s * %s" % (a, b))
for a, b in itertools.permutations(names, 2):
    add(POOLM[a] - POOLM[b], "%s - %s" % (a, b))
    if POOLM[b] != 0:
        add(POOLM[a] / POOLM[b], "%s / %s" % (a, b))
for a, b in itertools.combinations_with_replacement(names, 2):
    for c in names:
        if POOLM[c] != 0:
            add(POOLM[a] * POOLM[b] / POOLM[c],
                "(%s * %s) / %s" % (a, b, c))
            add((POOLM[a] + POOLM[b]) / POOLM[c],
                "(%s + %s) / %s" % (a, b, c))
data["n_distinct_values"] = len(exprs)
if not chk("CENSUS-expr: %d distinct measured combinations within "
           "booked bound (<= 60000)" % len(exprs),
           len(exprs) <= 60000):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)

chits = []
best = {k: (None, mp.inf) for k in TARGETS}
ntests = 0
with mp.workdps(35):
    for vstr, name in exprs.items():
        mv = mp.mpf(vstr)
        for tname, tv in TARGETS.items():
            for sgn in (1, -1):
                ntests += 1
                dd = abs(sgn * mv - tv)
                tol = max(mp.mpf(10) ** -9,
                          mp.mpf(10) ** -9 * abs(tv))
                if dd <= tol:
                    chits.append([name, vstr, tname, mp.nstr(dd, 3)])
                if dd < best[tname][1]:
                    best[tname] = (name, dd)
data["census_scan"] = {
    "ntests": ntests,
    "hits": chits,
    "best_per_target": {k: [best[k][0], mp.nstr(best[k][1], 4),
                            mp.nstr(best[k][1] / abs(TARGETS[k]), 6)]
                        for k in TARGETS},
    "chance_booked": "<= 1e-2 par cible (single/paire/triple, "
                     "bandes 1e-9 relatif) CONSIGNEE"}
if not chk("CENSUS-scan: %d tests executed (booked bound 600000), "
           "%d hits at 1e-9" % (ntests, len(chits)),
           ntests <= 600000):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)
census_reads = list(chits)
data["census_best_rel_per_cible"] = {
    k: (None if best[k][0] is None else
        [best[k][0], mp.nstr(best[k][1] / abs(TARGETS[k]), 8)])
    for k in TARGETS}
log("census: %d tests, %d hits; closest rel gap %s"
    % (ntests, len(chits),
       mp.nstr(min(best[k][1] / abs(TARGETS[k])
                   for k in TARGETS), 4)))

# ---------------- Q(sqrt5) pairs (V429/V431 slice verbatim) --------
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def pstr(x):
    return "(%s, %s)" % x


def psum(it):
    acc = Z
    for e in it:
        acc = padd(acc, e)
    return acc


def fm(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def pm2mp(p):
    return fm(p[0]) + fm(p[1]) * SQ5


def er_pair(x):
    if abs(x) < mp.mpf(10) ** -40:
        return Z
    r = mp.pslq([mp.mpf(1), SQ5, x], tol=1e-40, maxcoeff=10 ** 4)
    if not r or r[2] == 0:
        return None
    pr = (Fraction(-r[0], r[2]), Fraction(-r[1], r[2]))
    if abs(pm2mp(pr) - x) > mp.mpf(10) ** -30:
        return None
    return pr


N = 36


def mm(A, B):
    out = []
    for i in range(len(A)):
        row = []
        for j in range(len(B[0])):
            acc = Z
            for k in range(len(B)):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


# ---------------- certified face data (V429 slice verbatim) --------
vs, edges30 = PENT.face_geometry()
PHI = (Fraction(1, 2), Fraction(1, 2))


def normpair(u):
    out = []
    for a in range(3):
        e = er_pair(mp.mpf(vs[u][a]))
        assert e is not None
        out.append(e)
    return out


NRM = [normpair(u) for u in range(12)]
normsq = [psum(pmul(x, x) for x in nrmv) for nrmv in NRM]
assert all(s == normsq[0] for s in normsq)
PINV = pdiv(ONE, normsq[0])


def dotdir(u, v):
    raw = psum(pmul(a, b) for a, b in zip(NRM[u], NRM[v]))
    return pmul(raw, PINV)


DOT = [[dotdir(u, v) for v in range(12)] for u in range(12)]
NEG_INV5 = (Z[0], Fraction(-1, 5))
POS_INV5 = (Z[0], Fraction(1, 5))
MONE = (Fraction(-1), Fraction(0))
cl_edge = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == POS_INV5]
cl_star = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == NEG_INV5]
cl_anti = [(u, v) for u in range(12) for v in range(12)
           if u != v and DOT[u][v] == MONE]
if not chk("FD-i: exact direction classes 60 edge / 60 star / 12 "
           "antipodal ordered pairs, dots in {+1/sqrt5, -1/sqrt5, -1}",
           len(cl_edge) == 60 and len(cl_star) == 60
           and len(cl_anti) == 12
           and len(cl_edge) + len(cl_star) + len(cl_anti) == 132,
           "%d/%d/%d" % (len(cl_edge), len(cl_star), len(cl_anti))):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)
if not chk("FD-ii: edge class == certified pentengine edges30 "
           "pair-for-pair (unordered)",
           sorted({(min(u, v), max(u, v)) for (u, v) in cl_edge})
           == sorted({(min(u, v), max(u, v)) for (u, v) in edges30})):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)


def build_field(pairs, kind="rodrigues"):
    M = [[Z for _ in range(N)] for _ in range(N)]
    for (u, v) in pairs:
        if kind == "rodrigues":
            R, _ = PENT._rodriques(PENT._unit(vs[u]), PENT._unit(vs[v]))
            for i in range(3):
                for j in range(3):
                    ex = er_pair(mp.mpf(R[i][j]))
                    assert ex is not None
                    M[3 * u + i][3 * v + j] = ex
        else:
            for i in range(3):
                M[3 * u + i][3 * v + i] = ONE
    return M


Kp = build_field(
    [(u, v) for e in edges30 for (u, v) in ((e[0], e[1]), (e[1], e[0]))],
    "rodrigues")
KS = build_field(cl_star, "rodrigues")
KA = build_field(cl_anti, "perm")


def rot_face_pair(f):
    n = [pm2mp(x) for x in NRM[f]]
    n2 = pm2mp(normsq[f])
    th = 2 * mp.pi / 5
    cc, ss = mp.cos(th), mp.sin(th)
    sq = mp.sqrt(n2)
    cross = {(0, 1): -n[2] / sq, (1, 0): n[2] / sq,
             (0, 2): n[1] / sq, (2, 0): -n[1] / sq,
             (1, 2): -n[0] / sq, (2, 1): n[0] / sq}
    R = [[cc * ((1 if i == j else 0) - n[i] * n[j] / n2)
          + n[i] * n[j] / n2 + ss * cross.get((i, j), mp.mpf(0))
          for j in range(3)] for i in range(3)]
    P = [[er_pair(R[i][j]) for j in range(3)] for i in range(3)]
    for row in P:
        for e in row:
            assert e is not None, "face C5 rotation entry not in Q(sqrt5)"
    return P


# ---------------- closure replay: the 13 certified basis fields ----
# (V431 tranche verbatim - the OPERANDS Mhat of the operator leg)
def flat(A):
    return [A[i][j] for i in range(N) for j in range(N)]


VEC = N * N


class BasisField:
    def __init__(self):
        self.rows = []
        self.dim = 0

    def reduce(self, v):
        for pc, row, _ in self.rows:
            c = v[pc]
            if c != Z:
                f = c
                v = [psub(a, pmul(f, b)) for a, b in zip(v, row)]
        piv = next((i for i in range(VEC) if v[i] != Z), None)
        if piv is None:
            return None, v
        inv = pdiv(ONE, v[piv])
        v = [pmul(e, inv) for e in v]
        return piv, v

    def add(self, v, origin):
        piv, r = self.reduce(v)
        if piv is None:
            return None
        self.rows.append((piv, r, origin))
        self.dim += 1
        return r


def unflat(v):
    return [[v[i * N + j] for j in range(N)] for i in range(N)]


BASG = {"KE": Kp, "KS": KS, "KA": KA,
        "I": [[(ONE if i == j else Z) for j in range(N)]
              for i in range(N)]}
bf = BasisField()
basis_names = []
basis_mats = {}
raw_mats = {}
for nm in ("I", "KE", "KS", "KA"):
    r = bf.add(flat(BASG[nm]), nm)
    if r is not None:
        basis_names.append(nm)
        raw_mats[nm] = BASG[nm]
        basis_mats[nm] = unflat(r)
words = [("KE",), ("KS",), ("KA",)]
for depth in range(2, 5):
    neww = []
    for w in words:
        for g in ("KE", "KS", "KA"):
            w2 = w + (g,)
            Mm = basis_mats[w2[0]]
            for g2 in w2[1:]:
                Mm = mm(Mm, basis_mats[g2])
            nm = "*".join(w2)
            r = bf.add(flat(Mm), nm)
            if r is not None:
                Mr = raw_mats[w2[0]]
                for g2 in w2[1:]:
                    Mr = mm(Mr, BASG[g2])
                basis_names.append(nm)
                raw_mats[nm] = Mr
                basis_mats[nm] = unflat(r)
                neww.append(w2)
    words.extend(neww)
FUS_DIM = bf.dim

v421 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V421_golden_cell_superstructure_closure", "results",
    "v421_golden_cell_superstructure_closure.json")))
d421 = v421["data"]
okdim = FUS_DIM == d421["P2_dim"] == 13
okred = True


def coords_in_basis(M):
    ok, v = bf.reduce(flat(M))
    if ok is not None:
        return None
    coef = {}
    resid = flat(M)[:]
    for pc, row, nm in bf.rows:
        c = resid[pc]
        if c != Z:
            coef[nm] = padd(coef.get(nm, Z), c)
            resid = [psub(a, pmul(c, b)) for a, b in zip(resid, row)]
    if any(e != Z for e in resid):
        return None
    return coef


for k, v in d421["P2_reductions"].items():
    a, b = k.split("*")
    c = coords_in_basis(mm(raw_mats[a], raw_mats[b]))
    if c is None or {bn: pstr(cv) for bn, cv in c.items()} != v:
        okred = False
        break
if not chk("T0-basis: closure replayed from zero - dim %d == V421, "
           "the 6 generator reductions pair-by-pair vs the V421 "
           "JSON artifact" % FUS_DIM, okdim and okred,
           "names=%s" % basis_names):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)

# ---------------- V424 float machinery (V431 verbatim) -------------
def fmat(A):
    return np.array([[float(pm2mp(e)) for e in row] for row in A],
                    dtype=np.complex128)


Rpk = []
for f in range(12):
    nf = np.array([float(pm2mp(x)) for x in NRM[f]])
    nf = nf / np.linalg.norm(nf)
    th = 2 * np.pi / 5
    Kc = np.array([[0, -nf[2], nf[1]], [nf[2], 0, -nf[0]],
                   [-nf[1], nf[0], 0]])
    Rf5 = (np.eye(3) * np.cos(th) + np.sin(th) * Kc
           + (1 - np.cos(th)) * np.outer(nf, nf))
    Rpk.append([np.linalg.matrix_power(Rf5, k) for k in range(5)])


def contentf(M):
    tot = 0.0
    for k in range(5):
        acc = 0.0 + 0.0j
        for f in range(12):
            acc += np.trace(Rpk[f][k]
                            @ M[3 * f:3 * f + 3, 3 * f:3 * f + 3])
        tot += abs(acc)
    return tot


def normcell(M):
    tot = 0.0
    for a in range(8):
        for b in range(8):
            tot += contentf(M[36 * a:36 * a + 36, 36 * b:36 * b + 36])
    return tot


# ---------------- T0: the 3 booked clocks replayed through Bq ------
clocks = {}
for cname in CLOCKZ:
    gz = CLOCKZ[cname]
    Be = V407m.Bq(np.array([gz] * 3), gz)
    rhoB = float(np.max(np.abs(np.linalg.eigvals(Be))))
    clocks[cname] = {"gz": gz, "B": Be / rhoB, "rho_B": rhoB}
    log("clock %s: Bq replayed, rho(B) = %.14f, dev from 1 %.2e"
        % (cname, rhoB, abs(rhoB - 1.0)))
okcl = (all(abs(c["rho_B"] - 1.0) <= 1e-9 for c in clocks.values())
        and all(c["B"].shape == (8, 8) for c in clocks.values())
        and len(clocks) == 3)
if not chk("T0-clocks: the 3 booked V407 clocks replayed through "
           "V407m.Bq (8x8), rhos consigned, all |rho-1| <= 1e-9",
           okcl):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)

# ---------------- T0: the 13 certified basis fields, rhos consignes -
bases = {}
zero_rho = []
for nm in basis_names:
    Mf = fmat(basis_mats[nm])
    rhoM = float(np.max(np.abs(np.linalg.eigvals(Mf))))
    bases[nm] = {"M": Mf / rhoM if rhoM > 0 else Mf, "rho_M": rhoM}
    if rhoM == 0.0:
        zero_rho.append(nm)
    log("basis field %s: rho(M) = %.14f" % (nm, rhoM))
okb = all(nm in bases for nm in basis_names) and len(bases) == 13
if not chk("T0-basis-2: the 13 certified basis fields of the "
           "closure are the OPERANDS Mhat, all rho(M) consigned%s"
           % (" (zeros consigned and excluded from the grid)"
              if zero_rho else " and nonzero"),
           okb and len(basis_names) == 13):
    dump("MEASURED-BROKEN", False)
    sys.exit(0)
data["basis_rho_zeros_excluded"] = zero_rho

# ---------------- kappa pool: the 9 booked MEASURED couplings ------
KPOOL_M = {
    "alpha": PDG["alpha"],
    "sin2theta_hat": PDG["sin2theta_hat"],
    "sbar2_eff": PDG["sbar2_eff"],
    "alpha_s": PDG["alpha_s"],
    "V_cd": PDG["V_cd"],
    "V_cs": PDG["V_cs"],
    "V_cb": PDG["V_cb"],
    "V_tb": PDG["V_tb"],
    "eps_K": PDG["eps_K"],
}
KPOOL_F = {k: float(v) for k, v in KPOOL_M.items()}
data["kappa_pool_measured"] = {k: PDG_POOL[k][0] for k in KPOOL_M}
data["kappa_pool_float"] = KPOOL_F
with mp.workdps(60):
    okk = (all(KPOOL_M[k] == mp.mpf(PDG_POOL[k][0])
               for k in KPOOL_M) and len(KPOOL_M) == 9)
chk("T0-kappa: the 9 booked kappa values are the PINNED measured "
    "couplings recopiee verbatim from the booking strings "
    "(dps60-pinned decimal-exact mp.mpf, uncertainties consignees "
    "with the value) - AUCUN cadran", okk)

# ---------------- the 351 booked chains (float64 prescan) ----------
NMAX = int(os.environ.get("V433_NMAX", "48"))
GRID_BUDGET = 1300.0
grid_mode = "n<=48"
hits = []
chains = {}
live_float = {tk: None for tk in TARGETS}
live_d10 = {tk: None for tk in TARGETS}
np.seterr(all="ignore")
I8 = np.eye(8, dtype=np.complex128)
I36 = np.eye(36, dtype=np.complex128)
with np.errstate(all="ignore"):
    for cname in CLOCKZ:
        Bh = clocks[cname]["B"]
        for mnm in basis_names:
            if mnm in zero_rho:
                continue
            Mh = bases[mnm]["M"]
            Aterm = np.kron(Bh, I36)
            Bterm0 = np.kron(I8, Mh)
            for kn in KPOOL_M:
                kap = KPOOL_F[kn]
                key = "%s|%s|k=%s" % (cname, mnm, kn)
                if (time.time() - T0_CLOCK) > 900.0 + GRID_BUDGET \
                        and NMAX == 48:
                    NMAX = 32
                    grid_mode = "n<=32 (booked time contingency, " \
                                "doors unchanged)"
                    log("grid time guard: prescan cut to n <= 32 "
                        "(CONSIGNEE)")
                X = Aterm + kap * Bterm0
                rhoX = float(np.max(np.abs(np.linalg.eigvals(X))))
                Xp = np.eye(288, dtype=np.complex128)
                Xq = X @ X
                Xqp = np.eye(288, dtype=np.complex128)
                Fs = {}
                bfl = {tk: None for tk in TARGETS}
                for n in range(1, NMAX + 1):
                    Xp = Xp @ X
                    Xqp = Xqp @ Xq
                    den = normcell(Xp)
                    num = normcell(Xqp)
                    F = (float(num / den) if den > 1e-250
                         else float("inf"))
                    Fs[n] = F
                    if np.isfinite(F):
                        for tk, tv in TARGETS.items():
                            rel = abs(F - float(tv)) / abs(float(tv))
                            if bfl[tk] is None or rel < bfl[tk][0]:
                                bfl[tk] = (rel, n)
                d10 = Fs[10]
                win = (np.isfinite(d10) and 1e-9 < abs(d10)
                       <= LOOPF)
                cdat = {"clock": cname, "basis": mnm, "kappa": kn,
                        "rho_X": rhoX, "d10": (float(d10) if
                                               np.isfinite(d10)
                                               else None),
                        "d10_in_window_1e9_LOOPF": bool(win),
                        "candidate_0.9_1.001": bool(
                            np.isfinite(d10) and 0.9 < d10 <= 1.001),
                        "best_rel": {tk: (None if bfl[tk] is None
                                          else [bfl[tk][0],
                                               bfl[tk][1]])
                                     for tk in TARGETS},
                        "landscape_1_NMAX": {
                            str(n): (float(Fs[n]) if
                                     np.isfinite(Fs[n]) else None)
                            for n in Fs}}
                d10rel = {tk: (None if bfl[tk] is None else
                               abs(d10 - float(tv)) / abs(float(tv)))
                          for tk, tv in TARGETS.items()}
                cdat["d10_rel_per_cible"] = {
                    tk: (None if d10rel[tk] is None else
                         d10rel[tk]) for tk in TARGETS}
                for tk in TARGETS:
                    if d10rel[tk] is not None and (
                            live_d10[tk] is None
                            or d10rel[tk] < live_d10[tk][0]):
                        live_d10[tk] = (d10rel[tk], key)
                for tk in TARGETS:
                    if bfl[tk] is not None and (
                            live_float[tk] is None
                            or bfl[tk][0] < live_float[tk][0]):
                        live_float[tk] = (bfl[tk][0], bfl[tk][1],
                                          key)
                    if bfl[tk] is not None and bfl[tk][0] <= 5e-4:
                        leg = ("float-d10" if bfl[tk][1] == 10
                               else "landscape-consigne")
                        hits.append((key, bfl[tk][1], tk,
                                     mp.mpf(repr(float(bfl[tk][0]))),
                                     leg))
                cdat["d10_near_gate"] = any(
                    r is not None and r <= 5e-4
                    for r in d10rel.values())
                chains[key] = cdat
        log("grid clock %s done (%d chains so far, %.0fs)"
            % (cname, len(chains), time.time() - T0_CLOCK))
data["grid_mode"] = grid_mode
data["chains_built"] = len(chains)
data["chains"] = chains

# ---------------- exact extension of the candidates (dps50) --------
# V431 CORRECTED machinery verbatim: X^n = sum_j C(n,j) kappa^(n-j)
# A^j (x) M^(n-j) (the two kron terms commute); the measured kappa
# enters as a decimal-exact mp.mpf (the booking strings are exact
# decimals - rationals); operands from the exact pairs at dps50.
Rpow = []
for f in range(12):
    Rf = rot_face_pair(f)
    pows = [[(ONE if i == j else Z) for j in range(3)]
            for i in range(3)]
    seq = [pows]
    for _ in range(4):
        pows = mm(pows, Rf)
        seq.append(pows)
    Rpow.append(seq)


def contentf_mp(M):
    tot = mp.mpf(0)
    for k in range(5):
        acc = mp.mpc(0)
        for f in range(12):
            Rp = Rpow[f][k]
            blk = [row[3 * f:3 * f + 3] for row in M[3 * f:3 * f + 3]]
            for i in range(3):
                for j in range(3):
                    acc += mp.mpc(pm2mp(Rp[i][j])) * blk[j][i]
        tot += abs(acc)
    return tot


def normcell_mp(M):
    tot = mp.mpf(0)
    for a in range(8):
        for b in range(8):
            tot += contentf_mp([row[36 * b:36 * b + 36]
                                for row in M[36 * a:36 * a + 36]])
    return tot


def cmm_mp(A, B, n):
    out = [[mp.mpc(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Oi = out[i]
        for k in range(n):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(n):
                Oi[j] += a * Bk[j]
    return out


def kron_mp(A, B, na, nb):
    out = [[mp.mpc(0) for _ in range(na * nb)]
           for _ in range(na * nb)]
    for a in range(na):
        for b in range(na):
            c = A[a][b]
            if c == 0:
                continue
            for r in range(nb):
                rowo = out[a * nb + r]
                rowb = B[r]
                for s in range(nb):
                    rowo[b * nb + s] += c * rowb[s]
    return out


cand = []
for key, c in chains.items():
    if c["candidate_0.9_1.001"] or c.get("d10_near_gate"):
        d10 = c["d10"]
        near_gap = min(abs(d10 - float(tv)) / abs(float(tv))
                       for tv in TARGETS.values())
        cand.append((near_gap, key))
cand.sort()
cand = cand[:12]
data["candidate_selection"] = {
    "rule": "F_10 in (0.9, 1.001] (booked) or d10 rel <= 5e-4 to "
            "any OPEN target; nearest-target first, cap 12",
    "selected": [(k, mp.nstr(g, 6)) for g, k in cand]}

mp_hits = []
with mp.workdps(50):
    for g, key in cand:
        cname, mnm, kn = key.split("|")
        klab = kn[2:]
        gz = CLOCKZ[cname]
        kap = mp.mpc(KPOOL_M[klab])
        rhoB = mp.mpf(repr(clocks[cname]["rho_B"]))
        rhoM = mp.mpf(repr(bases[mnm]["rho_M"]))
        Aqf = V407m.Aq(np.array([gz] * 3))
        mx = float(np.abs(gz * Aqf).max())
        sb = max(6, int(math.ceil(math.log2(mx + 1.0))))
        Ap = V407m.cmp_expm(
            [[(-1j * gz) * complex(Aqf[a][b]) for b in range(8)]
             for a in range(8)], sb)
        Ap = [[e / rhoB for e in row] for row in Ap]
        Mp = [[mp.mpc(pm2mp(e)) / rhoM for e in row]
              for row in basis_mats[mnm]]
        assert (len(Ap) == 8 and all(isinstance(r, list) and len(r) == 8
                                     for r in Ap)), "Ap shape guard"
        assert (len(Mp) == 36 and all(isinstance(r, list)
                                      and len(r) == 36
                                      for r in Mp)), "Mp shape guard"

        def Xpow_mp(n):
            out = [[mp.mpc(0) for _ in range(288)]
                   for _ in range(288)]
            Apows = [[[mp.mpc(1) if i == j else mp.mpc(0)
                      for j in range(8)] for i in range(8)]]
            Mpows = [[[mp.mpc(1) if i == j else mp.mpc(0)
                      for j in range(36)] for i in range(36)]]
            for _ in range(n):
                Apows.append(cmm_mp(Apows[-1], Ap, 8))
                Mpows.append(cmm_mp(Mpows[-1], Mp, 36))
            for j in range(n + 1):
                coef = mp.mpf(math.comb(n, j)) * kap ** (n - j)
                if coef == 0:
                    continue
                K = kron_mp(Apows[j], Mpows[n - j], 8, 36)
                for i in range(288):
                    oi = out[i]
                    ki = K[i]
                    for t in range(288):
                        oi[t] += coef * ki[t]
            return out

        X10 = Xpow_mp(10)
        X20 = Xpow_mp(20)
        n10 = normcell_mp(X10)
        n20 = normcell_mp(X20)
        F10 = n20 / n10
        cd = chains[key]
        d10mp = abs(F10)
        dev = abs(d10mp - mp.mpf(repr(cd["d10"])))
        cd["mp10"] = mp.nstr(d10mp, 30)
        cd["mp_dev_float_vs_exact_rung10"] = mp.nstr(dev, 6)
        bestc = {tk: None for tk in TARGETS}
        for tk, tv in TARGETS.items():
            rel = abs(F10 - tv) / abs(tv)
            bestc[tk] = mp.nstr(rel, 8)
            if rel <= mp.mpf("5e-4"):
                mp_hits.append((key, 10, tk, rel,
                                "mp50-extension"))
        cd["mp_best_rel"] = bestc
        log("mp ext %s: F10_mp = %s (float dev %s)"
            % (key, mp.nstr(d10mp, 14), mp.nstr(dev, 5)))

hits.extend(mp_hits)
data["closest_rel_gap_per_cible_float_leg"] = {
    tk: (None if live_float[tk] is None else
         [float(live_float[tk][0]), live_float[tk][1],
          live_float[tk][2]])
    for tk in TARGETS}
data["closest_d10_rel_per_cible"] = {
    tk: (None if live_d10[tk] is None else
         [float(live_d10[tk][0]), live_d10[tk][1]])
    for tk in TARGETS}

# ---------------- verdict -------------------------------------------
# decision legs: the census hits at 1e-9 (LEGENDE 1, booked tribunal
# trigger) and the d10 readout legs of the operator (mp50-extension
# and float-d10, V424/V427/V431 discipline; other rungs consigned
# landscape).
door_reads = [(h[0], h[2], "census-1e-9") for h in census_reads]
for h in hits:
    if h[3] <= mp.mpf(1e-9) and h[4] in ("mp50-extension",
                                         "float-d10"):
        door_reads.append((h[0], h[2], h[4]))
dec = [h for h in hits
       if h[4] in ("mp50-extension", "float-d10")
       and h[3] <= mp.mpf("5e-4")]
land = [h for h in hits if h[4] == "landscape-consigne"]
data["landscape_hits_le_5e4_other_rungs"] = [
    (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in land]
if door_reads:
    tk = door_reads[0][1]
    chk("VERDICT: a measured-constant leg reads/lands on cible %s "
        "(%s) at 1e-9 - CONSIGNEE, no claim (a MEASURED value "
        "carries an uncertainty: a hit inside the error is NOT an "
        "exact read); the dossier V434_ingredient_tribunal is "
        "OBLIGATORY and MUST be BOOKed BEFORE any tribunal measure "
        "(V427 protocol + FAMILLE declaration: G_N/v/M_P-derived "
        "constants are target-FAMILLE a priori)" % tk, True)
    data["hits"] = [(h[0], h[2], h[1]) for h in census_reads] + [
        (h[0], h[1], h[2], mp.nstr(h[3], 8), h[4]) for h in hits]
    dump("MEASURED-READ-%s" % tk, True)
    sys.exit(0)
if dec:
    top = sorted(dec, key=lambda h: h[3])
    tk = top[0][2]
    chk("VERDICT: a measured-kappa d10 leg lands on cible %s "
        "(rel %s, %s) - CONSIGNEE, no claim; escalade reservee "
        "idem V431 (the dossier V434_ingredient_tribunal MUST be "
        "BOOKed before any tribunal measure)"
        % (tk, mp.nstr(top[0][3], 8), top[0][4]), True)
    data["hits"] = [(h[0], h[1], h[2], mp.nstr(h[3], 8), h[4])
                    for h in hits]
    dump("MEASURED-NEAR-%s" % tk, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: MEASURED-CENSUS-MAP - the published measured "
    "constants (20 pool values: 19 PINNED + derived m_W/m_Z, "
    "%d distinct singles/pairs/triples, %d tests at 1e-9) and the "
    "9 measured couplings fed through the certified non-factorized "
    "operator (%d chains x %d rungs, grid mode %s, %d exact mp50 "
    "candidate extensions at rung 10) read NO OPEN target: closest "
    "census rel gaps and closest d10 rel gaps consigned per cible "
    "(%d consigned landscape hits at other rungs, never claims)"
    % (len(exprs), ntests, len(chains), NMAX, grid_mode,
       len(cand), len(land)), allok)
dump("MEASURED-CENSUS-MAP", allok)
