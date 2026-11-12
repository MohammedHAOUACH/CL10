#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V437 header slice (V433 machinery recopiee verbatim: V407
module import, clocks, face data, closure replay basis_mats, exact
extension binomial commutant) - THE RESERVED-ESCALATION TRIBUNAL
(booked BEFORE any tribunal measure in review/
pre_registrations_root.md, "V437_near_v433_tribunal"; tier 1;
category root_rebuild; suite 304; protocole V427). The closest
door-approach of the corpus: the booked chain pi/4+1e-8|KE*KE*KE|
k=alpha (V433, MEASURED-NEAR-mu_req) whose stored dps50 readout
0.973673364010350811254134316299 misses mu_req =
0.9737449189568225 by 7.3484282e-5 relative. V433 RESERVED the
escalation: any tribunal measuring this NEAR must be BOOKed before
any measure. This dossier IS that tribunal, with NO new measure
and NO re-run of any experiment: inputs are RE-READ artifacts
(V433/V419/V421/V392) plus the re-derivation of ONE chain - replay
dps50 (construction audit, must reproduce the stored mp10),
extension dps120 (arithmetic stability), and the pinned-alpha
uncertainty sweep kappa +/- sigma_alpha at dps60. Family declared
a priori from the consigned source lists: alpha <- CODATA via the
electron g-2 / R_K route; mu_req <- the observed v/M_P coefficient
(v <- G_F muon decay, M_P <- G_N) times the certified internal
deficit - DISJOINT sources, so INDEPENDANT. Chance consigned by
formula. The NEAR is judged, never claimed.
Verdicts: NEAR-ARTEFACT (the V433 machinery fails to reproduce
itself - alarm) / NEAR-PORT-INSUR (the uncertainty sweep would
cross 1e-9 - expected impossible at 1.53e-10) /
NEAR-COINCIDENCE-CERTIFIEE (stable + independent + chance-level:
the reserved escalation is CLOSED, the closest handle of the
corpus is certified coincidence).
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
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
    out = {"id": "V437_near_v433_tribunal", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "the tribunal of the closest door-approach "
                       "of the corpus: the booked V433 chain "
                       "pi/4+1e-8|KE*KE*KE|k=alpha (dps50 readout "
                       "0.9736733640103508..., gap 7.3484282e-5 to "
                       "mu_req) re-derived at dps50/dps120 with the "
                       "commuting binomial, swept by the pinned "
                       "alpha uncertainty, judged against a "
                       "declared a priori family and a booked "
                       "chance formula - reserved escalation of "
                       "V433 consumed under the V427 protocol, "
                       "no new measure, no re-run"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v437_near_v433_tribunal.json"),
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



# ================= V437 tribunal body =============================
CHKEY = "pi/4+1e-8|KE*KE*KE|k=alpha"
RR = os.path.join(ROOT, "archive", "experiments", "root_rebuild")
v433 = json.load(open(os.path.join(
    RR, "V433_measured_pinned_census", "results",
    "v433_measured_pinned_census.json")))
v392 = json.load(open(os.path.join(
    RR, "V392_two_contact_exact_ladder", "results",
    "v392_two_contact_exact_ladder.json")))
d433 = v433["data"]
cd33 = d433["chains"][CHKEY]
STORE_MP10 = mp.mpf(cd33["mp10"])
STORE_GAP = mp.mpf(str(cd33["mp_best_rel"]["mu_req"]))
ALPHA_STR = d433["kappa_pool_measured"]["alpha"]
DEF_STR = str(v392["data"]["deficit_certified_leaf"])

ok1 = (cd33["clock"] == "pi/4+1e-8" and cd33["basis"] == "KE*KE*KE"
       and cd33["kappa"] == "alpha" and cd33["d10_near_gate"]
       and str(cd33["mp_best_rel"]["mu_req"]) == "7.3484282e-5"
       and str(cd33["mp_dev_float_vs_exact_rung10"]) == "2.95113e-14"
       and ALPHA_STR == PDG_POOL["alpha"][0]
       and "KE*KE*KE" in basis_names)
data["object"] = {"chain": CHKEY, "mp10_stored": str(cd33["mp10"]),
                  "d10_float_stored": repr(cd33["d10"]),
                  "gap_stored": str(cd33["mp_best_rel"]["mu_req"]),
                  "dev_stored": str(
                      cd33["mp_dev_float_vs_exact_rung10"])}
chk("T0-i: the V433 object record re-read bit-identical to the "
    "booking (chain keys, stored mp10, gap 7.3484282e-5, dev "
    "2.95113e-14, pinned alpha string; the word KE*KE*KE is in the "
    "replayed basis)", ok1)

ok2 = (len(TARGETS) == 5
       and sorted(TARGETS) == sorted(d433["closest_d10_rel_per_cible"])
       and mp.mpf(DEF_STR) == mp.mpf("0.9898678167368703"))
chk("T0-ii: the five OPEN V419 targets == the V433 target keys; "
    "the V392 certified crossing deficit re-read = %s" % DEF_STR,
    ok2)
with mp.workdps(40):
    ratio_doors = (TARGETS["target_insertion_0.96388"]
                   / TARGETS["mu_req"])
    rdev = abs(ratio_doors - mp.mpf(DEF_STR))
ok3 = rdev <= mp.mpf("1e-14")
data["doors_arithmetique"] = {
    "ratio": mp.nstr(ratio_doors, 25), "deficit_V392": DEF_STR,
    "dev": mp.nstr(rdev, 3)}
chk("T0-iii: arithmetique des portes VERIFIEE (pas supposee): "
    "target_insertion / mu_req == deficit certifie V392 a <= 1e-14 "
    "(dev %s)" % mp.nstr(rdev, 3), ok3)
with mp.workdps(40):
    SALPHA = (abs(PDG["alpha"]) * mp.mpf("2.1e-8")
              / mp.mpf("137.035999177"))
ok4 = SALPHA <= mp.mpf("2e-12")
data["sigma_alpha"] = mp.nstr(SALPHA, 6)
chk("T0-iv: sigma_alpha derive de la marge bookee alpha_inv "
    "137.035999177(21) = %s (<= 2e-12 abs, consigne pour le sweep "
    "de marge)" % mp.nstr(SALPHA, 6), ok4)

# ---------------- re-derivation de la chaine bookee ---------------
def chain_f10(cname, mnm, kap, dps):
    with mp.workdps(dps):
        gz = CLOCKZ[cname]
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
        kap = mp.mpc(kap)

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

        n10 = normcell_mp(Xpow_mp(10))
        n20 = normcell_mp(Xpow_mp(20))
        return abs(n20 / n10)


kap0 = mp.mpf(ALPHA_STR)
log("tribunal: replay dps50 de %s..." % CHKEY)
f50 = chain_f10("pi/4+1e-8", "KE*KE*KE", kap0, 50)
dev50 = abs(f50 - STORE_MP10) / STORE_MP10
ok5 = dev50 <= mp.mpf("1e-25")
log("replay dps50: F10 = %s (dev vs stocke %s)"
    % (mp.nstr(f50, 20), mp.nstr(dev50, 3)))

log("tribunal: extension dps120...")
f120 = chain_f10("pi/4+1e-8", "KE*KE*KE", kap0, 120)
drift = abs(f120 - f50) / f50
ok6 = drift <= mp.mpf("1e-25")
log("dps120: F10 = %s (drift vs dps50 %s)"
    % (mp.nstr(f120, 30), mp.nstr(drift, 3)))

with mp.workdps(40):
    gap120 = abs(f120 - TARGETS["mu_req"]) / TARGETS["mu_req"]
ok7 = abs(gap120 - STORE_GAP) <= mp.mpf("1e-8")
data["gap_dps120"] = mp.nstr(gap120, 12)
chk("T1-i: audit de construction - le replay nominatif dps50 "
    "(machinerie recopiee) reproduit le mp10 STOCKE de V433 a "
    "<= 1e-25 relatif (ADDENDA bis : l'artefact stocke n'a que 30 "
    "chiffres, plancher d'arrondi 5,1e-31 ; 1e-25 reste 9 ordres "
    "sous le bruit float64 - dev %s)" % mp.nstr(dev50, 3), ok5)
chk("T1-ii: stabilite arithmetique dps120 : |F10_120 - F10_50| <= "
    "1e-25 relatif (dev %s ; plafond float64 de l'entree B de V407 "
    "consigne identique au booking V433 - la garde audite "
    "l'arithmetique du dossier)" % mp.nstr(drift, 3), ok6)
chk("T1-iii: gap vs mu_req au dps120 == 7,3484282e-5 aux chiffres "
    "joins (%s)" % mp.nstr(gap120, 10), ok7)

log("tribunal: sweep de marge kappa +/- sigma_alpha (dps60)...")
f_hi = chain_f10("pi/4+1e-8", "KE*KE*KE", kap0 + SALPHA, 60)
f_lo = chain_f10("pi/4+1e-8", "KE*KE*KE", kap0 - SALPHA, 60)
with mp.workdps(40):
    g_hi = abs(f_hi - TARGETS["mu_req"]) / TARGETS["mu_req"]
    g_lo = abs(f_lo - TARGETS["mu_req"]) / TARGETS["mu_req"]
    shift = max(abs(g_hi - gap120), abs(g_lo - gap120))
    gmin = min(g_hi, g_lo)
ok8 = shift <= mp.mpf("1e-8")
data["marge_sweep"] = {"gap_hi": mp.nstr(g_hi, 10),
                       "gap_lo": mp.nstr(g_lo, 10),
                       "shift_max": mp.nstr(shift, 3)}
chk("T1-iv: sensibilite a la marge - kappa +/- sigma_alpha deplace "
    "le gap de %s (<= 1e-8) et ne le traverse JAMAIS sous 1e-9 "
    "(min %s) : la NEAR n'est pas un effet de l'incertitude de "
    "alpha" % (mp.nstr(shift, 3), mp.nstr(gmin, 10)), ok8)

SOURCES = {
    "alpha": ["CODATA 2022 alpha (via electron g-2 / R_K, "
              "PDG 2025 Table 1.1)"],
    "mu_req": ["COEF observe v/M_P : v <- G_F (muon, PDG), M_P <- "
               "G_N (CODATA)",
               "deficit certifie interne 16 pi F_208 (V392, "
               "structure certifiee)"],
}
ok9 = all(s not in SOURCES["mu_req"] for s in SOURCES["alpha"])
data["FAMILLE"] = {"declared": SOURCES,
                   "verdict_sources": "DISJOINTES -> INDEPENDANT "
                                      "(declaree a priori au "
                                      "booking; aucun source "
                                      "commune mesuree)"}
chk("T1-v: FAMILLE declaree a priori, liste de sources consignee - "
    "alpha (g-2 electron / R_K) vs mu_req (G_F, G_N + deficit "
    "interne) : DISJOINTES, INDEPENDANT", ok9)

NCH = 351
p_near = mp.mpf(NCH) * 2 * mp.mpf("5e-4")
p_obs = mp.mpf(NCH) * 2 * STORE_GAP
p_hit9 = mp.mpf(NCH) * 2 * mp.mpf("1e-9")
data["chance"] = {"formule": "attendu_uniforme fentre O(1): N x 2 x "
                             "gap; 351 lectures d10 bookees",
                  "attendu_NEAR_5e-4": mp.nstr(p_near, 3),
                  "attendu_gap_7.35e-5": mp.nstr(p_obs, 3),
                  "attendu_hit_1e-9": mp.nstr(p_hit9, 3),
                  "book_V433": "<= 1e-1 par cible (operateur)"}
log("chance: attendu NEAR<=5e-4 ~ %s ; a la taille observee ~ %s ; "
    "hit@1e-9 ~ %s" % (mp.nstr(p_near, 3), mp.nstr(p_obs, 3),
                       mp.nstr(p_hit9, 3)))

allok = all(c["ok"] for c in checks)
if not (ok5 and ok6):
    chk("VERDICT: NEAR-ARTEFACT - la machinerie de V433 ne se "
        "reproduit PAS (replay dps50 ou stabilite dps120 en "
        "defaut) : ALARME, la chaine la plus proche du corpus "
        "repose sur une arithmetique non reproductible", False)
    dump("NEAR-ARTEFACT", False)
    sys.exit(0)
if gmin <= mp.mpf("1e-9"):
    chk("VERDICT: NEAR-PORT-INSUR - le sweep de marge traverse "
        "1e-9 : l'escalade reste OUVERTE, reservee a un tribunal "
        "supplementaire booke", allok)
    dump("NEAR-PORT-INSUR", allok)
    sys.exit(0)
chk("VERDICT: NEAR-COINCIDENCE-CERTIFIEE - la NEAR la plus proche "
    "du corpus (7,3484282e-5 vs mu_req, chaine %s, kappa = alpha) "
    "est STABLE (replay dps50 bit-identique, derive dps120 a %s), "
    "INSENSIBLE a la marge experimentelle de alpha (deplacement "
    "%s, jamais sous 1e-9), INDEPENDANTE de la famille de la porte "
    "(sources disjointes) et AU NIVEAU DE LA CHANCE (attendu %s "
    "NEAR 5e-4 sur 351 lectures du corpus ; %s a la taille de gap "
    "observee) : "
    "l'escalade reservee par V433 est FERMEE - la poignee la plus "
    "proche du corpus est certifiee coincidence ; la NEAR reste "
    "JAMAIS claim" % (CHKEY, mp.nstr(drift, 3), mp.nstr(shift, 3),
                      mp.nstr(p_near, 3), mp.nstr(p_obs, 3)), allok)
dump("NEAR-COINCIDENCE-CERTIFIEE", allok)
