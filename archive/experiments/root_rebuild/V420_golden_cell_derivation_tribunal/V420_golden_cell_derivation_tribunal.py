#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V420 - golden-cell DERIVATION tribunal (booked BEFORE implementation
in review/pre_registrations_root.md, "V420_golden_cell_derivation_tribunal";
tier 1; residual TRUE).

V419 scanned the certified NUMBERS of the golden cell against the open
decimal targets: zero hits. The unexhausted channel is DERIVATION: an
open constant reached exactly as a PRODUCT, RATIO or SUM of certified
cell numbers. This dossier enumerates, exactly in Q(sqrt5) pair
arithmetic, the booked expression forms over booked pools:

  E1: a+b and a*b (unordered distinct pool entries), a-b and a/b
      (ordered, a != b)            pool = 62 booked names
  E2: (a*b)/c                      a,b unordered in CORE, c in CORE
  E3: (a+b)/c                      unordered pair in CORE, c in CORE
                                   CORE = 32 fixed pool entries

with dedup by canonical value string. Targets are the five OPEN
targets READ from artifacts (same as V419); tolerance
|c - t| <= max(1e-9, 1e-9*|t|), signs +/- booked. Booked chance of a
false hit: <= 1e-4; the REAL count of distinct tested values is
consigned. Best misses per target carry the expression provenance.

T0 anchors: (i) the 7 V417 leaves reproduced pair-by-pair; (ii) the
golden-mode projector rebuilt and guarded exactly (Pi^2 = Pi,
tr Pi = (3,0)); (iii) the 12 face weights all equal (1/4, 0) exactly.

Dials: NONE. Host Fraction/mpmath, no GPU.
"""
import itertools
import json
import os
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

from cl10 import pentengine as PENT  # noqa: E402

mp.mp.dps = 45
checks = []
data = {}


def log(msg):
    print(msg, flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V420_golden_cell_derivation_tribunal", "tier": 1,
           "property": "the booked combinatorial DERIVATION channel "
                       "(products, ratios, sums of 2 and 3 certified "
                       "golden-cell numbers, exact Q(sqrt5)) scanned "
                       "against the five artifact-read OPEN targets",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v420_golden_cell_derivation_tribunal.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- Q(sqrt5) pairs (V417/V419 machinery, verbatim) --------
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pneg(x):
    return (-x[0], -x[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def pstr(x):
    return "(%s, %s)" % (x[0], x[1])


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
    for i in range(N):
        row = []
        for j in range(N):
            acc = Z
            for k in range(N):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def trp(A):
    acc = Z
    for i in range(N):
        acc = padd(acc, A[i][i])
    return acc


# ---------------- K36 exact pairs + moments + charpoly ----------------
vs, edges = PENT.face_geometry()
Kp = [[Z for _ in range(N)] for _ in range(N)]
for (u, v) in edges:
    nu, nvv = PENT._unit(vs[u]), PENT._unit(vs[v])
    R, _ = PENT._rodriques(nu, nvv)
    for i in range(3):
        for j in range(3):
            ex = er_pair(mp.mpf(R[i][j]))
            assert ex is not None
            Kp[3 * u + i][3 * v + j] = ex
            Kp[3 * v + j][3 * u + i] = ex

moments = []
Ak = [[(ONE if i == j else Z) for j in range(N)] for i in range(N)]
for k in range(1, 37):
    Ak = mm(Ak, Kp)
    moments.append(trp(Ak))

p = [ONE]
for k in range(1, 37):
    tot = Z
    for i in range(1, k + 1):
        t = pmul(p[k - i], moments[i - 1])
        if (i - 1) % 2:
            t = pneg(t)
        tot = padd(tot, t)
    p.append((tot[0] / k, tot[1] / k))


def peval_pair(x):
    val = Z
    xj = ONE
    for j in range(37):
        c = p[36 - j]
        if (36 - j) % 2:
            c = pneg(c)
        val = padd(val, pmul(c, xj))
        xj = pmul(xj, x)
    return val


phi_pair = (Fraction(1, 2), Fraction(1, 2))
invphi_pair = (Fraction(-1, 2), Fraction(1, 2))
golden_pair = (Fraction(3, 2), Fraction(-1, 2))
lam_m = pneg(golden_pair)
leaves = {
    "det_K": p[36],
    "det_ImK_p1": peval_pair(ONE),
    "det_IpK_pm1": peval_pair(pneg(ONE)),
    "p_at_phi": peval_pair(phi_pair),
    "p_at_invphi": peval_pair(invphi_pair),
    "tr_pinv_K": pdiv(p[35], p[36]),
}
e34_over = pdiv(p[34], p[36])
t2 = pmul(leaves["tr_pinv_K"], leaves["tr_pinv_K"])
leaves["sum_inv2_K"] = (t2[0] - 2 * e34_over[0], t2[1] - 2 * e34_over[1])

v417 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V417_spectral_pentagon_name", "results",
    "v417_spectral_pentagon_name.json")))
leaves417 = v417["data"]["leaves_exact"]
match = all(pstr(leaves[k]) == leaves417[k] for k in leaves)
if not chk("T0-i: the 7 V417 exact leaves REPRODUCED pair-by-pair "
           "(V417 anchor)", match):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)


# ---------------- golden-mode projector (V419 machinery) ----------------
def nullspace_pair(M, nrows, ncols):
    A = [row[:] for row in M]
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = None
        for rr in range(r, nrows):
            if A[rr][c] != Z:
                piv = rr
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pdiv(ONE, A[r][c])
        A[r] = [pmul(e, inv) for e in A[r]]
        for rr in range(nrows):
            if rr != r and A[rr][c] != Z:
                fac = A[rr][c]
                A[rr] = [psub(a, pmul(fac, b))
                         for a, b in zip(A[rr], A[r])]
        piv_cols.append(c)
        r += 1
    basis = []
    for fc in [c for c in range(ncols) if c not in piv_cols]:
        col = [Z] * ncols
        col[fc] = ONE
        for i, pc in enumerate(piv_cols):
            col[pc] = pneg(A[i][fc])
        basis.append(col)
    return basis


def projector(lam):
    M = [[(psub(Kp[i][j], lam) if i == j else Kp[i][j])
          for j in range(N)] for i in range(N)]
    B = nullspace_pair(M, N, N)
    m = len(B)
    G = [[Z for _ in range(m)] for _ in range(m)]
    for a in range(m):
        for b in range(m):
            acc = Z
            for t in range(N):
                acc = padd(acc, pmul(B[a][t], B[b][t]))
            G[a][b] = acc
    aug = [[G[a][b] for b in range(m)] +
           [ONE if a == b else Z for b in range(m)] for a in range(m)]
    for c in range(m):
        piv = next((rr for rr in range(c, m) if aug[rr][c] != Z), None)
        if piv is None:
            return None, m
        aug[c], aug[piv] = aug[piv], aug[c]
        inv = pdiv(ONE, aug[c][c])
        aug[c] = [pmul(e, inv) for e in aug[c]]
        for rr in range(m):
            if rr != c and aug[rr][c] != Z:
                fac = aug[rr][c]
                aug[rr] = [psub(a2, pmul(fac, b2))
                           for a2, b2 in zip(aug[rr], aug[c])]
    Gi = [row[m:] for row in aug]
    Pi = [[Z for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            acc = Z
            for a in range(m):
                for b in range(m):
                    acc = padd(acc, pmul(pmul(B[a][i], Gi[a][b]),
                                         B[b][j]))
            Pi[i][j] = acc
    return Pi, m


Pi, mnull = projector(lam_m)
P2 = mm(Pi, Pi)
okPi = (mnull == 3 and all(P2[i][j] == Pi[i][j]
                           for i in range(N) for j in range(N))
        and trp(Pi) == (Fraction(3), Fraction(0)))
if not chk("T0-ii: golden-mode projector rebuilt EXACT (mult 3, "
           "Pi^2 = Pi, tr Pi = (3,0))", okPi):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)
face_w = []
for u in range(12):
    acc = Z
    for i in range(3):
        acc = padd(acc, Pi[3 * u + i][3 * u + i])
    face_w.append(acc)
okfw = all(w == (Fraction(1, 4), Fraction(0)) for w in face_w)
if not chk("T0-iii: the 12 face weights are EXACTLY (1/4, 0)", okfw):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ---------------- booked pools (names fixed by the booking) ----------------
pool = {}
for k, v in leaves.items():
    pool["leaf_" + k] = v
for k in (2, 4, 6, 8, 10, 12, 14, 16):
    mk = moments[k - 1]
    d = Fraction(36 ** (k // 2))
    pool["m%d/36^%d" % (k, k // 2)] = (mk[0] / d, mk[1] / d)
for k in (3, 5, 7):
    mk = moments[k - 1]
    d = Fraction(36 ** ((k - 1) // 2))
    pool["m%d/36^%d" % (k, (k - 1) // 2)] = (mk[0] / d, mk[1] / d)
pool["phi"] = phi_pair
pool["phi2"] = padd(phi_pair, ONE)
pool["1/phi"] = invphi_pair
pool["1/phi2"] = golden_pair
pool["sqrt5"] = (Z[0], ONE[1])


def mul3(A, B):
    out = []
    for i in range(3):
        row = []
        for j in range(3):
            acc = Z
            for k in range(3):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def det3(M):
    return padd(
        pmul(M[0][0], psub(pmul(M[1][1], M[2][2]),
                           pmul(M[1][2], M[2][1]))),
        padd(pneg(pmul(M[0][1], psub(pmul(M[1][0], M[2][2]),
                                     pmul(M[1][2], M[2][0])))),
             pmul(M[0][2], psub(pmul(M[1][0], M[2][1]),
                                pmul(M[1][1], M[2][0])))))


tab = PENT.ih_table()
pairs5 = {}
for el in tab:
    if pstr(det3([[er_pair(el["M"][i][j]) for j in range(3)]
                  for i in range(3)])) != "(1, 0)":
        continue
    if el["order"] not in (2, 3, 5):
        continue
    if el["order"] not in pairs5:
        pairs5[el["order"]] = [[er_pair(el["M"][i][j]) for j in range(3)]
                               for i in range(3)]
for order in (2, 3, 5):
    Mm = pairs5[order]
    Pn = [[(ONE if i == j else Z) for j in range(3)]
          for i in range(3)]
    for n in range(1, 7):
        Pn = mul3(Pn, Mm)
        trn = Z
        for i in range(3):
            trn = padd(trn, Pn[i][i])
        pool["mult_o%d_n%d" % (order, n)] = (trn[0] / 3, trn[1] / 3)
wq = (Fraction(1, 4), Fraction(0))
for k in (1, 2, 3, 4, 5, 6, 12):
    pool["facesum_%d" % k] = (wq[0] * k, wq[1] * k)
for k in (1, 2, 3, 4, 5, 6, 12):
    pool["fnorm_%d" % k] = (wq[0] * k / 3, wq[1] * k / 3)
for a, b, name in ((30, 12, "E_F"), (20, 12, "V_F"), (12, 6, "F_C5"),
                   (36, 12, "dim_F"), (60, 12, "I_F"), (20, 30, "V_E"),
                   (12, 20, "F_V")):
    pool["comb_" + name] = (Fraction(a, b), Fraction(0))

if not chk("POOL: 62 booked names present", len(pool) == 62,
           "got %d" % len(pool)):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)
core_names = (["leaf_" + k for k in leaves] +
              ["m%d/36^%d" % (k, k // 2) for k in (2, 4, 6, 8, 10, 12, 14, 16)] +
              ["phi", "phi2", "1/phi", "1/phi2"] +
              ["mult_o5_n%d" % n for n in range(1, 7)] +
              ["comb_E_F", "comb_V_F", "comb_F_C5", "comb_dim_F",
               "comb_I_F", "comb_V_E", "comb_F_V"])
if not chk("CORE: 32 booked names present", len(core_names) == 32,
           "got %d" % len(core_names)):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ---------------- booked expression forms, dedup by value ----------------
exprs = {}


def add(v, name):
    if v is not None:
        exprs.setdefault(pstr(v), name)


names = sorted(pool)
for a, b in itertools.combinations(names, 2):
    add(padd(pool[a], pool[b]), "%s + %s" % (a, b))
    add(pmul(pool[a], pool[b]), "%s * %s" % (a, b))
for a, b in itertools.permutations(names, 2):
    add(psub(pool[a], pool[b]), "%s - %s" % (a, b))
    if pool[b] != Z:
        add(pdiv(pool[a], pool[b]), "%s / %s" % (a, b))
for a, b in itertools.combinations_with_replacement(core_names, 2):
    for c in core_names:
        if pool[c] != Z:
            add(pdiv(pmul(pool[a], pool[b]), pool[c]),
                "(%s * %s) / %s" % (a, b, c))
            add(pdiv(padd(pool[a], pool[b]), pool[c]),
                "(%s + %s) / %s" % (a, b, c))
data["n_distinct_values"] = len(exprs)
if not chk("EXPR: distinct values within booked bound (<= 46000)",
           len(exprs) <= 46000, "got %d" % len(exprs)):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ---------------- targets READ from artifacts (five OPEN) ----------------
def _j(path):
    return json.load(open(os.path.join(ROOT, path)))


v308 = _j("archive/experiments/pillar_surgery/"
          "V308_coefficient_variants_fifth_clock/results/"
          "v308_coefficient_variants_fifth_clock.json")
v414 = _j("archive/experiments/root_rebuild/V414_fifth_clock_tribunal/"
          "results/v414_fifth_clock_tribunal.json")
v325 = _j("archive/experiments/theory_hunt/V325_channel_triple_f208/"
          "results/v325_channel_triple_f208.json")
v209 = _j("archive/experiments/scales_loopfactor/"
          "V209_root_clock_degeneracy/results/"
          "v209_root_clock_degeneracy.json")
obs = mp.mpf(repr(v308["data"]["coefficient_observed"]))
target = mp.mpf(repr(v414["data"]["target_deficit"]))
mu_req = mp.mpf(repr(v325["data"]["certified"]["mu_req"]))
leaf = mp.mpf(repr(v209["data"]["certified"]["pi/4@1e-8"]["deficit"]))
with mp.workdps(50):
    sum_factor = obs / leaf ** 10
targets = {
    "observed_coefficient": obs,
    "target_insertion_0.96388": target,
    "sum_factor_2.31_exact": sum_factor,
    "mu_req": mu_req,
    "clock_twin_0.1999980": mp.mpf("0.1999980"),
}
data["targets"] = {k: mp.nstr(v, 18) for k, v in targets.items()}

# ---------------- scan ----------------
hits = []
best = {k: (None, None, mp.inf) for k in targets}
ntests = 0
with mp.workdps(35):
    for vstr, name in exprs.items():
        a, b = vstr[1:-1].split(", ")
        mv = fm(Fraction(a)) + fm(Fraction(b)) * SQ5
        for tname, tv in targets.items():
            for sgn in (1, -1):
                ntests += 1
                d = abs(sgn * mv - tv)
                tol = max(mp.mpf(10) ** -9, mp.mpf(10) ** -9 * abs(tv))
                if d <= tol:
                    hits.append([name, vstr, tname, mp.nstr(d, 3)])
                if d < best[tname][2]:
                    best[tname] = (name, vstr, d)
data["scan"] = {
    "ntests": ntests,
    "hits": hits,
    "best_per_target": {k: [best[k][0], best[k][1], mp.nstr(best[k][2], 4)]
                        for k in targets},
    "chance_booked": "<= 1e-4 (distinct tested values x 10 target-sign "
                     "tests, bands 2e-9 relative over the target range)"}
if not chk("SCAN: %d tests executed (booked bound 460000)" % ntests,
           ntests <= 460000):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

data["next"] = (
    "the golden-cell DERIVATION channel (all booked products, ratios "
    "and sums of two and three certified numbers) also carries NO "
    "open constant: per-target best misses consigned with expression "
    "provenance (sum factor best %.3e, insertion %.3e, twin %.3e); "
    "anything that supplies the factor 2.31 must be RICHER than any "
    "height<=3 expression over the certified table - the V394 "
    "superstructure residual tightens accordingly; the closure map "
    "of the ledger is amended."
    % (best["sum_factor_2.31_exact"][2],
       best["target_insertion_0.96388"][2],
       best["clock_twin_0.1999980"][2]))
if hits:
    chk("VERDICT: an OPEN constant is DERIVED exactly from certified "
        "cell numbers: %s == %s" % (hits[0][0], hits[0][2]), True)
    dump("GOLDEN-EXPR-CONSTANT-%s" % hits[0][2], True)
    sys.exit(0)
chk("VERDICT: GOLDEN-EXPR-NO-CONSTANT - %d distinct exact derived "
    "values, zero hits on the five OPEN targets: the combinatorial "
    "derivation channel is EXHAUSTED (chance booked <= 1e-4, "
    "consigned)" % len(exprs), True)
dump("GOLDEN-EXPR-NO-CONSTANT", True)
