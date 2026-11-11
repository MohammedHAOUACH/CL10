#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V419 - golden-cell constant archaeology (booked BEFORE
implementation in review/pre_registrations_root.md,
"V419_golden_cell_constant_archaeology"; tier 1; residual TRUE).

Does the golden cell (V358/V417/V418: K36 with entries exact in
Q(sqrt5), PENTGAP-EXACT triple root, golden multiplier phi/3) carry
IN EXACT the constants the theory seeks without producing them?
Paper l.877: the observed value requires a sum factor 2.31
("non-integer over exactly equal channels, realized by no node
set") and an insertion amplitude 0.9638787569864106; O1/O7 record
"no relation exists" over polynomial boxes. V417: zero hits over the
7 leaves. This dossier: the COMPLETE certified constant table of the
cell - all exact in Q(sqrt5) pair arithmetic - scanned against the
consigned target list (targets READ from artifacts, never hardcoded).

Table: (a) the 7 V417 leaves re-read AND reproduced exact by the
V417 machinery re-run (anchor); (b) normalized moments m2..m16;
(c) phi, phi^2, 1/phi, 1/phi^2 = PENTGAP; (d) class multipliers
tr(R^n)/3 over the proper classes, zeta5-periodic; (e) EXACT face
projectors of the two golden modes (nullspace Gauss-Jordan over
Q(sqrt5), Pi = B(B^T B)^-1 B^T; guards Pi^2 = Pi, symmetric, K Pi =
lam Pi, tr Pi = 3 - ALL EXACT) with per-face weights and face-orbit
sums; (f) dodecahedral combinatorics 12/30/20 and ratios (20/12 =
5/3 the already-imbedded unification factor - recorded separately);
(g) trace ratios m4/m2^2, m6/m2^3, m2/36, m2/4.

Dials: NONE. Host Fraction/mpmath, no GPU.
"""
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

mp.mp.dps = 60
checks = []
data = {}


def log(msg):
    print(msg, flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V419_golden_cell_constant_archaeology", "tier": 1,
           "property": "the complete certified exact constant table of "
                       "the golden cell (leaves, normalized moments, "
                       "golden powers, zeta5 class multipliers, EXACT "
                       "golden-mode projectors and face weights, "
                       "dodecahedral combinatorics, trace ratios) "
                       "scanned against the artifact-read open targets",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v419_golden_cell_constant_archaeology.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- Q(sqrt5) pairs (V417 corrected, verbatim) ----------------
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


# ---------------- K36 exact pairs + moments ----------------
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
data["moments_m1_m2_m4"] = [pstr(moments[i]) for i in (0, 1, 3)]

# charpoly via Newton sums + the 7 leaves (V417 path re-run)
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
if not chk("T0-i: the 7 V417 exact leaves REPRODUCED pair-by-pair by "
           "this run's machinery (V417 anchor)", match):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ---------------- EXACT golden-mode projectors ----------------
golden_pair = (Fraction(3, 2), Fraction(-1, 2))
lam_m = pneg(golden_pair)  # -(3-sqrt5)/2


def nullspace_pair(M, nrows, ncols):
    """Gauss-Jordan over Q(sqrt5); returns basis columns (list of
    column vectors) of the nullspace of M."""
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
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fc in free:
        col = [Z] * ncols
        col[fc] = ONE
        for i, pc in enumerate(piv_cols):
            col[pc] = pneg(A[i][fc])
        basis.append(col)
    return basis


def projector(lam):
    M = [[(psub(Kp[i][j], psub(lam, Z) if i == j else Z))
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
    # invert G (m x m) over the field by Gauss-Jordan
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


proj_devs = {}
weights = {}
# V417 certified: -1/phi^2 IS a root with multiplicity 3; the plus form
# is NOT a root (p_at_plus_form_EXACT != 0). Tribunal = exact projector
# for the minus mode; exact non-root certificate for the plus form.
pi_plus_form417 = v417["data"]["PENTGAP_exact"]["p_at_plus_form_EXACT"]
oknonroot = pstr(peval_pair(golden_pair)) == pi_plus_form417
if not chk("T0-iii: p(+1/phi^2-form) EXACTLY equals V417's "
           "p_at_plus_form_EXACT (non-root certificate reproduced "
           "pair-by-pair)", oknonroot):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)
for lname, lam, isroot in (("minus_golden", lam_m, True),
                           ("plus_golden", golden_pair, False)):
    Pi, m = projector(lam)
    if not isroot:
        proj_devs[lname] = {"mult_nullspace": m,
                            "not_a_root_as_expected": m == 0}
        continue
    # Pi^2 == Pi, symmetric, K Pi == lam Pi, tr Pi == 3  (all exact)
    P2 = mm(Pi, Pi)
    e2 = all(P2[i][j] == Pi[i][j]
             for i in range(N) for j in range(N))
    es = all(Pi[i][j] == Pi[j][i]
             for i in range(N) for j in range(N))
    KP = mm(Kp, Pi)
    eK = all(KP[i][j] == pmul(lam, Pi[i][j])
             for i in range(N) for j in range(N))
    trP = trp(Pi)
    w = {}
    for u in range(12):
        acc = Z
        for i in range(3):
            acc = padd(acc, Pi[3 * u + i][3 * u + i])
        w[u] = acc
    weights[lname] = w
    proj_devs[lname] = {"mult_nullspace": m,
                        "Pi2_eq_Pi_exact": e2,
                        "Pi_symmetric_exact": es,
                        "KPi_eq_lamPi_exact": eK,
                        "tr_Pi": pstr(trP)}
# opposite-face pair sums (exact):
antip = {}
for u in range(12):
    for v in range(12):
        du = vs[u]
        dv = vs[v]
        dot = sum(a * b for a, b in zip(du, dv))
        if dot < mp.mpf(-0.9):
            antip[u] = v
wsums = {}
for lname in weights:
    ws = sorted({pstr(weights[lname][u]) for u in range(12)})
    pairsums = sorted({pstr(padd(weights[lname][u],
                                 weights[lname][antip[u]]))
                       for u in antip})
    wsums[lname] = {"distinct_face_weights": ws,
                    "opposite_pair_sums": pairsums}
data["projectors"] = {"guards": proj_devs, "face_weights": wsums}
okproj = (proj_devs["minus_golden"]["Pi2_eq_Pi_exact"]
          and proj_devs["minus_golden"]["Pi_symmetric_exact"]
          and proj_devs["minus_golden"]["KPi_eq_lamPi_exact"]
          and proj_devs["minus_golden"]["tr_Pi"] == "(3, 0)"
          and proj_devs["minus_golden"]["mult_nullspace"] == 3
          and proj_devs["plus_golden"]["not_a_root_as_expected"])
if not chk("T0-ii: golden-mode projector EXACT (Pi^2 = Pi, symmetric, "
           "K Pi = lam Pi, tr Pi = (3,0), mult 3) AND the plus form is "
           "certified non-root (nullity 0)", okproj):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

# ---------------- candidate table (exact pairs) ----------------
cands = {}
for k, v in leaves.items():
    cands["leaf_" + k] = v
for k in (2, 4, 6, 8, 10, 12, 14, 16):
    mk = moments[k - 1]
    denom = Fraction(36 ** (k // 2))
    cands["m%d/36^%d" % (k, k // 2)] = (mk[0] / denom, mk[1] / denom)
for k in (3, 5, 7):
    mk = moments[k - 1]
    denom = Fraction(36 ** ((k - 1) // 2))
    cands["m%d/36^%d" % (k, (k - 1) // 2)] = (mk[0] / denom,
                                              mk[1] / denom)
cands["phi"] = phi_pair
cands["phi2"] = padd(phi_pair, ONE)
cands["1/phi"] = invphi_pair
cands["PENTGAP_1/phi2"] = golden_pair
cands["sqrt5"] = (Z[0], ONE[1])
cands["sqrt(m2/36)"] = (Z[0], ONE[1])  # m2/36 = 5 exactly
cands["m2/36"] = (moments[1][0] / 36, moments[1][1] / 36)
m4 = moments[3]
cands["m4/m2^2"] = pdiv((m4[0], m4[1]), pmul(moments[1], moments[1]))
m6 = moments[5]
cands["m6/(m2*m4)"] = pdiv(m6, pmul(moments[1], m4))
# zeta5 class multipliers tr(O^n)/3, proper classes n=1..10
tab = PENT.ih_table()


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


pairs5 = {}
for el in tab:
    if pstr(det3([[er_pair(el["M"][i][j]) for j in range(3)]
                  for i in range(3)])) != "(1, 0)":
        continue
    pairs5[el["order"]] = [[er_pair(el["M"][i][j]) for j in range(3)]
                           for i in range(3)]
for order, Mm in pairs5.items():
    if order == 1:
        continue  # tr(I^n)/3 = 1 identically - trivial, not a constant
    Pn = [[(ONE if i == j else Z) for j in range(3)]
          for i in range(3)]
    for n in range(1, 7):
        Pn = mul3(Pn, Mm)
        trn = Z
        for i in range(3):
            trn = padd(trn, Pn[i][i])
        cands["mult_order%s_n%d" % (order, n)] = (trn[0] / 3,
                                                  trn[1] / 3)
# dodecahedral combinatorics (integers)
for a, b, name in ((30, 12, "E/F"), (20, 12, "V/F"), (12, 6, "F/C5axes"),
                   (36, 12, "dim/F"), (60, 12, "|I|/F"), (20, 30, "V/E"),
                   (12, 20, "F/V")):
    cands["comb_" + name] = (Fraction(a, b), Fraction(0))
# projector orbit sums: face weights are uniform (equivariance); the
# block trace w_u = tr3(Pi_u) is the face weight, k-face orbit sums = k*w
wvals = sorted({pstr(v) for v in weights["minus_golden"].values()})
if len(wvals) == 1:
    w0 = weights["minus_golden"][0]
    for k in (1, 2, 3, 4, 5, 6, 12):
        cands["facesum_%d" % k] = (w0[0] * k, w0[1] * k)
    for k in (1, 2, 3, 4, 5, 6, 12):
        cands["facesum_norm_%d" % k] = (w0[0] * k / 3, w0[1] * k / 3)
data["candidates"] = {k: pstr(v) for k, v in cands.items()}

# ---------------- targets READ from artifacts ----------------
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
coef_rt = mp.mpf(repr(v414["data"]["coef_runtime"]))
leaf = mp.mpf(repr(v209["data"]["certified"]["pi/4@1e-8"]["deficit"]))
with mp.workdps(50):
    leaf10 = leaf ** 10
    sum_factor = obs / leaf10
    loop = 1 / (16 * mp.pi)
targets = {
    "observed_coefficient": obs,
    "target_insertion_0.96388": target,
    "sum_factor_2.31_exact": sum_factor,
    "mu_req": mu_req,
    "clock_twin_0.1999980": mp.mpf("0.1999980"),
    "coef_runtime": coef_rt,
    "loop_1/16pi": loop,
    "coef_over_3": obs / 3,
    "five_thirds": mp.mpf(5) / 3,
    "one_25th": mp.mpf(1) / 25,
}
# OPEN = constants the cell would have to SUPPLY (missing doors);
# EMBEDDED = constants already carried by the framework - a hit there
# is a combinatorial re-derivation, recorded as structure, NOT a door.
OPEN = ("observed_coefficient", "target_insertion_0.96388",
        "sum_factor_2.31_exact", "mu_req", "clock_twin_0.1999980")
data["targets"] = {k: [mp.nstr(v, 18), "OPEN" if k in OPEN else
                       "EMBEDDED"] for k, v in targets.items()}

# ---------------- scan ----------------
hits = []
best = {k: (None, mp.inf) for k in targets}
ntests = 0
for ck, cv in cands.items():
    mv = pm2mp(cv)
    for tname, tv in targets.items():
        for sgn in (1, -1):
            ntests += 1
            d = abs(sgn * mv - tv)
            tol = max(mp.mpf(10) ** -9,
                      mp.mpf(10) ** -9 * abs(tv))
            if d <= tol:
                hits.append([ck, tname, mp.nstr(d, 3)])
            if d < best[tname][1]:
                best[tname] = (ck, d)
data["scan"] = {"ntests": ntests, "hits": hits,
                "best_per_target": {k: [best[k][0], mp.nstr(best[k][1], 4)]
                                    for k in targets},
                "chance_booked": "<= 1e-5 (1400 tests x ~2e-9 band)"}
if not chk("SCAN: %d tests executed (bound 1400 booked)" % ntests,
           ntests <= 1400):
    dump("GOLDEN-BROKEN", False)
    sys.exit(0)

open_hits = [h for h in hits if h[1] in OPEN]
embedded_hits = [h for h in hits if h[1] not in OPEN]
data["embedded_rederivations"] = embedded_hits
data["next"] = (
    ("the golden cell EXACTLY supplies an open constant: %s == %s "
     "(protocol: number-audit anchor, paper paragraph, physical "
     "battery before any claim)" % (open_hits[0][0], open_hits[0][1])
     if open_hits else
     "the golden cell's complete certified exact table carries NO open "
     "constant: best misses recorded per target (sum factor %.3e off, "
     "insertion %.3e off); the cell's arithmetic (phi, zeta5, 1/4 "
     "projector weights, 5/3 combinatorics) is real and exact but does "
     "not supply 2.31, 0.96388, mu_req, the twin or the portal - the "
     "'no relation exists' verdicts of O1/O7/O8 EXTEND to the golden "
     "cell channel; the closure map of the twenty-first wave records "
     "this exhaustion. Embedded re-derivations (20/12 = 5/3 etc.) are "
     "recorded as structure, not new constants. Paper unchanged here."
     % (best["sum_factor_2.31_exact"][1],
        best["target_insertion_0.96388"][1])))
if open_hits:
    chk("VERDICT: golden cell carries an OPEN constant exactly: %s"
        % open_hits[0], True)
    dump("GOLDEN-CONSTANT-%s" % open_hits[0][1], True)
    sys.exit(0)
chk("VERDICT: GOLDEN-NO-CONSTANT - zero exact hits on OPEN targets over "
    "the complete certified table (%d embedded re-derivations recorded; "
    "best misses recorded; habitat exhaustion consignable)"
    % len(embedded_hits), True)
dump("GOLDEN-NO-CONSTANT", True)
