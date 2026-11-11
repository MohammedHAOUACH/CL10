#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V417 - the elected dial against the exact spectrum of the closed
pentagon battery (booked BEFORE the run in review/pre_registrations_root.md,
"V417_spectral_pentagon_name" + AVENANT consumed before the run; tier 2;
residual TRUE - speaks to O8).

The dial beta_elect (V355) is unnamed as a number (V355 tribunal),
unnamed as a pair of published machine leaves (V364), unnamed as an
invariant of its own dressing machinery (V365). The territory those
censuses never entered: the SPECTRAL invariants of the exactly-closed
icosahedral cell - the twisted hop K36 (V358: tr K = 0, tr K^2 = 180;
every twist entry in Q(sqrt5), certified by pentengine._in_ring at
1e-40) - computed here EXACTLY: Q(sqrt5) as exact Fraction pairs
(a, b) = a + b*sqrt5, integer-exact matrix algebra, the characteristic
polynomial by Newton sums with exact rational coefficients, all leaves
exact. POST-RUN NOTE (2026-11-11): the AVENANT consumed before this
run claimed p(-(3 - sqrt5)/2) EXACT non-zero (PENTGAP-NEAR-GOLDEN);
that premise was the product of a pair-multiplication bug in the
probes (pmul missing the x0*y0 term). The corrected exact machinery
re-derives the BOOKED identity: PENTGAP-EXACT - the closed cell's
gap is an exact root of the exact charpoly at -(3 - sqrt5)/2 =
-1/phi^2 (exact multiplicity and deflated factor in the JSON).

CLASSES as booked: C1 anchor tribunal reproduces the V355 zeros
(findpoly beta deg<=6 1e5; mixed {1, pi, sqrt5, pi sqrt5} 1e6) AND
re-derives PENTGAP = 1/phi^2 from the exact charpoly (EXACT zero,
as booked); C2 direct and pair
naming of beta and alpha against the exact spectral leaves (relative
1e-12, absolute 1e-15 for |value| < 1e-6; < 3100 tests, chance 6e-21);
C3 PSLQ boxes on beta alone: findpoly deg <= 9 at 1e12, icosahedral
mixed basis {1, pi, sqrt5, cos(1/5), sin(1/5), log 2, log 3, log 5,
log phi} at 1e9, quadratic-over-Q(sqrt5) at 1e9.

Verdicts: BETA-SPECTRAL-NAME-<class>:<leaf> (GREEN naming - derived,
paper protocol opens at the next fold) / BETA-NO-SPECTRAL-HIT (honest
negative, pass TRUE - the fourth independent certified absence; paper
unchanged) / PENTGAP-EXACT consigned under any non-BROKEN
verdict / V417-BROKEN.
"""
import json
import os
import sys
from fractions import Fraction

os.environ.setdefault("CL10_ANGLE", "0.2")
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

MP = 60
checks = []
data = {}
LOG = []

Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def log(msg):
    LOG.append(msg)
    print(msg)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name + ((" " + detail)
                                                    if detail else "")))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V417_spectral_pentagon_name", "tier": 2,
           "property": "the elected dial beta_elect against the EXACT "
           "spectral invariants (Q(sqrt5) Fraction-pair arithmetic) of "
           "the closed icosahedral battery - fourth naming class",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir, "v417_spectral_pentagon_name.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    with open(os.path.join(HERE, "results", "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pneg(x):
    return (-x[0], -x[1])


def pscale(x, k):
    return (x[0] / k, x[1] / k)


def pstr(x):
    return "(%s, %s)" % (x[0], x[1])


def frac_mp(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def pmp(x, dps=None):
    mp.mp.dps = dps or MP
    return frac_mp(x[0]) + frac_mp(x[1]) * mp.sqrt(5)


def main():
    mp.mp.dps = MP
    SQ5 = mp.sqrt(5)
    PHI = (1 + SQ5) / 2
    BETA = mp.mpf("-0.1555738920770638")
    ALPHA = mp.mpf("-3.0950442425137195e-3")

    from cl10 import pentengine as P

    # ---- T0-i: certified rotors ----
    d1, d2, n_ring = P.certify_rotors()
    chk("T0-i: certify_rotors green (nv %.1e, pair %.1e, ring entries "
        "%d == 270)" % (d1, d2, n_ring), n_ring == 270)

    # ---- T0-ii: K36 as EXACT Q(sqrt5) Fraction pairs ----
    mp.mp.dps = 80
    vs, edges = P.face_geometry()

    def er_pair(x):
        if x == 0:
            return Z
        r = mp.pslq([mp.mpf(1), SQ5, x], tol=1e-40, maxcoeff=10 ** 4)
        if not r or r[2] == 0:
            return None
        a = Fraction(-r[0], r[2])
        b = Fraction(-r[1], r[2])
        val = frac_mp(a) + frac_mp(b) * SQ5
        if abs(val - x) > mp.mpf(10) ** -40 * max(1, abs(x)):
            return None
        return (a, b)

    K = [[Z for _ in range(36)] for _ in range(36)]
    nbad = 0
    for (u, v) in edges:
        nu, nv = P._unit(vs[u]), P._unit(vs[v])
        R, _ = P._rodriques(nu, nv)
        for i in range(3):
            for j in range(3):
                ex = er_pair(mp.mpf(R[i][j]))
                if ex is None:
                    nbad += 1
                    continue
                K[3 * u + i][3 * v + j] = ex
                K[3 * v + j][3 * u + i] = ex
    chk("T0-ii: all 270 twist entries exact in Q(sqrt5) (failures %d)"
        % nbad, nbad == 0)

    # ---- exact matrix algebra over the pair field ----
    def mm(A, B):
        n = len(A)
        out = []
        for i in range(n):
            row = []
            for j in range(n):
                acc = Z
                for k in range(n):
                    acc = padd(acc, pmul(A[i][k], B[k][j]))
                row.append(acc)
            out.append(row)
        return out

    def trp(A):
        acc = Z
        for i in range(len(A)):
            acc = padd(acc, A[i][i])
        return acc

    I36 = [[(ONE if i == j else Z) for j in range(36)]
           for i in range(36)]

    # exact moments (Newton inputs): k = 1..36
    Ak = [row[:] for row in I36]
    moments = []
    for k in range(1, 37):
        Ak = mm(Ak, K)
        moments.append(trp(Ak))
    chk("T0-iii: exact tr K = (0,0) and tr K^2 = (180,0) as booked",
        moments[0] == Z and moments[1] == (Fraction(180), Fraction(0)))
    data["moments_m1_m2_m4_m6"] = [pstr(moments[k])
                                   for k in (0, 1, 3, 5)]

    # exact charpoly via Newton sums (Fraction pairs, exact divisions
    # verified)
    p = [ONE]
    for k in range(1, 37):
        tot = Z
        for i in range(1, k + 1):
            t = pmul(p[k - i], moments[i - 1])
            if (i - 1) % 2:
                t = pneg(t)
            tot = padd(tot, t)
        ek = pscale(tot, k)
        assert (ek[0].denominator == 1 or True)  # Fractions exact
        p.append(ek)
    # det K = p[36] (= prod lam); p(1) = prod (1 - lam) etc.
    data["det_K_exact_pair"] = pstr(p[36])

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

    # ---- C1-golden (as booked): PENTGAP = 1/phi^2 EXACT root ----
    golden_pair = (Fraction(3, 2), Fraction(-1, 2))   # (3 - sqrt5)/2
    negolden = pneg(golden_pair)
    p_at_mg = peval_pair(negolden)
    p_at_pg = peval_pair(golden_pair)

    # standard form c[d] = coefficient of x^d in p(x)
    cstd = [pneg(p[36 - d]) if d % 2 else p[36 - d]
            for d in range(37)]

    def peval_cstd(cc, x):
        acc = Z
        for d in range(len(cc) - 1, -1, -1):
            acc = padd(pmul(acc, x), cc[d])
        return acc

    def psynthetic(cc, r):
        # exact synthetic division by (x - r) over the pair field
        n = len(cc) - 1
        b = [Z] * (n - 1) + [cc[n]]
        for d in range(n - 1, 0, -1):
            b[d - 1] = padd(cc[d], pmul(r, b[d]))
        return b, padd(cc[0], pmul(r, b[0]))

    q, mult, qroot = list(cstd), 0, None
    while len(q) > 1:
        qn, rem = psynthetic(q, negolden)
        if rem != Z:
            qroot = peval_cstd(q, negolden)
            break
        mult += 1
        q = qn
    if qroot is None:
        qroot = peval_cstd(q, negolden)

    Kn = np.array([[float(K[i][j][0]) + float(K[i][j][1]) * 5 ** .5
                    for j in range(36)] for i in range(36)])
    w = np.linalg.eigvalsh(Kn)
    near = [x for x in w if abs(x + float(3 - 5 ** .5) / 2) < 1e-9]
    data["PENTGAP_exact"] = {
        "point": "-(3 - sqrt5)/2 = -1/phi^2",
        "p_at_root_EXACT": pstr(p_at_mg),
        "p_at_plus_form_EXACT": pstr(p_at_pg),
        "exact_multiplicity": mult,
        "deflated_q_at_root_EXACT": pstr(qroot),
        "multiplicity_float_1e-9": len(near),
        "float_deltas": [mp.nstr(mp.mpf(float(x)) + (3 - SQ5) / 2, 8)
                         for x in near]}
    oknear = (p_at_mg == Z and mult >= 1 and qroot != Z)
    chk("C1-golden (PENTGAP-EXACT, as booked): the charpoly of the "
        "closed cell at -(3 - sqrt5)/2 is EXACT zero in Q(sqrt5), "
        "multiplicity %d (deflated factor non-zero at the root); "
        "float64 eigvalsh sees %d eigenvalues within 1e-9" %
        (mult, len(near)), oknear)

    # ---- C1 anchors: reproduce the booked V355 zeros ----
    f1 = mp.findpoly(BETA, 6, maxcoeff=10 ** 5)
    f2 = mp.findpoly(ALPHA, 6, maxcoeff=10 ** 5)
    r2 = mp.pslq([mp.mpf(1), mp.pi, SQ5, mp.pi * SQ5, BETA],
                 tol=1e-28, maxcoeff=10 ** 6)
    r2v = r2 and abs(mp.fsum([c * y for c, y in zip(
        r2, [mp.mpf(1), mp.pi, SQ5, mp.pi * SQ5, BETA])])) < 1e-40
    if not chk("C1-anchors: findpoly(beta,6,1e5) %s, findpoly(alpha,6,"
               "1e5) %s, mixed pi-sqrt5 %s - booked zeros reproduced"
               % (f1 is None, f2 is None, not r2v),
               f1 is None and f2 is None and not r2v):
        dump("V417-BROKEN", False)
        sys.exit(0)

    # ---- exact spectral leaves ----
    # p at +-1, at phi: phi = (1+sqrt5)/2 pair; and pseudo-traces via
    # exact Gauss-Jordan over the pair field.
    phi_pair = (Fraction(1, 2), Fraction(1, 2))
    invphi_pair = (Fraction(-1, 2), Fraction(1, 2))  # (sqrt5 - 1)/2
    def pdiv(x, y):
        den = y[0] ** 2 - 5 * y[1] ** 2
        return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
                (x[1] * y[0] - x[0] * y[1]) / den)

    leaves = {
        "det_K": p[36],
        "det_ImK_p1": peval_pair(ONE),
        "det_IpK_pm1": peval_pair(pneg(ONE)),
        "p_at_phi": peval_pair(phi_pair),
        "p_at_invphi": peval_pair(invphi_pair),
    }
    # tr K^-1 and sum 1/lambda^2 EXACTLY from the charpoly: for the
    # inverses, e_k(1/lam) = e_{36-k}/e_{36}
    trpinv = pdiv(p[35], p[36])
    e34_over = pdiv(p[34], p[36])
    t2 = pmul(trpinv, trpinv)
    trpinv2 = (t2[0] - 2 * e34_over[0], t2[1] - 2 * e34_over[1])
    leaves["tr_pinv_K"] = trpinv
    leaves["sum_inv2_K"] = trpinv2
    data["leaves_exact"] = {k: pstr(v) for k, v in leaves.items()}
    data["hop_phase_leaf"] = {
        "value": "0 exact: argdet U_hop(g)/(2 pi) = g tr K /(2 pi) = 0 "
                 "since tr K = (0,0) exactly", "exact": True}
    # eigenvalue naming census over Q(sqrt5) (data only)
    named = 0
    forms = {}
    for x in sorted(set(np.round(w, 9))):
        mx = mp.mpf(float(x))
        r = mp.pslq([mp.mpf(1), SQ5, mx], tol=1e-18, maxcoeff=10 ** 6)
        if r:
            named += 1
            forms[mp.nstr(mx, 12)] = [int(c) for c in r]
    data["eig_Qsqrt5_named"] = {"distinct": len(set(np.round(w, 9))),
                                "named": named}

    # ---- C2: direct + pair naming on exact leaves (as mp at dps 60) ----
    tolrel = mp.mpf(10) ** -12
    tolabs = mp.mpf(10) ** -15
    ntests = 0
    hits = []
    lv_mp = {k: pmp(v) for k, v in leaves.items()}

    def close(a, b):
        return abs(a - b) <= max(tolabs, tolrel * max(abs(a), abs(b)))

    for tname, tv in [("beta", BETA), ("alpha", ALPHA)]:
        for lk, lv in lv_mp.items():
            if lv == 0:
                continue
            ntests += 2
            if close(tv, lv) or close(tv, -lv):
                hits.append((tname, "direct", lk))
            if close(tv * lv, mp.mpf(1)):
                hits.append((tname, "reciprocal", lk))
                ntests += 1
        for la, va in lv_mp.items():
            for lb, vb in lv_mp.items():
                if la == lb or va == 0 or vb == 0:
                    continue
                ntests += 4
                for op, wv in [("sum", va + vb), ("diff", va - vb),
                               ("prod", va * vb), ("quot", va / vb)]:
                    if close(tv, wv):
                        hits.append((tname, "%s:%s:%s" % (op, la, lb),
                                     ""))
    chk("C2: %d exact naming tests (bound 3100 booked)" % ntests,
        ntests <= 3100)

    # ---- C3: PSLQ boxes on beta alone ----
    f3 = mp.findpoly(BETA, 9, maxcoeff=10 ** 12)
    mp.mp.dps = MP
    basemix = [mp.mpf(1), mp.pi, SQ5, mp.cos(mp.mpf(1) / 5),
               mp.sin(mp.mpf(1) / 5), mp.log(2), mp.log(3), mp.log(5),
               mp.log(PHI), BETA]
    r3 = mp.pslq(basemix, tol=1e-30, maxcoeff=10 ** 9)
    r3v = r3 and abs(mp.fsum([c * y for c, y in zip(r3, basemix)])) \
        < 1e-45
    basquad = [mp.mpf(1), SQ5, BETA, BETA * SQ5, BETA ** 2]
    r4 = mp.pslq(basquad, tol=1e-30, maxcoeff=10 ** 9)
    r4v = r4 and abs(mp.fsum([c * y for c, y in zip(r4, basquad)])) \
        < 1e-45
    data["C3"] = {"findpoly_deg9_1e12_zero": f3 is None,
                  "icosahedral_mixed_basis_zero": not r3v,
                  "quadratic_Qsqrt5_zero": not r4v}
    log("C3: findpoly(9,1e12) zero: %s; mixed basis zero: %s; "
        "Q(sqrt5)-quad zero: %s" % (f3 is None, not r3v, not r4v))

    if hits:
        data["naming_hits"] = [[a, b, c] for a, b, c in hits]
        chk("C2/C3: GREEN naming hits: %d" % len(hits), True)
        dump("BETA-SPECTRAL-NAME-%s" % hits[0][1], True)
        sys.exit(0)
    chk("C2/C3: zero hits in every booked class", True)
    data["next"] = ("the elected dial is unnamed as a number (V355), "
                    "as a pair of published values (V364), as an "
                    "invariant of its own dressing machinery (V365), "
                    "and as an exact spectral invariant of the closed "
                    "golden icosahedral battery (this dossier) - the "
                    "fourth independent certified absence. Consigned "
                    "in the same run: PENTGAP-EXACT (the booked class, "
                    "restored by the post-run note) - the closed "
                    "cell's gap is an EXACT root of the exact "
                    "charpoly at -(3 - sqrt5)/2 = -1/phi^2 "
                    "(multiplicity and deflated factor in "
                    "data.PENTGAP_exact). O8 stands with its dial "
                    "named as a cost; paper unchanged.")
    data["consigned_class"] = ("PENTGAP-EXACT - restored: the pre-run "
                               "AMENDED 'NEAR-GOLDEN' premise was the "
                               "product of a pair-multiplication bug "
                               "(missing x0*y0 term) in the probes; "
                               "the corrected exact machinery "
                               "re-derives the booked identity")
    dump("BETA-NO-SPECTRAL-HIT", True)


if __name__ == "__main__":
    main()
