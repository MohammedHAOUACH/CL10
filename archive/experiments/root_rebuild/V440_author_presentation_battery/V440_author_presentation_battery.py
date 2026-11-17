r"""V440 - the author-presentation battery (BOOKED CONDITIONNEL, frozen).

BOOKING (2026-11-17, committed 8619d5db; axe B of the author decision).
V394 declared the step that is explicitly human: "inventer la
presentation est l'etape humaine ouverte". The author therefore submits
a presentation as JSON in THIS dossier (presentation.json); this file
is the frozen battery that judges it. tier 1; suite 307; root_rebuild.

FREEZE DISCIPLINE (booking + ADDENDA bis, consumed BEFORE
implementation): the battery is written and COMMITTED before any
submission exists. Its sha256 is recorded in freeze.json at gel time;
at run the code hashes ITSELF and refuses (MACHINERY-BROKEN) if the
hash moved. The presentation is hashed (sha256 recorded) BEFORE being
interpreted. The battery can never have been adapted to the content.

NO MEASUREMENT HAPPENS BEFORE SUBMISSION: without presentation.json
the run logs + dumps status BATTERIE-INAPPLICABLE (reason
"non-soumise") with NO gate evaluations.

PRESENTATION SCHEMA (consigned here, frozen):
{
 "name": str,
 "generators": [{"name": str, "dim": int,
                 "entries": [ per row, per cell:
                     {"r": [num, den], "i": [num, den]}  (exact Fractions)
                   or {"f": float}                        (float path) ]}],
 "clock_product": {  # W(g) = the product of THEIR words: the candidate
                     # clock representation grammar, frozen to two kinds
  "letters": [
    {"kind": "rotation", "dim": d, "plane": [a, b], "mult": m},
       # factor = identity except plane (a,b): diag block [[cos(m g),
       # -sin(m g)],[sin(m g), cos(m g)]]  - the V333 stage-factor
       # semantics on the candidate's OWN plane set
    {"kind": "matrix", "gen": name, "mult": m}   # constant unitary
  ]},
 "clock": "pi*79/186" | "0.2" | mp-evaluable expr   # their own clock
 "ladder_shift": {"alpha": expr, "eig": e}          # optional, the
                     # V392/V390/V391 two-contact insertion pattern
 "band": {  # required for G3/G4 (ADDENDA bis); absent = NOT-EVALUE
   "terms": [{"path": [i, j, k], "matrix": same entry format}],
   "node": [kx, ky, kz] or null (= search),
   "spin2_channel": int (index into the gapless branch list, default 0)
 }
}

GATES (frozen):
 G0 unitarity: exact Fraction A^dag A = I for every generator matrix
   (exact rational arithmetic - zero tolerance), or float path mp
   dps40 dev <= 1e-30 (V438 A-unit precedent).
 G1 closure at their own clock: EXACT certificate when all entries are
   exact and clock = pi*p/q (q <= 256): W(g)^k = +-I computed exactly
   in Z[x]/(Phi_m(x)) adjoined i, k <= 64 (the m-th cyclotomic ring;
   zero in Z[zeta] IS equality - the V438 leg-A "gcd certifie" semantics
   in its generalized representation; the packed-Lurent Cl(10,0)
   machinery there is the same algebra specialized to the 2^45 lattice).
   Else numeric: dps50 closure chain (exact entries) gate 1e-30, float
   entries gate 1e-12 (V439 portique; NO regularisation).
   Hermite-Lindemann escape clause (V438, documented): a closure
   certificate at a clock that is not pi-rational forces e^{i g}
   algebraic - the clause is the only clean exit and is consigned.
 G2 coefficient contact (recopied V439/V438 machinery, certified V209
   skeleton ladder): rung-10 bare def10 = |F(10)|/LOOP at THEIR clock;
   full rung-208 first-crossing deficit dfull vs V392 deficit
   REQ_DEF = 0.9638787569864106 at 1e-9 (G2a) OR read10 = 3*def10^10
   vs COEF = 2.076564111173832 at 1e-4 relative (G2b). Optional
   declared ladder_shift re-evaluates both (the two-contact pattern).
   No clock_product: G2 = FAIL-INHERITED (V394 rule (ii)): the only
   inheritable read is the fifth leaf 2.088106865906787, missing COEF
   at 5.559e-03 - read from the V394 artifact, consigned; NOT a door.
 G3 spin-2 channel speed |v2 - 1| <= 5e-4, G4 cone gap < 1e-8 AND
   rho_comm > 0.5 AND anisotropy < 0.1: MEASURED ON THE PRESENTATION'S
   OWN band block (ADDENDA bis): T(k) = sum_path e^{i k.path} M_path;
   node = declared if gap < 1e-8 else grid search [0,1/2]^3 step 1/32
   (27k nodes, consigned); gapless window 1e-12, QR, rank 1e-8;
   tangents S_a = i Q^dag T^dag dT/dk_a Q (central diff 1e-5);
   rho_comm = max ||[S_a,S_b]|| / mean ||S_a||^2; anisotropy =
   (v_max - v_min)/v_max over the V192 DIRS (cl10.altcell
   .sphere_dirs(6) - 179 directions counted at run, the ADDENDA's
   "13" was a transcription slip, the semantics is V192's own DIRS);
   v2 = max |eigenphase slope| on the 6 signed axes at k0 = 1e-4 from
   the node for the declared channel. All formulas verbatim V192
   cone_at (the corpus' only operational precedent), gates verbatim
   V394.
 DATUM AUDIT (G4-constantes, booking): the six booked decimals
   ["0.2","0.1999980","2.076564111173832","0.9638787569864106",
    "0.9737449189568225","0.9898678167368703"] must appear in NO
   constant of the presentation (numeric equality, recursive, plus
   raw-text decimal occurrences). If they do: G4 = PORTEE-FERTEE-DATUM
   (the datum inside the presentation is the fault V394 named); the
   Hermite-Lindemann clause above is the only clean exit.
 CHANCE booked per gate (attendu_uniforme pattern V436/V437/V438),
   expectations consigned by formula BEFORE submission: G1 1e-12,
   G2 1e-9/1e-4, G3 5e-4, G4 1e-8.

VERDICTS (booked): REJETEE-AU-G<n> (first failed gate, value consigned)
 / CANDIDAT-G2-MANQUE (G0+G1 pass, G2 misses - closed algebras that do
 not read, or the toy FAIL-INHERITED rule applies) /
 HIT-NEW-ALGEBRA-PROPOSE (five doors -> the V441 tribunal MUST be
 booked in the foulée BEFORE any new measurement or claim; the paper
 clause is written only after the tribunal) / BATTERIE-INAPPLICABLE
 (off-format presentation, or not submitted). Gardes: door re-anchoring
 (V411/V392 chain <= 1e-12/1e-14 as V438 C-G2); the freeze; the datum
 audit; 10 checks. The paper is NOT touched until V441 rules.
"""
import hashlib
import importlib.util
import json
import math
import os
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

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
    out = {"id": "V440_author_presentation_battery", "tier": 1,
           "suite": 307, "status": status, "pass": ok, "data": data,
           "checks": checks,
           "property": "frozen battery over the author's presentation "
                       "JSON (the human step V394 named): generators "
                       "with exact entries, word-product clock closure "
                       "(exact cyclotomic certificate or dps50/1e-12 "
                       "portiques), certified-skeleton rung-10 "
                       "coefficient contact, spin-2 speed and cone "
                       "measured on the presentation's own band block "
                       "(ADDENDA bis, V192 formulas verbatim), datum "
                       "anti-smuggling audit, booked per-gate chance, "
                       "code frozen and hashed BEFORE any submission"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v440_author_presentation_battery.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- pinned certified constants (artifact-only reads) ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
v392 = jload("V392_two_contact_exact_ladder")
v394 = jload("V394_new_algebra_target")["data"]
v419 = jload("V419_golden_cell_constant_archaeology")
TARGETS = {k: mp.mpf(v[0]) for k, v in v419["data"]["targets"].items()
           if v[1] == "OPEN"}
DEF_CERT = float(v392["data"]["deficit_certified_leaf"])
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
INHERIT_FIFTH = float(v394["coef_at_fifth_leaf"])   # 2.088106865906787
INHERIT_MISS = float(v394["toy_closed_at_fifth"]["G2_inherited_rel_miss"])
BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
K1_MAX = 64                                         # G1 closure bound
Q_EXACT_CAP = 256                                   # cyclotomic ring cap
G1_EXACT = mp.mpf("1e-30")                          # exact-entry portique
G1_NUM = mp.mpf("1e-12")                            # float portique (V439)

DIRS = AC.sphere_dirs(6)                            # V192's DIRS

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


# ================================================================
# GARDE 1 - the freeze: this code must be the gel commit, byte for byte
# ================================================================
self_sha = sha256_file(os.path.abspath(__file__))
freeze_p = os.path.join(HERE, "freeze.json")
frozen_sha = None
if os.path.exists(freeze_p):
    with open(freeze_p) as fh:
        frozen_sha = json.load(fh).get("battery_sha256")
ok_freeze = frozen_sha is not None and self_sha == frozen_sha
data["freeze"] = {"battery_sha256_at_run": self_sha,
                  "battery_sha256_at_gel": frozen_sha,
                  "note": "the battery was written and committed BEFORE "
                          "any presentation existed; gel hash pinned in "
                          "freeze.json at commit time"}
ok1 = chk("freeze: battery self-hash == gel-commit hash (the code cannot "
          "have adapted to the content)", ok_freeze)

# ================================================================
# submission lookup - NOTHING is measured before a submission exists
# ================================================================
pres_p = os.environ.get("CL10_V440_PRESENTATION",
                        os.path.join(HERE, "presentation.json"))
if not os.path.exists(pres_p):
    data["submission"] = {"present": False, "path": pres_p,
                          "note": "no measurement was performed - the "
                                  "battery refuses to evaluate anything"}
    chk("submission: absent - battery idle (no measurement)", True)
    for nm in ("presentation-parsed", "G0-unitarity", "G1-selftest",
               "G1-closure", "G2-reanchor+contact", "G3-G4-band",
               "datum-audit", "chance", "verdict"):
        checks.append({"name": nm, "ok": False,
                       "detail": "not evaluated: no submission"})
    dump("BATTERIE-INAPPLICABLE (aucune presentation soumise)", False)
    sys.exit(0)

pres_sha = sha256_file(pres_p)          # hashed BEFORE interpretation
with open(pres_p) as fh:
    pres_raw = fh.read()
log("presentation hashed (sha256 %s...) before interpretation"
    % pres_sha[:16])

# ================================================================
# schema parse
# ================================================================
ok2 = False
pres = None
try:
    pres = json.loads(pres_raw)
    gen_names = set()
    gens = []
    for gdef in pres["generators"]:
        d = int(gdef["dim"])
        E = []
        for row in gdef["entries"]:
            assert len(row) == d
            cellrow = []
            for cell in row:
                if "r" in cell:
                    z = (Fraction(int(cell["r"][0]), int(cell["r"][1])),
                         Fraction(int(cell["i"][0]), int(cell["i"][1])))
                else:
                    z = (float(cell["f"]), 0.0)
                cellrow.append(z)
            E.append(cellrow)
        assert len(E) == d
        gens.append({"name": gdef["name"], "dim": d, "E": E})
        gen_names.add(gdef["name"])
    letters = []
    for L in pres.get("clock_product", {}).get("letters", []):
        if L["kind"] == "rotation":
            a, b = int(L["plane"][0]), int(L["plane"][1])
            assert 0 <= a < int(L["dim"]) and 0 <= b < int(L["dim"])
            letters.append(L)
        elif L["kind"] == "matrix":
            assert L["gen"] in gen_names
            letters.append(L)
        else:
            raise ValueError("letter kind %r" % L["kind"])
    # frozen schema guard: every matrix and every rotation lives in the
    # SAME dimension (the candidate's one module space)
    dims = {int(gd["dim"]) for gd in gens}
    dims |= {int(L["dim"]) for L in letters if L["kind"] == "rotation"}
    assert len(dims) <= 1, "mixed dimensions: %s" % dims
    ok2 = True
except Exception as exc:                            # noqa: BLE001
    log("presentation parse failure: %r" % exc)
data["submission"] = {"present": True, "path": pres_p, "sha256": pres_sha,
                      "name": (pres or {}).get("name"),
                      "n_generators": len((pres or {}).get("generators",
                                                           [])),
                      "n_letters": len((pres or {}).get(
                          "clock_product", {}).get("letters", [])),
                      "has_clock": "clock" in (pres or {}),
                      "has_ladder_shift": "ladder_shift" in (pres or {}),
                      "has_band": "band" in (pres or {})}
ok2 = chk("presentation-parsed: schema conformed (generators exact "
          "Fraction/float entries, word letters, clock%s, ladder_shift%s, "
          "band%s)" % ("+" if pres and "clock" in pres else "-",
                       "+" if pres and "ladder_shift" in pres else "-",
                       "+" if pres and "band" in pres else "-"), ok2)
if not ok2:
    for nm in ("G0-unitarity", "G1-selftest", "G1-closure",
               "G2-reanchor+contact", "G3-G4-band", "datum-audit",
               "chance", "verdict"):
        checks.append({"name": nm, "ok": False,
                       "detail": "not evaluated: off-format"})
    dump("BATTERIE-INAPPLICABLE (presentation hors format consigne)",
         False)
    sys.exit(1)


# ---------------- entry helpers: exact Fractions or floats ----------
def is_exact(E):
    return isinstance(E[0][0][0], Fraction)


def mmul(A, B):
    d = len(A)
    return [[sum((A[a][t] * B[t][b] for t in range(d)),
                 A[0][0] * B[0][0] if is_exact(A) and is_exact(B)
                 else 0.0 + 0.0j)
             for b in range(d)] for a in range(d)]


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def csum(gen):
    """component-wise complex-pair sum (sum() would CONCAT tuples)."""
    it = iter(gen)
    out = next(it)
    for p in it:
        out = cadd(out, p)
    return out


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def mmmul(A, B):
    """(re,im)-pair matrices - exact (Fraction) or mp/complex."""
    d = len(A)
    return [[csum(cmul(A[a][t], B[t][b]) for t in range(d))
             for b in range(d)] for a in range(d)]


def rotation_exact(d, a, b, cosv, sinv):
    M = [[(1, 0) if i == j else (0, 0) for j in range(d)]
         for i in range(d)]
    M[a][a] = (cosv, 0)
    M[b][b] = (cosv, 0)
    M[a][b] = (-sinv, 0)
    M[b][a] = (sinv, 0)
    return M


def gen_matrix_mp(gd):
    d = gd["dim"]
    if is_exact(gd["E"]):
        return [[(mp.mpf(gd["E"][a][b][0].numerator)
                  / mp.mpf(gd["E"][a][b][0].denominator),
                  mp.mpf(gd["E"][a][b][1].numerator)
                  / mp.mpf(gd["E"][a][b][1].denominator))
                 for b in range(d)] for a in range(d)]
    return [[(mp.mpf(gd["E"][a][b][0]), mp.mpf(gd["E"][a][b][1]))
             for b in range(d)] for a in range(d)]


def W_eval(gv):
    """W(g) in mp dps50 pairs at a NUMERIC mp clock value gv - the
    candidate clock product (called inside mp.workdps(>=50))."""
    g = gv
    d = None
    for L in pres["clock_product"]["letters"]:
        if L["kind"] == "rotation":
            d = int(L["dim"])
            break
    if d is None:
        d = max(gd["dim"] for gd in gens)
    W = [[(1 if i == j else 0, 0) for j in range(d)]
         for i in range(d)]
    gen_by = {gd["name"]: gd for gd in gens}
    for L in pres["clock_product"]["letters"]:
        m = int(L["mult"])
        if L["kind"] == "rotation":
            assert int(L["dim"]) == d
            c, s = mp.cos(m * g), mp.sin(m * g)
            F = rotation_exact(d, int(L["plane"][0]),
                               int(L["plane"][1]), c, s)
        else:
            U = gen_matrix_mp(gen_by[L["gen"]])
            F = [[(1 if i == j else 0, 0) for j in range(d)]
                 for i in range(d)]
            for _ in range(abs(m)):
                F = mmmul(F, U if m > 0 else
                          [[(U[b][a][0], -U[b][a][1])
                            for b in range(d)] for a in range(d)])
        W = mmmul(W, F)
    return W


def eval_clock(gtxt):
    txt = str(gtxt)
    return (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
            .isdigit() else
            eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                       "sqrt": mp.sqrt}))


# ================================================================
# G0 - unitarity
# ================================================================
G0_rows = []
ok0 = True
for gd in gens:
    d, E = gd["dim"], gd["E"]
    if is_exact(E):
        dev = None
        worst = 0
        for a in range(d):
            for b in range(d):
                s = csum(cmul((E[t][a][0], -E[t][a][1]), E[t][b])
                         for t in range(d))
                tgt = (1, 0) if a == b else (0, 0)
                if s != tgt:
                    worst = max(worst, 1)
                    dev = (float(abs(s[0] - tgt[0]))
                           + float(abs(s[1] - tgt[1])))
        exact_ok = (worst == 0)
        G0_rows.append({"gen": gd["name"], "path": "exact",
                        "dev": (0 if exact_ok else dev),
                        "ok": exact_ok})
        ok0 &= exact_ok
    else:
        with mp.workdps(46):
            M = gen_matrix_mp(gd)
            dev = mp.mpf(0)
            for a in range(d):
                for b in range(d):
                    s = csum(cmul((M[t][a][0], -M[t][a][1]), M[t][b])
                             for t in range(d))
                    tgt = (1, 0) if a == b else (0, 0)
                    dev = max(dev, mp.sqrt((s[0] - tgt[0]) ** 2
                                           + (s[1] - tgt[1]) ** 2))
            G0_rows.append({"gen": gd["name"], "path": "mp-dps40",
                            "dev": mp.nstr(dev, 6),
                            "ok": dev <= mp.mpf("1e-30")})
            ok0 &= (dev <= mp.mpf("1e-30"))
# rotation letters are unitary by construction (exact cos/sin algebra);
# W(unitary) unitary exactly.
data["G0"] = {"rows": G0_rows,
              "note": "exact: A^dag A = I over Z[i]-fractions (zero "
                      "tolerance); float path: mp dps40 <= 1e-30 (V438 "
                      "A-unit precedent)"}
ok0 = chk("G0-unitarity: every generator exactly unitary (or mp dps40 "
          "<= 1e-30): %s" % ("all pass" if ok0 else "FAILURE"), ok0)

# ================================================================
# G1 engine - self-test first: the exact cyclotomic certificate engine
# W = rotation(dim2, plane(0,1), mult1) at clock pi/2 closes (W^4 = I)
# and at 0.2 it does NOT close for any k <= 64 - both paths exercised.
# ================================================================
def phi_m(m):
    """cyclotomic polynomial as int coeff list ascending."""
    divs = [d for d in range(1, m + 1) if m % d == 0]
    P = [1]
    for d in divs:                       # numerators first (mu = +1)
        if mobius(m // d) == 1:
            Q = [0] * (d + 1)
            Q[0], Q[d] = -1, 1
            P = poly_mul(P, Q)
    for d in divs:                       # then exact divisions
        if mobius(m // d) == -1:
            Q = [0] * (d + 1)
            Q[0], Q[d] = -1, 1
            P = poly_divexact(P, Q)
    return P


def mobius(n):
    r = 1
    f = 2
    while f * f <= n:
        if n % f == 0:
            n //= f
            if n % f == 0:
                return 0
            r = -r
        f += 1
    if n > 1:
        r = -r
    return r


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def poly_divexact(a, b):
    a = list(a)
    if b[-1] == 1:
        q = [0] * (len(a) - len(b) + 1)
        for i in range(len(q) - 1, -1, -1):
            c = a[i + len(b) - 1]
            q[i] = c
            if c:
                for j in range(len(b)):
                    a[i + j] -= c * b[j]
        assert all(v == 0 for v in a)
        return q
    raise ValueError


def cyc_reduce(p, phi):
    """reduce poly p mod Phi_m (monic)."""
    p = list(p)
    dn = len(phi) - 1
    lead = phi[dn]
    for i in range(len(p) - 1, dn - 1, -1):
        c = p[i]
        if c:
            for j in range(dn + 1):
                p[i - dn + j] -= c * phi[j] // lead
            assert p[i] == 0
    return p[:dn]


class CycZ:
    """element of Q[x]/(Phi_m(x)) with a second (imaginary) component:
    value = re(x) + i*im(x), re/im Fraction coeff lists ascending."""
    __slots__ = ("re", "im", "phi")

    def __init__(self, re, im, phi):
        self.re = [Fraction(v) for v in re]
        self.im = [Fraction(v) for v in im]
        self.phi = phi


def zzero(phi):
    return CycZ([Fraction(0)], [Fraction(0)], phi)


def zadd(x, y):
    n = max(len(x.re), len(y.re))
    re = [(x.re[i] if i < len(x.re) else Fraction(0))
          + (y.re[i] if i < len(y.re) else Fraction(0)) for i in range(n)]
    im = [(x.im[i] if i < len(x.im) else Fraction(0))
          + (y.im[i] if i < len(y.im) else Fraction(0)) for i in range(n)]
    return CycZ(re, im, x.phi)


def zmul(x, y):
    # (x.re + i x.im)(y.re + i y.im): re = x.re*y.re - x.im*y.im,
    # im = x.re*y.im + x.im*y.re  (all products reduced mod Phi)
    a = cyc_reduce(poly_mul(x.re, y.re), x.phi)
    b = cyc_reduce(poly_mul(x.im, y.im), x.phi)
    c = cyc_reduce(poly_mul(x.re, y.im), x.phi)
    d = cyc_reduce(poly_mul(x.im, y.re), x.phi)
    n = max(len(a), len(b))
    re = [(a[i] if i < len(a) else Fraction(0))
          - (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    n2 = max(len(c), len(d))
    im = [(c[i] if i < len(c) else Fraction(0))
          + (d[i] if i < len(d) else Fraction(0)) for i in range(n2)]
    return CycZ(re, im, x.phi)


def zis_zero(x):
    return all(v == 0 for v in x.re) and all(v == 0 for v in x.im)


def zone(phi):
    return CycZ([1], [0], phi)


def zeta_pow(e, phi, m):
    """zeta^e (e integer, any sign) as a cyclotomic-ring element."""
    e %= m
    return CycZ(cyc_reduce([0] * e + [1], phi), [0], phi)


def zconst(fr_re, fr_im, phi):
    return CycZ([fr_re], [fr_im], phi)


def _matmul_cyc(A, B):
    d = len(A)
    phi = A[0][0].phi

    def _zsum(gen):
        it = iter(gen)
        out = next(it)
        for p in it:
            out = zadd(out, p)
        return out

    return [[_zsum(zmul(A[a][t], B[t][b]) for t in range(d))
             for b in range(d)] for a in range(d)]


def _rational_pi_ratio(gtxt):
    """if clock == pi * (rational) exactly by the frozen string grammar
    ('pi', 'pi*p/q', 'pi*p', 'p/q*pi', 'p*pi'), return the Fraction,
    else None."""
    txt = str(gtxt).replace(" ", "")
    if txt == "pi":
        return Fraction(1)
    if txt.startswith("pi*"):
        try:
            return Fraction(txt[3:])
        except (ValueError, ZeroDivisionError):
            return None
    if txt.endswith("*pi"):
        try:
            return Fraction(txt[:-3])
        except (ValueError, ZeroDivisionError):
            return None
    return None


def _W_cyclotomic(letters, gens, p, m, phi):
    """W(g) exactly in Q[1/2][zeta_m] (re + i im slots): rotations are
    cos = (z + z^-1)/2, sin = (z - z^-1)/(2i); matrix letters must be
    exact Fractions."""
    gen_by = {gd["name"]: gd for gd in gens}
    dims = [int(L["dim"]) for L in letters if L["kind"] == "rotation"]
    d = dims[0] if dims else max(gd["dim"] for gd in gens)
    W = [[zone(phi) if a == b else zzero(phi) for b in range(d)]
         for a in range(d)]
    for L in letters:
        mult = int(L["mult"])
        F = [[zone(phi) if a == b else zzero(phi) for b in range(d)]
             for a in range(d)]
        if L["kind"] == "rotation":
            z1 = zeta_pow(mult * p, phi, m)
            zi = zeta_pow(-mult * p, phi, m)
            two = zadd(z1, zi)                      # 2 cos
            cos_e = CycZ([v / 2 for v in two.re],
                         [v / 2 for v in two.im], phi)
            dif = zadd(z1, CycZ([-v for v in zi.re],
                                [-v for v in zi.im], phi))
            half = [v / 2 for v in dif.re]          # dif/2 (re slot)
            half_im = [v / 2 for v in dif.im]
            # sin = dif/(2i) = -i dif/2: as value = re + i*im, the im
            # slot is -dif/2; -sin has im slot +dif/2.
            a0, b0 = int(L["plane"][0]), int(L["plane"][1])
            assert a0 < d and b0 < d
            F[a0][a0] = cos_e
            F[b0][b0] = cos_e
            F[a0][b0] = CycZ([0], [v + h for v, h in zip(half_im, half)],
                             phi)
            F[b0][a0] = CycZ([0], [-v - h for v, h in zip(half_im, half)],
                             phi)
        else:
            gd = gen_by[L["gen"]]
            assert is_exact(gd["E"])
            n = gd["dim"]
            R = [[gd["E"][a][b][0] + 1j * 0 for b in range(n)]
                 for a in range(n)]
            Rre = [[gd["E"][a][b][0] for b in range(n)] for a in range(n)]
            Rim = [[gd["E"][a][b][1] for b in range(n)] for a in range(n)]
            if mult < 0:
                # exact inverse over Q of the real part composed with
                # the imaginary structure: full complex inverse via
                # (2n x 2n) real system
                A2 = [[Fraction(0)] * (2 * n) for _ in range(2 * n)]
                for a in range(n):
                    for b in range(n):
                        A2[a][b] = Rre[a][b]
                        A2[a][b + n] = -Rim[a][b]
                        A2[a + n][b] = Rim[a][b]
                        A2[a + n][b + n] = Rre[a][b]
                B2 = [[Fraction(1 if i == j else 0) for j in range(2 * n)]
                      for i in range(2 * n)]
                # Gauss-Jordan
                for col in range(2 * n):
                    piv = next((r for r in range(col, 2 * n)
                                if A2[r][col] != 0), None)
                    assert piv is not None, "singular generator matrix"
                    A2[col], A2[piv] = A2[piv], A2[col]
                    B2[col], B2[piv] = B2[piv], B2[col]
                    pv = A2[col][col]
                    A2[col] = [v / pv for v in A2[col]]
                    B2[col] = [v / pv for v in B2[col]]
                    for r in range(2 * n):
                        if r != col and A2[r][col] != 0:
                            f = A2[r][col]
                            A2[r] = [A2[r][j] - f * A2[col][j]
                                     for j in range(2 * n)]
                            B2[r] = [B2[r][j] - f * B2[col][j]
                                     for j in range(2 * n)]
                U = [[zconst(B2[a][b], B2[a][b + n], phi)
                      for b in range(n)] for a in range(n)]
            else:
                U = [[zconst(Rre[a][b], Rim[a][b], phi)
                      for b in range(n)] for a in range(n)]
            for _ in range(abs(mult)):
                F = _matmul_cyc(F, U)
        W = _matmul_cyc(W, F)
    return W


def closure_exact(gtxt, letters, gens):
    """exact closure certificate at clock pi*p/q: W^k = sign*I in
    Q[1/2][zeta_{2q}], k <= K1_MAX. Returns (k, sign) | None (checked,
    does NOT close) | 'noexact' (clock not pi-rational by the frozen
    grammar, or q > Q_EXACT_CAP, or a float generator)."""
    if any(not is_exact(gd["E"]) for gd in gens):
        return "noexact"
    fr = _rational_pi_ratio(gtxt)
    if fr is None or fr.denominator > Q_EXACT_CAP:
        return "noexact"
    p, q = fr.numerator, fr.denominator
    m = 2 * q
    phi = phi_m(m)
    W = _W_cyclotomic(letters, gens, p, m, phi)
    d = len(W)
    Mk = [[zone(phi) if a == b else zzero(phi) for b in range(d)]
          for a in range(d)]
    for k in range(1, K1_MAX + 1):
        Mk = _matmul_cyc(Mk, W)
        for sign in (1, -1):
            close = True
            for a in range(d):
                for b in range(d):
                    diff = zadd(Mk[a][b], CycZ(
                        [-sign if a == b else 0], [0], phi))
                    if not zis_zero(diff):
                        close = False
                        break
                if not close:
                    break
            if close:
                return (k, sign)
    return None


def _gen_float(gd):
    return not is_exact(gd["E"])


ok5 = True
ST_LETTERS = [{"kind": "rotation", "dim": 2, "plane": [0, 1], "mult": 1}]
rA = closure_exact("pi*1/2", ST_LETTERS, [])
rB = closure_exact("0.2", ST_LETTERS, [])
ok5 = chk("G1-selftest: exact cyclotomic engine certifies the 2x2 "
          "rotation closing at pi*1/2 (expect (2, -1), got %r) and "
          "declines the non-pi-rational clock 0.2 (got %r)" % (rA, rB),
          rA == (2, -1) and rB == "noexact")

# ---- G1 at the candidate clock ----


def _cabs(z):
    return mp.sqrt(z[0] * z[0] + z[1] * z[1])


def _closure_num(gv, kmax=None):
    Wm = W_eval(gv)
    d = len(Wm)
    Mk = [[(1 if a == b else 0, 0) for b in range(d)] for a in range(d)]
    best, best_k, first_k, first_sign = None, 0, None, None
    for k in range(1, (kmax or K1_MAX) + 1):
        Mk = mmmul(Mk, Wm)
        dI = max(_cabs((Mk[a][b][0] - (1 if a == b else 0),
                        Mk[a][b][1])) for b in range(d) for a in range(d))
        dM = max(_cabs((Mk[a][b][0] + (1 if a == b else 0),
                        Mk[a][b][1])) for b in range(d) for a in range(d))
        dev = min(dI, dM)
        if best is None or dev < best:
            best, best_k = mp.mpf(dev), k
        if first_k is None and dev < gate:
            first_k, first_sign = k, (1 if dI <= dM else -1)
    return best, best_k, first_k, first_sign


g_txt = pres.get("clock")
G1 = {"clock": str(g_txt)}
g1_ok = False
first_k = None
ex = "noexact"
if g_txt is None:
    G1["result"] = "NO-CLOCK: no closure claim can be evaluated"
else:
    gate = (G1_NUM if any(_gen_float(gd) for gd in gens) else G1_EXACT)
    with mp.workdps(56):
        best, best_k, first_k, first_sign = _closure_num(
            eval_clock(str(g_txt)))
        G1["min_dev_dps50"] = mp.nstr(best, 10)
        G1["argmin_k"] = best_k
        G1["first_close_k"] = first_k
        G1["first_close_sign"] = first_sign
        ex = closure_exact(str(g_txt),
                           pres.get("clock_product",
                                    {}).get("letters", []), gens)
    G1["exact_certificate"] = ex
    g1_ok = (ex not in (None, "noexact")) or first_k is not None
    G1["gate"] = str(gate)
    with mp.workdps(50):
        g0 = eval_clock(str(g_txt))
        gate = G1_NUM  # slope dev values only need the numeric scale
        dm, _, _, _ = _closure_num(g0 - mp.mpf("0.0001"), kmax=16)
        dp, _, _, _ = _closure_num(g0 + mp.mpf("0.0001"), kmax=16)
        sl = abs(dp - dm) / (2 * mp.mpf("0.0001"))
        G1["dev_at_clock_minus_1e-4"] = mp.nstr(dm, 8)
        G1["dev_at_clock_plus_1e-4"] = mp.nstr(dp, 8)
        G1["slope_at_clock"] = mp.nstr(max(sl, mp.mpf("1e-9")), 6)
    if (ex not in (None, "noexact")) and _rational_pi_ratio(
            str(g_txt)) is None:
        G1["hermite_lindemann_clause"] = (
            "closure certificate at a clock that is NOT pi-rational: "
            "forces e^{ig} algebraic - the documented V438 clause is "
            "the only clean exit and is consigned")
data["G1"] = G1
ok6 = chk("G1-closure at their own clock %s: first close k=%s sign %s "
          "(min dev %s, gate %s; exact cert %r)"
          % (g_txt, first_k, G1.get("first_close_sign"),
             G1.get("min_dev_dps50"), G1.get("gate"), ex), g1_ok)


# ================================================================
# G2 - re-anchor the certified chain, then evaluate at THEIR clock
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
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


r10_0, cross0, _ = mp_ladder_shift("0.2", 10, 50, PLANES209, BLOCKS,
                                   DENS, CART)
def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
leaf_bare = float(V411_J["deficit_rung10_bare_mp"])
ok_bare_replay = abs(def10_bare - leaf_bare) <= 1e-12
with mp.workdps(40):
    ratio_doors = (TARGETS["target_insertion_0.96388"] / TARGETS["mu_req"])
    rdev = abs(ratio_doors - mp.mpf(repr(DEF_CERT)))
ok_doors = rdev <= mp.mpf("1e-14")
ok_inherit = (abs((INHERIT_FIFTH - COEF) / COEF - INHERIT_MISS)
              <= 1e-12)

G2 = {"bare_replay_anchor": {"def10_bare_mp_at_0.2": def10_bare,
                             "V411_leaf": leaf_bare,
                             "abs_diff": abs(def10_bare - leaf_bare),
                             "gate": 1e-12},
      "doors_arithmetique": {"ratio": mp.nstr(ratio_doors, 25),
                             "V392_leaf": DEF_CERT,
                             "dev": mp.nstr(rdev, 3), "gate": "1e-14"},
      "inherited_fifth_replay": {"read": INHERIT_FIFTH, "COEF": COEF,
                                 "rel_miss": INHERIT_MISS,
                                 "note": "V394 rule (ii): the only "
                                         "inheritable read when no word "
                                         "algebra exists - NOT a door"}}
anch_ok = (ok_bare_replay and ok_doors and ok_inherit)

# contact at THEIR clock (+ declared ladder_shift if any)
G2_rows = []
g2_ok = False
if "clock" in pres and pres.get("clock_product", {}).get("letters"):
    variants = [("bare", None, None)]
    if "ladder_shift" in pres:
        ls = pres["ladder_shift"]
        alpha_txt = ls.get("alpha")
        with mp.workdps(50):
            alpha = eval(str(alpha_txt),
                         {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                          "sqrt": mp.sqrt})
        variants.append(("declared-shift", None,
                         (alpha, int(ls["eig"]))))
    for tag, sterm, seig in variants:
        ang = str(pres["clock"])
        r10, _, _ = mp_ladder_shift(ang, 10, 50, PLANES209, BLOCKS,
                                    DENS, CART, shift_eig=seig)
        def10 = float(abs(r10[10]["F"]) / LOOP)
        out208, cross, _ = mp_ladder_shift(ang, 208, 50, PLANES209,
                                           BLOCKS, DENS, CART,
                                           shift_eig=seig)
        dfull = (float(abs(out208[cross]["F"]) / LOOP)
                 if cross is not None else None)
        read10 = 3.0 * def10 ** 10
        row = {"variant": tag, "clock": ang, "def10": def10,
               "deficit_full": dfull,
               "G2a_ok": dfull is not None
                         and abs(dfull - REQ_DEF) <= 1e-9,
               "read10": read10,
               "read10_vs_COEF_rel": abs(read10 - COEF) / COEF,
               "G2b_ok": abs(read10 - COEF) / COEF <= 1e-4}
        G2_rows.append(row)
        g2_ok |= (row["G2a_ok"] or row["G2b_ok"])
    G2["rows"] = G2_rows
else:
    G2["status"] = "FAIL-INHERITED (V394 rule (ii)): no word algebra - " \
                   "the inheritable fifth read misses COEF at %.3e" % (
                       INHERIT_MISS,)
data["G2"] = G2
ok7 = chk("G2-reanchor+contact: bare rung-10 replay %.12f vs V411 leaf "
          "%.12f (<= 1e-12) AND doors %s (dev %s <= 1e-14) AND "
          "inherited-fifth replay (miss %.6e) AND contact at their "
          "clock %s EVALUATED (%d rows or FAIL-INHERITED consigned): "
          "deficits %s vs %s; reads %s (rel %s); candidate pass = %s "
          "(gate result feeds the verdict, not the check)"
          % (def10_bare, leaf_bare, mp.nstr(ratio_doors, 12),
             mp.nstr(rdev, 3), INHERIT_MISS, pres.get("clock"),
             len(G2_rows),
             [r.get("deficit_full") for r in G2_rows], REQ_DEF,
             [r.get("read10") for r in G2_rows],
             [r.get("read10_vs_COEF_rel") for r in G2_rows], g2_ok),
          anch_ok and (bool(G2_rows) or "status" in G2))

# ================================================================
# DATUM AUDIT (before G3/G4: it can seal the door)
# ================================================================
def all_numbers(o):
    if isinstance(o, dict):
        for v in o.values():
            for x in all_numbers(v):
                yield x
    elif isinstance(o, list):
        for v in o:
            for x in all_numbers(v):
                yield x
    elif isinstance(o, bool):
        pass
    elif isinstance(o, (int, float)):
        yield float(o)
    elif isinstance(o, str):
        try:
            yield float(o)
        except ValueError:
            try:
                yield float(Fraction(o))
            except (ValueError, ZeroDivisionError):
                pass


num_pool = [x for x in all_numbers(pres)]
datum_rows = {}
datum_hit = False
raw_hits = {}
for dec in BOOKED_DECIMALS:
    hits = [repr(v) for v in num_pool if v == float(dec)]
    import re as _re
    raw = raw_hits[dec] = bool(_re.search(
        r"(?<![\d.eE+\-])" + _re.escape(dec) + r"(?![\d.eE])", pres_raw))
    datum_rows[dec] = {"numeric_hits": hits, "raw_text_hit": raw}
    datum_hit |= (bool(hits) or raw)
data["datum_audit"] = {
    "booked_decimals": BOOKED_DECIMALS,
    "audit": datum_rows,
    "note": "the datum inside the presentation is the fault V394 named; "
            "the Hermite-Lindemann clause (closure at a clock that is "
            "not pi-rational forces e^{ig} algebraic) is the only clean "
            "exit; audit semantics V438 numeric equality + raw-text "
            "occurrence"}
ok9 = chk("datum-audit: the six booked decimals hit NO constant of the "
          "presentation (numeric + raw text): %s"
          % ("CLEAN" if not datum_hit else
             "HIT -> G4 = PORTEE-FERTEE-DATUM"), not datum_hit)

# ================================================================
# G3/G4 - band block, V192 cone_at formulas verbatim (ADDENDA bis)
# ================================================================


def band_matrix_terms(terms, dim):
    out = []
    for t in terms:
        d = int(t["matrix"]["dim"])
        assert d == dim
        E = []
        for row in t["matrix"]["entries"]:
            cellrow = []
            for cell in row:
                if "r" in cell:
                    re = float(Fraction(int(cell["r"][0]),
                                        int(cell["r"][1])))
                    im = float(Fraction(int(cell["i"][0]),
                                        int(cell["i"][1])))
                else:
                    re, im = float(cell["f"]), 0.0
                cellrow.append(complex(re, im))
            E.append(cellrow)
        out.append((tuple(int(x) for x in t["path"]),
                    np.array(E, dtype=complex)))
    return out


def T_of_k(terms, k):
    d = terms[0][1].shape[0]
    M = np.zeros((d, d), dtype=complex)
    for path, Mat in terms:
        ph = 2.0 * math.pi * (k[0] * path[0] + k[1] * path[1]
                              + k[2] * path[2])
        M = M + math.e ** (1j * ph) * Mat
    return M


def wrap(x):
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def band_eval(band):
    dim = int(band["terms"][0]["matrix"]["dim"])
    terms = band_matrix_terms(band["terms"], dim)
    node_decl = band.get("node")

    def gap_at(k):
        w = np.linalg.eigvals(T_of_k(terms, k))
        return float(np.abs(wrap(np.angle(w))).min())

    node, n_search = None, 0
    if node_decl is not None:
        n_search = 0
        if gap_at(tuple(float(x) for x in node_decl)) < 1e-8:
            node = tuple(float(x) for x in node_decl)
    if node is None:
        best = (1e9, None)
        step = 1.0 / 32.0
        for i in range(33):
            for j in range(33):
                for kk in range(33):
                    n_search += 1
                    k = (i * step, j * step, kk * step)
                    gp = gap_at(k)
                    if gp < best[0]:
                        best = (gp, k)
                    if gp < 1e-8:
                        node = k
                        break
                if node:
                    break
            if node:
                break
        if node is None and best[0] < 1e-6:
            node = best[1]
    if node is None:
        return {"gap": None, "note": "no gapless node found (grid "
                                     "search %d nodes)" % n_search}
    M0 = T_of_k(terms, node)
    w, V = np.linalg.eig(M0)
    ph = np.angle(w)
    gap = float(np.abs(wrap(ph)).min())
    Q = V[:, np.abs(wrap(ph)) < 1e-12]
    Q, R = np.linalg.qr(Q)
    ng = int(np.sum(np.abs(np.diag(R)) > 1e-8))
    Q = Q[:, :ng]
    if ng == 0:
        return {"gap": gap, "note": "no gapless subspace at node"}
    DQ = 1e-5
    S = []
    for kk in range(3):
        e = np.zeros(3)
        e[kk] = DQ
        dM = (T_of_k(terms, tuple(node[a] + e[a] for a in range(3)))
              - T_of_k(terms, tuple(node[a] - e[a] for a in range(3)))
              ) / (2 * DQ)
        S.append(1j * Q.conj().T @ M0.conj().T @ dM @ Q)
    nrm = [float(np.linalg.norm(s)) for s in S]
    com = max(float(np.linalg.norm(S[i] @ S[j] - S[j] @ S[i]))
              for i in range(3) for j in range(i + 1, 3))
    rho = com / (sum(n * n for n in nrm) / 3.0) if max(nrm) > 0 else 0.0
    sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
        d[0] * S[0] + d[1] * S[1] + d[2] * S[2]))) for d in DIRS])
    vmax = sp.max(axis=1)
    An = float((vmax.max() - vmax.min()) / vmax.max()) if vmax.max() \
        > 0 else 1.0
    ch = int(band.get("spin2_channel", 0))
    ch = min(max(ch, 0), ng - 1)
    v2s = []
    for ax in range(3):
        for sg in (1, -1):
            k0 = 1e-4 * sg
            kk = list(node)
            kk[ax] += k0
            w1 = wrap(np.angle(np.linalg.eigvals(T_of_k(terms,
                                                        tuple(kk)))))
            w1 = np.sort(np.abs(w1))
            v2s.append(float(w1[ch]) / 1e-4)
    v2 = max(v2s)
    return {"node": list(node), "n_search_nodes": n_search, "gap": gap,
            "ngapless": ng, "rho_comm": rho, "anisotropy": An,
            "v_dirs_max": float(vmax.max()), "v2_axes": v2s, "v2": v2,
            "spin2_channel": ch}


band = pres.get("band")
if band is None:
    G3 = {"status": "NOT-EVALUE: no band block (ADDENDA bis: le bloc "
                      "est la moitie de l'invention; c'est une donnee "
                      "d'entree, pas une excuse)"}
    G4 = dict(G3)
    g3_ok = g4_ok = False
    band_evaluated = False
else:
    # engine self-test FIRST: a synthetic UNITARY module U(k) =
    # e^{i th_x s_x} e^{i th_y s_y} e^{i th_z s_z}, th = 8 pi k (paths
    # +-4), exact halves on Z[1/2] - analytic answers: gap 0 at the
    # declared node, rho = 3/sqrt2 * ... consigned below, v2 = 8 pi
    # on every axis, anisotropy 0. V192 formulas verbatim.
    def _fmul(A, B):
        out = {}
        for pa, Ma in A:
            for pb, Mb in B:
                p = tuple(pa[i] + pb[i] for i in range(3))
                M = np.asarray(Ma, dtype=complex) @ np.asarray(
                    Mb, dtype=complex)
                if p in out:
                    out[p] = out[p] + M
                else:
                    out[p] = M
        return sorted(((k, v) for k, v in out.items()
                       if np.abs(v).max() > 1e-15))
    def _factor2(sgn):
        ax = {"x": (4, 0, 0), "y": (0, 4, 0), "z": (0, 0, 4)}[sgn]
        sa = {"x": np.array([[0, 1], [1, 0]]),
              "y": np.array([[0, -1j], [1j, 0]]),
              "z": np.array([[1, 0], [0, -1]])}[sgn]
        # e^{i th sa} = cos I + i sin sa ; cos = (E+ + E-)/2 ;
        # i sin = (E+ - E-)/2 * sa
        Ep = tuple(ax)
        Em = tuple(-v for v in ax)
        I2 = np.eye(2, dtype=complex)
        return [(Ep, 0.5 * I2 + 0.5 * sa),
                (Em, 0.5 * I2 - 0.5 * sa)]
    facs = [_factor2(s) for s in "xyz"]
    prod = [(0, 0, 0), np.eye(2, dtype=complex)]
    prod = [prod]
    for f in facs:
        prod = _fmul(prod, [(p, M) for p, M in f if
                            np.abs(M).max() > 1e-15])
    bad = [p for p, M in prod
           if np.abs(M * 8 - np.round((M * 8).real)
                     - 1j * np.round((M * 8).imag)).max() > 1e-9]
    assert not bad, bad
    mpath = []
    for p, M in prod:
        ent = [[{"r": [int(round((M[a][b].real) * 8)), 8],
                 "i": [int(round((M[a][b].imag) * 8)), 8]}
                for b in range(2)] for a in range(2)]
        mpath.append({"path": list(p), "matrix": {"dim": 2,
                                                  "entries": ent}})
    st = band_eval({"terms": mpath, "node": [0.0, 0.0, 0.0],
                    "spin2_channel": 0})
    st_ok = (st.get("gap") is not None and st["gap"] < 1e-8
             and abs(st["rho_comm"] - math.sqrt(2)) < 1e-3
             and abs(st["v2"] - 8.0 * math.pi) < 1e-3
             and st["anisotropy"] < 1e-3)
    log("band-engine-selftest: synthetic unitary SU(2) module recovered "
        "at the declared node (gap %.1e < 1e-8, rho %.6f vs sqrt2 = "
        "1.414214, v2 %.6f vs 8pi = 25.132741, aniso %.1e < 1e-3) - "
        "V192 formulas verbatim in the band semantics: %s"
        % (st.get("gap", -1), st.get("rho_comm", -1), st.get("v2", -1),
           st.get("anisotropy", -1), "OK" if st_ok else "BROKEN"))
    if not st_ok:
        data["band_selftest"] = st
        G3 = {"status": "MACHINERY-BROKEN at band selftest",
              "pass": False}
        G4 = dict(G3)
        G4["pass"] = False
        data["G3"] = G3
        data["G4"] = G4
        g3_ok = g4_ok = band_evaluated = False
        ST_OK = False
    else:
        ST_OK = True
        be = band_eval(band)
        data["band_measure"] = be
        band_evaluated = be.get("gap") is not None
        g3_ok = band_evaluated and abs(be["v2"] - 1.0) <= 5e-4
        g4_ok = (band_evaluated and not datum_hit and be["gap"] < 1e-8
                 and be["rho_comm"] > 0.5 and be["anisotropy"] < 0.1)
        G3 = {"v2": be.get("v2"), "gate": "|v2 - 1| <= 5e-4",
              "pass": g3_ok}
        G4 = {"gap": be.get("gap"), "rho_comm": be.get("rho_comm"),
              "anisotropy": be.get("anisotropy"),
              "gate": "gap < 1e-8 AND rho > 0.5 AND aniso < 0.1",
              "datum_seal": bool(datum_hit),
              "status": ("PORTEE-FERTEE-DATUM" if datum_hit else
                         ("pass" if g4_ok else "fail")),
              "pass": g4_ok}
        data["G3"] = G3
        data["G4"] = G4
ok10 = chk("G3-G4-band: engine selftest (synthetic SU(2) node: gap/rho/"
           "v2/aniso at analytic values) %s ; band %s ; G3 |v2-1| <= "
           "5e-4 -> %s ; G4 (gap, rho, aniso vs gates, datum seal: %s) "
           "-> %s (gate results feed the verdict, not the check)"
           % ("OK" if (band is None or ST_OK) else "BROKEN",
              "measured" if band is not None and band_evaluated else
              ("NOT-EVALUE (no band block)" if band is None else
               "no gapless node"),
              G3.get("pass"), datum_hit, G4.get("pass")),
              ST_OK if band is not None else True)

# ================================================================
# chance (booked per gate, attendu_uniforme formulas, consigned BEFORE
# submission - they cannot have been tuned to the presentation)
# ================================================================
with mp.workdps(30):
    sl = mp.mpf(G1.get("slope_at_clock") or "1")
    E_G1 = (mp.mpf("1.5") * mp.mpf("1e-12")) / (mp.mpf(16) ** 2 * max(
        sl, mp.mpf("1e-6")))
E_chance = {
    "G1": float(E_G1),
    "G1_formula": "window 1.5 x 1e-12 / (K^2 x slope at the candidate "
                  "clock, measured central diff 1e-4) - V438 pattern",
    "G2a": 2e-9, "G2b": 2e-4,
    "G2_formula": "uniform over the deficit interval (2e-9 wide gate at "
                  "unit range) / relative 1e-4 x 2",
    "G3": 5e-4, "G3_formula": "uniform speed interval width 2 x gate "
                              "5e-4",
    "G4": 1e-8 / math.pi,
    "G4_formula": "gapless-window fraction 1e-8/pi (phase range) - rho "
                  "and anisotropy inequalities are structural (not "
                  "chance windows), consigned as such",
    "gate_booked": "each <= 1e-1"}
ok_chance = all(v <= 1e-1 for k, v in E_chance.items()
                if isinstance(v, float))
data["chance"] = E_chance
ok11 = chk("chance: per-gate expectations G1 %.2e G2 2e-9/2e-4 G3 "
           "5e-4 G4 %.2e all <= 1e-1 booked"
           % (E_chance["G1"], E_chance["G4"]), ok_chance)

# ================================================================
# verdict
# ================================================================
guards_ok = all(c["ok"] for c in checks)   # freeze, parse, gate engines'
# own selftests included: any broken check -> MACHINERY-BROKEN (V438/
# V439 pattern; the booked guards - freeze, door re-anchoring, datum -
# are among these checks)
gates_order = [("G0", ok0), ("G1", g1_ok),
               ("G2", g2_ok if G2_rows else False),
               ("G3", g3_ok), ("G4", g4_ok)]
first_fail = next((n for n, p in gates_order if not p), None)
hit = all(p for _, p in gates_order)
if hit and guards_ok:
    status = "HIT-NEW-ALGEBRA-PROPOSE"
    data["tribunal_note"] = "V441 tribunal MUST be booked in the foulee " \
                            "BEFORE any new measurement or claim (dps120 " \
                            "re-audit of the presentation, G3/G4 replayed, " \
                            "paper clause only after the tribunal); the " \
                            "paper is NOT touched"
    okV = True
elif first_fail == "G2" and ok0 and g1_ok:
    status = "CANDIDAT-G2-MANQUE"
    okV = True
elif first_fail is None:
    status = "HIT-NEW-ALGEBRA-PROPOSE"
    okV = True
else:
    why = ""
    if first_fail == "G4" and datum_hit:
        why = " (PORTEE-FERTEE-DATUM)"
    if first_fail == "G3" and band is None:
        why = " (NOT-EVALUE: band absent)"
    if first_fail == "G2" and not G2_rows:
        why = " (FAIL-INHERITED: no word algebra)"
    status = "REJETEE-AU-%s%s" % (first_fail, why)
    okV = True
if not guards_ok:
    status = "MACHINERY-BROKEN"
    okV = False
data["verdict_tree"] = {
    "gate_results": {n: bool(p) for n, p in gates_order},
    "datum_hit": bool(datum_hit),
    "first_failed_gate": first_fail,
    "rule": "five doors (G0..G4) all pass -> HIT-NEW-ALGEBRA-PROPOSE "
            "(V441 tribunal BEFORE any claim); G0+G1 pass but G2 misses "
            "-> CANDIDAT-G2-MANQUE; else REJETEE-AU-G<n> with the value "
            "consigned; off-format or unsubmitted -> "
            "BATTERIE-INAPPLICABLE; failed guard -> MACHINERY-BROKEN"}
ok12 = chk("VERDICT: %s" % status, okV)

dump(status, okV)
sys.exit(0 if okV else 1)
