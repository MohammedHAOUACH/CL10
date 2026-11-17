r"""V442 - upper-window root-scan of the ORDERED stage class of the
certified ray.

BOOKING (2026-11-17, committed d8ef9028, suite 305, GPU 1): the twin
window [1.55, 3.05], booked as a verbatim replay of V439 with the
window constants as the ONLY change (seeds 4420-4425 dedicated).
V439 CONIGNED that beyond 1.55 (11pi/18, 13pi/24 & co) unscanned
candidates exist without being evaluated: this dossier scans the
juxtaposed window, it changes no machinery, no cascade, no mp cap,
no G2 dedup, no verdicts - the ONE guard-side exception is booked
by ADDENDA quinq bis (the pi*1/4 census re-find, window-bound,
becomes an out-of-window direct calibration, source consigned).
V439 root-scans the class

    120 cyclic-conjugacy classes of orderings  x  ray {1,2,3}^6 (729)
    = 87,480 members

with the V438 machinery (bond/kron decomposition M = kron(P, U16C^6),
grid + brackets + two refinements + golden polish, witness gate 1e-12,
mp dps40 re-verification), on GPU 1, inside the AUTHOR-IMPOSED 4 h wall
budget - the budget contingencies are booked verbatim:
  - refine phase > 5400 s -> a single refinement x513 (consigned);
  - witness count > 20000 -> mp over the 20000 lowest dev, the rest
    UNVERIFIED-MP-PENDING (consigned);
  - every protocol deviation carries its counter in the JSON.

THE QUOTIENT IS PROVED, NOT ASSUMED: a cyclic rotation of a product of
six factors is a conjugation of the product (F2 F3 F4 F5 F6 F1 =
F1^-1 (F1..F6) F1), so eigenphases - hence every closure deviation -
are identical. The rotation classes of the 720 recorded orderings are
enumerated (guard: 120 classes) and the equality is REPLAYED at
execution (120 x 6 pairs, 4 clocks x 3 rays, |dmind| <= 1e-14).

PROTOCOL AMENDMENT BOOKED BEFORE MEASUREMENT (budget-forced, judgement
untouched): the identity-membership sieve. A member with dev <= 1e-12
at 5 seeded random clocks is IDENTITY-MEMBER (the closed V356 class,
consigned, NEVER root-scanned, NEVER counted new - V438 precedent:
113,176 of 113,192 witnesses were IDENTITY). mp dps40 then applies to
the NON-IDENTITY candidates plus a seeded identity spot-sample
(100 members + 1% of the identity class, 3 fresh clocks each). Only
non-identity witnesses feed the verdicts.

G2 UPGRADED AT BOOKING (wider than V438, which evaluated it only at
TRANSCENDANTALE witnesses): the bare rung-10 reading is re-evaluated
at EVERY PERIODIC_UNNAMED and TRANSCENDANTALE witness that passes G1.

G3/G4: NOT-EVALUABLE, consigned (the ordered class carries no word
algebra - V394 (ii)/(b) and V438 honest note).

T0 anchors read from artifacts only: the V315 720-ordering record
(family P, default stage_order ["T0","F1","T2","F0","T1","F2"] and the
identity closure leaf pi*1/2 k=2), the V333 class/leaves/pi_closure_
ledger, the V411 bare rung-10 leaf, the V419 OPEN targets, the V392
deficit leaf. 12 checks: T0-stages, T0-ray, T0-constants, T0-gpu,
S-quotient, S-sieve, B-ledger, B-scan, B-mp, C-G2, chance, VERDICT.

Verdicts (booked): ZERO-CLOSURE-NONID / PERIODIC-UNNAMED-EXTENDED /
TRANSCENDANTALE-PHYS-CLASS / G2-HIT-ORDERED (tribunal V441 booked
BEFORE any claim) / MACHINERY-BROKEN. The paper is NOT touched.
"""
import importlib.util
import itertools
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "theory_hunt",
                                "V333_clock_transcendence"))

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

import V333_clock_transcendence as V333  # noqa: E402
from cl10 import supercell as SC  # noqa: E402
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
SMOKE = os.environ.get("V442_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V442_upper_window_root_scan", "tier": 1,
           "suite": 305, "status": status, "pass": ok, "data": data,
           "checks": checks,
           "property": "root-scan of the ORDERED six-stage class: 120 "
                       "proved cyclic-conjugacy classes of the 720 V315 "
                       "stage orderings x ray {1,2,3}^6 (729, V333/V411 "
                       "lineage) = 87,480 members, V438 machinery on GPU "
                       "1 in the booked window with the identity sieve "
                       "(closed V356 class consigned, never counted new), "
                       "G1 gate 1e-12 + mp dps40, G2 bare rung-10 at "
                       "every PERIODIC_UNNAMED and TRANSCENDANTALE "
                       "witness, datum anti-smuggling audit, booked "
                       "chance, 4 h author budget with booked "
                       "contingencies"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v442_upper_window_root_scan.json"),
              "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- pinned certified constants, read from artifacts ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V333_J = jload("V333_clock_transcendence")["data"]
V333_T0 = V333_J["t0"]
V315_VARIANTS = jload("V315_closure_quantizer_census")["data"]["variants"]
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
v419 = jload("V419_golden_cell_constant_archaeology")
v392 = jload("V392_two_contact_exact_ladder")
TARGETS = {k: mp.mpf(v[0]) for k, v in v419["data"]["targets"].items()
           if v[1] == "OPEN"}
DEF_CERT = float(v392["data"]["deficit_certified_leaf"])
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
WORST_UNIT = float(V333_T0["worst_unitarity_dev"])
leaf_fifth = float(V333_T0["fifth_closure"]["min_dev"])

BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
G_LO, G_HI = 1.55, 3.05                        # booked V442 window
N_IV = 512                                          # booked 513 nodes
BRACKET_DEV = 0.2                                   # booked bracket gate
KMAX = int(V333.K_MAX)                              # 16
G_WIT = 1e-12                                       # witness gate
G1_MARGIN = mp.mpf("1e-13")                         # booked mp margin
SIEVE_CLK = 5                                       # booked sieve clocks
REFINE_SUBS = 512                                   # booked refinements
MP_CAP = 20000                                      # booked budget fallback
REFINE_FALLBACK_S = 5400.0                          # booked fallback trigger

# ================================================================
# ordering classes: 720 -> 120 (proved conjugation, replayed in S-quotient)
# ================================================================
LABEL = [("T" if even else "F") + str(jj) for (even, jj) in SC.STAGES]
perm6 = list(itertools.permutations(range(6)))


def rot_class(p):
    return min(tuple(p[k:] + p[:k]) for k in range(6))


classes = {}
for p in perm6:
    classes.setdefault(rot_class(p), []).append(p)
REPS = sorted(classes)
log("ordering classes: %d permutations -> %d rotation classes"
    % (len(perm6), len(REPS)))

# ================================================================
# T0-ray: the 729-member ordered-class ray (ADDENDA-free, booked)
# ray index m in {1,2,3} <-> multiplier c = m - 3 in {-2,-1,1}
# ================================================================
MULTS = V333.MULTS                                  # (-2,-1,1,2)
NMEM_V333 = V333.NMEM                               # 4096
prod_all4096 = list(itertools.product(MULTS, repeat=6))
RAY729 = [c for c in prod_all4096 if 2 not in c and 1 not in c
          or True]                                  # placeholder guard below
# c values in {-2,-1,1} <=> multiplier 2 (ray index 4) excluded:
RAY729 = [c for c in prod_all4096 if all(v != 2 for v in c)]
ray_ok = len(RAY729) == 729 == 3 ** 6
# enumeration consistency with the V333 index convention:
idx_of = {c: i for i, c in enumerate(prod_all4096)}
for c in (RAY729[0], RAY729[364], RAY729[728]):
    ray_ok &= (list(V333.member_of(idx_of[c])) == list(c))
N_ORD = len(REPS) if not SMOKE else 5
RAY = RAY729 if not SMOKE else RAY729[:8]
N_RAY = len(RAY)
MC = np.array([c for c in RAY], dtype=np.int64)     # (N_RAY, 6) per stage
MIDX = np.zeros((N_RAY, 6), dtype=np.int64)
for j in range(6):
    for i, m in enumerate(MULTS):
        MIDX[:, j] = np.where(MC[:, j] == m, i, MIDX[:, j])
ORD = np.array(REPS[:N_ORD], dtype=np.int64)        # (N_ORD, 6)
NMEM = N_ORD * N_RAY
data["ray_class"] = {
    "source": "V333 certified class (MULTS product) restricted per the "
              "booked ray {1,2,3}^6: multiplier value 2 (V411 ray index "
              "4) excluded -> c in {-2,-1,1}^6 = 729; orderings: the 720 "
              "stage orderings recorded by V315 family P, quotiented by "
              "PROVEN cyclic conjugation to %d classes" % N_ORD,
    "MULTS": list(MULTS), "n_ray": N_RAY, "n_orders": N_ORD,
    "n_members": NMEM,
    "v333_full_class_anchor": {"n_members": NMEM_V333,
                               "closure_tests": V333_J["closure_tests"]},
    "enumeration_spot_check": {str(idx_of[c]): list(c) for c in
                               (RAY729[0], RAY729[364], RAY729[728])}}
chk("T0-ray: the 729-member booked ray re-read from the V333 certified "
    "class (729 == 3^6, multiplier value 2 excluded, V333.member_of "
    "consistency at 3 spots)", ray_ok)
if not ray_ok:
    dump("MACHINERY-BROKEN", False)
    sys.exit(0)

# ================================================================
# T0-stages: the V315 ordering artifact re-read + the dial anchor:
# the identity ordering of our replica == V333.build exactly
# ================================================================
famP = [v for v in V315_VARIANTS if v.get("family") == "P"]
orders_v315 = [v["stage_order"] for v in famP]
t0st_ok = len(orders_v315) == 720 and len(set(map(tuple, orders_v315))) == 720
DEFAULT_ORDER = ["T0", "F1", "T2", "F0", "T1", "F2"]
t0st_ok &= (tuple(DEFAULT_ORDER) in set(map(tuple, orders_v315)))
# label map consistency: our LABEL list matches the V315 vocabulary
t0st_ok &= (sorted(LABEL) == sorted(set(LABEL)))
# the V315 identity-closure leaf replay (pi*1/2 k=2 dev <= 1e-14)
idrow = next(v for v in famP if v["stage_order"] == DEFAULT_ORDER)
pi2 = idrow["closures"].get("pi*1/2", {})
t0st_ok &= (pi2.get("k") == 2 and pi2.get("dev", 1) <= 1e-14)
data["stage_anchor"] = {
    "v315_family_P_records": len(orders_v315),
    "distinct_orders": len(set(map(tuple, orders_v315))),
    "default_stage_order": DEFAULT_ORDER,
    "stage_labels_ours": LABEL,
    "identity_closure_leaf": {"clock": "pi*1/2", "k": pi2.get("k"),
                              "dev": pi2.get("dev")}}

# ================================================================
# GPU probe (recopiée de V435 / V438: USE_GPU bound before any cupy use)
# ================================================================
USE_GPU = False
if os.environ.get("CL10_V442_GPU") == "1":
    try:
        import cupy as cp
        _p = cp.empty(4096, dtype=cp.float64)
        cp.add(_p[:1], _p[1:2])
        del _p
        _m = cp.eye(64, dtype=cp.complex128)
        cp.matmul(_m, _m)
        _m = cp.linalg.inv(_m)
        del _m
        USE_GPU = True
    except Exception:
        USE_GPU = False
log("backend scan: %s" % (("cupy on CUDA_VISIBLE_DEVICES=%s"
                           % os.environ.get("CUDA_VISIBLE_DEVICES", "unset"))
                          if USE_GPU else "numpy host"))
data["gpu_backend"] = "cupy" if USE_GPU else "numpy host"
chk("T0-gpu: backend scan == cupy demande et actif "
    "(CUDA_VISIBLE_DEVICES consigne)", USE_GPU,
    detail="CL10_V442_GPU=%s USE_GPU=%s CUDA_VISIBLE_DEVICES=%s"
           % (os.environ.get("CL10_V442_GPU", "unset"), USE_GPU,
              os.environ.get("CUDA_VISIBLE_DEVICES", "unset")))
XP = cp if USE_GPU else np

# ---- stage replica (V438 verbatim) + E1/E2 ----
U16C = np.asarray(V333.U16C, dtype=complex)
U6 = np.linalg.matrix_power(U16C, 6)
E1L, E2L = [], []
for j in range(6):
    even, jj = SC.STAGES[j]
    E1 = np.zeros((8, 8), dtype=complex)
    E2 = np.zeros((8, 8), dtype=complex)
    bit = 1 << jj
    for e in range(8):
        if (e & bit) == (0 if even else bit):
            o = e ^ bit
            E1[e, e] = 1.0
            E1[o, o] = 1.0
            E2[e, o] = -1j
            E2[o, e] = -1j
    E1L.append(E1)
    E2L.append(E2)

okstage = True
sdev = 0.0
for j in range(6):
    even, jj = SC.STAGES[j]
    for b in (0.0, 0.3, 1.1, 2.3, 1.55, -0.7):
        Sx = (np.eye(8, dtype=complex) + (math.cos(b) - 1.0) * E1L[j]
              + math.sin(b) * E2L[j])
        S0 = SC.stage_matrix(even, jj, 0.0, b, b)
        sdev = max(sdev, float(np.abs(Sx - S0).max()))
okstage &= sdev <= 1e-15
data["stage_replica_dev"] = sdev

# ---- the identity-ordering dial anchor: replica(order=id) == V333.build ----
cache = {}
eq_ok = True
eq_rows = {}
for im in (0, 555, 1234, 2048, 3000, 4000, 4095):
    c = tuple(prod_all4096[im])
    for g in (math.pi / 4, math.pi / 2, 0.2, 1.1, 1.5):
        M0 = V333.build(c, g, cache)
        P = np.eye(8, dtype=complex)
        for j in range(6):
            v = c[j] * g
            S = (np.eye(8, dtype=complex) + (math.cos(v) - 1.0) * E1L[j]
                 + math.sin(v) * E2L[j])
            P = S @ P
        M1 = np.kron(P, U6)
        d = float(np.abs(M1 - M0).max())
        eq_ok &= d <= 1e-13
        eq_rows["%d@%.4f" % (im, g)] = d
data["dial_identity_equivalence"] = {"max_dev": max(eq_rows.values()),
                                     "rows": len(eq_rows),
                                     "gate": "1e-13 (V333 T0e precedent)"}
t0st_ok &= eq_ok and okstage
chk("T0-stages: the 720 recorded V315 orderings re-read (family P, "
    "distinct 720, default %s), identity closure leaf replayed (k=2, "
    "dev %s), stage replica <= 1e-15 (max %.1e), identity-ordering "
    "dial == V333.build <= 1e-13 (max %.1e)"
    % ("/".join(DEFAULT_ORDER), "%.1e" % (pi2.get("dev") or -1), sdev,
       max(eq_rows.values())), t0st_ok)

# ================================================================
# mind_batch on ORDERED members (V438 bond/kron semantics, verbatim
# closure loop; only the six-factor layer gathers stage AND multiplier)
# ================================================================
I8c = np.eye(8, dtype=complex)
I128R = np.eye(128, dtype=complex).reshape(8, 16, 8, 16)[None]
U6P = [np.linalg.matrix_power(U6, k) for k in range(KMAX + 1)]
U6Pg = [XP.asarray(u) for u in U6P]
I128g = XP.asarray(I128R)
I8g = XP.asarray(I8c)
I16g = XP.asarray(np.eye(16, dtype=complex))
OFFMg = XP.asarray(np.where(np.eye(8, dtype=bool), 0.0, 1.0))
CMAXK = [float(np.abs(u).max()) for u in U6P]
E1Lg = [XP.asarray(E) for E in E1L]
E2Lg = [XP.asarray(E) for E in E2L]
MIDXg = XP.asarray(MIDX)

# member id m = order_idx * N_RAY + ray_idx
MID_ORDER = np.repeat(np.arange(N_ORD, dtype=np.int64), N_RAY)
MID_RAY = np.tile(np.arange(N_RAY, dtype=np.int64), N_ORD)


def mind_batch_ord(mids, gs, kcap=None):
    """mind over k = 1..KMAX of min(||M^k -+ I||_entrymax) for PAIRS
    (ordered member, clock) - the closure_dist/V333 semantics via
    M = kron(P, U6) exactly, chunked (V438 mind_batch adapted to the
    ordering layer). kcap: booked-cascade early abandon - the k-chain
    stops for a chunk once every mindb <= kcap (the exact value below
    kcap is not needed at that cascade stage; the witness gate 1e-12
    and the polish call run with kcap=None, full chain)."""
    out = np.empty(len(gs), dtype=np.float64)
    CH = 1024 if SMOKE else 8192        # quater: 3090 24GB holds the
    # (nb,8,16,8,16) kron tensor chain at CH=8192 (~10.5 GB peak)
    n = len(gs)
    for a in range(0, n, CH):
        bb = slice(a, min(a + CH, n))
        gsb = gs[bb]
        mem = mids[bb]
        ordr = ORD[MID_ORDER[mem]]                # (nb, 6) stage sequence
        ray = MID_RAY[mem]                        # (nb,)
        nb = len(gsb)
        # quater quinq: the stage layer is BUILT ON GPU (the numpy host
        # build + H2D of (6,4,nb,8,8) was a 25 MB per chunk transfer -
        # 140 GB over the booked grid; identical arithmetic, cos/sin
        # last-ulp GPU-vs-CPU noise ~1e-16, far under every guard)
        ordr_g = XP.asarray(ordr)
        ray_g = XP.asarray(ray)
        multv = XP.array(np.array(MULTS, dtype=np.float64)
                         [:, None] * gsb[None, :])
        cosv, sinv = XP.cos(multv), XP.sin(multv)
        SA = XP.empty((6, len(MULTS), nb, 8, 8), dtype=complex)
        for j in range(6):
            for mi in range(len(MULTS)):
                SA[j, mi] = (I8g[None]
                             + (cosv[mi] - 1.0)[:, None, None] * E1Lg[j]
                             + sinv[mi][:, None, None] * E2Lg[j])
        # SA: (6, 4, nb, 8, 8)
        P = XP.asarray(I8c[None].repeat(nb, axis=0))
        ar = np.arange(nb)
        ar_g = XP.arange(nb)
        for t in range(6):
            jt = ordr_g[:, t]
            # MIDXg[ray, stage j]: multiplier index of stage j of ray
            mi = MIDXg[ray_g, jt]
            S_sel = SA[jt, mi, ar_g]
            P = XP.matmul(S_sel, P)
        Pk = XP.asarray(I8c[None].repeat(nb, axis=0))
        mindb = XP.full(nb, 1e9)
        for k in range(1, KMAX + 1):
            Pk = XP.matmul(Pk, P)
            Uk = U6Pg[k]
            # quater sexies: M^k = kron(Pk, U6^k) block structure - the
            # off-diagonal 16x16 blocks are z_ab * Uk entries and NEVER
            # carry the -+ I, so their entry-max is max|z_ab| x max|Uk|
            # exactly (real arithmetic identity; ulp-only re-association
            # ~1e-16 vs V438's full-tensor product form, far under every
            # gate and checked independently by the dial-identity and
            # V333-leaf guards which run through THIS kernel). Only the
            # 8 diagonal blocks need the 16x16 scan against -+ I: 8x
            # fewer big-tensor passes (V438 materialised all 64).
            off = (XP.abs(Pk) * OFFMg).max(axis=(1, 2)) * CMAXK[k]
            mxm = off
            mxp = off
            for a in range(8):
                Zu = Pk[:, a, a][:, None, None] * Uk
                mxm = XP.maximum(mxm, XP.abs(Zu - I16g).reshape(nb, -1).max(1))
                mxp = XP.maximum(mxp, XP.abs(Zu + I16g).reshape(nb, -1).max(1))
            mindb = XP.minimum(mindb, XP.minimum(mxm, mxp))
            if kcap is not None and bool(XP.all(mindb <= kcap)):
                break
        out[bb] = XP.asnumpy(mindb) if USE_GPU else np.asarray(mindb)
    return out


# ---- equivalence: ordered replica vs V333.build on the identity order ----
# (already covered above by dial_identity_equivalence)

# ================================================================
# S-quotient guard: replay the conjugation equality at execution
# ================================================================
rngQ = np.random.default_rng(4420)
q_clocks = rngQ.uniform(G_LO, G_HI, 4)
q_rays = (0, N_RAY // 2, N_RAY - 1)
q_mids_rep, q_mids_rot = [], []
q_max_dev = 0.0
quot_rows = []
for oi in range(N_ORD):
    rep_t = tuple(int(x) for x in ORD[oi])
    for k in range(6):
        rot = rep_t[k:] + rep_t[:k]
        # build a temporary ordered member for rot of ray r:
        # find the class representative id = this rep; the rotated member
        # is evaluated by an ad-hoc ordered batch: reuse mind on the rep,
        # but the rotated permutation is not in ORD - evaluate directly.
        for r in q_rays:
            c = MC[r]
            devs = []
            for g in q_clocks:
                P = np.eye(8, dtype=complex)
                for j in rot:
                    v = c[j] * g
                    S = (np.eye(8, dtype=complex)
                         + (math.cos(v) - 1.0) * E1L[j] + math.sin(v)
                         * E2L[j])
                    P = S @ P
                M = np.kron(P, U6)
                Pk = np.eye(128, dtype=complex)
                mind = 1e9
                for kk in range(1, KMAX + 1):
                    Pk = Pk @ M
                    mind = min(mind, float(np.abs(Pk - np.eye(128)).max()),
                               float(np.abs(Pk + np.eye(128)).max()))
                devs.append(mind)
            # rep devs via the batch machinery
            mid = oi * N_RAY + r
            devr = mind_batch_ord(np.repeat(np.array([mid]), len(q_clocks)),
                                  q_clocks)
            dq = float(np.max(np.abs(np.array(devs) - devr)))
            q_max_dev = max(q_max_dev, dq)
            if oi < 3 and k < 2 and r == q_rays[0]:
                quot_rows.append({"order": list(rep_t), "rot": list(rot),
                                  "max_dmind": dq})
okQ = q_max_dev <= 1e-14 and len(REPS) == 120
data["S_quotient"] = {"n_permutations": 720,
                      "n_rotation_classes": len(REPS),
                      "replayed_pairs": N_ORD * 6,
                      "clocks_per_pair": 4, "rays_per_pair": len(q_rays),
                      "max_dmind": q_max_dev, "gate": 1e-14,
                      "rows_sample": quot_rows[:12]}
chk("S-quotient: 720 orderings -> %d cyclic-conjugacy classes; the "
    "conjugation equality REPLAYED on %d x %d x %d pairs (max |dmind| "
    "%.1e <= 1e-14)" % (len(REPS), N_ORD, 6, len(q_rays), q_max_dev), okQ)

# ================================================================
# S-sieve: identity membership at 5 seeded random clocks
# ================================================================
rngS = np.random.default_rng(4421)
sv_clocks = rngS.uniform(G_LO, G_HI, SIEVE_CLK)
all_mids = np.arange(NMEM, dtype=np.int64)
tS = time.time()
sv = np.empty((NMEM, SIEVE_CLK))
for ci in range(SIEVE_CLK):
    sv[:, ci] = mind_batch_ord(all_mids, np.full(NMEM, sv_clocks[ci]))
max5 = sv.max(1)
ID_MASK = max5 <= 1e-12
n_id = int(ID_MASK.sum())
n_nonid = NMEM - n_id
log("S-sieve: %d IDENTITY members (dev <= 1e-12 at all %d seeded clocks)"
    " / %d NON-ID in %.1fs" % (n_id, SIEVE_CLK, n_nonid, time.time() - tS))
# spot guards on FRESH clocks
rngS2 = np.random.default_rng(4422)
sp_clocks = rngS2.uniform(G_LO, G_HI, 4)
id_idx = np.where(ID_MASK)[0]
ni_idx = np.where(~ID_MASK)[0]
sp_id = id_idx[:10] if len(id_idx) else np.array([], dtype=np.int64)
sp_ni = ni_idx[:10] if len(ni_idx) else np.array([], dtype=np.int64)
sp_id_dev = mind_batch_ord(np.repeat(sp_id.astype(np.int64),
                                     len(sp_clocks)),
                           np.tile(sp_clocks, len(sp_id))) \
    if len(sp_id) else np.array([0.0])
sp_ni_dev = mind_batch_ord(np.repeat(sp_ni.astype(np.int64),
                                     len(sp_clocks)),
                           np.tile(sp_clocks, len(sp_ni))) \
    if len(sp_ni) else np.array([0.0])
sp_id_max = float(sp_id_dev.max()) if len(sp_id) else None
okS = (sp_id_max is None and SMOKE) or (sp_id_max is not None
                                        and sp_id_max <= 1e-12)
# every NON-ID spot member must be non-identity at >= 1 fresh clock:
for m in sp_ni:
    dv = mind_batch_ord(np.repeat(np.array([int(m)]), len(sp_clocks)),
                        sp_clocks)
    okS &= float(dv.max()) > 1e-12
data["S_sieve"] = {"seed": 4421, "clocks": list(sv_clocks),
                   "n_identity": n_id, "n_nonid": n_nonid,
                   "identity_spot_max_dev_fresh_clocks": sp_id_max,
                   "gate": "identity <= 1e-12 everywhere; non-id > 1e-12 "
                           "somewhere"}
chk("S-sieve: %d/%d members IDENTITY at the 5 seeded clocks (spot on 4 "
    "fresh clocks: identity max %s <= 1e-12, every NON-ID spot member "
    "non-identity somewhere)" % (n_id, NMEM,
                                 "%.1e" % sp_id_max if sp_id_max
                                 is not None else "n/a"), okS)

# ================================================================
# census clocks (V333 named clocks, V438 recopy incl. terdecies fix):
# (a) the B-ledger guard on the FULL 4096-member identity-order class
# (b) the absorption map on the ORDERED class
# ================================================================
CENSUS_R = {}
seenr = set()
for q in range(1, 13):
    for p in range(1, 12 * q):
        g = p / q
        if g < G_LO or g > G_HI or math.gcd(p, q) != 1:
            continue
        k = round(g, 15)
        if k in seenr:
            continue
        seenr.add(k)
        CENSUS_R["%d/%d" % (p, q)] = g
CENSUS_P = {}
for b in range(2, 17):
    for a in range(1, b):
        if math.pi * a / b < G_LO or math.pi * a / b > G_HI:
            continue
        if math.gcd(a, b) == 1:
            CENSUS_P["pi*%d/%d" % (a, b)] = math.pi * a / b
CEN_LABELS = list(CENSUS_R) + list(CENSUS_P)
CEN_GS = np.array([CENSUS_R[l] for l in CENSUS_R]
                  + [CENSUS_P[l] for l in CENSUS_P])

# (a) B-ledger guard: the FULL certified 4096-member class at the
# census clocks, through the V333 module's OWN batch code (the certified
# path itself) on the identity ordering - the exact V438 guard semantics
tC = time.time()
cacheG = {}
LEDGER = dict(jload("V333_clock_transcendence")["data"]
              ["pi_closure_ledger"].items())
pi_row_idx = [len(CENSUS_R) + li for li, lab in enumerate(CENSUS_P)
              if lab in LEDGER]
CEN_CLOSE_FULL = {}
_eval_rows = (pi_row_idx if SMOKE else range(len(CEN_GS)))
for jj in _eval_rows:
    g = CEN_GS[jj]
    Pstack = V333.batch_stack(XP, g, cacheG)
    closed, _kf, _df, _md, _mk, _dp = V333.batch_closure(XP, Pstack)
    CEN_CLOSE_FULL[jj] = XP.asnumpy(closed) if USE_GPU else np.asarray(
        closed)
    del Pstack, closed
log("census full-class V333-batch pass (%d/%d clocks x 4096, the "
    "certified code path) in %.1fs"
    % (len(CEN_CLOSE_FULL), len(CEN_GS), time.time() - tC))
full_rows = []
full_ledger_ok = True
for li, lab in enumerate(CENSUS_P):
    if lab not in LEDGER:
        continue
    mine = int(CEN_CLOSE_FULL[len(CENSUS_R) + li].sum())
    full_rows.append({"clock": lab, "mine_full": mine, "v333": LEDGER[lab]})
    full_ledger_ok &= (mine == LEDGER[lab])
ledger_match = full_ledger_ok

# (b) census pass on the ORDERED class
tC2 = time.time()
CEN_DEV = np.empty((len(CEN_GS), NMEM), dtype=np.float64)
for jj, g in enumerate(CEN_GS):
    CEN_DEV[jj] = mind_batch_ord(all_mids, np.full(NMEM, g))
CEN_CLOSE = CEN_DEV <= 1e-9
log("census clock pass: %d named clocks x %d ordered members in %.1fs"
    % (len(CEN_GS), NMEM, time.time() - tC2))
data["census_ledger_crosscheck"] = {
    "rows": full_rows, "match": full_ledger_ok,
    "note": "per-clock closed counts of the FULL 4096-member class on "
            "the identity ordering, via the V333 module's own "
            "batch_stack/batch_closure (the certified code path) - the "
            "exact V438 B-ledger guard; the ordered-class census rows "
            "feed bracket absorption below"}
chk("B-ledger: the census clock pass reproduces the V333 "
    "pi_closure_ledger per-clock closed counts exactly on the identity "
    "ordering of the FULL certified class, via the V333 module's own "
    "batch_stack/batch_closure (%d pi clocks checked)" % len(full_rows),
    full_ledger_ok)

# identity ordering index + identity-member calibration anchors (the
# sieve EXCLUDES this member from the root-scan, so the pi/4 re-find
# comes from the census pass itself, at the clock)
id_order_idx = int(np.where((ORD == np.arange(6)).all(1))[0][0])
_idx1 = np.where((MC == 1).all(1))[0]
ones_r = int(_idx1[0]) if len(_idx1) else 0
ident_mid = id_order_idx * N_RAY + ones_r
try:
    pi4_row = CEN_LABELS.index("pi*1/4")
    pi4_in_census = bool(CEN_CLOSE[pi4_row, ident_mid])
    pi4_src = "census pass at the clock"
except ValueError:
    # ADDENDA V442 (quinq bis): pi*1/4 falls OUTSIDE the booked
    # window - the re-find becomes an out-of-window direct
    # machinery test at the clock for the identity member (same
    # semantics as the 0.2 leaf calibration; judgment untouched)
    pi4_dev = float(mind_batch_ord(np.array([ident_mid]),
                                   np.array([math.pi / 4]))[0])
    pi4_in_census = pi4_dev <= 1e-9
    pi4_src = "direct out-of-window calibration (ADDENDA quinq bis)"

# ================================================================
# the booked grid: 513 nodes over NON-ID members only
# ================================================================
gs_grid = G_LO + np.arange(N_IV + 1) * ((G_HI - G_LO) / N_IV)
gap = (G_HI - G_LO) / N_IV
log("grid: %d nodes, gap %.10f = 1.5/512 (booked)" % (len(gs_grid), gap))
nonid_mids = np.where(~ID_MASK)[0].astype(np.int64)
tB = time.time()
mind_grid = np.empty((len(gs_grid), len(nonid_mids)), dtype=np.float64)
for jj, g in enumerate(gs_grid):
    mind_grid[jj] = mind_batch_ord(nonid_mids, np.full(len(nonid_mids), g))
    if jj % 64 == 0:
        log("  grid %d/%d (%.1fs, %.1f evals/s)"
            % (jj, len(gs_grid), time.time() - tB,
               (jj + 1) * len(nonid_mids) / max(1e-9, time.time() - tB)))
log("grid pass done in %.1fs (%d NON-ID members)"
    % (time.time() - tB, len(nonid_mids)))

# ---- brackets (V438 run/split/absorb logic, booked gate 0.2) ----
brackets = []
CENSUS_WIT = {}
absorbed_n = 0
for bi, i in enumerate(nonid_mids):
    fl = np.where(mind_grid[:, bi] < BRACKET_DEV)[0]
    if fl.size == 0:
        continue
    runs = []
    start = prev = fl[0]
    for j2 in fl[1:]:
        if j2 == prev + 1:
            prev = j2
            continue
        runs.append((start, prev))
        start = prev = j2
    runs.append((start, prev))
    for (s, e) in runs:
        a0 = max(0, s - 1)
        a1 = min(len(gs_grid) - 1, e + 1)
        col = mind_grid[a0:a1 + 1, bi]
        mins = [t for t in range(1, len(col) - 1)
                if col[t] <= col[t - 1] and col[t] <= col[t + 1]
                and col[t] < BRACKET_DEV]
        if not mins:
            mins = [int(np.argmin(col))]
        bounds = ([0] + [int(a0 + np.argmax(col[m1 + 1:m2 + 1]) + m1 + 1)
                         - a0 for m1, m2 in zip(mins, mins[1:])]
                  + [len(col) - 1])
        for t, mt in zip(mins, range(len(mins))):
            left = gs_grid[a0 + bounds[mt]]
            right = gs_grid[a0 + bounds[mt + 1]]
            inb = np.where((CEN_GS >= left) & (CEN_GS <= right))[0]
            closed_lab = None
            for ci in inb:
                if CEN_CLOSE[ci, i]:
                    closed_lab = CEN_LABELS[ci]
                    break
            if closed_lab is not None:
                absorbed_n += 1
                CENSUS_WIT.setdefault(closed_lab, []).append(int(i))
                continue
            brackets.append((int(i), left, right))
n_br = len(brackets)
log("brackets: %d refined + %d absorbed as census closures"
    % (n_br, absorbed_n))

# ---- refinements x512 x2 (booked fallback: single round if slow) + polish
mem_arr = np.array([b[0] for b in brackets], dtype=np.int64)
ga_arr = np.array([b[1] for b in brackets])
gb_arr = np.array([b[2] for b in brackets])


def refine_round(mem, ga, gb, nsub, kcap=None):
    m = len(mem)
    dev = np.empty(m, dtype=np.float64)
    gbest = np.empty(m, dtype=np.float64)
    CH = 2048
    sub = np.arange(nsub + 1) / nsub
    for a in range(0, m, CH):
        bb = slice(a, min(a + CH, m))
        mm = np.repeat(mem[bb], nsub + 1)
        gg = (np.repeat(ga[bb], nsub + 1)
              + np.tile(sub, bb.stop - bb.start)
              * np.repeat(gb[bb] - ga[bb], nsub + 1))
        d = mind_batch_ord(mm, gg, kcap=kcap)
        dd = d.reshape(-1, nsub + 1)
        am = dd.argmin(1)
        dev[bb] = dd[np.arange(dd.shape[0]), am]
        gbest[bb] = gg.reshape(-1, nsub + 1)[np.arange(dd.shape[0]), am]
    return dev, gbest


tB2 = time.time()
# ADDENDA V439 ter cascade: x65 gate c1, x65 local gate c2, x129 local,
# golden polish on survivors only. Gates booked 3e-3/3e-4 with the
# adaptive slope margin consigned; UNREFINED-PENDING on the booked
# 3.6 h wall cut.
slope_max_grid = (float(np.abs(np.diff(mind_grid, axis=0)).max() / gap)
                  if mind_grid.size else 0.0)
w_max = float(np.max(gb_arr - ga_arr)) if n_br else 0.0
CAS_C1 = 3e-3
CAS_C2 = 3e-4
need = 3.0 * slope_max_grid * (w_max / 65.0) / 2.0
if need > CAS_C1:
    CAS_C1 = min(3e-2, float(np.ceil(need / 1e-3) * 1e-3))
    CAS_C2 = CAS_C1 / 65.0
log("cascade gates (ADDENDA ter): c1 %g c2 %g (grid slope max %.1f, "
    "sub-half-step %.2e, margin need %.2e)"
    % (CAS_C1, CAS_C2, slope_max_grid, w_max / 130.0, need))
WALL_CUT = 3.6 * 3600.0
PHI = (math.sqrt(5.0) + 1.0) / 2.0
PHI55 = PHI ** 55


def refine_round(mem, ga, gb, nsub, kcap=None):
    m = len(mem)
    dev = np.empty(m, dtype=np.float64)
    gbest = np.empty(m, dtype=np.float64)
    CH = 2048
    sub = np.arange(nsub + 1) / nsub
    for a in range(0, m, CH):
        bb = slice(a, min(a + CH, m))
        mm = np.repeat(mem[bb], nsub + 1)
        gg = (np.repeat(ga[bb], nsub + 1)
              + np.tile(sub, bb.stop - bb.start)
              * np.repeat(gb[bb] - ga[bb], nsub + 1))
        d = mind_batch_ord(mm, gg, kcap=kcap)
        dd = d.reshape(-1, nsub + 1)
        am = dd.argmin(1)
        dev[bb] = dd[np.arange(dd.shape[0]), am]
        gbest[bb] = gg.reshape(-1, nsub + 1)[np.arange(dd.shape[0]), am]
    return dev, gbest


dev1, g1 = refine_round(mem_arr, ga_arr, gb_arr, 65, kcap=CAS_C1)
w1 = (gb_arr - ga_arr) / 65.0
keep1 = dev1 <= CAS_C1
cand_mem, cand_g, cand_h = mem_arr[keep1], g1[keep1], w1[keep1]
log("cascade x65: %d brackets survive dev <= %g (%d dropped, %.1fs)"
    % (len(cand_mem), CAS_C1, n_br - len(cand_mem), time.time() - tB2))
unrefined_pending = 0
cut = False
# ADDENDA quater bis: density trigger - > 300k stage-1 survivors means
# the class is rich in true roots; stages 2-3 filter nothing (measured
# ~90 % survival) and their cost would break the booked wall. Guard
# re-checked at run: final width 2*(gap*3/65)/phi^55 = 7,7e-16 must be
# << 1e-12 / slope_max.
POLISH_ITERS = 30
DENSITY_SKIP = (len(cand_mem) > 300000 and not SMOKE) or \
    (SMOKE and os.environ.get("V442_DEV_DENSITY") == "1")
if DENSITY_SKIP:
    guard_w = 2.0 * (gap * 3.0 / 65.0) / PHI55
    guard_need = 1.0 / max(slope_max_grid, 1.0)
    log("cascade DENSITY branch (quater bis): %d survivors > 300k - "
        "etages 2-3 SAUTES, golden x55 (final width %.2e vs needed "
        "%.2e from slope max %.1f)"
        % (len(cand_mem), guard_w, guard_need, slope_max_grid))
    assert guard_w < 1e-12 * guard_need / 10.0, (guard_w, guard_need)
    cand_h = cand_h  # brackets around g1 with half-width w/65
    POLISH_ITERS = 55
if not cut and not DENSITY_SKIP \
        and (time.time() - T0_CLOCK) > WALL_CUT:
    cut = True
    unrefined_pending = len(cand_mem)
    log("WALL CUT 3.6 h (booked): %d survivor brackets consigned "
        "UNREFINED-PENDING - coverage incomplete, declared"
        % unrefined_pending)
if not cut and not DENSITY_SKIP:
    dev2, g2 = refine_round(cand_mem, cand_g - cand_h,
                            cand_g + cand_h, 65, kcap=CAS_C2)
    cand_h = cand_h / 65.0
    keep2 = dev2 <= CAS_C2
    cand_mem, cand_g, cand_h = (cand_mem[keep2], g2[keep2],
                                cand_h[keep2])
    log("cascade x65^2: %d brackets survive dev <= %g (%d dropped, "
        "%.1fs)" % (len(cand_mem), CAS_C2, len(dev2) - len(cand_mem),
                    time.time() - tB2))
    if (time.time() - T0_CLOCK) > WALL_CUT and not SMOKE:
        cut = True
        unrefined_pending = len(cand_mem)
        log("WALL CUT 3.6 h (booked): %d stage-2 survivors consigned "
            "UNREFINED-PENDING - coverage incomplete, declared"
            % unrefined_pending)
if not cut and not DENSITY_SKIP:
    dev3, g3 = refine_round(cand_mem, cand_g - cand_h,
                            cand_g + cand_h, 129)
    cand_g, cand_h = g3, cand_h / 129.0
    log("cascade x65x65x129 done: %d survivors (%.1fs)"
        % (len(cand_mem), time.time() - tB2))
if cut:
    # pending survivors are recorded with their stage-1 dev and left
    cand_mem = np.array([], dtype=np.int64)
    cand_g = np.array([], dtype=np.float64)
    cand_h = np.array([], dtype=np.float64)
mem_arr = cand_mem
ga3 = cand_g - cand_h
gb3 = cand_g + cand_h
tB3 = time.time()
lo, hi = ga3.copy(), gb3.copy()
for _ in range(POLISH_ITERS):
    c1 = hi - (hi - lo) / PHI
    c2 = lo + (hi - lo) / PHI
    fc1 = mind_batch_ord(mem_arr, c1)
    fc2 = mind_batch_ord(mem_arr, c2)
    mv = fc1 < fc2
    lo = np.where(mv, lo, c1)
    hi = np.where(mv, c2, hi)
gw_pol = 0.5 * (lo + hi)
dev_pol = mind_batch_ord(mem_arr, gw_pol)
log("golden polish done in %.1fs over %d cascade survivors (width "
    "now %.2e)" % (time.time() - tB3, len(mem_arr),
                   float(np.max(hi - lo)) if len(mem_arr) else 0.0))

# ---- witness candidates ----
cand = np.where(dev_pol <= G_WIT)[0]
WIT_B = []
seen = set()
for ci in cand:
    i = int(mem_arr[ci])
    key = (i, round(float(gw_pol[ci]) * 1e9))
    if key in seen:
        continue
    seen.add(key)
    oi, r = int(MID_ORDER[i]), int(MID_RAY[i])
    WIT_B.append({"member": i, "order": list(ORD[oi]),
                  "c": list(MC[r]), "g_w": float(gw_pol[ci]),
                  "dev_f64": float(dev_pol[ci]),
                  "bracket_gap_f64": float(gb_arr[ci] - ga_arr[ci])})
log("witness candidates (polished dev <= 1e-12): %d" % len(WIT_B))

mp_pending = []
if len(WIT_B) > MP_CAP and not SMOKE:
    WIT_B.sort(key=lambda w: w["dev_f64"])
    mp_pending = WIT_B[MP_CAP:]
    for w in mp_pending:
        w["mp_status"] = "UNVERIFIED-MP-PENDING (booked budget cap)"
    WIT_B = WIT_B[:MP_CAP]
    log("mp CAP: %d witnesses UNVERIFIED-MP-PENDING by ascending dev "
        "(booked contingency)" % len(mp_pending))


def ordered_factors(mid, gw):
    oi = int(MID_ORDER[mid])
    r = int(MID_RAY[mid])
    c = MC[r]
    Ss = []
    for j in ORD[oi]:
        Ss.append((j, c[j]))
    return Ss


def mp_verify_all(wits):
    """dps40 re-verification of the SAME float64 stage matrices via the
    exact kron path, ordered product (V438 recopy + ordering layer).
    quater: early abandon at devm <= 1e-13 (the G1 gate is an EXISTENCE
    of k - stopping cannot miss a witness, it only ceases to descend
    the consigned value) and the booked 1,5 h phase fallback: witnesses
    past the wall join mp_wall_pending (UNVERIFIED-MP-PENDING)."""
    pairs = [(w["member"], w["g_w"]) for w in wits]
    res = {}
    wall_stop = []
    tstart = time.time()
    with mp.workdps(40):
        U6m = [[mp.mpc(float(U6[a][b].real), float(U6[a][b].imag))
                for b in range(16)] for a in range(16)]
        U6Pm = []
        Uacc = [[mp.mpc(1 if a == b else 0, 0) for b in range(16)]
                for a in range(16)]
        for k in range(KMAX + 1):
            if k:
                Uacc = [[sum(Uacc[a][t] * U6m[t][b] for t in range(16))
                         for b in range(16)] for a in range(16)]
            U6Pm.append([[Uacc[a][b] for b in range(16)]
                         for a in range(16)])
        I8m = [[mp.mpc(1 if a == b else 0, 0) for b in range(8)]
               for a in range(8)]
        for pi, (i, gw) in enumerate(pairs):
            if pi % 200 == 0 and time.time() - tstart > 5400.0:
                wall_stop.extend(pairs[pi:])
                break
            Pc = [[mp.mpc(0, 0) for _ in range(8)] for _ in range(8)]
            for a in range(8):
                Pc[a][a] = mp.mpc(1)
            for j, cj in ordered_factors(i, gw):
                Sx = (np.eye(8, dtype=complex)
                      + (math.cos(cj * gw) - 1.0) * E1L[j]
                      + math.sin(cj * gw) * E2L[j])
                S = [[mp.mpc(float(Sx[a][b].real), float(Sx[a][b].imag))
                      for b in range(8)] for a in range(8)]
                Pc = [[sum(Pc[a][t] * S[t][b] for t in range(8))
                       for b in range(8)] for a in range(8)]
            Pk = [[mp.mpc(x) for x in row] for row in I8m]
            devm = mp.mpf("1e9")
            for k in range(1, KMAX + 1):
                Pk = [[sum(Pk[a][t] * Pc[t][b] for t in range(8))
                       for b in range(8)] for a in range(8)]
                Uk = U6Pm[k]
                for a in range(8):
                    for cq in range(8):
                        za = Pk[a][cq]
                        for bt in range(16):
                            Ub = Uk[bt]
                            for dt in range(16):
                                z = za * Ub[dt]
                                if a == cq and bt == dt:
                                    devm = min(devm, abs(z - 1),
                                               abs(z + 1))
                                else:
                                    devm = min(devm, abs(z))
                        if devm <= mp.mpf("1e-13"):
                            break
                    if devm <= mp.mpf("1e-13"):
                        break
                if devm <= mp.mpf("1e-13"):
                    break
            res[(i, gw)] = (mp.nstr(devm, 25),
                            bool(devm <= mp.mpf("1e-12") + G1_MARGIN))
    return res, wall_stop


tB4 = time.time()
mpres, mp_wall = mp_verify_all(WIT_B)
if mp_wall:
    bykey = {(w["member"], w["g_w"]): w for w in WIT_B}
    mp_pending = mp_pending + [bykey[k] for k in mp_wall]
    for w in [bykey[k] for k in mp_wall]:
        w["mp_status"] = "UNVERIFIED-MP-PENDING (booked 1,5 h phase " \
                         "fallback, ADDENDA quater)"
    WIT_B = [w for w in WIT_B if (w["member"], w["g_w"]) in mpres]
    log("mp PHASE WALL 1,5 h (booked): %d more witnesses UNVERIFIED-"
        "MP-PENDING (quater)" % len(mp_wall))
log("mp dps40 verification of %d witnesses done in %.1fs"
    % (len(WIT_B), time.time() - tB4))

# ---- booked identity spot-sample mp (protocol amendment) ----
tB5 = time.time()
rngI = np.random.default_rng(4423)
n_spot = min(len(id_idx), 100 + int(0.01 * n_id)) if n_id else 0
spot_ids = rngI.choice(id_idx, size=n_spot, replace=False) \
    if n_spot else np.array([], dtype=np.int64)
spot_clocks = rngI.uniform(G_LO, G_HI, 3)
spot_pass = 0
spot_rows = []
for mid in spot_ids:
    dv = mind_batch_ord(np.repeat(np.array([int(mid)]),
                                  len(spot_clocks)), spot_clocks)
    ok = float(dv.max()) <= 1e-12
    spot_pass += int(ok)
    if len(spot_rows) < 10:
        spot_rows.append({"member": int(mid),
                          "order": list(ORD[int(MID_ORDER[mid])]),
                          "max_dev_3_fresh_clocks": float(dv.max())})
data["identity_spot_mp"] = {
    "note": "the booked amendment: identity members are NOT root-scanned; "
            "a seeded spot sample is verified at 3 FRESH random clocks "
            "(dev <= 1e-12, the same G1 semantics) - full mp chains on "
            "identity members were the 42,5 ks of V438 and the closed "
            "V356 class cannot produce a new witness by definition",
    "n_sampled": int(n_spot), "n_pass": int(spot_pass),
    "rows_sample": spot_rows}
okIspot = (n_spot == 0 or spot_pass == n_spot)
log("identity spot-sample: %d/%d pass at 3 fresh clocks (%.1fs)"
    % (spot_pass, n_spot, time.time() - tB5))

# ---- labelling (V438 verbatim rules; quater: pi*p/q q<=512 test by
# bisect on the sorted clock list - same 1e-9 test, same verdict) ----
PIQ = sorted((math.pi * p / q, p, q)
             for q in range(2, 513) for p in range(1, 513)
             if math.gcd(p, q) == 1
             and G_LO - 1e-9 <= math.pi * p / q <= G_HI + 1e-9)
PIQV = [t[0] for t in PIQ]
import bisect  # noqa: E402
u3 = np.random.default_rng(4424).uniform(G_LO, G_HI, 3)
for w in WIT_B:
    gw = w["g_w"]
    lab = None
    for k, v in CENSUS_R.items():
        if abs(gw - v) <= 1e-9:
            lab = ("PERIODIC", "census rational %s" % k)
            break
    if lab is None:
        for k, v in CENSUS_P.items():
            if abs(gw - v) <= 1e-9:
                lab = ("PERIODIC", "census pi-grid %s" % k)
                break
    if lab is None:
        ix = bisect.bisect_left(PIQV, gw - 1e-9)
        for j in range(ix, min(ix + 4, len(PIQ))):
            v, p, q = PIQ[j]
            if v - gw > 1e-9:
                break
            if abs(gw - v) <= 1e-9:
                lab = ("PERIODIC",
                       "pi*%d/%d: denominator %d > 16, NOT in the "
                       "V333 79-clock census - UNNAMED clock" % (p, q, q))
                break
    if lab is None:
        dv3 = mind_batch_ord(
            np.repeat(np.array([w["member"]], dtype=np.int64),
                      len(u3)), u3)
        if float(dv3.max()) <= 1e-12:
            lab = ("IDENTITY", "closure at 3 random other clocks too")
    if lab is None:
        lab = ("TRANSCENDANTALE",
               "g_w is neither a census value nor pi*p/q with q<=512: "
               "a non-periodic closure root - candidate new algebra")
    w["class"], w["class_why"] = lab
    mpr = mpres.get((w["member"], w["g_w"]))
    w["dev_mp_dps40"] = mpr[0]
    w["g1_mp_ok"] = mpr[1]

# ---- calibration inside the scan: identity ordering, c=(1,..,1) ----
# (pi4_in_census was taken from the census pass at the clock itself -
# the identity member is excluded from the root-scan by the booked sieve)
fifth_dev = float(mind_batch_ord(np.array([ident_mid]),
                                 np.array([0.2]))[0])
fifth_ok = abs(fifth_dev - leaf_fifth) <= 1e-12
data["calibration_in_scan"] = {
    "pi/4 witness for identity member (identity ordering)": pi4_in_census,
    "pi4_source": pi4_src,
    "fifth_direct_min_dev": fifth_dev, "fifth_leaf_V333": leaf_fifth,
    "fifth_zone_agrees": fifth_ok}

# ---- slope for the booked chance formula (NON-ID grid) ----
dgrid = np.abs(np.diff(mind_grid, axis=0)).ravel() / gap
slope_med = float(np.median(dgrid[dgrid > 0])) if dgrid.size else 0.0
E_false = (len(nonid_mids) * (G_HI - G_LO) * 1e-12
           / (KMAX ** 2 * slope_med)) if slope_med > 0 else float("inf")
data["chance"] = {
    "formula": "E_false = n_NONID x (window width) x 1e-12 / "
               "(K^2 x slope_med); slope_med = median |d(mind)/dg| over "
               "the NON-ID grid (attendu_uniforme pattern V436/V437/V438)",
    "n_nonid_members": len(nonid_mids), "window": G_HI - G_LO, "K": KMAX,
    "slope_med": slope_med, "E_false": E_false, "gate_booked": "<= 1e-1",
    "note_identity_excluded": "identity members have dev = 0 everywhere "
                              "and are EXCLUDED from the chance count by "
                              "the booked sieve construction"}

n_transB = sum(1 for w in WIT_B if w["class"] == "TRANSCENDANTALE")
n_perB = sum(1 for w in WIT_B if w["class"] == "PERIODIC")
n_unnamedB = sum(1 for w in WIT_B if w["class"] == "PERIODIC"
                 and "UNNAMED" in w["class_why"])
n_idB = sum(1 for w in WIT_B if w["class"] == "IDENTITY")
okBscan = (okstage and eq_ok and abs(gap - 1.5 / 512) <= 1e-15
           and KMAX == int(V333.K_MAX) and pi4_in_census and fifth_ok)
data["scan"] = {
    "n_grid_nodes": len(gs_grid), "gap": gap, "kmax": KMAX,
    "cascade (ADDENDA ter)": {
        "stages": "x65 (gate %g) -> x65 (gate %g) -> x129 -> golden"
                  % (CAS_C1, CAS_C2),
        "grid_slope_max": slope_max_grid, "gate_c1": CAS_C1,
        "gate_c2": CAS_C2,
        "dropped_stage1": int(np.sum(~keep1)),
        "n_stage1_survivors": int(len(dev1)),
        "unrefined_pending": int(unrefined_pending),
        "density_branch_quater_bis": bool(DENSITY_SKIP),
        "polish_iters": int(POLISH_ITERS),
        "wall_cut": bool(cut)},
    "n_brackets_refined": n_br,
    "n_brackets_absorbed_census": absorbed_n,
    "census_closures_per_clock":
        {lab: len(v) for lab, v in sorted(CENSUS_WIT.items())},
    "n_witness": len(WIT_B), "n_mp_pending": len(mp_pending),
    "class_counts": {"PERIODIC": n_perB, "IDENTITY": n_idB,
                     "TRANSCENDANTALE": n_transB,
                     "PERIODIC_UNNAMED": n_unnamedB},
    "witnesses_head": WIT_B[:400],
    "witnesses_transcendantale":
        ([w for w in WIT_B if w["class"] == "TRANSCENDANTALE"][:400]),
    "witnesses_periodic_unnamed":
        ([w for w in WIT_B if w["class"] == "PERIODIC"
          and "UNNAMED" in w["class_why"]][:400]),
    "witness_clocks_unnamed_distinct": sorted(
        {round(w["g_w"], 11) for w in WIT_B
         if w["class"] == "PERIODIC" and "UNNAMED" in w["class_why"]}),
    "json_cap_note": "witness lists capped at 400 rows per class "
                     "(density measured at smoke made full dumps "
                     "unreadable); counts and the distinct unnamed-"
                     "clock list are complete"}
chk("B-scan: coverage gap %s == 1.5/512 exactly, kmax = V333.K_MAX = %d, "
    "stage replica <= 1e-15, dial identity == V333.build <= 1e-13 "
    "(max %.1e), census re-find pi*1/4 for the identity member (ADDENDA "
    "quinq bis: %s), fifth at "
    "0.2 reproduces the V333 leaf (%.10f vs %.10f)"
    % ("%.10f" % gap, KMAX, max(eq_rows.values()), pi4_src,
       fifth_dev, leaf_fifth),
    okBscan)

okBmp = (len(mpres) == len(WIT_B)
         and okIspot
         and all(w["dev_mp_dps40"] is not None for w in WIT_B))
nG1 = sum(1 for w in WIT_B if w["g1_mp_ok"])
data["B_mp_summary"] = {"n_witness": len(WIT_B),
                        "n_mp_verified": len(mpres),
                        "n_G1_pass (dev_mp <= 1e-12 + 1e-13)": nG1,
                        "n_degrade": len(mpres) - nG1,
                        "n_pending": len(mp_pending),
                        "identity_spot": {"n_sampled": int(n_spot),
                                          "n_pass": int(spot_pass)}}
chk("B-mp: every non-identity witness re-verified in mp dps40 via the "
    "exact ordered-kron chain (%d/%d verified; %d pass G1 <= 1e-12+1e-13; "
    "%d pending by booked cap; %d identity spot members pass at 3 fresh "
    "clocks)" % (len(mpres), len(WIT_B), nG1, len(mp_pending), spot_pass),
    okBmp)

# ================================================================
# JAMBE C - judgement (V438 machinery recopied; G2 UPGRADED: every
# PERIODIC_UNNAMED and TRANSCENDANTALE G1-passing witness)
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


_N, blocks, dens, _D, cart, planes209, _TL = V209.skeleton()

r10_0, cross0, _ = mp_ladder_shift("0.2", 10, 50, planes209, blocks,
                                   dens, cart)
def10_bare = float(abs(r10_0[10]["F"]) / LOOP)
leaf_bare = float(V411_J["deficit_rung10_bare_mp"])
ok_bare_replay = abs(def10_bare - leaf_bare) <= 1e-12

with mp.workdps(40):
    ratio_doors = (TARGETS["target_insertion_0.96388"] / TARGETS["mu_req"])
    rdev = abs(ratio_doors - mp.mpf(repr(DEF_CERT)))
ok_doors = rdev <= mp.mpf("1e-14")

# G0 leg (ordered witness representation): float64 + mp kron chain at
# 3 random clocks for 3 seeded ordered members (V438 recopy, ordering)
okG0B = True
G0B_rows = []
rngG0B = np.random.default_rng(4425)
g3 = rngG0B.uniform(G_LO, G_HI, 3)
seed_mids = [0, N_RAY // 2, NMEM - 1]
with mp.workdps(40):
    U6m = [[mp.mpc(float(U6[a][b].real), float(U6[a][b].imag))
            for b in range(16)] for a in range(16)]
    for im in seed_mids:
        worst_f64 = 0.0
        worst_mp = mp.mpf(0)
        for gw in g3:
            P = np.eye(8, dtype=complex)
            for j, cj in ordered_factors(im, gw):
                S = (np.eye(8, dtype=complex)
                     + (math.cos(cj * gw) - 1.0) * E1L[j]
                     + math.sin(cj * gw) * E2L[j])
                P = S @ P
            M = np.kron(P, U6)
            worst_f64 = max(worst_f64, float(
                np.abs(M @ M.conj().T - np.eye(128)).max()))
            Pm = [[mp.mpc(float(P[a][b].real), float(P[a][b].imag))
                   for b in range(8)] for a in range(8)]
            A = [[sum(Pm[a][t] * mp.conj(Pm[cq][t]) for t in range(8))
                  for cq in range(8)] for a in range(8)]
            Bm = [[sum(U6m[a][t] * mp.conj(U6m[cq][t]) for t in range(16))
                   for cq in range(16)] for a in range(16)]
            dev = mp.mpf(0)
            for a in range(8):
                for cq in range(8):
                    for bt in range(16):
                        for dt in range(16):
                            z = A[a][cq] * Bm[bt][dt]
                            dd = abs(z - (mp.mpc(1) if (a == cq and
                                                        bt == dt)
                                          else mp.mpc(0)))
                            dev = max(dev, dd)
            worst_mp = max(worst_mp, dev)
        okG0B &= (worst_f64 <= 1e-10 and worst_mp <= mp.mpf("1e-13"))
        G0B_rows.append({"member": im,
                         "order": list(ORD[int(MID_ORDER[im])]),
                         "float64_worst": worst_f64,
                         "mp_dps40_worst": mp.nstr(worst_mp, 6)})
data["G0_scan"] = {"rows": G0B_rows,
                   "U16C_float64_ceiling_consigned": WORST_UNIT,
                   "note": "ordered products of unitary factors are "
                           "unitary exactly; the inherent ceiling is the "
                           "float64 internal layer U16C (V333 leaf "
                           "worst_unitarity_dev = %.3e)" % WORST_UNIT}

# G2 at EVERY PERIODIC_UNNAMED or TRANSCENDANTALE G1-passing witness,
# RE-DUCED BY DISTINCT CLOCK (ADDENDA quater: the bare rung-10 read is
# a function of the clock alone - generalizes the ADDENDA bis dedup
# already booked for the imported clocks; budget 1,2 h then
# G2-PENDING consigned)
G2_ROWS = []
g2_wits = [w for w in WIT_B if w["g1_mp_ok"]
           and (w["class"] == "TRANSCENDANTALE"
                or (w["class"] == "PERIODIC" and "UNNAMED"
                    in w["class_why"]))]
byclock = {}
for w in g2_wits:
    key = round(float(w["g_w"]), 11)
    if key not in byclock or w["dev_f64"] < byclock[key]["dev_f64"]:
        byclock[key] = w
tG2 = time.time()
G2_BUDGET = 300.0 if SMOKE else 4320.0   # smoke variant: exercise the
# G2-PENDING bookkeeping cheaply; official budget 1,2 h as booked
clock_rows = {}
g2_pending_clocks = 0
_g2_keys = sorted(byclock, key=lambda k: byclock[k]["dev_f64"])
for _ki, key in enumerate(_g2_keys):
    if time.time() - tG2 > G2_BUDGET:
        g2_pending_clocks = len(_g2_keys) - _ki
        break
    w = byclock[key]
    ang = repr(w["g_w"])
    r10, _, _ = mp_ladder_shift(ang, 10, 50, planes209, blocks, dens,
                                cart)
    def10 = float(abs(r10[10]["F"]) / LOOP)
    out208, cross, _ = mp_ladder_shift(ang, 208, 50, planes209, blocks,
                                       dens, cart)
    dfull = (float(abs(out208[cross]["F"]) / LOOP)
             if cross is not None else None)
    g2a = dfull is not None and abs(dfull - REQ_DEF) <= 1e-9
    read10 = 3.0 * def10 ** 10
    g2b = abs(read10 - COEF) / COEF <= 1e-4
    row = {"g_key": key, "g_w": w["g_w"], "class": w["class"],
           "deficit_full": dfull,
           "deficit_vs_REQ": (abs(dfull - REQ_DEF) if dfull
                              else None),
           "read10": read10,
           "read10_vs_COEF_rel": abs(read10 - COEF) / COEF,
           "G2a_ok": g2a, "G2b_ok": g2b}
    clock_rows[key] = row
    G2_ROWS.append(row)
for w in g2_wits:
    key = round(float(w["g_w"]), 11)
    r = clock_rows.get(key)
    if r is not None:
        w["G2a_deficit"] = r["deficit_full"]
        w["G2b_read10"] = r["read10"]
        w["G2a_ok"], w["G2b_ok"] = r["G2a_ok"], r["G2b_ok"]
    else:
        w["G2_status"] = "G2-PENDING (1,2 h booked budget, quater)"
if g2_pending_clocks:
    log("G2 BUDGET 1,2 h: %d distinct witness clocks G2-PENDING "
        "(quater)" % g2_pending_clocks)
else:
    log("G2 dedup: %d G1-passing UNNAMED/TRANS witnesses -> %d "
        "distinct-clock readings (%.1fs)"
        % (len(g2_wits), len(G2_ROWS), time.time() - tG2))
# ADDENDA V439 bis: G2 at the TWO non-census clocks certified by V438
# (numbers read from the V438 artifact only; the bare rung-10 read is a
# function of the clock alone - the 16 mirror witnesses reduce to two
# readings; an imported-clock hit triggers the same G2-HIT branch)
v438_J = jload("V438_new_algebra_closure_root_program")["data"]
imp_wits = v438_J["legB_scan"]["witnesses_periodic_unnamed"]
seen_g = {}
for w0 in imp_wits:
    seen_g.setdefault(round(float(w0["g_w"]), 12), w0)
IMP_ROWS = []
for _key in sorted(seen_g):
    w0 = seen_g[_key]
    ang = repr(float(w0["g_w"]))
    r10i, _, _ = mp_ladder_shift(ang, 10, 50, planes209, blocks, dens,
                                 cart)
    def10i = float(abs(r10i[10]["F"]) / LOOP)
    out208i, crossi, _ = mp_ladder_shift(ang, 208, 50, planes209, blocks,
                                         dens, cart)
    dfulli = (float(abs(out208i[crossi]["F"]) / LOOP)
              if crossi is not None else None)
    g2ai = dfulli is not None and abs(dfulli - REQ_DEF) <= 1e-9
    read10i = 3.0 * def10i ** 10
    g2bi = abs(read10i - COEF) / COEF <= 1e-4
    IMP_ROWS.append({"g_w": float(w0["g_w"]),
                     "clock": w0["class_why"],
                     "dev_mp_dps40_V438": w0["dev_mp_dps40"],
                     "n_witnesses_V438": sum(
                         1 for x in imp_wits
                         if round(float(x["g_w"]), 12) == _key),
                     "source": "V438 artifact (ADDENDA V439 bis)",
                     "deficit_full": dfulli,
                     "deficit_vs_REQ": (abs(dfulli - REQ_DEF) if dfulli
                                        else None),
                     "read10": read10i,
                     "read10_vs_COEF_rel": abs(read10i - COEF) / COEF,
                     "G2a_ok": g2ai, "G2b_ok": g2bi})
data["G2_witnesses"] = {
    "scope_booked": "EVERY PERIODIC_UNNAMED and TRANSCENDANTALE "
                    "G1-passing witness (upgrade vs V438)",
    "bare_replay_anchor": {"def10_bare_mp_at_0.2": def10_bare,
                           "V411_leaf": leaf_bare,
                           "abs_diff": abs(def10_bare - leaf_bare),
                           "gate": 1e-12},
    "doors_arithmetique": {
        "ratio_target_over_mu": mp.nstr(ratio_doors, 25),
        "deficit_V392_leaf": DEF_CERT, "dev": mp.nstr(rdev, 3),
        "gate": "1e-14 (V437/V438 precedent, expected ~3e-18)"},
    "rows": G2_ROWS,
    "imported_V438_clocks": IMP_ROWS,
    "G3_G4_note": "NOT-EVALUABLE: the ordered class carries no word "
                  "algebra for the ladder/band/cone (honest recording, "
                  "V394 shape_of_any_solution (b) and V438 precedent)"}
okC = (ok_bare_replay and ok_doors and okG0B
       and all(("G2a_ok" in w or "G2_status" in w) for w in g2_wits)
       and all("G2a_ok" in w for w in IMP_ROWS))
chk("C-G2: bare rung-10 machinery re-anchored on the V411 leaf (%s vs "
    "%s <= 1e-12); doors arithmetique VERIFIEE target_insertion/mu_req "
    "== V392 deficit at %s <= 1e-14; G0 scan float64 <= 1e-10 + mp chain "
    "<= 1e-13 (U16C ceiling consigned); G2 re-evaluated per DISTINCT "
    "witness clock at every PERIODIC_UNNAMED/TRANSCENDANTALE witness "
    "(%d readings, %d clocks G2-PENDING by 1,2 h booked budget, quater) "
    "+ the %d V438-certified non-census clocks imported from the "
    "artifact (ADDENDA V439 bis)"
    % (mp.nstr(mp.mpf(repr(def10_bare)), 12),
       mp.nstr(mp.mpf(repr(leaf_bare)), 12), mp.nstr(rdev, 3),
       len(G2_ROWS), g2_pending_clocks, len(IMP_ROWS)), okC)

# ---- datum audit (T0-constants) on the class/multiplier pools, V438
# semantics: numeric equality against the booked decimals; the scan/
# judgement parameters (window, gap, bracket gate 0.2, gates) are
# booked scan parameters - consigned in the note, not audit targets ----
def pool_hits(vals, dec):
    hits = []
    for v in vals:
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        if fv == float(dec):
            hits.append(repr(v))
    return hits


CLASS_POOL = {
    "stage_multipliers": list(MULTS),
    "k_bound": KMAX,
    "n_orders": N_ORD,
    "n_ray": N_RAY,
    "order_representatives_entrywise": sorted({int(x) for r in REPS
                                               for x in r}),
}
flat_C = [v for vals in CLASS_POOL.values() for v in (
    vals if isinstance(vals, list) else [vals])]
audit_rows = {}
audit_ok = True
for dec in BOOKED_DECIMALS:
    h = pool_hits(flat_C, dec)
    audit_rows[dec] = h
    audit_ok &= (not h)
data["datum_audit"] = {
    "booked_decimals": BOOKED_DECIMALS,
    "class_pool": CLASS_POOL,
    "audit": audit_rows,
    "window_centre": (G_LO + G_HI) / 2.0,
    "note": "audit per the booking and the V438 precedent semantics: the "
            "six booked decimals appear in NO class pool or constant "
            "(multipliers, k bound, order set: integers only); the booked "
            "scan parameters (window [0.05,1.55] centre 0.8 - NOT centred "
            "on the datum fifth 0.2 -; grid gap 1.5/512; bracket gate 0.2; "
            "G1 gate 1e-12 = V333 CLOSE_EPS) are scan/judgement "
            "parameters of the booking, consigned here"}
chk("T0-constants: datum audit - the six booked decimals hit no class "
    "pool (multipliers %s, order set, k bound) under the V438 numeric-"
    "equality semantics; scan parameters consigned" % str(list(MULTS)),
    audit_ok)

# ---- chance ----
okchance = E_false <= 1e-1
chk("chance: E_false = %d x %.2f x 1e-12 / (%d^2 x slope_med %.3f) = "
    "%.2e <= 1e-1 booked (NON-ID members only - identity excluded by the "
    "booked sieve)" % (len(nonid_mids), G_HI - G_LO, KMAX, slope_med,
                       E_false), okchance)

# ---------------- verdict ----------------
G2hits = [r for r in (G2_ROWS + IMP_ROWS)
          if r["G2a_ok"] or r["G2b_ok"]]
data["missing_input_note"] = (
    "this dossier does NOT claim to invent the presentation (the V394 "
    "missing_input stands; the V440 battery awaits the author's JSON): "
    "it maps the closures of the ordered class and judges G0-G2")
data["shape_note_booked_window"] = (
    "window [%.2f, %.2f] is the booked V442 window, juxtaposed to the "
    "V439 window [0.05, 1.55] - zero overlap, open bounds consigned "
    "(V439 conged candidates beyond 1.55 as unscanned; this dossier "
    "scans them); NOT centred on the datum fifth (centre %.2f)"
    % (G_LO, G_HI, (G_LO + G_HI) / 2))
guards_ok = all(c["ok"] for c in checks)
if G2hits:
    status = "G2-HIT-ORDERED"
    okV = True
elif n_transB:
    status = "TRANSCENDANTALE-PHYS-CLASS"
    okV = True
elif n_unnamedB:
    status = "PERIODIC-UNNAMED-EXTENDED"
    okV = True
else:
    status = "ZERO-CLOSURE-NONID"
    okV = True
if not guards_ok:
    status = "MACHINERY-BROKEN"
    okV = False
data["verdict_tree"] = {
    "n_identity_members": n_id,
    "n_nonid_members": n_nonid,
    "scan_transcendantale_mp_g1": n_transB,
    "scan_periodic_unnamed": n_unnamedB,
    "scan_G2_hits": len(G2hits),
    "G2_rows_scan": len(G2_ROWS), "G2_rows_imported_V438": len(IMP_ROWS),
    "rule": "any witness at the booked doors (G1+G2) -> G2-HIT-ORDERED "
            "(V441 tribunal booked BEFORE any claim); else any "
            "TRANSCENDANTALE non-identity witness -> TRANSCENDANTALE-"
            "PHYS-CLASS (DONNEE MAJEURE, paper untouched); else any "
            "PERIODIC_UNNAMED witness -> PERIODIC-UNNAMED-EXTENDED "
            "(DONNEE NOUVELLE, no claim toward O8); else ZERO-CLOSURE-"
            "NONID (the ordered class closes only at named clocks); any "
            "failed guard -> MACHINERY-BROKEN"}
if SMOKE:
    log("DEV-SMOKE complete: status would be %s; NOT dumped, NOT "
        "official" % status)
    sys.exit(0 if guards_ok else 1)
chk("VERDICT: %s (paper untouched; the claim stays suspended to the "
    "V441 tribunal)" % status, okV, detail=status)
if USE_GPU:
    cp.get_default_memory_pool().free_all_blocks()
dump(status, okV)
sys.exit(0 if okV else 1)
