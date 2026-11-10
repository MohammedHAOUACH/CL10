#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V409 - the certified ladder on the four CLOSED two-dial pairs
(booked BEFORE implementation in review/pre_registrations_root.md,
"V409_two_dial_closed_pair_ladder").

The +30% correction is exactly a factor mu_req = 0.9737449189568225
(the certified V325 constant, TARGET/folia = 0.9638787569864106 /
0.9898678167368703) inserted AT the certified crossing - without a
dial. V239 measured the closure axiom of the two-dial step
M(q;beta,g) = kron(P(q;beta), U(g)^6): exactly FOUR closed pairs C -
(pi/4,pi/4) order 2 (published), (pi/2,pi/2) order 2, (pi/4,pi/2)
order 4, (pi/2,pi/4) order 4, closure errors 7e-15..1.5e-14. The
crossed pairs were NEVER given the certified ladder: the bond side
P(q;beta) is not the identity there, so the factored chain of V407
(F_n = |P^{2n}|_1/|P^n|_1 x F_n^cert-32, the exact tensor-lift
identity re-anchored here per pair) carries a bond ratio that could
supply the mu factor - and the clock is a GIVEN, measured by the
algebra itself in V239, not a dial. Zero new angles are evaluated:
only the four points of C are run.

Decisions (booked): PAIR-READS-DOOR (a closed pair reads at the
door: flag PAPIER-A-REVISER consigne, contact battery before any
claim, errata protocol opens; no paper edit here) / PAIR-MAP (all
four read outside the door: table recorded - the +30% correction
does not come from the closed pairs of the two-dial step) /
PAIR-BROKEN (T0).
"""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")
CACHE = os.path.join(HERE, "_chaincache")
os.makedirs(CACHE, exist_ok=True)

_BACKEND = "numpy"
try:
    if os.environ.get("CL10_FORCE_NUMPY"):
        raise ImportError("numpy fallback forced")
    import cupy as _cp
    _cp.arange(8).sum()
    _GPU_NAME = _cp.cuda.runtime.getDeviceProperties(0)["name"]
    _BACKEND = "cupy (CUDA_VISIBLE_DEVICES=%s)" % os.environ.get(
        "CUDA_VISIBLE_DEVICES", "unset")
except Exception:
    _cp = None
    _GPU_NAME = None

from cl10 import supercell as SC  # noqa: E402
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)
from cl10 import config as _config  # noqa: E402

LOOP = V206.LOOP
D_L = V206.D_L
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
TARGET_DEF = (COEF / 3.0) ** 0.1
MU_REQ = 0.9737449189568225  # V325 certified constant (read below too)
NS = SC.NSUB
LOG = []
checks = []
data = {"conventions": "q_c = (g,g,g) (V384/V408 convention); window "
        "(1e-9, LOOP]; mp dps50 on certified float64 bond entries (V405); "
        "prescan n <= 600 arbiter, nmax = min(400, max(120, n*+40)); "
        "closure cap 24 tol 1e-8 CONSIGNEE at q_c (the clock datum is the "
        "pair closure at Gamma measured by V239); gate 5e-4 against "
        "(COEF/3)^(1/10) read at runtime",
        "target_deficit": TARGET_DEF, "coef_runtime": COEF, "loop": LOOP,
        "zero_dials": "only the four booked points of V239's set C are run",
        "backend": _BACKEND, "gpu": _GPU_NAME}


def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)
    LOG.append(line)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name + ((" " + detail) if detail else "")))
    if not ok:
        dump("PAIR-BROKEN", False)
        sys.exit(0)


def dump(status, ok):
    out = {"id": "V409_two_dial_closed_pair_ladder", "tier": 1,
           "property": "the certified ladder on the four closed pairs of "
           "the two-dial step (V239's set C): does a closed pair supply "
           "the mu factor at the crossing - the +30% correction without "
           "a dial",
           "status": status, "pass": ok, "data": data, "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v409_two_dial_closed_pair_ladder.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    with open(os.path.join(resdir, "run_log.txt"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")


# ---------------------------------------------------------------------------
# certified ladder machinery (V407 verbatim)
# ---------------------------------------------------------------------------
ALS = []
for Pa in V206.P:
    Ar = Pa.reshape(32, D_L, 32, D_L)
    ALS.append(np.einsum("ajbj->ab", Ar) / D_L)
CSTACK = np.stack(V206.CARTAN)  # (5, 32, 32)


def Lc32(g):
    L = np.zeros((32, 32), dtype=np.complex128)
    for lam_i in range(3):
        L += np.exp(1j * (g / 2) * V206.EV[lam_i]) * ALS[lam_i]
    return L


def csum(Y):
    return float(np.abs(np.einsum("ikj,jk->i", CSTACK, Y)).sum())


def phi_fact(Mb, Y):
    return float(np.abs(Mb).sum()) * csum(Y) / 256.0


def cert_float(g, nmax):
    S = np.asarray(V206.step(g), dtype=np.complex128)
    M32 = Lc32(g) @ S @ S
    Y = np.eye(32, dtype=np.complex128)
    Wm = np.eye(32, dtype=np.complex128)
    out = {}
    for n in range(1, nmax + 1):
        Y = Y @ M32
        Wm = Wm @ S
        out[n] = csum(Y) / csum(Wm)
    return out


def bondrat_float(Bq_, nmax):
    out = {}
    B2 = Bq_ @ Bq_
    Bn = np.eye(NS, dtype=np.complex128)
    B2n = np.eye(NS, dtype=np.complex128)
    for n in range(1, nmax + 1):
        Bn = Bn @ Bq_
        B2n = B2n @ B2
        out[n] = float(np.abs(B2n).sum()) / float(np.abs(Bn).sum())
    return out


def read_win(Fn, nmax, lo=1e-9):
    for n in range(2, nmax + 1):
        v = Fn.get(n)
        if v is not None and lo < abs(v) <= LOOP:
            return n, abs(v) / LOOP
    return None, None


def read_v384(Fn, nmax):
    for n in range(2, nmax + 1):
        v = Fn.get(n)
        if v is not None and 1e-12 < abs(v) < LOOP:
            d = abs(v) / LOOP
            return n, d, 3.0 * d ** 10
    return None, None, None


def closure_k(M, cap=24, tol=1e-8):
    Mk = np.eye(M.shape[0], dtype=np.complex128)
    for k in range(1, cap + 1):
        Mk = Mk @ M
        e = min(float(np.max(np.abs(Mk - np.eye(M.shape[0])))),
                float(np.max(np.abs(Mk + np.eye(M.shape[0])))))
        if e <= tol:
            return k
    return None


def Bpair(beta, g):
    return SC.bond_product((g, g, g), bond_g10=beta)


# ---------------------------------------------------------------------------
# exact mp chains (V407 chain, bond side = the six-stage product P(q_c;beta))
# ---------------------------------------------------------------------------
def topairs(M, dps):
    mp.mp.dps = dps
    return [[mp.mpc(complex(M[a][b])) for b in range(len(M))]
            for a in range(len(M))]


def cmm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = [[mp.mpc(0) for _ in range(p)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(p):
                out[i][j] += a * Bk[j]
    return out


def cnorm1(M):
    return sum(abs(e) for row in M for e in row)


def cmp_csum(Y):
    tot = mp.mpf(0)
    for i in range(CSTACK.shape[0]):
        s = mp.mpc(0)
        Ci = CSTACK[i]
        for j in range(32):
            for k in range(32):
                c = Ci[k, j]
                if c != 0:
                    s += mp.mpc(complex(c)) * Y[j][k]
        tot += abs(s)
    return tot


def _cache_key(beta, g, nmax, dps):
    h = hashlib.sha256(repr([round(float(beta), 14), round(float(g), 14),
                             nmax, dps]).encode()).hexdigest()[:16]
    return "c9_%s_b%.6f_g%.6f_n%d_d%d.json" % (h, beta, g, nmax, dps)


def chain_mp(beta, g, nmax, dps=50):
    ck = _cache_key(beta, g, nmax, dps)
    pth = os.path.join(CACHE, ck)
    if os.path.exists(pth):
        with open(pth) as fh:
            return {int(k): complex(v[0], v[1])
                    for k, v in json.load(fh).items()}
    mp.mp.dps = dps + 6
    Bp = topairs(Bpair(beta, g), dps)
    Sp = topairs(np.asarray(V206.step(g), dtype=np.complex128), dps)
    Lp = topairs(Lc32(g), dps)
    M32 = cmm(cmm(Lp, Sp), Sp)
    Y = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
         for i in range(32)]
    Wm = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
          for i in range(32)]
    Bn = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    B2 = cmm(Bp, Bp)
    B2n = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
           for i in range(NS)]
    out = {}
    for n in range(1, nmax + 1):
        Y = cmm(Y, M32)
        Wm = cmm(Wm, Sp)
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
        num = cnorm1(B2n) * cmp_csum(Y)
        den = cnorm1(Bn) * cmp_csum(Wm)
        out[n] = complex(num / den)
    with open(pth, "w") as fh:
        json.dump({str(n): [out[n].real, out[n].imag] for n in out}, fh)
    return out


def main():
    t0 = time.time()
    log("V409: the certified ladder on V239's four CLOSED pairs; backend %s; "
        "zero dials added" % _BACKEND)
    data["t0"] = time.strftime("%Y-%m-%d %H:%M")

    # T0(i): the closed set C read from the V239 artifact, re-guarded
    # locally on the bond factor at Gamma (the non-identity half of the
    # lift) and cross-checked against the booked orders.
    v239 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "dynamics_spectrum",
        "V239_two_dial_step_family", "results",
        "v239_two_dial_step_family.json")))
    C = v239["data"]["closure"]["closure_set"]
    data["C_read"] = C
    okC = (len(C) == 4 and abs(C[0]["beta"] - math.pi / 4) <= 1e-12
           and abs(C[0]["g"] - math.pi / 4) <= 1e-12
           and sorted(x["order"] for x in C) == [2, 2, 4, 4]
           and all(x["closure_err"] <= 2e-14 for x in C))
    loc = []
    for x in C:
        kg = closure_k(SC.bond_product((0.0, 0.0, 0.0), bond_g10=x["beta"]),
                       cap=16)
        loc.append(kg)
    data["bond_closure_at_Gamma_local"] = loc
    chk("T0-i: V239's closed set C is read from the artifact (four pairs, "
        "orders 2/2/4/4, closure errors <= 2e-14) and the bond factor at "
        "Gamma re-closes locally (orders %s)" % loc,
        okC and all(k is not None for k in loc))
    v325 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "theory_hunt",
        "V325_channel_triple_f208", "results",
        "v325_channel_triple_f208.json")))
    mu_req = float(v325["data"]["certified"]["mu_req"])
    data["mu_req_read"] = mu_req
    chk("T0-i-b: the V325 certified mu_req = 0.9737449189568225 is read "
        "from its artifact and equals TARGET/folia of the certified data",
        abs(mu_req - MU_REQ) <= 1e-12
        and abs(mu_req * 0.9898678167368703 - TARGET_DEF) <= 1e-9,
        "mu_req %.16f" % mu_req)

    # T0(ii): the certified lift anchors re-anchored on the published
    # engine (V407 convention)
    v206j = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "scales_loopfactor",
        "V206_clock_tension", "results", "v206_clock_tension.json")))
    anc_ok = True
    anchors = {}
    for tag, g in [("pi/2", math.pi / 2), ("pi/4", math.pi / 4),
                   ("3pi/4", 3 * math.pi / 4), ("1/5rad", 0.2)]:
        Fn = cert_float(g, 600)
        n, d, coef = read_v384(Fn, 600)
        ref = float(v206j["data"]["closure_class"][tag]["coef"]) \
            if tag != "1/5rad" else \
            float(v206j["data"]["data_clock"]["coef_at_fifth"])
        dd = abs(coef - ref)
        lim = 1e-8 if tag == "1/5rad" else 5e-3
        anc_ok &= dd < lim
        anchors[tag] = {"coef": coef, "v206": ref, "detune": dd, "n_star": n}
    data["t0_lift_anchors"] = anchors
    chk("T0-ii: the V384 lift anchors re-anchored on the published engine - "
        "coef_at_fifth to %.1e (<1e-8), closure_class max %.1e (<5e-3)"
        % (anchors["1/5rad"]["detune"],
           max(anchors[t]["detune"] for t in ("pi/2", "pi/4", "3pi/4"))),
        anc_ok)

    # T0(v): the algebraic monomiality consignment: at beta = pi/2 the
    # bond product is monomial (cos = 0), so its L1 ratio must be
    # EXACTLY 1 at every rung - if the measurement disagrees, the
    # apparatus is broken.
    mono = bondrat_float(Bpair(math.pi / 2, math.pi / 2), 40)
    dev_mono = max(abs(v - 1.0) for v in mono.values())
    data["monomiality_dev"] = dev_mono
    chk("T0-v: at beta = pi/2 the bond factor is monomial and its L1 bond "
        "ratio is 1 to %.1e over rungs 1..40 (apparatus check)" % dev_mono,
        dev_mono <= 1e-12)

    # ------------------------------------------------------------------
    # per-pair measurements: factorization re-anchored on BOTH norms
    # (T0-iii), mp-vs-float at rung 1 (T0-iv), prescan, chain, read.
    # ------------------------------------------------------------------
    results = {}
    for x in C:
        beta, g, order = x["beta"], x["g"], x["order"]
        tag = "b%.4f_g%.4f" % (beta, g)
        Bt = Bpair(beta, g)
        St = np.asarray(V206.step(g), dtype=np.complex128)
        Gt = np.kron(Bt, St)
        Lt = np.kron(np.eye(NS), Lc32(g))
        MGt = (Lt @ Gt) @ Gt
        MGs = Lc32(g) @ St @ St

        def norm_x_tensor(Xm):
            Xr = Xm.reshape(NS, 32, NS, 32)
            co = np.einsum("ikj,ajbk->abi", CSTACK, Xr)
            return float(np.abs(co).sum() / 256.0)

        Yt = np.eye(Gt.shape[0], dtype=np.complex128)
        GnT = np.eye(Gt.shape[0], dtype=np.complex128)
        YF = np.eye(32, dtype=np.complex128)
        WF = np.eye(32, dtype=np.complex128)
        B2nF = np.eye(NS, dtype=np.complex128)
        BnF = np.eye(NS, dtype=np.complex128)
        dev_f = 0.0
        for n in range(1, 4):
            Yt = Yt @ MGt
            GnT = GnT @ Gt
            YF = YF @ MGs
            WF = WF @ St
            B2nF = B2nF @ Bt @ Bt
            BnF = BnF @ Bt
            a = norm_x_tensor(Yt)
            b = phi_fact(B2nF, YF)
            dev_f = max(dev_f, abs(a - b) / max(abs(a), abs(b), 1.0))
            a = norm_x_tensor(GnT)
            b = phi_fact(BnF, WF)
            dev_f = max(dev_f, abs(a - b) / max(abs(a), abs(b), 1.0))
        if dev_f > 1e-9:
            chk("T0-iii pair %s: factorization two-norm dev %.1e"
                % (tag, dev_f), False)
        log("pair %s (order %d): factorization two-norm %.1e"
            % (tag, order, dev_f))
        pf = {}
        cert600 = cert_float(g, 600)
        rat600 = bondrat_float(Bt, 600)
        for n in range(1, 601):
            pf[n] = rat600[n] * cert600[n]
        cr, dfr = read_win(pf, 600)
        NM = 120 if cr is None else min(400, max(120, cr + 40))
        res = chain_mp(beta, g, NM, 50)
        crm, dm = read_win({n: abs(res[n]) for n in res}, NM)
        # AVENANT BIS: mp-vs-float at the best-conditioned rung
        nanch = cr if cr is not None else next(
            (n for n in range(2, NM + 1)
             if 1e-6 * LOOP <= abs(pf[n]) <= 10 * LOOP), None)
        if nanch is None:
            chk("T0-iv pair %s: no well-conditioned rung for the mp-vs-float "
                "anchor" % tag, False)
        dev_mf = (abs(abs(res[nanch]) - abs(pf[nanch]))
                  / max(abs(res[nanch]), abs(pf[nanch]), 1.0))
        if dev_mf > 1e-10:
            chk("T0-iv pair %s: mp-vs-float at rung %d (relative, floor 1) "
                "dev %.1e" % (tag, nanch, dev_mf), False)
        log("pair %s: mp-vs-float anchor rung %d dev %.1e"
            % (tag, nanch, dev_mf))
        kqc = closure_k(Bt, cap=24)
        row = {"beta": beta, "g": g, "order_Gamma": order,
               "closure_bond_qc": kqc,
               "cross_float": cr, "deficit_float": dfr, "nmax_mp": NM,
               "cross_mp": crm,
               "deficit_mp": (abs(res[crm]) / LOOP if crm is not None else None),
               "gap_to_target": (abs(abs(res[crm]) / LOOP - TARGET_DEF)
                                 if crm is not None else None),
               "bondratio_at_cross": (rat600[crm] if crm is not None
                                      else None),
               "landscape_float_sample": {
                   str(n): abs(pf[n]) / LOOP for n in sorted(pf)[:120]}}
        results[tag] = row
        log("pair %s: cross float %s (deficit %s); mp cross %s deficit %s; "
            "gap %.4f; bond ratio at cross %s; bond closure at q_c: %s"
            % (tag, cr, "%.6f" % dfr if dfr else None, crm,
               "%.8f" % row["deficit_mp"] if crm else None,
               row["gap_to_target"] if crm else -1,
               "%.6f" % row["bondratio_at_cross"]
               if row["bondratio_at_cross"] else None, kqc))
    data["pairs"] = results
    chk("T0-iii/iv: the exact factorization (two norms, rungs 1..3) and the "
        "mp-vs-float rung-1 agreement hold on ALL FOUR closed pairs", True)

    # ------------------------------------------------------------------
    # the booked gate on the best closed pair
    # ------------------------------------------------------------------
    have = [(r["gap_to_target"], t, r) for t, r in results.items()
            if r["deficit_mp"] is not None]
    if not have:
        data["next"] = ("no closed pair entered the booked window within "
                        "nmax; float landscapes recorded in full")
        dump("PAIR-MAP", True)
        sys.exit(0)
    have.sort(key=lambda x: x[0])
    gap, tbest, rbest = have[0]
    data["best_pair"] = {"tag": tbest, "gap": gap,
                         "deficit_mp": rbest["deficit_mp"],
                         "cross_mp": rbest["cross_mp"]}
    log("best closed pair %s: deficit %.8f, gate 5e-4: gap %.4f (%.0fs)"
        % (tbest, rbest["deficit_mp"], gap, time.time() - t0))
    if gap > 5e-4:
        data["supplies_gate"] = (
            "the four closed pairs of the two-dial step read "
            + ", ".join("%.8f" % r["deficit_mp"] for _, _, r in have)
            + "; the target is %.10f and the mu factor mu_req = %.10f "
            "is NOT supplied at the crossings: the +30%% correction does "
            "not come from the closed pairs of the two-dial step (bond "
            "ratios at the crossings: %s)"
            % (TARGET_DEF, MU_REQ, ", ".join(
                "%.6f" % r["bondratio_at_cross"] for _, _, r in have
                if r["bondratio_at_cross"] is not None)))
        dump("PAIR-MAP", True)
        sys.exit(0)
    data["PAPIER_A_REVISE"] = (
        "PAIR-READS-DOOR: a closed pair of the two-dial step - a clock "
        "measured by the algebra in V239, zero dials added - reads the "
        "observed coefficient inside 5e-4. Flag CONSIGNEE per the booking: "
        "no paper edit here; the physics-contact battery (content 16/45, "
        "anomalies, chirality, doublers, unification - V385-V387 pattern) "
        "and the confirmation battery run BEFORE any claim; the errata "
        "protocol (V401 pattern) then opens as a decision for the paper's "
        "owner.")
    dump("PAIR-READS-DOOR", True)
    sys.exit(0)


if __name__ == "__main__":
    main()
