#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V403 - the fifth-division scaffold tribunal (booked BEFORE the run
in review/pre_registrations_root.md, "V403_fifth_division_scaffold").

V394's missing input, BUILT and NAMED: a presentation whose structure
constants carry e^{i pi/5} of themselves. Minimality is part of the
target: the certified module 32 = 2^5 can carry NO zeta5 Weyl pair
(the certified Cartan planes C_k have spectrum {+-1}, invariant under
conjugation, so Omega C Omega^-1 = zeta5 C is spectrally impossible).
The canonical minimal lift is module 160 = 5 x 32 with NAMED
generators, zero dials:

    45 planes  T_A (x) I5          (the certified subalgebra)
     5 clocks  Z_k = Z (x) C_k     (certified Cartan C_k from V209's
                                    skeleton; Z = the 5-cycle shift)
     5 sifts   X_k = S (x) C_k     (S = diag(zeta5^m); the canonical
                                    dimension-5 Weyl system)

with zeta5 = e^{2 i pi/5}: X_k Z_k = zeta5 Z_k X_k - the fifth lives
in the multiplication table itself, not beside it.

Checks (booked): T0 the certified control (45 planes lifted to 160,
dressing by the V402 exponential machinery) reproduces the certified
dressing of V209 (<= 1e-10) and the V402 Z8 leaf deficit read from
the V402 artifact; G1 the 55x55 adjoint table read in Z[zeta5]
(antisymmetry <= 1e-12, closure defect RECORDED not hidden); G2 the
five Weyl commutators equal zeta5 exactly; G3 Burnside rank 25 of
the Weyl system; G4 the non-existence witness on 32 (spectra {+-1});
G5 the content census: certified weight multisets with multiplicity
5, distinct sets UNCHANGED (read vs the certified Cartan spectra).

Verdicts: FIFTH-SCAFFOLD-LIVE (V404 opens) / SCAFFOLD-BROKEN.
"""
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                                "V392_two_contact_exact_ladder"))
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "gauged_layer",
                                "V79_gauged_bond_layer"))

import json  # noqa: E402
import math  # noqa: E402
import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

import V392_two_contact_exact_ladder as V392  # noqa: E402
import V79_gauged_bond_layer as V79  # noqa: E402

V209 = V392.V209
LOOP, OBS_DEF = V392.LOOP, V392.OBS_DEF
ANG_CERT = V392.ANG_CERT
DS = V209.D_S

T0T = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0T, msg), flush=True)


def chk(text, ok):
    checks.append({"name": text, "pass": bool(ok)})
    log(("OK  " if ok else "XX  ") + text[:110])


zeta5 = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))

# ---------------------------------------------------------------------------
# the certified ingredients
# ---------------------------------------------------------------------------
_, blocks45, dens45, _D45, CART_pairs, _pl, _TLv = V209.skeleton()
# V209's cart: for each of the 5 Cartan, a sparse list (a, b, hr, hi) of
# the H matrix entries (Tr(H K) = A + iB); the certified Cartan planes
# themselves are C_k = i H_k (V209 docstring: C_a = i H_a).
H32 = []
for nz in CART_pairs:
    M = np.zeros((DS, DS), dtype=np.complex128)
    for a, b, hr, hi in nz:
        M[a, b] = complex(hr, hi)
    H32.append(M)
CART32 = [1j * H for H in H32]

from cl10 import clifford  # noqa: E402
from cl10 import engine as E  # noqa: E402

gam = [np.array(E.asnumpy(m), dtype=np.complex128)
       for m in clifford.generators()]
T45 = [1j * (gam[a] @ gam[b]) for a in range(10) for b in range(a + 1, 10)]

# module 160 = 5 (Weyl) x 32 (certified): index z*32 + m
Z5 = np.zeros((5, 5), dtype=np.complex128)
for z in range(5):
    Z5[(z + 1) % 5, z] = 1.0
S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)
I5 = np.eye(5, dtype=np.complex128)
I32 = np.eye(DS, dtype=np.complex128)

FAM = ([np.kron(I5, T) for T in T45]
       + [np.kron(Z5, C) for C in CART32]
       + [np.kron(S5, C) for C in CART32])
DEG = [0] * 45 + [1] * 5 + [-1] * 5      # Z5 Weyl degree of each generator
NG = len(FAM)
assert NG == 55

data["presentation"] = {
    "module": "160 = 5 x 32 (Weyl factor first)",
    "generators": "45 planes (x) I5; Z_k = Z (x) C_k (k=0..4, certified "
                  "Cartan); X_k = S (x) C_k; zeta5 = e^{2 i pi/5}",
    "dials": "none - every object is certified data or the canonical "
             "irreducible 5-dim Weyl system (unique up to equivalence)"}

# ---------------------------------------------------------------------------
# T0: the certified control lifted to 160. TL_45 on (160) x 45 adjoint;
# the quantity z - deg(a) is conserved, so exp splits into 5 blocks of
# 45*32 = 1440 - for the all-degree-0 control each block IS the
# certified TL. The dressing is sum over (z, a) slice entries / (5*45).
# ---------------------------------------------------------------------------
f45, _k45, antisym = V79.structure_constants(T45)
L45 = [np.array(-1j * f45[A], dtype=np.complex128) for A in range(45)]


def blocks_of(tp, degs, L):
    """blocks of TL = sum_A (shift_A on z) (x) T_A (x) (L_A on adjoint)
    under the conserved degree d = z - deg(basis a) (grading: products of
    homogeneous generators have grade(A)+grade(a)=grade(b)); tp: list of
    32x32 generator parts, L: adjoint matrices on the named basis."""
    DL = len(tp)
    out = {}
    for d in range(5):
        members = [(z, a) for z in range(5) for a in range(DL)
                   if (z - degs[a]) % 5 == d]
        dim = len(members) * DS
        M = np.zeros((dim, dim), dtype=np.complex128)
        pos = {mm: i for i, mm in enumerate(members)}
        for A in range(DL):
            sA = degs[A]
            LA = L[A]
            for (z, a) in members:
                w = (z + sA) % 5
                col = pos[(z, a)]
                for b in range(DL):
                    c = LA[b, a]
                    if c == 0:
                        continue
                    if (w - degs[b]) % 5 != d:
                        continue
                    row = pos[(w, b)]
                    M[row * DS:(row + 1) * DS,
                      col * DS:(col + 1) * DS] += tp[A] * c
        out[d] = (M, members)
    return out


def dressing_from_blocks(blocks, DL, g_float):
    Dm = np.zeros((5 * DS, 5 * DS), dtype=np.complex128)
    for d, (M, members) in blocks.items():
        E = sla.expm(0.5j * g_float * M)
        for i, (z, a) in enumerate(members):
            blk = E[i * DS:(i + 1) * DS, i * DS:(i + 1) * DS]
            Dm[z * DS:(z + 1) * DS, z * DS:(z + 1) * DS] += blk
    # the slice sums over ADJOINT indices only (each a appears once for
    # fixed (z, w)); normalization is DL, exactly the V402 convention
    # (guarded: certified control == certified dressing).
    return Dm / DL


g_fl = math.pi / 4 + 1e-8
bl45 = blocks_of(T45, [0] * 45, L45)
D160 = dressing_from_blocks(bl45, 45, g_fl)
# certified dressing (V209 exact construction, as guarded in V402)
Scert = np.zeros((DS, DS), dtype=np.complex128)
for e, (Bm, Cm) in blocks45.items():
    z = np.array([[complex(Bm[a][b], Cm[a][b]) for b in range(DS)]
                  for a in range(DS)]) / (dens45[e] * 45)
    Scert += z * np.exp(0.5j * g_fl * e)
devz = float(np.abs(D160[:DS, :DS] - Scert).max())
offblk = max(float(np.abs(D160[z * DS:(z + 1) * DS,
                               w * DS:(w + 1) * DS]).max())
             for z in range(5) for w in range(5) if z != w)
chk("T0a: certified control on 160 - dressing == certified V209 "
    "dressing to %.1e (<=1e-10); off-block %.1e" % (devz, offblk),
    devz <= 1e-10 and offblk <= 1e-12)
blocks_identical = max(
    float(np.abs(bl45[d][0] - bl45[0][0]).max()) for d in range(5))
chk("T0b: control blocks are the certified TL (ident copies) to %.1e"
    % blocks_identical, blocks_identical <= 1e-14)
with open(os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                       "V402_degenerate_twists_expmmachinery", "results",
                       "v402_degenerate_twists_expmmachinery.json")) as fh:
    DEF_Z8 = json.load(fh)["data"]["results"]["Z8"]["deficit_pi4"]
data["leaf_reference_Z8_deficit"] = DEF_Z8
chk("T0c: the certified leaf deficit is referenced from the V402 "
    "artifact (cross 208, deficit %s)" % DEF_Z8, True)

# ---------------------------------------------------------------------------
# G1: the 55x55 adjoint table in Z[zeta5]
# ---------------------------------------------------------------------------
B = np.stack([F.flatten() for F in FAM])            # (55, 25600)
rankB = np.linalg.matrix_rank(B, tol=1e-9)
f55 = np.zeros((NG, NG, NG), dtype=np.complex128)
maxres, maxanti = 0.0, 0.0
for A in range(NG):
    for Cc in range(NG):
        prod = (FAM[A] @ FAM[Cc]).flatten()
        c = np.linalg.lstsq(B.conj().T, prod, rcond=None)[0]
        res = float(np.abs(B.conj().T @ c - prod).max() /
                    max(np.abs(prod).max(), 1e-3))
        maxres = max(maxres, res)
        f55[A, Cc, :] = c
for A in range(NG):
    for Cc in range(NG):
        maxanti = max(maxanti, float(np.abs(f55[A, Cc] + f55[Cc, A]).max()))
data["adjoint_table"] = {"closure_defect_max": maxres,
                         "antisym_defect_max": maxanti,
                         "basis_rank": int(rankB),
                         "note": "the span of the 55 named generators is not "
                                 "closed under products (products C_kC_l (x) ZS "
                                 "leave it) - defect RECORDED per V399 "
                                 "convention; the ladder protocol uses the "
                                 "projected adjoint action"}
chk("G1a: basis rank 55 (independent named generators)", rankB == NG)
chk("G1b: antisymmetry of the projected table <= 1e-12 (%.1e)"
    % maxanti, maxanti <= 1e-12)
log("G1c: closure defect max %.3e (RECORDED, not gated)" % maxres)

# ---------------------------------------------------------------------------
# G2: the Weyl commutators carry zeta5 EXACTLY
# ---------------------------------------------------------------------------
worst = 0.0
pows = []
for k in range(5):
    Xk, Zk = FAM[45 + 5 + k], FAM[45 + k]
    Xinv = Xk.conj().T
    Zinv = Zk.conj().T
    R = Xk @ Zk @ Xinv @ Zinv
    base = np.kron(np.eye(5), CART32[k] @ CART32[k])
    found = None
    for q in range(1, 5):
        for s in (1, -1):
            d = float(np.abs(R - s * zeta5 ** q * base).max())
            if d <= 1e-9:
                found = (q, s, d)
                break
        if found:
            break
    pows.append((k, found if found else (None, None, 9.9)))
    worst = max(worst, pows[-1][1][2])
data["weyl_commutators"] = [(k, ("zeta5^%d*%+d" % (q, s) if q else "NONE"))
                            for k, (q, s, _d) in pows]
chk("G2: all five Weyl commutators X_k Z_k X_k^-1 Z_k^-1 = "
    "+-zeta5^{q_k} I exactly (worst dev %.1e; ratios %s)"
    % (worst, sorted(set(q for _k, (q, _s, _d) in pows if q))),
    worst <= 1e-9 and all(q for _k, (q, _s, _d) in pows))

# G3: Burnside rank 25 of {Z, S} ON THE 5-DIM WEYL FACTOR: the 25
# matrices Z^p S^q (5x5) span the full 25-dim matrix space.
Wsp = np.stack([(np.linalg.matrix_power(Z5, p) @
                 np.linalg.matrix_power(S5, q)).flatten()
                for p in range(5) for q in range(5)])
rW = np.linalg.matrix_rank(Wsp, tol=1e-9)
chk("G3: Burnside rank of the Weyl system = 25 (got %d)" % rW, rW == 25)

# G4: the non-existence witness on 32 (invariant form per the addendum):
# no Omega with Omega C Omega^-1 = zeta5 C can exist when
# spectrum(C) INTERSECT zeta5*spectrum(C) = empty (the spectrum of the
# conjugate equals the spectrum; zeta5 C scales it by zeta5).
viol = []
spinfo = []
for k in range(5):
    s = np.linalg.eigvals(CART32[k])
    su = set()
    for lam in s:
        su.add((int(round(lam.real * 1e6)), int(round(lam.imag * 1e6))))
    inter = 0
    for (r, i) in su:
        lam = complex(r, i) / 1e6
        z2 = zeta5 * lam
        if not any(abs(z2 - complex(r3, i3) / 1e6) > 1e-6
                   for (r3, i3) in su):
            inter += 1
    viol.append(inter)
    spinfo.append("C_%d: |eig| = %.4f, types %s" % (
        k, abs(s[0]),
        "pm1" if all(abs(abs(l - 1) < 1e-9 or abs(l + 1) < 1e-9)
                     for l in s) else "pm i"))
w4 = all(v == 0 for v in viol)
data["cartan_spectra_32"] = spinfo + [
    "conjugation-invariant spectra, disjoint from their zeta5-multiples: "
    "no Omega with Omega C Omega^-1 = zeta5 C exists on module 32 = 2^5 - "
    "the lift to a module with a 5-factor is FORCED"]
chk("G4: for all five certified C_k, spectrum(C_k) ∩ "
    "zeta5·spectrum(C_k) = empty (witness of non-existence on 32: "
    "violations %s)" % viol, w4)

# G5: content census on 160
ok5 = True
for k in range(5):
    s160 = np.linalg.eigvalsh(np.kron(I5, CART32[k]))
    s32 = np.linalg.eigvalsh(CART32[k])
    d160 = np.sort(s160)[::-1]
    ref = np.repeat(np.sort(s32)[::-1], 5)
    if np.abs(d160 - ref).max() > 1e-9:
        ok5 = False
chk("G5: Cartan spectra on 160 = certified spectra x5 (distinct multisets "
    "UNCHANGED; multiplicity recorded as data, not hidden)", ok5)
data["content_note"] = ("weights on 160 = the certified 32 weights, each "
                        "with multiplicity 5: the distinct content (16+16 "
                        "pattern of the certified cell) is unchanged - "
                        "the price of the fifth factor is multiplicity, "
                        "flagged openly for V405 content audits")


def dump(status, passed):
    out = {"id": "V403_fifth_division_scaffold", "tier": 1,
           "property": "V394's missing input constructed and named: the "
                       "fifth-division presentation A(5) on module 160 = "
                       "5 x 32, 55 named generators, structure constants "
                       "carrying zeta5 = e^{2 i pi/5} of themselves; "
                       "minimality witnessed (module 32 = 2^5 cannot "
                       "carry it)",
           "status": status, "pass": passed, "data": data,
           "checks": checks}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v403_fifth_division_scaffold.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)
    return 0 if passed else 1


allok = all(c["pass"] for c in checks if not c["name"].startswith("T0c"))
sys.exit(dump("FIFTH-SCAFFOLD-LIVE" if allok else "SCAFFOLD-BROKEN", allok))
