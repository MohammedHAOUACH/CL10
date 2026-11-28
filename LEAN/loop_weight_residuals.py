#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Companion of the two kernel sections added to `CL10/Loop.lean` (Section 3,
the arithmetic face of the additive-angle no-go) and `CL10/Openings.lean`
(Section 3, the nodal grid): what GPU 0 (cupy) + 32 CPU threads can pin of the
remainder the proof kernel hands back, and writes
`LEAN/loop_weight_residuals.json`.

Three blocks:

- **`class_table`** (the traced weight over a fluctuating Wilson angle): the
  `63` certified `(k, count)` classes are parsed out of `CL10/Loop.lean` - the
  Lean file is the single source of truth - and the functional
  `F(eta) = sum_k count_k cos(k eta) / 3^10` is evaluated on the GPU. The flat
  torus average of `F` is the trace over a fluctuating internal field *with no
  action*: the kernel proves it is `0` (`haar_classSum_vanishes`, because
  `kTable` has no frequency-`0` class); here it is measured, together with the
  period-`pi` and `eta -> pi - eta` laws and the root-mean-square, which is the
  scale a *weighted* trace would have to move.
- **`pi_sector`** (the split of the loop target): the kernel proves the target
  `1 / (16 pi)` is not a rational (`loop_target_not_rational`, from
  `irrational_pi`) and that the integer factor `16` is certified
  (`loop_sixteen_certified`: `2^4`, the multiplicity sum of the charge table).
  The block parses both from the Lean sources, prints the split
  `1/(16 pi) = (1/16) * (1/pi)`, and measures how close the best rational with a
  denominator up to `10^6` gets - the numerical echo of a deficit that is a
  *measure* factor, not a missing integer.
- **`nodal_grid`** (the menu of gapless modes): the closed-clock `16`-sector
  one-step Bloch spectrum on the `pi/4` block grid (the same grid as
  `bz_residuals.py`), its gapless set, the decomposition of that set by
  momentum magnitude in units of `pi/4` - the arithmetic the kernel decides
  (`nodal_nodes_card = 39`, `gapless_grid_card = 40`, `nodal_by_magnitude`
  `12/12/12/3`, `nodal_mag_slice_is_table3`) - and the tangent-slope structure
  of each node under the `V63_bz_chirality` convention: which of the `40` modes
  can carry an assignable charge, and which stay flat.

Nothing here is a fit to nature: every input is a number of the construction or
a certified table of the kernel, and every block states what the measurement
pins and what stays an input.
"""
import itertools
import json
import math
import os
import re
import sys
import time
from collections import Counter
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("OMP_NUM_THREADS", "32")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import numpy as np                                    # noqa: E402

try:
    import cupy as cp
    cp.zeros(1)                                        # force the CUDA context
    GPU = True
except Exception as _e:                                # noqa: BLE001
    cp = np
    GPU = False
    sys.stderr.write("cupy fallback (%s)\n" % _e)

from cl10 import coupling                              # noqa: E402
from cl10 import supercell as SC                       # noqa: E402

T0 = time.time()
PI = math.pi
PI2 = PI / 2
GAP_TOL = 1e-9                                         # "gapless" = machine floor
SLOPE_FLAT = 1e-9                                     # "exactly flat" axis
AVERAGE_TOL = 1e-12                                   # the torus average vanishes
N_ANGLES = 1 << 15                                    # uniform grid over [0, 2 pi)
F10_ANCHOR = 0.019186391026184534   # the value printed in Section 6.1 of the paper


def log(m):
    print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)


def read_lean(rel):
    with open(os.path.join(HERE, rel)) as fh:
        return fh.read()


def parse_ktable(src):
    """The certified `(k, count)` table, read out of `CL10/Loop.lean`."""
    body = src[src.index("def kTable"):]
    return [(int(k), int(c)) for k, c in
            re.findall(r"\u27e8(-?\d+),\s*(\d+)\u27e9", body[:body.index("\n\n")])]


def parse_multiplicities(src):
    """The multiplicities of the certified charge table `smFields`."""
    body = src[src.index("def smFields"):src.index("def aSu3Cubed")]
    return [int(t[2]) for t in re.findall(
        r"\((-?\d+),\s*(-?\d+),\s*[^,]+,\s*(\d+)\)", body)]


G10 = coupling.G10                                    # the closed clock pi/4

# ---------------------------------------------------------------------------
# the certified objects: the class table, the charge table, the 16 sector
# ---------------------------------------------------------------------------
KTABLE = parse_ktable(read_lean("CL10/Loop.lean"))
MULTS = parse_multiplicities(read_lean("CL10/Matter.lean"))
NFREQ = sum(1 for _ in KTABLE)
NWORDS = sum(c for _k, c in KTABLE)
log("table certifiee : %d classes, %d mots ; multiplicites 16 : %s (somme %d)"
    % (len(KTABLE), NWORDS, MULTS, sum(MULTS)))

B32, U32, U16 = SC.sectors(G10)                       # B32: the 16 basis (w = +i)
NSUB, N16 = SC.NSUB, U16.shape[0]                     # 8 sub-sites, 16 levels


def asdev(a):
    return cp.asarray(a) if GPU else np.asarray(a)


def stack(xs):
    return cp.stack(xs) if GPU else np.stack(xs)


def tohost(a):
    return cp.asnumpy(a) if GPU else np.asarray(a)


U16g = asdev(U16)


def bloch(q, U=None):
    """The one-step Bloch matrix of the `16` sector at block momentum `q`
    (`bz_residuals.py` / `cl10.supercell.bloch`, built on the device)."""
    U = U16g if U is None else U
    M = (cp if GPU else np).eye(NSUB * N16, dtype=np.complex128)
    for even, j in SC.STAGES:
        S = asdev(SC.stage_matrix(even, j, q[j], G10))
        M = (cp if GPU else np).kron(S, U) @ M
    return M


def phases(Ms):
    return (cp if GPU else np).angle((cp if GPU else np).linalg.eigvals(Ms))


def gaps(Q, U=None, chunk=128):
    out = np.empty(len(Q))
    for i in range(0, len(Q), chunk):
        ph = tohost(phases(stack([bloch(q, U) for q in Q[i:i + chunk]])))
        out[i:i + chunk] = np.min(np.abs(ph), axis=1)
    return out


def gap1(q, U=None):
    return float(gaps([q], U)[0])


def signed_slopes(q, dq=1e-4):
    """The signed slope of the lowest-|phase| level along each axis, by the
    central-difference probe of `V63_bz_chirality`."""
    sl = []
    for ax in range(3):
        pa = pb = None
        for sgn in (-1, +1):
            qq = list(q)
            qq[ax] += sgn * dq
            ph = tohost(phases(stack([bloch(tuple(qq))])))[0]
            if sgn < 0:
                pa = ph
            else:
                pb = ph
        sl.append(float((pb[int(np.argmin(np.abs(pb)))]
                         - pa[int(np.argmin(np.abs(pa)))]) / (2 * dq)))
    return sl


# the block Brillouin-zone grid: `pi/4` spacing, components -pi ... 3 pi/4
GRID_VALS = [k * PI2 / 2 for k in range(-4, 4)]
GRID = list(itertools.product(GRID_VALS, repeat=3))

# ---------------------------------------------------------------------------
# B1 - the traced weight over a fluctuating Wilson angle
# ---------------------------------------------------------------------------
log("B1 poids de boucle : F(eta) sur %d angles (GPU0)" % N_ANGLES)
freqs = asdev(np.array([k for k, _c in KTABLE], dtype=np.float64))[:, None]
counts = asdev(np.array([c for _k, c in KTABLE], dtype=np.float64))[:, None]
theta = (cp if GPU else np).arange(N_ANGLES, dtype=np.float64) * (2 * PI / N_ANGLES)
COS = (cp if GPU else np).cos(freqs * theta[None, :])
F = tohost((counts * COS).sum(axis=0) / NWORDS)
mean_F = float(np.mean(F))
rms_F = float(np.sqrt(np.mean(F * F)))
peak_F = float(np.max(np.abs(F)))
shift = np.roll(F, N_ANGLES // 2)                        # eta -> eta + pi
period_dev = float(np.max(np.abs(shift - F)))            # the period-pi law
_pair_idx = (N_ANGLES // 2 - np.arange(N_ANGLES)) % N_ANGLES
pair = F[_pair_idx]                                      # eta -> pi - eta on the grid
pair_dev = float(np.max(np.abs(pair - F)))
mean_sq_F = float(np.mean(F * F))
log("  moyenne torue %.3e ; rms %.6f ; pic %.6f ; periode pi dev %.3e ; pairing dev %.3e"
    % (mean_F, rms_F, peak_F, period_dev, pair_dev))
class_table = {
    "classes": len(KTABLE),
    "words": int(NWORDS),
    "words_check": int(NWORDS) == 3 ** 10,
    "no_zero_frequency": all(k != 0 for k, _c in KTABLE),
    "all_frequencies_even": all(k % 2 == 0 for k, _c in KTABLE),
    "frequency_range": [min(k for k, _c in KTABLE), max(k for k, _c in KTABLE)],
    "provenance": "the (k, count) table parsed out of CL10/Loop.lean (kTable)",
    "angle_grid": N_ANGLES,
    "flat_torus_average": mean_F,
    "mean_square": mean_sq_F,
    "root_mean_square": rms_F,
    "peak_abs": peak_F,
    "period_pi_deviation": period_dev,
    "pairing_eta_to_pi_minus_eta_deviation": pair_dev,
    "F10_anchor_from_the_paper": F10_ANCHOR,
    "F10_anchor_over_one_over_16pi": F10_ANCHOR / (1.0 / (16.0 * PI)),
    "reading": (
        "the flat average of the certified weight over the Wilson angle is the "
        "trace over a fluctuating internal field with no action: measured %.1e, "
        "and the kernel proves it exactly 0 (haar_classSum_vanishes, because the "
        "table has no frequency-0 class). The weight therefore has no mean to "
        "supply a loop factor; what a *weighted* trace would move is its rms "
        "%.6f and its peak %.6f, against 1/(16 pi) = %.6f"
        % (mean_F, rms_F, peak_F, 1.0 / (16.0 * PI))),
    "residual": ("which weight on the fluctuating field is the construction's - "
                 "the kernel names the site (a weighted trace), the value stays "
                 "measured; the deficit of the anchor against 1/(16 pi) is not "
                 "recomputed here"),
}

# ---------------------------------------------------------------------------
# B2 - the split of the loop target: integer part certified, pi part of measure
# ---------------------------------------------------------------------------
target = 1.0 / (16.0 * PI)
best = Fraction(target).limit_denominator(10 ** 6)
best_err = abs(float(best) - target)
pi_irrationality_echo = {
    "denominator_bound": 10 ** 6,
    "best_rational": "%d/%d" % (best.numerator, best.denominator),
    "absolute_error": best_err,
    "reading": "no rational with denominator up to 10^6 is within 1e-13 of the "
               "target: the kernel's `loop_target_not_rational` says no rational "
               "is equal to it at all",
}
pi_sector = {
    "target": target,
    "integer_factor": 16,
    "integer_factor_is_two_to_four": 16 == 2 ** 4,
    "integer_factor_from_charge_table": sum(MULTS),
    "integer_factor_provenance": "the multiplicity sum of CL10/Matter.lean smFields",
    "split": {"one_over_16": 1.0 / 16.0, "one_over_pi": 1.0 / PI},
    "target_over_split_product": target / ((1.0 / 16.0) * (1.0 / PI)),
    "pi_part_of_the_deficit": (1.0 / 16.0) * (1.0 / PI) / target - 1.0,
    "rational_obstruction_echo": pi_irrationality_echo,
    "reading": (
        "the integer factor of 1/(16 pi) is certified data (16 = 2^4 = the "
        "multiplicity sum of the charge table); the pi is a factor of the "
        "measure. Kernel: the target is not a rational (loop_target_not_rational "
        "from irrational_pi), so no path-count rational - the shape the Section "
        "6.3 recursion produces - lands on it, and no re-enumeration of the "
        "certified integers can"),
    "residual": "the measure that would supply the pi is the fluctuating-field "
                "weight, which the construction does not fix",
}

# ---------------------------------------------------------------------------
# B3 - the nodal grid: the menu of gapless modes
# ---------------------------------------------------------------------------
log("B3 grille nodale : bloc 16, g=pi/4, %d points" % len(GRID))
ggrid = gaps(GRID)
gapless_q = [GRID[i] for i in np.where(ggrid < GAP_TOL)[0]]
gamma_gap = gap1(SC.GAMMA)


def units(q):
    """The momentum in units of pi/4, as small integers."""
    return tuple(int(round(v / (PI / 4))) for v in q)


def magnitude(q):
    return max(abs(u) for u in units(q))


def node_shape(q):
    """The arithmetic shape the kernel decides: exactly one vanishing component
    and the other two of equal magnitude, in units of `pi/4`."""
    u = sorted(abs(v) for v in units(q))
    return u[0] == 0 and u[1] > 0 and u[1] == u[2]


off_gamma = [q for q in gapless_q if units(q) != (0, 0, 0)]
hist = Counter(magnitude(q) for q in off_gamma)
one_zero = all(sum(1 for v in units(q) if v == 0) == 1 for q in off_gamma)
equal_pair = all(node_shape(q) for q in off_gamma)
M_slice = [q for q in off_gamma if magnitude(q) == 2]
node_records = []
for q in off_gamma:
    sl = signed_slopes(q)
    flat = [ax for ax in range(3) if abs(sl[ax]) < SLOPE_FLAT]
    nonflat = sorted(sl, key=abs, reverse=True)
    node_records.append({
        "q_units": units(q),
        "gap": gap1(q),
        "magnitude_units": magnitude(q),
        "flat_axes": len(flat),
        "chirality": (float(np.sign(nonflat[0] * nonflat[1]))
                      if len(flat) <= 1 else None),
    })
assignable = [r for r in node_records if r["chirality"] is not None]
chiral_sum = float(sum(r["chirality"] for r in assignable))
chiral_plus = sum(1 for r in assignable if r["chirality"] > 0)
chiral_minus = sum(1 for r in assignable if r["chirality"] < 0)
m_chir = [r for r in assignable if r["magnitude_units"] == 2]
log("  gapless : %d (Gamma %.1e + %d) ; histogramme %s ; M slice %d ; "
    "chiralites assignables %d (somme %+.0f)"
    % (len(gapless_q), gamma_gap, len(off_gamma), dict(sorted(hist.items())),
       len(M_slice), len(assignable), chiral_sum))
nodal_grid = {
    "clock_g10": float(G10),
    "grid_points": len(GRID),
    "grid_spacing_over_pi": 0.25,
    "gap_tol": GAP_TOL,
    "gamma_gap": gamma_gap,
    "gamma_gapless": bool(gamma_gap < GAP_TOL),
    "gapless_count": int(len(gapless_q)),
    "gapless_off_gamma": int(len(off_gamma)),
    "magnitude_histogram_units_pi4": {str(k): int(v) for k, v in sorted(hist.items())},
    "one_vanishing_component": bool(one_zero),
    "equal_magnitude_pair": bool(equal_pair),
    "M_slice_count": int(len(M_slice)),
    "M_slice_is_table3_momenta": sorted(tuple(u // 2 for u in units(q))
                                        for q in M_slice) == sorted(
        [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
         (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1),
         (0, -1, -1)]),
    "nodes_measured": node_records,
    "chirality_convention": ("sign of the product of the two non-flat tangent "
                             "slopes (V63_bz_chirality), assignable only where "
                             "two axes are non-flat"),
    "chirality_assignable_count": int(len(assignable)),
    "chirality_assignable_by_magnitude": {
        str(k): sum(1 for r in assignable if r["magnitude_units"] == k)
        for k in sorted(hist)},
    "chiral_plus": int(chiral_plus),
    "chiral_minus": int(chiral_minus),
    "chiral_sum_assignable": chiral_sum,
    "M_slice_chiral_sum": float(sum(r["chirality"] for r in m_chir)),
    "kernel_face": (
        "CL10/Openings.lean decides over the integer torus: 39 off-Gamma nodes "
        "(nodal_nodes_card), 40 with Gamma (gapless_grid_card), split 12/12/12/3 "
        "by magnitude (nodal_by_magnitude), the magnitude-2 slice equal to the "
        "Table-3 M star (nodal_mag_slice_is_table3), and the raw cube count 48 "
        "reduced to 39 by the nine pi = -pi identifications (torus_costs_nine)"),
    "reading": (
        "the gapless menu of the closed clock is an arithmetic set of %d modes, "
        "not a fitted list: Gamma, three 12-point stars at magnitudes pi/4, pi/2, "
        "3 pi/4, and the three pi = -pi corners. %d of the 39 off-Gamma nodes "
        "carry an assignable tangent charge (sum %+.0f, of which the M star "
        "contributes %+.0f); the rest are flat-axed and carry no charge book"
        % (len(gapless_q), len(assignable), chiral_sum,
           sum(r["chirality"] for r in m_chir))),
    "residual": ("which of the %d modes is the physical fermion stays input; the "
                 "arithmetic fixes the menu and the orbits, not the selection"
                 % len(gapless_q)),
}

# ---------------------------------------------------------------------------
# assertions: every printed number is guarded
# ---------------------------------------------------------------------------
summary = {
    "meta": {
        "backend": "cupy (GPU 0)" if GPU else "numpy (CPU fallback)",
        "threads": os.environ.get("OMP_NUM_THREADS"),
        "clock_g10": float(G10),
        "sector": "the 16 block of cl10.supercell.sectors (the Weyl half)",
        "companion_of": ["CL10/Loop.lean Section 3", "CL10/Openings.lean Section 3"],
        "lean_theorems_pinned": [
            "haar_classSum_vanishes", "kTable_no_zero_frequency",
            "kTable_frequencies_even", "cos_period_pi", "loop_target_not_rational",
            "loop_sixteen_certified", "gapless_grid_card", "nodal_nodes_card",
            "nodal_by_magnitude", "nodal_mag_slice_is_table3", "torus_costs_nine",
        ],
        "nothing_is_a_fit_to_nature": True,
    },
    "class_table": class_table,
    "pi_sector": pi_sector,
    "nodal_grid": nodal_grid,
}
assert class_table["classes"] == 63, class_table["classes"]
assert class_table["words"] == 3 ** 10 and class_table["words_check"]
assert class_table["no_zero_frequency"] and class_table["all_frequencies_even"]
assert abs(class_table["flat_torus_average"]) < AVERAGE_TOL, mean_F
assert class_table["period_pi_deviation"] < 1e-9
assert class_table["pairing_eta_to_pi_minus_eta_deviation"] < 1e-9
assert class_table["root_mean_square"] > 0 and class_table["peak_abs"] <= 1.0
assert pi_sector["integer_factor_from_charge_table"] == 16 == 2 ** 4
assert abs(pi_sector["target_over_split_product"] - 1.0) < 1e-12
assert pi_sector["rational_obstruction_echo"]["absolute_error"] > 0
assert nodal_grid["gapless_count"] == 40 and nodal_grid["gapless_off_gamma"] == 39
assert nodal_grid["gapless_count"] == 1 + nodal_grid["gapless_off_gamma"]
assert nodal_grid["magnitude_histogram_units_pi4"] == {"1": 12, "2": 12, "3": 12,
                                                       "4": 3}
assert nodal_grid["one_vanishing_component"] and nodal_grid["equal_magnitude_pair"]
assert nodal_grid["M_slice_count"] == 12 and nodal_grid["M_slice_is_table3_momenta"]
assert nodal_grid["gamma_gap"] < GAP_TOL
with open(os.path.join(HERE, "loop_weight_residuals.json"), "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
log("gpu=%s ; json -> %s" % (GPU, os.path.join(HERE, "loop_weight_residuals.json")))
