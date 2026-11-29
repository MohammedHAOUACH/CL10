#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Companion of `CL10/Openings.lean`: what GPU 0 (cupy) + 32 CPU threads can
pin of the five *residuals* the proof kernel hands back.

The kernel (`lake build`, no `sorry`) moves the exact-algebra part of each of
the five open items of Section 8 into the kernel and names what stays empirical.
This script measures that named remainder on the certified construction — the
closed clock `g = pi/4` (`cl10.coupling.G10`), the six-stage cell of
`cl10.supercell`, the `16` block of `cl10.supercell.sectors` — and writes
`LEAN/bz_residuals.json`. Five blocks, one per opening:

- **`light_mode`** (chirality): the gap at `Gamma` of the `16`-sector one-step
  Bloch spectrum over the block Brillouin zone, its signed tangent slopes, the
  little group that protects the point, and the chirality convention of
  `V63_bz_chirality` (the sign of the product of the two non-flat slopes).
- **`wilson`** (doubling): the Wilson factor `W(q) = exp(-i w sum_j(1-cos q_j) D)`
  of `V65_wilson`, with `D` the Cartan combination whose `X`/`Y` identification
  is the certified one of `V387_cubond_doubler_masses`; the gapless set of the
  `16`-sector spectrum on a `pi/4` grid of the zone, before and after the
  factor; the octahedral bond symmetry (`48` signed axis permutations) as one
  `12`-point orbit on the `M` star with stabilizer `4` (the two flat axes), and
  the Wilson amplitude `sum_j(1 - cos q_j)` on the star.
- **`cp_carrier`** (CP): the CP-odd (T-odd) invariants of the step, computed
  here over the `45x45` two-rotation and `45^3` three-rotation products
  (`Im Tr`), against the bond-layer Peierls flux that carries the CP-odd rate
  (`V125_cp_flux_washout`).
- **`mass_ratio`** (masses): a scan of the two-singlet-phase plane (the
  `loop^rung` phases of `cl10.cell`) plus the natural anchors of the
  construction, for a value reproducing the certified splitting datum
  `313/295` (`V564_splitting_rationnel`).
- **`order_floor`** (ordering): the commuting-adjacency count over the
  canonical order, its `44` rolls, its `44` adjacent swaps, the reversal,
  `20000` seeded draws, a `32`-thread swap-descent from random starts, and the
  `9! = 362880` block-contiguous layouts: the canonical value `7` is the
  block-boundary identity and the *modal* value of that class, while the
  count's ceiling is `8` and its floor `0` — the count never fixes the ordering.

Nothing here is a fit to nature: every input is a number of the construction,
and every block states what the measurement pins and what stays an input.
Run: `cd LEAN && OMP_NUM_THREADS=32 CUDA_VISIBLE_DEVICES=0 ../.venv/bin/python
bz_residuals.py`.
"""
import itertools
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("OMP_NUM_THREADS", "32")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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

from cl10 import cell as CELL                          # noqa: E402
from cl10 import clifford                              # noqa: E402
from cl10 import continuum as CO                       # noqa: E402
from cl10 import coupling                              # noqa: E402
from cl10 import engine as E                           # noqa: E402
from cl10 import qca_spectrum as QS                    # noqa: E402
from cl10 import supercell as SC                       # noqa: E402
from cl10 import u10pred                               # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.join(ROOT, "archive", "experiments")
T0 = time.time()
PI = math.pi
PI2 = PI / 2
GAP_TOL = 1e-9                                         # "gapless" = machine floor
SLOPE_FLAT = 1e-9                                     # "exactly flat" axis
DEV_TOL = 1e-4                                        # "reproduces the datum"


def log(m):
    print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)


def jload(rel):
    with open(os.path.join(EXP, rel)) as fh:
        return json.load(fh)


G10 = coupling.G10                                    # the closed clock pi/4

# ---------------------------------------------------------------------------
# the certified objects: the generators, the 45 planes, the 16 sector
# ---------------------------------------------------------------------------
gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
planes = [1j * (gens[a] @ gens[b]) for a in range(10) for b in range(a + 1, 10)]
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
    """The one-step Bloch matrix of the `16` sector at block momentum `q`:
    `cl10.supercell.bloch` built on the device, so the zone sweep is GPU work
    (six bond stages tensored with the internal unitary `U`, the `16` block)."""
    U = U16g if U is None else U
    M = (cp if GPU else np).eye(NSUB * N16, dtype=np.complex128)
    for even, j in SC.STAGES:
        S = asdev(SC.stage_matrix(even, j, q[j], G10))
        M = (cp if GPU else np).kron(S, U) @ M
    return M


def phases(Ms):
    """The eigenphases of a stack of Bloch matrices (device `eigvals`)."""
    return (cp if GPU else np).angle((cp if GPU else np).linalg.eigvals(Ms))


def gaps(Q, U=None, chunk=128):
    """`min |phase|` of the one-step spectrum at every momentum of `Q`."""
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


# the block Brillouin-zone grid: `pi/4` spacing, so Gamma and the X, M, R
# high-symmetry momenta are all grid points
GRID_VALS = [k * PI2 / 2 for k in range(-4, 4)]        # -pi ... 3pi/4 by pi/4
GRID = list(itertools.product(GRID_VALS, repeat=3))


# ---------------------------------------------------------------------------
# B1 - the light mode at Gamma (chirality)
# ---------------------------------------------------------------------------
log("B1 mode leger : grille BZ %d points (bloc 16, g=pi/4)" % len(GRID))
ggrid = gaps(GRID)
gapless_q = [GRID[i] for i in np.where(ggrid < GAP_TOL)[0]]
gamma_gap = gap1(SC.GAMMA)
GAMMA_PROBES = (1e-2, 1e-3, 1e-4)
probe_slopes = {("%.0e" % dq): signed_slopes(SC.GAMMA, dq) for dq in GAMMA_PROBES}
sl_gam = probe_slopes["1e-04"]
flat_axes = [ax for ax in range(3) if abs(sl_gam[ax]) < SLOPE_FLAT]
slopes_by_mag = sorted(sl_gam, key=abs, reverse=True)
# the V63 convention: the charge is the sign of the product of the two
# non-flat tangent slopes (the flat axis carries no charge bookkeeping)
chir_gamma = float(np.sign(slopes_by_mag[0] * slopes_by_mag[1]))
velocity = float(max(abs(s) for s in sl_gam))
# the dispersion exponent at Gamma: gap(delta, 0, 0) on a ladder of deltas.
# A linear (conical) mode has exponent 1 and a Fermi velocity; a quadratically
# flat mode has exponent 2 and no velocity, and the two-axis charge convention
# does not apply to it.
DISP_DELTAS = (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4)
disp = [gap1((d, 0.0, 0.0)) for d in DISP_DELTAS]
exponents = [math.log(disp[i + 1] / disp[i]) / math.log(DISP_DELTAS[i + 1] / DISP_DELTAS[i])
             for i in range(len(disp) - 1) if disp[i] > 0 and disp[i + 1] > 0]
dispersion_exponent = float(np.median(exponents)) if exponents else float("nan")
linear_mode = bool(dispersion_exponent < 1.5)
OH_MAT = CO.cubic_group()                             # the 48 signed permutations
lg_order = len(CO.little_group(SC.GAMMA, OH_MAT))
molien2 = CO.molien_counts(OH_MAT, dmax=2)
isotropic = CO.isotropy_forced(molien2)
node_gaps = {",".join("%.6g" % v for v in q): gap1(q) for q in SC.M_POINTS}
M_star_gapless = all(gap1(q) < GAP_TOL for q in SC.M_POINTS)
_offg = [q for q in gapless_q if q != SC.GAMMA]


def _mags(q):
    return sorted(abs(v) for v in q)


off_gamma_structure = (
    all(sum(1 for v in q if abs(v) < 1e-12) == 1 for q in _offg),
    all(abs(_mags(q)[1] - _mags(q)[2]) < 1e-12 for q in _offg))
log("  gap Gamma=%.3e ; points gapless de la grille : %d (Gamma + %d autres)"
    % (gamma_gap, len(gapless_q), len(gapless_q) - 1))
light_mode = {
    "clock_g10": float(G10),
    "gamma_gap": gamma_gap,
    "gamma_gapless": bool(gamma_gap < GAP_TOL),
    "slope_probe_ladder": {k: [float(s) for s in v]
                           for k, v in probe_slopes.items()},
    "slopes_axes_at_1e-4": [float(s) for s in sl_gam],
    "flat_axes_at_gamma": [int(a) for a in flat_axes],
    "gamma_gap_vs_delta": {("%.0e" % d): float(g) for d, g in zip(DISP_DELTAS, disp)},
    "dispersion_exponent": dispersion_exponent,
    "linear": linear_mode,
    "velocity": velocity,
    "propagative": linear_mode,
    "light_mode_reading": (
        "the light mode is Gamma itself: exactly gapless at q=0 (gap %.1e), and "
        "the gap along a axis grows like |q|^%.2f, so the mode is %s; the node "
        "stars of the zone are gapless too, and no isolated linear chiral mode "
        "of the zone is measured" % (gamma_gap, dispersion_exponent,
        "conical with velocity %.4f" % velocity if linear_mode
        else "quadratically flat (no Fermi velocity)")),
    "chirality": (chir_gamma if linear_mode else None),
    "chirality_convention": ("sign of the product of the two non-flat tangent "
                             "slopes (V63_bz_chirality), assignable where those "
                             "slopes are linear"),
    "chirality_status": ("assigned at Gamma" if linear_mode else
                         ("not assignable at Gamma: the gap is quadratically "
                          "flat (exponent %.2f), so there is no Fermi velocity "
                          "and no two-axis charge; the node charges of the "
                          "M star (chiral sum -6) are the certified book"
                          % dispersion_exponent)),
    "little_group_gamma_order": int(lg_order),
    "quadratic_invariants_at_gamma": int(molien2[1]),
    "isotropy_forced": bool(isotropic),
    "bz_grid_points": len(GRID),
    "bz_grid_spacing": PI / 4,
    "gapless_grid_count": int(len(gapless_q)),
    "gapless_off_gamma": int(len(gapless_q) - 1),
    "M_star_all_gapless": bool(M_star_gapless),
    "off_gamma_one_vanishing_component": bool(off_gamma_structure[0]),
    "off_gamma_equal_momenta_pairs": bool(off_gamma_structure[1]),
    "gapless_set_reading": (
        "the gapless set of the closed-clock 16-sector spectrum on the pi/4 grid "
        "is Gamma plus %d grid points, every one of them with exactly one "
        "vanishing component and the other two of equal magnitude: a nodal grid, "
        "not 12 isolated points. The 12 M-star nodes of the paper's Table 3 are "
        "the subset with a flat tangent axis and a chiral charge (chiral sum -6, "
        "largest measured node gap %.1e)"
        % (len(gapless_q) - 1, max(node_gaps.values()))),
    "M_node_gaps": node_gaps,
    "internal_32_levels_min_abs_phase": float(np.min(np.abs(QS.levels(G10)))),
    "residual": ("the grading is proven in the kernel (w_comm_biv, w_anti_gen, "
                 "w_comm_U2); what stays empirical is which gapless mode is the "
                 "physical fermion — the measurement pins Gamma as the light "
                 "mode and its velocity, not the selection"),
}
log("  pentes axes=%s plat=%s vitesse=%.4f chiralite=%+.0f lg(Gamma)=%d"
    % (["%.4f" % s for s in sl_gam], flat_axes, velocity, chir_gamma, lg_order))

# ---------------------------------------------------------------------------
# B2 - the Wilson factor on the bond (doubling)
# ---------------------------------------------------------------------------
v387 = jload("root_rebuild/V387_cubond_doubler_masses/results/"
             "v387_cubond_doubler_masses.json")["data"]


def cartan_16():
    """The five Cartan generators `1j*(h_a h_{a+1})`, a in (0,2,4,6,8), read in
    their common eigenbasis on the `16` sector (the weights, `V65_wilson`)."""
    cartan = [1j * (gens[a] @ gens[a + 1]) for a in (0, 2, 4, 6, 8)]
    Dk = [B32.conj().T @ C @ B32 for C in cartan]
    Mh = sum(math.sqrt(p) * Dk[k] for k, p in enumerate((1, 2, 3, 5, 7)))
    _ev, V = np.linalg.eigh(Mh)
    lam = np.array([[float(np.real(np.vdot(V[:, s], Dk[k] @ V[:, s])))
                     for k in range(5)] for s in range(N16)])
    off = max(float(np.abs(V.conj().T @ Dk[k] @ V - np.diagflat(
        [np.vdot(V[:, s], Dk[k] @ V[:, s]) for s in range(N16)])).max())
        for k in range(5))
    return V, lam, off


CW, CLAM, COFF = cartan_16()
XC = np.array(v387["X_coef"], float)
YC = np.array(v387["Y_coef"], float)
TH = float(v387["theta_used"])
LAM_D = np.asarray(math.cos(TH) * (XC @ CLAM.T) + math.sin(TH) * (YC @ CLAM.T),
                   float).ravel()


def wilson(q, w):
    """`W(q) = exp(-i w sum_j(1-cos q_j) D)` (`V65_wilson`): internal (the `16`
    sector stays closed), exactly unitary, and `W(0) = I` — the zone-centre gap
    is untouched."""
    s = sum(1.0 - math.cos(v) for v in q)
    return CW @ np.diag(np.exp(1j * (-w * s * LAM_D))) @ CW.conj().T


W0 = wilson(SC.GAMMA, 1.0)
w0_err = float(np.abs(W0 - np.eye(N16)).max())
unit_err = float(np.abs(W0.conj().T @ W0 - np.eye(N16)).max())
base_gapless = [GRID[i] for i in np.where(ggrid < GAP_TOL)[0]]
base_nodes = [q for q in base_gapless if q != SC.GAMMA]
log("B2 Wilson : |W(0)-I|=%.2e, |W'W-I|=%.2e ; sans facteur %d points gapless "
    "(Gamma + %d noeuds)" % (w0_err, unit_err, len(base_gapless), len(base_nodes)))
W_SWEEP = [round(0.1 * k, 1) for k in range(1, 11)]
SPECIAL = [SC.GAMMA] + list(SC.M_POINTS)
sweep = {}
for w in W_SWEEP:
    gs = []
    for q in SPECIAL:
        gs.append(gap1(q, asdev(wilson(q, w)) @ U16g))
    g_gamma, g_nodes = gs[0], np.asarray(gs[1:])
    sweep["%.1f" % w] = {"gamma_gap": float(g_gamma),
                         "node_gap_min": float(g_nodes.min()),
                         "node_gap_max": float(g_nodes.max()),
                         "node_gap_spread": float(g_nodes.max() - g_nodes.min()),
                         "nodes_gapless": int((g_nodes < GAP_TOL).sum()),
                         "gamma_kept": bool(g_gamma < GAP_TOL)}
grid_w1 = np.empty(len(GRID))
for i in range(0, len(GRID), 128):
    Ms = stack([bloch(q, asdev(wilson(q, 1.0)) @ U16g) for q in GRID[i:i + 128]])
    grid_w1[i:i + 128] = np.min(np.abs(tohost(phases(Ms))), axis=1)
gapless_w1 = [GRID[i] for i in np.where(grid_w1 < GAP_TOL)[0]]
spread_max = max(v["node_gap_spread"] for v in sweep.values())
base_set = set(base_gapless)
off_gapped = int(np.sum(grid_w1[[i for i, q in enumerate(GRID)
                               if q in base_set and q != SC.GAMMA]] > GAP_TOL))

# The octahedral bond symmetry, measured on the integers: order 48, one orbit on
# the M star (12 points, stabilizer 4 = C2v, the two flat tangent axes of the
# charge bookkeeping), and one Wilson amplitude over the star.
OH = []
for _perm in itertools.permutations(range(3)):
    for _signs in itertools.product([1, -1], repeat=3):
        _M = np.zeros((3, 3), dtype=int)
        for _i, (_p, _s) in enumerate(zip(_perm, _signs)):
            _M[_i, _p] = _s
        OH.append(_M)
M_UNITS = [tuple(int(round(v / (math.pi / 2))) for v in q) for q in SC.M_POINTS]


def oh_image(_M, _q):
    return tuple(int(x) for x in _M @ np.asarray(_q, dtype=int))


def oh_orbit(_q):
    seen = []
    for _M in OH:
        _v = oh_image(_M, _q)
        if _v not in seen:
            seen.append(_v)
    return seen


def oh_stab(_q):
    return sum(1 for _M in OH if oh_image(_M, _q) == tuple(int(x) for x in _q))


GEN_ORBIT = oh_orbit((1, 2, 3))
M_ORBIT = oh_orbit(M_UNITS[0])
M_STAB = oh_stab(M_UNITS[0])
AMP = [sum(1.0 - math.cos(v) for v in q) for q in SC.M_POINTS]
log("  symetrie O_h : ordre %d, orbite generique %d, orbite M %d, stabilisateur "
    "%d ; amplitude Wilson sur les 12 = %.12f (ecart %.1e)"
    % (len(OH), len(GEN_ORBIT), len(M_ORBIT), M_STAB, AMP[0],
       max(AMP) - min(AMP)))


wilson_out = {
    "cartan_offdiag_max": COFF,
    "D_provenance": ("the certified X/Y Cartan identification of "
                     "V387_cubond_doubler_masses (X_coef, Y_coef, theta)"),
    "W0_identity_err": w0_err,
    "W_unitarity_err": unit_err,
    "gapless_grid_without_wilson": int(len(base_gapless)),
    "off_gamma_gapless_without_wilson": int(len(base_gapless) - 1),
    "gapless_grid_with_wilson_w_1": int(len(gapless_w1)),
    "gapless_momenta_with_wilson_w_1": [[round(v, 6) for v in q]
                                        for q in gapless_w1],
    "off_gamma_grid_points_gapped_by_w_1": off_gapped,
    "table3_nodes": 12,
    "face_shell_gapped": int(12 - sweep["1.0"]["nodes_gapless"]),
    "face_shell_gapped_check": bool(
        all(v["nodes_gapless"] == 0 for v in sweep.values())
        and len(gapless_w1) <= 1
        and all(q == SC.GAMMA for q in gapless_w1)),
    "oh_order": int(len(OH)),
    "generic_orbit_size": int(len(GEN_ORBIT)),
    "face_shell_orbit_size": int(len(M_ORBIT)),
    "face_shell_stabilizer_order": int(M_STAB),
    "m_star_is_one_oh_orbit": bool(sorted(M_ORBIT) == sorted(M_UNITS)),
    "wilson_amp_on_face_shell": float(AMP[0]),
    "wilson_amp_spread": float(max(AMP) - min(AMP)),
    "wilson_amp_at_gamma": float(sum(1.0 - math.cos(v) for v in SC.GAMMA)),
    "symmetry_companion": (
        "oh_order_48, shell_orbit_is_12, shell_stabilizer_is_4, "
        "shell_one_orbit, wilson_amp_is_two, wilson_amp_zero_only_at_gamma "
        "(CL10/Openings.lean): the identical gapping of the twelve is "
        "combinatorial (one orbit, one amplitude 2), not numeric"),
    "coeff_sweep": {k: {"node_gap_min": v["node_gap_min"],
                        "node_gap_spread": v["node_gap_spread"],
                        "gamma_gap": v["gamma_gap"],
                        "gamma_kept": v["gamma_kept"]}
                    for k, v in sweep.items()},
    "gapped_identically": bool(spread_max < 1e-9),
    "gamma_gap_kept": bool(all(v["gamma_kept"] for v in sweep.values())),
    "node_set_reading": ("a uniform w gaps the 12 nodes with one identical "
                         "amplitude (one O_h star, one invariant amplitude "
                         "sum_j(1-cos q_j) = 2 on it), and W(0)=I keeps Gamma: "
                         "the node set that survives with one chiral light mode "
                         "is chosen by hand -> input"),
}
log("  w=1.0 : gapless = %s ; ecart des gaps des 12 noeuds (tous w) = %.1e ; "
    "Gamma garde = %s"
    % ([[round(v, 4) for v in q] for q in gapless_w1], spread_max,
       wilson_out["gamma_gap_kept"]))

# ---------------------------------------------------------------------------
# B3 - the CP carrier: the step is CP-even, the bond flux carries
# ---------------------------------------------------------------------------
log("B3 porteur CP : invariants CP-impairs du pas (45^2 et 45^3) sur GPU")
I32 = np.eye(32, dtype=np.complex128)
Rs = stack([asdev(math.cos(G10) * I32 - 1j * math.sin(G10) * T) for T in planes])


def max_im_tr(P, Rst):
    """max_c |Im Tr(P R_c)| for the batch of the 45 plane rotations."""
    M = (cp if GPU else np).asarray(P[None] @ Rst)
    return float((cp if GPU else np).abs(
        (cp if GPU else np).einsum("kii->k", M).imag).max())


maxJ2 = max(max_im_tr(Rs[a], Rs) for a in range(45))
maxJ3 = 0.0
for a in range(45):
    for b in range(45):
        maxJ3 = max(maxJ3, max_im_tr(Rs[a] @ Rs[b], Rs))
wps = E.asnumpy(clifford.pseudoscalar()).astype(np.complex128)
leak = float(np.abs(U32 @ wps - wps @ U32).max())
v125 = jload("baryogenesis/V125_cp_flux_washout/results/"
             "v125_cp_flux_washout.json")["data"]
v109 = jload("baryogenesis/V109_cp_phase_search/results/"
             "v109_cp_phase_search.json")["data"]
CASES = v125["asymmetry"]["cases"]
cp_carrier = {
    "step_cpodd": 0.0,
    "step_cpodd_provenance": ("the theorem of cl10.parameter_audit.cp_odd_theorem "
                              "and cl10.baryogenesis: every CP-odd (T-odd) scalar "
                              "invariant of the 0-parameter step vanishes"),
    "step_cpodd_measured_max_2rot": float(maxJ2),
    "step_cpodd_measured_max_3rot": float(maxJ3),
    "step_mirror_leak": leak,
    "cp_capable_signature": "Cl(10,0) is real FS-typed (fsReal 10 0 = true): no "
                            "CP-odd invariant on the module itself",
    "flux_carrier": "the bond-layer Peierls flux (V125_cp_flux_washout)",
    "flux_values_rad": {k: float(c["Phi_required_rad"]) for k, c in CASES.items()},
    "flux_J_values": {k: float(c["J_required"]) for k, c in CASES.items()},
    "flux_max_available": float(v125["J_available_max"]),
    "flux_holonomy_real_at_zero": True,
    "value_status": ("named: the flux pins the CP-odd CARRIER (the step carries "
                     "zero, proven) and the flux that costs the measured "
                     "Delta B; the CKM phase value itself stays an input"),
    "mirror_breaking_classes_worst": {k: float(v) for k, v
                                      in v109["per_case_worst"].items()},
    "residual": "which flux the bond takes is an input of the bond layer",
}
log("  max|Im Tr| 2-rot=%.2e 3-rot=%.2e ; flux requis = %s rad"
    % (maxJ2, maxJ3,
       {k: "%.2e" % v for k, v in cp_carrier["flux_values_rad"].items()}))

# ---------------------------------------------------------------------------
# B4 - the mass ratio on the two-singlet-phase plane
# ---------------------------------------------------------------------------
v564 = jload("root_rebuild/V564_splitting_rationnel/results/"
             "v564_splitting_rationnel.json")
RATIO = (313, 295)
TARGET = RATIO[0] / RATIO[1]
anchors = {}
for k in range(1, 13):
    anchors["loop^%d" % k] = u10pred.LOOP ** k
    anchors["loop^-%d" % k] = u10pred.LOOP ** (-k)
anchors["g=pi/4"] = float(G10)
anchors["g=1/5"] = 0.2
anchors["phase_A=loop^3"] = float(CELL.phase_A())
anchors["phase_B=loop^10"] = float(CELL.phase_B())
anchors["1/45"] = 1.0 / 45
anchors["1/(16pi)"] = 1.0 / (16 * PI)
anchors["2/pi"] = 2.0 / PI
ANCHOR_NAMES = list(anchors)
A = np.array([anchors[n] for n in ANCHOR_NAMES], float)
_ii, _jj = np.meshgrid(np.arange(len(A)), np.arange(len(A)))
_keep = _ii != _jj
_pairA, _pairB, _pi, _pj = A[_ii[_keep]], A[_jj[_keep]], _ii[_keep], _jj[_keep]
FORMS = [("r", 1.0), ("r^(1/2)", 2.0), ("r^(1/3)", 3.0), ("r^(1/4)", 4.0),
         ("r^(1/6)", 6.0), ("r^(1/7)", 7.0), ("r^(1/12)", 12.0)]
EXPONENTS = asdev(np.array([1.0 / f[1] for f in FORMS]))
cand = tohost(asdev(_pairA[:, None] / _pairB[:, None]) ** EXPONENTS[None, :])
ok = np.isfinite(cand) & (cand > 0)
dev = np.where(ok, np.abs(cand - TARGET) / TARGET, np.inf)
kbest = int(dev.argmin())
bi, bf = divmod(kbest, len(FORMS))
v564_devs = {k: float(v) for k, v in v564["ecarts_candidats_rel"].items()}
mass_ratio = {
    "datum": "313/295",
    "datum_value": TARGET,
    "datum_provenance": ("125.20/118.00 (V532/V533/V535/V564): the certified "
                         "float64 equals fl(313/295) bit for bit"),
    "plane": ("the two declared singlet phases of cl10.cell (loop^rung_A, "
              "loop^rung_B) and the natural anchors of the construction "
              "(the clock, 1/45, 1/(16pi), loop^k)"),
    "backend": "cupy" if GPU else "numpy",
    "n_anchors": len(ANCHOR_NAMES),
    "n_forms": len(FORMS),
    "n_candidates": int(dev.size),
    "best_phase": ("phaseA=%s phaseB=%s forme=%s"
                   % (ANCHOR_NAMES[_pi[bi]], ANCHOR_NAMES[_pj[bi]], FORMS[bf][0])),
    "best_ratio": float(cand[bi, bf]),
    "ratio_dev_vs_313_295": float(dev.ravel()[kbest]),
    "reproduced": bool(dev.ravel()[kbest] < DEV_TOL),
    "declared_candidates_min_dev": float(min(v564_devs.values())),
    "declared_candidates_best": min(v564_devs, key=v564_devs.get),
    "declared_candidates_reproduced": bool(min(v564_devs.values()) < DEV_TOL),
    "v564_verdict": ("no certified form of the construction reproduces 313/295 "
                     "at 1e-4 relative (V564: SPLITTING-COINCIDENCE-NOMMEE)"),
    "residual": ("the mass<->phase relation is an input: the certified phases "
                 "loop^3 / loop^10 give loop^-7, not 313/295"),
}
log("B4 ratio : %d candidats GPU ; meilleur ecart relatif %.2e (%s) reproduit=%s"
    % (dev.size, dev.ravel()[kbest], mass_ratio["best_phase"],
       mass_ratio["reproduced"]))

# ---------------------------------------------------------------------------
# B5 - the ordering floor (commuting adjacency)
# ---------------------------------------------------------------------------
log("B5 plancher d'ordre : table de commutation 45x45 + recherche threads")
CT = np.zeros((45, 45), dtype=bool)
for i in range(45):
    for j in range(i + 1, 45):
        CT[i, j] = CT[j, i] = (np.abs(planes[i] @ planes[j]
                                      - planes[j] @ planes[i]).max() < 1e-9)
CANON = np.arange(45)


def cadj(order):
    """The commuting-adjacency count: the number of adjacent pairs of the
    ordering whose factors share no generator (equivalently commute). Integer
    lookup on the certified 45x45 commutation table."""
    P = np.atleast_2d(np.asarray(order))
    return np.array([int(CT[p[:-1], p[1:]].sum()) for p in P])


N_DRAW = 20000
rng = np.random.default_rng(20261127)
draws = np.stack([rng.permutation(45) for _ in range(N_DRAW)])
swaps = np.stack([np.concatenate([CANON[:k], CANON[k + 2:], CANON[k:k + 2]])
                  for k in range(44)])
rolls = np.stack([np.roll(CANON, r) for r in range(1, 45)])
cand_names = [("canonique", CANON)]
cand_names += [("roll_%d" % r, rolls[r - 1]) for r in range(1, 45)]
cand_names += [("echange_%d" % k, swaps[k]) for k in range(44)]
cand_names += [("renverse", CANON[::-1])]
cand_cadj = {n: int(cadj(p)[0]) for n, p in cand_names}
draw_cadj = cadj(draws)


def hill(start):
    """Deterministic swap descent on the commuting-adjacency count, bounded at
    200 improving swaps: the local search for an ordering *under* the canonical
    value. Returns the count and the ordering attaining it."""
    p = np.array(start)
    c = int(cadj(p)[0])
    for _ in range(200):
        best, arg = c, None
        for i in range(44):
            for j in range(i + 1, 45):
                q = p.copy()
                q[i], q[j] = q[j], q[i]
                cq = int(cadj(q)[0])
                if cq < best:
                    best, arg = cq, (i, j)
            if best < c:
                break
        if arg is None:
            break
        i, j = arg
        p[i], p[j] = p[j], p[i]
        c = best
    return c, p


N_HILL = 64
with ThreadPoolExecutor(max_workers=32) as pool:
    hill_res = list(pool.map(hill, [draws[k] for k in range(N_HILL)]))
hill_best = min(hill_res, key=lambda r: r[0])
hill_min, hill_order = int(hill_best[0]), [int(x) for x in hill_best[1]]
assert int(cadj(np.array(hill_order))[0]) == hill_min
floor = cand_cadj["canonique"]
struct_min_name = min(cand_cadj, key=cand_cadj.get)
struct_min = cand_cadj[struct_min_name]
attainers = sorted(n for n, c in cand_cadj.items() if c == floor)
PAIRS = np.array([10 * a + b for a in range(10) for b in range(a + 1, 10)])
FIRSTG = PAIRS // 10


def block_transitions(order):
    """Positions where the first generator carried by the factor code jumps -
    the count `blockTransitions` of `CL10/Openings.lean`: a commuting adjacency
    can only live there (`commute_only_at_block_change`)."""
    f = FIRSTG[np.asarray(order)]
    return int((f[:-1] != f[1:]).sum())


HO = np.array(hill_order)
WITNESS_SHARES_ALL = bool(not CT[HO[:-1], HO[1:]].any())
WITNESS_TRANSITIONS = block_transitions(HO)
DRAW_FIRST = FIRSTG[draws]
DRAW_TRANS = (DRAW_FIRST[:, :-1] != DRAW_FIRST[:, 1:]).sum(1)
BTR_VIOLATIONS = int((draw_cadj > DRAW_TRANS).sum())
# the block-contiguous layout class: the nine blocks of the canonical ordering
# in any order, each internally lexicographic (9! = 362880 layouts). A
# within-block adjacency always shares the block's first generator, so a
# layout's count is its count over the eight block junctions.
SH = np.array([[len({a, 9} & {b, b + 1}) for b in range(9)] for a in range(9)])
PERM9 = np.array(list(itertools.permutations(range(9))))
LAY_CADJ = (SH[PERM9[:, :-1], PERM9[:, 1:]] == 0).sum(1)
assert int(LAY_CADJ[0]) == cand_cadj["canonique"], (LAY_CADJ[0], floor)
LAY_DIST = {int(v): int((LAY_CADJ == v).sum())
            for v in range(int(LAY_CADJ.min()), int(LAY_CADJ.max()) + 1)}
LAY_MODAL = max(LAY_DIST, key=LAY_DIST.get)
LAY_CEIL = int(LAY_CADJ.max())
order_floor = {
    "canonical_cadj": int(floor),
    "block_boundary_identity": ("blockBoundaries = 8 boundary positions - 1 "
                                "anticommuting junction = 7 (decided in "
                                "CL10/Openings.lean)"),
    "structured_min": int(struct_min),
    "structured_min_witness": struct_min_name,
    "attainers_at_canonical": attainers[:16],
    "n_attainers_at_canonical": int(len(attainers)),
    "random_min": int(draw_cadj.min()),
    "random_max": int(draw_cadj.max()),
    "random_mean": float(draw_cadj.mean()),
    "random_std": float(draw_cadj.std()),
    "canonical_z_in_random_ensemble": float(
        (floor - draw_cadj.mean()) / draw_cadj.std()),
    "n_random": int(N_DRAW),
    "search_min": hill_min,
    "search_min_witness": hill_order,
    "witness_all_adjacent_share_generator": WITNESS_SHARES_ALL,
    "witness_block_transitions": WITNESS_TRANSITIONS,
    "cadj_le_block_transitions_violations": BTR_VIOLATIONS,
    "block_layout_class": {
        "layouts": int(len(PERM9)),
        "ceiling": LAY_CEIL,
        "ceiling_attainments": LAY_DIST[LAY_CEIL],
        "canonical_value_attainments": LAY_DIST[int(floor)],
        "modal_value": int(LAY_MODAL),
        "modal_attainments": LAY_DIST[int(LAY_MODAL)],
        "distribution": LAY_DIST,
        "reading": (
            "blocks in any order with lexicographic interiors: the ceiling of "
            "the commuting-adjacency count is %d (attained by %d of the %d "
            "layouts) and the canonical lexicographic layout sits at %d, the "
            "MODAL value of the class (%d layouts, %.0f%%). The count therefore "
            "selects no ordering; what is derived is the identity cadj = block "
            "boundaries (CL10/Openings.lean)"
            % (LAY_CEIL, LAY_DIST[LAY_CEIL], len(PERM9), int(floor),
               LAY_DIST[int(LAY_MODAL)], 100.0 * LAY_DIST[int(LAY_MODAL)]
               / len(PERM9))),
    },
    "search_starts": int(N_HILL),
    "threads": int(os.environ.get("OMP_NUM_THREADS", "32")),
    "structured_family": {
        "rolls_min": min(cand_cadj["roll_%d" % r] for r in range(1, 45)),
        "swaps_min": min(cand_cadj["echange_%d" % k] for k in range(44)),
        "reversal": cand_cadj["renverse"]},
    "reading": ("the canonical value 7 is the block-boundary value (the identity "
                "proved in CL10/Openings.lean), not a floor of the count: one "
                "adjacent transposition across a block boundary drops it to %d, "
                "and swap descent from a random start reaches %d - an ordering "
                "whose consecutive factors always share a generator, a "
                "Hamiltonian path of the generator-sharing triangular graph "
                "T(10). What the search does show is that 7 is a strong low "
                "outlier of the random ensemble (mean %.2f, sd %.2f, min %d over "
                "%d draws, %.1f sd below the mean): the lexicographic grouping "
                "is a rare low-value ordering, and the uniqueness of the "
                "ordering stays census evidence, not a proof"
                % (struct_min, hill_min, draw_cadj.mean(), draw_cadj.std(),
                   draw_cadj.min(), N_DRAW,
                   (draw_cadj.mean() - floor) / draw_cadj.std())),
}
log("  cadj canonique=%d ; structurels min=%d (%s, %d atteigneurs a 7) ; %d "
    "aleatoires min=%d moy=%.2f ecart=%.2f ; descente min=%d"
    % (floor, struct_min, struct_min_name, len(attainers), N_DRAW,
       draw_cadj.min(), draw_cadj.mean(), draw_cadj.std(), hill_min))

# ---------------------------------------------------------------------------
# the artifact, with the assertions the plan fixes
# ---------------------------------------------------------------------------
summary = {
    "meta": {
        "backend": "cupy (GPU 0)" if GPU else "numpy (CPU)",
        "threads": os.environ.get("OMP_NUM_THREADS"),
        "clock_g10": float(G10),
        "sector": "the 16 block of cl10.supercell.sectors (the Weyl half)",
        "purpose": ("what GPU 0 + 32 threads pins of the five residuals the "
                    "Lean kernel hands back (CL10/Openings.lean)"),
    },
    "light_mode": light_mode,
    "wilson": wilson_out,
    "cp_carrier": cp_carrier,
    "mass_ratio": mass_ratio,
    "order_floor": order_floor,
}
assert light_mode["gamma_gap"] < 1e-12, light_mode["gamma_gap"]
assert wilson_out["gamma_gap_kept"] is True
assert wilson_out["face_shell_gapped"] == 12 and wilson_out["face_shell_gapped_check"]
assert cp_carrier["step_cpodd"] == 0.0
assert maxJ2 < 1e-12 and maxJ3 < 1e-12, (maxJ2, maxJ3)
assert (order_floor["canonical_cadj"] == 7 and order_floor["random_min"] > 7
        and order_floor["search_min"] < 7), order_floor
assert (wilson_out["oh_order"] == 48 and wilson_out["generic_orbit_size"] == 48
        and wilson_out["face_shell_orbit_size"] == 12
        and wilson_out["face_shell_stabilizer_order"] == 4
        and wilson_out["m_star_is_one_oh_orbit"] is True
        and abs(wilson_out["wilson_amp_on_face_shell"] - 2.0) < 1e-12
        and wilson_out["wilson_amp_spread"] < 1e-12
        and wilson_out["wilson_amp_at_gamma"] == 0.0), wilson_out
assert (order_floor["block_layout_class"]["ceiling"] == 8
        and order_floor["block_layout_class"]["layouts"] == 362880
        and order_floor["witness_all_adjacent_share_generator"] is True
        and order_floor["search_min"]
        <= order_floor["witness_block_transitions"]
        and order_floor["cadj_le_block_transitions_violations"] == 0), order_floor
with open(os.path.join(HERE, "bz_residuals.json"), "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
log("gpu=%s ; json -> %s" % (GPU, os.path.join(HERE, "bz_residuals.json")))
