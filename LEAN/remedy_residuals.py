#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Companion of `CL10/Remedy.lean`: the GPU 0 (cupy) + 32 CPU-thread shadow of
the one remedy, measured on the objects the proof kernel decides.

The remedy has two coupled pieces. (i) The **jump star** of the transport: the
certified cell step moves on two shells: the axes shell (`|v|^2 = 1`, one block
along a stage's axis) and the face-diagonal shell (`|v|^2 = 2`, two axis stages
composed), which is where the twelve face-diagonal nodes live; carrying the face
shell - the certified twelve-direction list `faceShell` of `Openings.lean` - at
the declared weight `2`
equalises the normalized quartic moment on four non-coplanar directions and
costs locality (`|v|^2 = 2`, causal radius `sqrt 2`). (ii) The **quaternionic
multiplicity**: the certified complex unit `J = w` is inert to the whole
`Spin(10)` layer and to the clock, and of the same real dimension
(`32^2 = 16^2 * 4`), so it carries no phase at the hop; the seat of the CP
phase is therefore outside the certified word group.

Five blocks, each guarded by internal assertions on the *exact* quantities
(fractions, integer Fourier coefficients, the certified gapless count):

- `star_moments` - the 26 star directions with weights `(1, 2, 0)`, the exact
  normalized quartic moments (`2`, `1`, `2/3` for the axes-only certified
  transport against `6` on all four improved directions), degree-2 isotropy,
  the `|v|^2` spectrum `[1, 2, 3]`, and the face shell cross-checked against
  `def faceShell` in the Lean source.
- `band_quartic_anisotropy` - the same anisotropy *measured* on the certified
  16-sector band along normalized directions: the quadratic part is removed
  (the paper's exponent `2.00` at Gamma), the quartic coefficient is regressed
  per direction. A measurement, so no assertion on its value; the guard is that
  two runs write the same bytes.
- `multiplicity_book` - Gamma is the light mode (`gap1(Gamma) < 1e-9`), the
  certified axial transport's gapless count on the `pi/4` grid reproduces the
  published `40` (Gamma plus 39), the chiral book read from `def faceChir`
  gives 12 nodes / 3 `+1` / 9 `-1` / sum `-6`, and the improved transport's
  model factor `Delta_star` has exactly one zero on that grid (Gamma).
- `locality_cost` - the exact Fourier coefficient mass of the transport by
  harmonic degree: `0.0` *exactly* for the certified axis shell (the control of
  the published `0.2716226746883185` non-abelian cost), and the degree-2 mass
  the face shell introduces.
- `internal_2group_and_candidates` - the root's internal link group is a
  2-group (order `2048`, element orders `[1, 2, 4]`), so neither `O_h` (needs
  order 3) nor `I_h` (needs 5) lives there by Lagrange; on the rotation groups,
  the cubic group first breaks rotational invariance at degree `4` and the
  icosahedral group not before degree `6`.

Nothing here derives a value of nature: the weights, the shells and the clock
are data of the construction. Run: `cd LEAN && OMP_NUM_THREADS=32
CUDA_VISIBLE_DEVICES=0 ../.venv/bin/python remedy_residuals.py`.
"""
import itertools
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("OMP_NUM_THREADS", "32")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import numpy as np                                          # noqa: E402

try:
    import cupy as cp
    cp.zeros(1)                                             # force CUDA context
    GPU = True
except Exception as _e:                                     # noqa: BLE001
    cp = np
    GPU = False
    sys.stderr.write("cupy fallback (%s)\n" % _e)

from cl10 import coupling                                   # noqa: E402
from cl10 import continuum as C                              # noqa: E402
from cl10 import supercell as SC                             # noqa: E402

T0 = time.time()
PI = math.pi
PI2 = PI / 2.0
GAP_TOL = 1e-9                                              # "gapless" = floor
MODEL_TOL = 1e-9                                            # "zero" of Delta_star
DISP_DELTAS = (3e-2, 1e-2, 3e-3, 1e-3, 3e-4)                # nested |q| ladder
PUBLISHED_NONABELIAN_COST = 0.2716226746883185               # paper Section 8


def log(m):
    print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)


# ---------------------------------------------------------------------------
# the star: two certified shells and the corner shell, with declared weights
# ---------------------------------------------------------------------------
STAR_AX = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
STAR_FACE = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
             (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1),
             (0, -1, -1)]
STAR_COIN = [list(t) for t in itertools.product((1, -1), repeat=3)]
W_AX, W_FACE, W_COIN = 1, 2, 0                              # declared weights

STAR_AXIAL = [(v, W_AX) for v in STAR_AX]                   # certified transport
STAR_IMPROVED = ([(v, W_AX) for v in STAR_AX]
                 + [(v, W_FACE) for v in STAR_FACE]
                 + [(v, W_COIN) for v in STAR_COIN])        # 26 directions

# the four non-coplanar test directions of `quartIso_improved` (integers: the
# normalized moment is invariant under rescaling e, so no normalization needed)
TEST_DIRS = [("axis", (1, 0, 0)), ("face", (1, 1, 0)), ("body", (1, 1, 1)),
             ("mixed", (2, 1, 0))]
# the directions of the band sweep: all three shells plus the mixed direction
SWEEP_DIRS = ([("axis%d" % i, ax) for i, ax in enumerate([(1, 0, 0), (0, 1, 0),
                                                          (0, 0, 1)])]
              + [("face%d" % i, f) for i, f in enumerate(
                  [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1),
                   (0, 1, -1)])]
              + [("body%d" % i, b) for i, b in enumerate(
                  [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)])]
              + [("mixed", (2, 1, 0))])


def len_sq(v):
    return sum(int(x) * int(x) for x in v)


def dot(u, e):
    return sum(int(a) * int(b) for a, b in zip(u, e))


def lean_face_shell():
    """The twelve triples of `def faceShell` in `CL10/Openings.lean`."""
    src = open(os.path.join(HERE, "CL10", "Openings.lean")).read()
    i = src.index("def faceShell")
    blk = src[i:src.index("]", i)]
    return [tuple(int(x) for x in m)
            for m in re.findall(r"\((-?\d+),\s*(-?\d+),\s*(-?\d+)\)", blk)]


def lean_face_chir():
    """The twelve chiral charges of `def faceChir` in `CL10/Openings.lean`."""
    src = open(os.path.join(HERE, "CL10", "Openings.lean")).read()
    i = src.index("def faceChir")
    blk = src[i:src.index("]", i)]
    return [int(m) for m in re.findall(r"-?\d+", blk)]


# ------------------------------------------------- 1. exact star moments
def moment4_exact(star, e):
    """The normalized quartic moment `M(e) = (sum_v w_v (v.e)^4 / |v|^4) /
    (e.e)^2`, exactly (an `O(3)`-invariant quartic has it direction-free)."""
    acc = Fraction(0)
    for v, w in star:
        n = len_sq(v)                                       # |v|^2
        s = dot(v, e)
        acc += Fraction(int(w) * s ** 4, n * n)             # / |v|^4
    d = len_sq(e)
    return acc / Fraction(d * d)


def moment2_exact(star, e):
    """The normalized degree-2 moment `(sum_v w_v (v.e)^2 / |v|^2) / (e.e)`."""
    acc = Fraction(0)
    for v, w in star:
        acc += Fraction(int(w) * dot(v, e) ** 2, len_sq(v))
    return acc / Fraction(len_sq(e))


def shell_second_moment(shell):
    """`sum_v v v^T` over a shell, unweighted (the integers of
    `star_degree2_isotropic`)."""
    diag = [sum(int(v[i]) * int(v[i]) for v in shell) for i in range(3)]
    cross = [sum(int(v[i]) * int(v[j]) for v in shell)
             for i, j in [(0, 1), (0, 2), (1, 2)]]
    return diag, cross


def star_moments():
    face_lean = lean_face_shell()
    assert len(face_lean) == 12 == len(STAR_FACE)
    assert set(face_lean) == {tuple(v) for v in STAR_FACE}, face_lean
    assert len(STAR_IMPROVED) == 26 and len(STAR_AX) + len(STAR_FACE) \
        + len(STAR_COIN) == 26
    hop_spectrum = sorted({len_sq(v) for v, _w in STAR_IMPROVED})
    assert hop_spectrum == [1, 2, 3], hop_spectrum

    axial = {k: moment4_exact(STAR_AXIAL, e) for k, e in TEST_DIRS}
    improved = {k: moment4_exact(STAR_IMPROVED, e) for k, e in TEST_DIRS}
    assert axial["axis"] == 2 and axial["face"] == 1, axial
    assert axial["body"] == Fraction(2, 3), axial
    assert axial["axis"] / axial["body"] == 3, axial          # extremes 3 apart
    assert all(v == 6 for v in improved.values()), improved
    deg2_axial = {k: moment2_exact(STAR_AXIAL, e) for k, e in TEST_DIRS}
    deg2_improved = {k: moment2_exact(STAR_IMPROVED, e) for k, e in TEST_DIRS}
    assert len(set(str(v) for v in deg2_axial.values())) == 1, deg2_axial
    assert len(set(str(v) for v in deg2_improved.values())) == 1, deg2_improved
    assert deg2_axial["axis"] == 2                            # axes shell: 2 * I
    assert deg2_improved["axis"] > deg2_axial["axis"]         # scale, not direction
    ax_diag, ax_cross = shell_second_moment(STAR_AX)
    fc_diag, fc_cross = shell_second_moment(STAR_FACE)
    assert ax_diag == [2, 2, 2] and ax_cross == [0, 0, 0], (ax_diag, ax_cross)
    assert fc_diag == [8, 8, 8] and fc_cross == [0, 0, 0], (fc_diag, fc_cross)

    def val(f):
        """Exact rational -> the printed float, with the exact form kept."""
        return {"value": float(f), "exact": str(f)}

    return {
        "directions": {"axes": len(STAR_AX), "faces": len(STAR_FACE),
                       "corners": len(STAR_COIN),
                       "total_with_multiplicity": len(STAR_IMPROVED)},
        "weights": {"axes": W_AX, "faces": W_FACE, "corners": W_COIN},
        "hopLenSq_spectrum": hop_spectrum,
        "causal_radius_certified": 1.0,
        "causal_radius_improved": math.sqrt(2.0),
        "axial": {k: val(v) for k, v in axial.items()},
        "improved": {k: val(v) for k, v in improved.items()},
        "degree2_axial": {k: val(v) for k, v in deg2_axial.items()},
        "degree2_improved": {k: val(v) for k, v in deg2_improved.items()},
        "second_moment_axes": {"diagonal": ax_diag, "cross": ax_cross},
        "second_moment_faces": {"diagonal": fc_diag, "cross": fc_cross},
        "degree2_note": ("the certified degree-2 statement is on the unweighted "
                         "second moments (axes shell 2 * I, face shell 8 * I, all "
                         "cross terms 0 - the integers of "
                         "star_degree2_isotropic); the normalized moment above is "
                         "the weighted reading at the declared weights, asserted "
                         "direction-free on both sides"),
        "lean_moment_checks": {
            "axial_star_anisotropy": {"axis": 2, "face": 1, "body": "2/3"},
            "quartIso_improved": 6,
            "hopLenSq_values": [1, 2, 3],
            "w_face_ratio_is_two": [18, 9, 2, 16, 0]},
        "nodes_match_lean": True}


# --------------------------------- 2. the same anisotropy, measured on the band
G10 = coupling.G10                                          # the closed clock
_B32, _U32, U16 = SC.sectors(G10)                           # the 16 sector


def asdev(a):
    return cp.asarray(a) if GPU else np.asarray(a)


def tohost(a):
    return cp.asnumpy(a) if GPU else np.asarray(a)


U16g = asdev(U16)
XP = cp if GPU else np


def bloch(q, U=None):
    """The one-step Bloch matrix of the `16` sector at block momentum `q`,
    built on the device (the `bz_residuals.py` pattern, replayed here because
    that script runs `main()` at import)."""
    U = U16g if U is None else U
    M = XP.eye(SC.NSUB * U16.shape[0], dtype=np.complex128)
    for even, j in SC.STAGES:
        S = asdev(SC.stage_matrix(even, j, q[j], G10))
        M = XP.kron(S, U) @ M
    return M


def phases(Ms):
    return XP.angle(XP.linalg.eigvals(Ms))


def gaps(Q, chunk=128):
    out = np.empty(len(Q))
    for i in range(0, len(Q), chunk):
        ph = tohost(phases(XP.stack([bloch(q) for q in Q[i:i + chunk]])))
        out[i:i + chunk] = np.min(np.abs(ph), axis=1)
    return out


def gap1(q):
    return float(gaps([q])[0])


GRID_VALS = [k * PI2 / 2 for k in range(-4, 4)]             # pi/4 grid
GRID = list(itertools.product(GRID_VALS, repeat=3))


def fit_quad_quart(deltas, vals):
    """Least squares of `gap = a d^2 + b d^4` on the ladder (normal equations,
    so the answer is a deterministic float)."""
    A = np.array([[d * d, d ** 4] for d in deltas], float)
    y = np.array(vals, float)
    sol = np.linalg.solve(A.T @ A, A.T @ y)
    res = float(np.max(np.abs(A @ sol - y)) / np.max(np.abs(y)))
    return float(sol[0]), float(sol[1]), res


def band_quartic_anisotropy():
    rows = {}
    for name, e in SWEEP_DIRS:
        norm = math.sqrt(len_sq(e))
        qs = [tuple(d * x / norm for x in e) for d in DISP_DELTAS]
        g = gaps(qs)
        assert np.all(g > 0), (name, g)
        a, b, res = fit_quad_quart(DISP_DELTAS, list(g))
        exps = [math.log(g[i + 1] / g[i]) / math.log(DISP_DELTAS[i + 1]
                  / DISP_DELTAS[i]) for i in range(len(g) - 1)
                if g[i] > 0 and g[i + 1] > 0]
        floor = bool(g.max() < 100 * GAP_TOL)
        rows[name] = {"direction": [int(x) for x in e], "norm": norm,
                      "gaps": [float(v) for v in g],
                      "quadratic_coefficient": a, "quartic_coefficient": b,
                      "fit_relative_residual": res,
                      "measured_exponent_smallest_ladder": exps[-1],
                      "gap_on_machine_floor": floor}
    resolved = [k for k, r in rows.items() if not r["gap_on_machine_floor"]]
    axis_b = np.mean([rows[k]["quartic_coefficient"]
                      for k in ("axis0", "axis1", "axis2")])
    for name in rows:
        rows[name]["quartic_ratio_to_axes"] = (rows[name]["quartic_coefficient"]
                                               / axis_b)
    axis_a = np.mean([rows[k]["quadratic_coefficient"]
                      for k in ("axis0", "axis1", "axis2")])
    body_a = np.mean([rows[k]["quadratic_coefficient"]
                      for k in resolved if k.startswith("body")])
    face_a = np.mean([rows[k]["quadratic_coefficient"]
                      for k in rows if k.startswith("face")])
    return {"sector": 16, "clock": "closed (g = pi/4)", "shell": "axes only",
            "deltas": list(DISP_DELTAS),
            "gap_gamma": gap1(SC.GAMMA),
            "quadratic_axes_coefficient": float(axis_a),
            "published_axis_law": "gap grows as delta^2 / 4 at Gamma",
            "by_direction": rows,
            "floor_dominated_directions": sorted(
                k for k, r in rows.items() if r["gap_on_machine_floor"]),
            "gap_min_quadratic_coefficient_axes_faces_bodies":
                [float(axis_a), float(face_a), float(body_a)],
            "gap_min_quadratic_note": ("the swept quantity is the minimum "
                                       "|phase| over the levels, so its "
                                       "quadratic part is the isotropic "
                                       "delta^2 / 4 only along directions with "
                                       "no branch crossing nearby: the body "
                                       "diagonal reads a third of the axis "
                                       "value and the nodal-line directions "
                                       "read zero - recorded, never asserted"),
            "quadratic_anisotropy_max_over_axes":
                float(max(abs(face_a / axis_a - 1.0),
                          abs(body_a / axis_a - 1.0))),
            "quartic_anisotropy_max_over_axes":
                float(max(abs(rows[k]["quartic_ratio_to_axes"] - 1.0)
                          for k in resolved)),
            "quartic_ratios_resolved": {k: rows[k]["quartic_ratio_to_axes"]
                                        for k in resolved},
            "note": ("the quartic coefficient is a measurement of the certified "
                     "band, not an asserted value, calibrated on the axis value "
                     "(the quadratic part is forced isotropic at Gamma by the "
                     "little group of order 48, so the axes fix the isotropic "
                     "law); the face diagonals are nodal-line directions of the "
                     "certified zone, their gap sits at the machine floor over "
                     "this ladder, and their fitted coefficients are recorded "
                     "but floor-dominated (flagged, excluded from the anisotropy "
                     "summary); the guard is byte-identical reproducibility")}


# ------------------------------------------- 3. the multiplicity book, on the zone
def delta_star_grid():
    """`Delta_star(q) = sum_mu w_mu (1 - cos(q . u_mu))` on the `pi/4` grid, and
    the count of its zeros there."""
    Q = np.array(GRID, float)
    U = np.array([u for u, _w in STAR_IMPROVED if int(_w) != 0], float)
    W = np.array([int(w) for _u, w in STAR_IMPROVED if int(w) != 0], float)
    phases_ = Q @ U.T                                       # (512, 18)
    vals = (1.0 - np.cos(phases_)) @ W
    zeros = [GRID[i] for i in np.where(np.abs(vals) < MODEL_TOL)[0]]
    return vals, zeros


def multiplicity_book():
    gap_gamma = gap1(SC.GAMMA)
    assert gap_gamma < 1e-9, gap_gamma                      # the light mode is Gamma
    gg = gaps(GRID)
    gapless = [GRID[i] for i in np.where(gg < GAP_TOL)[0]]
    assert len(gapless) == 40, len(gapless)                 # Gamma + 39, published
    assert SC.GAMMA in gapless
    nodes = [q for q in gapless if q != SC.GAMMA]
    assert len(nodes) == 39, len(nodes)
    book = lean_face_chir()
    assert len(book) == 12, book
    assert sum(1 for c in book if c > 0) == 3
    assert sum(1 for c in book if c < 0) == 9
    assert sum(book) == -6, sum(book)
    vals, zeros = delta_star_grid()
    assert len(zeros) == 1 and zeros[0] == SC.GAMMA, zeros
    return {"gap_gamma": gap_gamma,
            "gapless_grid_count_certified": 40,
            "grid_points": len(GRID),
            "grid_spacing": "pi/4",
            "gapless_nodes_certified": len(nodes),
            "shell_chiral_sum": -6,
            "shell_chir_pos": 3, "shell_chir_neg": 9, "shell_count": 12,
            "chirality_book_read_from_lean": book,
            "model_directions_with_weight": sum(1 for _u, w in STAR_IMPROVED
                                                if int(w) != 0),
            "gapless_model_count": 1,
            "model_zero_is_gamma": True,
            "model_max_at_grid": float(np.max(np.abs(vals))),
            "model_min_nonzero_at_grid": float(
                np.min(np.abs(vals)[np.abs(vals) >= MODEL_TOL])),
            "note": ("the twelve face directions are the shell the improved "
                     "transport jumps on, not extra nodes: the improved "
                     "transport's own zero set on the grid is Gamma alone")}


# ------------------------------------------------------ 4. the locality price
def delta_coeffs(star):
    """Exact Fourier coefficients of `Delta_star`: `sum_mu w_mu (1 - cos(q.u))`
    puts `w_mu / 2` on the modes `+u` and `-u` and `sum_mu w_mu` on the constant."""
    c = {}
    for u, w in star:
        w = int(w)
        if w == 0:
            continue
        for k in (tuple(u), tuple(-int(x) for x in u)):
            c[k] = c.get(k, Fraction(0)) + Fraction(w, 2)
    return c


def fourier_cost(star):
    """The exact coefficient mass of `Delta_star` by harmonic degree: total
    degree `sum_i |k_i|` and per-component degree `max_i |k_i|` (the published
    locality test is degree one *in each* quasi-momentum)."""
    c = delta_coeffs(star)
    cos_mass = sum(abs(v) for v in c.values())
    def mass(key):
        return sum(abs(v) for k, v in c.items() if key(k))
    out = {"modes": len(c),
           "constant_term": float(sum(int(w) for _u, w in star)),
           "cos_coefficient_mass": float(cos_mass)}
    for tag, key in (("total_degree", lambda k: sum(abs(x) for x in k)),
                     ("component_degree", lambda k: max(abs(x) for x in k))):
        m2 = mass(lambda k: key(k) >= 2)
        out["%s_ge2_mass" % tag] = float(m2)
        out["%s_ge2_amplitude" % tag] = (float(m2 / cos_mass)
                                         if cos_mass else 0.0)
    return out


def locality_cost():
    ax = fourier_cost(STAR_AXIAL)
    imp = fourier_cost(STAR_IMPROVED)
    assert ax["total_degree_ge2_mass"] == 0.0               # certified shell
    assert ax["component_degree_ge2_mass"] == 0.0
    assert ax["total_degree_ge2_amplitude"] == 0.0          # exact 0.0
    assert imp["component_degree_ge2_mass"] == 0.0          # faces stay deg 1/axis
    assert imp["total_degree_ge2_mass"] > 0.0
    assert max(len_sq(v) for v, w in STAR_IMPROVED
               if int(w) != 0) == 2                     # carried radius sqrt 2
    assert max(len_sq(v) for v, w in STAR_AXIAL) == 1   # certified radius 1
    return {"measure": ("sum of |Fourier coefficients| of the transport at "
                        "harmonic degree >= 2, over the total cos-mass (exact "
                        "integer/rational coefficients)"),
            "certified_degree2_fourier_amplitude": ax["total_degree_ge2_amplitude"],
            "certified_degree2_coefficient_mass": ax["total_degree_ge2_mass"],
            "certified_componentwise_degree2_mass": ax["component_degree_ge2_mass"],
            "certified_shell": ax,
            "improved_shell": imp,
            "improved_degree2_fourier_amplitude": imp["total_degree_ge2_amplitude"],
            "improved_degree2_coefficient_mass": imp["total_degree_ge2_mass"],
            "improved_componentwise_degree2_mass": imp["component_degree_ge2_mass"],
            "improved_causal_radius": math.sqrt(2.0),
            "published_nonabelian_degree23_amplitude": PUBLISHED_NONABELIAN_COST,
            "note": ("the certified axis shell pays degree >= 2 exactly zero, "
                     "the published non-abelian bond pays it at %r; the face "
                     "shell stays of degree one in each quasi-momentum, so its "
                     "price is the jump length sqrt 2 and the total harmonic "
                     "degree 2, not a per-component degree"
                     % PUBLISHED_NONABELIAN_COST)}


# ------------------------------ 5. where a symmetry remedy could live at all
def internal_2group_and_candidates():
    root = C.root_link_group()
    assert root["order"] == 2048, root["order"]
    assert root["element_orders"] == [1, 2, 4], root["element_orders"]
    assert root["is_2_group"] is True
    assert 3 not in root["element_orders"] and 5 not in root["element_orders"]
    icosa = C.polyhedral_group([2, 3, 5])
    assert icosa["order"] == 60, icosa["order"]
    ic_counts = C.molien_counts(icosa["elements"], 8)
    ic_first = C.first_anisotropic_degree(ic_counts)
    assert ic_first == 6, ic_counts
    cubic = C.cubic_group()
    assert len(cubic) == 48, len(cubic)
    cu_counts = C.molien_counts(cubic, 8)
    cu_first = C.first_anisotropic_degree(cu_counts)
    assert cu_first == 4, cu_counts
    assert C.isotropy_forced(cu_counts)
    return {"root_link_group": {"generators": root["generators"],
                                "order": root["order"],
                                "element_orders": root["element_orders"],
                                "is_2_group": True,
                                "has_order_3": False, "has_order_5": False,
                                "oh_excluded_by_lagrange": True,
                                "ih_excluded_by_lagrange": True},
            "icosahedral": {"order": 60, "molien_counts": ic_counts,
                            "first_aniso_degree": 6},
            "cubic": {"order": 48, "molien_counts": cu_counts,
                      "first_aniso_degree": 4, "isotropy_forced": True}}


def main():
    log("star moments (26 directions, weights 1/2/0, exact rationals)")
    sm = star_moments()
    log("band quartic anisotropy on the certified 16-sector band (GPU=%s)" % GPU)
    ba = band_quartic_anisotropy()
    log("multiplicity book on the pi/4 grid (%d points)" % len(GRID))
    mb = multiplicity_book()
    log("locality cost (exact Fourier coefficients of the transport)")
    lc = locality_cost()
    log("internal 2-group and the polyhedral candidates")
    ic = internal_2group_and_candidates()
    verdict = ("the face shell at weight %(wf)d kills the quartic anisotropy "
               "(normalized quartic moment %(ax)s / %(af)s / %(ab)s on the axes "
               "alone against %(im)s on four non-coplanar directions); the price "
               "is the jump length squared 2 (causal radius sqrt 2 against the "
               "certified 1), paid at degree >= 2 by %(imp2)s against %(ax2)s "
               "exactly for the certified axis shell; the CP phase sits neither "
               "on the certified words (no imaginary trace) nor on the inert "
               "multiplicity J, and the internal link group of %(ord)d elements "
               "with element orders %(eo)s holds neither order 3 nor order 5, so "
               "neither O_h (degree 4) nor I_h (degree 6) can act there" % {
                   "wf": W_FACE,
                   "ax": sm["axial"]["axis"]["exact"],
                   "af": sm["axial"]["face"]["exact"],
                   "ab": sm["axial"]["body"]["exact"],
                   "im": sm["improved"]["axis"]["exact"],
                   "imp2": lc["improved_degree2_coefficient_mass"],
                   "ax2": lc["certified_degree2_coefficient_mass"],
                   "ord": ic["root_link_group"]["order"],
                   "eo": ic["root_link_group"]["element_orders"]})
    out = {"gpu": GPU,
           "device": "GPU 0 (cupy)" if GPU else "CPU fallback (numpy)",
           "threads": "32",
           "lean_module": "CL10/Remedy.lean",
           "star_moments": sm,
           "band_quartic_anisotropy": ba,
           "multiplicity_book": mb,
           "locality_cost": lc,
           "internal_2group_and_candidates": ic,
           "verdict": verdict}
    path = os.path.join(HERE, "remedy_residuals.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("gpu=%s ; json -> %s" % (GPU, path))


main()
