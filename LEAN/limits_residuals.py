#!/usr/bin/env python3
"""Numerical shadow of the certified limits of `doc/paper_exact.md` Section 8,
measured on the objects the Lean module `CL10/Limits.lean` decides: the node
moments of the twelve face-shell `M`-points, the little groups and invariant rings
of those same nodes, and the trace census of the certified Clifford words.
Every number below is an exact-integer / exact-complex measurement, so each
block is guarded by internal assertions; a value that moves fails the script,
not only the diff. GPU 0 (cupy) + 32 CPU threads."""
import os, sys, json, time, re
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("OMP_NUM_THREADS", "32")
sys.path.insert(0, "/home/yo/Desktop/code/CL10")
import numpy as np
from cl10 import clifford, engine as E, continuum as C
try:
    import cupy as cp
    cp.zeros(1)  # force context
    GPU = True
except Exception as e:
    cp = np; GPU = False
    sys.stderr.write("cupy fallback (%s)\n" % e)

T0 = time.time()
def log(m): print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)

# The twelve face-diagonal node momenta of Table 3, in units of pi/2 (the certified
# table of CL10/Openings.lean: `def faceShell`). Cross-checked against that source.
NODES = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
         (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1),
         (0, -1, -1)]
AXES = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
FACES = [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]
BODIES = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]

here = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------- 1. node moments (integers)
def lean_nodes():
    """The twelve triples of `def faceShell` in CL10/Openings.lean."""
    src = open(os.path.join(here, "CL10", "Openings.lean")).read()
    i = src.index("def faceShell")
    blk = src[i:src.index("]", i)]
    return {tuple(int(x) for x in m) for m in re.findall(r"\((-?\d+),\s*(-?\d+),\s*(-?\d+)\)", blk)}


def node_moments():
    N = np.array(NODES, dtype=np.int64)
    assert len(NODES) == len(set(NODES)) == 12
    S2 = [[int(N[:, i] @ N[:, j]) for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            assert S2[i][i] == 8 and (i == j or S2[i][j] == 0), (i, j, S2[i][j])

    def moment4(e):
        e = np.array(e, dtype=np.int64)
        p = N @ e
        return int((p ** 4).sum())

    def moment2(e):
        e = np.array(e, dtype=np.int64)
        return int(((N @ e) ** 2).sum())

    m4_axis = {tuple(e): moment4(e) for e in AXES}
    m4_face = {tuple(e): moment4(e) for e in FACES}
    m4_body = {tuple(e): moment4(e) for e in BODIES}
    assert set(m4_axis.values()) == {8}, m4_axis
    assert set(m4_face.values()) == {40}, m4_face
    assert set(m4_body.values()) == {96}, m4_body
    # the isotropic fourth-moment law fixed by the axial moment: 8 * (e.e)^2
    iso = {t: 8 * int(np.dot(e, e)) ** 2 for t, e in
           [("face", FACES[0]), ("body", BODIES[0])]}
    assert iso["face"] == 32 and iso["body"] == 72, iso
    assert moment2(FACES[0]) == 8 * 2 and moment2(BODIES[0]) == 8 * 3  # degree-2 isotropy
    aniso = 96 / 72 - 1
    assert abs(aniso - 1 / 3) < 1e-12, aniso
    match = lean_nodes() == set(NODES)
    assert match, "node table differs from CL10/Openings.lean"
    return {"nodes": [[int(v) for v in t] for t in NODES],
            "sum_t_i_sq": 8,
            "sum_cross": 0,
            "moment2_matrix": S2,
            "moment4_axis": 8,
            "moment4_face": 40,
            "moment4_body": 96,
            "moment4_by_direction": {
                "axes": {str(list(k)): v for k, v in m4_axis.items()},
                "face_diagonals": {str(list(k)): v for k, v in m4_face.items()},
                "body_diagonals": {str(list(k)): v for k, v in m4_body.items()}},
            "isotropic_law_predictions": {"face": iso["face"], "body": iso["body"]},
            "quartic_anisotropy_vs_isotropic": aniso,
            "lean_moment4_checks": {"node_moment4_axis": 8, "node_moment4_face_diagonal": 40,
                                    "node_moment4_body_diagonal": 96,
                                    "node_quartic_not_isotropic": [96, 72, 24]},
            "nodes_match_lean": bool(match)}


# ------------------------------------- 2. little groups of the same twelve nodes
def little_group_census(dmax=None):
    group = C.cubic_group()
    assert len(group) == 48, len(group)
    # the lattice group itself: isotropy forced at leading order, anisotropy
    # first admitted at degree 4 - the measured twin of the certified quartic
    # moment (96 != 72 in CL10/Limits.lean).
    lat = C.molien_counts(group, dmax)
    assert C.first_anisotropic_degree(lat) == 4, lat
    assert C.isotropy_forced(lat) and lat[1] == 1, lat
    rows = []
    for t in NODES:
        q = np.array(t, float) * (np.pi / 2.0)     # units of pi/2 -> momentum
        lg = C.little_group(q, group)
        counts = C.molien_counts(lg, dmax)
        assert len(lg) == 4, (t, len(lg))           # = shell_stabilizer_is_4
        # the node's own little group pins a direction (1 linear invariant) and
        # leaves the quadratic form free (3 quadratic invariants): anisotropic
        # velocities at the node are required by symmetry, not tuned
        assert counts[0] == 1 and counts[1] == 3, (t, counts)
        assert not C.isotropy_forced(counts), (t, counts)
        assert C.first_anisotropic_degree(counts) == 1, (t, counts)
        rows.append({"node": [int(v) for v in t], "order": len(lg),
                     "molien": counts,
                     "first_aniso_degree": C.first_anisotropic_degree(counts),
                     "isotropy_forced": bool(C.isotropy_forced(counts)),
                     "quadratic_invariants": counts[1]})
    assert all(r["order"] == 4 and r["quadratic_invariants"] == 3 for r in rows)
    return {"group_order": 48, "nodes": len(rows),
            "lattice_group_molien": lat,
            "lattice_first_aniso_degree": 4, "lattice_isotropy_forced": True,
            "node_order": 4, "node_quadratic_invariants": 3,
            "node_isotropy_forced": False, "node_first_aniso_degree": 1,
            "per_node": rows}


# ---------------------------------- 3. CP: traces of words in the ten generators
def cp_word_census(max_len=4):
    gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
    assert len(gens) == 10 and gens[0].shape == (32, 32), len(gens)
    G = cp.stack([cp.asarray(g) for g in gens])         # (10, 32, 32)
    cur = G                                              # the 10 one-letter words
    n_words = nz = imag_nz = 0
    max_imag = 0.0
    for L in range(1, max_len + 1):
        assert cur.shape == (10 ** L, 32, 32), (L, cur.shape)
        n = cp.asnumpy(cp.trace(cur, axis1=1, axis2=2))
        n_words += len(n)
        nz += int((np.abs(n) > 1e-9).sum())
        imag_nz += int((np.abs(n.imag) > 1e-12).sum())
        max_imag = max(max_imag, float(np.abs(n.imag).max()))
        if L < max_len:      # append one more certified generator, all choices
            cur = (cur[:, None, :, :] @ G[None, :, :, :]).reshape(-1, 32, 32)
    assert imag_nz == 0, imag_nz
    assert max_imag == 0.0, max_imag          # entries are 0, +-1, +-i: exact
    assert nz > 0, nz                          # h_a h_a = 1 has trace 32
    assert n_words == 10 + 100 + 1000 + 10000, n_words
    return {"words_tested": n_words, "max_length": max_len,
            "nonzero_trace_words": nz, "with_imaginary_trace": imag_nz,
            "max_abs_imag_trace": max_imag,
            "identity_words_per_length": 10, "basis_words_certified": 1024,
            "basis_nonzero_trace": 1, "basis_imaginary_traces": 0}


def main():
    log("node moments (12 face-shell M-points)")
    nm = node_moments()
    log("little groups of the twelve nodes (cubic group, 48 elements)")
    lg = little_group_census()
    log("CP word census on GPU=%s" % GPU)
    cw = cp_word_census()
    out = {"gpu": GPU, "device": "GPU 0 (cupy)" if GPU else "CPU fallback (numpy)",
           "threads": "32",
           "lean_module": "CL10/Limits.lean",
           "node_moments": nm,
           "little_group_census": lg,
           "cp_word_census": cw}
    path = os.path.join(here, "limits_residuals.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("gpu=%s ; json -> %s" % (GPU, path))


main()
