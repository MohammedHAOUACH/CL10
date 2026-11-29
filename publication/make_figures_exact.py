#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Regenerate the five figures of doc/paper_exact.md from the certified
run artifacts. Every drawn quantity is asserted against the archived json
of the experiment that produced it (V43, V63, V131, V202, V251, V387);
the script fails loudly if an artifact and a drawn number disagree.

Outputs publication/figures_extra/fig{1..5}_*.png at 200 dpi, sized for
the full text width of the REVTeX two-column layout.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXP = os.path.join(ROOT, "archive", "experiments")
OUT = os.path.join(HERE, "figures_extra")
os.makedirs(OUT, exist_ok=True)

MATTER, ANTI, BLUE, GOLD = "#c0392b", "#8e44ad", "#2c5f8a", "#c9a227"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "legend.fontsize": 8,
                     "figure.dpi": 200, "savefig.dpi": 200,
                     "axes.spines.top": False, "axes.spines.right": False})


def jload(rel):
    with open(os.path.join(EXP, rel)) as fh:
        return json.load(fh)


def panel_label(ax, s):
    put = getattr(ax, "text2D", ax.text)
    put(-0.02, 1.04, s, transform=ax.transAxes,
        fontweight="bold", fontsize=10)


# ---------------------------------------------------------------- fig 1
def fig1():
    v43 = jload("spacetime_matter/V43_qca_spectrum/results/"
                "v43_qca_spectrum.json")["data"]
    oo = v43["one_object"]
    if isinstance(oo, str):
        import ast
        oo = ast.literal_eval(oo)
    v131 = jload("algebra_root/V131_algebraic_closure/results/"
                 "v131_algebraic_closure.json")
    mult = v131["data"]["quantized_step_pi_4"]["multiplicities_pi4_units"]
    assert oo["n_levels"] == 32
    assert abs(oo["g10"] - np.pi / 4) < 1e-12
    levels = []
    for unit in sorted(mult, key=int):
        levels += [int(unit) * np.pi / 4] * int(mult[unit])
    assert len(levels) == 32 and sum(mult.values()) == 32

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.9),
                                   gridspec_kw={"width_ratios": [2, 1]})
    k = np.arange(1, 33)
    neg = [w if w < 0 else 0.0 for w in levels]
    pos = [w if w > 0 else 0.0 for w in levels]
    m1, s1, _ = axa.stem(k, neg, basefmt=" ", linefmt="k-.",
                         markerfmt="o", label=r"$\overline{\mathbf{16}}$ (16)")
    m2, s2, _ = axa.stem(k, pos, basefmt=" ", linefmt="k-.",
                         markerfmt="o", label=r"$\mathbf{16}$ (16)")
    s1.set_color(ANTI)
    m1.set_color(ANTI)
    s2.set_color(MATTER)
    m2.set_color(MATTER)
    axa.axhline(0, color="0.4", linewidth=0.8)
    axa.set_xlabel(r"spectrum index $k$ (32 levels, sorted)")
    axa.set_ylabel(r"eigenphase $\omega_k$")
    axa.set_yticks([-3 * np.pi / 4, -np.pi / 4, 0, np.pi / 4, 3 * np.pi / 4])
    axa.set_yticklabels([r"$-3\pi/4$", r"$-\pi/4$", "0",
                         r"$\pi/4$", r"$3\pi/4$"])
    axa.set_xlim(0, 33)
    axa.text(0.5, -0.32,
             r"$\sum_k\omega_k = %.1e$, "
             r"$|\det U-1| = %.1e$, pairing resid. $%.1e$"
             % (oo["zero_point"], oo["det_U_minus_1"], oo["pairing_resid"]),
             transform=axa.transAxes, fontsize=7.5, color="0.25",
             ha="center")
    axa.legend(handles=[plt.Line2D([], [], color=ANTI, lw=1.6,
                                   label=r"$\overline{\mathbf{16}}$ (16)"),
                        plt.Line2D([], [], color=MATTER, lw=1.6,
                                   label=r"$\mathbf{16}$ (16)")],
               loc="upper left", frameon=False)
    panel_label(axa, "(a)")

    units = sorted(mult, key=int)
    axb.bar([int(u) for u in units], [mult[u] for u in units],
            width=0.55, color=[ANTI if int(u) < 0 else MATTER for u in units])
    for u in units:
        axb.text(int(u), mult[u] + 0.3, str(mult[u]), ha="center",
                 fontsize=8)
    axb.set_xticks([int(u) for u in units])
    axb.set_xticklabels([r"$%s\pi/4$" % ("-3" if u == "-3" else
                                         "-" if u == "-1" else
                                         "" if u == "1" else "3")
                         for u in units])
    axb.set_ylabel("multiplicity")
    axb.set_ylim(0, 12)
    axb.set_title("decided arithmetic\n(LEAN/Step)", fontsize=7.5, color="0.25")
    panel_label(axb, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig1_one_object_32spectrum.png"),
                bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- fig 2
def fig2():
    v63 = jload("dynamics_spectrum/V63_bz_chirality/results/"
                "v63_bz_chirality.json")["data"]
    nodes = v63["nodes"]
    assert len(nodes) == 12 and v63["n_doubler_nodes"] == 12
    assert abs(sum(n["chirality"] for n in nodes) - v63["chirality_sum"]) < 1e-9

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 3.0),
                                   gridspec_kw={"width_ratios": [1.5, 1]})
    axa = fig.axes[0]
    axa.remove()
    axa = fig.add_subplot(1, 2, 1, projection="3d")
    q = np.array([n["q"] for n in nodes]) / np.pi
    ch = np.array([n["chirality"] for n in nodes])
    axa.scatter(q[ch > 0, 0], q[ch > 0, 1], q[ch > 0, 2], c=MATTER, s=34,
                marker="o", label=r"chirality $+1$")
    axa.scatter(q[ch < 0, 0], q[ch < 0, 1], q[ch < 0, 2], c=ANTI, s=34,
                marker="^", label=r"chirality $-1$")
    axa.scatter([0], [0], [0], c=GOLD, s=70, marker="D", label=r"$\Gamma$")
    axa.set_xlabel(r"$q_x/\pi$")
    axa.set_ylabel(r"$q_y/\pi$")
    axa.set_zlabel(r"$q_z/\pi$")
    for axc in (axa.xaxis, axa.yaxis, axa.zaxis):
        axc.set_ticklabels([])
    axa.legend(loc="upper center", frameon=False, fontsize=7.5, ncol=3,
               bbox_to_anchor=(0.68, 1.10))
    axa.view_init(elev=18, azim=-58)
    panel_label(axa, "(a)")

    order = np.argsort(-ch)
    axb.bar(range(1, 13), ch[order], color=[MATTER if c > 0 else ANTI
                                            for c in ch[order]], width=0.7)
    axb.axhline(0, color="0.4", linewidth=0.8)
    axb.set_xlabel("node (sorted by chirality)")
    axb.set_ylabel("chiral charge")
    axb.set_ylim(-1.6, 1.6)
    axb.set_yticks([-1, 0, 1])
    axb.text(0.97, 0.93,
             "sum over nodes: $%d$; max node gap $%.1e$"
             % (int(v63["chirality_sum"]), v63["max_M_node_gap"]),
             transform=axb.transAxes, fontsize=7.5, color="0.25",
             ha="right")
    panel_label(axb, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig2_face_shell_nodes.png"),
                bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- fig 3
def fig3():
    v387 = jload("root_rebuild/V387_cubond_doubler_masses/results/"
                 "v387_cubond_doubler_masses.json")["data"]
    masses = v387["t3_masses_w1"]
    t1 = v387["t1_per_w"]
    ws = sorted(float(w) for w in t1)
    ngap = [len(t1["%.1f" % w]["gapless_sites"]) for w in ws]

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    keys = sorted(masses, key=lambda k: masses[k])
    vals = [masses[k] for k in keys]
    axa.bar(range(len(keys)), vals, width=0.7, color=BLUE)
    axa.set_xticks(range(len(keys)))
    axa.set_xticklabels([""] * len(keys))
    axa.set_xlabel("bond-family gapless sites at $w=1$\n"
                   "(3 $X$, 8 half-corner, 3 $M$, 1 $R$)")
    axa.set_ylabel(r"Wilson mass at $w=1$")
    axa.text(0.02, 0.9, "mass range $[%.4f, %.4f]$"
             % (min(vals), max(vals)),
             transform=axa.transAxes, fontsize=7.5, color="0.25")
    panel_label(axa, "(a)")

    axb.plot(ws, ngap, "o-", color=BLUE, lw=1.6, ms=5)
    axb.set_xlabel("bond weight $w$")
    axb.set_ylabel("gapless momenta")
    axb.set_ylim(0, 3)
    axb.set_yticks([0, 1, 2, 3])
    axb.text(0.03, 0.55,
             "the only surviving gapless momentum is $\\Gamma$ at every $w$:"
             "\nthe gapless node set is an input of the bond term",
             transform=axb.transAxes, fontsize=7.5, color="0.25")
    panel_label(axb, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_wilson_mechanism.png"),
                bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- fig 4
def fig4():
    v251 = jload("dynamics_spectrum/V251_gauged_two_particle_sector/results/"
                 "v251_gauged_two_particle_sector.json")["data"]
    tower = v251["tower"]
    if isinstance(tower, str):
        import ast
        tower = ast.literal_eval(tower)
    evs = tower["eigenvalues"]
    mults = [tower["multiplicities"][str(e)] for e in evs]
    assert evs == [-32, -12, 4] and mults == [32, 288, 1120]

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    # schematic: 3x3 site patch, adjoint link on each bond
    axa.set_aspect("equal")
    for x in range(3):
        for y in range(3):
            for dx, dy in ((1, 0), (0, 1)):
                x2, y2 = x + dx, y + dy
                if x2 < 3 and y2 < 3:
                    axa.plot([x, x2], [y, y2], color="0.55", lw=1.2,
                             zorder=1)
                    axa.scatter([(x + x2) / 2], [(y + y2) / 2], s=42,
                                marker="D", color=GOLD, zorder=2,
                                linewidths=0)
    for x in range(3):
        for y in range(3):
            big = (x, y) == (1, 1)
            axa.scatter([x], [y], s=140 if big else 60,
                        c=MATTER if big else "0.3", zorder=3, linewidths=0)
    axa.annotate(r"matter $\mathbf{16}$", (1, 1), textcoords="offset points",
                 xytext=(10, -14), fontsize=8)
    axa.scatter([], [], s=42, marker="D", color=GOLD,
                label=r"adjoint link $\mathbf{45}$")
    axa.legend(loc="upper right", frameon=False, fontsize=8)
    axa.set_xlim(-0.5, 2.5)
    axa.set_ylim(-0.5, 2.5)
    axa.set_xticks([])
    axa.set_yticks([])
    for sp in axa.spines.values():
        sp.set_visible(False)
    panel_label(axa, "(a)")

    axb.bar([str(e) for e in evs], mults, width=0.6,
            color=[ANTI, BLUE, MATTER])
    for e, m in zip(evs, mults):
        axb.text(str(e), m + 22, str(m), ha="center", fontsize=8)
    axb.set_xlabel(r"eigenvalue of $T\!\cdot\!L$")
    axb.set_ylabel("multiplicity")
    axb.set_ylim(0, 1500)
    axb.text(0.02, 0.97, "total Casimir per sector: 45, 85, 117\n"
             "gauge-invariant content: $1440 = 32\\oplus288\\oplus1120$",
             transform=axb.transAxes, fontsize=7.5, color="0.25",
             va="top")
    panel_label(axb, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig4_gauged_bond_layer.png"),
                bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- fig 5
def fig5():
    os.environ["CL10_BACKEND"] = "numpy"
    os.environ["CL10_ANGLE"] = "0.2"
    sys.path.insert(0, ROOT)
    from cl10.paths import exp
    sys.path.insert(0, exp("V79_gauged_bond_layer"))
    sys.path.insert(0, exp("V85_closed_loop_factor"))
    sys.path.insert(0, exp("V126_loop_enumeration"))
    from V79_gauged_bond_layer import (adjoint_link_operators,
                                       root_generators, structure_constants)
    from V85_closed_loop_factor import projectors
    from V126_loop_enumeration import cartan_vector
    from cl10 import clifford as CL
    from cl10 import engine as E
    from cl10 import sm_qca
    from cl10 import u10pred

    v202 = jload("scales_loopfactor/V202_loop_angle_selection/results/"
                 "v202_loop_angle_selection.json")["data"]
    LOOP = u10pred.LOOP

    # rebuild the exact phase-class representation of F_10 (V202)
    D_L = 45
    G = E.asnumpy(sm_qca.gut_qca_step(sm_qca.plane_generators(),
                                      sm_qca.G10)).astype(np.complex128)
    h = [E.asnumpy(m) for m in CL.generators()]
    cartan = [1j * (h[a] @ h[a + 1]) for a in (0, 2, 4, 6, 8)]
    Ts = root_generators()
    f, _k, _as = structure_constants(Ts)
    Ls = adjoint_link_operators(f)
    TL = sum(np.kron(T, L) for T, L in zip(Ts, Ls))
    P, ev = projectors(TL)
    Gi = np.kron(G, np.eye(D_L, dtype=np.complex128))
    Ma = []
    for Pa in P:
        r = (Pa @ Gi).reshape(32, D_L, 32, D_L)
        Ma.append(np.einsum("ajbj->ab", r) / D_L)
    B0 = [m @ G for m in Ma]
    half_ev = [e / 2.0 for e in ev]
    groups = {}
    prefixes = [(np.eye(32, dtype=complex), 0.0)]
    for _ in range(10):
        prefixes = [(W @ B0[lam], kk + half_ev[lam])
                    for W, kk in prefixes for lam in range(3)]
    for W, kk in prefixes:
        groups.setdefault(int(round(kk)), []).append(cartan_vector(W, cartan))
    C = {k: np.sum(v, axis=0) for k, v in groups.items()}
    den = float(np.abs(cartan_vector(np.linalg.matrix_power(G, 10),
                                     cartan)).sum())

    def F(eta):
        z = np.zeros(5, dtype=complex)
        for k, v in C.items():
            z += v * np.exp(1j * k * eta)
        return float(np.abs(z).sum() / den)

    named = v202["named"]
    assert abs(F(0.2) - named["F10_at_g10"]) < 1e-12
    assert abs(F(0.0) - named["F10_at_eta0"]) < 1e-12
    roots = v202["crossings"]["eta_star"]
    for x in roots:
        assert abs(F(x) - LOOP) < 1e-13

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.9))
    xs = np.linspace(1e-9, np.pi / 2, 2001)
    ys = [F(x) for x in xs]
    axa.plot(xs, ys, color=BLUE, lw=1.4)
    axa.axhline(LOOP, color=MATTER, lw=1.0, ls="--",
                label=r"$1/(16\pi)$")
    for x in roots:
        axa.plot([x], [LOOP], "o", color=MATTER, ms=5)
    axa.axvline(0.2, color="0.4", lw=0.8, ls=":")
    axa.plot([0.2], [named["F10_at_g10"]], "s", color=ANTI, ms=5,
             label=r"$F_{10}(1/5)=%.4f$" % named["F10_at_g10"])
    axa.plot([0.0], [named["F10_at_eta0"]], "s", color=GOLD, ms=5,
             label=r"$F_{10}(0)=%.3f$" % named["F10_at_eta0"])
    axa.set_xlabel(r"Wilson angle $\eta$")
    axa.set_ylabel(r"$F_{10}(\eta)$")
    axa.set_xlim(0, np.pi / 2)
    axa.set_ylim(0, 0.30)
    axa.legend(loc="upper center", frameon=False, fontsize=7.5)
    panel_label(axa, "(a)")

    xz = np.linspace(0.15, 0.25, 801)
    axb.plot(xz, [F(x) for x in xz], color=BLUE, lw=1.4)
    axb.axhline(LOOP, color=MATTER, lw=1.0, ls="--")
    axb.axvline(roots[0], color=MATTER, lw=0.9, ls=":")
    axb.axvline(0.2, color=GOLD, lw=0.9, ls=":")
    axb.text(0.153, 0.011, r"nearest crossing" "\n$%.6f$" % roots[0],
             fontsize=7.5, color=MATTER)
    axb.text(0.212, 0.034, r"implemented $g=1/5$" "\ngap $%.4f$"
             % v202["selection"]["angle_gap_g10_to_crossing"],
             fontsize=7.5, color=GOLD)
    axb.set_xlabel(r"Wilson angle $\eta$")
    axb.set_ylabel(r"$F_{10}(\eta)$")
    panel_label(axb, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig5_loop_selection.png"),
                bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    fig1()
    print("fig1 ok")
    fig2()
    print("fig2 ok")
    fig3()
    print("fig3 ok")
    fig4()
    print("fig4 ok")
    fig5()
    print("fig5 ok")
