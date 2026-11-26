"""Figure module: scales."""

import matplotlib.pyplot as plt
import numpy as np

from .style import exp, save
from .style import C_ALG, C_FIT, C_GUT, C_ROOT, C_SU2, C_SU3, C_ZERO


def fig17_ladder():
    from cl10 import dm_wimp as dw, u10pred as tp

    LOOP = tp.LOOP                       # cl10/config.yaml physics.loop
    MP = tp.M_PLANCK
    mDM = dw.dm_wimp()["m_DM_GeV"]
    s17 = MP * LOOP ** 17 * 1e9          # eV, the neutrino ladder S(17)
    # (energy GeV, label, color, side(+/-1), height multiplier)
    scales = [
        (MP * LOOP ** 17, rf"neutrino ladder  $m_\nu = {s17:.3f}$ eV  (O2, F3)",
         C_ZERO, -1, 0.5),
        (s17 / 3 * 1e-9, rf"$\frac{{1}}{{3}}$ cand.  ${s17 / 3:.4f}$ eV", C_FIT, -1, 0.95),
        (0.2, r"QCD  $\Lambda_{\rm QCD} \sim 0.2$ GeV  (reference only)", C_SU3, 1, 0.5),
        (mDM, rf"DM  ${mDM:.1f}$ GeV  (O7)",
         C_SU2, -1, 0.95),
        (tp.V_EW, rf"electroweak  $v = {tp.V_EW:.0f}$ GeV  (measured)", C_GUT, 1, 0.95),
        (MP * LOOP ** 3, rf"seesaw  $M_N = {MP * LOOP ** 3:.2e}$ GeV  ($n = 3$)",
         C_ROOT, -1, 0.5),
        (MP, rf"Planck  $M_P = {MP:.3e}$ GeV  ($n = 0$)", "k", 1, 0.95),
    ]
    fig, ax = plt.subplots(figsize=(11.0, 4.4))
    ax.axhline(0, color="0.3", lw=1.0)
    for (E, lab, col, side, hgt) in scales:
        x = np.log10(E)
        ax.plot([x, x], [0, 0.30 * hgt * side], color=col, lw=1.0)
        ax.scatter([x], [0], s=90, color=col, zorder=5, clip_on=False,
                   edgecolor="k", lw=0.5)
        ha = "left" if x < -9 else ("right" if x > 17 else "center")
        ax.text(x, 0.37 * hgt * side, lab, ha=ha,
                va="bottom" if side > 0 else "top", fontsize=11, color=col)
    ax.set_xlim(-13.5, 20.5)
    ax.set_ylim(-0.72, 0.92)
    ax.set_yticks([])
    ax.set_xlabel("energy scale  (GeV, log scale)")
    ax.set_title("The ladder of scales: the step's rung phases $(1/16\\pi)^n$ (Construction 1)\n"
                 "organise four scales over 30 decades — the algebra fixes neither the rung nor the scale\n"
                 r"(QCD is shown for reference only: it is not produced by the ladder)", fontsize=12.5)
    save(fig, "fig17_ladder_of_scales.png")

def fig28_rung_ruler():
    """Twelve measured masses on the loop-factor rung ruler (V532):
    exactly one - the Higgs - lands in the verified rung-10 slot."""
    import json
    with open(exp("V532_barreau_dix_masses_reel",
                           "results", "v532_barreau_dix_masses_reel.json")) as f:
        d = json.load(f)["data"]
    census = d["t1_census"]
    fente = d["t2_fente"]
    rung_mB = d["t0_ancres"]["rung_mB"]
    lo, hi = fente["fente_GeV"]          # the verified slot, factor 1.60
    from cl10 import u10pred as tp
    import math
    B16 = math.log10(1.0 / float(tp.LOOP))        # decades per rung: log10(16pi)
    r_lo = math.log10(tp.M_PLANCK / hi) / B16     # heavier end of the slot
    r_hi = math.log10(tp.M_PLANCK / lo) / B16

    fig, ax = plt.subplots(figsize=(11.0, 4.4))
    # the rung-10 slot of the carrier B, and the +-0.06 bands of the
    # neighbouring integer rungs (verified tolerance width)
    ax.axvspan(r_lo, r_hi, color=C_ZERO, alpha=0.16)
    half = 0.5 * math.log10(hi / lo) / B16
    for n in (11, 12, 13):
        ax.axvspan(n - half, n + half, color="0.6", alpha=0.12)
    ax.axvline(10, color=C_ZERO, lw=1.3, ls="--")
    for n in (10, 11, 12, 13):
        ax.text(n, 4.22, f"$n = {n}$", ha="center", fontsize=11,
                color=C_ZERO if n == 10 else "0.4")
    OFF = {"v": (0, 10), "m_t": (0, 10), "m_H": (0, 16),
           "m_Z": (-10, -16), "m_W": (10, -4), "m_b": (0, 10),
           "m_tau": (-12, 8), "m_c": (12, -16), "m_mu": (-12, 10),
           "m_s": (12, -16), "m_e": (0, 10), "m_u": (0, 10)}
    SYM = {"m_tau": r"$m_\tau$", "m_mu": r"$m_\mu$"}
    for row in census:
        r, m = row["barreau"], row["m_GeV"]
        inm = r_lo <= r <= r_hi
        ax.plot([r], [math.log10(m)], "*" if inm else "o",
                ms=17 if inm else 9, color=C_ZERO if inm else C_ALG,
                markeredgecolor="k", lw=0.5, zorder=5)
        dx, dy = OFF[row["masse"]]
        lab = SYM.get(row["masse"],
                      f"${row['masse']}$" if row['masse'].startswith('m')
                      else row['masse'])
        ax.annotate(lab, xy=(r, math.log10(m)), xytext=(dx, dy),
                    textcoords="offset points", ha="center", fontsize=10.5,
                    color=C_ZERO if inm else "0.35")
    ax.annotate(f"the rung-$10$ slot of $B$: $[{lo:.0f},\\,{hi:.0f}]$ GeV,\n"
                f"factor {fente['facteur_couverture']:.2f} - exactly ONE of "
                "twelve\nmasses lands in it: the Higgs, rung 9.986",
                xy=(rung_mB, 1.83), xytext=(10.42, 1.52), fontsize=11,
                color=C_ZERO,
                arrowprops=dict(arrowstyle="->", color=C_ZERO, lw=1.2))
    ax.set_xlim(9.55, 13.65)
    ax.set_ylim(-3.9, 4.45)
    ax.set_yticks([-3, -2, -1, 0, 1, 2, 3])
    ax.set_yticklabels([r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", r"$1$",
                        r"$10$", r"$10^2$", r"$10^3$"])
    ax.set_xlabel("rung $n$ on the ruler $M_P/(16\\pi)^n$  "
                  "(measured masses, PDG)")
    ax.set_ylabel("mass [GeV]  (log)")
    rz = {row["masse"]: row["barreau"] for row in census}
    ax.set_title("The rung-10 ruler saturated: one measured mass on the "
                 "carrier's rung\n"
                 f"($m_Z$ at rung {rz['m_Z']:.3f}, $m_W$ at "
                 f"{rz['m_W']:.3f} - the Higgs sits at $m_H/m_B = 1.061$)",
                 fontsize=12.5)
    fig.tight_layout()
    save(fig, "fig28_rung_ruler.png")

def fig18_residual_reduction():
    from cl10 import four_limits as fl

    r = fl.unique_10loop()
    h_scan = [(p["n"], p["hier_dev"]) for p in r["scan"]]
    d_scan = [(p["n"], p["dm_dev"]) for p in r["scan"]]
    n_best = r["n_best"]

    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(11.5, 4.2), gridspec_kw={"width_ratios": [1.4, 1.0]})
    # (a) the two closures (deviation in decades vs n) — two statements of one scale
    axA.plot([p[0] for p in h_scan], [p[1] for p in h_scan], "o-",
             color=C_SU3, lw=1.6, ms=4, label="hierarchy  $v/M_P$  (10-loop)")
    axA.plot([p[0] for p in d_scan], [p[1] for p in d_scan], "s-",
             color=C_SU2, lw=1.6, ms=4, label="dark matter  $m_{\\rm DM}$  (10-loop)")
    axA.axhline(0.0, color="k", lw=0.8, ls="--")
    axA.axvline(n_best, color=C_ZERO, lw=1.4, ls=":",
                label=f"the unique solution  $n = {n_best}$  (both within 1 decade)")
    hv = min(p[1] for p in h_scan if p[0] == n_best)
    dv = min(p[1] for p in d_scan if p[0] == n_best)
    axA.scatter([n_best], [min(hv, dv)], color=C_ZERO, s=90, zorder=5,
                edgecolor="k", lw=0.6)
    axA.set_xlabel("loop count $n$  (scan $n = 1\\dots20$)")
    axA.set_ylabel("deviation from observed  (decades)")
    axA.set_xlim(0, 21)
    axA.set_ylim(-0.5, 2.4)
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.36),
               framealpha=0.95, fontsize=10.5)
    axA.set_title("One loop integer, one scale: the hierarchy and the DM mass are\n"
                  r"one equation, $v = 2.08\,m_{\rm DM}$ — not two independent confirmations",
                  fontsize=12)
    # (b) the scan n = 1..20 on the hierarchy ratio: n = 10 nearest
    # (0.3 decades), n = 9 next (1.4 decades) - the paper's scan claim
    hdev = dict(h_scan)
    ns = sorted(hdev)
    axB.bar([str(n) for n in ns], [hdev[n] for n in ns],
            color=[C_ZERO if n == n_best else
                   ("#e07b00" if n == n_best - 1 else "0.7") for n in ns],
            width=0.7)
    axB.set_xlabel(r"scan $n$  (distinct from the coupling scan $\alpha = 1/n^2$)")
    axB.set_ylabel(r"deviation of $v/M_P$ from observed (decades)")
    axB.set_ylim(0, 3.4)
    axB.tick_params(axis="x", labelsize=8)
    axB.annotate(f"$n = {n_best}$: nearest", xy=(str(n_best), hdev[n_best]),
                 xytext=(19.5, 3.15), ha="right",
                 fontsize=11.5, color=C_ZERO,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none",
                           alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color=C_ZERO, lw=1.1))
    axB.annotate(f"$n = {n_best - 1}$: {hdev[n_best - 1]:.1f} decades away",
                 xy=(str(n_best - 1), hdev[n_best - 1]), xytext=(1.2, 3.15),
                 fontsize=11.5, color="#e07b00",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none",
                           alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color="#e07b00", lw=1.1))
    axB.set_title(f"The scan $n = 1\\dots20$: $n = {n_best}$ is nearest\n"
                  f"($n = {n_best - 1}$ is {hdev[n_best - 1]:.1f} decades away)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.subplots_adjust(bottom=0.34)
    save(fig, "fig18_residual_reduction.png")
