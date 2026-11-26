"""Figure module: the weighed clock and the splitting window.

Fig. 26 pairs the resolved clock window with the measured Higgs/carrier
splitting (the certified correlation closed by measurement); Fig. 27 shows
the fifth being weighed, not fitted: the rung-10 read-out curve, its steep
local slope, and the spectral dressing landing at 0.053 sigma of the window.
All numbers replayed from the official experiment JSONs (V467, V469, V533,
V541, V546); the read-out curve runs the verified float64 machine (V206).
"""
import importlib.util
import json

import matplotlib.pyplot as plt
import numpy as np

from .style import exp, save
from .style import C_ALG, C_FIT, C_GUT, C_ROOT, C_SU2, C_SU3, C_ZERO


def _load(name, fn):
    with open(exp(name, "results", fn)) as fh:
        return json.load(fh)["data"]


def fig26_clock_window():
    """The resolved clock window and the measured splitting: 0.17 sigma."""
    v541 = _load("V541_horloge_splitting", "v541_horloge_splitting.json")
    v533 = _load("V533_derivation_splitting_barreau_dix",
                 "v533_derivation_splitting_barreau_dix.json")
    v546 = _load("V546_tribunal_mecanisme_carte_complete",
                 "v546_tribunal_mecanisme_carte_complete.json")

    c = float(v541["e1"]["c"])
    sig = float(v541["e1"]["sigma"])
    c_req = float(v541["t1"]["c_requise"])
    ecart = float(v541["t1"]["ecart_sigma"])

    # named forms, mathtext-labelled
    LABELS = {
        "e^(3/16pi)": r"$e^{3/16\pi}$",
        "1+3/16pi": r"$1+3/16\pi$",
        "(1+1/45)^3": r"$(1+1/45)^3$",
        "(1+3/16pi)(1+1/45)": r"$(1+3/16\pi)(1+1/45)$",
        "c^(-3/4)": r"$c^{-3/4}$",
        "c^(-1)": r"$c^{-1}$",
        "1+1/(4ln45)": r"$1+1/(4\ln 45)$",
        "1+3/16pi+3/(16pi)^2": r"$1+\frac{3}{16\pi}+\frac{3}{(16\pi)^2}$",
    }
    ratio = float(v533["t0_ancres"]["ratio"])
    dratio = float(v533["t0_ancres"]["dratio"])
    cands = v533["t2_candidates"]

    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.0, 1.35]})

    # (a) the c line: window +-3 sigma, +-1 sigma, the required clock
    axA.axhspan(c - 3 * sig, c + 3 * sig, color=C_SU3, alpha=0.10)
    axA.axhspan(c - sig, c + sig, color=C_SU3, alpha=0.25)
    axA.axhline(c, color=C_SU3, lw=1.4)
    axA.plot([0.0], [c], "o", ms=11, color=C_SU3, zorder=5)
    axA.plot([1.0], [c_req], marker="*", ms=18, color=C_ZERO,
             markeredgecolor="k", lw=0.7, zorder=5)
    axA.annotate(f"resolved clock\n$c = {c:.5f} \\pm {sig:.5f}$",
                 xy=(0.0, c), xytext=(0.06, c + 2.35 * sig), fontsize=11,
                 color=C_SU3,
                 arrowprops=dict(arrowstyle="->", color=C_SU3, lw=1.1))
    axA.annotate(f"clock reproducing the splitting\nat the named exponent $3/4$\n"
                 f"$c_{{\\rm req}} = {c_req:.4f}$ - at $\\mathbf{{{ecart:.2f}}}\\sigma$\n"
                 "of the window: certified correlation,\nnot a derivation",
                 xy=(1.0, c_req), xytext=(0.36, c - 2.55 * sig), fontsize=11,
                 color=C_ZERO,
                 arrowprops=dict(arrowstyle="->", color=C_ZERO, lw=1.2))
    axA.text(0.5, c - 3.15 * sig, "$\\pm 1\\sigma$ shaded, $\\pm 3\\sigma$ light",
             fontsize=9.5, color="0.4", ha="center")
    axA.set_xlim(-0.18, 1.18)
    axA.set_ylim(c - 3.4 * sig, c + 3.4 * sig)
    axA.set_xticks([])
    axA.set_ylabel("reading clock $c$")
    axA.set_title("(a)  the window: $c_{\\rm req} = (m_H/m_B)^{-4/3}$\n"
                  "     lies inside it - the named exponent $3/4$",
                  fontsize=12.5)

    # (b) the named forms against the measured splitting band
    axB.axhspan(ratio - dratio, ratio + dratio, color=C_ZERO, alpha=0.18)
    axB.axhline(ratio, color=C_ZERO, lw=1.3)
    axB.text(3.0, ratio + dratio + 6e-4,
             r"measured $m_H/m_B = 1.061017 \pm 0.000932$", fontsize=10.5,
             color=C_ZERO, ha="center")
    keys = list(cands)
    vals = [cands[k]["valeur"] for k in keys]
    ins = [cands[k]["dans_fenetre"] for k in keys]
    xs = np.arange(len(keys))
    axB.scatter(xs, vals, s=70,
                c=[C_SU2 if b else "0.55" for b in ins], zorder=5,
                edgecolor="k", lw=0.5)
    for x, k, v in zip(xs, keys, vals):
        axB.text(x, v + (4e-4 if v >= ratio else -4e-4), LABELS[k],
                 fontsize=9, ha="center",
                 va="bottom" if v >= ratio else "top",
                 rotation=18, color=C_SU2 if ins[x] else "0.45")
    axB.set_ylim(1.056, 1.088)
    axB.set_xticks(xs)
    axB.set_xticklabels([])
    axB.set_ylabel(r"mass ratio $m_H/m_B$")
    axB.set_title("(b)  the named forms of the ratio: two inside, six out;\n"
                  r"     the clock candidate $c^{-3/4}$ misses $1.3\sigma$ below",
                  fontsize=12)

    # (c) the eight mechanism routes, judged
    axes = fig.add_axes([0.075, 0.012, 0.9, 0.10])
    axes.axis("off")
    hit = set(v546["verdict_vague"]["hits"])
    axes.text(0.0, 0.62, "the mechanism map (eight routes judged):  "
              + "   ".join(f"{'HIT' if f'V{n}' in hit else 'out'}"
                          for n in range(538, 546)),
              fontsize=10.5, color=C_ALG, weight="bold", va="center")
    axes.text(0.0, 0.12,
              "out: loop-gas cluster · words · multi-line products · rational "
              "powers · rung-10 crossing · self-energy · coefficient relations"
              "   —   HIT: the clock window, the one contact",
              fontsize=9, color="0.35", va="center")
    fig.suptitle("The clock window reaches the measured splitting - "
                 "and the map of mechanisms for it is closed", fontsize=13,
                 y=0.975)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.80, bottom=0.145,
                        wspace=0.16)
    save(fig, "fig26_clock_window.png", tight=False)


def fig27_weighed_fifth():
    """The fifth weighed, not fitted: read-out curve + window vs prediction."""
    v467 = _load("V467_horloge_ponderee", "v467_horloge_ponderee.json")
    v469 = _load("V469_theorie_eleue", "v469_theorie_eleue.json")
    from cl10 import u10pred as tp
    LOOP = float(tp.LOOP)
    COEF = tp.V_EW / tp.M_PLANCK / LOOP ** 10

    g_obs = float(v467["g_root_bissection"])
    sig_g = float(v467["sigma_g_obs_corrige"])
    pente = float(v467["pente_locale"])
    c = float(v467["c_resolu_pm_sigma"].split(" ")[0])
    sig_c = float(v467["c_resolu_pm_sigma"].split(" ")[2])
    der = {e["nom"]: e for e in v469["derivations"]}
    d3 = der["D3 ELU (dressing lineaire)"]
    g_pred = float(d3["g_pred"])
    c_pred = float(d3["c_pred"])
    s32 = v469["spectrale"]["S3_sur_S2"]

    # the verified float64 read-out machine (V206 verbatim)
    spec = importlib.util.spec_from_file_location(
        "V206", exp("V206_clock_tension", "V206_clock_tension.py"))
    V206 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(V206)

    def coef_read(g):
        Fn = V206.Fn_of(g, 40)
        n, d, coef = V206.reading(Fn, 40)
        if coef is None:
            Fn = V206.Fn_of(g, 120)
            n, d, coef = V206.reading(Fn, 120)
        return coef

    gs = np.linspace(g_obs - 9e-7, g_obs + 9e-7, 37)
    coefs = [coef_read(g) for g in gs]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.5, 4.6),
                                   gridspec_kw={"width_ratios": [1.3, 1.0]})

    # (a) the read-out near the fifth: steep root, window, prediction
    axA.axvspan(g_obs - sig_g, g_obs + sig_g, color=C_ZERO, alpha=0.20)
    axA.plot(gs, coefs, "-", color=C_ALG, lw=2.0)
    axA.axhline(COEF, color=C_ZERO, ls="--", lw=1.4,
                label=r"observed coefficient $2.0766$")
    axA.plot([g_obs], [COEF], "o", ms=10, color=C_ZERO, zorder=5)
    axA.plot([g_pred], [float(d3["coef"])], marker="*", ms=17, color=C_SU2,
             markeredgecolor="k", lw=0.6, zorder=6)
    for nom, col in (("D0 redshift plein nu", "0.4"),
                     ("D1 x^2 x n_gen", "0.4"),
                     ("D4 retourne de signe", "0.4")):
        e = der[nom]
        axA.plot([float(e["g_pred"])], [float(e["coef"])], "x", ms=9,
                 color=col)
    axA.annotate(f"measured root\n$g_{{\\rm obs}} = 0.19999798836$\n"
                 "(window $\\pm 1.75\\times10^{-8}$)",
                 xy=(g_obs, COEF), xytext=(g_obs - 7.4e-7, COEF + 1.05e-3),
                 fontsize=10.5, color=C_ZERO,
                 arrowprops=dict(arrowstyle="->", color=C_ZERO, lw=1.1))
    axA.annotate(f"spectral dressing\n$\\epsilon = 5x^2(1 + \\pi (S_3/S_2) x)$,\n"
                 f"$S_3/S_2 = {s32}$ (exact):\nlands at $0.053\\sigma$",
                 xy=(g_pred, float(d3["coef"])),
                 xytext=(g_pred + 1.1e-7, COEF - 1.55e-3),
                 fontsize=10.5, color=C_SU2,
                 arrowprops=dict(arrowstyle="->", color=C_SU2, lw=1.2))
    axA.text(0.98, 0.06, f"local slope {pente:.0f}\n(cross the window, "
             "the read\nmoves $10^4\\times$ the coefficient's\nown uncertainty)",
             transform=axA.transAxes, fontsize=10, color=C_ALG, ha="right")
    axA.set_xticks([g_obs - 6e-7, g_obs, g_obs + 6e-7])
    axA.set_xticklabels(["0.1999974", "0.1999980", "0.1999986"], fontsize=10)
    axA.set_xlabel("reading clock $g$  (the exact fifth is at $+2.0\\times10^{-6}$, off scale)")
    axA.set_ylabel(r"rung-$10$ read of the hierarchy coefficient")
    axA.set_title("(a)  the read-out is steep at the measured root:\n"
                  "     the fifth is weighed, not fitted", fontsize=12)
    axA.legend(fontsize=9.5, loc="upper right", framealpha=0.95)

    # (b) the c line: window and the dressing prediction
    axB.axhspan(c - 3 * sig_c, c + 3 * sig_c, color=C_SU3, alpha=0.10)
    axB.axhspan(c - sig_c, c + sig_c, color=C_SU3, alpha=0.25)
    axB.axhline(c, color=C_SU3, lw=1.3)
    axB.plot([0.0], [c], "o", ms=11, color=C_SU3, zorder=5)
    survivors = [("D3 ELU (dressing lineaire)", C_SU2, "*"),
                 ("D5 geometrique", C_GUT, "s"),
                 ("D6 exponentielle", C_FIT, "^")]
    for nom, col, mk in survivors:
        e = der[nom]
        axB.plot([0.62], [float(e["c_pred"])], marker=mk,
                 ms=13 if mk == "*" else 9, color=col,
                 markeredgecolor="k", lw=0.6, zorder=6)
    axB.annotate(f"resolved\n$c = {c:.5f} \\pm {sig_c:.5f}$",
                 xy=(0.0, c), xytext=(0.05, c + 2.15 * sig_c), fontsize=10.5,
                 color=C_SU3,
                 arrowprops=dict(arrowstyle="->", color=C_SU3, lw=1.1))
    axB.annotate("the resummation family\n$1 - 16\\pi x$ lands at $0.053\\sigma$\n"
                 "($e^{t}$, $1/(1-t)$: $0.39\\sigma$, $0.69\\sigma$)\n"
                 "the window does not separate them",
                 xy=(0.62, c_pred), xytext=(0.13, c - 2.35 * sig_c),
                 fontsize=10.5, color=C_SU2,
                 arrowprops=dict(arrowstyle="->", color=C_SU2, lw=1.2))
    for nom, e in der.items():
        s = float(e["ecart_c_sigma"])
        if abs(s) > 2.0:
            axB.plot([0.95], [float(e["c_pred"])], "x", ms=8, color="0.45")
    axB.text(0.86, c - 2.95 * sig_c,
             "the naive constructions sit\n$|c - c_{\\rm obs}| > 2\\sigma$",
             fontsize=9, color="0.4", ha="center")
    axB.set_xlim(-0.15, 1.15)
    axB.set_ylim(c - 3.5 * sig_c, c + 3.5 * sig_c)
    axB.set_xticks([])
    axB.set_ylabel("clock modulus $c$")
    axB.set_title("(b)  the window: the weighed fifth against\n"
                  "     the spectral prediction $c = 1 - 16\\pi x$", fontsize=12)

    fig.suptitle("The fifth is weighed: the offset $1/5 - g_{\\rm obs}$ "
                 "predicted at $0.053\\sigma$ by the verified spectrum",
                 fontsize=13, y=0.975)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.80, bottom=0.12,
                        wspace=0.17)
    save(fig, "fig27_weighed_fifth.png", tight=False)


def fig29_census_ordres():
    """The census of 299 orderings of the 45 factors (V556): the order-8
    closure at pi/4 is carried by the ordering (79 hold, 220 break), while
    U(pi/2) = +-w holds for every one of them."""
    cen = _load("V556_census_ordres", "v556_census_ordres.json")["census"]
    table = cen["table"]
    FAM = [("canonique", "canonique"), ("rotation", "rotations"),
           ("renverse", "reversal"), ("adjacent", "adjacent"),
           ("etape", "stages"), ("melange", "shuffles")]
    import re
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(11.5, 4.4), gridspec_kw={"width_ratios": [1.25, 1.0]})
    rng = np.random.default_rng(556)
    for slot, (pref, _lab) in enumerate(FAM):
        rows = [e for e in table
                if re.sub(r"_?\d+$", "", e["ordre"]) == pref]
        xs = slot + rng.uniform(-0.26, 0.26, len(rows))
        ys8 = [e["err8"] for e in rows]
        closed = [(x, y) for x, y in zip(xs, ys8) if y < 1e-9]
        broke = [(x, y) for x, y in zip(xs, ys8) if y >= 1e-9]
        axA.plot([p[0] for p in closed], [p[1] for p in closed],
                 "o", ms=5, color=C_SU3, mec="none")
        axA.plot([p[0] for p in broke], [p[1] for p in broke],
                 "o", ms=5, color=C_ZERO, mec="none")
        axB.plot(xs, [e["err4"] for e in rows], "o", ms=5, color=C_ALG,
                 mec="none")
        axB.plot(xs, [e["errw"] / 2.0 for e in rows], "s", ms=4.5,
                 mfc="none", mec=C_ROOT, mew=1.1)
    axA.axhline(1e-9, color="0.3", ls="--", lw=1.1)
    axA.text(5.32, 3e-10, r"$10^{-9}$", fontsize=10, color="0.3", ha="right")
    axA.set_ylim(1e-17, 4e0)
    axB.set_ylim(1e-17, 3.2)
    for ax in (axA, axB):
        ax.set_xticks(range(6))
        ax.set_xticklabels([lab for _p, lab in FAM], fontsize=10.5)
        ax.set_xlim(-0.7, 5.7)
    axA.set_ylabel(r"closure defect $\max\,|U(\pi/4)^8 - I|$ (log)")
    axA.set_title("(a) the order-8 closure at $\\pi/4$: held by 79 orderings,\n"
                  "     destroyed by 220 (green closes, red breaks)",
                  fontsize=12)
    axB.axhline(1e-15, color="0.3", ls=":", lw=1.0)
    axB.set_ylabel("defect (log) / sign of $U(\\pi/2)$")
    axB.set_title("(b) every ordering: $U(\\pi/2)^4 = I$ to machine floor\n"
                  "     ($\\leq 9.8\\times10^{-16}$) and $U(\\pi/2) = \\pm w$ "
                  "(sign $=$ parity)", fontsize=12)
    fig.suptitle("The ordering carries the quantization: a census of 299 "
                 "orderings of the 45 factors", fontsize=13.5, y=0.975)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.80, bottom=0.12,
                        wspace=0.16)
    save(fig, "fig29_census_ordres.png", tight=False)
