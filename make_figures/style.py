"""Shared style: rcParams, the provenance colour system, the save helper."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from cl10.paths import exp  # noqa: E402,F401  re-exported for the figure modules

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "doc", "figures")


plt.rcParams.update({
    "figure.figsize": (5.4, 3.8),
    "figure.dpi": 150,
    "savefig.dpi": 200,
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 13,
    "axes.titlesize": 14,
    "axes.labelsize": 13,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 11.5,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linestyle": ":",
    "axes.axisbelow": True,
    "axes.unicode_minus": False,
    "lines.linewidth": 1.8,
})
os.makedirs(OUT, exist_ok=True)

# consistent 0-parameter palette
C_GUT = "#1f77b4"     # blue
C_SU2 = "#ff7f0e"     # orange
C_SU3 = "#2ca02c"     # green
C_ROOT = "#7f1c8b"    # purple (the one object / the root)
C_ZERO = "#d62728"    # red (the 0-parameter points / the measured)

# the provenance palette (Section 13)
C_ALG = "#1f4e79"     # algebraic (derived, 0-parameter)
C_CONV = "#e67e22"    # conventional (mapping choices)
C_FIT = "#c0392b"     # fitted coefficients
C_OPEN = "#7f8c8d"    # open residuals


def save(fig, name, tight=True, also=None):
    """``bbox_inches='tight'`` crops the outer margins - except for figures
    with 3D axes, where mplot3d draws its scene outside the axes bbox and
    matplotlib computes a wrong tight box (the panel shrinks and a white
    band opens above the titles).  Those figures place everything
    themselves (subplots_adjust) and save with tight=False.

    ``also`` writes the same rendering a second time under the *short*
    paper's own figure number: ``publication/figures_extra/`` holds those
    three renumbered copies beside the five that
    ``publication/make_figures_exact.py`` draws there, and
    ``publication/build.sh`` copies the directory into ``build/figures``
    after ``doc/figures`` (no basename collides)."""
    path = os.path.join(OUT, name)
    if tight:
        fig.savefig(path, bbox_inches="tight", facecolor="white")
    else:
        fig.savefig(path, facecolor="white")
    if also is not None:
        extra = os.path.join(ROOT, "publication", "figures_extra")
        os.makedirs(extra, exist_ok=True)
        second = os.path.join(extra, also)
        if tight:
            fig.savefig(second, bbox_inches="tight", facecolor="white")
        else:
            fig.savefig(second, facecolor="white")
        print("  wrote", second)
    plt.close(fig)
    print("  wrote", path)
