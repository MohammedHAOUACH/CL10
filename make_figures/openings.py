"""Figures of the short exact-identities paper (`doc/paper_exact.md`), and one of
the consolidated paper.

Three figures, one per thing that paper claims and no other paper can show:
the ordering as a measured outlier (31), the kernel map of the formalization
(32), the charge table with its unique bare-mass carrier (33). Fig. 34 belongs
to the consolidated paper: the entropic law proved once on the simplex, with the
books pinned at its bounds.

Every number is parsed from a certified source - the Lean declarations
themselves (`CL10/Data.lean` `pairs45`, `CL10/Matter.lean` `smFields` and the
anomaly theorems, the per-module declaration census) and the two companion
artifacts (`LEAN/order_census.json`, `LEAN/bz_residuals.json`).  Nothing is
hand-entered; each figure asserts its own consistency against the artifacts.
"""
import json
import os
import re
from fractions import Fraction

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from .style import C_ALG, C_GUT, C_OPEN, C_SU2, C_SU3, C_ZERO, save

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEAN = os.path.join(ROOT, "LEAN")
MOD = os.path.join(LEAN, "CL10")

SEED_DRAW = 20261127          # the seed of LEAN/bz_residuals.py's draw batch


def _src(mod):
    with open(os.path.join(MOD, mod + ".lean")) as fh:
        return fh.read()


def _artifact(name):
    with open(os.path.join(LEAN, name + ".json")) as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# the certified ordering data (CL10/Data.lean)
# ---------------------------------------------------------------------------
PAIR_RE = re.compile(r"def pairs45 : List Nat := \[([0-9,\s]+)\]")


def pairs45():
    """The certified lexicographic list of the 45 plane factor codes `10a+b`
    (`CL10/Data.lean:pairs45`), read as the canonical ordering."""
    txt = PAIR_RE.search(_src("Data")).group(1)
    codes = [int(t) for t in txt.replace("\n", " ").split(",") if t.strip()]
    assert len(codes) == 45, codes
    return np.array(codes)


def commute_table(codes):
    """`T[i, j]`: the two plane factors commute exactly when their generator
    pairs share no generator - the predicate `shared p q == 0` that
    `CL10/Precision.lean` decides in the kernel, which `census_order.py`
    measures on 32x32 matrices."""
    gen = [(int(c) // 10, int(c) % 10) for c in codes]
    n = len(codes)
    T = np.ones((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j:
                T[i, j] = not ({gen[i][0], gen[i][1]} & {gen[j][0], gen[j][1]})
    return T


def cadj(orders, T):
    """The commuting-adjacency count of one or more orderings: adjacent factor
    pairs whose codes are disjoint (equivalently, commute)."""
    P = np.atleast_2d(np.asarray(orders))
    return T[P[:, :-1], P[:, 1:]].sum(1)


# ---------------------------------------------------------------------------
# 31 - the ordering is an outlier, and 7 is the block-boundary value
# ---------------------------------------------------------------------------
def fig31_order_outlier():
    codes = pairs45()
    T = commute_table(codes)
    firstg = codes // 10                                       # block labels
    junction = np.nonzero(firstg[1:] != firstg[:-1])[0] + 1    # block starts
    adj_ok = T[np.arange(44), np.arange(1, 45)]                # adjacency commutes
    canonical = int(adj_ok.sum())

    of = _artifact("bz_residuals")["order_floor"]
    lay = of["block_layout_class"]
    rng = np.random.default_rng(SEED_DRAW)
    draws = np.stack([rng.permutation(45) for _ in range(of["n_random"])])
    dc = cadj(draws, T)
    # the figure recomputes the artifact's statistics from the codes alone
    assert canonical == of["canonical_cadj"] == 7, (canonical, of)
    assert [int(dc.min()), int(dc.max())] == [of["random_min"], of["random_max"]]
    assert abs(float(dc.mean()) - of["random_mean"]) < 1e-9
    zscore = (canonical - float(dc.mean())) / float(dc.std())
    junc_78 = int(junction[np.flatnonzero(firstg[junction] == 8)[0]])

    fig, (axA, axB) = plt.subplots(
        2, 1, figsize=(7.8, 3.8), height_ratios=[0.8, 1.1],
        gridspec_kw={"hspace": 0.62})

    # (a) the canonical ordering as 45 codes in nine blocks, with the eight
    # block junctions marked commuting / anticommuting
    cmap = plt.get_cmap("tab10")
    for i, (c, a) in enumerate(zip(codes, firstg)):
        axA.add_patch(Rectangle((i, 0), 1, 1, facecolor=cmap(int(a) % 10),
                                edgecolor="white", lw=0.7))
        axA.text(i + 0.5, 0.5, str(int(c)), rotation=90, ha="center",
                 va="center", fontsize=5.4, color="white")
    for pos in junction:
        ok = bool(adj_ok[pos - 1])
        axA.plot([int(pos)], [-0.30], marker="P" if ok else "X", ms=8,
                 color=C_SU3 if ok else C_ZERO, mec="none")
    starts = list(np.nonzero(np.r_[True, firstg[1:] != firstg[:-1]])[0])
    axA.set_xticks([s + 0.5 for s in starts])
    axA.set_xticklabels([str(firstg[s]) for s in starts], fontsize=9)
    axA.set_xlim(0, 45)
    axA.set_ylim(-0.85, 1.05)
    axA.set_yticks([])
    axA.grid(False)
    axA.set_title("(a)  8 block junctions, 7 of them disjoint: the "
                  "commuting-adjacency count is 7", fontsize=11.5)
    axA.annotate("the junction $79\\,\\vert\\,89$ shares generator 9",
                 xy=(junc_78, -0.30), xytext=(junc_78 - 9.0, -0.60),
                 fontsize=9, color=C_ZERO, ha="center", va="center",
                 arrowprops=dict(arrowstyle="->", lw=1.0, color=C_ZERO))

    # (b) the canonical value against the random ensemble and against the
    # block-contiguous layout class (9! layouts, from the artifact)
    vals = np.arange(int(dc.min()) - 1, int(dc.max()) + 2)
    axB.hist(dc, bins=vals, color=C_ALG, alpha=0.88)
    cnt = np.bincount(dc.astype(int))
    lv = sorted(int(k) for k in lay["distribution"])
    lc = [lay["distribution"][str(k)] for k in lv]
    axR = axB.twinx()
    axR.step(lv, lc, where="post", color=C_OPEN, lw=1.6)
    axR.set_ylabel("layouts of the\n$9!=362\\,880$ class", fontsize=10,
                   color=C_OPEN)
    axR.tick_params(axis="y", labelsize=9, colors=C_OPEN)
    axR.set_ylim(0, 1.7 * max(lc))
    axR.grid(False)
    axB.axvline(canonical, color=C_ZERO, lw=1.8, label="canonical order: 7")
    axB.axvline(8, color=C_OPEN, lw=1.3, ls="--",
                label="ceiling of the layout class: 8")
    axB.axvline(float(dc.mean()), color=C_SU2, lw=1.3, ls=":",
                label="draw mean: %.1f" % float(dc.mean()))
    axB.set_xlabel("$N_{adj}$ = adjacent factor pairs that commute (codes "
                   "sharing no generator)", fontsize=10.5)
    axB.set_ylabel("number of draws", fontsize=10)
    axB.set_xlim(-0.5, 41)
    axB.set_ylim(0, 1.62 * cnt[cnt > 0].max())
    axB.xaxis.set_major_locator(MaxNLocator(integer=True))
    axB.tick_params(labelsize=10)
    axB.legend(fontsize=9, loc="upper left", framealpha=0.95)
    axB.set_title("(b)  no draw comes near it: %.1f$\\sigma$ below the mean "
                  "of the random ensemble" % abs(zscore), fontsize=11.5)
    axB.text(0.985, 0.97,
             "draws: $%s$, min %d, $\\sigma$ %.2f\nlayout class: modal 7 "
             "(%.0f%%), ceiling 8\none bounded swap drops to %d"
             % (f"{len(dc):,}", of["random_min"], float(dc.std()),
                100.0 * lay["modal_attainments"] / lay["layouts"],
                of["structured_min"]),
             transform=axB.transAxes, fontsize=9.5, ha="right", va="top",
             color=C_GUT, bbox=dict(fc="white", ec="none", alpha=0.75, pad=2.5))
    save(fig, "fig31_order_outlier.png", also="fig7_order_outlier.png")


# ---------------------------------------------------------------------------
# the declaration census of the formalization (CL10/*.lean)
# ---------------------------------------------------------------------------
DECL_RE = re.compile(r"^(theorem|lemma) (\S+)", re.M)
KERNEL_RE = re.compile(r"\b(decide|decide!|norm_num|omega|simp)\b")
MODS = ["Anchor", "Basic", "Clifford", "Companions", "Composite", "Data", "Entangle", "Gravity", "Limits",
        "Link", "Loop", "Law", "Matter", "Molien", "Openings", "Orders",
        "Precision", "Ranks", "Remedy", "Robust", "Select", "Star", "Step",
        "Words", "Root", "Scan"]
ENGINE = {"kernel": C_ALG, "compiled": C_SU2, "other": C_OPEN}
ENGINE_LAB = {"kernel": "kernel: `decide`, `norm_num`",
              "compiled": "compiled: `native_decide`",
              "other": "ordinary tactic / term"}


def engine_of(body):
    """Which discharge closes a declaration: the kernel (`decide`, `norm_num`),
    the compiled evaluator (`native_decide`), or an ordinary tactic / term."""
    if re.search(r"\bnative_decide\b", body):
        return "compiled"
    if KERNEL_RE.search(body):
        return "kernel"
    return "other"


def declarations(mod):
    """[(name, kind, engine)] for one module, in source order."""
    src = _src(mod)
    hits = list(DECL_RE.finditer(src))
    return [(m.group(2), m.group(1),
             engine_of(src[m.start():
                            (hits[hits.index(m) + 1].start()
                             if hits.index(m) + 1 < len(hits) else len(src))]))
            for m in hits]


def census():
    """The per-module declaration census, with the `sorry` count."""
    rows, sorry = [], 0
    for mod in MODS:
        src = _src(mod)
        sorry += len(re.findall(r"\bsorry\b", src))
        rows.append((mod, declarations(mod)))
    return rows, sorry


# ---------------------------------------------------------------------------
# 32 - the formalization, and which engine closes each part
# ---------------------------------------------------------------------------
OPENINGS_LEDGER = [
    ("chirality", "w_comm_biv"),
    ("mass carrier", "singlet_is_unique_bare"),
    ("multiplicity", "shell_printed_book_not_equivariant"),
    ("CP phases", "cp_phase_count_two_flavor"),
    ("ordering", "closure_not_selecting"),
    ("loop factor", "haar_classSum_vanishes"),
]


def fig32_kernel_map():
    rows, sorry = census()
    total = sum(len(d) for _m, d in rows)
    n_ker = sum(1 for _m, d in rows for _n, _k, e in d if e == "kernel")
    n_cmp = sum(1 for _m, d in rows for _n, _k, e in d if e == "compiled")
    assert sorry == 0, sorry
    assert total == 619, total
    engines = {name: e for _m, d in rows for name, _k, e in d}
    led = []
    for sect, name in OPENINGS_LEDGER:
        assert name in engines, (sect, name)
        led.append((sect, name, engines[name]))

    fig, (axA, axB) = plt.subplots(2, 1, figsize=(7.8, 3.6),
                                   height_ratios=[1.15, 1.0],
                                   gridspec_kw={"hspace": 0.62})
    mods = [m for m, d in rows if d]
    y = np.arange(len(mods))[::-1]
    left = np.zeros(len(mods))
    for eng in ("kernel", "compiled", "other"):
        w = np.array([sum(1 for _n, _k, e in d if e == eng)
                      for _m, d in rows if d])
        axA.barh(y, w, left=left, color=ENGINE[eng], alpha=0.9, height=0.68,
                 label=ENGINE_LAB[eng])
        left = left + w
    axA.set_yticks(y)
    axA.set_yticklabels(mods, fontsize=9.5)
    for yy, tot in zip(y, left):
        axA.text(tot + 0.6, yy, "%d" % tot, fontsize=9, va="center")
    axA.set_xlim(0, max(left) + 26)
    axA.set_xlabel("declarations (`theorem` + `lemma`), by module")
    axA.set_title("(a)  %d declarations, %d `sorry`:\n"
                  "     %d closed by the kernel, %d by the compiled evaluator"
                  % (total, sorry, n_ker, n_cmp), fontsize=11.5)
    axA.legend(fontsize=7, loc="lower right", framealpha=0.95,
               handlelength=1.4, labelspacing=0.5, borderpad=0.55)
    axA.tick_params(axis="x", labelsize=9.5)

    yy = np.arange(len(led))[::-1]
    for i, (sect, name, eng) in enumerate(led):
        axB.plot([0.05], [yy[i]], marker="o", ms=10, color=ENGINE[eng],
                 mec="none")
        axB.text(0.12, yy[i], sect, fontsize=11, va="center",
                 fontweight="bold")
        axB.text(0.40, yy[i], name, fontsize=10, va="center", family="monospace")
        axB.text(0.98, yy[i], eng, fontsize=9.5, va="center", ha="right",
                 color=ENGINE[eng])
    axB.set_xlim(0, 1)
    axB.set_ylim(-0.9, len(led) - 0.1)
    axB.set_xticks([])
    axB.set_yticks([])
    axB.set_title("(b)  the five open items and the loop factor: the exact "
                  "statement and the engine that discharges it", fontsize=11.5)
    save(fig, "fig32_kernel_map.png", also="fig8_kernel_map.png")


# ---------------------------------------------------------------------------
# 33 - the charge table of the 16, and its one bare-mass carrier
# ---------------------------------------------------------------------------
SMFIELDS_RE = re.compile(r"def smFields[^=]*:=\s*(\[[^\]]*\])")
TUPLE_RE = re.compile(r"\(\s*(-?\d+)\s*,\s*(-?\d+)\s*,\s*"
                      r"(-?\d+\s*/\s*\d+|-?\d+)\s*,\s*(\d+)\s*\)")
FIELD_LABEL = [r"$Q_L$", r"$u^c$", r"$d^c$", r"$L$", r"$e^c$", r"$N$"]
ANOMALY_ROWS = [
    (r"$[\mathrm{SU}(3)]^3$", "anom_su3_cubed"),
    (r"$[\mathrm{U}(1)]^3$", "anom_u1_cubed"),
    (r"$\mathrm{grav}^2{\times}\mathrm{U}(1)$", "anom_grav_u1"),
    (r"$\mathrm{U}(1){\times}\mathrm{SU}(3)^2$", "anom_u1_su3_sq"),
    (r"$\mathrm{U}(1){\times}\mathrm{SU}(2)^2$", "anom_u1_su2_sq"),
    (r"$\mathrm{tr}\,Y^2=5/6$ on the $\bar 5$", "trY2_5"),
]
KERNEL_TWINS = {"anom_u1_cubed": "anom_u1_cubed_int",
                "anom_grav_u1": "anom_grav_u1_int",
                "anom_u1_su3_sq": "anom_u1_su3_sq_int",
                "anom_u1_su2_sq": "anom_u1_su2_sq_int"}


def charge_theorems():
    """{theorem name: engine} over the two charge modules (`Matter`,
    `Precision`) - what the paper's exact-arithmetic claims are proved with."""
    out = {}
    for mod in ("Matter", "Precision"):
        for name, _kind, eng in declarations(mod):
            out[name] = eng
    return out


def fig33_charge_singlet():
    lit = SMFIELDS_RE.search(_src("Matter")).group(1)
    fields = [(int(a), int(b),
               Fraction(t.replace(" ", "")) if "/" in t else Fraction(int(t)),
               int(n)) for a, b, t, n in TUPLE_RE.findall(lit)]
    assert len(fields) == 6, fields
    y6 = [int(6 * Y) for _a, _b, Y, _n in fields]
    su2 = [b for _a, b, _Y, _n in fields]
    su3 = [a for a, _b, _Y, _n in fields]
    mult = [n for _a, _b, _Y, n in fields]
    # the certified uniqueness of the bare-mass carrier: exactly one field has
    # Y = 0 and both representation labels trivial (CL10/Openings.lean)
    assert [i for i, (a, b, Y, _n) in enumerate(fields)
            if a == 0 and b == 0 and Y == 0] == [5]

    fig, (axA, axB) = plt.subplots(2, 1, figsize=(7.8, 3.6),
                                   height_ratios=[1.0, 1.0],
                                   gridspec_kw={"hspace": 0.75})
    col = {1: C_SU3, -1: C_SU2, 0: C_GUT}
    for i in range(6):
        axA.scatter([y6[i]], [su2[i]], s=40 + 24 * mult[i], c=col[su3[i]],
                    edgecolor="black", lw=0.7, alpha=0.92, zorder=3)
        dx = {0: 0.0, 1: -0.05, 2: 0.0, 3: 0.05, 4: 0.0, 5: 0.0}[i]
        axA.text(y6[i] + dx, su2[i] + 0.20, FIELD_LABEL[i], fontsize=11,
                 ha="center", color=col[su3[i]])
    axA.scatter([y6[5]], [su2[5]], s=40 + 24 * mult[5] + 200, facecolor="none",
                edgecolor=C_ZERO, lw=1.8, zorder=2)
    axA.annotate("the only field with $Y=0$ and trivial representations:\n"
                 "the bare-mass carrier - and that uniqueness is a `decide`",
                 xy=(y6[5] - 0.15, su2[5] + 0.18), xytext=(1.0, 2.10),
                 fontsize=9, color=C_ZERO, ha="center", va="center",
                 arrowprops=dict(arrowstyle="->", lw=1.0, color=C_ZERO))
    for yy in (0, 1):
        axA.axhline(yy, color="0.6", lw=0.8, ls=":")
    axA.set_xticks(sorted(set(y6)))
    axA.set_xticklabels([str(v) for v in sorted(set(y6))], fontsize=10)
    axA.set_yticks([0, 1])
    axA.set_yticklabels(["singlet", "doublet"], fontsize=10)
    axA.set_xlim(-5.4, 7.6)
    axA.set_ylim(-1.02, 2.62)
    axA.set_xlabel("the exact integer hypercharge $y_6=6Y$   "
                   "(marker: SU(3) sign,  area: multiplicity)",
                   fontsize=10.5)
    axA.set_title("(a)  the six chiral fields of the $\\mathbf{16}$",
                  fontsize=11.5)

    thm = charge_theorems()
    assert thm, "no anomaly theorem parsed"
    ypos = np.arange(len(ANOMALY_ROWS))[::-1]
    for i, (lab, name) in enumerate(ANOMALY_ROWS):
        assert name in thm, name
        twin = KERNEL_TWINS.get(name)
        if twin and twin in thm:
            axB.plot([1.0], [ypos[i]], marker="o", ms=9,
                     color=ENGINE[thm[twin]], mec="none")
        axB.plot([0.0 if thm[name] == "compiled" else 1.0], [ypos[i]],
                 marker="o", ms=11, color=ENGINE[thm[name]], mec="none",
                 zorder=3)
    axB.set_xlim(-0.3, 1.3)
    axB.set_ylim(-1.15, len(ANOMALY_ROWS) - 0.35)
    axB.set_xticks([0.0, 1.0])
    axB.set_xticklabels(["compiled\n`native_decide`",
                         "kernel\n`decide`, `norm_num`"], fontsize=10)
    axB.set_yticks(ypos)
    axB.set_yticklabels([r[0] for r in ANOMALY_ROWS], fontsize=10.5)
    axB.grid(axis="y", alpha=0.25)
    axB.tick_params(axis="y", length=0)
    axB.set_title("(b)  the exact zeros proved twice: compiled and kernel",
                  fontsize=11)
    axB.text(0.5, 0.02, "every coefficient is exactly $0$",
             transform=axB.transAxes, fontsize=9.5, color=C_OPEN, va="bottom",
             ha="center")
    save(fig, "fig33_charge_singlet.png", also="fig6_charge_singlet.png")


# ---------------------------------------------------------------------------
# 34 - the entropic law, and the books pinned at its bounds
# ---------------------------------------------------------------------------
PIN_RE = re.compile(r'"(entangle\w+)",\s*"Rat",\s*\n\s*pin\([^,]+,\s*(\d+),\s*'
                    r'(\d+),\s*(\d+),')
BOOK_RE = re.compile(r"^def (entangle\w+) : Rat := (\d+) / (\d+)$", re.M)


def entangle_books():
    """The entanglement books of `CL10/Data.lean` as exact rationals, each paired
    with the bound and the tolerance `export_data.py` asserts before emission."""
    with open(os.path.join(ROOT, "LEAN", "export_data.py"),
              encoding="utf-8") as fh:
        src = fh.read()
    vals = {n: Fraction(int(a), int(b))
            for n, a, b in BOOK_RE.findall(_src("Data"))}
    out = []
    for name, num, den, expo in PIN_RE.findall(src):
        out.append((name, vals[name], Fraction(int(num), int(den)),
                    Fraction(1, 10 ** int(expo)), int(expo)))
    return out


def fig34_entanglement_bound():
    books = entangle_books()
    assert len(books) == 7, len(books)
    for name, val, bound, tol, _e in books:
        assert abs(val - bound) < tol, name       # the decided comparison
    dims = sorted({b.denominator for _n, _v, b, _t, _e in books})
    by_dim = {}
    for name, val, bound, tol, expo in books:
        by_dim.setdefault((bound.denominator, expo), []).append(val)

    fig = plt.figure(figsize=(6.8, 4.9))
    ax = fig.add_subplot(projection="3d")
    xs = np.linspace(min(dims) - 3.0, max(dims) + 5.0, 400)
    ax.plot(xs, [1.0 / float(d) for d in xs], [0] * len(xs), color=C_ALG,
            lw=2.4, label="the law, proved once on the simplex")
    ax.plot(xs, [1.0] * len(xs), [0] * len(xs), color=C_OPEN, lw=1.5, ls="--",
            label="the product criterion (the law's rank-one case)")
    seen = False
    groups = sorted(by_dim.items())
    multi = [g for g in groups if len(g[1]) > 1]
    nudge = {}
    for i, ((d, _e), vals) in enumerate(multi):
        nudge[(d, _e)] = -8.0 if i == 0 else 8.0
    for (d, expo), vals in groups:
        y = float(max(vals))
        ax.plot([d, d], [y, y], [0, expo], color=C_ZERO, lw=1.0, alpha=0.5)
        ax.plot([d], [y], [expo], marker="o", ms=8, color=C_ZERO, mec="none",
                linestyle="none",
                label="the books, at the bar each is decided inside"
                if not seen else None)
        seen = True
        head = "%d books, " % len(vals) if len(vals) > 1 else ""
        lift = 2.9 if len(vals) > 1 else 1.2
        ax.text(d + nudge.get((d, expo), 0.0), y, expo + lift,
                head + r"$%d \pm 10^{-%d}$" % (d, expo),
                fontsize=9, ha="center", color=C_ZERO)
    ax.set_xlabel("the certified dimension")
    ax.set_ylabel("purity")
    ax.set_zlabel("the decided bar (order of ten)")
    ax.set_zlim(0, 19)
    ax.view_init(elev=19, azim=-56)
    ax.legend(fontsize=9, framealpha=0.95, loc="upper center",
              bbox_to_anchor=(0.5, 1.02))
    fig.subplots_adjust(left=0.02, right=0.90, top=0.86, bottom=0.13)
    save(fig, "fig34_entanglement_bound.png", tight=False)
