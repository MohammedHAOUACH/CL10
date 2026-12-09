#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The certified books of the entangled-pair simulation: parsed, never typed.

Every number the simulation reads comes from `LEAN/` -- the books of
``CL10/Data.lean`` and the charge table of ``CL10/Matter.lean``, with the same
parse route ``make_figures/openings.py`` uses for the publication figures (the
house's rule: the physics is the same code as the figures, so a simulation and
its figure cannot disagree).  Nothing here is hard-coded; the module asserts
what it parses.
"""

import json
import os
import re
from fractions import Fraction

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LEAN = os.path.join(ROOT, "LEAN")
MOD = os.path.join(LEAN, "CL10")

PAIR_RE = re.compile(r"def pairs45 : List Nat := \[([0-9,\s]+)\]")
BOOK_RE = re.compile(r"^def (entangle\w+) : Rat := (-?\d+) / (\d+)$", re.M)
LIST_RE = re.compile(r"^def (entangle\w+) : List Nat := \[([0-9,\s]+)\]$|^def (entangle\w+) : List Nat := \[([0-9,\s]+)\]", re.M)
FUSION_RE = re.compile(r"^def entangleFusionRows : List \(Nat × Nat × Nat × Nat\) := \[(.*?)\n\s*\]", re.S | re.M)
ROW_RE = re.compile(r"\((\d+), (\d+), (\d+), (\d+)\)")
LISTLIT_RE = re.compile(r"^def (entangle\w+) : List Nat := \[([0-9,\s]+)\]", re.M)
SMFIELDS_RE = re.compile(r"^def smFields : List \(Int × Int × Rat × Nat\) :=\s*\[(.*?)\]", re.M | re.S)
FIELDROW_RE = re.compile(r"\((-?\d+), (\d+), (-?\d+)(?: / (\d+))?, (\d+)\)")
GRAVBOOK_RE = re.compile(r"^def (gravity\w+) : Rat := (\d+) / (\d+)$", re.M)


def _src(mod):
    with open(os.path.join(MOD, mod + ".lean"), encoding="utf-8") as fh:
        return fh.read()


def pairs45():
    """The certified lexicographic list of the 45 plane factor codes
    (`CL10/Data.lean:pairs45`), read as the canonical ordering."""
    codes = [int(t) for t in PAIR_RE.search(_src("Data")).group(1)
             .replace("\n", " ").split(",") if t.strip()]
    assert len(codes) == 45, codes
    return np.array(codes)


def commute_table(codes):
    """`T[i, j]`: the two plane factors commute exactly when their generator
    pairs share no generator - the predicate `shared p q == 0` that
    `CL10/Precision.lean` decides in the kernel."""
    gen = [(int(c) // 10, int(c) % 10) for c in codes]
    n = len(codes)
    T = np.ones((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j:
                T[i, j] = not ({gen[i][0], gen[i][1]} & {gen[j][0], gen[j][1]})
    return T


def books():
    """The entanglement books of `CL10/Data.lean` as exact rationals (the
    purity bounds the kernel brackets from the books)."""
    return {n: Fraction(int(a), int(b))
            for n, a, b in BOOK_RE.findall(_src("Data"))}


def lists():
    """The exact integer lists the books carry (the growth, the link-pair
    census, the chain kernels)."""
    out = {}
    for name, nums in LISTLIT_RE.findall(_src("Data")):
        out[name] = [int(t) for t in nums.replace("\n", " ").split(",") if t.strip()]
    return out


def fusion_rows():
    """The six certified `(C2, d_r, N_r, m_r)` rows of the pair side shared
    with the link pair (`CL10/Data.lean:entangleFusionRows`)."""
    txt = FUSION_RE.search(_src("Data")).group(1)
    rows = [(int(a), int(b), int(c), int(d)) for a, b, c, d in ROW_RE.findall(txt)]
    assert len(rows) == 3, rows
    return rows


def charge_table():
    """The certified charge table `smFields` of `CL10/Matter.lean`: the six
    chiral fields `(su3 sign, su2 flag, Y, n)` -- the generator the U(1) field
    couples through.  Expanded by multiplicity, it is the 16."""
    txt = SMFIELDS_RE.search(_src("Matter")).group(1)
    rows = [(int(a), int(b),
             Fraction(int(c), int(d)) if d else Fraction(int(c)), int(n))
            for a, b, c, d, n in FIELDROW_RE.findall(txt)]
    assert len(rows) == 6, rows
    assert sum(r[3] for r in rows) == 16, rows
    return rows


def charge_vector():
    """The certified hypercharge on the 16-point basis: each field's Y, taken
    with its multiplicity (6, 3, 3, 2, 1, 1).  Parsed, nothing typed."""
    y = []
    for _su3, _su2, Y, n in charge_table():
        y += [Y] * n
    assert len(y) == 16, len(y)
    return y


def gravity_books():
    """The entropy books (the closed forms the module brackets): `ln 45`,
    `ln 90` (the pair bound), the saturated mixture."""
    return {n: Fraction(int(a), int(b))
            for n, a, b in GRAVBOOK_RE.findall(_src("Data"))}


if __name__ == "__main__":
    b = books()
    L = lists()
    rows = fusion_rows()
    ct = charge_table()
    gv = gravity_books()
    print("books        :", {k: str(v) for k, v in sorted(b.items())})
    print("lists        :", {k: v for k, v in sorted(L.items())})
    print("fusion rows  :", rows, "sum m_r N_r =", sum(r[3] * r[2] for r in rows))
    print("charges      :", ct)
    print("gravity books:", {k: str(v) for k, v in sorted(gv.items())})
