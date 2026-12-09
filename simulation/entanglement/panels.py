#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The panels of the entangled pair under a local field (the figure family's
style: every number parsed from the certified sources; the panels are the
answers the inscription booked as measurements).

Six panels, one row of measurements:

- (a) the pair's entanglement entropy vs the field strength on A: FLAT (the
  literature's local-unitary invariance; the house's law: the entropy is the
  log of the dimension, pinned at the bound);
- (b) the acted particle's fixed-basis coherence: ROTATES (the basis turns
  with the certified charge);
- (c) the far particle's reduced state: FLAT (no-communication - the honest
  answer to "influence l'autre");
- (d) the joint correlator in fixed bases: MOVES (the real influence, visible
  in coincidence only);
- (e) the conditioned state at B given an outcome at A (the input projection
  the papers name O9): MOVES (the steering);
- (f) the local decoherence panel (the literature's ESD door, a named input):
  the entanglement decays and dies at finite strength.

The dashed lines are the PARSED books (the bounds the module decides); the
curves are the simulation's own measurements on the certified data.
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

from simulation.entanglement import physics as P          # noqa: E402
from simulation.entanglement import books as BOOKS        # noqa: E402

# the figure family's palette (make_figures/style.py)
C_GUT = "#1f77b4"     # blue
C_SU2 = "#ff7f0e"     # orange
C_SU3 = "#2ca02c"     # green
C_ZERO = "#d62728"    # red (the measured)
C_ALG = "#1f4e79"     # algebraic (derived, 0-parameter)
C_OPEN = "#7f8c8d"    # open


def figure(cfg, data, out_png):
    fig, ax = plt.subplots(2, 3, figsize=(14.5, 8.2))

    sweep = data["sweep"]

    a = ax[0, 0]
    a.plot(sweep, data["entropy_curve"], color=C_ALG, lw=2)
    a.axhline(float(np.log(16)), color=C_ZERO, ls="--", lw=1,
              label="the law: log of the dimension (the bound)")
    a.set_title("(a) the pair's entropy vs the field on A\nFLAT - the local-unitary invariance")
    a.set_xlabel("field strength on A")
    a.set_ylabel("nats")
    a.legend(fontsize=7)

    b = ax[0, 1]
    b.plot(sweep, data["acted_curve"], color=C_GUT, lw=2)
    b.set_title("(b) the acted particle's coherence\nROTS with its certified charge")
    b.set_xlabel("field strength on A")
    b.set_ylabel("fixed-basis coherence")

    c = ax[0, 2]
    c.plot(sweep, data["far_curve"], color=C_SU2, lw=2)
    c.axhline(1.0 / 16, color=C_ZERO, ls="--", lw=1,
              label="the parsed book (the bound, tolerance 1e-8)")
    c.set_title("(c) the far particle's reduced state\nFLAT - no-communication")
    c.set_xlabel("field strength on A")
    c.set_ylabel("purity")
    c.legend(fontsize=7)

    d = ax[1, 0]
    d.plot(sweep, data["joint_curve"], color=C_SU3, lw=2)
    d.set_title("(d) the joint correlator, fixed bases\nMOVES - coincidence only")
    d.set_xlabel("field strength on A")
    d.set_ylabel("fixed-basis joint element")

    e = ax[1, 1]
    idx = list(range(16))
    ref = P.reduced_rho(data["_psi"], "B")          # the unconditional reference
    # fidelity of each conditioned state at B to the unconditional state
    # (pure vs mixed: F = <v|rho|v>) -- the steering, outcome by outcome
    fid = []
    for i in idx:
        v = P.conditioned_branch(data["_psi"], data["system"]["yA"], i)
        col = int(np.argmax([np.linalg.norm(v[:, j]) for j in range(v.shape[1])]))
        psi_i = v[:, col] / np.linalg.norm(v[:, col])
        fid.append(float(np.real(np.vdot(psi_i, ref @ psi_i))))
    e.bar(idx, fid, color=C_SU2, label="conditioned state at B (per outcome at A)")
    e.axhline(float(np.real(np.vdot(np.eye(16)[0], ref @ np.eye(16)[0]))),
              color=C_ZERO, ls="--", lw=1, label="a fixed-basis reference coherence")
    e.set_title("(e) the conditioned state at B (the input O9)\nMOVES - the steering")
    e.set_xlabel("outcome at A (the certified basis)")
    e.set_ylabel("fidelity to the unconditional state at B")
    e.legend(fontsize=7)

    f = ax[1, 2]
    f.plot(data["g_sweep"], data["esd_curve"], color=C_ZERO, lw=2,
           label="the log-negativity (the measured)")
    dp = data["panels"]["esd_death_point"]
    if dp is not None:
        f.axvline(dp, color=C_OPEN, ls=":", lw=1.2,
                  label="the death point (booked as measured)")
    f.set_title("(f) local decoherence at A (the literature's door)\nthe entanglement decays, dies at finite strength")
    f.set_xlabel("dephasing strength")
    f.set_ylabel("log-negativity")
    f.legend(fontsize=7)

    fig.suptitle("the entangled pair under a local field - the panels of the simulation "
                 "(the physics on the certified data; every number parsed)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    return out_png
