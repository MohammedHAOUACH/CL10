# CL10 / simulation/entanglement - the pair and the local field

**What it shows.** Two entangled particles on the construction's certified
structure (the certified 45 list - the canonical ordering - and the certified
channel decomposition, the charge table of the 16), and the electromagnetic
field - the construction's own U(1), the certified charge table - applied as a
**local unitary on particle A only**. What moves, what does not, is the
literature's answer and the construction's own law, read off the parsed books:

- the pair's entanglement entropy vs the field strength: **FLAT** (the
  literature's local-unitary invariance; and the house's law - the entropy is
  the log of the channel dimension, pinned at the bound);
- the acted particle's local state: **MOVES** (its basis rotates with its
  certified charge);
- the far particle's reduced state: **FLAT** (the no-communication theorem -
  the honest answer to "influence l'autre");
- the joint correlations in fixed bases (the correlators, the CHSH-type sums):
  **MOVE** - the real influence, visible in coincidence only;
- the conditioned state at B given an outcome at A: **MOVES** (the steering;
  the papers name the outcome rule an input projection - O9 - never a
  derivation);
- the local decoherence panel (the literature's ESD door): the entanglement
  decays and can die at finite strength - booked as measured.

**What is CL10.** The 45 list, the channel structure and its multiplicities,
the charge table, the closed forms (`ln 45 = 2 ln 3 + ln 5`,
`ln 90 = ln 2 + ln 45`), the fusion rows, the growth, the census - all parsed
from `LEAN/CL10/*.lean` and `export_data.py`'s books at run time, never typed.
The zero-field anchors reproduce the parsed books exactly - that assertion is
the simulation's consistency guard.

**What is input.** The field is the certified U(1) generator acting on one
side (block-diagonal phases on the channels via the certified charges); the
dephasing channel and the conditioned panel are named inputs (the literature's
channels; the papers' O9 names the outcome rule as an input projection). The
seed is pinned; the run is deterministic; the backend is the shared core.

**Run.** `python -m simulation.entanglement` (the batch, the verified path);
`--interactive` for the live window (needs a display); `--table-only` for the
measurement table; `--video` for the time photos and the mp4 (the scene rendered
off-screen, the stills at the five key frames, `video/` git-ignored);
`--simulate` for the **real simulation** — pairs emitted one at a time (the
Tonomura genre of `young`), flying apart on the house lattice, measured at the
dials event by event, the marginals staying flat (the no-communication theorem
RENDERED by the accumulation) while the joint table fills up following the
house's law; the verdict JSON lands in `results/`. The literature consulted before the run (local-unitary
invariance of the entanglement measures; the no-communication theorem; the ESD
under local decoherence - Almeida et al., Science 316, 5799 (2007); the local
control in spin chains; the steering/RSP needing classical communication) is
recorded in `review/pre_registrations.md`, suite 40.

The production figure `doc/figures/fig35_local_field_one_leg.png` is a product
of the experiment `experiments/beyond_step/V582_entangled_pair_local_field/`
(the house's rule: the physics is the same code as the paper's figures - the
experiment calls this package).
