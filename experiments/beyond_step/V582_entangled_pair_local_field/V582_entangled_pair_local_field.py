#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
CL10 - V582: the entangled pair under a local field (the fourth live simulation;
regenerates Fig. 35).

**What this experiment is.**  The production measurement of `simulation/entanglement`
(suite 40, `review/pre_registrations.md` - inscribed AVANT execution). Two
entangled particles on the construction's certified structure (the certified 45
list, the certified charge table of the 16, the books parsed from `LEAN/CL10/Data.lean`
and `CL10/Matter.lean` - never typed), and the electromagnetic field - the
construction's own U(1), the certified charge table - applied as a LOCAL unitary
on particle A. The physics is the same code as the paper's figure (the house's
rule): this experiment calls the package, and **the figure itself is regenerated
here** (`doc/figures/fig35_local_field_one_leg.png` + the meta JSON in this
experiment's `results/`), so the published figure is a *product of the
experiment*, like the other figures of the suite.

**What is measured (the answers booked as measurements at inscription, nothing
fitted):**

1. the pair's entanglement entropy vs the field strength on A: FLAT (the
   literature's local-unitary invariance - the monotone axioms; and the house's
   law: the entropy is the log of the dimension, pinned at the bound);
2. the acted particle's fixed-basis coherence: ROTATES with its certified charge;
3. the far particle's reduced state: FLAT (the no-communication theorem - the
   honest answer to "influence l'autre");
4. the joint correlator in fixed bases: MOVES (the real influence, visible in
   coincidence only);
5. the conditioned state at B given an outcome at A (the input projection the
   papers name O9): MOVES (the steering; an input, named, never a derivation);
6. the local decoherence panel (the literature's ESD door - Almeida et al.,
   Science 316, 5799 (2007), a named input channel): the entanglement decays
   and dies at finite strength;
7. the zero-field consistency: the parsed books reproduced (the bounds at the
   certified dimensions, the growth, the closed forms, the census) - the
   simulation asserts its own consistency against the artefacts.

**Honest provenance.** The state at zero field is the certified equality case
(the canonical purification of the certified channel mixture - the equality case
of the law proved once in `CL10/Entangle.lean`); the sweeps run on a generic
seeded state (the seed pinned in the panel - determinism, two runs md5-compared).
The field, the dephasing channel and the conditioned panel are the literature's
named objects; the certified data is parsed, never typed.

**Run** (from the repo root):

    python3 experiments/beyond_step/V582_entangled_pair_local_field/V582_entangled_pair_local_field.py

-> the verdict `results/V582_entangled_pair_local_field.json`
+ the figure `doc/figures/fig35_local_field_one_leg.png` and the run metadata
`results/fig35_local_field_one_leg.meta.json`.
"""

import json
import os
import sys
import time

import numpy as np
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, ROOT)

from simulation.entanglement import backend as B      # noqa: E402
from simulation.entanglement import books as BOOKS     # noqa: E402
from simulation.entanglement import physics as P       # noqa: E402
from simulation.entanglement import panels as PANELS   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_PNG = os.path.join(ROOT, "doc", "figures", "fig35_local_field_one_leg.png")
OUT_META = os.path.join(HERE, "results", "fig35_local_field_one_leg.meta.json")


def main():
    t0 = time.time()
    with open(os.path.join(ROOT, "simulation", "entanglement", "config.yaml")) as f:
        cfg = yaml.safe_load(f)

    data = P.measure(cfg)

    # G1 - the backend printed, the runtime booked < 60 s (the card below the
    # gate is occupied by the inference engine; numpy on the shared core)
    backend = B.backend_name()
    print("[v582] backend=%s  %s   (the physics core runs on numpy; the card below "
          "the gate is occupied by the inference engine, as booked at inscription)"
          % (backend, B.gpu_info()))

    # G2 - the guards booked as measurements (the answers frozen at inscription)
    checks = []

    def guard(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})
        print("  %-4s %s" % ("ok" if ok else "FAIL", name))
        return bool(ok)

    pan = data["panels"]
    margin = float(cfg["movement_margin"])
    guard("G2-1-entropie-plate: l'entropie du couple ne bouge pas sous le champ local (invariance litteraire; la loi de la maison: log de la dimension)",
          pan["entropy_flat"], "span < %.0e" % margin)
    guard("G2-2-coherence-locale-tourne: la coherence en base fixe du membre frappe bouge avec sa charge certifiee",
          pan["acted_moves"], "span > %.0e" % margin)
    guard("G2-3-membre-distant-plat: la purete du membre NON frappe ne bouge pas (theoreme de non-communication)",
          pan["far_flat"], "span < %.0e" % margin)
    guard("G2-4-correlateur-conjoint-bouge: l'observable conjointe en bases fixes bouge avec le champ (l'influence reelle, en coincidence seulement)",
          pan["joint_moves"], "span > %.0e" % margin)
    guard("G2-5-conditionne-bouge: l'etat conditionne de B etat par etat conditionne en A bouge (steering - entree nommee O9)",
          pan["conditioned_moves"], "purity conditionne %.6f vs reference %.6f"
          % (data["conditioned_purity"], data["_far_purity_generic"]))
    guard("G2-6-esd-decroit: le dephaseage local en A fait dcroitre l'intrication (la porte non-unitaire nommee; litterature ESD)",
          pan["esd_decays"], "point de mort au mesure: %s" % pan["esd_death_point"])
    guard("G2-7-coherence-livres: les livres parses reproduits (bornes aux dimensions certifiees, formes fermees, croissance)",
          all(bool(v) for v in data["checks"].values()),
          "; ".join("%s=%s" % (k, v) for k, v in sorted(data["checks"].items())))
    guard("G1-duree: le run sous 60 s (carte occupee, numpy sur le noyau partage)",
          time.time() - t0 < 60.0, "%.2f s" % (time.time() - t0))

    ok = all(c["ok"] for c in checks)

    # G4 - the figure, product of the experiment (like V62 for fig 2)
    PANELS.figure(cfg, data, OUT_PNG)
    meta = {
        "backend": backend,
        "gpu": B.gpu_info(),
        "seed": cfg["seed"],
        "system": {
            "pairs45_len": len(BOOKS.pairs45()),
            "census_channels": data["system"]["lists"]["entangleLinkPairCensus"],
            "sum_mrNr": sum(r[3] * r[2] for r in data["system"]["rows"]),
            "charge_table_fields": len(data["system"]["chB"]),
            "charge_vector_len": len(data["system"]["yA"]),
        },
        "zero_field_anchors": {k: (float(v) if isinstance(v, (int, float)) else v)
                               for k, v in sorted(data["anchors"].items())},
        "panels_verdicts": {k: (v if not isinstance(v, np.generic) else float(v))
                            for k, v in sorted(pan.items())},
        "field_sweep_n": len(data["sweep"]),
        "entropy_span": float(max(data["entropy_curve"]) - min(data["entropy_curve"])),
        "acted_span": float(max(data["acted_curve"]) - min(data["acted_curve"])),
        "far_span": float(max(data["far_curve"]) - min(data["far_curve"])),
        "joint_span": float(max(data["joint_curve"]) - min(data["joint_curve"])),
        "esd_curve": [float(x) for x in data["esd_curve"]],
        "movement_margin": margin,
        "note": ("computed by the V582 experiment from simulation.entanglement (the "
                 "fourth live simulation); the physics is the same code as the paper's "
                 "figure; every number parsed from LEAN/, never typed; the answers were "
                 "booked as measurements at inscription (suite 40) before execution"),
    }
    os.makedirs(os.path.dirname(OUT_META), exist_ok=True)
    with open(OUT_META, "w") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)
    print("[v582] wrote %s and %s" % (OUT_PNG, OUT_META), flush=True)

    verdict_names = [
        ("CHAMP-LOCAL-INVARIANCE-CONFIRMEE", checks[0]["ok"] and checks[2]["ok"]),
        ("CORRELATIONS-CONJOINTES-BOUGENT", checks[3]["ok"]),
        ("CONDTE-ENTREE-NOMMEE", checks[4]["ok"]),
        ("DECOHERENCE-ESD-CONSIGNEE", checks[5]["ok"]),
        ("COHERENCE-LIVRES-AU-SOL", checks[6]["ok"]),
    ]
    if not ok:
        verdict_names.append(("MACHINERY-BROKEN", True))

    verdict = {
        "id": "V582_entangled_pair_local_field",
        "tier": 1,
        "suite": 40,
        "property": None,
        "paper": True,
        "status": ("the fourth live simulation on the certified pair structure: the local "
                   "field on one particle leaves the pair entropy FLAT (the literature's "
                   "local-unitary invariance; the house's law), ROTATES the acted particle's "
                   "fixed-basis coherence, leaves the far particle's reduced state FLAT "
                   "(no-communication), MOVES the joint coincidence correlators; the "
                   "conditioned panel (the input O9) and the ESD door (named inputs) behave "
                   "as the literature books; the parsed books reproduced at zero field"),
        "verdicts": [n for n, o in verdict_names if o],
        "pass": ok,
        "checks": checks,
        "data": {
            "backend": backend,
            "gpu": B.gpu_info(),
            "seed": cfg["seed"],
            "zero_field_anchors": meta["zero_field_anchors"],
            "panels_verdicts": meta["panels_verdicts"],
            "entropy_span": meta["entropy_span"],
            "acted_span": meta["acted_span"],
            "far_span": meta["far_span"],
            "joint_span": meta["joint_span"],
            "esd_death_point": pan["esd_death_point"],
            "figure": {"png": os.path.relpath(OUT_PNG, ROOT), "meta": os.path.relpath(OUT_META, ROOT)},
            "provenance": {
                "data": "parsed from LEAN/CL10/Data.lean and CL10/Matter.lean, never typed",
                "state": "the certified equality case (the canonical purification of the certified channel mixture) - the books' readings pinned at the bounds; the sweeps on the seeded generic state (the seed pinned at inscription)",
                "field": "the construction's U(1), the certified charge table, applied as a LOCAL unitary on A - the literature's invariance is the measurement",
                "inputs": "the dephasing channel and the conditioned panel are named inputs (the literature's doors; the papers' O9 names the outcome rule as an input projection) - never derivations",
            },
            "ok": ok,
        },
        "wall_time": round(time.time() - t0, 3),
    }
    outdir = os.path.join(HERE, "results")
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "V582_entangled_pair_local_field.json")
    with open(path, "w") as f:
        json.dump(verdict, f, indent=2, ensure_ascii=False)

    print("=" * 72)
    print("V582 - the entangled pair under a local field (the fourth simulation)")
    print("=" * 72)
    for n, o in verdict_names:
        print("  VERDICT: %-40s %s" % (n, "ok" if o else "NO"))
    print("  PASS: %s   wall_time %.2f s   -> %s" % (ok, verdict["wall_time"], path))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
