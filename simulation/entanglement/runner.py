#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The runner for the entangled pair under a local field (CL10).

``python -m simulation.entanglement``            -> **headless**: the certified
    data parsed from `LEAN/`, the pair on its certified channel structure, the
    electromagnetic field (the construction's U(1) -- the certified charge table)
    applied as a LOCAL unitary on particle A, and the panels the physics
    predicts: the entanglement entropy FLAT (the local-unitary invariance), the
    acted particle's local basis ROTATING, the far particle's reduced state
    FLAT (no-communication), the joint correlations MOVING, the conditioned
    panel (the input projection named -- O9), and the dephasing panel (the
    literature's decoherence door).  Writes the panels figure and the run
    metadata; nothing is fitted.

``python -m simulation.entanglement --interactive`` -> the **live window**: the
    two particles on the lattice at the two ends of the contact bond, the
    photon packet (the free CL10 massless 3-D field, the same 6-neighbour
    leapfrog engine as `young` and `hydrogen`) fired at particle A, and the
    panels beside it.

``python -m simulation.entanglement --table-only`` -> no rendering: write the
measurement table (the panels' numbers) as the artefact.

``python -m simulation.entanglement --video`` -> the time photos and the mp4:
the scene rendered off-screen (the hydrogen genre), the packet of the free CL10
field fired at A, the live panels (the same physics module) printed per still,
the stills saved at the five key frames, the mp4 at the panel path.  ``video/``
is git-ignored; the physics is the same code.

Determinism: the seed pinned in `config.yaml`; the run on the shared core
(CuPy -> JAX -> NumPy); the physics identical on either backend.
"""

import os
import sys
import time

import numpy as np
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from simulation.entanglement import backend as B   # noqa: E402
from simulation.entanglement import books as BOOKS  # noqa: E402
from simulation.entanglement import physics as P    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def load_config():
    with open(os.path.join(HERE, "config.yaml")) as f:
        return yaml.safe_load(f)


def run_video(cfg):
    """The time photos and the mp4 (the hydrogen genre, the panel paths)."""
    import imageio
    from PIL import Image

    from . import scene as Scene          # the heavy import stays off the batch path

    sc_cfg = cfg["scene"]
    n_frames = int(sc_cfg["n_video_frames"])
    out_video = os.path.join(HERE, sc_cfg["out_video"])
    frames_dir = os.path.join(HERE, sc_cfg["out_frames"])
    os.makedirs(os.path.dirname(out_video), exist_ok=True)
    os.makedirs(frames_dir, exist_ok=True)

    sc = Scene.Scene(cfg, off_screen=True)
    writer = imageio.get_writer(out_video, fps=int(sc_cfg["fps"]),
                                codec="libx264", quality=8,
                                macro_block_size=1, pixelformat="yuv420p")
    sc.init_field()
    sc.emit_packet()
    stills = {0, n_frames // 4, n_frames // 2, 3 * n_frames // 4, n_frames - 1}
    t0v = time.time()
    for frame_idx in range(n_frames):
        sc.frame()                        # one leapfrog step + the live panels
        img = sc.overlay(sc.plotter.screenshot())   # the legend + the live panel (PIL)
        writer.append_data(img)
        if frame_idx in stills:
            Image.fromarray(img).save(
                os.path.join(frames_dir, "frame_%04d.png" % frame_idx))
            print("    still %04d  theta %+.4f  ent %.6f  cohA %+.6f  "
                  "purB %.6f  joint %+.6f"
                  % (frame_idx, sc.panel[0], sc.panel[1], sc.panel[2],
                     sc.panel[3], sc.panel[4]), flush=True)
        elif frame_idx % 24 == 0:
            print("  frame %3d/%d" % (frame_idx, n_frames), flush=True)
    writer.close()
    sc.close()
    print("  video -> %s  (%d frames, %.1f s)"
          % (out_video, n_frames, time.time() - t0v), flush=True)
    print("  stills -> %s" % frames_dir, flush=True)
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    cfg = load_config()

    # the GPU pin BEFORE the backend import (mirrors simulation/hydrogen)
    os.environ.setdefault("CUDA_VISIBLE_DEVICES", str(cfg.get("gpu", 1)))
    import importlib
    importlib.reload(B)

    table_only = "--table-only" in argv
    interactive = "--interactive" in argv
    video = "--video" in argv

    t0 = time.time()
    print("=" * 72)
    print("CL10 / simulation/entanglement -- the pair and the local field")
    print("=" * 72)
    print("  backend: %s   gpu: %s   seed: %s" % (B.backend_name(), B.gpu_id(),
                                                  cfg["seed"]))
    np.random.seed(int(cfg["seed"]))

    data = P.measure(cfg)
    print("  system (parsed, never typed):")
    print("    the certified 45 list     : %d codes (the canonical ordering)"
          % len(BOOKS.pairs45()))
    print("    the certified channels    : %s (sum m_r N_r = %d)"
          % (data["system"]["lists"]["entangleLinkPairCensus"],
             sum(r[3] * r[2] for r in data["system"]["rows"])))
    print("    the charge table (16)     : %d fields -- the U(1) generator"
          % len(data["system"]["chB"]))
    print("  zero-field anchors vs the parsed books:")
    for k, v in sorted(data["anchors"].items()):
        print("    %-28s %s" % (k, v))
    print("  panels (the physics, the answers booked at inscription):")
    print("    (1) pair entropy vs field strength on A : FLAT? %s"
          % data["panels"]["entropy_flat"])
    print("    (2) acted particle's local observable    : MOVES? %s"
          % data["panels"]["acted_moves"])
    print("    (3) far particle's reduced state         : FLAT? %s"
          % data["panels"]["far_flat"])
    print("    (4) joint correlators, fixed bases       : MOVE? %s"
          % data["panels"]["joint_moves"])
    print("    (5) conditioned state at B (input O9)    : MOVES? %s (input named)"
          % data["panels"]["conditioned_moves"])
    print("    (6) local dephasing at A (input channel) : DECAYS? %s  death booked: %s"
          % (data["panels"]["esd_decays"], data["panels"]["esd_death_point"]))
    if "--table-only" in argv:
        import json as _json
        tab = {k: (float(v) if isinstance(v, (int, float)) else v)
               for k, v in sorted(data["anchors"].items())}
        tab["panels"] = {k: (float(v) if isinstance(v, (int, float)) or v is None else v)
                         for k, v in sorted(data["panels"].items())}
        tab["checks"] = {k: bool(v) for k, v in sorted(data["checks"].items())}
        out = os.path.join(HERE, "results")
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "entanglement_table.json"), "w") as f:
            _json.dump(tab, f, indent=2, ensure_ascii=False)
        print("  table written -> results/entanglement_table.json")
        return 0
    print("  consistency guards (the parsed books reproduced): %s"
          % all(bool(v) for v in data["checks"].values()))
    for name, val in sorted(data["checks"].items()):
        print("    %-52s %s" % (name, val))
    print("  Wall time = %.2f s" % (time.time() - t0))

    if video:
        return run_video(cfg)

    if "--simulate" in argv:
        from . import simulate
        return simulate.main(argv)

    if interactive:
        print("  (interactive mode: the live window needs a display; the physics")
        print("   above is the verified batch path)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
